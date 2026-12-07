# Stage 3: area-level models for the share of births outside a health facility, 514 districts,
# 2025-2026, all with fastsae 1.0.0.
#
#   M0  direct estimator
#   M1  Fay-Herriot (EBLUP), one per year, smoothed sampling variances
#   M2  binomial(n_eff) logit-normal with BYM2, one per year (cross-sectional)
#   M3  binomial(n_eff) logit-normal, both years jointly: BYM2 district effect shared by the two
#       years + year effect (rw1, sum-to-zero) + iid district x year interaction (Knorr-Held type I)
#
# Model choice (spatial structure, covariates, cross-sectional vs spatio-temporal) uses INLA
# (fast, 10-fold CV); the final M3 is refitted with jax_engine() in 04_model_jax.R and the two
# engines are compared there. INLA's CPO is not used (unreliable in INLA 26.8.7 for these data,
# see kemiskinan_ekstrem_kabupaten/R/03_model_area_level.R).
suppressMessages({ library(data.table); library(fastsae); library(spdep) })
set.seed(20261207)
# keep the machine cool: at most 2 threads for INLA and 2 forked workers
INLA::inla.setOption(num.threads = "2:1")
options(mc.cores = 2)
root <- Sys.getenv("PF_ROOT", ".")  # project folder
tab  <- file.path(root, "output/tab"); fitdir <- file.path(root, "data_work/fits")
dir.create(fitdir, showWarnings = FALSE)
`%||%` <- function(a, b) if (is.null(a)) b else a

dir <- readRDS(file.path(root, "data_work/direct_kab_2025_2026.rds"))
cov <- readRDS(file.path(root, "data_work/cov_kab.rds"))
Wl  <- readRDS(file.path(root, "data_work/W_kab.rds")); W <- Wl$W; kabs <- Wl$kab

# --- 1. Analysis table: every district in both years ---------------------------------
grid <- CJ(year = 2025:2026, kab = kabs)
ad <- merge(grid, dir[, .(year, kab, region, n, p_hat, v_hat, neff, deff_pool)], by = c("year", "kab"), all.x = TRUE)
ad <- merge(ad, cov, by = "kab")
setorder(ad, year, kab)
ad[, prov := substr(kab, 1, 2)]
# district 9607 has no woman in the universe in 2026: predicted, not fitted. Its n_eff is only
# used to report a predictive variance and is set to the 2025 value.
ad[is.na(neff), neff := ad[year == 2025 & kab %in% ad[is.na(p_hat), kab], neff]]
stopifnot(sum(is.na(ad$p_hat)) == 1)

cand <- c("log_tba", "midwife_resident", "village_midwife", "polindes_poskesdes", "urban_village",
          "pkm_hard", "log_pkm_km", "rs_hard", "log_rs_km", "midwife_practice", "decile1",
          "no_primary", "jkn_pbi")
for (v in cand) ad[, (paste0("z_", v)) := (get(v) - mean(cov[[v]])) / sd(cov[[v]])]
ad[, elogit := qlogis((p_hat * neff + 0.5) / (neff + 1))]

# Pre-screen for collinearity: going down the list by |cor| with the empirical logit (pooled
# years), drop any later candidate correlated > 0.8 with one already kept.
rel <- sapply(cand, function(v) abs(cor(ad[[v]], ad$elogit, use = "complete.obs")))
C <- abs(cor(cov[, ..cand]))
keep <- character(); dropped <- data.table(dropped = character(), kept = character(), r = numeric())
for (v in cand[order(-rel)]) {
  hit <- keep[C[v, keep] > 0.8]
  if (length(hit)) dropped <- rbind(dropped, data.table(dropped = v, kept = hit[1], r = C[v, hit[1]]))
  else keep <- c(keep, v)
}
fwrite(dropped, file.path(tab, "T3a_collinearity_dropped.csv"))
cat("pre-screened:", keep, "\n"); print(dropped)
zkeep <- paste0("z_", keep)
f_full <- reformulate(zkeep, response = "p_hat")

# --- 2. Helpers -----------------------------------------------------------------------
fit_cs <- function(f, data, spatial)            # cross-sectional binomial (one year)
  hb_area(f, data = as.data.frame(data), domain = "kab", family = "binomial", trials = "neff",
          spatial = spatial, W = if (spatial != "none") W, print_result = FALSE)
fit_st <- function(f, data, st = "type1")        # spatio-temporal binomial (both years)
  hb_area(f, data = as.data.frame(data), domain = "kab", time = "year", family = "binomial",
          trials = "neff", spatial = "bym2", temporal = "rw1", st_interaction = st, W = W,
          print_result = FALSE)
ldens <- function(y, n, eta) lgamma(n + 1) - lgamma(y + 1) - lgamma(n - y + 1) +
  y * plogis(eta, log.p = TRUE) + (n - y) * plogis(-eta, log.p = TRUE)
# posterior of a held-out linear predictor ~ normal(INLA mean, sd), 40-point Gauss-Hermite
gh <- local({
  J <- matrix(0, 40, 40); J[cbind(1:39, 2:40)] <- J[cbind(2:40, 1:39)] <- sqrt(1:39)
  e <- eigen(J, symmetric = TRUE); list(x = e$values, w = e$vectors[1, ]^2)
})
lpd <- function(y, n, mu, sd) log(sum(gh$w * exp(ldens(y * n, n, mu + sd * gh$x))))
lp_rows <- function(m, rows) {   # INLA linear-predictor summary for data rows `rows`
  s <- m$fit$summary.linear.predictor
  list(mu = s$mean[rows], sd = s$sd[rows])
}
obs <- which(!is.na(ad$p_hat))
folds <- integer(nrow(ad)); folds[obs] <- sample(rep(1:10, length.out = length(obs)))

# 10-fold CV over district-years. For the cross-sectional models each year is fitted
# separately with the held-out district-years of that year set to NA; for M3 both years are
# fitted together, so a held-out district-year can borrow from the same district's other year.
cv_scores <- function(f, type, spatial = "bym2", st = "type1") {
  lp <- rep(NA_real_, nrow(ad))
  for (k in 1:10) {
    d <- copy(ad); d[folds == k, p_hat := NA]
    if (type == "cs") {
      for (yr in 2025:2026) {
        rows <- which(d$year == yr); m <- fit_cs(f, d[rows], spatial)
        hold <- which(folds[rows] == k); s <- lp_rows(m, hold)
        lp[rows[hold]] <- mapply(lpd, ad$p_hat[rows[hold]], ad$neff[rows[hold]], s$mu, s$sd)
      }
    } else {
      m <- fit_st(f, d, st); hold <- which(folds == k); s <- lp_rows(m, hold)
      lp[hold] <- mapply(lpd, ad$p_hat[hold], ad$neff[hold], s$mu, s$sd)
    }
  }
  lp
}

# --- 3. Spatial effect? (per year: Moran's I of iid effects, CV iid vs BYM2) ------------------
sp_cache <- file.path(fitdir, "spatial_cv.rds")
if (file.exists(sp_cache) && identical(readRDS(sp_cache)$f, f_full)) {
  sc <- readRDS(sp_cache); sp_tab <- sc$sp_tab; cv_iid <- sc$cv_iid; cv_bym <- sc$cv_bym
} else {
sp_tab <- rbindlist(lapply(2025:2026, function(yr) {
  d <- ad[year == yr]
  m_iid <- fit_cs(f_full, d, "none"); m_bym <- fit_cs(f_full, d, "bym2")
  # area-effect order equals data order (kabs sorted) for these fits
  u <- m_iid$fit$summary.random[[1]]$mean[seq_along(kabs)]
  mor <- moran.test(u, nb2listw(Wl$nb, style = "W"), alternative = "greater")
  data.table(year = yr, moran_iid_effects = mor$estimate[1], moran_p = mor$p.value,
             waic_iid = m_iid$fit$waic$waic, waic_bym2 = m_bym$fit$waic$waic,
             phi_bym2 = m_bym$fit$summary.hyperpar[2, "mean"])
}))
cv_iid <- cv_scores(f_full, "cs", "none"); cv_bym <- cv_scores(f_full, "cs", "bym2")
sp_tab[, `:=`(cv_logscore_iid = c(-mean(cv_iid[ad$year == 2025], na.rm = TRUE), -mean(cv_iid[ad$year == 2026], na.rm = TRUE)),
              cv_logscore_bym2 = c(-mean(cv_bym[ad$year == 2025], na.rm = TRUE), -mean(cv_bym[ad$year == 2026], na.rm = TRUE)))]
saveRDS(list(f = f_full, sp_tab = sp_tab, cv_iid = cv_iid, cv_bym = cv_bym), sp_cache)
}
fwrite(sp_tab, file.path(tab, "T3b_spatial_tests.csv")); print(sp_tab)
stopifnot(all(sp_tab$cv_logscore_bym2 < sp_tab$cv_logscore_iid))   # else revisit the spatial choice

# --- 4. Covariate selection on M3 (backward, WAIC), checked by CV ------------------------------
# the formula is inlined in the call (bquote): step_sae() re-evaluates the stored call, and a
# symbol there (f_full) has no $formula
adf <- as.data.frame(ad)
m3_start <- eval(bquote(hb_area(.(f_full), data = adf, domain = "kab", time = "year", family = "binomial",
                                trials = "neff", spatial = "bym2", temporal = "rw1", st_interaction = "type1",
                                W = W, print_result = FALSE)))
# alignment: INLA linear-predictor rows and df_hb rows are the rows of `ad` (year, kab order)
stopifnot(identical(as.character(m3_start$df_hb$domain), ad$kab),
          identical(as.integer(as.character(m3_start$df_hb$time)), ad$year),
          isTRUE(all.equal(m3_start$fit$summary.linear.predictor$mean[seq_len(nrow(ad))],
                           m3_start$df_hb$linear_pred, tolerance = 1e-6)))
sel <- step_sae(m3_start, direction = "backward", criterion = "WAIC", trace = TRUE)
fwrite(as.data.table(sel$path), file.path(tab, "T3c_stepwise_path.csv")); print(sel$path)
f_step <- sel$final
cv_st_full <- cv_scores(f_full, "st"); cv_st_step <- cv_scores(f_step, "st")
selcv <- data.table(set = c("pre-screened", "WAIC backward"),
                    covariates = c(paste(keep, collapse = " "), paste(sub("^z_", "", attr(terms(f_step), "term.labels")), collapse = " ")),
                    cv_logscore = c(-mean(cv_st_full, na.rm = TRUE), -mean(cv_st_step, na.rm = TRUE)))
fwrite(selcv, file.path(tab, "T3c2_selection_cv.csv")); print(selcv)
f_sel <- if (selcv$cv_logscore[2] <= selcv$cv_logscore[1]) f_step else f_full
cv_st_sel <- if (identical(f_sel, f_step)) cv_st_step else cv_st_full

# --- 5. Cross-sectional vs spatio-temporal (same covariates), and interaction type -------------
cv_cs_sel <- cv_scores(f_sel, "cs", "bym2")
cv_st3 <- cv_scores(f_sel, "st", st = "type3")
cmp <- data.table(model = c("M2 BYM2 per year", "M3 spatio-temporal, iid interaction (type I)",
                            "M3b spatio-temporal, spatially structured interaction (type III)"),
                  cv_logscore_all = c(-mean(cv_cs_sel, na.rm = TRUE), -mean(cv_st_sel, na.rm = TRUE), -mean(cv_st3, na.rm = TRUE)),
                  cv_logscore_2025 = c(-mean(cv_cs_sel[ad$year == 2025], na.rm = TRUE), -mean(cv_st_sel[ad$year == 2025], na.rm = TRUE),
                                       -mean(cv_st3[ad$year == 2025], na.rm = TRUE)),
                  cv_logscore_2026 = c(-mean(cv_cs_sel[ad$year == 2026], na.rm = TRUE), -mean(cv_st_sel[ad$year == 2026], na.rm = TRUE),
                                       -mean(cv_st3[ad$year == 2026], na.rm = TRUE)))
# paired comparison of M3 vs M2 per district-year (sign and SE of the mean difference)
dlt <- cv_st_sel - cv_cs_sel
cmp[, `:=`(diff_vs_M2 = c(0, -mean(dlt, na.rm = TRUE), -mean(cv_st3 - cv_cs_sel, na.rm = TRUE)),
           se_diff = c(NA, sd(dlt, na.rm = TRUE) / sqrt(sum(!is.na(dlt))),
                       sd(cv_st3 - cv_cs_sel, na.rm = TRUE) / sqrt(sum(!is.na(dlt)))))]
fwrite(cmp, file.path(tab, "T3d_model_cv.csv")); print(cmp)
saveRDS(list(folds = folds, keep = keep, f_sel = f_sel, cv = list(iid = cv_iid, bym = cv_bym, st_full = cv_st_full,
             st_step = cv_st_step, cs_sel = cv_cs_sel, st3 = cv_st3)), file.path(fitdir, "selection_cv.rds"))

# --- 6. Final INLA fits -----------------------------------------------------------------------
# M1: FH per year. The direct variance is 0 where p_hat = 0 and tied to p_hat elsewhere, so the
# sampling variance is smoothed: psi = p_syn (1 - p_syn) / n_eff, p_syn from a quasi-binomial GLM
# on the selected covariates (weights n_eff), fitted per year.
ad[, p_syn := NA_real_]
for (yr in 2025:2026) {
  g <- glm(f_sel, family = quasibinomial, weights = neff, data = ad[year == yr & !is.na(p_hat)])
  ad[year == yr, p_syn := predict(g, newdata = ad[year == yr], type = "response")]
}
ad[, vardir_fh := p_syn * (1 - p_syn) / neff]
m1 <- lapply(2025:2026, function(yr) eblup_fh(f_sel, vardir = "vardir_fh", domain = "kab",
                                               data = as.data.frame(ad[year == yr & !is.na(p_hat)]),
                                               method = "REML", mse_type = "analytical", print_result = FALSE))
m2 <- lapply(2025:2026, function(yr) fit_cs(f_sel, ad[year == yr], "bym2"))
m3 <- fit_st(f_sel, ad, "type1")
names(m1) <- names(m2) <- c("2025", "2026")
saveRDS(ad, file.path(root, "data_work/area_data_model.rds"))
saveRDS(list(M1 = m1, M2 = m2, M3_inla = m3), file.path(fitdir, "inla_models.rds"))
print(m3$estcoef); print(m3$fit$summary.hyperpar)
fwrite(as.data.table(m3$estcoef, keep.rownames = "term"), file.path(tab, "T3e_M3_inla_coef.csv"))
fwrite(as.data.table(m3$fit$summary.hyperpar, keep.rownames = "hyperparameter"), file.path(tab, "T3f_M3_inla_hyper.csv"))
