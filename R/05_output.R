# Stage 4: comparison of M0-M3, diagnostics, change 2025 -> 2026, maps and publication tables.
# No model is refitted here. Inputs: data_work/area_data_model.rds, data_work/fits/*.rds,
# data_work/direct_kab_2025_2026.rds, data_work/geo_kab.rds. Outputs: output/tab/T5*, output/fig/*,
# and the files for the public data deposit in deposit/.
suppressMessages({ library(data.table); library(fastsae); library(ggplot2); library(sf) })
set.seed(20261207)
root <- Sys.getenv("PF_ROOT", ".")  # project folder
tab <- file.path(root, "output/tab"); figdir <- file.path(root, "output/fig"); fitdir <- file.path(root, "data_work/fits")
dep <- file.path(root, "deposit"); dir.create(file.path(dep, "data"), recursive = TRUE, showWarnings = FALSE)

ad  <- readRDS(file.path(root, "data_work/area_data_model.rds"))
dir <- readRDS(file.path(root, "data_work/direct_kab_2025_2026.rds"))
inl <- readRDS(file.path(fitdir, "inla_models.rds"))
m3j <- readRDS(file.path(fitdir, "M3_jax.rds"))
prv <- fread(file.path(tab, "T1e_province_direct.csv"), colClasses = list(character = "prov"))
geo <- readRDS(file.path(root, "data_work/geo_kab.rds"))
nat <- fread(file.path(tab, "T1b_direct_summary.csv"))

# population weights: estimated number of women in the universe (sum of survey weights);
# district 9607 in 2026 (not sampled) takes its 2025 value
ad <- merge(ad, dir[, .(year, kab, w_sum, se)], by = c("year", "kab"), all.x = TRUE)
ad[is.na(w_sum), w_sum := ad[year == 2025 & kab == "9607", w_sum]]
# The weighted count of the universe is unstable where few women are sampled (Papua highlands:
# 1-6 women, year-to-year ratios 0.1-15), so the mean over the two years is used as the
# population weight in both years.
ad[, w_sum := mean(w_sum), by = kab]
setorder(ad, year, kab)

# ---- 1. District estimates of every model, long format ----------------------------------------
fh <- rbindlist(lapply(names(inl$M1), function(yr) {
  d <- as.data.table(inl$M1[[yr]]$df_eblup)
  d[, .(model = "M1 FH", year = as.integer(yr), kab = as.character(domain), est = eblup, sd = sqrt(mse))]
}))
cs <- rbindlist(lapply(names(inl$M2), function(yr) {
  d <- as.data.table(inl$M2[[yr]]$df_hb)
  d[, .(model = "M2 BYM2 per year", year = as.integer(yr), kab = as.character(domain), est = hb, sd = sd,
        lo = ci_lower, hi = ci_upper)]
}))
st <- as.data.table(m3j$df_hb)[, .(model = "M3 spatio-temporal", year = as.integer(as.character(time)),
                                   kab = as.character(domain), est = hb, sd = sd, lo = ci_lower, hi = ci_upper)]
d0 <- ad[!is.na(p_hat), .(model = "M0 direct", year, kab, est = p_hat, sd = se,
                          lo = pmax(p_hat - 1.96 * se, 0), hi = pmin(p_hat + 1.96 * se, 1))]
fh[, `:=`(lo = est - 1.96 * sd, hi = est + 1.96 * sd)]
est <- rbindlist(list(d0, fh, cs, st), use.names = TRUE)
est <- merge(est, ad[, .(year, kab, prov, region, p_hat, n, neff, w_sum)], by = c("year", "kab"))
est[, rse := fifelse(est > 0, 100 * sd / est, NA_real_)]
est[, model := factor(model, levels = c("M0 direct", "M1 FH", "M2 BYM2 per year", "M3 spatio-temporal"))]
saveRDS(est, file.path(root, "data_work/estimates_all.rds"))

# ---- 2. Precision ------------------------------------------------------------------------------
prec <- est[, .(districts = .N, negative = sum(est < 0), zero_or_neg = sum(est <= 0),
                median_rse = median(rse, na.rm = TRUE),
                median_rse_directzero = median(rse[p_hat == 0], na.rm = TRUE),
                rse_le25 = sum(rse <= 25, na.rm = TRUE), rse_25_50 = sum(rse > 25 & rse <= 50, na.rm = TRUE),
                rse_gt50 = sum(rse > 50, na.rm = TRUE), rse_undefined = sum(is.na(rse)),
                median_ci_width_pp = 100 * median(hi - lo)), by = .(model, year)][order(year, model)]
fwrite(prec, file.path(tab, "T5a_precision.csv")); print(prec)
# by sample size class (M0 vs M3)
sz <- est[model %in% c("M0 direct", "M3 spatio-temporal"),
          .(districts = .N, median_rse = median(rse, na.rm = TRUE), median_sd_pp = 100 * median(sd)),
          by = .(model, year, n_class = cut(n, c(0, 30, 60, 100, Inf), right = FALSE))][order(year, n_class, model)]
fwrite(sz, file.path(tab, "T5b_precision_by_n.csv")); print(sz)

# ---- 3. Aggregation diagnostics: model aggregates vs direct provincial and national estimates -----
agg_p <- est[model != "M0 direct", .(agg = sum(w_sum * pmax(est, 0)) / sum(w_sum)), by = .(model, year, prov)]
agg_p <- merge(agg_p, prv, by = c("year", "prov"))
agg_p[, z := fifelse(v_prov > 0, (agg - p_prov) / sqrt(v_prov), NA_real_)]
agg_n <- est[model != "M0 direct", .(agg = sum(w_sum * pmax(est, 0)) / sum(w_sum)), by = .(model, year)]
agg_n <- merge(agg_n, nat[, .(year, national_p, national_se)], by = "year")
agg_n[, z_national := (agg - national_p) / national_se]
pd <- agg_p[, .(provinces = .N, abs_z_gt_1.96 = sum(abs(z) > 1.96, na.rm = TRUE),
                max_abs_z = max(abs(z), na.rm = TRUE), mean_z = mean(z, na.rm = TRUE)), by = .(model, year)]
diag <- merge(agg_n, pd, by = c("model", "year"))[order(year, model)]
# Bias diagnostic: OLS of the direct estimate on the model estimate, HC3 SE of the slope
bd <- est[model != "M0 direct" & !is.na(p_hat), {
  m <- lm(p_hat ~ est); cf <- coef(m); se3 <- sqrt(diag(sandwich::vcovHC(m, type = "HC3")))
  list(slope = cf[[2]], slope_se_hc3 = se3[[2]], t_slope_eq_1 = (cf[[2]] - 1) / se3[[2]])
}, by = .(model, year)]
diag <- merge(diag, bd, by = c("model", "year"))
fwrite(diag, file.path(tab, "T5c_aggregation_diagnostics.csv")); fwrite(agg_p, file.path(tab, "T5c2_province_aggregates.csv"))
print(diag)

# ---- 4. Zeros: are the observed zero direct estimates consistent with M3? ---------------------
# Expected number of zero direct estimates if the district rates were the M3 estimates and the
# number of 'successes' were binomial(n_eff, p): sum (1 - p)^n_eff, with p drawn from the posterior.
dr <- m3j$draws                                   # rows of df_hb x draws
stopifnot(nrow(dr) == nrow(ad))
obs_rows <- which(!is.na(ad$p_hat))
ez_draw <- sapply(c(2025L, 2026L), function(yr) {
  r <- intersect(obs_rows, which(ad$year == yr))
  colSums((1 - dr[r, , drop = FALSE])^ad$neff[r])
})
# Bracket: with the sampled number of women n as independent trials (ignores clustering, so it
# understates the chance of a zero) and with n_eff (the binomial approximation of the model).
ez_n <- sapply(c(2025L, 2026L), function(yr) {
  r <- intersect(obs_rows, which(ad$year == yr))
  colSums((1 - dr[r, , drop = FALSE])^ad$n[r])
})
ez <- data.table(year = 2025:2026, observed_zero = ad[!is.na(p_hat), sum(p_hat == 0), by = year]$V1,
                 expected_zero_mean = colMeans(ez_draw),
                 expected_zero_lo = apply(ez_draw, 2, quantile, 0.025),
                 expected_zero_hi = apply(ez_draw, 2, quantile, 0.975),
                 expected_zero_n_mean = colMeans(ez_n),
                 expected_zero_n_lo = apply(ez_n, 2, quantile, 0.025),
                 expected_zero_n_hi = apply(ez_n, 2, quantile, 0.975))
fwrite(ez, file.path(tab, "T5d_expected_zeros_M3.csv")); print(ez)
# estimates for districts with a zero direct estimate
zz <- est[model == "M3 spatio-temporal" & p_hat == 0, .(districts = .N, median_est_pct = 100 * median(est),
                                                        p90_est_pct = 100 * quantile(est, 0.9),
                                                        max_est_pct = 100 * max(est)), by = year]
fwrite(zz, file.path(tab, "T5e_M3_for_direct_zeros.csv")); print(zz)

# ---- 5. Change 2025 -> 2026 (M3 posterior) -------------------------------------------------------
i25 <- which(ad$year == 2025); i26 <- which(ad$year == 2026)
stopifnot(identical(ad$kab[i25], ad$kab[i26]))
dd <- dr[i26, , drop = FALSE] - dr[i25, , drop = FALSE]
chg <- data.table(kab = ad$kab[i25], prov = ad$prov[i25], est_2025 = rowMeans(dr[i25, ]),
                  est_2026 = rowMeans(dr[i26, ]), diff_pp = 100 * rowMeans(dd),
                  diff_lo_pp = 100 * apply(dd, 1, quantile, 0.025), diff_hi_pp = 100 * apply(dd, 1, quantile, 0.975),
                  prob_decline = rowMeans(dd < 0))
fwrite(chg, file.path(tab, "T5f_change_M3.csv"))
# The district x year interaction is tiny, so district changes are essentially the common change
# on the logit scale: report the common change and the spread of district deviations from it.
lg <- qlogis(pmin(pmax(dr, 1e-9), 1 - 1e-9))
dlg <- lg[i26, , drop = FALSE] - lg[i25, , drop = FALSE]
common <- colMeans(dlg)                                   # mean logit change over districts, per draw
dev_lo <- apply(dlg - matrix(common, nrow(dlg), ncol(dlg), byrow = TRUE), 1, quantile, 0.025)
dev_hi <- apply(dlg - matrix(common, nrow(dlg), ncol(dlg), byrow = TRUE), 1, quantile, 0.975)
w26 <- ad$w_sum[i26]; natchg <- colSums(w26 * dr[i26, ]) / sum(w26) - colSums(ad$w_sum[i25] * dr[i25, ]) / sum(ad$w_sum[i25])
chs <- chg[, .(districts = .N, common_logit_change = mean(common), common_or = exp(mean(common)),
               common_or_lo = exp(quantile(common, 0.025)), common_or_hi = exp(quantile(common, 0.975)),
               deviation_ci_excludes_0 = sum(dev_lo > 0 | dev_hi < 0),
               national_change_pp = 100 * mean(natchg), national_change_lo_pp = 100 * quantile(natchg, 0.025),
               national_change_hi_pp = 100 * quantile(natchg, 0.975), prob_decline_gt_0.9 = sum(prob_decline > 0.9), prob_increase_gt_0.9 = sum(prob_decline < 0.1),
               ci_excludes_0 = sum(diff_lo_pp > 0 | diff_hi_pp < 0), median_diff_pp = median(diff_pp))]
fwrite(chs, file.path(tab, "T5f2_change_summary.csv")); print(chs)
# national change from the direct estimates, for reference
cat("direct national change (pp):", 100 * diff(nat$national_p), "\n")

# ---- 6. Priority districts: highest M3 estimates 2026 and posterior P(p > national rate) ---------
p26 <- nat[year == 2026, national_p]
pri <- data.table(kab = ad$kab[i26], est = rowMeans(dr[i26, ]), lo = apply(dr[i26, ], 1, quantile, 0.025),
                  hi = apply(dr[i26, ], 1, quantile, 0.975), prob_above_national = rowMeans(dr[i26, ] > p26),
                  women_universe = ad$w_sum[i26])
pri[, expected_births_outside := est * women_universe]
pri <- merge(pri, as.data.table(geo)[, .(kab = idkab, nmprov, nmkab)], by = "kab")
setorder(pri, -est)
fwrite(pri, file.path(tab, "T5g_priority_2026.csv"))
cat("districts with P(p > national) > 0.95:", sum(pri$prob_above_national > 0.95), "\n")
# concentration: how many districts hold half of the births outside a facility?
conc <- pri[order(-expected_births_outside)][, cum := cumsum(expected_births_outside) / sum(expected_births_outside)]
pri_s <- data.table(prob_above_gt_0.95 = sum(pri$prob_above_national > 0.95),
                    prob_above_lt_0.05 = sum(pri$prob_above_national < 0.05),
                    est_gt_20pct = sum(pri$est > 0.20),
                    share_births_top50_by_rate = sum(pri$expected_births_outside[1:50]) / sum(pri$expected_births_outside),
                    districts_for_half_of_births = which(conc$cum >= 0.5)[1],
                    provinces_for_half_of_births = uniqueN(conc$nmprov[seq_len(which(conc$cum >= 0.5)[1])]),
                    share_births_in_prob_above_gt_0.95 = pri[prob_above_national > 0.95, sum(expected_births_outside)] / sum(pri$expected_births_outside))
fwrite(pri_s, file.path(tab, "T5g2_priority_summary.csv")); print(pri_s)
print(conc[1:15, .(kab, nmprov, nmkab, est, expected_births_outside, cum)])
print(head(pri, 15))

# ---- 7. Figures ----------------------------------------------------------------------------------
note <- "Map lines delineate study areas and do not necessarily depict accepted national boundaries."
g <- st_as_sf(geo)
g <- st_simplify(st_transform(g, 3395), dTolerance = 1500, preserveTopology = TRUE)
mapdat <- merge(g, est[model %in% c("M0 direct", "M3 spatio-temporal"),
                       .(kab, year, model, est_pct = 100 * est)], by.x = "idkab", by.y = "kab")
brks <- c(0, 1, 2.5, 5, 10, 20, 40, 100)
mapdat$cls <- cut(mapdat$est_pct, brks, include.lowest = TRUE, right = FALSE,
                  labels = c("<1", "1–2.5", "2.5–5", "5–10", "10–20", "20–40", "≥40"))
f1 <- ggplot(mapdat) + geom_sf(aes(fill = cls), colour = NA) +
  facet_grid(model ~ year) + scale_fill_viridis_d(option = "magma", direction = -1, name = "%", drop = FALSE) +
  theme_void(base_size = 9) + theme(legend.position = "bottom", legend.key.height = unit(3, "mm")) +
  guides(fill = guide_legend(nrow = 1)) + labs(caption = note)
ggsave(file.path(figdir, "Figure_1_maps.png"), f1, width = 18, height = 9, units = "cm", dpi = 400, bg = "white")

rsedat <- dcast(est[model %in% c("M0 direct", "M3 spatio-temporal")], year + kab + n ~ model, value.var = "rse")
setnames(rsedat, c("year", "kab", "n", "direct", "m3"))
f2 <- ggplot(rsedat[!is.na(direct) & direct > 0], aes(direct, m3)) + geom_point(size = 0.7, alpha = 0.6) +
  geom_abline(linetype = 2) + facet_wrap(~year) + scale_x_log10() + scale_y_log10() +
  labs(x = "RSE of the direct estimate (%, log scale)", y = "RSE of M3 (%, log scale)") + theme_bw(base_size = 9)
ggsave(file.path(figdir, "Figure_2_rse.png"), f2, width = 16, height = 8, units = "cm", dpi = 400)

cf <- as.data.table(m3j$estcoef, keep.rownames = "term")[term != "(Intercept)"]
cov_lab <- c(log_tba = "Traditional birth attendants (log per 1,000 families)",
             midwife_practice = "Villages with a private midwife practice",
             decile1 = "Families in the poorest national decile",
             log_pkm_km = "Distance to nearest puskesmas (log km)",
             polindes_poskesdes = "Villages with a polindes/poskesdes",
             midwife_resident = "Villages with a resident midwife",
             village_midwife = "Villages with a village midwife",
             urban_village = "Families in urban villages")
cf[, term := cov_lab[sub("^z_", "", term)]]
f3 <- ggplot(cf, aes(exp(beta), reorder(term, beta))) + geom_vline(xintercept = 1, linetype = 2) +
  geom_pointrange(aes(xmin = exp(ci_lower), xmax = exp(ci_upper)), size = 0.3) + scale_x_log10() +
  labs(x = "Odds ratio per 1 SD (95% credible interval)", y = NULL) + theme_bw(base_size = 9)
ggsave(file.path(figdir, "Figure_3_coefficients.png"), f3, width = 12, height = 7, units = "cm", dpi = 400)

pm <- merge(g, pri[, .(kab, prob_above_national)], by.x = "idkab", by.y = "kab")
f4 <- ggplot(pm) + geom_sf(aes(fill = prob_above_national), colour = NA) +
  scale_fill_distiller(palette = "RdBu", direction = -1, limits = c(0, 1), name = "P(p > national)") +
  theme_void(base_size = 9) + labs(caption = note)
ggsave(file.path(figdir, "Figure_4_prob_above_national.png"), f4, width = 18, height = 7, units = "cm", dpi = 400, bg = "white")

# ---- 8. Public deposit (aggregates only: no microdata) ---------------------------------------
out <- dcast(est[model %in% c("M0 direct", "M3 spatio-temporal")], year + kab + prov + n ~ model,
             value.var = c("est", "sd", "lo", "hi"))
setnames(out, gsub(" ", "_", names(out)))
out <- merge(out, as.data.table(geo)[, .(kab = idkab, province = nmprov, district = nmkab)], by = "kab")
setcolorder(out, c("year", "prov", "province", "kab", "district", "n"))
fwrite(out[order(year, kab)], file.path(dep, "data/estimates_kab_2025_2026.csv"))
Wl <- readRDS(file.path(root, "data_work/W_kab.rds"))
Wd <- as.data.table(which(Wl$W > 0, arr.ind = TRUE))[row < col][, .(kab_i = Wl$kab[row], kab_j = Wl$kab[col])]
fwrite(Wd, file.path(dep, "data/W_edges_queen_plus_links.csv"))
cov <- readRDS(file.path(root, "data_work/cov_kab.rds"))
fwrite(cov, file.path(dep, "data/covariates_kab.csv"))
writeLines(capture.output(sessionInfo()), file.path(root, "logs/05_sessionInfo.txt"))
