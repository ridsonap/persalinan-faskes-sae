# Stage 3b: final spatio-temporal model M3 with fastsae's JAX/NumPyro engine (default priors,
# priors = "inla"), covariates as selected in 03_model.R. Compared with the INLA fit of the same
# model. Convergence: R-hat < 1.01 and bulk/tail ESS are reported before any result is used.
suppressMessages({ library(data.table); library(fastsae) })
root <- Sys.getenv("PF_ROOT", ".")  # project folder
tab  <- file.path(root, "output/tab"); fitdir <- file.path(root, "data_work/fits")
Sys.setenv(XLA_FLAGS = "--xla_force_host_platform_device_count=2")   # at most 2 CPU devices
ad  <- readRDS(file.path(root, "data_work/area_data_model.rds"))
sel <- readRDS(file.path(fitdir, "selection_cv.rds"))
inl <- readRDS(file.path(fitdir, "inla_models.rds"))
W   <- readRDS(file.path(root, "data_work/W_kab.rds"))$W

eng <- jax_engine(warmup = 2000, samples = 1500, chains = 4, device = "cpu", seed = 20261207,
                  target_accept = 0.95)
# The fit takes about 25 minutes; set REFIT=1 to refit, otherwise the saved fit is reused
fit_file <- file.path(fitdir, "M3_jax.rds")
if (Sys.getenv("REFIT") == "1" || !file.exists(fit_file)) {
t0 <- Sys.time()
m3j <- hb_area(sel$f_sel, data = as.data.frame(ad), domain = "kab", time = "year", family = "binomial",
               trials = "neff", spatial = "bym2", temporal = "rw1", st_interaction = "type1", W = W,
               engine = eng, print_result = FALSE)
saveRDS(m3j, fit_file)
} else m3j <- readRDS(fit_file)

# MCMC diagnostics are top-level elements of the fit (m3j$mcmc_diagnostics is the per-parameter table)
conv <- data.table(engine = "JAX/NumPyro NUTS", chains = 4, warmup = 2000, samples = 1500,
                   minutes = m3j$elapsed_seconds / 60, rhat_max = m3j$rhat_max, ess_min = m3j$ess_min,
                   divergences = m3j$divergences, draws_total = ncol(m3j$draws),
                   treedepth_hits = m3j$treedepth_hits %||% NA_integer_,
                   ebfmi_min = min(m3j$ebfmi %||% NA_real_))
mt <- as.data.table(m3j$mcmc_diagnostics)
fwrite(mt, file.path(tab, "T4a2_M3_jax_mcmc_table.csv"))
print(mt[!grepl("^(hb|rand|z_)", parameter)][1:15])
fwrite(conv, file.path(tab, "T4a_M3_jax_convergence.csv")); print(conv)

# INLA vs JAX: coefficients and district estimates
m3i <- inl$M3_inla
ci <- as.data.table(m3i$estcoef, keep.rownames = "term"); cj <- as.data.table(m3j$estcoef, keep.rownames = "term")
cc <- merge(ci[, .(term, inla = beta, inla_sd = std.error)], cj[, .(term, jax = beta, jax_sd = std.error)], by = "term")
fwrite(cc, file.path(tab, "T4b_coef_inla_vs_jax.csv")); print(cc)
stopifnot(identical(as.character(m3j$df_hb$domain), ad$kab))
agree <- data.table(cor_est = cor(m3i$df_hb$hb, m3j$df_hb$hb),
                    max_abs_diff_pp = 100 * max(abs(m3i$df_hb$hb - m3j$df_hb$hb)),
                    max_diff_in_sd = max(abs(m3i$df_hb$hb - m3j$df_hb$hb) / m3j$df_hb$sd),
                    median_sd_ratio = median(m3i$df_hb$sd / m3j$df_hb$sd))
fwrite(agree, file.path(tab, "T4c_inla_vs_jax_estimates.csv")); print(agree)
