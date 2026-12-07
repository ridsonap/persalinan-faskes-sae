# Stage 2: district covariates and the spatial neighbourhood matrix.
#
# Covariates are census or register aggregates, so they carry no sampling error and enter the
# models without a measurement-error term:
#   PODES 2024 (village census, reference 1 Jan 2024): traditional birth attendants (dukun bayi),
#     resident midwives, village midwife (bidan desa), polindes/poskesdes.
#   PODES 2026: presence of and access to puskesmas and hospitals, urban status.
#   DTSEN 2026 (social-economic register): poorest national decile, adults without a primary
#     school certificate, JKN-PBI (subsidised health insurance) coverage.
# They are treated as fixed district characteristics for both years.
# Village values are aggregated to districts with the number of families as weights.
#
# W: queen contiguity on the 514 district polygons, islands and separate components linked to the
# nearest district; built in kemiskinan_ekstrem_kabupaten/R/03a_kovariat_dan_W.R and reused here.
suppressMessages({ library(data.table); library(haven); library(spdep) })
root <- Sys.getenv("PF_ROOT", ".")  # project folder
ds   <- Sys.getenv("BPS_DATA")  # BPS microdata folder (not distributed)
tab  <- file.path(root, "output/tab")
dir  <- readRDS(file.path(root, "data_work/direct_kab_2025_2026.rds"))
Wl   <- readRDS(file.path(Sys.getenv("GEO_DIR"), "W_kab.rds"))
kabs <- Wl$kab
stopifnot(setequal(unique(dir$kab), kabs))
file.copy(file.path(Sys.getenv("GEO_DIR"), "W_kab.rds"),
          file.path(root, "data_work/W_kab.rds"), overwrite = TRUE)
file.copy(file.path(Sys.getenv("GEO_DIR"), "geo_kab.rds"),
          file.path(root, "data_work/geo_kab.rds"), overwrite = TRUE)

# --- PODES 2024 -------------------------------------------------------------------
p24 <- as.data.table(zap_labels(read_sav(file.path(ds, "PODES24/PODES2024-P0_Ekstrem plus penduduk.sav"),
  col_select = c(r101, r102, r401c, r704jk2, r704kk2, r706c, r707, r708))))
p24[, kab := sprintf("%02d%02d", as.integer(r101), as.integer(r102))]
p24[, fam := fifelse(is.na(r401c) | r401c <= 0, NA_real_, as.numeric(r401c))]
k24 <- p24[!is.na(fam), .(
  tba_per_1000fam = 1000 * sum(r708, na.rm = TRUE) / sum(fam),       # dukun bayi per 1,000 families
  midwife_resident = weighted.mean(r706c > 0, fam, na.rm = TRUE),     # village has a resident midwife
  village_midwife = weighted.mean(r707 == 1, fam, na.rm = TRUE),      # bidan desa present
  polindes_poskesdes = weighted.mean((r704jk2 + r704kk2) > 0, fam, na.rm = TRUE)), by = kab]

# --- PODES 2026 -------------------------------------------------------------------
p26 <- as.data.table(zap_labels(read_sav(file.path(ds, "PODES26/PODES2026-DESA.sav"),
  col_select = c(iddesa, r105, r401c, r704ak2, r704ak7, r704ak8, r704dk2, r704dk7, r704dk8,
                 r704ek2, r704ek7, r704ek8, r704ik2))))
p26[, kab := substr(iddesa, 1, 4)]
p26[, fam := fifelse(is.na(r401c) | r401c <= 0, NA_real_, as.numeric(r401c))]
p26[, has_pkm := (r704dk2 + r704ek2) > 0]
# distance (km) and ease (1 very easy ... 4 very difficult) to the nearest puskesmas of either type;
# both are asked only when the village has none
p26[, pkm_km := fifelse(has_pkm, 0, pmin(r704dk7, r704ek7, na.rm = TRUE))]
p26[, pkm_ease := fifelse(has_pkm, 1, pmin(r704dk8, r704ek8, na.rm = TRUE))]
p26[, rs_km := fifelse(r704ak2 > 0, 0, r704ak7)]
p26[, rs_ease := fifelse(r704ak2 > 0, 1, r704ak8)]
k26 <- p26[!is.na(fam), .(
  urban_village = weighted.mean(r105 == 1, fam),
  pkm_hard = weighted.mean(pkm_ease >= 3, fam, na.rm = TRUE),         # nearest puskesmas difficult to reach
  log_pkm_km = log1p(weighted.mean(pkm_km, fam, na.rm = TRUE)),
  rs_hard = weighted.mean(rs_ease >= 3, fam, na.rm = TRUE),
  log_rs_km = log1p(weighted.mean(rs_km, fam, na.rm = TRUE)),
  midwife_practice = weighted.mean(r704ik2 > 0, fam, na.rm = TRUE)), by = kab]

# --- DTSEN 2026 -------------------------------------------------------------------
dt_dir <- file.path(ds, "Dataout DTSEN 2026")
rd <- function(f) {
  x <- fread(file.path(dt_dir, f), colClasses = list(character = c("final_kode_kec_bps", "final_kode_kec_permen300")))
  x[, kab := substr(final_kode_kec_bps, 1, 4)]
  num <- names(x)[vapply(x, is.numeric, TRUE)]
  x[, lapply(.SD, function(v) sum(as.numeric(v), na.rm = TRUE)), by = kab, .SDcols = num]
}
des <- rd("01c_jml_keluarga_desil_nas.csv"); ijz <- rd("31_tanpa_ijazah_sd.csv")
pbi <- rd("37_39_memiliki_usaha_kronis_pbinas_pddk.csv")
dts <- Reduce(function(a, b) merge(a, b, by = "kab"), list(
  des[, .(kab, decile1 = desil_1 / (desil_1 + desil_2 + desil_3 + desil_4 + desil_5 + desil_6 +
                                    desil_7 + desil_8 + desil_9 + desil_10 + desil_NA))],
  ijz[, .(kab, no_primary = jml_pddk_15plus_indikator_gabungan / total_penduduk_15plus)],
  pbi[, .(kab, jkn_pbi = jml_pddk_pbi_jkn / total_seluruh_penduduk)]))

cov <- Reduce(function(a, b) merge(a, b, by = "kab", all = TRUE), list(data.table(kab = kabs), k24, k26, dts))
cov[, log_tba := log(tba_per_1000fam + 0.1)]
miss <- cov[, lapply(.SD, function(v) sum(is.na(v)))]
print(miss)
stopifnot(nrow(cov) == 514, !anyNA(cov))
saveRDS(cov, file.path(root, "data_work/cov_kab.rds"))

# --- Screening table: correlation with the empirical logit of the direct estimate ------
ad <- merge(dir, cov, by = "kab")
ad[, elogit := qlogis((cases + 0.5) / (neff + 1))]
cand <- setdiff(names(cov), c("kab", "tba_per_1000fam"))
src <- c(log_tba = "PODES 2024", midwife_resident = "PODES 2024", village_midwife = "PODES 2024",
         polindes_poskesdes = "PODES 2024", urban_village = "PODES 2026", pkm_hard = "PODES 2026",
         log_pkm_km = "PODES 2026", rs_hard = "PODES 2026", log_rs_km = "PODES 2026",
         midwife_practice = "PODES 2026", decile1 = "DTSEN 2026", no_primary = "DTSEN 2026", jkn_pbi = "DTSEN 2026")
scr <- rbindlist(lapply(cand, function(v) data.table(
  variable = v, source = src[[v]], mean = mean(cov[[v]]), sd = sd(cov[[v]]),
  cor_2025 = ad[year == 2025, cor(get(v), elogit)], cor_2026 = ad[year == 2026, cor(get(v), elogit)])))
fwrite(scr, file.path(tab, "T2a_covariate_screening.csv"))
print(scr[order(-abs(cor_2025))])
print(round(cor(cov[, ..cand]), 2))

# --- Spatial autocorrelation of the direct estimates and of covariate-adjusted residuals --------
mor <- rbindlist(lapply(c(2025L, 2026L), function(yr) {
  x <- ad[year == yr][match(kabs, kab)]
  ok <- !is.na(x$elogit)
  sub <- nb2listw(subset(Wl$nb, ok), style = "W", zero.policy = TRUE)
  m1 <- moran.test(x$elogit[ok], sub, zero.policy = TRUE)
  r <- residuals(lm(elogit ~ log_tba + urban_village + pkm_hard + log_rs_km + decile1 + no_primary, data = x[ok]))
  m2 <- moran.test(r, sub, zero.policy = TRUE)
  data.table(year = yr, districts = sum(ok), moran_elogit = m1$estimate[1], p_elogit = m1$p.value,
             moran_resid = m2$estimate[1], p_resid = m2$p.value)
}))
fwrite(mor, file.path(tab, "T2b_moran.csv"))
print(mor)
