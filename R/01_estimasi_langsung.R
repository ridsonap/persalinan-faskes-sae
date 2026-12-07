# Stage 1: district (kab/kota) direct estimates of the share of recent live births that did not
# take place in a health facility (SDG 3.1.2b), Susenas March 2025 and March 2026 (KOR module).
#
# Universe (BPS definition): ever-married women aged 15-49 whose last live birth was in the
# past two years. Place codes:
#   2025 (KOR25, DBF): R1404A 6-8 = not a facility. This rule reproduces the published BPS 2025
#        kab table (38/38 provinces, 510/514 districts to 3 dp; pemilihan_topik/scripts/41_...).
#   2026 (KOR26, SAV without labels): r1404a has one more category, so not a facility = 7-9.
#        Checked here by comparing the weighted code distributions of the two years (T1a).
# Variance: ultimate-cluster linearisation, PSUs nested in district x stratum, no fpc.
# Reads Datasets read-only (RARs extracted to a temp dir); personal columns are never read.
suppressMessages({ library(data.table); library(haven); library(foreign); library(survey); library(fastsae) })
options(survey.lonely.psu = "adjust")
set.seed(20261207)
root <- Sys.getenv("PF_ROOT", ".")  # project folder
ds   <- Sys.getenv("BPS_DATA")  # BPS microdata folder (not distributed)
tab  <- file.path(root, "output/tab")

# --- 1. Microdata -------------------------------------------------------------
tmp <- file.path(tempdir(), "kor25"); dir.create(tmp, showWarnings = FALSE)
for (f in c("KOR25IND_SM_HN_1", "KOR25IND_SM_HN_2", "KOR25RT_SM_HN"))
  if (!file.exists(file.path(tmp, paste0(f, ".dbf"))))
    system2("unrar", c("x", "-o+", "-inul", shQuote(file.path(ds, "KOR_SM_HN_2025", paste0(f, ".rar"))), shQuote(tmp)))
rdbf <- function(f, v) as.data.table(read.dbf(file.path(tmp, paste0(f, ".dbf")), as.is = TRUE))[, ..v]
a1 <- rdbf("KOR25IND_SM_HN_1", c("URUT", "R401", "R404", "R405", "R407", "FWT", "PSU", "STRATA"))
a2 <- rdbf("KOR25IND_SM_HN_2", c("URUT", "R401", "R1403", "R1404A", "R1404B"))
art <- rdbf("KOR25RT_SM_HN", c("URUT", "R101", "R102", "R105"))
d25 <- art[a2[a1, on = c("URUT", "R401")], on = "URUT"]
d25 <- d25[, .(year = 2025L, urut = URUT, prov = sprintf("%02d", R101), kab = sprintf("%02d%02d", R101, R102),
               urban = as.integer(R105 == 1), psu = PSU, strata = STRATA, w = FWT, sex = R405, age = R407,
               marital = R404, birth2y = R1403, place = R1404A, attendant = R1404B)]
# DBF stores skipped items as 0, SAV as NA; harmonise to NA
d25[place == 0, place := NA][attendant == 0, attendant := NA][birth2y == 0, birth2y := NA]

b1 <- as.data.table(zap_labels(read_sav(file.path(ds, "KOR26IND/KOR26IND_1.sav"),
  col_select = c(urut, r401, psu, strata, r101, r102, r105, r404, r405, r407, fwt))))
b2 <- as.data.table(zap_labels(read_sav(file.path(ds, "KOR26IND/KOR26IND_2.sav"),
  col_select = c(urut, r401, r1403, r1404a, r1404b))))
d26 <- b2[b1, on = c("urut", "r401")]
d26 <- d26[, .(year = 2026L, urut, prov = sprintf("%02d", as.integer(r101)),
               kab = sprintf("%02d%02d", as.integer(r101), as.integer(r102)), urban = as.integer(r105 == 1),
               psu, strata, w = fwt, sex = r405, age = r407, marital = r404, birth2y = r1403,
               place = r1404a, attendant = r1404b)]
rm(a1, a2, art, b1, b2); invisible(gc())

d <- rbind(d25, d26)
d[, dom := sex == 2 & age >= 15 & age <= 49 & marital != 1 & birth2y %in% 1 & !is.na(place)]
d[, y := fifelse(year == 2025L, as.integer(place %in% 6:8), as.integer(place %in% 7:9))]
d[, y_att := as.integer(attendant %in% 1:4)]
d[, str_id := paste(year, kab, strata)]
d[, psu_id := paste(year, psu)]
stopifnot(d[dom == TRUE, !anyNA(y)])

# --- 2. Code-mapping check (T1a) ------------------------------------------------
# Weighted distribution of the place codes among the universe, by year. Under the mapping,
# the 2026 codes 7-9 should carry roughly the share that the 2025 codes 6-8 carried, and the
# remaining codes should line up after a shift of one from the inserted category onwards.
cd <- d[dom == TRUE, .(n = .N, w = sum(w)), by = .(year, place)][, share := w / sum(w), by = year]
cd <- dcast(cd, place ~ year, value.var = c("n", "share"), fill = 0)
fwrite(cd, file.path(tab, "T1a_place_codes_by_year.csv"))
print(cd)
# Attendant x place cross-check: in both years, almost all births in the not-a-facility codes
# should be home births, and births at the facility codes should have a skilled attendant.
xa <- d[dom == TRUE, .(skilled = weighted.mean(y_att, w), n = .N), by = .(year, place)][order(year, place)]
fwrite(xa, file.path(tab, "T1a2_skilled_by_place_code.csv"))
print(xa)

# --- 3. Direct estimates per district and year --------------------------------
des <- svydesign(ids = ~psu_id, strata = ~str_id, weights = ~w, data = d, nest = TRUE)
des <- subset(des, dom)
est <- svyby(~y, ~year + kab, des, svymean, vartype = "var", keep.var = TRUE)
dir <- data.table(year = as.integer(as.character(est$year)), kab = est$kab, p_hat = est$y, v_hat = est$var)
smp <- d[dom == TRUE, .(prov = prov[1], n = .N, n_cases = sum(y), n_psu = uniqueN(psu_id),
                        w_sum = sum(w), kish = .N * sum(w^2) / sum(w)^2, urban_share = weighted.mean(urban, w)),
         by = .(year, kab)]
dir <- merge(smp, dir, by = c("year", "kab"))
# districts present in the sample frame but with no woman in the universe
all_kab <- d[, .(prov = prov[1]), by = .(year, kab)]
miss <- all_kab[!dir, on = c("year", "kab")]
print(miss)

nat <- svyby(~y, ~year, des, svymean)
prv <- as.data.table(svyby(~y, ~year + prov, des, svymean, vartype = "var"))
setnames(prv, c("year", "prov", "p_prov", "v_prov"))
prv[, year := as.integer(as.character(year))]
fwrite(prv, file.path(tab, "T1e_province_direct.csv"))

region_of <- function(prov) fcase(prov < "20", "Sumatera", prov < "40", "Jawa",
                                  prov < "60", "Bali-Nusa Tenggara", prov < "70", "Kalimantan",
                                  prov < "80", "Sulawesi", prov < "90", "Maluku", default = "Papua")
dir[, region := region_of(prov)]
dir[, `:=`(se = sqrt(v_hat), rse = fifelse(p_hat > 0, 100 * sqrt(v_hat) / p_hat, NA_real_),
           deff_area = fifelse(p_hat > 0 & p_hat < 1, v_hat / (p_hat * (1 - p_hat) / n), NA_real_))]

# --- 4. Effective sample sizes ---------------------------------------------------
# n_eff = n / deff with deff pooled within island region and year over districts with
# 0 < p < 1 (fastsae::effective_trials, method = "pooled"), so it is defined for zeros too.
dir[, grp := paste(year, region)]
et <- effective_trials(y = dir$p_hat, vardir = dir$v_hat, n = dir$n, group = dir$grp, method = "pooled")
dir[, `:=`(deff_pool = et$deff, deff_source = et$deff_source, neff = et$trials)]
dir[, cases := p_hat * neff]
dir[, grp := NULL]
setorder(dir, year, kab)
setcolorder(dir, c("year", "region", "prov", "kab"))
saveRDS(dir, file.path(root, "data_work/direct_kab_2025_2026.rds"))
fwrite(dir, file.path(tab, "T1_direct_kab.csv"))

# --- 5. Summaries ----------------------------------------------------------------
summ <- dir[, .(districts = .N, zero = sum(p_hat == 0), one = sum(p_hat == 1),
                n_median = as.numeric(median(n)), n_min = min(n), n_lt20 = sum(n < 20),
                rse_le25 = sum(rse <= 25, na.rm = TRUE), rse_25_50 = sum(rse > 25 & rse <= 50, na.rm = TRUE),
                rse_gt50 = sum(rse > 50, na.rm = TRUE), neff_median = median(neff),
                deff_median_area = median(deff_area, na.rm = TRUE)), by = year]
summ <- merge(summ, data.table(year = as.integer(as.character(nat$year)), national_p = nat$y, national_se = SE(nat)),
              by = "year")
summ[, universe_n := d[dom == TRUE, .N, by = year][order(year)]$N]
fwrite(summ, file.path(tab, "T1b_direct_summary.csv"))
print(summ)
reg <- dir[, .(districts = .N, zero = sum(p_hat == 0), deff_pool = deff_pool[1], neff_median = median(neff)),
           by = .(year, region)][order(year, region)]
fwrite(reg, file.path(tab, "T1c_region_deff.csv"))
print(reg)
# Year-to-year stability of district direct estimates
wide <- dcast(dir, kab ~ year, value.var = c("p_hat", "n"))
cat("cor(p2025, p2026) =", cor(wide$p_hat_2025, wide$p_hat_2026, use = "complete.obs"),
    "; zero in both years:", sum(wide$p_hat_2025 == 0 & wide$p_hat_2026 == 0, na.rm = TRUE), "\n")
# Expected number of sampling zeros if every district had its region rate (cf. extreme-poverty paper)
pr_reg <- dir[, .(p_reg = sum(p_hat * w_sum) / sum(w_sum)), by = .(year, region)]
ez <- merge(dir, pr_reg, by = c("year", "region"))[, .(expected_zero_neff = sum((1 - p_reg)^neff),
                                                       observed_zero = sum(p_hat == 0)), by = year]
fwrite(ez, file.path(tab, "T1d_expected_zeros.csv"))
print(ez)
