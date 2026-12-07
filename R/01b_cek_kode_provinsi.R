# Check of the 2026 place-of-birth mapping by province: weighted share of each place code among
# the universe, 2025 vs 2026, for the provinces with the largest change in the direct estimate.
# A provincial drop concentrated in one code would point to a coding change rather than a real one.
suppressMessages({ library(data.table); library(haven); library(foreign) })
root <- Sys.getenv("PF_ROOT", "."); ds <- Sys.getenv("BPS_DATA")  # BPS microdata folder (not distributed)
tmp <- file.path(tempdir(), "kor25"); dir.create(tmp, showWarnings = FALSE)
for (f in c("KOR25IND_SM_HN_1", "KOR25IND_SM_HN_2", "KOR25RT_SM_HN"))
  if (!file.exists(file.path(tmp, paste0(f, ".dbf"))))
    system2("unrar", c("x", "-o+", "-inul", shQuote(file.path(ds, "KOR_SM_HN_2025", paste0(f, ".rar"))), shQuote(tmp)))
rdbf <- function(f, v) as.data.table(read.dbf(file.path(tmp, paste0(f, ".dbf")), as.is = TRUE))[, ..v]
a1 <- rdbf("KOR25IND_SM_HN_1", c("URUT", "R401", "R404", "R405", "R407", "FWT"))
a2 <- rdbf("KOR25IND_SM_HN_2", c("URUT", "R401", "R1403", "R1404A", "R1404B"))
art <- rdbf("KOR25RT_SM_HN", c("URUT", "R101"))
d25 <- art[a2[a1, on = c("URUT", "R401")], on = "URUT"][
  R405 == 2 & R407 >= 15 & R407 <= 49 & R404 != 1 & R1403 == 1 & R1404A > 0,
  .(year = 2025L, prov = sprintf("%02d", R101), w = FWT, place = R1404A, skilled = R1404B %in% 1:4)]
b1 <- as.data.table(zap_labels(read_sav(file.path(ds, "KOR26IND/KOR26IND_1.sav"),
  col_select = c(urut, r401, r101, r404, r405, r407, fwt))))
b2 <- as.data.table(zap_labels(read_sav(file.path(ds, "KOR26IND/KOR26IND_2.sav"), col_select = c(urut, r401, r1403, r1404a, r1404b))))
d26 <- b2[b1, on = c("urut", "r401")][r405 == 2 & r407 >= 15 & r407 <= 49 & r404 != 1 & r1403 %in% 1 & !is.na(r1404a),
  .(year = 2026L, prov = sprintf("%02d", as.integer(r101)), w = fwt, place = r1404a - 1L, skilled = r1404b %in% 1:4)]
# 2026 codes are shifted to the 2025 numbering (2026 codes 1-2 both become 0 = 2025 code 1)
d26[place == 0, place := 1L]
d <- rbind(d25, d26)
sh <- d[, .(w = sum(w), n = .N), by = .(year, prov, place)][, share := w / sum(w), by = .(year, prov)]
wide <- dcast(sh, prov + place ~ year, value.var = c("share", "n"), fill = 0)
out <- wide[prov %in% c("52", "53", "18", "51", "31", "34", "32", "94")]
out[, `:=`(share_2025 = round(100 * share_2025, 1), share_2026 = round(100 * share_2026, 1))]
fwrite(out, file.path(root, "output/tab/T1f_place_codes_selected_provinces.csv"))
print(out[place >= 5], nrows = 100)
# skilled attendance among births in code 6 (2025) / 7 (2026) in NTB
print(d[prov == "52" & place %in% 5:8, .(n = .N, skilled = weighted.mean(skilled, w)), by = .(year, place)][order(place, year)])
