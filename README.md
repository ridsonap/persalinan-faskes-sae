# Births outside health facilities in Indonesia's districts, 2025–2026

District-level (kabupaten/kota) estimates of the share of recent live births that did not take place
in a health facility, for all 514 districts of Indonesia in 2025 and 2026. The repository also holds
the covariates, the neighbourhood graph and the R code behind the article:

> Al Farizal P, R. (2026). Births outside health facilities in Indonesia's 514 districts, 2025–2026: a
> spatio-temporal small area model for survey proportions with many zero estimates. *Spatial and
> Spatio-temporal Epidemiology* (submitted).

## Indicator

The universe is ever-married women aged 15–49 whose last live birth took place in the two years
before the survey (BPS definition). A birth counts as *not in a health facility* if it took place at
home, in a village birth or health post (polindes/poskesdes), or elsewhere. Source: Susenas March
2025 and 2026, BPS-Statistics Indonesia.

## Files

| File | Content |
|---|---|
| `data/estimates_kab_2025_2026.csv` | One row per district and year (1,028 rows). `n`: sampled women in the universe. `est_*`, `sd_*`, `lo_*`, `hi_*`: estimate, standard error / posterior SD, and 95% interval bounds (proportions, 0–1) for the direct estimator (M0) and the spatio-temporal model (M3). The direct interval is the normal interval truncated to [0, 1]. District 9607 has no sample in 2026. |
| `data/covariates_kab.csv` | District covariates (one row per district) from the village censuses PODES 2024 and 2026 and the social-economic register DTSEN 2026, aggregated from villages with the number of families as weights. |
| `data/W_edges_queen_plus_links.csv` | Neighbourhood graph: queen contiguity of the 514 district polygons, with island districts and separate components linked to the nearest district. One row per undirected edge. |
| `R/01_estimasi_langsung.R` | Direct estimates, design variances and effective sample sizes. |
| `R/01b_cek_kode_provinsi.R` | Check of the 2026 place-of-birth coding by province. |
| `R/02_kovariat_W.R` | Covariates and spatial diagnostics. |
| `R/03_model.R` | Model selection and 10-fold cross-validation (INLA). |
| `R/04_model_jax.R` | Final spatio-temporal model (NumPyro NUTS) and comparison with INLA. |
| `R/05_output.R` | Model comparison, diagnostics, maps and the files in `data/`. |

District codes (`kab`) are the four-digit BPS codes (2 digits province, 2 digits district).

## Reproducing the analysis

The Susenas and PODES microdata and the DTSEN register are owned by BPS-Statistics Indonesia and
are **not** included. They can be requested from BPS (https://silastik.bps.go.id). With access, set

```sh
export PF_ROOT=/path/to/this/repository
export BPS_DATA=/path/to/bps/microdata
export GEO_DIR=/path/to/district/polygons   # W_kab.rds and geo_kab.rds
```

and run the scripts in order with `Rscript R/01_estimasi_langsung.R` etc. Models are fitted with the
R package [fastsae](https://github.com/ridsonap/fastsae) 1.0.0 (INLA and NumPyro engines). The final
model takes about 25 minutes on four CPU cores.

## Licence

Data (`data/`): CC BY 4.0. Code (`R/`): MIT. See `LICENSE`.

## Disclaimer

The model-based estimates are research results, not official statistics of BPS-Statistics
Indonesia. Map lines delineate study areas and do not necessarily depict accepted national
boundaries.
