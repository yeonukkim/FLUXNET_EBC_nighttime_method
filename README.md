# Accounting for Nighttime Imbalance in Eddy Covariance Energy Balance Closure Correction

R workflow for the GRL manuscript using data obtained through FLUXNET Shuttle. It builds the common analysis cohort, Table 1, and Figures 1–5. Figures are exported **only as PNG**, using the existing plot settings. Raw network data are not distributed here; follow the source networks' data-use and citation requirements.

## Quick start

Open `FLUXNET_EBC_nighttime_method.Rproj`. Run from the repository root with R and these packages:

```r
install.packages(c("data.table", "ggplot2", "cowplot")) # Once

# Set these for your computer; the values below are the workstation defaults.
Sys.setenv(
  FLUXNET_DATA_DIR = "D:/FLUXNET_DATA_20261130/extracted",
  EBC_DATA_DIR = "D:/EBC_study_data"
)

source("R/run_all.r")
```

The input directory must contain extracted BIF, FLUXMET_DD, and FLUXMET_HH CSV files with their original FLUXNET filenames. Files are discovered recursively. Use the same downloaded dataset/version for reproducibility. The full run reads HH data several times and can take substantial time. It overwrites generated outputs, leaves raw inputs untouched, and stops if a required dependency or cohort check fails.

For command-line execution from the repository root, use `Rscript R/run_all.r` with the same environment variables. Large daily and diurnal datasets go to `EBC_DATA_DIR`, outside this repository. No automatic package installation or network download occurs.

## Numbered execution order

The numbered files can also be sourced individually in the order below. `run_all.r` runs exactly this sequence in separate R environments, followed by the verification script. The common-site definition is prepared before any downstream table or figure; Figure 3 no longer creates this dependency itself.

| Step | R script | Purpose |
| --- | --- | --- |
| 01 | `01_site_meta_data.r` | BIF metadata, DD variable availability, candidate sites |
| 02 | `02_daily_nighttime_constrained_ebr.r` | Candidate daily EBRs and LE corrections |
| 03 | `03_common_site_cohort.r` | Join ONEFlux-DD LE and publish the five-product common cohort |
| 04 | `04_site_energy_balance.r` | Observed HH energy-balance statistics by site/IGBP |
| 05 | `05_land_cover_energy_balance.r` | Land-cover aggregation and Table 1 |
| 06 | `06_figure_1.r` | Figure 1: daytime and nighttime-adjusted EBR |
| 07 | `07_mean_diurnal_cycle.r` | Mean diurnal LE/H, Rn/G, and contributing counts |
| 08 | `08_figure_2.r` | Figure 2: mean diurnal AE versus TE |
| 09 | `09_figure_3.r` | Figure 3: five LE products by land cover |
| 10 | `10_figure_4.r` | Figure 4: site-mean LE at near-closed sites |
| 11 | `11_G_sensitivity_daily.r` | Daily corrections under G, 0.5G, and zero G |
| 12 | `12_figure_5.r` | Figure 5: signed correction magnitude by method/G scenario |

`site_selection_helpers.r` provides shared site-selection rules. `verify_manuscript_results.r` checks site identity, land-cover counts, and Figure 2/4 thresholds and writes `results/manuscript_sample_counts.csv`. The full runner also records `results/session_info.txt`.

To recreate only Table 1 and the figures from **unchanged, already prepared** inputs:

```r
source("R/render_figures.r")
```

This requires completed steps 01–05, 07, and 11. It does not update the cohort, daily corrections, DD join, or diurnal cycles. Use the full workflow after changing raw inputs, QC, or correction methods. The historical `refresh_existing_results.r` migration script has been retired.

## Site selection and land cover

Candidates must have NETRAD, G_F_MDS, LE_F_MDS, and H_F_MDS together in at least one DD file header. Column availability does not itself demonstrate valid observations. For multiple IGBP codes, use the first semicolon-separated code after trimming whitespace and converting to uppercase; preserve the combined label as `IGBP_reported`. First refers to the serialized metadata label, not temporal precedence among BIF records. Sites whose selected code is SNO or SNW are excluded.

Step 03 requires at least one common date with finite original LE, this-study LE, M2013 LE, ONEFlux-HH LE, and ONEFlux-DD LE. It writes `results/metadata/meta_analysis_sites.csv` and `.rds`, including `n_common_LE_days`. The cohort size is derived from the inputs, never forced to 501. Table 1 and Figures 1, 3, and 5 require every common site to contribute. Figures 2 and 4 apply additional eligibility criteria. Shared sites do not mean identical dates across analyses.

| Land-cover group | First IGBP code |
| --- | --- |
| Croplands | CRO, CVM |
| Grasslands | GRA |
| Wetlands | WET |
| Broadleaf/Mixed forests | DBF, EBF, MF |
| Needleleaf forests | DNF, ENF |
| Shrublands/Savanna | BSV, OSH, CSH, SAV, WSA |

Unmapped codes are reported explicitly; common-cohort land-cover figures stop if sites would be silently lost.

## Calculations and quality screening

### Observed energy balance and Table 1

Step 04 uses simultaneous finite NETRAD, G_F_MDS, LE_F_MDS, and H_F_MDS, with G/LE/H MDS QC flags equal to 0. NETRAD is checked for availability without an additional QC flag. For this observed-record analysis, night is `SW_IN_POT < 50 W m-2`, day is `>= 50`; all-period statistics also include valid energy records lacking SW_IN_POT.

For each site/period, `EBR = sum(LE + H) / sum(Rn - G)` and imbalance is `mean(Rn - G) - mean(LE + H)`. Step 05 weights site statistics by `sqrt(n)`, with n the number of paired HH observations in that period, adapting [Volk et al. (2024)](https://doi.org/10.1038/s44221-023-00181-7). Table 1 reports nighttime TE, AE, and AE−TE in W m-2 by land cover.

### Daily correction and diurnal cycles

Step 02 requires all 48 half-hourly local-standard-time records, finite Rn/G and SW_IN_POT, observed G throughout the day (QC 0), observed daytime LE/H (QC 0), and observed or high-quality gap-filled nighttime LE/H (QC 0 or 1). For daily correction, day is `SW_IN_POT > 50`, night is `<= 50`, and both must occur. No additional u* filtering is applied. The threshold-equality convention differs from step 04 and is retained from the analysis.

```
EBR = sum(LE + H)_day / sum(Rn - G)_day
Sn = sum(Rn - G - LE - H)_night
Sd = -Sn
adjusted EBR = sum(LE + H)_day / (sum(Rn - G)_day + Sn)
```

These equal-duration sample sums are proportional to integrated energy (multiply by 1800 s for J m-2). Both finite EBRs are bounded to [0.3, 1.7] before inversion. Daytime LE/H are divided by the relevant bounded ratio; nighttime fluxes are unchanged. Undefined factors yield missing corrected outputs. Daily means cover the full 24 h. Raw EBRs remain unbounded in the daily CSV. ONEFlux-HH daily LE requires all 48 finite LE_CORR values.

Step 07 reuses these daily functions, producing 48 time bins per site for original/corrected LE and H, Rn, G, and per-variable contributing counts. ONEFlux LE/H each require their respective complete-day corrected records. Step 03 joins independently corrected DD LE_CORR by site/date; conflicting file versions are rejected rather than averaged.

### Figures

- **Figure 1:** panel A uses raw EBR pairs with display-only limits. Panels B/C bound daily ratios to [0.3, 1.7] before computing site means. Panel B shows unweighted mean reference lines, without regression. Panel C weights site means within land cover by `sqrt(n_days)`.
- **Figure 2:** original, this-study, M2013, and ONEFlux-HH mean diurnal AE (`Rn-G`) versus TE (`LE+H`). Each point needs at least 30 contributing values in each relevant Rn/G/LE/H series; these counts need not represent the same dates. Regression is through zero, with mean AE−TE and sample counts.
- **Figure 3:** original, this-study, M2013, ONEFlux-HH, and ONEFlux-DD LE on common finite dates. Site means receive `sqrt(n_days)` weights within land cover. The ET axis uses `LE * 86400 / 2.45e6` in mm day-1.
- **Figure 4:** sites with all-period observed EBR in [0.95, 1.05] and at least 30 common valid dates across the five LE products. Four panels compare original versus corrected site means, with equal site weights, origin-constrained regression, signed bias, RMSD, and ET axes.
- **Figure 5:** step 11 recomputes both methods for G, 0.5G, and zero G under the same original QC criteria. Dates require finite original LE and all six corrections. Step 12 computes signed daily `Delta LE = LE_CORR - LE_MDS_F`, averages within each site, and weights site means by `sqrt(n_days)`. One grouped bar panel compares This study and M2013; no absolute value, percent normalization, land-cover split, or additional minimum-day filter is applied. Every common site must contribute at least one paired day.

## Outputs

| Location | Contents |
| --- | --- |
| `results/metadata/` | Candidate/common site metadata and source audits |
| `results/energy_balance/` | Site/IGBP/land-cover statistics and `Table_1_nighttime.csv` |
| `results/figures/` | `Figure_1.png` through `Figure_5.png` and supporting summary CSVs |
| `results/manuscript_sample_counts.csv` | Verified analysis sample sizes |
| `EBC_DATA_DIR` | Daily energy balance, DD-joined data, diurnal cycles/counts, G sensitivity, and processing diagnostics |

PNG exports and small result tables can be committed with the code. Keep raw downloads and large intermediate datasets outside the repository. Generated figure PDFs and R session files are ignored. Changing code does not update results until the appropriate scripts are run.

## Reference run

The common-cohort results verified on 2026-12-03 used rebuilt BIF/DD metadata and unchanged cached site-local calculations. These are reference counts, not selection targets:

| Analysis | Sites | Contributing samples |
| --- | ---: | ---: |
| Common cohort | 501 | At least one shared five-product date |
| Table 1 | 501 | 16,490,069 observed nighttime HH records |
| Figure 1 | 501 | 222,005 paired site-days |
| Figure 2, each method | 390 | 18,720 site/time-bin means |
| Figure 3 | 501 | 221,692 common site-days |
| Figure 4 | 28 | 11,882 common site-days |
| Figure 5 | 501 | 221,994 common scenario site-days |

Land-cover site counts: 107 croplands, 98 grasslands, 50 wetlands, 88 broadleaf/mixed forests, 86 needleleaf forests, and 72 shrublands/savannas.
