# FLUXNET nighttime energy balance closure

Analysis code for the manuscript with the working title:

**Conservative Bowen ratio preservation closure correction considering nighttime imbalance**

## Purpose

This project will develop and evaluate an alternative Bowen ratio energy balance closure correction that accounts for nighttime energy imbalance using FLUXNET observations. The analysis is intended to support a letter manuscript for Geophysical Research Letters (GRL).

All analysis code will be written in R, with English comments and documentation, and organized for readability and public release. Method definitions, quality-control criteria, required packages, and reproducible analysis steps will be documented as scripts are added.

## Project status

Scripts 1-3 prepare metadata and energy-balance statistics. Scripts 4-7 produce Figures 1-3 and the mean diurnal-cycle dataset. Script 8 evaluates soil heat flux sensitivity, and scripts 9 and 9.1 produce Figure 4 and Figure 4b. Snow/ice sites are excluded throughout; see the workflow below.

## Data

Download the required FLUXNET data from [the FLUXNET data portal](https://data.fluxnet.org/data/) and extract the downloaded archives into a local directory. Data access, use, and citation must follow the requirements of the selected data products.

The extracted data can be stored outside this repository. Set `data_dir` near the top of the script, or set the `FLUXNET_DATA_DIR` environment variable, to point the analysis to your extracted data.

For the initial local setup, the extracted data directory is:

```text
D:/FLUXNET_DATA_20261130/extracted
```

This path is an example for the current workstation, not a required location for other users. Raw FLUXNET data are not included in this repository. The selected products, sites, time periods, and variable requirements will be documented when the analysis workflow is added.

## Getting started

1. Install R and RStudio.
2. Download and extract the required FLUXNET data into a local directory.
3. Open `FLUXNET_EBC_nighttime_method.Rproj` in RStudio.
4. Configure the extracted-data path and run `source("R/1_site_meta_data.r")` from the project root.

The project opens without restoring a saved R workspace and does not save the workspace on exit. Analysis scripts and generated results will be stored within this project; raw input data will remain in the separately configured data directory.

## Reproducibility

As the workflow develops, this README will be updated with package requirements, script execution order, method details, output locations, and software/session information needed to reproduce the manuscript results.

## Site metadata

`R/1_site_meta_data.r` uses base R only. It recursively finds CSV files containing `FLUXNET_BIF_` in their names (excluding `BIFVARINFO`) and reads them one at a time. Finish extracting the data before running the script so that the input inventory is stable.

The table has one row per `site_id` and the following BIF metadata columns, using the original variable names:

- `IGBP`
- `CLIMATE_KOEPPEN`
- `COUNTRY`
- `LOCATION_ELEV`
- `LOCATION_LAT`
- `LOCATION_LONG`
- `FLUX_MEASUREMENTS_DATE_END`
- `FLUX_MEASUREMENTS_DATE_START`

Outputs are saved under `results/metadata/` when the script runs:

- `site_metadata.csv`: the site-level table; missing values are blank.
- `site_metadata.rds`: the same table with R column types preserved.
- `site_metadata_records.csv`: selected source records, including group identifiers and source file paths, for review.
- `site_metadata_issues.csv`: missing values, multiple categories, conflicting locations, and date-format/precision issues.

Identical records are collapsed when constructing the table, including records from multiple files for the same site. Distinct categorical values are joined with `; `. Location columns are numeric; conflicting or nonnumeric values are set to `NA` and recorded for review, rather than selecting a location arbitrarily.

The start date is the earliest reported start and the end date is the latest reported end across all `FLUX_MEASUREMENTS` groups. These dates describe the reported measurement envelope, not continuous data availability, the downloaded product period, or the common valid period for energy fluxes. Missing end dates do not establish that measurements have stopped. Timestamps remain character strings at their original precision; no time zone is imposed. Partial dates are ordered by their reported components, with zeros appended only for comparison. This ordering does not resolve uncertainty within a partially specified date. Use the RDS output when reading the table back into R to preserve these types.

Rerunning the script replaces the generated outputs. Raw input files are never modified.

### Daily variable availability and site selection

The script also reads the headers of all `FLUXMET_DD_` CSV files. It matches each daily file to the BIF metadata by the site ID in its filename and adds these columns to `site_metadata`:

- `has_NETRAD`, `has_G_F_MDS`, `has_LE_F_MDS`, `has_H_F_MDS`: logical flags indicating whether the exact column name occurs in at least one daily file for the site.
- `n_FLUXMET_DD_files`: the number of matching daily files; zero means no daily file was found, and all availability flags are false.
- `selected_for_analysis`: true when at least one daily file contains all four required variables together: `NETRAD`, `G_F_MDS`, `LE_F_MDS`, and `H_F_MDS`. Snow/ice sites (IGBP `SNO` or `SNW`) are excluded from selection.

Additional outputs under `results/metadata/`:

- `meta_selected_sites.csv` and `meta_selected_sites.rds`: complete metadata rows for selected sites only.
- `daily_file_metadata.csv`: variable-presence flags and source paths for each daily file, allowing multiple files or versions to be reviewed.

This screening checks column existence only. A present column containing only missing values still counts as present. Valid-data coverage and quality-control screening are not performed at this stage. Sites without matching daily files are excluded; daily files without corresponding BIF site metadata are reported in `site_metadata_issues.csv` and omitted from the site tables.

## Observed-only energy balance statistics

Install `data.table` once (`install.packages("data.table")`), then run the scripts in order from the RStudio project root:

```r
source("R/1_site_meta_data.r")
source("R/2_site_energy_balance.r")
```

`R/2_site_energy_balance.r` reads `results/metadata/meta_selected_sites.rds`, retains sites with `has_G_F_MDS == TRUE`, and processes their `FLUXMET_HH_` files one site at a time. Only the required columns are loaded. Input paths, output paths, and the nighttime threshold are defined near the top of the script.

### Observation filter and site statistics

An observation contributes only when `NETRAD`, `G_F_MDS`, `LE_F_MDS`, and `H_F_MDS` are all finite and the three MDS quality flags (`G_F_MDS_QC`, `LE_F_MDS_QC`, `H_F_MDS_QC`) equal zero. Zero means measured, while 1-3 represent gap filling in the supplied HH variable metadata. Missing QC values fail the filter. Values of `-9999` are treated as missing. The analysis uses uncorrected `LE_F_MDS` and `H_F_MDS`, not `LE_CORR` or `H_CORR`.

`NETRAD` is the supplied net-radiation series. Its HH quality flag is undefined in the standard FLUXNET product, so a fictitious `NETRAD_QC == 0` rule is not imposed. Finite NETRAD values are used; provider-side preprocessing cannot be distinguished using these product flags. See the [FLUXNET variable definitions](https://fluxnet.org/wp-content/uploads/variable_codes_FULLSET_20160711.pdf).

Each site has three rows: `all`, `day`, and `night`. Night is `SW_IN_POT < 50 W m-2`; day is `SW_IN_POT >= 50 W m-2`. Observed energy records lacking finite `SW_IN_POT` contribute to `all` only, and their count is reported in `n_observed_missing_SW_IN_POT` (repeated across the site's three rows).

All quantities within a row use exactly the same simultaneous observed records:

- `n`: number of valid 30-minute observations in that period.
- `energy_balance_ratio`: `sum(LE + H) / sum(Rn - G)`; dimensionless.
- `imbalance_W_m2`: `mean(Rn - G) - mean(LE + H)`.
- `mean_LE_plus_H_W_m2` and `mean_Rn_minus_G_W_m2`: mean turbulent flux and mean available energy.
- The corresponding sums, `weight_sqrt_n`, and ratio status are retained for checking calculations. Sums are sums of flux-density samples, not integrated energy.

No observations yields `n = 0` and missing statistics. Zero or numerically cancelled available-energy sums yield missing EBR with a diagnostic status, while the means and imbalance remain available. Negative values, including nighttime available energy, are not filtered out. No minimum sample count, positive-energy filter, or outlier filter is applied. Small nonzero denominators can produce large ratios.

### IGBP summaries and sample-size weighting

Within each IGBP class and period, each site statistic is aggregated as `sum(sqrt(n_i) * statistic_i) / sum(sqrt(n_i))`. Here `n_i` is that site's valid paired 30-minute count for the corresponding period. This adapts the station sample-size weighting in Volk et al. (2024) to this HH energy-balance analysis:

Volk, J. M., et al. (2024). *Assessing the accuracy of OpenET satellite-based evapotranspiration data to support water resource and land management applications*. Nature Water, 2, 193-205. [doi:10.1038/s44221-023-00181-7](https://doi.org/10.1038/s44221-023-00181-7).

The IGBP EBR is a weighted mean of site EBRs, not a pooled ratio or the ratio of weighted energy means. Weights are renormalized over finite values separately for each statistic; contributing site counts and weight sums are reported. Sites with missing, multiple, or unrecognized IGBP codes are retained in the site table but omitted from IGBP aggregates. Sites with zero valid observations do not contribute to the aggregates.

### Outputs and input checks

Files are written under `results/energy_balance/`:

- `site_energy_balance.csv` and `.rds`: site-level all/day/night statistics.
- `igbp_energy_balance.csv` and `.rds`: weighted summaries by IGBP class and period.
- `energy_balance_site_audit.csv`: input file paths, processing status, and exclusion reasons.
- `session_info.txt`: R and package versions.

The script requires 30-minute timestamp intervals. Multiple files for a site are combined; exact duplicates in the analysis columns are removed. Conflicting records at the same timestamp exclude the site until file versions are resolved. Missing HH files, missing required columns/QC flags, malformed data, and non-30-minute intervals are recorded in the audit rather than silently treated as observed data. Sites with successful reads but zero observed pairs remain in the site table. If every site fails, only the audit is updated and the script stops; any statistics files from a previous run must not be interpreted as new results.

For a small inspection run, the function `run_energy_balance()` accepts an optional `site_ids` vector; its default is all selected sites with G. Generated results are replaced on rerun. The script does not modify raw FLUXNET files or apply the proposed closure correction.

## Combined land-cover summaries (script 2.1)

Run `source("R/2.1_land_cover_energy_balance.r")` after script 2. It reads `results/energy_balance/site_energy_balance.csv` and directly weights site-level statistics by `sqrt(n)` within each group and each `all`, `day`, or `night` period. It does not average the precomputed IGBP means.

| Land-cover group | IGBP classes |
| --- | --- |
| Croplands | CRO, CVM |
| Grasslands | GRA |
| Wetlands | WET |
| Broadleaf/Mixed forests | DBF, EBF, MF |
| Needleleaf forests | DNF, ENF |
| Shrublands/Savanna | BSV, OSH, CSH, SAV, WSA |

This is a study-specific grouping. Snow/ice sites are excluded. Barren/sparse vegetation is included with shrublands/savanna by design. These combinations should be justified when interpreting the manuscript results. See [IGBP definitions](https://ameriflux.lbl.gov/data/badm/badm-standards/IGBP).

The script creates three CSV files in `results/energy_balance/`:

- `land_cover_energy_balance.csv`: 18 rows (six groups by three periods), including weighted EBR, imbalance, mean LE+H, mean Rn-G, observation/site counts, and per-statistic weight sums. Empty groups have zero counts and missing statistics.
- `land_cover_mapping.csv`: the explicit IGBP-to-group mapping.
- `land_cover_excluded_rows.csv`: missing/multiple/unmapped IGBP classes and rows with no observed pairs. URB and WAT are not mapped. Multiple IGBP labels are not reassigned even if their component classes could fall within the same broad group, consistent with script 2.

Weights are renormalized over finite values separately for each statistic. The EBR summary is a weighted mean of site EBRs, not a ratio of the weighted energy means. No additional outlier filter is applied. The script uses base R and replaces its three output CSVs on rerun.


## Current script order and figures

Run from the RStudio project root. The shared `R/site_selection_helpers.r` is loaded automatically.

| Script | Purpose / primary output |
| --- | --- |
| `R/1_site_meta_data.r` | Metadata and selected sites; require NETRAD, G_F_MDS, LE_F_MDS, H_F_MDS; exclude SNO/SNW |
| `R/2_site_energy_balance.r` | Site and IGBP energy-balance summaries |
| `R/2.1_land_cover_energy_balance.r` | Six combined land-cover summaries, with Wetlands = WET only |
| `R/3_daily_nighttime_constrained_ebr.r` | Daily EBR and corrected LE; `D:/EBC_study_data/daily_energy_balance.csv` |
| `R/4_figure_1.r` | Figure 1: raw daily EBR scatterplot and bounded site-mean EBR summaries |
| `R/5_mean_diurnal_cycle.r` | LE/H corrections and Rn/G mean diurnal cycles; `D:/EBC_study_data/mean_diurnal_cycle.csv` |
| `R/6_figure_2.r` | Figure 2: four Rn-G versus LE+H panels, origin-constrained regressions and mean AE-TE |
| `R/7_figure_3.r` | Figure 3: land-cover LE bars, including ONEFlux-HH and ONEFlux-DD, with secondary ET axis |
| `R/8_G_sensitivity.r` | Six HH LE corrections for sites with at least 30 valid daily EBR values and all-period EBR in [0.95, 1.05]; `D:/EBC_study_data/G_sensitivity_HH.csv` |
| `R/9_figure_4.r` | Figure 4: original versus corrected daily LE, six panels; also exports daily means |
| `R/9.1_figure_4b.r` | Figure 4b: original versus corrected site-mean daily LE, with secondary ET axes |

Figure outputs and summary CSVs are saved in `results/figures/` using the current Figure_1, Figure_2, Figure_3, Figure_4, and Figure_4b numbering. Figure 3 joins FLUXMET_DD LE_CORR by site/date, saving `daily_energy_balance_with_OFC_DD.csv` and `Figure_3_DD_join_audit.csv` under `D:/EBC_study_data`. Five-method bars use common finite dates and sqrt(number of paired days) site weights.

### Snow/ice exclusion

The exclusion recognizes the standard IGBP code `SNO` and the alias `SNW`, case-insensitively, including mixed labels such as `WET; SNO`. Script 1 retains these sites in the all-site metadata with `excluded_snow_ice = TRUE` and `selected_for_analysis = FALSE`, so exclusion remains auditable. They are not included in `meta_selected_sites`.

Every subsequent analysis/figure reapplies the exclusion, including when reading older saved result CSVs. Figures without an IGBP column use `results/metadata/site_metadata.rds` (all sites) to identify snow sites; missing site metadata is an error rather than silently admitting a potentially excluded site. Wetlands includes only WET. The daily and diurnal scripts share the same day-selection and correction functions; script 5 loads script 3 without running its daily-output workflow.

### Figure 1 raw daily ratios and bounded site means

Panel A uses raw finite paired EBR values without clamping. `coord_cartesian(xlim = c(0, 2), ylim = c(0, 2))` shows only that region without filtering observations. It retains the 1:1 line and has no regression or statistical annotations.

Panels B and C use a separate copy of the daily pairs, clipping both EBRs to [0.3, 1.7] before calculating each site's arithmetic means. Panel B displays those site means, a 1:1 line, and vertical/horizontal lines at the unweighted means of the site x/y means, with numeric labels. There is no regression.

Panel C shows the weighted arithmetic mean of these site means within each land-cover group, with site weight `sqrt(n_days)` based on valid paired daily observations. The orange series remains `Nighttime-adjusted daytime EBR`. Snow/ice exclusion remains in effect. The raw source CSV and panel A data are not modified.

The script saves `Figure_1_site_means.csv`, `Figure_1_land_cover_means.csv`, `Figure_1_reference_means.csv`, and `Figure_1_unmapped_sites.csv`. Old `Figure_1_site_medians.csv` files are not updated. The correction methods in scripts 3 and 5 are unchanged.

These revisions change scripts only. Existing CSVs and images are not renamed, deleted, or regenerated. Rerun upstream analyses to refresh snow-free datasets, then rerun the figure scripts to replace images and summary tables with the current numbering. Old output files may remain and should not be interpreted as newly generated results.

### Figure 2 minimum sample count

`R/6_figure_2.r` joins `mean_diurnal_cycle_counts.csv` by site and time. A plotted point requires at least 100 contributing values for each of Rn, G, and that panel's LE and H series. These are marginal per-variable counts, not a guarantee of 100 common dates across variables. The threshold is inclusive and editable via `minimum_count`. Regression and mean differences use only retained points. The axes are AE = Rn-G and TE = LE+H (W m-2). Annotations report `AE-TE = mean(AE - TE)`, with positive values indicating underclosure. Light-gray x=0 and y=0 reference lines accompany the 1:1 and origin-constrained regression lines.

## Soil heat flux sensitivity (script 8)

Run after scripts 2 and 3. Script 8 requires `data.table` and loads script 3's shared methods without running its daily-output workflow. It reads `D:/EBC_study_data/daily_energy_balance.csv` and `results/energy_balance/site_energy_balance.csv`. A site must have at least **30 days with finite raw daytime EBR** (`minimum_valid_days <- 30L`) and a finite `all`-period `energy_balance_ratio` in **[0.95, 1.05]**, inclusive. Snow/ice sites remain excluded. This 30-day criterion is separate from Figure 2's 100-value threshold.

The script reads each selected site's HH files and uses only dates with finite EBR in the daily dataset. It rechecks script 3's daily eligibility: a complete 48-interval day, finite Rn and G, observed G under the shared default, observed daytime LE/H, and nighttime LE/H with QC 0 or 1. Day is `SW_IN_POT > 50 W m-2`; night is `<= 50`. If fewer than 30 eligible dates remain after the HH recheck, the site is omitted and logged.

Three soil heat flux scenarios use the same eligible dates: original `G`, `G_reduced = 0.5 * G`, and `G_non = 0`. For each scenario, both the daytime available energy and nighttime `Sn = sum(Rn - G - LE - H)` are recalculated. M2013 uses daytime EBR; this study uses the nighttime-constrained daytime EBR with denominator `sum(Rn - G)_day + Sn`. Finite ratios are bounded to [0.3, 1.7] before inversion, following script 3. Only daytime LE is multiplied by the correction factor; nighttime LE is unchanged. An undefined ratio gives missing corrected LE for that method/scenario for the whole day.

Outputs are written outside the repository under `D:/EBC_study_data/`:

- `G_sensitivity_HH.csv`: concatenated HH rows with `site_id`, `timestamp` (local-standard-time `TIMESTAMP_START`, YYYYMMDDhhmm), original `LE_MDS_F`, and six corrected columns: `LE_CORR_this_study_G`, `LE_CORR_this_study_G_reduced`, `LE_CORR_this_study_G_non`, `LE_CORR_M2013_G`, `LE_CORR_M2013_G_reduced`, and `LE_CORR_M2013_G_non`. LE units are W m-2.
- `G_sensitivity_site_selection.csv`: candidate-site day counts, all-period EBR, and selection flags.
- `G_sensitivity_site_audit.csv`: HH processing status, date counts, input paths, and exclusions.
- `G_sensitivity_daily_diagnostics.csv`: daily correction diagnostics for each G scenario.

## Daily and site-mean sensitivity figures (scripts 9 and 9.1)

Install `data.table`, `ggplot2`, and `cowplot`, then run from the project root in this order:

```r
source("R/8_G_sensitivity.r")
source("R/9_figure_4.r")
source("R/9.1_figure_4b.r")
```

### Figure 4: one point per site-day

Script 9 reads `G_sensitivity_HH.csv` and computes arithmetic daily means by site and start date. A daily mean requires all 48 expected half-hourly timestamps and finite values for all 48 intervals of that variable; incomplete days are not averaged with missing values removed. Each panel uses finite paired original and corrected daily means, so coverage can differ among panels.

The x-axis is original daily LE and the y-axis is corrected daily LE (W m-2). The top row shows this study and the bottom row M2013; columns show original G, halved G, and zero G. Each panel includes a 1:1 line and an equally weighted, zero-intercept regression (`y = a*x`). Annotations show the corresponding equation, `Bias = mean(corrected - original)`, RMSD, and the number of site-days. R-squared is not reported.

Outputs under `results/figures/` are `Figure_4.png`, `Figure_4.pdf`, `Figure_4_statistics.csv`, and `Figure_4_daily_means.csv`. The daily-means CSV is the input to script 9.1.

### Figure 4b: one point per site

Script 9.1 averages paired daily means within each site, using the same dates for original and corrected LE within each panel. The six-panel layout and zero-intercept regression are the same as Figure 4. Each site has equal weight in regression, bias, and RMSD; no sample-size weighting is applied. The annotation reports the number of sites instead of site-days, and R-squared is not reported.

The primary axes show mean daily LE (W m-2). Secondary top x and right y axes show equivalent ET (mm day-1), using `ET = LE * 86400 / 2.45e6` with a fixed latent heat of vaporization of 2.45 MJ kg-1. The conversion constant is editable near the top of script 9.1.

Outputs under `results/figures/` are `Figure_4b.png`, `Figure_4b.pdf`, `Figure_4b_statistics.csv`, and `Figure_4b_site_means.csv`. The site-means table includes each site's paired-day count, method, G scenario, and LE/ET means. Both figure scripts reapply snow/ice exclusion. Updating these scripts or this documentation does not regenerate existing results; run scripts 8, 9, and 9.1 to apply the current 30-day selection to the figures.
