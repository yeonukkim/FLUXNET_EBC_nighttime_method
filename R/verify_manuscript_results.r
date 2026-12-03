# Verify site identity and report actual sample sizes after run_all or refresh.
if (!requireNamespace("data.table", quietly = TRUE)) stop("Install data.table")
source(file.path("R", "site_selection_helpers.r"), local = TRUE)
cohort <- read_analysis_sites()
read_figure <- function(name) data.table::fread(file.path("results", "figures", name))
rows <- list(data.frame(analysis = "Common manuscript cohort", n_sites = nrow(cohort), n_samples = NA_real_))
stats <- data.table::fread(file.path("results", "energy_balance", "site_energy_balance.csv"))
for (period_name in c("all", "day", "night")) {
  assert_analysis_sites(stats[period == period_name & n > 0], paste("Observed", period_name))
}
table1 <- data.table::fread(file.path("results", "energy_balance", "Table_1_nighttime.csv"))
stopifnot(sum(table1$n_sites) == nrow(cohort))
rows[[length(rows)+1L]] <- data.frame(analysis = "Table 1", n_sites = sum(table1$n_sites),
                                    n_samples = sum(stats[period == "night", n]))
for (spec in list(c("Figure 1", "Figure_1_site_means.csv"),
                  c("Figure 3", "Figure_3_site_means.csv"),
                  c("Figure 5", "Figure_5_site_delta_LE_means.csv"))) {
  x <- read_figure(spec[2])
  assert_analysis_sites(x, spec[1])
  stopifnot(!anyDuplicated(x$site_id), all(x$n_days >= 1))
  rows[[length(rows)+1L]] <- data.frame(analysis = spec[1], n_sites = nrow(x), n_samples = sum(x$n_days))
}
group1 <- read_figure("Figure_1_land_cover_means.csv")
group3 <- unique(read_figure("Figure_3_land_cover_means.csv")[, .(land_cover, n_sites)])
stopifnot(sum(group1$n_sites) == nrow(cohort), sum(group3$n_sites) == nrow(cohort),
          all(group1$n_sites[match(table1$land_cover, group1$land_cover)] == table1$n_sites),
          all(group3$n_sites[match(table1$land_cover, group3$land_cover)] == table1$n_sites))
f2 <- read_figure("Figure_2_regression_statistics.csv")
stopifnot(all(f2$minimum_count == 30), all(f2$n_sites <= nrow(cohort)))
for (i in seq_len(nrow(f2))) rows[[length(rows)+1L]] <- data.frame(
  analysis = paste("Figure 2", f2$method[i]), n_sites = f2$n_sites[i], n_samples = f2$n_pairs[i])
f4 <- read_figure("Figure_4_site_means.csv")
stopifnot(all(f4$site_id %in% cohort$site_id), all(f4$n_days >= 30))
rows[[length(rows)+1L]] <- data.frame(analysis = "Figure 4", n_sites = nrow(f4), n_samples = sum(f4$n_days))
for (path in c("Figure_1_unmapped_sites.csv", "Figure_3_unmapped_sites.csv")) {
  stopifnot(nrow(read_figure(path)) == 0L)
}
report <- data.table::rbindlist(rows)
data.table::fwrite(report, file.path("results", "manuscript_sample_counts.csv"), na = "")
print(report)
print(table1)
message("Cohort identity, first-IGBP group counts, and Figure 2/4 thresholds verified.")
