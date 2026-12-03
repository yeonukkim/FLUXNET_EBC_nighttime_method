source(file.path("R", "site_selection_helpers.r"), local = TRUE)

# Aggregate site energy-balance statistics into six requested land-cover groups.
# Run from the project root after script 04:
# source("R/05_land_cover_energy_balance.r")
# Base R only. This reads site statistics, not the HH observations.

land_cover_groups <- list(
  "Croplands" = c("CRO", "CVM"),
  "Grasslands" = "GRA",
  "Wetlands" = "WET",
  "Broadleaf/Mixed forests" = c("DBF", "EBF", "MF"),
  "Needleleaf forests" = c("DNF", "ENF"),
  "Shrublands/Savanna" = c("BSV", "OSH", "CSH", "SAV", "WSA")
)

# This is a study-specific grouping, not a standard IGBP classification.
# The inclusion of BSV with shrublands/savanna needs interpretation.
# Missing first IGBP values and unmapped classes (e.g. URB/WAT) are excluded.
# As in script 04, weight = sqrt(n) for each site and period, adapting Volk et al.
# (2024), https://doi.org/10.1038/s44221-023-00181-7 .

run_land_cover_summary <- function(
    input_file = file.path("results", "energy_balance", "site_energy_balance.csv"),
    output_dir = file.path("results", "energy_balance")) {
  if (!file.exists(input_file)) stop("Run script 04 first; missing: ", input_file)
  metrics <- c("energy_balance_ratio", "imbalance_W_m2",
               "mean_LE_plus_H_W_m2", "mean_Rn_minus_G_W_m2")
  x <- read.csv(input_file, stringsAsFactors = FALSE, na.strings = c("", "NA"),
                check.names = FALSE)
  required <- c("site_id", "IGBP", "period", "n", metrics)
  if (!all(required %in% names(x))) stop("Missing columns: ", paste(setdiff(required, names(x)), collapse = ", "))
  if (anyNA(x$site_id) || anyDuplicated(x[c("site_id", "period")])) stop("Invalid or duplicate site/period rows")
  if (anyNA(x$period) || any(!x$period %in% c("all", "day", "night"))) stop("Unexpected period labels")
  if (!is.numeric(x$n) || any(!is.finite(x$n)) || any(x$n < 0 | x$n != floor(x$n))) stop("Invalid observation counts")
  if (!all(vapply(x[metrics], is.numeric, logical(1)))) stop("Statistics must be numeric")

  mapping <- do.call(rbind, lapply(names(land_cover_groups), function(group) {
    data.frame(land_cover = group, IGBP = land_cover_groups[[group]])
  }))
  if (anyDuplicated(mapping$IGBP)) stop("An IGBP code maps to multiple groups")
  x <- select_analysis_sites(exclude_snow_sites(x))
  x$IGBP <- first_igbp(x$IGBP)
  x$land_cover <- mapping$land_cover[match(x$IGBP, mapping$IGBP)]
  # Recompute from the observed pair count, independently for each period.
  x$weight_sqrt_n <- sqrt(x$n)
  x$exclusion_reason <- ifelse(is.na(x$land_cover), "Missing or unmapped first IGBP",
                               ifelse(x$n == 0, "No observed pairs", ""))
  eligible <- x$exclusion_reason == ""

  rows <- list()
  for (group in names(land_cover_groups)) {
    for (period in c("all", "day", "night")) {
      g <- x[eligible & !is.na(x$land_cover) & x$land_cover == group & x$period == period, ]
      row <- data.frame(
        land_cover = group, IGBP_codes = paste(land_cover_groups[[group]], collapse = "; "),
        IGBP_codes_present = paste(sort(unique(g$IGBP)), collapse = "; "),
        period = period, n_sites = nrow(g), n_observations = sum(g$n),
        sum_weights = sum(g$weight_sqrt_n)
      )
      for (metric in metrics) {
        valid <- is.finite(g[[metric]])
        weights <- g$weight_sqrt_n[valid]
        row[[paste0("weighted_", metric)]] <- if (length(weights))
          sum(weights * g[[metric]][valid]) / sum(weights) else NA_real_
        # EBR can be missing while the other statistics remain valid.
        # Renormalize per metric and record each contributing sample size.
        row[[paste0("n_sites_", metric)]] <- sum(valid)
        row[[paste0("sum_weights_", metric)]] <- sum(weights)
      }
      rows[[length(rows) + 1L]] <- row
    }
  }
  result <- do.call(rbind, rows)
  for (p in c("all", "day", "night")) {
    assert_analysis_sites(x[eligible & x$period == p, ], paste("Table 1", p))
  }
  # Manuscript Table 1, one row per land-cover group; unrounded values retained.
  night <- result[result$period == "night", ]
  table_1 <- data.frame(land_cover = night$land_cover, n_sites = night$n_sites,
    TE_W_m2 = night$weighted_mean_LE_plus_H_W_m2,
    AE_W_m2 = night$weighted_mean_Rn_minus_G_W_m2,
    imbalance_W_m2 = night$weighted_imbalance_W_m2)
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  write.csv(table_1, file.path(output_dir, "Table_1_nighttime.csv"), row.names = FALSE, na = "")
  # This is a weighted mean of site ratios, not a ratio of weighted flux means.
  # Keep empty groups as explicit rows with zero counts and missing statistics.
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  write.csv(result, file.path(output_dir, "land_cover_energy_balance.csv"),
            row.names = FALSE, na = "", fileEncoding = "UTF-8")
  write.csv(mapping, file.path(output_dir, "land_cover_mapping.csv"),
            row.names = FALSE, na = "", fileEncoding = "UTF-8")
  write.csv(x[!eligible, c("site_id", "IGBP", "period", "n", "exclusion_reason")],
            file.path(output_dir, "land_cover_excluded_rows.csv"),
            row.names = FALSE, na = "", fileEncoding = "UTF-8")
  message("Saved ", nrow(result), " group/period rows from ",
          length(unique(x$site_id[eligible])), " sites to ", output_dir)
  invisible(result)
}

land_cover_energy_balance <- run_land_cover_summary()
