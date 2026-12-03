source(file.path("R", "site_selection_helpers.r"), local = TRUE)

# Observed-only energy balance statistics by site, period, and IGBP class.
# Run after script 03 publishes the common cohort: source("R/04_site_energy_balance.r")
# Dependency: data.table (install.packages("data.table") if needed).
# Inputs are never modified. Generated outputs are replaced on rerun.

# 1. Settings ------------------------------------------------------------------
data_dir <- Sys.getenv("FLUXNET_DATA_DIR", "D:/FLUXNET_DATA_20261130/extracted")
metadata_file <- file.path("results", "metadata", "meta_selected_sites.rds")
output_dir <- file.path("results", "energy_balance")
night_threshold <- 50 # W m-2; equality belongs to daytime.

# 2. Read HH observations ------------------------------------------------------
read_hh_file <- function(file) {
  required <- c("TIMESTAMP_START", "TIMESTAMP_END", "NETRAD", "G_F_MDS",
                "LE_F_MDS", "H_F_MDS", "G_F_MDS_QC", "LE_F_MDS_QC",
                "H_F_MDS_QC", "SW_IN_POT")
  header <- names(data.table::fread(file, nrows = 0L, showProgress = FALSE))
  missing <- setdiff(required, header)
  if (length(missing)) stop("Missing columns: ", paste(missing, collapse = ", "))
  if (anyDuplicated(header)) stop("Duplicated column names")
  x <- withCallingHandlers(as.data.frame(data.table::fread(
    file, select = required, na.strings = c("-9999", "NA", ""),
    colClasses = list(character = c("TIMESTAMP_START", "TIMESTAMP_END")),
    showProgress = FALSE
  )), warning = function(w) stop(conditionMessage(w), call. = FALSE))
  for (name in setdiff(required, c("TIMESTAMP_START", "TIMESTAMP_END"))) {
    value <- suppressWarnings(as.numeric(x[[name]]))
    if (any(is.na(value) & !is.na(x[[name]]))) stop("Nonnumeric values in ", name)
    value[value == -9999] <- NA_real_
    x[[name]] <- value
  }
  if (anyNA(x$TIMESTAMP_START) || anyNA(x$TIMESTAMP_END)) stop("Missing timestamps")
  # These timestamps are local labels. UTC is used only for interval arithmetic;
  # it does not convert the site's local time or define day/night.
  start <- as.POSIXct(x$TIMESTAMP_START, format = "%Y%m%d%H%M", tz = "UTC")
  end <- as.POSIXct(x$TIMESTAMP_END, format = "%Y%m%d%H%M", tz = "UTC")
  if (anyNA(start) || anyNA(end) || any(as.numeric(difftime(end, start, units = "mins")) != 30)) {
    stop("Expected valid 30-minute intervals in FLUXMET_HH file")
  }
  x
}

# 3. Calculate statistics on the same paired observations ----------------------
energy_statistics <- function(x, period, threshold) {
  flux_names <- c("NETRAD", "G_F_MDS", "LE_F_MDS", "H_F_MDS")
  qc_names <- c("G_F_MDS_QC", "LE_F_MDS_QC", "H_F_MDS_QC")
  observed <- Reduce(`&`, lapply(x[flux_names], is.finite)) &
    Reduce(`&`, lapply(x[qc_names], function(z) is.finite(z) & z == 0))
  # NETRAD is the supplied net-radiation series, not a gap-filled *_F series.
  # HH NETRAD_QC is undefined in the standard product; do not invent QC codes.
  # Provider-side preprocessing of NETRAD cannot be resolved by these flags.
  classified <- is.finite(x$SW_IN_POT)
  use <- observed
  if (period == "night") use <- use & classified & x$SW_IN_POT < threshold
  if (period == "day") use <- use & classified & x$SW_IN_POT >= threshold
  use[is.na(use)] <- FALSE
  available <- x$NETRAD[use] - x$G_F_MDS[use]
  turbulent <- x$LE_F_MDS[use] + x$H_F_MDS[use]
  n <- length(available)
  sum_available <- if (n) sum(available) else NA_real_
  sum_turbulent <- if (n) sum(turbulent) else NA_real_
  mean_available <- if (n) mean(available) else NA_real_
  mean_turbulent <- if (n) mean(turbulent) else NA_real_
  # Flag numerical cancellation only; do not remove negative nighttime energy.
  zero_denominator <- n > 0L && abs(sum_available) <=
    10 * .Machine$double.eps * max(1, sum(abs(available)))
  ebr <- if (n > 0L && !zero_denominator) sum_turbulent / sum_available else NA_real_
  data.frame(
    period = period, night_threshold_W_m2 = threshold, n = n, weight_sqrt_n = sqrt(n),
    energy_balance_ratio = ebr,
    imbalance_W_m2 = mean_available - mean_turbulent,
    mean_LE_plus_H_W_m2 = mean_turbulent, mean_Rn_minus_G_W_m2 = mean_available,
    sum_LE_plus_H_W_m2 = sum_turbulent, sum_Rn_minus_G_W_m2 = sum_available,
    n_observed_missing_SW_IN_POT = sum(observed & !classified),
    ratio_status = if (!n) "no_observed_pairs" else if (zero_denominator) "zero_denominator" else "ok"
  )
}

# 4. Aggregate site-level statistics with sqrt(n) weights -----------------------
# Volk et al. (2024), Nature Water 2, 193-205.
# https://doi.org/10.1038/s44221-023-00181-7
# Adapt their station sample-size weighting to paired 30-minute observations.
# Compute weights separately for all/day/night. Average site EBRs directly:
# the result is NOT a pooled ratio or a ratio of weighted energy means.
aggregate_igbp <- function(site_stats) {
  keep <- site_stats$igbp_aggregation_eligible & site_stats$n > 0L
  groups <- split(site_stats[keep, ],
                  paste(site_stats$IGBP[keep], site_stats$period[keep], sep = "__"))
  metrics <- c("energy_balance_ratio", "imbalance_W_m2",
               "mean_LE_plus_H_W_m2", "mean_Rn_minus_G_W_m2")
  rows <- lapply(groups, function(g) {
    row <- data.frame(IGBP = g$IGBP[1], period = g$period[1], n_sites = nrow(g),
                      n_observations = sum(g$n), sum_weights = sum(g$weight_sqrt_n))
    for (metric in metrics) {
      valid <- is.finite(g[[metric]])
      w <- g$weight_sqrt_n[valid]
      row[[paste0("weighted_", metric)]] <- if (length(w))
        sum(w * g[[metric]][valid]) / sum(w) else NA_real_
      row[[paste0("n_sites_", metric)]] <- sum(valid)
      row[[paste0("sum_weights_", metric)]] <- sum(w)
    }
    row
  })
  if (!length(rows)) {
    result <- data.frame(IGBP = character(), period = character(), n_sites = integer(),
                         n_observations = integer(), sum_weights = numeric())
    for (metric in metrics) {
      result[[paste0("weighted_", metric)]] <- numeric()
      result[[paste0("n_sites_", metric)]] <- integer()
      result[[paste0("sum_weights_", metric)]] <- numeric()
    }
    return(result)
  }
  result <- do.call(rbind, rows)
  rownames(result) <- NULL
  result
}

# 5. Process one site at a time and save results --------------------------------
run_energy_balance <- function(data_dir, metadata_file, output_dir,
                               night_threshold = 50, site_ids = NULL) {
  if (!requireNamespace("data.table", quietly = TRUE)) stop("Install the data.table package first.")
  if (!dir.exists(data_dir)) stop("Data directory does not exist: ", data_dir)
  if (!file.exists(metadata_file)) stop("Run R/01_site_meta_data.r first: ", metadata_file)
  meta <- select_analysis_sites(exclude_snow_sites(readRDS(metadata_file)))
  if (!all(c("site_id", "IGBP", "has_G_F_MDS") %in% names(meta))) stop("Unexpected metadata schema")
  if (anyDuplicated(meta$site_id) || anyNA(meta$site_id)) stop("Invalid metadata site IDs")
  meta <- meta[!is.na(meta$has_G_F_MDS) & meta$has_G_F_MDS, ]
  # Optional subset for inspection/testing; NULL processes every eligible site.
  if (!is.null(site_ids)) meta <- meta[meta$site_id %in% site_ids, ]
  if (!nrow(meta)) stop("No selected sites with G_F_MDS")
  files <- sort(list.files(data_dir, pattern = "_FLUXNET_FLUXMET_HH_.*\\.csv$",
                           recursive = TRUE, full.names = TRUE))
  pattern <- "^.*_([A-Za-z]{2}-[A-Za-z0-9]+)_FLUXNET_FLUXMET_HH_.*[.]csv$"
  if (any(!grepl(pattern, basename(files)))) stop("Unrecognized HH filename")
  file_sites <- sub(pattern, "\\1", basename(files))
  igbp_codes <- c("ENF", "EBF", "DNF", "DBF", "MF", "CSH", "OSH", "WSA", "SAV",
                  "GRA", "WET", "CRO", "URB", "CVM", "BSV", "WAT")
  stats <- list()
  audit <- list()
  for (i in seq_len(nrow(meta))) {
    id <- meta$site_id[i]
    site_files <- files[file_sites == id]
    message("[", i, "/", nrow(meta), "] ", id, " (", length(site_files), " HH files)")
    result <- tryCatch({
      if (!length(site_files)) stop("No matching FLUXMET_HH file")
      x <- do.call(rbind, lapply(site_files, read_hh_file))
      n_read <- nrow(x)
      # Remove identical records, but reject conflicting versions at a timestamp.
      x <- unique(x)
      if (anyDuplicated(x$TIMESTAMP_START) || anyDuplicated(x$TIMESTAMP_END)) {
        stop("Conflicting overlapping HH records; resolve file versions before analysis")
      }
      p <- do.call(rbind, lapply(c("all", "day", "night"), function(period) {
        energy_statistics(x, period, night_threshold)
      }))
      p$site_id <- id
      p$IGBP <- meta$IGBP[i]
      p$igbp_aggregation_eligible <- !is.na(p$IGBP) & p$IGBP %in% igbp_codes
      p$n_HH_records <- nrow(x)
      p$n_identical_duplicates_removed <- n_read - nrow(x)
      p <- p[c("site_id", "IGBP", setdiff(names(p), c("site_id", "IGBP")))]
      list(stats = p, status = "processed", detail = if (!p$igbp_aggregation_eligible[1])
        "Missing or unrecognized first IGBP; excluded from IGBP aggregation" else "")
    }, error = function(e) list(stats = NULL, status = "excluded", detail = conditionMessage(e)))
    if (!is.null(result$stats)) stats[[length(stats) + 1L]] <- result$stats
    audit[[i]] <- data.frame(site_id = id, n_HH_files = length(site_files),
                             status = result$status, detail = result$detail,
                             source_files = paste(site_files, collapse = "; "))
  }
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  audit <- do.call(rbind, audit)
  write.csv(audit, file.path(output_dir, "energy_balance_site_audit.csv"), row.names = FALSE, na = "")
  if (!length(stats)) stop("No sites processed; see energy_balance_site_audit.csv. No statistics were written.")
  site_stats <- do.call(rbind, stats)
  rownames(site_stats) <- NULL
  igbp_stats <- aggregate_igbp(site_stats)
  for (name in c("site_energy_balance", "igbp_energy_balance")) {
    table <- if (name == "site_energy_balance") site_stats else igbp_stats
    write.csv(table, file.path(output_dir, paste0(name, ".csv")), row.names = FALSE, na = "")
    saveRDS(table, file.path(output_dir, paste0(name, ".rds")))
  }
  capture.output(sessionInfo(), file = file.path(output_dir, "session_info.txt"))
  message("Processed ", sum(audit$status == "processed"), " sites; excluded ",
          sum(audit$status == "excluded"), ". Results: ", output_dir)
  invisible(list(site = site_stats, igbp = igbp_stats, audit = audit))
}

if (!exists(".load_functions_only", inherits = FALSE) || !isTRUE(.load_functions_only)) {
  energy_balance_results <- run_energy_balance(
    data_dir, metadata_file, output_dir, night_threshold
  )
}
