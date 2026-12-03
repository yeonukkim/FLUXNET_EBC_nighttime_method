source(file.path("R", "site_selection_helpers.r"), local = TRUE)

# Site-level mean diurnal cycles of original/corrected LE and H, plus Rn and G.
# Run from the RStudio project root: source("R/07_mean_diurnal_cycle.r")
# Requires data.table and script 02, but does not run script 02's output workflow.

# 1. Reuse script 02's filtering, settings, and EBR calculations ------------------
daily_methods_file <- file.path("R", "02_daily_nighttime_constrained_ebr.r")
if (!file.exists(daily_methods_file)) stop("Open the RStudio project; missing: ", daily_methods_file)
methods <- new.env(parent = globalenv())
methods$.load_functions_only <- TRUE
sys.source(daily_methods_file, envir = methods)

# Defaults follow script 02 so the workflows use the same eligibility rules.
fluxnet_dir <- methods$fluxnet_dir
metadata_file <- methods$metadata_file
output_dir <- Sys.getenv("EBC_DATA_DIR", "D:/EBC_study_data")
daytime_threshold <- methods$daytime_threshold
ebr_bounds <- methods$ebr_bounds
require_observed_G <- methods$require_observed_G

# Time denotes the START of each local-standard-time interval, not its midpoint.
time_grid <- seq(0, 23.5, by = 0.5)
flux_names <- c(
  "LE_mds_F", "LE_CORR_this_study", "LE_CORR_mauder", "LE_CORR_ONEFLUX_HH",
  "H_mds_F", "H_CORR_this_study", "H_CORR_mauder", "H_CORR_ONEFLUX_HH",
  "Rn", "G"
)

# 2. Reconstruct corrected HH values for each eligible date ---------------------
correct_half_hours <- function(x, daily_result, threshold) {
  # Eligibility and bounded correction ratios come directly from step 02.
  # Apply each day's correction BEFORE averaging across dates.
  day <- x$SW_IN_POT > threshold
  correct <- function(flux, ratio) {
    # Match script 02: an undefined daily ratio gives no result for that method
    # for the entire date, rather than silently averaging nighttime-only values.
    if (!is.finite(ratio)) return(rep(NA_real_, nrow(x)))
    flux[day] <- flux[day] / ratio
    flux
  }
  # Match script 02's complete-day ONEFlux requirement, separately for LE and H.
  # A missing H_CORR day does not remove an otherwise valid LE_CORR day.
  oneflux_le <- if (all(is.finite(x$LE_CORR))) x$LE_CORR else rep(NA_real_, nrow(x))
  oneflux_h <- if (all(is.finite(x$H_CORR))) x$H_CORR else rep(NA_real_, nrow(x))
  ebr_study <- daily_result$diagnostic$EBR_used_this_study
  ebr_mauder <- daily_result$diagnostic$EBR_used_mauder
  data.frame(
    time = as.integer(substr(x$TIMESTAMP_START, 9, 10)) +
      as.integer(substr(x$TIMESTAMP_START, 11, 12)) / 60,
    LE_mds_F = x$LE_F_MDS,
    LE_CORR_this_study = correct(x$LE_F_MDS, ebr_study),
    LE_CORR_mauder = correct(x$LE_F_MDS, ebr_mauder),
    LE_CORR_ONEFLUX_HH = oneflux_le,
    H_mds_F = x$H_F_MDS,
    H_CORR_this_study = correct(x$H_F_MDS, ebr_study),
    H_CORR_mauder = correct(x$H_F_MDS, ebr_mauder),
    H_CORR_ONEFLUX_HH = oneflux_h,
    Rn = x$NETRAD,
    G = x$G_F_MDS
  )
}

# 3. Process one site at a time -------------------------------------------------
site_diurnal_cycle <- function(site_id, files) {
  prepared <- methods$prepare_site(files, extra_columns = "H_CORR")
  x <- prepared$data
  if (!nrow(x)) stop("Empty HH input")
  days <- split(seq_len(nrow(x)), x$Date)
  sums <- matrix(0, nrow = 48, ncol = length(flux_names), dimnames = list(NULL, flux_names))
  counts <- matrix(0L, nrow = 48, ncol = length(flux_names), dimnames = list(NULL, flux_names))
  diagnostics <- vector("list", length(days))
  n_selected <- 0L
  for (i in seq_along(days)) {
    date <- names(days)[i]
    hh <- x[days[[i]], ]
    result <- methods$daily_statistics(hh, site_id, date, daytime_threshold,
                                        ebr_bounds, require_observed_G)
    result$diagnostic$n_H_CORR_available <- sum(is.finite(hh$H_CORR))
    diagnostics[[i]] <- result$diagnostic
    if (is.null(result$row)) next
    n_selected <- n_selected + 1L
    corrected <- correct_half_hours(hh, result, daytime_threshold)
    index <- match(time_grid, corrected$time)
    if (nrow(corrected) != 48L || anyNA(index) || anyDuplicated(corrected$time)) {
      stop("Eligible date does not contain the expected 48 time bins: ", date)
    }
    values <- as.matrix(corrected[index, flux_names])
    valid <- is.finite(values)
    counts <- counts + valid
    values[!valid] <- 0
    sums <- sums + values
  }
  means <- sums / counts
  means[counts == 0L] <- NA_real_
  cycle <- data.frame(site_id = site_id, time = time_grid, means, check.names = FALSE)
  count_table <- data.frame(site_id = site_id, time = time_grid, counts, check.names = FALSE)
  names(count_table)[-(1:2)] <- paste0("n_days_", flux_names)
  list(cycle = cycle, counts = count_table, diagnostics = do.call(rbind, diagnostics),
       n_dates_present = length(days), n_dates_selected = n_selected,
       duplicates = prepared$n_duplicates_removed)
}

# 4. Save one combined 48-row-per-site dataset ----------------------------------
run_mean_diurnal_cycle <- function() {
  if (!requireNamespace("data.table", quietly = TRUE)) stop("Install data.table first")
  if (!dir.exists(fluxnet_dir)) stop("Missing FLUXNET input directory")
  if (!file.exists(metadata_file)) stop("Run script 01 first; missing: ", metadata_file)
  if (length(ebr_bounds) != 2L || any(!is.finite(ebr_bounds)) ||
      ebr_bounds[1] <= 0 || ebr_bounds[2] < ebr_bounds[1]) stop("Invalid EBR bounds")
  meta <- select_analysis_sites(exclude_snow_sites(readRDS(metadata_file)))
  flags <- c("selected_for_analysis", "has_NETRAD", "has_G_F_MDS", "has_LE_F_MDS", "has_H_F_MDS")
  if (!all(c("site_id", flags) %in% names(meta))) stop("Unexpected selected-site metadata schema")
  if (anyNA(meta$site_id) || anyDuplicated(meta$site_id)) stop("Invalid site IDs")
  keep <- Reduce(`&`, lapply(meta[flags], function(z) !is.na(z) & z == TRUE))
  meta <- meta[keep, ]
  if (!nrow(meta)) stop("No selected sites with the four required variables")
  files <- sort(list.files(fluxnet_dir, pattern = "_FLUXNET_FLUXMET_HH_.*\\.csv$",
                           recursive = TRUE, full.names = TRUE))
  pattern <- "^.*_([A-Za-z]{2}-[A-Za-z0-9]+)_FLUXNET_FLUXMET_HH_.*[.]csv$"
  if (any(!grepl(pattern, basename(files)))) stop("Unexpected HH filename")
  file_ids <- sub(pattern, "\\1", basename(files))
  cycles <- count_tables <- audit <- vector("list", nrow(meta))
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  diagnostic_temp <- tempfile("diurnal_diagnostics_", tmpdir = output_dir, fileext = ".csv")
  on.exit(unlink(diagnostic_temp), add = TRUE)
  diagnostic_written <- FALSE
  for (i in seq_len(nrow(meta))) {
    id <- meta$site_id[i]
    site_files <- files[file_ids == id]
    message("[", i, "/", nrow(meta), "] ", id)
    result <- tryCatch({
      if (!length(site_files)) stop("No matching HH file")
      site_diurnal_cycle(id, site_files)
    }, error = function(e) list(error = conditionMessage(e)))
    record <- data.frame(site_id = id, source_files = paste(site_files, collapse = "; "),
                          n_dates_present = 0L, n_dates_selected = 0L,
                          n_identical_duplicates_removed = 0L, status = "processed", detail = "")
    if (!is.null(result$error)) {
      # Keep 48 rows for every selected site, including sites with input errors.
      empty <- data.frame(site_id = id, time = time_grid)
      empty_counts <- empty
      for (name in flux_names) {
        empty[[name]] <- NA_real_
        empty_counts[[paste0("n_days_", name)]] <- 0L
      }
      cycles[[i]] <- empty; count_tables[[i]] <- empty_counts
      record$status <- "input_error"; record$detail <- result$error
    } else {
      cycles[[i]] <- result$cycle; count_tables[[i]] <- result$counts
      record$n_dates_present <- result$n_dates_present
      record$n_dates_selected <- result$n_dates_selected
      record$n_identical_duplicates_removed <- result$duplicates
      if (!result$n_dates_selected) record$status <- "no_eligible_dates"
      data.table::fwrite(result$diagnostics, diagnostic_temp, append = diagnostic_written, na = "")
      diagnostic_written <- TRUE
    }
    audit[[i]] <- record
  }
  combined <- data.table::rbindlist(cycles)
  counts <- data.table::rbindlist(count_tables)
  data.table::setorder(combined, site_id, time)
  data.table::setorder(counts, site_id, time)
  stopifnot(nrow(combined) == 48L * nrow(meta), !anyDuplicated(combined[, .(site_id, time)]))
  data.table::fwrite(combined, file.path(output_dir, "mean_diurnal_cycle.csv"), na = "")
  data.table::fwrite(counts, file.path(output_dir, "mean_diurnal_cycle_counts.csv"), na = "")
  data.table::fwrite(data.table::rbindlist(audit), file.path(output_dir, "mean_diurnal_cycle_site_audit.csv"), na = "")
  if (!diagnostic_written) {
    data.table::fwrite(data.frame(site_id = character(), Date = character(), eligible = logical(),
                                  exclusion_reason = character()), diagnostic_temp, na = "")
  }
  if (!file.copy(diagnostic_temp, file.path(output_dir, "mean_diurnal_cycle_daily_diagnostics.csv"),
                 overwrite = TRUE)) stop("Could not save daily diagnostics")
  message("Saved ", nrow(combined), " rows for ", nrow(meta), " sites to ", output_dir)
  invisible(combined)
}

# Equal weight for each eligible date within a site/time bin. No inter-site
# weighting is applied. Method-specific missing DAYS are omitted, with counts
# saved separately; the methods may therefore use different numbers of dates.
# All ten flux columns are W m-2. Rn and G are uncorrected input fluxes averaged
# over the same eligible dates as original LE/H. Rerunning replaces four outputs.
mean_diurnal_cycle <- run_mean_diurnal_cycle()
