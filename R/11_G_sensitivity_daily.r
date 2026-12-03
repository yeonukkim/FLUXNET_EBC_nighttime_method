# All-selected-site G sensitivity; save one full-day mean LE row per site/date.
# Run after step 03 defines the cohort. No step-04 EBR or minimum-day filter.
# Shared daily QC and correction methods are loaded from script 02, not executed.
source(file.path("R", "site_selection_helpers.r"), local = TRUE)
methods <- new.env(parent = globalenv())
methods$.load_functions_only <- TRUE
sys.source(file.path("R", "02_daily_nighttime_constrained_ebr.r"), envir = methods)
metadata_file <- file.path("results", "metadata", "meta_selected_sites.rds")
fluxnet_dir <- methods$fluxnet_dir
output_dir <- Sys.getenv("EBC_DATA_DIR", "D:/EBC_study_data")
G_factors <- c(G = 1, G_05 = 0.5, G_0 = 0)
corrected_columns <- c(paste0("LE_CORR_this_study_", names(G_factors)),
                       paste0("LE_CORR_M2013_", names(G_factors)))
value_columns <- c("LE_MDS_F", corrected_columns)
ebr_columns <- c(paste0("EBR_", names(G_factors)),
                 paste0("constrained_EBR_", names(G_factors)))
# Retain raw daily ratios as diagnostics; Figure 5 uses the daily LE columns.

# Retain daily means on dates with all six finite corrections. Daytime is
# corrected and nighttime unchanged. No across-date averaging or HH output.
calculate_daily_site <- function(id, files) {
  if (!length(files)) stop("No matching HH file")
  prepared <- methods$prepare_site(files)
  x <- prepared$data
  days <- split(seq_len(nrow(x)), x$Date)
  daily_rows <- list()
  n_eligible <- n_paired <- 0L
  for (date in names(days)) {
    hh <- x[days[[date]], ]
    baseline <- methods$daily_statistics(hh, id, date, methods$daytime_threshold,
                                         methods$ebr_bounds, methods$require_observed_G)
    if (is.null(baseline$row)) next
    n_eligible <- n_eligible + 1L
    values <- setNames(rep(NA_real_, length(value_columns)), value_columns)
    values["LE_MDS_F"] <- baseline$row$LE
    ratios <- setNames(rep(NA_real_, length(ebr_columns)), ebr_columns)
    for (scenario in names(G_factors)) {
      if (scenario == "G") {
        result <- baseline
      } else {
        modified <- hh
        modified$G_F_MDS <- hh$G_F_MDS * G_factors[[scenario]]
        # Retain original QC flags; synthetic G does not change eligibility.
        result <- methods$daily_statistics(modified, id, date, methods$daytime_threshold,
                                           methods$ebr_bounds, methods$require_observed_G)
      }
      if (is.null(result$row)) stop("Unexpected scenario eligibility change")
      values[paste0("LE_CORR_this_study_", scenario)] <- result$row$LE_CORR_this_study
      values[paste0("LE_CORR_M2013_", scenario)] <- result$row$LE_CORR_mauder
      ratios[paste0("EBR_", scenario)] <- result$row$EBR
      ratios[paste0("constrained_EBR_", scenario)] <- result$row$constrained_EBR
    }
    if (all(is.finite(values))) {
      n_paired <- n_paired + 1L
      daily_rows[[n_paired]] <- cbind(data.frame(site_id = id, Date = date),
                                      as.data.frame(as.list(c(values, ratios))))
    }
  }
  list(daily = data.table::rbindlist(daily_rows),
       n_dates_present = length(days), n_eligible_days = n_eligible,
       n_paired_days = n_paired, duplicates = prepared$n_duplicates_removed)
}

run_G_sensitivity_daily <- function() {
  if (!requireNamespace("data.table", quietly = TRUE)) stop("Install data.table")
  if (!dir.exists(fluxnet_dir)) stop("Missing FLUXNET directory")
  if (!file.exists(metadata_file)) stop("Run script 01 first")
  if (length(methods$ebr_bounds) != 2L || any(!is.finite(methods$ebr_bounds)) ||
      methods$ebr_bounds[1] <= 0 || diff(methods$ebr_bounds) < 0) stop("Invalid EBR bounds")
  meta <- as.data.frame(select_analysis_sites(exclude_snow_sites(readRDS(metadata_file))))
  flags <- c("selected_for_analysis", "has_NETRAD", "has_G_F_MDS", "has_LE_F_MDS", "has_H_F_MDS")
  if (!all(c("site_id", flags) %in% names(meta))) stop("Unexpected metadata schema")
  if (anyNA(meta$site_id) || anyDuplicated(meta$site_id)) stop("Invalid site identifiers")
  meta <- meta[Reduce(`&`, lapply(meta[flags], function(v) !is.na(v) & v == TRUE)), ]
  if (!nrow(meta)) stop("No selected sites")
  files <- sort(list.files(fluxnet_dir, pattern = "_FLUXNET_FLUXMET_HH_.*\\.csv$",
                           recursive = TRUE, full.names = TRUE))
  pattern <- "^.*_([A-Za-z]{2}-[A-Za-z0-9]+)_FLUXNET_FLUXMET_HH_.*[.]csv$"
  if (any(!grepl(pattern, basename(files)))) stop("Unexpected HH filename")
  file_ids <- sub(pattern, "\\1", basename(files))
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  staged <- tempfile("G_sensitivity_daily_", tmpdir = output_dir, fileext = ".csv")
  on.exit(unlink(staged), add = TRUE)
  empty <- data.frame(site_id = character(), Date = character())
  for (column in c(value_columns, ebr_columns)) empty[[column]] <- numeric()
  data.table::fwrite(empty, staged, na = "")
  total_days <- 0L
  audit <- vector("list", nrow(meta))
  for (i in seq_len(nrow(meta))) {
    id <- as.character(meta$site_id[i])
    site_files <- files[file_ids == id]
    message("[", i, "/", nrow(meta), "] ", id)
    result <- tryCatch(calculate_daily_site(id, site_files), error = function(e) list(error = conditionMessage(e)))
    record <- data.frame(site_id = id, n_dates_present = 0L, n_eligible_days = 0L,
      n_paired_days = 0L, n_unpaired_eligible_days = 0L, duplicates_removed = 0L,
      status = "processed", detail = "", source_files = paste(site_files, collapse = "; "))
    if (!is.null(result$error)) {
      record$status <- "input_error"
      record$detail <- result$error
    } else {
      if (nrow(result$daily)) {
        data.table::fwrite(result$daily, staged, append = TRUE, na = "")
        total_days <- total_days + nrow(result$daily)
      }
      record$n_dates_present <- result$n_dates_present
      record$n_eligible_days <- result$n_eligible_days
      record$n_paired_days <- result$n_paired_days
      record$n_unpaired_eligible_days <- result$n_eligible_days - result$n_paired_days
      record$duplicates_removed <- result$duplicates
      if (!result$n_paired_days) record$status <- "no_common_valid_days"
    }
    # Sites without usable dates appear only in the audit, not as fake daily rows.
    audit[[i]] <- record
  }
  if (!file.copy(staged, file.path(output_dir, "G_sensitivity_daily.csv"),
                 overwrite = TRUE)) stop("Could not publish daily sensitivity output")
  data.table::fwrite(data.table::rbindlist(audit),
    file.path(output_dir, "G_sensitivity_daily_audit.csv"), na = "")
  message("Saved ", total_days, " site-day rows; LE units: W m-2")
}
run_G_sensitivity_daily()
