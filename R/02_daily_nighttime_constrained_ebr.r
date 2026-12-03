source(file.path("R", "site_selection_helpers.r"), local = TRUE)

# Daily evaluation of daytime and nighttime-constrained closure corrections.
# Run from the project root after script 01:
# source("R/02_daily_nighttime_constrained_ebr.r")
# Dependency: data.table. 
# Method: user-supplied preprint_merged.pdf, Section 4.1, pp. 13-14, Eqs. 8-12.
# The preprint bounds daytime EBR to [0.3, 1.7] before taking its reciprocal.
# Apply the same bounds to both methods for this comparison. Night LE is unchanged.

# Prepares all variable-eligible candidates. Script 03 determines the common
# five-LE manuscript cohort; subsequent analyses restrict to that cohort.

# 1. Settings ------------------------------------------------------------------
fluxnet_dir <- Sys.getenv("FLUXNET_DATA_DIR", "D:/FLUXNET_DATA_20261130/extracted")
metadata_file <- file.path("results", "metadata", "meta_selected_sites.rds")
output_dir <- Sys.getenv("EBC_DATA_DIR", "D:/EBC_study_data")
daytime_threshold <- 50 # Day: SW_IN_POT > 50; night: <= 50 (not script 04's >=).
ebr_bounds <- c(0.3, 1.7)
require_observed_G <- TRUE # Require G_F_MDS_QC == 0 throughout the entire day.

# Output daily_energy_balance.csv has exactly these nine columns:
# site_id, Date, EBR, constrained_EBR, Sn, LE, LE_CORR_mauder,
# LE_CORR_this_study, LE_CORR_ONEFLUX_HH.
# EBR columns retain RAW ratios; bounded ratios actually used for correction are
# recorded in daily_energy_balance_diagnostics.csv. LE columns are 24-h means
# in W m-2, not daytime means. Sn follows the requested unscaled HH sample sum;
# multiply Sn by 1800 s for integrated nighttime energy in J m-2.

# 2. Read only the needed columns, one HH file at a time -------------------------
read_daily_input <- function(file, extra_columns = character()) {
  required <- c("TIMESTAMP_START", "TIMESTAMP_END", "NETRAD", "G_F_MDS",
                "G_F_MDS_QC", "LE_F_MDS", "LE_F_MDS_QC", "H_F_MDS",
                "H_F_MDS_QC", "SW_IN_POT")
  header <- names(data.table::fread(file, nrows = 0L, showProgress = FALSE))
  if (anyDuplicated(header)) stop("Duplicated column names: ", basename(file))
  missing <- setdiff(required, header)
  if (length(missing)) stop("Missing required columns: ", paste(missing, collapse = ", "))
  # Missing ONEFlux output must not silently change the input-day eligibility.
  # Optional columns let script 07 reuse this reader for H_CORR as well.
  optional <- unique(c("LE_CORR", extra_columns))
  selected <- unique(c(required, intersect(optional, header)))
  x <- withCallingHandlers(as.data.frame(data.table::fread(
    file, select = selected, na.strings = c("", "NA", "-9999"),
    colClasses = list(character = c("TIMESTAMP_START", "TIMESTAMP_END")),
    showProgress = FALSE
  )), warning = function(w) stop(conditionMessage(w), call. = FALSE))
  for (name in setdiff(optional, names(x))) x[[name]] <- rep(NA_real_, nrow(x))
  for (name in setdiff(names(x), c("TIMESTAMP_START", "TIMESTAMP_END"))) {
    value <- suppressWarnings(as.numeric(x[[name]]))
    if (any(is.na(value) & !is.na(x[[name]]))) stop("Nonnumeric values in ", name)
    value[!is.finite(value) | value == -9999] <- NA_real_
    x[[name]] <- value
  }
  x
}

prepare_site <- function(files, extra_columns = character()) {
  x <- do.call(rbind, lapply(files, read_daily_input, extra_columns = extra_columns))
  n_input <- nrow(x)
  # Remove identical analysis records; conflicting release versions are errors.
  x <- unique(x)
  for (name in c("TIMESTAMP_START", "TIMESTAMP_END")) {
    if (anyNA(x[[name]]) || any(!grepl("^[0-9]{12}$", x[[name]]))) stop("Invalid timestamp labels")
    if (anyDuplicated(x[[name]])) stop("Conflicting overlapping HH records; resolve file versions")
  }
  # UTC is only a neutral clock for validating local-standard-time labels;
  # no timezone shift or daylight-saving adjustment is applied.
  start <- as.POSIXct(x$TIMESTAMP_START, format = "%Y%m%d%H%M", tz = "UTC")
  end <- as.POSIXct(x$TIMESTAMP_END, format = "%Y%m%d%H%M", tz = "UTC")
  if (anyNA(start) || anyNA(end) ||
      any(format(start, "%Y%m%d%H%M", tz = "UTC") != x$TIMESTAMP_START) ||
      any(format(end, "%Y%m%d%H%M", tz = "UTC") != x$TIMESTAMP_END) ||
      any(as.numeric(difftime(end, start, units = "mins")) != 30)) stop("Invalid 30-minute intervals")
  x$Date <- format(start, "%Y-%m-%d", tz = "UTC")
  x <- x[order(x$TIMESTAMP_START), ]
  list(data = x, n_duplicates_removed = n_input - nrow(x))
}

# 3. Select complete days and calculate both closure corrections ----------------
daily_statistics <- function(x, site_id, date, threshold, bounds, observed_G) {
  day <- is.finite(x$SW_IN_POT) & x$SW_IN_POT > threshold
  night <- is.finite(x$SW_IN_POT) & x$SW_IN_POT <= threshold
  expected <- paste0(gsub("-", "", date),
                     sprintf("%02d%02d", rep(0:23, each = 2), rep(c(0, 30), 24)))
  reasons <- character()
  if (nrow(x) != 48L || !identical(sort(x$TIMESTAMP_START), expected)) reasons <- c(reasons, "incomplete_48_interval_day")
  if (!all(is.finite(x$SW_IN_POT))) reasons <- c(reasons, "missing_SW_IN_POT")
  if (!any(day) || !any(night)) reasons <- c(reasons, "requires_day_and_night")
  if (!all(is.finite(x$NETRAD) & is.finite(x$G_F_MDS))) reasons <- c(reasons, "missing_Rn_or_G")
  if (observed_G && !all(is.finite(x$G_F_MDS_QC) & x$G_F_MDS_QC == 0)) reasons <- c(reasons, "G_not_fully_observed")
  available_flux <- is.finite(x$LE_F_MDS) & is.finite(x$H_F_MDS)
  measured <- x$LE_F_MDS_QC %in% 0 & x$H_F_MDS_QC %in% 0
  good <- x$LE_F_MDS_QC %in% c(0, 1) & x$H_F_MDS_QC %in% c(0, 1)
  if (!all(available_flux[day] & measured[day])) reasons <- c(reasons, "day_LE_H_not_observed")
  if (!all(available_flux[night] & good[night])) reasons <- c(reasons, "night_LE_H_missing_or_poor_gapfill")
  diagnostic <- data.frame(
    site_id = site_id, Date = date, eligible = !length(reasons),
    exclusion_reason = paste(reasons, collapse = "; "), n_HH = nrow(x),
    n_day = sum(day), n_night = sum(night),
    EBR_used_mauder = NA_real_, EBR_used_this_study = NA_real_,
    mauder_clipped = NA, this_study_clipped = NA, Sd = NA_real_,
    n_LE_CORR_available = sum(is.finite(x$LE_CORR)),
    calculation_note = ""
  )
  if (length(reasons)) return(list(row = NULL, diagnostic = diagnostic))

  turbulent <- x$LE_F_MDS + x$H_F_MDS
  available <- x$NETRAD - x$G_F_MDS
  numerator <- sum(turbulent[day])
  denominator <- sum(available[day])
  Sn <- sum(available[night] - turbulent[night])
  Sd <- -Sn
  constrained_denominator <- denominator - Sd # = daytime available energy + Sn.
  # Treat exact/numerical cancellation as undefined, not a huge finite ratio.
  safe_ratio <- function(num, den, scale) {
    if (!is.finite(num) || !is.finite(den) ||
        abs(den) <= 10 * .Machine$double.eps * max(1, scale)) return(NA_real_)
    value <- num / den
    if (is.finite(value)) value else NA_real_
  }
  EBR <- safe_ratio(numerator, denominator, sum(abs(available[day])))
  constrained_EBR <- safe_ratio(numerator, constrained_denominator,
                                sum(abs(available[day])) + sum(abs(available[night] - turbulent[night])))
  # Clip the RATIO before inversion, not the correction factor itself.
  # Finite values outside the range (including zero/negative ratios) are clipped.
  # Undefined ratios remain NA and are not assigned an arbitrary correction.
  bounded <- function(value) if (is.finite(value)) min(bounds[2], max(bounds[1], value)) else NA_real_
  ebr_mauder <- bounded(EBR)
  ebr_study <- bounded(constrained_EBR)
  corrected_mean <- function(ratio) {
    if (!is.finite(ratio)) return(NA_real_)
    corrected <- x$LE_F_MDS
    corrected[day] <- corrected[day] / ratio
    mean(corrected) # Nighttime LE unchanged; all 48 intervals included.
  }
  # Do not compare a partial-day ONEFlux mean with full-day means.
  oneflux_mean <- if (all(is.finite(x$LE_CORR))) mean(x$LE_CORR) else NA_real_
  row <- data.frame(
    site_id = site_id, Date = date, EBR = EBR, constrained_EBR = constrained_EBR, Sn = Sn,
    LE = mean(x$LE_F_MDS), LE_CORR_mauder = corrected_mean(ebr_mauder),
    LE_CORR_this_study = corrected_mean(ebr_study), LE_CORR_ONEFLUX_HH = oneflux_mean
  )
  diagnostic$EBR_used_mauder <- ebr_mauder
  diagnostic$EBR_used_this_study <- ebr_study
  diagnostic$mauder_clipped <- if (is.finite(EBR)) EBR != ebr_mauder else NA
  diagnostic$this_study_clipped <- if (is.finite(constrained_EBR)) constrained_EBR != ebr_study else NA
  diagnostic$Sd <- Sd
  notes <- c(if (!is.finite(EBR)) "undefined_EBR",
             if (!is.finite(constrained_EBR)) "undefined_constrained_EBR",
             if (!is.finite(oneflux_mean)) "incomplete_ONEFlux_LE_CORR")
  diagnostic$calculation_note <- paste(notes, collapse = "; ")
  list(row = row, diagnostic = diagnostic)
}

# 4. Stream all sites to a combined daily dataset -------------------------------
run_daily_ebr <- function() {
  if (!requireNamespace("data.table", quietly = TRUE)) stop("Install data.table first")
  if (!dir.exists(fluxnet_dir)) stop("Missing FLUXNET data directory")
  if (!file.exists(metadata_file)) stop("Run script 01 first: ", metadata_file)
  if (length(ebr_bounds) != 2 || any(!is.finite(ebr_bounds)) ||
      ebr_bounds[1] <= 0 || ebr_bounds[2] < ebr_bounds[1]) stop("Invalid EBR bounds")
  meta <- exclude_snow_sites(readRDS(metadata_file))
  required_meta <- c("site_id", "selected_for_analysis", "has_NETRAD", "has_G_F_MDS", "has_LE_F_MDS", "has_H_F_MDS")
  if (!all(required_meta %in% names(meta))) stop("Unexpected metadata schema")
  if (anyNA(meta$site_id) || anyDuplicated(meta$site_id)) stop("Invalid site IDs")
  flags <- required_meta[-1]
  keep <- Reduce(`&`, lapply(meta[flags], function(z) !is.na(z) & z == TRUE))
  meta <- meta[keep, ]
  if (!nrow(meta)) stop("No eligible selected sites; rerun script 01")
  files <- sort(list.files(fluxnet_dir, pattern = "_FLUXNET_FLUXMET_HH_.*\\.csv$",
                           recursive = TRUE, full.names = TRUE))
  pattern <- "^.*_([A-Za-z]{2}-[A-Za-z0-9]+)_FLUXNET_FLUXMET_HH_.*[.]csv$"
  if (any(!grepl(pattern, basename(files)))) stop("Unexpected HH filename")
  file_ids <- sub(pattern, "\\1", basename(files))
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  names_out <- c("daily_energy_balance.csv", "daily_energy_balance_diagnostics.csv", "daily_energy_balance_site_audit.csv")
  staged <- vapply(names_out, function(name) tempfile(paste0(name, "_"), tmpdir = output_dir), character(1))
  on.exit(unlink(staged), add = TRUE)
  empty <- data.frame(site_id = character(), Date = character(), EBR = numeric(),
                      constrained_EBR = numeric(), Sn = numeric(), LE = numeric(),
                      LE_CORR_mauder = numeric(), LE_CORR_this_study = numeric(), LE_CORR_ONEFLUX_HH = numeric())
  data.table::fwrite(empty, staged[1], na = "")
  diagnostic_written <- FALSE
  audit <- list()
  total_days <- 0L
  for (i in seq_len(nrow(meta))) {
    id <- meta$site_id[i]
    site_files <- files[file_ids == id]
    message("[", i, "/", nrow(meta), "] ", id)
    result <- tryCatch({
      if (!length(site_files)) stop("No matching HH file")
      prepared <- prepare_site(site_files)
      x <- prepared$data
      if (!nrow(x)) stop("Empty HH data")
      days <- split(seq_len(nrow(x)), x$Date)
      results <- lapply(names(days), function(date) daily_statistics(
        x[days[[date]], ], id, date, daytime_threshold, ebr_bounds, require_observed_G))
      diagnostics <- do.call(rbind, lapply(results, `[[`, "diagnostic"))
      daily <- do.call(rbind, lapply(results, `[[`, "row"))
      list(daily = daily, diagnostics = diagnostics, n_days = length(days),
           duplicates = prepared$n_duplicates_removed)
    }, error = function(e) list(error = conditionMessage(e)))
    record <- data.frame(site_id = id, source_files = paste(site_files, collapse = "; "),
                          n_dates_present = 0L, n_dates_selected = 0L,
                          n_identical_duplicates_removed = 0L, status = "processed", detail = "")
    if (!is.null(result$error)) {
      record$status <- "input_error"; record$detail <- result$error
    } else {
      n_selected <- if (is.null(result$daily)) 0L else nrow(result$daily)
      if (n_selected) data.table::fwrite(result$daily, staged[1], append = TRUE, na = "")
      data.table::fwrite(result$diagnostics, staged[2], append = diagnostic_written, na = "")
      diagnostic_written <- TRUE
      record$n_dates_present <- result$n_days
      record$n_dates_selected <- n_selected
      record$n_identical_duplicates_removed <- result$duplicates
      total_days <- total_days + n_selected
    }
    audit[[i]] <- record
  }
  if (!diagnostic_written) {
    data.table::fwrite(data.frame(site_id = character(), Date = character(), eligible = logical(),
                                  exclusion_reason = character()), staged[2], na = "")
  }
  data.table::fwrite(do.call(rbind, audit), staged[3], na = "")
  for (i in seq_along(names_out)) {
    if (!file.copy(staged[i], file.path(output_dir, names_out[i]), overwrite = TRUE)) stop("Could not save ", names_out[i])
  }
  message("Saved ", total_days, " eligible site-days to ", file.path(output_dir, names_out[1]))
  invisible(NULL)
}

# Script 07 loads these functions in a private environment without running this
# workflow. Normal source("R/02_daily_nighttime_constrained_ebr.r") still runs it.
if (!exists(".load_functions_only", inherits = FALSE) || !isTRUE(.load_functions_only)) {
  run_daily_ebr()
}
