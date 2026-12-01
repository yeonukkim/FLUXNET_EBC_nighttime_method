# HH LE correction sensitivity to original, halved, and omitted soil heat flux.
# Run from the project root after scripts 2 and 3: source("R/8_G_sensitivity.r")
# Dependency: data.table. Script preparation only; not executed on creation.

# 1. Settings and shared methods -----------------------------------------------
source(file.path("R", "site_selection_helpers.r"), local = TRUE)
methods <- new.env(parent = globalenv())
methods$.load_functions_only <- TRUE
sys.source(file.path("R", "3_daily_nighttime_constrained_ebr.r"), envir = methods)
daily_file <- "D:/EBC_study_data/daily_energy_balance.csv"
site_file <- file.path("results", "energy_balance", "site_energy_balance.csv")
fluxnet_dir <- methods$fluxnet_dir
output_dir <- "D:/EBC_study_data"
minimum_valid_days <- 30L
site_ebr_limits <- c(0.95, 1.05)
daytime_threshold <- methods$daytime_threshold # Day > 50; night <= 50.
ebr_bounds <- methods$ebr_bounds               # [0.3, 1.7], before inversion.
require_observed_G <- methods$require_observed_G
scenarios <- c("G", "G_reduced", "G_non")
corrected_columns <- c(paste0("LE_CORR_this_study_", scenarios),
                       paste0("LE_CORR_M2013_", scenarios))

# 2. Process a selected site using the same dates for all scenarios -------------
correct_sensitivity_site <- function(site_id, files, eligible_dates) {
  prepared <- methods$prepare_site(files)
  x <- prepared$data
  # Use only dates with finite raw daytime EBR in the script-3 dataset.
  # Recheck original-input eligibility to catch changed/stale input data.
  x <- x[x$Date %in% eligible_dates, ]
  days <- split(seq_len(nrow(x)), x$Date)
  output <- diagnostics <- list()
  n_rejected <- 0L
  for (date in names(days)) {
    hh <- x[days[[date]], ]
    original <- methods$daily_statistics(hh, site_id, date, daytime_threshold,
                                         ebr_bounds, require_observed_G)
    if (is.null(original$row)) {
      n_rejected <- n_rejected + 1L
      next
    }
    # Synthetic G values change the available energy, not the observation mask.
    hh$G <- hh$G_F_MDS
    hh$G_reduced <- hh$G * 0.5
    hh$G_non <- 0
    day <- hh$SW_IN_POT > daytime_threshold
    corrected <- data.frame(site_id = site_id, timestamp = hh$TIMESTAMP_START,
                             LE_MDS_F = hh$LE_F_MDS)
    apply_correction <- function(ratio) {
      if (!is.finite(ratio)) return(rep(NA_real_, nrow(hh)))
      le <- hh$LE_F_MDS
      le[day] <- le[day] / ratio
      le # Nighttime is unchanged, as in script 3.
    }
    for (scenario in scenarios) {
      scenario_hh <- hh
      scenario_hh$G_F_MDS <- hh[[scenario]]
      # Recompute both daytime available energy AND nighttime Sn for this G.
      # Sn = sum(Rn-G-LE-H)_night; Sd=-Sn; constrained denominator=AE_day+Sn.
      result <- methods$daily_statistics(scenario_hh, site_id, date, daytime_threshold,
                                         ebr_bounds, require_observed_G)
      if (is.null(result$row)) stop("Unexpected scenario eligibility change: ", date, "/", scenario)
      corrected[[paste0("LE_CORR_this_study_", scenario)]] <-
        apply_correction(result$diagnostic$EBR_used_this_study)
      corrected[[paste0("LE_CORR_M2013_", scenario)]] <-
        apply_correction(result$diagnostic$EBR_used_mauder)
      diagnostics[[length(diagnostics) + 1L]] <- cbind(
        result$diagnostic, data.frame(G_scenario = scenario,
          EBR_raw = result$row$EBR, constrained_EBR_raw = result$row$constrained_EBR,
          Sn = result$row$Sn)
      )
    }
    output[[length(output) + 1L]] <- corrected[c("site_id", "timestamp", "LE_MDS_F", corrected_columns)]
  }
  list(data = data.table::rbindlist(output), diagnostics = data.table::rbindlist(diagnostics),
       n_dates_found = length(days), n_dates_rejected = n_rejected,
       n_dates_used = length(output), duplicates = prepared$n_duplicates_removed)
}

# 3. Select sites and stream the combined HH dataset ----------------------------
run_G_sensitivity <- function() {
  if (!requireNamespace("data.table", quietly = TRUE)) stop("Install data.table first")
  if (!file.exists(daily_file) || !file.exists(site_file)) stop("Run scripts 2 and 3 first")
  if (!dir.exists(fluxnet_dir)) stop("Missing FLUXNET directory")
  if (length(minimum_valid_days) != 1L || !is.finite(minimum_valid_days) || minimum_valid_days < 1) stop("Invalid minimum day count")
  if (length(site_ebr_limits) != 2L || any(!is.finite(site_ebr_limits)) || diff(site_ebr_limits) < 0) stop("Invalid site EBR limits")
  daily <- data.table::fread(daily_file, na.strings = c("", "NA"))
  sites <- data.table::fread(site_file, na.strings = c("", "NA"))
  if (!all(c("site_id", "Date", "EBR") %in% names(daily))) stop("Unexpected daily-data schema")
  if (!all(c("site_id", "period", "energy_balance_ratio") %in% names(sites))) stop("Unexpected site-statistics schema")
  daily <- exclude_snow_sites(daily)
  sites <- exclude_snow_sites(sites)
  daily[, Date := as.character(Date)]
  if (anyNA(daily$site_id) || anyNA(daily$Date) || anyDuplicated(daily[, .(site_id, Date)])) stop("Invalid daily site/date identifiers")
  dates <- as.Date(daily$Date, format = "%Y-%m-%d")
  if (anyNA(dates) || any(format(dates, "%Y-%m-%d") != daily$Date)) stop("Invalid Date labels")
  if (!is.numeric(daily$EBR) || !is.numeric(sites$energy_balance_ratio)) stop("EBR columns must be numeric")
  valid_daily <- daily[is.finite(EBR)]
  day_counts <- valid_daily[, .(n_valid_daily_EBR = .N), by = site_id]
  all_stats <- sites[!is.na(period) & period == "all", .(site_id, all_EBR = energy_balance_ratio)]
  if (anyNA(all_stats$site_id) || anyDuplicated(all_stats$site_id)) stop("Expected one all-period row per site")
  candidates <- merge(day_counts, all_stats, by = "site_id", all.x = TRUE, sort = TRUE)
  candidates[, selected := n_valid_daily_EBR >= minimum_valid_days & is.finite(all_EBR) &
               all_EBR >= site_ebr_limits[1] & all_EBR <= site_ebr_limits[2]]
  selected_sites <- candidates[selected == TRUE]
  files <- sort(list.files(fluxnet_dir, pattern = "_FLUXNET_FLUXMET_HH_.*\\.csv$",
                           recursive = TRUE, full.names = TRUE))
  pattern <- "^.*_([A-Za-z]{2}-[A-Za-z0-9]+)_FLUXNET_FLUXMET_HH_.*[.]csv$"
  if (any(!grepl(pattern, basename(files)))) stop("Unrecognized HH filename")
  file_ids <- sub(pattern, "\\1", basename(files))
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  staged <- tempfile("G_sensitivity_", tmpdir = output_dir, fileext = ".csv")
  staged_diagnostics <- tempfile("G_sensitivity_diagnostics_", tmpdir = output_dir, fileext = ".csv")
  on.exit(unlink(c(staged, staged_diagnostics)), add = TRUE)
  empty <- data.frame(site_id = character(), timestamp = character(), LE_MDS_F = numeric())
  for (column in corrected_columns) empty[[column]] <- numeric()
  data.table::fwrite(empty, staged, na = "")
  audit <- list()
  diagnostic_written <- FALSE
  total_rows <- 0L
  for (i in seq_len(nrow(selected_sites))) {
    id <- selected_sites$site_id[i]
    site_files <- files[file_ids == id]
    dates <- valid_daily$Date[valid_daily$site_id == id]
    message("[", i, "/", nrow(selected_sites), "] ", id)
    result <- tryCatch({
      if (!length(site_files)) stop("No matching HH file")
      correct_sensitivity_site(id, site_files, dates)
    }, error = function(e) list(error = conditionMessage(e)))
    record <- data.frame(site_id = id, n_valid_daily_EBR = length(dates),
                          all_EBR = selected_sites$all_EBR[i], n_dates_found = 0L,
                          n_dates_rejected = 0L, n_dates_used = 0L, n_rows = 0L,
                          status = "processed", detail = "", source_files = paste(site_files, collapse = "; "))
    if (!is.null(result$error)) {
      record$status <- "input_error"; record$detail <- result$error
    } else {
      record$n_dates_found <- result$n_dates_found
      record$n_dates_rejected <- result$n_dates_rejected
      record$n_dates_used <- result$n_dates_used
      record$n_rows <- nrow(result$data)
      # Preserve the >=100-date condition if current HH inputs no longer agree
      # with the previously generated daily file. Log rather than silently use
      # an undersampled site selected on stale data.
      if (result$n_dates_used < minimum_valid_days) {
        record$status <- "insufficient_current_dates"
        record$detail <- "Fewer than minimum_valid_days after HH recheck; regenerate script-3 data"
        record$n_rows <- 0L
      } else {
        data.table::fwrite(result$data, staged, append = TRUE, na = "")
        total_rows <- total_rows + nrow(result$data)
      }
      if (nrow(result$diagnostics)) {
        data.table::fwrite(result$diagnostics, staged_diagnostics, append = diagnostic_written, na = "")
        diagnostic_written <- TRUE
      }
    }
    audit[[i]] <- record
  }
  data.table::fwrite(candidates, file.path(output_dir, "G_sensitivity_site_selection.csv"), na = "")
  audit_table <- if (length(audit)) data.table::rbindlist(audit) else data.table::data.table(site_id = character(), status = character())
  data.table::fwrite(audit_table, file.path(output_dir, "G_sensitivity_site_audit.csv"), na = "")
  if (!diagnostic_written) data.table::fwrite(data.frame(site_id = character(), Date = character(), G_scenario = character()), staged_diagnostics)
  if (!file.copy(staged, file.path(output_dir, "G_sensitivity_HH.csv"), overwrite = TRUE) ||
      !file.copy(staged_diagnostics, file.path(output_dir, "G_sensitivity_daily_diagnostics.csv"), overwrite = TRUE)) stop("Could not publish output")
  message("Saved ", total_rows, " HH rows to ", file.path(output_dir, "G_sensitivity_HH.csv"))
  invisible(NULL)
}

# timestamp = TIMESTAMP_START in the original local standard time; all LE values
# are W m-2. Rows are concatenated across sites/dates, not time-averaged.
# Undefined correction ratios give NA for that scenario/method on the entire
# day. Other scenarios remain. No ONEFlux column is needed for this experiment.
run_G_sensitivity()
