# Join ONEFlux daily LE and define the common five-product manuscript cohort.
source(file.path("R", "site_selection_helpers.r"), local = TRUE)
if (!requireNamespace("data.table", quietly = TRUE)) stop("Install data.table")
input_file <- file.path(Sys.getenv("EBC_DATA_DIR", "D:/EBC_study_data"), "daily_energy_balance.csv")
joined_file <- file.path(Sys.getenv("EBC_DATA_DIR", "D:/EBC_study_data"), "daily_energy_balance_with_OFC_DD.csv")
fluxnet_dir <- Sys.getenv("FLUXNET_DATA_DIR", "D:/FLUXNET_DATA_20261130/extracted")
metadata_file <- file.path("results", "metadata", "meta_selected_sites.rds")
reuse_joined_daily <- isTRUE(getOption("ebc.reuse_joined_daily", FALSE))
method_columns <- c("LE", "LE_CORR_this_study", "LE_CORR_mauder", "LE_CORR_ONEFLUX_HH", "LE_CORR_DD")
if (!file.exists(input_file)) stop("Run script 02 first; missing: ", input_file)
if (!file.exists(metadata_file)) stop("Run script 01 first; missing: ", metadata_file)
if (!dir.exists(fluxnet_dir)) stop("Missing FLUXNET data directory: ", fluxnet_dir)
daily_input <- data.table::fread(input_file, na.strings = c("", "NA"))
daily_input <- exclude_snow_sites(daily_input)
le_columns <- unname(method_columns)
required <- c("site_id", "Date", le_columns)
if (!all(setdiff(required, "LE_CORR_DD") %in% names(daily_input))) stop("Missing required daily LE columns")
if (!nrow(daily_input)) stop("The daily dataset is empty")
daily_input[, Date := as.character(Date)]
parsed_date <- as.Date(daily_input$Date, format = "%Y-%m-%d")
if (anyNA(parsed_date) || any(format(parsed_date, "%Y-%m-%d") != daily_input$Date)) stop("Invalid input Date labels")
if (anyNA(daily_input$site_id) || anyNA(daily_input$Date) ||
    anyDuplicated(daily_input[, c("site_id", "Date"), with = FALSE])) stop("Missing or duplicate site/date identifiers")

read_oneflux_dd <- function(file) {
  header_line <- readLines(file, n = 1L, warn = FALSE)
  if (!length(header_line)) stop("Empty DD file: ", file)
  header <- names(data.table::fread(text = header_line, nrows = 0L, showProgress = FALSE))
  if (!"TIMESTAMP" %in% header || anyDuplicated(header)) stop("Invalid DD header: ", file)
  columns <- intersect(c("TIMESTAMP", "LE_CORR"), header)
  dd <- withCallingHandlers(data.table::fread(
    file, select = columns, colClasses = list(character = "TIMESTAMP"),
    na.strings = c("", "NA", "-9999"), showProgress = FALSE
  ), warning = function(w) stop(conditionMessage(w), call. = FALSE))
  dates <- as.Date(dd$TIMESTAMP, format = "%Y%m%d")
  if (anyNA(dates) || any(format(dates, "%Y%m%d") != dd$TIMESTAMP)) stop("Invalid daily timestamps: ", file)
  values <- rep(NA_real_, nrow(dd))
  if ("LE_CORR" %in% names(dd)) {
    values <- suppressWarnings(as.numeric(dd$LE_CORR))
    if (any(is.na(values) & !is.na(dd$LE_CORR))) stop("Nonnumeric LE_CORR: ", file)
    values[!is.finite(values) | values == -9999] <- NA_real_
  }
  # DD LE_CORR is already a daily mean in W m-2; do not average or integrate it.
  data.table::data.table(Date = format(dates, "%Y-%m-%d"), LE_CORR_DD = values)
}

if (reuse_joined_daily) {
  if (!file.exists(joined_file)) stop("Missing cached daily DD join; run 03_common_site_cohort.r normally")
  cached <- data.table::fread(joined_file, na.strings = c("", "NA"))
  cached <- exclude_snow_sites(cached)
  cached[, Date := as.character(Date)]
  base_columns <- setdiff(names(daily_input), "LE_CORR_DD")
  if (!all(c(base_columns, "LE_CORR_DD") %in% names(cached)) ||
      nrow(cached) != nrow(daily_input) || anyDuplicated(cached[, .(site_id, Date)])) stop("Cached DD join schema/coverage mismatch")
  index <- match(paste(daily_input$site_id, daily_input$Date), paste(cached$site_id, cached$Date))
  if (anyNA(index)) stop("Cached DD join is missing input dates")
  for (column in base_columns) {
    if (!isTRUE(all.equal(daily_input[[column]], cached[[column]][index], check.attributes = FALSE)))
      stop("Cached DD join differs from current daily input: ", column)
  }
  daily_input[, LE_CORR_DD := cached$LE_CORR_DD[index]]
  message("Reused validated DD join; raw daily inputs are assumed unchanged in refresh mode")
} else {
dd_files <- sort(list.files(fluxnet_dir, pattern = "_FLUXNET_FLUXMET_DD_.*\\.csv$",
                            recursive = TRUE, full.names = TRUE))
filename_pattern <- "^.*_([A-Za-z]{2}-[A-Za-z0-9]+)_FLUXNET_FLUXMET_DD_.*[.]csv$"
if (any(!grepl(filename_pattern, basename(dd_files)))) stop("Unexpected DD filename")
dd_site_ids <- sub(filename_pattern, "\\1", basename(dd_files))
site_ids <- unique(daily_input$site_id)
daily_input[, LE_CORR_DD := NA_real_]
join_audit <- vector("list", length(site_ids))
for (i in seq_along(site_ids)) {
  id <- site_ids[i]
  files <- dd_files[dd_site_ids == id]
  rows <- which(daily_input$site_id == id)
  matched_dates <- 0L
  detail <- ""
  if (length(files)) {
    # Collapse identical file-version records. Conflicting values for the same
    # site/date require resolution; do not silently average corrected products.
    dd <- unique(data.table::rbindlist(lapply(files, read_oneflux_dd)))
    if (anyDuplicated(dd$Date)) stop("Conflicting DD records for site ", id, "; resolve file versions")
    index <- match(daily_input$Date[rows], dd$Date)
    matched_dates <- sum(!is.na(index))
    data.table::set(daily_input, i = rows, j = "LE_CORR_DD", value = dd$LE_CORR_DD[index])
    if (!any(is.finite(dd$LE_CORR_DD))) detail <- "No finite DD LE_CORR values (column may be absent)"
  } else {
    detail <- "No matching FLUXMET_DD file"
  }
  join_audit[[i]] <- data.frame(
    site_id = id, n_input_days = length(rows), n_DD_files = length(files),
    n_matched_dates = matched_dates,
    n_finite_LE_CORR_DD = sum(is.finite(daily_input$LE_CORR_DD[rows])),
    source_files = paste(files, collapse = "; "), detail = detail
  )
}
join_audit <- data.table::rbindlist(join_audit)
# This is a true left join: original rows/order remain, and unmatched DD = NA.
# Save all joined rows before any common-date filtering for Figure 3.
dir.create(dirname(joined_file), recursive = TRUE, showWarnings = FALSE)
data.table::fwrite(daily_input, joined_file, na = "")
data.table::fwrite(join_audit, file.path(dirname(joined_file), "Figure_3_DD_join_audit.csv"), na = "")
}
if (!all(vapply(daily_input[, le_columns, with = FALSE], is.numeric, logical(1)))) stop("LE columns must be numeric")

# Complete paired dates prevent method differences from reflecting unequal
# coverage (e.g. missing ONEFlux corrections). Do not filter by EBR or sign.
paired <- Reduce(`&`, lapply(daily_input[, le_columns, with = FALSE], is.finite))
daily_data <- daily_input[paired, required, with = FALSE]
message("Using ", nrow(daily_data), " paired site-days; omitted ", sum(!paired),
        " rows missing at least one finite LE value.")
if (!nrow(daily_data)) stop("No dates have finite LE for all five methods; inspect the DD join audit")

# Publish the common site list BEFORE other manuscript analyses run.
publish_analysis_sites(daily_data, metadata_file)

