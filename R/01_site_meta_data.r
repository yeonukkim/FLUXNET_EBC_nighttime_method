source(file.path("R", "site_selection_helpers.r"), local = TRUE)

# Build site metadata and select sites using FLUXMET_DD variable headers.
# Run from the project root: source("R/01_site_meta_data.r")
# Dependencies: base R only. Raw input files are never modified.

# 1. User settings -------------------------------------------------------------

data_dir <- Sys.getenv("FLUXNET_DATA_DIR", "D:/FLUXNET_DATA_20261130/extracted")
output_dir <- file.path("results", "metadata")

# 2. Find input files ----------------------------------------------------------

if (!dir.exists(data_dir)) {
  stop("Extracted-data directory does not exist: ", data_dir)
}
if (!file.exists("FLUXNET_EBC_nighttime_method.Rproj")) {
  stop("Open the RStudio project and run this script from the project root.")
}

# The underscore after BIF excludes BIFVARINFO files.
bif_files <- sort(list.files(
  data_dir, pattern = "FLUXNET_BIF_.*\\.csv$",
  recursive = TRUE, full.names = TRUE, ignore.case = TRUE
))
if (length(bif_files) == 0L) {
  stop("No FLUXNET_BIF_ CSV files found in: ", data_dir)
}

metadata_variables <- c(
  "IGBP", "CLIMATE_KOEPPEN", "COUNTRY",
  "LOCATION_ELEV", "LOCATION_LAT", "LOCATION_LONG",
  "FLUX_MEASUREMENTS_DATE_END", "FLUX_MEASUREMENTS_DATE_START"
)

# 3. Read each BIF file separately ---------------------------------------------

read_bif_metadata <- function(file) {
  # Read as text to preserve date precision and site identifiers.
  # Mark UTF-8 text without converting it through the machine's native locale.
  # Treat parser warnings as errors so a truncated file cannot pass unnoticed.
  bif <- withCallingHandlers(read.csv(
    file, colClasses = "character", check.names = FALSE,
    na.strings = c("", "NA", "-9999"), encoding = "UTF-8"
  ), warning = function(w) {
    stop("Cannot safely read ", file, ": ", conditionMessage(w), call. = FALSE)
  })
  required_columns <- c("SITE_ID", "GROUP_ID", "VARIABLE", "DATAVALUE")
  if (!all(required_columns %in% names(bif))) {
    stop("Missing required BIF columns in: ", file)
  }
  bif$SITE_ID <- trimws(bif$SITE_ID)
  bif$VARIABLE <- toupper(trimws(bif$VARIABLE))
  bif$DATAVALUE <- trimws(bif$DATAVALUE)
  bif$DATAVALUE[bif$DATAVALUE %in% c("", "NA", "-9999")] <- NA_character_
  if (nrow(bif) == 0L || anyNA(bif$SITE_ID) || any(bif$SITE_ID == "")) {
    stop("Empty BIF file or missing SITE_ID in: ", file)
  }
  records <- bif[bif$VARIABLE %in% metadata_variables, required_columns]
  records$source_file <- rep(normalizePath(file, winslash = "/"), nrow(records))
  list(site_ids = unique(bif$SITE_ID), records = records)
}

message("Reading ", length(bif_files), " BIF files one at a time...")
bif_data <- vector("list", length(bif_files))
for (i in seq_along(bif_files)) {
  bif_data[[i]] <- read_bif_metadata(bif_files[i])
  if (i %% 100L == 0L || i == length(bif_files)) {
    message("Read ", i, " / ", length(bif_files), " files.")
  }
}
site_ids <- sort(unique(unlist(lapply(bif_data, `[[`, "site_ids"))))
metadata_records <- do.call(rbind, lapply(bif_data, `[[`, "records"))

# 4. Summarize to one row per site ---------------------------------------------

# Repeated identical values are collapsed across records and files. Distinct
# category values are retained with "; " separators. Conflicting coordinates or
# elevations become NA rather than selecting a location arbitrarily; inspect
# site_metadata_issues.csv and site_metadata_records.csv to resolve them.
# Dates span ALL reported FLUX_MEASUREMENTS groups (not only H or H2O).
# This envelope does not imply continuous coverage or valid energy-balance data.
# Missing end dates do not imply that measurements have stopped.

issues <- list()
add_issue <- function(site_id, variable, issue, values = character()) {
  issues[[length(issues) + 1L]] <<- data.frame(
    site_id = site_id, variable = variable, issue = issue,
    values = paste(values, collapse = "; "), stringsAsFactors = FALSE
  )
}

summarize_dates <- function(values, site_id, variable) {
  # Preserve BIF timestamps as text, without imposing a time zone or inventing
  # missing date components. Compare digit strings at a common width only for
  # ordering. Partial dates retain their original precision in the output.
  valid <- grepl("^[0-9]+$", values) & nchar(values) %in% c(4, 6, 8, 10, 12, 14)
  if (!all(valid)) {
    add_issue(site_id, variable, "Unrecognized date format; summary set to NA", values)
    return(NA_character_)
  }
  if (any(nchar(values) != 12L)) {
    add_issue(site_id, variable, "Date precision differs from YYYYMMDDhhmm", values)
  }
  keys <- paste0(values, vapply(14L - nchar(values), function(n) {
    paste(rep("0", n), collapse = "")
  }, character(1)))
  ordered <- order(keys, values)
  if (variable == "FLUX_MEASUREMENTS_DATE_START") {
    values[ordered[1L]]
  } else {
    values[ordered[length(ordered)]]
  }
}

summarize_site <- function(site_id) {
  records <- metadata_records[metadata_records$SITE_ID == site_id, ]
  row <- list(site_id = site_id)
  for (variable in metadata_variables) {
    values <- sort(unique(records$DATAVALUE[records$VARIABLE == variable]))
    values <- values[!is.na(values)]
    numeric_field <- variable %in% c("LOCATION_ELEV", "LOCATION_LAT", "LOCATION_LONG")
    if (length(values) == 0L) {
      add_issue(site_id, variable, "Missing value")
      value <- if (numeric_field) NA_real_ else NA_character_
    } else if (numeric_field) {
      numbers <- unique(suppressWarnings(as.numeric(values)))
      if (length(numbers) != 1L || any(!is.finite(numbers))) {
        add_issue(site_id, variable, "Conflicting or nonnumeric values; summary set to NA", values)
        value <- NA_real_
      } else {
        value <- numbers
      }
    } else if (grepl("^FLUX_MEASUREMENTS_DATE_", variable)) {
      value <- summarize_dates(values, site_id, variable)
    } else {
      value <- paste(values, collapse = "; ")
      if (length(values) > 1L) {
        add_issue(site_id, variable, "Multiple categories retained", values)
      }
    }
    row[[variable]] <- value
  }
  as.data.frame(row, stringsAsFactors = FALSE)
}

site_metadata <- do.call(rbind, lapply(site_ids, summarize_site))
rownames(site_metadata) <- NULL
stopifnot(nrow(site_metadata) == length(site_ids), !anyDuplicated(site_metadata$site_id))

# 5. Check variables in daily FLUXMET files ------------------------------------

# This is a column-presence check only, not a check for nonmissing observations.
flux_variables <- c("NETRAD", "G_F_MDS", "LE_F_MDS", "H_F_MDS")
required_flux_variables <- c("NETRAD", "G_F_MDS", "LE_F_MDS", "H_F_MDS")
presence_columns <- paste0("has_", flux_variables)
required_presence_columns <- paste0("has_", required_flux_variables)

daily_files <- sort(list.files(
  data_dir, pattern = "FLUXMET_DD_.*\\.csv$",
  recursive = TRUE, full.names = TRUE, ignore.case = TRUE
))

read_daily_header <- function(file) {
  # Example: AMF_AR-Bal_FLUXNET_FLUXMET_DD_2012-2013_v1.3_r1.csv.
  # Daily tables have no SITE_ID column, so obtain it from the filename.
  filename <- basename(file)
  site_pattern <- "^.*_([A-Za-z]{2}-[A-Za-z0-9]+)_FLUXNET_FLUXMET_DD_.*[.]csv$"
  if (!grepl(site_pattern, filename, ignore.case = TRUE)) {
    stop("Cannot extract the site ID from daily filename: ", filename)
  }
  site_id <- sub(site_pattern, "\\1", filename, ignore.case = TRUE)
  # Read only the header line; avoid scanning daily observations.
  header_line <- readLines(file, n = 1L, warn = FALSE, encoding = "UTF-8")
  if (length(header_line) == 0L) stop("Empty daily file: ", file)
  header <- withCallingHandlers(read.csv(
    text = header_line, nrows = 0L, check.names = FALSE, encoding = "UTF-8"
  ), warning = function(w) {
    stop("Cannot safely read daily header ", file, ": ", conditionMessage(w),
         call. = FALSE)
  })
  if (!"TIMESTAMP" %in% names(header) || anyDuplicated(names(header))) {
    stop("Missing TIMESTAMP or duplicated columns in daily file: ", file)
  }
  row <- data.frame(site_id = site_id,
                    source_file = normalizePath(file, winslash = "/"),
                    stringsAsFactors = FALSE)
  for (variable in flux_variables) {
    row[[paste0("has_", variable)]] <- variable %in% names(header)
  }
  row$has_required_variables <- all(required_flux_variables %in% names(header))
  row
}

# Retain a correctly typed empty table when no daily files are available.
daily_file_metadata <- data.frame(site_id = character(), source_file = character())
for (column in c(presence_columns, "has_required_variables")) {
  daily_file_metadata[[column]] <- logical(0)
}
if (length(daily_files) > 0L) {
  message("Checking headers of ", length(daily_files), " daily FLUXMET files...")
  daily_headers <- vector("list", length(daily_files))
  for (i in seq_along(daily_files)) {
    daily_headers[[i]] <- read_daily_header(daily_files[i])
    if (i %% 100L == 0L || i == length(daily_files)) {
      message("Checked ", i, " / ", length(daily_files), " daily headers.")
    }
  }
  daily_file_metadata <- do.call(rbind, daily_headers)
}

site_metadata$n_FLUXMET_DD_files <- integer(nrow(site_metadata))
for (column in presence_columns) site_metadata[[column]] <- FALSE
site_metadata <- normalize_igbp(site_metadata)
site_metadata$excluded_snow_ice <- is_snow_igbp(site_metadata$IGBP)
site_metadata$selected_for_analysis <- FALSE

for (i in seq_len(nrow(site_metadata))) {
  site_id <- site_metadata$site_id[i]
  daily <- daily_file_metadata[daily_file_metadata$site_id == site_id, ]
  site_metadata$n_FLUXMET_DD_files[i] <- nrow(daily)
  for (column in presence_columns) {
    site_metadata[[column]][i] <- any(daily[[column]])
  }
  # At least one daily file must contain all four required variables together.
  site_metadata$selected_for_analysis[i] <- any(daily$has_required_variables) &&
    !site_metadata$excluded_snow_ice[i]
  if (site_metadata$excluded_snow_ice[i]) {
    add_issue(site_id, "IGBP", "Snow/ice site excluded (first IGBP SNO/SNW)", site_metadata$IGBP[i])
  }
  if (nrow(daily) == 0L) {
    add_issue(site_id, "FLUXMET_DD", "No matching daily file; site excluded")
  } else if (nrow(daily) > 1L) {
    add_issue(site_id, "FLUXMET_DD", "Multiple daily files; review file-level availability",
              basename(daily$source_file))
  }
}

# A daily file without BIF metadata cannot contribute a site metadata row.
unmatched_sites <- setdiff(daily_file_metadata$site_id, site_metadata$site_id)
for (site_id in unmatched_sites) {
  add_issue(site_id, "FLUXMET_DD", "Daily file has no matching BIF site; omitted")
}

meta_selected_sites <- site_metadata[site_metadata$selected_for_analysis, ]
rownames(meta_selected_sites) <- NULL
stopifnot(all(as.matrix(meta_selected_sites[required_presence_columns])))

metadata_issues <- if (length(issues) > 0L) {
  do.call(rbind, issues)
} else {
  data.frame(site_id = character(), variable = character(),
             issue = character(), values = character())
}

# 6. Save all-site and selected-site tables ------------------------------------

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
write.csv(site_metadata, file.path(output_dir, "site_metadata.csv"),
          row.names = FALSE, na = "", fileEncoding = "UTF-8")
# RDS preserves numeric locations and character timestamps when loaded in R.
saveRDS(site_metadata, file.path(output_dir, "site_metadata.rds"))
write.csv(meta_selected_sites, file.path(output_dir, "meta_selected_sites.csv"),
          row.names = FALSE, na = "", fileEncoding = "UTF-8")
saveRDS(meta_selected_sites, file.path(output_dir, "meta_selected_sites.rds"))
write.csv(daily_file_metadata, file.path(output_dir, "daily_file_metadata.csv"),
          row.names = FALSE, na = "", fileEncoding = "UTF-8")
write.csv(metadata_records, file.path(output_dir, "site_metadata_records.csv"),
          row.names = FALSE, na = "", fileEncoding = "UTF-8")
write.csv(metadata_issues, file.path(output_dir, "site_metadata_issues.csv"),
          row.names = FALSE, na = "", fileEncoding = "UTF-8")

message("Saved metadata for ", nrow(site_metadata), " sites to: ", output_dir)
message("Selected ", nrow(meta_selected_sites), " sites with NETRAD, G_F_MDS, LE_F_MDS, and H_F_MDS.")
message("Review ", nrow(metadata_issues), " entries in site_metadata_issues.csv.")
