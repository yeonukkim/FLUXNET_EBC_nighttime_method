# Shared exclusion rule used by metadata, analyses, and figures.
# SNO is the IGBP snow/ice code; SNW is also excluded as a supplied alias.
# Mixed labels containing either code are excluded, including "WET; SNO".
is_snow_igbp <- function(igbp) {
  code <- toupper(trimws(as.character(igbp)))
  !is.na(code) & grepl("(^|[^A-Z0-9])(SNO|SNW)([^A-Z0-9]|$)", code)
}

exclude_snow_sites <- function(data, metadata_file = file.path("results", "metadata", "site_metadata.rds")) {
  if ("IGBP" %in% names(data)) {
    excluded <- is_snow_igbp(data$IGBP)
  } else {
    # Read ALL-site metadata, not selected-only metadata: old result CSVs can
    # contain snow sites that no longer occur in the selected-site table.
    if (!file.exists(metadata_file)) stop("Run script 1 first; missing all-site metadata: ", metadata_file)
    metadata <- readRDS(metadata_file)
    if (!all(c("site_id", "IGBP") %in% names(metadata)) || anyDuplicated(metadata$site_id)) {
      stop("Invalid all-site metadata for snow/ice exclusion")
    }
    index <- match(data$site_id, metadata$site_id)
    if (anyNA(index)) stop("Some input sites lack all-site metadata; rerun script 1 before plotting")
    excluded <- is_snow_igbp(metadata$IGBP[index])
  }
  if (any(excluded)) message("Excluded ", sum(excluded), " snow/ice rows (SNO/SNW).")
  if (inherits(data, "data.table")) return(data[which(!excluded)])
  data[!excluded, , drop = FALSE]
}
