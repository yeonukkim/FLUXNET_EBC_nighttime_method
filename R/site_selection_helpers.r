# Batch plotting uses a temporary PNG device, never an implicit Rplots.pdf.
# Explicit manuscript files are saved by ggsave; RStudio previews stay available.
if (!interactive()) options(device = function(...) grDevices::png(
  filename = tempfile("ebc-preview-", fileext = ".png"), ...))

# Shared first-IGBP, snow exclusion, and manuscript-site selection rules.
# "First" is the first code in the semicolon-separated metadata field.
first_igbp <- function(igbp) {
  code <- toupper(trimws(sub(";.*$", "", as.character(igbp))))
  code[is.na(code) | code == ""] <- NA_character_
  code
}
normalize_igbp <- function(data) {
  if (!"IGBP" %in% names(data)) return(data)
  if (inherits(data, "data.table")) data <- data.table::copy(data)
  if (!"IGBP_reported" %in% names(data)) data$IGBP_reported <- as.character(data$IGBP)
  data$IGBP <- first_igbp(data$IGBP)
  data
}
is_snow_igbp <- function(igbp) {
  code <- first_igbp(igbp)
  !is.na(code) & code %in% c("SNO", "SNW")
}
exclude_snow_sites <- function(data, metadata_file = file.path("results", "metadata", "site_metadata.rds")) {
  data <- normalize_igbp(data)
  if ("IGBP" %in% names(data)) {
    excluded <- is_snow_igbp(data$IGBP)
  } else {
    if (!file.exists(metadata_file)) stop("Run script 01 first: ", metadata_file)
    metadata <- readRDS(metadata_file)
    if (!all(c("site_id", "IGBP") %in% names(metadata)) || anyNA(metadata$site_id) ||
        anyDuplicated(metadata$site_id)) stop("Invalid all-site metadata")
    index <- match(data$site_id, metadata$site_id)
    if (anyNA(index)) stop("Some input sites lack all-site metadata; rerun script 01")
    excluded <- is_snow_igbp(metadata$IGBP[index])
  }
  if (any(excluded)) message("Excluded ", sum(excluded), " snow/ice rows (first IGBP SNO/SNW).")
  if (inherits(data, "data.table")) return(data[which(!excluded)])
  data[!excluded, , drop = FALSE]
}
read_analysis_sites <- function(file = file.path("results", "metadata", "meta_analysis_sites.rds")) {
  if (!file.exists(file)) stop("Build the common manuscript cohort with script 03 first: ", file)
  meta <- normalize_igbp(readRDS(file))
  if (!nrow(meta) || !all(c("site_id", "IGBP", "n_common_LE_days") %in% names(meta)) ||
      anyNA(meta$site_id) || anyDuplicated(meta$site_id) ||
      any(!is.finite(meta$n_common_LE_days) | meta$n_common_LE_days < 1)) stop("Invalid analysis cohort")
  meta
}
select_analysis_sites <- function(data) {
  data <- normalize_igbp(data)
  keep <- data$site_id %in% read_analysis_sites()$site_id
  if (inherits(data, "data.table")) return(data[which(keep)])
  data[keep, , drop = FALSE]
}
assert_analysis_sites <- function(data, context) {
  expected <- as.character(read_analysis_sites()$site_id)
  found <- unique(as.character(data$site_id))
  if (!setequal(expected, found)) stop(context, ": common cohort mismatch; missing: ",
    paste(setdiff(expected, found), collapse = ", "), "; unexpected: ",
    paste(setdiff(found, expected), collapse = ", "))
  invisible(TRUE)
}
publish_analysis_sites <- function(paired_daily, metadata_file, output_dir = file.path("results", "metadata")) {
  # Called only by script 03 AFTER pairing original + all four corrected LE series.
  meta <- as.data.frame(exclude_snow_sites(readRDS(metadata_file)))
  counts <- paired_daily[, .(n_common_LE_days = .N), by = site_id]
  index <- match(counts$site_id, meta$site_id)
  if (anyNA(index) || anyDuplicated(meta$site_id)) stop("Invalid candidate metadata for common cohort")
  result <- meta[index, , drop = FALSE]
  result$n_common_LE_days <- counts$n_common_LE_days
  result <- result[order(result$site_id), , drop = FALSE]
  if (!nrow(result)) stop("No sites have common valid dates across all five LE series")
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  saveRDS(result, file.path(output_dir, "meta_analysis_sites.rds"))
  write.csv(result, file.path(output_dir, "meta_analysis_sites.csv"), row.names = FALSE, na = "")
  message("Published common manuscript cohort: ", nrow(result), " sites")
  invisible(result)
}
