# Run from the project root: source("R/run_all.r") or Rscript R/run_all.r.
run_manuscript <- function() {
  if (!file.exists("FLUXNET_EBC_nighttime_method.Rproj")) stop("Run from the repository root")
  packages <- c("data.table", "ggplot2", "cowplot")
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("Install packages: ", paste(missing, collapse = ", "))
  raw_dir <- Sys.getenv("FLUXNET_DATA_DIR", "D:/FLUXNET_DATA_20261130/extracted")
  if (!dir.exists(raw_dir)) stop("Set FLUXNET_DATA_DIR to the extracted input directory")
  old_options <- options(ebc.reuse_joined_daily = FALSE)
  old_device_option <- getOption("device")
  devices_before <- grDevices::dev.list()
  on.exit({
    added <- setdiff(grDevices::dev.list(), devices_before)
    for (device in added) grDevices::dev.off(device)
    options(old_options)
    options(device = old_device_option)
  }, add = TRUE)
  scripts <- sort(list.files("R", pattern = "^[0-9]{2}_.*[.]r$"))
  if (length(scripts) != 12L) stop("Expected twelve numbered analysis scripts")
  for (script in c(scripts, "verify_manuscript_results.r")) {
    message("Running ", script)
    sys.source(file.path("R", script), envir = new.env(parent = globalenv()))
    gc()
  }
  capture.output(sessionInfo(), file = file.path("results", "session_info.txt"))
  message("Complete: Table 1 and Figures 1-5 (PNG) are in results/.")
}
run_manuscript()
