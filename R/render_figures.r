# Re-render unchanged prepared datasets; does not rebuild the cohort or flux data.
# For changed inputs or methods, use run_all.r.
render_figures <- function() {
  old_device_option <- getOption("device")
  devices_before <- grDevices::dev.list()
  on.exit({
    for (device in setdiff(grDevices::dev.list(), devices_before)) grDevices::dev.off(device)
    options(device = old_device_option)
  }, add = TRUE)
  scripts <- c("05_land_cover_energy_balance.r", "06_figure_1.r", "08_figure_2.r",
               "09_figure_3.r", "10_figure_4.r", "12_figure_5.r", "verify_manuscript_results.r")
  for (script in scripts) {
    message("Running ", script)
    sys.source(file.path("R", script), envir = new.env(parent = globalenv()))
    gc()
  }
}
render_figures()
