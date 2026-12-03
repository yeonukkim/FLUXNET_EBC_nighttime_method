# Figure 4: site-mean LE correction comparison for all-period EBR [0.95, 1.05].
# Run after steps 03 and 04: source("R/10_figure_4.r")
# Dependencies: data.table, ggplot2, cowplot. Run from the project root.
source(file.path("R", "site_selection_helpers.r"), local = TRUE)
packages <- c("data.table", "ggplot2", "cowplot")
missing_packages <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) stop("Install: ", paste(missing_packages, collapse = ", "))
library(ggplot2)
figure_dir <- file.path("results", "figures")
figure_dpi <- 300
base_font_size <- 11
point_size <- 1.8
point_alpha <- 0.7
latent_heat_J_kg <- 2.45e6
le_to_et <- 86400 / latent_heat_J_kg
axis_limits <- NULL # Optional display-only limits, e.g. c(-20, 200).
if (!is.finite(latent_heat_J_kg) || latent_heat_J_kg <= 0) stop("Invalid latent heat")

input_file <- file.path(Sys.getenv("EBC_DATA_DIR", "D:/EBC_study_data"), "daily_energy_balance_with_OFC_DD.csv")
site_file <- file.path("results", "energy_balance", "site_energy_balance.csv")
site_ebr_limits <- c(0.95, 1.05)
minimum_valid_days <- 30L # Common finite dates across all five LE series.
figure_name <- "Figure_4"
figure_width <- 12
figure_height <- 10
n_columns <- 2
panels <- data.frame(
  method = c("This study", "M2013", "OFC-HH", "OFC-DD"),
  title = c("This study", "M2013", "ONEFlux-HH", "ONEFlux-DD"),
  x_column = rep("LE_MDS_F", 4),
  y_column = c("LE_CORR_this_study", "LE_CORR_M2013", "LE_CORR_OFC_HH", "LE_CORR_OFC_DD"),
  color = c("#0072B2", "#D55E00", "#009E73", "#CC79A7")
)
x_axis_title <- expression(Original~mean~daily~LE~(W~m^{-2}))
y_axis_title <- expression(Corrected~mean~daily~LE~(W~m^{-2}))
x_et_title <- expression(Original~ET~(mm~day^{-1}))
y_et_title <- expression(Corrected~ET~(mm~day^{-1}))

if (!file.exists(input_file) || !file.exists(site_file)) stop("Run steps 03 and 04 first")
daily <- data.table::fread(input_file, na.strings = c("", "NA", "-9999"))
sites <- data.table::fread(site_file, na.strings = c("", "NA", "-9999"))
source_columns <- c("LE", "LE_CORR_this_study", "LE_CORR_mauder", "LE_CORR_ONEFLUX_HH", "LE_CORR_DD")
if (!all(c("site_id", "Date", source_columns) %in% names(daily)) ||
    !all(c("site_id", "period", "energy_balance_ratio") %in% names(sites))) stop("Unexpected input schema")
daily <- select_analysis_sites(exclude_snow_sites(daily))
sites <- select_analysis_sites(exclude_snow_sites(sites))
if (anyNA(daily$site_id) || anyNA(daily$Date) ||
    anyDuplicated(daily[, .(site_id, Date)])) stop("Invalid daily site/date identifiers")
if (!all(vapply(daily[, source_columns, with = FALSE], is.numeric, logical(1))) ||
    !is.numeric(sites$energy_balance_ratio)) stop("Expected numeric LE/EBR")
all_sites <- sites[!is.na(period) & period == "all", .(site_id, all_EBR = energy_balance_ratio)]
if (anyNA(all_sites$site_id) || anyDuplicated(all_sites$site_id)) stop("Invalid all-period site rows")
if (length(site_ebr_limits) != 2 || any(!is.finite(site_ebr_limits)) || diff(site_ebr_limits) < 0) stop("Invalid EBR limits")
all_sites <- all_sites[is.finite(all_EBR) & all_EBR >= site_ebr_limits[1] & all_EBR <= site_ebr_limits[2]]
daily <- daily[site_id %in% all_sites$site_id]
if (length(minimum_valid_days) != 1L || !is.finite(minimum_valid_days) ||
    minimum_valid_days < 1 || minimum_valid_days != floor(minimum_valid_days)) stop("Invalid minimum day count")
# Count common finite dates across all five LE series before site filtering.
paired <- Reduce(`&`, lapply(daily[, source_columns, with = FALSE], is.finite))
counts <- daily[, .(n_input_days = .N), by = site_id]
site_means <- daily[paired, c(list(n_days = .N), lapply(.SD, mean)),
                    by = site_id, .SDcols = source_columns]
data.table::setnames(site_means, source_columns,
  c("LE_MDS_F", "LE_CORR_this_study", "LE_CORR_M2013", "LE_CORR_OFC_HH", "LE_CORR_OFC_DD"))
selection_audit <- merge(all_sites, counts, by = "site_id", all.x = TRUE)
selection_audit <- merge(selection_audit, site_means[, .(site_id, n_days)], by = "site_id", all.x = TRUE)
selection_audit[is.na(n_input_days), n_input_days := 0L]
selection_audit[is.na(n_days), n_days := 0L]
selection_audit[, selected := n_days >= minimum_valid_days]
site_means <- site_means[n_days >= minimum_valid_days]
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
data.table::fwrite(selection_audit, file.path(figure_dir, "Figure_4_site_selection.csv"), na = "")
if (!nrow(site_means)) stop("No sites meet minimum_valid_days; see Figure_4_site_selection.csv")

# Each site receives equal weight. Bias and RMSD are in W m-2; no R-squared.
panel_data <- lapply(seq_len(nrow(panels)), function(i) {
  x <- site_means[[panels$x_column[i]]]
  y <- site_means[[panels$y_column[i]]]
  keep <- is.finite(x) & is.finite(y)
  data.frame(site_id = site_means$site_id[keep], x = x[keep], y = y[keep])
})
if (!any(vapply(panel_data, nrow, integer(1)) > 0)) stop("No finite site pairs for plotting")
fit_panel <- function(data, spec) {
  slope <- NA_real_
  if (nrow(data) && any(data$x != 0)) slope <- unname(coef(lm(y ~ 0 + x, data = data))[1])
  difference <- data$y - data$x
  bias <- if (nrow(data)) mean(difference) else NA_real_
  rmsd <- if (nrow(data)) sqrt(mean(difference^2)) else NA_real_
  equation <- if (is.finite(slope)) sprintf("y = %.3fx", slope) else "Regression not estimable"
  label <- paste(equation, sprintf("Bias = %+.2f W/m\u00B2", bias),
    sprintf("RMSD = %.2f W/m\u00B2", rmsd), paste0("N (sites) = ", nrow(data)), sep = "\n")
  list(slope = slope, label = label,
    statistics = data.frame(panel = spec$title, method = spec$method,
      x_column = spec$x_column, y_column = spec$y_column, n_sites = nrow(data),
      bias_W_m2 = bias, RMSD_W_m2 = rmsd, slope = slope, intercept_W_m2 = 0))
}
fits <- lapply(seq_len(nrow(panels)), function(i) fit_panel(panel_data[[i]], panels[i, ]))
if (is.null(axis_limits)) {
  values <- unlist(lapply(panel_data, function(d) c(d$x, d$y)), use.names = FALSE)
  axis_limits <- range(c(0, values), finite = TRUE)
  if (!diff(axis_limits)) axis_limits <- axis_limits + c(-1, 1)
  axis_limits <- axis_limits + c(-1, 1) * diff(axis_limits) * 0.06
}
if (length(axis_limits) != 2 || any(!is.finite(axis_limits)) || diff(axis_limits) <= 0) stop("Invalid axis limits")
make_panel <- function(data, fit, spec) {
  p <- ggplot(data, aes(x = x, y = y)) +
    geom_hline(yintercept = 0, color = "grey90", linewidth = 0.4) +
    geom_vline(xintercept = 0, color = "grey90", linewidth = 0.4) +
    geom_point(size = point_size, alpha = point_alpha, color = "#444444") +
    geom_abline(intercept = 0, slope = 1, linetype = "dashed", linewidth = 0.6) +
    labs(title = spec$title, x = x_axis_title, y = y_axis_title) +
    scale_x_continuous(sec.axis = sec_axis(~ . * le_to_et, name = x_et_title)) +
    scale_y_continuous(sec.axis = sec_axis(~ . * le_to_et, name = y_et_title)) +
    coord_equal(xlim = axis_limits, ylim = axis_limits, expand = FALSE) +
    theme_classic(base_size = base_font_size) +
    theme(plot.title = element_text(face = "bold", size = 11), plot.margin = margin(10, 10, 10, 10))
  if (is.finite(fit$slope)) p <- p + geom_abline(intercept = 0, slope = fit$slope, color = spec$color, linewidth = 0.8)
  p + annotate("label", x = axis_limits[1] + diff(axis_limits) * 0.035,
    y = axis_limits[2] - diff(axis_limits) * 0.035, label = fit$label,
    hjust = 0, vjust = 1, size = 3, color = spec$color, fill = "white")
}
plots <- lapply(seq_len(nrow(panels)), function(i) make_panel(panel_data[[i]], fits[[i]], panels[i, ]))
figure <- cowplot::plot_grid(plotlist = plots, ncol = n_columns, labels = LETTERS[seq_len(nrow(panels))],
                             label_size = 14, align = "hv", axis = "tblr")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
ggsave(file.path(figure_dir, paste0(figure_name, ".png")), figure,
  width = figure_width, height = figure_height, dpi = figure_dpi, bg = "white")
data.table::fwrite(data.table::rbindlist(lapply(fits, `[[`, "statistics")),
  file.path(figure_dir, paste0(figure_name, "_statistics.csv")), na = "")
data.table::fwrite(site_means, file.path(figure_dir, paste0(figure_name, "_site_means.csv")), na = "")
if (interactive()) print(figure)
