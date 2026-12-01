# Figure 4b: sensitivity of daily-mean corrected LE to soil heat flux assumptions.
# Run from the project root after script 9: source("R/9.1_figure_4b.r")
# Dependencies: data.table, ggplot2, cowplot. Written only, not executed.

# 1. Editable settings ---------------------------------------------------------
source(file.path("R", "site_selection_helpers.r"), local = TRUE)
input_file <- file.path("results", "figures", "Figure_4_daily_means.csv")
figure_dir <- file.path("results", "figures")
figure_width <- 15
figure_height <- 10
figure_dpi <- 300
base_font_size <- 11
point_size <- 3
point_alpha <- 0.9
point_color <- "#444444"
fit_colors <- c("This study" = "#0072B2", "M2013" = "#D55E00")
# ET is the equivalent water depth from daily-mean LE at fixed latent heat.
latent_heat_J_kg <- 2.45e6
le_to_et <- 86400 / latent_heat_J_kg
axis_limits <- NULL # Full shared range; optional display-only zoom, e.g. c(-100, 600).

panels <- data.frame(
  method = rep(c("This study", "M2013"), each = 3),
  scenario = rep(c("G", "G_reduced", "G_non"), 2),
  title = paste(rep(c("This study", "M2013"), each = 3),
                rep(c("Original G", "G x 0.5", "G = 0"), 2), sep = ": "),
  column = c(paste0("LE_CORR_this_study_", c("G", "G_reduced", "G_non")),
             paste0("LE_CORR_M2013_", c("G", "G_reduced", "G_non")))
)

# 2. Average paired daily LE values within each site ----------------------------
packages <- c("data.table", "ggplot2", "cowplot")
missing_packages <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) stop("Install required packages: ", paste(missing_packages, collapse = ", "))
library(ggplot2)
if (!is.finite(latent_heat_J_kg) || latent_heat_J_kg <= 0) stop("Invalid latent heat")
if (!file.exists(input_file)) stop("Run script 9 first to save daily means: ", input_file)
daily_means <- data.table::fread(input_file, na.strings = c("", "NA"))
required <- c("site_id", "Date", "LE_MDS_F", "complete_day", panels$column)
if (!all(required %in% names(daily_means))) stop("Missing daily-mean columns; rerun script 9")
daily_means <- exclude_snow_sites(daily_means)
if (anyNA(daily_means$site_id) || anyNA(daily_means$Date) ||
    anyDuplicated(daily_means[, .(site_id, Date)])) stop("Invalid daily site/date identifiers")
if (!all(vapply(daily_means[, c("LE_MDS_F", panels$column), with = FALSE], is.numeric, logical(1)))) stop("LE columns must be numeric")
daily_means <- daily_means[!is.na(complete_day) & complete_day == TRUE]
if (!nrow(daily_means)) stop("No complete daily means")

# One point per site in each panel. Use the SAME paired days for original and
# corrected LE within a panel. Undefined corrections can change the dates used
# across panels; n_days in the exported table makes this explicit.
# All site means have equal weight in regression, bias, and RMSD (no sqrt(n)).
panel_data <- lapply(panels$column, function(column) {
  valid <- is.finite(daily_means$LE_MDS_F) & is.finite(daily_means[[column]])
  paired <- data.table::data.table(site_id = daily_means$site_id[valid],
    original_LE = daily_means$LE_MDS_F[valid], corrected_LE = daily_means[[column]][valid])
  paired[, .(original_LE = mean(original_LE), corrected_LE = mean(corrected_LE), n_days = .N), by = site_id]
})
if (!any(vapply(panel_data, nrow, integer(1)) > 0)) stop("No finite site means for plotting")

# 3. Descriptive OLS regression and comparison statistics -----------------------
# Fit is forced through zero: corrected_LE = slope * original_LE.
# Bias = mean(corrected - original), RMSD = sqrt(mean((corrected-original)^2)).
fit_panel <- function(data, panel) {
  slope <- NA_real_
  intercept <- 0
  if (nrow(data) > 0L && any(data$original_LE != 0)) {
    fit <- lm(corrected_LE ~ 0 + original_LE, data = data)
    slope <- unname(coef(fit)[1])
  }
  difference <- data$corrected_LE - data$original_LE
  bias <- if (nrow(data)) mean(difference) else NA_real_
  rmsd <- if (nrow(data)) sqrt(mean(difference^2)) else NA_real_
  equation <- if (is.finite(slope) && is.finite(intercept))
    sprintf("y = %.3fx", slope) else "Regression not estimable"
  label <- paste(equation, sprintf("Bias = %+.2f W/m²", bias), sprintf("RMSD = %.2f W/m²", rmsd),
                 paste0("N (sites) = ", format(nrow(data), big.mark = ",", scientific = FALSE)), sep = "\n")
  list(slope = slope, intercept = intercept, label = label,
       statistics = data.frame(method = panel$method, G_scenario = panel$scenario,
                                n_contributing_site_days = sum(data$n_days), n_sites = length(unique(data$site_id)),
                                n_omitted_sites = length(unique(daily_means$site_id)) - nrow(data),
                                bias_W_m2 = bias, RMSD_W_m2 = rmsd,
                                slope = slope, intercept_W_m2 = intercept))
}
fits <- lapply(seq_len(nrow(panels)), function(i) fit_panel(panel_data[[i]], panels[i, ]))
if (is.null(axis_limits)) {
  limits <- lapply(panel_data, function(data) {
    if (nrow(data)) range(c(data$original_LE, data$corrected_LE), finite = TRUE) else numeric()
  })
  axis_limits <- range(c(0, unlist(limits)), finite = TRUE)
  if (diff(axis_limits) == 0) axis_limits <- axis_limits + c(-1, 1)
  axis_limits <- axis_limits + c(-1, 1) * diff(axis_limits) * 0.06
}
if (length(axis_limits) != 2L || any(!is.finite(axis_limits)) || diff(axis_limits) <= 0) stop("Invalid axis limits")

# 4. Six ggplot panels in fixed row/method and column/G order --------------------
make_panel <- function(data, fit, specification) {
  color <- fit_colors[[specification$method]]
  p <- ggplot(data, aes(x = original_LE, y = corrected_LE)) +
    geom_hline(yintercept = 0, color = "grey90", linewidth = 0.4) +
    geom_vline(xintercept = 0, color = "grey90", linewidth = 0.4) +
    geom_point(size = point_size, alpha = point_alpha, color = point_color) +
    geom_abline(intercept = 0, slope = 1, linetype = "dashed", linewidth = 0.6) +
    labs(title = specification$title, x = expression(Original~mean~daily~LE~(W~m^{-2})),
         y = expression(Corrected~mean~daily~LE~(W~m^{-2}))) +
    scale_x_continuous(sec.axis = sec_axis(~ . * le_to_et,
                                          name = expression(Original~ET~(mm~day^{-1})))) +
    scale_y_continuous(sec.axis = sec_axis(~ . * le_to_et,
                                          name = expression(Corrected~ET~(mm~day^{-1})))) +
    coord_equal(xlim = axis_limits, ylim = axis_limits, expand = FALSE) +
    theme_classic(base_size = base_font_size) +
    theme(plot.title = element_text(face = "bold", size = 11), plot.margin = margin(10, 10, 10, 10))
  if (is.finite(fit$slope) && is.finite(fit$intercept)) {
    p <- p + geom_abline(intercept = fit$intercept, slope = fit$slope, color = color, linewidth = 0.8)
  }
  p + annotate("label", x = axis_limits[1] + diff(axis_limits) * 0.035,
               y = axis_limits[2] - diff(axis_limits) * 0.035,
               label = fit$label, hjust = 0, vjust = 1, size = 3,
               color = color, fill = "white")
}
plots <- lapply(seq_len(nrow(panels)), function(i) make_panel(panel_data[[i]], fits[[i]], panels[i, ]))
figure_4b <- cowplot::plot_grid(plotlist = plots, ncol = 3, labels = LETTERS[1:6],
                              label_size = 14, align = "hv", axis = "tblr")

# 5. Save only when this script is executed ------------------------------------
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
ggsave(file.path(figure_dir, "Figure_4b.png"), figure_4b,
       width = figure_width, height = figure_height, dpi = figure_dpi, bg = "white")
ggsave(file.path(figure_dir, "Figure_4b.pdf"), figure_4b,
       width = figure_width, height = figure_height, bg = "white")
data.table::fwrite(data.table::rbindlist(lapply(fits, `[[`, "statistics")),
                   file.path(figure_dir, "Figure_4b_statistics.csv"), na = "")
site_mean_table <- data.table::rbindlist(lapply(seq_len(nrow(panels)), function(i) {
  table <- data.table::copy(panel_data[[i]])
  table[, method := panels$method[i]]
  table[, G_scenario := panels$scenario[i]]
  table[, original_ET_mm_day := original_LE * le_to_et]
  table[, corrected_ET_mm_day := corrected_LE * le_to_et]
  table
}))
data.table::fwrite(site_mean_table, file.path(figure_dir, "Figure_4b_site_means.csv"), na = "")
print(figure_4b)
