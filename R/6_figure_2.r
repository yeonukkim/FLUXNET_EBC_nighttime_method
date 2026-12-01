source(file.path("R", "site_selection_helpers.r"), local = TRUE)

# Figure 2: available energy versus turbulent heat flux in mean diurnal cycles.
# Run from the project root after script 5: source("R/6_figure_2.r")
# Dependencies: data.table, ggplot2, cowplot.
# Script preparation only: this file has not been executed.

# 1. Editable settings ---------------------------------------------------------
input_file <- "D:/EBC_study_data/mean_diurnal_cycle.csv"
counts_file <- "D:/EBC_study_data/mean_diurnal_cycle_counts.csv"
minimum_count <- 100L # Minimum contributing HH observations in each time bin.
figure_dir <- file.path("results", "figures")
figure_width <- 11
figure_height <- 10
figure_dpi <- 300
base_font_size <- 12
point_size <- 0.8
point_alpha <- 0.2
point_color <- "#444444"
regression_color <- "#D55E00"
axis_limits <- NULL # NULL: full shared range; e.g. c(-150, 600) zooms all panels.

method_spec <- data.frame(
  method = c("Original (uncorrected)", "This study", "Mauder (M2013)", "ONEFlux (HH)"),
  LE_column = c("LE_mds_F", "LE_CORR_this_study", "LE_CORR_mauder", "LE_CORR_ONEFLUX_HH"),
  H_column = c("H_mds_F", "H_CORR_this_study", "H_CORR_mauder", "H_CORR_ONEFLUX_HH")
)

# 2. Read every site/time row ---------------------------------------------------
packages <- c("data.table", "ggplot2", "cowplot")
missing_packages <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) stop("Install required packages: ", paste(missing_packages, collapse = ", "))
library(ggplot2)
if (!file.exists(input_file)) stop("Run script 5 first; missing: ", input_file)
x <- data.table::fread(input_file, na.strings = c("", "NA"))
x <- exclude_snow_sites(x)
required <- c("site_id", "time", "Rn", "G", method_spec$LE_column, method_spec$H_column)
if (!all(required %in% names(x))) stop("Missing required columns: ", paste(setdiff(required, names(x)), collapse = ", "))
if (!nrow(x)) stop("The mean diurnal cycle dataset is empty")
if (anyNA(x$site_id) || anyNA(x$time) || anyDuplicated(x[, .(site_id, time)])) stop("Missing or duplicate site/time identifiers")
numeric_columns <- setdiff(required, "site_id")
if (!all(vapply(x[, numeric_columns, with = FALSE], is.numeric, logical(1)))) stop("Flux and time columns must be numeric")

# Counts are eligible dates contributing one HH observation at this time per day.
# Match by site/time, never by row position. Apply the threshold separately to
# Rn, G, and the panel's LE and H; these are marginal counts, not a count of
# jointly observed dates (script 5 may use different dates for each method).
if (!file.exists(counts_file)) stop("Run script 5 to generate counts: ", counts_file)
if (length(minimum_count) != 1L || !is.finite(minimum_count) || minimum_count < 1) stop("Invalid minimum count")
counts <- data.table::fread(counts_file, na.strings = c("", "NA"))
count_columns <- paste0("n_days_", c("Rn", "G", method_spec$LE_column, method_spec$H_column))
if (!all(c("site_id", "time", count_columns) %in% names(counts))) stop("Missing required count columns; rerun script 5")
if (anyNA(counts$site_id) || anyNA(counts$time) || anyDuplicated(counts[, .(site_id, time)])) stop("Invalid count-table identifiers")
for (column in count_columns) {
  if (!is.numeric(counts[[column]]) || any(!is.finite(counts[[column]])) ||
      any(counts[[column]] < 0 | counts[[column]] != floor(counts[[column]]))) stop("Invalid counts in ", column)
}
index <- match(paste(x$site_id, x$time, sep = "|"), paste(counts$site_id, counts$time, sep = "|"))
if (anyNA(index)) stop("Some mean-cycle rows have no counts; regenerate both files with script 5")
aligned_counts <- counts[index]

# One point = one site/time mean from script 5. No daily reaggregation,
# daytime-only selection, outlier removal, or sqrt(n) weighting is applied.
# Use finite x/y pairs with sufficient counts independently in each panel.
# A missing value for another method does not remove this method's valid point.
panel_data <- lapply(seq_len(nrow(method_spec)), function(i) {
  available <- x$Rn - x$G
  turbulent <- x[[method_spec$LE_column[i]]] + x[[method_spec$H_column[i]]]
  required_counts <- paste0("n_days_", c("Rn", "G", method_spec$LE_column[i], method_spec$H_column[i]))
  enough <- Reduce(`&`, lapply(aligned_counts[, required_counts, with = FALSE], function(n) n >= minimum_count))
  valid <- is.finite(available) & is.finite(turbulent) & enough
  data.frame(site_id = x$site_id[valid], time = x$time[valid],
             available_energy = available[valid], turbulent_flux = turbulent[valid])
})
if (!any(vapply(panel_data, nrow, integer(1)) > 0L)) stop("No finite pairs meet the minimum count for any method")

# 3. Fit an origin-constrained regression and calculate mean AE-TE --------------
# Model: y = slope * x, with intercept fixed at zero.
# AE-TE = mean(x - y), W m-2: positive values indicate underclosure.
# Fits are descriptive, unweighted, and include all valid points, even when
# axis_limits zooms the plotted view. No confidence interval is plotted.
fit_panel <- function(data, method) {
  model <- NULL
  slope <- NA_real_
  if (nrow(data) > 0L && any(data$available_energy != 0)) {
    model <- lm(turbulent_flux ~ 0 + available_energy, data = data)
    slope <- unname(coef(model)[1])
  }
  ae_minus_te <- if (nrow(data)) mean(data$available_energy - data$turbulent_flux) else NA_real_
  equation <- if (is.finite(slope)) sprintf("y = %.3fx", slope) else "Regression not estimable"
  difference_text <- if (is.finite(ae_minus_te)) sprintf("AE-TE = %+.2f W/m²", ae_minus_te) else "AE-TE = NA"
  list(
    model = model, slope = slope,
    label = paste(equation, difference_text,
                  paste0("N = ", format(nrow(data), big.mark = ",", scientific = FALSE)), sep = "\n"),
    statistics = data.frame(method = method, n_pairs = nrow(data),
                            n_sites = length(unique(data$site_id)),
                            n_omitted_rows = nrow(x) - nrow(data),
                            minimum_count = minimum_count,
                            slope_through_zero = slope, intercept = 0, AE_minus_TE_W_m2 = ae_minus_te)
  )
}
fits <- lapply(seq_along(panel_data), function(i) fit_panel(panel_data[[i]], method_spec$method[i]))

# Identical axis limits in every panel, with equal physical x/y scales.
if (is.null(axis_limits)) {
  plotted_values <- unlist(lapply(panel_data, function(data) c(data$available_energy, data$turbulent_flux)), use.names = FALSE)
  axis_limits <- range(c(0, plotted_values), finite = TRUE)
  if (diff(axis_limits) == 0) axis_limits <- axis_limits + c(-1, 1)
  axis_limits <- axis_limits + c(-1, 1) * diff(axis_limits) * 0.06
}
if (length(axis_limits) != 2L || any(!is.finite(axis_limits)) || diff(axis_limits) <= 0) stop("Invalid axis limits")

# 4. Build four editable ggplot panels -----------------------------------------
make_panel <- function(data, fit, title) {
  p <- ggplot(data, aes(x = available_energy, y = turbulent_flux)) +
    geom_hline(yintercept = 0, color = "grey85", linewidth = 0.45) +
    geom_vline(xintercept = 0, color = "grey85", linewidth = 0.45) +
    geom_point(size = point_size, alpha = point_alpha, color = point_color) +
    geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "black", linewidth = 0.6) +
    labs(title = title, x = expression(AE~(W~m^{-2})),
         y = expression(TE~(W~m^{-2}))) +
    coord_equal(xlim = axis_limits, ylim = axis_limits, expand = FALSE) +
    theme_classic(base_size = base_font_size) +
    theme(plot.title = element_text(face = "bold"), plot.margin = margin(12, 12, 12, 12))
  if (is.finite(fit$slope)) {
    p <- p + geom_abline(intercept = 0, slope = fit$slope,
                         color = regression_color, linewidth = 0.85)
  }
  p + annotate("label", x = axis_limits[1] + diff(axis_limits) * 0.035,
               y = axis_limits[2] - diff(axis_limits) * 0.035,
               label = fit$label, hjust = 0, vjust = 1, size = 3.5,
               fill = "white", color = regression_color)
}

panel_a <- make_panel(panel_data[[1]], fits[[1]], method_spec$method[1])
panel_b <- make_panel(panel_data[[2]], fits[[2]], method_spec$method[2])
panel_c <- make_panel(panel_data[[3]], fits[[3]], method_spec$method[3])
panel_d <- make_panel(panel_data[[4]], fits[[4]], method_spec$method[4])
figure_2 <- cowplot::plot_grid(panel_a, panel_b, panel_c, panel_d,
                              ncol = 2, labels = c("A", "B", "C", "D"),
                              label_size = 15, align = "hv", axis = "tblr")
# Dashed black = 1:1; solid colored = regression forced through zero.

# 5. Save only when the user executes this script -------------------------------
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
ggsave(file.path(figure_dir, "Figure_2.png"), figure_2,
       width = figure_width, height = figure_height, dpi = figure_dpi, bg = "white")
ggsave(file.path(figure_dir, "Figure_2.pdf"), figure_2,
       width = figure_width, height = figure_height, bg = "white")
data.table::fwrite(data.table::rbindlist(lapply(fits, `[[`, "statistics")),
                   file.path(figure_dir, "Figure_2_regression_statistics.csv"), na = "")
print(figure_2)
