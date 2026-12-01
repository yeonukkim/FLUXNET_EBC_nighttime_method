# Figure 4: sensitivity of daily-mean corrected LE to soil heat flux assumptions.
# Run from the project root after script 8: source("R/9_figure_4.r")
# Dependencies: data.table, ggplot2, cowplot. Written only, not executed.

# 1. Editable settings ---------------------------------------------------------
source(file.path("R", "site_selection_helpers.r"), local = TRUE)
input_file <- "D:/EBC_study_data/G_sensitivity_HH.csv"
figure_dir <- file.path("results", "figures")
figure_width <- 15
figure_height <- 10
figure_dpi <- 300
base_font_size <- 11
point_size <- 0.45
point_alpha <- 0.1
point_color <- "#444444"
fit_colors <- c("This study" = "#0072B2", "M2013" = "#D55E00")
axis_limits <- NULL # Full shared range; optional display-only zoom, e.g. c(-100, 600).

panels <- data.frame(
  method = rep(c("This study", "M2013"), each = 3),
  scenario = rep(c("G", "G_reduced", "G_non"), 2),
  title = paste(rep(c("This study", "M2013"), each = 3),
                rep(c("Original G", "G x 0.5", "G = 0"), 2), sep = ": "),
  column = c(paste0("LE_CORR_this_study_", c("G", "G_reduced", "G_non")),
             paste0("LE_CORR_M2013_", c("G", "G_reduced", "G_non")))
)

# 2. Read HH data and aggregate complete site-days ------------------------------
packages <- c("data.table", "ggplot2", "cowplot")
missing_packages <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) stop("Install required packages: ", paste(missing_packages, collapse = ", "))
library(ggplot2)
if (!file.exists(input_file)) stop("Run script 8 first: ", input_file)
x <- data.table::fread(input_file, na.strings = c("", "NA"), colClasses = list(character = "timestamp"))
required <- c("site_id", "timestamp", "LE_MDS_F", panels$column)
if (!all(required %in% names(x))) stop("Missing sensitivity dataset columns")
x <- exclude_snow_sites(x)
if (!nrow(x)) stop("The sensitivity dataset is empty")
if (anyNA(x$site_id) || anyNA(x$timestamp) || anyDuplicated(x[, .(site_id, timestamp)])) stop("Invalid site/timestamp identifiers")
if (!all(vapply(x[, c("LE_MDS_F", panels$column), with = FALSE], is.numeric, logical(1)))) stop("LE columns must be numeric")

if (any(!grepl("^[0-9]{12}$", x$timestamp))) stop("Expected YYYYMMDDhhmm start timestamps")
dates <- as.Date(substr(x$timestamp, 1, 8), format = "%Y%m%d")
if (anyNA(dates) || any(format(dates, "%Y%m%d") != substr(x$timestamp, 1, 8))) stop("Invalid dates")
x[, Date := format(dates, "%Y-%m-%d")]
expected_times <- sprintf("%02d%02d", rep(0:23, each = 2), rep(c(0, 30), 24))
day_coverage <- x[, .(
  n_HH = .N,
  complete_day = .N == 48L && identical(sort(substr(timestamp, 9, 12)), expected_times)
), by = .(site_id, Date)]
# timestamp is TIMESTAMP_START: the 23:30 interval belongs to its start date.
# Arithmetic mean of all 48 intervals gives daily LE in W m-2, not total energy.
# Never use na.rm=TRUE to turn incomplete flux coverage into a daily mean.
daily_means <- x[, lapply(.SD, function(value) {
  if (length(value) == 48L && all(is.finite(value))) mean(value) else NA_real_
}), by = .(site_id, Date), .SDcols = c("LE_MDS_F", panels$column)]
daily_means <- merge(daily_means, day_coverage, by = c("site_id", "Date"), all.x = TRUE, sort = TRUE)
for (column in c("LE_MDS_F", panels$column)) {
  data.table::set(daily_means, i = which(!daily_means$complete_day), j = column, value = NA_real_)
}

# Each point is one complete site-day, weighted equally. No extra daytime mask,
# site weighting, or outlier filtering. Undefined scenario corrections remove
# that date only from the affected panel. Both axes use identical 48 HH times.
panel_data <- lapply(panels$column, function(column) {
  valid <- is.finite(daily_means$LE_MDS_F) & is.finite(daily_means[[column]])
  data.frame(site_id = daily_means$site_id[valid], Date = daily_means$Date[valid],
             original_LE = daily_means$LE_MDS_F[valid], corrected_LE = daily_means[[column]][valid])
})
if (!any(vapply(panel_data, nrow, integer(1)) > 0)) stop("No finite pairs for plotting")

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
                 paste0("N (site-days) = ", format(nrow(data), big.mark = ",", scientific = FALSE)), sep = "\n")
  list(slope = slope, intercept = intercept, label = label,
       statistics = data.frame(method = panel$method, G_scenario = panel$scenario,
                                n_site_days = nrow(data), n_sites = length(unique(data$site_id)),
                                n_omitted_site_days = nrow(daily_means) - nrow(data),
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
    labs(title = specification$title, x = expression(Original~daily~LE~(W~m^{-2})),
         y = expression(Corrected~daily~LE~(W~m^{-2}))) +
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
figure_4 <- cowplot::plot_grid(plotlist = plots, ncol = 3, labels = LETTERS[1:6],
                              label_size = 14, align = "hv", axis = "tblr")

# 5. Save only when this script is executed ------------------------------------
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
ggsave(file.path(figure_dir, "Figure_4.png"), figure_4,
       width = figure_width, height = figure_height, dpi = figure_dpi, bg = "white")
ggsave(file.path(figure_dir, "Figure_4.pdf"), figure_4,
       width = figure_width, height = figure_height, bg = "white")
data.table::fwrite(data.table::rbindlist(lapply(fits, `[[`, "statistics")),
                   file.path(figure_dir, "Figure_4_statistics.csv"), na = "")
data.table::fwrite(daily_means, file.path(figure_dir, "Figure_4_daily_means.csv"), na = "")
print(figure_4)
