source(file.path("R", "site_selection_helpers.r"), local = TRUE)

# Figure 1: daytime EBR versus nighttime-constrained daytime EBR.
# Run from the RStudio project root after generating the script-02 dataset:
# source("R/06_figure_1.r")
# Dependencies: data.table, ggplot2, cowplot.
# This script was written only; it was not executed during preparation.

# 1. Editable settings ---------------------------------------------------------
input_file <- file.path(Sys.getenv("EBC_DATA_DIR", "D:/EBC_study_data"), "daily_energy_balance.csv")
metadata_file <- file.path("results", "metadata", "meta_selected_sites.rds")
figure_dir <- file.path("results", "figures")
figure_width <- 12     # Inches.
figure_height <- 10
figure_dpi <- 300
base_font_size <- 12
method_colors <- c("Daytime EBR" = "#0072B2", "Nighttime-adjusted daytime EBR" = "#D55E00")
daily_point_size <- 0.6
daily_point_alpha <- 0.12
site_point_size <- 1.8
site_point_alpha <- 0.7
bar_label_digits <- 2
summary_ebr_bounds <- c(0.3, 1.7) # Panels B/C only: clip daily ratios before site means.

# Panel A is a display-only zoom: retain all finite paired raw EBR values.
daily_axis_limits <- c(0, 3)
site_axis_limits <- NULL # Auto range for panel B; optional display-only override.
adjusted_label <- "Nighttime-adjusted daytime EBR"

# Keep this mapping consistent with R/05_land_cover_energy_balance.r.
land_cover_groups <- list(
  "Croplands" = c("CRO", "CVM"),
  "Grasslands" = "GRA",
  "Wetlands" = "WET",
  "Broadleaf/Mixed forests" = c("DBF", "EBF", "MF"),
  "Needleleaf forests" = c("DNF", "ENF"),
  "Shrublands/Savanna" = c("BSV", "OSH", "CSH", "SAV", "WSA")
)
land_cover_labels <- c(
  "Croplands" = "Croplands", "Grasslands" = "Grasslands",
  "Wetlands" = "Wetlands",
  "Broadleaf/Mixed forests" = "Broadleaf/\nMixed forests",
  "Needleleaf forests" = "Needleleaf\nforests",
  "Shrublands/Savanna" = "Shrublands/\nSavanna"
)

# 2. Read input data and use the same paired dates for both methods -------------
packages <- c("data.table", "ggplot2", "cowplot")
missing_packages <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) stop("Install required packages: ", paste(missing_packages, collapse = ", "))
library(ggplot2)

if (!file.exists(input_file)) stop("Run script 02 first; missing: ", input_file)
if (!file.exists(metadata_file)) stop("Run script 01 first; missing: ", metadata_file)
daily_input <- data.table::fread(input_file, na.strings = c("", "NA"))
daily_input <- select_analysis_sites(exclude_snow_sites(daily_input))
required <- c("site_id", "Date", "EBR", "constrained_EBR")
if (!all(required %in% names(daily_input))) stop("Unexpected daily dataset columns")
if (!nrow(daily_input)) stop("The daily dataset is empty")
if (anyNA(daily_input$site_id) || anyNA(daily_input$Date) ||
    anyDuplicated(daily_input[, c("site_id", "Date"), with = FALSE])) stop("Missing or duplicate site/date identifiers")
if (!is.numeric(daily_input$EBR) || !is.numeric(daily_input$constrained_EBR)) stop("EBR columns must be numeric")

# Keep raw finite paired EBRs for panel A. Its zoom never filters data.
# Panels B/C use a separate bounded copy below, leaving panel A unchanged.
daily_data <- daily_input[is.finite(EBR) & is.finite(constrained_EBR),
                          .(site_id, Date, EBR, constrained_EBR)]
message("Using ", nrow(daily_data), " paired site-days; omitted ",
        nrow(daily_input) - nrow(daily_data), " rows with nonfinite EBRs.")
if (!nrow(daily_data)) stop("No finite paired EBR observations")

if (length(summary_ebr_bounds) != 2L || any(!is.finite(summary_ebr_bounds)) ||
    summary_ebr_bounds[1] <= 0 || summary_ebr_bounds[2] < summary_ebr_bounds[1]) stop("Invalid summary EBR bounds")
# data.table::copy is essential: modifying this table must not modify panel A.
summary_daily_data <- data.table::copy(daily_data)
summary_daily_data[, EBR := pmin(summary_ebr_bounds[2], pmax(summary_ebr_bounds[1], EBR))]
summary_daily_data[, constrained_EBR := pmin(summary_ebr_bounds[2], pmax(summary_ebr_bounds[1], constrained_EBR))]
site_means <- summary_daily_data[, .(
  EBR = mean(EBR), constrained_EBR = mean(constrained_EBR), n_days = .N
), by = site_id]

# 3. Land-cover summaries from SITE means, weighted by sqrt(valid paired days) --
# n_days is specific to this daily dataset. It is not the HH count from step 04.
# Each site contributes one mean of bounded daily EBRs per method.
# Panel C weights these site means, rather than pooling all daily observations.
meta <- normalize_igbp(readRDS(metadata_file))
if (!all(c("site_id", "IGBP") %in% names(meta)) || anyNA(meta$site_id) ||
    anyDuplicated(meta$site_id)) stop("Invalid site metadata")
site_means[, IGBP := first_igbp(meta$IGBP[match(site_id, meta$site_id)])]
mapping <- data.table::rbindlist(lapply(names(land_cover_groups), function(group) {
  data.frame(IGBP = land_cover_groups[[group]], land_cover = group)
}))
if (anyDuplicated(mapping$IGBP)) stop("IGBP mapping contains duplicates")
site_means[, land_cover := mapping$land_cover[match(IGBP, mapping$IGBP)]]
site_means[, weight := sqrt(n_days)]

# Missing or unmapped first IGBP labels stay in the scatter plots but
# are omitted from panel C, as in step 05. URB/WAT are not mapped.
excluded_land_cover <- site_means[is.na(land_cover), .(site_id, IGBP, n_days)]
assert_analysis_sites(site_means[!is.na(land_cover)], "Land-cover figure")
bar_summary <- site_means[!is.na(land_cover), .(
  n_sites = .N, n_days = sum(n_days), sum_weights = sum(weight),
  EBR = sum(weight * EBR) / sum(weight),
  constrained_EBR = sum(weight * constrained_EBR) / sum(weight)
), by = land_cover]
if (!nrow(bar_summary)) stop("No sites map to the requested land-cover groups")
bar_summary[, land_cover := factor(land_cover, levels = names(land_cover_groups))]
data.table::setorder(bar_summary, land_cover)
bar_data <- data.table::melt(bar_summary, id.vars = c("land_cover", "n_sites", "n_days", "sum_weights"),
                             measure.vars = c("EBR", "constrained_EBR"),
                             variable.name = "method", value.name = "weighted_mean_site_mean")
bar_data[, method := factor(method, levels = c("EBR", "constrained_EBR"), labels = names(method_colors))]
message("Panel C uses ", sum(bar_summary$n_sites), " sites; ", nrow(excluded_land_cover),
        " sites have missing/unmapped first IGBP labels.")

# 4. Scatter panels: no fitted regression or regression statistics --------------
figure_theme <- theme_classic(base_size = base_font_size) +
  theme(plot.title = element_text(face = "bold"),
        axis.title = element_text(color = "black"),
        plot.margin = margin(12, 12, 12, 12))

make_scatter <- function(data, title, point_size, point_alpha, axis_limits = NULL) {
  if (is.null(axis_limits)) {
    axis_limits <- range(c(data$EBR, data$constrained_EBR), finite = TRUE)
    if (diff(axis_limits) == 0) axis_limits <- axis_limits + c(-0.1, 0.1)
    axis_limits <- axis_limits + c(-1, 1) * diff(axis_limits) * 0.08
  }
  if (length(axis_limits) != 2L || any(!is.finite(axis_limits)) || diff(axis_limits) <= 0) stop("Invalid scatter-axis limits")
  ggplot(data, aes(x = EBR, y = constrained_EBR)) +
    geom_point(size = point_size, alpha = point_alpha, color = "#3D3D3D") +
    geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "black", linewidth = 0.6) +
    labs(title = title, x = "Daytime EBR", y = adjusted_label) +
    coord_cartesian(xlim = axis_limits, ylim = axis_limits, expand = FALSE) +
    figure_theme + theme(aspect.ratio = 1)
}

# 5. Build each editable ggplot panel ------------------------------------------
# A: all raw daily pairs, showing only 0-2 on each axis; no numeric annotations.
panel_a <- make_scatter(daily_data, "All site-days", daily_point_size, daily_point_alpha, daily_axis_limits)

# B: one mean of bounded daily EBRs per site/method. Reference lines are
# the unweighted means of these site means, not sqrt(n)-weighted means.
mean_x <- mean(site_means$EBR)
mean_y <- mean(site_means$constrained_EBR)
if (is.null(site_axis_limits)) {
  site_axis_limits <- range(c(site_means$EBR, site_means$constrained_EBR), finite = TRUE)
  if (diff(site_axis_limits) == 0) site_axis_limits <- site_axis_limits + c(-0.1, 0.1)
  site_axis_limits <- site_axis_limits + c(-1, 1) * diff(site_axis_limits) * 0.08
}
panel_b <- make_scatter(site_means, "Site means", site_point_size, site_point_alpha, site_axis_limits) +
  geom_vline(xintercept = mean_x, color = method_colors[1], linewidth = 0.7) +
  geom_hline(yintercept = mean_y, color = method_colors[2], linewidth = 0.7) +
  annotate("label", x = mean_x, y = site_axis_limits[1] + diff(site_axis_limits) * 0.04,
           label = sprintf("Mean x = %.3f", mean_x), hjust = 0.5, vjust = 0,
           color = method_colors[1], fill = "white", size = 3.4) +
  annotate("label", x = site_axis_limits[2] - diff(site_axis_limits) * 0.04, y = mean_y,
           label = sprintf("Mean y = %.3f", mean_y), hjust = 1, vjust = -0.3,
           color = method_colors[2], fill = "white", size = 3.4)

dodge <- position_dodge(width = 0.8)
panel_c <- ggplot(bar_data, aes(x = land_cover, y = weighted_mean_site_mean, fill = method)) +
  geom_col(position = dodge, width = 0.7) +
  geom_text(aes(label = sprintf(paste0("%.", bar_label_digits, "f"), weighted_mean_site_mean),
                vjust = ifelse(weighted_mean_site_mean >= 0, -0.4, 1.3)),
            position = dodge, size = 3.7, show.legend = FALSE) +
  scale_fill_manual(values = method_colors, drop = FALSE) +
  scale_x_discrete(labels = land_cover_labels, drop = FALSE) +
  scale_y_continuous(expand = expansion(mult = c(0.12, 0.18))) +
  labs(x = NULL, y = "EBR", fill = NULL,
       title = "Weighted means of site means (weights = sqrt(number of paired days))") +
  figure_theme +
  theme(legend.position = "top", legend.justification = "left",
        axis.text.x = element_text(size = 10), plot.title = element_text(size = 12))

# 6. Assemble the upper row first, then combine it with the lower panel ----------
top_row <- cowplot::plot_grid(
  panel_a, panel_b, nrow = 1, labels = c("a", "b"), label_size = 15,
  align = "hv", axis = "tblr"
)
bottom_row <- cowplot::plot_grid(panel_c, labels = "c", label_size = 15)
figure_1 <- cowplot::plot_grid(top_row, bottom_row, ncol = 1, rel_heights = c(1.15, 1))

# 7. Save the figure and the numbers used in it ---------------------------------
# These commands run only when the user executes this script.
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
ggsave(file.path(figure_dir, "Figure_1.png"), figure_1,
       width = figure_width, height = figure_height, dpi = figure_dpi, bg = "white")
data.table::fwrite(site_means, file.path(figure_dir, "Figure_1_site_means.csv"), na = "")
data.table::fwrite(bar_summary, file.path(figure_dir, "Figure_1_land_cover_means.csv"), na = "")
data.table::fwrite(data.frame(mean_site_mean_EBR = mean_x,
                              mean_site_mean_constrained_EBR = mean_y,
                              n_sites = nrow(site_means)),
                   file.path(figure_dir, "Figure_1_reference_means.csv"), na = "")
data.table::fwrite(excluded_land_cover, file.path(figure_dir, "Figure_1_unmapped_sites.csv"), na = "")
if (interactive()) print(figure_1)
