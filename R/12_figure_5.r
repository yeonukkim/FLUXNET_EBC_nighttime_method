# Figure 5: all-site signed Delta LE summaries for G, 0.5G, and zero G.
# Use daily LE output from script 11, then source("R/12_figure_5.r").
source(file.path("R", "site_selection_helpers.r"), local = TRUE)
input_file <- file.path(Sys.getenv("EBC_DATA_DIR", "D:/EBC_study_data"), "G_sensitivity_daily.csv")
figure_dir <- file.path("results", "figures")
minimum_valid_days <- 1L
figure_width <- 8
figure_height <- 4
figure_dpi <- 300
base_font_size <- 12
bar_label_digits <- 2
scenario_names <- c("G", "G_05", "G_0")
scenario_labels <- c("G", "0.5G", "0G")
scenario_legend_labels <- expression(G, G %*% 0.5, G %*% 0)
scenario_colors <- c("G" = "#0072B2", "0.5G" = "#E69F00", "0G" = "#009E73")
packages <- c("data.table", "ggplot2")
missing_packages <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) stop("Install: ", paste(missing_packages, collapse = ", "))
library(ggplot2)
if (!file.exists(input_file)) stop("Run script 11 first")
if (length(minimum_valid_days) != 1L || !is.finite(minimum_valid_days) ||
    minimum_valid_days < 1 || minimum_valid_days != floor(minimum_valid_days)) stop("Invalid minimum day count")
daily <- data.table::fread(input_file, na.strings = c("", "NA"))
le_columns <- c(paste0("LE_CORR_this_study_", scenario_names), paste0("LE_CORR_M2013_", scenario_names))
required_fluxes <- c("LE_MDS_F", le_columns)
delta_columns <- sub("^LE_CORR_", "DELTA_LE_", le_columns)
if (!all(c("site_id", "Date", required_fluxes) %in% names(daily)))
  stop("Missing daily LE columns: run R/11_G_sensitivity_daily.r")
daily <- select_analysis_sites(exclude_snow_sites(daily))
if (anyNA(daily$site_id) || anyNA(daily$Date) ||
    anyDuplicated(daily[, .(site_id, Date)])) stop("Invalid site/date identifiers")
for (column in required_fluxes) {
  if (all(is.na(daily[[column]]))) data.table::set(daily, j = column, value = rep(NA_real_, nrow(daily)))
}
if (!all(vapply(daily[, required_fluxes, with = FALSE], is.numeric, logical(1)))) stop("Expected numeric LE columns")
# Common dates give all six series identical sites, counts, and weights.
paired <- Reduce(`&`, lapply(daily[, required_fluxes, with = FALSE], is.finite))
paired_daily <- data.table::copy(daily[paired])
# Signed daily difference, not an absolute value or percent. The upstream LE
# correction already uses script 02's EBR bounds; do not clamp Delta LE here.
for (i in seq_along(le_columns)) {
  data.table::set(paired_daily, j = delta_columns[i],
    value = paired_daily[[le_columns[i]]] - paired_daily$LE_MDS_F)
}
finite_deltas <- Reduce(`&`, lapply(paired_daily[, delta_columns, with = FALSE], is.finite))
paired_daily <- paired_daily[finite_deltas]
selection <- merge(daily[, .(n_input_days = .N), by = site_id],
  paired_daily[, .(n_days = .N), by = site_id], by = "site_id", all.x = TRUE)
selection[is.na(n_days), n_days := 0L]
selection[, selected := n_days >= minimum_valid_days]
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
data.table::fwrite(selection, file.path(figure_dir, "Figure_5_site_selection.csv"), na = "")
paired_daily <- paired_daily[site_id %in% selection[selected == TRUE, site_id]]
if (!nrow(paired_daily)) stop("No sites meet the common-day threshold")
site_means <- paired_daily[, c(list(n_days = .N), lapply(.SD, mean)),
                           by = site_id, .SDcols = delta_columns]
# Aggregate ALL eligible sites directly; no land-cover mapping or exclusion.
# Snow/ice exclusion above still applies. Do not average land-cover summaries.
assert_analysis_sites(site_means, "Figure 5")
site_means[, weight := sqrt(n_days)]
overall_means <- site_means[,
  c(list(n_sites = .N, n_days = sum(n_days), sum_weights = sum(weight)),
    lapply(.SD, function(v) sum(weight * v) / sum(weight))), .SDcols = delta_columns]
bar_data <- data.table::melt(overall_means,
  id.vars = c("n_sites", "n_days", "sum_weights"),
  measure.vars = delta_columns, variable.name = "series", value.name = "weighted_mean_delta_LE")
bar_data[, method := factor(ifelse(grepl("^DELTA_LE_this_study_", series), "This study", "M2013"),
                            levels = c("This study", "M2013"))]
bar_data[, scenario := factor(sub("^DELTA_LE_(this_study_|M2013_)", "", series),
                              levels = scenario_names, labels = scenario_labels)]
data.table::setorder(bar_data, method, scenario)
# Include zero and all signed bar heights.
plot_y_limits <- range(c(0, bar_data$weighted_mean_delta_LE), finite = TRUE)
if (diff(plot_y_limits) == 0) plot_y_limits <- plot_y_limits + c(-1, 1)
dodge <- position_dodge(width = 0.8)
figure_5 <- ggplot(bar_data, aes(x = method, y = weighted_mean_delta_LE, fill = scenario)) +
    geom_col(position = dodge, width = 0.7) +
    geom_hline(yintercept = 0, color = "grey50", linetype = "dashed", linewidth = 0.4) +
    geom_text(aes(label = sprintf(paste0("%.", bar_label_digits, "f"), weighted_mean_delta_LE),
                  vjust = ifelse(weighted_mean_delta_LE >= 0, -0.4, 1.3)),
              position = dodge, size = 3.3, show.legend = FALSE) +
    scale_fill_manual(values = scenario_colors, breaks = scenario_labels,
                      labels = scenario_legend_labels, drop = FALSE) +
    scale_x_discrete(drop = FALSE) +
    scale_y_continuous(limits = plot_y_limits, expand = expansion(mult = c(0.12, 0.18))) +
    labs(x = NULL, y = expression(Delta*LE~(W~m^{-2})), fill = NULL) +
    theme_classic(base_size = base_font_size) +
    theme(legend.position = "top", legend.justification = "left",
          plot.title = element_text(face = "bold", size = 12),
          axis.text.x = element_text(size = 10), plot.margin = margin(12, 12, 12, 12))
ggsave(file.path(figure_dir, "Figure_5.png"), figure_5,
       width = figure_width, height = figure_height, dpi = figure_dpi, bg = "white")
data.table::fwrite(site_means, file.path(figure_dir, "Figure_5_site_delta_LE_means.csv"), na = "")
data.table::fwrite(bar_data, file.path(figure_dir, "Figure_5_method_delta_LE_means.csv"), na = "")
if (interactive()) print(figure_5)
