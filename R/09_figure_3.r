source(file.path("R", "site_selection_helpers.r"), local = TRUE)

# Figure 3: land-cover means of original and closure-corrected daily LE.
# Run from the RStudio project root after generating the script-02 dataset:
# source("R/09_figure_3.r")
# Dependencies: data.table, ggplot2.

# 1. Editable settings ---------------------------------------------------------
input_file <- file.path(Sys.getenv("EBC_DATA_DIR", "D:/EBC_study_data"), "daily_energy_balance_with_OFC_DD.csv")
metadata_file <- file.path("results", "metadata", "meta_selected_sites.rds")
figure_dir <- file.path("results", "figures")
figure_width <- 12 # Inches.
figure_height <- 6.5
figure_dpi <- 300
base_font_size <- 12
show_bar_values <- TRUE
bar_label_digits <- 1

# All LE inputs are full-day mean flux densities in W m-2.
# ET (mm day-1) = LE * 86400 / lambda, assuming 1 kg m-2 water = 1 mm.
# Use a fixed lambda so the right axis is an exact rescaling of the left axis.
# This is an equivalent water depth, not a temperature-dependent ET estimate.
latent_heat_J_kg <- 2.45e6
seconds_per_day <- 86400
le_to_et <- seconds_per_day / latent_heat_J_kg # Approximately 0.03527.

# This named vector controls BOTH the bar order and legend order.
method_columns <- c(
  "Ori" = "LE",
  "This study" = "LE_CORR_this_study",
  "M2013" = "LE_CORR_mauder",
  "OFC-HH" = "LE_CORR_ONEFLUX_HH",
  "OFC-DD" = "LE_CORR_DD"
)
method_colors <- c(
  "Ori" = "#777777", "This study" = "#0072B2",
  "M2013" = "#E69F00", "OFC-HH" = "#009E73", "OFC-DD" = "#CC79A7"
)

# Same six study-specific groups as steps 05 and 06.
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

# Read the prepared daily product; cohort construction is step 03.
packages <- c("data.table", "ggplot2")
missing_packages <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) stop("Install required packages: ", paste(missing_packages, collapse = ", "))
library(ggplot2)
if (!is.finite(latent_heat_J_kg) || latent_heat_J_kg <= 0) stop("Invalid latent heat")
if (!file.exists(input_file)) stop("Run 03_common_site_cohort.r first")
daily_input <- select_analysis_sites(data.table::fread(input_file, na.strings = c("", "NA")))
le_columns <- unname(method_columns)
required <- c("site_id", "Date", le_columns)
if (!all(required %in% names(daily_input))) stop("Missing required daily LE columns")
if (anyDuplicated(daily_input[, .(site_id, Date)])) stop("Duplicate site/date records")
paired <- Reduce(`&`, lapply(daily_input[, le_columns, with = FALSE], is.finite))
daily_data <- daily_input[paired, required, with = FALSE]
assert_analysis_sites(daily_data, "Figure 3 paired dates")

# 3. Average within each site, then weight sites by sqrt(n_days) -----------------
# n_days is the count of shared valid DAILY observations, not the HH count from
# step 04. Every method uses exactly the same site weights and dates.
site_means <- daily_data[, c(list(n_days = .N), lapply(.SD, mean)),
                         by = site_id, .SDcols = le_columns]
site_means[, weight := sqrt(n_days)]
meta <- normalize_igbp(readRDS(metadata_file))
if (!all(c("site_id", "IGBP") %in% names(meta)) || anyNA(meta$site_id) ||
    anyDuplicated(meta$site_id)) stop("Invalid site metadata")
site_means[, IGBP := first_igbp(meta$IGBP[match(site_id, meta$site_id)])]
mapping <- data.table::rbindlist(lapply(names(land_cover_groups), function(group) {
  data.frame(IGBP = land_cover_groups[[group]], land_cover = group)
}))
if (anyDuplicated(mapping$IGBP)) stop("An IGBP code maps to multiple groups")
site_means[, land_cover := mapping$land_cover[match(IGBP, mapping$IGBP)]]

# Missing or unmapped first IGBP labels (including URB/WAT) are omitted,
# consistently with steps 05 and 06. They are retained in an exclusion table.
excluded_land_cover <- site_means[is.na(land_cover), .(site_id, IGBP, n_days)]
assert_analysis_sites(site_means[!is.na(land_cover)], "Land-cover figure")
group_means <- site_means[!is.na(land_cover),
  c(list(n_sites = .N, n_days = sum(n_days), sum_weights = sum(weight)),
    lapply(.SD, function(value) sum(weight * value) / sum(weight))),
  by = land_cover, .SDcols = le_columns]
if (!nrow(group_means)) stop("No sites map to the requested land-cover groups")
group_means[, land_cover := factor(land_cover, levels = names(land_cover_groups))]
data.table::setorder(group_means, land_cover)

bar_data <- data.table::melt(
  group_means, id.vars = c("land_cover", "n_sites", "n_days", "sum_weights"),
  measure.vars = le_columns, variable.name = "source_column", value.name = "LE_W_m2"
)
bar_data[, method := factor(names(method_columns)[match(as.character(source_column), le_columns)],
                            levels = names(method_columns))]
bar_data[, ET_mm_day := LE_W_m2 * le_to_et]
data.table::setorder(bar_data, land_cover, method)
message("Figure 3 uses ", sum(group_means$n_sites), " sites; ", nrow(excluded_land_cover),
        " sites have missing/unmapped first IGBP labels.")

# 4. Build the editable ggplot -------------------------------------------------
dodge <- position_dodge(width = 0.85)
figure_3 <- ggplot(bar_data, aes(x = land_cover, y = LE_W_m2, fill = method)) +
  geom_col(position = dodge, width = 0.78) +
  scale_fill_manual(values = method_colors, breaks = names(method_columns), drop = FALSE) +
  scale_x_discrete(labels = land_cover_labels, drop = FALSE) +
  scale_y_continuous(
    name = expression(LE~(W~m^{-2})),
    expand = expansion(mult = c(0.10, 0.16)),
    sec.axis = sec_axis(~ . * le_to_et, name = expression(ET~(mm~day^{-1})))
  ) +
  labs(x = NULL, fill = NULL,
       caption = sprintf("Site means weighted by sqrt(number of paired days); ET uses a fixed latent heat of %.2f MJ/kg.",
                         latent_heat_J_kg / 1e6)) +
  theme_classic(base_size = base_font_size) +
  theme(legend.position = "top", legend.justification = "left",
        axis.text.x = element_text(size = 10),
        axis.title.y.right = element_text(margin = margin(l = 10)),
        plot.caption = element_text(hjust = 0, size = 9),
        plot.margin = margin(12, 12, 12, 12))

if (show_bar_values) {
  figure_3 <- figure_3 + geom_text(
    aes(label = sprintf(paste0("%.", bar_label_digits, "f"), LE_W_m2),
        vjust = ifelse(LE_W_m2 >= 0, -0.4, 1.3)),
    position = dodge, size = 3.2, show.legend = FALSE
  )
}
# Negative LE is retained; no primary-axis limits remove data. The secondary
# axis is a conversion of the SAME values, not an independently scaled dataset.

# 5. Save when the user executes this script -----------------------------------
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
ggsave(file.path(figure_dir, "Figure_3.png"), figure_3,
       width = figure_width, height = figure_height, dpi = figure_dpi, bg = "white")
data.table::fwrite(site_means, file.path(figure_dir, "Figure_3_site_means.csv"), na = "")
data.table::fwrite(bar_data, file.path(figure_dir, "Figure_3_land_cover_means.csv"), na = "")
data.table::fwrite(excluded_land_cover, file.path(figure_dir, "Figure_3_unmapped_sites.csv"), na = "")
if (interactive()) print(figure_3)
