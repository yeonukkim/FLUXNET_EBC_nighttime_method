source(file.path("R", "site_selection_helpers.r"), local = TRUE)

# Figure 3: land-cover means of original and closure-corrected daily LE.
# Run from the RStudio project root after generating the script-3 dataset:
# source("R/7_figure_3.r")
# Dependencies: data.table, ggplot2.
# Script preparation only: this code has not been executed.

# 1. Editable settings ---------------------------------------------------------
input_file <- "D:/EBC_study_data/daily_energy_balance.csv"
fluxnet_dir <- Sys.getenv("FLUXNET_DATA_DIR", "D:/FLUXNET_DATA_20261130/extracted")
# Save the left-joined dataset separately; do not overwrite script 3's output.
joined_file <- "D:/EBC_study_data/daily_energy_balance_with_OFC_DD.csv"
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

# Same six study-specific groups as scripts 2.1 and 4.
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

# 2. Read input and left-join the independently corrected daily ONEFlux LE -------
packages <- c("data.table", "ggplot2")
missing_packages <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) stop("Install required packages: ", paste(missing_packages, collapse = ", "))
library(ggplot2)
if (!is.finite(latent_heat_J_kg) || latent_heat_J_kg <= 0) stop("Invalid latent heat")
if (!file.exists(input_file)) stop("Run script 3 first; missing: ", input_file)
if (!file.exists(metadata_file)) stop("Run script 1 first; missing: ", metadata_file)
if (!dir.exists(fluxnet_dir)) stop("Missing FLUXNET data directory: ", fluxnet_dir)
daily_input <- data.table::fread(input_file, na.strings = c("", "NA"))
daily_input <- exclude_snow_sites(daily_input)
le_columns <- unname(method_columns)
required <- c("site_id", "Date", le_columns)
if (!all(setdiff(required, "LE_CORR_DD") %in% names(daily_input))) stop("Missing required daily LE columns")
if (!nrow(daily_input)) stop("The daily dataset is empty")
daily_input[, Date := as.character(Date)]
parsed_date <- as.Date(daily_input$Date, format = "%Y-%m-%d")
if (anyNA(parsed_date) || any(format(parsed_date, "%Y-%m-%d") != daily_input$Date)) stop("Invalid input Date labels")
if (anyNA(daily_input$site_id) || anyNA(daily_input$Date) ||
    anyDuplicated(daily_input[, c("site_id", "Date"), with = FALSE])) stop("Missing or duplicate site/date identifiers")

read_oneflux_dd <- function(file) {
  header_line <- readLines(file, n = 1L, warn = FALSE)
  if (!length(header_line)) stop("Empty DD file: ", file)
  header <- names(data.table::fread(text = header_line, nrows = 0L, showProgress = FALSE))
  if (!"TIMESTAMP" %in% header || anyDuplicated(header)) stop("Invalid DD header: ", file)
  columns <- intersect(c("TIMESTAMP", "LE_CORR"), header)
  dd <- withCallingHandlers(data.table::fread(
    file, select = columns, colClasses = list(character = "TIMESTAMP"),
    na.strings = c("", "NA", "-9999"), showProgress = FALSE
  ), warning = function(w) stop(conditionMessage(w), call. = FALSE))
  dates <- as.Date(dd$TIMESTAMP, format = "%Y%m%d")
  if (anyNA(dates) || any(format(dates, "%Y%m%d") != dd$TIMESTAMP)) stop("Invalid daily timestamps: ", file)
  values <- rep(NA_real_, nrow(dd))
  if ("LE_CORR" %in% names(dd)) {
    values <- suppressWarnings(as.numeric(dd$LE_CORR))
    if (any(is.na(values) & !is.na(dd$LE_CORR))) stop("Nonnumeric LE_CORR: ", file)
    values[!is.finite(values) | values == -9999] <- NA_real_
  }
  # DD LE_CORR is already a daily mean in W m-2; do not average or integrate it.
  data.table::data.table(Date = format(dates, "%Y-%m-%d"), LE_CORR_DD = values)
}

dd_files <- sort(list.files(fluxnet_dir, pattern = "_FLUXNET_FLUXMET_DD_.*\\.csv$",
                            recursive = TRUE, full.names = TRUE))
filename_pattern <- "^.*_([A-Za-z]{2}-[A-Za-z0-9]+)_FLUXNET_FLUXMET_DD_.*[.]csv$"
if (any(!grepl(filename_pattern, basename(dd_files)))) stop("Unexpected DD filename")
dd_site_ids <- sub(filename_pattern, "\\1", basename(dd_files))
site_ids <- unique(daily_input$site_id)
daily_input[, LE_CORR_DD := NA_real_]
join_audit <- vector("list", length(site_ids))
for (i in seq_along(site_ids)) {
  id <- site_ids[i]
  files <- dd_files[dd_site_ids == id]
  rows <- which(daily_input$site_id == id)
  matched_dates <- 0L
  detail <- ""
  if (length(files)) {
    # Collapse identical file-version records. Conflicting values for the same
    # site/date require resolution; do not silently average corrected products.
    dd <- unique(data.table::rbindlist(lapply(files, read_oneflux_dd)))
    if (anyDuplicated(dd$Date)) stop("Conflicting DD records for site ", id, "; resolve file versions")
    index <- match(daily_input$Date[rows], dd$Date)
    matched_dates <- sum(!is.na(index))
    data.table::set(daily_input, i = rows, j = "LE_CORR_DD", value = dd$LE_CORR_DD[index])
    if (!any(is.finite(dd$LE_CORR_DD))) detail <- "No finite DD LE_CORR values (column may be absent)"
  } else {
    detail <- "No matching FLUXMET_DD file"
  }
  join_audit[[i]] <- data.frame(
    site_id = id, n_input_days = length(rows), n_DD_files = length(files),
    n_matched_dates = matched_dates,
    n_finite_LE_CORR_DD = sum(is.finite(daily_input$LE_CORR_DD[rows])),
    source_files = paste(files, collapse = "; "), detail = detail
  )
}
join_audit <- data.table::rbindlist(join_audit)
# This is a true left join: original rows/order remain, and unmatched DD = NA.
# Save all joined rows before any common-date filtering for Figure 3.
dir.create(dirname(joined_file), recursive = TRUE, showWarnings = FALSE)
data.table::fwrite(daily_input, joined_file, na = "")
data.table::fwrite(join_audit, file.path(dirname(joined_file), "Figure_3_DD_join_audit.csv"), na = "")
if (!all(vapply(daily_input[, le_columns, with = FALSE], is.numeric, logical(1)))) stop("LE columns must be numeric")

# Complete paired dates prevent method differences from reflecting unequal
# coverage (e.g. missing ONEFlux corrections). Do not filter by EBR or sign.
paired <- Reduce(`&`, lapply(daily_input[, le_columns, with = FALSE], is.finite))
daily_data <- daily_input[paired, required, with = FALSE]
message("Using ", nrow(daily_data), " paired site-days; omitted ", sum(!paired),
        " rows missing at least one finite LE value.")
if (!nrow(daily_data)) stop("No dates have finite LE for all five methods; inspect the DD join audit")

# 3. Average within each site, then weight sites by sqrt(n_days) -----------------
# n_days is the count of shared valid DAILY observations, not the HH count from
# script 2. Every method uses exactly the same site weights and dates.
site_means <- daily_data[, c(list(n_days = .N), lapply(.SD, mean)),
                         by = site_id, .SDcols = le_columns]
site_means[, weight := sqrt(n_days)]
meta <- readRDS(metadata_file)
if (!all(c("site_id", "IGBP") %in% names(meta)) || anyNA(meta$site_id) ||
    anyDuplicated(meta$site_id)) stop("Invalid site metadata")
site_means[, IGBP := trimws(as.character(meta$IGBP[match(site_id, meta$site_id)]))]
mapping <- data.table::rbindlist(lapply(names(land_cover_groups), function(group) {
  data.frame(IGBP = land_cover_groups[[group]], land_cover = group)
}))
if (anyDuplicated(mapping$IGBP)) stop("An IGBP code maps to multiple groups")
site_means[, land_cover := mapping$land_cover[match(IGBP, mapping$IGBP)]]

# Missing, multi-valued, and unmapped IGBP labels (including URB/WAT) are omitted,
# consistently with scripts 2.1 and 4. They are retained in an exclusion table.
excluded_land_cover <- site_means[is.na(land_cover), .(site_id, IGBP, n_days)]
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
        " sites have missing/multiple/unmapped IGBP labels.")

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
ggsave(file.path(figure_dir, "Figure_3.pdf"), figure_3,
       width = figure_width, height = figure_height, bg = "white")
data.table::fwrite(site_means, file.path(figure_dir, "Figure_3_site_means.csv"), na = "")
data.table::fwrite(bar_data, file.path(figure_dir, "Figure_3_land_cover_means.csv"), na = "")
data.table::fwrite(excluded_land_cover, file.path(figure_dir, "Figure_3_unmapped_sites.csv"), na = "")
print(figure_3)
