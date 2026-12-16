# Clear environment
rm(list = ls())

## Complete Expanded Statistical, Day-Shuffle Surrogate, Figure-Generation, and Causal BOCPD Script
## Formatted for Metrologia submission (strict 'Quantity/unit' axes & table headings, British English)

library(tidyverse)
library(data.table)
library(lubridate)
library(readr)
library(stringr)
library(geosphere)
library(maps)
library(fitdistrplus)
library(gridExtra)
library(scales)
library(extrafont)

filter <- dplyr::filter
select <- dplyr::select

getCurrentFileLocation <- function() {
  this_file <- commandArgs() %>%
    tibble::enframe(name = NULL) %>%
    tidyr::separate(col = value, into = c("key", "value"), sep = "=", fill = "right") %>%
    dplyr::filter(key == "--file") %>%
    dplyr::pull(value)
  if (length(this_file) == 0) {
    if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
      this_file <- rstudioapi::getSourceEditorContext()$path
    } else {
      return(getwd())
    }
  }
  return(dirname(this_file))
}

setwd(getCurrentFileLocation())
loadfonts(device = "pdf", quiet = TRUE)

exp_dir     <- "CPD_Darwin_2014_Expanded_Analysis"
dir.create(exp_dir, showWarnings = FALSE)
def_dir     <- "Definitions"
has_def_dir <- dir.exists(def_dir)

copy_to_definitions <- function(file_path) {
  if (has_def_dir && file.exists(file_path)) {
    file.copy(file_path, file.path(def_dir, basename(file_path)), overwrite = TRUE)
  }
}

while (sink.number() > 0) sink()
sink(file.path(exp_dir, "Expanded_CPA_Analysis_Log.txt"), split = TRUE)

bigger_theme <- theme_classic(base_size = 18) +
  theme(
    plot.title   = element_text(hjust = 0.5, size = 18, colour = "black", face = "bold"),
    axis.title   = element_text(size = 18, colour = "black"),
    axis.text    = element_text(size = 16, colour = "black"),
    axis.ticks   = element_line(colour = "black", linewidth = 0.8),
    axis.line    = element_line(colour = "black", linewidth = 0.8),
    legend.text  = element_text(size = 15, colour = "black"),
    legend.title = element_text(size = 16, colour = "black", face = "bold"),
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.8),
    strip.text   = element_text(size = 16, colour = "black", face = "bold")
  )

# ==============================================================================
# Helper Functions (Math Italic Labels, Comma Axes, Metrologia LaTeX Tables, CP Linking)
# ==============================================================================

math_label_vec <- c(
  "GPS Error"        = "tilde(italic(e))[italic(H)]",
  "horizontal_error" = "italic(e)[italic(H)]",
  "Bx"               = "tilde(italic(B))[italic(x)]",
  "By"               = "tilde(italic(B))[italic(y)]",
  "Bz"               = "tilde(italic(B))[italic(z)]",
  "VTEC"             = "widetilde(VTEC)",
  "TEC"              = "widetilde(VTEC)",
  "ap"               = "italic(ap)",
  "Kp"               = "italic(Kp)"
)

parse_math_labels <- function(x) {
  mapped <- ifelse(x %in% names(math_label_vec), math_label_vec[as.character(x)], as.character(x))
  parse(text = mapped)
}

format_latex_var <- function(val, tilde_resid = FALSE) {
  val_chr <- as.character(val)
  if (tilde_resid) {
    dplyr::case_when(
      val_chr %in% c("horizontal_error", "horizontal error") ~ "$\\tilde{e}_H$",
      val_chr == "Bx"   ~ "$\\tilde{B}_x$",
      val_chr == "By"   ~ "$\\tilde{B}_y$",
      val_chr == "Bz"   ~ "$\\tilde{B}_z$",
      val_chr == "VTEC" ~ "$\\widetilde{VTEC}$",
      val_chr == "ap"   ~ "$ap$",
      val_chr == "Kp"   ~ "$Kp$",
      TRUE              ~ str_replace_all
      
      (val_chr, "_", " ")
    )
  } else {
    dplyr::case_when(
      val_chr %in% c("horizontal_error", "horizontal error") ~ "$e_H/\\text{m}$",
      val_chr == "Bx"   ~ "$B_x (\\text{nT})$",
      val_chr == "By"   ~ "$B_y (\\text{nT})$",
      val_chr == "Bz"   ~ "$B_z (\\text{nT})$",
      val_chr == "VTEC" ~ "$VTEC (\\text{TECU})$",
      val_chr == "ap"   ~ "$ap (2\\text{ nT})$",
      val_chr == "Kp"   ~ "$Kp$",
      TRUE              ~ str_replace_all(val_chr, "_", " ")
    )
  }
}

format_latex_scientific <- function(val, threshold = 2.2e-16) {
  val <- as.numeric(val)
  if (is.na(val)) return("N/A")
  if (val < threshold) return("$< 2.2 \\times 10^{-16}$")
  if (val < 0.001) {
    sci   <- sprintf("%.2e", val)
    parts <- unlist(strsplit(sci, "e"))
    return(paste0("$", parts[1], " \\times 10^{", as.integer(parts[2]), "}$"))
  }
  paste0("$", formatC(val, format = "f", digits = 4, big.mark = ","), "$")
}

df_to_metrologia_table <- function(df, caption = "Table Caption", label = "tab:my_label",
                                   digits = 2, col_formats = NULL, col_headers = NULL,
                                   tilde_vars = FALSE, file_out = NULL) {
  nc <- ncol(df)
  if (!is.null(col_headers) && length(col_headers) == nc) {
    headers <- paste0(col_headers, collapse = " & ")
  } else {
    headers <- paste0(str_replace_all(colnames(df), "_", " "), collapse = " & ")
  }
  
  rows <- apply(df, 1, function(row) {
    formatted_cells <- sapply(seq_along(row), function(i) {
      col_name <- colnames(df)[i]
      val      <- row[i]
      if (is.na(val) || val == "NA") return("N/A")
      if (!is.null(col_formats) && col_name %in% names(col_formats)) {
        rule <- col_formats[[col_name]]
        if (is.function(rule)) return(rule(val))
        if (rule == "string")  return(format_latex_var(val, tilde_resid = tilde_vars))
        if (rule == "raw")     return(as.character(val))
        if (rule == "integer") return(paste0("$", format(as.integer(val), big.mark = ",", scientific = FALSE, trim = TRUE), "$"))
        digits_val <- suppressWarnings(as.integer(sub("%.([0-9]+)f.*", "\\1", rule)))
        if (is.na(digits_val)) digits_val <- digits
        return(paste0("$", formatC(as.numeric(val), format = "f", digits = digits_val, big.mark = ","), "$"))
      }
      as.character(val)
    })
    paste0(paste0(formatted_cells, collapse = " & "), " \\\\")
  })
  
  latex_output <- sprintf(
    "\\begin{table}
\\caption{%s}\\label{%s}
\\begin{tabular}{%s}
\\hline
%s \\\\
\\hline
%s
\\hline
\\end{tabular}
\\end{table}",
    caption, label, paste0(rep("c", nc), collapse = ""), headers, paste0(rows, collapse = "\n")
  )
  
  if (!is.null(file_out)) {
    writeLines(latex_output, file_out)
    cat(sprintf("LaTeX table written to: %s\n", file_out))
  }
  return(latex_output)
}

draw_comma_axes <- function(side_vec = c(1, 2)) {
  for (s in side_vec) {
    ticks <- axTicks(s)
    labs  <- format(ticks, big.mark = ",", scientific = FALSE, trim = TRUE)
    axis(s, at = ticks, labels = labs)
  }
}

link_cause_effect_cps <- function(cause_cps_sec, effect_cps_sec, max_lag_sec) {
  cause_cps_sec  <- sort(na.omit(as.numeric(cause_cps_sec)))
  effect_cps_sec <- sort(na.omit(as.numeric(effect_cps_sec)))
  if (length(cause_cps_sec) == 0 || length(effect_cps_sec) == 0) return(tibble())
  
  candidates <- expand_grid(
    cause_idx  = seq_along(cause_cps_sec),
    effect_idx = seq_along(effect_cps_sec)
  ) %>%
    mutate(
      t_cause_B_sec    = cause_cps_sec[cause_idx],
      t_effect_GPS_sec = effect_cps_sec[effect_idx],
      delay_sec        = t_effect_GPS_sec - t_cause_B_sec
    ) %>%
    filter(delay_sec >= 0 & delay_sec <= max_lag_sec) %>%
    arrange(delay_sec, t_cause_B_sec)
  
  if (nrow(candidates) == 0) return(tibble())
  
  used_cause   <- rep(FALSE, length(cause_cps_sec))
  used_effect  <- rep(FALSE, length(effect_cps_sec))
  matched_rows <- list()
  
  for (i in seq_len(nrow(candidates))) {
    c_i <- candidates$cause_idx[i]
    e_i <- candidates$effect_idx[i]
    if (!used_cause[c_i] && !used_effect[e_i]) {
      used_cause[c_i]  <- TRUE
      used_effect[e_i] <- TRUE
      matched_rows[[length(matched_rows) + 1]] <- candidates[i, ]
    }
  }
  
  bind_rows(matched_rows) %>%
    arrange(t_cause_B_sec) %>%
    mutate(
      pair_id     = row_number(),
      DOY_approx  = floor(t_cause_B_sec / 86400) + 1,
      delay_min   = delay_sec / 60,
      delay_hours = delay_sec / 3600
    )
}

fit_best_delay_dist <- function(delays_sec) {
  d_pos <- pmax(as.numeric(delays_sec), 1.0)
  n_d   <- length(d_pos)
  scale_factor <- 1000.0
  d_scaled     <- d_pos / scale_factor
  jacobian_aic <- 2.0 * n_d * log(scale_factor)
  
  aic_weib <- tryCatch(fitdist(d_scaled, "weibull")$aic + jacobian_aic, error = function(e) Inf)
  aic_gam  <- tryCatch(fitdist(d_scaled, "gamma")$aic   + jacobian_aic, error = function(e) Inf)
  aic_norm <- tryCatch(fitdist(d_pos,    "norm")$aic,                   error = function(e) Inf)
  
  aics <- c(Weibull = aic_weib, Gamma = aic_gam, Normal = aic_norm)
  names(which.min(aics))
}

# ==============================================================================
# 0. Figure 1: Regional Station Map (Darwin IGS and Kakadu INTERMAGNET)
# ==============================================================================
cat("\n==============================================================================\n")
cat("0. Generating Figure 1: Regional Station Map (Darwin & Kakadu)\n")
cat("==============================================================================\n")

aus_map <- map_data("world", region = "Australia")
stations_df <- tibble(
  Station = c("Darwin IGS GNSS (darw)\n12.844°S, 131.133°E",
              "Kakadu INTERMAGNET (KDU)\n12.686°S, 132.472°E"),
  lon     = c(131.132744, 132.472000),
  lat     = c(-12.843697, -12.686000),
  nudge_y = c(-0.34, 0.34)
)
sep_km <- round(distGeo(c(131.132744, -12.843697), c(132.472, -12.686)) / 1000, 0)

p_map <- ggplot() +
  geom_polygon(data = aus_map, aes(x = long, y = lat, group = group),
               fill = "grey92", colour = "grey35", linewidth = 0.6) +
  geom_segment(aes(x = 131.132744, y = -12.843697, xend = 132.472, yend = -12.686),
               colour = "firebrick", linewidth = 1.2, linetype = "dashed") +
  geom_point(data = stations_df, aes(x = lon, y = lat), size = 4.5, shape = 21,
             fill = c("royalblue", "darkorange"), colour = "black", stroke = 1.1) +
  geom_label(data = stations_df, aes(x = lon, y = lat + nudge_y, label = Station),
             size = 4.5, fontface = "bold", fill = "white", alpha = 0.9) +
  annotate("text", x = 133.5, y = -13, label = paste0(sep_km, " km separation"),
           colour = "firebrick", fontface = "bold", size = 5) +
  scale_x_continuous(labels = function(x) format(x, trim = TRUE)) +
  scale_y_continuous(labels = function(y) format(abs(y), trim = TRUE)) +
  coord_quickmap(xlim = c(129.5, 135.0), ylim = c(-15.0, -10.8)) +
  labs(
    title    = "Study Region: Top End of Northern Territory, Australia",
    subtitle = "Sub-Equatorial Region (Magnetic Dip Latitude ~ -22°)",
    x        = "Geographic longitude (°E)",
    y        = "Geographic latitude (°S)"
  ) +
  bigger_theme

map_pdf <- file.path(exp_dir, "Regional_Map_Darwin_Kakadu.pdf")
ggsave(map_pdf, plot = p_map, width = 9.5, height = 6.5, device = cairo_pdf)
ggsave(file.path(exp_dir, "Regional_Map_Darwin_Kakadu.png"), plot = p_map, width = 9.5, height = 6.5, dpi = 300)
copy_to_definitions(map_pdf)

# ==============================================================================
# 1. Descriptive Statistics & Correlation Matrices (e_H, Bx, By, Bz, VTEC, ap, Kp)
# ==============================================================================
cat("\n==============================================================================\n")
cat("1. Descriptive Statistics & Correlation Matrices (e_H, Bx, By, Bz, VTEC, ap, Kp)\n")
cat("==============================================================================\n")

epoch_bin_sec   <- 300
cause_cols      <- c("Bx", "By", "Bz", "VTEC", "ap")
max_lag_default <- 14400

full_merged_df <- read_csv(file.path(paste0("CPD_Darwin_2014_Bx_", epoch_bin_sec), "kp_file.csv"),
                           show_col_types = FALSE)
binned_det_df  <- read_csv(file.path(paste0("CPD_Darwin_2014_Bx_", epoch_bin_sec), "Darwin_2014_Binned_Detrended_300.csv"),
                           show_col_types = FALSE)

if (!"ap" %in% colnames(full_merged_df) && file.exists("kp_2014.txt")) {
  kp_lines <- readLines("kp_2014.txt")
  kp_lines <- kp_lines[!grepl("^#", kp_lines)]
  kp_raw   <- read.table(text = kp_lines, header = FALSE)
  kp_2014  <- kp_raw %>%
    filter(V1 == 2014) %>%
    select(y = V1, m = V2, d = V3,
           ap0 = V16, ap3 = V17, ap6 = V18, ap9 = V19,
           ap12 = V20, ap15 = V21, ap18 = V22, ap21 = V23) %>%
    pivot_longer(cols = starts_with("ap"), names_to = "block_str", values_to = "ap") %>%
    mutate(kp_block = as.numeric(sub("ap", "", block_str)))
  full_merged_df <- full_merged_df %>%
    mutate(kp_block = floor(total_seconds_day / 10800) * 3) %>%
    left_join(kp_2014, by = c("y", "m", "d", "kp_block"))
}

vars_all <- intersect(c("horizontal_error", "Bx", "By", "Bz", "VTEC", "ap", "Kp"), colnames(full_merged_df))

desc_stats_all <- map_dfr(vars_all, function(v) {
  x    <- na.omit(as.numeric(full_merged_df[[v]]))
  n    <- length(x); m <- mean(x); s <- sd(x)
  skew <- sum((x - m)^3 / s^3) / n
  kurt <- sum((x - m)^4 / s^4) / n - 3
  tibble(
    Variable = v, N = n, Min = min(x), Q1 = quantile(x, 0.25), Median = median(x),
    Mean = m, Q3 = quantile(x, 0.75), Max = max(x), Variance = var(x), SD = s,
    IQR = IQR(x), MAD = mad(x), Skewness = skew, Kurtosis = kurt
  )
})

print(desc_stats_all)
write_csv(desc_stats_all, file.path(exp_dir, "Descriptive_Statistics_All_Variables.csv"))

cor_pearson  <- cor(full_merged_df[, vars_all], use = "pairwise.complete.obs", method = "pearson")
cor_spearman <- cor(full_merged_df[, vars_all], use = "pairwise.complete.obs", method = "spearman")

cat("\n--- Pearson Correlation Matrix ---\n")
print(round(cor_pearson, 4))
cat("\n--- Spearman Rank Correlation Matrix ---\n")
print(round(cor_spearman, 4))

write_csv(as_tibble(cor_pearson, rownames = "Variable"), file.path(exp_dir, "Correlation_Matrix_Pearson.csv"))
write_csv(as_tibble(cor_spearman, rownames = "Variable"), file.path(exp_dir, "Correlation_Matrix_Spearman.csv"))

# ==============================================================================
# 1B. Metrologia Figures 3, 4, and 5 (Unfiltered Time Series, Density, Boxplots)
# ==============================================================================
cat("\n==============================================================================\n")
cat("1B. Regenerating Figures (Time Series, Density Plots, Boxplots) in Quantity/unit format\n")
cat("==============================================================================\n")

# Full-Year Time Series (Quantity/unit labels)
ts_pdf_path <- file.path(exp_dir, "GPS_Bxyz_DOY_Time_Series_Unfiltered.pdf")
cairo_pdf(file = ts_pdf_path, width = 12, height = 8)
par(mfrow = c(2, 2), mar = c(4.5, 5, 3.5, 1.5) + 0.1)

plot(full_merged_df$time, full_merged_df$horizontal_error, type = "l", col = "blue", axes = FALSE,
     main = expression(bold("GPS Horizontal Error " * italic(e)[italic(H)] * " (m) in 2014 (Unfiltered)")),
     xlab = "Time in 2014 (d)", ylab = expression("Horizontal error " * italic(e)[italic(H)] * " (m)"))
draw_comma_axes(c(1, 2)); box()

plot(full_merged_df$time, full_merged_df$Bx, type = "l", col = "red", axes = FALSE,
     main = expression(bold(italic(B)[italic(x)] * " (nT) in 2014")),
     xlab = "Time in 2014 (d)", ylab = expression(italic(B)[italic(x)] * " (nT)"))
draw_comma_axes(c(1, 2)); box()

plot(full_merged_df$time, full_merged_df$By, type = "l", col = "darkgreen", axes = FALSE,
     main = expression(bold(italic(B)[italic(y)] * " (nT) in 2014")),
     xlab = "Time in 2014 (d)", ylab = expression(italic(B)[italic(y)] * " (nT)"))
draw_comma_axes(c(1, 2)); box()

plot(full_merged_df$time, full_merged_df$Bz, type = "l", col = "purple", axes = FALSE,
     main = expression(bold(italic(B)[italic(z)] * " (nT) in 2014")),
     xlab = "Time in 2014 (d)", ylab = expression(italic(B)[italic(z)] * " (nT)"))
draw_comma_axes(c(1, 2)); box()

par(mfrow = c(1, 1))
dev.off()
copy_to_definitions(ts_pdf_path)

# Empirical Kernel Density Plots (Quantity/unit labels)
dens_pdf_path <- file.path(exp_dir, "GPS_Bxyz_Density_Plots_Unfiltered.pdf")
cairo_pdf(file = dens_pdf_path, width = 10, height = 8)
par(mfrow = c(2, 2), mar = c(4.5, 5, 3.5, 1.5) + 0.1)

plot(density(na.omit(full_merged_df$horizontal_error)), axes = FALSE,
     main = expression(bold("Probability density: Horizontal Error " * italic(e)[italic(H)] * " (m)")),
     xlab = expression("Horizontal error " * italic(e)[italic(H)] * " (m)"),
     ylab = expression("Probability density (m"^-1 * ")"))
draw_comma_axes(c(1, 2)); box()

plot(density(na.omit(full_merged_df$Bx)), axes = FALSE,
     main = expression(bold("Probability density: " * italic(B)[italic(x)] * " (nT)")),
     xlab = expression(italic(B)[italic(x)] * " (nT)"),
     ylab = expression("Probability density (nT"^-1 * ")"))
draw_comma_axes(c(1, 2)); box()

plot(density(na.omit(full_merged_df$By)), axes = FALSE,
     main = expression(bold("Probability density: " * italic(B)[italic(y)] * " (nT)")),
     xlab = expression(italic(B)[italic(y)] * " (nT)"),
     ylab = expression("Probability density (nT"^-1 * ")"))
draw_comma_axes(c(1, 2)); box()

plot(density(na.omit(full_merged_df$Bz)), axes = FALSE,
     main = expression(bold("Probability density: " * italic(B)[italic(z)] * " (nT)")),
     xlab = expression(italic(B)[italic(z)] * " (nT)"),
     ylab = expression("Probability density (nT"^-1 * ")"))
draw_comma_axes(c(1, 2)); box()

par(mfrow = c(1, 1))
dev.off()
copy_to_definitions(dens_pdf_path)

# Interquartile Boxplots (Quantity/unit labels)
box_pdf_path <- file.path(exp_dir, "GPS_Bxyz_Boxplots_Unfiltered.pdf")
cairo_pdf(file = box_pdf_path, width = 10, height = 8)
par(mfrow = c(2, 2), mar = c(4.5, 5, 3.5, 1.5) + 0.1)

boxplot(full_merged_df$horizontal_error, axes = FALSE,
        main = expression(bold("Boxplot: Horizontal Error " * italic(e)[italic(H)] * " (m)")),
        ylab = expression("Horizontal error " * italic(e)[italic(H)] * " (m)"))
draw_comma_axes(2); box()

boxplot(full_merged_df$Bx, axes = FALSE,
        main = expression(bold("Boxplot: " * italic(B)[italic(x)] * " (nT)")),
        ylab = expression(italic(B)[italic(x)] * " (nT)"))
draw_comma_axes(2); box()

boxplot(full_merged_df$By, axes = FALSE,
        main = expression(bold("Boxplot: " * italic(B)[italic(y)] * " (nT)")),
        ylab = expression(italic(B)[italic(y)] * " (nT)"))
draw_comma_axes(2); box()

boxplot(full_merged_df$Bz, axes = FALSE,
        main = expression(bold("Boxplot: " * italic(B)[italic(z)] * " (nT)")),
        ylab = expression(italic(B)[italic(z)] * " (nT)"))
draw_comma_axes(2); box()

par(mfrow = c(1, 1))
dev.off()
copy_to_definitions(box_pdf_path)

# ==============================================================================
# 2. Load Canonical Validated Onset CPs & Build Consolidated 5x2 Multi-Panel Plot
# ==============================================================================
cat("\n==============================================================================\n")
cat("2. Loading Canonical Onset CPs & Building Consolidated 5x2 Multi-Panel Plot\n")
cat("==============================================================================\n")

cp_gps_df <- read_csv(
  file.path(paste0("CPD_Darwin_2014_Bx_", epoch_bin_sec),
            paste0("ChangePoints_GPS_Horizontal_Error_", epoch_bin_sec, ".csv")),
  show_col_types = FALSE
)

M_E_gps       <- nrow(cp_gps_df)
W95_gps_sec   <- median(cp_gps_df$ci95_width_sec, na.rm = TRUE)
W95_gps_min   <- W95_gps_sec / 60.0
cat(sprintf("Validated GPS e_H Onset CPs: M_E = %d, Median 95%% CI Width = %.2f s (%.2f min)\n",
            M_E_gps, W95_gps_sec, W95_gps_min))

cp_cause_list     <- list()
linked_pairs_list <- list()

for (comp in cause_cols) {
  comp_dir <- paste0("CPD_Darwin_2014_", comp, "_", epoch_bin_sec)
  cp_df    <- read_csv(file.path(comp_dir, paste0("ChangePoints_Geomagnetic_", comp, "_", epoch_bin_sec, ".csv")),
                       show_col_types = FALSE) %>%
    mutate(Cause_Component = comp)
  cp_cause_list[[comp]] <- cp_df
  
  linked_pairs_list[[comp]] <- link_cause_effect_cps(
    cause_cps_sec  = cp_df$cp_time_sec,
    effect_cps_sec = cp_gps_df$cp_time_sec,
    max_lag_sec    = max_lag_default
  ) %>% mutate(Cause_Component = comp)
}

all_cause_cps_df    <- bind_rows(cp_cause_list)
all_linked_pairs_df <- bind_rows(linked_pairs_list) %>%
  mutate(Cause_Component = factor(Cause_Component, levels = cause_cols))

kw_test    <- kruskal.test(delay_sec ~ Cause_Component, data = all_linked_pairs_df)
anova_test <- summary(aov(delay_sec ~ Cause_Component, data = all_linked_pairs_df))
cat(sprintf("Kruskal-Wallis test across 5 components: chi-squared = %.4f, df = %d, p-value = %.4g\n",
            kw_test$statistic, kw_test$parameter, kw_test$p.value))
print(anova_test)

kw_p_latex <- if (kw_test$p.value < 0.001) {
  sub("^\\$(.*)\\$$", "\\1", format_latex_scientific(kw_test$p.value))
} else {
  formatC(kw_test$p.value, format = "f", digits = 4)
}

scalars_tex <- c(
  sprintf("\\newcommand{\\MEgps}{%s}",      format(M_E_gps, big.mark = ",", trim = TRUE)),
  sprintf("\\newcommand{\\WgpsCI}{%s}",     formatC(W95_gps_sec, format = "f", digits = 2, big.mark = ",")),
  sprintf("\\newcommand{\\WgpsCImin}{%s}",  formatC(W95_gps_min, format = "f", digits = 2)),
  sprintf("\\newcommand{\\rPehVTEC}{%s}",   formatC(cor_pearson["horizontal_error", "VTEC"],  format = "f", digits = 4)),
  sprintf("\\newcommand{\\rSehVTEC}{%s}",   formatC(cor_spearman["horizontal_error", "VTEC"], format = "f", digits = 4)),
  sprintf("\\newcommand{\\rPehBx}{%s}",     formatC(cor_pearson["horizontal_error", "Bx"],    format = "f", digits = 4)),
  sprintf("\\newcommand{\\rPehap}{%s}",     formatC(cor_pearson["horizontal_error", "ap"],    format = "f", digits = 4)),
  sprintf("\\newcommand{\\KWchisq}{%s}",    formatC(as.numeric(kw_test$statistic), format = "f", digits = 2)),
  sprintf("\\newcommand{\\KWpval}{%s}",     kw_p_latex)
)
writeLines(scalars_tex, file.path(exp_dir, "Manuscript_Scalars.tex"))

# Consolidated 5x2 Multi-Panel Plot with Metrologia Quantity/unit Axes
comp_multi_pdf <- file.path(exp_dir, paste0("Composite_Component_Delay_Box_PDF_", epoch_bin_sec, ".pdf"))
cairo_pdf(file = comp_multi_pdf, width = 12.5, height = 15.5)
par(mfrow = c(5, 2), mar = c(4.2, 5.0, 3.0, 1.5) + 0.1)
panel_letters <- c("(a)", "(b)", "(c)", "(d)", "(e)")

for (idx in seq_along(cause_cols)) {
  comp       <- cause_cols[idx]
  delays_sec <- all_linked_pairs_df %>% filter(Cause_Component == comp) %>% pull(delay_sec)
  n_p        <- length(delays_sec)
  d_mean     <- mean(delays_sec)
  d_sd       <- sd(delays_sec)
  d_dens     <- density(delays_sec, from = 0, to = max_lag_default)
  mean_fmt   <- format(round(d_mean, 1), big.mark = ",", nsmall = 1, trim = TRUE)
  sd_fmt     <- format(round(d_sd, 1),   big.mark = ",", nsmall = 1, trim = TRUE)
  plett      <- panel_letters[idx]
  
  title_box <- switch(comp,
                      "Bx"   = bquote(bold(.(plett) * " " * tilde(italic(B))[italic(x)] %->% tilde(italic(e))[italic(H)] * " Onset Delay (" * italic(N) == .(n_p) * ")")),
                      "By"   = bquote(bold(.(plett) * " " * tilde(italic(B))[italic(y)] %->% tilde(italic(e))[italic(H)] * " Onset Delay (" * italic(N) == .(n_p) * ")")),
                      "Bz"   = bquote(bold(.(plett) * " " * tilde(italic(B))[italic(z)] %->% tilde(italic(e))[italic(H)] * " Onset Delay (" * italic(N) == .(n_p) * ")")),
                      "VTEC" = bquote(bold(.(plett) * " " * widetilde(VTEC) %->% tilde(italic(e))[italic(H)] * " Onset Delay (" * italic(N) == .(n_p) * ")")),
                      "ap"   = bquote(bold(.(plett) * " " * italic(ap) %->% tilde(italic(e))[italic(H)] * " Onset Delay (" * italic(N) == .(n_p) * ")"))
  )
  
  boxplot(delays_sec, horizontal = TRUE, ylim = c(0, max_lag_default),
          col = "lightblue", border = "darkblue", axes = FALSE,
          main = title_box, xlab = "Response delay (s)")
  x_ticks <- seq(0, 14000, by = 2000)
  axis(1, at = x_ticks, labels = format(x_ticks, big.mark = ",", scientific = FALSE, trim = TRUE))
  box()
  points(d_mean, 1, col = "red", pch = 19, cex = 1.4)
  
  plot(d_dens, col = "red", lwd = 2, axes = FALSE,
       main = bquote(bold("Experimental PDF (Mean = " * .(mean_fmt) * " s, SD = " * .(sd_fmt) * " s)")),
       xlab = "Response delay (s)", ylab = expression("Probability density (s"^-1 * ")"))
  axis(1, at = x_ticks, labels = format(x_ticks, big.mark = ",", scientific = FALSE, trim = TRUE))
  axis(2, at = axTicks(2), labels = format(axTicks(2), scientific = FALSE, trim = TRUE))
  box()
  polygon(d_dens, col = rgb(1, 0, 0, 0.15), border = "red")
  abline(v = d_mean, col = "blue", lwd = 2, lty = 2)
}
par(mfrow = c(1, 1))
dev.off()
copy_to_definitions(comp_multi_pdf)

# ==============================================================================
# 3. 1,000-Run Intraday-Preserving Day-Shuffle Surrogate Null Model
# ==============================================================================
cat("\n==============================================================================\n")
cat("3. 1,000-Run Intraday-Preserving Day-Shuffle Surrogate Null Model\n")
cat("==============================================================================\n")

acst_offset_sec   <- 9.5 * 3600
active_local_days <- sort(unique(floor((cp_gps_df$cp_time_sec + acst_offset_sec) / 86400)))

permute_day_surrogates <- function(cause_times_sec, effect_times_sec, max_lag_sec, n_perm = 1000) {
  c_local_sec <- cause_times_sec + acst_offset_sec
  c_lday      <- floor(c_local_sec / 86400)
  c_lt_offset <- c_local_sec %% 86400
  all_days    <- sort(unique(c(active_local_days, c_lday)))
  
  replicate(n_perm, {
    perm_map      <- setNames(sample(all_days), all_days)
    surr_c_ut_sec <- perm_map[as.character(c_lday)] * 86400 + c_lt_offset - acst_offset_sec
    nrow(link_cause_effect_cps(surr_c_ut_sec, effect_times_sec, max_lag_sec))
  })
}

set.seed(42)
n_surr <- 1000

hypothesis_table <- map_dfr(cause_cols, function(comp) {
  c_df   <- all_cause_cps_df %>% filter(Cause_Component == comp)
  sub_df <- all_linked_pairs_df %>% filter(Cause_Component == comp)
  delays <- sub_df$delay_sec
  n_obs  <- length(delays)
  n_tot  <- nrow(c_df)
  
  surr_counts <- permute_day_surrogates(c_df$cp_time_sec, cp_gps_df$cp_time_sec, max_lag_default, n_surr)
  p_surr      <- (sum(surr_counts >= n_obs) + 1) / (n_surr + 1)
  z_surr      <- (n_obs - mean(surr_counts)) / sd(surr_counts)
  
  ks_res   <- ks.test(delays, "punif", 0, max_lag_default)
  wilc_res <- wilcox.test(delays, mu = max_lag_default / 2)
  
  tibble(
    Cause_Component = comp,
    Onset_CPs       = n_tot,
    Linked_Pairs    = n_obs,
    Match_Rate_Pct  = 100 * n_obs / n_tot,
    Surr_Null_Pairs = mean(surr_counts),
    Z_surr          = z_surr,
    p_surr          = p_surr,
    KS_Stat_Unif    = as.numeric(ks_res$statistic),
    KS_p_val        = ks_res$p.value,
    Wilcox_p_val    = wilc_res$p.value,
    Best_Fit_Dist   = fit_best_delay_dist(delays)
  )
})
print(hypothesis_table)
write_csv(hypothesis_table, file.path(exp_dir, "Hypothesis_Testing_DayShuffle_Surrogate.csv"))

# ==============================================================================
# 4. Sensitivity Analysis & ap Regime Stratification (Canonical CPs)
# ==============================================================================
cat("\n==============================================================================\n")
cat("4. Sensitivity Analysis & GFZ ap Activity Regime Stratification\n")
cat("==============================================================================\n")

lag_grid_sec <- c(3600, 7200, 10800, 14400, 21600)

sensitivity_df <- expand_grid(Cause_Component = cause_cols, Max_Lag_s = lag_grid_sec) %>%
  pmap_dfr(function(Cause_Component, Max_Lag_s) {
    c_cps <- all_cause_cps_df %>% filter(Cause_Component == !!Cause_Component) %>% pull(cp_time_sec)
    lnk   <- link_cause_effect_cps(c_cps, cp_gps_df$cp_time_sec, Max_Lag_s)
    tibble(
      Cause_Component = Cause_Component,
      Max_Lag_Hours   = Max_Lag_s / 3600,
      Max_Lag_s       = Max_Lag_s,
      N_Pairs         = nrow(lnk),
      Match_Rate_Pct  = 100 * nrow(lnk) / length(c_cps),
      Mean_Delay_s    = mean(lnk$delay_sec, na.rm = TRUE),
      SD_Delay_s      = sd(lnk$delay_sec, na.rm = TRUE),
      Median_Delay_s  = median(lnk$delay_sec, na.rm = TRUE),
      IQR_Delay_s     = IQR(lnk$delay_sec, na.rm = TRUE)
    )
  }) %>%
  mutate(Cause_Component = factor(Cause_Component, levels = cause_cols))

print(sensitivity_df)
write_csv(sensitivity_df, file.path(exp_dir, "Sensitivity_Analysis_Max_Lag.csv"))

# Activity Regime Stratification: ap_max (2 nT) >= 27 vs ap_max (2 nT) < 27
daily_kp_lookup <- binned_det_df %>%
  group_by(DOY_approx = DOY + 1) %>%
  summarise(Kp_daily_max = max(Kp_daily_max, na.rm = TRUE), .groups = "drop")

stratified_pairs_df <- all_linked_pairs_df %>%
  left_join(daily_kp_lookup, by = "DOY_approx") %>%
  mutate(
    Kp_daily_max = ifelse(
      is.na(Kp_daily_max) | is.infinite(Kp_daily_max),
      binned_det_df$Kp_daily_max[findInterval(t_cause_B_sec, binned_det_df$total_seconds) %>% pmax(1)],
      Kp_daily_max
    ),
    Regime = ifelse(Kp_daily_max >= 4,
                    "Active/Storm ($ap_{\\max} (2\\text{ nT}) \\ge 27$)",
                    "Quiet ($ap_{\\max} (2\\text{ nT}) < 27$)"),
    Regime_Plot = ifelse(Kp_daily_max >= 4,
                         "Active/Storm (ap_max (2 nT) >= 27)",
                         "Quiet (ap_max (2 nT) < 27)")
  )

regime_grid <- expand_grid(
  Cause_Component = factor(cause_cols, levels = cause_cols),
  Regime          = c("Active/Storm ($ap_{\\max} (2\\text{ nT}) \\ge 27$)",
                      "Quiet ($ap_{\\max} (2\\text{ nT}) < 27$)")
)

regime_summary_df <- regime_grid %>%
  left_join(
    stratified_pairs_df %>%
      group_by(Cause_Component, Regime) %>%
      summarise(
        N_Pairs        = n(),
        Mean_Delay_s   = mean(delay_sec, na.rm = TRUE),
        SD_Delay_s     = sd(delay_sec, na.rm = TRUE),
        Median_Delay_s = median(delay_sec, na.rm = TRUE),
        IQR_Delay_s    = IQR(delay_sec, na.rm = TRUE),
        .groups        = "drop"
      ),
    by = c("Cause_Component", "Regime")
  ) %>%
  mutate(N_Pairs = replace_na(N_Pairs, 0L))

print(regime_summary_df)
write_csv(regime_summary_df, file.path(exp_dir, "Stratified_Delay_By_ap_Regime.csv"))

df_to_metrologia_table(
  df          = regime_summary_df,
  caption     = "Directional onset response-delay statistics stratified by GFZ planetary $ap (2\\text{ nT})$ regime: Active/Storm days ($ap_{\\max} (2\\text{ nT}) \\ge 27$, $61$ days) versus Quiet days ($ap_{\\max} (2\\text{ nT}) < 27$, $303$ active days).",
  label       = "tab:Stratified_Delay_By_ap_Regime",
  tilde_vars  = TRUE,
  col_headers = c("Cause Component", "Activity Regime", "Linked Pairs",
                  "Mean Delay (s)", "SD Delay (s)", "Median Delay (s)", "IQR Delay (s)"),
  col_formats = list(
    "Cause_Component" = "string",
    "Regime"          = "raw",
    "N_Pairs"         = "integer",
    "Mean_Delay_s"    = "%.2f",
    "SD_Delay_s"      = "%.2f",
    "Median_Delay_s"  = "%.2f",
    "IQR_Delay_s"     = "%.2f"
  ),
  file_out    = file.path(exp_dir, "Stratified_Delay_By_ap_Regime.tex")
)

# ==============================================================================
# 5. Causal Sequential Bayesian Online CPD (BOCPD) Benchmark for e_H > 10 m
# ==============================================================================
cat("\n==============================================================================\n")
cat("5. Causal Sequential Bayesian Online CPD (BOCPD) Benchmark for e_H > 10 m\n")
cat("==============================================================================\n")

run_online_bocpd <- function(y_vec, hazard = 1 / 72, prob_thresh = 0.65, min_sep_bins = 24) {
  y_std <- as.numeric(scale(y_vec))
  y_std[is.na(y_std)] <- 0
  n <- length(y_std)
  
  R_prob    <- c(1.0)
  mu0 <- 0; kappa0 <- 1; alpha0 <- 1; beta0 <- 1
  mu_params <- c(mu0); kappa_p <- c(kappa0); alpha_p <- c(alpha0); beta_p <- c(beta0)
  alerts    <- rep(FALSE, n)
  last_al   <- -min_sep_bins
  
  for (t in seq_len(n)) {
    x     <- y_std[t]
    df_v  <- 2 * alpha_p
    scale <- sqrt(beta_p * (kappa_p + 1) / (alpha_p * kappa_p))
    pred  <- dt((x - mu_params) / scale, df = df_v) / scale
    
    growth_probs <- R_prob * pred * (1 - hazard)
    cp_prob      <- sum(R_prob * pred * hazard)
    R_new        <- c(cp_prob, growth_probs)
    R_new        <- R_new / sum(R_new)
    
    p_recent <- sum(R_new[1:min(4, length(R_new))])
    if (p_recent > prob_thresh && (t - last_al) >= min_sep_bins && t > 24) {
      alerts[t] <- TRUE
      last_al   <- t
    }
    
    keep_len  <- min(length(R_new), 144)
    R_prob    <- R_new[1:keep_len] / sum(R_new[1:keep_len])
    mu_new    <- c(mu0, (kappa_p * mu_params + x) / (kappa_p + 1))[1:keep_len]
    kappa_new <- c(kappa0, kappa_p + 1)[1:keep_len]
    alpha_new <- c(alpha0, alpha_p + 0.5)[1:keep_len]
    beta_new  <- c(beta0, beta_p + (kappa_p * (x - mu_params)^2) / (2 * (kappa_p + 1)))[1:keep_len]
    
    mu_params <- mu_new; kappa_p <- kappa_new; alpha_p <- alpha_new; beta_p <- beta_new
  }
  alerts
}

al_Bx <- run_online_bocpd(-binned_det_df$Bx_resid)
al_Bz <- run_online_bocpd(abs(binned_det_df$Bz_resid))
al_ap <- run_online_bocpd(binned_det_df$ap)

roll3 <- function(z) as.integer(stats::filter(as.numeric(z), rep(1, 3), sides = 1) > 0)
coinc_alert <- ((roll3(al_Bx) + roll3(al_Bz) + roll3(al_ap)) >= 2)
coinc_alert[is.na(coinc_alert)] <- FALSE

eh_severe_idx  <- which(binned_det_df$horizontal_error > 10.0)
episode_starts <- eh_severe_idx[c(TRUE, diff(eh_severe_idx) > 48)]

evaluate_causal_alerts <- function(alert_vec, label_str) {
  alert_idx <- which(alert_vec)
  if (length(alert_idx) > 1) alert_idx <- alert_idx[c(TRUE, diff(alert_idx) >= 48)]
  
  tp <- 0; leads_min <- c(); used_alerts <- rep(FALSE, length(alert_idx))
  for (ep in episode_starts) {
    cand <- which((ep - alert_idx) >= 3 & (ep - alert_idx) <= 48 & !used_alerts)
    if (length(cand) > 0) {
      best_a <- cand[length(cand)]
      used_alerts[best_a] <- TRUE
      tp <- tp + 1
      leads_min <- c(leads_min, (ep - alert_idx[best_a]) * 5)
    }
  }
  fa <- sum(!used_alerts)
  tibble(
    Configuration   = label_str,
    Severe_Events   = length(episode_starts),
    True_Positives  = tp,
    False_Alarms    = fa,
    Recall_Pct      = 100 * tp / length(episode_starts),
    Precision_Pct   = 100 * tp / max(1, tp + fa),
    FAR_per_Day     = fa / 364,
    Median_Lead_min = median(leads_min, na.rm = TRUE),
    IQR_Lead_min    = IQR(leads_min, na.rm = TRUE)
  )
}

bocpd_bench_df <- bind_rows(
  evaluate_causal_alerts(al_Bz,       "Single-Channel BOCPD (|Bz| only)"),
  evaluate_causal_alerts(al_ap,       "Single-Channel BOCPD (ap)"),
  evaluate_causal_alerts(coinc_alert, "Coincidence BOCPD (>= 2 of -Bx, |Bz|, ap)")
)
print(bocpd_bench_df)
write_csv(bocpd_bench_df, file.path(exp_dir, "BOCPD_Online_Causal_Benchmark.csv"))

# ==============================================================================
# 6. Comparative Publication Figures in Metrologia Quantity/unit Format
# ==============================================================================
cat("\n==============================================================================\n")
cat("6. Generating Comparative Publication Figures in Metrologia Quantity/unit Format\n")
cat("==============================================================================\n")

# Diurnal UT Density with Darwin Local Noon (02:30 UT) and Quantity/unit axes
all_cps_diurnal <- bind_rows(
  cp_gps_df %>% mutate(Component = "GPS Error") %>% select(Component, cp_time_sec),
  all_cause_cps_df %>% mutate(Component = Cause_Component) %>% select(Component, cp_time_sec)
) %>%
  mutate(
    UT_Hour   = (cp_time_sec %% 86400) / 3600,
    Component = factor(Component, levels = c("GPS Error", cause_cols))
  )

p_diurnal <- ggplot(all_cps_diurnal, aes(x = UT_Hour, colour = Component, fill = Component)) +
  geom_density(alpha = 0.12, linewidth = 1.1, bounds = c(0, 24)) +
  geom_vline(xintercept = 2.5,  linetype = "dashed", colour = "grey20", linewidth = 0.9) +
  geom_vline(xintercept = 14.5, linetype = "dotted", colour = "grey35", linewidth = 0.9) +
  annotate("text", x = 2.8,  y = Inf, vjust = 1.5, label = "Darwin Local Noon\n(02:30 UT / 12:00 ACST)",
           hjust = 0, size = 4.4, fontface = "bold", colour = "grey15") +
  annotate("text", x = 14.8, y = Inf, vjust = 1.5, label = "Local Midnight\n(14:30 UT / 00:00 ACST)",
           hjust = 0, size = 4.4, fontface = "bold", colour = "grey30") +
  scale_x_continuous(breaks = seq(0, 24, by = 4), limits = c(0, 24)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.18))) +
  scale_colour_discrete(labels = parse_math_labels) +
  scale_fill_discrete(guide = "none") +
  labs(
    title    = "Diurnal Density of Validated Disturbance-Onset Change Points",
    subtitle = expression("Diurnal-Detrended Residuals and Continuously Monitored " * italic(ap) * " (Darwin and Kakadu, 2014)"),
    x        = "Universal Time (h)",
    y        = expression("Probability density (h"^-1 * ")"),
    colour   = "Series"
  ) +
  bigger_theme

diurnal_pdf <- file.path(exp_dir, "Diurnal_Distribution_ChangePoints_UT.pdf")
ggsave(diurnal_pdf, plot = p_diurnal, width = 11.5, height = 7, device = cairo_pdf)
ggsave(file.path(exp_dir, "Diurnal_Distribution_ChangePoints_UT.png"), plot = p_diurnal, width = 11.5, height = 7, dpi = 300)
copy_to_definitions(diurnal_pdf)

# Combined Violin + Boxplot + Mean Comparison of Response Delays
p_violin <- ggplot(all_linked_pairs_df, aes(x = Cause_Component, y = delay_sec / 60, fill = Cause_Component)) +
  geom_violin(alpha = 0.35, colour = "black", trim = FALSE) +
  geom_boxplot(width = 0.22, outlier.shape = 16, outlier.size = 2, alpha = 0.85, colour = "black") +
  stat_summary(fun = mean, geom = "point", shape = 19, size = 4, colour = "red") +
  scale_x_discrete(labels = parse_math_labels) +
  scale_y_continuous(limits = c(0, 260), breaks = seq(0, 240, by = 30), labels = label_comma()) +
  labs(
    title    = expression(bold("Distribution of GPS Positioning Error (" * tilde(italic(e))[italic(H)] * ") Onset Response Delays")),
    subtitle = expression("Across Cause Components Including Continuously Monitored " * italic(ap) * " (Darwin and Kakadu, 2014)"),
    x        = "Cause component (validated onset source)",
    y        = "Response delay (min)"
  ) +
  bigger_theme +
  theme(
    legend.position = "none",
    plot.title      = element_text(size = 16, face = "bold", hjust = 0.5),
    plot.subtitle   = element_text(size = 14, hjust = 0.5, margin = margin(b = 15)),
    plot.margin     = margin(t = 20, r = 20, b = 20, l = 20)
  )

violin_pdf <- file.path(exp_dir, "Combined_Delay_Violin_Boxplot_All_Components.pdf")
ggsave(violin_pdf, plot = p_violin, width = 11, height = 7, device = cairo_pdf)
ggsave(file.path(exp_dir, "Combined_Delay_Violin_Boxplot_All_Components.png"), plot = p_violin, width = 11, height = 7, dpi = 300)
copy_to_definitions(violin_pdf)

# Overlaid Experimental Probability Density Functions (PDFs)
p_dens <- ggplot(all_linked_pairs_df, aes(x = delay_sec, colour = Cause_Component, fill = Cause_Component)) +
  geom_density(alpha = 0.15, linewidth = 1.2, bounds = c(0, max_lag_default)) +
  geom_hline(yintercept = 1 / max_lag_default, linetype = "dashed", colour = "black", linewidth = 0.9) +
  scale_x_continuous(breaks = seq(0, 14400, by = 3600), labels = label_comma()) +
  scale_colour_discrete(labels = parse_math_labels) +
  scale_fill_discrete(guide = "none") +
  labs(
    title    = expression(bold("Experimental PDFs of GPS Positioning Error (" * tilde(italic(e))[italic(H)] * ") Onset Response Delays")),
    subtitle = "Compared Against Uniform Reference Baseline (Dashed Line)",
    x        = "Response delay (s)",
    y        = expression("Probability density (s"^-1 * ")"),
    colour   = "Cause Component"
  ) +
  bigger_theme +
  theme(
    legend.position = "right",
    plot.title      = element_text(size = 16, face = "bold", hjust = 0.5),
    plot.subtitle   = element_text(size = 14, hjust = 0.5, margin = margin(b = 15)),
    plot.margin     = margin(t = 20, r = 20, b = 20, l = 20)
  )

pdfs_pdf <- file.path(exp_dir, "Combined_Delay_PDFs_All_Components.pdf")
ggsave(pdfs_pdf, plot = p_dens, width = 11.5, height = 7, device = cairo_pdf)
ggsave(file.path(exp_dir, "Combined_Delay_PDFs_All_Components.png"), plot = p_dens, width = 11.5, height = 7, dpi = 300)
copy_to_definitions(pdfs_pdf)

# Sensitivity Analysis Curves (Linking Rate (%) & Mean Delay (min) vs Max Lag x (h))
p_sens1 <- ggplot(sensitivity_df, aes(x = Max_Lag_Hours, y = Match_Rate_Pct, colour = Cause_Component, group = Cause_Component)) +
  geom_line(linewidth = 1.2) +
  geom_point(size = 3.5) +
  scale_x_continuous(breaks = c(1, 2, 3, 4, 6), labels = label_comma()) +
  scale_y_continuous(labels = label_comma()) +
  scale_colour_discrete(labels = parse_math_labels) +
  labs(
    title  = expression(bold("Sensitivity of CP Linking Rate to Max Allowed Lag " * italic(x))),
    x      = expression("Maximum allowed lag " * italic(x) * " (h)"),
    y      = "Linked onset pairs (%)",
    colour = "Cause"
  ) +
  bigger_theme

p_sens2 <- ggplot(sensitivity_df, aes(x = Max_Lag_Hours, y = Mean_Delay_s / 60, colour = Cause_Component, group = Cause_Component)) +
  geom_line(linewidth = 1.2) +
  geom_point(size = 3.5) +
  scale_x_continuous(breaks = c(1, 2, 3, 4, 6), labels = label_comma()) +
  scale_y_continuous(labels = label_comma()) +
  scale_colour_discrete(labels = parse_math_labels) +
  labs(
    title  = expression(bold("Sensitivity of Mean Response Delay to Max Allowed Lag " * italic(x))),
    x      = expression("Maximum allowed lag " * italic(x) * " (h)"),
    y      = "Arithmetic mean delay (min)",
    colour = "Cause"
  ) +
  bigger_theme

p_sens_combined <- arrangeGrob(p_sens1, p_sens2, ncol = 2)
sens_pdf <- file.path(exp_dir, "Sensitivity_Analysis_Max_Lag_Plot.pdf")
ggsave(sens_pdf, plot = p_sens_combined, width = 15.5, height = 6.2, device = cairo_pdf)
ggsave(file.path(exp_dir, "Sensitivity_Analysis_Max_Lag_Plot.png"), plot = p_sens_combined, width = 15.5, height = 6.2, dpi = 300)
copy_to_definitions(sens_pdf)

# Stratified Boxplot by Geomagnetic Activity Regime (ap_max (2 nT) >= 27 vs ap_max (2 nT) < 27)
p_strat <- ggplot(stratified_pairs_df, aes(x = Cause_Component, y = delay_sec / 60, fill = Regime_Plot)) +
  geom_boxplot(position = position_dodge(0.8), width = 0.65, alpha = 0.85, colour = "black") +
  scale_x_discrete(labels = parse_math_labels) +
  scale_y_continuous(labels = label_comma()) +
  scale_fill_discrete(
    labels = c(
      "Active/Storm (ap_max (2 nT) >= 27)" = expression("Active/Storm (" * italic(ap)[max] * " (2 nT)" >= 27 * ")"),
      "Quiet (ap_max (2 nT) < 27)"         = expression("Quiet (" * italic(ap)[max] * " (2 nT)" < 27 * ")")
    )
  ) +
  labs(
    title = expression(bold("GPS Positioning Error (" * tilde(italic(e))[italic(H)] * ") Response Delays by Planetary Activity Regime")),
    x     = "Cause component",
    y     = "Response delay (min)",
    fill  = expression(bold("GFZ " * italic(ap) * " Regime"))
  ) +
  bigger_theme +
  theme(legend.position = "top")

strat_pdf <- file.path(exp_dir, "Stratified_Delay_ap_Regime_Boxplot.pdf")
ggsave(strat_pdf, plot = p_strat, width = 11.5, height = 6.5, device = cairo_pdf)
ggsave(file.path(exp_dir, "Stratified_Delay_ap_Regime_Boxplot.png"), plot = p_strat, width = 11.5, height = 6.5, dpi = 300)
copy_to_definitions(strat_pdf)

cat("\nComplete Metrologia-formatted CPA analysis finished successfully. All figures and LaTeX tables saved in:", exp_dir, "\n")
while (sink.number() > 0) sink()