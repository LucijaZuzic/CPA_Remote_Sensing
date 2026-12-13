# Clear environment
rm(list = ls())

## Revised GPS Horizontal Positioning Error Time-Series Builder for Metrologia submission
## Parses daily 30 s RTKLIB (RTKPOST / rnx2rtkp v2.4.3 b34) Single-mode single-frequency L1 .pos files
## for the stationary Darwin IGS reference monument (darw):
##  - Positioning Mode: Single (stationary reference station, avoiding kinematic filter smoothing)
##  - Frequencies: GPS L1 C/A code (1575.42 MHz), unsmoothed pseudoranges
##  - Satellite Ephemeris/Clock: Broadcast; Ionosphere Correction: OFF; Troposphere: Saastamoinen
##  - Elevation Mask: 15 deg; Measurement weighting: R = diag(a^2 + b^2 / sin^2(El)), a = b = 0.3 m
##  - Computes geodesic horizontal positioning error e_H/m via Vincenty inverse formula (distGeo) on WGS84.

library(tidyverse)
library(lubridate)
library(geosphere)
library(readr)
library(stringr)
library(extrafont)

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

# 1. Stationary Darwin IGS (darw) WGS84 reference coordinates (12.843697 deg S, 131.132744 deg E, 125.1 m)
ref_lons    <- c(131.132744)
ref_lats    <- c(-12.843697)
ref_heights <- c(125.1)

bigger_theme <- theme_classic(base_size = 20, base_family = "DejaVu Sans") +
  theme(
    plot.title   = element_text(hjust = 0.5, size = 20, colour = "black"),
    axis.title   = element_text(size = 20, colour = "black"),
    axis.text    = element_text(size = 20, colour = "black"),
    axis.ticks   = element_line(colour = "black", linewidth = 1),
    axis.line    = element_line(colour = "black", linewidth = 1),
    legend.text  = element_text(size = 20, colour = "black"),
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 1)
  )

# 2. Vectorised Single-mode POS file parsing and WGS84 geodesic horizontal error e_H/m computation
num_days        <- 365
stormnum        <- 1
station_names   <- c("Darwin")
station_abbrevs <- c("darw")
station_longs   <- c("Darwin, NT, Australia (12.844°S, 131.133°E)")
numcols         <- c(8)
makeplot        <- TRUE

for (numloc in seq_along(station_names)) {
  full_data <- list()
  case_data <- list()
  ref_coords <- list(
    lon    = ref_lons[numloc],
    lat    = ref_lats[numloc],
    height = ref_heights[numloc]
  )
  station_name   <- station_names[numloc]
  station_abbrev <- station_abbrevs[numloc]
  station_long   <- station_longs[numloc]
  numcol         <- numcols[numloc]
  storm_dir      <- paste0(station_name, "_2014_POS")
  case_data[[as.character(stormnum)]] <- list()
  
  mvals_full <- c(0, 31, 59, 90, 120, 151, 181, 212, 243, 273, 304, 334, 365)
  
  for (shortfile in 1:num_days) {
    file_path <- paste0(storm_dir, "/", station_abbrev, shortfile, "0.pos")
    
    if (file.exists(file_path)) {
      filename    <- basename(file_path)
      raw_lines   <- readLines(file_path, n = 20)
      header_line <- gsub("%|GPST", "", raw_lines[numcol])
      header_line <- trimws(gsub("\\s+", " ", header_line))
      data_cols   <- unlist(strsplit(header_line, " "))
      data_cols   <- data_cols[data_cols != ""]
      final_col_names <- c("date", "time", data_cols)
      
      df_raw <- read_table(file_path, skip = 15, col_names = final_col_names, show_col_types = FALSE)
      if (nrow(df_raw) == 0) next
      
      df <- df_raw %>%
        mutate(
          datetime             = ymd_hms(paste(gsub("/", "-", date), time)),
          d                    = day(datetime),
          m                    = month(datetime),
          y                    = year(datetime),
          hr                   = hour(datetime),
          min                  = minute(datetime),
          sec                  = second(datetime),
          doy                  = mvals_full[m] + d - 1,
          `total seconds day`  = hr * 3600 + min * 60 + sec,
          `total seconds`      = doy * 86400 + `total seconds day`,
          `absolute height(m)` = abs(ref_coords$height - `height(m)`),
          `horizontal(deg)`    = distGeo(
            c(ref_coords$lon, ref_coords$lat),
            cbind(`longitude(deg)`, `latitude(deg)`)
          )
        ) %>%
        select(-date, -time, -datetime)
      
      full_data[[length(full_data) + 1]] <- df
      case_data[[as.character(stormnum)]][[length(case_data[[as.character(stormnum)]]) + 1]] <- df
      print(paste(stormnum, filename, ncol(df), nrow(df)))
    } else {
      print(paste0("Missing ", file_path))
    }
  }
  
  full_df <- bind_rows(full_data)
  write_csv(full_df, paste0("afullframe_", station_name, "_new_", num_days, ".csv"))
  
  if (makeplot && nrow(full_df) > 0) {
    secticks_full <- c(0, 31, 59, 90, 120, 151, 181, 212, 243, 273, 304, 334) * 86400
    seclabs_full  <- c("1", "32", "60", "91", "121", "152", "182", "213", "244", "274", "305", "335")
    
    p <- ggplot(full_df, aes(x = `total seconds`, y = `horizontal(deg)`)) +
      geom_line(colour = "blue", linewidth = 0.8) +
      scale_x_continuous(
        breaks = secticks_full,
        labels = seclabs_full,
        limits = c(0, (num_days + 1) * 86400),
        expand = c(0, 0)
      ) +
      labs(
        title = bquote("Time series of horizontal positioning error " * italic(e)[italic(H)] * "/m for " * .(station_long) * " (2014)"),
        x     = "Day of year",
        y     = expression("Horizontal positioning error " * italic(e)[italic(H)] * "/m")
      ) +
      bigger_theme
    
    ggsave(paste0("afullframe_time_", station_name, "_new_", num_days, "_R.pdf"),
           plot = p, width = 10, height = 4.5, device = cairo_pdf)
    ggsave(paste0("afullframe_time_", station_name, "_new_", num_days, "_R.png"),
           plot = p, width = 10, height = 4.5)
  }
}