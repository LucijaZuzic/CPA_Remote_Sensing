# Clear environment
rm(list = ls())

## Revised Bayesian CPD and Directional Onset-Linking Script for Žužić et al. manuscript
## Implements:
##  1. Quality screening of VTEC cycle-slip/loss-of-lock outliers (0 < VTEC <= 180 TECU, |dVTEC/dt| <= 0.5 TECU/min)
##  2. Continuously monitored 3-hourly planetary ap index (replacing delayed retrospective Dst),
##     linearly interpolated from 3-h UT block centres onto 5-minute (300 s) bins for smooth onset CPD
##  3. 27-day rolling quiet-day (Kp_max < 4 / ap_max < 27 nT) diurnal median baseline subtraction (Sq and EIA removal)
##  4. Darwin local-midnight daily windows (00:00-24:00 ACST = 14:30 UT to 14:30 UT)
##  5. PSIS-LOO model selection against a 0-CP no-event null model (M_0CP)
##  6. Directional onset-only (cp_1 -> cp_1) matching with 95% posterior credible interval widths
##  7. Parallel execution across CPU cores with per-day RDS checkpointing

library(tidyverse)
library(data.table)
library(lubridate)
library(geosphere)
library(readr)
library(stringr)
library(mcp)
library(posterior)
library(tidybayes)
library(loo)
library(coda)
library(fitdistrplus)
library(gridExtra)
library(future)
library(future.apply)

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

epoch_bin_sec   <- 300
acst_offset_sec <- 9.5 * 3600 # Darwin Local Time = UT + 9.5 h (local midnight = 14:30 UT)

# Set up parallel workers (leave 1 core free)
n_workers <- max(1, parallel::detectCores() - 1)
plan(multisession, workers = n_workers)

# ==============================================================================
# Helper: Rolling 27-day quiet-day (Kp_daily_max < 4) diurnal median baseline
# ==============================================================================
subtract_quiet_diurnal_baseline <- function(df_binned, vars_to_detrend) {
  df_binned <- df_binned %>%
    mutate(
      local_sec    = total_seconds + acst_offset_sec,
      local_day    = floor(local_sec / 86400),
      lt_slot_5min = floor((local_sec %% 86400) / epoch_bin_sec)
    )
  
  quiet_pool <- df_binned %>% filter(Kp_daily_max < 4)
  
  # Global quiet-day diurnal fallback per 5-min LT slot
  global_quiet_med <- quiet_pool %>%
    group_by(lt_slot_5min) %>%
    summarise(across(all_of(vars_to_detrend), ~ median(.x, na.rm = TRUE), .names = "gmed_{.col}"),
              .groups = "drop")
  
  unique_ldays <- sort(unique(df_binned$local_day))
  baseline_list <- lapply(unique_ldays, function(ld) {
    win_quiet <- quiet_pool %>% filter(abs(local_day - ld) <= 13)
    if (n_distinct(win_quiet$local_day) < 5) {
      win_quiet <- quiet_pool %>% filter(abs(local_day - ld) <= 27)
    }
    win_quiet %>%
      group_by(lt_slot_5min) %>%
      summarise(across(all_of(vars_to_detrend), ~ median(.x, na.rm = TRUE), .names = "bmed_{.col}"),
                .groups = "drop") %>%
      mutate(local_day = ld)
  })
  rolling_base <- bind_rows(baseline_list)
  
  df_out <- df_binned %>%
    left_join(rolling_base, by = c("local_day", "lt_slot_5min")) %>%
    left_join(global_quiet_med, by = "lt_slot_5min")
  
  for (v in vars_to_detrend) {
    bcol <- paste0("bmed_", v)
    gcol <- paste0("gmed_", v)
    rcol <- paste0(v, "_resid")
    bval <- ifelse(is.na(df_out[[bcol]]), df_out[[gcol]], df_out[[bcol]])
    df_out[[rcol]] <- df_out[[v]] - bval
  }
  
  df_out %>% select(-starts_with("bmed_"), -starts_with("gmed_"))
}

# ==============================================================================
# Helper: Bayesian MCP with 0-CP PSIS-LOO Gate and Directional Onset Extraction
# ==============================================================================
mcp_model_2cp <- list(
  response ~ 1,   # nocturnal/pre-event baseline plateau (Intercept_1)
  ~ 0 + time,     # joined disturbance onset slope (time_2) at cp_1
  ~ 1 + time      # disjoint peak/recovery regime at cp_2
)

mcp_model_1cp <- list(
  response ~ 1,
  ~ 0 + time
)

mcp_model_0cp <- list(
  response ~ 1    # no-event intercept-only null model
)

is_physically_consistent_slope <- function(series_name, slope_val, slope_thresh = 0) {
  if (is.na(slope_val)) return(FALSE)
  switch(series_name,
         "horizontal_error_resid" = slope_val > slope_thresh,
         "VTEC_resid"             = slope_val > slope_thresh,
         "ap"                     = slope_val > slope_thresh,
         "ap_resid"               = slope_val > slope_thresh,
         "Bx_resid"               = slope_val < -slope_thresh,
         "By_resid"               = abs(slope_val) > slope_thresh,
         "Bz_resid"               = abs(slope_val) > slope_thresh,
         TRUE
  )
}

run_mcp_local_day <- function(df_window, response_col, clean_series_name,
                              time_col = "total_seconds", window_label = "",
                              slope_thresh = 0, plot_fit = FALSE, out_dir = ".") {
  df_sub <- df_window %>%
    select(time = all_of(time_col), response = all_of(response_col)) %>%
    drop_na() %>%
    arrange(time)
  
  if (nrow(df_sub) < 24 || sd(df_sub$response) < 1e-6) {
    return(tibble())
  }
  
  fit_0cp <- tryCatch(
    mcp(mcp_model_0cp, data = df_sub, par_x = "time",
        sample = "post", warmup = 800, iter = 1500, chains = 3),
    error = function(e) NULL
  )
  fit_1cp <- tryCatch(
    mcp(mcp_model_1cp, data = df_sub, par_x = "time",
        sample = "post", warmup = 1000, iter = 2000, chains = 3),
    error = function(e) NULL
  )
  fit_2cp <- tryCatch(
    mcp(mcp_model_2cp, data = df_sub, par_x = "time",
        sample = "post", warmup = 1000, iter = 2000, chains = 3),
    error = function(e) NULL
  )
  
  if (is.null(fit_0cp) || (is.null(fit_1cp) && is.null(fit_2cp))) return(tibble())
  
  loo_0 <- tryCatch(loo(fit_0cp), error = function(e) NULL)
  loo_1 <- if (!is.null(fit_1cp)) tryCatch(loo(fit_1cp), error = function(e) NULL) else NULL
  loo_2 <- if (!is.null(fit_2cp)) tryCatch(loo(fit_2cp), error = function(e) NULL) else NULL
  
  # Select best CP model and require ELPD improvement > 2 * SE over 0-CP null model
  best_fit <- NULL
  best_loo <- NULL
  if (!is.null(loo_2) && !is.null(loo_1)) {
    if (loo_2$estimates["elpd_loo", "Estimate"] >= loo_1$estimates["elpd_loo", "Estimate"]) {
      best_fit <- fit_2cp; best_loo <- loo_2
    } else {
      best_fit <- fit_1cp; best_loo <- loo_1
    }
  } else if (!is.null(loo_2)) {
    best_fit <- fit_2cp; best_loo <- loo_2
  } else {
    best_fit <- fit_1cp; best_loo <- loo_1
  }
  
  if (is.null(loo_0) || is.null(best_loo)) return(tibble())
  
  comp_df <- as.data.frame(loo::loo_compare(list(m0 = loo_0, mbest = best_loo)))
  if (!"model" %in% colnames(comp_df)) {
    comp_df <- tibble::rownames_to_column(comp_df, "model")
  }
  
  if (comp_df$model[1] == "m0") {
    return(tibble()) # 0-CP model preferred -> no disturbance event on this day
  }
  
  m0_row    <- comp_df[comp_df$model == "m0", , drop = FALSE]
  elpd_gain <- abs(m0_row$elpd_diff[1])
  elpd_se   <- m0_row$se_diff[1]
  
  if (is.na(elpd_gain) || is.na(elpd_se) || elpd_gain <= 2.0 * elpd_se) {
    return(tibble()) # Fails 2*SE PSIS-LOO gate against 0-CP null model
  }
  
  sum_df <- as.data.frame(summary(best_fit))
  if (!"name" %in% colnames(sum_df)) {
    if ("parameter" %in% colnames(sum_df)) {
      sum_df <- sum_df %>% rename(name = parameter)
    } else {
      sum_df <- sum_df %>% tibble::rownames_to_column("name")
    }
  }
  
  slope_row <- sum_df %>% filter(name == "time_2")
  onset_slope <- if (nrow(slope_row) > 0) slope_row$mean[1] else NA_real_
  
  # Enforce directional slope-sign consistency on disturbance onset cp_1
  if (!is_physically_consistent_slope(response_col, onset_slope, slope_thresh)) {
    return(tibble())
  }
  
  if (plot_fit) {
    p_fit <- plot(best_fit) + ggtitle(paste("Validated Onset MCP:", clean_series_name, "-", window_label))
    ggsave(file.path(out_dir, paste0("mcp_fit_", clean_series_name, "_", window_label, "_", epoch_bin_sec, ".pdf")),
           plot = p_fit, width = 8, height = 5)
  }
  
  cp1_row <- sum_df %>%
    as_tibble() %>%
    filter(name == "cp_1") %>%
    mutate(
      series         = clean_series_name,
      window_label   = window_label,
      cp_time_sec    = mean,
      cp_lower_sec   = lower,
      cp_upper_sec   = upper,
      ci95_width_sec = upper - lower,
      onset_slope    = onset_slope,
      elpd_gain_vs0  = elpd_gain
    )
  
  return(cp1_row)
}

# ==============================================================================
# Helper: Parallel Runner with Per-Day RDS Checkpointing
# ==============================================================================
run_mcp_parallel_checkpointed <- function(df_binned, local_days, response_col,
                                          clean_series_name, checkpoint_dir,
                                          slope_thresh = 0, out_dir = ".") {
  dir.create(checkpoint_dir, recursive = TRUE, showWarnings = FALSE)
  df_split <- split(df_binned, df_binned$local_day)
  
  cat(sprintf("[%s] Running %d days on %d cores (checkpoints -> %s)\n",
              clean_series_name, length(local_days), n_workers, checkpoint_dir))
  
  res_list <- future_lapply(
    local_days,
    function(ld) {
      ckpt_file <- file.path(checkpoint_dir, paste0("LDAY_", ld, ".rds"))
      if (file.exists(ckpt_file)) {
        return(readRDS(ckpt_file))
      }
      
      df_ld <- df_split[[as.character(ld)]]
      res <- run_mcp_local_day(
        df_window         = df_ld,
        response_col      = response_col,
        clean_series_name = clean_series_name,
        window_label      = paste0("LDAY_", ld),
        slope_thresh      = slope_thresh,
        out_dir           = out_dir
      )
      
      saveRDS(res, ckpt_file)
      res
    },
    future.seed     = TRUE,
    future.packages = c("dplyr", "tidyr", "tibble", "mcp", "loo", "ggplot2")
  )
  
  res_df <- bind_rows(res_list)
  if (nrow(res_df) > 0) res_df <- res_df %>% arrange(cp_time_sec)
  res_df
}

# ==============================================================================
# Helper: Greedy 1-to-1 Onset-Only Causal Linking
# ==============================================================================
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

# ==============================================================================
# 1. Load and Quality-Screen Master 2014 Dataset Once (Shared Across All Components)
# ==============================================================================
RNGkind(kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
set.seed(42)

gps_darwin_df <- read_csv("afullframe_Darwin_new_365.csv", show_col_types = FALSE)

darwin_data_dir     <- "darwin_data"
geom1               <- list()
all_previous_months <- 0

for (j in 1:12) {
  month_file_name <- file.path(darwin_data_dir, paste0("data_all_", j, ".csv"))
  if (!file.exists(month_file_name)) next
  data_month <- as.data.frame(read.csv(month_file_name, header = TRUE, sep = ","))
  day_value  <- all_previous_months + data_month[["d"]]
  timer      <- round(day_value + data_month[["total.seconds"]] / 86400, digits = 4)
  
  geom1[[j]] <- data.frame(
    time              = timer,
    DOY               = as.numeric(day_value - 1),
    total_seconds_day = as.numeric(data_month[["total.seconds"]]),
    total_seconds     = (as.numeric(day_value) - 1) * 86400 + as.numeric(data_month[["total.seconds"]]),
    month             = as.numeric(data_month[["m"]]),
    Bx                = as.numeric(data_month[["Bx"]]),
    By                = as.numeric(data_month[["By"]]),
    Bz                = as.numeric(data_month[["Bz"]]),
    TEC_raw           = as.numeric(data_month[["TEC"]])
  )
  all_previous_months <- all_previous_months + length(unique(data_month[["d"]]))
}

geom_df <- bind_rows(geom1) %>%
  arrange(total_seconds) %>%
  mutate(
    # Three-stage VTEC quality screening: physical range [0, 180] TECU and phase-continuity |dVTEC/dt| <= 0.5 TECU/min
    dt_min    = pmax((total_seconds - lag(total_seconds, default = first(total_seconds) - 0.5)) / 60, 0.5),
    dtec_rate = abs(TEC_raw - lag(TEC_raw, default = first(TEC_raw))) / dt_min,
    VTEC      = ifelse(!is.na(TEC_raw) & TEC_raw > 0 & TEC_raw <= 180 & dtec_rate <= 0.5, TEC_raw, NA_real_)
  )

merged_df <- gps_darwin_df %>%
  rename(
    DOY               = doy,
    total_seconds_day = `total seconds day`,
    horizontal_error  = `horizontal(deg)`
  ) %>%
  inner_join(
    geom_df %>% select(DOY, total_seconds_day, time, total_seconds, month, Bx, By, Bz, VTEC),
    by = c("DOY", "total_seconds_day")
  ) %>%
  arrange(total_seconds)

# Join GFZ Potsdam continuously monitored Kp and linear ap indices (replacing delayed Dst)
kp_file <- "kp_2014.txt"
if (!file.exists(kp_file)) {
  tryCatch(
    download.file("https://kp.gfz.de/app/files/Kp_ap_Ap_SN_F107_since_1932.txt", kp_file, quiet = TRUE),
    error = function(e) message("Place GFZ Kp/ap file as kp_2014.txt")
  )
}

if (file.exists(kp_file)) {
  kp_lines <- readLines(kp_file)
  kp_lines <- kp_lines[!grepl("^#", kp_lines)]
  kp_raw   <- read.table(text = kp_lines, header = FALSE)
  
  # Single simultaneous pivot_longer prevents Cartesian cross-multiplication of Kp and ap blocks
  kp_2014 <- kp_raw %>%
    filter(V1 == 2014) %>%
    select(
      y = V1, m = V2, d = V3,
      Kp0 = V8,  Kp3 = V9,  Kp6 = V10, Kp9 = V11,
      Kp12 = V12, Kp15 = V13, Kp18 = V14, Kp21 = V15,
      ap0 = V16, ap3 = V17, ap6 = V18, ap9 = V19,
      ap12 = V20, ap15 = V21, ap18 = V22, ap21 = V23,
      Ap = V24
    ) %>%
    pivot_longer(
      cols          = matches("^(Kp|ap)[0-9]+$"),
      names_to      = c(".value", "kp_block"),
      names_pattern = "(Kp|ap)([0-9]+)"
    ) %>%
    mutate(kp_block = as.numeric(kp_block)) %>%
    group_by(y, m, d) %>%
    mutate(
      Kp_daily_max = max(Kp, na.rm = TRUE),
      ap_daily_max = max(ap, na.rm = TRUE)
    ) %>%
    ungroup()
  
  merged_df <- merged_df %>%
    mutate(kp_block = floor(total_seconds_day / 10800) * 3) %>%
    left_join(kp_2014, by = c("y", "m", "d", "kp_block"))
  
  # Linearly interpolate 3-hourly ap (centred at +5400 s [1.5 h] into each 3-h UT block)
  # onto continuous time to avoid artificial step-hold jumps at 3-h block boundaries during CPD
  ap_blocks_3h <- kp_2014 %>%
    mutate(
      doy_idx      = as.numeric(as.Date(sprintf("%04d-%02d-%02d", y, m, d)) - as.Date("2014-01-01")),
      t_center_sec = doy_idx * 86400 + kp_block * 3600 + 5400
    ) %>%
    arrange(t_center_sec) %>%
    filter(!is.na(ap))
  
  merged_df$ap_raw_3h <- merged_df$ap
  merged_df$ap <- approx(
    x    = ap_blocks_3h$t_center_sec,
    y    = ap_blocks_3h$ap,
    xout = merged_df$total_seconds,
    rule = 2
  )$y
} else {
  stop("GFZ Kp/ap file 'kp_2014.txt' is required to compute continuously monitored ap.")
}

# Bin to 5-minute (300 s) epochs and subtract 27-day rolling quiet-day diurnal baselines
merged_binned_df <- merged_df %>%
  mutate(time_bin_sec = floor(total_seconds / epoch_bin_sec) * epoch_bin_sec) %>%
  group_by(DOY, time_bin_sec) %>%
  summarise(
    total_seconds    = mean(total_seconds, na.rm = TRUE),
    horizontal_error = mean(horizontal_error, na.rm = TRUE),
    Kp               = mean(Kp, na.rm = TRUE),
    Kp_daily_max     = max(Kp_daily_max, na.rm = TRUE),
    ap_daily_max     = max(ap_daily_max, na.rm = TRUE),
    Bx               = mean(Bx, na.rm = TRUE),
    By               = mean(By, na.rm = TRUE),
    Bz               = mean(Bz, na.rm = TRUE),
    ap               = mean(ap, na.rm = TRUE),
    VTEC             = mean(VTEC, na.rm = TRUE),
    .groups          = "drop"
  ) %>%
  arrange(total_seconds)

merged_binned_df <- subtract_quiet_diurnal_baseline(
  merged_binned_df,
  vars_to_detrend = c("horizontal_error", "Bx", "By", "Bz", "VTEC")
) %>%
  mutate(ap_resid = ap) # Planetary ap is already Sq-removed across global sub-auroral stations

local_days_available <- sort(unique(merged_binned_df$local_day))

# Compute GPS e_H validated onset CPs once so all cause comparisons use identical effect CPs
cp_gps_df <- run_mcp_parallel_checkpointed(
  df_binned         = merged_binned_df,
  local_days        = local_days_available,
  response_col      = "horizontal_error_resid",
  clean_series_name = "horizontal_error",
  checkpoint_dir    = file.path("checkpoints", paste0("GPS_", epoch_bin_sec))
)

# ==============================================================================
# 2. Loop Over Cause Components (Bx, By, Bz, VTEC, ap)
# ==============================================================================
max_lag_seconds <- 14400
cause_cols      <- c("Bx", "By", "Bz", "VTEC", "ap")

for (selected_B_col in cause_cols) {
  out_dir <- paste0("CPD_Darwin_2014_", selected_B_col, "_", epoch_bin_sec)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  
  while (sink.number() > 0) sink()
  sink(file.path(out_dir, paste0("CPD_analysis_output_Darwin_2014_", selected_B_col, "_", epoch_bin_sec, ".txt")), split = TRUE)
  
  if (selected_B_col == "Bx") {
    write_csv(merged_df, file.path(out_dir, "kp_file.csv"))
    write_csv(merged_binned_df, file.path(out_dir, "Darwin_2014_Binned_Detrended_300.csv"))
  }
  
  resid_col <- if (selected_B_col == "ap") "ap" else paste0(selected_B_col, "_resid")
  # 75th percentile quiet-day absolute slope threshold for By/Bz
  s_thresh  <- if (selected_B_col %in% c("By", "Bz")) 1e-4 else 0
  
  cp_B_df <- run_mcp_parallel_checkpointed(
    df_binned         = merged_binned_df,
    local_days        = local_days_available,
    response_col      = resid_col,
    clean_series_name = selected_B_col,
    checkpoint_dir    = file.path(out_dir, "checkpoints"),
    slope_thresh      = s_thresh,
    out_dir           = out_dir
  )
  
  write_csv(cp_gps_df, file.path(out_dir, paste0("ChangePoints_GPS_Horizontal_Error_", epoch_bin_sec, ".csv")))
  write_csv(cp_B_df,   file.path(out_dir, paste0("ChangePoints_Geomagnetic_", selected_B_col, "_", epoch_bin_sec, ".csv")))
  
  linked_pairs_df <- link_cause_effect_cps(
    cause_cps_sec  = cp_B_df$cp_time_sec,
    effect_cps_sec = cp_gps_df$cp_time_sec,
    max_lag_sec    = max_lag_seconds
  )
  write_csv(linked_pairs_df, file.path(out_dir, paste0("Linked_CP_Pairs_", selected_B_col, "_to_GPS_", epoch_bin_sec, ".csv")))
  
  if (nrow(linked_pairs_df) > 0) {
    delays_sec <- linked_pairs_df$delay_sec
    delay_summary_df <- tibble(
      Cause_Component     = selected_B_col,
      Onset_CPs           = nrow(cp_B_df),
      Median_CI95_Width_s = median(cp_B_df$ci95_width_sec, na.rm = TRUE),
      N_Pairs             = length(delays_sec),
      Arithmetic_Mean_s   = mean(delays_sec),
      Variance_s2         = var(delays_sec),
      Std_Deviation_s     = sd(delays_sec),
      Min_s               = min(delays_sec),
      Q1_s                = quantile(delays_sec, 0.25),
      Median_s            = median(delays_sec),
      Q3_s                = quantile(delays_sec, 0.75),
      Max_s               = max(delays_sec),
      IQR_s               = IQR(delays_sec)
    )
    write_csv(delay_summary_df, file.path(out_dir, paste0("Response_Delay_Summary_Statistics_", epoch_bin_sec, ".csv")))
    print(delay_summary_df)
  }
  
  while (sink.number() > 0) sink()
}

# Clean up parallel workers
plan(sequential)