library(dplyr)
library(lubridate)

predict_st_idw <- function(train_df,
                           target_df,
                           power = 2,
                           gamma_m_per_hr = 5000,
                           max_time_lag_hr = 6,
                           max_neighbors = 12) {
  # Pre-extract vectors for fast computation
  tr_x <- train_df$x
  tr_y <- train_df$y
  tr_t <- train_df$t_hours
  tr_z <- train_df$o3_ppb
  
  n_pred <- nrow(target_df)
  preds  <- numeric(n_pred)
  
  for (i in seq_len(n_pred)) {
    dt <- abs(tr_t - target_df$t_hours[i])
    idx <- which(dt <= max_time_lag_hr)
    
    # Fallback if no observations exist within max_time_lag_hr
    if (length(idx) == 0) {
      idx <- order(dt)[seq_len(min(max_neighbors, length(dt)))]
      dt  <- dt[idx]
    } else {
      dt <- dt[idx]
    }
    
    dx   <- tr_x[idx] - target_df$x[i]
    dy   <- tr_y[idx] - target_df$y[i]
    dist <- sqrt(dx^2 + dy^2 + (gamma_m_per_hr * dt)^2)
    
    # Keep closest `max_neighbors` in space-time
    if (length(dist) > max_neighbors) {
      keep <- order(dist)[seq_len(max_neighbors)]
      dist <- dist[keep]
      z_sub <- tr_z[idx[keep]]
    } else {
      z_sub <- tr_z[idx]
    }
    
    # Exact match safeguard (dist == 0)
    if (any(dist < 1e-6)) {
      preds[i] <- mean(z_sub[dist < 1e-6])
    } else {
      w <- 1 / (dist^power)
      preds[i] <- sum(w * z_sub) / sum(w)
    }
  }
  
  preds
}

# ==============================================================================
# EXAMPLE: RUN 3D IDW ON A SLIDING WINDOW (LOSO-CV + MOBILE PREDICTION)
# ==============================================================================
run_idw_window <- function(target_date,
                           stat_clean,
                           mob_clean,
                           power = 2,
                           gamma_m_per_hr = 5000) {
  target_date <- as_date(target_date)
  win_start   <- target_date - days(6)
  backfill_dt <- target_date - days(1)
  
  stat_win <- stat_clean |> filter(date >= win_start & date <= target_date)
  mob_win  <- mob_clean  |> filter(date >= backfill_dt & date <= target_date)
  
  if (nrow(stat_win) < 24 || nrow(mob_win) == 0) return(NULL)
  
  t_origin <- as.POSIXct(paste0(win_start, " 00:00:00"), tz = "America/Denver")
  stat_win <- stat_win |> mutate(t_hours = as.numeric(difftime(timestamp, t_origin, units = "hours")))
  mob_win  <- mob_win  |> mutate(t_hours = as.numeric(difftime(timestamp, t_origin, units = "hours")))
  
  # 1. LOSO-CV across stationary monitors on Day T-1 & Day T
  # eval_stations <- stat_win |> filter(date >= backfill_dt) |> pull(station_id) |> unique()
  # cv_list <- lapply(eval_stations, function(hid) {
  #   tr <- stat_win |> filter(station_id != hid)
  #   te <- stat_win |> filter(station_id == hid & date >= backfill_dt)
  #   gamma_m_per_hr = estimate_gamma_gstat(tr)
  #   if (nrow(tr) == 0 || nrow(te) == 0) return(NULL)
  #   te |> mutate(
  #     idw_pred = predict_st_idw(tr, te, power = power, gamma_m_per_hr = gamma_m_per_hr),
  #     cv_error = idw_pred - o3_ppb
  #   )
  # })
  
  # 2. Mobile background prediction & offset
  gamma_val <- estimate_gamma_gstat(stat_win)
  mob_out <- mob_win |> mutate(
    window_end_date = target_date,
    idw_bg_pred     = predict_st_idw(stat_win, mob_win, power = power, gamma_m_per_hr = gamma_m_per_hr),
    idw_offset      = o3_ppb - idw_bg_pred
  )
  
  list(cv = bind_rows(cv_list), mobile = mob_out)
}
