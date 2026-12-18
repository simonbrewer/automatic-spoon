library(gstat)
library(spacetime)
library(sp)
library(dplyr)

estimate_gamma_gstat <- function(stat_win, default_gamma = 5000) {
  # 1. Remove diurnal cycle & elevation trend so variogram captures residual ST structure
  fit_base <- lm(o3_ppb ~ factor(hour(timestamp)) + elev_100m, data = stat_win)
  stat_win$o3_resid <- residuals(fit_base)
  
  # 2. Build regular space-time grid (STFDF) required by gstat::variogramST
  stations <- stat_win |>
    distinct(station_id, x, y) |>
    arrange(station_id)
  
  times <- sort(unique(stat_win$timestamp))
  
  # Require at least 4 stations and 24 timestamps for a stable variogram
  if (nrow(stations) < 4 || length(times) < 24) {
    return(default_gamma)
  }
  
  grid_full <- expand.grid(
    station_id = stations$station_id,
    timestamp  = times,
    stringsAsFactors = FALSE
  ) |>
    left_join(stat_win |> select(station_id, timestamp, o3_resid),
              by = c("station_id", "timestamp")) |>
    arrange(timestamp, station_id) # STFDF expects space varying fastest, then time
  
  sp_pts <- SpatialPoints(
    coords      = as.matrix(stations[, c("x", "y")]),
    proj4string = CRS("+init=epsg:32612")
  )
  
  stfdf <- STFDF(
    sp   = sp_pts,
    time = times,
    data = data.frame(o3_resid = grid_full$o3_resid)
  )
  
  # 3. Compute empirical space-time variogram (lags 0..6 hours) and estimate anisotropy
  gamma_est <- tryCatch({
    vv <- variogramST(
      o3_resid ~ 1,
      data    = stfdf,
      tlags   = 0:6,
      cutoff  = 35000, # 35 km max spatial lag across Salt Lake Valley
      width   = 5000,  # 5 km spatial bins
      progress = FALSE
    )
    
    # Estimate anisotropy using linear/vgm model comparison ("linear" is robust for short lags)
    ani <- estiStAni(vv, interval = c(500, 50000), method = "linear")
    as.numeric(ani)
  }, error = function(e) default_gamma)
  
  # Clamp to a physically reasonable range (e.g., 500 to 50,000 m/hr)
  if (is.na(gamma_est) || gamma_est < 500 || gamma_est > 50000) {
    return(default_gamma)
  }
  
  gamma_est
}
