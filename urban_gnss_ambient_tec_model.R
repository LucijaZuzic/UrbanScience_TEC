# ==============================================================================
# File: urban_gnss_ambient_tec_model.R
# Title: An Ionospheric VTEC Nowcasting and Short-Term Forecasting Framework
#        Based on Extended Ambient Awareness for Resilient GNSS Applications
# Authors: Renato Filjar, Lucija Žužić, Teodor B. Iliev, Haris Haralambous
# ==============================================================================

rm(list = ls())

while (sink.number() > 0) sink()
closeAllConnections()

library(data.table)
library(tidyverse)
library(lubridate)
library(doParallel)
library(DataExplorer)
library(fitdistrplus)
library(caret)
library(glmnet)
library(ranger)
library(gbm)
library(nnet)
library(gridExtra)
library(sf)
library(ggspatial)
library(prettymapr)
library(zoo)

oldw <- getOption("warn")
options(warn = -1)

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

out_dir <- "UrbanSci_Results_2026_Revised"
dir.create(out_dir, showWarnings = FALSE)
dir.create(file.path(out_dir, "Klobuchar"), showWarnings = FALSE)

model_abbreviations <- c("LT_Clim", "LM", "LM_Ridge", "KNN", "NN", "RF", "SGB")

for (m in model_abbreviations) {
  dir.create(file.path(out_dir, m), showWarnings = FALSE)
}

sink(file.path(out_dir, "analysis_output_2026_revised.txt"), split = TRUE)
cat("====================================================================\n")
cat(" REVISED LEAK-FREE AMBIENT-AWARENESS VTEC NOWCAST/FORECAST PIPELINE \n")
cat("====================================================================\n\n")

# ==============================================================================
# 1. STATION AND VLF TRANSMITTER METADATA + OBSERVING NETWORK MAP
# ==============================================================================

stations_local <- data.frame(
  place   = c("IGS Nanoose Bay (NANO)", "INTERMAGNET Victoria (VIC)", "SID Monitor (JPO)"),
  lon     = c(-124.086, -123.415, -124.681),
  lat     = c(49.295, 48.520, 49.937),
  nudge_x = c(0.32, 0.30, -0.30),
  nudge_y = c(-0.06, 0.08, 0.08)
)

vlf_meta <- data.frame(
  callsign    = c("NAA", "NLK", "NML", "NPM", "NWC"),
  name        = c("Cutler, ME", "Jim Creek, WA", "LaMoure, ND", "Lualualei, HI", "North West Cape, AU"),
  freq_khz    = c(24.0, 24.8, 25.2, 21.4, 19.8),
  dist_km     = c(4261.0, 278.7, 1983.4, 4315.0, 14056.0),
  azimuth_deg = c(299.0, 314.8, 291.2, 34.5, 43.2)
)

tryCatch({
  stations_sf <- st_as_sf(stations_local, coords = c("lon", "lat"), crs = 4326)
  map_plot <- ggplot() +
    annotation_map_tile(type = "osm", zoomin = 0) +
    geom_sf(data = stations_sf, color = "red", size = 3.5) +
    geom_sf_text(
      data = stations_sf,
      aes(label = place),
      nudge_x = stations_local$nudge_x,
      nudge_y = stations_local$nudge_y,
      fontface = "bold", color = "black", size = 3.3
    ) +
    coord_sf(xlim = c(-126.0, -122.0), ylim = c(48.1, 50.6), crs = 4326, datum = 4326) +
    theme_minimal() +
    labs(
      title = "GNSS, Geomagnetic, and SID Observing Network (BC, Canada) | (c) OpenStreetMap",
      x = "Longitude [deg E]", y = "Latitude [deg N]"
    )
  ggsave(
    filename = file.path(out_dir, "Observing_stations_map_BC.pdf"),
    plot = map_plot, width = 8, height = 6, units = "in", dpi = 600
  )
}, error = function(e) {
  cat("Note: Map tile download skipped (offline mode); continuing analysis.\n")
})

# ==============================================================================
# 2. READ RINEX NAVIGATION FILES (.26n) & VERIFY IS-GPS-200N VS COSINE KLOBUCHAR
# ==============================================================================

parse_rinex_nav_all <- function() {
  nav_files <- sort(list.files(pattern = "^brdc[0-9]{3}0\\.[0-9]{2}n$", full.names = TRUE))
  if (length(nav_files) == 0) stop("No brdcDDD0.YYn navigation files found!")
  res_list <- lapply(nav_files, function(fname) {
    doy <- as.integer(substr(basename(fname), 5, 7))
    lines <- readLines(fname, n = 50, warn = FALSE)
    a_line <- grep("ION ALPHA", lines, value = TRUE)
    b_line <- grep("ION BETA",  lines, value = TRUE)
    if (length(a_line) == 0) a_line <- lines[4]
    if (length(b_line) == 0) b_line <- lines[5]
    
    clean_nums <- function(s) {
      s <- sub("ION ALPHA.*$", "", s)
      s <- sub("ION BETA.*$",  "", s)
      s <- gsub("D", "E", s)
      s <- gsub("([0-9])([+-][0-9]{2})", "\\1E\\2", gsub("E([+-])", "E\\1", s))
      vals <- as.numeric(unlist(regmatches(s, gregexpr("[+-]?[0-9]*\\.?[0-9]+([eE][+-]?[0-9]+)?", s))))
      vals[1:4]
    }
    alphas <- clean_nums(a_line[1])
    betas  <- clean_nums(b_line[1])
    data.frame(
      DOY = doy,
      A1 = alphas[1], A2 = alphas[2], A3 = alphas[3], A4 = alphas[4],
      B1 = betas[1],  B2 = betas[2],  B3 = betas[3],  B4 = betas[4]
    )
  })
  res_df <- do.call(rbind, res_list)
  write.csv(res_df, file.path(out_dir, "Klobuchar_2026.csv"), row.names = FALSE)
  return(res_df)
}

klobuchar_coeff <- parse_rinex_nav_all()
cat("\n--- Extracted Broadcast Klobuchar Coefficients ---\n")
print(klobuchar_coeff)

# 2A. Official IS-GPS-200N Klobuchar Formulation (semi-circles + 4th-order polynomial)
compute_klobuchar_is_gps_200n <- function(df_epochs, klob_df,
                                          lat_deg = 49.295, lon_deg = -124.086,
                                          elev_deg = 90.0, azim_deg = 0.0) {
  c_light <- 2.99792458E+08
  f_L1    <- 1575.42E+06
  
  # Semi-circles (1 sc = 180 deg)
  phi_u <- lat_deg / 180.0
  lam_u <- lon_deg / 180.0
  E_sc  <- elev_deg / 180.0
  A_rad <- azim_deg * pi / 180.0
  
  # Earth-centred angle psi (semi-circles) per IS-GPS-200N
  psi <- (0.0137 / (E_sc + 0.11)) - 0.022
  
  # Sub-ionospheric latitude phi_i (semi-circles), clamped to [-0.416, +0.416]
  phi_i <- phi_u + psi * cos(A_rad)
  phi_i <- pmin(0.416, pmax(-0.416, phi_i))
  
  # Sub-ionospheric longitude lam_i (semi-circles)
  lam_i <- lam_u + (psi * sin(A_rad)) / cos(phi_i * pi)
  
  # Geomagnetic latitude phi_m (semi-circles) per IS-GPS-200N
  phi_m <- phi_i + 0.064 * cos((lam_i - 1.617) * pi)
  
  df_merged <- df_epochs %>% left_join(klob_df, by = "DOY")
  ut_sec <- hour(df_merged$datetime) * 3600 + minute(df_merged$datetime) * 60 + second(df_merged$datetime)
  
  t_local <- (43200.0 * lam_i + ut_sec) %% 86400.0
  
  AMP <- df_merged$A1 + df_merged$A2 * phi_m + df_merged$A3 * (phi_m^2) + df_merged$A4 * (phi_m^3)
  AMP <- ifelse(AMP < 0, 0, AMP)
  
  PER <- df_merged$B1 + df_merged$B2 * phi_m + df_merged$B3 * (phi_m^2) + df_merged$B4 * (phi_m^3)
  PER <- ifelse(PER < 72000, 72000, PER)
  
  x <- 2.0 * pi * (t_local - 50400.0) / PER
  
  # Slant obliquity factor F (equals 1.000 at zenith E = 90 deg -> E_sc = 0.5)
  F_obl <- 1.0 + 16.0 * ((0.53 - E_sc)^3)
  
  # 4th-order polynomial approximation per IS-GPS-200N; convert back to vertical equivalent
  I_vert <- ifelse(
    abs(x) < 1.57,
    5.0E-09 + AMP * (1.0 - (x^2) / 2.0 + (x^4) / 24.0),
    5.0E-09
  )
  # Note: At E = 90 deg, F_obl = 1.000432 in IS-GPS-200N polynomial; vertical delay is I_vert
  vtec_klob <- (c_light * I_vert * (f_L1^2)) / (40.3E+16)
  return(vtec_klob)
}

# 2B. Legacy Spherical-Pole Analytical Cosine Klobuchar Formulation (for verification audit)
compute_klobuchar_legacy_cosine <- function(df_epochs, klob_df, lat_deg = 49.295, lon_deg = -124.086) {
  c_light <- 2.99792458E+08
  fip <- 78.3 * pi / 180; lop <- 291.0 * pi / 180
  fiI <- lat_deg * pi / 180; loI <- lon_deg * pi / 180
  fim <- asin(sin(fiI) * sin(fip) + cos(fiI) * cos(fip) * cos(loI - lop))
  
  df_merged <- df_epochs %>% left_join(klob_df, by = "DOY")
  ut_sec <- hour(df_merged$datetime) * 3600 + minute(df_merged$datetime) * 60 + second(df_merged$datetime)
  
  AI <- pmax(0, df_merged$A1 + df_merged$A2 * (fim / pi) + df_merged$A3 * ((fim / pi)^2) + df_merged$A4 * ((fim / pi)^3))
  PI <- pmax(72000, df_merged$B1 + df_merged$B2 * (fim / pi) + df_merged$B3 * ((fim / pi)^2) + df_merged$B4 * ((fim / pi)^3))
  t_local <- (43200 * loI / pi + ut_sec) %% 86400
  XI <- 2 * pi * (t_local - 50400) / PI
  I1 <- 5E-09 + ifelse(abs(XI) < (pi / 2), AI * cos(XI), 0)
  return(c_light * I1 * (1575.42E+06)^2 / (40.3E+16))
}

# ==============================================================================
# 3. PARSE GPS VTEC (.Cmn) + MULTI-GEOMETRY IPP KLOBUCHAR VERIFICATION
# ==============================================================================

assign_case_label <- function(doy_vec) {
  ifelse(doy_vec %in% c(19, 20, 21), "Case1_Jan2026",
         ifelse(doy_vec %in% c(184, 185, 186), "Case2_Jul2026", "Case3_Control"))
}

parse_cmn_files <- function(klob_df) {
  cmn_files <- sort(list.files(pattern = "^nano.*\\.Cmn$", full.names = TRUE))
  if (length(cmn_files) == 0) stop("No nano*.Cmn files found in working directory!")
  
  all_cmn <- lapply(cmn_files, function(f) {
    lines <- readLines(f, warn = FALSE)
    hdr_idx <- grep("Vtec", lines, ignore.case = TRUE)
    if (length(hdr_idx) > 0) {
      skip_n <- hdr_idx[length(hdr_idx)]
      hdr_tokens <- unlist(strsplit(trimws(lines[skip_n]), "\\s+"))
      dt <- fread(f, skip = skip_n, header = FALSE, fill = TRUE)
      if (ncol(dt) == length(hdr_tokens)) setnames(dt, hdr_tokens)
    } else {
      dt <- fread(f, skip = 5, header = FALSE, fill = TRUE)
    }
    
    date_str <- regmatches(basename(f), regexpr("[0-9]{4}-[0-9]{2}-[0-9]{2}", basename(f)))
    base_date <- as.POSIXct(paste0(date_str, " 00:00:00"), tz = "UTC")
    
    col_names_low <- tolower(names(dt))
    time_col <- which(col_names_low %in% c("time", "ut", "v2"))[1]; if (is.na(time_col)) time_col <- 2
    vtec_col <- which(col_names_low %in% c("vtec", "tec", "v8", "v9", "v10"))[1]; if (is.na(vtec_col)) vtec_col <- ncol(dt) - 1
    elev_col <- which(col_names_low %in% c("ele", "elev", "el", "v5"))[1]
    azim_col <- which(col_names_low %in% c("azi", "az", "azim", "v4"))[1]
    
    ut_val   <- as.numeric(dt[[time_col]])
    vtec_val <- as.numeric(dt[[vtec_col]])
    elev_val <- if (!is.na(elev_col)) as.numeric(dt[[elev_col]]) else rep(90.0, nrow(dt))
    azim_val <- if (!is.na(azim_col)) as.numeric(dt[[azim_col]]) else rep(0.0, nrow(dt))
    
    keep <- !is.na(ut_val) & !is.na(vtec_val) & !is.na(elev_val) & elev_val >= 20 & vtec_val > 0 & vtec_val < 200
    if (!any(keep)) return(NULL)
    
    ut_kept <- ut_val[keep]
    ut_sec  <- if (max(ut_kept, na.rm = TRUE) <= 24.5) round(ut_kept * 3600) else round(ut_kept)
    ts_30s  <- base_date + ut_sec
    
    sub_dt <- data.table(
      datetime_30s = ts_30s,
      DOY          = yday(ts_30s),
      Vtec         = vtec_val[keep],
      Elev         = elev_val[keep],
      Azim         = ifelse(is.na(azim_val[keep]), 0.0, azim_val[keep])
    )
    # Compute satellite-geometry IPP Klobuchar VTEC for each ray path
    sub_dt[, Klob_IPP := compute_klobuchar_is_gps_200n(
      data.frame(datetime = datetime_30s, DOY = DOY),
      klob_df, elev_deg = Elev, azim_deg = Azim
    )]
    return(sub_dt)
  })
  
  dt_raw <- rbindlist(all_cmn)
  dt_5m <- dt_raw[, .(datetime = floor_date(datetime_30s, "5 minutes"), Vtec, Klob_IPP)][
    , .(TEC = median(Vtec, na.rm = TRUE),
        Klobuchar_IPP_TEC = median(Klob_IPP, na.rm = TRUE),
        n_rays = .N),
    by = datetime
  ][order(datetime)]
  
  dt_5m[, DOY  := yday(datetime)]
  dt_5m[, Case := assign_case_label(DOY)]
  return(as.data.frame(dt_5m))
}

tec_5m <- parse_cmn_files(klobuchar_coeff)

# ==============================================================================
# 4. PARSE GEOMAGNETIC OBSERVATIONS (INTERMAGNET VICTORIA) - NO PRE-SPLIT IMPUTE
# ==============================================================================

parse_vic_geomag <- function() {
  vic_files <- sort(list.files(pattern = "^vic.*\\.txt$", full.names = TRUE))
  if (length(vic_files) == 0) stop("No vic*.txt geomagnetic files found!")
  
  geom_list <- lapply(vic_files, function(f) {
    lines <- readLines(f, warn = FALSE)
    hdr_idx <- grep("^\\s*DATE\\s+TIME", lines, ignore.case = TRUE)
    if (length(hdr_idx) > 0) {
      dt <- fread(f, skip = hdr_idx[1], header = FALSE, fill = TRUE)
      dt_clean <- data.table(
        datetime_1m = ymd_hms(paste(dt[[1]], substr(dt[[2]], 1, 8)), tz = "UTC"),
        Bx = as.numeric(dt[[4]]), By = as.numeric(dt[[5]]), Bz = as.numeric(dt[[6]])
      )
    } else {
      non_comment <- grep("^[^#|%]", lines)
      dt <- fread(text = lines[non_comment], fill = TRUE)
      if (is.character(dt[[1]]) && is.character(dt[[2]]) && grepl(":", dt[[2]][1])) {
        ts <- parse_date_time(paste(dt[[1]], dt[[2]]), orders = c("Ymd HMS", "dmY HMS", "Y-m-d H:M:S"), tz = "UTC")
        bx_idx <- ifelse(ncol(dt) >= 6, 4, 3)
      } else {
        ts <- parse_date_time(dt[[1]], orders = c("Ymd HMS", "Y-m-d H:M:S"), tz = "UTC")
        bx_idx <- 2
      }
      dt_clean <- data.table(
        datetime_1m = ts,
        Bx = as.numeric(dt[[bx_idx]]), By = as.numeric(dt[[bx_idx + 1]]), Bz = as.numeric(dt[[bx_idx + 2]])
      )
    }
    dt_clean[abs(Bx) >= 88888 | abs(By) >= 88888 | abs(Bz) >= 88888, c("Bx", "By", "Bz") := NA]
    na.omit(dt_clean)
  })
  
  dt_all <- rbindlist(geom_list)[order(datetime_1m)]
  dt_5m <- dt_all[, .(datetime = floor_date(datetime_1m, "5 minutes"), Bx, By, Bz)][
    , .(Bx = mean(Bx, na.rm = TRUE), By = mean(By, na.rm = TRUE), Bz = mean(Bz, na.rm = TRUE)),
    by = datetime
  ][order(datetime)]
  
  dt_5m[, DOY := yday(datetime)]
  dt_5m[, Case := assign_case_label(DOY)]
  # Strictly causal 5-min backward difference (checks exact 300s lag so gaps do not create false derivatives)
  dt_5m[, dt_sec := as.numeric(difftime(datetime, shift(datetime, 1, type = "lag"), units = "secs")), by = Case]
  dt_5m[, `:=`(
    dBx = ifelse(dt_sec == 300, Bx - shift(Bx, 1, type = "lag"), NA_real_),
    dBy = ifelse(dt_sec == 300, By - shift(By, 1, type = "lag"), NA_real_),
    dBz = ifelse(dt_sec == 300, Bz - shift(Bz, 1, type = "lag"), NA_real_)
  ), by = Case]
  dt_5m[, dt_sec := NULL]
  return(as.data.frame(dt_5m))
}

geom_5m <- parse_vic_geomag()

# ==============================================================================
# 5. PARSE VLF SID OBSERVATIONS (JPO) - NO GLOBAL SCALING PRIOR TO SPLITTING!
# ==============================================================================

parse_sid_jpo_leakfree <- function() {
  sid_files <- sort(list.files(pattern = "^JPO_0306_.*\\.txt$", full.names = TRUE))
  if (length(sid_files) == 0) stop("No JPO_0306_*.txt SID files found!")
  
  sid_list <- lapply(sid_files, function(f) {
    bname <- basename(f)
    callsign <- sub("^JPO_0306_([A-Z0-9]+)_.*$", "\\1", bname)
    file_date <- regmatches(bname, regexpr("[0-9]{4}-[0-9]{2}-[0-9]{2}", bname))
    
    lines <- readLines(f, warn = FALSE)
    data_lines <- lines[!grepl("^\\s*[#%]", lines) & nzchar(trimws(lines))]
    if (length(data_lines) == 0) return(NULL)
    
    dt <- fread(text = data_lines, header = FALSE, fill = TRUE)
    if (any(grepl("[A-Za-z]", as.character(dt[1, ncol(dt), with = FALSE])))) dt <- dt[-1]
    
    if (ncol(dt) == 2) {
      ts <- ymd_hms(dt[[1]], tz = "UTC", quiet = TRUE)
      if (all(is.na(ts))) ts <- ymd_hms(paste(file_date, dt[[1]]), tz = "UTC", quiet = TRUE)
      sig <- as.numeric(dt[[2]])
    } else if (ncol(dt) >= 3) {
      ts <- ymd_hms(paste(dt[[1]], dt[[2]]), tz = "UTC", quiet = TRUE)
      if (all(is.na(ts))) ts <- ymd_hms(dt[[1]], tz = "UTC", quiet = TRUE)
      sig <- as.numeric(dt[[ncol(dt)]])
    } else {
      return(NULL)
    }
    data.table(datetime_raw = ts, station = callsign, signal = sig)[!is.na(datetime_raw) & !is.na(signal)]
  })
  
  dt_sid <- rbindlist(sid_list)
  dt_5m <- dt_sid[, .(datetime = floor_date(datetime_raw, "5 minutes"), station, signal)][
    , .(signal = mean(signal, na.rm = TRUE)),
    by = .(station, datetime)
  ][order(station, datetime)]
  
  dt_5m[, DOY := yday(datetime)]
  dt_5m[, Case := assign_case_label(DOY)]
  dt_5m[, dt_sec := as.numeric(difftime(datetime, shift(datetime, 1, type = "lag"), units = "secs")), by = .(station, Case)]
  dt_5m[, dSignal := ifelse(dt_sec == 300, signal - shift(signal, 1, type = "lag"), NA_real_), by = .(station, Case)]
  
  dt_wide <- dcast(dt_5m, datetime + Case ~ station, value.var = c("signal", "dSignal"))
  return(as.data.frame(dt_wide))
}

sid_5m <- parse_sid_jpo_leakfree()

# Helper function to compute directional SID azimuth features ONLY using training-set mean & SD
append_directional_sid_features <- function(train_df, eval_df, vlf_meta_df) {
  az_map <- setNames(vlf_meta_df$azimuth_deg * pi / 180, vlf_meta_df$callsign)
  dsig_cols <- intersect(paste0("dSignal_", vlf_meta_df$callsign), names(train_df))
  
  ew_tr <- rep(0, nrow(train_df)); ns_tr <- rep(0, nrow(train_df))
  ew_ev <- rep(0, nrow(eval_df));  ns_ev <- rep(0, nrow(eval_df))
  
  for (st in vlf_meta_df$callsign) {
    sc <- paste0("dSignal_", st)
    if (sc %in% dsig_cols) {
      mu_tr <- mean(train_df[[sc]], na.rm = TRUE)
      sd_tr <- sd(train_df[[sc]], na.rm = TRUE)
      if (is.na(sd_tr) || sd_tr == 0) sd_tr <- 1.0
      
      z_tr <- (train_df[[sc]] - mu_tr) / sd_tr
      z_ev <- (eval_df[[sc]]  - mu_tr) / sd_tr
      
      ew_tr <- ew_tr + z_tr * sin(az_map[[st]])
      ns_tr <- ns_tr + z_tr * cos(az_map[[st]])
      ew_ev <- ew_ev + z_ev * sin(az_map[[st]])
      ns_ev <- ns_ev + z_ev * cos(az_map[[st]])
    }
  }
  train_df$SID_Az_EW <- ew_tr / max(1, length(dsig_cols))
  train_df$SID_Az_NS <- ns_tr / max(1, length(dsig_cols))
  eval_df$SID_Az_EW  <- ew_ev / max(1, length(dsig_cols))
  eval_df$SID_Az_NS  <- ns_ev / max(1, length(dsig_cols))
  return(list(train = train_df, eval = eval_df))
}

# ==============================================================================
# 6. MISSING-DATA AUDIT, IMPUTATION SENSITIVITY & KLOBUCHAR VERIFICATION
# ==============================================================================

envi_raw <- tec_5m %>%
  left_join(geom_5m %>% dplyr::select(-DOY, -Case), by = "datetime") %>%
  left_join(sid_5m  %>% dplyr::select(-Case),       by = "datetime") %>%
  arrange(datetime)

# Add Local-Time and Seasonal Harmonic Features (for diurnal climatology baseline & ablation)
ut_hours <- hour(envi_raw$datetime) + minute(envi_raw$datetime) / 60.0
lt_hours <- (ut_hours + (-124.086 / 15.0)) %% 24.0
envi_raw$LT_sin  <- sin(2 * pi * lt_hours / 24.0)
envi_raw$LT_cos  <- cos(2 * pi * lt_hours / 24.0)
envi_raw$DOY_sin <- sin(2 * pi * envi_raw$DOY / 365.25)
envi_raw$DOY_cos <- cos(2 * pi * envi_raw$DOY / 365.25)

# Official IS-GPS-200N vs Legacy Cosine Klobuchar comparison
envi_raw$Klobuchar_TEC        <- compute_klobuchar_is_gps_200n(envi_raw, klobuchar_coeff)
envi_raw$Klobuchar_Cosine_TEC <- compute_klobuchar_legacy_cosine(envi_raw, klobuchar_coeff)

klob_diff_is_vs_cos <- envi_raw$Klobuchar_TEC - envi_raw$Klobuchar_Cosine_TEC
klob_diff_zen_vs_ipp <- envi_raw$Klobuchar_TEC - envi_raw$Klobuchar_IPP_TEC

cat("\n--- KLOBUCHAR IMPLEMENTATION VERIFICATION (IS-GPS-200N vs. Legacy Cosine & IPP) ---\n")
cat(sprintf("IS-GPS-200N vs. Legacy Spherical-Cosine: RMSE = %.4f TECU | MAE = %.4f TECU | MaxAbs = %.4f TECU\n",
            sqrt(mean(klob_diff_is_vs_cos^2, na.rm = TRUE)),
            mean(abs(klob_diff_is_vs_cos), na.rm = TRUE),
            max(abs(klob_diff_is_vs_cos), na.rm = TRUE)))
cat(sprintf("IS-GPS-200N Zenith vs. Multi-Ray IPP Median: RMSE = %.4f TECU | MAE = %.4f TECU | MaxAbs = %.4f TECU\n",
            sqrt(mean(klob_diff_zen_vs_ipp^2, na.rm = TRUE)),
            mean(abs(klob_diff_zen_vs_ipp), na.rm = TRUE),
            max(abs(klob_diff_zen_vs_ipp), na.rm = TRUE)))

base_sensor_cols <- c(
  "Bx", "By", "Bz", "dBx", "dBy", "dBz",
  grep("^signal_",  names(envi_raw), value = TRUE),
  grep("^dSignal_", names(envi_raw), value = TRUE)
)
valid_base_preds <- base_sensor_cols[colMeans(is.na(envi_raw[, base_sensor_cols, drop = FALSE])) < 0.35]

# Report Missing-Data Proportions and Contiguous Gap Lengths BEFORE any filtering/imputation
cat("\n--- PRE-PARTITION MISSING-DATA AUDIT (RAW SYNCHRONISED 5-MIN GRID) ---\n")
missing_audit <- data.frame(
  Variable = c("TEC", valid_base_preds),
  Missing_Count = sapply(c("TEC", valid_base_preds), function(cl) sum(is.na(envi_raw[[cl]]))),
  Missing_Pct   = round(100 * sapply(c("TEC", valid_base_preds), function(cl) mean(is.na(envi_raw[[cl]]))), 2),
  Max_Gap_Epochs = sapply(c("TEC", valid_base_preds), function(cl) {
    r <- rle(is.na(envi_raw[[cl]]))
    if (!any(r$values)) 0L else max(r$lengths[r$values])
  })
)
print(missing_audit)
write.csv(missing_audit, file.path(out_dir, "Missing_Data_Audit_2026.csv"), row.names = FALSE)

# Primary Dataset: Strictly Complete Cases (ZERO interpolation across epochs!)
keep_cols <- c("datetime", "DOY", "Case", "TEC", "Klobuchar_TEC", "Klobuchar_IPP_TEC",
               "LT_sin", "LT_cos", "DOY_sin", "DOY_cos", valid_base_preds)
envi_clean <- na.omit(envi_raw[, keep_cols])

# Also prepare Causal LOCF (past-only forward fill, maxgap = 6) dataset for imputation sensitivity check
envi_causal_locf <- envi_raw[, keep_cols] %>%
  group_by(Case) %>%
  mutate(across(all_of(valid_base_preds), ~ zoo::na.locf(.x, maxgap = 6, na.rm = FALSE))) %>%
  ungroup() %>%
  na.omit()

# Effective Independent Sample Size (Autocorrelation Audit)
acf_obj <- acf(envi_clean$TEC, lag.max = 36, plot = FALSE)
rho1    <- acf_obj$acf[2]
n_total <- nrow(envi_clean)
n_eff   <- n_total * (1 - rho1) / (1 + rho1)
efold_lag <- which(acf_obj$acf < (1 / exp(1)))[1] - 1

cat(sprintf("\nStrict Complete-Case Dataset: N_total = %d (Causal LOCF sensitivity N = %d)\n",
            n_total, nrow(envi_causal_locf)))
cat(sprintf("Lag-1 5-min Autocorrelation rho_1 = %.4f | Effective Sample Size N_eff = %.1f | e-folding lag = %d epochs (%d min)\n",
            rho1, n_eff, ifelse(is.na(efold_lag), 36, efold_lag), ifelse(is.na(efold_lag), 180, efold_lag * 5)))
cat("\nSynchronised Epoch Counts by Case and DOY:\n")
print(table(envi_clean$Case, envi_clean$DOY))

write.csv(envi_clean, file.path(out_dir, "Synchronised_5min_LeakFree_Dataset_2026.csv"), row.names = FALSE)

# ==============================================================================
# 7. EXPLORATORY DIAGNOSTICS & DESIGN-MATRIX RANK / COLLINEARITY CHECK
# ==============================================================================

tmp_all_az <- append_directional_sid_features(envi_clean, envi_clean, vlf_meta)$train
full_18_preds <- c(valid_base_preds, "SID_Az_EW", "SID_Az_NS")
X_mat <- as.matrix(tmp_all_az[, full_18_preds])
qr_rank <- qr(scale(X_mat))$rank
cond_num <- kappa(scale(X_mat))

cat(sprintf("\nDesign Matrix Audit: Nominal Predictors p = %d | Effective QR Rank r = %d | Condition Number kappa = %.2e\n",
            ncol(X_mat), qr_rank, cond_num))

pdf(file = file.path(out_dir, "Correlation_Heatmap_Ambient_Predictors.pdf"), width = 11, height = 9)
plot_correlation(tmp_all_az[, c("TEC", full_18_preds)], type = "continuous",
                 title = "Correlation Matrix: VTEC, Geomagnetic Field, SID VLF, Azimuths, and ROCs")
dev.off()

pdf(file = file.path(out_dir, "Cullen_Frey_Observed_TEC.pdf"), width = 7, height = 6)
descdist(envi_clean$TEC, boot = 1000)
mtext("Observed GPS VTEC [TECU] - Nanoose Bay, BC", side = 3, line = 0)
dev.off()

p_ts <- ggplot(envi_clean, aes(x = datetime)) +
  geom_line(aes(y = TEC, color = "Observed GPS VTEC"), linewidth = 0.7) +
  geom_line(aes(y = Klobuchar_TEC, color = "IS-GPS-200N Klobuchar VTEC"), linewidth = 0.7, linetype = "dashed") +
  facet_wrap(~ Case, scales = "free_x", ncol = 1) +
  scale_color_manual(values = c("Observed GPS VTEC" = "firebrick", "IS-GPS-200N Klobuchar VTEC" = "steelblue")) +
  theme_bw(base_size = 12) +
  labs(
    title = "Observed GPS VTEC vs. IS-GPS-200N Klobuchar Reconstruction (5-min Synchronised Epochs)",
    x = "Time [UTC]", y = "Vertical TEC [TECU]", color = "Series"
  )
ggsave(file.path(out_dir, "TEC_Klobuchar_TimeSeries_Cases.pdf"), p_ts, width = 10, height = 6)

# ==============================================================================
# 8. STATISTICAL METRICS (R2_OOS vs PEARSON r2 + BLOCK BOOTSTRAP 95% CIs)
# ==============================================================================

evaluate_predictions <- function(obs, pred, block_len = 12, n_boot = 1000, seed = 42) {
  ok <- !is.na(obs) & !is.na(pred)
  obs <- obs[ok]; pred <- pred[ok]
  n <- length(obs)
  err <- pred - obs
  
  rmse <- sqrt(mean(err^2))
  mae  <- mean(abs(err))
  mbe  <- mean(err)
  sse  <- sum(err^2)
  sst  <- sum((obs - mean(obs))^2)
  r2_oos <- ifelse(sst > 0, 1.0 - (sse / sst), NA_real_)
  r2_pearson <- if (sd(pred) > 0 && sd(obs) > 0) (cor(obs, pred)^2) else 0.0
  
  # Moving-block bootstrap 95% confidence intervals for RMSE and MAE
  set.seed(seed)
  if (n > block_len * 2) {
    n_blocks <- ceiling(n / block_len)
    starts <- seq_len(n - block_len + 1)
    boot_mat <- replicate(n_boot, {
      s_idx <- sample(starts, size = n_blocks, replace = TRUE)
      idx <- unlist(lapply(s_idx, function(s) s:(s + block_len - 1)))[1:n]
      e_b <- err[idx]
      c(sqrt(mean(e_b^2)), mean(abs(e_b)))
    })
    rmse_ci <- quantile(boot_mat[1, ], probs = c(0.025, 0.975), na.rm = TRUE)
    mae_ci  <- quantile(boot_mat[2, ], probs = c(0.025, 0.975), na.rm = TRUE)
  } else {
    rmse_ci <- c(NA_real_, NA_real_)
    mae_ci  <- c(NA_real_, NA_real_)
  }
  
  data.frame(
    N          = n,
    RMSE       = rmse,
    RMSE_CI_Lo = rmse_ci[1],
    RMSE_CI_Hi = rmse_ci[2],
    MAE        = mae,
    MAE_CI_Lo  = mae_ci[1],
    MAE_CI_Hi  = mae_ci[2],
    MBE        = mbe,
    R2_oos     = r2_oos,
    r2_Pearson = r2_pearson
  )
}

# Build Contiguous Temporal Folds for caret::trainControl (with 12-epoch = 60-min buffer)
make_contiguous_cv_folds <- function(n_rows, k_folds = 5, buffer = 12) {
  fold_id <- cut(seq_len(n_rows), breaks = k_folds, labels = FALSE)
  index_in  <- list()
  index_out <- list()
  for (k in seq_len(k_folds)) {
    val_idx <- which(fold_id == k)
    excl_lo <- max(1, min(val_idx) - buffer)
    excl_hi <- min(n_rows, max(val_idx) + buffer)
    trn_idx <- setdiff(seq_len(n_rows), excl_lo:excl_hi)
    if (length(trn_idx) >= 30) {
      index_in[[paste0("Fold", k)]]  <- trn_idx
      index_out[[paste0("Fold", k)]] <- val_idx
    }
  }
  list(index = index_in, indexOut = index_out)
}

# Unified model training helper with expanded regularised hyperparameter grids
fit_and_predict_suite <- function(train_df, test_df, feature_cols, tag_label = "BlockSplit") {
  cv_folds <- make_contiguous_cv_folds(nrow(train_df), k_folds = 5, buffer = 12)
  ctrl_block <- trainControl(
    method   = "cv",
    index    = cv_folds$index,
    indexOut = cv_folds$indexOut
  )
  
  p_feat <- length(feature_cols)
  tr_sub <- train_df[, c("TEC", feature_cols)]
  te_sub <- test_df[, c("TEC", feature_cols)]
  
  # Full-rank subset for OLS LM (excluding deterministic linear combinations SID_Az_EW/NS if dSignal present)
  lm_cols <- setdiff(feature_cols, c("SID_Az_EW", "SID_Az_NS"))
  if (length(lm_cols) == 0) lm_cols <- feature_cols
  
  preds_out <- list()
  times_out <- list()
  models_out <- list()
  
  # 0. Local-Time Diurnal Harmonic Climatology Baseline (LT_Clim)
  ptm <- Sys.time()
  lt_mod <- lm(TEC ~ LT_sin + LT_cos + DOY_sin + DOY_cos, data = train_df)
  t_tr <- as.numeric(difftime(Sys.time(), ptm, units = "secs"))
  ptm2 <- Sys.time()
  preds_out[["LT_Clim"]] <- as.numeric(predict(lt_mod, newdata = test_df))
  times_out[["LT_Clim"]] <- c(t_tr, as.numeric(difftime(Sys.time(), ptm2, units = "secs")))
  models_out[["LT_Clim"]] <- lt_mod
  
  # 1. Full-Rank OLS Linear Model (LM)
  ptm <- Sys.time()
  fit_lm <- train(TEC ~ ., data = train_df[, c("TEC", lm_cols)],
                  preProcess = c("center", "scale"), method = "lm", trControl = ctrl_block)
  t_tr <- as.numeric(difftime(Sys.time(), ptm, units = "secs"))
  ptm2 <- Sys.time()
  preds_out[["LM"]] <- as.numeric(predict(fit_lm, newdata = test_df[, lm_cols, drop = FALSE]))
  times_out[["LM"]] <- c(t_tr, as.numeric(difftime(Sys.time(), ptm2, units = "secs")))
  models_out[["LM"]] <- fit_lm
  
  # 2. L2-Regularised Ridge Linear Model (LM_Ridge, handles full p = 18 collinear matrix cleanly)
  ptm <- Sys.time()
  fit_ridge <- train(TEC ~ ., data = tr_sub, preProcess = c("center", "scale"),
                     method = "glmnet", trControl = ctrl_block,
                     tuneGrid = expand.grid(alpha = 0, lambda = 10^seq(-3, 2, length.out = 12)))
  t_tr <- as.numeric(difftime(Sys.time(), ptm, units = "secs"))
  ptm2 <- Sys.time()
  preds_out[["LM_Ridge"]] <- as.numeric(predict(fit_ridge, newdata = te_sub))
  times_out[["LM_Ridge"]] <- c(t_tr, as.numeric(difftime(Sys.time(), ptm2, units = "secs")))
  models_out[["LM_Ridge"]] <- fit_ridge
  
  # 3. k-Nearest Neighbours (expanded regularised k grid)
  ptm <- Sys.time()
  fit_knn <- train(TEC ~ ., data = tr_sub, preProcess = c("center", "scale"),
                   method = "knn", trControl = ctrl_block,
                   tuneGrid = expand.grid(k = c(7, 11, 15, 21, 31, 45)))
  t_tr <- as.numeric(difftime(Sys.time(), ptm, units = "secs"))
  ptm2 <- Sys.time()
  preds_out[["KNN"]] <- as.numeric(predict(fit_knn, newdata = te_sub))
  times_out[["KNN"]] <- c(t_tr, as.numeric(difftime(Sys.time(), ptm2, units = "secs")))
  models_out[["KNN"]] <- fit_knn
  
  # 4. Feedforward Neural Network (expanded 5 x 5 size/decay grid)
  ptm <- Sys.time()
  fit_nn <- train(TEC ~ ., data = tr_sub, preProcess = c("center", "scale"),
                  method = "nnet", trControl = ctrl_block,
                  tuneGrid = expand.grid(size = c(3, 5, 8, 12, 16),
                                         decay = c(0.001, 0.01, 0.05, 0.1, 0.5)),
                  linout = TRUE, maxit = 500, trace = FALSE)
  t_tr <- as.numeric(difftime(Sys.time(), ptm, units = "secs"))
  ptm2 <- Sys.time()
  preds_out[["NN"]] <- as.numeric(predict(fit_nn, newdata = te_sub))
  times_out[["NN"]] <- c(t_tr, as.numeric(difftime(Sys.time(), ptm2, units = "secs")))
  models_out[["NN"]] <- fit_nn
  
  # 5. Random Forest (expanded regularised mtry / min.node.size >= 10 grid)
  mtry_cand <- unique(pmin(p_feat, pmax(1, c(2, 4, 6, 9, 12))))
  ptm <- Sys.time()
  fit_rf <- train(TEC ~ ., data = tr_sub, preProcess = c("center", "scale"),
                  method = "ranger", trControl = ctrl_block,
                  importance = "permutation",
                  tuneGrid = expand.grid(
                    mtry = mtry_cand,
                    splitrule = c("variance", "extratrees"),
                    min.node.size = c(10, 20, 35, 50)
                  ),
                  num.threads = 1)
  t_tr <- as.numeric(difftime(Sys.time(), ptm, units = "secs"))
  ptm2 <- Sys.time()
  preds_out[["RF"]] <- as.numeric(predict(fit_rf, newdata = te_sub))
  times_out[["RF"]] <- c(t_tr, as.numeric(difftime(Sys.time(), ptm2, units = "secs")))
  models_out[["RF"]] <- fit_rf
  
  # 6. Stochastic Gradient Boosting (expanded 4-D grid)
  ptm <- Sys.time()
  fit_sgb <- train(TEC ~ ., data = tr_sub, preProcess = c("center", "scale"),
                   method = "gbm", trControl = ctrl_block, verbose = FALSE,
                   tuneGrid = expand.grid(
                     n.trees = c(100, 250, 500),
                     interaction.depth = c(1, 2, 3, 5),
                     shrinkage = c(0.01, 0.05, 0.1),
                     n.minobsinnode = c(10, 20)
                   ))
  t_tr <- as.numeric(difftime(Sys.time(), ptm, units = "secs"))
  ptm2 <- Sys.time()
  preds_out[["SGB"]] <- as.numeric(predict(fit_sgb, newdata = te_sub))
  times_out[["SGB"]] <- c(t_tr, as.numeric(difftime(Sys.time(), ptm2, units = "secs")))
  models_out[["SGB"]] <- fit_sgb
  
  # 7. IS-GPS-200N Klobuchar Baseline
  preds_out[["K"]] <- test_df$Klobuchar_TEC
  times_out[["K"]] <- c(NA_real_, 0.001)
  
  metrics_rows <- lapply(names(preds_out), function(m) {
    ev <- evaluate_predictions(obs = test_df$TEC, pred = preds_out[[m]])
    ev$Model      <- m
    ev$Split      <- tag_label
    ev$Training_s <- times_out[[m]][1]
    ev$Testing_s  <- times_out[[m]][2]
    ev
  })
  metrics_df <- do.call(rbind, metrics_rows) %>%
    dplyr::select(Split, Model, N, RMSE, RMSE_CI_Lo, RMSE_CI_Hi, MAE, MAE_CI_Lo, MAE_CI_Hi,
                  MBE, R2_oos, r2_Pearson, Training_s, Testing_s)
  
  list(metrics = metrics_df, preds = preds_out, models = models_out)
}

# ==============================================================================
# 9. VALIDATION REGIME A: CONTIGUOUS TEMPORAL BLOCK SPLIT (WITH 60-MIN BUFFER)
# ==============================================================================

build_contiguous_block_partition <- function(df_in, train_frac = 0.80, buffer_epochs = 12) {
  tr_list <- list(); te_list <- list()
  for (cs in unique(df_in$Case)) {
    sub <- df_in[df_in$Case == cs, ]
    n_c <- nrow(sub)
    n_tr <- floor(n_c * train_frac)
    te_start <- min(n_c, n_tr + buffer_epochs + 1)
    tr_list[[cs]] <- sub[1:n_tr, ]
    if (te_start < n_c) te_list[[cs]] <- sub[te_start:n_c, ]
  }
  list(train = do.call(rbind, tr_list), test = do.call(rbind, te_list))
}

cores <- max(1, parallel::detectCores() - 1)
cl <- makePSOCKcluster(cores)
registerDoParallel(cl)

block_part <- build_contiguous_block_partition(envi_clean, train_frac = 0.80, buffer_epochs = 12)
az_block   <- append_directional_sid_features(block_part$train, block_part$test, vlf_meta)
train_blk  <- az_block$train
test_blk   <- az_block$eval

cat(sprintf("\n--- REGIME A: CONTIGUOUS TEMPORAL BLOCK VALIDATION (Train N = %d, Buffer = 60 min/case, Test N = %d) ---\n",
            nrow(train_blk), nrow(test_blk)))

res_block <- fit_and_predict_suite(train_blk, test_blk, full_18_preds, tag_label = "Contiguous_Block")
print(res_block$metrics, digits = 4)
write.csv(res_block$metrics, file.path(out_dir, "Metrics_Contiguous_Block_2026.csv"), row.names = FALSE)

# Save held-out Case-Specific diagnostics on the Contiguous Block Test Set (strictly NO training rows!)
cat("\n--- HELD-OUT CASE-SPECIFIC DIAGNOSTICS (CONTIGUOUS BLOCK TEST SET ONLY) ---\n")
case_heldout_rows <- list()
for (cs in unique(test_blk$Case)) {
  idx_c <- which(test_blk$Case == cs)
  for (m in c("LT_Clim", "LM", "LM_Ridge", "KNN", "NN", "RF", "SGB", "K")) {
    ev_c <- evaluate_predictions(test_blk$TEC[idx_c], res_block$preds[[m]][idx_c])
    ev_c$Case  <- cs
    ev_c$Model <- m
    case_heldout_rows[[length(case_heldout_rows) + 1]] <- ev_c
  }
}
case_heldout_df <- do.call(rbind, case_heldout_rows) %>%
  dplyr::select(Case, Model, N, RMSE, MAE, MBE, R2_oos, r2_Pearson)
print(case_heldout_df, digits = 4)
write.csv(case_heldout_df, file.path(out_dir, "Metrics_HeldOut_ByCase_Block_2026.csv"), row.names = FALSE)

# Imputation Sensitivity Check (Strict Complete-Case vs. Causal LOCF on RF & LM_Ridge)
locf_part <- build_contiguous_block_partition(envi_causal_locf, train_frac = 0.80, buffer_epochs = 12)
az_locf   <- append_directional_sid_features(locf_part$train, locf_part$test, vlf_meta)
res_locf  <- fit_and_predict_suite(az_locf$train, az_locf$eval, full_18_preds, tag_label = "Causal_LOCF_Block")
write.csv(res_locf$metrics, file.path(out_dir, "Metrics_Imputation_Sensitivity_LOCF_2026.csv"), row.names = FALSE)
cat("\n--- IMPUTATION SENSITIVITY (CAUSAL LOCF MAXGAP = 6) ---\n")
print(res_locf$metrics[, c("Model", "N", "RMSE", "MAE", "R2_oos")], digits = 4)

# ==============================================================================
# 10. VALIDATION REGIME B: LEAVE-ONE-STORM-OUT (LOSO) CROSS-STORM VALIDATION
# ==============================================================================

storm_cases <- intersect(c("Case1_Jan2026", "Case2_Jul2026"), unique(envi_clean$Case))
loso_metrics_list <- list()
loso_preds_store  <- list()

if (length(storm_cases) == 2) {
  cat("\n--- REGIME B: LEAVE-ONE-STORM-OUT (LOSO) CROSS-STORM VALIDATION ---\n")
  # B1: Train on Case 1 (Jan 2026) -> Test on Case 2 (Jul 2026)
  az_1to2 <- append_directional_sid_features(
    envi_clean[envi_clean$Case == "Case1_Jan2026", ],
    envi_clean[envi_clean$Case == "Case2_Jul2026", ],
    vlf_meta
  )
  res_1to2 <- fit_and_predict_suite(az_1to2$train, az_1to2$eval, full_18_preds, tag_label = "Train_Jan_Test_Jul")
  loso_metrics_list[[1]] <- res_1to2$metrics
  loso_preds_store[["Train_Jan_Test_Jul"]] <- list(obs = az_1to2$eval$TEC, preds = res_1to2$preds)
  
  # B2: Train on Case 2 (Jul 2026) -> Test on Case 1 (Jan 2026)
  az_2to1 <- append_directional_sid_features(
    envi_clean[envi_clean$Case == "Case2_Jul2026", ],
    envi_clean[envi_clean$Case == "Case1_Jan2026", ],
    vlf_meta
  )
  res_2to1 <- fit_and_predict_suite(az_2to1$train, az_2to1$eval, full_18_preds, tag_label = "Train_Jul_Test_Jan")
  loso_metrics_list[[2]] <- res_2to1$metrics
  loso_preds_store[["Train_Jul_Test_Jan"]] <- list(obs = az_2to1$eval$TEC, preds = res_2to1$preds)
  
  loso_all_df <- do.call(rbind, loso_metrics_list)
  print(loso_all_df, digits = 4)
  write.csv(loso_all_df, file.path(out_dir, "Metrics_LOSO_CrossStorm_2026.csv"), row.names = FALSE)
}

# ==============================================================================
# 11. FEATURE-GROUP ABLATION EXPERIMENTS (INCREMENTAL CONTRIBUTION VS [8])
# ==============================================================================

cat("\n--- FEATURE-GROUP ABLATION EXPERIMENTS (CONTIGUOUS BLOCK VALIDATION) ---\n")
geom_only_cols <- intersect(c("Bx", "By", "Bz"), names(train_blk))
vlf_only_cols  <- grep("^signal_", names(train_blk), value = TRUE)
roc_cols       <- c(intersect(c("dBx", "dBy", "dBz"), names(train_blk)),
                    grep("^dSignal_", names(train_blk), value = TRUE))
az_cols        <- c("SID_Az_EW", "SID_Az_NS")
lt_cols        <- c("LT_sin", "LT_cos", "DOY_sin", "DOY_cos")

ablation_sets <- list(
  M1_Geomag_Only_Ref8   = geom_only_cols,
  M2_VLF_Only           = vlf_only_cols,
  M3_Geomag_plus_VLF    = c(geom_only_cols, vlf_only_cols),
  M4_Geomag_VLF_ROC     = c(geom_only_cols, vlf_only_cols, roc_cols),
  M5_Full_Ambient       = c(geom_only_cols, vlf_only_cols, roc_cols, az_cols),
  M6_LocalTime_Only     = lt_cols,
  M7_LocalTime_FullAmb  = c(lt_cols, geom_only_cols, vlf_only_cols, roc_cols, az_cols)
)

cv_blk <- make_contiguous_cv_folds(nrow(train_blk), k_folds = 5, buffer = 12)
ctrl_abl <- trainControl(method = "cv", index = cv_blk$index, indexOut = cv_blk$indexOut)

ablation_results <- lapply(names(ablation_sets), function(ab_name) {
  fcols <- ablation_sets[[ab_name]]
  p_ab  <- length(fcols)
  
  fit_rf_ab <- train(
    TEC ~ ., data = train_blk[, c("TEC", fcols)],
    preProcess = c("center", "scale"), method = "ranger", trControl = ctrl_abl,
    tuneGrid = expand.grid(
      mtry = unique(pmin(p_ab, pmax(1, c(2, floor(sqrt(p_ab)), floor(p_ab / 2))))),
      splitrule = c("variance", "extratrees"),
      min.node.size = c(10, 20, 35)
    ),
    num.threads = 1
  )
  pred_rf <- as.numeric(predict(fit_rf_ab, newdata = test_blk[, fcols, drop = FALSE]))
  ev_rf   <- evaluate_predictions(test_blk$TEC, pred_rf)
  ev_rf$Configuration <- ab_name
  ev_rf$n_Predictors  <- p_ab
  ev_rf$Learner       <- "RF"
  
  fit_rg_ab <- train(
    TEC ~ ., data = train_blk[, c("TEC", fcols)],
    preProcess = c("center", "scale"), method = "glmnet", trControl = ctrl_abl,
    tuneGrid = expand.grid(alpha = 0, lambda = 10^seq(-3, 2, length.out = 10))
  )
  pred_rg <- as.numeric(predict(fit_rg_ab, newdata = test_blk[, fcols, drop = FALSE]))
  ev_rg   <- evaluate_predictions(test_blk$TEC, pred_rg)
  ev_rg$Configuration <- ab_name
  ev_rg$n_Predictors  <- p_ab
  ev_rg$Learner       <- "LM_Ridge"
  
  rbind(ev_rf, ev_rg)
})

ablation_df <- do.call(rbind, ablation_results) %>%
  dplyr::select(Configuration, n_Predictors, Learner, RMSE, RMSE_CI_Lo, RMSE_CI_Hi, MAE, MBE, R2_oos, r2_Pearson)
print(ablation_df, digits = 4)
write.csv(ablation_df, file.path(out_dir, "Ablation_FeatureGroups_2026.csv"), row.names = FALSE)

# ==============================================================================
# 12. MULTI-HORIZON FORECASTING (h = 0, 5, 15, 30 MIN) + PERSISTENCE & AR/ARX
# ==============================================================================

cat("\n--- MULTI-HORIZON FORECASTING: NOWCAST (0m) VS. FORECAST (5m, 15m, 30m) ---\n")
horizons_min <- c(0, 5, 15, 30)
horizon_rows <- list()

for (h_min in horizons_min) {
  L_steps <- h_min / 5L
  dt_h <- as.data.table(copy(envi_clean))
  dt_h[, `:=`(
    TEC_target     = shift(TEC, n = L_steps, type = "lead"),
    Klob_target    = shift(Klobuchar_TEC, n = L_steps, type = "lead"),
    ts_target      = shift(datetime, n = L_steps, type = "lead"),
    TEC_lag0       = TEC,
    TEC_lag1       = shift(TEC, n = 1L, type = "lag"),
    TEC_lag2       = shift(TEC, n = 2L, type = "lag"),
    ts_lag2        = shift(datetime, n = 2L, type = "lag")
  ), by = Case]
  
  # Enforce exact temporal continuity across target lead and AR lags
  dt_h <- dt_h[
    !is.na(TEC_target) & !is.na(TEC_lag2) &
      as.numeric(difftime(ts_target, datetime, units = "mins")) == h_min &
      as.numeric(difftime(datetime, ts_lag2, units = "mins")) == 10
  ]
  df_h <- as.data.frame(dt_h)
  
  part_h <- build_contiguous_block_partition(df_h, train_frac = 0.80, buffer_epochs = max(12, L_steps + 6))
  az_h   <- append_directional_sid_features(part_h$train, part_h$test, vlf_meta)
  tr_h   <- az_h$train
  te_h   <- az_h$eval
  
  cv_h <- make_contiguous_cv_folds(nrow(tr_h), k_folds = 5, buffer = 12)
  ctrl_h <- trainControl(method = "cv", index = cv_h$index, indexOut = cv_h$indexOut)
  
  # Ambient-Only RF (no lagged TEC required at rover/monitor)
  fit_rf_amb <- train(
    TEC_target ~ ., data = tr_h[, c("TEC_target", full_18_preds)],
    preProcess = c("center", "scale"), method = "ranger", trControl = ctrl_h,
    tuneGrid = expand.grid(mtry = c(4, 9), splitrule = "extratrees", min.node.size = c(10, 20)),
    num.threads = 1
  )
  p_rf_amb <- as.numeric(predict(fit_rf_amb, newdata = te_h[, full_18_preds]))
  
  # Ambient + LocalTime RF
  amb_lt_cols <- c(lt_cols, full_18_preds)
  fit_rf_amblt <- train(
    TEC_target ~ ., data = tr_h[, c("TEC_target", amb_lt_cols)],
    preProcess = c("center", "scale"), method = "ranger", trControl = ctrl_h,
    tuneGrid = expand.grid(mtry = c(4, 10), splitrule = "extratrees", min.node.size = c(10, 20)),
    num.threads = 1
  )
  p_rf_amblt <- as.numeric(predict(fit_rf_amblt, newdata = te_h[, amb_lt_cols]))
  
  # Klobuchar at target timestamp
  ev_list <- list(
    cbind(Horizon_min = h_min, Method = "RF_Ambient_Only",    evaluate_predictions(te_h$TEC_target, p_rf_amb)),
    cbind(Horizon_min = h_min, Method = "RF_Ambient_plus_LT", evaluate_predictions(te_h$TEC_target, p_rf_amblt)),
    cbind(Horizon_min = h_min, Method = "Klobuchar_IS200N",   evaluate_predictions(te_h$TEC_target, te_h$Klob_target))
  )
  
  # For true forecasting horizons (h > 0), compare Persistence, AR(3), and ARX(3)+Ambient
  if (h_min > 0) {
    p_pers <- te_h$TEC_lag0
    fit_ar <- lm(TEC_target ~ TEC_lag0 + TEC_lag1 + TEC_lag2, data = tr_h)
    p_ar   <- as.numeric(predict(fit_ar, newdata = te_h))
    
    arx_cols <- c("TEC_lag0", "TEC_lag1", "TEC_lag2", full_18_preds)
    fit_arx <- train(
      TEC_target ~ ., data = tr_h[, c("TEC_target", arx_cols)],
      preProcess = c("center", "scale"), method = "glmnet", trControl = ctrl_h,
      tuneGrid = expand.grid(alpha = 0, lambda = 10^seq(-3, 1, length.out = 8))
    )
    p_arx <- as.numeric(predict(fit_arx, newdata = te_h[, arx_cols]))
    
    ev_list <- c(ev_list, list(
      cbind(Horizon_min = h_min, Method = "Persistence",       evaluate_predictions(te_h$TEC_target, p_pers)),
      cbind(Horizon_min = h_min, Method = "AR3_TimeSeries",    evaluate_predictions(te_h$TEC_target, p_ar)),
      cbind(Horizon_min = h_min, Method = "ARX3_plus_Ambient", evaluate_predictions(te_h$TEC_target, p_arx))
    ))
  }
  horizon_rows[[length(horizon_rows) + 1]] <- do.call(rbind, ev_list)
}

horizon_df <- do.call(rbind, horizon_rows)
print(horizon_df[, c("Horizon_min", "Method", "N", "RMSE", "MAE", "MBE", "R2_oos")], digits = 4)
write.csv(horizon_df, file.path(out_dir, "Forecasting_Horizons_2026.csv"), row.names = FALSE)

stopCluster(cl)
registerDoSEQ()

# ==============================================================================
# 13. MAGNITUDE-STRATIFIED ERRORS & EXTREME-EVENT DETECTION SKILL (>35 / >50 TECU)
# ==============================================================================

# Pool out-of-sample LOSO cross-storm predictions (every epoch in Case 1 & Case 2 tested out-of-storm)
if (length(loso_preds_store) == 2) {
  pooled_obs <- c(loso_preds_store[["Train_Jul_Test_Jan"]]$obs,
                  loso_preds_store[["Train_Jan_Test_Jul"]]$obs)
  eval_pool_source <- "LOSO_Pooled"
  get_pooled_pred <- function(m) {
    c(loso_preds_store[["Train_Jul_Test_Jan"]]$preds[[m]],
      loso_preds_store[["Train_Jan_Test_Jul"]]$preds[[m]])
  }
} else {
  pooled_obs <- test_blk$TEC
  eval_pool_source <- "Contiguous_Block_Test"
  get_pooled_pred <- function(m) res_block$preds[[m]]
}

tec_bins <- cut(pooled_obs, breaks = c(-Inf, 10, 30, 50, Inf),
                labels = c("Low_Trough (<10 TECU)", "Moderate (10-30 TECU)",
                           "Elevated (30-50 TECU)", "Extreme_SED (>50 TECU)"))

strat_rows <- list()
for (m in c("RF", "SGB", "LM_Ridge", "K")) {
  mp <- get_pooled_pred(m)
  for (b_lbl in levels(tec_bins)) {
    idx_b <- which(tec_bins == b_lbl)
    if (length(idx_b) > 0) {
      err_b <- mp[idx_b] - pooled_obs[idx_b]
      strat_rows[[length(strat_rows) + 1]] <- data.frame(
        Source = eval_pool_source,
        Model  = m,
        Regime = b_lbl,
        Count  = length(idx_b),
        RMSE   = sqrt(mean(err_b^2)),
        MAE    = mean(abs(err_b)),
        MBE    = mean(err_b),
        L1_Range_RMSE_m = sqrt(mean(err_b^2)) * 0.16237
      )
    }
  }
}
strat_df <- do.call(rbind, strat_rows)
cat("\n--- MAGNITUDE-STRATIFIED ERROR & L1 RANGE-DELAY AUDIT ---\n")
print(strat_df, digits = 4)
write.csv(strat_df, file.path(out_dir, "Magnitude_Stratified_Errors_2026.csv"), row.names = FALSE)

# Extreme-Event Binary Detection Metrics at Thresholds 35 TECU and 50 TECU
detect_rows <- list()
for (thr in c(35, 50)) {
  obs_ev <- pooled_obs >= thr
  if (sum(obs_ev) > 0) {
    for (m in c("RF", "SGB", "LM_Ridge", "K")) {
      prd_ev <- get_pooled_pred(m) >= thr
      tp <- sum(obs_ev & prd_ev)
      fp <- sum(!obs_ev & prd_ev)
      fn <- sum(obs_ev & !prd_ev)
      prec <- ifelse((tp + fp) > 0, tp / (tp + fp), 0)
      rec  <- ifelse((tp + fn) > 0, tp / (tp + fn), 0)
      f1   <- ifelse((prec + rec) > 0, 2 * prec * rec / (prec + rec), 0)
      detect_rows[[length(detect_rows) + 1]] <- data.frame(
        Threshold_TECU = thr, Model = m, Events_Obs = sum(obs_ev),
        TP = tp, FP = fp, FN = fn, Precision = prec, Recall_POD = rec, F1_Score = f1
      )
    }
  }
}
if (length(detect_rows) > 0) {
  detect_df <- do.call(rbind, detect_rows)
  cat("\n--- EXTREME-EVENT DETECTION PERFORMANCE ---\n")
  print(detect_df, digits = 4)
  write.csv(detect_df, file.path(out_dir, "Extreme_Event_Detection_2026.csv"), row.names = FALSE)
}

# ==============================================================================
# 14. PUBLICATION-QUALITY REVISED FIGURES (NO NON-PARAMETRIC AIC/BIC/adjR2)
# ==============================================================================

# Save Contiguous-Block Predictions for each model
for (m in names(res_block$preds)) {
  dir.create(file.path(out_dir, ifelse(m == "K", "Klobuchar", m)), showWarnings = FALSE)
  write.csv(
    data.frame(datetime = test_blk$datetime, Case = test_blk$Case,
               real = test_blk$TEC, pred = res_block$preds[[m]]),
    file.path(out_dir, ifelse(m == "K", "Klobuchar", m), paste0(m, "_block_predictions.csv")),
    row.names = FALSE
  )
}

# 14a. Predicted vs. Observed (P-O) Grid on Contiguous Temporal Block Test Set
plot_models_po <- c("LM_Ridge", "KNN", "NN", "RF", "SGB", "K")
pdf(width = 15, height = 9, file = file.path(out_dir, "All_Observed_Predicted_PO_2026.pdf"))
par(mfrow = c(2, 3), mar = c(5, 5.2, 4, 1.5) + 0.1)
lim_global <- max(c(test_blk$TEC, unlist(res_block$preds[plot_models_po])), na.rm = TRUE) * 1.08

for (m_abbr in plot_models_po) {
  col_pt <- ifelse(m_abbr == "K", rgb(0.65, 0.2, 0.2, 0.50), rgb(0.15, 0.35, 0.65, 0.50))
  plot(test_blk$TEC, res_block$preds[[m_abbr]],
       xlim = c(0, lim_global), ylim = c(0, lim_global),
       pch = 19, col = col_pt,
       cex.main = 1.5, cex.lab = 1.4, cex.axis = 1.25,
       main = paste0("Held-Out Block: Observed vs. ", m_abbr),
       xlab = "Observed VTEC [TECU]", ylab = paste0(m_abbr, " VTEC [TECU]"))
  abline(0, 1, col = "red", lwd = 2.2)
}
par(mfrow = c(1, 1))
dev.off()

# 14b. 4-Panel Performance Comparison Bar Chart (RMSE + 95% CI, MAE + 95% CI, R2_oos, MBE)
pdf(width = 13, height = 8.5, file = file.path(out_dir, "Model_Performance_Comparison_2026.pdf"))
par(mfrow = c(2, 2), mar = c(6, 5, 4, 1.5))
bm <- res_block$metrics

bc1 <- barplot(bm$RMSE, names.arg = bm$Model, las = 2, col = "gray82", border = "firebrick",
               ylim = c(0, max(bm$RMSE_CI_Hi, bm$RMSE, na.rm = TRUE) * 1.25),
               ylab = "RMSE [TECU]", main = "Out-of-Block RMSE [TECU] (with 95% Block-Boot CI)")
arrows(bc1, bm$RMSE_CI_Lo, bc1, bm$RMSE_CI_Hi, angle = 90, code = 3, length = 0.05, lwd = 1.5)
text(x = bc1, y = pmax(bm$RMSE_CI_Hi, bm$RMSE, na.rm = TRUE), labels = round(bm$RMSE, 2), pos = 3, cex = 0.85, font = 2)

bc2 <- barplot(bm$MAE, names.arg = bm$Model, las = 2, col = "gray82", border = "steelblue4",
               ylim = c(0, max(bm$MAE_CI_Hi, bm$MAE, na.rm = TRUE) * 1.25),
               ylab = "MAE [TECU]", main = "Out-of-Block MAE [TECU] (with 95% Block-Boot CI)")
arrows(bc2, bm$MAE_CI_Lo, bc2, bm$MAE_CI_Hi, angle = 90, code = 3, length = 0.05, lwd = 1.5)
text(x = bc2, y = pmax(bm$MAE_CI_Hi, bm$MAE, na.rm = TRUE), labels = round(bm$MAE, 2), pos = 3, cex = 0.85, font = 2)

r2_pct <- bm$R2_oos * 100
bc3 <- barplot(r2_pct, names.arg = bm$Model, las = 2, col = "gray82", border = "darkgreen",
               ylim = c(min(0, min(r2_pct, na.rm = TRUE) * 1.25), 105),
               ylab = "Out-of-Sample R2_oos [%]", main = "Out-of-Sample Determination R2_oos [%]")
abline(h = 0, lty = 2)
text(x = bc3, y = pmax(r2_pct, 0), labels = round(r2_pct, 1), pos = 3, cex = 0.85, font = 2)

bc4 <- barplot(bm$MBE, names.arg = bm$Model, las = 2, col = "gray82", border = "purple4",
               ylim = c(min(-2, min(bm$MBE) * 1.35), max(2, max(bm$MBE) * 1.35)),
               ylab = "Mean Bias Error [TECU]", main = "Out-of-Block Mean Bias Error (Pred - Obs) [TECU]")
abline(h = 0, lty = 2)
text(x = bc4, y = ifelse(bm$MBE >= 0, bm$MBE, 0), labels = round(bm$MBE, 2), pos = 3, cex = 0.85, font = 2)
par(mfrow = c(1, 1))
dev.off()

# 14c. Leak-Free Block-Validated Predictor Importance Plot
imp_models <- c("LM_Ridge", "NN", "RF", "SGB")
imp_list <- lapply(imp_models, function(m) {
  tryCatch({
    vi <- varImp(res_block$models[[m]], scale = TRUE)$importance
    data.frame(Predictor = rownames(vi), Importance = vi[, 1], Model = m)
  }, error = function(e) NULL)
})
imp_df <- do.call(rbind, Filter(Negate(is.null), imp_list))
if (!is.null(imp_df) && nrow(imp_df) > 0) {
  write.csv(imp_df, file.path(out_dir, "Predictor_Importance_LeakFree_2026.csv"), row.names = FALSE)
  p_imp <- ggplot(imp_df, aes(x = reorder(Predictor, Importance), y = Importance, fill = Model)) +
    geom_col(position = "dodge") +
    coord_flip() +
    facet_wrap(~ Model, nrow = 1) +
    theme_bw(base_size = 11) +
    theme(legend.position = "none") +
    labs(
      title = "Contiguous-Block Validated Predictor Importance (Normalised 0-100%)",
      x = "Ambient-Awareness Predictor", y = "Relative Importance [%]"
    )
  ggsave(file.path(out_dir, "Predictor_Importance_Plot_2026.pdf"), p_imp, width = 14, height = 6)
}

cat("\nRevised leak-free pipeline completed successfully. Outputs saved in:", out_dir, "\n")
sink()
options(warn = oldw)