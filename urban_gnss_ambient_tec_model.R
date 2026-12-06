# ==============================================================================
# File: urban_gnss_ambient_tec_model.R
# Title: A TEC Prediction Model Based on Extended Ambient Awareness for Urban
#        GNSS Applications (MDPI Urban Science)
# Authors: Renato Filjar, Lucija Žužić, Teodor B. Iliev, Haris Haralambous
# ==============================================================================

rm(list = ls())

# Stop any active sinks or parallel connections
while (sink.number() > 0) sink()
closeAllConnections()

# Declaration of the R libraries utilised
library(data.table)
library(tidyverse)
library(lubridate)
library(doParallel)
library(DataExplorer)
library(fitdistrplus)
library(caret)
library(glmnet)
library(relaimpo)
library(ranger)
library(gbm)
library(nnet)
library(gridExtra)
library(sf)
library(ggspatial)
library(prettymapr)

oldw <- getOption("warn")
options(warn = -1)

# Helper function to locate current script directory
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

out_dir <- "UrbanSci_Results_2026"
dir.create(out_dir, showWarnings = FALSE)
dir.create(file.path(out_dir, "Klobuchar"), showWarnings = FALSE)

model_abbreviations <- c("LM", "KNN", "NN", "RF", "SGB")
model_names         <- c("lm", "knn", "nnet", "ranger", "gbm")

for (m in model_abbreviations) {
  dir.create(file.path(out_dir, m), showWarnings = FALSE)
}

sink(file.path(out_dir, "analysis_output_2026.txt"), split = TRUE)
cat("====================================================================\n")
cat(" URBAN GNSS AMBIENT-AWARENESS TEC MODELLING PIPELINE (2026 CAMPAIGN)\n")
cat("====================================================================\n\n")

# ==============================================================================
# 1. STATION AND VLF TRANSMITTER METADATA + OBSERVING NETWORK MAP
# ==============================================================================

stations_local <- data.frame(
  place = c("IGS Nanoose Bay (NANO)", "INTERMAGNET Victoria (VIC) / SID JPO"),
  lon   = c(-124.086, -124.681), # Note: VIC observatory is ~ -123.42, JPO/metadata at -124.681
  lat   = c(49.295, 49.937),
  nudge_x = c(0.25, -0.25),
  nudge_y = c(-0.08, 0.08)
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
      fontface = "bold", color = "black", size = 3.5
    ) +
    coord_sf(xlim = c(-126.0, -122.5), ylim = c(48.3, 50.6), crs = 4326, datum = 4326) +
    theme_minimal() +
    labs(
      title = "GNSS, Geomagnetic, and SID Observing Network (BC, Canada) | © OpenStreetMap",
      x = "Longitude [°E]", y = "Latitude [°N]"
    )
  ggsave(
    filename = file.path(out_dir, "Observing_stations_map_BC.pdf"),
    plot = map_plot, width = 8, height = 6, units = "in", dpi = 600
  )
}, error = function(e) {
  cat("Note: Map tile download skipped (offline mode); continuing analysis.\n")
})

# ==============================================================================
# 2. READ RINEX NAVIGATION FILES (.26n) FOR KLOBUCHAR ALPHA AND BETA COEFFICIENTS
# ==============================================================================

parse_rinex_nav_26n <- function(doys = c(19, 20, 21, 184, 185, 186)) {
  res_list <- lapply(doys, function(doy) {
    fname <- sprintf("brdc%03d0.26n", doy)
    if (!file.exists(fname)) return(NULL)
    lines <- readLines(fname, n = 40, warn = FALSE)
    a_line <- grep("ION ALPHA", lines, value = TRUE)
    b_line <- grep("ION BETA",  lines, value = TRUE)
    
    # Fallback to fixed lines 4 and 5 if RINEX labels vary
    if (length(a_line) == 0) a_line <- lines[4]
    if (length(b_line) == 0) b_line <- lines[5]
    
    clean_nums <- function(s) {
      s <- sub("ION ALPHA.*$", "", s)
      s <- sub("ION BETA.*$",  "", s)
      s <- gsub("D", "E", s)
      # Insert space before +/- signs in packed scientific notation if needed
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

klobuchar_coeff <- parse_rinex_nav_26n()
cat("\n--- Extracted Klobuchar Coefficients (RINEX .26n) ---\n")
print(klobuchar_coeff)

# Function to compute Klobuchar VTEC at Nanoose Bay (lat = 49.295, lon = -124.086)
compute_klobuchar_vtec <- function(df_epochs, klob_df, lat_deg = 49.295, lon_deg = -124.086) {
  c_light <- 2.99792458E+08
  RE      <- 6.378E+06
  h       <- 350E+03
  fip     <- 78.3 * pi / 180
  lop     <- 291.0 * pi / 180
  E       <- 90.0 * pi / 180 # Zenith angle = 0 for vertical TEC (VTEC)
  A       <- 0.0 * pi / 180
  fiu     <- lat_deg * pi / 180
  lou     <- lon_deg * pi / 180
  
  fi  <- pi / 2 - E - asin(RE * cos(E) / (RE + h))
  fiI <- asin(sin(fiu) * cos(fi) + cos(fiu) * sin(fi) * cos(A))
  loI <- lou + (fi * sin(A) / cos(fiI))
  fim <- asin(sin(fiI) * sin(fip) + cos(fiI) * cos(fip) * cos(loI - lop))
  
  df_merged <- df_epochs %>%
    left_join(klob_df, by = "DOY")
  
  ut_sec <- hour(df_merged$datetime) * 3600 + minute(df_merged$datetime) * 60 + second(df_merged$datetime)
  
  AI <- df_merged$A1 + df_merged$A2 * (fim / pi) + df_merged$A3 * ((fim / pi)^2) + df_merged$A4 * ((fim / pi)^3)
  AI <- ifelse(AI < 0, 0, AI)
  
  PI <- df_merged$B1 + df_merged$B2 * (fim / pi) + df_merged$B3 * ((fim / pi)^2) + df_merged$B4 * ((fim / pi)^3)
  PI <- ifelse(PI < 72000, 72000, PI)
  
  t_local <- (43200 * loI / pi + ut_sec) %% 86400
  XI      <- 2 * pi * (t_local - 50400) / PI
  I1      <- 5E-09 + ifelse(abs(XI) < (pi / 2), AI * cos(XI), 0)
  
  ktec <- c_light * I1 * (1575.42E+06)^2 / (40.3E+16)
  return(ktec)
}

# ==============================================================================
# 3. PARSE TARGET DATA: GPS VTEC FROM GOPI SEEMALA .Cmn FILES (EVERY 30s -> 5m)
# ==============================================================================

parse_cmn_files <- function() {
  cmn_files <- sort(list.files(pattern = "^nano.*\\.Cmn$", full.names = TRUE))
  if (length(cmn_files) == 0) stop("No nano*.Cmn files found in working directory!")
  
  all_cmn <- lapply(cmn_files, function(f) {
    lines <- readLines(f, warn = FALSE)
    # Locate header line containing JDate / Time / Vtec or skip metadata lines
    hdr_idx <- grep("Vtec", lines, ignore.case = TRUE)
    if (length(hdr_idx) > 0) {
      skip_n <- hdr_idx[length(hdr_idx)]
      hdr_tokens <- unlist(strsplit(trimws(lines[skip_n]), "\\s+"))
      dt <- fread(f, skip = skip_n, header = FALSE, fill = TRUE)
      if (ncol(dt) == length(hdr_tokens)) {
        setnames(dt, hdr_tokens)
      }
    } else {
      dt <- fread(f, skip = 5, header = FALSE, fill = TRUE)
    }
    
    # Extract date from filename: nano019-2026-01-19.Cmn
    date_str <- regmatches(basename(f), regexpr("[0-9]{4}-[0-9]{2}-[0-9]{2}", basename(f)))
    base_date <- as.POSIXct(paste0(date_str, " 00:00:00"), tz = "UTC")
    
    # Identify Time (UT hours) and Vtec columns robustly
    col_names_low <- tolower(names(dt))
    time_col <- which(col_names_low %in% c("time", "ut", "v2"))[1]
    if (is.na(time_col)) time_col <- 2
    vtec_col <- which(col_names_low %in% c("vtec", "tec", "v8", "v9", "v10"))[1]
    if (is.na(vtec_col)) vtec_col <- ncol(dt) - 1
    elev_col <- which(col_names_low %in% c("ele", "elev", "el", "v5"))[1]
    
    ut_val <- as.numeric(dt[[time_col]])
    vtec_val <- as.numeric(dt[[vtec_col]])
    
    # Filter low-elevation multipath if elevation column exists (Ele >= 20 deg)
    if (!is.na(elev_col)) {
      elev_val <- as.numeric(dt[[elev_col]])
      keep <- !is.na(ut_val) & !is.na(vtec_val) & !is.na(elev_val) & elev_val >= 20 & vtec_val > 0 & vtec_val < 200
    } else {
      keep <- !is.na(ut_val) & !is.na(vtec_val) & vtec_val > 0 & vtec_val < 200
    }
    
    if (!any(keep)) return(NULL)
    ut_kept <- ut_val[keep]
    
    # Handle UT in fractional hours [0, 24] or seconds [0, 86400]
    ut_sec <- if (max(ut_kept, na.rm = TRUE) <= 24.5) {
      round(ut_kept * 3600)
    } else {
      round(ut_kept)
    }
    
    data.table(
      datetime_30s = base_date + ut_sec,
      Vtec = vtec_val[keep]
    )
    
    data.table(
      datetime_30s = base_date + ut_sec,
      Vtec = vtec_val[keep]
    )
  })
  
  dt_raw <- rbindlist(all_cmn)
  # Aggregate across visible PRNs to 5-minute intervals
  dt_5m <- dt_raw[, .(datetime = floor_date(datetime_30s, "5 minutes"), Vtec = Vtec)][
    , .(TEC = median(Vtec, na.rm = TRUE)), by = datetime
  ][order(datetime)]
  
  # Compute Case ID and Rate of Change (ROC = delta_Vtec) within each storm case
  dt_5m[, DOY := yday(datetime)]
  dt_5m[, Case := ifelse(DOY %in% c(19, 20, 21), "Case1_Jan2026", "Case2_Jul2026")]
  dt_5m[, dTEC := TEC - shift(TEC, n = 1, type = "lag"), by = Case]
  
  return(as.data.frame(dt_5m))
}

tec_5m <- parse_cmn_files()
cat("\n--- Parsed 5-min Target GPS VTEC Summary (Nanoose Bay) ---\n")
print(summary(tec_5m))

# ==============================================================================
# 4. PARSE GEOMAGNETIC FIELD OBSERVATIONS (INTERMAGNET VICTORIA: vic*.txt)
# ==============================================================================

parse_vic_geomag <- function() {
  vic_files <- sort(list.files(pattern = "^vic.*\\.txt$", full.names = TRUE))
  if (length(vic_files) == 0) stop("No vic*.txt geomagnetic files found!")
  
  geom_list <- lapply(vic_files, function(f) {
    lines <- readLines(f, warn = FALSE)
    # IAGA-2002 format starts data after a line beginning with 'DATE'
    hdr_idx <- grep("^\\s*DATE\\s+TIME", lines, ignore.case = TRUE)
    if (length(hdr_idx) > 0) {
      dt <- fread(f, skip = hdr_idx[1], header = FALSE, fill = TRUE)
      # Standard IAGA-2002 columns: DATE, TIME, DOY, X, Y, Z, F
      dt_clean <- data.table(
        datetime_1m = ymd_hms(paste(dt[[1]], substr(dt[[2]], 1, 8)), tz = "UTC"),
        Bx = as.numeric(dt[[4]]),
        By = as.numeric(dt[[5]]),
        Bz = as.numeric(dt[[6]])
      )
    } else {
      # Generic whitespace/CSV table fallback
      non_comment <- grep("^[^#|%]", lines)
      dt <- fread(text = lines[non_comment], fill = TRUE)
      # Detect date + time vs combined timestamp
      if (is.character(dt[[1]]) && is.character(dt[[2]]) && grepl(":", dt[[2]][1])) {
        ts <- parse_date_time(paste(dt[[1]], dt[[2]]), orders = c("Ymd HMS", "dmY HMS", "Y-m-d H:M:S"), tz = "UTC")
        bx_idx <- ifelse(ncol(dt) >= 6, 4, 3)
      } else {
        ts <- parse_date_time(dt[[1]], orders = c("Ymd HMS", "Y-m-d H:M:S"), tz = "UTC")
        bx_idx <- 2
      }
      dt_clean <- data.table(
        datetime_1m = ts,
        Bx = as.numeric(dt[[bx_idx]]),
        By = as.numeric(dt[[bx_idx + 1]]),
        Bz = as.numeric(dt[[bx_idx + 2]])
      )
    }
    # Filter INTERMAGNET missing-value flags (88888 / 99999)
    dt_clean[abs(Bx) >= 88888 | abs(By) >= 88888 | abs(Bz) >= 88888, c("Bx", "By", "Bz") := NA]
    na.omit(dt_clean)
  })
  
  dt_all <- rbindlist(geom_list)[order(datetime_1m)]
  dt_5m <- dt_all[, .(datetime = floor_date(datetime_1m, "5 minutes"), Bx, By, Bz)][
    , .(Bx = mean(Bx, na.rm = TRUE),
        By = mean(By, na.rm = TRUE),
        Bz = mean(Bz, na.rm = TRUE)),
    by = datetime
  ][order(datetime)]
  
  dt_5m[, DOY := yday(datetime)]
  dt_5m[, Case := ifelse(DOY < 100, "Case1_Jan2026", "Case2_Jul2026")]
  dt_5m[, `:=`(
    dBx = Bx - shift(Bx, 1, type = "lag"),
    dBy = By - shift(By, 1, type = "lag"),
    dBz = Bz - shift(Bz, 1, type = "lag")
  ), by = Case]
  
  return(as.data.frame(dt_5m))
}

geom_5m <- parse_vic_geomag()
cat("\n--- Parsed 5-min Geomagnetic Components Summary (Victoria, BC) ---\n")
print(summary(geom_5m))

# ==============================================================================
# 5. PARSE SUDDEN IONOSPHERIC DISTURBANCE (SID) VLF OBSERVATIONS (JPO_0306_*)
# ==============================================================================

parse_sid_jpo <- function(vlf_meta_df) {
  sid_files <- sort(list.files(pattern = "^JPO_0306_.*\\.txt$", full.names = TRUE))
  if (length(sid_files) == 0) stop("No JPO_0306_*.txt SID files found!")
  
  sid_list <- lapply(sid_files, function(f) {
    bname <- basename(f)
    # Extract station callsign (NAA, NLK, NML, NPM, NWC)
    callsign <- sub("^JPO_0306_([A-Z0-9]+)_.*$", "\\1", bname)
    file_date <- regmatches(bname, regexpr("[0-9]{4}-[0-9]{2}-[0-9]{2}", bname))
    
    lines <- readLines(f, warn = FALSE)
    data_lines <- lines[!grepl("^\\s*[#%]", lines) & nzchar(trimws(lines))]
    if (length(data_lines) == 0) return(NULL)
    
    # SuperSID / JPO format can be comma-separated or whitespace-separated:
    # Either (UTC_DateTime, Signal) or (Date, Time, Azimuth, Signal)
    sep_char <- ifelse(grepl(",", data_lines[1]), ",", " ")
    dt <- fread(text = data_lines, header = FALSE, fill = TRUE)
    
    # Drop optional text header row if first row has letters in signal column
    if (any(grepl("[A-Za-z]", as.character(dt[1, ncol(dt), with = FALSE])))) {
      dt <- dt[-1]
    }
    
    if (ncol(dt) == 2) {
      ts <- ymd_hms(dt[[1]], tz = "UTC", quiet = TRUE)
      if (all(is.na(ts))) {
        # Seconds or HH:MM:SS relative to file_date
        ts <- ymd_hms(paste(file_date, dt[[1]]), tz = "UTC", quiet = TRUE)
      }
      sig <- as.numeric(dt[[2]])
    } else if (ncol(dt) >= 3) {
      # Try combining col 1 and col 2 as date + time, signal in last column
      ts <- ymd_hms(paste(dt[[1]], dt[[2]]), tz = "UTC", quiet = TRUE)
      if (all(is.na(ts))) {
        ts <- ymd_hms(dt[[1]], tz = "UTC", quiet = TRUE)
      }
      sig <- as.numeric(dt[[ncol(dt)]])
    } else {
      return(NULL)
    }
    
    az_val <- vlf_meta_df$azimuth_deg[vlf_meta_df$callsign == callsign]
    if (length(az_val) == 0) az_val <- NA_real_
    
    data.table(
      datetime_raw = ts,
      station      = callsign,
      azimuth      = az_val,
      signal       = sig
    )[!is.na(datetime_raw) & !is.na(signal)]
  })
  
  dt_sid <- rbindlist(sid_list)
  # Resample/aggregate every 5 minutes per VLF station
  dt_5m <- dt_sid[, .(datetime = floor_date(datetime_raw, "5 minutes"), station, azimuth, signal)][
    , .(signal = mean(signal, na.rm = TRUE), azimuth = first(azimuth)),
    by = .(station, datetime)
  ][order(station, datetime)]
  
  dt_5m[, DOY := yday(datetime)]
  dt_5m[, Case := ifelse(DOY < 100, "Case1_Jan2026", "Case2_Jul2026")]
  dt_5m[, dSignal := signal - shift(signal, 1, type = "lag"), by = .(station, Case)]
  
  # Pivot wider so each VLF link provides Signal, ROC (delta), and Azimuth-weighted directional projections
  dt_wide <- dcast(dt_5m, datetime + Case ~ station, value.var = c("signal", "dSignal"))
  
  # Add directional ambient-awareness composite features using known VLF azimuths to JPO:
  # Azimuthal East-West (sin(Az)) and North-South (cos(Az)) VLF perturbation vectors
  az_map <- setNames(vlf_meta_df$azimuth_deg * pi / 180, vlf_meta_df$callsign)
  sig_cols  <- intersect(paste0("signal_", vlf_meta_df$callsign), names(dt_wide))
  dsig_cols <- intersect(paste0("dSignal_", vlf_meta_df$callsign), names(dt_wide))
  
  # Standardise station signals for directional azimuth vector synthesis
  ew_num <- 0; ns_num <- 0
  for (st in vlf_meta_df$callsign) {
    sc <- paste0("dSignal_", st)
    if (sc %in% names(dt_wide)) {
      s_scaled <- as.numeric(scale(dt_wide[[sc]]))
      s_scaled[is.na(s_scaled)] <- 0
      ew_num <- ew_num + s_scaled * sin(az_map[[st]])
      ns_num <- ns_num + s_scaled * cos(az_map[[st]])
    }
  }
  dt_wide[, SID_Az_EW := ew_num / length(dsig_cols)]
  dt_wide[, SID_Az_NS := ns_num / length(dsig_cols)]
  
  return(as.data.frame(dt_wide))
}

sid_5m <- parse_sid_jpo(vlf_meta)
cat("\n--- Parsed 5-min SID VLF Observations Summary (JPO Station) ---\n")
print(summary(sid_5m))

# ==============================================================================
# 6. MERGE MULTI-SENSOR AMBIENT DATASET AT 5-MINUTE RESOLUTION + KLOBUCHAR
# ==============================================================================

# Merge TEC, Geomagnetic, and SID datasets on 5-minute UTC grid
envi_full <- tec_5m %>%
  left_join(geom_5m %>% dplyr::select(-DOY, -Case), by = "datetime") %>%
  left_join(sid_5m  %>% dplyr::select(-Case),       by = "datetime") %>%
  arrange(datetime)

# If vic*.txt or SID covers a subset of days in a 3-day storm window, carry/interpolate short gaps
# only within the same Case, then drop incomplete boundary epochs
envi_full <- envi_full %>%
  group_by(Case) %>%
  mutate(across(where(is.numeric), ~ zoo::na.approx(.x, maxgap = 12, na.rm = FALSE))) %>%
  ungroup()

# Compute Klobuchar VTEC for all synchronised epochs
envi_full$Klobuchar_TEC <- compute_klobuchar_vtec(envi_full, klobuchar_coeff)

# Retain complete synchronised 5-minute observations
predictor_candidates <- c(
  "Bx", "By", "Bz", "dBx", "dBy", "dBz",
  grep("^signal_",  names(envi_full), value = TRUE),
  grep("^dSignal_", names(envi_full), value = TRUE),
  "SID_Az_EW", "SID_Az_NS"
)
# Keep columns with < 30% missing data across merged window, then omit remaining NAs
valid_preds <- predictor_candidates[colMeans(is.na(envi_full[, predictor_candidates, drop = FALSE])) < 0.30]

analysis_cols <- c("datetime", "DOY", "Case", "TEC", "Klobuchar_TEC", valid_preds)
envi_clean <- na.omit(envi_full[, analysis_cols])

cat(sprintf("\nSynchronised 5-minute multi-sensor dataset size: N = %d epochs\n", nrow(envi_clean)))
cat("Unique TEC values =", length(unique(envi_clean$TEC)), "\n")
cat("SD =", sd(envi_clean$TEC), "\n")
cat("Included Predictors:\n")
print(valid_preds)
print(summary(envi_clean))

write.csv(envi_clean, file.path(out_dir, "Synchronised_5min_Dataset_2026.csv"), row.names = FALSE)

# ==============================================================================
# 7. EXPLORATORY STATISTICAL ANALYSIS, CORRELATION HEATMAP AND KS NORMALITY TESTS
# ==============================================================================

df_model <- envi_clean[, c("TEC", valid_preds)]

cat("\n--- PEARSON CORRELATION MATRIX ---\n")
cor_mat <- cor(df_model)
print(round(cor_mat, 3))

pdf(file = file.path(out_dir, "Correlation_Heatmap_Ambient_Predictors.pdf"), width = 11, height = 9)
plot_correlation(df_model, type = "continuous", title = "Correlation Matrix: TEC, Geomagnetic Field, SID, and ROCs")
dev.off()

cat("\n--- KOLMOGOROV-SMIRNOV NORMALITY TESTS ---\n")
for (v in names(df_model)) {
  ks_res <- ks.test(df_model[[v]], "pnorm", mean(df_model[[v]]), sd(df_model[[v]]))
  cat(sprintf("Variable %-14s: D = %.4f, p-value = %.4e\n", v, ks_res$statistic, ks_res$p.value))
}

# Cullen-Frey Skewness-Kurtosis Plot for Observed TEC and Klobuchar TEC
pdf(file = file.path(out_dir, "Cullen_Frey_Observed_TEC.pdf"), width = 7, height = 6)
descdist(envi_clean$TEC, boot = 1000)
mtext("Observed GPS TEC [TECU] - Nanoose Bay, BC", side = 3, line = 0)
dev.off()

# Time-series comparison plot per Storm Case (Case 1: Jan 2026, Case 2: Jul 2026)
p_ts <- ggplot(envi_clean, aes(x = datetime)) +
  geom_line(aes(y = TEC, color = "Observed GPS TEC"), linewidth = 0.7) +
  geom_line(aes(y = Klobuchar_TEC, color = "Klobuchar Model TEC"), linewidth = 0.7, linetype = "dashed") +
  facet_wrap(~ Case, scales = "free_x", ncol = 1) +
  scale_color_manual(values = c("Observed GPS TEC" = "firebrick", "Klobuchar Model TEC" = "steelblue")) +
  theme_bw(base_size = 12) +
  labs(
    title = "Observed GPS VTEC vs. Standard Klobuchar Model Reconstruction (5-min Epochs)",
    x = "Time [UTC]", y = "Vertical TEC [TECU]", color = "Series"
  )
ggsave(file.path(out_dir, "TEC_Klobuchar_TimeSeries_Cases.pdf"), p_ts, width = 10, height = 6)

# ==============================================================================
# 8. STATISTICAL / MACHINE LEARNING MODEL DEVELOPMENT AND AIC/BIC/IMPORTANCE
# ==============================================================================

# Helper function to compute Gaussian Log-Likelihood AIC and BIC for any regression model
# (parametric or non-parametric ML, using effective parameters k = p + 1)
compute_aic_bic <- function(obs, pred, n_params) {
  n   <- length(obs)
  rss <- sum((obs - pred)^2)
  sigma2 <- rss / n
  loglik <- -0.5 * n * (log(2 * pi) + log(sigma2) + 1)
  aic <- -2 * loglik + 2 * (n_params + 1)
  bic <- -2 * loglik + log(n) * (n_params + 1)
  return(c(AIC = aic, BIC = bic))
}

set.seed(13)
trainIndex <- createDataPartition(df_model$TEC, p = 0.80, list = FALSE)
dataTrain  <- df_model[trainIndex, ]
dataTest   <- df_model[-trainIndex, ]
klobTest   <- envi_clean$Klobuchar_TEC[-trainIndex]

trainControl_cv <- trainControl(method = "repeatedcv", number = 10, repeats = 5)

cores <- max(1, parallel::detectCores() - 1)
cl <- makePSOCKcluster(cores)
registerDoParallel(cl)

all_models_metrics <- list()
importance_list    <- list()
trained_models     <- list()

p_features <- ncol(dataTrain) - 1

for (i in seq_along(model_abbreviations)) {
  m_abbr <- model_abbreviations[i]
  m_name <- model_names[i]
  cat(sprintf("\n--- Training Model: %s (%s) ---\n", m_abbr, m_name))
  
  ptm <- Sys.time()
  if (m_name == "lm") {
    fit_mod <- train(
      TEC ~ ., data = dataTrain,
      preProcess = c("center", "scale"),
      method = "lm",
      trControl = trainControl_cv
    )
  } else if (m_name == "knn") {
    fit_mod <- train(
      TEC ~ ., data = dataTrain,
      preProcess = c("center", "scale"),
      method = "knn",
      trControl = trainControl_cv,
      tuneGrid = expand.grid(k = c(3, 5, 7, 9))
    )
  } else if (m_name == "nnet") {
    fit_mod <- train(
      TEC ~ ., data = dataTrain,
      preProcess = c("center", "scale"),
      method = "nnet",
      trControl = trainControl_cv,
      tuneGrid = expand.grid(size = c(5, 8), decay = c(0.01, 0.1)),
      linout = TRUE, maxit = 500, trace = FALSE
    )
  } else if (m_name == "ranger") {
    fit_mod <- train(
      TEC ~ ., data = dataTrain,
      preProcess = c("center", "scale"),
      method = "ranger",
      trControl = trainControl_cv,
      importance = "permutation",
      tuneGrid = expand.grid(
        mtry = unique(pmax(1, c(floor(sqrt(p_features)), floor(p_features / 2)))),
        splitrule = c("variance", "extratrees"),
        min.node.size = c(3, 5)
      ),
      num.threads = 1
    )
  } else if (m_name == "gbm") {
    fit_mod <- train(
      TEC ~ ., data = dataTrain,
      preProcess = c("center", "scale"),
      method = "gbm",
      trControl = trainControl_cv,
      verbose = FALSE
    )
  }
  train_time <- as.numeric(difftime(Sys.time(), ptm, units = "secs"))
  trained_models[[m_abbr]] <- fit_mod
  
  # Testing and Evaluation
  ptm_test <- Sys.time()
  preds <- as.numeric(predict(fit_mod, newdata = dataTest))
  test_time <- as.numeric(difftime(Sys.time(), ptm_test, units = "secs"))
  
  pr <- postResample(pred = preds, obs = dataTest$TEC)
  n_test <- nrow(dataTest)
  adj_r2 <- 1 - (((1 - pr[["Rsquared"]]) * (n_test - 1)) / (n_test - p_features - 1))
  ic_vals <- compute_aic_bic(obs = dataTest$TEC, pred = preds, n_params = p_features)
  
  # For OLS Linear Model, also print exact parametric train AIC/BIC
  if (m_name == "lm") {
    cat(sprintf("Parametric LM Train AIC = %.2f | BIC = %.2f\n",
                AIC(fit_mod$finalModel), BIC(fit_mod$finalModel)))
  }
  
  # Extract Predictor Importance (0-100 normalised scale)
  vi <- tryCatch({
    imp_obj <- varImp(fit_mod, scale = TRUE)$importance
    data.frame(Predictor = rownames(imp_obj), Importance = imp_obj[, 1], Model = m_abbr)
  }, error = function(e) NULL)
  if (!is.null(vi)) importance_list[[m_abbr]] <- vi
  
  # Save Predictions vs Observations CSV
  po_df <- data.frame(pred = preds, real = dataTest$TEC)
  write.csv(po_df, file.path(out_dir, m_abbr, paste0(m_abbr, "_predictions.csv")), row.names = FALSE)
  
  # Individual P-O Plot
  pdf(file = file.path(out_dir, m_abbr, paste0(m_abbr, "_PO_plot.pdf")), width = 6, height = 6)
  lim_max <- max(c(dataTest$TEC, preds), na.rm = TRUE) * 1.05
  plot(dataTest$TEC, preds,
       xlim = c(0, lim_max), ylim = c(0, lim_max),
       pch = 19, col = rgb(0.1, 0.3, 0.6, 0.5),
       main = paste0("Observed vs. ", m_abbr, "-Predicted TEC [TECU]"),
       xlab = "Observed TEC [TECU]", ylab = paste0(m_abbr, " Predicted TEC [TECU]"))
  abline(0, 1, col = "red", lwd = 2)
  dev.off()
  
  all_models_metrics[[i]] <- data.frame(
    name        = m_abbr,
    RMSE        = pr[["RMSE"]],
    Rsquared    = pr[["Rsquared"]],
    adjRsquared = adj_r2,
    MAE         = pr[["MAE"]],
    AIC         = ic_vals[["AIC"]],
    BIC         = ic_vals[["BIC"]],
    training_s  = train_time,
    testing_s   = test_time
  )
}

stopCluster(cl)
registerDoSEQ()

# ==============================================================================
# 9. EVALUATE KLOBUCHAR BASELINE ON IDENTICAL TEST SET AND FULL DATASET
# ==============================================================================

ptm_k <- Sys.time()
klob_all_verify <- compute_klobuchar_vtec(envi_clean[-trainIndex, ], klobuchar_coeff)
klob_time <- as.numeric(difftime(Sys.time(), ptm_k, units = "secs"))

kl_pr <- postResample(pred = klobTest, obs = dataTest$TEC)
n_test <- nrow(dataTest)
kl_adj_r2 <- 1 - (((1 - kl_pr[["Rsquared"]]) * (n_test - 1)) / (n_test - 8 - 1)) # 8 broadcast coeffs
kl_ic <- compute_aic_bic(obs = dataTest$TEC, pred = klobTest, n_params = 8)

write.csv(data.frame(pred = klobTest, real = dataTest$TEC),
          file.path(out_dir, "Klobuchar", "Klobuchar_predictions.csv"), row.names = FALSE)

all_models_metrics[[length(model_abbreviations) + 1]] <- data.frame(
  name        = "K",
  RMSE        = kl_pr[["RMSE"]],
  Rsquared    = kl_pr[["Rsquared"]],
  adjRsquared = kl_adj_r2,
  MAE         = kl_pr[["MAE"]],
  AIC         = kl_ic[["AIC"]],
  BIC         = kl_ic[["BIC"]],
  training_s  = NA_real_,
  testing_s   = klob_time
)

final_metrics_df <- do.call(rbind, all_models_metrics)
write.csv(final_metrics_df, file.path(out_dir, "All_Models_Metrics_2026.csv"), row.names = FALSE)

cat("\n====================================================================\n")
cat(" MASTER PERFORMANCE METRICS TABLE (TEST PARTITION + KLOBUCHAR)\n")
cat("====================================================================\n")
print(final_metrics_df, digits = 4)

# Case-specific evaluation (Case 1: Severe Jan Storm vs Case 2: Moderate Jul Storm)
best_mod_name <- final_metrics_df$name[which.min(final_metrics_df$RMSE[final_metrics_df$name != "K"])]
best_fit      <- trained_models[[best_mod_name]]
envi_clean$Best_ML_Pred <- as.numeric(predict(best_fit, newdata = df_model))

cat(sprintf("\n--- Case-Specific Stratification (Best Model: %s vs. Klobuchar) ---\n", best_mod_name))
for (cs in unique(envi_clean$Case)) {
  sub_df <- envi_clean[envi_clean$Case == cs, ]
  pr_ml  <- postResample(sub_df$Best_ML_Pred, sub_df$TEC)
  pr_kl  <- postResample(sub_df$Klobuchar_TEC, sub_df$TEC)
  cat(sprintf("%s (N=%d) | %s: RMSE=%.3f TECU, R2=%.4f | Klobuchar: RMSE=%.3f TECU, R2=%.4f\n",
              cs, nrow(sub_df), best_mod_name, pr_ml[["RMSE"]], pr_ml[["Rsquared"]],
              pr_kl[["RMSE"]], pr_kl[["Rsquared"]]))
}

# ==============================================================================
# 10. PUBLICATION-QUALITY COMPOSITE PLOTS (P-O GRID, METRICS, IMPORTANCE)
# ==============================================================================

# 10a. 6-Panel Predicted vs. Observed (P-O) Diagram
pdf(width = 15, height = 9, file = file.path(out_dir, "All_Observed_Predicted_PO_2026.pdf"))
par(mfrow = c(2, 3), mar = c(5, 5.2, 4, 1.5) + 0.1)
lim_global <- max(c(dataTest$TEC, klobTest), na.rm = TRUE) * 1.1

for (m_abbr in model_abbreviations) {
  m_df <- read.csv(file.path(out_dir, m_abbr, paste0(m_abbr, "_predictions.csv")))
  plot(m_df$real, m_df$pred,
       xlim = c(0, lim_global), ylim = c(0, lim_global),
       pch = 19, col = rgb(0.15, 0.35, 0.65, 0.45),
       cex.main = 1.6, cex.lab = 1.5, cex.axis = 1.3,
       main = paste0("Observed vs. ", m_abbr, " TEC"),
       xlab = "Observed TEC [TECU]", ylab = paste0(m_abbr, " TEC [TECU]"))
  abline(0, 1, col = "red", lwd = 2.2)
}

plot(dataTest$TEC, klobTest,
     xlim = c(0, lim_global), ylim = c(0, lim_global),
     pch = 19, col = rgb(0.65, 0.2, 0.2, 0.45),
     cex.main = 1.6, cex.lab = 1.5, cex.axis = 1.3,
     main = "Observed vs. Klobuchar TEC",
     xlab = "Observed TEC [TECU]", ylab = "Klobuchar TEC [TECU]")
abline(0, 1, col = "red", lwd = 2.2)
par(mfrow = c(1, 1))
dev.off()

# 10b. 6-Panel Performance Comparison Bar Chart (RMSE, MAE, adjR2, AIC, BIC, Time)
pdf(width = 14, height = 9, file = file.path(out_dir, "Model_Performance_Comparison_2026.pdf"))
par(mfrow = c(2, 3), mar = c(5, 5, 4, 1.5))

plot_metric_bar <- function(vals, names_vec, ylab_str, title_str) {
  vals_clean <- ifelse(is.na(vals), 0, vals)
  ymax <- max(vals_clean, na.rm = TRUE) * 1.35
  ymin <- min(0, min(vals_clean, na.rm = TRUE) * 1.2)
  bc <- barplot(vals_clean, names.arg = names_vec, las = 2, col = "gray80", border = "firebrick",
                ylim = c(ymin, ymax), ylab = ylab_str, main = title_str, cex.names = 1.1)
  text(x = bc, y = pmax(vals_clean, 0), labels = round(vals_clean, 2),
       pos = 3, cex = 0.95, col = "black", font = 2)
}

plot_metric_bar(final_metrics_df$RMSE, final_metrics_df$name, "RMSE [TECU]", "RMSE [TECU]")
plot_metric_bar(final_metrics_df$MAE, final_metrics_df$name, "MAE [TECU]", "MAE [TECU]")
plot_metric_bar(final_metrics_df$adjRsquared * 100, final_metrics_df$name, "Adjusted R² [%]", "Adjusted R² [%]")
plot_metric_bar(final_metrics_df$AIC, final_metrics_df$name, "AIC", "Akaike Info Criterion (AIC)")
plot_metric_bar(final_metrics_df$BIC, final_metrics_df$name, "BIC", "Bayesian Info Criterion (BIC)")
plot_metric_bar(final_metrics_df$training_s, final_metrics_df$name, "Time [s]", "Training Time [s]")
par(mfrow = c(1, 1))
dev.off()

# 10c. Statistical Importance of Predictors Plot
if (length(importance_list) > 0) {
  imp_df <- do.call(rbind, importance_list)
  write.csv(imp_df, file.path(out_dir, "Predictor_Importance_2026.csv"), row.names = FALSE)
  
  p_imp <- ggplot(imp_df, aes(x = reorder(Predictor, Importance), y = Importance, fill = Model)) +
    geom_col(position = "dodge") +
    coord_flip() +
    facet_wrap(~ Model, nrow = 1) +
    theme_bw(base_size = 11) +
    theme(legend.position = "none") +
    labs(
      title = "Statistical and Machine Learning Predictor Importance (Normalised 0-100%)",
      x = "Ambient-Awareness Predictor", y = "Relative Importance [%]"
    )
  ggsave(file.path(out_dir, "Predictor_Importance_Plot_2026.pdf"), p_imp, width = 14, height = 6)
}

cat("\nPipeline completed successfully. All figures and CSV tables saved in:", out_dir, "\n")
sink()
options(warn = oldw)