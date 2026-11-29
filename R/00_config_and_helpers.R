# ==============================================================================
# R/00_config_and_helpers.R
# Global Configuration, Relative Paths, Palettes, and Reusable Helpers
# Project : Short-Term Association Between Daily Ambient Temperature and
#           Cardiovascular Disease Mortality in DKI Jakarta (2014-2025)
# Author  : Dhaifullah Abyan Fadhil Ar Rasyid (FKM UI)
# ==============================================================================

suppressPackageStartupMessages({
  library(here)
  library(tidyverse)
  library(lubridate)
  library(zoo)
  library(qmap)
  library(nortest)
  library(dlnm)
  library(splines)
  library(MASS)
  library(readxl)
  library(openxlsx)
  library(janitor)
  library(patchwork)
  library(cowplot)
  library(scales)
  library(viridis)
})

# Prevent namespace masking from MASS
select <- dplyr::select
filter <- dplyr::filter

# ------------------------------------------------------------------------------
# 1. RELATIVE DIRECTORY STRUCTURE (NO HARDCODED DRIVE PATHS)
# ------------------------------------------------------------------------------
DIR_DATA     <- here::here("data")
DIR_RAW      <- here::here("data", "raw")
DIR_PROC     <- here::here("data", "processed")
DIR_OUT      <- here::here("output")
DIR_OUT_MET  <- here::here("output", "01_meteo_hybrid")
DIR_OUT_DLNM <- here::here("output", "02_dlnm_main")
DIR_OUT_SENS <- here::here("output", "03_sensitivity_covid_acf")
DIR_OUT_DEMO <- here::here("output", "00_demo_synthetic")

for (d in c(DIR_RAW, DIR_PROC, DIR_OUT, DIR_OUT_MET, DIR_OUT_DLNM, DIR_OUT_SENS, DIR_OUT_DEMO)) {
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
}

# ------------------------------------------------------------------------------
# 2. STUDY PARAMETERS (A PRIORI SPECIFICATION)
# ------------------------------------------------------------------------------
TGL_AWAL           <- as.Date("2014-01-01")
TGL_AKHIR          <- as.Date("2025-12-31")
N_HARI_TOTAL       <- 4383L

WILAYAH_DKI        <- c("JAKARTA PUSAT", "JAKARTA UTARA", "JAKARTA BARAT",
                        "JAKARTA SELATAN", "JAKARTA TIMUR")
STATIONS_STD       <- c("Kemayoran", "Tj. Priok", "Soetta", "Pondok Betung", "Halim")
VARS_METEO         <- c("TAVE", "TMAX", "TMIN", "RH", "WSMEAN", "RRR")

# Tiered gap-filling constants
MAX_INTERP_GAP     <- 3L
SYSTEMIC_THRESHOLD <- 30L

# Primary DLNM specification
LAG_MAX            <- 21L
KNOT_LAG           <- 3L                     # 3 internal knots via logknots() -> 5 df incl. intercept
KNOT_PROB_SUHU     <- c(0.10, 0.75, 0.90)    # 3 internal knots (P10, P75, P90) -> 4 df
DF_CONFOUNDER      <- 3L
DF_MUSIMAN_UTAMA   <- 8L                     # 8 df/year natural cubic spline of time
POL_UTAMA_DEFAULT  <- "NO2_dki"              # Selected via lowest QAIC (Delta QAIC = -19.2)

# Attributable burden settings (Gasparrini & Leone, 2014)
AF_PERSPEKTIF_UTAMA <- "back"
AF_PROB_EKSTREM     <- c(0.05, 0.95)
AF_NSIM             <- 5000L
AF_SEED             <- 2026L

# Uniform publication palette
WARNA_P5           <- "#2166AC"
WARNA_P95          <- "#B2182B"
WARNA_MMT          <- "#145A32"
WARNA_NETRAL       <- "#1B2631"

# ------------------------------------------------------------------------------
# 3. GENERAL HELPER FUNCTIONS
# ------------------------------------------------------------------------------
fmt_id <- function(x, d = 1) {
  format(round(x, d), nsmall = d, decimal.mark = ",", trim = TRUE)
}

fmt_n <- function(v) {
  format(as.integer(round(v)), big.mark = ".", decimal.mark = ",", trim = TRUE)
}

fmt_p <- function(v) {
  format(round(v, 2), nsmall = 2, decimal.mark = ",", trim = TRUE)
}

rx_or <- function(...) paste(c(...), collapse = "|")

map_station <- function(x) {
  xl <- tolower(trimws(as.character(x)))
  dplyr::case_when(
    stringr::str_detect(xl, "provinsi|dki")                     ~ "Provinsi_DKI_Jakarta",
    stringr::str_detect(xl, "pondok|pd\\.?\\s?betung|banten")   ~ "Pondok Betung",
    stringr::str_detect(xl, "priok")                            ~ "Tj. Priok",
    stringr::str_detect(xl, "kemayoran|kmy")                    ~ "Kemayoran",
    stringr::str_detect(xl, "halim|perdanakusuma")              ~ "Halim",
    stringr::str_detect(xl, "soekarno|soetta|hatta|cengkareng") ~ "Soetta",
    TRUE                                                        ~ as.character(x)
  )
}

peta_stasiun_wilayah <- c(
  "Kemayoran"     = "JAKARTA PUSAT",
  "Tj. Priok"     = "JAKARTA UTARA",
  "Soetta"        = "JAKARTA BARAT",
  "Pondok Betung" = "JAKARTA SELATAN",
  "Halim"         = "JAKARTA TIMUR"
)

# Error metrics (convention: pred - obs for MBE/Bias)
metrik_eval <- function(obs, pred) {
  ok <- is.finite(obs) & is.finite(pred)
  if (sum(ok) < 10) return(c(RMSE = NA_real_, MAE = NA_real_, Bias = NA_real_))
  o <- obs[ok]; p <- pred[ok]
  c(
    RMSE = sqrt(mean((p - o)^2)),
    MAE  = mean(abs(p - o)),
    Bias = mean(p - o)
  )
}

# Quasi-AIC for quasi-Poisson GLM
qaic_quasipoisson <- function(model, phi_global = NULL) {
  phi_self <- summary(model)$dispersion
  phi <- if (is.null(phi_global)) phi_self else phi_global
  if (length(phi) == 0 || !is.finite(phi)) return(NA_real_)
  ll <- sum(dpois(model$y, lambda = model$fitted.values, log = TRUE))
  -2 * ll / phi + 2 * model$rank
}

# Tiered gap-filling engine (clean, unified, rainfall-safe)
gap_fill_tiered_clean <- function(obs, donor, is_rrr = FALSE,
                                  max_gap = MAX_INTERP_GAP,
                                  systemic_th = SYSTEMIC_THRESHOLD) {
  n      <- length(obs)
  filled <- as.numeric(obs)
  flag   <- ifelse(is.finite(obs), "OBS_BMKG", "PENDING")
  is_na  <- !is.finite(obs)
  if (!any(is_na)) return(list(value = filled, flag = flag))

  r      <- rle(is_na)
  ends   <- cumsum(r$lengths)
  starts <- c(1L, head(ends, -1L) + 1L)

  for (i in seq_along(r$lengths)) {
    if (!r$values[i]) next
    s <- starts[i]; e <- ends[i]; glen <- e - s + 1L
    idx <- s:e
    donor_ok <- is.finite(donor[idx])

    if (is_rrr) {
      # Rainfall: never linearly interpolated to avoid artificial drizzle days
      if (glen <= max_gap) {
        filled[idx][donor_ok] <- donor[idx][donor_ok]
        flag[idx][donor_ok]   <- "ERA5_QM_SHORT"
      } else if (glen <= systemic_th) {
        filled[idx][donor_ok] <- donor[idx][donor_ok]
        flag[idx][donor_ok]   <- "ERA5_QM"
      } else {
        filled[idx][donor_ok] <- donor[idx][donor_ok]
        flag[idx][donor_ok]   <- "ERA5_QM_SYSTEMIC"
      }
    } else {
      has_left  <- any(!is_na & seq_len(n) < s)
      has_right <- any(!is_na & seq_len(n) > e)
      if (glen <= max_gap && has_left && has_right) {
        il <- max(which(!is_na & seq_len(n) < s))
        ir <- min(which(!is_na & seq_len(n) > e))
        w  <- seq_along(idx) / (ir - il)
        filled[idx] <- obs[il] + (obs[ir] - obs[il]) * w
        flag[idx]   <- "INTERP_LINEAR"
      } else if (glen <= max_gap) {
        filled[idx][donor_ok] <- donor[idx][donor_ok]
        flag[idx][donor_ok]   <- "ERA5_COR_EDGE"
      } else if (glen <= systemic_th) {
        filled[idx][donor_ok] <- donor[idx][donor_ok]
        flag[idx][donor_ok]   <- "ERA5_QM"
      } else {
        filled[idx][donor_ok] <- donor[idx][donor_ok]
        flag[idx][donor_ok]   <- "ERA5_QM_SYSTEMIC"
      }
    }
  }

  still_na <- !is.finite(filled)
  if (any(still_na)) {
    if (is_rrr) {
      filled[still_na] <- 0
      flag[still_na]   <- "FALLBACK_ZERO"
    } else {
      filled <- zoo::na.approx(filled, na.rm = FALSE, rule = 2)
      filled <- zoo::na.locf(filled, na.rm = FALSE)
      filled <- zoo::na.locf(filled, fromLast = TRUE, na.rm = FALSE)
      flag[still_na & is.finite(filled)]  <- "FALLBACK"
      flag[still_na & !is.finite(filled)] <- "MISSING_UNFILLABLE"
    }
  }
  if (is_rrr) filled <- pmax(filled, 0)
  list(value = filled, flag = flag)
}

# Worst-case flag aggregator for provincial daily summary
worst_flag_fixed <- function(flags) {
  flags <- flags[!is.na(flags) & flags != ""]
  if (length(flags) == 0)                 return("OBS_BMKG")
  if (any(flags == "MISSING_UNFILLABLE")) return("MISSING_UNFILLABLE")
  if (any(flags == "FALLBACK"))           return("FALLBACK")
  if (any(flags == "FALLBACK_ZERO"))      return("FALLBACK_ZERO")
  if (any(flags == "ERA5_QM_SYSTEMIC"))   return("ERA5_QM_SYSTEMIC")
  if (any(flags == "ERA5_COR_EDGE"))      return("ERA5_COR_EDGE")
  if (any(flags == "ERA5_QM"))            return("ERA5_QM")
  if (any(flags == "ERA5_QM_SHORT"))      return("ERA5_QM_SHORT")
  if (any(flags == "INTERP_LINEAR"))      return("INTERP_LINEAR")
  if (any(flags == "OBS_METEOSTAT"))      return("OBS_METEOSTAT")
  "OBS_BMKG"
}

# Safe loader for Gasparrini & Leone (2014) attrdl.R
load_attrdl <- function() {
  path_attrdl <- here::here("R", "attrdl.R")
  if (!requireNamespace("tsModel", quietly = TRUE)) {
    stop("Package 'tsModel' is required by attrdl.R. Run install.packages('tsModel').")
  }
  if (!file.exists(path_attrdl)) {
    stop(paste0(
      "R/attrdl.R not found.\n",
      "Please download attrdl.R from Gasparrini & Leone (2014):\n",
      "https://github.com/gasparrini/2014_gasparrini_BMCmrm_Rcodedata/blob/master/attrdl.R\n",
      "and place it at: ", path_attrdl
    ))
  }
  source(path_attrdl, local = .GlobalEnv)
  invisible(TRUE)
}
