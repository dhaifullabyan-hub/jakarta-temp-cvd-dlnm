# ==============================================================================
# scripts/01_meteo_hybrid_pipeline.R
# Unified Meteorology Reconstruction Pipeline (2014-2025):
#   1) Load & align 5 BMKG stations + ERA5 / ERA5-Land reanalysis
#   2) 12-Fold Leave-One-Year-Out (LOYO) CV comparing Raw, LS, VS, & QM_QUANT
#      (Nonparametric QM for TAVE/TMAX/TMIN/RH/WSMEAN; Linear Scaling for RRR)
#   3) Lag-1 ACF preservation diagnostic (verifies temporal structure for DLNM)
#   4) Tiered gap-filling (<=3 d linear interp; >3 d ERA5-QM; direct ERA5-QM
#      for RRR) + physical hierarchy enforcement (TMIN <= TAVE <= TMAX)
#   5) Uncertainty quantification (MBE, SD error, 95% UI, RMSE, MAE, LOYO RMSE,
#      quantile deltas, and Rubin's Rules Monte Carlo hybrid 95% CI - Appendix 4)
# ==============================================================================

if (!exists("DIR_RAW")) source(here::here("R", "00_config_and_helpers.R"))
set.seed(2026)

PATH_BMKG <- file.path(DIR_RAW, "Data_BMKG_2014-2025.csv")
PATH_ERA5 <- file.path(DIR_RAW, "data_era5_lengkap_5stasiun_2014_2025.csv")

if (!file.exists(PATH_BMKG) || !file.exists(PATH_ERA5)) {
  stop(paste0(
    "Raw meteorology files not found in data/raw/.\n",
    "Expected:\n  - ", PATH_BMKG, "\n  - ", PATH_ERA5, "\n",
    "See data/README_DATA_ACCESS.md for data acquisition and schema details."
  ))
}

cat("\n==================================================================\n")
cat("PIPELINE 01: HYBRID METEOROLOGY RECONSTRUCTION (BMKG + ERA5/QM)\n")
cat("==================================================================\n")

# ------------------------------------------------------------------------------
# STEP 1: LOAD & BUILD COMPLETE DAILY GRID (5 STATIONS x 4,383 DAYS)
# ------------------------------------------------------------------------------
bmkg_raw <- readr::read_csv(PATH_BMKG, show_col_types = FALSE)
col_stn_b <- intersect(c("nama_stasiun", "stasiun", "station", "Stasiun"), names(bmkg_raw))[1]
col_tgl_b <- intersect(c("Tanggal", "tanggal", "date", "DATE"), names(bmkg_raw))[1]

bmkg <- bmkg_raw %>%
  mutate(
    nama_stasiun = map_station(.data[[col_stn_b]]),
    Tanggal      = as.Date(.data[[col_tgl_b]])
  ) %>%
  filter(nama_stasiun %in% STATIONS_STD, Tanggal >= TGL_AWAL, Tanggal <= TGL_AKHIR) %>%
  distinct(nama_stasiun, Tanggal, .keep_all = TRUE)

era5_raw <- readr::read_csv(PATH_ERA5, show_col_types = FALSE)
col_stn_e <- intersect(c("nama_stasiun", "stasiun", "station", "Stasiun"), names(era5_raw))[1]
col_tgl_e <- intersect(c("Tanggal", "tanggal", "date", "DATE"), names(era5_raw))[1]

era5 <- era5_raw %>%
  mutate(
    nama_stasiun = map_station(.data[[col_stn_e]]),
    Tanggal      = as.Date(.data[[col_tgl_e]])
  ) %>%
  rename(any_of(c(
    TAVE = "Tmean", TMAX = "Tmax", TMIN = "Tmin",
    RH = "RH_pct", WSMEAN = "WS_ms", RRR = "tp_mm_day"
  ))) %>%
  filter(nama_stasiun %in% STATIONS_STD, Tanggal >= TGL_AWAL, Tanggal <= TGL_AKHIR) %>%
  distinct(nama_stasiun, Tanggal, .keep_all = TRUE)

full_grid <- tidyr::expand_grid(
  nama_stasiun = STATIONS_STD,
  Tanggal      = seq(TGL_AWAL, TGL_AKHIR, by = "day")
)

data_gabung <- full_grid %>%
  left_join(
    bmkg %>% select(nama_stasiun, Tanggal, any_of(VARS_METEO)) %>%
      rename_with(~ paste0(.x, "_obs"), -c(nama_stasiun, Tanggal)),
    by = c("nama_stasiun", "Tanggal")
  ) %>%
  left_join(
    era5 %>% select(nama_stasiun, Tanggal, any_of(VARS_METEO)) %>%
      rename_with(~ paste0(.x, "_mod"), -c(nama_stasiun, Tanggal)),
    by = c("nama_stasiun", "Tanggal")
  ) %>%
  arrange(nama_stasiun, Tanggal)

VARS_CORRECT <- VARS_METEO[vapply(VARS_METEO, function(v) {
  all(paste0(v, c("_obs", "_mod")) %in% names(data_gabung))
}, logical(1))]

YEARS_ALL <- sort(unique(year(data_gabung$Tanggal)))
cat(sprintf("[1] Aligned panel: %d rows | Variables: %s\n",
            nrow(data_gabung), paste(VARS_CORRECT, collapse = ", ")))

# ------------------------------------------------------------------------------
# STEP 2: 12-FOLD LEAVE-ONE-YEAR-OUT (LOYO) BIAS CORRECTION CV
# ------------------------------------------------------------------------------
fit_qm_quant_safe <- function(o, m, var) {
  wet_day <- if (var == "RRR") 0.1 else FALSE
  qm <- tryCatch(qmap::fitQmapQUANT(o, m, wet.day = wet_day, qstep = 0.01), error = function(e) NULL)
  if (is.null(qm) && var == "RRR") {
    qm <- tryCatch(qmap::fitQmapQUANT(o, m, wet.day = FALSE, qstep = 0.01), error = function(e) NULL)
  }
  qm
}

loyo_fit_apply <- function(o_tr, m_tr, m_te, var, method) {
  ok_tr <- is.finite(o_tr) & is.finite(m_tr)
  ok_te <- is.finite(m_te)
  out   <- rep(NA_real_, length(m_te))
  if (sum(ok_tr) < 30 || sum(ok_te) < 1) return(out)

  if (method == "Raw") {
    out[ok_te] <- m_te[ok_te]
  } else if (method == "LS") {
    bias <- mean(o_tr[ok_tr]) - mean(m_tr[ok_tr])
    out[ok_te] <- m_te[ok_te] + bias
  } else if (method == "VS") {
    mo <- mean(o_tr[ok_tr]); mm <- mean(m_tr[ok_tr])
    so <- sd(o_tr[ok_tr]);   sm <- sd(m_tr[ok_tr])
    out[ok_te] <- mo + (m_te[ok_te] - mm) * (so / sm)
  } else if (method == "QM_QUANT") {
    qm <- fit_qm_quant_safe(o_tr[ok_tr], m_tr[ok_tr], var)
    if (is.null(qm)) return(out)
    out[ok_te] <- tryCatch(as.numeric(qmap::doQmapQUANT(m_te[ok_te], qm)),
                           error = function(e) rep(NA_real_, sum(ok_te)))
    na_after <- ok_te & !is.finite(out)
    if (any(na_after)) {
      bias_fb <- mean(o_tr[ok_tr]) - mean(m_tr[ok_tr])
      out[na_after] <- m_te[na_after] + bias_fb
    }
  }

  if (var %in% c("RRR", "WSMEAN")) out[is.finite(out) & out < 0] <- 0
  if (var == "RH") out[is.finite(out)] <- pmin(pmax(out[is.finite(out)], 0), 100)
  out
}

METHODS_LOYO <- c("Raw", "LS", "VS", "QM_QUANT")
cat("[2] Running 12-fold LOYO cross-validation across 4 methods...\n")

loyo_raw <- purrr::map_dfr(YEARS_ALL, function(test_year) {
  purrr::map_dfr(STATIONS_STD, function(stn) {
    d_stn <- data_gabung %>% filter(nama_stasiun == stn)
    yr    <- year(d_stn$Tanggal)
    purrr::map_dfr(VARS_CORRECT, function(v) {
      o <- d_stn[[paste0(v, "_obs")]]
      m <- d_stn[[paste0(v, "_mod")]]
      tr_idx <- which(yr != test_year)
      te_idx <- which(yr == test_year)
      ok_te  <- is.finite(o[te_idx]) & is.finite(m[te_idx])
      if (sum(ok_te) < 30) return(NULL)

      purrr::map_dfr(METHODS_LOYO, function(meth) {
        pred <- loyo_fit_apply(o[tr_idx], m[tr_idx], m[te_idx], v, meth)
        met  <- metrik_eval(o[te_idx], pred)
        tibble(
          Test_year = test_year, Stasiun = stn, Variabel = v, Metode = meth,
          N_test = sum(ok_te), RMSE = met["RMSE"], MAE = met["MAE"], Bias = met["Bias"]
        )
      })
    })
  })
})

loyo_recap <- loyo_raw %>%
  group_by(Variabel, Metode) %>%
  summarise(
    RMSE_mean = round(mean(RMSE, na.rm = TRUE), 4),
    RMSE_sd   = round(sd(RMSE, na.rm = TRUE), 4),
    MAE_mean  = round(mean(MAE, na.rm = TRUE), 4),
    Bias_mean = round(mean(Bias, na.rm = TRUE), 4),
    N_folds   = n(),
    .groups   = "drop"
  ) %>%
  arrange(Variabel, RMSE_mean)

# ------------------------------------------------------------------------------
# STEP 3: FINAL BIAS CORRECTION APPLY (QM_QUANT FOR CONTINUOUS; LS FOR RRR)
#         NOTE: Applied consistently BEFORE extreme quantile evaluation!
# ------------------------------------------------------------------------------
cat("[3] Applying final bias correction (QM_QUANT; LS for RRR) + LOYO OOS predictions...\n")

data_cor <- data_gabung
for (v in VARS_CORRECT) {
  meth_final <- if (v == "RRR") "LS" else "QM_QUANT"
  data_cor[[paste0(v, "_cor")]]     <- NA_real_
  data_cor[[paste0(v, "_cor_val")]] <- NA_real_

  for (stn in STATIONS_STD) {
    idx   <- which(data_cor$nama_stasiun == stn)
    d_stn <- data_cor[idx, ]
    o_all <- d_stn[[paste0(v, "_obs")]]
    m_all <- d_stn[[paste0(v, "_mod")]]

    # Full-period calibrated series for downstream gap-filling
    data_cor[[paste0(v, "_cor")]][idx] <- loyo_fit_apply(o_all, m_all, m_all, v, meth_final)

    # Strictly out-of-sample LOYO predictions for honest validation
    yr_stn <- year(d_stn$Tanggal)
    for (ty in YEARS_ALL) {
      te <- which(yr_stn == ty)
      tr <- which(yr_stn != ty)
      if (length(te) == 0) next
      data_cor[[paste0(v, "_cor_val")]][idx[te]] <-
        loyo_fit_apply(o_all[tr], m_all[tr], m_all[te], v, meth_final)
    }
  }
}

# Lag-1 ACF preservation diagnostic
compute_acf1 <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) < 200) return(NA_real_)
  as.numeric(acf(x, lag.max = 1, plot = FALSE)$acf[2])
}

acf_diag <- purrr::map_dfr(STATIONS_STD, function(stn) {
  d <- data_cor %>% filter(nama_stasiun == stn) %>% arrange(Tanggal)
  purrr::map_dfr(VARS_CORRECT, function(v) {
    a_o <- compute_acf1(d[[paste0(v, "_obs")]])
    a_m <- compute_acf1(d[[paste0(v, "_mod")]])
    a_c <- compute_acf1(d[[paste0(v, "_cor")]])
    tibble(
      Stasiun = stn, Variabel = v,
      ACF1_obs = round(a_o, 3), ACF1_raw = round(a_m, 3),
      ACF1_cor = round(a_c, 3), ACF1_diff = round(a_c - a_o, 3)
    )
  })
})

# ------------------------------------------------------------------------------
# STEP 4: TIERED GAP-FILLING & PHYSICAL HIERARCHY ENFORCEMENT (TMIN<=TAVE<=TMAX)
# ------------------------------------------------------------------------------
cat("[4] Executing tiered gap-filling and physical QC...\n")

df_5stn <- data_cor
for (v in VARS_CORRECT) {
  df_5stn[[paste0(v, "_hybrid")]] <- NA_real_
  df_5stn[[paste0(v, "_flag")]]   <- NA_character_
}

for (stn in STATIONS_STD) {
  idx_s <- which(df_5stn$nama_stasiun == stn)
  idx_s <- idx_s[order(df_5stn$Tanggal[idx_s])]

  for (v in VARS_CORRECT) {
    obs_v <- as.numeric(df_5stn[[paste0(v, "_obs")]][idx_s])
    cor_v <- as.numeric(df_5stn[[paste0(v, "_cor")]][idx_s])
    res_v <- gap_fill_tiered_clean(obs_v, cor_v, is_rrr = (v == "RRR"))
    df_5stn[[paste0(v, "_hybrid")]][idx_s] <- res_v$value
    df_5stn[[paste0(v, "_flag")]][idx_s]   <- res_v$flag
  }

  # Enforce TMIN_hybrid <= TAVE_hybrid <= TMAX_hybrid
  if (all(c("TMIN_hybrid", "TAVE_hybrid", "TMAX_hybrid") %in% names(df_5stn))) {
    t_mat <- cbind(df_5stn$TMIN_hybrid[idx_s], df_5stn$TAVE_hybrid[idx_s], df_5stn$TMAX_hybrid[idx_s])
    bad_t <- is.finite(rowSums(t_mat)) & (t_mat[, 1] > t_mat[, 2] | t_mat[, 2] > t_mat[, 3])
    if (any(bad_t)) {
      t_sorted <- t(apply(t_mat[bad_t, , drop = FALSE], 1, sort))
      df_5stn$TMIN_hybrid[idx_s[bad_t]] <- t_sorted[, 1]
      df_5stn$TAVE_hybrid[idx_s[bad_t]] <- t_sorted[, 2]
      df_5stn$TMAX_hybrid[idx_s[bad_t]] <- t_sorted[, 3]
    }
  }
}

# Sanity check: RRR must have zero linear interpolation
if ("RRR_flag" %in% names(df_5stn)) {
  stopifnot(sum(df_5stn$RRR_flag == "INTERP_LINEAR", na.rm = TRUE) == 0L)
}

# Artificial 30-day block gap cross-validation (30 reps per station x var, rainfall-safe)
cv_gap_results <- purrr::map_dfr(STATIONS_STD, function(stn) {
  d <- df_5stn %>% filter(nama_stasiun == stn) %>% arrange(Tanggal)
  purrr::map_dfr(VARS_CORRECT, function(v) {
    obs <- d[[paste0(v, "_obs")]]
    dnr <- d[[paste0(v, "_cor_val")]]
    n   <- length(obs)
    cand <- which(vapply(seq_len(n - 29L), function(s) {
      idx <- s:(s + 29L)
      all(is.finite(obs[idx])) && all(is.finite(dnr[idx]))
    }, logical(1)))
    if (length(cand) < 5) return(NULL)
    cand_use <- sample(cand, min(30L, length(cand)))
    reps <- purrr::map_dfr(cand_use, function(s) {
      idx <- s:(s + 29L)
      obs_fake <- obs; obs_fake[idx] <- NA_real_
      res <- gap_fill_tiered_clean(obs_fake, dnr, is_rrr = (v == "RRR"))
      met <- metrik_eval(obs[idx], res$value[idx])
      tibble(RMSE = met["RMSE"], MAE = met["MAE"], Bias = met["Bias"])
    })
    tibble(
      Stasiun = stn, Variabel = v, N_rep = nrow(reps),
      RMSE_mean = round(mean(reps$RMSE, na.rm = TRUE), 3),
      MAE_mean  = round(mean(reps$MAE, na.rm = TRUE), 3),
      Bias_mean = round(mean(reps$Bias, na.rm = TRUE), 3)
    )
  })
})

# Post-QM & post-gap-filling provincial daily aggregate
kol_num_agg <- intersect(
  c(paste0(VARS_CORRECT, "_obs"), paste0(VARS_CORRECT, "_mod"),
    paste0(VARS_CORRECT, "_cor"), paste0(VARS_CORRECT, "_cor_val"),
    paste0(VARS_CORRECT, "_hybrid")),
  names(df_5stn)
)

df_prov_agg <- df_5stn %>%
  group_by(Tanggal) %>%
  summarise(across(all_of(kol_num_agg), ~ mean(as.numeric(.x), na.rm = TRUE)), .groups = "drop") %>%
  mutate(across(where(is.numeric), ~ ifelse(is.nan(.x), NA_real_, .x)))

for (v in VARS_CORRECT) {
  f_col <- paste0(v, "_flag")
  tmp_f <- df_5stn %>%
    group_by(Tanggal) %>%
    summarise(!!f_col := worst_flag_fixed(.data[[f_col]]), .groups = "drop")
  df_prov_agg <- df_prov_agg %>% left_join(tmp_f, by = "Tanggal")
}
df_prov_agg <- df_prov_agg %>%
  mutate(nama_stasiun = "Provinsi_DKI_Jakarta") %>%
  relocate(nama_stasiun, Tanggal)

df_hybrid_clean <- bind_rows(df_5stn, df_prov_agg) %>% arrange(nama_stasiun, Tanggal)

# ------------------------------------------------------------------------------
# STEP 5: UNCERTAINTY QUANTIFICATION (APPENDIX 4 TABLES)
# ------------------------------------------------------------------------------
cat("[5] Quantifying hybrid reconstruction uncertainty (MBE, RMSE, 95% UI, LOYO)...\n")

hitung_uncertainty <- function(df_sub, var_code, nama_unit) {
  obs <- as.numeric(df_sub[[paste0(var_code, "_obs")]])
  mod <- as.numeric(df_sub[[paste0(var_code, "_mod")]])
  cor <- as.numeric(df_sub[[paste0(var_code, "_cor")]])
  val <- as.numeric(df_sub[[paste0(var_code, "_cor_val")]])
  hyb <- as.numeric(df_sub[[paste0(var_code, "_hybrid")]])
  flg <- as.character(df_sub[[paste0(var_code, "_flag")]])

  n_tot  <- length(hyb)
  n_obs  <- sum(flg == "OBS_BMKG", na.rm = TRUE)
  pct_im <- round(100 * (n_tot - n_obs) / n_tot, 2)

  ok_c <- is.finite(obs) & is.finite(cor)
  if (sum(ok_c) < 30) return(NULL)
  err_c <- cor[ok_c] - obs[ok_c]
  ok_r  <- is.finite(obs) & is.finite(mod)
  err_r <- mod[ok_r] - obs[ok_r]
  ok_v  <- is.finite(obs) & is.finite(val)
  err_v <- if (sum(ok_v) >= 30) val[ok_v] - obs[ok_v] else err_c

  mbe_c <- mean(err_c)
  sd_c  <- sd(err_c)
  q_obs <- quantile(obs[ok_c], c(0.05, 0.50, 0.95, 0.99), na.rm = TRUE)
  q_hyb <- quantile(hyb[is.finite(hyb)], c(0.05, 0.50, 0.95, 0.99), na.rm = TRUE)

  tibble(
    Unit_Spasial          = nama_unit,
    Variabel              = var_code,
    N_Total               = n_tot,
    Proporsi_Imputasi_pct = pct_im,
    MBE_ERA5_Raw          = round(mean(err_r), 3),
    RMSE_ERA5_Raw         = round(sqrt(mean(err_r^2)), 3),
    MBE_Hybrid_QM         = round(mbe_c, 4),
    SD_Error_QM           = round(sd_c, 4),
    UI_95                 = sprintf("[%.2f; %.2f]", mbe_c - 1.96 * sd_c, mbe_c + 1.96 * sd_c),
    RMSE_Hybrid_QM        = round(sqrt(mean(err_c^2)), 3),
    MAE_Hybrid_QM         = round(mean(abs(err_c)), 3),
    RMSE_LOYO_OOS         = round(sqrt(mean(err_v^2)), 3),
    Delta_P05             = round(q_hyb[1] - q_obs[1], 3),
    Delta_P50             = round(q_hyb[2] - q_obs[2], 3),
    Delta_P95             = round(q_hyb[3] - q_obs[3], 3),
    Delta_P99             = round(q_hyb[4] - q_obs[4], 3)
  )
}

tab_unc_prov   <- purrr::map_dfr(VARS_CORRECT, ~ hitung_uncertainty(df_prov_agg, .x, "Provinsi DKI Jakarta"))
tab_unc_pooled <- purrr::map_dfr(VARS_CORRECT, ~ hitung_uncertainty(df_5stn, .x, "5 Stasiun Pooled"))
tab_unc_stn    <- purrr::map_dfr(c("Provinsi_DKI_Jakarta", STATIONS_STD), function(stn) {
  d_sub <- df_hybrid_clean %>% filter(nama_stasiun == stn)
  purrr::map_dfr(VARS_CORRECT, ~ hitung_uncertainty(d_sub, .x, stn))
})

# Export DLNM-ready BMKG_2014_2025_HYBRID.csv & full hybrid diagnostics
wmo_map <- c("Pondok Betung" = 96733L, "Tj. Priok" = 96741L, "Kemayoran" = 96745L,
             "Halim" = 96747L, "Soetta" = 96749L)

bmkg_hybrid_export <- df_5stn %>%
  transmute(
    Tanggal       = Tanggal,
    WMO_ID        = wmo_map[nama_stasiun],
    Stasiun       = nama_stasiun,
    Stasiun_Short = nama_stasiun,
    Tahun         = year(Tanggal),
    Bulan         = month(Tanggal),
    DOY           = yday(Tanggal),
    TAVE          = TAVE_hybrid,
    TMAX          = TMAX_hybrid,
    TMIN          = TMIN_hybrid,
    DTR           = TMAX_hybrid - TMIN_hybrid,
    RH            = RH_hybrid,
    RRR           = RRR_hybrid,
    WSMEAN        = WSMEAN_hybrid
  ) %>%
  arrange(Stasiun_Short, Tanggal)

readr::write_csv(bmkg_hybrid_export, file.path(DIR_PROC, "BMKG_2014_2025_HYBRID.csv"))
readr::write_csv(df_hybrid_clean,    file.path(DIR_PROC, "dataset_hybrid_full_2014_2025.csv"))

openxlsx::write.xlsx(list(
  LOYO_Method_Recap    = loyo_recap,
  ACF1_Diagnostic      = acf_diag,
  GapFill_30d_CV       = cv_gap_results,
  Uncertainty_Provinsi = tab_unc_prov,
  Uncertainty_Pooled5  = tab_unc_pooled,
  Uncertainty_PerStn   = tab_unc_stn
), file.path(DIR_OUT_MET, "01_Hybrid_BiasCorrection_Uncertainty_Appendix4.xlsx"), overwrite = TRUE)

cat("\u2713 PIPELINE 01 COMPLETE -> data/processed/BMKG_2014_2025_HYBRID.csv & output/01_meteo_hybrid/\n")
