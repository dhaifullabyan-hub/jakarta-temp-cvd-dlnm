# ==============================================================================
# scripts/02_dlnm_cvd_analysis_pipeline.R
# Unified Epidemiological Analysis Pipeline (2014-2025):
#   - Supports DEMO_MODE = TRUE (synthetic smoke test) & DEMO_MODE = FALSE (full)
#   - Module 1: Raw mortality + DLH pollutant + Hybrid BMKG integration (4,383 d)
#   - Module 2: Univariate descriptive summaries (DKI Jakarta & 5 municipalities)
#   - Module 3: Normality (Lilliefors-corrected KS) & 12x12 Spearman correlations
#   - Module 4: Single-pollutant selection (QAIC) & canonical concurvity
#   - Module 5: Main quasi-Poisson DLNM (4 outcomes), lag windows, & core figures
#               Cross-basis: exposure ns(P10, P75, P90) [4 df] x
#                            lag 0-21 d ns(logknots(21, 3)) [3 internal knots, 5 df]
#   - Module 6: Demographic subgroup analysis & Altman-Bland Z-test (common MMT)
#   - Module 7: Backward attributable burden (AF & AN, 4 zones, 5,000 MC eCI)
#   - Module 8: Sensitivity analyses (Tmax/Tmin, lag 14/28 d, df 6/10/12, COVID-19
#               subperiods, deviance residual ACF/PACF + Ljung-Box, & Rubin's Rules
#               hybrid uncertainty propagation with NO2_dki + StrokeA_total)
# ==============================================================================

if (!exists("DIR_RAW")) source(here::here("R", "00_config_and_helpers.R"))
if (!exists("DEMO_MODE")) DEMO_MODE <- FALSE

set.seed(2026)

# ------------------------------------------------------------------------------
# UNIVERSAL DLNM HELPER (EXACT THESIS SPECIFICATION)
# ------------------------------------------------------------------------------
fit_dlnm_universal <- function(data_in, outcome_var,
                               temp_var        = "Tmean_dki",
                               pol_var         = POL_UTAMA_DEFAULT,
                               mode_covid      = c("binary", "excl_na", "none"),
                               df_time_yr      = DF_MUSIMAN_UTAMA,
                               lag_max         = LAG_MAX,
                               p5_global_ref   = NULL,
                               p95_global_ref  = NULL,
                               cen_override    = NULL) {
  mode_covid <- match.arg(mode_covid)
  d <- data_in %>%
    arrange(Tanggal) %>%
    mutate(time_idx_local = as.numeric(Tanggal - min(Tanggal)) + 1L)

  stopifnot(all(diff(as.numeric(d$Tanggal)) == 1))

  n_thn <- (as.numeric(max(d$Tanggal) - min(d$Tanggal)) + 1) / 365.25
  df_ms <- max(2L, round(df_time_yr * n_thn))

  d$y_fit <- d[[outcome_var]]
  if (mode_covid == "excl_na" && "covid19" %in% names(d)) {
    d$y_fit[d$covid19 == 1] <- NA_real_
  }

  x_v   <- d[[temp_var]]
  knots <- as.numeric(quantile(x_v, KNOT_PROB_SUHU, na.rm = TRUE))
  b_rng <- range(x_v, na.rm = TRUE)
  p1_l  <- as.numeric(quantile(x_v, 0.01, na.rm = TRUE))
  p5_l  <- as.numeric(quantile(x_v, 0.05, na.rm = TRUE))
  p50_l <- as.numeric(quantile(x_v, 0.50, na.rm = TRUE))
  p95_l <- as.numeric(quantile(x_v, 0.95, na.rm = TRUE))
  p99_l <- as.numeric(quantile(x_v, 0.99, na.rm = TRUE))

  p5_eval  <- if (!is.null(p5_global_ref)  && temp_var == "Tmean_dki") p5_global_ref  else p5_l
  p95_eval <- if (!is.null(p95_global_ref) && temp_var == "Tmean_dki") p95_global_ref else p95_l

  # Cross-basis: exposure ns(P10, P75, P90) [4 df] x lag ns(logknots(lag_max, 3)) [5 df]
  cb_t <- dlnm::crossbasis(
    x_v, lag = lag_max,
    argvar = list(fun = "ns", knots = knots, Boundary.knots = b_rng),
    arglag = list(fun = "ns", knots = dlnm::logknots(lag_max, KNOT_LAG))
  )

  suku <- c(
    "cb_t",
    sprintf("ns(RH_dki, df=%d)", DF_CONFOUNDER),
    sprintf("ns(WindSpeed_dki, df=%d)", DF_CONFOUNDER),
    "dow",
    "holiday",
    sprintf("ns(time_idx_local, df=%d)", df_ms)
  )
  if (!is.null(pol_var) && pol_var != "None" && pol_var %in% names(d)) {
    suku <- c(suku, sprintf("ns(%s, df=%d)", pol_var, DF_CONFOUNDER))
  }
  if (mode_covid == "binary" && "covid19" %in% names(d) && length(unique(na.omit(d$covid19))) > 1) {
    suku <- c(suku, "covid19")
  }

  f_base <- as.formula(paste("y_fit ~", paste(suku, collapse = " + ")))
  environment(f_base) <- environment()
  m_fit <- glm(f_base, data = d, family = quasipoisson(), na.action = na.exclude)

  grid_t <- sort(unique(round(c(
    seq(ceiling(b_rng[1] * 10) / 10, floor(b_rng[2] * 10) / 10, by = 0.1),
    p1_l, p5_l, p50_l, p95_l, p99_l, p5_eval, p95_eval
  ), 2)))

  pr0 <- dlnm::crosspred(cb_t, m_fit, at = grid_t, cen = p50_l, cumul = TRUE)
  iw  <- which(grid_t >= p5_l & grid_t <= p95_l)
  mmt_int <- grid_t[iw][which.min(pr0$allfit[iw])]
  mmt     <- if (!is.null(cen_override)) cen_override else mmt_int
  mmp     <- 100 * mean(x_v <= mmt, na.rm = TRUE)

  cf  <- coef(m_fit)
  ic  <- grep("^cb_t", names(cf))
  b_c <- cf[ic]
  V_c <- vcov(m_fit)[ic, ic, drop = FALSE]

  pr_final <- dlnm::crosspred(cb_t, coef = b_c, vcov = V_c, model.link = "log",
                              at = grid_t, cen = mmt, cumul = TRUE)

  ambil_rr <- function(target_x, cen_val = mmt) {
    pr <- dlnm::crosspred(cb_t, coef = b_c, vcov = V_c, model.link = "log",
                          at = sort(unique(c(cen_val, target_x))), cen = cen_val, cumul = TRUE)
    i  <- which.min(abs(pr$predvar - target_x))
    rr <- unname(pr$allRRfit[i])
    lo <- unname(pr$allRRlow[i])
    hi <- unname(pr$allRRhigh[i])
    list(
      rr = rr, lo = lo, hi = hi,
      log_rr = log(rr), se = (log(hi) - log(lo)) / (2 * 1.96),
      sig = (abs(cen_val - target_x) >= 0.015) && (lo > 1 | hi < 1),
      lbl = sprintf("%.3f (%.3f\u2013%.3f)", rr, lo, hi)
    )
  }

  r5  <- ambil_rr(p5_eval)
  r95 <- ambil_rr(p95_eval)

  r_dev  <- as.numeric(na.omit(residuals(m_fit, type = "deviance")))
  pacf_v <- tryCatch(pacf(r_dev, lag.max = 7, plot = FALSE)$acf[, 1, 1], error = function(e) rep(NA_real_, 7))
  lb_p7  <- tryCatch(Box.test(r_dev, lag = 7,  type = "Ljung-Box")$p.value, error = function(e) NA_real_)
  lb_p14 <- tryCatch(Box.test(r_dev, lag = 14, type = "Ljung-Box")$p.value, error = function(e) NA_real_)

  list(
    model = m_fit, cb_temp = cb_t, pred = pr_final,
    coef_cb = b_c, vcov_cb = V_c, df_fit = d, temp_var = temp_var,
    mmt = mmt, mmt_pct = mmp, p1_l = p1_l, p5_l = p5_l, p50_l = p50_l, p95_l = p95_l, p99_l = p99_l,
    r5 = r5, r95 = r95, r_dev = r_dev, pacf1 = pacf_v[1],
    qaic = qaic_quasipoisson(m_fit),
    summary_df = tibble(
      N_fit         = nobs(m_fit),
      Phi_Dispersi  = round(summary(m_fit)$dispersion, 3),
      MMT_C         = round(mmt, 2),
      MMP_Persentil = round(mmp, 1),
      RR_P5_vs_MMT  = r5$lbl,
      RR_P95_vs_MMT = r95$lbl,
      P5_rr = r5$rr, P5_lo = r5$lo, P5_hi = r5$hi, P5_sig = r5$sig,
      P95_rr = r95$rr, P95_lo = r95$lo, P95_hi = r95$hi, P95_sig = r95$sig,
      PACF1_Resid   = round(pacf_v[1], 4),
      PACF2_Resid   = round(pacf_v[2], 4),
      LjungBox_p7   = ifelse(lb_p7  < 0.001, "< 0,001", sprintf("%.4f", lb_p7)),
      LjungBox_p14  = ifelse(lb_p14 < 0.001, "< 0,001", sprintf("%.4f", lb_p14))
    )
  )
}

rr_lag_window <- function(h, x_target, lag_end, cen_val = h$mmt) {
  at <- sort(unique(round(c(cen_val, x_target), 4)))
  pr <- dlnm::crosspred(h$cb_temp, coef = h$coef_cb, vcov = h$vcov_cb,
                        model.link = "log", at = at, cen = cen_val, cumul = TRUE)
  i  <- which.min(abs(pr$predvar - x_target))
  kl <- paste0("lag", lag_end)
  sprintf("%.3f (%.3f\u2013%.3f)",
          as.numeric(pr$cumRRfit[i, kl]),
          as.numeric(pr$cumRRlow[i, kl]),
          as.numeric(pr$cumRRhigh[i, kl]))
}

uji_z_subgrup <- function(h_uji, h_ref, x_target, cen_common) {
  eval_one <- function(h) {
    pr <- dlnm::crosspred(h$cb_temp, coef = h$coef_cb, vcov = h$vcov_cb,
                          model.link = "log", at = sort(unique(c(cen_common, x_target))),
                          cen = cen_common, cumul = TRUE)
    i  <- which.min(abs(pr$predvar - x_target))
    rr <- unname(pr$allRRfit[i]); lo <- unname(pr$allRRlow[i]); hi <- unname(pr$allRRhigh[i])
    list(log_rr = log(rr), se = (log(hi) - log(lo)) / (2 * 1.96),
         lbl = sprintf("%.3f (%.3f\u2013%.3f)", rr, lo, hi))
  }
  u <- eval_one(h_uji); r <- eval_one(h_ref)
  z <- (u$log_rr - r$log_rr) / sqrt(u$se^2 + r$se^2)
  p <- 2 * pnorm(-abs(z))
  list(uji = u$lbl, ref = r$lbl, z = round(z, 3), p = round(p, 3))
}

# Canonical concurvity helper (leave-one-out variance explained)
canon_conc <- function(A, B) {
  A <- as.matrix(A); B <- as.matrix(B)
  A <- A[, apply(A, 2, sd) > 1e-10, drop = FALSE]
  B <- B[, apply(B, 2, sd) > 1e-10, drop = FALSE]
  A <- scale(A, scale = FALSE); B <- scale(B, scale = FALSE)
  qa <- qr(A); qb <- qr(B)
  Qa <- qr.Q(qa)[, seq_len(qa$rank), drop = FALSE]
  Qb <- qr.Q(qb)[, seq_len(qb$rank), drop = FALSE]
  s  <- pmin(pmax(svd(crossprod(Qa, Qb))$d, 0), 1)
  tibble(
    Dim_Kolom         = ncol(A),
    R2_Terburuk_Worst = round(max(s)^2, 4),
    R2_Rata2_Mean     = round(mean(s^2), 4),
    Kontribusi_Unik   = round(1 - mean(s^2), 4)
  )
}

# ==============================================================================
# BRANCH A: SYNTHETIC DEMO MODE (SMOKE TEST WITHOUT RESTRICTED DATA)
# ==============================================================================
if (isTRUE(DEMO_MODE)) {
  cat("\n==================================================================\n")
  cat("DEMO MODE: VERIFYING DLNM PIPELINE ON SYNTHETIC TOY DATASET\n")
  cat("==================================================================\n")

  df_demo <- readr::read_csv(file.path(DIR_DATA, "synthetic_example_dki.csv"), show_col_types = FALSE) %>%
    mutate(
      Tanggal = as.Date(Tanggal),
      dow     = relevel(factor(dow, ordered = FALSE), ref = "Minggu"),
      holiday = factor(holiday)
    )

  lillie_tmean <- nortest::lillie.test(df_demo$Tmean_dki)
  cat(sprintf("[Demo] Lilliefors KS Tmean: D = %.4f, p = %.4g\n",
              lillie_tmean$statistic, lillie_tmean$p.value))

  h_demo <- fit_dlnm_universal(df_demo, "All_CVD_total", mode_covid = "none")
  print(as.data.frame(h_demo$summary_df %>% select(N_fit, Phi_Dispersi, MMT_C, MMP_Persentil,
                                                   RR_P5_vs_MMT, RR_P95_vs_MMT, PACF1_Resid)),
        row.names = FALSE)

  cat(sprintf("[Demo] P95 Lag 0: %s | Lag 0-3: %s | Lag 0-21: %s\n",
              rr_lag_window(h_demo, h_demo$p95_l, 0),
              rr_lag_window(h_demo, h_demo$p95_l, 3),
              rr_lag_window(h_demo, h_demo$p95_l, 21)))

  h_m <- fit_dlnm_universal(df_demo, "Male_total",   mode_covid = "none", cen_override = h_demo$mmt)
  h_f <- fit_dlnm_universal(df_demo, "Female_total", mode_covid = "none", cen_override = h_demo$mmt)
  z_sex <- uji_z_subgrup(h_m, h_f, h_demo$p95_l, h_demo$mmt)
  cat(sprintf("[Demo] Subgroup P95 Sex Z-test: Male=%s vs Female=%s | Z=%.3f, p=%.3f\n",
              z_sex$uji, z_sex$ref, z_sex$z, z_sex$p))

  df_curve <- tibble(
    Suhu = as.numeric(names(h_demo$pred$allRRfit)),
    RR   = as.numeric(h_demo$pred$allRRfit),
    lo   = as.numeric(h_demo$pred$allRRlow),
    hi   = as.numeric(h_demo$pred$allRRhigh)
  ) %>% filter(Suhu >= h_demo$p1_l, Suhu <= h_demo$p99_l)

  p_demo <- ggplot(df_curve, aes(x = Suhu, y = RR)) +
    geom_ribbon(aes(ymin = lo, ymax = hi), fill = "grey75", alpha = 0.4) +
    geom_hline(yintercept = 1, linetype = "dashed", color = "grey40") +
    geom_vline(xintercept = h_demo$mmt, linetype = "dashed", color = WARNA_MMT) +
    geom_line(color = WARNA_NETRAL, linewidth = 1.1) +
    labs(title = "Synthetic Smoke Test: DLNM Cumulative Exposure-Response (Lag 0-21 Days)",
         subtitle = "Simulated data only - NOT for epidemiological inference",
         x = "Daily Mean Temperature (deg C)", y = "Cumulative RR (95% CI)") +
    theme_classic(base_size = 11)

  ggsave(file.path(DIR_OUT_DEMO, "demo_dlnm_curve.png"), p_demo, width = 8, height = 5, dpi = 300, bg = "white")
  readr::write_csv(h_demo$summary_df, file.path(DIR_OUT_DEMO, "demo_dlnm_summary.csv"))

  cat("\u2713 DEMO MODE PASSED! Outputs saved to output/00_demo_synthetic/\n")
  return(invisible(h_demo))
}

# ==============================================================================
# BRANCH B: FULL THESIS REPRODUCTION (2014-2025, N = 4,383 DAYS)
# ==============================================================================
cat("\n==================================================================\n")
cat("PIPELINE 02: FULL DLNM CVD ANALYSIS (DKI JAKARTA, 2014-2025)\n")
cat("==================================================================\n")

# ------------------------------------------------------------------------------
# MODULE 1: BUILD OR LOAD INTEGRATED DATASET (N = 4,383 DAYS; 21,915 PANEL ROWS)
# ------------------------------------------------------------------------------
PATH_CK3 <- file.path(DIR_PROC, "checkpoint_03_final_joined.rds")

if (!file.exists(PATH_CK3)) {
  cat("[Module 1] Building integrated daily panel from data/raw/ & data/processed/...\n")
  PATH_MORT <- file.path(DIR_RAW,  "Data_Kematian_CVD_2014-2025.xlsx")
  PATH_HYB  <- file.path(DIR_PROC, "BMKG_2014_2025_HYBRID.csv")
  DIR_DLH   <- file.path(DIR_RAW,  "Data_DLH_Raw")

  if (!file.exists(PATH_MORT) || !file.exists(PATH_HYB) || !dir.exists(DIR_DLH)) {
    stop(paste0(
      "Required inputs not found.\n",
      "Run scripts/01_meteo_hybrid_pipeline.R first and place authorized Dinkes/DLH files in data/raw/.\n",
      "See data/README_DATA_ACCESS.md or set DEMO_MODE <- TRUE for synthetic testing."
    ))
  }

  # 1A. Calendar & Indonesian National / DKI Jakarta Public Holidays (2014-2025)
  libur_all <- as.Date(c(
    # 2014
    "2014-01-01","2014-01-14","2014-01-31","2014-03-31","2014-04-09","2014-04-18",
    "2014-05-01","2014-05-15","2014-05-27","2014-05-29","2014-07-09","2014-07-28",
    "2014-07-29","2014-07-30","2014-07-31","2014-08-01","2014-08-17","2014-10-05",
    "2014-10-25","2014-12-25","2014-12-26",
    # 2015
    "2015-01-01","2015-01-03","2015-02-19","2015-03-21","2015-04-03","2015-05-01",
    "2015-05-14","2015-05-16","2015-06-02","2015-07-16","2015-07-17","2015-07-18",
    "2015-07-20","2015-07-21","2015-08-17","2015-09-24","2015-10-14","2015-12-09",
    "2015-12-24","2015-12-25",
    # 2016
    "2016-01-01","2016-02-08","2016-03-09","2016-03-25","2016-05-01","2016-05-05",
    "2016-05-06","2016-05-22","2016-07-04","2016-07-05","2016-07-06","2016-07-07",
    "2016-07-08","2016-08-17","2016-09-12","2016-10-02","2016-12-12","2016-12-25",
    "2016-12-26",
    # 2017
    "2017-01-01","2017-01-02","2017-01-28","2017-02-15","2017-03-28","2017-04-14",
    "2017-04-19","2017-04-24","2017-05-01","2017-05-11","2017-05-25","2017-06-01",
    "2017-06-23","2017-06-25","2017-06-26","2017-06-27","2017-06-28","2017-06-29",
    "2017-06-30","2017-08-17","2017-09-01","2017-09-21","2017-12-01","2017-12-25",
    "2017-12-26",
    # 2018
    "2018-01-01","2018-02-16","2018-03-17","2018-03-30","2018-04-14","2018-05-01",
    "2018-05-10","2018-05-29","2018-06-01","2018-06-11","2018-06-12","2018-06-13",
    "2018-06-14","2018-06-15","2018-06-16","2018-06-18","2018-06-19","2018-06-20",
    "2018-06-27","2018-08-17","2018-08-22","2018-09-11","2018-11-20","2018-12-24",
    "2018-12-25",
    # 2019
    "2019-01-01","2019-02-05","2019-03-07","2019-04-03","2019-04-17","2019-04-19",
    "2019-05-01","2019-05-19","2019-05-30","2019-06-01","2019-06-03","2019-06-04",
    "2019-06-05","2019-06-06","2019-06-07","2019-08-11","2019-08-17","2019-09-01",
    "2019-11-09","2019-12-24","2019-12-25",
    # 2020
    "2020-01-01","2020-01-25","2020-03-22","2020-03-23","2020-03-24","2020-03-25",
    "2020-04-10","2020-05-01","2020-05-07","2020-05-21","2020-05-22","2020-05-24",
    "2020-05-25","2020-06-01","2020-07-31","2020-08-17","2020-08-20","2020-08-21",
    "2020-10-28","2020-10-29","2020-10-30","2020-12-09","2020-12-24","2020-12-25",
    "2020-12-31",
    # 2021
    "2021-01-01","2021-02-12","2021-03-11","2021-03-14","2021-04-02","2021-05-01",
    "2021-05-12","2021-05-13","2021-05-14","2021-05-26","2021-06-01","2021-07-20",
    "2021-08-11","2021-08-17","2021-10-20","2021-12-25",
    # 2022
    "2022-01-01","2022-02-01","2022-02-28","2022-03-03","2022-04-15","2022-04-29",
    "2022-05-01","2022-05-02","2022-05-03","2022-05-04","2022-05-05","2022-05-06",
    "2022-05-16","2022-05-26","2022-06-01","2022-07-10","2022-07-30","2022-08-17",
    "2022-10-08","2022-12-25",
    # 2023
    "2023-01-01","2023-01-22","2023-01-23","2023-02-18","2023-03-22","2023-03-23",
    "2023-04-07","2023-04-19","2023-04-20","2023-04-21","2023-04-22","2023-04-23",
    "2023-04-24","2023-04-25","2023-05-01","2023-05-18","2023-06-01","2023-06-02",
    "2023-06-04","2023-06-28","2023-06-29","2023-06-30","2023-07-19","2023-08-17",
    "2023-09-28","2023-12-25","2023-12-26",
    # 2024
    "2024-01-01","2024-02-08","2024-02-09","2024-02-10","2024-02-14","2024-03-11",
    "2024-03-12","2024-03-29","2024-03-31","2024-04-08","2024-04-09","2024-04-10",
    "2024-04-11","2024-04-12","2024-04-15","2024-05-01","2024-05-09","2024-05-10",
    "2024-05-23","2024-05-24","2024-06-01","2024-06-17","2024-06-18","2024-07-07",
    "2024-08-17","2024-09-16","2024-11-27","2024-12-25","2024-12-26",
    # 2025
    "2025-01-01","2025-01-27","2025-01-28","2025-01-29","2025-03-28","2025-03-29",
    "2025-03-31","2025-04-01","2025-04-02","2025-04-03","2025-04-04","2025-04-07",
    "2025-04-18","2025-04-20","2025-05-01","2025-05-12","2025-05-13","2025-05-29",
    "2025-05-30","2025-06-01","2025-06-06","2025-06-07","2025-06-09","2025-06-27",
    "2025-08-17","2025-08-18","2025-09-05","2025-12-25","2025-12-26"
  ))

  dow_id_labels <- c("Minggu", "Senin", "Selasa", "Rabu", "Kamis", "Jumat", "Sabtu")
  libur_wkday   <- unique(libur_all[!(wday(libur_all) %in% c(1L, 7L))])

  date_master <- tibble(Tanggal = seq(TGL_AWAL, TGL_AKHIR, by = "day")) %>%
    mutate(
      time_index = as.numeric(Tanggal - TGL_AWAL) + 1L,
      dow        = relevel(factor(dow_id_labels[wday(Tanggal)], levels = dow_id_labels, ordered = FALSE), ref = "Minggu"),
      holiday    = as.factor(if_else(Tanggal %in% libur_wkday, 1L, 0L)),
      covid19    = as.integer(Tanggal >= as.Date("2020-03-02") & Tanggal <= as.Date("2022-12-30")),
      Tahun      = year(Tanggal)
    )

  # 1B. Mortality aggregation (ICD-10 I10-I79 excluding I26-I28)
  parse_tgl_flex <- function(x) {
    if (inherits(x, "Date") || inherits(x, "POSIXt")) return(as.Date(x))
    xc <- str_trim(as.character(x))
    out <- rep(as.Date(NA), length(xc))
    is_ser <- !is.na(xc) & str_detect(xc, "^[0-9]{5}$")
    if (any(is_ser)) out[is_ser] <- as.Date(as.numeric(xc[is_ser]), origin = "1899-12-30")
    sisa <- is.na(out) & !is.na(xc) & xc != ""
    if (any(sisa)) out[sisa] <- as.Date(lubridate::parse_date_time(xc[sisa], c("ymd","dmy","mdy"), quiet = TRUE))
    out
  }

  df_mort_clean <- readxl::read_excel(PATH_MORT, sheet = "Data_CVD_2014_2025") %>%
    mutate(
      Tanggal = parse_tgl_flex(Tgl_Kematian),
      Usia    = suppressWarnings(as.numeric(Umur)),
      ICD10   = toupper(str_trim(as.character(Kode_ICD))),
      Wil_Raw = toupper(str_trim(as.character(Wilayah))),
      Wilayah = case_when(
        str_detect(Wil_Raw, "PUS") ~ "JAKARTA PUSAT",
        str_detect(Wil_Raw, "UTA") ~ "JAKARTA UTARA",
        str_detect(Wil_Raw, "BAR") ~ "JAKARTA BARAT",
        str_detect(Wil_Raw, "SEL") ~ "JAKARTA SELATAN",
        str_detect(Wil_Raw, "TIM") ~ "JAKARTA TIMUR",
        TRUE ~ Wil_Raw
      )
    ) %>%
    filter(!is.na(Tanggal), Tanggal >= TGL_AWAL, Tanggal <= TGL_AKHIR,
           Wilayah %in% WILAYAH_DKI, str_detect(ICD10, "^I[1-7]"), !str_detect(ICD10, "^I2[6-8]"))

  mortalitas_final <- tidyr::expand_grid(Tanggal = seq(TGL_AWAL, TGL_AKHIR, by = "day"), Wilayah = WILAYAH_DKI) %>%
    left_join(
      df_mort_clean %>%
        group_by(Tanggal, Wilayah) %>%
        summarise(
          All_CVD_Deaths = n(),
          Male           = sum(JK %in% c("L", "Laki-laki", "LAKI-LAKI"), na.rm = TRUE),
          Female         = sum(JK %in% c("P", "Perempuan", "PEREMPUAN"), na.rm = TRUE),
          Age_Under_65   = sum(Usia < 65,  na.rm = TRUE),
          Age_65_Older   = sum(Usia >= 65, na.rm = TRUE),
          IHD_Deaths     = sum(str_detect(ICD10, "^I2[0-5]"), na.rm = TRUE),
          HF_Deaths      = sum(str_detect(ICD10, "^I50"),     na.rm = TRUE),
          Stroke_Akut    = sum(str_detect(ICD10, "^I6[0-4]"), na.rm = TRUE),
          .groups = "drop"
        ),
      by = c("Tanggal", "Wilayah")
    ) %>%
    mutate(across(where(is.numeric), ~ replace_na(.x, 0L)))

  # 1C. DLH Air Pollutants (5 SPKU)
  safe_ext <- function(df, pat) {
    mc <- grep(pat, names(df), value = TRUE)
    if (length(mc) > 0) df[[mc[1]]] else rep(NA_character_, nrow(df))
  }
  cln_num <- function(x) suppressWarnings(as.numeric(str_replace_all(x, ",", ".")))
  pat_tgl <- rx_or("date", "tanggal", "waktu", "time", "periode")
  pat_co  <- rx_or("^co_", "^co$", "co.*mg", "co.*ug")
  pat_bad <- rx_or("ug/m3", "mg/m3", "^na$", "^-$")

  read_dlh_folder <- function(folder, stn) {
    fls <- list.files(folder, pattern = "\\.xlsx?$", full.names = TRUE)
    purrr::map_dfr(fls, function(f) {
      r <- readxl::read_excel(f, skip = 5) %>% janitor::clean_names() %>% mutate(across(everything(), as.character))
      tibble(Tanggal_Raw = safe_ext(r, pat_tgl), PM10 = safe_ext(r, "pm.*10"), PM25 = safe_ext(r, "pm.*2.*5"),
             SO2 = safe_ext(r, "so.*2"), CO = safe_ext(r, pat_co), O3 = safe_ext(r, "o.*3"), NO2 = safe_ext(r, "no.*2"))
    }) %>%
      filter((is.na(PM10) | !str_detect(tolower(PM10), pat_bad)) & !is.na(Tanggal_Raw) & Tanggal_Raw != "") %>%
      mutate(Tanggal = parse_tgl_flex(Tanggal_Raw), Stasiun = stn, across(c(PM10, PM25, SO2, CO, O3, NO2), cln_num)) %>%
      filter(!is.na(Tanggal), Tanggal >= TGL_AWAL, Tanggal <= TGL_AKHIR) %>%
      select(Tanggal, Stasiun, PM10, PM25, SO2, CO, O3, NO2)
  }

  read_dlh_multi <- function(path_f, skip_n = 4) {
    if (!file.exists(path_f)) return(tibble())
    purrr::map_dfr(readxl::excel_sheets(path_f), function(sh) {
      r <- readxl::read_excel(path_f, sheet = sh, skip = skip_n) %>% janitor::clean_names() %>% mutate(across(everything(), as.character))
      if (!any(grepl(pat_tgl, names(r)))) r <- readxl::read_excel(path_f, sheet = sh, skip = 0) %>% janitor::clean_names() %>% mutate(across(everything(), as.character))
      tibble(Tanggal_Raw = safe_ext(r, pat_tgl), PM10 = safe_ext(r, "pm.*10"), PM25 = safe_ext(r, "pm.*2.*5"),
             SO2 = safe_ext(r, "so.*2"), CO = safe_ext(r, pat_co), O3 = safe_ext(r, "o.*3"), NO2 = safe_ext(r, "no.*2"), Sh = sh)
    }) %>%
      filter((is.na(PM10) | !str_detect(tolower(PM10), pat_bad)) & !is.na(Tanggal_Raw) & Tanggal_Raw != "") %>%
      mutate(
        Stasiun = case_when(
          str_detect(tolower(Sh), rx_or("1","hi","pusat","bundaran")) ~ "Bundaran HI",
          str_detect(tolower(Sh), rx_or("2","gading","utara","kelapa")) ~ "Kelapa Gading",
          str_detect(tolower(Sh), rx_or("3","jagakarsa","selatan")) ~ "Jagakarsa",
          str_detect(tolower(Sh), rx_or("4","buaya","timur","lubang")) ~ "Lubang Buaya",
          str_detect(tolower(Sh), rx_or("5","jeruk","barat","kebon")) ~ "Kebon Jeruk",
          TRUE ~ "Unknown"
        ),
        Tanggal = parse_tgl_flex(Tanggal_Raw),
        across(c(PM10, PM25, SO2, CO, O3, NO2), cln_num)
      ) %>%
      filter(Stasiun != "Unknown", !is.na(Tanggal), Tanggal >= TGL_AWAL, Tanggal <= TGL_AKHIR) %>%
      select(Tanggal, Stasiun, PM10, PM25, SO2, CO, O3, NO2)
  }

  peta_dlh <- c("Bundaran HI" = "JAKARTA PUSAT", "Kelapa Gading" = "JAKARTA UTARA",
                "Jagakarsa" = "JAKARTA SELATAN", "Lubang Buaya" = "JAKARTA TIMUR",
                "Kebon Jeruk" = "JAKARTA BARAT")

  polutan_panel <- bind_rows(
    read_dlh_folder(file.path(DIR_DLH, "Jkt1"), "Bundaran HI"),
    read_dlh_folder(file.path(DIR_DLH, "Jkt2"), "Kelapa Gading"),
    read_dlh_folder(file.path(DIR_DLH, "Jkt3"), "Jagakarsa"),
    read_dlh_folder(file.path(DIR_DLH, "Jkt4"), "Lubang Buaya"),
    read_dlh_folder(file.path(DIR_DLH, "Jkt5"), "Kebon Jeruk"),
    read_dlh_multi(file.path(DIR_RAW, "DLH_2024_Gabungan.xlsx")),
    read_dlh_multi(file.path(DIR_RAW, "DLH_2025_Gabungan.xlsx"))
  ) %>%
    group_by(Stasiun, Tanggal) %>%
    summarise(across(c(PM10, PM25, SO2, CO, O3, NO2), ~ mean(.x, na.rm = TRUE)), .groups = "drop") %>%
    mutate(across(c(PM10, PM25, SO2, CO, O3, NO2), ~ ifelse(is.nan(.x), NA_real_, .x))) %>%
    tidyr::complete(Tanggal = seq(TGL_AWAL, TGL_AKHIR, by = "day"), Stasiun) %>%
    filter(!is.na(Stasiun)) %>%
    mutate(
      PM10 = if_else(PM10 < 0 | PM10 > 1000, NA_real_, PM10),
      PM25 = if_else(PM25 < 0 | PM25 > 1000, NA_real_, PM25),
      SO2  = if_else(SO2  < 0 | SO2  > 500,  NA_real_, SO2),
      CO   = if_else(CO   < 0 | CO   > 100,  NA_real_, CO),
      O3   = if_else(O3   < 0 | O3   > 500,  NA_real_, O3),
      NO2  = if_else(NO2  < 0 | NO2  > 500,  NA_real_, NO2),
      Wilayah = peta_dlh[Stasiun]
    ) %>%
    select(Tanggal, Wilayah, PM10, PM25, SO2, CO, O3, NO2)

  # 1D. Hybrid BMKG Meteorology & Final Join
  bmkg_hyb <- readr::read_csv(PATH_HYB, show_col_types = FALSE) %>%
    mutate(Tanggal = as.Date(Tanggal), Wilayah = peta_stasiun_wilayah[map_station(Stasiun_Short)]) %>%
    filter(!is.na(Wilayah), Tanggal >= TGL_AWAL, Tanggal <= TGL_AKHIR) %>%
    rename(Tmean = TAVE, Tmin = TMIN, Tmax = TMAX, Rainfall = RRR, WindSpeed = WSMEAN) %>%
    select(Tanggal, Wilayah, Tmean, Tmin, Tmax, RH, Rainfall, WindSpeed)

  master_panel <- bmkg_hyb %>%
    left_join(polutan_panel,    by = c("Tanggal", "Wilayah")) %>%
    left_join(mortalitas_final, by = c("Tanggal", "Wilayah")) %>%
    left_join(date_master,      by = "Tanggal") %>%
    arrange(Tanggal, Wilayah)

  df_agregat_dki <- master_panel %>%
    group_by(Tanggal) %>%
    summarise(
      Tmean_dki     = mean(Tmean, na.rm = TRUE),     Tmin_dki = mean(Tmin, na.rm = TRUE),
      Tmax_dki      = mean(Tmax, na.rm = TRUE),      RH_dki   = mean(RH, na.rm = TRUE),
      Rainfall_dki  = mean(Rainfall, na.rm = TRUE),  WindSpeed_dki = mean(WindSpeed, na.rm = TRUE),
      PM25_dki      = mean(PM25, na.rm = TRUE),      PM10_dki = mean(PM10, na.rm = TRUE),
      SO2_dki       = mean(SO2, na.rm = TRUE),       CO_dki   = mean(CO, na.rm = TRUE),
      O3_dki        = mean(O3, na.rm = TRUE),        NO2_dki  = mean(NO2, na.rm = TRUE),
      All_CVD_total = sum(All_CVD_Deaths, na.rm = TRUE),
      IHD_total     = sum(IHD_Deaths, na.rm = TRUE),
      HF_total      = sum(HF_Deaths, na.rm = TRUE),
      StrokeA_total = sum(Stroke_Akut, na.rm = TRUE),
      Male_total    = sum(Male, na.rm = TRUE),
      Female_total  = sum(Female, na.rm = TRUE),
      AgeU65_total  = sum(Age_Under_65, na.rm = TRUE),
      Age65p_total  = sum(Age_65_Older, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(across(where(is.numeric), ~ ifelse(is.nan(.x), NA_real_, .x))) %>%
    left_join(date_master, by = "Tanggal")

  saveRDS(list(master_dlnm_jakarta2 = master_panel, df_agregat_dki = df_agregat_dki), PATH_CK3)
  cat(sprintf("[Module 1] Saved integrated checkpoint (%d days).\n", nrow(df_agregat_dki)))
}

ck3 <- readRDS(PATH_CK3)
df_dki <- ck3$df_agregat_dki %>%
  filter(Tanggal >= TGL_AWAL, Tanggal <= TGL_AKHIR) %>%
  arrange(Tanggal) %>%
  mutate(dow = relevel(factor(dow, ordered = FALSE), ref = "Minggu"))

stopifnot(nrow(df_dki) == N_HARI_TOTAL)

P1_GLOBAL  <- as.numeric(quantile(df_dki$Tmean_dki, 0.01, na.rm = TRUE))
P5_GLOBAL  <- as.numeric(quantile(df_dki$Tmean_dki, 0.05, na.rm = TRUE))
P95_GLOBAL <- as.numeric(quantile(df_dki$Tmean_dki, 0.95, na.rm = TRUE))
P99_GLOBAL <- as.numeric(quantile(df_dki$Tmean_dki, 0.99, na.rm = TRUE))

# ------------------------------------------------------------------------------
# MODULE 2: UNIVARIATE DESCRIPTIVE SUMMARY (PROVINCIAL AGGREGATE)
# ------------------------------------------------------------------------------
cat("[Module 2] Computing provincial univariate summary...\n")
vars_uni <- c("All_CVD_total", "IHD_total", "HF_total", "StrokeA_total",
              "Male_total", "Female_total", "AgeU65_total", "Age65p_total",
              "Tmean_dki", "Tmax_dki", "Tmin_dki", "RH_dki", "WindSpeed_dki", "Rainfall_dki",
              "PM25_dki", "PM10_dki", "SO2_dki", "CO_dki", "O3_dki", "NO2_dki")

tab_5_1 <- purrr::map_dfr(vars_uni, function(v) {
  x <- na.omit(df_dki[[v]])
  q <- quantile(x, c(0.25, 0.50, 0.75), names = FALSE)
  tibble(
    Variabel = v, N = length(x),
    Mean_SD  = sprintf("%.2f +/- %.2f", mean(x), sd(x)),
    Med_IQR  = sprintf("%.2f (%.2f - %.2f)", q[2], q[1], q[3]),
    Min_Max  = sprintf("%.2f - %.2f", min(x), max(x))
  )
})

# ------------------------------------------------------------------------------
# MODULE 3: BIVARIATE NORMALITY (LILLIEFORS-CORRECTED KS) & SPEARMAN CORRELATION
# ------------------------------------------------------------------------------
cat("[Module 3] Normality (Lilliefors KS) & Spearman environmental correlations...\n")
vars_env <- c("Tmean_dki", "Tmax_dki", "Tmin_dki", "RH_dki", "WindSpeed_dki", "Rainfall_dki",
              "PM25_dki", "PM10_dki", "SO2_dki", "CO_dki", "O3_dki", "NO2_dki")

tab_norm <- purrr::map_dfr(vars_env, function(v) {
  xv <- na.omit(df_dki[[v]])
  tt <- nortest::lillie.test(xv)
  tibble(
    Variabel = v, N = length(xv),
    D_Lilliefors = round(as.numeric(tt$statistic), 4),
    p_value = ifelse(tt$p.value < 0.001, "< 0,001", sprintf("%.4f", tt$p.value))
  )
})
mat_spearman <- cor(df_dki %>% select(all_of(vars_env)), method = "spearman", use = "pairwise.complete.obs")

# ------------------------------------------------------------------------------
# MODULE 4: SINGLE-POLLUTANT SELECTION (QAIC) & CONCURVITY DIAGNOSTIC
# ------------------------------------------------------------------------------
cat("[Module 4] Single-pollutant adjustment selection via QAIC & concurvity...\n")
kand_pol <- c("None", "NO2_dki", "PM10_dki", "O3_dki", "SO2_dki", "CO_dki")
ok_pol   <- complete.cases(df_dki[, c("All_CVD_total", "Tmean_dki", "RH_dki", "WindSpeed_dki",
                                      "NO2_dki", "PM10_dki", "O3_dki", "SO2_dki", "CO_dki")])
df_pol_qaic <- df_dki
df_pol_qaic$All_CVD_total[!ok_pol] <- NA_real_

h_base_nopol <- fit_dlnm_universal(df_pol_qaic, "All_CVD_total", pol_var = "None",
                                   p5_global_ref = P5_GLOBAL, p95_global_ref = P95_GLOBAL)
phi_ref <- summary(h_base_nopol$model)$dispersion

tab_qaic_pol <- purrr::map_dfr(kand_pol, function(pv) {
  h_p <- fit_dlnm_universal(df_pol_qaic, "All_CVD_total", pol_var = pv,
                            p5_global_ref = P5_GLOBAL, p95_global_ref = P95_GLOBAL)
  tibble(
    Polutan = pv,
    QAIC    = round(qaic_quasipoisson(h_p$model, phi_global = phi_ref), 1),
    RR_P5   = h_p$r5$lbl,
    RR_P95  = h_p$r95$lbl
  )
}) %>%
  mutate(Delta_QAIC = round(QAIC - QAIC[Polutan == "None"], 1)) %>%
  arrange(QAIC)

POL_TERPILIH <- (tab_qaic_pol %>% filter(Polutan != "None"))$Polutan[1]
cat(sprintf("  -> Selected primary pollutant by lowest QAIC: %s\n", POL_TERPILIH))

# Canonical concurvity check (Appendix 5)
cb_conc <- dlnm::crossbasis(
  df_dki$Tmean_dki, lag = LAG_MAX,
  argvar = list(fun = "ns", knots = as.numeric(quantile(df_dki$Tmean_dki, KNOT_PROB_SUHU, na.rm = TRUE)),
                Boundary.knots = range(df_dki$Tmean_dki, na.rm = TRUE)),
  arglag = list(fun = "ns", knots = dlnm::logknots(LAG_MAX, KNOT_LAG))
)
cb_mat <- as.matrix(unclass(cb_conc))
ok_c   <- complete.cases(cb_mat) & complete.cases(df_dki[, c("RH_dki", "WindSpeed_dki", POL_TERPILIH, "time_index", "dow", "holiday", "covid19")])
n_thn_c <- (as.numeric(max(df_dki$Tanggal) - min(df_dki$Tanggal)) + 1) / 365.25
bloks  <- list(
  cb_suhu    = cb_mat[ok_c, , drop = FALSE],
  waktu_ns   = as.matrix(unclass(splines::ns(df_dki$time_index, df = round(DF_MUSIMAN_UTAMA * n_thn_c))))[ok_c, , drop = FALSE],
  RH_ns      = as.matrix(unclass(splines::ns(df_dki$RH_dki, df = DF_CONFOUNDER)))[ok_c, , drop = FALSE],
  Wind_ns    = as.matrix(unclass(splines::ns(df_dki$WindSpeed_dki, df = DF_CONFOUNDER)))[ok_c, , drop = FALSE],
  Polutan_ns = as.matrix(unclass(splines::ns(df_dki[[POL_TERPILIH]], df = DF_CONFOUNDER)))[ok_c, , drop = FALSE],
  DOW        = model.matrix(~ dow, data = df_dki)[ok_c, -1, drop = FALSE],
  Holiday    = matrix(as.numeric(as.character(df_dki$holiday))[ok_c], ncol = 1),
  COVID19    = matrix(as.numeric(df_dki$covid19)[ok_c], ncol = 1)
)
tab_concurvity <- purrr::map_dfr(names(bloks), function(nm) {
  canon_conc(bloks[[nm]], do.call(cbind, bloks[setdiff(names(bloks), nm)])) %>%
    mutate(Variabel = nm, .before = 1)
})

# ------------------------------------------------------------------------------
# MODULE 5: MAIN QUASI-POISSON DLNM (4 OUTCOMES) & LAG WINDOWS
# ------------------------------------------------------------------------------
cat("[Module 5] Fitting main DLNM models for 4 outcomes...\n")
daftar_outcome <- tibble::tribble(
  ~Kode,    ~Kolom,          ~Label,                                     ~Panel_Judul_Strip,                            ~Panel_Judul_1Baris,
  "cvd",    "All_CVD_total", "Penyakit Kardiovaskular (I10\u2013I79)",    "(a) Penyakit Kardiovaskular\n(I10\u2013I79)",  "(a) Penyakit Kardiovaskular (I10\u2013I79)",
  "ihd",    "IHD_total",     "Penyakit Jantung Iskemik (I20\u2013I25)",   "(b) Penyakit Jantung Iskemik\n(I20\u2013I25)", "(b) Penyakit Jantung Iskemik (I20\u2013I25)",
  "hf",     "HF_total",      "Gagal Jantung (I50)",                       "(c) Gagal Jantung\n(I50)",                     "(c) Gagal Jantung (I50)",
  "stroke", "StrokeA_total", "Stroke Akut (I60\u2013I64)",                "(d) Stroke Akut\n(I60\u2013I64)",              "(d) Stroke Akut (I60\u2013I64)"
)

hasil_main <- purrr::pmap(daftar_outcome, function(Kode, Kolom, Label, Panel_Judul_Strip, Panel_Judul_1Baris) {
  fit_dlnm_universal(df_dki, Kolom, pol_var = POL_TERPILIH, mode_covid = "binary",
                     p5_global_ref = P5_GLOBAL, p95_global_ref = P95_GLOBAL)
})
names(hasil_main) <- daftar_outcome$Kode

tab_5_11 <- purrr::map2_dfr(hasil_main, daftar_outcome$Label, function(h, lbl) {
  h$summary_df %>% mutate(Outcome = lbl, .before = 1)
})

tab_5_12 <- purrr::map2_dfr(hasil_main, daftar_outcome$Label, function(h, lbl) {
  bind_rows(
    tibble(Outcome = lbl, Titik = "P95 (29,7 C)",
           Lag_0 = rr_lag_window(h, P95_GLOBAL, 0), Lag_0_3 = rr_lag_window(h, P95_GLOBAL, 3),
           Lag_0_7 = rr_lag_window(h, P95_GLOBAL, 7), Lag_0_14 = rr_lag_window(h, P95_GLOBAL, 14),
           Lag_0_21 = rr_lag_window(h, P95_GLOBAL, 21)),
    tibble(Outcome = lbl, Titik = "P5 (26,5 C)",
           Lag_0 = rr_lag_window(h, P5_GLOBAL, 0), Lag_0_3 = rr_lag_window(h, P5_GLOBAL, 3),
           Lag_0_7 = rr_lag_window(h, P5_GLOBAL, 7), Lag_0_14 = rr_lag_window(h, P5_GLOBAL, 14),
           Lag_0_21 = rr_lag_window(h, P5_GLOBAL, 21))
  )
})

# ------------------------------------------------------------------------------
# MODULE 6: DEMOGRAPHIC SUBGROUPS & ALTMAN-BLAND Z-TEST (COMMON CVD MMT)
# ------------------------------------------------------------------------------
cat("[Module 6] Fitting demographic subgroups & interaction Z-tests...\n")
mmt_common <- hasil_main$cvd$mmt

h_male   <- fit_dlnm_universal(df_dki, "Male_total",   pol_var = POL_TERPILIH, cen_override = mmt_common, p5_global_ref = P5_GLOBAL, p95_global_ref = P95_GLOBAL)
h_female <- fit_dlnm_universal(df_dki, "Female_total", pol_var = POL_TERPILIH, cen_override = mmt_common, p5_global_ref = P5_GLOBAL, p95_global_ref = P95_GLOBAL)
h_u65    <- fit_dlnm_universal(df_dki, "AgeU65_total", pol_var = POL_TERPILIH, cen_override = mmt_common, p5_global_ref = P5_GLOBAL, p95_global_ref = P95_GLOBAL)
h_o65    <- fit_dlnm_universal(df_dki, "Age65p_total", pol_var = POL_TERPILIH, cen_override = mmt_common, p5_global_ref = P5_GLOBAL, p95_global_ref = P95_GLOBAL)

z_jk_p5   <- uji_z_subgrup(h_male, h_female, P5_GLOBAL,  mmt_common)
z_jk_p95  <- uji_z_subgrup(h_male, h_female, P95_GLOBAL, mmt_common)
z_age_p5  <- uji_z_subgrup(h_u65,  h_o65,    P5_GLOBAL,  mmt_common)
z_age_p95 <- uji_z_subgrup(h_u65,  h_o65,    P95_GLOBAL, mmt_common)

tab_5_13 <- tibble(
  Subkelompok = c("Laki-laki", "Perempuan (Ref)", "Usia < 65 Tahun", "Usia >= 65 Tahun (Ref)"),
  RR_P5       = c(z_jk_p5$uji, z_jk_p5$ref, z_age_p5$uji, z_age_p5$ref),
  Z_P5        = c(z_jk_p5$z, NA, z_age_p5$z, NA),
  Pdiff_P5    = c(z_jk_p5$p, NA, z_age_p5$p, NA),
  RR_P95      = c(z_jk_p95$uji, z_jk_p95$ref, z_age_p95$uji, z_age_p95$ref),
  Z_P95       = c(z_jk_p95$z, NA, z_age_p95$z, NA),
  Pdiff_P95   = c(z_jk_p95$p, NA, z_age_p95$p, NA)
)

# ------------------------------------------------------------------------------
# MODULE 7: BACKWARD ATTRIBUTABLE BURDEN (AF & AN, 4 ZONES, 5,000 MC eCI)
# ------------------------------------------------------------------------------
tab_5_14 <- NULL
if (file.exists(here::here("R", "attrdl.R"))) {
  cat("[Module 7] Computing backward attributable burden (AF & AN, 5,000 MC)...\n")
  load_attrdl()

  hitung_af <- function(h, lbl, cen_use = h$mmt) {
    x <- h$df_fit[[h$temp_var]]; y <- h$df_fit$y_fit; den <- sum(y, na.rm = TRUE)
    p_lo <- min(as.numeric(quantile(x, AF_PROB_EKSTREM[1], na.rm = TRUE)), cen_use)
    p_hi <- max(as.numeric(quantile(x, AF_PROB_EKSTREM[2], na.rm = TRUE)), cen_use)
    eps  <- 1e-8
    zona <- list(tot = NULL, cold = c(-Inf, cen_use), heat = c(cen_use + eps, Inf),
                 ext_c = c(-Inf, p_lo), mod_c = c(p_lo + eps, cen_use),
                 mod_h = c(cen_use + eps, p_hi), ext_h = c(p_hi + eps, Inf))
    run_z <- function(rng, sim) {
      set.seed(AF_SEED)
      if (!is.null(rng) && rng[1] > rng[2]) return(if (sim) rep(0, AF_NSIM) else 0)
      attrdl(x, h$cb_temp, y, coef = h$coef_cb, vcov = h$vcov_cb, model.link = "log",
             type = "an", dir = AF_PERSPEKTIF_UTAMA, cen = cen_use, range = rng, sim = sim, nsim = AF_NSIM)
    }
    pt <- vapply(zona, function(r) run_z(r, FALSE), numeric(1))
    sm <- lapply(zona, function(r) run_z(r, TRUE))
    lo <- vapply(sm, quantile, numeric(1), probs = 0.025, names = FALSE)
    hi <- vapply(sm, quantile, numeric(1), probs = 0.975, names = FALSE)
    af_s <- function(k) sprintf("%s%% (%s\u2013%s%%)", fmt_p(100 * pt[k] / den), fmt_p(100 * lo[k] / den), fmt_p(100 * hi[k] / den))
    an_s <- function(k) sprintf("%s (%s\u2013%s)", fmt_n(pt[k]), fmt_n(lo[k]), fmt_n(hi[k]))
    tibble(
      Outcome = lbl, MMT_C = round(cen_use, 2), Total_Deaths = den,
      AN_Total = an_s("tot"), AF_Total = af_s("tot"),
      AF_Below_MMT = af_s("cold"), AF_Above_MMT = af_s("heat"),
      AF_Zone_LE_P5 = af_s("ext_c"), AF_Zone_P5_MMT = af_s("mod_c"),
      AF_Zone_MMT_P95 = af_s("mod_h"), AF_Zone_GE_P95 = af_s("ext_h")
    )
  }

  tab_5_14 <- bind_rows(
    hitung_af(hasil_main$cvd,    daftar_outcome$Label[1]),
    hitung_af(hasil_main$ihd,    daftar_outcome$Label[2]),
    hitung_af(hasil_main$hf,     daftar_outcome$Label[3]),
    hitung_af(hasil_main$stroke, daftar_outcome$Label[4]),
    hitung_af(h_male,   "Laki-laki",        mmt_common),
    hitung_af(h_female, "Perempuan",        mmt_common),
    hitung_af(h_u65,    "Umur < 65 Tahun",  mmt_common),
    hitung_af(h_o65,    "Umur >= 65 Tahun", mmt_common)
  )
} else {
  cat("[Module 7] Skipped: R/attrdl.R not yet placed (see R/README_ATTRDL.md).\n")
}

# ------------------------------------------------------------------------------
# MODULE 8: SENSITIVITY ANALYSES (EXPOSURE, LAG, DF, COVID-19 SUBPERIODS, ACF/PACF)
# ------------------------------------------------------------------------------
cat("[Module 8] Running sensitivity analyses & COVID-19 subperiod diagnostics...\n")
df_pre_mar2020 <- df_dki %>% filter(Tanggal <= as.Date("2020-03-01"))
df_post_des22  <- df_dki %>% filter(Tanggal >= as.Date("2022-12-31"))

h_tmax  <- fit_dlnm_universal(df_dki, "All_CVD_total", temp_var = "Tmax_dki", pol_var = POL_TERPILIH)
h_tmin  <- fit_dlnm_universal(df_dki, "All_CVD_total", temp_var = "Tmin_dki", pol_var = POL_TERPILIH)
h_lag14 <- fit_dlnm_universal(df_dki, "All_CVD_total", lag_max = 14L, pol_var = POL_TERPILIH, p5_global_ref = P5_GLOBAL, p95_global_ref = P95_GLOBAL)
h_lag28 <- fit_dlnm_universal(df_dki, "All_CVD_total", lag_max = 28L, pol_var = POL_TERPILIH, p5_global_ref = P5_GLOBAL, p95_global_ref = P95_GLOBAL)
h_df6   <- fit_dlnm_universal(df_dki, "All_CVD_total", df_time_yr = 6L,  pol_var = POL_TERPILIH, p5_global_ref = P5_GLOBAL, p95_global_ref = P95_GLOBAL)
h_df10  <- fit_dlnm_universal(df_dki, "All_CVD_total", df_time_yr = 10L, pol_var = POL_TERPILIH, p5_global_ref = P5_GLOBAL, p95_global_ref = P95_GLOBAL)
h_df12  <- fit_dlnm_universal(df_dki, "All_CVD_total", df_time_yr = 12L, pol_var = POL_TERPILIH, p5_global_ref = P5_GLOBAL, p95_global_ref = P95_GLOBAL)

tab_5_15_sens <- bind_rows(
  hasil_main$cvd$summary_df %>% mutate(Kategori = "Model Utama", Spesifikasi = "Tmean, Lag 21, df=8/thn"),
  h_tmax$summary_df         %>% mutate(Kategori = "Indikator Suhu", Spesifikasi = "Tmax"),
  h_tmin$summary_df         %>% mutate(Kategori = "Indikator Suhu", Spesifikasi = "Tmin"),
  h_lag14$summary_df        %>% mutate(Kategori = "Lag Maksimum", Spesifikasi = "Lag 0-14 Hari"),
  h_lag28$summary_df        %>% mutate(Kategori = "Lag Maksimum", Spesifikasi = "Lag 0-28 Hari"),
  h_df6$summary_df          %>% mutate(Kategori = "df Waktu", Spesifikasi = "df = 6/tahun"),
  h_df10$summary_df         %>% mutate(Kategori = "df Waktu", Spesifikasi = "df = 10/tahun"),
  h_df12$summary_df         %>% mutate(Kategori = "df Waktu", Spesifikasi = "df = 12/tahun")
) %>% relocate(Kategori, Spesifikasi)

tab_covid_4out <- purrr::pmap_dfr(daftar_outcome, function(Kode, Kolom, Label, Panel_Judul_Strip, Panel_Judul_1Baris) {
  m_main <- hasil_main[[Kode]]
  m_excl <- fit_dlnm_universal(df_dki,         Kolom, pol_var = POL_TERPILIH, mode_covid = "excl_na", p5_global_ref = P5_GLOBAL, p95_global_ref = P95_GLOBAL)
  m_pre  <- fit_dlnm_universal(df_pre_mar2020, Kolom, pol_var = POL_TERPILIH, mode_covid = "none",    p5_global_ref = P5_GLOBAL, p95_global_ref = P95_GLOBAL)
  m_post <- fit_dlnm_universal(df_post_des22,  Kolom, pol_var = POL_TERPILIH, mode_covid = "none",    p5_global_ref = P5_GLOBAL, p95_global_ref = P95_GLOBAL)

  bind_rows(
    m_main$summary_df %>% mutate(Spesifikasi = "Model Utama (2014\u20132025)"),
    m_excl$summary_df %>% mutate(Spesifikasi = "Eksklusi COVID-19 (2 Mar 2020\u201330 Des 2022)"),
    m_pre$summary_df  %>% mutate(Spesifikasi = "Prapandemi (2014\u20131 Mar 2020)"),
    m_post$summary_df %>% mutate(Spesifikasi = "Pascapandemi (31 Des 2022\u20132025)")
  ) %>% mutate(Outcome = Label, .before = 1)
})

# Deviance Residual ACF/PACF Diagnostic Figure (Appendix 8.1 - Fixed Panel_Judul_Strip)
ekstrak_acf_pacf <- function(r_vec, label_panel, lag_max = 28) {
  ci_95 <- qnorm(0.975) / sqrt(length(r_vec))
  a_obj <- acf(r_vec,  lag.max = lag_max, plot = FALSE)
  p_obj <- pacf(r_vec, lag.max = lag_max, plot = FALSE)
  bind_rows(
    tibble(Lag = as.integer(a_obj$lag[-1, 1, 1]), Nilai = as.numeric(a_obj$acf[-1, 1, 1]), Tipe = "ACF"),
    tibble(Lag = as.integer(p_obj$lag[, 1, 1]),   Nilai = as.numeric(p_obj$acf[, 1, 1]),   Tipe = "PACF")
  ) %>% mutate(Outcome = label_panel, CI_Batas = ci_95, Signifikan = abs(Nilai) > ci_95)
}

df_acf_4out <- purrr::pmap_dfr(daftar_outcome, function(Kode, Kolom, Label, Panel_Judul_Strip, Panel_Judul_1Baris) {
  ekstrak_acf_pacf(hasil_main[[Kode]]$r_dev, Panel_Judul_Strip, lag_max = 28)
}) %>%
  mutate(
    Outcome = factor(Outcome, levels = daftar_outcome$Panel_Judul_Strip),
    Tipe    = factor(Tipe, levels = c("ACF", "PACF"))
  )

p_lamp_8_1 <- ggplot(df_acf_4out, aes(x = Lag, y = Nilai)) +
  geom_hline(yintercept = 0, color = "grey35", linewidth = 0.45) +
  geom_hline(aes(yintercept =  CI_Batas), linetype = "dashed", color = WARNA_P5, linewidth = 0.55) +
  geom_hline(aes(yintercept = -CI_Batas), linetype = "dashed", color = WARNA_P5, linewidth = 0.55) +
  geom_segment(aes(xend = Lag, y = 0, yend = Nilai, color = Signifikan), linewidth = 0.72) +
  geom_point(aes(color = Signifikan), size = 1.5) +
  facet_grid(Outcome ~ Tipe, scales = "free_y") +
  scale_color_manual(
    values = c("FALSE" = WARNA_NETRAL, "TRUE" = WARNA_P95),
    labels = c("FALSE" = "Dalam batas 95% CI", "TRUE" = "Melampaui batas 95% CI"),
    name   = "Status Autokorelasi:"
  ) +
  scale_x_continuous(breaks = c(1, 5, 10, 14, 21, 28)) +
  labs(x = "Lag (Hari)", y = "Koefisien Autokorelasi") +
  theme_bw(base_size = 10.5) +
  theme(strip.background = element_rect(fill = "grey94"),
        strip.text = element_text(face = "bold", size = 8.5),
        legend.position = "bottom", panel.grid.minor = element_blank())

ggsave(file.path(DIR_OUT_SENS, "Gambar_Lampiran_8_1_ACF_PACF_4Outcome.png"),
       p_lamp_8_1, width = 12, height = 10.5, dpi = 350, bg = "white")

# Rubin's Rules Hybrid Meteorology Uncertainty Propagation (Fixed: NO2_dki + StrokeA_total)
tab_rubin <- NULL
PATH_HYB_FULL <- file.path(DIR_PROC, "dataset_hybrid_full_2014_2025.csv")
if (file.exists(PATH_HYB_FULL)) {
  cat("[Module 8D] Running Rubin's Rules hybrid uncertainty propagation (M = 200)...\n")
  df_hyb_5 <- readr::read_csv(PATH_HYB_FULL, show_col_types = FALSE) %>%
    filter(nama_stasiun %in% STATIONS_STD, Tanggal >= TGL_AWAL, Tanggal <= TGL_AKHIR)

  prep_mc <- function(v) {
    w_val <- df_hyb_5 %>% select(Tanggal, nama_stasiun, val = all_of(paste0(v, "_hybrid"))) %>%
      pivot_wider(names_from = nama_stasiun, values_from = val) %>% arrange(Tanggal)
    w_flg <- df_hyb_5 %>% select(Tanggal, nama_stasiun, flg = all_of(paste0(v, "_flag"))) %>%
      pivot_wider(names_from = nama_stasiun, values_from = flg) %>% arrange(Tanggal)
    stns  <- setdiff(names(w_val), "Tanggal")
    rmse_s <- vapply(stns, function(s) {
      d_s <- df_hyb_5 %>% filter(nama_stasiun == s)
      o <- d_s[[paste0(v, "_obs")]]; c_v <- d_s[[paste0(v, "_cor")]]
      ok <- is.finite(o) & is.finite(c_v)
      if (sum(ok) < 30) 0.5 else sqrt(mean((c_v[ok] - o[ok])^2))
    }, numeric(1))
    M_imp <- as.matrix(w_flg[, stns]) != "OBS_BMKG"; M_imp[is.na(M_imp)] <- TRUE
    list(M_val = as.matrix(w_val[, stns]), M_imp = M_imp, rmse_s = rmse_s)
  }

  p_t <- prep_mc("TAVE"); p_rh <- prep_mc("RH"); p_ws <- prep_mc("WSMEAN")
  M_SIM <- 200L
  pert <- function(obj, lo = -Inf, hi = Inf) {
    M <- obj$M_val
    for (j in seq_len(ncol(M))) {
      ix <- which(obj$M_imp[, j])
      if (length(ix) > 0) M[ix, j] <- M[ix, j] + rnorm(length(ix), 0, obj$rmse_s[j])
    }
    rowMeans(pmin(pmax(M, lo), hi), na.rm = TRUE)
  }

  sim_store <- setNames(lapply(daftar_outcome$Kode, function(k) vector("list", M_SIM)), daftar_outcome$Kode)
  for (m in seq_len(M_SIM)) {
    d_m <- df_dki
    d_m$Tmean_dki     <- pert(p_t)
    d_m$RH_dki        <- pert(p_rh, 0, 100)
    d_m$WindSpeed_dki <- pert(p_ws, 0, Inf)
    for (r_i in seq_len(nrow(daftar_outcome))) {
      kd <- daftar_outcome$Kode[r_i]; kl <- daftar_outcome$Kolom[r_i]
      sim_store[[kd]][[m]] <- fit_dlnm_universal(
        d_m, kl, pol_var = POL_TERPILIH, mode_covid = "binary",
        cen_override = hasil_main[[kd]]$mmt, p5_global_ref = P5_GLOBAL, p95_global_ref = P95_GLOBAL
      )
    }
  }

  tab_rubin <- purrr::pmap_dfr(daftar_outcome, function(Kode, Kolom, Label, Panel_Judul_Strip, Panel_Judul_1Baris) {
    b <- hasil_main[[Kode]]; sl <- sim_store[[Kode]]
    comb <- function(field) {
      th <- vapply(sl, function(x) x[[field]]$log_rr, numeric(1))
      se <- vapply(sl, function(x) x[[field]]$se,     numeric(1))
      W  <- mean(se^2, na.rm = TRUE); B <- var(th, na.rm = TRUE)
      Tot <- W + (1 + 1 / M_SIM) * B
      list(
        lbl = sprintf("%.3f (%.3f\u2013%.3f)", exp(mean(th)), exp(mean(th) - 1.96 * sqrt(Tot)), exp(mean(th) + 1.96 * sqrt(Tot))),
        fmi = round(100 * ((1 + 1 / M_SIM) * B) / Tot, 2)
      )
    }
    c5 <- comb("r5"); c95 <- comb("r95")
    tibble(
      Outcome = Label, MMT_C = round(b$mmt, 2),
      RR_P5_Main = b$r5$lbl, RR_P5_Rubin = c5$lbl, FMI_P5_pct = c5$fmi,
      RR_P95_Main = b$r95$lbl, RR_P95_Rubin = c95$lbl, FMI_P95_pct = c95$fmi
    )
  })
}

# Export all tables to Excel
out_sheets <- list(
  Table_5_1_Univariate   = tab_5_1,
  Normality_Lilliefors   = tab_norm,
  Spearman_Matrix        = as.data.frame(round(mat_spearman, 3)) %>% rownames_to_column("Variabel"),
  QAIC_Single_Pollutant  = tab_qaic_pol,
  Concurvity_LOO         = tab_concurvity,
  Table_5_11_Main_DLNM   = tab_5_11,
  Table_5_12_Lag_Windows = tab_5_12,
  Table_5_13_Subgroups   = tab_5_13,
  Table_5_15_Sensitivity = tab_5_15_sens,
  Appendix_8_COVID_Sens  = tab_covid_4out
)
if (!is.null(tab_5_14))  out_sheets$Table_5_14_AF_AN     <- tab_5_14
if (!is.null(tab_rubin)) out_sheets$Rubin_Hybrid_MC_DLNM <- tab_rubin

openxlsx::write.xlsx(out_sheets, file.path(DIR_OUT_DLNM, "02_DLNM_Main_and_Sensitivity_Results.xlsx"), overwrite = TRUE)
cat("\u2713 PIPELINE 02 COMPLETE -> output/02_dlnm_main/ & output/03_sensitivity_covid_acf/\n")
