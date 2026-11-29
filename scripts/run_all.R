# ==============================================================================
# scripts/run_all.R
# Master Runner for Reproducible Reproduction or Synthetic Smoke Test
# ==============================================================================

source(here::here("R", "00_config_and_helpers.R"))

# Default to DEMO_MODE = TRUE automatically if restricted raw data are absent
if (!exists("DEMO_MODE")) {
  raw_present <- file.exists(file.path(DIR_RAW, "Data_BMKG_2014-2025.csv")) &&
                 file.exists(file.path(DIR_RAW, "Data_Kematian_CVD_2014-2025.xlsx"))
  DEMO_MODE <- !raw_present
}

if (isTRUE(DEMO_MODE)) {
  message("[run_all] Running in DEMO_MODE = TRUE (synthetic smoke test).")
  source(here::here("scripts", "02_dlnm_cvd_analysis_pipeline.R"))
} else {
  message("[run_all] Running FULL 2014-2025 thesis pipeline (DEMO_MODE = FALSE).")
  source(here::here("scripts", "01_meteo_hybrid_pipeline.R"))
  source(here::here("scripts", "02_dlnm_cvd_analysis_pipeline.R"))
}
