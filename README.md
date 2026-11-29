# jakarta-temp-cvd-dlnm
Reproducible R code for daily temperature and cardiovascular mortality DLNM analysis in DKI Jakarta (2014–2025)

# Short-Term Association Between Daily Ambient Temperature and Cardiovascular Disease Mortality in DKI Jakarta (2014–2025): An Ecological Time-Series DLNM Study

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![R](https://img.shields.io/badge/R-%E2%89%A5%204.4.0-276DC3.svg)](https://www.r-project.org/)

Reproducible R code repository accompanying the undergraduate thesis (*Skripsi*) at the **Department of Epidemiology, Faculty of Public Health, Universitas Indonesia (FKM UI)**:

> **Dhaifullah Abyan Fadhil Ar Rasyid** (2026). *Hubungan Suhu Harian terhadap Mortalitas Penyakit Kardiovaskular di DKI Jakarta Tahun 2014–2025: Studi Ekologi Time Series* [The Relationship Between Daily Temperature and Cardiovascular Disease Mortality in DKI Jakarta, 2014–2025: An Ecological Time-Series Study]. Supervised by Rizka Maulida, S.K.M., M.H.Sc., Ph.D.

---

## 1. Study Overview & Modeling Specification

This study investigates nonlinear exposure–lag–response relationships, attributable mortality burdens, and demographic effect modification of daily mean temperature on cardiovascular disease (CVD) mortality across the five administrative municipalities of DKI Jakarta over 12 years (**1 January 2014 – 31 December 2025**, $N = 4,383$ days; $167,106$ CVD deaths).

| Component | Specification |
| :--- | :--- |
| **Design** | Ecological daily time-series study (reported following STROBE & RECORD checklists) |
| **Outcomes (ICD-10)** | Aggregate CVD (`I10–I79`, excluding `I26–I28`); Ischemic Heart Disease (`I20–I25`); Heart Failure (`I50`); Acute Stroke (`I60–I64`) |
| **Meteorology Reconstruction** | 6-tier WMO DQA + Nonparametric Quantile Mapping (`QM_QUANT`; Linear Scaling for rainfall) validated via 12-fold Leave-One-Year-Out (LOYO) CV + tiered gap-filling ($\le 3$ d linear interpolation; $>3$ d ERA5/ERA5-Land-QM; direct ERA5-QM for rainfall) |
| **Primary Statistical Model** | Quasi-Poisson GLM with Distributed Lag Nonlinear Model (`dlnm`):<br>`log(E[Y_t]) = α + cb(Tmean, t, L=21) + ns(NO2, 3) + ns(RH, 3) + ns(WindSpeed, 3) + ns(time, 8 df/yr) + DOW + Holiday + COVID19` |
| **Cross-Basis (`cb`)** | Exposure: natural cubic spline (`ns`) with internal knots at P10, P75, P90 (4 df).<br>Lag: `ns` over 0–21 days with 3 log-spaced internal knots via `logknots(21, 3)` (at lags 2.14, 4.58, and 9.81 days; 5 df including intercept) |
| **Reference & Contrasts** | Minimum Mortality Temperature (MMT) searched within P5–P95; Relative Risks (RRs) evaluated at P5 (26.5 °C) and P95 (29.7 °C) across lags 0, 0–3, 0–7, 0–14, and 0–21 days |
| **Attributable Burden** | Backward perspective `AF` and `AN` (Gasparrini & Leone, 2014) decomposed into 4 temperature zones (`≤P5`, `>P5 to <MMT`, `MMT to <P95`, `≥P95`) with 5,000 Monte Carlo simulations for 95% eCI |
| **Diagnostics & Sensitivity** | QAIC single-pollutant selection, canonical concurvity, deviance residual ACF/PACF & Ljung-Box tests, exposure metrics (`Tmax`, `Tmin`), lag windows (14/28 d), seasonal df (6/10/12 df/yr), and COVID-19 subperiods (exclusion, pre-pandemic, post-pandemic) |

---

## 2. Repository Structure

```text
├── R/
│   ├── 00_config_and_helpers.R         # Global configuration, relative paths, palettes, helper functions
│   └── attrdl.R                        # Attributable risk function (Gasparrini & Leone, 2014)
├── scripts/
│   ├── 01_meteo_hybrid_pipeline.R      # Bias correction (LOYO QM/LS), tiered gap-filling, & uncertainty quantification
│   ├── 02_dlnm_cvd_analysis_pipeline.R # Data integration, descriptive/Spearman, QAIC, DLNM, AF/AN, subgroups, & COVID-19 sensitivity
│   └── run_all.R                       # Master execution script
├── data/
│   ├── README_DATA_ACCESS.md           # Official data request instructions & ethical restrictions
│   └── synthetic_example_dki.csv       # Synthetic dataset for code testing only
├── CITATION.cff                        # Machine-readable citation metadata
└── LICENSE                             # MIT License
