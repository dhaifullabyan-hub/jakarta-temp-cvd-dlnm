# Short-Term Association Between Daily Ambient Temperature and Cardiovascular Disease Mortality in DKI Jakarta (2014–2025): An Ecological Time-Series DLNM Study

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![R](https://img.shields.io/badge/R-%E2%89%A5%204.4.0-276DC3.svg)](https://www.r-project.org/)

Reproducible R code repository accompanying the undergraduate thesis (*Skripsi*) at the **Department of Epidemiology, Faculty of Public Health, Universitas Indonesia (FKM UI)**:

> **Dhaifullah Abyan Fadhil Ar Rasyid** (2026). *Hubungan Suhu Harian terhadap Mortalitas Penyakit Kardiovaskular di DKI Jakarta Tahun 2014–2025: Studi Ekologi Time Series* [The Relationship Between Daily Temperature and Cardiovascular Disease Mortality in DKI Jakarta, 2014–2025: An Ecological Time-Series Study]. Supervised by Rizka Maulida, S.K.M., M.H.Sc., Ph.D.

---

## 1. Study Overview & Modeling Specification

This study evaluates nonlinear exposure–lag–response associations, attributable mortality burdens, and demographic effect modification of daily mean ambient temperature on cardiovascular disease (CVD) mortality across the five administrative municipalities of DKI Jakarta over 12 years (**1 January 2014 – 31 December 2025**, *N* = 4,383 days; 167,106 CVD deaths).

| Component | Specification |
| :--- | :--- |
| **Study Design** | Ecological daily time-series study (reported following STROBE and RECORD checklists) |
| **Outcomes (ICD-10)** | Aggregate CVD (`I10–I79`, excluding `I26–I28`); Ischemic Heart Disease (`I20–I25`); Heart Failure (`I50`); Acute Stroke (`I60–I64`) |
| **Hybrid Meteorology** | 6-tier WMO DQA + Nonparametric Quantile Mapping (`QM_QUANT`; Linear Scaling for rainfall) validated via 12-fold Leave-One-Year-Out (LOYO) CV + tiered gap-filling (<= 3 days linear interpolation; > 3 days ERA5/ERA5-Land-QM; direct ERA5-QM for rainfall) |
| **Primary DLNM Formula** | `log(E[Y_t]) = alpha + cb(Tmean, t, L=21) + ns(NO2, 3) + ns(RH, 3) + ns(WindSpeed, 3) + ns(time, 8 df/yr) + DOW + Holiday + COVID19` |
| **Cross-Basis (`cb`)** | Exposure: natural cubic spline (`ns`) with internal knots at P10, P75, P90 (4 df).<br>Lag: `ns` over 0–21 days with 3 log-spaced internal knots via `logknots(21, 3)` (at lags 2.14, 4.58, and 9.81 days; 5 df including intercept; 20 total cross-basis parameters) |
| **Reference & Contrasts** | Minimum Mortality Temperature (MMT) searched within P5–P95; Relative Risks (RRs) evaluated at P5 (26.5 °C) and P95 (29.7 °C) across lags 0, 0–3, 0–7, 0–14, and 0–21 days |
| **Attributable Burden** | Backward perspective `AF` and `AN` (Gasparrini & Leone, 2014) partitioned into 4 zones (`<=P5`, `>P5 to <MMT`, `MMT to <P95`, `>=P95`) with 5,000 Monte Carlo simulations for 95% eCI |
| **Diagnostics & Sensitivity** | QAIC single-pollutant selection, canonical concurvity, deviance residual ACF/PACF & Ljung-Box tests, exposure indicators (`Tmax`, `Tmin`), lag windows (14/28 d), seasonal df (6/10/12 df/yr), COVID-19 subperiods (exclusion, pre-pandemic, post-pandemic), and Rubin's Rules hybrid uncertainty propagation |

---

## 2. Repository Structure

```text
jakarta-temp-cvd-dlnm/
├── README.md                              # Main documentation
├── LICENSE                                # MIT License (code only)
├── CITATION.cff                           # Machine-readable citation metadata
├── .gitignore                             # Blocks restricted raw data & heavy outputs
├── jakarta-temp-cvd-dlnm.Rproj            # RStudio Project (replaces setwd())
├── R/
│   ├── 00_config_and_helpers.R            # Relative paths, global constants, reusable functions
│   └── README_ATTRDL.md                   # Instructions to place Gasparrini & Leone (2014) attrdl.R
├── scripts/
│   ├── 01_meteo_hybrid_pipeline.R         # Bias correction (LOYO QM/LS) + tiered gap-filling + uncertainty
│   ├── 02_dlnm_cvd_analysis_pipeline.R    # Data integration, descriptive/Spearman, QAIC, DLNM, AF/AN, subgroups, & COVID-19 sensitivity
│   └── run_all.R                          # Master runner (supports full reproduction & synthetic demo mode)
├── data/
│   ├── README_DATA_ACCESS.md              # Formal data request procedures & file schemas
│   └── synthetic_example_dki.csv          # Synthetic 2-year daily dataset for code verification
└── output/
    └── .gitkeep                           # Output directory for generated tables & figures
```

---

## 3. Data Availability & Ethical Governance

**Raw health and station-level environmental datasets are NOT stored in this repository** due to institutional data-sharing agreements and ethical clearance requirements (**Ethics Committee of the Faculty of Public Health, Universitas Indonesia — No. `Ket-613/UN2.F10.ETK/PPM.00.02/2026`**).

* **Daily CVD Mortality (2014–2025):** Restricted administrative surveillance records obtainable via formal request to *Dinas Kesehatan Provinsi DKI Jakarta*.
* **In-situ Meteorology (5 BMKG stations):** Obtainable via formal request to *Badan Meteorologi, Klimatologi, dan Geofisika (BMKG)*.
* **Air Pollutants (5 SPKU stations):** Obtainable via formal request to *Dinas Lingkungan Hidup (DLH) Provinsi DKI Jakarta*.
* **Climate Reanalysis (ERA5 & ERA5-Land):** Openly accessible via the Copernicus Climate Data Store (CDS) API.

See [`data/README_DATA_ACCESS.md`](data/README_DATA_ACCESS.md) for exact variable schemas and folder placement required to reproduce the full pipeline. A synthetic toy dataset (`data/synthetic_example_dki.csv`) is provided solely to verify code execution.

---

## 4. Software Requirements & Reproduction Steps

Analyses were executed in **R (version 4.6.1)** using the following packages:

```r
install.packages(c(
  "here", "tidyverse", "lubridate", "zoo", "qmap", "nortest",
  "dlnm", "splines", "tsModel", "MASS", "readxl", "openxlsx",
  "janitor", "patchwork", "cowplot", "scales", "viridis"
))
```

### Quick Verification Using Synthetic Data (No Restricted Data Required)
1. Clone this repository and open `jakarta-temp-cvd-dlnm.Rproj` in RStudio.
2. Run the smoke test on the synthetic dataset:
   ```r
   DEMO_MODE <- TRUE
   source("scripts/run_all.R")
   ```

### Full Thesis Reproduction (With Restricted Data)
1. Place `attrdl.R` from Gasparrini & Leone (2014) into `R/attrdl.R` (see `R/README_ATTRDL.md`).
2. Place institutional datasets into `data/raw/` following `data/README_DATA_ACCESS.md`.
3. Run the complete pipeline sequentially:
   ```r
   DEMO_MODE <- FALSE
   source("scripts/run_all.R")
   ```

---

## 5. Attribution & References

* The `attrdl()` attributable risk implementation follows **Gasparrini & Leone (2014)**, *BMC Medical Research Methodology* 14:55 (<https://github.com/gasparrini/2014_gasparrini_BMCmrm_Rcodedata>).
* Cross-basis parameterization follows **Gasparrini et al. (2015)**, *The Lancet* 386:369–375 and **Tobías et al. (2021)**, *Epidemiology* 32:838–846.

## 6. Contact

**Dhaifullah Abyan Fadhil Ar Rasyid**  
Department of Epidemiology, Faculty of Public Health, Universitas Indonesia (FKM UI)
