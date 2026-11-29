# Data Access & Input File Schema

Because mortality surveillance records and station-level environmental time series are governed by institutional agreements and ethical approval (**FKM UI Ethics Committee No. `Ket-613/UN2.F10.ETK/PPM.00.02/2026`**), raw files are excluded via `.gitignore`.

To reproduce the complete 2014–2025 analysis locally, place the authorized datasets into `data/raw/` with the exact filenames and column structures below.

---

## 1. Restricted Institutional Datasets (`data/raw/`)

### A. Daily CVD Mortality (`data/raw/Data_Kematian_CVD_2014-2025.xlsx`)
* **Source:** Dinas Kesehatan Provinsi DKI Jakarta (formal research permit required).
* **Sheet name:** `Data_CVD_2014_2025`
* **Required columns:**
  * `Tgl_Kematian` (Date: `YYYY-MM-DD`)
  * `Kode_ICD` (Character: ICD-10 underlying cause code, e.g., `I21`, `I50`, `I63`)
  * `JK` (Character: `L`/`Laki-laki` or `P`/`Perempuan`)
  * `Umur` (Numeric: age in years)
  * `Wilayah` (Character: administrative city name across 5 mainland DKI Jakarta municipalities)

### B. In-Situ Meteorology (`data/raw/Data_BMKG_2014-2025.csv`)
* **Source:** Badan Meteorologi, Klimatologi, dan Geofisika (BMKG) — 5 reference stations (`Kemayoran`, `Tj. Priok`, `Soetta`, `Pondok Betung`, `Halim`), after 6-tier WMO DQA.
* **Required columns:** `nama_stasiun`, `Tanggal`, `TAVE`, `TMAX`, `TMIN`, `RH`, `WSMEAN`, `RRR`.

### C. Climate Reanalysis (`data/raw/data_era5_lengkap_5stasiun_2014_2025.csv`)
* **Source:** Openly downloadable from Copernicus Climate Data Store (CDS) API:
  * **ERA5-Land** (0.1° × 0.1°): Kemayoran, Soekarno-Hatta, Halim Perdanakusuma, Pondok Betung.
  * **ERA5** (0.25° × 0.25°): Tanjung Priok (coastal grid coverage).
* **Required columns:** `nama_stasiun`, `Tanggal`, `Tmean` (or `TAVE`), `Tmax` (or `TMAX`), `Tmin` (or `TMIN`), `RH_pct` (or `RH`), `WS_ms` (or `WSMEAN`), `tp_mm_day` (or `RRR`).

### D. Air Pollutants (`data/raw/Data_DLH_Raw/` & `DLH_2024_Gabungan.xlsx` & `DLH_2025_Gabungan.xlsx`)
* **Source:** Dinas Lingkungan Hidup (DLH) Provinsi DKI Jakarta — 5 reference SPKU stations (`DKI 1 Bundaran HI`, `DKI 2 Kelapa Gading`, `DKI 3 Jagakarsa`, `DKI 4 Lubang Buaya`, `DKI 5 Kebon Jeruk`).
* **Folder layout:**
  * `data/raw/Data_DLH_Raw/Jkt1/` ... `Jkt5/` (annual Excel files, 2014–2023)
  * `data/raw/DLH_2024_Gabungan.xlsx` (multi-sheet 2024)
  * `data/raw/DLH_2025_Gabungan.xlsx` (multi-sheet 2025)
* **Variables & units:** `PM2.5` (µg/m³, available from Nov 2018), `PM10` (µg/m³), `SO2` (µg/m³), `CO` (mg/m³), `O3` (µg/m³), `NO2` (µg/m³).

---

## 2. Synthetic Smoke-Test Dataset (`data/synthetic_example_dki.csv`)

Included directly in this repository (`731` synthetic daily observations spanning `2023-01-01` to `2024-12-31`). Values are purely simulated from parametric statistical distributions to match DKI Jakarta's column schema so reviewers can test the DLNM estimation, MMT extraction, lag-response curves, and sensitivity diagnostics without restricted data. **Do not use `synthetic_example_dki.csv` for scientific inference.**
