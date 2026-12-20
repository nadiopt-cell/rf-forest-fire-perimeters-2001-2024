# 30-Meter Forest Fire Dataset for European Russia and the Urals (2001–2024, v6_final)

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![Zenodo DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25442790.svg)](https://doi.org/10.5281/zenodo.25442790)

## Overview

`fires_rf_forest_2001_2024_v6_final.gpkg` is a 24-year (2001–2024), 30-meter resolution vector dataset of forest fire perimeters across European Russia and the Urals (`lon: 28.00°–66.05° E`, `lat: 50.00°–69.87° N`). Derived from the GABAM 30 m burned-area baseline and filtered to forest cover (`Hansen GFC tree cover >= 20%`), the dataset bridges the gap between coarse global burned-area products with dates (250–500 m) and high-resolution 30 m perimeters lacking validated fire dates.

Every polygon is assigned an explicit dating tier (`date_tier`) and source (`date_src`) through a transparent multi-sensor dating cascade, with full cross-validation against single-episode active-fire detections.

### Key Summary Statistics (`v6_final`)

| Metric | Polygons | Area (ha) | Area (M ha) | Share |
| :--- | ---: | ---: | ---: | ---: |
| **Total dataset (2001–2024)** | **440,470** | **29,288,435.8** | **29.288** | **100.00%** |
| Valid non-carry-over (`Tier 0–4`) | 403,099 | 27,527,566.8 | 27.528 | 93.99% of total |
| **Dated (`Tier 1–4`)** | **206,218** | **21,615,906.9** | **21.616** | **78.52% non-CO** (73.80% total) |
| Undated (`Tier 0`: `undated` + `pre_season_NBR`) | 196,881 | 5,911,659.9 | 5.912 | 21.48% non-CO (20.18% total) |
| Carry-over artifacts (`Tier -1`) | 37,371 | 1,760,869.0 | 1.761 | 6.01% of total |

---

## Dating Cascade & Coverage Breakdown

To maximize temporal coverage while preserving full methodological transparency, `v6_final` applies a hierarchical 4-tier dating cascade to all non-carry-over polygons (`Tier -1` carry-over artifacts from the previous fire season are flagged and excluded from dating):

1. **Tier 1 (Active Fire Thermal Detections):** Direct in-polygon intersections with NASA FIRMS high/nominal confidence detections (`MODIS`, `VIIRS`, `MODIS+VIIRS`), followed by low-confidence detections (`FIRMS_low_conf`: MODIS confidence < 30%, VIIRS `'l'`).
2. **Tier 2 (Global Burned-Area Products):** `MCD64A1` (500 m, 2001–2024), `ESA FireCCI51` (250 m, 2001–2020), and `ESA FireCCIS311` (300 m, Sentinel-3 SYN + VIIRS, 2021–2024).
3. **Tier 3 (Optical NBR Change Detection):** Pre/post-fire Normalized Burn Ratio drop from Landsat (`Landsat_NBR`) and combined Landsat/Sentinel-2 (`Landsat_S2_NBR`) time series.
4. **Tier 4 (Spatial Inheritance):** Date inherited from the nearest single-episode `Tier 1` polygon (`multi_epis = 0`) within 500 m (`spatial_inherit_500m`).

### Breakdown by `date_tier` and `date_src`

| `date_tier` | `date_src` | Polygons | Area (k ha) | % of non-CO | % of Total |
| :---: | :--- | ---: | ---: | ---: | ---: |
| **1** | `MODIS` (high/nom) | 106,236 | 16,434.07 | 59.70% | 56.11% |
| **1** | `MODIS+VIIRS` (high/nom) | 35,205 | 2,941.12 | 10.68% | 10.04% |
| **1** | `VIIRS` (high/nom) | 22,898 | 619.78 | 2.25% | 2.12% |
| **1** | `FIRMS_low_conf` | 130 | 18.21 | 0.07% | 0.06% |
| *Subtotal* | ***Tier 1 (Total)*** | ***164,469*** | ***20,013.18*** | ***72.70%*** | ***68.33%*** |
| **2** | `MCD64A1` (500 m) | 2,287 | 175.44 | 0.64% | 0.60% |
| **2** | `FireCCI51` (250 m, 2001–2020) | 3,530 | 135.86 | 0.49% | 0.46% |
| **2** | `FireCCIS311` (300 m, 2021–2024) | 203 | 2.70 | 0.01% | 0.01% |
| *Subtotal* | ***Tier 2 (Total)*** | ***6,020*** | ***314.00*** | ***1.14%*** | ***1.07%*** |
| **3** | `Landsat_NBR` | 12,295 | 351.36 | 1.28% | 1.20% |
| **3** | `Landsat_S2_NBR` | 4,664 | 57.85 | 0.21% | 0.20% |
| *Subtotal* | ***Tier 3 (Total)*** | ***16,959*** | ***409.21*** | ***1.49%*** | ***1.40%*** |
| **4** | `spatial_inherit_500m` | 18,770 | 879.52 | 3.20% | 3.00% |
| **0** | `undated` | 182,194 | 5,402.67 | 19.63% | 18.45% |
| **0** | `pre_season_NBR` | 14,687 | 508.99 | 1.85% | 1.74% |
| *Subtotal* | ***Tier 0 (Undated Total)*** | ***196,881*** | ***5,911.66*** | ***21.48%*** | ***20.18%*** |
| **-1** | `carry_over` | 37,371 | 1,760.87 | — | 6.01% |

---

## Cross-Validation & Empirical Accuracy Ranking

Every dating source was cross-validated against a unified reference set of single-episode `Tier 1` polygons (`multi_epis = 0`). The table below ranks all sources from highest to lowest empirical accuracy:

| Accuracy Rank | Source (`date_src`) | `date_tier` | Median \|Err\| | MAE (days) | Within ±1d | Within ±3d | Within ±7d | Within ±14d |
| :---: | :--- | :---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **1** | FIRMS high/nom *(VIIRS vs MODIS)* | 1 | 0.0 d | **1.35** | 81.6% | 88.6% | 93.8% | 99.3% |
| **2** | Spatial inheritance `≤ 500 m` | 4 | 0.0 d | **2.77** | 82.3% | 88.1% | 93.0% | 97.4% |
| **3** | ESA FireCCIS311 *(300 m, 2021–2024)* | 2 | 2.0 d | **3.59** | 41.7% | 72.0% | 90.7% | 97.1% |
| **4** | FIRMS low-conf *(MODIS < 30, VIIRS `l`)* | 1 | 1.0 d | **5.32** | 65.6% | 79.6% | 87.9% | 94.5% |
| **5** | ESA FireCCI51 *(250 m, 2001–2020)* | 2 | 4.0 d | **7.33** | 26.1% | 49.1% | 76.1% | 92.9% |
| **6** | MCD64A1 *(500 m, 2001–2024)* | 2 | 4.0 d | **8.57** | 29.9% | 49.6% | 67.8% | 83.6% |
| **7** | Optical NBR *(Landsat / Sentinel-2)* | 3 | 7.0 d | **17.40** | — | — | 55.0% *(±8d)* | 78.3% *(±16d)* |

> **Note on Cascade Hierarchy vs. Empirical Accuracy:** Although spatial inheritance (`Tier 4`, `MAE = 2.77 d`) outperforms `Tier 2` and `Tier 3` empirically, the assembly cascade preserves physical priority for direct in-polygon detections (`Tier 1 → Tier 2 → Tier 3 → Tier 4`) so that indirect estimates never overwrite direct satellite observations. Users can easily re-prioritize or filter by `date_tier` and `date_src`.

---

## Temporal & Fire-Size Gradients

### 1. Temporal Gradient (Sensor Epochs)

Dating completeness decreases with archive depth, reflecting the historical evolution of Earth observation constellations:

| Sensor Epoch | Non-CO Area (M ha) | Dated Area (M ha) | Dated (%) | Undated `Tier 0` (M ha) | Share of All `Tier 0` |
| :--- | ---: | ---: | ---: | ---: | ---: |
| **2001–2013** *(MODIS 1 km + Landsat-7 SLC-off)* | 23.291 | 18.112 | **77.76%** | 5.180 | **87.6%** |
| **2014–2024** *(VIIRS 375 m + Sentinel-2 + FireCCIS311)* | 4.236 | 3.504 | **82.73%** | 0.732 | **12.4%** |

Nearly **88%** of all remaining undated area (`5.18 M ha`) originates from 2001–2013, when 1 km MODIS footprints and 16-day cloud-gapped Landsat-7 SLC-off imagery frequently missed small or sub-canopy surface fires. In major modern fire years (e.g., 2019, 2021), dating coverage reaches **88.7%–90.7%**. Conversely, in exceptionally low-fire years (e.g., 2024, `49.3 k ha` non-CO, `62.8%` dated), even 2–4 large unconfirmed optical mimics in the GABAM baseline (such as spring flooding or windthrow) can noticeably reduce the annual percentage.

### 2. Fire-Size Gradient (Non-Carry-Over Polygons)

| Fire Size Class | Polygons | Total Area (k ha) | Dated Area (k ha) | Dated (%) |
| :--- | ---: | ---: | ---: | ---: |
| **1–10 ha** | 198,941 | 832.2 | 393.5 | **47.3%** |
| **10–50 ha** | 127,880 | 2,987.4 | 1,557.6 | **52.1%** |
| **50–200 ha** | 56,761 | 5,359.8 | 3,181.2 | **59.4%** |
| **> 200 ha** | 19,517 | 18,348.3 | 16,483.7 | **89.8%** |

Nearly **90%** of all large forest fire area (`> 200 ha`) is dated, confirming that the remaining undated fraction (`21.48%`) is overwhelmingly concentrated in small-to-medium, early-epoch, or sub-canopy fires.

---

## Recommended Filtering & Potential Applications

* **Strict meteorological / daily fire-weather linkage:** Filter `date_tier == 1` (or `date_tier IN (1, 4)` for `MAE < 3 days`).
* **Carbon emissions, biomass loss & official statistics verification:** Filter `date_tier >= 1` to maximize area completeness while automatically excluding unconfirmed optical mimics (`Tier 0`) and `carry_over` artifacts (`Tier -1`).
* **Post-fire vegetation recovery (NDVI/NDMI chronosequences):** Use `start_doy` / `start_date` to distinguish spring surface fires from summer crown fires across a 24-year window.
* **Machine learning benchmarks:** Clean, tier-labeled 30 m perimeters suitable for training and validating burned-area segmentation models on Landsat and Sentinel-2 imagery.

---

## Data Availability

The dataset is hosted on Zenodo under **CC BY 4.0**:

- **This version (v6.0, `v6_final`):** https://doi.org/10.5281/zenodo.25442790
- **Concept DOI (always resolves to the latest version):** https://doi.org/10.5281/zenodo.25337578

Version history: **v6.0 (`v6_final`, 2026-12-20)** — current release; v5.0 (`v5_final`, 2026-12-19) and v4.0 (`v4_final`, 2026-12-17) — archived previous releases.

Data files are not stored in this repository (see `.gitignore`):

* `fires_rf_forest_2001_2024_v6_final.gpkg` — Unified master GeoPackage (`2.61 GB`, 440,470 polygons, layer `fires_rf_forest_2001_2024_v6_final`, 36 attribute fields + geometry, WGS 84 / `EPSG:4326`).
* `summary_2001_2024_v6_final.csv` — Annual summary statistics (2001–2024 plus a `TOTAL` row): per-year polygon counts and areas for every dating tier and source, dating percentages, and area / forest-cover summaries.

## Reproducible Pipeline (this repository)

Reproducible Python & Google Earth Engine (GEE) pipeline used to construct, cross-validate, and visualize the 24-year (2001-2024) 30 m forest fire perimeter dataset.

```text
rf-forest-fire-perimeters-2001-2024/
├── README.md
├── LICENSE                           # MIT License (code)
├── .gitignore                        # Excludes data (.gpkg, .zip, .csv, ...)
├── requirements.txt                  # Python dependencies
├── config.yaml                       # All paths, ROI, CRS, and algorithm thresholds
└── scripts/
    ├── 01_prepare_gabam_hansen.py    # GABAM tile stitching + RF boundary + Hansen forest cover
    ├── 02_date_firms_mcd_co.py       # Tier 1 (FIRMS), Tier 2 (MCD64A1), Tier -1 (carry_over)
    ├── 03_gee_nbr_tier3.py           # Tier 3 optical NBR (Landsat/S2) + summer >=70% gating
    ├── 04_build_v6_cascade.py        # v6 cascade: FIRMS_low_conf + FireCCI51/S311 + Tier 4 (500 m) + master
    ├── 05_cross_validation.py        # Cross-validation of all dating sources vs single-episode Tier 1
    └── 06_summary_and_figures.py     # Annual summary CSV and publication figures (fig1-fig5)
```

### Quick Start

```bash
python -m venv .venv
source .venv/bin/activate  # Windows: .venv\Scripts\activate
pip install -r requirements.txt
```

1. Edit `config.yaml` to match your local directory paths (and GEE project ID if re-running cloud steps).
2. If you already downloaded `fires_rf_forest_2001_2024_v6_final.gpkg` from Zenodo, you can directly reproduce the summary table and all publication figures:

```bash
python scripts/06_summary_and_figures.py --config config.yaml
```

3. To run the full pipeline from raw inputs:

```bash
python scripts/01_prepare_gabam_hansen.py --config config.yaml
python scripts/02_date_firms_mcd_co.py --config config.yaml
python scripts/03_gee_nbr_tier3.py --config config.yaml --mode apply
python scripts/04_build_v6_cascade.py --config config.yaml
python scripts/05_cross_validation.py --config config.yaml
python scripts/06_summary_and_figures.py --config config.yaml
```

### Raw Data Sources

| Dataset | Resolution | Years | Source |
| :--- | :---: | :---: | :--- |
| GABAM Burned Area | 30 m | 2001-2024 | GEE (`projects/sat-io/open-datasets/GABAM`, 2001-2021) & Zenodo `13858799` (2022-2024) |
| Hansen GFC (`treecover2000`, `lossyear`) | 30 m | 2000-2024 | Google Cloud Storage (`GFC-2023-v1.11`) |
| NASA FIRMS (`MODIS C6.1`, `VIIRS 375 m`) | 1 km / 375 m | 2001-2024 | NASA FIRMS country archive (`Russian_Federation`) |
| MODIS `MCD64A1` C6.1 | 500 m | 2001-2024 | GEE (`MODIS/061/MCD64A1`) |
| ESA `FireCCI51` / `FireCCIS311` | 250 m / 300 m | 2001-2024 | CEDA Archive (ESA Fire_cci) |
| Landsat 5/7/8/9 & Sentinel-2 SR | 30 m / 20 m | 2001-2024 | Google Earth Engine |

## License & Citation

- **Code** in this repository: MIT License, see [`LICENSE`](LICENSE).
- **Dataset** on Zenodo: Creative Commons Attribution 4.0 International (CC BY 4.0).

If you use the dataset in your research, please cite the Zenodo record and the accompanying article:

```bibtex
@dataset{rf_forest_fire_perimeters_2001_2024_v6_final,
  author    = {Vladimirova, Nadezhda and Malakhova, Ekaterina},
  title     = {Multi-Tier Dated Forest Fire Perimeter Dataset for European Russia and the Urals (2001-2024)},
  year      = {2026},
  publisher = {Zenodo},
  version   = {6.0 (v6_final)},
  doi       = {10.5281/zenodo.25442790},
  url       = {https://doi.org/10.5281/zenodo.25442790}
}
```

> Vladimirova, N., & Malakhova, E. (2026). *Multi-Tier Dated Forest Fire Perimeter Dataset for European Russia and the Urals (2001-2024)* [Data set]. Zenodo. https://doi.org/10.5281/zenodo.25442790

> Vladimirova, N., & Malakhova, E. (2026). Multi-tier dated forest fire perimeter dataset for European Russia and the Urals, 2001-2024. *Forestry Information (Lesokhozyaystvennaya informatsiya)* - citation to be added upon publication.

## Contact

Nadezhda Vladimirova - [nadiopt@gmail.com](mailto:nadiopt@gmail.com) | ORCID: [0009-0006-9796-1140](https://orcid.org/0009-0006-9796-1140)<br>
Ekaterina Malakhova - ORCID: [0000-0003-1508-3008](https://orcid.org/0000-0003-1508-3008)
