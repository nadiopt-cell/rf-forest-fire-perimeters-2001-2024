# Multi-Tier Dated Forest Fire Perimeter Dataset for European Russia and the Urals (2001–2024)

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![Zenodo DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25420321.svg)](https://doi.org/10.5281/zenodo.25420321)
[![Open in Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/nadiopt-cell/rf-forest-fire-perimeters-2001-2024/blob/main/notebooks/quickstart_colab.ipynb)
[![Python 3.10+](https://img.shields.io/badge/python-3.10%2B-blue.svg)](https://www.python.org/)

Open, reproducible code accompanying the dataset **`fires_rf_forest_2001_2024_v5_final.gpkg`** (Zenodo, CC BY 4.0) and the data paper *"Multi-Tier Dated Forest Fire Perimeter Dataset for European Russia and the Urals, 2001–2024"* published in *Forestry Information (Lesokhozyaystvennaya informatsiya)*.

## Dataset at a glance

| Property | Value |
| --- | --- |
| Version | `v5_final` (5.0) |
| Temporal coverage | 2001–2024 (24 fire seasons) |
| Spatial coverage | European Russia and the Urals (polygon centroids 28.00°E–66.05°E, 50.00°N–69.87°N) |
| Polygons | 440,470 |
| Total burned area | 29.29 Mha (27.53 Mha excluding `carry_over`, `date_tier == -1`) |
| Attributes | 36 attribute fields + geometry |
| CRS / layer | `EPSG:4326` / `fires_rf_forest` |
| Data license | CC BY 4.0 |

The dataset harmonizes 30 m annual burned-area perimeters from **GABAM** with sub-annual burn dates through a three-tier remote-sensing hierarchy:

- **Tier 1** — NASA FIRMS active fire detections (MODIS C6.1, VIIRS 375 m); nominal uncertainty ±1 day.
- **Tier 2** — MODIS MCD64A1 burned-area product (500 m); product-reported uncertainty (median ±2 days).
- **Tier 3** — optical Normalized Burn Ratio (NBR) drop from Landsat 5/7/8/9 and Sentinel-2 (2016–2024) 16-day composites (DOY 91–266), empirically gated against non-pyrogenic spectral interference; nominal uncertainty = half the clear-sky interval (median ±8 days).
- **Tier −1** — previous-year `carry_over` artifacts mapped by GABAM with a one-year lag (separated so they cannot be mixed with current-year burns).
- **Tier 0** — `pre_season_NBR` (inter-annual summer NBR decline confirms early burning, no synthetic date) and `undated` polygons.

Overall, 70.3% of total burned area (20.58 Mha, 183,585 polygons) is dated within its mapping year (Tiers 1–3), 76.3% (22.34 Mha) is temporally attributed when including previous-year carry-over burns (Tiers 1–3 and −1), and 78.4% (22.95 Mha) has either a burn date or inter-annual spectral burn confirmation.

> **Terminology.** `forest2000_pct` and `forest_pre_pct` are **polygon tree-cover fractions** (percentage of polygon pixels with Hansen GFC `treecover2000 >= 20%`), not administrative forest cover / *lesistost*. Summer NBR drops on low-cover polygons are rejected because of **non-pyrogenic spectral interference** (crop harvesting, haying, herbaceous senescence).

## Data availability

The dataset is hosted on Zenodo: **https://doi.org/10.5281/zenodo.25420321** (CC BY 4.0; this version, v5.0). The concept DOI **https://doi.org/10.5281/zenodo.25337578** always resolves to the latest version.

Version history: **v5.0 (`v5_final`, 2026-12-19)** — current release; v4.0 (`v4_final`, 2026-12-17) — archived previous release.

Data files are not stored in this repository (see `.gitignore`):

- `fires_rf_forest_2001_2024_v5_final.gpkg` — master GeoPackage (440,470 polygons, layer `fires_rf_forest`, 36 attributes + geometry, `EPSG:4326`);
- `summary_2001_2024_v5_final.csv` — annual summary statistics (2001–2024).

Download the GeoPackage into `./data/` (or let the [Quick Start notebook](notebooks/quickstart_colab.ipynb) download it from Zenodo).

## Repository structure

```text
rf-forest-fire-perimeters-2001-2024/
├── README.md                         # Overview, installation, citation
├── LICENSE                           # MIT License (code)
├── .gitignore                        # Excludes data (.gpkg, .tif, .zip, .csv except summary), config.py, .env
├── requirements.txt                  # Python dependencies
├── config.example.py                 # Single config file: paths, thresholds, GEE_PROJECT, KEEP_COLS
├── src/
│   ├── __init__.py                   # Config loader (config.py -> config.example.py)
│   ├── forest_metrics.py             # forest2000_pct / forest_pre_pct from Hansen GFC (rasterio, all_touched=True)
│   ├── nbr_detector.py               # Tier 3 NBR drop detector + empirical summer gate (>= 70 %)
│   ├── clean_schema_ogr2ogr.py       # Streaming GPKG cleanup to the 36-column schema (ogr2ogr + pyogrio)
│   └── make_figures.py               # Reproduces the 4 article figures (PNG 300 dpi + PDF)
└── notebooks/
    └── quickstart_colab.ipynb        # Quick Start: Zenodo download, summaries, subsets, plot, bbox filter
```

## Installation

```bash
git clone https://github.com/nadiopt-cell/rf-forest-fire-perimeters-2001-2024.git
cd rf-forest-fire-perimeters-2001-2024
python -m venv .venv
# Windows: .venv\Scripts\activate ; Linux/macOS: source .venv/bin/activate
pip install -r requirements.txt
```

`src/clean_schema_ogr2ogr.py` additionally requires the GDAL **`ogr2ogr`** executable on `PATH` (or passed via `--ogr2ogr`). Install it, for example, with `conda install -c conda-forge gdal` or QGIS/OSGeo4W.

All paths and thresholds are defined in `config.example.py`. To customize them, copy it to `config.py` (ignored by git) and edit:

```bash
cp config.example.py config.py
```

### Running scripts out of the box

`config.example.py` resolves paths relative to the repository root, so scripts can be started from any working directory without creating `config.py`. The data directory is auto-detected in this order:

1. environment variable `FIRES_DATA_DIR`;
2. `./data` inside the repository;
3. `../data` next to the repository (e.g. the project folder that contains both `data/` and the repository folder).

```bash
pip install -r requirements.txt
python src/make_figures.py
```

With the Zenodo dataset in `data/`, this immediately builds `figures/fig1_spatial_distribution`, `fig2_workflow`, and `fig3_temporal_dynamics` (PNG 300 dpi + PDF). Figure 4 additionally needs the validation CSVs (`--val-dir data/nbr_val_firms_2001_2024`); if that directory is absent, `fig4` is skipped with a warning unless requested explicitly via `--figures fig4`.

## Quick start

### In Colab

Click **Open in Colab** above or open [`notebooks/quickstart_colab.ipynb`](notebooks/quickstart_colab.ipynb). Set `ZENODO_RECORD_ID` to the published Zenodo record ID and run all cells: the notebook downloads the GeoPackage, prints the `date_tier`/`date_src` summary, demonstrates the three basic subsets, plots annual burned area and filters a region by `bbox=...`.

### In Python

```python
import geopandas as gpd

# pyogrio engine is recommended for fast reading
gdf = gpd.read_file("data/fires_rf_forest_2001_2024_v5_final.gpkg", engine="pyogrio", layer="fires_rf_forest")

# 1. High-precision daily subset (FIRMS + MCD64A1), median uncertainty +-1 to +-2 days
daily_fires = gdf[gdf["date_tier"].isin([1, 2])]

# 2. Full seasonal dated subset (FIRMS + MCD64A1 + gated optical NBR)
seasonal_fires = gdf[gdf["date_tier"].isin([1, 2, 3])]

# 3. Annual burned area excluding previous-year carry-over duplicates
annual_area_ha = gdf[gdf["date_tier"] != -1].groupby("fire_year")["area_ha"].sum()
```

### Reproducing processing steps and figures

```bash
# 1. Polygon tree-cover fraction metrics (Hansen GFC; downloads tiles if missing)
python src/forest_metrics.py \
    --input data/fires_dated_2011.gpkg \
    --output data/fires_rf_forest_2011.gpkg \
    --year 2011 \
    --hansen-dir data/hansen_gfc

# 2. Tier 3 NBR detector + empirical gate on a CSV of 16-day composites
python src/nbr_detector.py \
    --csv data/nbr_composites_2011.csv \
    --year 2011 \
    --out data/nbr_detected_2011.csv

# 3. Streaming schema cleanup to the reference 36-column v5_final schema
python src/clean_schema_ogr2ogr.py \
    --input data/fires_rf_forest_raw.gpkg \
    --output data/fires_rf_forest_2001_2024_v5_final.gpkg

# 4. Reproduce the four article figures (PNG 300 dpi + PDF)
python src/make_figures.py \
    --gpkg data/fires_rf_forest_2001_2024_v5_final.gpkg \
    --val-dir data/nbr_val_firms_2001_2024 \
    --out-dir figures
```

`make_figures.py` produces:

- `fig1_spatial_distribution` — spatial distribution over European Russia and the Urals (0.5° × 0.5° grid);
- `fig2_workflow` — flowchart of the multi-tier dating hierarchy;
- `fig3_temporal_dynamics` — inter-annual and seasonal burned-area dynamics;
- `fig4_validation_nbr` — NBR vs FIRMS cross-validation (n = 4,800) and summer tree-cover gate.

## Key methodological parameters

| Parameter | Value | Meaning |
| --- | --- | --- |
| `MIN_AREA_HA` | `1.0` | Minimum GABAM polygon area, ha |
| `TREE_COVER_THRESH` | `20` | `treecover2000` (%) for a Hansen pixel to count as tree-covered |
| `MIN_FOREST_PCT` | `10.0` | Minimum `forest2000_pct` (polygon tree-cover fraction, %) to retain a polygon |
| NBR composites | 11 × 16 days, DOY 91–266 | 1 April – 23 September (`nbr_091` ... `nbr_251`) |
| `DNBR_THRESH` | `0.15` | Minimum intra-seasonal NBR drop |
| `PERSIST_MIN` | `0.10` | Persistence on the next clear composite |
| `MAX_GAP_DAYS` | `64` | Maximum `d_post - d_pre` (`date_unc_d <= 32`) |
| `SUMMER_FOREST_GATE` | `70.0` | June–September accepted only if `forest2000_pct >= 70 %` |
| `PRE_SEASON_DNBR_THRESH` | `0.20` | Inter-annual summer ΔNBR for the `pre_season_NBR` flag (`date_tier = 0`) |

## Important usage notes

1. **Exclude `date_tier == -1` (`carry_over`) when computing annual or cumulative burned-area totals.** These 37,371 polygons (6.0% of total area) are year `Y - 1` burns mapped with a one-year lag by GABAM; their current-year `start_date`/`end_date` are `NULL` and the previous-year date is stored in `co_start_date`.
2. **Match analysis scale to dating tier:**
   - daily fire–weather / ignition analysis: `date_tier.isin([1, 2])` (or `date_unc_d <= 2`);
   - monthly / seasonal fire regime: `date_tier.isin([1, 2, 3])`, accounting for `date_unc_d`;
   - annual burned-area totals: include Tiers 1, 2, 3 and 0, excluding `-1`.
3. **Inherited Landsat scanning-line artifacts (2001–2013):** stripe gaps inherited from Landsat 7 ETM+ SLC-off and early GABAM compositing can fragment single large burns into parallel polygons. For **event-level fire counts**, apply spatio-temporal clustering (e.g. merge neighbouring polygons within ~500 m and ±1–3 days of `start_doy`).
4. **Tier 3 temporal semantics:** for `date_tier == 3`, `start_date` is the midpoint of `[nbr_pre_doy, nbr_post_doy]` rather than an exact ignition day; `duration_d` is nominally `1`.
5. **Undated polygons (`date_tier == 0`):** `pre_season_NBR` polygons have spectral burn confirmation without a date; `undated` polygons have neither a reliable date nor intra-seasonal confirmation.
6. **Terminology:** always use *polygon tree-cover fraction* for `forest2000_pct`/`forest_pre_pct`, and *non-pyrogenic spectral interference* for the summer confounders rejected by the `forest2000_pct >= 70 %` gate.

## Citation

If you use the dataset, please cite the Zenodo record and the accompanying article.

```bibtex
@dataset{rf_forest_fire_perimeters_2001_2024_v5_final,
  author    = {Vladimirova, Nadezhda and Malakhova, Ekaterina},
  title     = {Multi-Tier Dated Forest Fire Perimeter Dataset for European Russia and the Urals (2001–2024)},
  year      = {2026},
  publisher = {Zenodo},
  version   = {5.0 (v5_final)},
  doi       = {10.5281/zenodo.25420321},
  url       = {https://doi.org/10.5281/zenodo.25420321}
}
```

> Vladimirova, N., & Malakhova, E. (2026). *Multi-Tier Dated Forest Fire Perimeter Dataset for European Russia and the Urals (2001–2024)* [Data set]. Zenodo. https://doi.org/10.5281/zenodo.25420321

> Vladimirova, N., & Malakhova, E. (2026). Multi-tier dated forest fire perimeter dataset for European Russia and the Urals, 2001–2024. *Forestry Information (Lesokhozyaystvennaya informatsiya)* — citation to be added upon publication.

## License

- **Code** in this repository: MIT License, see [`LICENSE`](LICENSE).
- **Dataset** on Zenodo: Creative Commons Attribution 4.0 International (CC BY 4.0).

## Contact

Nadezhda Vladimirova — ORCID: [0009-0006-9796-1140](https://orcid.org/0009-0006-9796-1140); Ekaterina Malakhova — ORCID: [0000-0003-1508-3008](https://orcid.org/0000-0003-1508-3008)