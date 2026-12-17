"""Single configuration file for the rf-forest-fire-perimeters-2001-2024 repository.

Copy this file to ``config.py`` and edit the values for your environment::

    cp config.example.py config.py

``config.py`` is ignored by git so local paths and project IDs never leak into
the public repository. All scripts also accept CLI arguments that override the
values defined here.
"""
from __future__ import annotations

import os
from pathlib import Path

# ==================== PATHS ====================
# Paths are resolved relative to this file (the repository root), so scripts
# can be started from any working directory. The data directory is chosen as:
#   1) environment variable FIRES_DATA_DIR (if set);
#   2) ./data inside the repository;
#   3) ../data next to the repository (e.g. project/data beside the repo folder).
REPO_ROOT = Path(__file__).resolve().parent


def _resolve_data_dir() -> Path:
    """Locate the dataset directory (FIRES_DATA_DIR > ./data > ../data)."""
    env_dir = os.environ.get("FIRES_DATA_DIR")
    if env_dir:
        return Path(env_dir).expanduser().resolve()
    for candidate in (REPO_ROOT / "data", REPO_ROOT.parent / "data"):
        if candidate.is_dir():
            return candidate.resolve()
    return (REPO_ROOT / "data").resolve()


DATA_DIR = _resolve_data_dir()
MASTER_GPKG = DATA_DIR / "fires_rf_forest_2001_2024_v4_final.gpkg"
VAL_CSV_DIR = DATA_DIR / "nbr_val_firms_2001_2024"
HANSEN_DIR = DATA_DIR / "hansen_gfc"
FIG_OUT_DIR = REPO_ROOT / "figures"

# ==================== GOOGLE EARTH ENGINE ====================
# Used only by the GEE export notebooks; never commit a real project ID.
GEE_PROJECT = "your-gee-project-id"

# ==================== DATASET CONSTANTS (v4_final) ====================
DATASET_LAYER = "fires_rf_forest"
DATASET_EPSG = 4326
DATASET_VERSION = "v4_final"

# Base GABAM perimeters: area threshold (ha) and year-2000 polygon
# tree-cover fraction thresholds (Hansen GFC treecover2000, % canopy cover).
MIN_AREA_HA = 1.0
TREE_COVER_THRESH = 20  # % treecover2000 needed for a pixel to count as tree-covered
MIN_FOREST_PCT = 10.0  # min. forest2000_pct (polygon tree-cover fraction, %) to keep a polygon

# Tier 3 optical NBR detector: 11 x 16-day windows over DOY 91-266 (1 Apr - 23 Sep).
NBR_WINDOWS = (91, 107, 123, 139, 155, 171, 187, 203, 219, 235, 251)
NBR_VALUE_COLS = tuple(f"nbr_{doy:03d}" for doy in NBR_WINDOWS)
# July-August of year Y-1 (pre-fire reference) and June-August of year Y.
PREV_SUMMER_COL = "nbr_075"
SUMMER_VALUE_COLS = ("nbr_171", "nbr_187", "nbr_203", "nbr_219")

DNBR_THRESH = 0.15  # min. intra-seasonal NBR drop
PERSIST_MIN = 0.10  # min. persisted drop on the next cloud-free composite
MAX_GAP_DAYS = 64  # max. gap between pre/post composites (date_unc_d <= 32 days)
SUMMER_FOREST_GATE = 70.0  # June-September Tier 3 accepted only if forest2000_pct >= 70 %
PRE_SEASON_DNBR_THRESH = 0.20  # inter-annual summer dNBR for the pre_season_NBR flag (date_tier = 0)

# Hansen Global Forest Change tiles (10 x 10 degrees) used for forest metrics.
HANSEN_URL_BASE = (
    "https://storage.googleapis.com/earthenginepartners-hansen/GFC-2023-v1.11/Hansen_GFC-2023-v1.11"
)
HANSEN_LATS = ("60N", "70N")
HANSEN_LONS = ("020E", "030E", "040E", "050E", "060E")

# ==================== MASTER SCHEMA ====================
# Exactly 36 attribute fields of the v4_final master GeoPackage (layer
# ``fires_rf_forest``, EPSG:4326), plus geometry. Legacy columns of early
# versions (``year`` and 16 empty ``modis_*`` / ``viirs_*`` fields) are dropped.
KEEP_COLS = (
    "fire_id",
    "fire_year",
    "gabam_src",
    "area_ha",
    "cent_lon",
    "cent_lat",
    "modis_start_doy",
    "viirs_start_doy",
    "forest2000_pct",
    "forest_pre_pct",
    "start_date",
    "end_date",
    "start_doy",
    "end_doy",
    "duration_d",
    "n_modis",
    "n_viirs",
    "n_pts_tot",
    "frp_sum",
    "frp_max",
    "frp_mean",
    "multi_epis",
    "date_src",
    "mcd_start_doy",
    "mcd_end_doy",
    "mcd_unc_d",
    "date_tier",
    "carry_over",
    "co_start_doy",
    "co_start_date",
    "co_n_pts",
    "nbr_dnbr",
    "nbr_summer_dnbr",
    "nbr_pre_doy",
    "nbr_post_doy",
    "date_unc_d",
)

assert len(KEEP_COLS) == 36, "KEEP_COLS must contain exactly 36 attribute fields"