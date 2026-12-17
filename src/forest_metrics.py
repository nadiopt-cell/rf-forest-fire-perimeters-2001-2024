"""Polygon tree-cover fraction metrics from Hansen Global Forest Change (GFC).

For every burned-area polygon two metrics are computed over the 10 x 10 degree
Hansen GFC tiles (approximately 30 m, ``all_touched=True`` rasterisation):

* ``forest2000_pct`` - year-2000 *polygon tree-cover fraction*: percentage of
  polygon pixels with ``treecover2000 >= TREE_COVER_THRESH`` (default 20 %).
* ``forest_pre_pct`` - pre-fire *polygon tree-cover fraction*: percentage of
  polygon pixels with ``treecover2000 >= TREE_COVER_THRESH`` and without a
  recorded tree-cover loss before ``fire_year`` (``lossyear == 0`` or
  ``lossyear >= fire_year - 2000``).

These remote-sensing fractions are distinct from administrative forest
inventory definitions (*forestland* / *lesistost*).

CLI example::

    python src/forest_metrics.py --input data/fires_dated_2011.gpkg \
        --output data/fires_rf_forest_2011.gpkg --year 2011
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import Any, Mapping, Sequence

import numpy as np
import pandas as pd
import rasterio
from rasterio.features import geometry_mask
from rasterio.windows import from_bounds

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from src import load_config

cfg = load_config()

TileValue = str | Path
TilePaths = Mapping[str, Mapping[str, TileValue] | TileValue]


def _tile_key_for_point(lat: float, lon: float) -> str:
    """Return the Hansen tile key (e.g. ``70N_040E``) containing a point."""
    lat_top = (int(np.floor(lat / 10.0)) + 1) * 10
    lon_left = int(np.floor(lon / 10.0)) * 10
    return f"{lat_top}N_{lon_left:03d}E"


def download_hansen_tiles(
    hansen_dir: str | Path = cfg.HANSEN_DIR,
    lats: Sequence[str] = cfg.HANSEN_LATS,
    lons: Sequence[str] = cfg.HANSEN_LONS,
    url_base: str = cfg.HANSEN_URL_BASE,
    overwrite: bool = False,
) -> dict[str, dict[str, Path]]:
    """Download Hansen ``treecover2000`` and ``lossyear`` tiles if missing.

    Returns a mapping ``{tile_key: {"treecover2000": Path, "lossyear": Path}}``.
    """
    import requests

    out_dir = Path(hansen_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    tile_paths: dict[str, dict[str, Path]] = {}
    for lat in lats:
        for lon in lons:
            key = f"{lat}_{lon}"
            pair: dict[str, Path] = {}
            for layer in ("treecover2000", "lossyear"):
                local_path = out_dir / f"{layer}_{key}.tif"
                if overwrite or not local_path.exists():
                    url = f"{url_base}_{layer}_{key}.tif"
                    print(f"Downloading Hansen {layer} {key} ...", flush=True)
                    with requests.get(url, stream=True, timeout=180) as response:
                        response.raise_for_status()
                        with open(local_path, "wb") as handle:
                            for chunk in response.iter_content(chunk_size=16 * 1024 * 1024):
                                if chunk:
                                    handle.write(chunk)
                pair[layer] = local_path
            tile_paths[key] = pair
    return tile_paths


def list_local_hansen_tiles(
    hansen_dir: str | Path = cfg.HANSEN_DIR,
) -> dict[str, dict[str, Path]]:
    """Collect already downloaded Hansen tiles (``treecover2000_<key>.tif`` / ``lossyear_<key>.tif``)."""
    out_dir = Path(hansen_dir)
    tile_paths: dict[str, dict[str, Path]] = {}
    if not out_dir.exists():
        return tile_paths
    for tc_path in sorted(out_dir.glob("treecover2000_*.tif")):
        key = tc_path.stem[len("treecover2000_"):]
        ly_path = out_dir / f"lossyear_{key}.tif"
        if ly_path.exists():
            tile_paths[key] = {"treecover2000": tc_path, "lossyear": ly_path}
    return tile_paths


def compute_forest_metrics(
    gdf: Any,
    tile_paths: TilePaths,
    year: int,
    tree_cover_thresh: float = cfg.TREE_COVER_THRESH,
) -> tuple[np.ndarray, np.ndarray]:
    """Compute ``forest2000_pct`` and ``forest_pre_pct`` for polygons.

    Parameters
    ----------
    gdf : geopandas.GeoDataFrame
        Polygons in ``EPSG:4326`` with ``cent_lon`` and ``cent_lat`` columns and
        an active ``geometry`` column.
    tile_paths : mapping
        ``{tile_key: {"treecover2000": path, "lossyear": path}}`` as returned by
        :func:`download_hansen_tiles` or :func:`list_local_hansen_tiles`. A tile
        key has the form ``"70N_040E"``. Polygons whose tile is absent are left
        at 0.0.
    year : int
        Fire/mapping year (``fire_year``); ``yr_code = year - 2000`` is the
        Hansen ``lossyear`` code.
    tree_cover_thresh : float, optional
        Minimum ``treecover2000`` value (%) for a pixel to be counted as
        tree-covered (default ``TREE_COVER_THRESH = 20``).

    Returns
    -------
    (forest2000_pct, forest_pre_pct) : tuple of numpy.ndarray (float32)
        Percentage (0-100, rounded to 0.1) of polygon pixels that are
        tree-covered in 2000 and before the fire year, respectively.
    """
    n = len(gdf)
    f2000_pct = np.zeros(n, dtype=np.float32)
    fpre_pct = np.zeros(n, dtype=np.float32)
    if n == 0:
        return f2000_pct, fpre_pct

    yr_code = int(year) - 2000  # 1 for 2001, ..., 24 for 2024

    lat_top = (np.floor(gdf["cent_lat"].values / 10.0).astype(int) + 1) * 10
    lon_left = (np.floor(gdf["cent_lon"].values / 10.0).astype(int)) * 10
    tile_keys = [f"{lt}N_{ln:03d}E" for lt, ln in zip(lat_top, lon_left)]

    df_idx = pd.DataFrame({"idx": np.arange(n), "tile": tile_keys})

    for tkey, grp in df_idx.groupby("tile"):
        if tkey not in tile_paths:
            continue
        paths = tile_paths[tkey]
        tc_path = paths["treecover2000"] if isinstance(paths, Mapping) else paths
        ly_path = paths["lossyear"] if isinstance(paths, Mapping) else paths
        with rasterio.open(tc_path) as src_tc, rasterio.open(ly_path) as src_ly:
            bounds = src_tc.bounds
            for i in grp["idx"].values:
                geom = gdf.geometry.iloc[i]
                minx, miny, maxx, maxy = geom.bounds
                minx, maxx = max(minx, bounds.left), min(maxx, bounds.right)
                miny, maxy = max(miny, bounds.bottom), min(maxy, bounds.top)
                if minx >= maxx or miny >= maxy:
                    continue
                try:
                    win = from_bounds(minx, miny, maxx, maxy, transform=src_tc.transform)
                    win = win.round_offsets().round_lengths()
                    if win.width < 1 or win.height < 1:
                        continue
                    tc = src_tc.read(1, window=win)
                    ly = src_ly.read(1, window=win)
                    w_tr = src_tc.window_transform(win)

                    inside = geometry_mask(
                        [geom], out_shape=tc.shape, transform=w_tr, invert=True, all_touched=True
                    )
                    n_pix = int(inside.sum())
                    if n_pix > 0:
                        tc_in = tc[inside]
                        ly_in = ly[inside]
                        is_f2000 = tc_in >= tree_cover_thresh
                        # Pre-fire tree cover: keep pixels without loss or with
                        # loss occurring in the fire year or later.
                        is_fpre = is_f2000 & ((ly_in == 0) | (ly_in >= yr_code))

                        f2000_pct[i] = round(100.0 * int(is_f2000.sum()) / n_pix, 1)
                        fpre_pct[i] = round(100.0 * int(is_fpre.sum()) / n_pix, 1)
                except Exception:  # pragma: no cover - mirrors original defensive loop
                    continue

    return f2000_pct, fpre_pct


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Add forest2000_pct and forest_pre_pct to a GPKG of GABAM perimeters."
    )
    parser.add_argument("--input", required=True, type=Path, help="Input GeoPackage")
    parser.add_argument("--output", required=True, type=Path, help="Output GeoPackage")
    parser.add_argument("--year", required=True, type=int, help="Fire/mapping year (e.g. 2011)")
    parser.add_argument("--hansen-dir", type=Path, default=cfg.HANSEN_DIR, help="Directory with Hansen tiles")
    parser.add_argument("--layer", default=None, help="Input layer name (default: first layer)")
    parser.add_argument("--out-layer", default=cfg.DATASET_LAYER, help="Output layer name")
    parser.add_argument("--tree-cover-thresh", type=float, default=cfg.TREE_COVER_THRESH)
    parser.add_argument(
        "--no-download",
        action="store_true",
        help="Use only tiles already present in --hansen-dir (do not download missing tiles)",
    )
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    args = _build_parser().parse_args(argv)
    import geopandas as gpd

    if args.no_download:
        tile_paths = list_local_hansen_tiles(args.hansen_dir)
    else:
        tile_paths = download_hansen_tiles(args.hansen_dir)
    if not tile_paths:
        raise SystemExit(f"No Hansen tiles found in {args.hansen_dir}")

    gdf = gpd.read_file(args.input, layer=args.layer, engine="pyogrio")
    f2000, fpre = compute_forest_metrics(
        gdf, tile_paths, year=args.year, tree_cover_thresh=args.tree_cover_thresh
    )
    gdf["forest2000_pct"] = f2000
    gdf["forest_pre_pct"] = fpre
    args.output.parent.mkdir(parents=True, exist_ok=True)
    gdf.to_file(args.output, layer=args.out_layer, driver="GPKG", engine="pyogrio")
    kept = int((f2000 >= cfg.MIN_FOREST_PCT).sum())
    print(
        f"Processed {len(gdf):,} polygons for {args.year}: "
        f"forest2000_pct >= {cfg.MIN_FOREST_PCT}% in {kept:,} polygons; saved to {args.output}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())