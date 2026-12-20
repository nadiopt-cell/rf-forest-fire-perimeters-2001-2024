"""Step 1: Stitch GABAM 30m GeoJSON tiles, clip to European Russia & Urals,
and compute Hansen GFC forest cover metrics (forest2000_pct, forest_pre_pct).
"""
import argparse
import gc
import glob
import os
import re
import time
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
import rasterio
from rasterio.features import geometry_mask
from rasterio.windows import from_bounds
import requests
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
import shapely
import yaml

TILE_RE = re.compile(r"lon([\d.]+)_([\d.]+)_lat([\d.]+)_([\d.]+)\.geojson$")
ZENODO_RE = re.compile(r"N(\d+)E(\d+)\.geojson$")


def load_russia_polygon(ne_zip: Path, bbox_pad) -> shapely.Geometry:
    if not ne_zip.exists():
        ne_zip.parent.mkdir(parents=True, exist_ok=True)
        url = "https://naturalearth.s3.amazonaws.com/10m_cultural/ne_10m_admin_0_countries.zip"
        r = requests.get(url, timeout=120)
        r.raise_for_status()
        ne_zip.write_bytes(r.content)
    world = gpd.read_file(f"zip://{ne_zip}", engine="pyogrio")
    rus = world[world["ISO_A3"] == "RUS"].geometry.union_all()
    rus_etr = shapely.intersection(rus, shapely.box(*bbox_pad))
    return shapely.make_valid(rus_etr)


def ensure_hansen_tiles(hansen_dir: Path) -> dict:
    hansen_dir.mkdir(parents=True, exist_ok=True)
    lats = ["60N", "70N"]
    lons = ["020E", "030E", "040E", "050E", "060E"]
    base_url = "https://storage.googleapis.com/earthenginepartners-hansen/GFC-2023-v1.11/Hansen_GFC-2023-v1.11"
    tile_paths = {}
    for lat in lats:
        for lon in lons:
            key = f"{lat}_{lon}"
            pair = {}
            for layer in ("treecover2000", "lossyear"):
                local_p = hansen_dir / f"{layer}_{key}.tif"
                if not local_p.exists():
                    url = f"{base_url}_{layer}_{key}.tif"
                    print(f"Downloading Hansen {layer} {key}...")
                    with requests.get(url, stream=True, timeout=120) as r:
                        r.raise_for_status()
                        with open(local_p, "wb") as f:
                            for chunk in r.iter_content(chunk_size=16 * 1024 * 1024):
                                if chunk:
                                    f.write(chunk)
                pair[layer] = local_p
            tile_paths[key] = pair
    return tile_paths


def fast_stitch_boundaries(b_geoms_arr):
    n = len(b_geoms_arr)
    if n == 0:
        return []
    tree = shapely.STRtree(b_geoms_arr)
    idx_a, idx_b = tree.query(b_geoms_arr, predicate="dwithin", distance=1.0)
    adj = csr_matrix((np.ones(len(idx_a), dtype=np.int8), (idx_a, idx_b)), shape=(n, n))
    _, labels = connected_components(adj, directed=False)
    order = np.argsort(labels)
    splits = np.flatnonzero(np.diff(labels[order])) + 1
    groups = np.split(order, splits)

    result = []
    for grp in groups:
        if len(grp) == 1:
            result.append(b_geoms_arr[grp[0]])
        else:
            merged = shapely.make_valid(shapely.union_all(b_geoms_arr[grp], grid_size=1.0))
            for part in shapely.get_parts(merged):
                if not part.is_empty:
                    result.append(part)
    return result


def read_tile(filepath: str, bbox_poly, albers_crs: str, min_area_ha: float):
    if os.path.getsize(filepath) < 150:
        return None, None
    g = gpd.read_file(filepath, engine="pyogrio", columns=[])
    if g.empty:
        return None, None
    g = g.set_crs("EPSG:4326", allow_override=True)
    g = g[g.geometry.intersects(bbox_poly)]
    if g.empty:
        return None, None

    fname = os.path.basename(filepath)
    lon1 = lon2 = lat1 = lat2 = None
    m = TILE_RE.search(fname)
    if m:
        lon1, lon2, lat1, lat2 = map(float, m.groups())
    else:
        mz = ZENODO_RE.search(fname)
        if mz:
            lat_n, lon_e = float(mz.group(1)), float(mz.group(2))
            lon1, lon2 = lon_e, lon_e + 5.0
            _, _, _, maxy = g.total_bounds
            lat1, lat2 = (lat_n, lat_n + 5.0) if maxy > lat_n + 0.1 else (lat_n - 5.0, lat_n)

    if lon1 is not None:
        inner_box = shapely.box(lon1 + 0.001, lat1 + 0.001, lon2 - 0.001, lat2 - 0.001)
        is_interior = g.geometry.within(inner_box)
        inter = None
        if is_interior.any():
            inter = g[is_interior].to_crs(albers_crs)
            inter["geometry"] = inter.geometry.make_valid()
            inter = inter[(inter.geometry.area / 10000.0) >= min_area_ha]
            if inter.empty:
                inter = None
        bound = None
        if (~is_interior).any():
            bound = g[~is_interior].to_crs(albers_crs)
            bound["geometry"] = bound.geometry.make_valid()
        return inter, bound

    g = g.to_crs(albers_crs)
    g["geometry"] = g.geometry.make_valid()
    return None, g


def compute_forest_metrics(gdf, tile_paths, year: int, tc_thresh: int):
    n = len(gdf)
    f2000_pct = np.zeros(n, dtype=np.float32)
    fpre_pct = np.zeros(n, dtype=np.float32)
    if gdf.empty:
        return f2000_pct, fpre_pct

    yr_code = int(year) - 2000
    lat_top = (np.floor(gdf["cent_lat"].values / 10.0).astype(int) + 1) * 10
    lon_left = (np.floor(gdf["cent_lon"].values / 10.0).astype(int)) * 10
    tile_keys = [f"{lt}N_{ln:03d}E" for lt, ln in zip(lat_top, lon_left)]
    df_idx = pd.DataFrame({"idx": np.arange(n), "tile": tile_keys})

    for tkey, grp in df_idx.groupby("tile"):
        if tkey not in tile_paths:
            continue
        with rasterio.open(tile_paths[tkey]["treecover2000"]) as src_tc, \
             rasterio.open(tile_paths[tkey]["lossyear"]) as src_ly:
            b = src_tc.bounds
            for i in grp["idx"].values:
                geom = gdf.geometry.iloc[i]
                minx, miny, maxx, maxy = geom.bounds
                minx, maxx = max(minx, b.left), min(maxx, b.right)
                miny, maxy = max(miny, b.bottom), min(maxy, b.top)
                if minx >= maxx or miny >= maxy:
                    continue
                win = from_bounds(minx, miny, maxx, maxy, transform=src_tc.transform).round_offsets().round_lengths()
                if win.width < 1 or win.height < 1:
                    continue
                tc = src_tc.read(1, window=win)
                ly = src_ly.read(1, window=win)
                w_tr = src_tc.window_transform(win)
                inside = geometry_mask([geom], out_shape=tc.shape, transform=w_tr, invert=True, all_touched=True)
                n_pix = int(inside.sum())
                if n_pix > 0:
                    tc_in, ly_in = tc[inside], ly[inside]
                    is_f2000 = tc_in >= tc_thresh
                    is_fpre = is_f2000 & ((ly_in == 0) | (ly_in >= yr_code))
                    f2000_pct[i] = round(100.0 * int(is_f2000.sum()) / n_pix, 1)
                    fpre_pct[i] = round(100.0 * int(is_fpre.sum()) / n_pix, 1)
    return f2000_pct, fpre_pct


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", default="config.yaml")
    parser.add_argument("--overwrite", action="store_true")
    args = parser.parse_args()

    cfg = yaml.safe_load(Path(args.config).read_text(encoding="utf-8"))
    P, X = cfg["paths"], cfg["params"]
    out_dir = Path(P["step1_forest_yearly_dir"])
    out_dir.mkdir(parents=True, exist_ok=True)

    bbox_poly = shapely.box(*X["roi_bbox"])
    rus_poly = load_russia_polygon(Path(P["ne_countries_zip"]), X["roi_bbox_pad"])
    hansen_tiles = ensure_hansen_tiles(Path(P["raw_hansen_dir"]))

    for year in range(X["start_year"], X["end_year"] + 1):
        out_fp = out_dir / f"fires_rf_forest_{year}.gpkg"
        if out_fp.exists() and not args.overwrite:
            print(f"[{year}] Already exists, skipping.")
            continue

        t0 = time.time()
        tile_files = sorted(
            f for f in glob.glob(os.path.join(P["raw_gabam_dir"], f"gabam_{year}_*.geojson"))
            if " (" not in os.path.basename(f)
        )
        if not tile_files:
            print(f"[{year}] No GABAM tiles found.")
            continue

        inter_list, bound_list = [], []
        for tf in tile_files:
            inter, bound = read_tile(tf, bbox_poly, X["albers_crs"], X["min_area_ha"])
            if inter is not None:
                inter_list.append(inter)
            if bound is not None:
                bound_list.append(bound)

        parts = []
        if inter_list:
            parts.append(pd.concat(inter_list, ignore_index=True))
        if bound_list:
            b_comb = pd.concat(bound_list, ignore_index=True)
            stitched = fast_stitch_boundaries(b_comb.geometry.values)
            parts.append(gpd.GeoDataFrame(geometry=stitched, crs=X["albers_crs"]))

        if not parts:
            continue

        gdf = gpd.GeoDataFrame(pd.concat(parts, ignore_index=True), geometry="geometry", crs=X["albers_crs"])
        gdf["area_ha"] = (gdf.geometry.area / 10000.0).round(2)
        gdf = gdf[gdf["area_ha"] >= X["min_area_ha"]].reset_index(drop=True)

        centroids = gdf.geometry.centroid.to_crs("EPSG:4326")
        gdf["cent_lon"] = centroids.x.round(5)
        gdf["cent_lat"] = centroids.y.round(5)
        gdf = gdf.to_crs("EPSG:4326")

        # Clip to Russian Federation & deduplicate overlapping tile artifacts
        pts = shapely.points(gdf["cent_lon"].values, gdf["cent_lat"].values)
        gdf = gdf[shapely.contains(rus_poly, pts)].drop_duplicates(subset=["area_ha", "cent_lon", "cent_lat"]).reset_index(drop=True)

        # Hansen forest cover metrics
        f2000, fpre = compute_forest_metrics(gdf, hansen_tiles, year, X["tree_cover_thresh"])
        gdf["forest2000_pct"] = f2000
        gdf["forest_pre_pct"] = fpre
        gdf = gdf[gdf["forest2000_pct"] >= X["min_forest2000_pct"]].reset_index(drop=True)

        gdf["fire_year"] = int(year)
        gdf["gabam_src"] = "GEE_2001_2021" if year <= 2021 else "Zenodo_2022_2024"
        gdf["fire_id"] = [f"ETR_{year}_{i:06d}" for i in range(1, len(gdf) + 1)]

        cols = ["fire_id", "fire_year", "gabam_src", "area_ha", "cent_lon", "cent_lat",
                "forest2000_pct", "forest_pre_pct", "geometry"]
        gdf[cols].to_file(out_fp, driver="GPKG", engine="pyogrio")
        print(f"[{year}] Done in {time.time() - t0:.1f}s | {len(gdf):,} polygons ({gdf['area_ha'].sum()/1000:.1f} kha)")
        del gdf
        gc.collect()


if __name__ == "__main__":
    main()
