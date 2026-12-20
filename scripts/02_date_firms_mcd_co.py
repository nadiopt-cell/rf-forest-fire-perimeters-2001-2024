"""Step 2: Assign Tier 1 (NASA FIRMS MODIS/VIIRS high/nom), Tier 2 (MODIS MCD64A1),
and Tier -1 (previous-year carry_over artifacts).
"""
import argparse
import datetime
import gc
import glob
import os
import time
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
import rasterio
from rasterio.features import geometry_mask
from rasterio.windows import from_bounds
import shapely
import yaml


def doy_to_datestr(year: int, doy: int) -> str:
    return (datetime.date(int(year), 1, 1) + datetime.timedelta(days=int(doy) - 1)).strftime("%Y-%m-%d")


def load_firms_high_nom(src_dir: Path, year: int, sensor_tag: str, bbox_pad, modis_min_conf: int):
    files = sorted(glob.glob(str(src_dir / f"*{year}*.csv")))
    if not files:
        return None
    usecols_cand = {"latitude", "longitude", "acq_date", "frp", "confidence"}
    dfs = []
    for fp in files:
        for chunk in pd.read_csv(fp, usecols=lambda c: c.lower() in usecols_cand, chunksize=200_000, low_memory=False):
            chunk.columns = [c.lower() for c in chunk.columns]
            chunk = chunk[
                chunk["longitude"].between(bbox_pad[0], bbox_pad[2])
                & chunk["latitude"].between(bbox_pad[1], bbox_pad[3])
            ]
            if chunk.empty:
                continue
            if "confidence" in chunk.columns:
                if sensor_tag == "viirs":
                    chunk = chunk[chunk["confidence"].astype(str).str.lower().str.strip() != "l"]
                else:
                    cnum = pd.to_numeric(chunk["confidence"], errors="coerce")
                    chunk = chunk[cnum.isna() | (cnum >= modis_min_conf)]
            if chunk.empty:
                continue
            dt = pd.to_datetime(chunk["acq_date"], errors="coerce")
            ok = dt.notna() & chunk["longitude"].notna() & chunk["latitude"].notna()
            if not ok.any():
                continue
            sub = chunk.loc[ok]
            dfs.append(pd.DataFrame({
                "longitude": sub["longitude"].astype(np.float32).values,
                "latitude": sub["latitude"].astype(np.float32).values,
                "acq_date": dt.loc[ok].dt.strftime("%Y-%m-%d").values,
                "doy": dt.loc[ok].dt.dayofyear.astype(np.int16).values,
                "frp": pd.to_numeric(sub.get("frp", 0), errors="coerce").fillna(0.0).astype(np.float32).values,
                "sensor": sensor_tag,
            }))
    return pd.concat(dfs, ignore_index=True) if dfs else None


def match_points(tree, pts_df, buffer_m: float, albers_crs: str, chunk_size: int = 100_000):
    if pts_df is None or pts_df.empty:
        return None
    parts = []
    for start in range(0, len(pts_df), chunk_size):
        sub = pts_df.iloc[start:start + chunk_size]
        pts_g = gpd.GeoSeries.from_xy(sub["longitude"], sub["latitude"], crs="EPSG:4326").to_crs(albers_crs)
        pt_idx, poly_idx = tree.query(pts_g.values, predicate="dwithin", distance=buffer_m)
        if len(pt_idx) > 0:
            parts.append(pd.DataFrame({
                "poly_idx": poly_idx.astype(np.int32),
                "doy": sub["doy"].values[pt_idx],
                "acq_date": sub["acq_date"].values[pt_idx],
                "frp": sub["frp"].values[pt_idx],
                "sensor": sub["sensor"].values[pt_idx],
            }))
    return pd.concat(parts, ignore_index=True) if parts else None


def extract_mcd64(gdf_wgs, tif_path: Path):
    n = len(gdf_wgs)
    s_arr = np.full(n, -1, dtype=np.int16)
    e_arr = np.full(n, -1, dtype=np.int16)
    u_arr = np.full(n, -1, dtype=np.int16)
    if not tif_path.exists():
        return s_arr, e_arr, u_arr
    with rasterio.open(tif_path) as src:
        b = src.bounds
        for i, geom in enumerate(gdf_wgs.geometry.values):
            minx, miny, maxx, maxy = geom.bounds
            minx, maxx = max(minx, b.left), min(maxx, b.right)
            miny, maxy = max(miny, b.bottom), min(maxy, b.top)
            if minx >= maxx or miny >= maxy:
                continue
            win = from_bounds(minx, miny, maxx, maxy, transform=src.transform).round_offsets().round_lengths()
            if win.width < 1 or win.height < 1:
                continue
            bd = src.read(1, window=win)
            unc = src.read(2, window=win)
            inside = geometry_mask([geom], out_shape=bd.shape, transform=src.window_transform(win), invert=True, all_touched=True)
            valid = inside & (bd > 0) & (bd <= 366)
            if np.any(valid):
                s_arr[i] = int(bd[valid].min())
                e_arr[i] = int(bd[valid].max())
                u_arr[i] = int(np.median(unc[valid]))
    return s_arr, e_arr, u_arr


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", default="config.yaml")
    parser.add_argument("--overwrite", action="store_true")
    args = parser.parse_args()

    cfg = yaml.safe_load(Path(args.config).read_text(encoding="utf-8"))
    P, X = cfg["paths"], cfg["params"]
    in_dir = Path(P["step1_forest_yearly_dir"])
    out_dir = Path(P["step2_firms_mcd_co_dir"])
    out_dir.mkdir(parents=True, exist_ok=True)

    for year in range(X["start_year"], X["end_year"] + 1):
        in_fp = in_dir / f"fires_rf_forest_{year}.gpkg"
        out_fp = out_dir / f"fires_rf_forest_{year}_v2.gpkg"
        if not in_fp.exists() or (out_fp.exists() and not args.overwrite):
            continue

        t0 = time.time()
        gdf_wgs = gpd.read_file(in_fp, engine="pyogrio")
        gdf_alb = gdf_wgs.to_crs(X["albers_crs"])
        n = len(gdf_wgs)
        tree = shapely.STRtree(gdf_alb.geometry.values)

        # Tier 1: FIRMS high/nom
        matches = []
        m_df = load_firms_high_nom(Path(P["raw_firms_modis_dir"]), year, "modis", X["roi_bbox_pad"], X["modis_min_conf"])
        if m_df is not None:
            matches.append(match_points(tree, m_df, X["modis_buffer_m"], X["albers_crs"]))
        if year >= 2012:
            v_df = load_firms_high_nom(Path(P["raw_firms_viirs_dir"]), year, "viirs", X["roi_bbox_pad"], X["modis_min_conf"])
            if v_df is not None:
                matches.append(match_points(tree, v_df, X["viirs_buffer_m"], X["albers_crs"]))

        gdf_wgs["start_date"] = None
        gdf_wgs["end_date"] = None
        gdf_wgs["start_doy"] = pd.array([pd.NA] * n, dtype="Int16")
        gdf_wgs["end_doy"] = pd.array([pd.NA] * n, dtype="Int16")
        gdf_wgs["duration_d"] = pd.array([pd.NA] * n, dtype="Int16")
        gdf_wgs["n_modis"] = np.int32(0)
        gdf_wgs["n_viirs"] = np.int32(0)
        gdf_wgs["n_pts_tot"] = np.int32(0)
        gdf_wgs["frp_sum"] = np.float32(0.0)
        gdf_wgs["frp_max"] = np.float32(0.0)
        gdf_wgs["frp_mean"] = np.float32(0.0)
        gdf_wgs["multi_epis"] = np.int8(0)
        gdf_wgs["modis_start_doy"] = pd.array([pd.NA] * n, dtype="Int16")
        gdf_wgs["viirs_start_doy"] = pd.array([pd.NA] * n, dtype="Int16")
        gdf_wgs["date_src"] = "undated"
        gdf_wgs["date_tier"] = np.int8(0)
        gdf_wgs["date_unc_d"] = pd.array([pd.NA] * n, dtype="Int16")

        valid_m = [m for m in matches if m is not None and not m.empty]
        if valid_m:
            all_m = pd.concat(valid_m, ignore_index=True)
            agg = all_m.groupby("poly_idx", sort=False).agg(
                start_doy=("doy", "min"), end_doy=("doy", "max"),
                start_date=("acq_date", "min"), end_date=("acq_date", "max"),
                n_pts_tot=("doy", "size"), frp_sum=("frp", "sum"),
                frp_max=("frp", "max"), frp_mean=("frp", "mean"),
            )
            idx = agg.index
            gdf_wgs.loc[idx, "start_date"] = agg["start_date"].values
            gdf_wgs.loc[idx, "end_date"] = agg["end_date"].values
            gdf_wgs.loc[idx, "start_doy"] = agg["start_doy"].astype("Int16").values
            gdf_wgs.loc[idx, "end_doy"] = agg["end_doy"].astype("Int16").values
            gdf_wgs.loc[idx, "duration_d"] = (agg["end_doy"] - agg["start_doy"] + 1).astype("Int16").values
            gdf_wgs.loc[idx, "n_pts_tot"] = agg["n_pts_tot"].astype(np.int32).values
            gdf_wgs.loc[idx, "frp_sum"] = agg["frp_sum"].round(1).astype(np.float32).values
            gdf_wgs.loc[idx, "frp_max"] = agg["frp_max"].round(1).astype(np.float32).values
            gdf_wgs.loc[idx, "frp_mean"] = agg["frp_mean"].round(1).astype(np.float32).values
            gdf_wgs.loc[idx, "date_tier"] = np.int8(1)
            gdf_wgs.loc[idx, "date_unc_d"] = np.int16(1)

            for tag, c_col, d_col in [("modis", "n_modis", "modis_start_doy"), ("viirs", "n_viirs", "viirs_start_doy")]:
                sub = all_m[all_m["sensor"] == tag]
                if not sub.empty:
                    sa = sub.groupby("poly_idx", sort=False).agg(cnt=("doy", "size"), fd=("doy", "min"))
                    gdf_wgs.loc[sa.index, c_col] = sa["cnt"].astype(np.int32).values
                    gdf_wgs.loc[sa.index, d_col] = sa["fd"].astype("Int16").values

            hm, hv = gdf_wgs["n_modis"] > 0, gdf_wgs["n_viirs"] > 0
            gdf_wgs.loc[hm & ~hv, "date_src"] = "MODIS"
            gdf_wgs.loc[~hm & hv, "date_src"] = "VIIRS"
            gdf_wgs.loc[hm & hv, "date_src"] = "MODIS+VIIRS"

            sm = all_m[["poly_idx", "doy"]].drop_duplicates().sort_values(["poly_idx", "doy"])
            multi_ids = sm.loc[sm["poly_idx"].eq(sm["poly_idx"].shift(1)) & ((sm["doy"] - sm["doy"].shift(1)) > X["episode_gap_days"]), "poly_idx"].unique()
            gdf_wgs.loc[multi_ids, "multi_epis"] = np.int8(1)

        # Tier 2: MCD64A1
        ms, me, mu = extract_mcd64(gdf_wgs, Path(P["raw_mcd64a1_dir"]) / f"mcd64a1_etr_ural_{year}.tif")
        gdf_wgs["mcd_start_doy"] = pd.array([pd.NA if v < 0 else int(v) for v in ms], dtype="Int16")
        gdf_wgs["mcd_end_doy"] = pd.array([pd.NA if v < 0 else int(v) for v in me], dtype="Int16")
        gdf_wgs["mcd_unc_d"] = pd.array([pd.NA if v < 0 else int(v) for v in mu], dtype="Int16")

        fill_mcd = (gdf_wgs["date_tier"] == 0) & gdf_wgs["mcd_start_doy"].notna()
        if fill_mcd.any():
            gdf_wgs.loc[fill_mcd, "date_tier"] = np.int8(2)
            gdf_wgs.loc[fill_mcd, "date_src"] = "MCD64A1"
            gdf_wgs.loc[fill_mcd, "start_doy"] = gdf_wgs.loc[fill_mcd, "mcd_start_doy"]
            gdf_wgs.loc[fill_mcd, "end_doy"] = gdf_wgs.loc[fill_mcd, "mcd_end_doy"]
            gdf_wgs.loc[fill_mcd, "duration_d"] = (gdf_wgs.loc[fill_mcd, "mcd_end_doy"] - gdf_wgs.loc[fill_mcd, "mcd_start_doy"] + 1).astype("Int16")
            gdf_wgs.loc[fill_mcd, "start_date"] = [doy_to_datestr(year, d) for d in gdf_wgs.loc[fill_mcd, "mcd_start_doy"]]
            gdf_wgs.loc[fill_mcd, "end_date"] = [doy_to_datestr(year, d) for d in gdf_wgs.loc[fill_mcd, "mcd_end_doy"]]
            gdf_wgs.loc[fill_mcd, "date_unc_d"] = gdf_wgs.loc[fill_mcd, "mcd_unc_d"]

        # Tier -1: Previous-year carry_over
        gdf_wgs["carry_over"] = np.int8(0)
        gdf_wgs["co_start_doy"] = pd.array([pd.NA] * n, dtype="Int16")
        gdf_wgs["co_start_date"] = None
        gdf_wgs["co_n_pts"] = np.int32(0)

        und_idx = np.where((gdf_wgs["date_tier"] == 0).values)[0]
        if year >= 2002 and len(und_idx) > 0:
            prev_yr = year - 1
            und_tree = shapely.STRtree(gdf_alb.geometry.values[und_idx])
            co_m = []
            pm = load_firms_high_nom(Path(P["raw_firms_modis_dir"]), prev_yr, "modis", X["roi_bbox_pad"], X["modis_min_conf"])
            if pm is not None:
                co_m.append(match_points(und_tree, pm, X["modis_buffer_m"], X["albers_crs"]))
            if prev_yr >= 2012:
                pv = load_firms_high_nom(Path(P["raw_firms_viirs_dir"]), prev_yr, "viirs", X["roi_bbox_pad"], X["modis_min_conf"])
                if pv is not None:
                    co_m.append(match_points(und_tree, pv, X["viirs_buffer_m"], X["albers_crs"]))
            valid_co = [m for m in co_m if m is not None and not m.empty]
            if valid_co:
                all_co = pd.concat(valid_co, ignore_index=True)
                co_agg = all_co.groupby("poly_idx", sort=False).agg(cnt=("doy", "size"), md=("doy", "min"), mdt=("acq_date", "min"))
                orig_rows = und_idx[co_agg.index.values]
                gdf_wgs.loc[orig_rows, "carry_over"] = np.int8(1)
                gdf_wgs.loc[orig_rows, "co_start_doy"] = co_agg["md"].astype("Int16").values
                gdf_wgs.loc[orig_rows, "co_start_date"] = co_agg["mdt"].values
                gdf_wgs.loc[orig_rows, "co_n_pts"] = co_agg["cnt"].astype(np.int32).values
                gdf_wgs.loc[orig_rows, "date_src"] = "carry_over"
                gdf_wgs.loc[orig_rows, "date_tier"] = np.int8(-1)
                gdf_wgs.loc[orig_rows, "date_unc_d"] = np.int16(1)

        gdf_wgs.to_file(out_fp, driver="GPKG", engine="pyogrio")
        print(f"[{year}] Done in {time.time() - t0:.1f}s | T1={(gdf_wgs['date_tier']==1).sum():,}, T2={(gdf_wgs['date_tier']==2).sum():,}, CO={(gdf_wgs['date_tier']==-1).sum():,}")
        del gdf_wgs, gdf_alb
        gc.collect()


if __name__ == "__main__":
    main()
