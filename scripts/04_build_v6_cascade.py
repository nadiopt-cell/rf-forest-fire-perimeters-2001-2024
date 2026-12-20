"""Step 4: Assemble v6_final yearly GeoPackages and unified master GeoPackage.
Adds Tier 1b (FIRMS_low_conf), Tier 2 (ESA FireCCI51 / FireCCIS311), and Tier 4 (spatial_inherit_500m).
"""
import argparse
import gc
import glob
import os
import tempfile
import time
from pathlib import Path

import numpy as np
import pandas as pd
import pyogrio
import rasterio
import shapely
import yaml


def doy_to_date_str(year: int, doy):
    if pd.isna(doy) or doy <= 0 or doy > 366:
        return None
    return (pd.Timestamp(year=int(year), month=1, day=1) + pd.Timedelta(days=int(doy) - 1)).strftime("%Y-%m-%d")


def load_low_conf_firms_year(firms_dirs, year: int, bbox_pad):
    parts = []
    yr_str = str(year)
    for d in firms_dirs:
        if not os.path.exists(d):
            continue
        all_f = sorted(glob.glob(os.path.join(d, "**", "*.csv"), recursive=True))
        files = [f for f in all_f if yr_str in os.path.basename(f)] or all_f
        for fp in files:
            hdr = pd.read_csv(fp, nrows=0).columns
            use = [c for c in hdr if c.lower() in ("acq_date", "date", "longitude", "lon", "latitude", "lat", "confidence", "conf")]
            if len(use) < 4:
                continue
            df = pd.read_csv(fp, usecols=use, low_memory=False)
            cols_low = {c.lower(): c for c in df.columns}
            date_col = cols_low.get("acq_date") or cols_low.get("date")
            lon_col = cols_low.get("longitude") or cols_low.get("lon")
            lat_col = cols_low.get("latitude") or cols_low.get("lat")
            conf_col = cols_low.get("confidence") or cols_low.get("conf")

            m_yr = df[date_col].astype(str).str.startswith(yr_str)
            if not m_yr.any():
                continue
            sub = df.loc[m_yr]
            c_str = sub[conf_col].astype(str).str.strip().str.lower()
            c_num = pd.to_numeric(c_str, errors="coerce")
            is_low = (c_str == "l") | (c_str == "low") | (c_num.notna() & (c_num < 30))
            if not is_low.any():
                continue
            sub = sub.loc[is_low]
            dt = pd.to_datetime(sub[date_col], errors="coerce")
            lon = pd.to_numeric(sub[lon_col], errors="coerce")
            lat = pd.to_numeric(sub[lat_col], errors="coerce")
            ok = dt.notna() & lon.between(bbox_pad[0], bbox_pad[2]) & lat.between(bbox_pad[1], bbox_pad[3])
            if ok.any():
                parts.append(pd.DataFrame({
                    "lon": lon.loc[ok].values,
                    "lat": lat.loc[ok].values,
                    "doy": dt.loc[ok].dt.dayofyear.values.astype(np.int16),
                }))
    return pd.concat(parts, ignore_index=True) if parts else None


def extract_cci_for_geoms(geoms, tif_path: Path, min_conf: int = 1):
    n = len(geoms)
    out_s = np.full(n, -1, dtype=np.int16)
    out_e = np.full(n, -1, dtype=np.int16)
    if n == 0 or not tif_path.exists():
        return out_s, out_e

    with rasterio.open(tif_path) as src:
        tr = src.transform
        b1, b2, b3 = src.read(1), src.read(2), src.read(3)

    rows, cols = np.where((b1 > 0) & (b1 <= 366) & (b3 >= min_conf))
    if len(rows) > 0:
        xs = tr.c + (cols + 0.5) * tr.a
        ys = tr.f + (rows + 0.5) * tr.e
        px_s, px_e = b1[rows, cols].astype(np.int16), b2[rows, cols].astype(np.int16)
        pt_tree = shapely.STRtree(shapely.points(xs, ys))
        gi, pi = pt_tree.query(geoms, predicate="intersects")
        if len(gi) > 0:
            m = pd.DataFrame({"g": gi.astype(np.int32), "s": px_s[pi], "e": px_e[pi]})
            grp = m.groupby("g", sort=False)
            s_min, e_max = grp["s"].min(), grp["e"].max()
            out_s[s_min.index.values] = s_min.values.astype(np.int16)
            out_e[s_min.index.values] = e_max.values.astype(np.int16)

    miss = np.where(out_s < 0)[0]
    if len(miss) > 0:
        rp = shapely.point_on_surface(geoms[miss])
        cc = np.floor((shapely.get_x(rp) - tr.c) / tr.a).astype(np.int32)
        rr = np.floor((shapely.get_y(rp) - tr.f) / tr.e).astype(np.int32)
        ok = (rr >= 0) & (rr < b1.shape[0]) & (cc >= 0) & (cc < b1.shape[1])
        if np.any(ok):
            m_ok = miss[ok]
            vs, ve, vc = b1[rr[ok], cc[ok]], b2[rr[ok], cc[ok]], b3[rr[ok], cc[ok]]
            hit = (vs > 0) & (vs <= 366) & (vc >= min_conf)
            if np.any(hit):
                out_s[m_ok[hit]] = vs[hit]
                out_e[m_ok[hit]] = np.where(ve[hit] > 0, ve[hit], vs[hit])
    return out_s, out_e


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", default="config.yaml")
    parser.add_argument("--overwrite", action="store_true")
    args = parser.parse_args()

    cfg = yaml.safe_load(Path(args.config).read_text(encoding="utf-8"))
    P, X = cfg["paths"], cfg["params"]
    v5_dir = Path(P["step3_v5_yearly_dir"])
    v6_dir = Path(P["step4_v6_yearly_dir"])
    v6_dir.mkdir(parents=True, exist_ok=True)
    master_fp = Path(P["v6_master_gpkg"])
    master_fp.parent.mkdir(parents=True, exist_ok=True)

    firms_dirs = [P["raw_firms_modis_dir"], P["raw_firms_viirs_dir"]]
    cci_dir = Path(P["raw_firecci_dir"])

    for year in range(X["start_year"], X["end_year"] + 1):
        v5_fp = v5_dir / f"fires_rf_forest_{year}_v5_final.gpkg"
        v6_fp = v6_dir / f"fires_rf_forest_{year}_v6_final.gpkg"
        if not v5_fp.exists() or (v6_fp.exists() and not args.overwrite):
            continue

        t0 = time.time()
        gdf = pyogrio.read_dataframe(v5_fp)
        cand_mask = gdf["date_tier"] == 0
        if not X["allow_pre_season_update"]:
            cand_mask &= gdf["date_src"] != "pre_season_NBR"

        # 1. FIRMS low-conf (Tier 1b)
        cand_idx = np.where(cand_mask.values)[0]
        firms_df = load_low_conf_firms_year(firms_dirs, year, X["roi_bbox_pad"])
        if len(cand_idx) > 0 and firms_df is not None and not firms_df.empty:
            pt_tree = shapely.STRtree(shapely.points(firms_df["lon"].values, firms_df["lat"].values))
            gi, pi = pt_tree.query(gdf.geometry.values[cand_idx], predicate="intersects")
            if len(gi) > 0:
                grp = pd.DataFrame({"g": gi, "doy": firms_df["doy"].values[pi]}).groupby("g", sort=False)["doy"]
                s_min, e_max = grp.min(), grp.max()
                hit = cand_idx[s_min.index.values]
                gdf.loc[hit, "date_tier"] = 1
                gdf.loc[hit, "date_src"] = "FIRMS_low_conf"
                gdf.loc[hit, "start_doy"] = s_min.values.astype(np.int16)
                gdf.loc[hit, "end_doy"] = e_max.values.astype(np.int16)
                gdf.loc[hit, "start_date"] = [doy_to_date_str(year, d) for d in s_min.values]
                gdf.loc[hit, "end_date"] = [doy_to_date_str(year, d) for d in e_max.values]
                cand_mask.iloc[hit] = False

        # 2. ESA FireCCI51 (2001-2020) / FireCCIS311 (2021-2024)
        cand_idx = np.where(cand_mask.values)[0]
        cci_tif = cci_dir / (f"firecci51_etr_ural_{year}.tif" if year <= 2020 else f"fireccis311_etr_ural_{year}.tif")
        cci_src = "FireCCI51" if year <= 2020 else "FireCCIS311"
        if len(cand_idx) > 0 and cci_tif.exists():
            s_cci, e_cci = extract_cci_for_geoms(gdf.geometry.values[cand_idx], cci_tif, min_conf=X["cci_min_conf"])
            hit_loc = np.where(s_cci > 0)[0]
            if len(hit_loc) > 0:
                hit = cand_idx[hit_loc]
                sv = s_cci[hit_loc]
                ev = np.where(e_cci[hit_loc] >= sv, e_cci[hit_loc], sv)
                gdf.loc[hit, "date_tier"] = 2
                gdf.loc[hit, "date_src"] = cci_src
                gdf.loc[hit, "start_doy"] = sv
                gdf.loc[hit, "end_doy"] = ev
                gdf.loc[hit, "start_date"] = [doy_to_date_str(year, d) for d in sv]
                gdf.loc[hit, "end_date"] = [doy_to_date_str(year, d) for d in ev]
                cand_mask.iloc[hit] = False

        # 3. Spatial inheritance (Tier 4, <= 500 m from single-episode Tier 1)
        cand_idx = np.where(cand_mask.values)[0]
        me_col = pd.to_numeric(gdf["multi_epis"], errors="coerce").fillna(0).astype(np.int8)
        sd_col = pd.to_numeric(gdf["start_doy"], errors="coerce")
        donor_idx = np.where(((gdf["date_tier"] == 1) & (gdf["date_src"] != "FIRMS_low_conf") & (me_col == 0) & sd_col.notna()).values)[0]

        if len(cand_idx) > 0 and len(donor_idx) > 0:
            donors_alb = gdf.geometry.iloc[donor_idx].to_crs(X["albers_crs"]).values
            cands_alb = gdf.geometry.iloc[cand_idx].to_crs(X["albers_crs"]).values
            ci, di = shapely.STRtree(donors_alb).query(cands_alb, predicate="dwithin", distance=X["inherit_radius_m"])
            if len(ci) > 0:
                dists = shapely.distance(cands_alb[ci], donors_alb[di])
                nearest = pd.DataFrame({"ci": ci, "di": di, "dist": dists}).sort_values("dist").drop_duplicates("ci", keep="first")
                hit = cand_idx[nearest["ci"].values]
                don = donor_idx[nearest["di"].values]
                gdf.loc[hit, "date_tier"] = 4
                gdf.loc[hit, "date_src"] = f"spatial_inherit_{int(X['inherit_radius_m'])}m"
                gdf.loc[hit, "start_doy"] = gdf.loc[don, "start_doy"].values
                gdf.loc[hit, "end_doy"] = gdf.loc[don, "end_doy"].values
                gdf.loc[hit, "start_date"] = gdf.loc[don, "start_date"].values
                gdf.loc[hit, "end_date"] = gdf.loc[don, "end_date"].values

        pyogrio.write_dataframe(gdf, v6_fp, driver="GPKG")
        print(f"[{year}] Saved v6_final in {time.time() - t0:.1f}s")
        del gdf
        gc.collect()

    # Assemble unified master GeoPackage
    with tempfile.TemporaryDirectory() as tmpdir:
        tmp_master = Path(tmpdir) / master_fp.name
        for i, year in enumerate(range(X["start_year"], X["end_year"] + 1)):
            y_fp = v6_dir / f"fires_rf_forest_{year}_v6_final.gpkg"
            if not y_fp.exists():
                continue
            g = pyogrio.read_dataframe(y_fp)
            pyogrio.write_dataframe(g, tmp_master, driver="GPKG", layer="fires_rf_forest_2001_2024_v6_final", append=(i > 0))
            del g
            gc.collect()
        if tmp_master.exists():
            os.replace(tmp_master, master_fp)
            print(f"Master saved: {master_fp} ({master_fp.stat().st_size / 1e9:.2f} GB)")


if __name__ == "__main__":
    main()
