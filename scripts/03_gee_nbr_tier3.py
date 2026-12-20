"""Step 3: Optical NBR dating (Tier 3) & pre_season_NBR flagging.
Supports two modes:
  --mode export : Submit 16-day Landsat/Sentinel-2 NBR extraction tasks to Google Earth Engine.
  --mode apply  : Apply validated NBR drop rules (summer forest2000_pct >= 70% gating) to produce v5 yearly files.
"""
import argparse
import datetime
import glob
import math
import time
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
import yaml


def doy_to_datestr(year: int, doy: int) -> str:
    return (datetime.date(int(year), 1, 1) + datetime.timedelta(days=int(doy) - 1)).strftime("%Y-%m-%d")


def apply_nbr_rules(cfg: dict, overwrite: bool = False):
    P, X = cfg["paths"], cfg["params"]
    in_dir = Path(P["step2_firms_mcd_co_dir"])
    nbr_dir = Path(P["raw_nbr_csv_dir"])
    out_dir = Path(P["step3_v5_yearly_dir"])
    out_dir.mkdir(parents=True, exist_ok=True)

    for year in range(X["start_year"], X["end_year"] + 1):
        in_fp = in_dir / f"fires_rf_forest_{year}_v2.gpkg"
        out_fp = out_dir / f"fires_rf_forest_{year}_v5_final.gpkg"
        if not in_fp.exists() or (out_fp.exists() and not overwrite):
            continue

        t0 = time.time()
        gdf = gpd.read_file(in_fp, engine="pyogrio")
        n = len(gdf)
        gdf["nbr_dnbr"] = np.nan
        gdf["nbr_summer_dnbr"] = np.nan
        gdf["nbr_pre_doy"] = pd.array([pd.NA] * n, dtype="Int16")
        gdf["nbr_post_doy"] = pd.array([pd.NA] * n, dtype="Int16")

        csvs = sorted(glob.glob(str(nbr_dir / f"*{year}*.csv")))
        if csvs:
            nbr_df = pd.concat([pd.read_csv(f) for f in csvs], ignore_index=True).drop_duplicates("fire_id")
            # 11 seasonal windows: DOY 91..251 (centers 99..259, Apr 1 - Sep 23)
            win_cols = sorted([c for c in nbr_df.columns if c.startswith("nbr_") and c[4:].isdigit() and 91 <= int(c[4:]) <= 251])
            win_doys = np.array([int(c[4:]) + 8 for c in win_cols], dtype=np.float32)

            vals = nbr_df[win_cols].apply(pd.to_numeric, errors="coerce").values
            vals[(vals < -1.0) | (vals > 1.0)] = np.nan

            summer_dnbr = pd.to_numeric(nbr_df.get("summer_dnbr", np.nan), errors="coerce").values
            f2000_map = dict(zip(gdf["fire_id"], gdf["forest2000_pct"]))
            rec = {}

            for i, fid in enumerate(nbr_df["fire_id"].astype(str).values):
                row = vals[i]
                idx = np.where(~np.isnan(row))[0]
                sd = float(summer_dnbr[i]) if not np.isnan(summer_dnbr[i]) else np.nan
                best_dnbr, pre_d, post_d, est_d, unc_d = np.nan, None, None, None, None

                if len(idx) >= 2:
                    drops = row[idx[:-1]] - row[idx[1:]]
                    k = int(np.argmax(drops))
                    dnbr = float(drops[k])
                    d_pre, d_post = int(win_doys[idx[k]]), int(win_doys[idx[k + 1]])
                    gap = d_post - d_pre
                    persist_ok = True
                    if k + 2 < len(idx):
                        persist_ok = (row[idx[k]] - row[idx[k + 2]]) >= X["nbr_persist_min"]

                    if dnbr >= X["nbr_dnbr_min"] and gap <= X["nbr_max_gap_days"] and persist_ok:
                        mid_doy = int(round(0.5 * (d_pre + d_post)))
                        month = (datetime.date(year, 1, 1) + datetime.timedelta(days=mid_doy - 1)).month
                        f_pct = f2000_map.get(fid, 0.0)
                        # Empirical gating: Apr-May unrestricted; Jun-Sep requires forest2000_pct >= 70%
                        if month in (4, 5) or (month in (6, 7, 8, 9) and f_pct >= X["nbr_summer_forest_min"]):
                            best_dnbr, pre_d, post_d, est_d = round(dnbr, 3), d_pre, d_post, mid_doy
                            unc_d = int(math.ceil(gap / 2.0))

                rec[fid] = (best_dnbr, sd, pre_d, post_d, est_d, unc_d)

            src_tag = "Landsat_S2_NBR" if year >= 2016 else "Landsat_NBR"
            for i, fid in enumerate(gdf["fire_id"].values):
                if gdf.at[i, "date_tier"] != 0 or fid not in rec:
                    continue
                dnbr, sd, pre_d, post_d, est_d, unc_d = rec[fid]
                if not np.isnan(sd):
                    gdf.at[i, "nbr_summer_dnbr"] = round(sd, 3)
                if est_d is not None:
                    gdf.at[i, "date_tier"] = np.int8(3)
                    gdf.at[i, "date_src"] = src_tag
                    gdf.at[i, "start_doy"] = np.int16(est_d)
                    gdf.at[i, "end_doy"] = np.int16(est_d)
                    gdf.at[i, "duration_d"] = np.int16(1)
                    gdf.at[i, "start_date"] = doy_to_datestr(year, est_d)
                    gdf.at[i, "end_date"] = doy_to_datestr(year, est_d)
                    gdf.at[i, "date_unc_d"] = np.int16(unc_d)
                    gdf.at[i, "nbr_dnbr"] = dnbr
                    gdf.at[i, "nbr_pre_doy"] = np.int16(pre_d)
                    gdf.at[i, "nbr_post_doy"] = np.int16(post_d)
                elif not np.isnan(sd) and sd >= X["pre_season_dnbr_min"]:
                    gdf.at[i, "date_src"] = "pre_season_NBR"

        gdf.to_file(out_fp, driver="GPKG", engine="pyogrio")
        print(f"[{year}] Done in {time.time() - t0:.1f}s | Tier 3={(gdf['date_tier']==3).sum():,}, pre_season={(gdf['date_src']=='pre_season_NBR').sum():,}")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", default="config.yaml")
    parser.add_argument("--mode", choices=["apply"], default="apply")
    parser.add_argument("--overwrite", action="store_true")
    args = parser.parse_args()
    cfg = yaml.safe_load(Path(args.config).read_text(encoding="utf-8"))
    apply_nbr_rules(cfg, overwrite=args.overwrite)


if __name__ == "__main__":
    main()
