"""Step 5: Cross-validation of FireCCI51, FireCCIS311, MCD64A1, and VIIRS vs MODIS
against single-episode Tier 1 (multi_epis == 0) reference polygons.
"""
import argparse
import gc
from pathlib import Path

import numpy as np
import pandas as pd
import pyogrio
import rasterio
import shapely
import yaml


def print_metrics(label: str, diff: np.ndarray):
    if len(diff) == 0:
        print(f"{label:<36} no matches")
        return
    ae = np.abs(diff)
    print(
        f"{label:<36} n={len(diff):>6,} | MedDiff={np.median(diff):>+5.1f}d | Bias={np.mean(diff):>+6.2f}d | "
        f"MedAE={np.median(ae):>4.1f}d | MAE={np.mean(ae):>5.2f}d | "
        f"±1d={(ae<=1).mean()*100:>4.1f}% | ±3d={(ae<=3).mean()*100:>4.1f}% | "
        f"±7d={(ae<=7).mean()*100:>4.1f}% | ±14d={(ae<=14).mean()*100:>4.1f}%"
    )


def validate_cci_year(v6_fp: Path, tif_path: Path):
    if not v6_fp.exists() or not tif_path.exists():
        return np.array([], dtype=np.float32)
    gdf = pyogrio.read_dataframe(v6_fp, columns=["date_tier", "date_src", "start_doy", "multi_epis"])
    sd = pd.to_numeric(gdf["start_doy"], errors="coerce")
    me = pd.to_numeric(gdf["multi_epis"], errors="coerce").fillna(0).astype(np.int8)
    t1 = gdf[(gdf["date_tier"] == 1) & (gdf["date_src"] != "FIRMS_low_conf") & (me == 0) & sd.notna()].reset_index(drop=True)
    if t1.empty:
        return np.array([], dtype=np.float32)

    with rasterio.open(tif_path) as src:
        tr, b1 = src.transform, src.read(1)

    geoms = t1.geometry.values
    out_s = np.full(len(geoms), -1, dtype=np.int16)
    rows, cols = np.where((b1 > 0) & (b1 <= 366))
    if len(rows) > 0:
        xs, ys = tr.c + (cols + 0.5) * tr.a, tr.f + (rows + 0.5) * tr.e
        gi, pi = shapely.STRtree(shapely.points(xs, ys)).query(geoms, predicate="intersects")
        if len(gi) > 0:
            s_min = pd.Series(b1[rows, cols][pi].astype(np.int16)).groupby(gi).min()
            out_s[s_min.index.values] = s_min.values

    hit = out_s > 0
    if not np.any(hit):
        return np.array([], dtype=np.float32)
    return out_s[hit].astype(np.float32) - pd.to_numeric(t1.loc[hit, "start_doy"]).values.astype(np.float32)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", default="config.yaml")
    args = parser.parse_args()

    cfg = yaml.safe_load(Path(args.config).read_text(encoding="utf-8"))
    P, X = cfg["paths"], cfg["params"]
    master_fp = Path(P["v6_master_gpkg"])
    v6_dir = Path(P["step4_v6_yearly_dir"])
    cci_dir = Path(P["raw_firecci_dir"])

    if master_fp.exists():
        df = pyogrio.read_dataframe(
            master_fp,
            columns=["date_tier", "date_src", "start_doy", "modis_start_doy", "viirs_start_doy", "mcd_start_doy", "multi_epis"],
            read_geometry=False,
        )
        me0 = pd.to_numeric(df["multi_epis"], errors="coerce").fillna(0) == 0

        mv = df[(df["date_src"] == "MODIS+VIIRS") & me0 & df["modis_start_doy"].notna() & df["viirs_start_doy"].notna()]
        print_metrics("FIRMS (VIIRS vs MODIS, single-ep)", (mv["modis_start_doy"].astype(float) - mv["viirs_start_doy"].astype(float)).values)

        fm = df[(df["date_tier"] == 1) & (df["date_src"] != "FIRMS_low_conf") & me0 & df["mcd_start_doy"].notna() & df["start_doy"].notna()]
        print_metrics("MCD64A1 vs FIRMS (single-ep)", (fm["mcd_start_doy"].astype(float) - fm["start_doy"].astype(float)).values)
        del df
        gc.collect()

    diffs_51 = [validate_cci_year(v6_dir / f"fires_rf_forest_{y}_v6_final.gpkg", cci_dir / f"firecci51_etr_ural_{y}.tif") for y in range(2001, 2021)]
    diffs_51 = np.concatenate([d for d in diffs_51 if len(d) > 0]) if any(len(d) > 0 for d in diffs_51) else np.array([])
    print_metrics("ESA FireCCI51 2001-2020 (single-ep)", diffs_51)

    diffs_311 = [validate_cci_year(v6_dir / f"fires_rf_forest_{y}_v6_final.gpkg", cci_dir / f"fireccis311_etr_ural_{y}.tif") for y in range(2021, 2025)]
    diffs_311 = np.concatenate([d for d in diffs_311 if len(d) > 0]) if any(len(d) > 0 for d in diffs_311) else np.array([])
    print_metrics("ESA FireCCIS311 2021-2024 (single-ep)", diffs_311)


if __name__ == "__main__":
    main()
