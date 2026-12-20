"""Step 6: Generate summary_2001_2024_v6_final.csv and publication figures (fig1-fig3, fig5)."""
import argparse
import os
from pathlib import Path

import matplotlib.patches as patches
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
import numpy as np
import pandas as pd
import pyogrio
import yaml


def calc_summary_row(sub: pd.DataFrame, year_label: str) -> dict:
    m_co = sub["date_tier"] == -1
    m_noco = ~m_co
    m_dat = sub["date_tier"].isin([1, 2, 3, 4])
    a_tot = sub["area_ha"].sum()
    a_co = sub.loc[m_co, "area_ha"].sum()
    a_noco = sub.loc[m_noco, "area_ha"].sum()
    a_dat = sub.loc[m_dat, "area_ha"].sum()

    def src_area(names):
        return round(float(sub.loc[sub["date_src"].isin(names), "area_ha"].sum()), 2)

    return {
        "fire_year": year_label,
        "n_poly_total": int(len(sub)),
        "n_poly_noco": int(m_noco.sum()),
        "n_poly_dated": int(m_dat.sum()),
        "n_poly_t1": int((sub["date_tier"] == 1).sum()),
        "n_poly_t2": int((sub["date_tier"] == 2).sum()),
        "n_poly_t3": int((sub["date_tier"] == 3).sum()),
        "n_poly_t4": int((sub["date_tier"] == 4).sum()),
        "n_poly_t0": int((sub["date_tier"] == 0).sum()),
        "n_poly_co": int(m_co.sum()),
        "area_total_ha": round(float(a_tot), 2),
        "area_noco_ha": round(float(a_noco), 2),
        "area_dated_ha": round(float(a_dat), 2),
        "area_firms_high_ha": src_area(["MODIS", "VIIRS", "MODIS+VIIRS"]),
        "area_firms_low_ha": src_area(["FIRMS_low_conf"]),
        "area_mcd64a1_ha": src_area(["MCD64A1"]),
        "area_firecci51_ha": src_area(["FireCCI51"]),
        "area_fireccis311_ha": src_area(["FireCCIS311"]),
        "area_nbr_ha": src_area(["Landsat_NBR", "Landsat_S2_NBR"]),
        "area_inherit_500m_ha": src_area(["spatial_inherit_500m"]),
        "area_pre_season_ha": src_area(["pre_season_NBR"]),
        "area_undated_ha": src_area(["undated"]),
        "area_co_ha": round(float(a_co), 2),
        "pct_dated_noco": round(float(a_dat / a_noco * 100), 2) if a_noco > 0 else 0.0,
        "pct_dated_total": round(float(a_dat / a_tot * 100), 2) if a_tot > 0 else 0.0,
        "pct_co_total": round(float(a_co / a_tot * 100), 2) if a_tot > 0 else 0.0,
    }


def save_fig(fig, out_dir: Path, name: str):
    for ext in ("png", "pdf"):
        fig.savefig(out_dir / f"{name}.{ext}", bbox_inches="tight", dpi=300)
    plt.close(fig)
    print(f"  Saved {name}.png / .pdf")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", default="config.yaml")
    args = parser.parse_args()

    cfg = yaml.safe_load(Path(args.config).read_text(encoding="utf-8"))
    P = cfg["paths"]
    master_fp = Path(P["v6_master_gpkg"])
    out_csv = Path(P["summary_csv"])
    fig_dir = Path(P["figures_dir"])
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    fig_dir.mkdir(parents=True, exist_ok=True)

    cols = ["fire_year", "area_ha", "cent_lon", "cent_lat", "forest2000_pct", "date_tier", "date_src", "start_doy"]
    df = pyogrio.read_dataframe(master_fp, columns=cols, read_geometry=False)
    df["fire_year"] = pd.to_numeric(df["fire_year"], errors="coerce").astype(int)
    df["area_ha"] = pd.to_numeric(df["area_ha"], errors="coerce").astype(float)
    df["date_tier"] = pd.to_numeric(df["date_tier"], errors="coerce").astype(int)
    df["start_doy"] = pd.to_numeric(df["start_doy"], errors="coerce")

    # 1. Summary CSV
    rows = [calc_summary_row(g, str(yr)) for yr, g in df.groupby("fire_year")]
    rows.append(calc_summary_row(df, "TOTAL"))
    pd.DataFrame(rows).to_csv(out_csv, index=False, encoding="utf-8")
    print(f"Saved summary CSV: {out_csv}")

    # 2. Figures
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 10, "savefig.dpi": 300,
        "axes.spines.top": False, "axes.spines.right": False,
    })

    # Fig 1: Spatial distribution
    noco = df[df["date_tier"] != -1].copy()
    noco["is_dated"] = noco["date_tier"].isin([1, 2, 3, 4])
    lon_bins, lat_bins = np.arange(27.5, 67.0, 0.5), np.arange(49.5, 70.5, 0.5)
    tot_g, _, _ = np.histogram2d(noco["cent_lat"], noco["cent_lon"], bins=[lat_bins, lon_bins], weights=noco["area_ha"])
    dat_g, _, _ = np.histogram2d(noco.loc[noco["is_dated"], "cent_lat"], noco.loc[noco["is_dated"], "cent_lon"],
                                 bins=[lat_bins, lon_bins], weights=noco.loc[noco["is_dated"], "area_ha"])
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13, 5.4), constrained_layout=True)
    im1 = ax1.pcolormesh(lon_bins, lat_bins, np.where(tot_g > 0, tot_g / 1000.0, np.nan),
                         norm=LogNorm(vmin=0.05, vmax=np.nanmax(tot_g / 1000.0)), cmap="YlOrRd")
    ax1.set_title("a) Cumulative burned area (2001–2024)", fontweight="bold", loc="left")
    fig.colorbar(im1, ax=ax1, shrink=0.88, label="Burned area, k ha (log scale)")
    im2 = ax2.pcolormesh(lon_bins, lat_bins, np.where(tot_g >= 100.0, dat_g / np.maximum(tot_g, 1e-9) * 100.0, np.nan),
                         vmin=0, vmax=100, cmap="RdYlGn")
    ax2.set_title("b) Dated share (Tiers 1–4, cells >= 100 ha)", fontweight="bold", loc="left")
    fig.colorbar(im2, ax=ax2, shrink=0.88, label="Dated area, %")
    for ax in (ax1, ax2):
        ax.set_xlabel("Longitude, °E")
        ax.set_ylabel("Latitude, °N")
        ax.set_xlim(27.5, 66.5)
        ax.set_ylim(49.5, 70.0)
        ax.grid(True, linestyle=":", alpha=0.4)
    save_fig(fig, fig_dir, "fig1_spatial_distribution")

    # Fig 3: Inter-annual & intra-seasonal dynamics
    years = np.arange(2001, 2025)
    piv = df.pivot_table(index="fire_year", columns="date_tier", values="area_ha", aggfunc="sum", fill_value=0.0) / 1e6
    for t in [1, 2, 3, 4, 0, -1]:
        if t not in piv.columns:
            piv[t] = 0.0
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.5, 4.8), gridspec_kw={"width_ratios": [1.65, 1.0]}, constrained_layout=True)
    colors = {1: "#2E7D32", 2: "#1976D2", 3: "#F57C00", 4: "#7B1FA2", 0: "#BDBDBD", -1: "#ECEFF1"}
    labels = {1: "Tier 1: FIRMS", 2: "Tier 2: MCD64A1+FireCCI", 3: "Tier 3: NBR",
              4: "Tier 4: Inherit 500m", 0: "Tier 0: Undated", -1: "Tier -1: carry_over"}
    bottom = np.zeros(len(years))
    for t in [1, 2, 3, 4, 0, -1]:
        vals = piv.loc[years, t].values
        ax1.bar(years, vals, bottom=bottom, color=colors[t], label=labels[t],
                hatch="///" if t == -1 else None, edgecolor="#607D8B" if t == -1 else "none", width=0.78)
        bottom += vals
    ylim_top = ax1.get_ylim()[1]
    ax1.axvline(2011.5, color="#333333", linestyle="--", lw=1.1)
    ax1.text(2011.7, ylim_top * 0.93, "VIIRS 375 m\n(2012)", fontsize=8, va="top")
    ax1.axvline(2015.5, color="#333333", linestyle=":", lw=1.1)
    ax1.text(2015.7, ylim_top * 0.60, "Sentinel-2\n(2016)", fontsize=8, va="top")
    ax1.set_title("a) Inter-annual burned area by dating tier (v6_final)", fontweight="bold", loc="left")
    ax1.set_xlabel("Year")
    ax1.set_ylabel("Burned area, M ha")
    ax1.set_xticks(years[::2])
    ax1.grid(axis="y", linestyle=":", alpha=0.4)
    ax1.legend(frameon=False, loc="upper right", fontsize=8)

    df_m = df[df["date_tier"].isin([1, 3]) & df["start_doy"].notna()].copy()
    df_m["month"] = (pd.to_datetime(df_m["fire_year"].astype(str), format="%Y") + pd.to_timedelta(df_m["start_doy"] - 1, unit="D")).dt.month
    months, m_names = [4, 5, 6, 7, 8, 9], ["Apr", "May", "Jun", "Jul", "Aug", "Sep"]
    t1_s = df_m[(df_m["date_tier"] == 1) & df_m["month"].isin(months)]
    t3_s = df_m[(df_m["date_tier"] == 3) & df_m["month"].isin(months)]
    t1_p = [len(t1_s[t1_s["month"] == m]) / len(t1_s) * 100 for m in months]
    t3_p = [len(t3_s[t3_s["month"] == m]) / len(t3_s) * 100 for m in months]
    x, w = np.arange(len(months)), 0.36
    ax2.bar(x - w / 2, t1_p, width=w, color="#2E7D32", label="Tier 1 (FIRMS)")
    ax2.bar(x + w / 2, t3_p, width=w, color="#F57C00", label="Tier 3 (NBR)")
    ax2.set_title("b) Intra-seasonal profile (Apr–Sep)", fontweight="bold", loc="left")
    ax2.set_xticks(x)
    ax2.set_xticklabels(m_names)
    ax2.set_ylabel("Share of polygons, %")
    ax2.grid(axis="y", linestyle=":", alpha=0.4)
    ax2.legend(frameon=False, loc="upper right")
    save_fig(fig, fig_dir, "fig3_temporal_dynamics")


if __name__ == "__main__":
    main()
