"""Reproduce the four publication figures of the v4_final dataset article.

Outputs PNG (300 dpi) and PDF versions of:

* ``fig1_spatial_distribution`` - spatial distribution over European Russia and the Urals;
* ``fig2_workflow`` - flowchart of the multi-tier dating hierarchy;
* ``fig3_temporal_dynamics`` - inter-annual and seasonal burned-area dynamics;
* ``fig4_validation_nbr`` - NBR vs FIRMS cross-validation and summer tree-cover gating.

All labels are kept in the final Russian wording used in the article, including
*доля древесного покрова в контуре* (polygon tree-cover fraction) and
*непироген. помехи* (non-pyrogenic spectral interference). The script reads
only attributes from the GeoPackage (``read_geometry=False``).

Example::

    python src/make_figures.py \
        --gpkg data/fires_rf_forest_2001_2024_v4_final.gpkg \
        --val-dir data/nbr_val_firms_2001_2024 \
        --out-dir figures
"""
from __future__ import annotations

import argparse
import sys
import tempfile
import urllib.request
from pathlib import Path
from typing import Sequence

import matplotlib
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import matplotlib.patheffects as pe
import numpy as np
import pandas as pd
import pyogrio
from matplotlib.colors import LogNorm
from matplotlib.ticker import FuncFormatter

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from src import load_config

cfg = load_config()

NE_URL = "https://raw.githubusercontent.com/nvkelso/natural-earth-vector/master/geojson/ne_50m_admin_0_countries.geojson"

STYLE = {
    "font.family": "DejaVu Sans",
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.labelsize": 9.5,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "legend.fontsize": 8.2,
    "axes.edgecolor": "#333333",
    "axes.linewidth": 0.8,
    "figure.dpi": 120,
    "savefig.dpi": 300,
    "pdf.fonttype": 42,
}


def save_fig(fig: plt.Figure, out_dir: Path, basename: str) -> tuple[Path, Path]:
    png_path = out_dir / f"{basename}.png"
    pdf_path = out_dir / f"{basename}.pdf"
    fig.savefig(png_path, dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(pdf_path, bbox_inches="tight", facecolor="white")
    print(f"Сохранено: {basename}.png и {basename}.pdf")
    return png_path, pdf_path


def load_master(gpkg: str | Path, layer: str | None = None) -> pd.DataFrame:
    print(f"Читаем атрибуты мастер-датасета: {gpkg}")
    df = pyogrio.read_dataframe(gpkg, layer=layer, read_geometry=False)
    print(f"Загружено строк: {len(df):,} | Площадь: {df['area_ha'].sum() / 1e6:.2f} млн га")
    return df


def load_validation_csvs(val_dir: str | Path) -> pd.DataFrame:
    val_dir = Path(val_dir)
    csv_files = sorted(val_dir.glob("*.csv")) if val_dir.exists() else []
    if not csv_files:
        raise FileNotFoundError(
            f"Не найдены CSV валидации NBR vs FIRMS в {val_dir}. "
            "Укажите --val-dir или выберите рисунки без fig4 через --figures."
        )
    val_df = pd.concat([pd.read_csv(f) for f in csv_files], ignore_index=True)
    print(f"Загружено контрольных точек валидации: {len(val_df):,} ({len(csv_files)} файлов)")
    return val_df


# ==================== РИСУНОК 1: ПРОСТРАНСТВЕННОЕ РАСПРЕДЕЛЕНИЕ ====================
def make_fig1(df: pd.DataFrame, out_dir: Path) -> tuple[Path, Path]:
    import geopandas as gpd

    ne_gdf = None
    ne_local = Path(tempfile.gettempdir()) / "ne_50m_admin_0_countries.geojson"
    try:
        if not ne_local.exists():
            urllib.request.urlretrieve(NE_URL, ne_local)
        ne_gdf = gpd.read_file(ne_local)
    except Exception as e:
        print(f"Контур Natural Earth недоступен ({e}), рисуем карту по координатной сетке.")

    # Агрегация в ячейки 0,5° × 0,5° (исключая carry_over во избежание двойного учёта)
    sub = df[df["date_tier"] != -1].copy()
    sub["is_dated"] = sub["date_tier"].isin([1, 2, 3])
    lon_edges = np.arange(27.5, 67.0, 0.5)
    lat_edges = np.arange(49.5, 70.5, 0.5)

    tot_grid, _, _ = np.histogram2d(
        sub["cent_lon"], sub["cent_lat"],
        bins=[lon_edges, lat_edges], weights=sub["area_ha"] / 1000.0
    )
    dated_grid, _, _ = np.histogram2d(
        sub["cent_lon"], sub["cent_lat"],
        bins=[lon_edges, lat_edges], weights=np.where(sub["is_dated"], sub["area_ha"] / 1000.0, 0.0)
    )

    tot_T = tot_grid.T
    with np.errstate(divide="ignore", invalid="ignore"):
        dated_pct = np.where(tot_T >= 0.1, dated_grid.T / tot_T * 100.0, np.nan)
    tot_masked = np.where(tot_T > 0, tot_T, np.nan)

    cities = [
        ("Москва", 37.62, 55.75, (4, -10)),
        ("Санкт-Петербург", 30.31, 59.93, (4, 4)),
        ("Архангельск", 40.52, 64.54, (4, 4)),
        ("Сыктывкар", 50.83, 61.67, (4, 4)),
        ("Казань", 49.12, 55.79, (4, -10)),
        ("Пермь", 56.25, 58.01, (4, 4)),
        ("Екатеринбург", 60.60, 56.84, (-45, -12)),
        ("Воронеж", 39.20, 51.67, (4, -10)),
    ]

    fig, axes = plt.subplots(1, 2, figsize=(13.5, 6.2), sharey=True)
    aspect_corr = 1.0 / np.cos(np.radians(59.5))

    for ax in axes:
        ax.set_facecolor("#EEF4F8")
        if ne_gdf is not None:
            ne_gdf.plot(ax=ax, color="#F5F5F2", edgecolor="#999999", linewidth=0.5, zorder=1)
        ax.set_xlim(27.0, 67.0)
        ax.set_ylim(49.5, 70.3)
        ax.set_aspect(aspect_corr)
        ax.grid(True, linestyle=":", linewidth=0.5, color="#888888", alpha=0.5, zorder=4)
        ax.set_xlabel("Долгота, ° в. д.")

    axes[0].set_ylabel("Широта, ° с. ш.")

    vmax_area = np.nanpercentile(tot_masked, 99.5)
    im0 = axes[0].pcolormesh(
        lon_edges, lat_edges, tot_masked,
        cmap="YlOrRd", norm=LogNorm(vmin=0.1, vmax=max(vmax_area, 50)),
        shading="flat", zorder=3
    )
    cb0 = fig.colorbar(im0, ax=axes[0], orientation="horizontal", pad=0.11, fraction=0.045, aspect=32)
    cb0.set_label("Суммарная выгоревшая площадь в ячейке 0,5° × 0,5°, тыс. га")
    cb0.ax.xaxis.set_major_formatter(FuncFormatter(lambda x, _: f"{x:g}"))
    axes[0].set_title("а) Суммарная площадь гарей за 2001–2024 гг. (без переносов)", loc="left", fontweight="bold")

    im1 = axes[1].pcolormesh(
        lon_edges, lat_edges, dated_pct,
        cmap="viridis", vmin=0, vmax=100,
        shading="flat", zorder=3
    )
    cb1 = fig.colorbar(im1, ax=axes[1], orientation="horizontal", pad=0.11, fraction=0.045, aspect=32)
    cb1.set_label("Доля площади, датированной текущим годом (уровни 1–3), %")
    axes[1].set_title("б) Полнота датировки текущим годом (ячейки ≥ 100 га)", loc="left", fontweight="bold")

    for ax in axes:
        for name, lon, lat, offset in cities:
            ax.scatter(lon, lat, s=16, c="black", edgecolor="white", linewidth=0.6, zorder=6)
            ax.annotate(
                name, (lon, lat), xytext=offset, textcoords="offset points",
                fontsize=7.3, color="#111111", zorder=7,
                path_effects=[pe.withStroke(linewidth=2.2, foreground="white")]
            )

    fig.tight_layout()
    paths = save_fig(fig, out_dir, "fig1_spatial_distribution")
    plt.close(fig)
    return paths


# ==================== РИСУНОК 2: БЛОК-СХЕМА АЛГОРИТМА ====================
def make_fig2(df: pd.DataFrame, out_dir: Path) -> tuple[Path, Path]:
    tot_n = len(df)
    tot_a = df["area_ha"].sum()

    def stats(mask):
        n = int(mask.sum())
        a_pct = df.loc[mask, "area_ha"].sum() / tot_a * 100.0
        a_kha = df.loc[mask, "area_ha"].sum() / 1000.0
        return n, a_kha, a_pct

    n1, a1k, a1p = stats(df["date_tier"] == 1)
    n2, a2k, a2p = stats(df["date_tier"] == 2)
    nco, acok, acop = stats(df["date_tier"] == -1)
    n3, a3k, a3p = stats(df["date_tier"] == 3)
    npre, aprek, aprep = stats(df["date_src"] == "pre_season_NBR")
    n0, a0k, a0p = stats(df["date_src"] == "undated")

    fig, ax = plt.subplots(figsize=(11.8, 7.8))
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 100)
    ax.axis("off")

    def draw_box(x, y, w, h, title, body, fc, ec="#333333", title_color="#111111", lw=1.1):
        box = mpatches.FancyBboxPatch(
            (x, y), w, h, boxstyle="round,pad=0.6,rounding_size=1.4",
            facecolor=fc, edgecolor=ec, linewidth=lw
        )
        ax.add_patch(box)
        ax.text(x + w / 2, y + h * 0.69, title, ha="center", va="center",
                fontsize=9.1, fontweight="bold", color=title_color)
        ax.text(x + w / 2, y + h * 0.29, body, ha="center", va="center",
                fontsize=8.0, color="#222222", linespacing=1.35)

    def arrow(x1, y1, x2, y2, label="", lx=None, ly=None):
        ax.annotate(
            "", xy=(x2, y2), xytext=(x1, y1),
            arrowprops=dict(arrowstyle="-|>,head_width=0.35,head_length=0.55", color="#444444", lw=1.15)
        )
        if label:
            tx = (x1 + x2) / 2 if lx is None else lx
            ty = (y1 + y2) / 2 if ly is None else ly
            ax.text(tx, ty, label, ha="center", va="center", fontsize=7.8, color="#333333",
                    bbox=dict(boxstyle="round,pad=0.2", facecolor="white", edgecolor="none", alpha=0.85))

    # Верхний блок: входные данные
    draw_box(
        14, 86, 72, 11.5,
        f"Базовые контуры гарей GABAM (2001–2024 гг., 30 м): {tot_n:,} полигонов ({tot_a/1e6:.2f} млн га)".replace(",", " "),
        "Отбор контуров: площадь ≥ 1,0 га; доля древесного покрова (treecover2000 ≥ 20 %) ≥ 10 %\nИсточники: GEE_2001_2021 (376 911 шт.) + Zenodo_2022_2024 (28 120 шт.)",
        fc="#EAEFF5", ec="#2C4D75", lw=1.3
    )

    # Шаг 1: FIRMS
    draw_box(
        3, 68, 42, 11,
        "Шаг 1. Активные термоточки NASA FIRMS",
        "Пространственно-временное пересечение\nMODIS C6.1 (2001–2024) + VIIRS 375 м (2012–2024)",
        fc="#FFF6EE", ec="#C55A11"
    )
    draw_box(
        54, 68, 43, 11,
        f"Уровень 1 (Tier 1): FIRMS — {a1p:.1f} % площади",
        f"{n1:,} полигонов ({a1k/1000:.2f} млн га) | Точность: ±1 сут\nMODIS (57,7 %), MODIS+VIIRS (10,0 %), VIIRS (2,1 %)".replace(",", " "),
        fc="#FCE4D6", ec="#C55A11"
    )
    arrow(50, 86, 24, 79.6)
    arrow(45.6, 73.5, 53.4, 73.5, "Да", 49.5, 75.5)

    # Шаг 2: MCD64A1
    draw_box(
        3, 51, 42, 11,
        "Шаг 2. Продукт гарей MODIS MCD64A1",
        "Извлечение даты гари (500 м) и нативной\nнеопределённости mcd_unc_d в год картирования",
        fc="#FFFBF0", ec="#BF9000"
    )
    draw_box(
        54, 51, 43, 11,
        f"Уровень 2 (Tier 2): MCD64A1 — {a2p:.1f} % площади",
        f"{n2:,} полигонов ({a2k:.1f} тыс. га) | Медиана точн.: ±2 сут\nКросс-валидация с FIRMS (одноэпиз.): мед. |ош.| 4,0 сут".replace(",", " "),
        fc="#FFF2CC", ec="#BF9000"
    )
    arrow(24, 67.4, 24, 62.6, "Нет", 20.5, 65.0)
    arrow(45.6, 56.5, 53.4, 56.5, "Да", 49.5, 58.5)

    # Шаг 3: Carry-over
    draw_box(
        3, 34, 42, 11,
        "Шаг 3. Проверка переноса с года (Y − 1)",
        "Сопоставление с термоточками FIRMS\nпредшествующего пожароопасного сезона",
        fc="#F0F7FC", ec="#2E75B6"
    )
    draw_box(
        54, 34, 43, 11,
        f"Уровень −1 (Tier −1): carry_over — {acop:.1f} % площади",
        f"{nco:,} полигонов ({acok/1000:.2f} млн га) | Точность: ±1 сут\nДата записана в co_start_date; start_date = NULL".replace(",", " "),
        fc="#DDEBF7", ec="#2E75B6"
    )
    arrow(24, 50.4, 24, 45.6, "Нет", 20.5, 48.0)
    arrow(45.6, 39.5, 53.4, 39.5, "Да", 49.5, 41.5)

    # Шаг 4: Оптический NBR
    draw_box(
        3, 15.0, 42, 13.0,
        "Шаг 4. Оптический NBR (Landsat + Sentinel-2)",
        "16-дневные композиты (DOY 91–266): ΔNBR ≥ 0,15,\nустойчивость ≥ 0,10, разрыв ≤ 64 сут.\nФильтр: весна (4–5) ИЛИ лето (6–9) с долей древесн. покрова ≥ 70 %",
        fc="#F0FAF4", ec="#2E7D32"
    )
    draw_box(
        54, 16.0, 43, 12.0,
        f"Уровень 3 (Tier 3): NBR — {a3p:.1f} % площади",
        f"{n3:,} полигонов ({a3k:.1f} тыс. га) | Медиана точн.: ±8 сут\nLandsat (1,1 %) + Landsat+S2 (0,1 %); в интервале 81,9 %".replace(",", " "),
        fc="#E2EFDA", ec="#2E7D32"
    )
    arrow(24, 33.4, 24, 28.6, "Нет", 20.5, 31.0)
    arrow(45.6, 21.8, 53.4, 21.8, "Да", 49.5, 23.8)

    # Нижние блоки: Tier 0 (pre_season_NBR и undated)
    draw_box(
        3, 1.2, 44, 9.5,
        f"Уровень 0: pre_season_NBR — {aprep:.1f} % площади",
        f"{npre:,} полигонов ({aprek:.1f} тыс. га) | Межгодовой летний ΔNBR ≥ 0,20\nПодтверждённые ранневесенние гари без присвоения даты".replace(",", " "),
        fc="#F6EEF6", ec="#8E44AD"
    )
    draw_box(
        53, 1.2, 44, 9.5,
        f"Уровень 0: undated — {a0p:.1f} % площади",
        f"{n0:,} полигонов ({a0k/1000:.2f} млн га) | Без датировки (NULL)\nПреимущественно мелкие подпологовые гари и облачные пропуски".replace(",", " "),
        fc="#F2F2F2", ec="#666666"
    )
    arrow(18, 14.4, 18, 11.3, "Межгод. спад", 11.2, 12.9)
    arrow(34, 14.4, 64, 11.3, "Нет сигнала", 50, 13.2)

    fig.tight_layout()
    paths = save_fig(fig, out_dir, "fig2_workflow")
    plt.close(fig)
    return paths


# ==================== РИСУНОК 3: МЕЖГОДОВАЯ И СЕЗОННАЯ ДИНАМИКА ====================
def make_fig3(df: pd.DataFrame, out_dir: Path) -> tuple[Path, Path]:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.5, 5.2), gridspec_kw={"width_ratios": [1.65, 1.0]})

    # Панель (а): Межгодовая динамика по уровням (млн га)
    cats = [
        ("Tier 1 (FIRMS)",            df["date_tier"] == 1,               "#D55E00", None),
        ("Tier 2 (MCD64A1)",          df["date_tier"] == 2,               "#E69F00", None),
        ("Tier 3 (NBR)",              df["date_tier"] == 3,               "#009E73", None),
        ("Tier −1 (перенос Y − 1)",   df["date_tier"] == -1,              "#56B4E9", "///"),
        ("Tier 0 (pre_season_NBR)",   df["date_src"] == "pre_season_NBR", "#CC79A7", None),
        ("Tier 0 (не датировано)",    df["date_src"] == "undated",        "#C4C4C4", None),
    ]
    years = np.arange(2001, 2025)
    bottom = np.zeros(len(years), dtype=float)

    for label, mask, color, hatch in cats:
        vals = df.loc[mask].groupby("fire_year")["area_ha"].sum().reindex(years, fill_value=0.0).values / 1e6
        ax1.bar(
            years, vals, bottom=bottom, width=0.76, label=label,
            color=color, edgecolor="#222222" if hatch else "none",
            linewidth=0.35 if hatch else 0.0, hatch=hatch
        )
        bottom += vals

    ax1.axvline(2011.5, color="#333333", linestyle="--", linewidth=0.9, alpha=0.8)
    ax1.text(2011.7, bottom.max() * 0.96, "VIIRS\n(2012)", fontsize=7.8, va="top", color="#222222")
    ax1.axvline(2015.5, color="#333333", linestyle=":", linewidth=0.9, alpha=0.8)
    ax1.text(2015.7, bottom.max() * 0.96, "Sentinel-2\n(2016)", fontsize=7.8, va="top", color="#222222")

    ax1.set_xlim(2000.3, 2024.7)
    ax1.set_xticks(np.arange(2001, 2025, 2))
    ax1.set_ylabel("Площадь гарей, млн га")
    ax1.set_xlabel("Год картирования GABAM")
    ax1.set_title("а) Межгодовая динамика площадей по уровням датировки", loc="left", fontweight="bold")
    ax1.grid(axis="y", linestyle=":", alpha=0.6)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.92, ncol=2)

    # Панель (б): Сезонный профиль Tier 1 vs финальный Tier 3 (апрель–сентябрь)
    months = [4, 5, 6, 7, 8, 9]
    m_labels = ["Апр", "Май", "Июн", "Июл", "Авг", "Сен"]

    t1 = df[(df["date_tier"] == 1) & df["start_date"].notna()].copy()
    t1["m"] = pd.to_datetime(t1["start_date"]).dt.month
    t1_sub = t1[t1["m"].isin(months)]
    t1_pct = t1_sub["m"].value_counts().reindex(months, fill_value=0)
    t1_pct = t1_pct / t1_pct.sum() * 100.0 if t1_pct.sum() > 0 else t1_pct.astype(float)

    t3 = df[(df["date_tier"] == 3) & df["start_date"].notna()].copy()
    t3["m"] = pd.to_datetime(t3["start_date"]).dt.month
    t3_sub = t3[t3["m"].isin(months)]
    t3_pct = t3_sub["m"].value_counts().reindex(months, fill_value=0)
    t3_pct = t3_pct / t3_pct.sum() * 100.0 if t3_pct.sum() > 0 else t3_pct.astype(float)
    t3_for = t3_sub.groupby("m")["forest2000_pct"].mean().reindex(months)

    x = np.arange(len(months))
    w = 0.37
    ax2.bar(x - w / 2, t1_pct.values, width=w, color="#D55E00", alpha=0.88, label="Tier 1 (FIRMS)")
    bars3 = ax2.bar(x + w / 2, t3_pct.values, width=w, color="#009E73", alpha=0.92, label="Tier 3 (NBR, финал)")

    for rect, fval in zip(bars3, t3_for.values):
        if np.isfinite(fval):
            ax2.text(
                rect.get_x() + rect.get_width() / 2, rect.get_height() + 1.0,
                f"{fval:.0f}%", ha="center", va="bottom", fontsize=7.6, color="#00664B", fontweight="bold"
            )

    ax2.text(
        0.98, 0.77, "Числа над зелёными\nстолбцами — средняя доля\nдревесн. покрова Tier 3 (%)",
        transform=ax2.transAxes, ha="right", va="top", fontsize=7.5, color="#00664B",
        bbox=dict(boxstyle="round,pad=0.3", facecolor="#F0FAF4", edgecolor="#009E73", linewidth=0.6)
    )

    ax2.set_xticks(x)
    ax2.set_xticklabels(m_labels)
    ax2.set_ylim(0, max(float(np.nanmax(t1_pct.values)), float(np.nanmax(t3_pct.values)), 1.0) * 1.16)
    ax2.set_ylabel("Доля полигонов за апрель–сентябрь, %")
    ax2.set_xlabel("Месяц начала пожара")
    ax2.set_title("б) Сезонный профиль: Tier 1 vs Tier 3", loc="left", fontweight="bold")
    ax2.grid(axis="y", linestyle=":", alpha=0.6)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    ax2.legend(loc="upper right", frameon=True, facecolor="white")

    fig.tight_layout()
    paths = save_fig(fig, out_dir, "fig3_temporal_dynamics")
    plt.close(fig)
    return paths


# ==================== РИСУНОК 4: КРОСС-ВАЛИДАЦИЯ NBR VS FIRMS ====================
def make_fig4(val_df: pd.DataFrame, out_dir: Path) -> tuple[Path, Path]:
    DNBR_THRESH, PERSIST_MIN, MAX_GAP_DAYS = cfg.DNBR_THRESH, cfg.PERSIST_MIN, cfg.MAX_GAP_DAYS
    SEAS_COLS = [c for c in cfg.NBR_VALUE_COLS if c in val_df.columns]
    w_doys = np.array([int(c.split("_")[1]) + 8 for c in SEAS_COLS], dtype=np.float32)
    vals = val_df[SEAS_COLS].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float, copy=True)
    vals[(vals < -1.0) | (vals > 1.0)] = np.nan

    n = len(val_df)
    max_dnbr = np.full(n, np.nan)
    pre_doy = np.full(n, np.nan)
    post_doy = np.full(n, np.nan)
    est_doy = np.full(n, np.nan)
    first_doy = np.full(n, np.nan)
    last_doy = np.full(n, np.nan)

    for i in range(n):
        row = vals[i]
        idx = np.where(~np.isnan(row))[0]
        if len(idx) < 2:
            continue
        first_doy[i], last_doy[i] = w_doys[idx[0]], w_doys[idx[-1]]
        best_drop, best_k = -999.0, -1
        for k in range(len(idx) - 1):
            i_pre, i_post = idx[k], idx[k + 1]
            if (w_doys[i_post] - w_doys[i_pre]) > MAX_GAP_DAYS:
                continue
            drop = row[i_pre] - row[i_post]
            if drop <= best_drop:
                continue
            if k + 2 < len(idx) and (row[i_pre] - row[idx[k + 2]]) < PERSIST_MIN:
                continue
            best_drop, best_k = drop, k
        if best_k >= 0:
            d_pre, d_post = w_doys[idx[best_k]], w_doys[idx[best_k + 1]]
            max_dnbr[i], pre_doy[i], post_doy[i] = best_drop, d_pre, d_post
            est_doy[i] = 0.5 * (d_pre + d_post)

    v = val_df.copy()
    yr_col = "year" if "year" in v.columns else "fire_year"
    v["max_dnbr"] = max_dnbr
    v["pre_doy"] = pre_doy
    v["post_doy"] = post_doy
    v["est_doy"] = est_doy
    v["in_obs"] = (v["firms_doy"] >= first_doy) & (v["firms_doy"] <= last_doy)
    v["det"] = v["max_dnbr"] >= DNBR_THRESH
    v["diff"] = v["est_doy"] - v["firms_doy"]
    v["abs_err"] = v["diff"].abs()
    v["in_span"] = (v["firms_doy"] >= v["pre_doy"] - 8) & (v["firms_doy"] <= v["post_doy"] + 8)

    det_all = v[v["det"]].copy()
    if det_all.empty:
        raise ValueError("No NBR detections in the validation CSV files")
    det_all["est_month"] = pd.to_datetime(
        det_all[yr_col].astype(int).astype(str) + "-" + det_all["est_doy"].round().astype(int).astype(str).str.zfill(3),
        format="%Y-%j", errors="coerce"
    ).dt.month
    det_all["is_spring"] = det_all["est_month"].isin([4, 5])

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 5.2))

    # Панель (а): Обоснование порога древесного покрова ≥ 70 % летом (июнь–сентябрь)
    summer = det_all[~det_all["is_spring"]].copy()
    labels_f = ["<30%", "30–40%", "40–50%", "50–60%", "60–70%", "≥70%"]
    summer["f_bin"] = pd.cut(summer["forest2000_pct"], bins=[-1, 30, 40, 50, 60, 70, 101], labels=labels_f)
    grp = summer.groupby("f_bin", observed=False).agg(
        n=("fire_id", "size"),
        in_span=("in_span", lambda s: s.mean() * 100.0),
        med_err=("abs_err", "median")
    )

    x = np.arange(len(labels_f))
    bar_colors = ["#BDBDBD"] * 5 + ["#009E73"]
    bars = ax1.bar(x, grp["in_span"].values, width=0.56, color=bar_colors, edgecolor="#333333", linewidth=0.7)
    ax1.axvline(4.5, color="#C0392B", linestyle="--", linewidth=1.3)
    ax1.text(4.40, 96, "Исключено\n(непироген. помехи)", ha="right", va="top", fontsize=7.9, color="#555555")
    ax1.text(4.60, 96, "Принято\n(≥70 %)", ha="left", va="top", fontsize=7.9, color="#00664B", fontweight="bold")

    for rect, pct in zip(bars, grp["in_span"].values):
        if np.isfinite(pct):
            ax1.text(
                rect.get_x() + rect.get_width() / 2, pct + 2.0, f"{pct:.1f}%",
                ha="center", va="bottom", fontsize=8.0, fontweight="bold", color="#222222"
            )

    xtick_labels = [f"{lbl}\n(n={cnt})" for lbl, cnt in zip(labels_f, grp["n"].values)]
    ax1.set_xticks(x)
    ax1.set_xticklabels(xtick_labels, fontsize=8.0)
    ax1.set_ylim(0, 105)
    ax1.set_xlabel("Доля древесного покрова в контуре (forest2000_pct), %")
    ax1.set_ylabel("Попадание даты FIRMS в интервал композитов (±8 сут), %", color="#00664B")
    ax1.set_title("а) Обоснование порога древесного покрова летом (июнь–сентябрь)", loc="left", fontweight="bold")
    ax1.grid(axis="y", linestyle=":", alpha=0.55)
    ax1.spines["top"].set_visible(False)

    ax1_r = ax1.twinx()
    ax1_r.plot(x, grp["med_err"].values, color="#D55E00", marker="o", linewidth=2.0, markersize=6.5,
               label="Медианная |ошибка|, сут")
    for xi, me in zip(x, grp["med_err"].values):
        if np.isfinite(me):
            ax1_r.text(
                xi, me + 4.5, f"{me:.0f} д", ha="center", va="bottom", fontsize=7.9,
                color="#B03A00", fontweight="bold",
                path_effects=[pe.withStroke(linewidth=2.5, foreground="white")]
            )
    ax1_r.set_ylim(0, 125)
    ax1_r.set_ylabel("Медианная абсолютная ошибка |NBR − FIRMS|, сут", color="#B03A00")
    ax1_r.spines["top"].set_visible(False)

    # Панель (б): Распределение разности дат (NBR - FIRMS) по эпохам для финального правила
    gated_win = det_all[det_all["in_obs"] & (det_all["is_spring"] | (det_all["forest2000_pct"] >= 70.0))].copy()
    ep1 = gated_win[gated_win[yr_col] <= 2015]
    ep2 = gated_win[gated_win[yr_col] >= 2016]

    bins = np.arange(-40, 56, 4)
    w1 = np.ones(len(ep1)) / max(len(ep1), 1) * 100.0
    w2 = np.ones(len(ep2)) / max(len(ep2), 1) * 100.0

    ax2.hist(ep1["diff"].clip(-40, 52), bins=bins, weights=w1, alpha=0.45, color="#0072B2",
             edgecolor="#004E7C", linewidth=0.7, label=f"2001–2015: Landsat (n={len(ep1)})")
    ax2.hist(ep2["diff"].clip(-40, 52), bins=bins, weights=w2, alpha=0.50, color="#009E73",
             edgecolor="#00664B", linewidth=0.7, label=f"2016–2024: Landsat + S2 (n={len(ep2)})")

    ax2.axvline(0, color="#222222", linestyle="-", linewidth=1.0, alpha=0.8)
    ax2.axvspan(-16, 16, color="#FFF3CD", alpha=0.35, zorder=0, label="Коридор ±16 сут")

    txt_metrics = (
        f"Финальное правило (в окне, n={len(gated_win)}):\n"
        f"• 2001–2015 (Landsat): мед. |ош.| = {ep1['abs_err'].median():.1f} сут,\n"
        f"  в окне ±8 д = {ep1['in_span'].mean()*100:.1f} %, ±16 сут = {(ep1['abs_err']<=16).mean()*100:.1f} %\n"
        f"• 2016–2024 (Landsat+S2): мед. |ош.| = {ep2['abs_err'].median():.1f} сут,\n"
        f"  в окне ±8 д = {ep2['in_span'].mean()*100:.1f} %, ±16 сут = {(ep2['abs_err']<=16).mean()*100:.1f} %"
    )
    ax2.text(
        0.98, 0.69, txt_metrics, transform=ax2.transAxes, ha="right", va="top", fontsize=7.5,
        bbox=dict(boxstyle="round,pad=0.38", facecolor="white", edgecolor="#AAAAAA", alpha=0.93)
    )

    ax2.set_xlim(-40, 52)
    ax2.set_xlabel("Разность дат (NBR − FIRMS), сут  (хвосты обрезаны на −40 / +52 сут)")
    ax2.set_ylabel("Доля контрольных пожаров в интервале, %")
    ax2.set_title("б) Распределение ошибок Tier 3 по сенсорным эпохам", loc="left", fontweight="bold")
    ax2.grid(axis="y", linestyle=":", alpha=0.55)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    ax2.legend(loc="upper right", frameon=True, facecolor="white")

    fig.tight_layout()
    paths = save_fig(fig, out_dir, "fig4_validation_nbr")
    plt.close(fig)
    return paths


FIGURES = {
    "fig1": ("fig1_spatial_distribution", lambda df, val, out: make_fig1(df, out)),
    "fig2": ("fig2_workflow", lambda df, val, out: make_fig2(df, out)),
    "fig3": ("fig3_temporal_dynamics", lambda df, val, out: make_fig3(df, out)),
    "fig4": ("fig4_validation_nbr", lambda df, val, out: make_fig4(val, out)),
}


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Build the four publication figures (PNG 300 dpi + PDF).")
    parser.add_argument("--gpkg", type=Path, default=cfg.MASTER_GPKG, help="Master GeoPackage (v4_final)")
    parser.add_argument("--val-dir", type=Path, default=cfg.VAL_CSV_DIR, help="Directory with validation CSVs")
    parser.add_argument("--out-dir", type=Path, default=cfg.FIG_OUT_DIR, help="Output directory for figures")
    parser.add_argument("--layer", default=None, help="GeoPackage layer name (default: first layer)")
    parser.add_argument(
        "--figures",
        default="fig1,fig2,fig3,fig4",
        help="Comma-separated figure IDs to build (default: fig1,fig2,fig3,fig4)",
    )
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    raw_argv = list(sys.argv[1:] if argv is None else argv)
    explicit_figures = any(a == "--figures" or a.startswith("--figures=") for a in raw_argv)
    args = _build_parser().parse_args(raw_argv)
    selected = [f.strip() for f in args.figures.split(",") if f.strip()]
    unknown = [f for f in selected if f not in FIGURES]
    if unknown:
        raise SystemExit(f"Unknown figure id(s): {unknown}; choose from {list(FIGURES)}")

    plt.rcParams.update(STYLE)
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    df = load_master(args.gpkg, args.layer) if any(f in {"fig1", "fig2", "fig3"} for f in selected) else None
    val_df = None
    if "fig4" in selected:
        try:
            val_df = load_validation_csvs(args.val_dir)
        except FileNotFoundError as exc:
            if explicit_figures:
                raise SystemExit(str(exc)) from exc
            print(f"[warn] {exc}\n[warn] Рисунок fig4 пропущен: нужны CSV валидации NBR vs FIRMS.")
            selected.remove("fig4")

    all_files: list[Path] = []
    for fig_id in selected:
        all_files.extend(FIGURES[fig_id][1](df, val_df, out_dir))
    print(f"\nГотово! Рисунки сохранены в {out_dir}: {len(all_files)} файлов")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())