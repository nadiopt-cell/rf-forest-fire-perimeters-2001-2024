"""Tier 3 optical NBR detector with empirical summer gating.

The detector searches for the maximum persistent intra-seasonal drop in the
Normalized Burn Ratio (NBR) across 11 cloud-free 16-day median composites
(``nbr_091`` ... ``nbr_251``; DOY 91-266, 1 April - 23 September). A burn date
is assigned at the midpoint between the consecutive clear composites
``d_pre`` and ``d_post`` when all criteria hold:

1. Drop magnitude: ``dNBR = NBR(d_pre) - NBR(d_post) >= DNBR_THRESH`` (0.15).
2. Temporal continuity: ``d_post - d_pre <= MAX_GAP_DAYS`` (64 days), so that
   ``date_unc_d <= 32`` days.
3. Persistence filter: if a subsequent clear composite exists, the drop must
   persist with at least ``PERSIST_MIN`` (0.10) relative to ``d_pre``.

Empirical gating against non-pyrogenic spectral interference (crop harvesting,
haying, herbaceous senescence), derived from 24-year FIRMS cross-validation:

* Spring (April-May): accepted for any polygon tree-cover fraction.
* Summer-early autumn (June-September): accepted ONLY for polygons with
  ``forest2000_pct >= SUMMER_FOREST_GATE`` (70 %).

Polygons without an accepted intra-seasonal drop are tagged with the
``pre_season_NBR`` flag (``date_tier = 0``, undated) when the inter-annual
summer NBR decline reaches ``PRE_SEASON_DNBR_THRESH`` (0.20).

CLI example on a CSV table with one row per polygon (columns ``nbr_091`` ...
``nbr_251``, ``forest2000_pct``, optionally ``fire_year`` and ``firms_doy``)::

    python src/nbr_detector.py --csv nbr_composites_2011.csv --year 2011 \
        --out nbr_detected_2011.csv
"""
from __future__ import annotations

import argparse
import sys
import warnings
from pathlib import Path
from typing import Sequence

import numpy as np
import pandas as pd

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from src import load_config

cfg = load_config()


def window_center_doys(value_cols: Sequence[str]) -> np.ndarray:
    """Return composite centre DOYs (window start DOY + 8) for ``nbr_<DOY>`` columns."""
    return np.array([int(col.split("_")[1]) + 8 for col in value_cols], dtype=np.float32)


def compute_summer_dnbr(
    df: pd.DataFrame,
    prev_col: str = cfg.PREV_SUMMER_COL,
    summer_cols: Sequence[str] = cfg.SUMMER_VALUE_COLS,
) -> np.ndarray:
    """Inter-annual summer NBR decline: July-August ``Y - 1`` minus June-August ``Y``.

    Used only for the ``pre_season_NBR`` flag (``date_tier = 0``) and for the
    ``nbr_summer_dnbr`` attribute; it never assigns a synthetic burn date.
    """
    if prev_col in df.columns:
        base_prev = pd.to_numeric(df[prev_col], errors="coerce").to_numpy(dtype=float, copy=True)
        base_prev[(base_prev < -1.0) | (base_prev > 1.0)] = np.nan
    else:
        base_prev = np.full(len(df), np.nan)

    cols = [c for c in summer_cols if c in df.columns]
    if not cols:
        return np.full(len(df), np.nan, dtype=np.float32)
    summer_vals = df[cols].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float, copy=True)
    summer_vals[(summer_vals < -1.0) | (summer_vals > 1.0)] = np.nan
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", category=RuntimeWarning)
        summer_curr = np.nanmedian(summer_vals, axis=1)
    return (base_prev - summer_curr).astype(np.float32)


def detect_nbr_drops(
    df: pd.DataFrame,
    value_cols: Sequence[str] | None = None,
    dnbr_thresh: float = cfg.DNBR_THRESH,
    persist_min: float = cfg.PERSIST_MIN,
    max_gap_days: float = cfg.MAX_GAP_DAYS,
) -> pd.DataFrame:
    """Detect the maximum persistent intra-seasonal NBR drop for every row.

    Returns a DataFrame aligned with ``df`` with columns:

    ``nbr_dnbr`` (max persistent drop), ``nbr_pre_doy`` / ``nbr_post_doy``
    (centre DOYs of the bracketing clear composites), ``nbr_est_doy`` (rounded
    midpoint DOY), ``nbr_unc_d`` (half the clear-sky interval, days),
    ``first_doy`` / ``last_doy`` (seasonal observation window) and
    ``nbr_detected`` (``nbr_dnbr >= dnbr_thresh``). Values are NaN when fewer
    than two valid composites exist or no pair passes the gap/persistence rules.

    Note: ``nbr_detected`` is magnitude-only; apply :func:`apply_empirical_gate`
    before assigning Tier 3 dates.
    """
    if value_cols is None:
        value_cols = [c for c in cfg.NBR_VALUE_COLS if c in df.columns]
    value_cols = [c for c in value_cols if c in df.columns]
    if len(value_cols) < 2:
        raise ValueError("At least two NBR composite columns (nbr_091 ... nbr_251) are required")

    window_doys = window_center_doys(value_cols)
    vals = df[value_cols].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float, copy=True)
    vals[(vals < -1.0) | (vals > 1.0)] = np.nan

    n = len(df)
    max_dnbr = np.full(n, np.nan, dtype=np.float32)
    pre_doy = np.full(n, np.nan, dtype=np.float32)
    post_doy = np.full(n, np.nan, dtype=np.float32)
    first_doy = np.full(n, np.nan, dtype=np.float32)
    last_doy = np.full(n, np.nan, dtype=np.float32)

    for i in range(n):
        row = vals[i]
        idx = np.where(np.isfinite(row))[0]
        if len(idx) < 2:
            continue
        first_doy[i] = window_doys[idx[0]]
        last_doy[i] = window_doys[idx[-1]]

        best_drop = -np.inf
        best_k = -1
        for k in range(len(idx) - 1):
            i_pre, i_post = idx[k], idx[k + 1]
            if (window_doys[i_post] - window_doys[i_pre]) > max_gap_days:
                continue
            drop = row[i_pre] - row[i_post]
            if drop <= best_drop:
                continue
            # Persistence: on the next clear composite the drop must still be
            # at least PERSIST_MIN relative to d_pre (rejects cloud shadows).
            if k + 2 < len(idx) and (row[i_pre] - row[idx[k + 2]]) < persist_min:
                continue
            best_drop = drop
            best_k = k

        if best_k >= 0:
            d_pre = window_doys[idx[best_k]]
            d_post = window_doys[idx[best_k + 1]]
            max_dnbr[i] = best_drop
            pre_doy[i] = d_pre
            post_doy[i] = d_post

    est_doy = np.full(n, np.nan, dtype=np.float32)
    unc_d = np.full(n, np.nan, dtype=np.float32)
    ok = np.isfinite(max_dnbr) & np.isfinite(pre_doy) & np.isfinite(post_doy)
    est_doy[ok] = np.round(0.5 * (pre_doy[ok] + post_doy[ok]))
    unc_d[ok] = np.ceil(0.5 * (post_doy[ok] - pre_doy[ok]))

    return pd.DataFrame(
        {
            "nbr_dnbr": max_dnbr,
            "nbr_pre_doy": pre_doy,
            "nbr_post_doy": post_doy,
            "nbr_est_doy": est_doy,
            "nbr_unc_d": unc_d,
            "first_doy": first_doy,
            "last_doy": last_doy,
            "nbr_detected": np.where(ok, max_dnbr >= dnbr_thresh, False),
        },
        index=df.index,
    )


def month_from_doy(year: np.ndarray | pd.Series | int, doy: np.ndarray | pd.Series) -> np.ndarray:
    """Return calendar month (float, NaN where invalid) for ``(year, DOY)`` pairs."""
    years = np.asarray(year) if not np.isscalar(year) else np.full(len(doy), year)
    doys = np.asarray(doy, dtype=float)
    strings = [
        f"{int(y)}-{int(round(d)):03d}" if np.isfinite(d) and 1 <= d <= 366 else None
        for y, d in zip(years, doys)
    ]
    return pd.to_datetime(pd.Series(strings), format="%Y-%j", errors="coerce").dt.month.to_numpy(dtype=float)


def is_spring_doy(year: np.ndarray | pd.Series | int, est_doy: np.ndarray | pd.Series) -> np.ndarray:
    """True for April-May (spring, unconditionally accepted) composite midpoints."""
    month = month_from_doy(year, np.asarray(est_doy, dtype=float))
    return np.isin(month, [4.0, 5.0])


def apply_empirical_gate(
    detected: np.ndarray | pd.Series,
    est_doy: np.ndarray | pd.Series,
    year: np.ndarray | pd.Series | int,
    forest2000_pct: np.ndarray | pd.Series,
    summer_gate: float = cfg.SUMMER_FOREST_GATE,
) -> np.ndarray:
    """Final Tier 3 gating rule: ``is_spring | (forest2000_pct >= 70 %)``.

    ``forest2000_pct`` is the year-2000 polygon tree-cover fraction (%). Returns
    a boolean array: True where an NBR drop is detected and accepted by the
    empirical gate derived from the FIRMS cross-validation.
    """
    detected = np.asarray(detected, dtype=bool)
    forest = np.asarray(forest2000_pct, dtype=float)
    spring = is_spring_doy(year, est_doy)
    summer_ok = np.isfinite(forest) & (forest >= summer_gate)
    return detected & (spring | summer_ok)


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Detect Tier 3 NBR drops (16-day composites DOY 91-266) in a CSV table."
    )
    parser.add_argument("--csv", required=True, type=Path, help="Input CSV with nbr_091 ... nbr_251 columns")
    parser.add_argument("--out", type=Path, default=None, help="Optional output CSV with detection results")
    parser.add_argument("--year", type=int, default=None, help="Fire year (if no fire_year/year column is present)")
    parser.add_argument("--year-col", default="fire_year", help="Year column name (default: fire_year)")
    parser.add_argument("--firms-col", default="firms_doy", help="Optional FIRMS DOY column for validation metrics")
    parser.add_argument("--forest-col", default="forest2000_pct", help="Polygon tree-cover fraction column")
    parser.add_argument("--dnbr-thresh", type=float, default=cfg.DNBR_THRESH)
    parser.add_argument("--persist-min", type=float, default=cfg.PERSIST_MIN)
    parser.add_argument("--max-gap-days", type=float, default=cfg.MAX_GAP_DAYS)
    parser.add_argument("--summer-gate", type=float, default=cfg.SUMMER_FOREST_GATE)
    parser.add_argument("--pre-season-thresh", type=float, default=cfg.PRE_SEASON_DNBR_THRESH)
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    args = _build_parser().parse_args(argv)
    df = pd.read_csv(args.csv)
    value_cols = [c for c in cfg.NBR_VALUE_COLS if c in df.columns]
    if len(value_cols) < 2:
        raise SystemExit("Input CSV must contain at least two columns nbr_091 ... nbr_251")

    det = detect_nbr_drops(
        df,
        value_cols=value_cols,
        dnbr_thresh=args.dnbr_thresh,
        persist_min=args.persist_min,
        max_gap_days=args.max_gap_days,
    )
    summer_dnbr = compute_summer_dnbr(df)

    if args.year is not None:
        year_values = np.full(len(df), args.year)
    elif args.year_col in df.columns:
        year_values = df[args.year_col].to_numpy()
    elif "year" in df.columns:
        year_values = df["year"].to_numpy()
    else:
        raise SystemExit(f"No '{args.year_col}'/'year' column found; pass --year explicitly")

    if args.forest_col in df.columns:
        forest = pd.to_numeric(df[args.forest_col], errors="coerce").to_numpy(dtype=float)
    else:
        print(f"[warn] Column '{args.forest_col}' not found: summer detections will be rejected.")
        forest = np.full(len(df), np.nan)

    detected = det["nbr_detected"].to_numpy(dtype=bool)
    est_doy = det["nbr_est_doy"].to_numpy(dtype=float)
    spring = is_spring_doy(year_values, est_doy)
    accepted = apply_empirical_gate(detected, est_doy, year_values, forest, args.summer_gate)
    pre_season = (~detected) & (np.nan_to_num(summer_dnbr, nan=-np.inf) >= args.pre_season_thresh)

    out = df.copy()
    for col in det.columns:
        out[col] = det[col].to_numpy()
    out["nbr_summer_dnbr"] = summer_dnbr
    out["is_spring"] = spring
    out["tier3_accepted"] = accepted
    out["pre_season_NBR"] = pre_season

    print(f"Rows: {len(df):,} | NBR drop detected: {int(detected.sum()):,} | "
          f"accepted by gate: {int(accepted.sum()):,} | pre_season_NBR flags: {int(pre_season.sum()):,}")
    if accepted.any() and args.firms_col in df.columns:
        firms = pd.to_numeric(df[args.firms_col], errors="coerce").to_numpy(dtype=float)
        sel = accepted & np.isfinite(firms)
        diff = est_doy[sel] - firms[sel]
        pre = det["nbr_pre_doy"].to_numpy(dtype=float)[sel]
        post = det["nbr_post_doy"].to_numpy(dtype=float)[sel]
        in_span = (firms[sel] >= pre - 8) & (firms[sel] <= post + 8)
        print(
            f"Validation vs FIRMS (n={int(sel.sum()):,}): bias={diff.mean():+.1f} d | "
            f"median |err|={np.median(np.abs(diff)):.1f} d | MAE={np.abs(diff).mean():.1f} d | "
            f"within [pre, post] +-8 d={in_span.mean() * 100:.1f} %"
        )

    if args.out is not None:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        out.to_csv(args.out, index=False)
        print(f"Saved: {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())