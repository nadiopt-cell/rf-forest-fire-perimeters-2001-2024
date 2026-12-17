"""Streaming cleanup of a GeoPackage to the reference 36-column v4_final schema.

``ogr2ogr`` (GDAL) copies features in a stream and applies the field selection
inside GDAL/OGR, so geometries are never loaded into Python memory. Metadata is
inspected with ``pyogrio.read_info`` only. All legacy/private fields outside
``KEEP_COLS`` (for example the duplicate ``year`` column and 16 empty
``modis_*`` / ``viirs_*`` fields of early versions) are dropped and the output
layer is renamed to ``fires_rf_forest``.

Requires the ``ogr2ogr`` executable (GDAL >= 3.4) on PATH or passed via
``--ogr2ogr``. Example::

    python src/clean_schema_ogr2ogr.py \
        --input data/fires_rf_forest_2001_2024_raw.gpkg \
        --output data/fires_rf_forest_2001_2024_v4_final.gpkg
"""
from __future__ import annotations

import argparse
import os
import shlex
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Sequence

import pyogrio

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from src import load_config

cfg = load_config()


def find_ogr2ogr(explicit: str | Path | None = None) -> str:
    """Locate the ``ogr2ogr`` executable (explicit path, PATH, or OSGeo4W/QGIS hints)."""
    if explicit:
        path = Path(explicit)
        if not path.exists():
            raise FileNotFoundError(f"ogr2ogr not found at {path}")
        return str(path)
    exe = shutil.which("ogr2ogr")
    if exe:
        return exe
    candidates = []
    if os.environ.get("OSGEO4W_ROOT"):
        candidates.append(Path(os.environ["OSGEO4W_ROOT"]) / "bin" / "ogr2ogr.exe")
    if os.environ.get("CONDA_PREFIX"):
        candidates.append(Path(os.environ["CONDA_PREFIX"]) / "Library" / "bin" / "ogr2ogr.exe")
        candidates.append(Path(os.environ["CONDA_PREFIX"]) / "bin" / "ogr2ogr")
    for candidate in candidates:
        if candidate.exists():
            return str(candidate)
    raise FileNotFoundError(
        "ogr2ogr (GDAL) was not found. Install GDAL/QGIS and add ogr2ogr to PATH, "
        "or pass --ogr2ogr /full/path/to/ogr2ogr."
    )


def build_ogr2ogr_command(
    input_path: Path,
    output_path: Path,
    input_layer: str,
    out_layer: str,
    select_cols: Sequence[str],
    ogr2ogr_exe: str,
    overwrite: bool = False,
) -> list[str]:
    """Build the streaming ``ogr2ogr`` command (no geometry is read by Python)."""
    cmd = [
        ogr2ogr_exe,
        "-f", "GPKG",
        str(output_path),
        str(input_path),
        input_layer,
        "-nln", out_layer,
        "-select", ",".join(select_cols),
        "-nlt", "PROMOTE_TO_MULTI",
        "-lco", "GEOMETRY_NAME=geom",
        "-lco", "SPATIAL_INDEX=YES",
    ]
    if overwrite:
        cmd.append("-overwrite")
    return cmd


def clean_schema(
    input_path: str | Path,
    output_path: str | Path,
    input_layer: str | None = None,
    out_layer: str = cfg.DATASET_LAYER,
    ogr2ogr_exe: str | Path | None = None,
    overwrite: bool = False,
    dry_run: bool = False,
) -> list[str]:
    """Stream-clean ``input_path`` to the 36-column reference schema at ``output_path``."""
    input_path = Path(input_path).resolve()
    output_path = Path(output_path).resolve()
    if not input_path.exists():
        raise FileNotFoundError(f"Input GeoPackage not found: {input_path}")
    if input_path == output_path:
        raise ValueError("--input and --output must be different files")
    if output_path.exists() and not overwrite and not dry_run:
        raise FileExistsError(f"Output exists: {output_path} (pass --overwrite to replace it)")

    info = pyogrio.read_info(input_path, layer=input_layer)
    if input_layer is None:
        input_layer = info.get("layer_name") or pyogrio.list_layers(input_path)[0][0]
    fields = list(info["fields"])
    n_features_in = int(info.get("features") or 0)

    missing = [c for c in cfg.KEEP_COLS if c not in fields]
    if missing:
        raise ValueError(
            f"Input layer '{input_layer}' is missing {len(missing)} reference column(s): {missing}"
        )
    dropped = [c for c in fields if c not in cfg.KEEP_COLS]
    print(f"Input : {input_path} (layer '{input_layer}', {n_features_in:,} features)")
    print(f"Schema: keeping {len(cfg.KEEP_COLS)} attributes; dropping {len(dropped)}: {dropped}")

    if dry_run:
        try:
            exe = find_ogr2ogr(ogr2ogr_exe)
        except FileNotFoundError:
            exe = str(ogr2ogr_exe) if ogr2ogr_exe else "ogr2ogr"
    else:
        exe = find_ogr2ogr(ogr2ogr_exe)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    cmd = build_ogr2ogr_command(
        input_path, output_path, input_layer, out_layer, cfg.KEEP_COLS, exe, overwrite=overwrite
    )
    print("Command:", subprocess.list2cmdline(cmd) if os.name == "nt" else shlex.join(cmd))
    if dry_run:
        return cmd

    subprocess.run(cmd, check=True)

    out_info = pyogrio.read_info(output_path, layer=out_layer)
    out_fields = list(out_info["fields"])
    n_features_out = int(out_info.get("features") or 0)
    if out_fields != list(cfg.KEEP_COLS):
        raise RuntimeError(
            "Output schema mismatch after ogr2ogr.\n"
            f"Expected ({len(cfg.KEEP_COLS)}): {list(cfg.KEEP_COLS)}\n"
            f"Got ({len(out_fields)}): {out_fields}"
        )
    if n_features_in and n_features_out != n_features_in:
        raise RuntimeError(f"Feature count mismatch: input {n_features_in:,}, output {n_features_out:,}")

    print(
        f"Done   : {output_path} (layer '{out_layer}', {n_features_out:,} features, "
        f"{len(out_fields)} attributes + geometry, CRS {out_info.get('crs')})"
    )
    return cmd


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Stream-clean a GeoPackage to the 36-column v4_final schema via ogr2ogr."
    )
    parser.add_argument("--input", required=True, type=Path, help="Input GeoPackage")
    parser.add_argument("--output", required=True, type=Path, help="Output GeoPackage")
    parser.add_argument("--layer", default=None, help="Input layer name (default: first layer)")
    parser.add_argument("--out-layer", default=cfg.DATASET_LAYER, help="Output layer name")
    parser.add_argument("--ogr2ogr", default=None, help="Path to the ogr2ogr executable")
    parser.add_argument("--overwrite", action="store_true", help="Overwrite an existing output file")
    parser.add_argument("--dry-run", action="store_true", help="Print the ogr2ogr command and exit")
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    args = _build_parser().parse_args(argv)
    clean_schema(
        input_path=args.input,
        output_path=args.output,
        input_layer=args.layer,
        out_layer=args.out_layer,
        ogr2ogr_exe=args.ogr2ogr,
        overwrite=args.overwrite,
        dry_run=args.dry_run,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())