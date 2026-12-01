"""Measure the spread of full-field tracking results across smaller fields of view.

Each square is drawn wholly inside the image. Its side targets 10, 30, 100 or
300 detections per acquired frame at the well's mean density. The statistic
uses adjacent steps ending inside the square, from tracks linked on the entire field.

The reference includes entire measured tracklets by independent Bernoulli draws
at the same nominal area fraction. Crop placement gives edge pixels different
inclusion probabilities, and a tracklet can cross a crop boundary. Actual
numbers of cells and steps can therefore differ between draws and methods.
The reported percentiles describe the sampled crops and reference draws.

Usage: python celltrack/benchmark/plate_window_subfields.py outputs/plate-window --window 6-12h
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from celltrack.plate import adjacent_steps
from plate_window_report import WINDOW_FRAMES, write_window_rows, well_status

TARGETS = (10, 30, 100, 300)
N_DRAWS, MIN_STEPS, MAX_SIDE = 200, 20, 0.6
RESULT_COLUMNS = (
    "cells_per_frame",
    "n_cells_target",
    "side_um",
    "n_fields",
    "n_reference_draws",
    "median_cells_per_frame_in_field",
    "median_steps_per_field",
    "median_steps_per_reference",
    "whole_field_median_step_px",
    "ratio_median",
    "ratio_p05",
    "ratio_p95",
    "random_ratio_p05",
    "random_ratio_p95",
)


def well_rng(seed, well, start):
    # A newly completed, earlier-sorting well must not change previous wells' draws.
    well_index = (ord(well[0]) - ord("A")) * 6 + int(well[1:]) - 1
    return np.random.default_rng([seed, well_index, start])


def well_rows(d: Path, rng: np.random.Generator) -> list[dict]:
    meta = json.loads((d / "ingest_meta.json").read_text())
    height, width = meta["shape_yx"]
    um, n_frames = meta["pixel_size_um"], meta["n_frames"]
    nodes = pd.read_parquet(
        d / "analysis/states_hoct.parquet", columns=["track_id", "frame", "x", "y", "step_px"]
    )
    if not nodes.frame.between(0, n_frames - 1).all() or nodes.duplicated(["track_id", "frame"]).any():
        raise ValueError(f"invalid tracklet/frame keys in {d}")
    cells = len(nodes) / n_frames
    measured = adjacent_steps(nodes)
    valid = measured.notna().to_numpy()
    step = measured.to_numpy(dtype=float)[valid]
    if len(step) < MIN_STEPS or not np.isfinite(step).all():
        return []
    whole = float(np.median(step))
    if whole <= 0:
        return []  # a ratio to a zero whole-field median is undefined
    x, y = nodes.x.to_numpy(), nodes.y.to_numpy()
    if not (np.isfinite(x).all() and np.isfinite(y).all()):
        raise ValueError(f"nonfinite endpoint in {d}")
    track, ids = pd.factorize(nodes.loc[valid, "track_id"])
    rows = []
    for n in TARGETS:
        fraction = n / cells
        side = np.sqrt(fraction * height * width)
        if side > MAX_SIDE * min(height, width):
            continue
        x0 = rng.uniform(0, width - side, N_DRAWS)
        y0 = rng.uniform(0, height - side, N_DRAWS)
        crop, reference = np.full(N_DRAWS, np.nan), np.full(N_DRAWS, np.nan)
        cells_in_crop, crop_steps, reference_steps = (np.empty(N_DRAWS) for _ in range(3))
        for k in range(N_DRAWS):
            inside = (x >= x0[k]) & (x < x0[k] + side) & (y >= y0[k]) & (y < y0[k] + side)
            cells_in_crop[k] = inside.sum() / n_frames
            steps_here = step[inside[valid]]
            crop_steps[k] = len(steps_here)
            if len(steps_here) >= MIN_STEPS:
                crop[k] = np.median(steps_here) / whole
        for k in range(N_DRAWS):
            selected = rng.random(len(ids)) < fraction
            steps_here = step[selected[track]]
            reference_steps[k] = len(steps_here)
            if len(steps_here) >= MIN_STEPS:
                reference[k] = np.median(steps_here) / whole
        if not np.isfinite(crop).any() or not np.isfinite(reference).any():
            continue
        rows.append(
            dict(
                cells_per_frame=cells,
                n_cells_target=n,
                side_um=side * um,
                n_fields=int(np.isfinite(crop).sum()),
                n_reference_draws=int(np.isfinite(reference).sum()),
                median_cells_per_frame_in_field=float(np.median(cells_in_crop)),
                median_steps_per_field=float(np.median(crop_steps)),
                median_steps_per_reference=float(np.median(reference_steps)),
                whole_field_median_step_px=whole,
                ratio_median=np.nanmedian(crop),
                ratio_p05=np.nanquantile(crop, 0.05),
                ratio_p95=np.nanquantile(crop, 0.95),
                random_ratio_p05=np.nanquantile(reference, 0.05),
                random_ratio_p95=np.nanquantile(reference, 0.95),
            )
        )
    return rows


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("out", type=Path)
    ap.add_argument("--window", default="6-12h", choices=list(WINDOW_FRAMES))
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--wells", nargs="+", help="Restrict the run to a named, completed snapshot.")
    ap.add_argument("--table", type=Path, default=ROOT / "docs/benchmark/plate_window_subfields.csv")
    args = ap.parse_args(argv)
    if args.seed < 0:
        ap.error("seed must be nonnegative")
    start, stop = WINDOW_FRAMES[args.window]
    out = args.out.resolve()
    complete = well_status(out).query("status == 'done'")
    if args.wells:
        if len(args.wells) != len(set(args.wells)) or not set(args.wells) <= set(complete.well):
            ap.error("the requested snapshot contains duplicate or incomplete wells")
        complete = complete[complete.well.isin(args.wells)]
    if not complete.empty and (
        not ((complete.source_start == start) & (complete.source_stop == stop)).all()
        or complete.settings_sha256.nunique() != 1
        or complete.settings_sha256.eq("").any()
    ):
        raise ValueError("source interval or settings differ across the requested completed wells")
    rows = []
    for w in complete.well:
        values = well_rows(out / ("well_" + w), well_rng(args.seed, w, start))
        if not values:
            print(f"{w}: no target has an estimable ratio and qualifying draws")
        rows.extend(dict(well=w, **row) for row in values)
    meta = pd.read_csv(ROOT / "docs/plate-analysis/well_summary.csv")
    meta = meta[meta.window == "all"].assign(well=lambda t: t.well.str.removeprefix("well_"))[
        ["well", "group", "condition", "density", "replicate"]
    ]
    values = pd.DataFrame(rows, columns=["well", *RESULT_COLUMNS])
    table = meta.merge(values, on="well", how="inner", validate="one_to_many")
    table.insert(0, "window", args.window)
    write_window_rows(args.table, table, args.window, "%.7g")
    if not table.empty:
        table["half_width"] = (table.ratio_p95 - table.ratio_p05) / 2
        table["random_half_width"] = (table.random_ratio_p95 - table.random_ratio_p05) / 2
        print(
            table.groupby("n_cells_target")
            .agg(
                wells=("well", "size"),
                ratio_median=("ratio_median", "median"),
                half_width_median=("half_width", "median"),
                random_half_width_median=("random_half_width", "median"),
            )
            .to_string()
        )
    print(f"{len(table)} rows from {table.well.nunique()} wells in {args.table}")


if __name__ == "__main__":
    main()
