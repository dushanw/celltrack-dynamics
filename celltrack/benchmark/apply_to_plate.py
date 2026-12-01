"""Look up, for every real well, what the benchmark measured at the same step-to-spacing ratio.

In the benchmark movies, link precision, the bias of the tracked median step and the bias of the 10 min squared
displacement all change with one ratio: median step per frame divided by the median nearest-neighbour distance. The
same ratio can be formed for each real well from the archived tables, so this script attaches to each well the
benchmark values at that ratio (linear interpolation between the nine benchmark movies).

These are reference values from a simulation, not estimates or bounds of accuracy on the real wells: on the plate the
spacing comes from detections and the step from tracked links, both already subject to the errors in question, and
real movies contain clusters, divisions and brightness changes that the benchmark lacks. Wells whose ratio lies
outside the simulated range get no value.

Usage:  python celltrack/benchmark/apply_to_plate.py [--window all]
Writes: docs/benchmark/plate_benchmark_lookup.csv
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--window", default="all")
    ap.add_argument("--frame-interval", type=float, default=2.5)
    args = ap.parse_args(argv)
    b = pd.read_csv(ROOT / "docs/benchmark/benchmark_summary.csv")
    b = b[b.code == "current"].sort_values("step_over_spacing")
    x = b.step_over_spacing.to_numpy()
    w = pd.read_csv(ROOT / "docs/plate-analysis/well_summary.csv")
    w = w[w.window == args.window].copy()
    w["well"] = w.well.str.replace("well_", "")
    w["step_over_spacing"] = w.median_step_um_min * args.frame_interval / w.median_nn_dist_um
    w["in_benchmark_range"] = (w.step_over_spacing >= x.min()) & (w.step_over_spacing <= x.max())
    for col, name in (("link_precision_strict", "benchmark_link_precision"), ("precision_supported", "benchmark_supported_step_precision"),
                      ("tracked_median_step_ratio", "benchmark_median_step_over_truth"), ("msd4_ratio", "benchmark_msd_10min_over_truth")):
        w[name] = np.where(w.in_benchmark_range, np.interp(w.step_over_spacing, x, b[col].to_numpy()), np.nan)
    cols = ["well", "condition", "density", "median_step_um_min", "median_nn_dist_um", "step_over_spacing", "in_benchmark_range",
            "benchmark_link_precision", "benchmark_supported_step_precision", "benchmark_median_step_over_truth", "benchmark_msd_10min_over_truth"]
    out = w[cols].sort_values("step_over_spacing").round(3)
    out.to_csv(ROOT / "docs/benchmark/plate_benchmark_lookup.csv", index=False)
    r = out[out.in_benchmark_range]
    print(f"{len(r)} of {len(out)} wells inside the simulated range {x.min():.2f}-{x.max():.2f}; "
          f"{int((r.benchmark_link_precision >= 0.9).sum())} of those at a ratio where benchmark link precision was >= 0.90")


if __name__ == "__main__":
    main()
