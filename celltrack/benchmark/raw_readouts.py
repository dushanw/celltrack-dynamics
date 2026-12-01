"""Known-answer test of the two raw-image readouts on full-size semi-synthetic fields (no segmentation, no linking).

Real cell crops on the real background of a whole 3072 px field, moving with a known step length, at 30 / 300 / 3,000
cells per field. The question is the one the plate cannot answer by itself: with the SAME motion, do image turnover
and the Fourier median step read the same for few and for many cells, and how close is the Fourier step to truth?

Usage:  python celltrack/benchmark/raw_readouts.py --stack /path/well_E1_stack.tif [--out docs/benchmark] [--work outputs/benchmark_raw]
Writes: raw_readout_truth.csv
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import tifffile

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from celltrack import activity, trackfree  # noqa: E402
from celltrack.synth import make_movie  # noqa: E402


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--stack", required=True)
    ap.add_argument("--out", default=str(ROOT / "docs/benchmark"))
    ap.add_argument("--work", default=str(ROOT / "outputs/benchmark_raw"))
    ap.add_argument("--cells", type=int, nargs="+", default=[30, 300, 3000])
    ap.add_argument("--steps", type=float, nargs="+", default=[7, 22, 48])
    ap.add_argument("--frames", type=int, default=36)
    ap.add_argument("--seeds", type=int, default=2)
    args = ap.parse_args(argv)
    rows = []
    for n in args.cells:
        for s in args.steps:
            for seed in range(args.seeds):
                d = Path(args.work) / f"n{n}_s{s:g}_r{seed}"
                meta = make_movie(args.stack, str(d), n, s, args.frames, size=3072, crop_yx=(0, 0), seed=7 * seed + n + int(s))
                mov = tifffile.imread(d / "movie.tif")
                to = [activity.mask_turnover(activity.contrast(mov[t]) > 10, activity.contrast(mov[t + 1]) > 10)["turnover"] for t in range(0, len(mov) - 1, 3)]
                mass, stats = trackfree.mass_maps(str(d / "movie.tif"))
                tab, _ = trackfree.analyse(mass, stats, 4.0, 2.5, lags=(1,), windows={"all": (0, 1e9)})
                fm = float(tab.median_step_um.iloc[0]) if len(tab) else np.nan
                true_um = meta["step_median_px_true"] * 0.5
                rows.append(dict(n_cells=n, cells_per_mm2=meta["cells_per_frame"] / 2.359, nominal_step_px=s, seed=seed,
                                 true_median_step_um=true_um, turnover=float(np.nanmean(to)),
                                 fourier_median_step_um=fm, fourier_ratio=fm / true_um))
                (d / "movie.tif").unlink()        # 340 MB each; the truth table and meta stay
                print(rows[-1], flush=True)
    out = Path(args.out); out.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(out / "raw_readout_truth.csv", index=False)
    print(pd.DataFrame(rows).groupby(["nominal_step_px", "n_cells"])[["true_median_step_um", "turnover", "fourier_median_step_um", "fourier_ratio"]].mean().round(3).to_string())


if __name__ == "__main__":
    main()
