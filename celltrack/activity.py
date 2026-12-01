"""Measure change in a well directly from consecutive raw phase images.

The score is spatial foreground turnover relative to independent occupancy at
the observed foreground fractions. A repeated image scores zero. Independent
masks score about one. Focus changes and stage motion count as image change.
"""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import tifffile
from scipy.ndimage import gaussian_filter


def contrast(image: np.ndarray) -> np.ndarray:
    """Absolute bandpass response in 8-bit intensity units (MCAM, 0.5 µm/px)."""
    if image.ndim != 2 or image.dtype != np.uint8 or min(image.shape) < 2:
        raise ValueError("expected a 2-D uint8 phase image at least 2 × 2 pixels")
    # Average 2 x 2 pixels, then measure contrast against the local background.
    h, w = image.shape
    a = image[:h - h % 2, :w - w % 2]
    b = a[::2, ::2].astype(np.float32)
    b += a[1::2, ::2]
    b += a[::2, 1::2]
    b += a[1::2, 1::2]
    b *= 0.25
    return np.abs(gaussian_filter(b, 1) - gaussian_filter(b, 6))


def mask_turnover(a: np.ndarray, b: np.ndarray) -> dict:
    """Compare corresponding fields. Pixels are equally weighted within a pair."""
    if a.shape != b.shape or a.size == 0:
        raise ValueError("the two masks must cover the same nonempty field")
    p, q = float(a.mean()), float(b.mean())
    changed = float(np.count_nonzero(a != b) / a.size)
    expected = p * (1 - q) + q * (1 - p)
    # An empty/saturated member gives no information about cell motion.
    valid = 0 < p < 1 and 0 < q < 1
    return dict(foreground_from=p, foreground_to=q, changed_fraction=changed,
                turnover=changed / expected if valid else np.nan)


def measure_stack(path: Path, start: int, stop: int | None, stride: int,
                  dt: float, thresholds: list[float]) -> list[dict]:
    rows = []
    with tifffile.TiffFile(path) as tif:
        series = tif.series[0]
        shape = series.shape
        if len(shape) != 3 or shape[0] != len(series.pages):
            raise ValueError(f"{path}: expected a TYX movie with one image per TIFF page")
        end = min(stop, shape[0]) if stop is not None else shape[0]
        if start + 1 >= end:
            raise ValueError(f"{path}: selected range must contain two consecutive frames")
        for t in range(start, end - 1, stride):
            a = contrast(series.pages[t].asarray())
            b = contrast(series.pages[t + 1].asarray())
            for threshold in thresholds:
                rows.append(dict(well=path.stem.removesuffix("_stack"), frame=t,
                                 next_frame=t + 1, hours=t * dt / 60,
                                 frame_interval_min=dt, contrast_threshold=threshold,
                                 **mask_turnover(a > threshold, b > threshold)))
    return rows


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("tiffs", type=Path, nargs="+")
    p.add_argument("--out", type=Path, required=True, help="CSV, one row per well/pair/threshold")
    p.add_argument("--start", type=int, default=0)
    p.add_argument("--stop", type=int, help="exclusive frame index")
    p.add_argument("--stride", type=int, default=12, help="sample every Nth pair; endpoints are always adjacent")
    p.add_argument("--frame-interval", type=float, default=2.5, help="minutes between frames")
    p.add_argument("--threshold", type=float, nargs="+", default=[10.0], help="8-bit local contrast thresholds")
    p.add_argument("--jobs", type=int, default=1, help="wells to read in parallel")
    args = p.parse_args(argv)
    if (min(args.jobs, args.stride) < 1 or args.start < 0 or args.frame_interval <= 0
            or not all(np.isfinite(t) and t > 0 for t in args.threshold)):
        p.error("jobs, stride, frame interval and thresholds must be positive, and start nonnegative")
    def measure(path):
        return measure_stack(path, args.start, args.stop, args.stride, args.frame_interval, args.threshold)
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        df = pd.DataFrame(row for well in pool.map(measure, args.tiffs) for row in well)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(args.out, index=False, float_format="%.8g")


if __name__ == "__main__":
    main()
