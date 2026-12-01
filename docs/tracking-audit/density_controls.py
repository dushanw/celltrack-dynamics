"""Stress-test the full image readout with known motions and nuisance changes."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import tifffile
from scipy.ndimage import gaussian_filter

from celltrack.activity import contrast, mask_turnover

HERE = Path(__file__).resolve().parent


def render(coords, size=1536):
    # Identical bright cell centres with dark rims on a flat background.
    # Overlapping optical profiles add and clip, leaving crowding as a stressor.
    r = 12
    y, x = np.mgrid[-r:r+1, -r:r+1]
    rr = x*x + y*y
    kernel = 150*np.exp(-rr / 22) - 35*np.exp(-rr / 95)
    canvas = np.full((size + 2*r, size + 2*r), 90, dtype=np.float32)
    for y, x in coords:
        canvas[y:y+2*r+1, x:x+2*r+1] += kernel
    return canvas[r:-r, r:-r].clip(0, 255).astype(np.uint8)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("movies", type=Path, help="directory of original well TIFFs")
    args = p.parse_args()
    rows = []
    for seed in range(12):
        rng = np.random.default_rng(seed)
        points = rng.integers(50, 1486, size=(1000, 2))
        directions = np.array([[0, 1], [0, -1], [1, 0], [-1, 0]])[rng.integers(4, size=1000)]
        for count in [10, 100, 1000]:
            start = contrast(render(points[:count])) > 10
            for step in [0, 4, 12, 36]:
                end = contrast(render(points[:count] + step * directions[:count])) > 10
                rows.append(dict(seed=seed, n_cells=count, step_px=step, **mask_turnover(start, end)))
    df = pd.DataFrame(rows)
    df.groupby(["n_cells", "step_px"]).turnover.agg(["mean", "min", "max"]).to_csv(
        HERE / "synthetic_density.csv", float_format="%.6g")
    rows = []
    for well in ["A1", "A6", "E1", "E2", "E5", "H2"]:
        with tifffile.TiffFile(args.movies / f"well_{well}_stack.tif") as tif:
            a = tif.pages[144].asarray()[768:2304, 768:2304]
            b = tif.pages[145].asarray()[768:2304, 768:2304]
        ref = contrast(a) > 10
        for name, image in [("repeat", a), ("translate_2px", np.roll(a, 2, axis=1)),
                            ("blur_sigma_2px", gaussian_filter(a.astype(float), 2).round().astype(np.uint8)),
                            ("brightness_plus_5_clipped", np.minimum(a.astype(int)+5, 255).astype(np.uint8)),
                            ("next_frame", b)]:
            rows.append(dict(well=well, source_frame=144, change=name, **mask_turnover(ref, contrast(image) > 10)))
    pd.DataFrame(rows).to_csv(HERE / "image_controls.csv", index=False, float_format="%.6g")


if __name__ == "__main__":
    main()
