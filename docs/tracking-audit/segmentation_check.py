"""Sensitivity of segmentation to background smoothing and automatic exclusion.

Four fixed central fields, same frame and published MCAM calibration. Run from
the repo root. The two settings are crossed on identical Cellpose predictions.
"""
import argparse
import copy
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import tifffile
from scipy.ndimage import gaussian_filter
from skimage.segmentation import find_boundaries

from celltrack.common import load_config
from celltrack.ingest import bubble_mask_from_background, temporal_median_background
from celltrack.segment import clean_masks, load_model, segment_frame

HERE = Path(__file__).resolve().parent


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("movies", type=Path)
    args = p.parse_args()
    cfg = load_config()
    model = load_model(cfg)
    rows = []
    fig, axes = plt.subplots(4, 3, figsize=(9, 11), layout="constrained")
    for i, well in enumerate(["A6", "B6", "E5", "E1"]):
        # Keep 256 px of context for the 64-px smoother; evaluate the centre.
        raw = tifffile.memmap(args.movies / f"well_{well}_stack.tif", mode="r")
        h, w = raw.shape[1:]
        y, x = h // 2 - 512, w // 2 - 512
        patch = raw[:, y:y+1024, x:x+1024]
        median = temporal_median_background(patch, 48, 0)
        baseline = gaussian_filter(median, 2.0)
        bubble = bubble_mask_from_background(baseline, cfg["segmentation"]["bubble_dilate_px"])[256:768, 256:768]
        a = patch[144, 256:768, 256:768]
        axes[i, 0].imshow(a, cmap="gray", vmin=0, vmax=255)
        axes[i, 0].set_ylabel(well)
        for col, sigma in enumerate([2, 64], 1):
            bg = baseline if sigma == 2 else gaussian_filter(median, sigma)
            flat = np.clip(a * (np.median(bg) / np.clip(bg[256:768, 256:768], 1, None)), 0, 255).astype(np.uint8)
            masks = segment_frame(model, flat, cfg)
            areas = np.bincount(masks.ravel())[1:]
            for exclude in [True, False]:
                settings = copy.deepcopy(cfg)
                settings["segmentation"]["apply_bubble_mask"] = exclude
                cells, _ = clean_masks(masks, bubble, settings)
                without_cap = copy.deepcopy(settings)
                without_cap["segmentation"]["max_area_px"] = cells.size
                uncapped, _ = clean_masks(masks, bubble, without_cap)
                rows.append(dict(well=well, frame=144, y=y+256, x=x+256, size=512,
                                 background_sigma_px=sigma, apply_bubble_mask=exclude,
                                 candidate_mask_fraction=bubble.mean(), n_objects=int(cells.max()),
                                 segmented_fraction=float((cells > 0).mean()),
                                 max_predicted_area_px=int(areas.max(initial=0)),
                                 n_objects_without_upper_area_cut=int(uncapped.max())))
                if (sigma == 2 and exclude) or (sigma == 64 and not exclude):
                    axes[i, col].imshow(a, cmap="gray", vmin=0, vmax=255)
                    border = find_boundaries(cells, mode="outer")
                    axes[i, col].imshow(np.ma.masked_where(~border, border), cmap="autumn", vmin=0, vmax=1, alpha=.85)
                    axes[i, col].text(.02, .95, f"{cells.max()} object" + ("s" if cells.max() != 1 else ""), transform=axes[i, col].transAxes,
                                      color="white", va="top", bbox={"facecolor":"black", "alpha":.65, "pad":2})
    for ax, title in zip(axes[0], ["Raw phase, frame 144", "Baseline outlines", "64 px, exclusions off"]):
        ax.set_title(title)
    for ax in axes.flat:
        ax.set_xticks([])
        ax.set_yticks([])
    fig.savefig(HERE / "segmentation_check.jpg", dpi=140)
    pd.DataFrame(rows).to_csv(HERE / "segmentation_check.csv", index=False, float_format="%.6g")


if __name__ == "__main__":
    main()
