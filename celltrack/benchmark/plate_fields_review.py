"""Review picture for the plate-field comparison: the raw field of the wells that change most, with an outline around
every object kept under the corrected settings. Green: at least half of the object is also covered by an object kept
under the October settings. Magenta: it is not, so only the corrected settings found it. Objects kept only under the
October settings are outlined in yellow.

Usage:  python celltrack/benchmark/plate_fields_review.py outputs/plate-fields outputs/three-well-rerun-7d54c17/matched \
            [--wells C5 D5 E5 F5 H5 C2 D2 F2] [--frame 28] [--out docs/benchmark/plate_fields_review.jpg]
            [--tiles-dir docs/benchmark/figures]      also writes one unlabeled picture per well, fields_<well>.png
Looks for <root>/<well>/<setting>/ directly or one level down. Frame is relative to the 56-frame window.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import zarr
from PIL import Image, ImageDraw, ImageFont
from scipy import ndimage as ndi
from skimage.segmentation import find_boundaries

ROOT = Path(__file__).resolve().parents[2]


def find(roots, well, setting):
    for r in map(Path, roots):
        for cand in [r / well / setting, *r.glob(f"*/{well}/{setting}")]:
            if (cand / "masks.zarr").exists():
                return cand
    raise SystemExit(f"no output folder for {well} {setting}")


def kept_masks(folder: Path, t: int) -> np.ndarray:
    """Label image of the objects that reached the detection table (segmentation minus debris and masked objects)."""
    import pandas as pd
    m = np.asarray(zarr.open_array(folder / "masks.zarr", mode="r")[t])
    det = pd.read_parquet(folder / "detections.parquet", columns=["frame", "label"])
    keep = det.label[det.frame == t].to_numpy()
    return np.where(np.isin(m, keep), m, 0)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("roots", nargs="+")
    ap.add_argument("--wells", nargs="+", default=["C5", "D5", "E5", "F5", "H5", "C2", "D2", "F2"])
    ap.add_argument("--frame", type=int, default=28)
    ap.add_argument("--out", default=str(ROOT / "docs/benchmark/plate_fields_review.jpg"))
    ap.add_argument("--tiles-dir", default=None)
    args = ap.parse_args(argv)
    tiles = []
    for well in args.wells:
        new, old = find(args.roots, well, "retain_static"), find(args.roots, well, "standard")
        raw = np.asarray(zarr.open_array(new / "raw.zarr", mode="r")[args.frame]).astype(np.float32)
        g = np.clip((raw - 20) / 180, 0, 1)
        rgb = np.stack([g, g, g], -1)
        a, b = kept_masks(new, args.frame), kept_masks(old, args.frame)
        ids = np.unique(a[a > 0])
        covered = ndi.mean(b > 0, a, ids) if len(ids) else np.array([])
        both = np.isin(a, ids[covered >= 0.5])
        only_new = (a > 0) & ~both
        ids_b = np.unique(b[b > 0])
        only_old = np.isin(b, ids_b[ndi.mean(a > 0, b, ids_b) < 0.5]) if len(ids_b) else np.zeros_like(both)
        for mask, colour in ((both, (0.2, 0.85, 0.4)), (only_new, (0.95, 0.1, 0.65)), (only_old, (1.0, 0.85, 0.1))):
            lab = np.where(mask, np.where(a > 0, a, b), 0)
            rgb[ndi.binary_dilation(find_boundaries(lab, mode="outer"))] = colour
        im = Image.fromarray((rgb * 255).astype(np.uint8))
        if args.tiles_dir:
            im.save(Path(args.tiles_dir) / f"fields_{well}.png")
        d = ImageDraw.Draw(im)
        try:
            font = ImageFont.truetype("/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf", 22)
        except OSError:
            font = ImageFont.load_default()
        label = f"{well}: {len(np.unique(b)) - 1} -> {len(np.unique(a)) - 1}"
        d.rectangle([0, 0, 12 + d.textlength(label, font=font) + 8, 34], fill=(0, 0, 0))
        d.text((8, 5), label, fill=(255, 255, 255), font=font)
        tiles.append(np.asarray(im))
    n = len(tiles)
    cols = 4 if n > 4 else n
    rows = -(-n // cols)
    h, w = tiles[0].shape[:2]
    sheet = np.full((rows * h + (rows - 1) * 6, cols * w + (cols - 1) * 6, 3), 255, np.uint8)
    for i, t in enumerate(tiles):
        r, c = divmod(i, cols)
        sheet[r * (h + 6): r * (h + 6) + h, c * (w + 6): c * (w + 6) + w] = t
    Image.fromarray(sheet).save(args.out, quality=88)
    print(args.out, sheet.shape)


if __name__ == "__main__":
    main()
