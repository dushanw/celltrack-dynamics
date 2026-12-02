"""Semi-synthetic movies with known cell identities (a benchmark that needs no annotator).

Real, isolated cells are cut out of early frames of a real movie (pixels and halo included) and pasted
onto that movie's own background. Each pasted cell then follows a random walk whose step length is
set by the user, with soft repulsion so cells touch but do not pass through one another, a slow random
rotation and occasional changes of shape (a different real crop). Cells enter and leave through an
invisible margin around the field. Positions and identities are written next to the movie, so the
unmodified pipeline can be run on it and every detection, link and speed can be compared with truth.

What this does and does not test: image texture, halos, crowding, entering/leaving and chunk joins are
real or realistic; motion is an uncorrelated or weakly persistent random walk with heterogeneous speeds,
there is no division or death, and cells keep their brightness. Accuracy numbers therefore calibrate
the pipeline's consistency flags against step length and density; they are not accuracy on real movies.

Usage:
    python -m celltrack.synth make --stack well_E1_stack.tif --out DIR --n-cells 120 --step-px 16 \\
        [--frames 48 --size 896 --speed-cv 0.5 --persistence 0.2 --seed 0]
Writes DIR/movie.tif (T, Y, X uint8), DIR/truth.parquet (frame, truth_id, cell, x, y, patch) and DIR/meta.json.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
import tifffile
from scipy import ndimage as ndi
from scipy.spatial import cKDTree
from skimage import measure

PATCH = 64       # side of a cell patch, px
MARGIN = 72      # invisible border of the simulation arena, px


# --------------------------------------------------------------------------- real cell crops
def harvest_cells(stack, frames, n_max: int = 400, thr: float = 22.0, isolate_px: int = 10) -> list[tuple[np.ndarray, np.ndarray]]:
    """Isolated single cells as (deviation from background, alpha) patches of PATCH x PATCH px."""
    out, h = [], PATCH // 2
    se = ndi.generate_binary_structure(2, 1)
    for t in frames:
        f = np.asarray(stack[t]).astype(np.float32)
        med = float(np.median(f[::4, ::4]))
        fg = ndi.gaussian_filter(np.abs(f - med), 1.0) > thr
        fg = ndi.binary_fill_holes(ndi.binary_closing(fg, se, iterations=2))
        lab = measure.label(fg)
        for r in measure.regionprops(lab):
            if not (300 <= r.area <= 1600) or r.solidity < 0.8:
                continue
            cy, cx = (int(round(v)) for v in r.centroid)
            if cy < h + 8 or cx < h + 8 or cy > f.shape[0] - h - 8 or cx > f.shape[1] - h - 8:
                continue
            win = lab[cy - h: cy + h, cx - h: cx + h]
            own = win == r.label
            if own.sum() < 0.98 * r.area:                 # the cell must fit inside the patch
                continue
            near = ndi.binary_dilation(own, se, iterations=isolate_px)
            if ((win > 0) & ~own & near).any():           # another object too close: not isolated
                continue
            alpha = ndi.gaussian_filter(ndi.binary_dilation(own, se, iterations=9).astype(np.float32), 2.0)
            dev = (f[cy - h: cy + h, cx - h: cx + h] - med) * alpha
            out.append((dev.astype(np.float32), np.clip(alpha, 0, 1)))
            if len(out) >= n_max:
                return out
    return out


def temporal_background(stack, y0: int, x0: int, size: int, n: int = 48) -> np.ndarray:
    idx = np.linspace(0, stack.shape[0] - 1, n).round().astype(int)
    return np.median(np.stack([np.asarray(stack[t, y0: y0 + size, x0: x0 + size]) for t in idx], 0), 0).astype(np.float32)


# --------------------------------------------------------------------------- motion with known identities
def simulate_tracks(n_cells: int, n_frames: int, size: int, step_median_px: float, speed_cv: float = 0.5,
                    persistence: float = 0.2, d_min: float = 24.0, rng=None):
    """Positions (T, N, 2) in arena coordinates (0 .. size + 2*MARGIN, periodic) and truth ids (T, N).

    n_cells is the expected number inside the visible size x size field. A cell that wraps around the
    arena gets a new truth id (it left and something else entered).
    """
    rng = rng or np.random.default_rng(0)
    L = size + 2 * MARGIN
    n = int(round(n_cells * (L / size) ** 2))
    pos = np.empty((0, 2))
    while len(pos) < n:                                    # sequential placement with a minimum distance
        cand = rng.uniform(0, L, (n * 2, 2))
        for c in cand:
            if len(pos) == 0 or cKDTree(pos, boxsize=L).query(c)[0] >= d_min:
                pos = np.vstack([pos, c])
                if len(pos) == n:
                    break
    sig = np.sqrt(np.log1p(speed_cv ** 2))
    fac = np.exp(rng.normal(-0.5 * sig ** 2, sig, n)) if speed_cv > 0 else np.ones(n)
    s = step_median_px / np.sqrt(2 * np.log(2)) * fac      # per-axis step sd; Rayleigh median = s * sqrt(2 ln 2)
    v = rng.normal(0, 1, (n, 2)) * s[:, None]
    traj = np.empty((n_frames, n, 2))
    ids = np.empty((n_frames, n), int)
    cur = np.arange(n)
    nxt = n
    for t in range(n_frames):
        traj[t], ids[t] = pos, cur
        v = persistence * v + np.sqrt(1 - persistence ** 2) * rng.normal(0, 1, (n, 2)) * s[:, None]
        new = pos + v
        for _ in range(4):                                 # soft repulsion: touching, not overlapping
            tree = cKDTree(new % L, boxsize=L)
            pairs = tree.query_pairs(d_min, output_type="ndarray")
            if not len(pairs):
                break
            d = new[pairs[:, 0]] - new[pairs[:, 1]]
            d -= L * np.round(d / L)
            dist = np.hypot(*d.T) + 1e-6
            push = (0.5 * (d_min - dist) / dist)[:, None] * d
            np.add.at(new, pairs[:, 0], push)
            np.add.at(new, pairs[:, 1], -push)
        wrapped = ((new < 0) | (new >= L)).any(1)
        pos = new % L
        cur = cur.copy()
        cur[wrapped] = np.arange(nxt, nxt + wrapped.sum())
        nxt += int(wrapped.sum())
    return traj, ids, fac


# --------------------------------------------------------------------------- rendering
def _place(canvas: np.ndarray, dev: np.ndarray, x: float, y: float, angle: float):
    """Add one rotated patch with its centre at (x, y) in canvas coordinates (sub-pixel, clipped at the border)."""
    h = PATCH // 2
    iy, ix = int(np.floor(y)) - h, int(np.floor(x)) - h
    c, s = np.cos(angle), np.sin(angle)
    rot = np.array([[c, -s], [s, c]])
    centre = np.array([h - 0.5, h - 0.5])
    shift = np.array([y - np.floor(y), x - np.floor(x)])
    offset = centre - rot @ (centre + shift)
    p = ndi.affine_transform(dev, rot, offset=offset, order=1, mode="constant", cval=0.0)
    y0, y1, x0, x1 = max(iy, 0), min(iy + PATCH, canvas.shape[0]), max(ix, 0), min(ix + PATCH, canvas.shape[1])
    if y1 > y0 and x1 > x0:
        canvas[y0:y1, x0:x1] += p[y0 - iy: y1 - iy, x0 - ix: x1 - ix]


def make_movie(stack_path: str, out_dir: str, n_cells: int, step_median_px: float, n_frames: int = 48, size: int = 896,
               speed_cv: float = 0.5, persistence: float = 0.2, crop_yx=(1088, 1088), noise_sd: float = 1.5,
               shape_switch: float = 0.08, seed: int = 0) -> dict:
    rng = np.random.default_rng(seed)
    stack = tifffile.memmap(stack_path)
    cells = harvest_cells(stack, range(0, 72, 6))
    if len(cells) < 50:
        raise RuntimeError(f"only {len(cells)} isolated cells found to paste")
    bg = temporal_background(stack, crop_yx[0], crop_yx[1], size)
    traj, ids, fac = simulate_tracks(n_cells, n_frames, size, step_median_px, speed_cv, persistence, rng=rng)
    n = traj.shape[1]
    patch = rng.integers(0, len(cells), n)
    angle = rng.uniform(0, 2 * np.pi, n)
    movie = np.empty((n_frames, size, size), np.uint8)
    rows = []
    for t in range(n_frames):
        switch = rng.random(n) < shape_switch
        patch[switch] = rng.integers(0, len(cells), int(switch.sum()))
        angle = angle + rng.normal(0, np.deg2rad(15), n)
        canvas = bg.copy()
        xy = traj[t] - MARGIN                                # visible-field coordinates
        vis = (xy > -PATCH / 2).all(1) & (xy < size + PATCH / 2).all(1)
        for j in np.where(vis)[0]:
            _place(canvas, cells[patch[j]][0], xy[j, 0], xy[j, 1], angle[j])
        canvas += rng.normal(0, noise_sd, canvas.shape).astype(np.float32)
        movie[t] = np.clip(canvas, 0, 255).astype(np.uint8)
        inside = (xy >= 0).all(1) & (xy < size).all(1)
        for j in np.where(inside)[0]:
            rows.append((t, int(ids[t, j]), j, float(xy[j, 0]), float(xy[j, 1]), int(patch[j])))
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    tifffile.imwrite(out / "movie.tif", movie, bigtiff=True, metadata={"axes": "TYX"})
    truth = pd.DataFrame(rows, columns=["frame", "truth_id", "cell", "x", "y", "patch"])
    truth.to_parquet(out / "truth.parquet", index=False)
    step = truth.sort_values(["truth_id", "frame"])
    d = step.groupby("truth_id")[["x", "y", "frame"]].diff()
    steps = np.hypot(d.x, d.y)[d.frame == 1]
    meta = dict(source=Path(stack_path).name, n_frames=n_frames, size=size, n_cells_nominal=n_cells,
                cells_per_frame=float(truth.groupby("frame").size().mean()), step_median_px_nominal=step_median_px,
                step_median_px_true=float(steps.median()), step_mean_px_true=float(steps.mean()),
                speed_cv=speed_cv, persistence=persistence, n_patches=len(cells), seed=seed,
                median_nn_dist_px=float(np.median([cKDTree(g[["x", "y"]].to_numpy()).query(g[["x", "y"]].to_numpy(), 2)[0][:, 1].mean()
                                                   for _, g in truth.groupby("frame") if len(g) > 1])))
    json.dump(meta, open(out / "meta.json", "w"), indent=1)
    return meta


def main(argv=None):
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    m = sub.add_parser("make")
    m.add_argument("--stack", required=True); m.add_argument("--out", required=True)
    m.add_argument("--n-cells", type=int, default=120); m.add_argument("--step-px", type=float, default=16.0)
    m.add_argument("--frames", type=int, default=48); m.add_argument("--size", type=int, default=896)
    m.add_argument("--speed-cv", type=float, default=0.5); m.add_argument("--persistence", type=float, default=0.2)
    m.add_argument("--seed", type=int, default=0)
    args = ap.parse_args(argv)
    print(json.dumps(make_movie(args.stack, args.out, args.n_cells, args.step_px, args.frames, args.size,
                                args.speed_cv, args.persistence, seed=args.seed), indent=1))


if __name__ == "__main__":
    main()
