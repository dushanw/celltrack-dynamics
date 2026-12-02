"""Experimental Fourier image-correlation analysis for label-free movies.

Threshold absolute contrast about each frame's median, average to 8x8-pixel
bins, and compare Fourier amplitudes at each lag. The primary observable is
g(q, lag), a normalized correlation of intensity patterns. Its normalization
can reduce sensitivity to particle count under independent motion and stable
object contrast. Clustering, cell arrival, focus and changing appearance can
also affect the signal.

A nonnegative mixture of isotropic Gaussian displacements is fitted over a
finite frequency band. The inferred median, MSD and stationary fraction are
signal-weighted model estimates. Different mixtures can fit the same finite
band, particularly in crowded fields. The amplitude residual called 'loss'
can be negative and has no interpretation as a fraction of cells lost.

Usage:
    python -m celltrack.trackfree simulate                      # known-answer test, 7 motion models x 3 densities
    python -m celltrack.trackfree density-test                  # same motion with 10 / 100 / 1000 cells
    python -m celltrack.trackfree well  --tif well_E1_stack.tif --out outdir [--cache dir]
    python -m celltrack.trackfree plate --data-dir DIR --out outdir --jobs 12
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

LAGS = (1, 2, 3, 4, 6, 8, 12, 16, 24, 36, 48)
WINDOWS = {"0-6h": (0, 6), "6-12h": (6, 12), "12-18h": (12, 18), "18-24h": (18, 24), "all": (0, 1e9)}


# --------------------------------------------------------------------------- cell-mass maps
def mass_maps(tif_path: str, bin_factor: int = 8, thr: float = 20.0, cache: str | None = None):
    """(T, Y/bin, X/bin) float32 cell-mass maps and per-frame stats (background level, coverage)."""
    import cv2
    import tifffile

    import tempfile

    source = Path(tif_path).resolve()
    stat = source.stat()
    key = json.dumps([str(source), stat.st_size, stat.st_mtime_ns, bin_factor, thr])
    if cache and Path(cache).exists():
        with np.load(cache) as z:
            if "source_key" in z and str(z["source_key"]) == key:
                return z["mass"], pd.DataFrame({"bg": z["bg"], "coverage": z["coverage"]})
    mm = tifffile.memmap(source, mode="r")
    if mm.ndim != 3 or mm.dtype != np.uint8 or min(mm.shape[1:]) < 3 * bin_factor:
        raise ValueError("expected an uncompressed TYX uint8 movie at least three bins across")
    T, H, W = mm.shape
    out = np.empty((T, H // bin_factor, W // bin_factor), np.float32)
    bg = np.empty(T, np.float32)
    cov = np.empty(T, np.float32)
    for t in range(T):
        f = np.asarray(mm[t]).astype(np.float32)
        b = np.median(f[::4, ::4])
        a = np.abs(f - b)
        a -= thr
        np.clip(a, 0, None, out=a)
        bg[t] = b
        cov[t] = float((a > 10).mean())  # |I - bg| > thr + 10: pixels that clearly belong to an object
        out[t] = cv2.resize(a, (W // bin_factor, H // bin_factor), interpolation=cv2.INTER_AREA)
    if cache:
        Path(cache).parent.mkdir(parents=True, exist_ok=True)
        with tempfile.NamedTemporaryFile(dir=Path(cache).parent, suffix=".npz", delete=False) as fp:
            temp = Path(fp.name)
        try:
            np.savez(temp, source_key=key, mass=out, bg=bg, coverage=cov)
            temp.replace(cache)
        finally:
            temp.unlink(missing_ok=True)
    return out, pd.DataFrame({"bg": bg, "coverage": cov})


# --------------------------------------------------------------------------- g(q, tau)
def _hann2(n_y: int, n_x: int) -> np.ndarray:
    return np.outer(np.hanning(n_y), np.hanning(n_x)).astype(np.float32)


def isf(mass: np.ndarray, lags=LAGS, px_um: float = 4.0, k_max: int = 96):
    """Normalised temporal correlation g(q, tau), radially averaged.

    Returns q (rad/um) for integer radial bins k = 1..k_max, g with shape (len(lags), k_max),
    and the number of Fourier modes per bin. px_um is the size of a (binned) pixel.
    """
    T, H, W = mass.shape
    win = _hann2(H, W)
    wsum = win.sum()
    F = np.empty((T, H, W // 2 + 1), np.complex64)
    for t in range(T):
        m = mass[t]
        m = (m - (m * win).sum() / wsum) * win
        F[t] = np.fft.rfft2(m)
    ky = np.fft.fftfreq(H) * H
    kx = np.fft.rfftfreq(W) * W
    kr = np.hypot(ky[:, None], kx[None, :] * (H / W))
    kbin = np.rint(kr).astype(int)
    ok = (kbin >= 1) & (kbin <= k_max)
    idx = kbin[ok]
    n_modes = np.bincount(idx, minlength=k_max + 1)[1:]
    P = (F.real ** 2 + F.imag ** 2)
    g = np.full((len(lags), k_max), np.nan, np.float64)
    for i, lag in enumerate(lags):
        if lag >= T - 2:
            continue
        num = (F[lag:].real * F[:-lag].real + F[lag:].imag * F[:-lag].imag).sum(0)
        # Use the earlier power spectrum as the reference for this lag.
        den = P[:-lag].sum(0)
        nb = np.bincount(idx, weights=num[ok], minlength=k_max + 1)[1:]
        db = np.bincount(idx, weights=den[ok], minlength=k_max + 1)[1:]
        np.divide(nb, db, out=g[i], where=db > 0)
    q = 2 * np.pi * np.arange(1, k_max + 1) / (H * px_um)
    return q, g, n_modes


MSD_GRID = np.concatenate([[0.0], np.geomspace(1.5, 40000.0, 22)])  # um^2; 0 = did not move
K_MIN = 4   # radial bins below this (wavelength > FOV/4) carry the slowly varying cell-density profile of the
            # well, which stays correlated even when individual cells are replaced, so they are not used


def msd_from_g(q: np.ndarray, g_row: np.ndarray, n_modes: np.ndarray, k_min: int = K_MIN, q_max: float = 0.2,
               step_edges_um: tuple = ()) -> dict:
    """Non-negative mixture fit   g(q) = sum_j w_j exp(-q^2 m_j / 4),   m_j on a fixed log grid (um^2).

    The grid allows a stationary component and a range of displacement
    scales. Restricting q reduces sensitivity to small shape changes. The
    returned moments and radial step CDF are conditional on this fit.
    """
    from scipy.optimize import brentq, nnls

    out = dict(msd_um2=np.nan, median_step_um=np.nan, w_immobile=np.nan, loss=np.nan, n_bins=0, fit_rms=np.nan)
    k = np.arange(1, len(q) + 1)
    sel = (k >= k_min) & (q <= q_max) & np.isfinite(g_row) & (n_modes > 0)
    if sel.sum() < 6:
        return out
    x = q[sel] ** 2
    wgt = np.sqrt(n_modes[sel] / n_modes[sel].max())
    # displacements too large to leave any correlation at the longest wavelength used cannot be told from
    # objects that vanished, so the grid stops where exp(-q_min^2 m / 4) = 1/2; the rest is reported as loss
    grid = MSD_GRID[MSD_GRID <= 4 * np.log(2) / x.min()]
    A = np.exp(-np.outer(x, grid) / 4.0)
    w, _ = nnls(A * wgt[:, None], g_row[sel] * wgt)
    tot = w.sum()
    if tot <= 0:
        return out
    p = w / tot
    cdf = lambda r: float((p[1:] * (1 - np.exp(-r * r / grid[1:]))).sum() + p[0])  # noqa: E731
    med = 0.0 if p[0] >= 0.5 else brentq(lambda r: cdf(r) - 0.5, 0.0, 2000.0)
    out.update(msd_um2=float((p * grid).sum()), median_step_um=float(med), w_immobile=float(p[0]),
               loss=float(1 - tot), n_bins=int(sel.sum()), msd_cap_um2=float(grid.max()),
               fit_rms=float(np.sqrt(np.mean((A @ w - g_row[sel]) ** 2))))
    for e in step_edges_um:
        out[f"frac_step_lt_{e:g}um"] = cdf(e)
    return out


def analyse(mass: np.ndarray, stats: pd.DataFrame, px_um: float, dt_min: float, lags=LAGS,
            windows=WINDOWS, q_ref: float = 0.2, state_edges_um: tuple | None = None) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Per window x lag table (MSD, c0, g at the reference wavelength 2*pi/q_ref) and the long g(q, tau) table."""
    if state_edges_um is None:
        # Reference speeds in µm/min used in the original MCAM Fourier analysis.
        state_edges_um = (1.07 * dt_min, 3.71 * dt_min)
    T = mass.shape[0]
    hours = np.arange(T) * dt_min / 60
    rows, grows = [], []
    for wname, (h0, h1) in windows.items():
        sel = np.where((hours >= h0) & (hours < h1))[0]
        if len(sel) < 30:
            continue
        m = mass[sel[0]: sel[-1] + 1]
        q, g, n_modes = isf(m, lags, px_um)
        kref = int(np.argmin(np.abs(q - q_ref)))
        for i, lag in enumerate(lags):
            if not np.isfinite(g[i]).any():
                continue
            fit = msd_from_g(q, g[i], n_modes, step_edges_um=state_edges_um if lag == 1 else ())
            rows.append(dict(window=wname, lag_frames=lag, lag_min=lag * dt_min, **fit,
                             g_ref=float(np.nanmean(g[i, max(0, kref - 2): kref + 3])),
                             coverage=float(stats.coverage.iloc[sel].mean())))
            if wname == "all":
                for kk in range(len(q)):
                    grows.append(dict(lag_frames=lag, q_rad_um=q[kk], g=g[i, kk], n_modes=int(n_modes[kk])))
    return pd.DataFrame(rows), pd.DataFrame(grows)


def summarise(tab: pd.DataFrame, dt_min: float) -> pd.DataFrame:
    """One row per window: MSD at 2.5 / 10 / 30 min, median step speed, alpha (lags 1-12), state fractions."""
    rows = []
    if tab.empty:
        return pd.DataFrame(columns=["window", "coverage", "tf_median_step_um_min"])
    def time_label(lag):
        mins = lag * dt_min
        return f"{mins:g}min".replace(".", "p")
    for wname, t in tab.groupby("window", sort=False):
        t = t.set_index("lag_frames")
        r = dict(window=wname, coverage=float(t.coverage.iloc[0]))
        for lag in (1, 4, 12):
            r[f"tf_msd_{time_label(lag)}_um2"] = float(t.msd_um2.get(lag, np.nan))
        r["tf_median_step_um_min"] = float(t.median_step_um.get(1, np.nan)) / dt_min
        r["tf_rms_step_um_min"] = float(np.sqrt(max(r[f"tf_msd_{time_label(1)}_um2"], 0))) / dt_min
        f = t[(t.index >= 1) & (t.index <= 12) & (t.msd_um2 > 0)]
        if len(f) >= 3:
            a, _ = np.polyfit(np.log(f.index.to_numpy() * dt_min), np.log(f.msd_um2.to_numpy()), 1)
            r["tf_alpha"] = float(a)
            r["tf_D_um2_min"] = float(np.polyfit(f.index.to_numpy() * dt_min, f.msd_um2.to_numpy(), 1)[0] / 4)
        cols = sorted(c for c in t.columns if c.startswith("frac_step_lt_"))
        if len(cols) == 2:   # same cut-offs as the plate-wide stationary / slow / fast states
            lo, hi = sorted(cols, key=lambda c: float(c.split("_")[-1][:-2]))
            r["tf_frac_stationary"] = float(t[lo].get(1, np.nan))
            r["tf_frac_fast"] = 1 - float(t[hi].get(1, np.nan))
        r[f"tf_loss_{time_label(1)}"] = float(t.loss.get(1, np.nan))
        r[f"tf_immobile_{time_label(12)}"] = float(t.w_immobile.get(12, np.nan))
        r["tf_immobile_2h" if dt_min == 2.5 else f"tf_immobile_{time_label(48)}"] = float(t.w_immobile.get(48, np.nan))
        r[f"tf_g_cellscale_{time_label(12)}"] = float(t.g_ref.get(12, np.nan))
        rows.append(r)
    return pd.DataFrame(rows)


# --------------------------------------------------------------------------- known-answer simulation
def simulate(n_cells: int, n_frames: int = 160, size_px: int = 384, px_um: float = 4.0, step_sd_um: float = 6.0,
             immobile_frac: float = 0.0, speed_cv: float = 0.0, clustered: bool = False, persistence: float = 0.0,
             blob_sd_px: float = 1.2, seed: int = 0):
    """Mass-map movie of blobs performing (persistent) random walks with a known MSD.

    step_sd_um is the per-axis step standard deviation of an average cell (MSD(1) = 2 sd^2 for a plain walk);
    speed_cv draws a lognormal per-cell speed factor; persistence in [0, 1) is the AR(1) velocity correlation.
    Returns (mass, true_msd_um2 by lag for LAGS).
    """
    rng = np.random.default_rng(seed)
    L = size_px * px_um
    if clustered:
        centres = rng.uniform(0, L, (max(4, n_cells // 25), 2))
        pos = centres[rng.integers(0, len(centres), n_cells)] + rng.normal(0, 40.0, (n_cells, 2))
    else:
        pos = rng.uniform(0, L, (n_cells, 2))
    fac = np.exp(rng.normal(-0.5 * np.log1p(speed_cv ** 2), np.sqrt(np.log1p(speed_cv ** 2)), n_cells)) if speed_cv > 0 else np.ones(n_cells)
    fac[rng.random(n_cells) < immobile_frac] = 0.0
    amp = rng.uniform(0.6, 1.4, n_cells)
    traj = np.empty((n_frames, n_cells, 2))
    v = rng.normal(0, step_sd_um, (n_cells, 2)) * fac[:, None]
    for t in range(n_frames):
        traj[t] = pos
        v = persistence * v + np.sqrt(1 - persistence ** 2) * rng.normal(0, step_sd_um, (n_cells, 2)) * fac[:, None]
        pos = pos + v
    true = {}
    for lag in LAGS:
        if lag < n_frames:
            d = traj[lag:] - traj[:-lag]
            w2 = np.broadcast_to(amp[None, :] ** 2, d.shape[:2]).ravel()   # g weights each cell by its mass^2
            r2 = (d ** 2).sum(-1).ravel()
            o = np.argsort(r2)
            cw = np.cumsum(w2[o]) / w2.sum()
            true[lag] = float((r2 * w2).sum() / w2.sum())
            true[f"median_step_{lag}"] = float(np.sqrt(r2[o][np.searchsorted(cw, 0.5)]))
    # render (periodic wrap keeps the density constant; the estimator itself assumes nothing about borders)
    mass = np.zeros((n_frames, size_px, size_px), np.float32)
    r = int(np.ceil(4 * blob_sd_px))
    oy, ox = np.mgrid[-r: r + 1, -r: r + 1]
    for t in range(n_frames):
        p = (traj[t] / px_um) % size_px
        iy, ix = np.floor(p[:, 1]).astype(int), np.floor(p[:, 0]).astype(int)
        fy, fx = p[:, 1] - iy, p[:, 0] - ix
        kern = amp[:, None, None] * np.exp(-((oy[None] - fy[:, None, None]) ** 2 + (ox[None] - fx[:, None, None]) ** 2) / (2 * blob_sd_px ** 2))
        yy = (iy[:, None, None] + oy[None]) % size_px
        xx = (ix[:, None, None] + ox[None]) % size_px
        np.add.at(mass[t], (yy.ravel(), xx.ravel()), kern.ravel().astype(np.float32))
    mass += rng.normal(0, 0.02, mass.shape).astype(np.float32)
    return mass, true


def cmd_simulate(args):
    rows = []
    cases = [
        ("random walk", dict()),
        ("heterogeneous speeds (CV 0.8)", dict(speed_cv=0.8)),
        ("40% immobile", dict(immobile_frac=0.4)),
        ("clustered start", dict(clustered=True)),
        ("clustered + 40% immobile + CV 0.8", dict(clustered=True, immobile_frac=0.4, speed_cv=0.8)),
        ("persistent (rho 0.6)", dict(persistence=0.6)),
        ("slow (1.5 um steps)", dict(step_sd_um=1.5)),
        ("fast (14 um steps)", dict(step_sd_um=14.0)),
    ]
    for label, kw in cases:
        for n in (100, 1000, 5000):
            mass, true = simulate(n, seed=n, **kw)
            stats = pd.DataFrame({"coverage": np.full(mass.shape[0], np.nan)})
            tab, _ = analyse(mass, stats, 4.0, 2.5, windows={"all": (0, 1e9)})
            for _, r in tab.iterrows():
                lag = int(r.lag_frames)
                if lag in (1, 4, 12):
                    rows.append(dict(case=label, n_cells=n, lag_frames=lag, msd_true_um2=true[lag], msd_est_um2=r.msd_um2,
                                     msd_ratio=r.msd_um2 / true[lag], median_step_true_um=true[f"median_step_{lag}"],
                                     median_step_est_um=r.median_step_um,
                                     step_ratio=r.median_step_um / max(true[f"median_step_{lag}"], 1e-9),
                                     w_immobile=r.w_immobile, loss=r.loss))
    out = pd.DataFrame(rows)
    Path(args.out).mkdir(parents=True, exist_ok=True)
    out.to_csv(Path(args.out) / "trackfree_simulation.csv", index=False)
    with pd.option_context("display.width", 200, "display.max_rows", 200):
        print(out.round(3).to_string(index=False))


def cmd_density_test(args):
    """Same motion, 10 / 100 / 1000 cells, several seeds: does the estimate depend on the number of cells?"""
    rows = []
    for med_um in (2.0, 6.0, 18.0):           # median step per frame (4, 12, 36 px at 0.5 um/px)
        sd = med_um / np.sqrt(2 * np.log(2))   # Rayleigh median = sd * sqrt(2 ln 2)
        for n in (10, 100, 1000):
            for seed in range(args.seeds):
                mass, true = simulate(n, n_frames=160, step_sd_um=sd, seed=1000 * seed + n)
                stats = pd.DataFrame({"coverage": np.full(mass.shape[0], np.nan)})
                tab, _ = analyse(mass, stats, 4.0, 2.5, lags=(1,), windows={"all": (0, 1e9)})
                rows.append(dict(median_step_true_um=true["median_step_1"], n_cells=n, seed=seed,
                                 median_step_est_um=float(tab.median_step_um.iloc[0]),
                                 ratio=float(tab.median_step_um.iloc[0] / true["median_step_1"]), nominal_step_um=med_um))
    out = pd.DataFrame(rows)
    Path(args.out).mkdir(parents=True, exist_ok=True)
    out.to_csv(Path(args.out) / "trackfree_density_test.csv", index=False)
    print(out.groupby(["nominal_step_um", "n_cells"]).ratio.agg(["mean", "std", "min", "max"]).round(3).to_string())


# --------------------------------------------------------------------------- real data
def run_well(tif: str, out_dir: str, cache_dir: str | None, px_um: float, dt_min: float, bin_factor: int = 8) -> pd.DataFrame:
    well = Path(tif).name.replace("_stack.tif", "").replace("well_", "")
    cache = str(Path(cache_dir) / f"{well}_mass{bin_factor}.npz") if cache_dir else None
    mass, stats = mass_maps(tif, bin_factor, cache=cache)
    tab, gtab = analyse(mass, stats, px_um * bin_factor, dt_min)
    summ = summarise(tab, dt_min)
    for df in (tab, gtab, summ):
        df.insert(0, "well", well)
    out = Path(out_dir)
    (out / "per_well").mkdir(parents=True, exist_ok=True)
    tab.to_csv(out / "per_well" / f"{well}_lags.csv", index=False)
    gtab.to_csv(out / "per_well" / f"{well}_g.csv", index=False)
    stats.assign(well=well, frame=np.arange(len(stats))).to_csv(out / "per_well" / f"{well}_frames.csv", index=False)
    return summ


def _run_well_star(a):
    return run_well(*a)


def main(argv=None):
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("simulate"); s.add_argument("--out", default="outputs/trackfree")
    dt = sub.add_parser("density-test"); dt.add_argument("--out", default="outputs/trackfree"); dt.add_argument("--seeds", type=int, default=5)
    w = sub.add_parser("well"); w.add_argument("--tif", required=True)
    p = sub.add_parser("plate"); p.add_argument("--data-dir", required=True); p.add_argument("--jobs", type=int, default=8)
    for x in (w, p):
        x.add_argument("--out", default="outputs/trackfree"); x.add_argument("--cache", default=None)
        x.add_argument("--pixel-size", type=float, default=0.5); x.add_argument("--frame-interval", type=float, default=2.5)
    args = ap.parse_args(argv)
    if args.cmd == "simulate":
        return cmd_simulate(args)
    if args.cmd == "density-test":
        return cmd_density_test(args)
    if args.frame_interval <= 0 or args.pixel_size <= 0 or getattr(args, "jobs", 1) <= 0:
        ap.error("frame interval, pixel size and job count must be positive")
    if args.cmd == "well":
        print(run_well(args.tif, args.out, args.cache, args.pixel_size, args.frame_interval).round(3).to_string())
        return
    from concurrent.futures import ProcessPoolExecutor

    tifs = sorted(str(p) for p in Path(args.data_dir).glob("well_*_stack.tif"))
    if not tifs:
        ap.error("no well_*_stack.tif files found")
    jobs = [(t, args.out, args.cache, args.pixel_size, args.frame_interval) for t in tifs]
    with ProcessPoolExecutor(args.jobs) as ex:
        res = list(ex.map(_run_well_star, jobs))
    allw = pd.concat(res, ignore_index=True)
    allw.to_csv(Path(args.out) / "trackfree_metrics.csv", index=False)
    json.dump(dict(pixel_size_um=args.pixel_size, frame_interval_min=args.frame_interval, lags=list(LAGS), bin_factor=8),
              open(Path(args.out) / "trackfree_meta.json", "w"), indent=1)
    print(f"{len(tifs)} wells -> {Path(args.out) / 'trackfree_metrics.csv'}")


if __name__ == "__main__":
    main()
