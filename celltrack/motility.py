"""Phase 5a: motility metrics.

Per-track: mean speed, net and total displacement, straightness, turning angles.
Ensemble: time-averaged and ensemble MSD with power-law exponent alpha and
short-lag diffusion coefficient (2D: MSD = 4 D tau), velocity autocorrelation and
persistence time. Split by density regime (time windows) and by cluster membership.

Usage:
    python -m celltrack.motility --name trackastra_ilp
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from .common import Units, ensure_dir, load_config, setup_logging

log = setup_logging("motility")


def per_track_metrics(d: pd.DataFrame, units: Units, min_len: int = 5) -> pd.DataFrame:
    rows = []
    for tid, g in d.sort_values(["track_id", "frame"]).groupby("track_id"):
        if len(g) < min_len:
            continue
        xy = g[["x", "y"]].to_numpy()
        fr = g["frame"].to_numpy()
        steps = np.diff(xy, axis=0)
        dts = np.diff(fr)
        sl = np.hypot(*steps.T)
        elapsed = fr[-1] - fr[0]
        total = float(sl.sum()) if elapsed else np.nan
        net_xy = xy[-1] - xy[0]
        net = np.hypot(*net_xy) if elapsed else np.nan
        # Turns require two consecutive, nonzero measured one-frame steps.
        angles = np.arctan2(steps[:, 1], steps[:, 0])
        valid = (dts == 1) & (sl > 0)
        turn = np.angle(np.exp(1j * np.diff(angles)))[valid[:-1] & valid[1:]]
        conf = g.edge_conf_in.iloc[1:]
        flags = g.bidir.iloc[1:] if "bidir" in g else pd.Series(dtype=float)
        dt_min = float(units.frames_to_minutes(elapsed))
        adjacent = dts == 1
        rows.append(dict(
            track_id=tid, lineage_id=g.lineage_id.iloc[0], start_frame=fr[0], end_frame=fr[-1], n_frames=len(g),
            duration_frames=elapsed, duration_min=dt_min, n_adjacent_steps=int(adjacent.sum()),
            n_gap_links=int((dts > 1).sum()), observed_step_minutes=float(units.frames_to_minutes(adjacent.sum())),
            mean_speed_px_per_frame=total / elapsed if elapsed else np.nan,
            net_displacement_px=float(net), total_path_px=total,
            adjacent_path_um=float(units.px_to_um(sl[adjacent].sum())) if adjacent.any() else np.nan,
            mean_vx_um_per_min=float(units.px_to_um(net_xy[0])) / dt_min if elapsed else np.nan,
            mean_vy_um_per_min=float(units.px_to_um(net_xy[1])) / dt_min if elapsed else np.nan,
            straightness=float(net / total) if total > 0 else np.nan,
            mean_turning_angle_rad=float(np.abs(turn).mean()) if len(turn) else np.nan,
            directional_persistence=float(np.cos(turn).mean()) if len(turn) else np.nan,
            cluster_fraction=float(g["in_cluster"].mean()),
            mean_edge_conf=float(conf.mean()), min_edge_conf=conf.min(skipna=False),
            n_reverse_checked=int(flags.count()), n_reverse_agree=int(flags.eq(True).sum()),
            start_hours=float(units.frames_to_hours(fr[0])),
        ))
    cols = ["track_id", "lineage_id", "start_frame", "end_frame", "n_frames", "duration_frames",
            "duration_min", "n_adjacent_steps", "n_gap_links", "observed_step_minutes", "mean_speed_px_per_frame",
            "net_displacement_px", "total_path_px", "adjacent_path_um", "mean_vx_um_per_min", "mean_vy_um_per_min",
            "straightness", "mean_turning_angle_rad", "directional_persistence", "cluster_fraction",
            "mean_edge_conf", "min_edge_conf", "n_reverse_checked", "n_reverse_agree", "start_hours"]
    m = pd.DataFrame(rows, columns=cols)
    m["mean_speed_um_per_min"] = units.speed_px_per_frame_to_um_per_min(m["mean_speed_px_per_frame"])
    m["total_path_um"] = units.px_to_um(m.total_path_px)
    m["net_displacement_um"] = units.px_to_um(m.net_displacement_px)
    return m


def contiguous_positions(d, min_len):
    """Yield observed runs in eligible tracklets. A missing frame splits only its run."""
    for _, g in d.sort_values(["track_id", "frame"]).groupby("track_id"):
        if len(g) >= min_len:
            breaks = np.flatnonzero(np.diff(g.frame) != 1) + 1
            for xy in np.split(g[["x", "y"]].to_numpy(), breaks):
                if len(xy) > 1:
                    yield xy


def ensemble_msd(d: pd.DataFrame, max_lag: int = 24, min_len: int = 5) -> pd.DataFrame:
    """Ensemble MSD over all (track, t, t+tau) pairs with contiguous frames."""
    sums = np.zeros(max_lag + 1)
    cnt = np.zeros(max_lag + 1)
    for xy in contiguous_positions(d, min_len):
        n = len(xy)
        for tau in range(1, min(max_lag, n - 1) + 1):
            dd = ((xy[tau:] - xy[:-tau]) ** 2).sum(1)
            sums[tau] += dd.sum()
            cnt[tau] += len(dd)
    tau = np.arange(1, max_lag + 1)
    msd = np.divide(sums[1:], cnt[1:], out=np.full(max_lag, np.nan), where=cnt[1:] > 0)
    return pd.DataFrame(dict(lag_frames=tau, msd_px2=msd, n_pairs=cnt[1:]))


def msd_fit(m: pd.DataFrame, units: Units, fit_lags=(1, 10)) -> dict:
    sel = (m.lag_frames >= fit_lags[0]) & (m.lag_frames <= fit_lags[1]) & (m.n_pairs > 50) & (m.msd_px2 > 0)
    if sel.sum() < 3:
        return {}
    x, y = np.log(m.lag_frames[sel]), np.log(m.msd_px2[sel])
    alpha, logk = np.polyfit(x, y, 1)
    D_px2_per_frame = float(m.msd_px2.iloc[0] / 4)
    return dict(alpha=float(alpha), msd_lag1_px2=float(m.msd_px2.iloc[0]),
                D_px2_per_frame=D_px2_per_frame,
                D_um2_per_min=float(D_px2_per_frame * units.pixel_size_um ** 2 / units.frame_interval_min) if units.has_pixel_size else None,
                fit_lags=list(fit_lags))


def velocity_autocorrelation(d: pd.DataFrame, max_lag: int = 12, min_len: int = 6) -> pd.DataFrame:
    num = np.zeros(max_lag + 1)
    cnt = np.zeros(max_lag + 1)
    for xy in contiguous_positions(d, min_len):
        v = np.diff(xy, axis=0)
        for tau in range(0, min(max_lag, len(v) - 1) + 1):
            dots = (v[tau:] * v[: len(v) - tau]).sum(1)
            num[tau] += dots.sum()
            cnt[tau] += len(dots)
    c = np.divide(num, cnt, out=np.full_like(num, np.nan), where=cnt > 0)
    c = c / c[0] if c[0] > 0 else np.full_like(c, np.nan)
    return pd.DataFrame(dict(lag_frames=np.arange(max_lag + 1), vacf=c, n=cnt))


def persistence_time(vacf: pd.DataFrame, units: Units) -> dict:
    c = vacf.vacf.to_numpy()
    if not np.isfinite(c).any():
        return dict(persistence_frames=None, note="No nonzero velocity variance with observed pairs")
    below = np.where(c < np.exp(-1))[0]
    if len(below) == 0:
        return dict(persistence_frames=None, note="VACF never drops below 1/e within max lag")
    i = below[0]
    if i == 0:
        return dict(persistence_frames=0.0)
    # linear interpolation between i-1 and i
    t = (i - 1) + (c[i - 1] - np.exp(-1)) / (c[i - 1] - c[i])
    return dict(persistence_frames=float(t), persistence_minutes=float(units.frames_to_minutes(t)))


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default=None)
    ap.add_argument("--name", default="hoct")
    args = ap.parse_args(argv)
    cfg = load_config(args.config)
    units = Units.from_config(cfg)
    out = ensure_dir(Path(cfg["paths"]["analysis_dir"]) / f"motility_{args.name}")
    d = pd.read_parquet(Path(cfg["paths"]["analysis_dir"]) / f"states_{args.name}.parquet")
    conf_thr = cfg["tracking"]["high_confidence_prob"]
    win_h = cfg["states"]["time_window_hours"]

    all_tracks = per_track_metrics(d, units, min_len=1)
    all_tracks.to_parquet(out / "tracklets.parquet", index=False)
    per = all_tracks[all_tracks.n_frames >= 5]
    per.to_parquet(out / "per_track.parquet", index=False)
    summary = dict(name=args.name, n_tracks_used=int(len(per)), units=units.speed_label())
    summary["per_track_median"] = per[["mean_speed_px_per_frame", "net_displacement_px", "total_path_px", "straightness",
                                       "directional_persistence", "n_frames"]].median().round(3).to_dict()

    # subsets: all / high-confidence tracks / isolated vs cluster / time windows
    supported = per.min_edge_conf >= conf_thr
    if args.name.startswith(("hoct", "laptrack")) or ("bidir" in d and d.bidir.notna().any()):
        supported &= per.n_reverse_agree == per.n_frames - 1
    d_hc = d[d.track_id.isin(per.loc[supported, "track_id"])]
    iso_ids = per.loc[per.cluster_fraction < 0.5, "track_id"]
    clu_ids = per.loc[per.cluster_fraction >= 0.5, "track_id"]
    subsets = {"all": d, "high_conf_tracks": d_hc, "isolated_tracks": d[d.track_id.isin(iso_ids)],
               "cluster_tracks": d[d.track_id.isin(clu_ids)]}
    d["window"] = (d["hours"] // win_h).astype(int)
    for w, g in d.groupby("window"):
        subsets[f"window_{w*win_h:.0f}-{(w+1)*win_h:.0f}h"] = g
    msd_tables, vacf_tables = {}, {}
    summary["msd"] = {}
    summary["persistence"] = {}
    for name, g in subsets.items():
        if g.track_id.nunique() < 20:
            continue
        m = ensemble_msd(g)
        m.to_csv(out / f"msd_{name}.csv", index=False)
        msd_tables[name] = m
        summary["msd"][name] = msd_fit(m, units)
        v = velocity_autocorrelation(g)
        vacf_tables[name] = v
        summary["persistence"][name] = persistence_time(v, units)
        summary["msd"][name]["median_step_px"] = float(np.nanmedian(g["step_px"]))
        summary["msd"][name]["n_tracks"] = int(g.track_id.nunique())

    # Adjacent steps only. This also works on state files written before vx/vy
    # were exported. Position y increases down the image.
    ordered = d.sort_values(["track_id", "frame"])
    g = ordered.groupby("track_id")
    adjacent = g.frame.diff().eq(1)
    velocity = ordered[["frame", "hours"]].copy()
    velocity["vx_um_per_min"] = np.where(adjacent, units.speed_px_per_frame_to_um_per_min(g.x.diff()), np.nan)
    velocity["vy_um_per_min"] = np.where(adjacent, units.speed_px_per_frame_to_um_per_min(g.y.diff()), np.nan)
    velocity["speed_um_per_min"] = np.hypot(velocity.vx_um_per_min, velocity.vy_um_per_min)
    velocity.groupby(["frame", "hours"]).agg(
        n_adjacent_steps=("speed_um_per_min", "count"), mean_vx_um_per_min=("vx_um_per_min", "mean"),
        mean_vy_um_per_min=("vy_um_per_min", "mean"), median_speed_um_per_min=("speed_um_per_min", "median")
    ).to_csv(out / "velocity_by_frame.csv")

    # speed vs time
    sp = d.groupby("window")["speed_px_per_frame"].agg(["median", "mean", "count"])
    sp.index = [f"{w*win_h:.0f}-{(w+1)*win_h:.0f}h" for w in sp.index]
    sp.to_csv(out / "speed_by_window.csv")
    summary["speed_by_window_px_per_frame"] = sp.round(3).to_dict()
    with open(out / "summary.json", "w") as fh:
        json.dump(summary, fh, indent=2, default=float)
    _plots(out, msd_tables, vacf_tables, d, per, units, win_h)
    log.info("%s", json.dumps(summary, indent=1, default=float)[:3000])


def _plots(out, msd_tables, vacf_tables, d, per, units, win_h):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(6, 4.5))
    for name, m in msd_tables.items():
        ax.loglog(m.lag_frames * units.frame_interval_min, m.msd_px2, "o-", ms=3, label=name)
    ax.set_xlabel("lag (min)"); ax.set_ylabel("MSD (px^2)"); ax.legend(fontsize=7); ax.set_title("ensemble MSD")
    plt.tight_layout(); plt.savefig(out / "msd.png", dpi=90); plt.close(fig)

    fig, ax = plt.subplots(figsize=(6, 4))
    for name, v in vacf_tables.items():
        if name in ("all", "high_conf_tracks", "isolated_tracks", "cluster_tracks"):
            ax.plot(v.lag_frames * units.frame_interval_min, v.vacf, "o-", ms=3, label=name)
    ax.axhline(np.exp(-1), ls="--", c="gray"); ax.set_xlabel("lag (min)"); ax.set_ylabel("velocity autocorrelation")
    ax.legend(fontsize=7); plt.tight_layout(); plt.savefig(out / "velocity_autocorrelation.png", dpi=90); plt.close(fig)

    fig, ax = plt.subplots(figsize=(7, 4))
    hrs = d["hours"]
    bins = np.arange(0, hrs.max() + 1, 1.0)
    med = d.groupby(pd.cut(hrs, bins), observed=True)["speed_px_per_frame"].median()
    q1 = d.groupby(pd.cut(hrs, bins), observed=True)["speed_px_per_frame"].quantile(0.25)
    q3 = d.groupby(pd.cut(hrs, bins), observed=True)["speed_px_per_frame"].quantile(0.75)
    c = [i.mid for i in med.index]
    ax.plot(c, med.values, label="median step speed"); ax.fill_between(c, q1.values, q3.values, alpha=0.3, label="IQR")
    ax.set_xlabel("time (h)"); ax.set_ylabel("speed (px/frame)"); ax.legend()
    plt.tight_layout(); plt.savefig(out / "speed_by_time.png", dpi=90); plt.close(fig)

    fig, ax = plt.subplots(figsize=(5, 4))
    ax.hist(per["mean_turning_angle_rad"].dropna(), bins=36, range=(0, np.pi))
    ax.set_xlabel("mean |turning angle| per track (rad)"); ax.set_ylabel("tracks")
    plt.tight_layout(); plt.savefig(out / "turning_angles.png", dpi=90); plt.close(fig)


if __name__ == "__main__":
    main()
