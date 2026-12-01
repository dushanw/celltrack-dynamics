"""Screen for repeated proximity between small and large visible tracklets.

Size and a mask-to-mask distance define review candidates. Target identity,
directed pursuit and target fate require separate annotations.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.ndimage import distance_transform_edt, minimum_position

from .common import Units, load_config, open_zarr


def proximity_screen(masks, states, units, *, small_area=200., large_area=300., gap_um=2., min_frames=3):
    if (not units.has_pixel_size or units.pixel_size_um <= 0 or units.frame_interval_min <= 0
            or not 0 < small_area < large_area or gap_um < 0 or min_frames < 1):
        raise ValueError("positive calibration, ordered size cutoffs and a nonnegative distance are required")
    records = []
    groups = states[["frame", "label", "track_id"]].groupby("frame", sort=True)
    for f, g in groups:
        lab = np.asarray(masks[int(f)])
        areas = np.bincount(lab.ravel())
        border = np.unique(np.concatenate((lab[0], lab[-1], lab[:,0], lab[:,-1])))
        good = g[g.label.gt(0) & g.label.lt(len(areas)) & ~g.label.isin(border)].copy()
        good["area_um2"] = areas[good.label.to_numpy(dtype=int)] * units.pixel_size_um**2
        records.append(good[good.area_um2.gt(0)])
    observations = pd.concat(records, ignore_index=True) if records else pd.DataFrame(columns=["frame","label","track_id","area_um2"])
    if observations.duplicated(["frame","label"]).any() or observations.duplicated(["frame","track_id"]).any():
        raise ValueError("expected one visible label per tracklet per frame")
    summary = observations.groupby("track_id").area_um2.agg(["size","median"])
    source_ids = summary.index[(summary["size"] >= min_frames) & (summary["median"] <= small_area)]
    target_ids = summary.index[(summary["size"] >= min_frames) & (summary["median"] >= large_area)]
    matches = []
    seen = observations[observations.track_id.isin(source_ids)]
    for f, g in observations.groupby("frame"):
        sources = g[g.track_id.isin(source_ids)]
        targets = g[g.track_id.isin(target_ids)]
        if sources.empty or targets.empty:
            continue
        lab = np.asarray(masks[int(f)])
        dist, nearest = distance_transform_edt(~np.isin(lab, targets.label), return_indices=True)
        positions = minimum_position(dist, labels=lab, index=sources.label.to_numpy())
        track = targets.set_index("label").track_id
        for src, (y, x) in zip(sources.track_id, positions):
            gap = dist[y, x] * units.pixel_size_um
            if gap <= gap_um:
                label = lab[tuple(nearest[:, y, x])]
                matches.append((int(src), int(track.at[label]), int(f), float(gap)))
    pair_frames = pd.DataFrame(matches, columns=["small_id","large_id","frame","min_distance_um"])
    visible = set(zip(observations.track_id, observations.frame))
    events = []
    for (src, target), g in pair_frames.groupby(["small_id","large_id"]):
        for _, run in g.groupby(g.frame.diff().ne(1).cumsum()):
            a, b = int(run.frame.iloc[0]), int(run.frame.iloc[-1])
            left_censored = (src, a-1) not in visible or (target, a-1) not in visible
            right_censored = (src, b+1) not in visible or (target, b+1) not in visible
            events.append((src, target, a, b, len(run), (b-a)*units.frame_interval_min, left_censored, right_censored))
    events = pd.DataFrame(events, columns=["small_id", "large_id", "first_frame", "last_frame", "observations",
                                         "observed_span_min", "left_censored", "right_censored"])
    # Require at least one pair of consecutive interior observations for a
    # tracklet to have a chance of satisfying the repeated-proximity rule.
    consecutive = seen.sort_values(["track_id","frame"]).groupby("track_id").frame.diff().eq(1)
    eligible = seen.loc[consecutive[consecutive].index, "track_id"].nunique()
    repeated = events[events.observations >= 2]
    screened = repeated.small_id.nunique()
    counts = dict(n_large_tracklets=len(target_ids), n_small_tracklets=len(source_ids),
                  n_eligible_small_tracklets=int(eligible), n_small_with_repeated_proximity=int(screened),
                  fraction_of_eligible=screened / eligible if eligible else np.nan,
                  n_small_observations=len(seen), n_proximal_observations=len(pair_frames),
                  n_repeated_episodes=len(repeated), small_area_um2=small_area,
                  large_area_um2=large_area, max_distance_um=gap_um, min_size_observations=min_frames)
    return counts, events


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--config")
    ap.add_argument("--name", default="hoct")
    ap.add_argument("--small-area", type=float, default=200, help="maximum median area in µm²")
    ap.add_argument("--large-area", type=float, default=300, help="minimum median area in µm²")
    ap.add_argument("--gap-um", type=float, default=2)
    args = ap.parse_args(argv)
    cfg = load_config(args.config)
    out = Path(cfg["paths"]["analysis_dir"])
    d = pd.read_parquet(out / f"states_{args.name}.parquet", columns=["frame","label","track_id"])
    counts, events = proximity_screen(open_zarr(cfg["paths"]["masks_zarr"]), d, Units.from_config(cfg),
                                      small_area=args.small_area, large_area=args.large_area, gap_um=args.gap_um)
    pd.DataFrame([counts]).to_csv(out / f"proximity_{args.name}_summary.csv", index=False)
    events.to_csv(out / f"proximity_{args.name}_episodes.csv", index=False)


if __name__ == "__main__":
    main()
