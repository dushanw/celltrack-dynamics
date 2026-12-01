"""Compare the whole-field window rerun (celltrack/benchmark/plate_window.py) with the archived plate table.

  1. status of every well of the plate, 48 rows: done, the last stage reached, or not started
  2. `python -m celltrack.plate` over the finished wells -> OUT/plate/well_summary.csv. Frame 0 of the rerun is the
     first frame of its window, so that table's window "all" covers the rerun window and nothing else
  3. state fractions of the rerun recomputed with the ARCHIVED speed cut-offs (docs/plate-analysis/plate_thresholds.json);
     the plate step fits its own cut-offs, and fractions under different cut-offs cannot be compared
  4. docs/benchmark/plate_window_comparison.csv: one row per window and well, the archived row of the same hours
     beside the rerun (the rows of other windows already in the file are kept)
  5. OUT/plate/tracklets.parquet, one row per tracklet of every finished well (path, duration, mean velocity, reverse
     support), and its per-well digest docs/benchmark/plate_window_tracklets.csv
  6. docs/benchmark/plate_window_proximity.csv: the size-only proximity screen of every finished well. The 46
     Jurkat-only wells give its background screen-positive fraction
  7. the metric scorecard for those hours on both tables, with the reverse agreement of the same frames as the
     tracking-quality proxy on both sides (celltrack/benchmark/metric_scorecard.py)

What the comparison is: the same wells and hours through two workflows. Detection settings, linking fixes and the
definition of a measured step all differ, and the rerun sees only its window, so tracks are cut at both ends and long
lags have fewer pairs. It measures the sensitivity of each per-well number to the workflow. It is not an accuracy test.

Usage:  python celltrack/benchmark/plate_window_report.py outputs/plate-window --platemap /path/plate_map.xlsx [--window 6-12h]
"""
from __future__ import annotations

import argparse
import fcntl
import os
import tempfile
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from celltrack.plate import adjacent_steps  # noqa: E402

STAGES = ["ingest", "segment", "features", "forward", "reverse", "reverse_full", "bookkeeping", "validation", "states",
          "motility", "transition", "proximity"]
COMPARE = ["cells_per_frame", "median_nn_dist_um", "median_step_um_min", "mean_step_um_min", "p90_step_um_min",
           "hc_median_step_um_min", "hc_step_fraction", "bidir_fraction", "frac_stationary", "frac_fast", "msd_10min_um2",
           "msd_30min_um2", "msd_alpha", "persistence_time_min", "median_dir_persistence", "cluster_fraction", "median_area_um2"]
WINDOW_FRAMES = {"0-6h": [0, 144], "6-12h": [144, 288], "12-18h": [288, 432], "18-24h": [432, 576]}


def merge_windows(table: Path, new: pd.DataFrame, window: str) -> pd.DataFrame:
    """One file for all windows: replace the rows of `window` in `table` by `new`, keep the other windows, sort."""
    if table.exists():
        other = pd.read_csv(table)
        if "window" in other:
            new = pd.concat([other[other.window != window], new], ignore_index=True)
    new = new.assign(_w=new.window.map({w:i for i,w in enumerate(WINDOW_FRAMES)}))
    row_key = ["well","n_cells_target"] if "n_cells_target" in new else ["well"]
    if new["_w"].isna().any() or new.duplicated(["window",*row_key]).any():
        raise ValueError(f"invalid or duplicate window rows in {table}")
    return new.sort_values(["_w", *row_key], kind="stable").drop(columns="_w")


def write_window_rows(table: Path, new: pd.DataFrame, window: str, precision: str):
    """Serialize read/merge/replace so simultaneous window reports retain each other's rows."""
    if not new.empty and not new.window.eq(window).all():
        raise ValueError(f"row window disagrees with {window}")
    table.parent.mkdir(parents=True,exist_ok=True)
    directory=os.open(table.parent,os.O_RDONLY)
    temp=None
    try:
        fcntl.flock(directory,fcntl.LOCK_EX)
        merged=merge_windows(table,new,window)
        with tempfile.NamedTemporaryFile(mode="w",dir=table.parent,delete=False) as stream:
            temp=Path(stream.name)
            merged.to_csv(stream,index=False,float_format=precision)
        temp.replace(table)
    finally:
        if temp is not None:
            temp.unlink(missing_ok=True)
        os.close(directory)



def well_status(out: Path) -> pd.DataFrame:
    rows = []
    for well in [f"{r}{c}" for r in "ABCDEFGH" for c in range(1, 7)]:
        d = out / f"well_{well}"
        done = [s for s in STAGES if (d / "stages" / f"{s}.ok").exists()]
        key = json.loads((d / "stages/run_key.json").read_text()) if (d / "stages/run_key.json").exists() else {}
        status = ("no_detections" if (d / "stages/no_detections").exists() else "done" if (d / "DONE").exists()
                  else f"incomplete_after_{done[-1]}" if done else "not_started")
        rows.append(dict(well=well, status=status, source_start=(key.get("source_frames") or [np.nan] * 2)[0],
                         source_stop=(key.get("source_frames") or [np.nan] * 2)[1], settings_sha256=key.get("settings_sha256", "")))
    return pd.DataFrame(rows)


def tracklet_tables(out: Path, plate: Path, wells: list[str], platemap: pd.DataFrame, window: str) -> None:
    """One row per tracklet of every finished well (OUT/plate/tracklets.parquet) and its per-well digest.

    A tracklet is one uninterrupted identity as the linker left it. Its path, duration and mean velocity are what
    "distance and velocity per cell" can mean with these tracks; nothing here joins tracklets into whole-cell histories.
    """
    parts = []
    for w in wells:
        t = pd.read_parquet(out / f"well_{w}/analysis/motility_hoct/tracklets.parquet")
        parts.append(t.assign(well=w))
    t = pd.concat(parts, ignore_index=True).merge(platemap, on="well", how="left", validate="many_to_one")
    lead = ["well", "group", "condition", "density", "replicate", "track_id"]
    t[lead + [c for c in t.columns if c not in lead]].to_parquet(plate / "tracklets.parquet", index=False)
    m = t[t.n_adjacent_steps > 0]                       # tracklets with at least one measured step
    by = m.groupby("well")
    dig = pd.DataFrame(dict(
        n_tracklets=t.groupby("well").size(), n_measured=by.size(),
        median_duration_min=by.duration_min.median(), p90_duration_min=by.duration_min.quantile(0.9),
        frac_60min_or_longer=by.duration_min.apply(lambda x: float((x >= 60).mean())),
        median_path_um=by.adjacent_path_um.median(), median_net_displacement_um=by.net_displacement_um.median(),
        median_mean_speed_um_min=by.mean_speed_um_per_min.median(),
        frac_steps_reverse_agree=by.n_reverse_agree.sum() / by.n_reverse_checked.sum())).reset_index()
    dig = platemap.merge(dig, on="well", how="right").sort_values("well")
    dig.insert(0, "window", window)
    table = ROOT / "docs/benchmark/plate_window_tracklets.csv"
    write_window_rows(table, dig, window, "%.5g")
    print(f"{len(t)} tracklets of {len(wells)} wells -> {plate / 'tracklets.parquet'}; per well -> docs/benchmark/plate_window_tracklets.csv")


def proximity_table(out: Path, wells: list[str], platemap: pd.DataFrame, areas: pd.DataFrame, window: str) -> None:
    """The size-only proximity screen of every finished well: docs/benchmark/plate_window_proximity.csv.

    46 of the 48 wells hold Jurkat cells only. What the screen reports there is the background screen-positive
    fraction: a negative control for reading a size-only proximity event as "a T cell stays beside a tumor cell".
    Two Jurkat cells can truly sit together. The size share is large/(small+large);
    intermediate tracklets are omitted. Screen positivity uses eligible small tracklets.
    """
    rows = []
    for w in wells:
        f = out / f"well_{w}/analysis/proximity_hoct_summary.csv"
        summary=pd.read_csv(f)
        if len(summary)!=1:
            raise ValueError(f"expected one proximity summary for {w}")
        rows.append(summary.iloc[0].drop(labels="well",errors="ignore").to_dict() | dict(well=w))
    if not rows:
        return
    p = platemap.merge(pd.DataFrame(rows), on="well", how="right").merge(areas, on="well", how="left").sort_values("well")
    p["large_share_of_tracklets"] = p.n_large_tracklets / (p.n_large_tracklets + p.n_small_tracklets)
    p.insert(0, "window", window)
    table = ROOT / "docs/benchmark/plate_window_proximity.csv"
    write_window_rows(table, p, window, "%.5g")
    print(f"proximity screen of {len(rows)} wells -> docs/benchmark/plate_window_proximity.csv")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("out", type=Path, help="output root of plate_window.py")
    ap.add_argument("--platemap", required=True)
    ap.add_argument("--window", default="6-12h", choices=list(WINDOW_FRAMES), help="archived window with the same hours")
    ap.add_argument("--skip-plate", action="store_true", help="reuse OUT/plate/well_summary.csv")
    ap.add_argument("--min-wells", type=int, default=48, help="the plate-level scorecards need this many resolved wells "
                    "(finished, or recorded as having no detections)")
    args = ap.parse_args(argv)
    out = args.out.resolve()
    st = well_status(out)
    done = st[st.status == "done"]
    resolved_wells = st[st.status.isin(["done","no_detections"])]
    frames = resolved_wells[["source_start", "source_stop"]].drop_duplicates()
    if len(frames) != 1 or frames.iloc[0].tolist() != WINDOW_FRAMES[args.window]:
        raise SystemExit(f"resolved wells cover frames {frames.values.tolist()}, expected {WINDOW_FRAMES[args.window]}")
    if resolved_wells.settings_sha256.nunique()!=1 or resolved_wells.settings_sha256.eq("").any():
        raise SystemExit("resolved wells were run with missing or different settings")
    print(st.status.value_counts().to_string())

    plate = out / "plate"
    plate.mkdir(parents=True,exist_ok=True)
    if done.empty:
        new=pd.DataFrame(columns=["well",*COMPARE])
    else:
        if not args.skip_plate:
            subprocess.run([sys.executable,"-m","celltrack.plate","--wells",str(out),"--platemap",args.platemap,
                            "--out",str(plate),"--only",*[f"well_{w}" for w in done.well]],check=True,cwd=ROOT)
        new=pd.read_csv(plate/"well_summary.csv")
        new=new[new.window=="all"].copy()
        if new.well.duplicated().any() or set(new.well)!={"well_"+w for w in done.well}:
            raise ValueError("plate summary and completed-well roster differ")
    thr = json.loads((ROOT / "docs/plate-analysis/plate_thresholds.json").read_text())
    t1, t2 = thr["threshold_stationary_slow"], thr["threshold_slow_fast"]
    for i, w in new.well.items():
        steps = adjacent_steps(pd.read_parquet(out / w / "analysis/states_hoct.parquet", columns=["track_id", "frame", "step_px"])).dropna()
        new.loc[i, ["frac_stationary", "frac_slow", "frac_fast"]] = [(steps <= t1).mean(), ((steps > t1) & (steps <= t2)).mean(), (steps > t2).mean()]
    new.to_csv(plate / "well_summary_archived_thresholds.csv", index=False)

    old = pd.read_csv(ROOT / "docs/plate-analysis/well_summary.csv")
    old = old[old.window == args.window]
    meta = ["well", "group", "condition", "density", "replicate"]
    cmp_ = old[meta + COMPARE].merge(new[["well"] + COMPARE], on="well", how="left", suffixes=("_october", "_rerun"))
    cmp_["well"] = cmp_.well.str.replace("well_", "")
    cmp_ = st[["well", "status", "source_start", "source_stop"]].merge(cmp_, on="well", how="left", validate="one_to_one")
    cmp_.insert(0, "window", args.window)
    table = ROOT / "docs/benchmark/plate_window_comparison.csv"
    cmp_.loc[cmp_.status.eq("no_detections"),"cells_per_frame_rerun"] = 0.0
    write_window_rows(table, cmp_, args.window, "%.6g")
    mine = cmp_
    print(f"{args.window}: {len(mine)} wells, {int((mine.status == 'done').sum())} finished -> docs/benchmark/plate_window_comparison.csv")

    pm = old[meta].assign(well=old.well.str.replace("well_", ""))
    if done.empty:
        empty=pd.DataFrame(columns=["window","well"])
        for name in ("tracklets","proximity"):
            write_window_rows(ROOT/f"docs/benchmark/plate_window_{name}.csv",empty,args.window,"%.5g")
        return
    tracklet_tables(out, plate, done.well.tolist(), pm, args.window)
    areas = new.assign(well=new.well.str.replace("well_", ""))[["well", "cells_per_frame", "median_area_um2"]]
    proximity_table(out, done.well.tolist(), pm, areas, args.window)

    resolved = int(st.status.isin(["done", "no_detections"]).sum())
    if resolved < args.min_wells or len(done) < 40:      # a scorecard metric also needs 40 wells with a value
        print(f"{resolved} of 48 wells resolved, {len(done)} with tracks: the plate-level scorecards are skipped")
        return
    import metric_scorecard
    data = str(ROOT / "docs/benchmark")
    metric_scorecard.main(["--window", args.window, "--quality", "bidir_fraction", "--out", data])
    rerun = ["--window", args.window, "--quality", "bidir_fraction", "--out", data, "--summary",
             str(plate / "well_summary_archived_thresholds.csv"), "--summary-window", "all"]
    metric_scorecard.main(rerun + ["--tag", "rerun"])
    metric_scorecard.main(rerun + ["--tag", "rerun_with_pdl", "--include-pdl"])


if __name__ == "__main__":
    main()
