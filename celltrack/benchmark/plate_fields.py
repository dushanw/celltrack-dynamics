"""Run the fixed pipeline end to end on a matched field of EVERY well, with the old and the corrected detection settings.

This reuses docs/tracking-audit/three-well-rerun/run_fields.py unchanged (central 512 px field, movie frames 144-199,
background and static-object map estimated over the full 24 h in the surrounding 1,024 px field; Cellpose-SAM, HOCT
forward and reversed, reverse check, states, motility, proximity) and only replaces its list of wells, so the three
wells already run there and the remaining 45 share one protocol.

    standard        2 px background, detections touching the static-object mask are dropped   (the October behaviour)
    retain_static   64 px background, static-object mask not applied                          (the corrected setting)

Usage (repository root; the interpreter running this script does the linking, --segment-python does Cellpose):
    python celltrack/benchmark/plate_fields.py run /path/to/stacks outputs/plate-fields/w0 --wells A1 A2 ... \
        --segment-python /path/to/cuda-env/bin/python
    python celltrack/benchmark/plate_fields.py collect outputs/plate-fields outputs/three-well-rerun-7d54c17/matched
Writes (collect): docs/benchmark/plate_fields.csv with exactly 48 wells x 2 settings; an arm that did not finish, found no
objects or measured no steps keeps its row with an explicit status, and conflicting duplicate rows stop the collection.
A field in which segmentation keeps no object is finished by the runner itself as a row with zero detections.
"""
from __future__ import annotations

import argparse
import importlib.util
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]


def load_runner():
    spec = importlib.util.spec_from_file_location("run_fields", ROOT / "docs/tracking-audit/three-well-rerun/run_fields.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def main(argv=None):
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run")
    r.add_argument("movies"); r.add_argument("out"); r.add_argument("--wells", nargs="+", required=True)
    r.add_argument("--segment-python", default=sys.executable); r.add_argument("--link-device", default="cpu")
    c = sub.add_parser("collect")
    c.add_argument("roots", nargs="+", help="folders that contain matched_fields.csv, directly or one level down")
    args = ap.parse_args(argv)
    if args.cmd == "run":
        rf = load_runner()
        rf.WELLS = tuple(args.wells)
        sys.argv = ["run_fields.py", args.movies, args.out, "--segment-python", args.segment_python, "--link-device", args.link_device]
        rf.main()
        return
    files = []
    for root in map(Path, args.roots):
        files += [root / "matched_fields.csv"] if (root / "matched_fields.csv").exists() else sorted(root.glob("*/matched_fields.csv"))
    d = pd.concat([pd.read_csv(f).assign(source=str(f.parent)) for f in files], ignore_index=True)
    # the same well and setting reported twice must agree; conflicting copies are an error, never silently dropped
    num = [c for c in d.columns if c not in ("well", "setting", "source", "completed_qc")]
    conflicts = [k for k, g in d.groupby(["well", "setting"]) if len(g) > 1 and (g[num].nunique(dropna=False) > 1).any()]
    if conflicts:
        raise SystemExit(f"conflicting duplicate rows for {conflicts}; resolve by hand before collecting")
    d = d.drop_duplicates(["well", "setting"])
    # every well of the plate x both settings must be accounted for: missing arms get an explicit row
    wells = [f"{r}{c}" for r in "ABCDEFGH" for c in range(1, 7)]
    full = pd.MultiIndex.from_product([wells, ["standard", "retain_static"]], names=["well", "setting"]).to_frame(index=False)
    d = full.merge(d, on=["well", "setting"], how="left")
    d["status"] = "ok"
    d.loc[d.n_frames.isna(), "status"] = "missing"                      # the arm did not finish or was not run
    d.loc[d.status.eq("ok") & (d.n_detections.fillna(0) == 0), "status"] = "no_detections"
    d.loc[d.status.eq("ok") & (d.n_adjacent.fillna(0) == 0), "status"] = "no_measured_steps"
    out = ROOT / "docs/benchmark/plate_fields.csv"
    d.to_csv(out, index=False, float_format="%.6g")
    print(f"{len(d)} rows = {d.well.nunique()} wells x {d.setting.nunique()} settings -> {out}")
    print(d.status.value_counts().to_string())
    bad = d[d.status != "ok"]
    if len(bad):
        print(bad[["well", "setting", "status"]].to_string(index=False))

if __name__ == "__main__":
    main()
