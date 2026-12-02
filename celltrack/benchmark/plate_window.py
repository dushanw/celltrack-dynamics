"""Run the corrected pipeline end to end on the WHOLE field of view of every well, for one time window.

The full 576-frame run costs about a GPU-day per well. This runner covers the same field of view and the same stages
for a window of the movie (default frames 144-287, hours 6 to 12), so the whole plate fits on a few GPUs in a day:

  input        temporal-median background and static-object map from the full 24 h (48 sampled frames, as in
               celltrack.ingest); only the window is flattened and stored
  settings     the corrected ones: 64 px background, static-object mask not applied
  stages       Cellpose-SAM, features, HOCT forward and reversed, reverse check, bookkeeping, validation, states,
               motility, transition, proximity - the stage list of docs/tracking-audit/three-well-rerun/full_well.sbatch
  layout       OUT/well_<ID>/..., which `python -m celltrack.plate --wells OUT --platemap ...` aggregates. Frame 0 of
               every table is the first frame of the window, so the plate table's window "all" IS the chosen window
               and its hour-named windows are relative to the window start.

Usage (repository root):
    python celltrack/benchmark/plate_window.py /path/to/stacks outputs/plate-window --wells A1 A2 ... \
        [--start 144 --stop 288] [--gpu-python /path/to/cuda-env/bin/python] [--link-jobs 2]
The interpreter given by --gpu-python (default: the one running this script) runs Cellpose and HOCT on CUDA; `hoct`
must be on PATH. Every stage leaves OUT/well_<ID>/stages/<stage>.ok and is skipped when that file exists.
A well folder remembers its window and settings (stages/run_key.json); a rerun with a different window, stack or
setting stops instead of mixing stages from two runs. --skip-file names a text file of well IDs that is read again
before every well, so wells taken over by another machine can be withdrawn from a running worker.

Segmentation is bound by the GPU (about 22 s per 3,072 px frame on a TITAN RTX or V100) and linking mostly by CPU
(the ILP), so the two can run as separate workers on the same wells:
    --phase ingest    background, static-object map and the flattened window only (CPU; needs the movie)
    --phase segment   ingest, Cellpose, features; one such worker per GPU keeps it busy
    --phase link      waits for each well's features, then links and analyses it (--link-jobs chunks at a time)
    --phase all       both in sequence (default)
Workers may share one list of wells: a worker takes a well by creating stages/<phase>.claim atomically and leaves
wells claimed by a live worker to that worker, so a slower GPU simply takes fewer wells. A claim whose process no
longer exists on this host is taken over; segmentation then resumes from the frames already written.

Segmenting on a machine that does not hold the movies: run --phase ingest where the movies are, copy
well_<ID>/{flat.zarr,background.npy,bubble_mask.npy,ingest_meta.json,stages/ingest.ok,stages/run_key.json} to the same
layout on the GPU machine (about 1 GB per well and 6 h window) and run --phase segment there; the movie is then not
needed and the first argument is ignored. Copy back masks.zarr, masks_done.json, detections.parquet, debris.parquet and
qc/, then stages/segment.ok and stages/features.ok LAST: a --phase link worker starts on features.ok. Do not copy
config.yaml (its paths are local to each machine) or the *.claim files (a claim names a host and process).
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import socket
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import tifffile
import yaml
import zarr
from scipy import ndimage as ndi

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from celltrack import ingest  # noqa: E402
from celltrack.common import DEFAULT_CONFIG  # noqa: E402


def write_once(path: Path, text: str):
    """Write through a rename, and only when the content differs: several workers read these files."""
    if path.exists() and path.read_text() == text:
        return
    tmp = path.with_name(f"{path.name}.{os.getpid()}.tmp")
    tmp.write_text(text)
    tmp.replace(path)


def configure(out: Path, tif: Path, n_frames: int, shape_yx) -> Path:
    cfg = yaml.safe_load(DEFAULT_CONFIG.read_text())
    paths = cfg["paths"]
    for key, value in list(paths.items()):
        paths[key] = str(out if key == "out_dir" else out / Path(value).name)
    paths["raw_tif"] = str(tif)
    cfg["acquisition"].update(n_frames=n_frames, shape_yx=list(shape_yx))
    cfg["ingest"].update(background_sigma_px=64)
    cfg["segmentation"].update(device="cuda", apply_bubble_mask=False)
    cfg["tracking"]["trackastra"]["device"] = "cuda"
    out.mkdir(parents=True, exist_ok=True)
    path = out / "config.yaml"
    write_once(path, yaml.safe_dump(cfg, sort_keys=False))
    return path


def ingest_window(cfg_path: Path, start: int, stop: int):
    """celltrack.ingest for a window: background and static-object map from the whole movie, flat frames for the window."""
    cfg = yaml.safe_load(cfg_path.read_text())
    P = cfg["paths"]
    chunk = tuple(cfg["ingest"]["chunk_yx"])
    movie = tifffile.memmap(P["raw_tif"], mode="r")
    median = ingest.temporal_median_background(movie, cfg["ingest"]["background_n_frames"], sigma_px=0)
    reference = ndi.gaussian_filter(median, 2.0)
    sigma = float(cfg["ingest"]["background_sigma_px"])
    bg = reference if sigma == 2.0 else ndi.gaussian_filter(median, sigma)
    bubbles = ingest.bubble_mask_from_background(reference, cfg["segmentation"]["bubble_dilate_px"])
    np.save(P["background"], bg)
    np.save(P["bubble_mask"], bubbles)
    raw = zarr.create_array(store=P["raw_zarr"], shape=(stop - start, *movie.shape[1:]), chunks=(1, *chunk),
                            dtype=movie.dtype, overwrite=True)
    for i, t in enumerate(range(start, stop)):
        raw[i] = movie[t]
    raw.attrs.update({"axes": "TYX", "source": P["raw_tif"], "source_frames": [start, stop]})
    ingest.write_flat(raw, bg, P["flat_zarr"], chunk)
    meta = dict(n_frames=stop - start, shape_yx=[int(v) for v in movie.shape[1:]], source_frames=[start, stop],
                frame_interval_min=cfg["acquisition"]["frame_interval_min"], pixel_size_um=cfg["acquisition"]["pixel_size_um"],
                background_median=float(np.median(bg)), background_sigma_px=sigma,
                apply_bubble_mask=cfg["segmentation"]["apply_bubble_mask"], bubble_fraction=float(bubbles.mean()))
    json.dump(meta, open(Path(P["out_dir"]) / "ingest_meta.json", "w"), indent=2)


def claim(stages: Path, what: str) -> bool:
    """Take the well for this process. False when another live process holds it."""
    me = f"{socket.gethostname()} {os.getpid()}"
    path = stages / f"{what}.claim"
    try:
        fd = os.open(path, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
    except FileExistsError:
        host, _, pid = path.read_text().strip().partition(" ")
        if f"{host} {pid}" == me:
            return True
        alive = True
        if host == socket.gethostname() and pid.isdigit():
            try:
                os.kill(int(pid), 0)
            except ProcessLookupError:
                alive = False
        if alive:
            return False
        tmp = stages / f"{what}.claim.{os.getpid()}"       # the holder is gone: take the well over
        tmp.write_text(me)
        tmp.replace(path)
        time.sleep(1.0)                                     # let a simultaneous takeover settle, then see who won
        return path.read_text().strip() == me
    with os.fdopen(fd, "w") as fh:
        fh.write(me)
    return True


def run_well(stacks: Path, out_root: Path, well: str, start: int, stop: int, gpu_python: str, link_jobs: int, crop,
             phase: str = "all") -> bool:
    """True when this phase of the well is complete (by this or another worker), False when it has to be revisited."""
    out = out_root / f"well_{well}"
    stages = out / "stages"
    tif = stacks / f"well_{well}_stack.tif"
    key_file = stages / "run_key.json"
    if tif.exists():
        with tifffile.TiffFile(tif) as t:
            shape_yx = t.series[0].shape[1:]
        stack = dict(stack=tif.name, stack_bytes=tif.stat().st_size)
    elif key_file.exists() and (stages / "ingest.ok").exists():
        # ingested on another machine and copied here without the movie: every later stage reads flat.zarr
        shape_yx = zarr.open_array(str(out / "flat.zarr"), mode="r").shape[1:]
        stored = json.loads(key_file.read_text())
        stack = dict(stack=stored["stack"], stack_bytes=stored["stack_bytes"])
    else:
        raise SystemExit(f"{tif} is missing and {out} has not been ingested")
    cfg = configure(out, tif, stop - start, shape_yx)
    stages.mkdir(parents=True, exist_ok=True)
    settings = {k: v for k, v in yaml.safe_load(cfg.read_text()).items() if k != "paths"}
    key = dict(well=well, source_frames=[start, stop], **stack,
               settings_sha256=hashlib.sha256(json.dumps(settings, sort_keys=True).encode()).hexdigest())
    if key_file.exists() and json.loads(key_file.read_text()) != key:
        raise SystemExit(f"{out} holds a run with another window, stack or settings: {key_file.read_text()}")
    write_once(key_file, json.dumps(key))
    if phase == "ingest":                                     # CPU only: prepare the window for a GPU elsewhere
        if (stages / "ingest.ok").exists():
            return True
        if not claim(stages, "segment"):
            return False
        t0 = time.time()
        print(f"{time.strftime('%H:%M:%S')} {well} ingest", flush=True)
        ingest_window(cfg, start, stop)
        (stages / "ingest.ok").write_text(f"{round((time.time() - t0) / 60, 2)} min\n")
        (stages / "segment.claim").unlink()                   # the well is free for a segmentation worker
        return True
    segmented = (stages / "features.ok").exists()
    finished = (out / "DONE").exists() or (stages / "no_detections").exists()
    if phase == "segment" and segmented or finished:
        return True
    if phase == "link" and not segmented:
        return False                                          # a segmentation worker has not delivered this well yet
    if not segmented and not claim(stages, "segment"):
        return False
    if phase != "segment" and not claim(stages, "link"):
        return False
    timing = {}

    def stage(name, cmd=None, python=sys.executable, fn=None):
        marker = stages / f"{name}.ok"
        if marker.exists():
            return
        t0 = time.time()
        print(f"{time.strftime('%H:%M:%S')} {well} {name}", flush=True)
        if fn is not None:
            fn()
        else:
            with (stages / f"{name}.log").open("a") as log:
                subprocess.run([python, "-m", *cmd], stdout=log, stderr=subprocess.STDOUT, check=True, cwd=ROOT)
        timing[name] = round((time.time() - t0) / 60, 2)
        marker.write_text(f"{timing[name]} min\n")

    c = ["--config", str(cfg)]
    stage("ingest", fn=lambda: ingest_window(cfg, start, stop))
    stage("segment", ["celltrack.segment", *c, "run"], gpu_python)
    stage("features", ["celltrack.segment", *c, "features", "--workers", "8"])
    if phase == "segment":
        return True
    if not len(pd.read_parquet(out / "detections.parquet", columns=["frame"])):
        (stages / "no_detections").touch()
        print(f"{well}: no detections in any frame, nothing to link", flush=True)
        return True
    for direction in ("forward", "reverse"):
        flags = ["--reverse"] if direction == "reverse" else []
        stage(direction, ["celltrack.track", "hoct", *c, "--name", "hoct", "--chunk", "24", "--jobs", str(link_jobs),
                          "--device", "cuda", *flags], gpu_python)
    n = ["--name", "hoct"]
    stage("reverse_full", ["celltrack.validate", "reverse_full", *c, *n])
    stage("bookkeeping", ["celltrack.validate", "bookkeeping", *c, *n])
    stage("validation", ["celltrack.validate", "all", *c, *n, "--crop", *map(str, crop)])
    for what in ("states", "motility", "transition", "proximity"):
        stage(what, [f"celltrack.{what}", *c, *n])
    (out / "DONE").write_text(time.strftime("%Y-%m-%dT%H:%M:%S\n"))
    if timing:
        print(f"{well} done; minutes per stage: {timing}", flush=True)
    return True


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("stacks", type=Path)
    ap.add_argument("out", type=Path)
    ap.add_argument("--wells", nargs="+", required=True)
    ap.add_argument("--start", type=int, default=144)
    ap.add_argument("--stop", type=int, default=288)
    ap.add_argument("--gpu-python", default=sys.executable)
    ap.add_argument("--link-jobs", type=int, default=2)
    ap.add_argument("--skip-file", type=Path, default=None, help="text file of well IDs to leave out; read before every well")
    ap.add_argument("--phase", choices=["all", "ingest", "segment", "link"], default="all")
    ap.add_argument("--wait-hours", type=float, default=36, help="--phase link: give up after this long without a new well")
    ap.add_argument("--crop", type=int, nargs=3, default=(1280, 1280, 512), metavar=("Y0", "X0", "SIZE"),
                    help="field used by the crop-based validation checks")
    args = ap.parse_args(argv)
    out = args.out.resolve()
    failed, pending, last = [], list(args.wells), time.time()
    while pending:
        progressed = False
        for well in list(pending):
            if args.skip_file and args.skip_file.exists() and well in args.skip_file.read_text().split():
                print(f"{well}: listed in {args.skip_file}, skipped", flush=True)
                pending.remove(well)
                continue
            try:
                ready = run_well(args.stacks, out, well, args.start, args.stop, args.gpu_python, args.link_jobs, args.crop, args.phase)
            except subprocess.CalledProcessError as e:       # keep going; the well stays without DONE and is reported
                failed.append(well)
                ready = True
                print(f"{well}: stage failed ({' '.join(map(str, e.cmd[2:5]))}), see {out / f'well_{well}' / 'stages'}", flush=True)
            if ready:
                pending.remove(well)
                progressed, last = True, time.time()
        if pending and not progressed:                       # wells held by another worker or not segmented yet
            if time.time() - last > args.wait_hours * 3600:
                raise SystemExit(f"gave up waiting for {pending}")
            time.sleep(60)
    if failed:
        raise SystemExit(f"wells with a failed stage: {failed}")

if __name__ == "__main__":
    main()
