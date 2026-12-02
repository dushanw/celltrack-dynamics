"""Known-answer benchmark: semi-synthetic movies through the unmodified pipeline.

For each condition (cells per field x step length) this script
  1. builds a movie with known identities        (celltrack.synth),
  2. runs ingest, Cellpose-SAM, features, HOCT forward and reversed, the reverse-agreement check and
     the state table exactly as for a real well    (python -m celltrack.<stage> --config ...),
  3. leaves everything under OUT/<condition>/ for celltrack/benchmark/score.py.

Two settings differ from a real well, both because the movie is only 48 frames long: the background is
the 64 px-smoothed temporal median and the static-object mask is off. With a 2 h movie, slow cells stay
inside their own footprint, so the default cell-scale background would erase them (the failure shown
for stationary cells on real data); the benchmark is about linking, not about that step.

Usage (from the repository root, with the pipeline environment active):
    python celltrack/benchmark/run_benchmark.py --stack /path/well_E1_stack.tif --out outputs/benchmark \
        [--cells 40 120 240] [--steps 7 22 48] [--frames 48] [--device cuda] [--only n120_s22]
"""
from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import time
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from celltrack.common import DEFAULT_CONFIG  # noqa: E402
from celltrack.synth import make_movie  # noqa: E402


def stage(log, *args, check=True, cwd=ROOT):
    cmd = [sys.executable, "-m", *args]
    t0 = time.time()
    env = dict(os.environ, PYTHONPATH=str(cwd))   # cwd decides which copy of the code runs (current or an older export)
    with open(log, "a") as fh:
        fh.write(f"\n>>> ({cwd}) {' '.join(cmd)}\n"); fh.flush()
        r = subprocess.run(cmd, stdout=fh, stderr=subprocess.STDOUT, cwd=cwd, env=env)
    print(f"   {args[0].split('.')[-1]} {' '.join(a for a in args[1:] if not a.startswith('/'))[:60]:60s} {time.time() - t0:7.1f} s  exit {r.returncode}", flush=True)
    if check and r.returncode != 0:
        raise SystemExit(f"stage failed, see {log}")


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--stack", required=True)
    ap.add_argument("--out", default=str(ROOT / "outputs/benchmark"))
    ap.add_argument("--cells", type=int, nargs="+", default=[40, 120, 240])
    ap.add_argument("--steps", type=float, nargs="+", default=[7, 22, 48], help="nominal median step, px per frame")
    ap.add_argument("--frames", type=int, default=48)
    ap.add_argument("--size", type=int, default=896)
    ap.add_argument("--device", default="cuda")
    ap.add_argument("--only", nargs="*", default=None)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--baseline-code", default=None,
                    help="folder with an older export of the repository (git archive <commit> | tar -x): its linker, reverse "
                         "check and state table are run on the SAME masks into out/tracks_old and out/analysis_old")
    args = ap.parse_args(argv)
    os.environ["PATH"] = str(Path(sys.executable).parent) + os.pathsep + os.environ["PATH"]   # the `hoct` CLI
    for n in args.cells:
        for s in args.steps:
            tag = f"n{n}_s{s:g}"
            if args.only and tag not in args.only:
                continue
            d = Path(args.out).resolve() / tag
            print(f"== {tag}", flush=True)
            if not (d / "truth.parquet").exists():
                meta = make_movie(args.stack, str(d), n, s, args.frames, args.size, seed=args.seed + 1000 * n + int(s))
                print("   movie:", {k: round(v, 1) for k, v in meta.items() if k in ("cells_per_frame", "step_median_px_true", "median_nn_dist_px")}, flush=True)
            cfg = yaml.safe_load(DEFAULT_CONFIG.read_text())
            o = d / "out"
            for key, path in cfg["paths"].items():
                cfg["paths"][key] = str(d / "movie.tif" if key == "raw_tif" else o if key == "out_dir" else o / Path(path).name)
            cfg["acquisition"].update(n_frames=args.frames, shape_yx=[args.size, args.size])
            cfg["ingest"].update(chunk_yx=[args.size, args.size], background_sigma_px=64, background_n_frames=args.frames)
            cfg["segmentation"].update(device=args.device, apply_bubble_mask=False)
            cfg["tracking"]["trackastra"]["device"] = args.device
            (d / "config.yaml").write_text(yaml.safe_dump(cfg))
            c, log = ["--config", str(d / "config.yaml")], d / "pipeline.log"
            if not (o / "analysis" / "states_hoct.parquet").exists():
                stage(log, "celltrack.ingest", *c)
                stage(log, "celltrack.segment", *c, "run")
                stage(log, "celltrack.segment", *c, "features", "--workers", "8")
                stage(log, "celltrack.track", "hoct", *c, "--chunk", "24", "--name", "hoct", "--device", args.device)
                stage(log, "celltrack.track", "hoct", *c, "--chunk", "24", "--name", "hoct", "--device", args.device, "--reverse")
                stage(log, "celltrack.validate", "reverse_full", *c, "--name", "hoct", check=False)
                stage(log, "celltrack.pipeline", *c, "--skip", "features", "track", "compare", "validate", "view", "--compare-frames", "0")
            if args.baseline_code and not (o / "analysis_old" / "states_hoct.parquet").exists():
                old = Path(args.baseline_code).resolve()
                cfg["paths"].update(tracks_dir=str(o / "tracks_old"), analysis_dir=str(o / "analysis_old"))
                for k in ("background_sigma_px",):            # keys the older code does not know are harmless, but keep it clean
                    cfg["ingest"].pop(k, None)
                cfg["segmentation"].pop("apply_bubble_mask", None)
                (d / "config_old.yaml").write_text(yaml.safe_dump(cfg))
                co = ["--config", str(d / "config_old.yaml")]
                stage(log, "celltrack.track", "hoct", *co, "--chunk", "24", "--name", "hoct", "--device", args.device, cwd=old)
                stage(log, "celltrack.track", "hoct", *co, "--chunk", "24", "--name", "hoct", "--device", args.device, "--reverse", cwd=old)
                stage(log, "celltrack.validate", "reverse_full", *co, "--name", "hoct", check=False, cwd=old)
                stage(log, "celltrack.states", *co, "--name", "hoct", check=False, cwd=old)
    print("done", flush=True)


if __name__ == "__main__":
    main()
