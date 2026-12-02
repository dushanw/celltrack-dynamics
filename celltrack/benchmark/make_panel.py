"""Picture panels for the benchmark report: one semi-synthetic frame with its true and linked steps, and a real frame.

Usage:  python celltrack/benchmark/make_panel.py BENCH_DIR/n120_s22 --stack /path/well_E1_stack.tif [--out docs/benchmark/figures]
Writes: synth_frame.png, synth_real_frame.png (448 px crops, same grey scale), synth_links.png (the synthetic crop with
        every one-frame link into that frame drawn as a line: green = same true cell at both ends, red = not).
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import tifffile
from PIL import Image, ImageDraw

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "celltrack" / "benchmark"))
from score import match_frames  # noqa: E402


def grey(a):
    return (np.clip((a.astype(np.float32) - 20) / 180, 0, 1) * 255).astype(np.uint8)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("cond_dir"); ap.add_argument("--stack", required=True)
    ap.add_argument("--out", default=str(ROOT / "docs/benchmark/figures"))
    ap.add_argument("--frame", type=int, default=20); ap.add_argument("--crop", type=int, default=448)
    args = ap.parse_args(argv)
    d, out, t, s = Path(args.cond_dir), Path(args.out), args.frame, args.crop
    mov = tifffile.imread(d / "movie.tif")
    y0 = x0 = (mov.shape[1] - s) // 2
    Image.fromarray(grey(mov[t, y0:y0 + s, x0:x0 + s])).save(out / "synth_frame.png")
    real = np.asarray(tifffile.memmap(args.stack)[144, 1312:1312 + s, 1312:1312 + s])
    Image.fromarray(grey(real)).save(out / "synth_real_frame.png")
    nodes = pd.read_parquet(d / "out" / "analysis" / "states_hoct.parquet")
    truth = pd.read_parquet(d / "truth.parquet")
    nodes["tid"] = nodes.node_id.map(match_frames(nodes, truth)).astype(int)
    par = nodes.set_index("node_id")
    k = 3
    im = Image.fromarray(grey(mov[t, y0:y0 + s, x0:x0 + s])).convert("RGB").resize((s * k, s * k), Image.LANCZOS)
    dr = ImageDraw.Draw(im)
    for r in nodes[(nodes.frame == t) & (nodes.parent_node != -1)].itertuples():
        p = par.loc[r.parent_node]
        if p.frame != t - 1:
            continue
        ok = r.tid >= 0 and r.tid == p.tid
        a = ((p.x - x0) * k, (p.y - y0) * k); b = ((r.x - x0) * k, (r.y - y0) * k)
        col = (40, 200, 110) if ok else (235, 60, 60)
        dr.line([a, b], fill=col, width=5)
        dr.ellipse([b[0] - 7, b[1] - 7, b[0] + 7, b[1] + 7], outline=col, width=4)
    im.save(out / "synth_links.png")
    print("wrote panels to", out)


if __name__ == "__main__":
    main()
