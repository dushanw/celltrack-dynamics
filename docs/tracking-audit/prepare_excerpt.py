"""Prepare identical, already segmented A1 fields for a before/after linker run.

Run from the repository root with an extracted demo-v1 bundle as INPUT.
The first 56 frames and central 384 pixels cross two default HOCT chunk joins.
"""
import argparse
import json
from pathlib import Path

import numpy as np
import yaml
import zarr

from celltrack.common import DEFAULT_CONFIG


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("input", type=Path)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    out = args.output.resolve()
    out.mkdir(exist_ok=True, parents=True)
    cfg = yaml.safe_load(DEFAULT_CONFIG.read_text())
    for key, path in cfg["paths"].items():
        cfg["paths"][key] = str(out if key == "out_dir" else out / Path(path).name)
    for name, source in [("flat", "image"), ("masks", "masks")]:
        movie = np.load(args.input / f"{source}.npy", mmap_mode="r")
        h, w = movie.shape[1:]
        y, x = (h - 384) // 2, (w - 384) // 2
        sample = movie[:56, y:y + 384, x:x + 384]
        arr = zarr.open_array(out / f"{name}.zarr", mode="w", shape=sample.shape,
                              dtype=sample.dtype, chunks=(1, 384, 384))
        arr[:] = sample
    n = sample.shape[0]
    cfg["acquisition"].update(n_frames=n, shape_yx=[384, 384], pixel_size_um=0.5)
    cfg["tracking"]["trackastra"]["device"] = "cpu"
    for tag in ["done", "cleaned"]:
        (out / f"masks_{tag}.json").write_text(json.dumps(list(range(n))))
    (out / "qc").mkdir(exist_ok=True)
    (out / "config.yaml").write_text(yaml.safe_dump(cfg))
    (out / "ingest_meta.json").write_text(json.dumps(cfg["acquisition"]))


if __name__ == "__main__":
    main()
