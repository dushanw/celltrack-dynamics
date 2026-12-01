"""Prepare the full-field retain-static run using the source TIFF metadata."""
import argparse
import json
from pathlib import Path

import tifffile
import yaml

ROOT = Path(__file__).resolve().parents[3]
WELLS = ("E5", "A6", "E1")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("movies", type=Path)
    p.add_argument("configs", type=Path)
    p.add_argument("--job-root", type=Path, required=True)
    args = p.parse_args()
    args.configs.mkdir(parents=True,exist_ok=True)
    for well in WELLS:
        filename = f"well_{well}_stack.tif"
        with tifffile.TiffFile(args.movies / filename) as tf:
            shape, dtype = tf.series[0].shape, tf.series[0].dtype
        if shape != (576,3072,3072) or str(dtype) != "uint8":
            raise ValueError(f"unexpected input for {well}: {shape}, {dtype}")
        cfg = yaml.safe_load((ROOT/"configs/wahab.yaml").read_text())
        out = args.job_root / "results" / f"well_{well}"
        for key, value in list(cfg["paths"].items()):
            cfg["paths"][key] = str(out if key == "out_dir" else out/Path(value).name)
        cfg["paths"]["raw_tif"] = str(args.job_root/"data"/filename)
        cfg["acquisition"].update(n_frames=shape[0],shape_yx=list(shape[1:]))
        cfg["ingest"]["background_sigma_px"] = 64
        cfg["segmentation"]["apply_bubble_mask"] = False
        (args.configs/f"well_{well}.yaml").write_text(yaml.safe_dump(cfg,sort_keys=False))
    thresholds = json.loads((ROOT/"docs/plate-analysis/plate_thresholds.json").read_text())
    (args.configs/"archived_thresholds.json").write_text(json.dumps(thresholds,indent=2))


if __name__ == "__main__":
    main()
