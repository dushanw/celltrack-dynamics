"""Run matched raw-image fields through Cellpose, bidirectional HOCT and all downstream stages.

The full 24-hour context supplies the illumination and artifact estimates.
The central 512 px and movie frames 144–199 enter segmentation and tracking.
All summary rows describe the same acquisition window and spatial coordinates.
"""
import argparse
import json
import os
from pathlib import Path
import subprocess
import sys

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import tifffile
import yaml
import zarr

from celltrack.common import DEFAULT_CONFIG
from celltrack.plate import adjacent_steps

WELLS = ("E5", "A6", "E1")
FRAMES = range(144, 200)


def configure(root, movie, shape, retain):
    cfg = yaml.safe_load(DEFAULT_CONFIG.read_text())
    paths = cfg["paths"]
    for key, value in list(paths.items()):
        paths[key] = str(root if key == "out_dir" else root / Path(value).name)
    paths["raw_tif"] = str(movie)
    cfg["acquisition"].update(n_frames=shape[0], shape_yx=list(shape[1:]))
    cfg["ingest"].update(chunk_yx=[256, 256], background_sigma_px=64 if retain else 2)
    cfg["segmentation"].update(device="cuda", apply_bubble_mask=not retain)
    cfg["tracking"]["trackastra"]["device"] = "cuda"
    root.mkdir(parents=True, exist_ok=True)
    path = root / "config.yaml"
    path.write_text(yaml.safe_dump(cfg, sort_keys=False))
    return path


def stage(root, name, cmd, python=None):
    marker = root / (name + ".ok")
    if marker.exists():
        return
    with (root / (name + ".log")).open("a") as log:
        print("Running", name, "in", root, flush=True)
        subprocess.run([str(python or sys.executable), "-m", *cmd], stdout=log, stderr=subprocess.STDOUT, check=True)
    marker.touch()


def write_movie(path, data):
    if path.exists():
        with tifffile.TiffFile(path) as t:
            if t.series[0].shape == data.shape:
                return
    tmp = path.with_suffix(".part")
    tifffile.imwrite(tmp, data, bigtiff=True, photometric="minisblack", metadata={"axes":"TYX"})
    tmp.replace(path)


def run_arm(folder, context_tif, field_tif, well, retain, segment_python, link_device):
    tag = "retain_static" if retain else "standard"
    output = folder / tag
    prep = output / "context"
    input_cfg = configure(prep, context_tif, (576,1024,1024), retain)
    stage(prep, "ingest", ["celltrack.ingest","--config",str(input_cfg)])
    cfg = configure(output, field_tif, (len(FRAMES),512,512), retain)
    if not (output / "input.ok").exists():
        # Preserve the exact full-day normalization used to examine these structures.
        for name in ["raw", "flat"]:
            src = zarr.open_array(prep / (name+".zarr"), mode="r")
            dst = zarr.open_array(output / (name+".zarr"), mode="w", shape=(len(FRAMES),512,512),
                                  chunks=(1,256,256), dtype=src.dtype)
            for i,f in enumerate(FRAMES):
                dst[i] = src[f,256:768,256:768]
        for name in ["background","bubble_mask"]:
            a = np.load(prep / (name+".npy"))
            np.save(output / (name+".npy"), a[256:768,256:768])
        (output/"input.ok").touch()
    stage(output, "segment", ["celltrack.segment","--config",str(cfg),"run"], segment_python)
    stage(output, "features", ["celltrack.segment","--config",str(cfg),"features","--workers","4"])
    for direction in ("forward","reverse"):
        opts = ["--reverse"] if direction == "reverse" else []
        stage(output, direction, ["celltrack.track","hoct","--config",str(cfg),"--name","hoct",
                                  "--device",link_device,"--chunk","24",*opts])
    if pq.ParquetFile(output / "detections.parquet").metadata.num_rows == 0:
        return summarize_arm(output, well, tag)
    for what in ["reverse_full","bookkeeping"]:
        stage(output, what, ["celltrack.validate",what,"--config",str(cfg),"--name","hoct"])
    stage(output, "analysis", ["celltrack.pipeline","--config",str(cfg),"--skip","features","track","compare",
                               "--compare-frames","0"])
    stage(output, "proximity", ["celltrack.proximity","--config",str(cfg)])
    return summarize_arm(output, well, tag)


def summarize_arm(output, well, tag):
    counts_done = sorted(json.loads((output / "masks_done.json").read_text()))
    if counts_done != list(range(len(FRAMES))):
        raise ValueError(f"{well}/{tag}: segmentation is incomplete")
    if pq.ParquetFile(output / "detections.parquet").metadata.num_rows == 0:
        for name in ("hoct", "hoct_rev"):
            for table in ("tracks", "lineages"):
                path = output / "tracks" / f"{name}_{table}.parquet"
                if pq.ParquetFile(path).metadata.num_rows != 0:
                    raise ValueError(f"{well}/{tag}: unexpected rows in {path.name}")
        return dict(well=well, setting=tag, source_start=FRAMES.start, source_stop=FRAMES.stop,
                    y=1280, x=1280, size=512, n_frames=len(FRAMES), n_detections=0,
                    initial_detections=0, median_detections_per_frame=0.0, n_tracklets=0,
                    n_adjacent=0, n_supported=0, n_forward_edges=0, n_tracklets_with_measured_step=0,
                    median_adjacent_speed_um_min=np.nan, median_supported_speed_um_min=np.nan,
                    median_tracklet_median_step_um_min=np.nan, raw_edge_reverse_agreement=np.nan,
                    median_observed_path_um=np.nan, median_tracklet_duration_min=np.nan,
                    completed_qc="no_detections")
    d = pd.read_parquet(output / "analysis/states_hoct.parquet")
    m = pd.read_parquet(output / "analysis/motility_hoct/tracklets.parquet")
    steps = adjacent_steps(d).dropna()
    sub = d.loc[steps.index]
    supported = sub.bidir.eq(True) & sub.edge_conf_in.ge(.5)
    per_tracklet = steps.groupby(sub.track_id).median() * .5 / 2.5
    validation = json.loads((output / "analysis/validation/validation_hoct.json").read_text())
    vc = pd.read_csv(output / "analysis/proximity_hoct_summary.csv").iloc[0]
    counts = d.groupby("frame").size().reindex(range(len(FRAMES)), fill_value=0)
    required = ["bookkeeping", "time_reversal_full", "track_free", "frame_skip", "time_reversal", "mini_gt"]
    if any(key not in validation for key in required):
        raise ValueError(f"{well}/{tag}: validation output is incomplete")
    for f in [output/"analysis/transition_hoct/report.html", output/"analysis/motility_hoct/velocity_by_frame.csv"]:
        if not f.is_file() or not f.stat().st_size:
            raise ValueError(f"{well}/{tag}: missing {f.name}")
    if not any((output/"qc/movies").glob("*.mp4")):
        raise ValueError(f"{well}/{tag}: missing review movie")
    if any(pq.ParquetFile(path).metadata.num_rows != len(d) for path in [
            output/"detections.parquet", output/"tracks/hoct_tracks.parquet", output/"tracks/hoct_rev_tracks.parquet"]):
        raise ValueError(f"{well}/{tag}: detection and graph node counts differ")
    skip = validation["frame_skip"].get("per_window", [])
    consensus = validation["mini_gt"].values()
    return dict(well=well, setting=tag, source_start=FRAMES.start, source_stop=FRAMES.stop,
                y=1280, x=1280, size=512, n_frames=len(FRAMES), n_detections=len(d),
                initial_detections=counts.iat[0], median_detections_per_frame=counts.median(),
                n_tracklets=len(m), n_adjacent=len(steps), n_supported=int(supported.sum()),
                median_adjacent_speed_um_min=steps.median()*.5/2.5,
                n_tracklets_with_measured_step=len(per_tracklet),
                median_tracklet_median_step_um_min=per_tracklet.median(),
                median_supported_speed_um_min=steps.loc[supported].median()*.5/2.5,
                n_forward_edges=validation["time_reversal_full"]["n_edges"],
                raw_edge_reverse_agreement=validation["time_reversal_full"]["bidirectional_fraction"],
                n_skip_reference_pairs=sum(w.get("n_two_step_links",0) for w in skip),
                n_consensus_crops=len(validation["mini_gt"]),
                n_consensus_edges=sum(w.get("n_consensus_edges",0) for w in consensus),
                median_observed_path_um=m.loc[m.n_frames.ge(2), "total_path_um"].median(),
                median_tracklet_duration_min=m.loc[m.n_frames.ge(2), "duration_min"].median(),
                eligible_small_tracklets=int(vc.n_eligible_small_tracklets),
                repeated_proximity_tracklets=int(vc.n_small_with_repeated_proximity),
                completed_qc=",".join(k for k in ("time_reversal_full","frame_skip","mini_gt","track_free") if k in validation))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("movies", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("--segment-python", type=Path, default=Path(sys.executable), help="CUDA-enabled Cellpose interpreter")
    p.add_argument("--link-device", choices=["cpu", "cuda"], default="cpu")
    p.add_argument("--summarize-only", action="store_true", help="verify and tabulate the six existing runs")
    args = p.parse_args()
    out = args.out.resolve()
    if args.summarize_only:
        rows = [summarize_arm(out/well/tag,well,tag) for well in WELLS for tag in ["retain_static","standard"]]
        temp = out / "matched_fields.csv.tmp"
        pd.DataFrame(rows).to_csv(temp,index=False,float_format="%.7g")
        os.replace(temp,out/"matched_fields.csv")
        return
    rows = []
    for well in WELLS:
        folder = out / well
        folder.mkdir(parents=True,exist_ok=True)
        movie = tifffile.memmap(args.movies / f"well_{well}_stack.tif", mode="r")
        if movie.shape!=(576,3072,3072):
            raise ValueError(f"{well}: this audit targets the 576-frame MCAM plate")
        context, field = folder/"context.tif", folder/"field.tif"
        write_movie(context,movie[:,1024:2048,1024:2048])
        write_movie(field,movie[FRAMES.start:FRAMES.stop,1280:1792,1280:1792])
        for retain in [True,False]:
            rows.append(run_arm(folder,context,field,well,retain,args.segment_python,args.link_device))
            temp = out/"matched_fields.csv.tmp"
            pd.DataFrame(rows).to_csv(temp,index=False,float_format="%.7g")
            os.replace(temp,out/"matched_fields.csv")


if __name__ == "__main__":
    main()
