"""Summarise a completed full well with the archived 48-well cutoffs."""
import argparse
import json
from pathlib import Path

import pandas as pd
from PIL import Image
from imageio_ffmpeg import count_frames_and_secs

from celltrack.plate import WINDOWS, adjacent_steps, load_nodes, well_metrics


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("well_dir",type=Path)
    p.add_argument("thresholds",type=Path)
    args = p.parse_args()
    wd = args.well_dir
    thresholds = json.loads(args.thresholds.read_text())
    nodes = load_nodes(wd)
    if not nodes.frame.between(0,575).all():
        raise ValueError("wrong frame range")
    segmented = sorted(json.loads((wd/"masks_done.json").read_text()))
    if segmented != list(range(576)):
        raise ValueError("incomplete segmentation")
    validation = json.loads((wd/"analysis/validation/validation_hoct.json").read_text())
    for check in ["bookkeeping","time_reversal_full","track_free","frame_skip","time_reversal","mini_gt"]:
        if check not in validation:
            raise ValueError("incomplete validation: "+check)
    rows, transitions, _, frame_series = well_metrics(wd.name,nodes,wd,
        thresholds["threshold_stationary_slow"],thresholds["threshold_slow_fast"],
        .5,2.5,(3072*.5/1000)**2,.5)
    # Use the acquired-frame denominator even if an imaged frame was empty.
    acquired_hours = pd.Series(range(576))*2.5/60
    node_hours = nodes.frame*2.5/60
    adjacent = adjacent_steps(nodes)
    supported = adjacent.notna() & nodes.edge_conf_in.ge(.5) & nodes.bidir.eq(1)
    for row in rows:
        lo,hi = WINDOWS[row["window"]]
        inside = node_hours.ge(lo) & node_hours.lt(hi)
        count = int((acquired_hours.ge(lo) & acquired_hours.lt(hi)).sum())
        row["n_acquired_frames"] = count
        row["n_frames_without_detections"] = count-int(nodes.loc[inside, "frame"].nunique())
        row["cells_per_acquired_frame"] = int(inside.sum()) / count
        row["n_supported_steps"] = int((supported & inside).sum())
        measured = adjacent[inside].dropna()
        per_tracklet = measured.groupby(nodes.loc[measured.index,"track_id"]).median() * .5 / 2.5
        row["n_tracklets_with_measured_step"] = len(per_tracklet)
        row["median_tracklet_median_step_um_min"] = per_tracklet.median()
    pd.DataFrame(rows).to_csv(wd/"measured_windows.csv",index=False,float_format="%.9g")
    pd.DataFrame(transitions).to_csv(wd/"measured_transitions.csv",index=False,float_format="%.9g")
    frame_series.to_csv(wd/"measured_frames.csv",index=False,float_format="%.9g")
    required = [wd/"analysis/transition_hoct/report.html",wd/"analysis/motility_hoct/tracklets.parquet",
                wd/"analysis/motility_hoct/velocity_by_frame.csv",wd/"analysis/proximity_hoct_summary.csv"]
    for f in required:
        if not f.is_file() or f.stat().st_size==0:
            raise ValueError("missing output: "+str(f))
    web = wd/"qc/web"/wd.name
    meta = json.loads((web/"meta.json").read_text())
    if (meta["start"],meta["stop"],meta["n_frames"],meta["size"]) != (144,200,56,512):
        raise ValueError("wrong QC review field")
    for t in range(meta["n_frames"]):
        for folder,ext in [("frames","jpg"),("masks","png")]:
            with Image.open(web/folder/f"{t:03d}.{ext}") as im:
                if im.size != (512,512):
                    raise ValueError("wrong QC frame dimensions")
                im.verify()
    movies = list((wd/"qc/movies").glob("*.mp4"))
    if not any(count_frames_and_secs(str(movie))[0] == 56 for movie in movies):
        raise ValueError("missing complete 56-frame QC movie")
    print(wd.name,len(segmented),len(nodes),len(rows),validation["time_reversal_full"]["n_edges"])


if __name__ == "__main__":
    main()
