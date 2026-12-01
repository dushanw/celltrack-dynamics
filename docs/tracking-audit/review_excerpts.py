"""Summarise matched A1 reruns and render two inspectable correspondence examples."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import tifffile

HERE = Path(__file__).resolve().parent
TEAL, ORANGE = "#19e1bc", "#ff944d"


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("runs", type=Path)
    ap.add_argument("raw", type=Path, help="well_A1_stack.tif")
    args = ap.parse_args()
    raw = tifffile.memmap(args.raw, mode="r")
    stitches, all_tracks, examples, velocities, measured = [], [], [], [], []
    fig, axes = plt.subplots(2, 3, figsize=(9, 6), layout="constrained")
    for i, (clip, first, target) in enumerate([("early", 0, 26000270), ("late", 480, 26000859)]):
        folder = args.runs / clip
        for method, dirname, seams in [("baseline", "old_tracks", [26, 52]), ("updated", "tracks", [24, 48])]:
            tdir = folder / dirname
            fwd = pd.read_parquet(tdir / "hoct_tracks.parquet")
            rev = pd.read_parquet(tdir / "hoct_rev_tracks.parquet")
            f = fwd[fwd.parent_node != -1]
            r = rev[rev.parent_node != -1]
            agree = f.merge(r[["parent_node", "node_id"]], on=["parent_node", "node_id"])
            counts = dict(clip=clip, method=method, forward=len(f), reverse=len(r), agree=len(agree),
                          fraction=len(agree)/len(f), seam_frames=",".join(map(str,seams)))
            for col, table in [("fwd", f), ("rev", r), ("agree", agree)]:
                counts[f"{col}_at_seam"] = table.frame.isin(seams).sum()
                counts[f"{col}_at_legacy_frames_26_52"] = table.frame.isin([26,52]).sum()
            stitches.append(counts)
        mot = folder / "analysis/motility_hoct"
        tracks = pd.read_parquet(mot / "tracklets.parquet").assign(clip=clip)
        all_tracks.append(tracks)
        states = pd.read_parquet(folder / "analysis/states_hoct.parquet")
        pos = states.set_index("node_id")[["x", "y"]]
        links = states[states.parent_node != -1]
        lengths = np.linalg.norm(links[["x","y"]].to_numpy() - pos.loc[links.parent_node].to_numpy(), axis=1)
        adjacent = states[states.step_frames.eq(1)]
        hc = adjacent[adjacent.edge_conf_in.ge(.5) & adjacent.bidir.eq(True)]
        measured.append(dict(clip=clip, n_detections=len(states), n_tracklets=len(tracks),
                             n_singletons=int(tracks.n_frames.eq(1).sum()), n_gap_links=tracks.n_gap_links.sum(),
                             n_adjacent=len(adjacent), n_supported=len(hc),
                             legacy_step_on_same_graph_um_min=np.median(lengths)*.2,
                             adjacent_median_um_min=adjacent.speed_um_per_min.median(),
                             supported_median_um_min=hc.speed_um_per_min.median(),
                             weight_only_fraction=links.edge_conf_in.ge(.5).mean(),
                             supported_adjacent_fraction=len(hc)/len(adjacent)))
        velocities.append(pd.read_csv(mot / "velocity_by_frame.csv").assign(clip=clip, movie_frame=lambda d:first+d.frame))
        d = fwd.set_index("node_id")
        r = rev.set_index("node_id")
        u, alt = int(d.at[target, "parent_node"]), int(r.at[target, "parent_node"])
        coords = d.loc[[u, alt, target], ["x", "y"]].to_numpy()
        # The benchmark field is central within the 768-px release crop at (1200,1200).
        ox, oy = np.clip(coords.mean(0).round().astype(int) - 64, 0, 384-128)
        xy = coords - [ox, oy]
        examples.append(dict(clip=clip, source_frame=first+25, target_frame=first+26,
                             crop_y=1392+oy, crop_x=1392+ox, crop_size=128,
                             forward_parent_local_id=u, reverse_parent_local_id=alt, target_local_id=target,
                             forward_step_px=np.linalg.norm(coords[0]-coords[2]),
                             reverse_step_px=np.linalg.norm(coords[1]-coords[2])))
        for k, off in enumerate([25, 26, 27]):
            ax = axes[i, k]
            ax.imshow(raw[first+off, 1392+oy:1392+oy+128, 1392+ox:1392+ox+128], cmap="gray", vmin=0, vmax=255)
            ax.set_title(f"A1 {clip}  ·  frame {first+off}", fontsize=11)
            if k == 0:
                ax.scatter(*xy[0], s=185, facecolors="none", edgecolors=TEAL, lw=1.6)
                if u != alt:
                    ax.scatter(*xy[1], s=185, facecolors="none", edgecolors=ORANGE, lw=1.6)
            if k == 1:
                ax.scatter(*xy[2], s=185, edgecolors=TEAL, facecolors="none", lw=1.6)
                for j, col in ([(0, TEAL)] if u == alt else [(0, TEAL), (1, ORANGE)]):
                    ax.annotate("", xy=xy[2], xytext=xy[j], arrowprops=dict(arrowstyle="->", color=col, lw=1.4))
            ax.plot([5,25],[120,120],lw=2, color="white")
            ax.set(xticks=[], yticks=[], xlim=(-.5,127.5), ylim=(127.5,-.5))
    fig.savefig(HERE / "link_review.jpg", dpi=160)
    pd.DataFrame(stitches).to_csv(HERE / "a1_stitching.csv", index=False)
    pd.DataFrame(examples).to_csv(HERE / "link_review.csv", index=False, float_format="%.6g")
    pd.DataFrame(measured).to_csv(HERE / "a1_measurements.csv", index=False, float_format="%.6g")
    pd.concat(all_tracks).to_csv(HERE / "a1_tracklets.csv", index=False, float_format="%.6g")
    pd.concat(velocities).to_csv(HERE / "a1_velocity_by_frame.csv", index=False, float_format="%.6g")


if __name__ == "__main__":
    main()
