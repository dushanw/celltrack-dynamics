"""Draw the four A6 observations behind a real endpoint flag."""

import argparse
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import patheffects
import numpy as np
import pandas as pd
import yaml
import zarr

REPO = Path(__file__).resolve().parents[2]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--well", type=Path, default=REPO / "outputs/plate-window/well_A6")
    p.add_argument("--output", type=Path, default=REPO / "docs/benchmark/figures/death_candidate_A6.png")
    p.add_argument("--table", type=Path, default=REPO / "docs/benchmark/death_candidate_A6.csv")
    a = p.parse_args()
    wd = a.well
    key = json.loads((wd / "stages/run_key.json").read_text())
    if key["well"] != "A6" or key["source_frames"] != [144, 288]:
        raise ValueError("expected the A6 6–12 h independent run")
    cfg = yaml.safe_load((wd / "config.yaml").read_text())
    unit = cfg["acquisition"]["pixel_size_um"]
    nodes = pd.read_parquet(wd / "analysis/states_hoct.parquet")
    track = nodes[nodes.track_id.eq(499)].sort_values("frame")
    if track.frame.to_list() != [4, 7, 8] or track.iloc[-1].end_type != "died":
        raise ValueError("the named tracklet has changed")
    last = track.iloc[-1]
    f = int(last.frame)
    flat = zarr.open_array(wd / "flat.zarr", mode="r")
    masks = zarr.open_array(wd / "masks.zarr", mode="r")
    old = masks[f] == int(last.label)
    nxt = np.bincount(masks[f + 1][old].ravel())
    label = int(np.argmax(nxt[1:]) + 1)
    after = nodes[nodes.frame.eq(f + 1) & nodes.label.eq(label)].iloc[0]
    overlap = int(nxt[label])
    total = int(old.sum())
    if after.track_id == last.track_id or overlap == 0:
        raise ValueError("no different mask overlaps the endpoint")
    side = 132
    y = int(round(last.y)) - side // 2
    x = int(round(last.x)) - side // 2
    debris = pd.read_parquet(wd / "debris.parquet", columns=["frame", "x", "y"])
    nearby = debris[debris.frame.between(f + 1, f + 3)]
    t1 = json.loads((wd / "analysis/states_hoct.json").read_text())["thresholds"]["t1"]
    ref = track.iloc[: max(1, len(track) // 2)]
    flags = dict(
        shrinks=bool(last.area < 0.7 * ref.area.max()),
        brightens=bool(last.intensity_mean > 1.15 * ref.intensity_mean.mean()),
        slow=bool(track.speed_px_per_frame.tail(2).mean() < t1),
        rounds=bool(last.circularity > ref.circularity.mean() + 0.1),
        debris=bool((np.hypot(nearby.x - last.x, nearby.y - last.y) < 30).any()),
    )
    assert (
        sum(flags.values()) == last.death_score
        and last.n_touching == 0
        and last.nn_dist > cfg["states"]["death_min_nn_dist_px"]
    )
    plt.rcParams.update(
        {"font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"]}
    )
    fig, axs = plt.subplots(1, 4, figsize=(12.5, 3.5))
    fig.subplots_adjust(0.012, 0.16, 0.988, 0.84, wspace=0.09)
    records = []
    for i, (ax, (_, r)) in enumerate(zip(axs, pd.concat([track, after.to_frame().T]).iterrows())):
        fr = int(r.frame)
        lab = int(r.label)
        ax.imshow(
            flat[fr, y : y + side, x : x + side], cmap="gray", vmin=0, vmax=255, interpolation="nearest"
        )
        choice = masks[fr, y : y + side, x : x + side] == lab
        colour = "#58c9ff" if i < 3 else "#ffb051"
        ax.contour(choice.astype(float), levels=[0.5], colors=[colour], linewidths=1.5)
        ax.set_axis_off()
        ax.set_title(f"Frame {144+fr}", fontweight="normal", fontsize=16, pad=7)
        text = f"Tracklet {int(r.track_id)} · {r.area*unit**2:.0f} µm²"
        ax.text(0.5, -0.055, text, ha="center", va="top", transform=ax.transAxes, fontsize=12)
        if i == 0:
            (bar,) = ax.plot([7, 7 + 10 / unit], [side - 10, side - 10], color="white", lw=2.2)
            bar.set_path_effects([patheffects.withStroke(linewidth=3.6, foreground="#222222")])
            ax.text(
                7,
                side - 14,
                "10 µm",
                color="white",
                fontsize=10,
                ha="left",
                path_effects=[patheffects.withStroke(linewidth=2, foreground="#222222")],
            )
        records.append(
            dict(
                source_frame=fr + 144,
                window_frame=fr,
                track_id=int(r.track_id),
                label=lab,
                area_px=int(r.area),
                area_um2=r.area * unit**2,
                intensity_mean=float(r.intensity_mean),
                circularity=float(r.circularity),
                crop_x=x,
                crop_y=y,
                crop_side_px=side,
                pixel_size_um=unit,
                recorded_death_score=float(r.death_score) if pd.notna(r.death_score) else None,
                final_mask_pixels=total if i == 3 else None,
                overlapping_pixels=overlap if i == 3 else None,
                **{k: v if i == 2 else None for k, v in flags.items()},
            )
        )
    a.output.parent.mkdir(parents=True, exist_ok=True)
    a.table.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(a.output, dpi=180, facecolor="white")
    plt.close(fig)
    pd.DataFrame(records).to_csv(a.table, index=False, float_format="%.9g")
    print("Source crop", x, y, side, "flags", flags, "overlap", overlap, total, "next mask", int(after.label))


if __name__ == "__main__":
    main()
