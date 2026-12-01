"""Compare four independently linked windows with the same hours of the uninterrupted graph."""

import argparse
from datetime import datetime
import io
import json
import os
from pathlib import Path
import sys
import time

import numpy as np
import pandas as pd
import yaml
import zarr

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO))
from celltrack.graphio import node_id
from celltrack.plate import adjacent_steps, load_nodes

WINDOWS = {
    0: "plate-window-0-6h",
    144: "plate-window",
    288: "plate-window-12-18h",
    432: "plate-window-18-24h",
}
WELLS = ("A6", "E5", "E1")
STRIDE = node_id(1, 0)


def read_edges(wd, name, origin):
    path = wd / "tracks" / f"{name}_tracks.parquet"
    if not path.exists() and (wd / "stages/no_detections").exists():
        return pd.DataFrame(columns=["u", "v"], dtype="int64")
    edges = pd.read_parquet(path, columns=["parent_node", "node_id"])
    edges = edges.loc[edges.parent_node.ne(-1)].rename(columns={"parent_node": "u", "node_id": "v"})
    edges = edges.astype("int64") + node_id(origin, 0)
    if not (edges.u // STRIDE < edges.v // STRIDE).all() or edges.duplicated().any():
        raise ValueError(f"invalid canonical edges in {path}")
    return edges


def read_run(wd, origin, length):
    meta = json.loads((wd / "ingest_meta.json").read_text())
    if (meta["n_frames"], meta["pixel_size_um"], meta["frame_interval_min"], meta["shape_yx"]) != (
        length,
        0.5,
        2.5,
        [3072, 3072],
    ):
        raise ValueError(f"wrong calibration or acquisition dimensions at {wd}")
    if length == 144:
        key = json.loads((wd / "stages/run_key.json").read_text())
        if (
            key["well"] != wd.name[5:]
            or key["source_frames"] != [origin, origin + length]
            or meta["source_frames"] != key["source_frames"]
        ):
            raise ValueError(f"source window or well mismatch at {wd}")
    cfg = yaml.safe_load((wd / "config.yaml").read_text())
    cfg.pop("paths")
    cfg["acquisition"].pop("n_frames")
    det = pd.read_parquet(wd / "detections.parquet", columns=["frame", "label"])
    if (wd / "stages/no_detections").exists():
        if len(det):
            raise ValueError(f"nonempty detections marked empty at {wd}")
        nodes = pd.DataFrame(
            columns=["node_id", "parent_node", "frame", "track_id", "step_px", "bidir", "edge_conf_in"]
        )
    else:
        nodes = load_nodes(wd)
        det_ids = (det.frame.astype("int64") * STRIDE + det.label).sort_values().to_numpy()
        if not np.array_equal(det_ids, np.sort(nodes.node_id.to_numpy())):
            raise ValueError(f"state and detection identities disagree at {wd}")
    nodes["frame"] = nodes.frame.astype("int64") + origin
    if not nodes.frame.between(origin, origin + length - 1).all():
        raise ValueError(f"frame outside source interval at {wd}")
    return (
        cfg,
        nodes,
        {d: read_edges(wd, n, origin) for d, n in (("forward", "hoct"), ("reverse", "hoct_rev"))},
    )


def inside_edges(e, start, stop):
    return e[(e.u >= node_id(start, 0)) & (e.v < node_id(stop, 0))]


def metrics(well, run, nodes, edges, start, thresholds):
    stop = start + 144
    # Filtering first discards every displacement whose departure falls before the cut.
    window = nodes[nodes.frame.between(start, stop - 1)]
    steps = adjacent_steps(window).dropna()
    supported = steps[
        window.loc[steps.index, "bidir"].eq(1) & window.loc[steps.index, "edge_conf_in"].ge(0.5)
    ]
    speed = steps * 0.5 / 2.5
    per_tracklet = speed.groupby(window.loc[speed.index, "track_id"]).median()
    objects = window.groupby("frame").size().reindex(range(start, stop), fill_value=0)
    row = dict(
        well=well,
        start=start,
        stop=stop,
        hours=f"{start//24}-{stop//24}",
        run=run,
        acquired_frames=len(objects),
        n_empty_frames=int(objects.eq(0).sum()),
        n_detections=len(window),
        cells_per_acquired_frame=float(objects.mean()),
        median_cells_per_frame=float(objects.median()),
        n_adjacent_steps=len(steps),
        n_supported_steps=len(supported),
        supported_fraction=len(supported) / len(steps) if len(steps) else np.nan,
        median_step_um_min=speed.median(),
        median_supported_step_um_min=(supported * 0.5 / 2.5).median(),
        n_tracklets_with_steps=len(per_tracklet),
        median_of_tracklet_median_um_min=per_tracklet.median(),
        fraction_fast_fixed=steps.gt(thresholds["threshold_slow_fast"]).mean(),
    )
    ef = inside_edges(edges["forward"], start, stop)
    er = inside_edges(edges["reverse"], start, stop)
    row.update(
        raw_forward_edges=len(ef),
        raw_reverse_edges=len(er),
        raw_forward_edges_also_reverse=len(ef.merge(er, on=["u", "v"], validate="one_to_one")),
    )
    for direction, e in edges.items():
        row[f"raw_{direction}_crossing_left_cut"] = int(
            ((e.u < start * STRIDE) & (e.v >= start * STRIDE)).sum()
        )
    return row


def window_mask_source(wd):
    receipt = wd / "stages/wahab_segment_return.json"
    if receipt.is_file():
        data = json.loads(receipt.read_text())
        return dict(
            window_segmentation_origin=data.get("segmentation_origin", "independent_window"),
            window_segmentation_job=data.get("mask_source_job") or data["job_id"],
        )
    complete = wd / "WAHAB_VERIFIED_LOCAL.json"
    data = json.loads(complete.read_text()) if complete.is_file() else {}
    return dict(
        window_segmentation_origin=data.get("segmentation_origin", "independent_window"),
        window_segmentation_job=data.get("mask_source_job") or data.get("slurm_job_id"),
    )


def compare_graphs(full_dir, win_dir, full, window, start):
    stop = start + 144
    full_masks = zarr.open_array(full_dir / "masks.zarr", mode="r")
    win_masks = zarr.open_array(win_dir / "masks.zarr", mode="r")
    if full_masks.shape != (576, 3072, 3072) or win_masks.shape != (144, 3072, 3072):
        raise ValueError("unexpected mask shapes")
    unequal = sum(not np.array_equal(full_masks[t], win_masks[t - start]) for t in range(start, stop))
    row = dict(
        well=full_dir.name[5:],
        start=start,
        stop=stop,
        same_settings=full[0] == window[0],
        unequal_mask_frames=unequal,
    )
    # HOCT sees flattened images as well as labels. An identical mask alone does
    # not establish identical linker inputs. The original A/B return omits the flat store.
    row["unequal_flat_frames"] = None
    if (win_dir / "flat.zarr").is_dir():
        ff = zarr.open_array(full_dir / "flat.zarr", mode="r")
        wf = zarr.open_array(win_dir / "flat.zarr", mode="r")
        row["unequal_flat_frames"] = sum(not np.array_equal(ff[t], wf[t - start]) for t in range(start, stop))
    row["identity_comparison"] = "different_masks" if unequal else "matched_label_images"
    if not unequal:
        for direction in ("forward", "reverse"):
            a = inside_edges(full[2][direction], start, stop)
            b = inside_edges(window[2][direction], start, stop)
            joined = a.merge(b, on=["u", "v"], how="outer", indicator=True, validate="one_to_one")
            owner = joined["u" if direction == "forward" else "v"] // STRIDE
            boundary = ((start > 0) & owner.lt(start + 24)) | ((stop < 576) & owner.ge(stop - 24))
            for zone, table in (("cut_blocks", joined[boundary]), ("other_blocks", joined[~boundary])):
                counts = table["_merge"].value_counts()
                for flag, label in (
                    ("both", "shared"),
                    ("left_only", "full_only"),
                    ("right_only", "window_only"),
                ):
                    row[f"{direction}_{zone}_{label}"] = int(counts.get(flag, 0))
    return row


def write_table(path, rows):
    buffer = io.StringIO()
    pd.DataFrame(rows).sort_values(["well", "start"]).to_csv(buffer, index=False, float_format="%.9g")
    new = buffer.getvalue()
    if path.is_file() and path.read_text() == new:
        return
    tmp = path.with_name(f".{path.name}.{os.getpid()}.tmp")
    tmp.write_text(new)
    tmp.replace(path)


def publish_comparisons(path, rows):
    """Keep independently verified well/windows if another source is still arriving."""
    current = pd.DataFrame(rows)
    keys = ["well", "start"]
    if current.empty or current.duplicated(keys).any():
        raise ValueError("empty comparison set or duplicate well/window")
    added = current
    if path.is_file():
        previous = pd.read_csv(path, dtype={"window_segmentation_job": str})
        if previous.duplicated(keys).any():
            raise ValueError("duplicate key in published comparisons")
        added = current.loc[
            ~pd.MultiIndex.from_frame(current[keys]).isin(pd.MultiIndex.from_frame(previous[keys]))
        ]
        keep = ~pd.MultiIndex.from_frame(previous[keys]).isin(pd.MultiIndex.from_frame(current[keys]))
        current = pd.concat([previous.loc[keep], current], ignore_index=True)
    path.parent.mkdir(parents=True, exist_ok=True)
    write_table(path, current.to_dict("records"))
    return added.to_dict("records")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--full-root", type=Path, default=REPO / "outputs/three-well-rerun-7d54c17/full")
    p.add_argument("--outputs", type=Path, default=REPO / "outputs")
    p.add_argument("--dest", type=Path, default=REPO / "outputs/three-well-rerun-7d54c17/seams")
    p.add_argument("--watch-until", type=datetime.fromisoformat)
    p.add_argument(
        "--watch-starts",
        nargs="+",
        type=int,
        choices=list(WINDOWS),
        help="Watch until all three wells have paired rows for these window starts.",
    )
    p.add_argument("--publish-comparisons", type=Path, help="Publish one row per (well, start) to this CSV.")
    p.add_argument("--notice", type=Path, help="Append a notice for each newly published pair.")
    a = p.parse_args()
    a.dest.mkdir(parents=True, exist_ok=True)
    thresholds = json.loads((REPO / "docs/plate-analysis/plate_thresholds.json").read_text())
    rows, comparisons = {}, {}
    while True:
        for well in WELLS:
            fd = a.full_root / f"well_{well}"
            if not (fd / "VERIFIED_LOCAL").exists():
                continue
            ready = {}
            for start, folder in WINDOWS.items():
                wd = a.outputs / folder / fd.name
                if (wd / "DONE").exists() or (wd / "stages/no_detections").exists():
                    if start == 144 and well[0] in "AB" and not (wd / "WAHAB_VERIFIED_LOCAL.json").exists():
                        continue
                    ready[start] = wd
            if (well, 0, "full") in rows and all((well, s) in comparisons for s in ready):
                continue
            full = read_run(fd, 0, 576)
            for start in WINDOWS:
                rows[well, start, "full"] = metrics(
                    well, "uninterrupted", full[1], full[2], start, thresholds
                )
            for start, wd in ready.items():
                if (well, start) in comparisons:
                    continue
                independent = read_run(wd, start, 144)
                row = metrics(well, "independent", independent[1], independent[2], start, thresholds)
                origin = window_mask_source(wd)
                row.update(origin)
                pair = compare_graphs(fd, wd, full, independent, start)
                pair.update(origin)
                for field in (
                    "n_detections",
                    "n_adjacent_steps",
                    "n_supported_steps",
                    "median_step_um_min",
                    "median_supported_step_um_min",
                ):
                    pair[f"window_minus_full_{field}"] = row[field] - rows[well, start, "full"][field]
                rows[well, start, "independent"] = row
                comparisons[well, start] = pair
            if rows:
                write_table(a.dest / "window_rows.csv", rows.values())
            if comparisons:
                write_table(a.dest / "window_comparisons.csv", comparisons.values())
            print(f"{well}: {len(rows)} measurement rows, {len(comparisons)} paired windows", flush=True)
        if a.publish_comparisons and comparisons:
            added = publish_comparisons(a.publish_comparisons, comparisons.values())
            if a.notice and added:
                with a.notice.open("a") as out:
                    for pair in added:
                        summary = f"{pair['well']} [{pair['start']},{pair['stop']}) published in {a.publish_comparisons}."
                        if pair["identity_comparison"] == "matched_label_images":
                            shared = sum(
                                pair[f"forward_{zone}_shared"] for zone in ("cut_blocks", "other_blocks")
                            )
                            total = shared + sum(
                                pair[f"forward_{zone}_full_only"] for zone in ("cut_blocks", "other_blocks")
                            )
                            if total:
                                summary += f" {shared:,}/{total:,} uninterrupted forward edges recovered ({100*shared/total:.3f}%)."
                        out.write(
                            f"\n{datetime.now().astimezone().isoformat(timespec='seconds')}  {summary}\n"
                        )
        required = {(w, s) for w in WELLS for s in (a.watch_starts or WINDOWS)}
        if (
            not a.watch_starts
            and a.watch_until is None
            or a.watch_until is not None
            and datetime.now().astimezone() >= a.watch_until
            or required.issubset(comparisons)
        ):
            return
        time.sleep(180)


if __name__ == "__main__":
    main()
