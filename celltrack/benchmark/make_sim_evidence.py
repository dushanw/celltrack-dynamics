"""Build the microscopy panels and binned data for the semi-synthetic tracking benchmark."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys
import tempfile

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import patheffects as pe
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
import tifffile

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))
sys.path.insert(0, str(REPO / "celltrack/benchmark"))
from celltrack import synth
from celltrack.plate import adjacent_steps
from score import EDGE, R_MATCH, match_frames

UM, DT, SIZE, FRAMES = 0.5, 2.5, 896, 48
DENSITIES, STEPS = (40, 120, 240), (7, 22, 48)
STATE_COLS = ["frame", "track_id", "x", "y", "step_px", "area", "bbox-0", "bbox-1", "bbox-2", "bbox-3"]
HISTS = {
    "cell_area": ("µm²", np.r_[np.arange(0, 651, 50), np.inf]),
    "nearest_neighbour": ("µm", np.r_[np.arange(0, 81, 5), np.inf]),
    "one_frame_step": ("µm per 2.5 min", np.r_[np.arange(0, 41, 2), np.inf]),
}
BLUE, GREEN, RED = "#50c9ff", "#65ef8c", "#ff6264"
plt.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"],
        "font.size": 15,
        "savefig.facecolor": "white",
        "figure.facecolor": "white",
    }
)


def grey(ax, frame):
    ax.imshow(frame, cmap="gray", vmin=0, vmax=255, interpolation="nearest")
    ax.set_axis_off()


def ruler(ax, frame_width, length_um):
    n = length_um / UM
    x, y = 0.055 * frame_width, 0.93 * frame_width
    (line,) = ax.plot([x, x + n], [y, y], color="white", lw=2.4, solid_capstyle="butt")
    line.set_path_effects([pe.withStroke(linewidth=4, foreground="#242424")])
    label = ax.text(
        x, y - 0.024 * frame_width, f"{length_um:g} µm", ha="left", va="bottom", color="white", fontsize=11
    )
    label.set_path_effects([pe.withStroke(linewidth=2, foreground="#242424")])


def save(fig, p):
    fig.savefig(p, dpi=175, facecolor="white")
    plt.close(fig)


def in_field(d, x, y, size):
    return d.x.ge(x) & d.x.lt(x + size) & d.y.ge(y) & d.y.lt(y + size)


def choose_real_windows(nodes, sim_counts):
    """Same square area and duration. Select by segmented density alone, before measuring motion."""
    options = []
    for y in (0, 1088, 2176):
        for x in (0, 1088, 2176):
            frame_counts = np.bincount(nodes.loc[in_field(nodes, x, y, SIZE), "frame"], minlength=576)
            means = np.convolve(frame_counts, np.ones(FRAMES, dtype=int), "valid") / FRAMES
            for n, value in sim_counts.items():
                start = int(np.argmin(np.abs(means - value)))
                options.append((n, abs(means[start] - value), y, x, start, float(means[start])))
    ans = {}
    for n in DENSITIES:
        _, _, y, x, start, count = min(o for o in options if o[0] == n)
        ans[n] = (y, x, start, count)
    return ans


def localized(d, y, x, start):
    d = d.loc[d.frame.between(start, start + FRAMES - 1) & in_field(d, x, y, SIZE)].copy()
    d["frame"] -= start
    d["x"] -= x
    d["y"] -= y
    if "area" in d:
        d[["bbox-0", "bbox-2"]] -= y
        d[["bbox-1", "bbox-3"]] -= x
    return d


def distributions(d, known=False):
    inner = in_field(d, EDGE, EDGE, SIZE - 2 * EDGE)
    nn = []
    for _, g in d.groupby("frame", sort=False):
        if len(g) > 1:
            distances = cKDTree(g[["x", "y"]]).query(g[["x", "y"]], k=2)[0][:, 1]
            nn.extend(distances[inner.loc[g.index].to_numpy()] * UM)
    selected = d.loc[inner].copy()
    values = {"nearest_neighbour": np.asarray(nn)}
    if known:
        pos = selected.sort_values(["truth_id", "frame"]).groupby("truth_id")[["x", "y", "frame"]].diff()
        values["one_frame_step"] = np.hypot(pos.x, pos.y)[pos.frame.eq(1)].to_numpy() * UM
    else:
        full = (d["bbox-0"] > 0) & (d["bbox-1"] > 0) & (d["bbox-2"] < SIZE) & (d["bbox-3"] < SIZE)
        values["cell_area"] = d.loc[inner & full, "area"].to_numpy() * UM**2
        values["one_frame_step"] = adjacent_steps(selected).dropna().to_numpy() * UM
    return values


def histogram_rows(values, series, density, step, well_or_case, y, x, start):
    result = []
    for metric, array in values.items():
        unit, bins = HISTS[metric]
        data = np.asarray(array, dtype=float)
        if not len(data) or not np.isfinite(data).all() or (data < 0).any():
            raise ValueError(f"invalid {series} {metric}")
        counts = np.histogram(data, bins=bins)[0]
        if counts.sum() != len(data):
            raise ValueError("histogram does not cover all observations")
        p10, median, p90 = np.quantile(data, [0.1, 0.5, 0.9])
        for i, (lo, hi, c) in enumerate(zip(bins[:-1], bins[1:], counts)):
            result.append(
                dict(
                    density_nominal=density,
                    nominal_step_px=step,
                    series=series,
                    condition=well_or_case,
                    source_start=start,
                    source_stop=start + FRAMES,
                    crop_y=y,
                    crop_x=x,
                    crop_size_px=SIZE,
                    metric=metric,
                    unit=unit,
                    bin_index=i,
                    bin_low=lo,
                    bin_high=hi if np.isfinite(hi) else None,
                    bin_label=f"{lo:g}–{hi:g}" if np.isfinite(hi) else f"≥{lo:g}",
                    count=int(c),
                    fraction=c / len(data),
                    n_total=len(data),
                    p10=p10,
                    median=median,
                    p90=p90,
                )
            )
    return result


def source_of_patch(stack, dev, alpha):
    """Locate the exact harvested, unrotated cutout in its source image, including its halo."""
    middle = synth.PATCH // 2
    ys, xs = np.where(alpha > 0.95)
    order = np.argsort(dev[ys, xs])
    ix = order[np.linspace(0, len(order) - 1, 11).astype(int)]
    yy, xx = ys[ix], xs[ix]
    for t in range(0, 72, 6):
        frame = np.asarray(stack[t])
        med = float(np.median(frame[::4, ::4]))
        vals = np.rint(dev[yy, xx] / alpha[yy, xx] + med).astype(int)
        cy, cx = np.nonzero(frame == vals[-1])
        cy = cy - yy[-1] + middle
        cx = cx - xx[-1] + middle
        inside = (
            (cx >= middle)
            & (cy >= middle)
            & (cx <= frame.shape[1] - middle)
            & (cy <= frame.shape[0] - middle)
        )
        cy, cx = cy[inside], cx[inside]
        for py, px, value in zip(yy[:-1], xx[:-1], vals[:-1]):
            match = frame[cy + py - middle, cx + px - middle] == value
            cy, cx = cy[match], cx[match]
            if not len(cy):
                break
        for y, x in zip(cy, cx):
            crop = frame[y - middle : y + middle, x - middle : x + middle].astype(np.float32)
            if np.allclose((crop - med) * alpha, dev, rtol=0, atol=1e-5):
                return int(t), int(y), int(x), med
    raise ValueError("a displayed donor does not reproduce the archived crop")


def construction(stack, case, assets):
    movie = tifffile.memmap(case / "movie.tif", mode="r")
    truth = pd.read_parquet(case / "truth.parquet")
    bg = synth.temporal_background(stack, 1088, 1088, SIZE)
    cells = synth.harvest_cells(stack, range(0, 72, 6))
    t, size = 20, 320
    y = x = (SIZE - size) // 2
    g = truth.loc[truth.frame.eq(t) & in_field(truth, x + 30, y + 30, size - 60)].copy()
    g["distance"] = np.hypot(g.x - SIZE / 2, g.y - SIZE / 2)
    chosen = g.sort_values("distance").drop_duplicates("patch").head(4)
    assert len(chosen) == 4
    records = []
    patches = []
    for row in chosen.itertuples():
        dev, alpha = cells[int(row.patch)]
        f, cy, cx, med = source_of_patch(stack, dev, alpha)
        patches.append(np.clip(med + dev, 0, 255).astype("uint8"))
        records.append(
            dict(
                panel="construction donor",
                file="sim_construction.png",
                source="well_E1",
                frame=f,
                crop_y=cy - 32,
                crop_x=cx - 32,
                crop_size_px=64,
                patch_id=int(row.patch),
                truth_id=int(row.truth_id),
            )
        )
    a = records[0]
    real_y = int(np.clip(a["crop_y"] + 32 - size // 2, 0, 3072 - size))
    real_x = int(np.clip(a["crop_x"] + 32 - size // 2, 0, 3072 - size))
    fig, axes = plt.subplots(1, 4, figsize=(14.6, 4.25))
    fig.subplots_adjust(0.012, 0.13, 0.988, 0.84, wspace=0.085)
    for ax, text in zip(
        axes, ("E1 source frame", "Four donor cutouts", "E1 background", "Composite and known paths")
    ):
        ax.set_title(text, fontsize=16, pad=9, fontweight="normal")
    grey(axes[0], stack[a["frame"], real_y : real_y + size, real_x : real_x + size])
    axes[0].add_patch(
        Rectangle(
            (a["crop_x"] - real_x - 0.5, a["crop_y"] - real_y - 0.5), 64, 64, fill=False, edgecolor=BLUE, lw=2
        )
    )
    ruler(axes[0], size, 20)
    tile = np.full((138, 138), 255, dtype="uint8")
    for i, chip in enumerate(patches):
        yy = (i // 2) * 74
        xx = (i % 2) * 74
        tile[yy : yy + 64, xx : xx + 64] = chip
    grey(axes[1], tile)
    axes[1].add_patch(Rectangle((0.6, 0.6), 62, 62, fill=False, edgecolor=BLUE, lw=1.7))
    grey(axes[2], bg[y : y + size, x : x + size])
    ruler(axes[2], size, 20)
    grey(axes[3], movie[t, y : y + size, x : x + size])
    paths = truth[truth.frame.between(t - 3, t) & in_field(truth, x, y, size)]
    for _, h in paths.groupby("truth_id"):
        h = h.sort_values("frame")
        if len(h) == 4 and h.frame.iloc[-1] == t:
            axes[3].plot(h.x - x, h.y - y, color=BLUE, lw=1.2)
            axes[3].plot(h.x.iloc[-1] - x, h.y.iloc[-1] - y, "o", mfc="none", mec=BLUE, ms=4, mew=1.1)
    ruler(axes[3], size, 20)
    captions = (
        f"Frame {a['frame']} · box marks one donor",
        "Each square is 32 µm across",
        "Temporal median of 48 source frames",
        "Blue follows the same ID over 4 frames",
    )
    for ax, label in zip(axes, captions):
        ax.text(0.5, -0.055, label, transform=ax.transAxes, ha="center", va="top", fontsize=11.5)
    save(fig, assets / "sim_construction.png")
    records.extend(
        [
            dict(
                panel="construction context",
                file="sim_construction.png",
                source="well_E1",
                frame=a["frame"],
                crop_y=real_y,
                crop_x=real_x,
                crop_size_px=size,
            ),
            dict(
                panel="construction background",
                file="sim_construction.png",
                source="well_E1 temporal median",
                crop_y=1088 + y,
                crop_x=1088 + x,
                crop_size_px=size,
            ),
            dict(
                panel="construction composite",
                file="sim_construction.png",
                source=case.name,
                frame=t,
                crop_y=y,
                crop_x=x,
                crop_size_px=size,
            ),
        ]
    )
    return records


def compare_image(stack, real, sim, case, selection, density, assets):
    y, x, start, mean = selection
    f = real.groupby("frame").size().reindex(range(FRAMES), fill_value=0).to_numpy()
    m = sim.groupby("frame").size().reindex(range(FRAMES), fill_value=0).to_numpy()
    rt = int(np.argmin(abs(f - mean)))
    st = int(np.argmin(abs(m - m.mean())))
    movie = tifffile.memmap(case / "movie.tif", mode="r")
    fig, axes = plt.subplots(1, 2, figsize=(11.8, 5.85))
    fig.subplots_adjust(0.012, 0.09, 0.988, 0.91, wspace=0.06)
    for ax, frame, title, sub in (
        (
            axes[0],
            stack[start + rt, y : y + SIZE, x : x + SIZE],
            f"Real E1 · {f[rt]:,} detections",
            f"Acquisition frame {start+rt}  ·  48-frame mean {mean:.1f}",
        ),
        (
            axes[1],
            movie[st],
            f"Simulation · {m[st]:,} detections",
            f"Simulation frame {st}  ·  48-frame mean {m.mean():.1f}",
        ),
    ):
        grey(ax, frame)
        ax.set_title(title, fontsize=17, fontweight="normal", pad=8)
        ruler(ax, SIZE, 50)
        ax.text(0.5, -0.04, sub, transform=ax.transAxes, ha="center", va="top", fontsize=13)
    name = f"sim_density_{density:03}.png"
    save(fig, assets / name)
    return [
        dict(
            panel="density real",
            file=name,
            source="well_E1",
            frame=start + rt,
            crop_y=y,
            crop_x=x,
            crop_size_px=SIZE,
            count=int(f[rt]),
            mean_count=mean,
            source_start=start,
            source_stop=start + FRAMES,
        ),
        dict(
            panel="density simulation",
            file=name,
            source=case.name,
            frame=st,
            crop_y=0,
            crop_x=0,
            crop_size_px=SIZE,
            count=int(m[st]),
            mean_count=m.mean(),
            source_start=0,
            source_stop=FRAMES,
        ),
    ]


def strict_links(case):
    nodes = pd.read_parquet(
        case / "out/analysis/states_hoct.parquet", columns=["node_id", "frame", "x", "y", "parent_node"]
    )
    truth = pd.read_parquet(case / "truth.parquet")
    nodes["truth_id"] = nodes.node_id.map(match_frames(nodes, truth))
    nodes["inside"] = in_field(nodes, EDGE, EDGE, SIZE - 2 * EDGE)
    parents = nodes.add_prefix("p_").rename(columns={"p_node_id": "parent_node"})
    links = nodes.merge(parents, on="parent_node", validate="many_to_one")
    links = links[links.inside & links.p_inside & links.frame.sub(links.p_frame).eq(1)].copy()
    links["correct"] = links.truth_id.ge(0) & links.truth_id.eq(links.p_truth_id)
    return links


def link_images(bench, assets):
    baseline = (
        pd.read_csv(REPO / "docs/benchmark/benchmark_summary.csv")
        .query("code=='current'")
        .set_index("condition")
    )
    records = []
    t, side = 20, 448
    y = x = (SIZE - side) // 2
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 6.1))
    fig.subplots_adjust(0.015, 0.14, 0.985, 0.88, wspace=0.075)
    for ax, cond, label in zip(axes, ("n40_s7", "n240_s48"), ("Sparse, short steps", "Crowded, long steps")):
        d = bench / cond
        m = tifffile.memmap(d / "movie.tif", mode="r")
        edges = strict_links(d)
        true = int(edges.correct.sum())
        total = len(edges)
        row = baseline.loc[cond]
        assert total == row.n_links and np.isclose(true / total, row.link_precision_strict, atol=1e-12)
        e = edges.loc[
            edges.frame.eq(t)
            & in_field(edges, x, y, side)
            & edges.p_x.between(x, x + side, inclusive="left")
            & edges.p_y.between(y, y + side, inclusive="left")
        ]
        grey(ax, m[t, y : y + side, x : x + side])
        for yes, col, mark in ((True, GREEN, "o"), (False, RED, "x")):
            v = e.loc[e.correct.eq(yes)]
            if len(v):
                pairs = np.stack(
                    [v[["p_x", "p_y"]].to_numpy() - [x, y], v[["x", "y"]].to_numpy() - [x, y]], axis=1
                )
                lines = LineCollection(pairs, colors=col, linewidths=1.7, zorder=2)
                lines.set_path_effects([pe.withStroke(linewidth=2.5, foreground="#222222")])
                ax.add_collection(lines)
                ax.plot(
                    v.x - x, v.y - y, ls="none", marker=mark, mfc="none", mec=col, mew=1.5, ms=4.6, zorder=3
                )
        ruler(ax, side, 20)
        ax.set_title(label, fontsize=18, pad=9, fontweight="normal")
        ax.text(
            0.5,
            -0.04,
            f"Shown crop: {int(e.correct.sum())} of {len(e)} links correct",
            transform=ax.transAxes,
            ha="center",
            va="top",
            fontsize=13,
        )
        records.append(
            dict(
                panel="scored links",
                file="sim_links.png",
                source=cond,
                frame=t,
                previous_frame=t - 1,
                crop_y=y,
                crop_x=x,
                crop_size_px=side,
                links_shown=len(e),
                correct_shown=int(e.correct.sum()),
                n_links_movie=total,
                correct_movie=true,
                strict_precision=true / total,
            )
        )
    fig.legend(
        handles=[
            Line2D([0], [0], color=GREEN, marker="o", markerfacecolor="none", label="Same known ID"),
            Line2D([0], [0], color=RED, marker="x", label="Wrong ID or unmatched endpoint"),
        ],
        loc="lower center",
        bbox_to_anchor=(0.5, 0.005),
        ncol=2,
        fontsize=12,
        frameon=False,
    )
    save(fig, assets / "sim_links.png")
    return records


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--stack", type=Path, required=True)
    ap.add_argument("--full-e1", type=Path, required=True)
    ap.add_argument("--bench", type=Path, required=True)
    ap.add_argument("--assets", type=Path, default=REPO / "docs/benchmark/figures")
    ap.add_argument("--data", type=Path, default=REPO / "docs/benchmark")
    ap.add_argument(
        "--verify-replay",
        action="store_true",
        help="Regenerate the middle case and check every movie pixel and all truth rows.",
    )
    a = ap.parse_args(argv)
    stack = tifffile.memmap(a.stack, mode="r")
    meta = json.loads((a.full_e1 / "ingest_meta.json").read_text())
    if (
        a.stack.name != "well_E1_stack.tif"
        or not (a.full_e1 / "VERIFIED_LOCAL").is_file()
        or stack.shape != (576, 3072, 3072)
        or (meta["pixel_size_um"], meta["frame_interval_min"]) != (UM, DT)
    ):
        raise ValueError("expected the verified full E1 run and matching calibrated source")
    a.assets.mkdir(parents=True, exist_ok=True)
    a.data.mkdir(parents=True, exist_ok=True)
    nodes = pd.read_parquet(a.full_e1 / "analysis/states_hoct.parquet", columns=STATE_COLS)
    cases = {n: a.bench / f"n{n}_s22" for n in DENSITIES}
    sim_counts = {
        n: len(pd.read_parquet(p / "out/detections.parquet", columns=["frame"])) / FRAMES
        for n, p in cases.items()
    }
    selection = choose_real_windows(nodes, sim_counts)
    records = construction(stack, cases[120], a.assets)
    hist = []
    for n in DENSITIES:
        y, x, start, mean = selection[n]
        real = localized(nodes, y, x, start)
        hist.extend(histogram_rows(distributions(real), "real_measured", n, None, "well_E1", y, x, start))
        for s in STEPS:
            d = a.bench / f"n{n}_s{s}"
            info = json.loads((d / "meta.json").read_text())
            if (
                info["n_frames"] != FRAMES
                or info["size"] != SIZE
                or info["source"] != a.stack.name
                or info["seed"] != 1000 * n + s
            ):
                raise ValueError(f"unexpected archived condition {d}")
            measured = pd.read_parquet(d / "out/analysis/states_hoct.parquet", columns=STATE_COLS)
            truth = pd.read_parquet(d / "truth.parquet")
            hist.extend(histogram_rows(distributions(measured), "sim_measured", n, s, d.name, 0, 0, 0))
            hist.extend(histogram_rows(distributions(truth, True), "sim_truth", n, s, d.name, 0, 0, 0))
            if s == 22:
                records.extend(compare_image(stack, real, measured, d, selection[n], n, a.assets))
    records.extend(link_images(a.bench, a.assets))
    evidence = pd.DataFrame(records)
    evidence["pixel_size_um"] = UM
    evidence["frame_interval_min"] = DT
    evidence["display_min"] = 0
    evidence["display_max"] = 255
    evidence.to_csv(a.data / "sim_evidence_sources.csv", index=False, float_format="%.10g")
    pd.DataFrame(hist).to_csv(a.data / "sim_histograms.csv", index=False, float_format="%.10g")
    if a.verify_replay:
        key = json.loads((cases[120] / "meta.json").read_text())
        with tempfile.TemporaryDirectory() as tmp:
            synth.make_movie(str(a.stack), tmp, 120, 22, FRAMES, SIZE, seed=key["seed"])
            before = tifffile.memmap(cases[120] / "movie.tif", mode="r")
            after = tifffile.memmap(Path(tmp) / "movie.tif", mode="r")
            if not all(np.array_equal(before[i], after[i]) for i in range(FRAMES)):
                raise ValueError("frozen movie differs")
            pd.testing.assert_frame_equal(
                pd.read_parquet(cases[120] / "truth.parquet"), pd.read_parquet(Path(tmp) / "truth.parquet")
            )
        print("n120_s22 replay matched all 48 frames and all truth records.")
    print(
        evidence[["file", "panel", "source", "frame", "crop_y", "crop_x", "crop_size_px"]].to_string(
            index=False
        )
    )


if __name__ == "__main__":
    main()
