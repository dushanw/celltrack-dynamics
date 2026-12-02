"""Score the pipeline's output on semi-synthetic movies against the known identities.

For every condition folder made by run_benchmark.py (movie.tif, truth.parquet, out/analysis/states_hoct.parquet):

  detections   one-to-one matching of detected centroids to true centroids within 12 px, per frame
  links        a one-frame link is correct when both ends are matched to the SAME true cell; a link with an
               unmatched end (false detection, merged cells) counts as wrong. Precision is over predicted links
               whose two detected ends lie inside the margin; recall is over true consecutive positions whose two
               true centroids lie inside it
  support      precision of links the reversed pass agrees with, disagrees with, or could not test, and of the
               pipeline's own "supported step" (reverse agreement, linker weight >= 0.5, adjacent within-track step)
  speed        median one-frame step from tracks (all links, supported links only) against the true median;
               squared displacement over 4 frames along tracks against truth (do long lags survive?)
  raw image    image turnover and the Fourier median step computed from the same pixels, against truth

Objects closer than 24 px to the field edge are ignored on both sides (partial cells).

Usage:  python celltrack/benchmark/score.py outputs/benchmark [--out docs/benchmark]
Writes: benchmark_summary.csv (one row per condition and code version) and benchmark_links.csv (per link class).
All numbers are conditional on this rendering of the movies and on the 12 px matching tolerance.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment
from scipy.spatial.distance import cdist

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
EDGE, R_MATCH = 24, 12.0


def match_frames(nodes: pd.DataFrame, truth: pd.DataFrame) -> pd.Series:
    """node_id -> truth_id (or -1) by optimal one-to-one assignment within R_MATCH px, frame by frame."""
    out = {}
    tg = {f: g for f, g in truth.groupby("frame")}
    for f, g in nodes.groupby("frame"):
        t = tg.get(f)
        ids = g.node_id.to_numpy()
        res = np.full(len(g), -1)
        if t is not None and len(t) and len(g):
            d = cdist(g[["x", "y"]].to_numpy(), t[["x", "y"]].to_numpy())
            r, c = linear_sum_assignment(np.where(d <= R_MATCH, d, 1e6))
            ok = d[r, c] <= R_MATCH
            res[r[ok]] = t.truth_id.to_numpy()[c[ok]]
        out.update(zip(ids, res))
    return pd.Series(out)


def lag_sq_disp(df: pd.DataFrame, key: str, lag: int) -> np.ndarray:
    """Squared displacement over `lag` frames for rows sharing `key` (track or true cell)."""
    a = df[[key, "frame", "x", "y"]]
    b = a.assign(frame=a.frame - lag)
    m = a.merge(b, on=[key, "frame"], suffixes=("", "_later"))
    return ((m.x_later - m.x) ** 2 + (m.y_later - m.y) ** 2).to_numpy()


def score(d: Path, analysis: str = "analysis", hc_prob: float = 0.5) -> tuple[dict, list[dict]]:
    meta = json.load(open(d / "meta.json"))
    size = meta["size"]
    truth = pd.read_parquet(d / "truth.parquet")
    nodes = pd.read_parquet(d / "out" / analysis / "states_hoct.parquet")
    inner = lambda df: (df.x >= EDGE) & (df.x < size - EDGE) & (df.y >= EDGE) & (df.y < size - EDGE)  # noqa: E731
    nodes["tid"] = nodes.node_id.map(match_frames(nodes, truth)).astype(int)
    nodes["inner"] = inner(nodes)
    truth["inner"] = inner(truth)

    # ---- detections
    ti, ni = truth[truth.inner], nodes[nodes.inner]
    matched_truth = set(zip(nodes.frame[nodes.tid >= 0], nodes.tid[nodes.tid >= 0]))
    recall = np.mean([(f, t) in matched_truth for f, t in zip(ti.frame, ti.truth_id)])
    precision = float((ni.tid >= 0).mean())

    # ---- one-frame links (precision: over predicted links whose two DETECTED ends lie inside the margin)
    par = nodes.set_index("node_id")[["tid", "inner", "frame"]]
    L = nodes[nodes.parent_node != -1].copy()
    L["ptid"] = par.tid.reindex(L.parent_node.to_numpy()).to_numpy()
    L["pinner"] = par.inner.reindex(L.parent_node.to_numpy()).to_numpy()
    L["dt"] = L.frame.to_numpy() - par.frame.reindex(L.parent_node.to_numpy()).to_numpy()
    L1 = L[L.dt == 1]
    L = L1[L1.inner & L1.pinner].copy()
    L["both"] = (L.tid >= 0) & (L.ptid >= 0)
    L["correct"] = L.both & (L.tid == L.ptid)
    rev = L.bidir if "bidir" in L else pd.Series(np.nan, index=L.index)
    L["reverse"] = np.where(pd.isna(rev), "untested", np.where(rev.astype(float) > 0.5, "agrees", "disagrees"))
    # the pipeline's own "supported step": reverse agreement AND linker weight >= cut-off AND a within-track adjacent step
    within = L.step_px.notna() if "step_px" in L else pd.Series(True, index=L.index)
    L["supported"] = (L.reverse == "agrees") & (L.edge_conf_in >= hc_prob) & within
    # ---- recall: over true consecutive positions of a cell whose two TRUE centroids lie inside the margin
    t2 = truth.merge(truth.assign(frame=truth.frame + 1), on=["truth_id", "frame"], suffixes=("", "_prev"))
    t2 = t2[t2.inner & t2.inner_prev]
    eligible = set(zip(t2.frame, t2.truth_id))
    linked_right = L1[(L1.tid >= 0) & (L1.tid == L1.ptid)]
    n_recalled = sum((f, t) in eligible for f, t in zip(linked_right.frame, linked_right.tid))
    link_recall = float(n_recalled / max(1, len(eligible)))

    rows = []
    for cls, g in list(L.groupby("reverse")) + [("supported_step", L[L.supported])]:
        rows.append(dict(condition=d.name, link_class=cls, n_links=len(g), fraction_of_links=len(g) / max(1, len(L)),
                         precision_strict=float(g.correct.mean()) if len(g) else np.nan,
                         precision_matched=float(g.correct[g.both].mean()) if g.both.any() else np.nan))

    # ---- speeds against truth (true steps: the same eligible pairs as the recall denominator)
    true_steps = pd.Series(np.hypot(t2.x - t2.x_prev, t2.y - t2.y_prev))
    step = L.step_px if "step_px" in L else pd.Series(np.nan, index=L.index)
    msd4_true_all = lag_sq_disp(truth[truth.inner], "truth_id", 4)
    tr = nodes[nodes.inner]
    msd4_trk = lag_sq_disp(tr, "track_id", 4)
    lifetimes = truth.groupby("truth_id").size()
    agree, dis = L.reverse == "agrees", L.reverse == "disagrees"
    from scipy.spatial import cKDTree
    nn = np.concatenate([cKDTree(g[["x", "y"]].to_numpy()).query(g[["x", "y"]].to_numpy(), 2)[0][:, 1]
                         for _, g in truth.groupby("frame") if len(g) > 1])
    nn_median = float(np.median(nn))                      # median over cells, as the plate tables define it
    summary = dict(
        condition=d.name, n_cells_nominal=meta["n_cells_nominal"], cells_per_frame=meta["cells_per_frame"],
        true_median_step_px=float(true_steps.median()), median_nn_dist_px=nn_median,
        step_over_spacing=float(true_steps.median() / nn_median),
        det_recall=float(recall), det_precision=precision,
        n_links=len(L), n_true_pairs=len(eligible),
        link_precision_strict=float(L.correct.mean()), link_precision_matched=float(L.correct[L.both].mean()),
        link_recall=link_recall,
        supported_fraction=float(L.supported.mean()),
        precision_supported=float(L.correct[L.supported].mean()) if L.supported.any() else np.nan,
        precision_unsupported=float(L.correct[dis].mean()) if dis.any() else np.nan,
        reverse_agree_fraction=float(agree.mean()),
        precision_reverse_agrees=float(L.correct[agree].mean()) if agree.any() else np.nan,
        untested_fraction=float((L.reverse == "untested").mean()),
        tracked_median_step_ratio=float(step.median() / true_steps.median()),
        supported_median_step_ratio=float(step[L.supported].median() / true_steps.median()) if L.supported.any() else np.nan,
        correct_links_median_step_ratio=float(step[L.correct].median() / true_steps.median()),
        msd4_ratio=float(np.mean(msd4_trk) / np.mean(msd4_true_all)) if len(msd4_trk) else np.nan,
        n_pairs_lag4_tracked_over_true=float(len(msd4_trk) / max(1, len(msd4_true_all))),
        median_track_frames=float(nodes.groupby("track_id").size().median()), median_true_frames=float(lifetimes.median()),
    )

    # ---- raw-image readouts on the same pixels
    import tifffile
    from celltrack import activity, trackfree

    mov = tifffile.imread(d / "movie.tif")
    to = [activity.mask_turnover(activity.contrast(mov[t]) > 10, activity.contrast(mov[t + 1]) > 10) for t in range(len(mov) - 1)]
    summary["turnover"] = float(np.nanmean([x["turnover"] if isinstance(x, dict) else x for x in to]))
    mass, stats = trackfree.mass_maps(str(d / "movie.tif"))
    tab, _ = trackfree.analyse(mass, stats, 0.5 * 8, 2.5, lags=(1,), windows={"all": (0, 1e9)})
    summary["fourier_median_step_ratio"] = float(tab.median_step_um.iloc[0] / 0.5 / true_steps.median()) if len(tab) else np.nan
    return summary, rows


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("bench_dir")
    ap.add_argument("--out", default=str(ROOT / "docs/benchmark"))
    args = ap.parse_args(argv)
    summ, links = [], []
    for d in sorted(Path(args.bench_dir).iterdir()):
        for code, sub in (("current", "analysis"), ("october", "analysis_old")):
            if (d / "out" / sub / "states_hoct.parquet").exists():
                s, r = score(d, sub)
                summ.append(dict(code=code, **s)); links += [dict(code=code, **x) for x in r]
    out = Path(args.out); out.mkdir(parents=True, exist_ok=True)
    S = pd.DataFrame(summ).sort_values(["code", "n_cells_nominal", "true_median_step_px"])
    S.to_csv(out / "benchmark_summary.csv", index=False)
    pd.DataFrame(links).to_csv(out / "benchmark_links.csv", index=False)
    with pd.option_context("display.width", 250, "display.max_columns", 40):
        print(S.drop(columns=["n_cells_nominal", "n_links", "n_true_pairs"]).round(3).T.to_string())


if __name__ == "__main__":
    main()
