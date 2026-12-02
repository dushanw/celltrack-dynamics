"""Score every per-well metric against the plate design (no ground truth needed).

The plate is its own validator:
  replicate agreement   two wells per condition should give the same number            -> ICC, median % difference
  density invariance    the same coating at 5k / 10k / 20k cells should give the same  -> eta^2 of density, 20k/5k ratio
                        number if the metric describes "movement per cell"
  sensitivity           wells that visibly differ (adhesive Cell-Tak / Retronectin vs   -> AUC over well pairs
                        uncoated) must be separated
  tracker dependence    among wells with no expected effect, the metric must not follow -> Spearman rho with the
                        the tracking-quality proxy                                         time-reversal agreement

Usage:  python celltrack/benchmark/metric_scorecard.py [--window all] [--out docs/benchmark]
        python celltrack/benchmark/metric_scorecard.py --window 6-12h --quality bidir_fraction          (archived run, hours 6-12)
        python celltrack/benchmark/metric_scorecard.py --window 6-12h --quality bidir_fraction_full \
            --summary outputs/plate-window/plate/well_summary.csv --summary-window all --tag corrected
Inputs: docs/plate-analysis/well_summary.csv (archived tracked metrics) or --summary (a rerun; --summary-window names the
        row of that table that covers --window), docs/tracking-audit/well_activity.csv (raw-image turnover),
        docs/benchmark/trackfree_metrics.csv (Fourier displacement statistics).
--quality names the reverse-agreement column used as the tracking-quality proxy. The default is the whole-movie value
even when a window is selected; pass the column that covers the same frames as the metrics when one exists.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]

METRICS = {  # column -> (label, family)
    "median_step_um_min": ("Median step speed (tracked)", "tracked"),
    "mean_step_um_min": ("Mean step speed (tracked)", "tracked"),
    "p90_step_um_min": ("90th-percentile step speed (tracked)", "tracked"),
    "frac_stationary": ("Fraction stationary (tracked)", "tracked"),
    "frac_fast": ("Fraction fast (tracked)", "tracked"),
    "msd_10min_um2": ("MSD at 10 min (tracked)", "tracked"),
    "msd_30min_um2": ("MSD at 30 min (tracked)", "tracked"),
    "D_um2_per_min": ("Diffusion coefficient (tracked)", "tracked"),
    "msd_alpha": ("MSD exponent alpha (tracked)", "tracked"),
    "persistence_time_min": ("Persistence time (tracked)", "tracked"),
    "median_straightness": ("Track straightness (tracked)", "tracked"),
    "median_dir_persistence": ("Directional persistence (tracked)", "tracked"),
    "cluster_fraction": ("Fraction of cells in clusters", "segmentation"),
    "median_area_um2": ("Median cell area", "segmentation"),
    "division_rate_per_1000cells_h": ("Division rate", "events"),
    "count_fold_change": ("Cell-count fold change", "events"),
    "turnover": ("Foreground turnover (raw image)", "tracking-free"),
    "tf_median_step_um_min": ("Median step speed (Fourier, raw image)", "tracking-free"),
    "tf_msd_10min_um2": ("MSD at 10 min (Fourier, raw image)", "tracking-free"),
    "tf_g_cellscale_30min": ("Pattern retained after 30 min (Fourier)", "tracking-free"),
    "trackfree_pair_excess_step_um_min": ("Pair-excess step (archived, detections)", "tracking-free"),
}
ADHESIVE = ("Cell-Tak", "Retronectin")
NULL_CONDITIONS = ("No coating", "Collagen", "anti-CD3", "2DG", "TWS119", "Metformin", "2HC")


def load(window: str, summary: str | None = None, summary_window: str | None = None,
         quality: str = "bidir_fraction_full") -> pd.DataFrame:
    d = pd.read_csv(summary or ROOT / "docs/plate-analysis/well_summary.csv")
    whole = d[d.window == "all"].set_index("well")
    d = d[d.window == (summary_window or window)].copy()
    for c in ("bidir_fraction_full", "trackfree_pair_excess_step_um_min", "count_fold_change"):  # whole-movie only
        d[c] = d.well.map(whole[c])
    d["tracking_quality"] = d[quality]
    d["w"] = d.well.str.replace("well_", "")
    act = ROOT / "docs/tracking-audit/well_activity.csv"
    if act.exists():
        a = pd.read_csv(act)
        a = a[(a.window == window) & (a.contrast_threshold == 10)]
        d = d.merge(a[["well", "turnover"]], on="well", how="left")
    tf = ROOT / "docs/benchmark/trackfree_metrics.csv"
    if tf.exists():
        t = pd.read_csv(tf)
        t = t[t.window == window].rename(columns={"well": "w"})
        d = d.merge(t[["w"] + [c for c in t.columns if c.startswith("tf_")]], on="w", how="left")
    return d


def icc_1_1(pairs: np.ndarray) -> float:
    """One-way random-effects ICC for k = 2 replicates per condition; rows = conditions."""
    pairs = pairs[np.isfinite(pairs).all(1)]
    n, k = pairs.shape
    if n < 3:
        return np.nan
    grand = pairs.mean()
    msb = k * ((pairs.mean(1) - grand) ** 2).sum() / (n - 1)
    msw = ((pairs - pairs.mean(1, keepdims=True)) ** 2).sum() / (n * (k - 1))
    return float((msb - msw) / (msb + (k - 1) * msw)) if (msb + msw) > 0 else np.nan


def score(d: pd.DataFrame, col: str, exclude_pdl: bool = True) -> dict:
    x = d[["w", "group", "condition", "density", "replicate", "tracking_quality", col]].dropna(subset=[col]).copy()
    out = dict(metric=col, n_wells=len(x))
    # --- replicate agreement over all conditions
    piv = x.pivot_table(index=["group", "condition", "density"], columns="replicate", values=col)
    out["icc_replicates"] = icc_1_1(piv.to_numpy())
    out["median_rep_diff_pct"] = float((100 * (piv[1] - piv[2]).abs() / piv.mean(axis=1).abs().clip(lower=1e-12)).median())
    # --- density invariance in the coating block (two-way additive model, type-I SS is exact for a balanced design)
    c = x[x.group == "coating"]
    if exclude_pdl:
        c = c[c.condition != "PDL"]
    y = c[col].to_numpy(float)
    sst = ((y - y.mean()) ** 2).sum()
    ss_c = sum(len(g) * (g[col].mean() - y.mean()) ** 2 for _, g in c.groupby("condition"))
    ss_d = sum(len(g) * (g[col].mean() - y.mean()) ** 2 for _, g in c.groupby("density"))
    out["eta2_coating"] = float(ss_c / sst) if sst > 0 else np.nan
    out["eta2_density"] = float(ss_d / sst) if sst > 0 else np.nan
    m = c.groupby(["condition", "density"])[col].mean().unstack()
    r = (m[20000] / m[5000]).replace([np.inf, -np.inf], np.nan).dropna()
    out["ratio_20k_over_5k_median"] = float(r.median())
    out["ratio_20k_over_5k_uncoated"] = float(r.get("No coating", np.nan))
    # --- sensitivity: adhesive coatings vs uncoated, all densities
    a = x[x.condition.isin(ADHESIVE)][col].to_numpy()
    b = x[(x.condition == "No coating")][col].to_numpy()
    if len(a) and len(b):
        gt = (a[:, None] > b[None, :]).mean() + 0.5 * (a[:, None] == b[None, :]).mean()
        out["auc_adhesive_vs_uncoated"] = float(max(gt, 1 - gt))
        out["ratio_adhesive_over_uncoated"] = float(np.mean(a) / np.mean(b)) if np.mean(b) != 0 else np.nan
    rap = x[x.condition == "Rapamycin"][col].mean()
    ctl = x[(x.condition == "No coating") & (x.density == 10000)][col].mean()
    out["ratio_rapamycin_over_control"] = float(rap / ctl) if ctl else np.nan
    # --- dependence on the tracking-quality proxy among wells with no expected effect
    nul = x[x.condition.isin(NULL_CONDITIONS)].dropna(subset=["tracking_quality"])
    out["rho_with_tracking_quality"] = float(nul[col].rank().corr(nul.tracking_quality.rank())) if len(nul) > 5 else np.nan
    return out


def verdict(r: pd.Series) -> str:
    if r.family == "events":
        return "do not use"
    if r.family == "tracked" and abs(r.rho_with_tracking_quality) >= 0.8:
        return "do not use (follows tracking quality)"
    reproducible = r.icc_replicates >= 0.9
    sensitive = r.auc_adhesive_vs_uncoated >= 0.95
    density_free = (r.eta2_density <= 0.05) and (abs(np.log2(r.ratio_20k_over_5k_uncoated)) <= np.log2(1.2))
    if reproducible and sensitive and density_free:
        return "use"
    if reproducible and sensitive:
        return "use within one seeding density"
    if reproducible:
        return "reproducible but insensitive to adhesion"
    return "do not use"


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--window", default="all")
    ap.add_argument("--out", default=str(ROOT / "docs/benchmark"))
    ap.add_argument("--summary", default=None, help="well_summary.csv of a rerun (default: the archived plate table)")
    ap.add_argument("--summary-window", default=None, help="window name in --summary that covers --window")
    ap.add_argument("--quality", default="bidir_fraction_full", help="reverse-agreement column used as tracking-quality proxy")
    ap.add_argument("--tag", default="", help="suffix of the output file name")
    ap.add_argument("--include-pdl", action="store_true", help="keep PDL wells in the density model (the archived run lost most PDL cells)")
    args = ap.parse_args(argv)
    d = load(args.window, args.summary, args.summary_window, args.quality)
    rows = []
    for col, (label, fam) in METRICS.items():
        if col in d and d[col].notna().sum() >= 40:
            rows.append(dict(label=label, family=fam, **score(d, col, exclude_pdl=not args.include_pdl)))
    s = pd.DataFrame(rows)
    s["verdict"] = s.apply(verdict, axis=1)
    out = Path(args.out); out.mkdir(parents=True, exist_ok=True)
    name = "metric_scorecard" + ("" if args.window == "all" else f"_{args.window}") + (f"_{args.tag}" if args.tag else "") + ".csv"
    s.to_csv(out / name, index=False)
    with pd.option_context("display.width", 260, "display.max_columns", 30, "display.max_colwidth", 44):
        print(s.drop(columns=["metric", "family", "n_wells"]).round(2).to_string(index=False))


if __name__ == "__main__":
    main()
