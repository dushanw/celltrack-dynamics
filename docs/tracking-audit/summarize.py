"""Summarise raw-image turnover against the archived plate table, one well at a time."""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

HERE = Path(__file__).resolve().parent
ARCHIVE = HERE.parent / "plate-analysis"


def main():
    a = pd.read_csv(HERE / "activity_pairs.csv")
    archive = pd.read_csv(ARCHIVE / "well_summary.csv")
    tiers = pd.read_csv(ARCHIVE / "well_qc_tiers.csv")
    tiers["well"] = "well_" + tiers.well
    a["window"] = a.hours.floordiv(6).map({0: "0-6h", 1: "6-12h", 2: "12-18h", 3: "18-24h"})
    a = pd.concat([a, a.assign(window="all")], ignore_index=True)
    windowed = a.groupby(["well", "window", "contrast_threshold"]).agg(
        turnover=("turnover", "median"), pairs_assessed=("turnover", "count"),
        foreground_fraction=("foreground_from", "median")).reset_index()
    main = windowed[windowed.contrast_threshold == 10].copy()
    for t in [6, 15]:
        alt = windowed[windowed.contrast_threshold == t][["well", "window", "turnover"]]
        main = main.merge(alt.rename(columns={"turnover": f"turnover_threshold_{t}"}), on=["well", "window"],
                          validate="one_to_one")
    cols = ["well", "window", "density", "condition", "replicate", "cells_per_mm2", "median_step_um_min"]
    main = main.merge(archive[cols], on=["well", "window"], validate="one_to_one")
    main = main.rename(columns={"median_step_um_min": "archived_step_um_min", "cells_per_mm2": "archived_cells_per_mm2"})
    main = main.merge(tiers[["well", "tier"]], on="well", validate="many_to_one").sort_values(["well", "window"])
    main.to_csv(HERE / "well_activity.csv", index=False, float_format="%.6g")
    rows = []
    for window, g in main.groupby("window"):
        for name, d in [("all wells", g), ("published A/B tiers", g[g.tier != "C"])]:
            rows.append(dict(window=window, wells=name, n=len(d),
                             turnover_vs_archived_step=spearmanr(d.turnover, d.archived_step_um_min).statistic,
                             turnover_vs_archived_density=spearmanr(d.turnover, d.archived_cells_per_mm2).statistic,
                             threshold_10_vs_6=spearmanr(d.turnover, d.turnover_threshold_6).statistic,
                             threshold_10_vs_15=spearmanr(d.turnover, d.turnover_threshold_15).statistic))
    pd.DataFrame(rows).to_csv(HERE / "rank_checks.csv", index=False, float_format="%.6g")
    matched = main[(main.window == "6-12h") & main.well.str.match(r"well_[C-H][1-6]")].copy()
    matched["row"] = matched.well.str[-2]
    controls = matched.loc[matched.condition == "No coating", ["row", "well", "turnover", "archived_step_um_min"]]
    matched = matched[matched.condition != "No coating"].merge(controls, on="row", suffixes=("", "_control"))
    for metric in ["turnover", "archived_step_um_min"]:
        matched[f"{metric}_difference"] = matched[metric] - matched[f"{metric}_control"]
    matched[["row", "density", "condition", "well", "well_control", "turnover_difference",
             "archived_step_um_min_difference"]].to_csv(HERE / "matched_wells.csv", index=False, float_format="%.6g")


if __name__ == "__main__":
    main()
