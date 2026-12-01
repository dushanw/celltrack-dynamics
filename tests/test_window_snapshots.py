"""Regression coverage for the interim tables of the six-hour window re-runs."""

import importlib.util
import json
from pathlib import Path
import subprocess
import sys

import numpy as np
import pandas as pd
import pytest

REPO = Path(__file__).resolve().parents[1]


def load_script(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_seam_release_keeps_both_windows_and_already_published_wells(tmp_path):
    seams = load_script("publish_window_seams", REPO / "docs/tracking-audit/three-well-rerun/window_seams.py")
    p = tmp_path / "docs/window_link_comparison.csv"
    first = [dict(well="E1", start=432, stop=576, shared=4), dict(well="A6", start=432, stop=576, shared=7)]
    seams.publish_comparisons(p, first)
    seams.publish_comparisons(p, [dict(well="E1", start=144, stop=288, shared=8)])
    seams.publish_comparisons(p, [dict(well="E1", start=432, stop=576, shared=9)])
    q = pd.read_csv(p).set_index(["well", "start"])
    assert q.shared.to_dict() == {("A6", 432): 7, ("E1", 144): 8, ("E1", 432): 9}
    with pytest.raises(ValueError, match="duplicate"):
        seams.publish_comparisons(p, first + [first[0]])


def test_subfield_draws_are_reproducible_and_undefined_ratios_are_omitted(tmp_path, monkeypatch):
    monkeypatch.syspath_prepend(str(REPO / "celltrack/benchmark"))
    import plate_window_subfields as sf

    monkeypatch.setattr(sf, "N_DRAWS", 12)
    case = tmp_path / "well_C3"
    (case / "analysis").mkdir(parents=True)
    (case / "ingest_meta.json").write_text(
        json.dumps(dict(n_frames=12, shape_yx=[100, 100], pixel_size_um=0.5))
    )
    tracks = np.tile(np.arange(100), 12)
    frames = np.repeat(np.arange(12), 100)
    nodes = pd.DataFrame(
        dict(
            frame=frames,
            track_id=tracks,
            x=(tracks % 10) * 10 + 3,
            y=(tracks // 10) * 10 + 4,
            step_px=np.where(frames == 0, np.nan, 2.0),
        )
    )
    table = case / "analysis/states_hoct.parquet"
    nodes.to_parquet(table, index=False)
    first = sf.well_rows(case, sf.well_rng(0, "C3", 144))
    sf.well_rng(0, "A2", 144).random(4000)
    assert first == sf.well_rows(case, sf.well_rng(0, "C3", 144))
    assert all(x["ratio_median"] == x["ratio_p05"] == x["random_ratio_p95"] == 1.0 for x in first)
    assert first and first[0]["n_fields"] == first[0]["n_reference_draws"] == 12
    assert first[0]["median_cells_per_frame_in_field"] > 0 and first[0]["median_steps_per_reference"] > 0
    nodes["step_px"] = 0.0
    nodes.to_parquet(table, index=False)
    assert sf.well_rows(case, sf.well_rng(0, "C3", 144)) == []
    nodes.iloc[:0].to_parquet(table, index=False)
    assert sf.well_rows(case, sf.well_rng(0, "C3", 144)) == []


def test_window_csv_writers_preserve_both_windows(tmp_path, monkeypatch):
    monkeypatch.syspath_prepend(str(REPO / "celltrack/benchmark"))
    from plate_window_report import write_window_rows

    p = tmp_path / "counts.csv"
    code = (
        "import sys;from pathlib import Path;import pandas as pd;"
        "sys.path.insert(0,sys.argv[1]);from plate_window_report import write_window_rows;"
        "write_window_rows(Path(sys.argv[2]),pd.DataFrame([{'well':'A1','window':sys.argv[3],'count':1}]),sys.argv[3],'%.6g')"
    )
    cmds = [
        [sys.executable, "-c", code, str(REPO / "celltrack/benchmark"), str(p), w] for w in ("18-24h", "6-12h")
    ]
    children = [subprocess.Popen(c) for c in cmds]
    assert all(c.wait(timeout=30) == 0 for c in children)
    assert pd.read_csv(p).window.tolist() == ["6-12h", "18-24h"]
    with pytest.raises(ValueError):
        write_window_rows(p, pd.DataFrame([dict(well="C1", window="0-6h")]), "12-18h", "%.6g")
    assert len(pd.read_csv(p)) == 2
