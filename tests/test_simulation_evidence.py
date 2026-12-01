"""Checks on units, scope and the source-pixel provenance of the evidence panels."""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "celltrack/benchmark"))
import make_sim_evidence as evidence


def test_sim_histograms_keep_overflow_and_separate_measurable_units():
    rows = evidence.histogram_rows(
        {"nearest_neighbour": np.array([0, 5, 80, 101.0])}, "sim_truth", 120, 22, "example", 0, 0, 0
    )
    assert sum(r["count"] for r in rows) == 4 and sum(r["fraction"] for r in rows) == pytest.approx(1)
    assert rows[-1]["bin_high"] is None and rows[-1]["count"] == 2
    assert all(r["unit"] == "µm" and r["n_total"] == 4 for r in rows)


def test_truth_steps_require_both_interior_endpoints_but_nn_keeps_border_neighbours():
    truth = pd.DataFrame(
        dict(frame=[0, 0, 1, 1, 3], truth_id=[1, 2, 1, 2, 2], x=[20, 26, 30, 28, 30], y=[100] * 5)
    )
    values = evidence.distributions(truth, known=True)
    # Only ID 2 at frames 0 and 1 has a valid adjacent, interior step (2 px).
    assert values["one_frame_step"].tolist() == [1.0]
    # At time 0 ID 2's nearest neighbour lies in the guard band (6 px).
    assert sorted(values["nearest_neighbour"]) == [1.0, 1.0, 3.0]
    assert "cell_area" not in values


def test_donor_recovery_requires_the_original_pixels():
    rng = np.random.default_rng(73)
    frame = rng.integers(0, 256, (128, 128), dtype=np.uint8)
    stack = np.zeros((72, 128, 128), dtype=np.uint8)
    stack[6] = frame
    med = float(np.median(frame[::4, ::4]))
    alpha = np.ones((64, 64), dtype=np.float32)
    dev = (frame[21:85, 31:95].astype(np.float32) - med) * alpha
    assert evidence.source_of_patch(stack, dev, alpha) == (6, 53, 63, med)
