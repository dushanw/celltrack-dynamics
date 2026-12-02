"""The known-answer benchmark's own machinery: scripted motion and the matching used for scoring."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

from celltrack.synth import MARGIN, simulate_tracks

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "celltrack" / "benchmark"))
from score import lag_sq_disp, match_frames  # noqa: E402


def test_scripted_cells_keep_their_distance_and_change_identity_only_when_they_wrap():
    size, d_min = 256, 24.0
    traj, ids, _ = simulate_tracks(30, 20, size, step_median_px=10, rng=np.random.default_rng(3))
    L = size + 2 * MARGIN
    assert traj.shape == ids.shape + (2,) and (traj >= 0).all() and (traj < L).all()
    for t in range(len(traj)):                               # soft repulsion: touching, never stacked
        nearest = cKDTree(traj[t], boxsize=L).query(traj[t], 2)[0][:, 1]
        assert nearest.min() > 0.6 * d_min
    same = ids[1:] == ids[:-1]
    jump = np.abs(traj[1:] - traj[:-1]).max(-1)
    assert (jump[same] < L / 2).all()                        # an unchanged identity never crosses the arena edge
    assert (jump[~same] > L / 2).all()                       # a new identity appears exactly on a wrap


def test_matching_is_one_to_one_within_the_tolerance():
    truth = pd.DataFrame(dict(frame=[0, 0, 0], truth_id=[7, 8, 9], x=[10.0, 50.0, 90.0], y=[10.0, 10.0, 10.0]))
    nodes = pd.DataFrame(dict(frame=[0, 0, 0], node_id=[1, 2, 3], x=[12.0, 49.0, 140.0], y=[11.0, 10.0, 10.0]))
    m = match_frames(nodes, truth)
    assert m[1] == 7 and m[2] == 8 and m[3] == -1            # the third detection is 50 px from any true cell


def test_lagged_displacement_uses_only_rows_present_at_both_times():
    d = pd.DataFrame(dict(track_id=[1, 1, 1, 2], frame=[0, 2, 4, 0], x=[0.0, 3.0, 6.0, 5.0], y=[0.0, 4.0, 8.0, 5.0]))
    assert sorted(lag_sq_disp(d, "track_id", 2)) == [25.0, 25.0]
    assert list(lag_sq_disp(d, "track_id", 4)) == [100.0]
