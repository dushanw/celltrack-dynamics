"""Small known-answer cases for defects seen in the MCAM audit."""
import numpy as np
import pandas as pd
import pytest

from celltrack.activity import contrast, mask_turnover
from celltrack.common import Units
from celltrack.graphio import graph_from_detections, node_id
from celltrack.motility import ensemble_msd, per_track_metrics, velocity_autocorrelation
from celltrack.plate import adjacent_steps
from celltrack.states import attach_reverse_evidence
from celltrack.track import stitch_chunks
from celltrack.transition import dwell_times, enumerate_transitions
from celltrack.validate import pair_displacement_excess, reverse_tracks_path


@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("stride", [1, 3])
def test_gap_edges_cross_every_stitch_boundary(tmp_path, reverse, stride):
    frames = np.arange(5, 36, stride)
    d = pd.DataFrame({"frame": frames, "label": 1, "x": frames, "y": 1.0})
    def solve(a, b, k):
        g = graph_from_detections(d[d.frame.between(a, b - 1)])
        g.add_edges_from(zip(list(g)[:-1], list(g)[1:]))
        return g
    g = stitch_chunks(solve, d, 5, 36, 6, 4, tmp_path, keep_by_target=reverse)
    chain = [node_id(f, 1) for f in frames]
    assert set(g.edges) == set(zip(chain, chain[1:]))


def test_repaired_parent_cannot_inherit_support():
    d = pd.DataFrame({"parent_node": [-1, 10, 99], "node_id": [10, 20, 30]})
    e = pd.DataFrame({"u": [10, 20], "v": [20, 30], "bidir": [True, True], "weight_rev": [1., 1.]})
    marked = attach_reverse_evidence(d, e)
    assert marked.bidir.notna().tolist() == [False, True, False]


def test_lag_inside_gap_and_unchecked_links():
    nodes = pd.DataFrame(dict(node_id=[1, 2, 3], parent_node=[-1, 1, 2], frame=[0, 3, 4],
                              state=["slow"]*3, in_cluster=False, lineage_id=1, end_type=["", "", "censored"],
                              edge_conf_in=[np.nan, 1., 1.], bidir=[None, np.nan, True]))
    lag1 = enumerate_transitions(nodes, 1, .5, True)
    assert lag1.src.tolist() == [2] and lag1.high_conf.tolist() == [True]
    lag3 = enumerate_transitions(nodes, 3, .5, True)
    assert lag3.src.tolist() == [1] and lag3.high_conf.tolist() == [False]
    assert not enumerate_transitions(nodes.drop(columns="bidir"), 1, .5, True).high_conf.any()


def test_measured_tracklet_kinematics():
    d = pd.DataFrame(dict(frame=[0, 1, 4, 5, 6], x=[0., 2., 14., 16., 16.], y=[0., 0., 0., 0., 2.],
                          track_id=4, lineage_id=1, edge_conf_in=[np.nan, 1., 1., 1., 1.],
                          in_cluster=False, step_px=[np.nan, 2., 12., 2., 2.], motion="slow"))
    u = Units(2.5, .5)
    r = per_track_metrics(d, u).iloc[0]
    assert (r.n_gap_links, r.n_adjacent_steps, r.total_path_um, r.adjacent_path_um) == (1, 3, 9., 3.)
    assert r.duration_min == 15 and r.mean_speed_um_per_min == pytest.approx(.6)
    assert r.mean_vx_um_per_min == pytest.approx(8/15)
    assert r.mean_vy_um_per_min == pytest.approx(1/15)
    assert adjacent_steps(d.sample(frac=1, random_state=2)).dropna().to_list() == [2., 2., 2.]
    m = ensemble_msd(d, max_lag=3)
    assert m.n_pairs.tolist() == [3, 1, 0]
    np.testing.assert_allclose(m.msd_px2, [4, 8, np.nan], equal_nan=True)
    v = velocity_autocorrelation(d, max_lag=2, min_len=5)
    assert v.n.tolist() == [3, 1, 0] and np.isnan(v.vacf.iloc[2])
    dw = dwell_times(d, u)
    assert dw.frames.tolist() == [2, 3] and dw.censored.all()


def test_zero_support_and_partial_run_names():
    cfg = {"paths": {"tracks_dir": "/example"}}
    assert reverse_tracks_path(cfg, "hoct_f0-56_c10-20-128").name == "hoct_rev_f0-56_c10-20-128_tracks.parquet"
    d = pd.DataFrame(columns=["frame", "x", "y"])
    assert np.isnan(pair_displacement_excess(d, [0])["median_step"])


def test_image_controls_are_normalised():
    a = np.zeros((64,64), dtype=np.uint8)
    a[20:32, 20:32] = 200
    f = contrast(a) > 10
    assert mask_turnover(f, f)["turnover"] == 0
    assert np.isnan(mask_turnover(f, np.zeros_like(f))["turnover"])
    moved = np.roll(f, 6, axis=0)
    value = mask_turnover(f, moved)["turnover"]
    assert value > 0
    assert mask_turnover(np.tile(f, (4,4)), np.tile(moved, (4,4)))["turnover"] == pytest.approx(value)


def test_proximity_requires_the_same_target_on_consecutive_visible_frames():
    from celltrack.proximity import proximity_screen

    masks = np.zeros((6, 32, 32), dtype=np.int32)
    states = []
    for frame in range(6):
        masks[frame, 8:10, 8:10] = 1
        masks[frame, 6:13, 11:17] = 2 if frame in (0, 2, 5) else 3
        for label in np.unique(masks[frame])[1:]:
            states.append((frame, label, label))
    table = pd.DataFrame(states, columns=["frame", "label", "track_id"])
    counts, events = proximity_screen(masks, table, Units(2.5, 1), small_area=5, large_area=20, gap_um=2)
    assert counts["n_eligible_small_tracklets"] == counts["n_small_with_repeated_proximity"] == 1
    assert counts["n_repeated_episodes"] == 1
    repeated = events[events.observations >= 2].iloc[0]
    assert (repeated.large_id, repeated.first_frame, repeated.last_frame, repeated.observed_span_min) == (3, 3, 4, 2.5)


def test_feature_retry_keeps_debris_after_mask_cleanup(tmp_path, monkeypatch):
    import json
    from types import SimpleNamespace
    import zarr
    from celltrack import segment
    from celltrack.common import load_config

    cfg = load_config()
    cfg["paths"] = {k: str(tmp_path / name) for k,name in [
        ("masks_zarr","masks.zarr"), ("flat_zarr","flat.zarr"), ("bubble_mask","bubble.npy"),
        ("detections","detections.parquet"), ("debris","debris.parquet"), ("qc_dir","qc")]}
    cfg["segmentation"].update(min_area_px=6, split_concave=False)
    m = np.zeros((1, 32, 32), dtype=np.uint16)
    m[0, 4:8, 4:8] = 6
    m[0, 20:22, 20:22] = 9
    for name, data in [("masks_zarr",m), ("flat_zarr",m.astype(np.uint8))]:
        z = zarr.open_array(cfg["paths"][name], mode="w", shape=m.shape, dtype=data.dtype, chunks=m.shape)
        z[:] = data
    np.save(cfg["paths"]["bubble_mask"], np.zeros(m.shape[1:], dtype=bool))
    monkeypatch.setattr(segment, "_qc_plots", lambda *args: None)
    # Simulate a process stopping after cleaning the mask but before publishing tables.
    segment._features_one(0, cfg, clean=True)
    args = SimpleNamespace(frames=None, workers=1)
    for _ in range(2):
        segment.cmd_features(args, cfg)
        debris = pd.read_parquet(cfg["paths"]["debris"])
        assert len(debris) == 1 and debris.area.iat[0] == 4
        counts = pd.read_csv(tmp_path/"qc"/"counts_per_frame.csv")
        assert (counts.n_cells.iat[0], counts.n_debris.iat[0]) == (1,1)
        assert json.loads((tmp_path/"masks_cleaned.json").read_text()) == [0]


def test_short_chunks_solve_a_shared_context_once(tmp_path):
    frames = np.arange(3)
    d = pd.DataFrame(dict(frame=frames, label=1, x=0., y=0.))
    calls = []
    def solve(a, b, k):
        calls.append((a,b))
        return graph_from_detections(d)
    stitch_chunks(solve, d, 0, 3, 1, 4, tmp_path, jobs=3)
    assert calls == [(0,3)]


def test_fourier_readout_omits_unsupported_modes_and_respects_interval(tmp_path):
    import tifffile
    from celltrack.trackfree import isf, mass_maps, summarise

    data = np.full((6, 64, 64), 70, dtype=np.uint8)
    data[:, 12:24, 12:24] = 190
    tif = tmp_path / "well_A1_stack.tif"
    tifffile.imwrite(tif, data, photometric="minisblack", metadata={"axes":"TYX"})
    cache = tmp_path/"contrast.npz"
    raw, _ = mass_maps(tif, cache=cache)
    cached, _ = mass_maps(tif, cache=cache)
    np.testing.assert_array_equal(raw, cached)
    blank, _ = mass_maps(tif, thr=200., cache=cache)
    assert raw.any() and not blank.any()
    _, g, _ = isf(blank, lags=(1,))
    assert np.isnan(g).all()
    tab = pd.DataFrame(dict(window="all", coverage=.1, lag_frames=[1,4,12],
                            msd_um2=[2.,8.,24.], median_step_um=[1.,2.,4.], loss=0., w_immobile=.1, g_ref=.3))
    r = summarise(tab, .5).iloc[0]
    assert r.tf_median_step_um_min==2 and r["tf_msd_0p5min_um2"]==2 and r["tf_msd_6min_um2"]==24


def test_movie_trails_end_at_missing_frames_and_track_boundaries():
    from celltrack.view import adjacent_trail_segments

    d = pd.DataFrame(dict(track_id=[4,2,2,4,2], frame=[0,4,0,1,1],
                          x=[10.,99.,0.,11.,2.], y=[8.,2.,0.,8.,0.]))
    np.testing.assert_array_equal(adjacent_trail_segments(d),
                                  [[[0.,0.],[2.,0.]], [[10.,8.],[11.,8.]]])
    assert adjacent_trail_segments(d.iloc[:0]).shape == (0,2,2)


def test_qc_movie_keeps_empty_observed_frames(tmp_path):
    from types import SimpleNamespace
    from imageio_ffmpeg import count_frames_and_secs
    import zarr
    from celltrack.view import cmd_movie

    flat_path = tmp_path / "flat.zarr"
    flat = zarr.open_array(flat_path, mode="w", shape=(3,32,32), chunks=(1,32,32), dtype="uint8")
    flat[:] = 64
    # One detection elsewhere in the movie; the entire requested crop is empty.
    d = pd.DataFrame(dict(frame=[0],node_id=[1],track_id=[1],x=[40.],y=[40.],state=["slow"]))
    d.to_parquet(tmp_path/"states_hoct.parquet", index=False)
    cfg = {"paths":{"flat_zarr":str(flat_path),"analysis_dir":str(tmp_path),"qc_dir":str(tmp_path)},
           "acquisition":{"frame_interval_min":2.5}}
    args = SimpleNamespace(name="hoct",start=0,stop=3,crop=(0,0,32),fps=6,fraction=1.,seed=0)
    cmd_movie(args, cfg)
    assert count_frames_and_secs(str(next((tmp_path/"movies").glob("*.mp4"))))[0] == 3
