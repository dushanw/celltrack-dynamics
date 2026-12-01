"""Sparse-window regressions from the standard C5 and D5 plate fields."""
import json

import geff
import numpy as np
import pandas as pd
import pytest
import yaml
import zarr

from celltrack import track
from celltrack.graphio import graph_from_detections, graph_from_geff, graph_to_tables, load_tracks, node_id


def detections(frames):
    return pd.DataFrame({
        "frame": pd.Series(frames, dtype="int64"),
        "label": pd.Series(np.ones(len(frames)), dtype="int64"),
        "y": pd.Series(np.full(len(frames), 3.0), dtype="float64"),
        "x": pd.Series(np.full(len(frames), 4.0), dtype="float64"),
    })


def test_subsampled_single_frame_keeps_its_global_id_without_loading_images(tmp_path):
    class Planes:
        def __len__(self):
            return 2

        def __array__(self, *args, **kwargs):
            pytest.fail("a sequence with no possible edge was materialized")

    det = detections([5, 7, 8])
    graph = track.run_hoct(Planes(), Planes(), det, 5, {}, tmp_path/"work", "cpu", frames=[6, 5])
    assert list(graph) == [node_id(5, 1)]
    assert graph.nodes[node_id(5, 1)]["coords"] == (3.0, 4.0)
    assert graph.number_of_edges() == 0 and not (tmp_path/"work").exists()


@pytest.mark.parametrize("by_target", [False, True])
def test_empty_and_isolated_windows_leave_neighbors_linkable_on_resume(tmp_path, by_target):
    det = detections([0, 1, 10, 18, 19])
    calls = []

    def solve(a, b, k):
        local = det[det.frame.between(a, b - 1)]
        graph = graph_from_detections(local)
        assert local.frame.nunique() >= 2
        calls.append((a, b))
        for f in local.frame:
            u, v = node_id(f, 1), node_id(f + 1, 1)
            if v in graph:
                graph.add_edge(u, v, weight=0.8)
        return graph

    def run():
        return track.stitch_chunks(solve, det, 0, 20, 3, 1, cache_dir=tmp_path,
                                   keep_by_target=by_target, jobs=2)

    g = run()
    assert sorted(calls) == [(0, 4), (17, 20)]
    assert set(g.edges) == {(node_id(0, 1), node_id(1, 1)), (node_id(18, 1), node_id(19, 1))}
    assert g.degree(node_id(10, 1)) == 0
    calls.clear()
    assert set(run().edges) == set(g.edges) and not calls
    det = detections([0, 1, 5, 6, 10, 18, 19])
    assert (node_id(5, 1), node_id(6, 1)) in run().edges
    assert sorted(calls) == [(2, 7), (5, 10)]


@pytest.mark.parametrize(("chunk","reverse"), [(0, False), (0, True), (3, False), (3, True)])
def test_empty_hoct_cli_writes_numeric_parquet_and_readable_geff(tmp_path, monkeypatch, chunk, reverse):
    cfg = {"paths": {"flat_zarr": "flat.zarr", "masks_zarr": "masks.zarr",
                     "detections": "detections.parquet", "tracks_dir": "tracks"},
           "tracking": {"trackastra": {"mode": "ilp_nodiv"}}, "acquisition": {"n_frames": 6}}
    path = tmp_path/"config.yaml"
    path.write_text(yaml.safe_dump(cfg))
    for name, dtype in [("flat", "uint8"), ("masks", "uint16")]:
        zarr.open_array(tmp_path/f"{name}.zarr", mode="w", shape=(6, 8, 8), chunks=(1, 8, 8), dtype=dtype)
    (tmp_path/"masks_done.json").write_text(json.dumps(list(range(6))))
    detections([]).to_parquet(tmp_path/"detections.parquet", index=False)
    def unexpected(*args, **kwargs):
        pytest.fail("the external HOCT process ran on an empty input")
    monkeypatch.setattr(track.subprocess, "run", unexpected)

    track.main(["hoct", "--config", str(path), "--device", "cpu", "--chunk", str(chunk),
                *(["--reverse"] if reverse else [])])
    out = tmp_path/"tracks"
    name = "hoct_rev" if reverse else "hoct"
    tracks, lineages = load_tracks(out, name)
    one = detections([1])
    ref_tracks, ref_lineages = graph_to_tables(graph_from_detections(one))
    for empty, reference in [(tracks, ref_tracks), (lineages, ref_lineages)]:
        assert empty.empty
        pd.testing.assert_series_equal(empty.dtypes, reference.dtypes)
    summary = json.loads((out/f"{name}_summary.json").read_text())
    assert summary["nodes"] == summary["edges"] == summary["track_starts"] == summary["track_ends"] == 0
    assert summary["status"] == "no_detections" and summary["linked_fraction"] is None
    assert (summary["start"], summary["stop"]) == (0, 6)
    empty_graph, _ = geff.read(str(out/f"{name}.geff"))
    assert len(empty_graph) == 0
    # External tools can also return a graph with no nodes after filtering.
    # Its unlinked input detections still belong in the canonical graph.
    assert list(graph_from_geff(out/f"{name}.geff", one)) == [node_id(1, 1)]


def test_pipeline_stops_before_undefined_measurements_on_an_empty_primary_graph(tmp_path, monkeypatch):
    from celltrack import pipeline
    from celltrack.graphio import save_tracks

    cfg = {"paths": {"masks_zarr": "masks.zarr", "tracks_dir": "tracks"},
           "acquisition": {"n_frames": 3}, "tracking": {"primary": "hoct"}}
    path = tmp_path/"config.yaml"
    path.write_text(yaml.safe_dump(cfg))
    (tmp_path/"masks_done.json").write_text("[0, 1, 2]")
    save_tracks(graph_from_detections(detections([])), tmp_path/"tracks", "hoct", write_geff=False)
    def unexpected(*args, **kwargs):
        pytest.fail("an unmeasurable downstream stage was dispatched")
    monkeypatch.setattr(pipeline, "run", unexpected)
    pipeline.main(["--config", str(path), "--skip", "features", "track"])


def test_no_detection_field_reports_measured_zeros_and_missing_speed(tmp_path):
    from importlib.util import module_from_spec, spec_from_file_location
    from pathlib import Path
    from celltrack.graphio import save_tracks

    script = Path(__file__).resolve().parents[1]/"docs/tracking-audit/three-well-rerun/run_fields.py"
    spec = spec_from_file_location("empty_field_report", script)
    runner = module_from_spec(spec)
    spec.loader.exec_module(runner)
    (tmp_path/"masks_done.json").write_text(json.dumps(list(range(len(runner.FRAMES)))))
    d = detections([])
    d.to_parquet(tmp_path/"detections.parquet", index=False)
    for name in ["hoct", "hoct_rev"]:
        save_tracks(graph_from_detections(d), tmp_path/"tracks", name, write_geff=False)
    row = runner.summarize_arm(tmp_path, "C5", "standard")
    assert row["n_frames"] == 56 and row["n_detections"] == row["n_adjacent"] == row["n_supported"] == 0
    assert row["completed_qc"] == "no_detections"
    assert np.isnan(row["median_adjacent_speed_um_min"]) and np.isnan(row["raw_edge_reverse_agreement"])
