"""Thin circular styling is independent of underlying reconstruction geometry."""
import copy

import pytest

pytest.importorskip("plotly")
from genomeloom.topology_style import CIRCLE_RING_THICKNESS, CIRCLE_RING_BASE
from genomeloom.visual_style import chromosome_color


def _check_ring(fig, expected, *, outer=1.0):
    traces = [t for t in fig.data if t.type == "barpolar" and t.name.startswith("chr")]
    actual = []
    for t in traces:
        assert t.marker.color == chromosome_color(t.name)
        for theta, width, base, radius in zip(t.theta, t.width, t.base, t.r):
            assert radius == pytest.approx(CIRCLE_RING_THICKNESS)
            assert radius / outer <= .07
            assert base + radius == pytest.approx(outer)
            actual.append((theta, width))
    assert len(actual) == len(expected)
    for actual_row, expected_row in zip(sorted(actual), sorted(expected)):
        assert actual_row == pytest.approx(expected_row)
    assert sum(width for _, width in actual) == pytest.approx(360)


def test_generated_candidate_thin_ring_exact_geometry():
    from genomeloom.reconstruction_engine import demo_graph, reconstruct
    from genomeloom.reconstruction_plot import make_generated_candidate_figure
    for c in reconstruct(demo_graph())["candidates"]:
        old = copy.deepcopy(c)
        total = c["traversal_length_bp"]
        expected = [(180 * (f["path_start0"] + f["path_end0"]) / total,
                     360 * f["length_bp"] / total) for f in c["fragments"]]
        _check_ring(make_generated_candidate_figure(c), expected)
        assert c == old
        assert CIRCLE_RING_BASE >= .9


@pytest.mark.parametrize("caller", ["AmpliconArchitect", "CoRAL", "Decoil"])
def test_native_caller_thin_ring(caller):
    pytest.importorskip("streamlit")
    from genomeloom.native_workspace_data import demo_inventory, path_rows
    from genomeloom.native_workspace_view import make_native_figure
    inventory = demo_inventory(caller)
    p = next(p for p in inventory["paths"] if p["circular"])
    rows = path_rows(inventory, p["record_id"])
    total = p["traversal_length_bp"]
    expected = [(180 * (f["path_start0"] + f["path_end0"]) / total,
                 360 * f["length_bp"] / total) for f in rows]
    before = copy.deepcopy(inventory)
    _check_ring(make_native_figure(inventory, p["record_id"]), expected)
    assert inventory == before


def test_aa_reported_path_thin_ring():
    pytest.importorskip("streamlit")
    from genomeloom.amplicon_view import make_path_figure
    from genomeloom.amplicons import DEMO_CYCLES, parse_cycles
    path = next(p for p in parse_cycles(DEMO_CYCLES).paths if p.circular)
    cursor, expected = 0, []
    for f in path.fragments:
        n = f.segment.length_bp
        expected.append((360 * (cursor + n / 2) / path.length_bp,
                         360 * n / path.length_bp))
        cursor += n
    _check_ring(make_path_figure(path), expected)


def test_multilayer_outer_ring_remains_thin_with_or_without_tracks():
    from genomeloom.multilayer_data import build_multilayer_data, LAYERS
    from genomeloom.multilayer_circular_plot import make_circular_multilayer_figure
    from test_multilayer_data import MultilayerTests
    f = MultilayerTests()
    try:
        data = build_multilayer_data(f.annotated())
        before = copy.deepcopy(data)
        total = data["path_length_bp"]
        expected = [(180 * (r["path_start0"] + r["path_end0"]) / total,
                     360 * r["length_bp"] / total) for r in data["fragments"]]
        for layers in ((), LAYERS):
            fig = make_circular_multilayer_figure(data, layers)
            _check_ring(fig, expected, outer=1.08)
            for t in fig.data:
                if t.type == "barpolar" and not t.name.startswith("chr"):
                    assert max(t.r) <= .08
                    assert min(t.base) > 0
                    assert max(b + r for b, r in zip(t.base, t.r)) < 1.08 - CIRCLE_RING_THICKNESS
        assert data == before
    finally:
        f.doCleanups()
