from dataclasses import asdict

import pytest

from genomeloom.junction_evidence import Endpoint, Settings, alignment_from_cigar, match_pair, scan_bam
from genomeloom.read_evidence_plot import (
    alignment_detail_rows, make_read_pair_figure, read_pair_geometry,
)


def pair_fixture(gap, *, sa_only=False, strand="-", direction="A_to_B"):
    early = alignment_from_cigar("chr8", 3001, "+", "100M100S", 60)
    # Represent the later query span on either reference strand.
    qstart = 100 + gap
    qend = 200
    cigar = f"{qend-qstart}M{qstart}S" if strand == "-" else f"{qstart}S{qend-qstart}M"
    late = alignment_from_cigar("chr11", 1001, strand, cigar, 50, sa_summary=sa_only)
    exit_end, entry_end = early.query_end("right"), late.query_end("left")
    a, b = (exit_end, entry_end) if direction == "A_to_B" else (entry_end, exit_end)
    hit = match_pair(early, late, a, b, Settings(tolerance=0, min_aligned_bases=10))
    assert hit is not None
    hit.pop("early"); hit.pop("late")
    row = dict(evidence=("SA_link_only" if sa_only else "SA_link_and_partner_geometry_observed"),
               endpoint_geometry_basis=("record_CIGAR_and_SA_reported_span" if sa_only else "both_record_CIGARs"),
               **hit, **{f"early_{k}":v for k,v in asdict(early).items()},
               **{f"late_{k}":v for k,v in asdict(late).items()})
    return row, asdict(a), asdict(b)


@pytest.mark.parametrize("gap", [0, 10, -10])
def test_query_spans_and_gap_marks(gap):
    row, a, b = pair_fixture(gap)
    pair = read_pair_geometry(row, a, b)
    fig = make_read_pair_figure(pair)
    assert pair.read_length == 200 and pair.gap_bp == gap
    assert pair.join_bounds == tuple(sorted((100, 100 + gap)))
    assert list(fig.data[0].base) == [0] and list(fig.data[0].x) == [100]
    assert list(fig.data[1].base) == [100 + gap]
    assert list(fig.data[1].x) == [100 - gap]
    assert fig.layout.xaxis.range == (0, 200)
    shape, = fig.layout.shapes
    assert (shape.x0, shape.x1) == pair.join_bounds
    assert shape.type == ("line" if gap == 0 else "rect")
    zoom = make_read_pair_figure(pair, 5)
    assert zoom.layout.xaxis.range == (min(100, 100+gap)-5, max(100, 100+gap)+5)
    with pytest.raises(ValueError):
        make_read_pair_figure(pair, 0)
    assert make_read_pair_figure(pair, 1000).layout.xaxis.range == (0, 200)


def test_reverse_and_sa_only_visual_qualification():
    row, a, b = pair_fixture(-10, sa_only=True, direction="B_to_A")
    pair = read_pair_geometry(row, a, b)
    assert pair.early_anchor == "B" and pair.late_anchor == "A"
    assert pair.early_junction == Endpoint("chr8", 3100, "R")
    assert pair.late_junction == Endpoint("chr11", 1110, "R")
    rows = alignment_detail_rows(pair)
    assert rows[1]["reference_start1"] == 1001 and rows[1]["reference_end1"] == 1110
    assert rows[1]["reference_strand"] == "-"
    fig = make_read_pair_figure(pair)
    assert fig.data[1].marker.pattern.shape == "/"
    assert fig.data[0].marker.pattern.shape == ""
    assert "Approximate SA-reported span" in fig.data[1].hovertemplate
    assert "1110" in str(rows[1]["junction_position1"])
    assert "Query [90, 200)" in fig.data[1].hovertemplate


def test_forward_orientation_and_signed_endpoint_delta():
    row, a, b = pair_fixture(10, strand="+")
    b["pos1"] -= 2
    row["endpoint_B_delta_bp"] = 2
    pair = read_pair_geometry(row, a, b)
    assert pair.late_junction == Endpoint("chr11", 1001, "L")
    assert pair.late_delta == 2
    assert alignment_detail_rows(pair)[1]["signed_endpoint_delta_bp"] == 2


@pytest.mark.parametrize("field,value", [
    ("query_gap_bp", 5), ("early_qend", 201), ("late_qlength", 201),
    ("late_coordinate_basis", "SA_reported_span"), ("endpoint_A_delta_bp", 1),
    ("query_direction", "unknown"), ("late_strand", "+"),
])
def test_inconsistent_rows_rejected(field, value):
    row, a, b = pair_fixture(0)
    row[field] = value
    with pytest.raises(ValueError):
        read_pair_geometry(row, a, b)


def test_actual_scanner_rows_match_plot_geometry(tmp_path):
    pytest.importorskip("pysam")
    from test_junction_evidence import make_bam, A, B, S
    result = scan_bam(make_bam(tmp_path), A, B, S)
    assert len(result["support"]) == 4
    for row in result["support"]:
        p = read_pair_geometry(row, result["endpoint_A"], result["endpoint_B"])
        fig = make_read_pair_figure(p)
        for i, a in enumerate((p.early, p.late)):
            assert fig.data[i].base[0] == a.qstart
            assert fig.data[i].x[0] + fig.data[i].base[0] == a.qend
            assert (fig.data[i].marker.pattern.shape == "/") == (a.coordinate_basis == "SA_reported_span")
