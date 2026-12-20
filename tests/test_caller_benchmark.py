import hashlib
import itertools
import json
from types import SimpleNamespace
import zipfile

import pytest

from genomeloom.architecture_compare import Span, normalize_spans
from genomeloom.bam_reconstruction import Region, _port_in_regions
from genomeloom.caller_benchmark import (
    aa_port, pair, endpoint_distance, match_junctions, circular_distance, path_pairs,
    footprint,
)
from genomeloom.breakpoint_graph import Vertex
from validation.validate_caller_benchmark import load_aa, validate


def test_native_inclusive_vertices_and_retained_sides():
    lo = Vertex("chr8", 10, "-", "chr8:10-")
    hi = Vertex("chr8", 19, "+", "chr8:19+")
    assert aa_port(lo, "0-based inclusive") == ("chr8", 10, "L")
    assert aa_port(hi, "0-based inclusive") == ("chr8", 20, "R")
    assert aa_port(lo, "1-based inclusive") == ("chr8", 9, "L")
    assert aa_port(hi, "1-based inclusive") == ("chr8", 19, "R")
    circle = (Span("chr8", 10, 20, "+"),)
    assert path_pairs(circle, True) == {pair(aa_port(lo, "0-based inclusive"), aa_port(hi, "0-based inclusive"))}
    assert path_pairs(circle, False) == set()
    with pytest.raises(ValueError):
        aa_port(Vertex("chr8", -1, "-", "chr8:-1-"), "0-based inclusive")


def j(x):
    return pair(("chr1", x, "L"), ("chr2", 100+x, "R"))


def test_distance_checks_both_ports_and_unordered_correspondence():
    a = j(4)
    assert endpoint_distance(a, j(6)[::-1]) == 2
    assert endpoint_distance(a, pair(("chr1", 4, "R"), ("chr2", 104, "R"))) is None
    assert endpoint_distance(a, pair(("chr1", 4, "L"), ("chr2", 115, "R"))) == 11
    # Same chromosome/side can have two possible correspondences.
    a = pair(("chr1", 10, "L"), ("chr1", 20, "L"))
    assert endpoint_distance(a, a[::-1]) == 0


def test_maximum_matching_uses_augmenting_paths():
    result = match_junctions({j(10), j(12)}, {j(9), j(10)}, 1)
    assert (result["aa_any_match"], result["gl_any_match"], result["one_to_one_count"]) == (1, 2, 1)
    result = match_junctions({j(10), j(12)}, {j(8), j(11)}, 2)
    assert result["one_to_one_count"] == 2
    assert len({r["gl_pair"] for r in result["one_to_one_assignment"]}) == 2
    # First AA vertex can take either right vertex; second can take only first.
    def p(x,y):
        return pair(("chr1",x,"L"),("chr2",y,"R"))
    left = {p(10,10), p(11,8)}
    right = {p(9,9), p(10,12)}
    assert match_junctions(left, right, 2)["one_to_one_count"] == 2
    assert match_junctions([], right, 2)["one_to_one_count"] == 0


def test_matching_matches_exhaustive_small_oracle():
    values = range(5)
    sets = [set(j(v) for v in combo) for n in range(4) for combo in itertools.combinations(values, n)]
    for left, right in itertools.product(sets, repeat=2):
        for tolerance in (0, 1, 2):
            # Independently enumerate assignments, including unmatched left vertices.
            expected = 0
            for assignment in itertools.product([None, *right], repeat=len(left)):
                used = [b for b in assignment if b is not None]
                if len(set(used)) == len(used) and all(
                    b is None or abs(a[0][1]-b[0][1]) <= tolerance
                    for a,b in zip(left, assignment)
                ):
                    expected = max(expected, len(used))
            assert match_junctions(left, right, tolerance)["one_to_one_count"] == expected


def test_circular_geometry_rotation_reversal_and_multiplicity():
    a = (Span("chr1", 10, 20, "+"), Span("chr2", 30, 40, "-"),
         Span("chr1", 50, 60, "+"))
    assert circular_distance(a, a[1:]+a[:1]) == 0
    assert circular_distance(a, tuple(x.reversed() for x in reversed(a))) == 0
    near = (Span("chr1", 11, 22, "+"), *a[1:])
    assert circular_distance(a, near) == 2
    assert circular_distance(a, a+a) is None
    assert circular_distance(a, (a[0], a[2], a[1])) == 40
    assert circular_distance(a, (a[0], a[1].reversed(), a[2])) is None
    assert circular_distance(a, (a[0], a[1], a[1])) is None
    # Collinear splitting is normalized exactly, not by proximity.
    split = normalize_spans((Span("chr1",10,15,"+"), Span("chr1",15,20,"+"), *a[1:]),
                            True, expected_length=30)
    assert circular_distance(a, split) == 0


def test_port_eligibility_and_unique_footprint():
    regs = [Region("chr1", 10, 20)]
    assert _port_in_regions(("chr1", 10, "L"), regs)
    assert not _port_in_regions(("chr1", 10, "R"), regs)
    assert _port_in_regions(("chr1", 20, "R"), regs)
    assert not _port_in_regions(("chr1", 20, "L"), regs)
    a = [Span("chr1", 10, 20, "+")]*2
    b = [Span("chr1", 15, 25, "-")]
    assert footprint(a,b) == dict(aa_bp=10, other_bp=10, shared_bp=5,
                                  fraction_aa_covered=.5, fraction_other_covered=.5, jaccard=1/3)
    assert footprint(a,[])["fraction_other_covered"] is None
    assert footprint([],[])["jaccard"] is None


def test_manifest_and_exact_member_pair(tmp_path):
    p = tmp_path/"aa.zip"
    members = {"x_cycles.txt": b"cycles", "x_graph.txt": b"graph", "ignored.tsv": b"ignored"}
    manifest = [dict(file=k, bytes=len(v), sha256=hashlib.sha256(v).hexdigest())
                for k,v in members.items()]
    def write():
        with zipfile.ZipFile(p, "w") as z:
            for k,v in members.items():
                z.writestr(k,v)
            z.writestr("manifest.json", json.dumps(manifest))
    write()
    assert load_aa(p, "x_cycles.txt", "x_graph.txt")[2]["ignored_members"] == ["ignored.tsv"]
    with pytest.raises(ValueError, match="exact paired"):
        load_aa(p, "x_cycles.txt", "other_graph.txt")
    members["ignored.tsv"] = b"changed"
    write()
    with pytest.raises(ValueError, match="checksum or size"):
        load_aa(p, "x_cycles.txt", "x_graph.txt")


def test_confirmation_required_before_reading_any_archive():
    with pytest.raises(ValueError, match="Confirm exploratory"):
        validate(SimpleNamespace(confirm_exploratory=False))
