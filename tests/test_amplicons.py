"""Tests for orientation-preserving import of reconstructed paths."""
import pytest

from genomeloom.amplicons import DEMO_CYCLES, fragment_rows, parse_cycles


def test_demo_paths_preserve_repeated_fragments_and_orientation():
    reconstruction = parse_cycles(DEMO_CYCLES, source="Synthetic", assembly="Synthetic")
    cyclic, linear = reconstruction.paths
    assert reconstruction.assembly == "Synthetic"
    assert len(reconstruction.segments) == 3
    assert cyclic.circular and not linear.circular
    assert cyclic.copy_count == 18.5
    assert [f.segment.id for f in cyclic.fragments] == [1, 2, 3, 2]
    assert [f.orientation for f in cyclic.fragments] == ["+", "-", "+", "-"]
    assert cyclic.length_bp == 460000
    assert linear.length_bp == 280000
    assert [f.segment.id for f in linear.fragments] == [1, 3]
    assert dict(cyclic.metadata)["Path_constraints_satisfied"] == "1"
    assert len(reconstruction.path_constraints) == 1
    rows = fragment_rows(cyclic)
    assert rows[-1]["segment_id"] == 2 and rows[-1]["order"] == 4


def test_single_segment_cyclic_path_is_not_called_ecdna():
    data = parse_cycles("Segment\t1\tchr11\t100\t199\nCycle=1;Copy_count=4;Segments=1+")
    assert data.paths[0].length_bp == 100
    assert data.paths[0].topology == "Reported cyclic path"
    assert data.assembly == "Unspecified"


@pytest.mark.parametrize("line", [
    "Cycle=1;Copy_count=nan;Segments=1+",
    "Cycle=1;Copy_count=-1;Segments=1+",
    "Cycle=1;Copy_count=3;Segments=2+",
    "Cycle=1;Copy_count=3;Segments=1",
    "Cycle=1;Copy_count=3;Segments=0+,1+",
    "Cycle=1;Copy_count=3;Segments=0+,1+,0-,0-",
    "Cycle=1;Copy_count=3;Segments=0+,0-",
    "Cycle=1;Segments=1+",
    "Cycle=1;Copy_count=3;Segments=1+;Segments=1-",
    "unsupported record",
])
def test_bad_files_fail_explicitly(line):
    with pytest.raises(ValueError):
        parse_cycles("Segment\t1\tchr11\t100\t199\n" + line)


@pytest.mark.parametrize("invalid", [
    "Segment\t1\tchr11\t200\t100",
    "Segment\t1\tchr11\t-1\t100",
    "Segment\t0\tchr11\t100\t199",
    "Segment\t1\tchr11\t100\t199\nSegment\t1\tchr8\t10\t20",
])
def test_invalid_segment_definitions(invalid):
    with pytest.raises(ValueError):
        parse_cycles(invalid + "\nCycle=1;Copy_count=4;Segments=1+")


def test_duplicate_path():
    with pytest.raises(ValueError, match="duplicate path"):
        parse_cycles("Segment\t1\tchr11\t100\t199\n"
                     "Cycle=1;Copy_count=4;Segments=1+\n"
                     "Cycle=1;Copy_count=4;Segments=1-")


@pytest.mark.parametrize("tokens,rotated", [
    ("0+,1+,2-,1-,0-", False),
    ("1+,2-,1-,0-,0+", True),
    ("2-,1-,0-,0+,1+", True),
    ("0-,0+,1+,2-,1-", True),
    ("1-,0-,0+,1+,2-", True),
])
def test_legacy_linear_rotation_preserves_order(tokens, rotated):
    text = ("Segment\t1\tchr11\t100\t199\n"
            "Segment\t2\tchr8\t200\t249\n"
            f"Cycle=4;Copy_count=3.25;Segments={tokens}")
    path = parse_cycles(text, source="AmpliconArchitect").paths[0]
    assert not path.circular
    assert path.copy_count == 3.25
    assert path.length_bp == 250
    assert [(f.segment.id, f.orientation) for f in path.fragments] == [
        (1, "+"), (2, "-"), (1, "-")]
    assert path.source_tokens == tuple(tokens.split(","))
    assert path.linear_path_rotated is rotated


@pytest.mark.parametrize("tokens", [
    "0+,1+,0-,2+",
    "0-,1+,0+,2+",
    "0+,0+,1+,0-,0-",
    "0-,0+",
    "1+,0-",
    "0+,1+,0+",
])
def test_ambiguous_marker_patterns_rejected(tokens):
    with pytest.raises(ValueError, match="source/sink"):
        parse_cycles("Segment\t1\tchr11\t1\t10\nSegment\t2\tchr8\t1\t5\n"
                     f"Cycle=1;Copy_count=3;Segments={tokens}")


@pytest.mark.parametrize("header", ["", "List of cycle segments\n"])
def test_interval_only_file_is_no_reported_paths(header):
    result = parse_cycles("Interval\t1\tchr11\t100\t199\n" + header,
                          source="AmpliconArchitect")
    assert result.paths == ()
    assert result.segments == ()
    assert result.intervals[0].length_bp == 100
    assert result.source == "AmpliconArchitect"


@pytest.mark.parametrize("text", [
    "",
    "List of cycle segments\n",
    "Interval\t1\tchr11\t200\t100\nList of cycle segments\n",
    "Interval\t1\tchr11\t200\t100\n",
    "Interval\t1\tchr11\t100\t199\nInterval\t1\tchr8\t10\t20\n",
    "Interval\t1\tchr11\t100\t199\nCycle=1;Copy_count=3;Segments=1+\n",
    "Interval\t1\tchr11\t100\t199\nList of cycle segments\nSegment\t1\tchr11\t100\t199\n",
    "Interval\t1\tchr11\t100\t199\nList of cycle segments\nCycle=1;Copy_count=3;Segments=1+\n",
    "Interval\t1\tchr11\t100\t199\nList of cycle segments\nPath constraint\t1\t1+\n",
])
def test_unrecognized_empty_or_incomplete_file_rejected(text):
    with pytest.raises(ValueError):
        parse_cycles(text)
