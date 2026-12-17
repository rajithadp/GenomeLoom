from pathlib import Path
import pytest

pysam = pytest.importorskip("pysam")

from genomeloom.junction_evidence import (
    Endpoint, Settings, alignment_from_cigar, match_pair, parse_sa_entry, scan_bam
)

A = Endpoint("chr8", 1001, "L")
B = Endpoint("chr8", 3100, "R")
S = Settings(window=50, tolerance=0, min_aligned_bases=50,
             max_query_gap=10, max_query_overlap=10)


def test_tandem_duplication_forward_and_reverse():
    high = alignment_from_cigar("chr8", 3001, "+", "100M100S", 60)
    low = parse_sa_entry("chr8,1001,+,100S100M,60,0")
    assert high.query_end("right") == B
    assert low.query_end("left") == A
    h = match_pair(high, low, A, B, S)
    assert h["query_direction"] == "B_to_A"
    assert h["query_gap_bp"] == 0
    high_r = alignment_from_cigar("chr8", 3001, "-", "100M100S", 60)
    low_r = alignment_from_cigar("chr8", 1001, "-", "100S100M", 60)
    h = match_pair(high_r, low_r, A, B, S)
    assert h["query_direction"] == "A_to_B"
    assert h["query_gap_bp"] == 0
    assert match_pair(high, low, Endpoint("chr8", 1001, "R"), B, S) is None


def test_reverse_hard_clipping_and_indels():
    a = alignment_from_cigar("chr8", 101, "-", "20H10S50M5I20M3D20M30S40H", 60)
    assert (a.start0, a.end0, a.qstart, a.qend, a.qlength) == (100, 193, 70, 165, 195)
    assert a.aligned_bases == 90
    assert a.query_end("left") == Endpoint("chr8", 193, "R")
    assert a.query_end("right") == Endpoint("chr8", 101, "L")


@pytest.mark.parametrize("cigar", ["", "100M5S10M", "10S5H100M", "100M5H10S",
                                   "100M5D", "5I100M", "10M2N10M", "10M0I10M", "10M2Z"])
def test_unsupported_cigars(cigar):
    with pytest.raises(ValueError):
        alignment_from_cigar("chr8", 1, "+", cigar, 60)


def test_reject_incompatible_query_spans_and_mapq():
    high = alignment_from_cigar("chr8", 3001, "+", "100M100S", 60)
    for cigar, q in [("50S100M50S", 60), ("100S100M1S", 60), ("100S100M", 255),
                     ("100S100M", 19), ("100M100S", 60)]:
        low = alignment_from_cigar("chr8", 1001, "+", cigar, q)
        assert match_pair(high, low, A, B, S) is None
    low = alignment_from_cigar("chr8", 1002, "+", "100S100M", 60)
    assert match_pair(high, low, A, B, S) is None
    h = match_pair(high, low, A, B, Settings(tolerance=1, min_aligned_bases=50))
    assert h["endpoint_A_delta_bp"] == 1


def test_cross_strand_inversion_and_cross_chromosome():
    early = alignment_from_cigar("chr8", 3001, "+", "100M100S", 60)
    late = alignment_from_cigar("chr5", 1001, "-", "100M100S", 60)
    h = match_pair(early, late, B, Endpoint("chr5", 1100, "R"), S)
    assert h is not None and h["query_direction"] == "A_to_B"


def make_bam(tmp_path: Path):
    unsorted = tmp_path / "unsorted.bam"
    sorted_path = tmp_path / "fixture.bam"
    header = {"HD": {"VN": "1.6"}, "SQ": [{"SN": "chr8", "LN": 10000}],
              "RG": [{"ID": "rg1"}, {"ID": "rg2"}]}
    def add(out, name, start, cigar, flag=0, tag=None, mapq=60, rg="rg1", hp=None):
        r = pysam.AlignedSegment(out.header)
        r.query_name = name
        r.reference_id = 0
        r.reference_start = start
        r.flag = flag
        r.mapping_quality = mapq
        r.cigarstring = cigar
        n = r.infer_query_length()
        r.query_sequence = "A" * n
        r.set_tag("RG", rg)
        if tag is not None:
            r.set_tag("SA", tag)
        if hp is not None:
            r.set_tag("HP", hp)
        out.write(r)
    high = "chr8,3001,+,100M100S,60,0;"
    low = "chr8,1001,+,100S100M,60,0;"
    with pysam.AlignmentFile(str(unsorted), "wb", header=header) as out:
        # Same forward read observed at both endpoints: count once.
        add(out, "both", 3000, "100M100S", tag=low, hp=1)
        add(out, "both", 1000, "100H100M", flag=2048, tag=high, hp=1)
        # Regional extraction missing partner alignment record.
        add(out, "tag_only", 3000, "100M100S", tag=low)
        # Reverse read with conflicting HP tags; original read order must flip.
        add(out, "reverse", 1000, "100S100M", flag=16,
            tag="chr8,3001,-,100M100S,60,0;", hp=1)
        add(out, "reverse", 3000, "100M100H", flag=2064,
            tag="chr8,1001,-,100S100M,60,0;", hp=2)
        # Same read name distinct RG is a separate key.
        add(out, "both", 3000, "100M100S", tag=low, rg="rg2")
        add(out, "no_SA", 3000, "100M100S")
        add(out, "duplicate", 3000, "100M100S", flag=1024, tag=low)
        add(out, "secondary", 3000, "100M100S", flag=256, tag=low)
        add(out, "paired", 3000, "100M100S", flag=1, tag=low)
        add(out, "qcfail", 3000, "100M100S", flag=512, tag=low)
        add(out, "bad_mapq", 3000, "100M100S", tag=low, mapq=255)
        add(out, "bad_sa", 3000, "100M100S", tag="malformed;")
        add(out, "sa_low_mapq", 3000, "100M100S", tag=low.replace(",60,", ",5,"))
        add(out, "overlap", 3000, "100M100S", tag=low.replace("100S100M", "50S100M50S"))
        add(out, "wrong_side", 3000, "100M100S", tag=low.replace(",+,", ",-,"))
    pysam.sort("-o", str(sorted_path), str(unsorted))
    pysam.index(str(sorted_path))
    return sorted_path


def test_indexed_bam_scanner(tmp_path):
    p = make_bam(tmp_path)
    result = scan_bam(p, A, B, S)
    rows = {(r["read_group"], r["read_name"]): r for r in result["support"]}
    assert set(rows) == {("rg1", "both"), ("rg1", "tag_only"), ("rg1", "reverse"), ("rg2", "both")}
    assert result["n_supporting_read_keys"] == 4
    assert result["n_partner_geometry_observed"] == 2
    assert rows[("rg1", "both")]["n_matching_direct_links"] == 2
    assert rows[("rg1", "both")]["haplotype"] == "1"
    assert rows[("rg1", "reverse")]["haplotype"] == "Conflicting"
    assert rows[("rg1", "reverse")]["query_direction"] == "A_to_B"
    assert rows[("rg1", "tag_only")]["evidence"] == "SA_link_only"
    assert result["diagnostics"]["malformed_or_unsupported_SA_entries"] == 1
    assert result["diagnostics"]["SA_excluded_mapq_or_length"] == 1
    assert result["windows"][0]["mapped_records"] == 2
    assert result["windows"][1]["mapped_records"] == 14


def test_no_coverage_and_reference_validation(tmp_path):
    p = make_bam(tmp_path)
    result = scan_bam(p, Endpoint("chr8", 8000, "L"), B, S)
    assert result["windows"][0]["mapped_records"] == 0
    assert result["n_supporting_read_keys"] == 0
    with pytest.raises(ValueError, match="dictionary"):
        scan_bam(p, Endpoint("8", 1001, "L"), B, S)
    with pytest.raises(ValueError, match="limit"):
        scan_bam(p, A, B, Settings(max_records_per_window=1))


def test_overlapping_windows_dont_duplicate_links(tmp_path):
    p = make_bam(tmp_path)
    result = scan_bam(p, A, B, Settings(window=5000, tolerance=0,
                      min_aligned_bases=50, max_query_gap=10, max_query_overlap=10))
    assert result["n_supporting_read_keys"] == 4
    assert sum(r["n_matching_direct_links"] for r in result["support"]) == 6


def test_close_same_side_endpoints_flag_ambiguous_assignments():
    first = Endpoint("chr8", 3100, "R")
    second = Endpoint("chr8", 3110, "R")
    early = alignment_from_cigar("chr8", 3001, "+", "100M100S", 60)
    late = alignment_from_cigar("chr8", 3011, "-", "100M100S", 60)
    h = match_pair(early, late, first, second, Settings(tolerance=20))
    assert h["endpoint_assignment_ambiguous"]
    assert h["query_direction"] == "A_to_B"
    assert h["endpoint_A_delta_bp"] == h["endpoint_B_delta_bp"] == 0


@pytest.mark.parametrize("strand,cigar,ref_len,qstart,qend,qlength", [
    ("+", "48240M12D47401S", 48252, 0, 48240, 95641),
    ("-", "6S47395M861D48240S", 48256, 48240, 95635, 95641),
    ("+", "21207S19155M20D9S", 19175, 21207, 40362, 40371),
    ("+", "27806S29543M6D9S", 29549, 27806, 57349, 57358),
    ("+", "18834S57548M130D9S", 57678, 18834, 76382, 76391),
    ("-", "13803S27680M253D", 27933, 0, 27680, 41483),
    ("-", "8890S2616M20I31S", 2616, 31, 2667, 11557),
])
def test_condensed_sa_spans(strand, cigar, ref_len, qstart, qend, qlength):
    a = parse_sa_entry(f"chr8,101,{strand},{cigar},60,0")
    assert a.terminal_indel
    assert a.coordinate_basis == "SA_reported_span"
    assert (a.start0, a.end0, a.qstart, a.qend, a.qlength) == (
        100, 100 + ref_len, qstart, qend, qlength)
    with pytest.raises(ValueError):
        alignment_from_cigar("chr8", 101, strand, cigar, 60)


@pytest.mark.parametrize("cigar", ["50I50S", "10D10S", "10M2N10M", "10M2S10M", "10M0D"])
def test_condensed_sa_does_not_accept_unsupported_body(cigar):
    with pytest.raises(ValueError):
        parse_sa_entry(f"chr8,101,+,{cigar},60,0")


def test_condensed_sa_prefers_detailed_partner_records(tmp_path):
    unsorted = tmp_path / "condensed_unsorted.bam"
    sorted_path = tmp_path / "condensed.bam"
    header = {"HD": {"VN": "1.6"}, "SQ": [{"SN": "chr8", "LN": 10000}]}
    with pysam.AlignmentFile(str(unsorted), "wb", header=header) as out:
        for name, start, cigar, flag, sa in [
            ("both", 2998, "50M2D50M100S", 0, "chr8,1001,+,100S98M2I,60,2;"),
            ("both", 1000, "100H50M2I48M", 2048, "chr8,2999,+,100M2D100S,60,2;"),
            ("tag_only", 2998, "50M2D50M100S", 0, "chr8,1001,+,100S98M2I,60,2;"),
        ]:
            r = pysam.AlignedSegment(out.header)
            r.query_name = name
            r.reference_id = 0
            r.reference_start = start
            r.flag = flag
            r.mapping_quality = 60
            r.cigarstring = cigar
            r.query_sequence = "A" * r.infer_query_length()
            r.set_tag("SA", sa)
            out.write(r)
    pysam.sort("-o", str(sorted_path), str(unsorted))
    pysam.index(str(sorted_path))
    result = scan_bam(sorted_path, A, B, S)
    rows = {r["read_name"]: r for r in result["support"]}
    assert set(rows) == {"both", "tag_only"}
    assert result["n_partner_geometry_observed"] == 1
    assert result["diagnostics"]["SA_entries_with_terminal_indel"] == 3
    assert rows["both"]["n_matching_direct_links"] == 2
    assert rows["both"]["endpoint_geometry_basis"] == "both_record_CIGARs"
    assert rows["both"]["early_cigar"] == "50M2D50M100S"
    assert rows["both"]["late_cigar"] == "100H50M2I48M"
    assert rows["both"]["query_gap_bp"] == 0
    assert rows["both"]["partner_SA_terminal_indel"]
    assert rows["tag_only"]["endpoint_geometry_basis"] == "record_CIGAR_and_SA_reported_span"
    assert rows["tag_only"]["late_cigar"] == "100S98M2I"
    assert rows["tag_only"]["late_coordinate_basis"] == "SA_reported_span"
