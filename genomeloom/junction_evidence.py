"""Conservative SA-link inspection for a manually specified oriented junction.

This is an alignment-evidence audit, not a variant caller. Coordinates supplied
by the user denote 1-based included reference bases adjacent to the junction.
L/R mean the left/right *reference* end, not read strand. Query coordinates
are 0-based half-open on the original (unreversed), unclipped read.
"""
from __future__ import annotations

from collections import Counter, defaultdict
from dataclasses import dataclass, asdict
from pathlib import Path
import re
from typing import Any

_CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")


@dataclass(frozen=True)
class Endpoint:
    chrom: str
    pos1: int
    side: str  # L or R

    def __post_init__(self):
        if not self.chrom or self.pos1 < 1 or self.side not in ("L", "R"):
            raise ValueError("Endpoint requires a chromosome, positive 1-based position and L/R side.")


@dataclass(frozen=True)
class Settings:
    tolerance: int = 100
    window: int = 1000
    min_mapq: int = 20
    min_aligned_bases: int = 100
    max_query_gap: int = 200
    max_query_overlap: int = 100
    max_records_per_window: int = 50000

    def __post_init__(self):
        if not (0 <= self.tolerance <= self.window <= 100000):
            raise ValueError("Require 0 <= breakpoint tolerance <= window <= 100000 bp.")
        if not (0 <= self.min_mapq <= 254 and self.min_aligned_bases >= 1):
            raise ValueError("Invalid MAPQ or minimum alignment length.")
        if min(self.max_query_gap, self.max_query_overlap) < 0 or self.max_records_per_window < 1:
            raise ValueError("Invalid query adjacency or scan limit.")


@dataclass(frozen=True)
class Alignment:
    chrom: str
    start0: int
    end0: int
    strand: str
    cigar: str
    mapq: int
    qstart: int
    qend: int
    qlength: int
    aligned_bases: int
    coordinate_basis: str = "record_CIGAR"
    terminal_indel: bool = False

    @property
    def geometry(self):
        # Hard- vs soft-clipped representations can encode the same geometry.
        return (self.chrom, self.start0, self.end0, self.strand,
                self.qstart, self.qend, self.qlength)

    def query_end(self, end: str) -> Endpoint:
        if end not in ("left", "right"):
            raise ValueError("Invalid query end.")
        ref_left = (end == "left") == (self.strand == "+")
        return Endpoint(self.chrom, self.start0 + 1 if ref_left else self.end0,
                        "L" if ref_left else "R")


def alignment_from_cigar(chrom: str, pos1: int, strand: str, cigar: str,
                         mapq: int, *, sa_summary: bool = False) -> Alignment:
    """Derive reference span and original-read coordinates, including H.

    Actual record CIGARs must have matched-base endpoints. An SA CIGAR is a
    caller-provided summary: some aligners (e.g. minimap2) place the net indel
    difference at the end of a condensed CIGAR. Parse its full reported spans
    without treating those terminal indels as literal local alignment edits.
    """
    if pos1 < 1 or strand not in ("+", "-") or not 0 <= mapq <= 255:
        raise ValueError("Invalid alignment position, strand or MAPQ.")
    fields = _CIGAR.findall(cigar)
    if not fields or "".join(n + op for n, op in fields) != cigar:
        raise ValueError("Invalid CIGAR.")
    ops = [(int(n), op) for n, op in fields]
    if any(n <= 0 or op in "NP" for n, op in ops):
        raise ValueError("Unsupported zero-length, skipped-reference or padding operation.")
    lo, hi = 0, len(ops)
    while lo < hi and ops[lo][1] in "SH":
        lo += 1
    while hi > lo and ops[hi - 1][1] in "SH":
        hi -= 1
    body = ops[lo:hi]
    if not body or any(op in "SH" for _, op in body) or not any(op in "M=X" for _, op in body):
        raise ValueError("Alignment lacks a supported matched-base body.")
    terminal_indel = body[0][1] in "ID" or body[-1][1] in "ID"
    if terminal_indel and not sa_summary:
        raise ValueError("Record alignment lacks well-defined matched-base endpoints.")
    # Allow H outside S, not S outside H, at either end.
    if ("SH" in "".join(op for _, op in ops[:lo])
            or "HS" in "".join(op for _, op in ops[hi:])):
        raise ValueError("Invalid clipping order.")
    left = sum(n for n, _ in ops[:lo])
    right = sum(n for n, _ in ops[hi:])
    query_span = sum(n for n, op in body if op in "MI=X")
    ref_span = sum(n for n, op in body if op in "MD=X")
    aligned = sum(n for n, op in body if op in "M=X")
    qlength = left + query_span + right
    qstart = left if strand == "+" else right
    return Alignment(chrom, pos1 - 1, pos1 - 1 + ref_span, strand, cigar,
                     mapq, qstart, qstart + query_span, qlength, aligned,
                     "SA_reported_span" if sa_summary else "record_CIGAR", terminal_indel)


def parse_sa_entry(entry: str) -> Alignment:
    parts = entry.split(",")
    if len(parts) != 6 or not parts[0]:
        raise ValueError("SA entry must have six fields.")
    chrom, pos, strand, cigar, mapq, nm = parts
    if int(nm) < 0:
        raise ValueError("Invalid SA edit distance.")
    return alignment_from_cigar(chrom, int(pos), strand, cigar, int(mapq), sa_summary=True)


def _eligible(a: Alignment, s: Settings) -> bool:
    # MAPQ 255 is unavailable, not high confidence.
    return a.mapq != 255 and a.mapq >= s.min_mapq and a.aligned_bases >= s.min_aligned_bases


def _distance(actual: Endpoint, expected: Endpoint, tolerance: int):
    if actual.chrom != expected.chrom or actual.side != expected.side:
        return None
    d = actual.pos1 - expected.pos1
    return d if abs(d) <= tolerance else None


def match_pair(a: Alignment, b: Alignment, first: Endpoint, second: Endpoint,
               settings: Settings) -> dict[str, Any] | None:
    """Check two directly linked alignments for ordered, oriented query adjacency."""
    if not (_eligible(a, settings) and _eligible(b, settings)):
        return None
    if a.qlength != b.qlength:
        return None
    early, late = sorted((a, b), key=lambda x: (x.qstart, x.qend))
    if early.qstart >= late.qstart or early.qend >= late.qend:
        return None
    gap = late.qstart - early.qend
    if not -settings.max_query_overlap <= gap <= settings.max_query_gap:
        return None
    exit_end, entry_end = early.query_end("right"), late.query_end("left")
    matches = []
    for x, y, direction in ((first, second, "A_to_B"), (second, first, "B_to_A")):
        d1 = _distance(exit_end, x, settings.tolerance)
        d2 = _distance(entry_end, y, settings.tolerance)
        if d1 is not None and d2 is not None:
            matches.append(dict(query_direction=direction, query_gap_bp=gap,
                        endpoint_A_delta_bp=d1 if direction == "A_to_B" else d2,
                        endpoint_B_delta_bp=d2 if direction == "A_to_B" else d1,
                        early=early, late=late))
    if not matches:
        return None
    hit = min(matches, key=lambda x: abs(x["endpoint_A_delta_bp"]) + abs(x["endpoint_B_delta_bp"]))
    hit["endpoint_assignment_ambiguous"] = len(matches) > 1
    return hit


def _record_key(r):
    # First version deliberately supports unpaired long reads only.
    return (r.get_tag("RG") if r.has_tag("RG") else "", r.query_name)


def _record_alignment(r):
    return alignment_from_cigar(r.reference_name, r.reference_start + 1,
                                "-" if r.is_reverse else "+", r.cigarstring or "",
                                r.mapping_quality)


def scan_bam(path: str | Path, first: Endpoint, second: Endpoint,
             settings: Settings = Settings()) -> dict[str, Any]:
    """Fetch both endpoint windows and inspect direct SA links.

    No reference-name guessing, no supplementary-record inference from a tag,
    no sequence realignment, no allele frequency estimation. Scans are bounded
    and fail rather than report partial counts when the limit is reached.
    """
    try:
        import pysam
    except ImportError as exc:
        raise ValueError("pysam is required for indexed BAM inspection.") from exc
    path = Path(path).expanduser()
    if not path.is_file() or path.suffix.lower() != ".bam":
        raise ValueError("Provide a local indexed BAM file (.bam).")
    if first == second:
        raise ValueError("Identical oriented endpoints are not supported in this version.")
    windows = []
    actual = defaultdict(dict)
    links = defaultdict(set)
    hp = defaultdict(set)
    diagnostics = Counter()
    seen = set()
    with pysam.AlignmentFile(str(path), "rb", require_index=True) as bam:
        if not bam.is_bam:
            raise ValueError("Only BAM input is supported in this version.")
        lengths = dict(zip(bam.references, bam.lengths))
        for endpoint in (first, second):
            if endpoint.chrom not in lengths or endpoint.pos1 > lengths[endpoint.chrom]:
                raise ValueError(f"Endpoint outside BAM reference dictionary: {endpoint}")
        for label, endpoint in (("A", first), ("B", second)):
            start = max(0, endpoint.pos1 - 1 - settings.window)
            end = min(lengths[endpoint.chrom], endpoint.pos1 + settings.window)
            counts = Counter()
            for r in bam.fetch(endpoint.chrom, start, end):
                counts["fetched_records"] += 1
                if counts["fetched_records"] > settings.max_records_per_window:
                    raise ValueError("Window record limit exceeded; reduce the window. No partial result.")
                if r.is_unmapped:
                    continue
                counts["mapped_records"] += 1
                if not r.is_secondary and not r.is_supplementary:
                    counts["primary_mapped_records"] += 1
                if (r.is_paired or r.is_secondary or r.is_duplicate or r.is_qcfail
                        or not r.query_name or r.query_name == "*"):
                    counts["excluded_flag_or_name"] += 1
                    continue
                try:
                    a = _record_alignment(r)
                except (ValueError, TypeError):
                    counts["excluded_cigar"] += 1
                    continue
                if not _eligible(a, settings):
                    counts["excluded_mapq_or_length"] += 1
                    continue
                counts["eligible_records"] += 1
                key = _record_key(r)
                # Retain exact geometry for observable corroboration; MAPQ and
                # CIGAR remain in the original alignment for evidence output.
                previous = actual[key].get(a.geometry)
                if previous is None or (-a.mapq, a.cigar) < (-previous.mapq, previous.cigar):
                    actual[key][a.geometry] = a
                if r.has_tag("HP"):
                    hp[key].add(str(r.get_tag("HP")))
                sa = r.get_tag("SA") if r.has_tag("SA") else ""
                if sa:
                    counts["eligible_records_with_SA"] += 1
                if not isinstance(sa, str):
                    diagnostics["malformed_SA_tags"] += 1
                    continue
                identity = (key, a, r.flag, sa)
                if identity in seen:
                    continue
                seen.add(identity)
                diagnostics["unique_eligible_records"] += 1
                for entry in sa.rstrip(";").split(";") if sa else ():
                    try:
                        b = parse_sa_entry(entry)
                    except (ValueError, TypeError):
                        diagnostics["malformed_or_unsupported_SA_entries"] += 1
                        continue
                    diagnostics["parsed_SA_entries"] += 1
                    if b.terminal_indel:
                        diagnostics["SA_entries_with_terminal_indel"] += 1
                    if b.chrom not in lengths or b.end0 > lengths[b.chrom]:
                        diagnostics["SA_outside_reference_dictionary"] += 1
                        continue
                    if not _eligible(b, settings):
                        diagnostics["SA_excluded_mapq_or_length"] += 1
                        continue
                    links[key].add((a, b))
            windows.append(dict(endpoint=label, chrom=endpoint.chrom, pos1=endpoint.pos1,
                                side=endpoint.side, window_start0=start, window_end0=end,
                                **{k: counts[k] for k in (
                                    "fetched_records", "mapped_records", "primary_mapped_records",
                                    "eligible_records", "eligible_records_with_SA",
                                    "excluded_flag_or_name", "excluded_cigar",
                                    "excluded_mapq_or_length")}))
    support = []
    for key, pairs in sorted(links.items()):
        candidates = []
        for a, b in pairs:
            observed_partner = actual[key].get(b.geometry)
            # If present, use the actual partner record's detailed CIGAR, not
            # the approximate SA summary's internal operations. Equivalence is
            # span/query geometry, not raw CIGAR string equality.
            partner = observed_partner if observed_partner is not None else b
            observed = observed_partner is not None
            hit = match_pair(a, partner, first, second, settings)
            if hit is None:
                continue
            early, late = hit["early"], hit["late"]
            rank = (not observed, abs(hit["endpoint_A_delta_bp"]) + abs(hit["endpoint_B_delta_bp"]),
                    abs(hit["query_gap_bp"]), -min(a.mapq, partner.mapq), repr(early), repr(late),
                    b.cigar, b.mapq)
            candidates.append((rank, hit, observed, b))
        if not candidates:
            continue
        _, hit, observed, sa_summary = min(candidates, key=lambda x: x[0])
        early, late = hit.pop("early"), hit.pop("late")
        tags = hp[key]
        support.append(dict(read_group=key[0], read_name=key[1],
                            haplotype=(next(iter(tags)) if len(tags) == 1 else
                                       "Conflicting" if tags else "Unassigned"),
                            evidence="SA_link_and_partner_geometry_observed" if observed else "SA_link_only",
                            n_matching_direct_links=len(candidates),
                            endpoint_geometry_basis=("both_record_CIGARs" if observed
                                                     else "record_CIGAR_and_SA_reported_span"),
                            partner_SA_cigar=sa_summary.cigar,
                            partner_SA_mapq=sa_summary.mapq,
                            partner_SA_terminal_indel=sa_summary.terminal_indel,
                            **hit,
                            **{f"early_{k}": v for k, v in asdict(early).items()},
                            **{f"late_{k}": v for k, v in asdict(late).items()}))
    diagnostics["unique_read_keys_with_eligible_SA_links"] = len(links)
    return dict(windows=windows, support=support, diagnostics=dict(diagnostics),
                settings=asdict(settings), endpoint_A=asdict(first), endpoint_B=asdict(second),
                n_supporting_read_keys=len(support),
                n_partner_geometry_observed=sum(r["evidence"] == "SA_link_and_partner_geometry_observed"
                                                for r in support))
