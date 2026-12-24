"""Experimental, read-only CIGAR overlap geometry.

Enumerate correlated query cuts, not independently movable breakends. Require
ungapped aligned-base runs at both junction ends and preserve all other strict
group constraints. No reference sequence or microhomology verification, no
chosen breakpoint, no graph mutation, and no new accepted support.
"""
from __future__ import annotations

from collections import Counter, defaultdict
from dataclasses import dataclass
import re

from genomeloom.bam_reconstruction import (
    MAX_RECORDS_PER_KEY, _entry, _exit, _pair, _port_in_regions,
    _reference_connection,
)

OVERLAP_LIMITS = (1, 2, 5, 10)
SCOPE = (
    "Experimental original-region actual-record CIGAR geometry audit. "
    "Complete strict read groups except bounded query overlap; all candidate "
    "cuts retained as correlated coordinate pairs. M/=/X denotes aligned "
    "columns, not confirmed sequence identity or microhomology. Compatibility "
    "support across alternative cuts is non-additive. No graph changes, "
    "realignment, missing-partner rescue, biological classification or accuracy validation."
)
_CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")


@dataclass(frozen=True)
class OverlapTransition:
    transition_index: int
    overlap_bp: int
    query_cut_start0: int
    query_cut_end0: int  # inclusive boundary
    observed_pair: tuple
    # In query-cut order; correlation between both breakends is preserved.
    cut_pairs: tuple


def _terminal_aligned_run(alignment, end):
    """Continuous aligned columns from original-query end (including M and X)."""
    ops = [(int(n), op) for n, op in _CIGAR.findall(alignment.cigar)
           if op not in "SH"]
    if (end == "right") == (alignment.strand == "+"):
        ops.reverse()
    total = 0
    for n, op in ops:
        if op not in "M=X":
            break
        total += n
    return total


def _move_inward(port, n):
    chrom, pos, side = port
    return chrom, pos + (n if side == "L" else -n), side


def resolve_group(rows, settings, regions, max_overlap_bp):
    """Return possible overlap transitions and reason; never alter records.

    Input is the original graph builder's unique eligible group, not SA-only
    records. The caller must pass only unblocked groups that failed strict
    query order/gap. Recheck all group criteria, including later reciprocal
    links that strict first-failure logic may not have visited.
    """
    if type(max_overlap_bp) is not int or max_overlap_bp not in OVERLAP_LIMITS:
        raise ValueError("Choose one of 1, 2, 5, 10 bp overlap.")
    if not 2 <= len(rows) <= MAX_RECORDS_PER_KEY:
        return (), "record_count"
    if any(not r.structural_eligible or r.alignment.coordinate_basis != "record_CIGAR"
           or r.alignment.mapq == 255 or r.alignment.mapq < settings.min_mapq
           or r.alignment.aligned_bases < settings.min_aligned_bases for r in rows):
        return (), "ineligible_record"
    if sum(r.primary for r in rows) != 1:
        return (), "ambiguous_primary"
    ordered = sorted(rows, key=lambda r: (r.alignment.qstart, r.alignment.qend,
                                          r.alignment.geometry))
    aa = [r.alignment for r in ordered]
    geom = {a.geometry for a in aa}
    if len(geom) != len(aa) or len({a.qlength for a in aa}) != 1:
        return (), "ambiguous_geometry_or_length"
    if any(r.sa_geometries - geom for r in ordered):
        return (), "missing_actual_partner"

    overlaps = []
    left_trim = [0] * len(aa)
    right_trim = [0] * len(aa)
    for i, (r, s) in enumerate(zip(ordered, ordered[1:])):
        a, b = r.alignment, s.alignment
        if not (a.qstart < b.qstart and a.qend < b.qend):
            return (), "nonmonotone_or_contained"
        if b.geometry not in r.sa_geometries or a.geometry not in s.sa_geometries:
            return (), "missing_reciprocal_SA"
        gap = b.qstart - a.qend
        if gap > settings.max_query_gap:
            return (), "query_gap_above_limit"
        if gap >= 0:
            continue
        overlap = -gap
        if overlap > max_overlap_bp:
            return (), "overlap_above_limit"
        # Ensure EVERY cut, including either extreme, leaves the declared
        # anchor on the original-query-facing terminal aligned run.
        anchor = settings.reference_anchor
        if (_terminal_aligned_run(a, "right") < overlap + anchor or
                _terminal_aligned_run(b, "left") < overlap + anchor):
            return (), "terminal_ungapped_anchor_insufficient"
        right_trim[i] = left_trim[i+1] = overlap
        overlaps.append((i, overlap))

    if not overlaps:
        return (), "no_overlap"
    # Simultaneous worst-case trims at both ends must preserve the original
    # aligned-length threshold, prevent crossing cuts and retain anchor space.
    for i, a in enumerate(aa):
        trim = left_trim[i] + right_trim[i]
        if (a.aligned_bases - trim < settings.min_aligned_bases or
                a.qend - a.qstart - trim < settings.reference_anchor):
            return (), "retained_alignment_too_short"

    transitions = []
    for i, n in overlaps:
        a, b = aa[i:i+2]
        x, y = _exit(a), _entry(b)
        pairs = []
        for offset in range(n+1):
            # Cut c=b.qstart+offset: remove n-offset bases from early
            # alignment and offset bases from late alignment. This is exact
            # CIGAR-column projection under the checked ungapped terminal runs.
            p = _move_inward(x, n-offset)
            q = _move_inward(y, offset)
            if not (_port_in_regions(p, regions) and _port_in_regions(q, regions)):
                return (), "cut_outside_declared_regions"
            if _reference_connection(p, q):
                return (), "reference_contiguous_choice"
            pairs.append(_pair(p, q))
        transitions.append(OverlapTransition(i+1, n, b.qstart, a.qend,
                                             _pair(x,y), tuple(pairs)))
    return tuple(transitions), "geometrically_compatible"


def audit_scenario(groups, strict_support, regions, settings, limit, read_ids):
    """Summarize only original strict query-order failures.

    Each family is the complete unordered SET of correlated alternatives for
    one transition. Reverse read orientation yields the same family. Exact
    compatible support is a union per read key and is NOT accepted graph
    support; different alternative pairs can reuse the same read.
    """
    status = Counter()
    compatible = defaultdict(set)
    families = defaultdict(set)
    raw = defaultdict(set)
    family_raw = defaultdict(set)
    observations = []
    accepted_groups = set()
    for key, rows in sorted(groups.items()):
        transitions, reason = resolve_group(rows, settings, regions, limit)
        status[reason] += 1
        if not transitions:
            continue
        accepted_groups.add(key)
        for t in transitions:
            family = tuple(sorted(set(t.cut_pairs)))
            families[family].add(key)
            raw[t.observed_pair].add(key)
            family_raw[family].add(t.observed_pair)
            for p in family:
                compatible[p].add(key)
            observations.append(dict(
                audit_read_id=read_ids[key], transition_index=t.transition_index,
                overlap_bp=t.overlap_bp, query_cut_start0=t.query_cut_start0,
                query_cut_end0_inclusive=t.query_cut_end0,
                observed_pair=t.observed_pair, correlated_cut_pairs_in_query_order=t.cut_pairs))
    threshold = settings.min_variant_read_keys
    pair_rows = []
    for p, keys in sorted(compatible.items()):
        baseline = strict_support.get(p, set())
        union = baseline | keys
        pair_rows.append(dict(boundary_a=p[0], boundary_b=p[1],
            n_overlap_compatible_read_keys=len(keys),
            n_strict_exact_read_keys=len(baseline),
            n_distinct_union_read_keys=len(union),
            strict_threshold_already_met=len(baseline)>=threshold,
            hypothetical_union_meets_threshold=len(union)>=threshold,
            interchromosomal=p[0][0]!=p[1][0]))
    family_rows = [dict(correlated_alternatives=f, observed_pairs=sorted(family_raw[f]),
                        n_distinct_overlap_read_keys=len(keys),
                        overlap_keys_meet_threshold=len(keys)>=threshold,
                        interchromosomal=any(p[0][0]!=p[1][0] for p in f))
                   for f, keys in sorted(families.items())]
    raw_rows = [dict(boundary_a=p[0], boundary_b=p[1], n_distinct_overlap_read_keys=len(keys),
                     interchromosomal=p[0][0]!=p[1][0])
                for p, keys in sorted(raw.items())]
    summary = dict(max_overlap_bp=limit, strict_query_failure_groups=len(groups),
        geometrically_compatible_groups=len(accepted_groups),
        overlap_transitions=len(observations), distinct_observed_overlap_pairs=len(raw),
        recurrent_observed_overlap_pairs=sum(len(k)>=threshold for k in raw.values()),
        distinct_correlated_families=len(families),
        recurrent_correlated_families=sum(x["overlap_keys_meet_threshold"] for x in family_rows),
        recurrent_interchromosomal_families=sum(x["overlap_keys_meet_threshold"] and
                                              x["interchromosomal"] for x in family_rows),
        compatible_exact_pair_hypotheses=len(pair_rows),
        hypothetical_new_threshold_pair_hypotheses=sum(
            x["hypothetical_union_meets_threshold"] and not x["strict_threshold_already_met"]
            for x in pair_rows),
        group_dispositions=dict(sorted(status.items())))
    return summary, observations, raw_rows, family_rows, pair_rows
