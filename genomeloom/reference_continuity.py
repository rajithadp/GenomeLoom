"""Opt-in bounded CIGAR reference-continuity development policy.

Developed after GL-EXT-035 truth evaluation. Not independently validated.
No discovery, dosage, terminal inference, recovered-link scenarios, or
physical topology classification. The ordinary evidence builder is unchanged
unless the private experimental switch is explicitly selected.
"""
from __future__ import annotations

from collections import defaultdict
import re

METHOD = "GenomeLoom experimental bounded reference continuity v1"
SCOPE = (
    "Development-only coherent 20 bp graph rebuild from original detailed "
    "BAM records. Preserve exact uninterrupted anchors; additional reference "
    "support requires bounded local CIGAR indels and matched bases on both "
    "flanks in one eligible, unblocked record. Recompute ordered read "
    "constraints using the same policy. Background reads can support genomic "
    "continuity without establishing amplified molecule continuity. No "
    "terminal trimming, calibrated copy number, or physical ecDNA call."
)
ANCHOR = 20
FLANK = 50
MAX_SINGLE_INDEL = 10
MAX_TOTAL_INDEL = 20
_CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")
FIXTURE_SCOPE = "Post-hoc policy developed using GL-EXT-035; independent validation pending."


def policy():
    """Return a fresh provenance dictionary; no mutable global settings."""
    return dict(anchor=ANCHOR, flank=FLANK, max_single_indel=MAX_SINGLE_INDEL,
                max_total_indel=MAX_TOTAL_INDEL, reject_straddling_deletion=True,
                preserve_original_contiguous_anchors=True,
                scope=FIXTURE_SCOPE)


def reference_support_class(record, pos, anchor=ANCHOR):
    """Classify one vetted, detailed record; do not combine alignments.

    M, = and X are reference-aligned columns, not asserted sequence identity.
    Count the full length of any D intersecting the window and any I placed
    within it. A D spanning both sides of the cut is excluded. Preserve the
    old exact anchor rule before considering the permissive alternative.
    Caller remains responsible for blocked read keys and record deduplication.
    """
    if anchor != ANCHOR or type(anchor) is not int:
        raise ValueError("Bounded reference continuity requires the frozen 20 bp anchor.")
    if not record.structural_eligible or record.alignment.coordinate_basis != "record_CIGAR":
        return None
    if any(a <= pos-anchor and b >= pos+anchor for a,b in record.matched_blocks):
        return "Contiguous_anchor"
    lo, hi = pos-FLANK, pos+FLANK
    a = record.alignment
    if a.start0 > pos-anchor or a.end0 < pos+anchor:
        return None

    def matched(x, y):
        return sum(max(0, min(b,y)-max(s,x)) for s,b in record.matched_blocks)

    if matched(lo,pos) < anchor or matched(pos,hi) < anchor:
        return None
    cursor = a.start0
    total = consumed = 0
    for m in _CIGAR.finditer(a.cigar):
        if m.start() != consumed:
            return None
        consumed = m.end()
        n, op = int(m[1]), m[2]
        if n <= 0:
            return None
        if op in "M=X":
            cursor += n
        elif op == "D":
            if cursor < hi and cursor+n > lo:
                if n > MAX_SINGLE_INDEL or cursor < pos < cursor+n:
                    return None
                total += n
            cursor += n
        elif op == "I":
            if lo <= cursor < hi:
                if n > MAX_SINGLE_INDEL:
                    return None
                total += n
        elif op not in "SH":
            return None
        if total > MAX_TOTAL_INDEL:
            return None
    if consumed != len(a.cigar) or cursor != a.end0:
        return None
    return "Bounded_local_indels"


def verify_reference_inventory(records, blocked_keys, evidence, settings):
    """Replay distinct-key counts independently of graph construction.

    Same frozen predicate, independent evidence accounting (not independent
    biological validation). Include conflicts and exclude blocked records.
    """
    if settings.reference_anchor != ANCHOR:
        raise ValueError("Unexpected reference anchor.")
    seen, conflicts, blocked = {}, set(), set(blocked_keys)
    for r in records:
        a = r.alignment
        if a.mapq == 255 or a.mapq < settings.min_mapq or a.aligned_bases < settings.min_aligned_bases:
            blocked.add(r.read_key)
            continue
        key = (r.read_key, a.geometry)
        if key in conflicts:
            continue
        if key in seen and seen[key] != r:
            blocked.add(r.read_key)
            conflicts.add(key)
            del seen[key]
        else:
            seen[key] = r
    seg = evidence["graph"]["segments"]
    cuts = {(s["chrom"],s["end0"]) for s in seg} & {(s["chrom"],s["start0"]) for s in seg}
    by_chrom = defaultdict(list)
    for chrom,pos in sorted(cuts):
        by_chrom[chrom].append(pos)
    keys, exact = defaultdict(set), defaultdict(set)
    for r in seen.values():
        if not r.structural_eligible or r.read_key in blocked:
            continue
        chrom = r.alignment.chrom
        for pos in by_chrom[chrom]:
            kind = reference_support_class(r,pos,settings.reference_anchor)
            if kind is not None:
                keys[chrom,pos].add(r.read_key)
                if kind == "Contiguous_anchor":
                    exact[chrom,pos].add(r.read_key)
    expected = {(c,p):(len(keys[c,p]),len(exact[c,p]),len(keys[c,p]-exact[c,p]))
                for c,p in cuts if len(keys[c,p]) >= settings.min_reference_read_keys}
    observed = {(j["boundary_a"][0],j["boundary_a"][1]):(
        j["n_distinct_read_keys"],j["n_contiguous_read_keys"],j["n_bounded_only_read_keys"])
        for j in evidence["junction_evidence"] if j["kind"] == "reference"}
    if expected != observed or evidence["diagnostics"].get("reference_boundaries_below_support",0) != len(cuts)-len(expected):
        raise ValueError("Bounded reference support inventory replay differs.")
    return dict(internal_cuts=len(cuts), supported_cuts=len(expected), status="PASS")


def rebuild_from_saved_coherent(bam, saved, *, confirmed=False):
    """Replay one saved coherent scenario and perform an opt-in bounded rebuild.

    No truth, hidden material, or externally supplied graph edges are read.
    Original variants, segmentation and depth must be identical. Reference
    and ordered read evidence are rebuilt, not appended to the saved graph.
    """
    if confirmed is not True:
        raise ValueError("Explicitly opt into experimental bounded reference continuity.")
    from genomeloom.analysis_job import _same_inputs
    from genomeloom.bam_reconstruction import Region, read_bam_evidence_records, build_graph_from_records
    from genomeloom.experimental_protocol import PORT_TOLERANCE_BP
    from genomeloom.linked_reconstruction import SETTINGS, LIMITS, independent_reference_check
    from genomeloom.reference_run_search import reconstruct_reference_runs

    old = saved["evidence"]
    original_report = saved["report"]
    regions = [Region(**r) for r in old["regions"]]
    records, regions, provenance = read_bam_evidence_records(bam,regions,confirmed=True,settings=SETTINGS)
    args = dict(sample=old["graph"]["sample"], assembly=old["graph"]["assembly"], settings=SETTINGS, **provenance)
    baseline = build_graph_from_records(records,regions,**args,_experimental_port_tolerance=PORT_TOLERANCE_BP)
    independent_reference_check(records,provenance["blocked_keys"],baseline,SETTINGS)
    for key in ("method","scope","settings","regions","graph","segment_depth","junction_evidence","chain_evidence",
                "below_threshold_variant_links","coherent_port_projection"):
        if baseline[key] != old[key]:
            raise ValueError(f"Frozen coherent evidence mismatch: {key}")
    baseline_report = reconstruct_reference_runs(baseline["graph"],LIMITS,regions=baseline["regions"])
    if baseline_report != original_report:
        raise ValueError("Frozen coherent search report mismatch.")
    trial = build_graph_from_records(records,regions,**args,_experimental_port_tolerance=PORT_TOLERANCE_BP,
                                     _experimental_reference_continuity=True)
    if trial["graph"]["segments"] != baseline["graph"]["segments"] or trial["segment_depth"] != baseline["segment_depth"]:
        raise ValueError("Bounded continuity changed segment geometry or depth.")
    def variants(ev):
        return [r for r in ev["junction_evidence"] if r["kind"] == "variant"]
    if variants(trial) != variants(baseline):
        raise ValueError("Bounded continuity changed variant evidence.")
    if trial["below_threshold_variant_links"] != baseline["below_threshold_variant_links"]:
        raise ValueError("Bounded continuity changed excluded variant links.")
    inventory = verify_reference_inventory(records,provenance["blocked_keys"],trial,SETTINGS)
    report = reconstruct_reference_runs(trial["graph"],LIMITS,regions=trial["regions"])
    if not _same_inputs(provenance["source"]["input_stamps"]):
        raise ValueError("BAM or index changed during replay.")
    return dict(schema_version=1,method=METHOD,scope=SCOPE,policy=policy(),
                validation_status="Posthoc_development_not_independently_validated",
                baseline_replay="PASS",baseline_graph_sha256=baseline_report["graph_sha256"],
                baseline_counts=dict(circles=baseline_report["n_circular_candidates"],opens=baseline_report["n_open_candidates"],
                                     ordered_constraints=len(baseline["graph"]["chains"])),
                reference_inventory_replay=inventory,evidence=trial,report=report,
                physical_localisation="Not_assessed")
