"""Read-only targeted split-alignment audit of a saved exact regional BAM graph.

Run first on COLO320DM using --focus-chrom chr6. No evidence thresholds,
breakpoint graph, discovery plan or candidates are changed. All additional pairs
are diagnostic, not new accepted support. The optional target coordinates are
exploratory benchmarks, never used to discover, fetch or accept split links.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from dataclasses import dataclass
import csv
import hashlib
from itertools import combinations
import json
from pathlib import Path
import re
import zipfile

from genomeloom.analysis_job import _same_inputs
from genomeloom.bam_reconstruction import (
    Region, EvidenceSettings, _entry, _exit, _pair, _port_in_regions,
    _reference_connection, _states_for_group, read_bam_evidence_records,
    build_graph_from_records, reconstruct_regional_evidence, MAX_SA_PER_RECORD,
)
from genomeloom.caller_benchmark import endpoint_distance
from genomeloom.evidence_recovery import RecoveryAudit
from genomeloom.junction_evidence import Alignment, alignment_from_cigar, parse_sa_entry
from genomeloom.reconstruction_engine import SearchLimits
from validation.validate_breakpoint_clustering import exact_inventory
from validation.validate_evidence_recovery import check, load_report, report_equal

SCOPE = (
    "Strict saved exact-graph replay, then unfiltered actual mapped regional "
    "record metadata and one bounded SA-directed indexed partner lookup round. "
    "Pairs are diagnostic endpoint observations, not accepted evidence unless "
    "explicitly present in the strict exact replay. SA summaries never form "
    "actual-record pairs. Missing/alternative lookups are not whole-BAM read "
    "completion. Query overlap does not establish microhomology. No sequence "
    "realignment, graph changes, physical classification, specimen/reference "
    "sequence identity check, or biological accuracy validation. Read keys "
    "are distinct RG/name groups, not independent molecules."
)
MAX_RAW_FETCH = 100_000
MAX_LOOKUPS = 2_000
MAX_LOOKUP_FETCH = 200_000
MAX_RAW_REPRESENTATIONS_PER_KEY = 128
MAX_PAIR_COMPARISONS = 500_000
MAX_HINTS = 100_000
MAX_CIGAR_CHARS = 65_536
TARGET_TOLERANCES = (10, 100, 1000, 10000)
# Two strand conventions, 1-based inclusive published intervals converted to
# 0-based interbase L/R boundaries. These illustrative coordinates do NOT
# affect the actual record fetch or eligibility. Both hypotheses are retained.
COLO320DM_TARGETS = {
    "as_listed_chr6_chr16": _pair(("chr6", 382429, "R"), ("chr16", 33431446, "R")),
    "as_listed_chr6_chr8": _pair(("chr6", 256490, "L"), ("chr8", 128762599, "L")),
    "inverted_sign_chr6_chr16": _pair(("chr6", 256490, "L"), ("chr16", 33298149, "L")),
    "inverted_sign_chr6_chr8": _pair(("chr6", 382429, "R"), ("chr8", 128801487, "R")),
}
_CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")


@dataclass(frozen=True)
class RawRecord:
    key: tuple[str, str]
    chrom: str
    start0: int
    end0: int
    flag: int
    mapq: int
    alignment: Alignment | None
    hints: frozenset
    valid_sa: bool
    max_insertion: int
    max_deletion: int

    @property
    def secondary(self):
        return bool(self.flag & 0x100)

    @property
    def primary(self):
        return not (self.flag & (0x100 | 0x800))

    @property
    def invalid_flags(self):
        return bool(self.flag & (0x1 | 0x200 | 0x400))

    @property
    def geometry(self):
        return None if self.alignment is None else self.alignment.geometry

    @property
    def locus(self):
        return self.chrom, self.start0, self.end0, "-" if self.flag & 0x10 else "+"


def raw_record(r, lengths):
    """Metadata only: never copy sequences, qualities, or read IDs to outputs."""
    if r.is_unmapped or not r.query_name or r.query_name == "*":
        return None
    key = str(r.get_tag("RG")) if r.has_tag("RG") else "", r.query_name
    chrom, start, end = r.reference_name, r.reference_start, r.reference_end
    if chrom not in lengths or end is None or not 0 <= start < end <= lengths[chrom]:
        return None
    cigar = r.cigarstring or ""
    if len(cigar) > MAX_CIGAR_CHARS:
        raise ValueError("Detailed CIGAR exceeds audit bound.")
    try:
        a = alignment_from_cigar(chrom, start+1, "-" if r.is_reverse else "+", cigar, r.mapping_quality)
        if a.end0 != end:
            a = None
    except (ValueError, TypeError):
        a = None
    sa = r.get_tag("SA") if r.has_tag("SA") else ""
    valid = isinstance(sa, str) and len(sa) <= 65536
    entries = sa.rstrip(";").split(";") if valid and sa else []
    if len(entries) > MAX_SA_PER_RECORD:
        valid, entries = False, []
    hints = set()
    for entry in entries:
        try:
            hints.add(parse_sa_entry(entry).geometry)
        except (ValueError, TypeError):
            valid = False
    ins = max((int(n) for n, op in _CIGAR.findall(cigar) if op == "I"), default=0)
    dele = max((int(n) for n, op in _CIGAR.findall(cigar) if op == "D"), default=0)
    return RawRecord(key, chrom, start, end, r.flag, r.mapping_quality, a, frozenset(hints), valid, ins, dele)


def overlaps(regions, locus):
    c, s, e = locus[:3]
    return any(r.chrom == c and r.start0 < e and s < r.end0 for r in regions)


def focus_records(groups, focus_regions):
    return {k: rows for k, rows in groups.items()
            if any(not r.secondary and
                   (overlaps(focus_regions, r.locus) or
                    any(overlaps(focus_regions, h) for h in r.hints)) for r in rows)}


def hints_for(rows):
    # Secondary alignments do not supply eligible SA requests.
    return set().union(*(r.hints for r in rows if not r.secondary))


def actual_geometries(rows):
    return {r.geometry for r in rows if not r.secondary and r.geometry is not None}


def raw_reasons(r, settings):
    reasons = []
    if r.secondary:
        reasons.append("secondary")
    if r.invalid_flags:
        reasons.append("excluded_flags")
    if r.alignment is None:
        reasons.append("invalid_detailed_cigar_or_span")
    else:
        if r.mapq == 255 or r.mapq < settings.min_mapq:
            reasons.append("mapq")
        if r.alignment.aligned_bases < settings.min_aligned_bases:
            reasons.append("aligned_length")
    if not r.valid_sa:
        reasons.append("invalid_or_excessive_SA_metadata")
    if r.max_insertion > settings.max_internal_indel:
        reasons.append("internal_insertion_above_limit")
    if r.max_deletion > settings.max_internal_indel:
        reasons.append("internal_deletion_above_limit")
    return reasons


class StrictCapture(RecoveryAudit):
    """Capture existing first-failure state and strict exact link read-key sets."""
    def __init__(self):
        super().__init__()
        self.group_status = {}
        self.support = defaultdict(set)

    def note_group(self, key, rows, why, regions, settings):
        super().note_group(key, rows, why, regions, settings)
        self.group_status[key] = why
        if why != "linked_actual_records":
            return
        ordered, status = _states_for_group(rows, settings, False)
        check(status == why and ordered is not None, "Strict capture could not replay linked group.")
        for a,b in zip(ordered, ordered[1:]):
            p,q = _exit(a.alignment), _entry(b.alignment)
            if not _reference_connection(p,q) and _port_in_regions(p,regions) and _port_in_regions(q,regions):
                self.support[_pair(p,q)].add(key)


def collect_raw(bam, regions, settings):
    """Second, independent regional pass, including low-quality/unsupported records."""
    lengths = dict(zip(bam.references, bam.lengths))
    groups = defaultdict(set)
    fetched = skipped = 0
    for region in regions:
        for record in bam.fetch(region.chrom, region.start0, region.end0):
            fetched += 1
            check(fetched <= min(MAX_RAW_FETCH,settings.max_fetched_records), "Raw fetch exceeded record bound.")
            raw = raw_record(record, lengths)
            if raw is not None:
                groups[raw.key].add(raw)
            else:
                skipped += 1
    return groups, fetched, skipped


def recover_partners(bam, focused, regions):
    """One bounded lookup round for original nonsecondary SA hints only.

    Fetch exact requested reference starts, retain matching RG/name actual
    records at that start (even low quality), and distinguish exact geometry
    from locus-only or other-start-geometry discrepancies. No recursive fetch.
    """
    lengths = dict(zip(bam.references, bam.lengths))
    requests = defaultdict(set)
    missing = {}
    hint_total = 0
    for key, rows in focused.items():
        hints = hints_for(rows)
        hint_total += len(hints)
        check(hint_total <= MAX_HINTS,"Focused SA hint budget exceeded.")
        for h in hints - actual_geometries(rows):
            missing.setdefault(key,set()).add(h)
            if h[0] in lengths and 0 <= h[1] < h[2] <= lengths[h[0]]:
                requests[h[0],h[1]].add(key)
    check(len(requests)<=MAX_LOOKUPS,"SA partner lookup interval count exceeds bound.")
    check(all(len(rows)<=MAX_RAW_REPRESENTATIONS_PER_KEY for rows in focused.values()), "Focused raw representations per key exceed bound.")
    expanded = {key:set(rows) for key,rows in focused.items()}
    fetched = 0
    for (chrom,pos), keys in sorted(requests.items()):
        for record in bam.fetch(chrom,pos,pos+1):
            fetched += 1
            check(fetched <= MAX_LOOKUP_FETCH, "SA partner lookup fetch budget exceeded.")
            if record.reference_start != pos or record.is_secondary or record.is_unmapped:
                continue
            raw = raw_record(record,lengths)
            if raw is not None and raw.key in keys:
                expanded[raw.key].add(raw)
                check(len(expanded[raw.key])<=MAX_RAW_REPRESENTATIONS_PER_KEY,"Recovered raw representations per key exceed bound.")
    rows = []
    for key,hints in missing.items():
        after = actual_geometries(expanded[key])
        loci = {r.locus for r in expanded[key] if not r.secondary}
        starts = {(r.chrom,r.start0) for r in expanded[key] if not r.secondary}
        for h in hints:
            outcome = ("exact_actual_geometry_found" if h in after else
                       "locus_only_no_exact_detailed_geometry" if h[:4] in loci else
                       "same_reference_start_other_actual_representation" if h[:2] in starts else
                       "no_actual_record_found_at_requested_start")
            rows.append((key,h, outcome,overlaps(regions,h)))
    return expanded, rows, {"unique_lookup_starts":len(requests),"lookup_fetched_record_occurrences":fetched,
                            "original_distinct_key_hint_pairs":hint_total}


def record_sort(r):
    a = r.alignment
    return (a.qstart,a.qend,a.geometry,a.cigar,r.flag,r.mapq,tuple(sorted(r.hints)),r.valid_sa)


def diagnostic_pairs(focused, expanded, focus_regions, regions, settings, strict, strict_inventory):
    """Potential actual pairs. Keep even query overlap/gap and low quality;
    never promote them to accepted edges. Ambiguous query-order pairs do
    not receive directional endpoints. Deduplicate raw representations.
    """
    pair_rows = []
    rejected_order = set()
    tested = 0
    keys = sorted(expanded)
    ids = {key:f"R{i:05d}" for i,key in enumerate(keys,1)}
    for key in keys:
        original = focused[key]
        rows = [r for r in expanded[key] if not r.secondary and r.alignment is not None]
        rows.sort(key=record_sort)
        geometry_counts = Counter(r.geometry for r in rows)
        geometries = set(geometry_counts)
        ordered_geometries = sorted(geometries,key=lambda g:(g[4],g[5],g))
        order_index = {g:i for i,g in enumerate(ordered_geometries)}
        for x,y in combinations(rows,2):
            tested += 1
            check(tested <= MAX_PAIR_COMPARISONS,"Actual-record pair comparison budget exceeded.")
            if x.chrom == y.chrom or not (overlaps(focus_regions,x.locus) or overlaps(focus_regions,y.locus)):
                continue
            a,b = x.alignment,y.alignment
            if a.qstart >= b.qstart or a.qend >= b.qend:
                rejected_order.add(key)
                continue
            p,q = _exit(a), _entry(b)
            pair = _pair(p,q)
            gap = b.qstart-a.qend
            adjacent = order_index[y.geometry] == order_index[x.geometry]+1
            rx,ry = raw_reasons(x,settings),raw_reasons(y,settings)
            reciprocal = y.geometry in x.hints and x.geometry in y.hints
            in_regions = _port_in_regions(p,regions) and _port_in_regions(q,regions)
            failure = sorted(set(rx+ry))
            if a.qlength != b.qlength: failure.append("inconsistent_query_length")
            if gap < 0: failure.append("query_overlap")
            if gap > settings.max_query_gap: failure.append("query_gap_above_limit")
            if not reciprocal: failure.append("no_reciprocal_SA_geometry")
            if not adjacent: failure.append("not_adjacent_in_observed_query_order")
            if geometry_counts[x.geometry]>1 or geometry_counts[y.geometry]>1:
                failure.append("multiple_record_representations_per_geometry")
            if not in_regions: failure.append("boundary_outside_saved_regions")
            strict_member = key in strict.support.get(pair,())
            if strict_member:
                strict_status = ("accepted_exact" if strict_inventory[pair] >= settings.min_variant_read_keys
                                 else "below_threshold_exact")
            else:
                strict_status = "not_in_strict_exact_pair_support"
            group_status = strict.group_status.get(key,"no_eligible_geometry_in_saved_fetch")
            origin = "regional_actual_records" if x in original and y in original else "includes_SA_lookup_actual_record"
            pair_rows.append(dict(audit_read_id=ids[key],boundary_a=pair[0],boundary_b=pair[1],
                                  query_gap_bp=gap,early_query=[a.qstart,a.qend,a.qlength],
                                  late_query=[b.qstart,b.qend,b.qlength],early_ref=[a.chrom,a.start0,a.end0,a.strand],
                                  late_ref=[b.chrom,b.start0,b.end0,b.strand],
                                  early_mapq=x.mapq,late_mapq=y.mapq,
                                  early_aligned_bp=a.aligned_bases,late_aligned_bp=b.aligned_bases,
                                  early_max_insertion_bp=x.max_insertion,early_max_deletion_bp=x.max_deletion,
                                  late_max_insertion_bp=y.max_insertion,late_max_deletion_bp=y.max_deletion,
                                  early_primary=x.primary,late_primary=y.primary,
                                  early_SA_reports_late=y.geometry in x.hints,late_SA_reports_early=x.geometry in y.hints,
                                  both_boundaries_in_saved_regions=in_regions,origin=origin,
                                  pair_diagnostic_failures=sorted(set(failure)),
                                  baseline_group_status=group_status,baseline_exact_status=strict_status))
    # Account for every strict cross-region link involving the focus regions,
    # even if raw diagnostics use more conservative order definitions.
    strict_links = {}
    for pair,members in strict.support.items():
        if pair[0][0]!=pair[1][0] and any(_port_in_regions(p,focus_regions) for p in pair):
            strict_links[pair]=members
    seen = defaultdict(set)
    for row in pair_rows:
        if row["baseline_exact_status"]!="not_in_strict_exact_pair_support" and row["origin"]=="regional_actual_records":
            seen[row["boundary_a"],row["boundary_b"]].add(row["audit_read_id"])
    check(all(seen[p]=={ids[k] for k in members} for p,members in strict_links.items()),
          "Raw diagnostic pairs failed to account for strict focus support.")
    return pair_rows, {"tested_record_representation_pairs":tested,
                       "read_keys_with_ambiguous_cross_chrom_query_order":len(rejected_order)}


def summarize_pairs(rows):
    def pair(r):return r["boundary_a"],r["boundary_b"]
    grouped = defaultdict(list)
    for row in rows:
        grouped[pair(row)].append(row)
    summary = []
    for p,items in grouped.items():
        def keyset(pred):return {r["audit_read_id"] for r in items if pred(r)}
        reason_sets=defaultdict(set)
        group_sets=defaultdict(set)
        for r in items:
            for x in r["pair_diagnostic_failures"]:reason_sets[x].add(r["audit_read_id"])
            group_sets[r["baseline_group_status"]].add(r["audit_read_id"])
        regional=keyset(lambda r:r["origin"]=="regional_actual_records")
        lookup=keyset(lambda r:r["origin"]!="regional_actual_records")
        summary.append(dict(boundary_a=p[0],boundary_b=p[1],distinct_actual_read_keys=len(keyset(lambda r:True)),
                            regional_actual_read_keys=len(regional),lookup_only_read_keys=len(lookup-regional),
                            strict_accepted_read_keys=len(keyset(lambda r:r["baseline_exact_status"]=="accepted_exact")),
                            strict_below_threshold_read_keys=len(keyset(lambda r:r["baseline_exact_status"]=="below_threshold_exact")),
                            exact_reciprocal_SA_read_keys=len(keyset(lambda r:r["early_SA_reports_late"] and r["late_SA_reports_early"])),
                            pair_with_no_diagnostic_failures_read_keys=len(keyset(lambda r:not r["pair_diagnostic_failures"])),
                            reason_read_key_counts={k:len(v) for k,v in sorted(reason_sets.items())},
                            baseline_group_read_key_counts={k:len(v) for k,v in sorted(group_sets.items())}))
    return sorted(summary,key=lambda x:(-x["distinct_actual_read_keys"],x["boundary_a"],x["boundary_b"]))


def hint_pair_observations(focused, expanded, focus_regions):
    """Actual-to-SA reported adjacency hypotheses, explicitly not actual pairs."""
    output=[]
    checked=0
    for i,key in enumerate(sorted(expanded),1):
        aid=f"R{i:05d}"
        after=actual_geometries(expanded[key])
        before=actual_geometries(focused[key])
        for r in focused[key]:
            if r.secondary or r.alignment is None:
                continue
            a=r.alignment
            for h in r.hints:
                checked+=1
                check(checked<=MAX_HINTS,"Actual-to-SA hint-pair work limit exceeded.")
                c,start,end,strand,qs,qe,ql=h
                if c==a.chrom or not (overlaps(focus_regions,r.locus) or overlaps(focus_regions,h)):
                    continue
                if a.qstart<qs and a.qend<qe:
                    oriented=(_exit(a),(c,start,"L") if strand=="+" else (c,end,"R"))
                    gap=qs-a.qend
                elif qs<a.qstart and qe<a.qend:
                    oriented=((c,end,"R") if strand=="+" else (c,start,"L"),_entry(a))
                    gap=a.qstart-qe
                else:
                    continue
                p,q=_pair(*oriented)
                output.append(dict(audit_read_id=aid,boundary_a=p,boundary_b=q,
                    SA_reported_query_gap_bp=gap,SA_reported_query_length_agrees=(ql==a.qlength),
                    exact_partner_actual_in_saved_regions=(h in before),
                    exact_partner_actual_after_lookup=(h in after)))
    # Deduplicate identical hint hypotheses (including reciprocal observations).
    unique={tuple(r.items()):r for r in output}
    return sorted(unique.values(),key=lambda r:(r["audit_read_id"],r["boundary_a"],r["boundary_b"],
                  r["SA_reported_query_gap_bp"],r["SA_reported_query_length_agrees"],
                  r["exact_partner_actual_in_saved_regions"],r["exact_partner_actual_after_lookup"]))


def summarize_targets(rows, strict_inventory, settings, targets, hint_pairs=()):
    """Actual pair distances and strict exact matches; do not aggregate into evidence."""
    result = []
    for label,p in targets.items():
        for tol in TARGET_TOLERANCES:
            def within(q):
                d = endpoint_distance(p,q)
                return d is not None and d<=tol
            hits = [r for r in rows if within((r["boundary_a"],r["boundary_b"]))]
            hints = [r for r in hint_pairs if within((r["boundary_a"],r["boundary_b"]))]
            def keys(cond):return {r["audit_read_id"] for r in hits if cond(r)}
            regional=keys(lambda r:r["origin"]=="regional_actual_records")
            recovery=keys(lambda r:r["origin"]!="regional_actual_records")
            failures=defaultdict(set)
            groups=defaultdict(set)
            for hit in hits:
                for why in hit["pair_diagnostic_failures"]:failures[why].add(hit["audit_read_id"])
                groups[hit["baseline_group_status"]].add(hit["audit_read_id"])
            result.append(dict(target=label,boundary_a=p[0],boundary_b=p[1],evaluation_bp=tol,
                               actual_pair_read_keys=len(keys(lambda r:True)),regional_actual_read_keys=len(regional),
                               lookup_only_read_keys=len(recovery-regional),distinct_actual_boundary_pairs=len({(r["boundary_a"],r["boundary_b"]) for r in hits}),
                               strict_accepted_matching_pairs=sum(n>=settings.min_variant_read_keys for q,n in strict_inventory.items() if within(q)),
                               strict_below_threshold_matching_pairs=sum(n<settings.min_variant_read_keys for q,n in strict_inventory.items() if within(q)),
                               strict_matching_actual_read_keys=len(keys(lambda r:r["baseline_exact_status"]!="not_in_strict_exact_pair_support")),
                               SA_hint_pair_read_keys=len({r["audit_read_id"] for r in hints}),
                               SA_hint_pair_read_keys_with_unverified_partner=len({r["audit_read_id"] for r in hints if not r["exact_partner_actual_after_lookup"]}),
                               reason_read_key_counts={k:len(v) for k,v in sorted(failures.items())},
                               baseline_group_read_key_counts={k:len(v) for k,v in sorted(groups.items())}))
    return result


def write_tsv(path, rows, empty_fields):
    fields=list(rows[0]) if rows else empty_fields
    with path.open("x",newline="",encoding="utf-8") as f:
        writer=csv.DictWriter(f,fieldnames=fields,delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow({k:json.dumps(v,allow_nan=False) if isinstance(v,(tuple,list,dict)) else v for k,v in row.items()})


def validate(bam_path,bundle,out,focus_chrom,confirmed=False):
    check(confirmed is True,"Explicit BAM confirmation required.")
    out=Path(out)
    check(not out.exists(),"Choose a new output directory.")
    bundle=Path(bundle)
    check(bundle.stat().st_size<=64*1024**2,"Input archive exceeds bound.")
    with zipfile.ZipFile(bundle) as z:
        names=z.namelist()
    choices=[n for n in ("expanded_report_0bp.json","report_0bp.json","exact_reconstruction.json") if n in names]
    check(len(choices)==1,"Supply exactly one saved exact baseline report.")
    baseline=load_report(bundle,choices[0])
    ev0=baseline["bam_evidence"]
    graph=baseline["source_graph"]
    settings=EvidenceSettings(**ev0["settings"])
    limits=SearchLimits(**baseline["limits"])
    check(settings.breakpoint_tolerance_bp==0,"Exact-mode report required.")
    focus_regions=[Region(**r) for r in ev0["regions"] if r["chrom"]==focus_chrom]
    check(bool(focus_regions),"Focus chromosome must occur in saved regional plan.")
    strict=StrictCapture()
    print("Replaying strict original regional evidence and candidate search…",flush=True)
    records,regions,provenance=read_bam_evidence_records(
        bam_path,[Region(**r) for r in ev0["regions"]],confirmed=True,settings=settings,audit=strict)
    source=provenance["source"]
    check(source["bam_header_sha256"]==ev0["source"]["bam_header_sha256"]
          and all(source["input_stamps"][k]["bytes"]==ev0["source"]["input_stamps"][k]["bytes"] for k in ("bam","bai")),
          "BAM header or BAM/BAI byte sizes differ from the saved source.")
    ev=build_graph_from_records(records,regions,sample=graph["sample"],assembly=graph["assembly"],
                                settings=settings,audit=strict,**provenance)
    report_equal(reconstruct_regional_evidence(ev,limits),baseline)
    strict.finish(ev)
    inventory=exact_inventory(ev0)
    check({p:len(keys) for p,keys in strict.support.items()}==inventory,"All strict exact variant read-key totals must replay.")
    print("Saved exact graph, candidate and strict pair support replay: PASS",flush=True)
    del records
    import pysam
    check(_same_inputs(source["input_stamps"]),"BAM/BAI changed before raw audit.")
    with pysam.AlignmentFile(source["input_stamps"]["bam"]["path"],"rb",require_index=True,
                             index_filename=source["input_stamps"]["bai"]["path"]) as bam:
        check(hashlib.sha256(str(bam.header).encode()).hexdigest()==source["bam_header_sha256"],"Raw audit BAM header changed.")
        groups,fetched,skipped=collect_raw(bam,regions,settings)
        check(fetched==ev0["diagnostics"]["fetched_records"],"Raw fetch count differs from the saved graph.")
        focused=focus_records(groups,focus_regions)
        del groups
        print(f"Focused read keys: {len(focused)} | fetching missing SA-reported reference starts once…",flush=True)
        expanded,hint_rows,lookup=recover_partners(bam,focused,regions)
    check(_same_inputs(source["input_stamps"]),"BAM/BAI changed during raw audit.")
    pairs,diag=diagnostic_pairs(focused,expanded,focus_regions,regions,settings,strict,inventory)
    pair_summary=summarize_pairs(pairs)
    targets=COLO320DM_TARGETS if (graph["sample"],graph["assembly"],focus_chrom)==("COLO320DM","GRCh37","chr6") else {}
    hint_pairs=hint_pair_observations(focused,expanded,focus_regions)
    target_summary=summarize_targets(pairs,inventory,settings,targets,hint_pairs)
    hint_counts=Counter()
    hint_keysets=defaultdict(set)
    for key,h,outcome,local in hint_rows:
        category=("overlaps_saved_region" if local else "outside_saved_regions")+":"+outcome
        hint_counts[category]+=1;hint_keysets[category].add(key)
    reasons=defaultdict(set)
    for key,rows in focused.items():
        for r in rows:
            for reason in raw_reasons(r,settings):reasons[reason].add(key)
    summary=dict(scope=SCOPE,sample=graph["sample"],assembly=graph["assembly"],focus_chrom=focus_chrom,
                  focus_regions=[vars(r) for r in focus_regions],source_header_sha256=source["bam_header_sha256"],
                  source_bam_bytes=source["input_stamps"]["bam"]["bytes"],
                  source_bai_bytes=source["input_stamps"]["bai"]["bytes"],
                  source_graph_sha256=baseline["graph_sha256"],saved_exact_candidates=baseline["n_candidates"],
                  input_archive_sha256=hashlib.sha256(bundle.read_bytes()).hexdigest(),saved_report=choices[0],
                  thresholds=ev0["settings"],raw_fetch_record_occurrences=fetched,
                  raw_unmapped_missing_name_or_unsupported_span_occurrences=skipped,
                  focused_read_keys=len(focused),
                  focused_keys_with_actual_focus_record=sum(any(not r.secondary and overlaps(focus_regions,r.locus) for r in rows) for rows in focused.values()),
                  focused_keys_with_only_SA_focus_hint=sum(not any(not r.secondary and overlaps(focus_regions,r.locus) for r in rows) for rows in focused.values()),
                  focused_keys_with_unparsed_actual_alignment=sum(any(not r.secondary and r.alignment is None for r in rows) for rows in focused.values()),
                  focused_read_key_rejection_counts={k:len(v) for k,v in sorted(reasons.items())},
                  focused_strict_first_group_status=dict(sorted(Counter(strict.group_status.get(k,"no_eligible_geometry_in_saved_fetch") for k in focused).items())),
                  **lookup,missing_SA_key_geometry_pairs=len(hint_rows),
                  missing_SA_outcomes=dict(sorted(hint_counts.items())),
                  missing_SA_outcome_distinct_read_keys={k:len(v) for k,v in sorted(hint_keysets.items())},
                  actual_to_SA_hint_pair_observations=len(hint_pairs),
                  actual_pair_observations=len(pairs),actual_distinct_boundary_pairs=len(pair_summary),
                  actual_distinct_pair_read_keys=len({r["audit_read_id"] for r in pairs}),**diag,
                  target_convention="1-based inclusive published intervals; both literal and individually inverted strand hypotheses (unverified).",
                  evaluation_tolerances=list(TARGET_TOLERANCES),
                  target_results=target_summary)
    out.mkdir(parents=True,exist_ok=False)
    (out/"audit.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")
    write_tsv(out/"actual_pair_observations.tsv",pairs,["audit_read_id","boundary_a","boundary_b"])
    write_tsv(out/"actual_pair_summary.tsv",pair_summary,["boundary_a","boundary_b","distinct_actual_read_keys"])
    write_tsv(out/"SA_hint_pair_observations.tsv",hint_pairs,["audit_read_id","boundary_a","boundary_b"])
    write_tsv(out/"published_target_summary.tsv",target_summary,["target","boundary_a","boundary_b","evaluation_bp"])
    print("Actual cross-chromosome pairs:",len(pair_summary),"| distinct focus-link read keys:",summary["actual_distinct_pair_read_keys"])
    print("Missing SA lookup outcomes:",summary["missing_SA_outcomes"])
    for row in target_summary:
        if row["evaluation_bp"] in (10,1000,10000):
            print(row["target"],row["evaluation_bp"],"bp | actual read keys",row["actual_pair_read_keys"],
                  "| strict accepted/below pairs",row["strict_accepted_matching_pairs"],row["strict_below_threshold_matching_pairs"],
                  "| SA hint keys with unverified partner",row["SA_hint_pair_read_keys_with_unverified_partner"])
    print("TARGETED LINK AUDIT COMPLETED — no graph changes or biological validation.")
    print("Output:",out)
    return summary


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--bam",type=Path,required=True)
    p.add_argument("--bundle",type=Path,required=True,help="Saved adaptive, breakpoint or dosage archive with exact report.")
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--focus-chrom",required=True)
    p.add_argument("--confirm-bam",action="store_true",required=True)
    a=p.parse_args()
    validate(a.bam,a.bundle,a.out,a.focus_chrom,a.confirm_bam)
