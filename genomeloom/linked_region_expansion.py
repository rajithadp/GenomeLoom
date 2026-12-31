"""Opt-in bounded structural read-linked region planning.

Promote recurrent, actual-record-backed split alignments only into proposed
search regions, not accepted graph edges. The strict and local variants replay
the v3 development preview: at most two rounds, fixed 100 kb endpoint padding,
20 bp bounded oriented pair clusters, two distinct read keys, and current BAM
region/resource bounds. Local query overlap is at most 10 bp and is diagnostic,
not proof of microhomology. No truth, genome-wide scan, realignment, implicit
reference bridge, physical ecDNA claim, or change to default discovery.

The actual-record metadata/lookup primitives are adapted from the existing
validation.validate_targeted_link_audit. Keep the validation implementation
unchanged for independent replay; the core module has no validation imports.
"""
from __future__ import annotations

from collections import Counter, defaultdict
from copy import deepcopy
from dataclasses import asdict, dataclass
import hashlib
from pathlib import Path
import re

from genomeloom import automatic_discovery as ad
from genomeloom.analysis_job import _same_inputs
from genomeloom.automatic_discovery import _merge, PADDING_BP
from genomeloom.bam_reconstruction import (
    Region, EvidenceSettings, ObservedRecord, validate_regions,
    _matched_blocks, _states_for_group, _entry, _exit, _pair,
    _reference_connection, _port_in_regions,
    MAX_RECORDS_PER_KEY, MAX_REGIONS, MAX_REGION_BP, MAX_SA_PER_RECORD,
)
from genomeloom.breakpoint_clustering import cluster_variant_links
from genomeloom.junction_evidence import Alignment, alignment_from_cigar, parse_sa_entry

METHOD = "GenomeLoom experimental bounded linked region expansion v1"
ROUNDS = 2
CLUSTER_BP = 20
LOCAL_OVERLAP_BP = 10
METHODS = ("strict", "local")
SETTINGS = EvidenceSettings()
POLICY = dict(rounds=ROUNDS, cluster_bp=CLUSTER_BP,
              local_overlap_bp=LOCAL_OVERLAP_BP, padding_bp=PADDING_BP,
              min_read_keys=SETTINGS.min_variant_read_keys,
              max_regions=MAX_REGIONS, max_region_bp=MAX_REGION_BP)
MAX_RAW_FETCH = 100_000
MAX_LOOKUPS = 2_000
MAX_LOOKUP_FETCH = 200_000
MAX_RAW_REPRESENTATIONS_PER_KEY = 128
MAX_HINTS = 100_000
MAX_CIGAR_CHARS = 65_536
_CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")


def check(ok, message):
    if not ok:
        raise ValueError(message)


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


def region_dict(regions):
    return [asdict(r) for r in regions]


def span(regions):
    return sum(r.end0-r.start0 for r in regions)


def evidence_for_groups(groups,regions):
    """Complete known SA geometry + actual reciprocal adjacent local pairs.

    Require unique primary/geometry, consistent query length, every reported
    SA geometry observed and a locally eligible adjacent pair. The relaxed
    inventory is only a region-proposal signal, never accepted graph support.
    """
    local,strict=defaultdict(set),defaultdict(set)
    rejected=Counter()
    for key,raw in groups.items():
        rows=[r for r in raw if not r.secondary]
        if len(rows)<2:
            rejected["single_record"]+=1;continue
        if (len(rows)>MAX_RECORDS_PER_KEY or any(r.alignment is None for r in rows) or
            len({r.geometry for r in rows})!=len(rows) or sum(r.primary for r in rows)!=1):
            rejected["ambiguous_or_unsupported_group"]+=1;continue
        geometries={r.geometry for r in rows}
        if (len({r.alignment.qlength for r in rows})!=1 or
            any(r.hints-geometries for r in rows)):
            rejected["unresolved_SA_or_query_length"]+=1;continue
        rows.sort(key=lambda r:(r.alignment.qstart,r.alignment.qend,r.geometry))
        reasons={r:raw_reasons(r,SETTINGS) for r in rows}
        observed=[ObservedRecord(key,r.alignment,r.primary,r.hints,
                                 _matched_blocks(r.alignment)[0],not reasons[r]) for r in rows]
        chain,why=_states_for_group(observed,SETTINGS,False)
        rejected[why]+=1
        strict_pairs=set()
        if chain is not None:
            for a,b in zip(chain,chain[1:]):
                p,q=_exit(a.alignment),_entry(b.alignment)
                if not _reference_connection(p,q):strict_pairs.add(_pair(p,q))
        for x,y in zip(rows,rows[1:]):
            a,b=x.alignment,y.alignment
            gap=b.qstart-a.qend
            if (a.qstart>=b.qstart or a.qend>=b.qend or
                gap < -LOCAL_OVERLAP_BP or gap>SETTINGS.max_query_gap or
                reasons[x] or reasons[y] or
                b.geometry not in x.hints or a.geometry not in y.hints):
                continue
            if not (overlaps(regions,x.locus) or overlaps(regions,y.locus)):
                continue
            p,q=_exit(a),_entry(b)
            if _reference_connection(p,q) or all(_port_in_regions(z,regions) for z in (p,q)):
                continue
            pair=_pair(p,q)
            local[pair].add(key)
            if pair in strict_pairs:strict[pair].add(key)
    return dict(strict=strict,local=local),dict(rejected)


def plan_round(regions,lengths,support,strict):
    """Rank recurrent oriented pair clusters; add windows, never graph edges.

    Whole-contig intervals are only a coordinate dictionary for clustering;
    they are not fetched or used as reconstruction regions.
    """
    dictionary=[Region(c,0,n) for c,n in sorted(lengths.items())]
    _,clusters=cluster_variant_links(support,dictionary,CLUSTER_BP)
    ranked=[]
    for c in clusters:
        # Distinct key union across original pairs, no count addition.
        strict_keys=set().union(*(strict.get(p,set()) for p in c["members"]))
        ranked.append((c,len(strict_keys)))
    ranked.sort(key=lambda x:(-len(x[0]["keys"]),-x[1],x[0]["representative"]))
    selected=list(regions)
    decisions=[]
    for c,n_strict in ranked:
        members=c["members"]
        remote=sorted({p for pair in members for p in pair if not _port_in_regions(p,selected)})
        pads=[Region(chrom,max(0,pos-PADDING_BP),min(lengths[chrom],pos+PADDING_BP))
              for chrom,pos,_ in remote]
        trial=_merge(selected+pads)
        if len(c["keys"]) < SETTINGS.min_variant_read_keys:
            status="Below_recurrent_support"
        elif not pads:
            status="Already_contained"
        elif len(trial)>MAX_REGIONS:
            status="Region_count_bound"
        elif span(trial)>MAX_REGION_BP:
            status="Combined_span_bound"
        else:
            status="Selected"
            selected=trial
        decisions.append(dict(representative=c["representative"],members=members,
                              distinct_read_keys=len(c["keys"]),strict_read_keys=n_strict,
                              requested_windows=region_dict(_merge(pads)),status=status))
    validate_regions(selected)
    return selected,decisions


def scan_round(bam,regions):
    raw,n,skipped=collect_raw(bam,regions,SETTINGS)
    focused={k:rows for k,rows in raw.items()
             if any(not raw_reasons(r,SETTINGS) and overlaps(regions,r.locus) for r in rows)}
    expanded,lookups,diag=recover_partners(bam,focused,regions)
    supports,rejected=evidence_for_groups(expanded,regions)
    diag.update(regional_fetch_records=n,regional_skipped_records=skipped,
                focused_read_keys=len(focused),lookup_outcomes=dict(Counter(r[2] for r in lookups)),
                group_diagnostics=rejected)
    return supports,diag


def run_branch(bam,initial,lengths,method):
    regions=list(initial)
    rounds=[]
    if not regions:
        return dict(status="Not_searched_no_discovery_regions",regions=[],rounds=[])
    for i in range(ROUNDS):
        before=list(regions)
        supports,diag=scan_round(bam,before)
        regions,decisions=plan_round(before,lengths,supports[method],supports["strict"])
        rounds.append(dict(round=i+1,before=region_dict(before),after=region_dict(regions),
                           diagnostics=diag,decisions=decisions))
        if before==regions:
            break
    return dict(status="Complete_within_declared_planning_bounds",
                regions=region_dict(regions),rounds=rounds)



def verify_depth_discovery(discovery):
    """Replay the original fixed-depth plan; accept strict or opt-in v1 seeds.

    The caller must separately verify the actual BAM/index/header snapshot.
    This never trusts modified plan coordinates as an independent seed source.
    """
    from genomeloom import experimental_protocol as exp
    check(isinstance(discovery,dict), "Expected a saved depth discovery dictionary.")
    lengths=discovery["autosome_lengths"]
    rows=discovery["depth_windows"]
    check(isinstance(rows,list) and len(rows)<=ad.MAX_WINDOWS, "Invalid depth window inventory.")
    check(all(isinstance(r,(tuple,list)) and len(r)==4 and isinstance(r[0],str)
              and all(type(v) is int for v in r[1:]) for r in rows),
          "Invalid depth row.")
    original=ad.discovery_from_depths("".join("\t".join(map(str,r))+"\n" for r in rows),lengths)
    skipped=discovery.get("legacy_progress_lines")
    check(type(skipped) is int and 0<=skipped<=len(lengths),"Invalid legacy progress count.")
    original["legacy_progress_lines"]=skipped
    if discovery["method"]==exp.METHOD:
        expected=exp.replan_discovery(original,confirmed=True)
    else:
        check(discovery["method"]==ad.METHOD,"Use an unexpanded original or experimental v1 depth plan.")
        expected=original
    check(all(discovery.get(k)==v for k,v in expected.items()),"Saved depth discovery did not replay.")
    return [Region(**r) for r in expected["plan"]["regions"]]


def expand_linked_regions(path, discovery, *, variant, confirmed=False):
    """Plan a bounded expansion from a replayable live/saved depth snapshot.

    Always preserve the initial regions; fail closed on changed BAM/index,
    inconsistent provenance or lookup limit. Region-budget omissions are explicit. A completed
    bounded plan does not imply that missing variants are absent.
    """
    check(confirmed is True,"Explicitly opt into experimental linked region planning.")
    check(variant in METHODS,"Choose strict or local linked region expansion.")
    import pysam
    initial=verify_depth_discovery(discovery)
    if initial:validate_regions(initial)
    source=discovery["source"]
    check(source["assembly"] in ("GRCh37","GRCh38","Synthetic") and
          re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]{0,79}",source["sample"]) is not None,
          "Invalid sample/reference identity.")
    stamps=source["input_stamps"]
    check(set(stamps)=={"bam","bai"} and _same_inputs(stamps),"Discovery BAM/index snapshot changed.")
    bam_path=Path(path).expanduser().resolve(strict=True)
    check(bam_path==Path(stamps["bam"]["path"]).resolve() and bam_path.suffix.lower()==".bam",
          "Provide the actual original BAM.")
    index=Path(stamps["bai"]["path"]).resolve()
    check(index in (Path(str(bam_path)+".bai"),bam_path.with_suffix(".bai")),
          "Discovery index is not adjacent to the BAM.")
    with pysam.AlignmentFile(str(bam_path),"rb",require_index=True,index_filename=str(index)) as bam:
        check(bam.is_bam and bam.check_index() and bam.header.to_dict().get("HD",{}).get("SO")=="coordinate",
              "Use a coordinate-sorted indexed BAM.")
        check(hashlib.sha256(str(bam.header).encode()).hexdigest()==source["bam_header_sha256"],
              "Discovery BAM header differs.")
        lengths=dict(zip(bam.references,bam.lengths))
        check(ad.autosomal_lengths(lengths,require_all=source["assembly"]!="Synthetic")==discovery["autosome_lengths"],
              "Discovery reference dictionary differs.")
        check(all(r.chrom in lengths and r.end0<=lengths[r.chrom] for r in initial),"Initial region out of bounds.")
        result=run_branch(bam,initial,lengths,variant)
    check(_same_inputs(stamps),"BAM/index changed during linked region planning.")
    return dict(schema_version=1,method=METHOD,variant=variant,policy=deepcopy(POLICY),
                evidence_settings=asdict(SETTINGS),source=deepcopy(source),
                original_regions=region_dict(initial),result=result,
                scope="Region proposals only; no graph edges or physical topology established.")


def linked_discovery_plan(discovery, expansion):
    """Create a distinct effective discovery plan for downstream reconstruction.

    The original replayable depth discovery stays intact. The linked report is
    retained with the effective plan rather than masquerading as depth seeds.
    This is a report adapter, not an independent certification of saved plans;
    use expand_linked_regions on the live source to replay a saved expansion.
    """
    initial=verify_depth_discovery(discovery)
    check(expansion["method"]==METHOD and expansion["policy"]==POLICY and
          expansion["variant"] in METHODS and
          expansion["evidence_settings"]==asdict(SETTINGS) and
          expansion["source"]==discovery["source"] and
          expansion["original_regions"]==region_dict(initial),
          "Expansion identity or policy differs.")
    result=expansion["result"]
    regions=[Region(**r) for r in result["regions"]]
    if regions:validate_regions(regions)
    check(result["status"] == ("Complete_within_declared_planning_bounds" if initial else
                               "Not_searched_no_discovery_regions")
          and bool(regions)==bool(initial) and
          all(any(r.chrom==x.chrom and r.start0<=x.start0<=x.end0<=r.end0 for r in regions) for x in initial),
          "Expansion must preserve original regions and discovery status.")
    effective=deepcopy(discovery)
    effective["original_depth_method"]=discovery["method"]
    effective["method"]=METHOD
    effective["scope"]="Linked-region planning report; original depth plan retained separately; not a new depth discovery."
    effective["plan"]=dict(regions=region_dict(regions),combined_span_bp=span(regions),
                           original_depth_plan=deepcopy(discovery["plan"]))
    effective["linked_region_expansion"]=deepcopy(expansion)
    return effective


def discover_linked_bam(path, *, sample, assembly, depth_policy, variant,
                        confirmed=False, progress=None):
    """Live opt-in depth discovery followed by actual linked-region planning.

    Return the original replayable depth discovery, linked expansion report
    and a separate effective region plan. Neither invokes graph reconstruction.
    """
    check(confirmed is True,"Explicitly opt into experimental linked region planning.")
    check(depth_policy in ("original","experimental_v1"),"Choose original or experimental_v1 depth policy.")
    check(variant in METHODS,"Choose strict or local linked region expansion.")
    depth=ad.discover_bam(path,sample=sample,assembly=assembly,confirmed=True,progress=progress)
    if depth_policy=="experimental_v1":
        from genomeloom.experimental_protocol import replan_discovery
        depth=replan_discovery(depth,confirmed=True)
    expansion=expand_linked_regions(path,depth,variant=variant,confirmed=True)
    return dict(depth_discovery=depth,expansion=expansion,
                effective_discovery=linked_discovery_plan(depth,expansion))
