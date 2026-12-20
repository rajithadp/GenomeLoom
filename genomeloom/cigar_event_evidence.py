"""Experimental, separate evidence channel for literal internal CIGAR I/D.

No SA-summary event extraction, no sequence realignment, no graph mutation.
A CIGAR deletion is an alignment observation, not a confirmed somatic SV.
"""
from __future__ import annotations

from collections import Counter, defaultdict
from dataclasses import asdict, dataclass, field
import re

from genomeloom.bam_reconstruction import EvidenceSettings, validate_regions
from genomeloom.junction_evidence import Alignment, alignment_from_cigar

METHOD = "GenomeLoom internal CIGAR event evidence v0.1"
SCOPE = (
    "Literal internal I/D observations from actual detailed records in declared regions. "
    "Local aligned-base anchors (M, =, X), not validated exact sequence matches, "
    "must flank both sides of each event and lie inside one selected region. "
    "Record-level events do not require complete SA chains; records with invalid SA "
    "metadata or large internal indels can contribute local evidence, but blocked read "
    "keys and conflicting duplicate geometries cannot. Read-key support is deduplicated; "
    "primary and supplementary subsets may overlap. Insertions are grouped by site "
    "and length only, not inserted sequence or inferred graph edges. Deletion endpoints "
    "are observed alignment boundaries, not sequence-normalized breakpoints. "
    "Exact split-junction comparison retains the two support channels separately; "
    "no cross-channel support union, proximity merging or candidate graph modification. "
    "Same-record repeated deletion observations are not full graph walks or physical "
    "ecDNA/HSR classification. No somatic or biological validation."
)
_CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")
_MATCH = "M=X"
MAX_EVENT_OBSERVATIONS = 100_000
MAX_EVENT_GROUPS = 20_000
MAX_PATTERN_STEPS = 100_000


@dataclass(frozen=True)
class CigarEvent:
    kind: str
    chrom: str
    start0: int
    end0: int
    length_bp: int
    query_start0: int
    query_end0: int
    strand: str
    left_anchor_bp: int
    right_anchor_bp: int

    @property
    def signature(self):
        return self.kind, self.chrom, self.start0, self.end0, self.length_bp

    @property
    def deletion_boundaries(self):
        if self.kind != "deletion":
            return None
        return ((self.chrom,self.start0,"R"),(self.chrom,self.end0,"L"))


def internal_events(alignment: Alignment):
    """Literal events in reference order, with original-read query coordinates.

    I consumes query only; D consumes reference only. H/S contribute to full
    unclipped query coordinates. Adjacent aligned operations count as an anchor;
    an intervening I/D stops that anchor. Condensed SA CIGARs are never accepted.
    """
    if alignment.coordinate_basis != "record_CIGAR":
        raise ValueError("Internal events require an actual detailed CIGAR.")
    replay = alignment_from_cigar(
        alignment.chrom,alignment.start0+1,alignment.strand,
        alignment.cigar,alignment.mapq)
    if replay != alignment:
        raise ValueError("Detailed CIGAR alignment does not replay.")
    ops = [(int(n),op) for n,op in _CIGAR.findall(alignment.cigar)]
    ref,query = alignment.start0,0
    for i,(n,op) in enumerate(ops):
        if op in "ID":
            left=right=0
            j=i-1
            while j>=0 and ops[j][1] in _MATCH:
                left+=ops[j][0]
                j-=1
            j=i+1
            while j<len(ops) and ops[j][1] in _MATCH:
                right+=ops[j][0]
                j+=1
            q0,q1=query,query+(n if op=="I" else 0)
            if alignment.strand=="-":
                q0,q1=alignment.qlength-q1,alignment.qlength-q0
            yield CigarEvent("deletion" if op=="D" else "insertion",
                alignment.chrom,ref,ref+(n if op=="D" else 0),n,q0,q1,
                alignment.strand,left,right)
        if op in "MD=X":
            ref+=n
        if op in "MISH=X":
            query+=n
    if ref!=alignment.end0 or query!=alignment.qlength:
        raise ValueError("Internal CIGAR cursor replay failed.")


@dataclass
class _Support:
    keys: set = field(default_factory=set)
    primary: set = field(default_factory=set)
    supplementary: set = field(default_factory=set)
    strict_ineligible: set = field(default_factory=set)
    n_observations: int = 0


def _pair(a,b):
    return tuple(sorted((tuple(a),tuple(b))))


def _split_inventory(evidence):
    if evidence is None:
        return None
    if evidence["settings"].get("breakpoint_tolerance_bp",0)!=0:
        raise ValueError("Exact split-junction comparison requires the 0 bp report.")
    out={}
    for status,rows in (
        ("accepted",[j for j in evidence["junction_evidence"] if j["kind"]=="variant"]),
        ("below_threshold",evidence["below_threshold_variant_links"])):
        for row in rows:
            key=_pair(row["boundary_a"],row["boundary_b"])
            if key in out:
                raise ValueError("Duplicate exact split-link identity.")
            out[key]=(status,row["n_distinct_read_keys"])
    return out


def audit_cigar_events(records,regions,*,sample,assembly,
                       settings=EvidenceSettings(),min_event_bp=None,
                       blocked_keys=(),split_evidence=None,observer=None):
    """Inventory anchored events separately from the existing split graph.

    An optional observer sees only the retained detailed records and local
    events. The default report and filters are unchanged.
    """
    settings.validate()
    regions=validate_regions(regions)
    if settings.breakpoint_tolerance_bp!=0:
        raise ValueError("Use exact regional settings for this audit.")
    if min_event_bp is None:
        min_event_bp=settings.max_internal_indel+1
    if type(min_event_bp) is not int or not 1<=min_event_bp<=1_000_000:
        raise ValueError("Minimum event size must be an integer in [1, 1000000].")
    if split_evidence is not None:
        g=split_evidence["graph"]
        if (g["sample"]!=sample or g["assembly"]!=assembly or
                split_evidence["regions"]!=[asdict(r) for r in regions]):
            raise ValueError("Split evidence sample, assembly or regions differ.")
        if EvidenceSettings(**split_evidence["settings"])!=settings:
            raise ValueError("Split evidence settings differ.")
    split=_split_inventory(split_evidence)
    diag=Counter()
    blocked=set(blocked_keys)
    unique={}
    conflicting=set()
    for i,r in enumerate(records,1):
        if i>settings.max_fetched_records:
            raise ValueError("CIGAR audit record budget exceeded; no partial report.")
        diag["input_record_occurrences"]+=1
        a=r.alignment
        if a.mapq==255 or a.mapq<settings.min_mapq or a.aligned_bases<settings.min_aligned_bases:
            blocked.add(r.read_key)
            diag["excluded_mapq_or_length"]+=1
            continue
        key=(r.read_key,a.geometry)
        if key in conflicting:
            continue
        if key in unique:
            if unique[key]!=r:
                del unique[key]
                conflicting.add(key)
                blocked.add(r.read_key)
                diag["conflicting_duplicate_geometries"]+=1
            else:
                diag["duplicate_observed_geometries"]+=1
            continue
        unique[key]=r
    groups={}
    patterns=defaultdict(set)
    n_pattern_steps=0
    event_keys_by_kind=defaultdict(set)
    multi_deletion_keys=set()
    anchor=settings.reference_anchor
    for r in unique.values():
        if r.read_key in blocked:
            diag["blocked_unique_records"]+=1
            continue
        diag["inspected_unique_records"]+=1
        if observer is not None:
            observer.note_record(r)
        deletions=[]
        for event in internal_events(r.alignment):
            if event.length_bp<min_event_bp:
                diag["below_event_size"]+=1
                continue
            diag["size_eligible_event_observations"]+=1
            if diag["size_eligible_event_observations"]>MAX_EVENT_OBSERVATIONS:
                raise ValueError("CIGAR event observation budget exceeded; no partial report.")
            if min(event.left_anchor_bp,event.right_anchor_bp)<anchor:
                diag["insufficient_adjacent_aligned_anchor"]+=1
                continue
            if not any(p.chrom==event.chrom and
                       p.start0<=event.start0-anchor and event.end0+anchor<=p.end0
                       for p in regions):
                diag["event_or_required_anchor_outside_one_region"]+=1
                continue
            diag["retained_event_observations"]+=1
            sig=event.signature
            if sig not in groups:
                if len(groups)>=MAX_EVENT_GROUPS:
                    raise ValueError("CIGAR event group budget exceeded; no partial report.")
                groups[sig]=_Support()
            group=groups[sig]
            group.n_observations+=1
            group.keys.add(r.read_key)
            (group.primary if r.primary else group.supplementary).add(r.read_key)
            if not r.structural_eligible:
                group.strict_ineligible.add(r.read_key)
            event_keys_by_kind[event.kind].add(r.read_key)
            if observer is not None:
                observer.note_event(event,r)
            if event.kind=="deletion":
                deletions.append(event)
        if len(deletions)>=2:
            ordered=sorted(deletions,key=lambda e:(e.query_start0,e.query_end0))
            pattern=(r.alignment.strand,tuple(e.signature for e in ordered))
            if pattern not in patterns:
                n_pattern_steps+=len(ordered)
                if n_pattern_steps>MAX_PATTERN_STEPS:
                    raise ValueError("CIGAR pattern budget exceeded; no partial report.")
            patterns[pattern].add(r.read_key)
            multi_deletion_keys.add(r.read_key)
    if diag["size_eligible_event_observations"]!=sum(diag[k] for k in (
            "insufficient_adjacent_aligned_anchor",
            "event_or_required_anchor_outside_one_region","retained_event_observations")):
        raise ValueError("CIGAR event disposition partition differs.")
    ids={sig:f"E{i}" for i,sig in enumerate(sorted(groups),1)}
    retained=[]
    recurrent=set()
    for sig,g in sorted(groups.items()):
        kind,chrom,start,end,length=sig
        # An insertion at one reference boundary has no representable novel-sequence
        # edge in the current graph. Never assign split support to it by position.
        bounds=((chrom,start,"R"),(chrom,end,"L")) if kind=="deletion" else None
        if len(g.keys)>=settings.min_variant_read_keys:
            recurrent.add(sig)
        status,count=("not_applicable",None) if bounds is None else (
            ("not_supplied",None) if split is None else split.get(_pair(*bounds),("not_observed",None)))
        if not (g.primary|g.supplementary)==g.keys or not g.strict_ineligible<=g.keys:
            raise ValueError("CIGAR support reconciliation failed.")
        retained.append(dict(event_id=ids[sig],kind=kind,chrom=chrom,start0=start,end0=end,
            length_bp=length,boundary_a=list(bounds[0]) if bounds else None,
            boundary_b=list(bounds[1]) if bounds else None,n_record_observations=g.n_observations,
            n_distinct_read_keys=len(g.keys),n_primary_read_keys=len(g.primary),
            n_supplementary_read_keys=len(g.supplementary),
            n_read_keys_with_strict_split_ineligible_record=len(g.strict_ineligible),
            meets_channel_support_threshold=sig in recurrent,
            exact_split_status=status,exact_split_read_key_support=count))
    if sum(g["n_record_observations"] for g in retained)!=diag["retained_event_observations"]:
        raise ValueError("CIGAR event observation conservation failed.")
    recurrent_multi=set()
    pattern_rows=[]
    for (strand,seq),keys in sorted(patterns.items()):
        nr=sum(s in recurrent for s in seq)
        if nr>=2:
            recurrent_multi.update(keys)
        pattern_rows.append(dict(strand=strand,event_ids=[ids[s] for s in seq],
                                 n_distinct_read_keys=len(keys),n_recurrent_deletions=nr))
    summary=dict(
        deletion_groups=sum(r["kind"]=="deletion" for r in retained),
        recurrent_deletion_groups=sum(s[0]=="deletion" for s in recurrent),
        insertion_site_length_groups=sum(r["kind"]=="insertion" for r in retained),
        recurrent_insertion_site_length_groups=sum(s[0]=="insertion" for s in recurrent),
        deletion_read_keys=len(event_keys_by_kind["deletion"]),
        insertion_read_keys=len(event_keys_by_kind["insertion"]),
        same_record_multi_deletion_read_keys=len(multi_deletion_keys),
        same_record_two_plus_recurrent_deletion_read_keys=len(recurrent_multi),
        recurrent_deletion_groups_exact_split_accepted=sum(
            r["kind"]=="deletion" and r["meets_channel_support_threshold"] and
            r["exact_split_status"]=="accepted" for r in retained),
        recurrent_deletion_groups_exact_split_below_threshold=sum(
            r["kind"]=="deletion" and r["meets_channel_support_threshold"] and
            r["exact_split_status"]=="below_threshold" for r in retained),
        recurrent_deletion_groups_not_observed_in_exact_split=sum(
            r["kind"]=="deletion" and r["meets_channel_support_threshold"] and
            r["exact_split_status"]=="not_observed" for r in retained),
    )
    return dict(schema_version=1,method=METHOD,scope=SCOPE,sample=sample,assembly=assembly,
        coordinate_system="0-based half-open reference; original-read coordinates for individual events",
        settings=asdict(settings),regions=[asdict(r) for r in regions],
        min_event_bp=min_event_bp,min_aligned_anchor_bp=anchor,
        exact_split_comparison="Supplied" if split is not None else "Not_supplied",
        diagnostics=dict(sorted(diag.items())),summary=summary,events=retained,
        same_record_deletion_patterns=pattern_rows)
