"""Experimental, bounded evidence-graph construction from actual BAM records.

No external caller cycles, SA-only junctions, automatic amplification
detection, sequence realignment or CN inference. Optional breakpoint grouping
retains exact observed pairs and distinct-read support.
Only declared windows are fetched; unsupported/missing evidence is explicit.
"""
from __future__ import annotations

from collections import Counter, defaultdict
from dataclasses import asdict, dataclass
import hashlib
import json
from pathlib import Path
import re

from genomeloom.junction_evidence import Alignment, alignment_from_cigar, parse_sa_entry
from genomeloom.reconstruction_engine import (
    validate_graph, reconstruct, SearchLimits, MAX_SEGMENTS, MAX_JUNCTIONS,
)
from genomeloom.analysis_job import _stamp, _same_inputs
from genomeloom.breakpoint_clustering import (
    CLUSTER_METHOD, MAX_BREAKPOINT_TOLERANCE_BP, cluster_variant_links, project_link,
)

METHOD = "GenomeLoom regional exact split-alignment evidence graph v0.1"
SCOPE = (
    "Bounded declared-region research prototype. Variant links require two detailed "
    "BAM records, reciprocal exact SA geometry, one primary alignment per read key, "
    "consistent original query length, and ordered nonoverlapping query spans. "
    "Breakends are exact observed boundaries, not clustered breakpoint estimates. "
    "Reference edges require contiguous matched-block support. Coverage measures "
    "matched alignment-record bases, not absolute copy number. Ordered chain records "
    "are distinct exact graph-walk constraints, with read-key support reported separately. "
    "No genome-wide discovery, calibrated dosage, independent realignment or physical ecDNA call."
)
CLUSTER_SCOPE = SCOPE.replace(
    "Breakends are exact observed boundaries, not clustered breakpoint estimates. ",
    "Optional breakpoint groups use observed representatives, orientation and "
    "bounded coordinate spans; nearby distinct biological events may be merged. "
    "Per-cluster support is the union of original read keys before thresholding. "
).replace(
    "are distinct exact graph-walk constraints",
    "are distinct projected graph-walk constraints (intervening reference bridges "
    "still require exact actual-record tiling)"
)
MAX_REGIONS=8
MAX_REGION_BP=5_000_000
MAX_FETCH=100_000
MAX_SA_PER_RECORD=64
MAX_SA_GEOMETRIES=250_000
MAX_VARIANT_LINKS=10_000
MAX_RECORDS_PER_KEY=32
_CIGAR=re.compile(r"(\d+)([MIDNSHP=X])")
_REGION=re.compile(r"([A-Za-z0-9][A-Za-z0-9_.:-]{0,99}):([0-9]+)-([0-9]+)\Z")


@dataclass(frozen=True,order=True)
class Region:
    chrom: str
    start0: int
    end0: int


@dataclass(frozen=True)
class EvidenceSettings:
    min_mapq: int=20
    min_aligned_bases: int=100
    min_variant_read_keys: int=2
    min_reference_read_keys: int=1
    reference_anchor: int=20
    max_query_gap: int=100
    max_internal_indel: int=50
    max_fetched_records: int=MAX_FETCH
    breakpoint_tolerance_bp: int=0

    def validate(self):
        for name,lo,hi in (
            ("min_mapq",0,254),("min_aligned_bases",1,100000),
            ("min_variant_read_keys",1,100),("min_reference_read_keys",1,100),
            ("reference_anchor",1,1000),("max_query_gap",0,1000),
            ("max_internal_indel",0,1000),("max_fetched_records",1,MAX_FETCH),
            ("breakpoint_tolerance_bp",0,MAX_BREAKPOINT_TOLERANCE_BP),
        ):
            n=getattr(self,name)
            if type(n) is not int or not lo<=n<=hi:
                raise ValueError(f"{name} must be an integer in [{lo}, {hi}].")


@dataclass(frozen=True)
class ObservedRecord:
    read_key: tuple[str,str]
    alignment: Alignment
    primary: bool
    sa_geometries: frozenset
    matched_blocks: tuple[tuple[int,int],...]
    structural_eligible: bool


def parse_regions(text):
    """One chr:start-end per line; strictly 0-based half-open, no comma guessing."""
    if not isinstance(text,str) or len(text)>4096:
        raise ValueError("Enter bounded genomic regions.")
    regions=[]
    for line in text.splitlines():
        if not line.strip():
            continue
        m=_REGION.fullmatch(line.strip())
        if not m:
            raise ValueError("Use one chromosome:start0-end0 per line (0-based half-open).")
        regions.append(Region(m[1],int(m[2]),int(m[3])))
    return validate_regions(regions)


def validate_regions(regions):
    rows=tuple(sorted(regions))
    if not 1<=len(rows)<=MAX_REGIONS:
        raise ValueError("Provide 1–8 distinct declared regions.")
    if any(type(r.start0) is not int or type(r.end0) is not int or
           not 0<=r.start0<r.end0<=10**12 for r in rows):
        raise ValueError("Each region needs positive half-open length.")
    if any(a.chrom==b.chrom and a.end0>=b.start0 for a,b in zip(rows,rows[1:])):
        raise ValueError("Regions must neither overlap nor touch; combine adjacent regions.")
    if sum(r.end0-r.start0 for r in rows)>MAX_REGION_BP:
        raise ValueError("Combined region span exceeds 5,000,000 bp; choose smaller regions.")
    return rows


def _matched_blocks(alignment):
    """Detailed CIGAR matched-base runs; I/D interrupt reference support."""
    cursor=alignment.start0
    runs=[]
    previous_match=False
    max_indel=0
    for ns,op in _CIGAR.findall(alignment.cigar):
        n=int(ns)
        if op in "M=X":
            if previous_match:
                runs[-1]=(runs[-1][0],cursor+n)
            else:
                runs.append((cursor,cursor+n))
            cursor+=n
            previous_match=True
        else:
            previous_match=False
            if op in "ID":
                max_indel=max(max_indel,n)
            if op=="D":
                cursor+=n
    if cursor!=alignment.end0 or sum(b-a for a,b in runs)!=alignment.aligned_bases:
        raise ValueError("Detailed CIGAR geometry did not replay.")
    return tuple(runs),max_indel


def observed_record(key,alignment,primary,sa_tag,settings,*,audit=None,metadata_observer=None):
    """Convert actual record + SA summaries into bounded, immutable evidence.

    SA geometries are link identifiers only. No endpoint is constructed from
    an SA summary unless its exact detailed-record geometry is observed.
    """
    if alignment.coordinate_basis!="record_CIGAR":
        raise ValueError("Expected a detailed BAM record alignment.")
    blocks,max_indel=_matched_blocks(alignment)
    valid_sa=True
    links=set()
    if not isinstance(sa_tag,str) or len(sa_tag)>65536:
        valid_sa=False
    else:
        entries=sa_tag.rstrip(";").split(";") if sa_tag else []
        if len(entries)>MAX_SA_PER_RECORD:
            valid_sa=False
        else:
            for entry in entries:
                try:
                    links.add(parse_sa_entry(entry).geometry)
                except (ValueError,TypeError):
                    valid_sa=False
    if audit is not None:
        audit.note_structural(key,valid_sa,max_indel,settings.max_internal_indel)
    record = ObservedRecord(key,alignment,bool(primary),frozenset(links),blocks,
                            valid_sa and max_indel<=settings.max_internal_indel)
    if metadata_observer is not None:
        metadata_observer.note_alignment_metadata(record,valid_sa)
    return record


def _exit(a):
    # L/R are segment boundary names (lower/upper), not retained-side labels.
    return (a.chrom,a.end0,"R") if a.strand=="+" else (a.chrom,a.start0,"L")


def _entry(a):
    return (a.chrom,a.start0,"L") if a.strand=="+" else (a.chrom,a.end0,"R")


def _pair(a,b):
    return tuple(sorted((a,b)))


def _reference_connection(x,y):
    return x[0]==y[0] and x[1]==y[1] and x[2]!=y[2]


def _port_in_regions(port,regions):
    chrom,pos,side=port
    return any(r.chrom==chrom and (r.start0<pos<=r.end0 if side=="R" else
                                   r.start0<=pos<r.end0) for r in regions)


def _states_for_group(rows,settings,blocked):
    """Require one unambiguous linked chain of actual records for a read key."""
    if blocked or any(not r.structural_eligible for r in rows):
        return None,"excluded_or_unsupported_alignment"
    if len(rows)<2:
        return None,"single_observed_alignment"
    if len(rows)>MAX_RECORDS_PER_KEY:
        return None,"too_many_records"
    if sum(r.primary for r in rows)!=1:
        return None,"primary_missing_or_ambiguous"
    ordered=tuple(sorted(rows,key=lambda r:(r.alignment.qstart,r.alignment.qend,
                                           r.alignment.geometry)))
    geometries={r.alignment.geometry for r in ordered}
    if len({r.alignment.qlength for r in ordered})!=1:
        return None,"inconsistent_query_length"
    # Fail closed on partial observed chains. Otherwise two local records could
    # appear adjacent while a missing supplementary alignment lies between.
    if any(r.sa_geometries-geometries for r in ordered):
        return None,"unobserved_SA_partner"
    for a,b in zip(ordered,ordered[1:]):
        x,y=a.alignment,b.alignment
        if not (x.qstart<y.qstart and x.qend<=y.qstart and
                0<=y.qstart-x.qend<=settings.max_query_gap):
            return None,"ambiguous_query_order_or_gap"
        if y.geometry not in a.sa_geometries or x.geometry not in b.sa_geometries:
            return None,"no_reciprocal_SA_geometry"
    return ordered,"linked_actual_records"


def _block_spans(rows,boundary,anchor):
    return any(a<=boundary-anchor and b>=boundary+anchor for a,b in rows)


def _token(port,entering):
    sid,side=port
    return sid+("+" if (side=="L")==entering else "-")


def _reverse_chain(states,edges):
    rev=tuple(s[:-1]+("-" if s[-1]=="+" else "+") for s in reversed(states))
    return rev,tuple(reversed(edges))


def _chain_signature(states,edges):
    f=(tuple(states),tuple(edges))
    return min(f,_reverse_chain(*f))


def build_graph_from_records(records,regions,*,sample,assembly,settings=EvidenceSettings(),
                             blocked_keys=(),source=None,fetch_diagnostics=None,audit=None,
                             _experimental_recovered=None, _experimental_port_tolerance=0,
                             _experimental_reference_continuity=False):
    """Pure evidence assembly, shared with the indexed-BAM path and fixtures."""
    settings.validate()
    regions=validate_regions(regions)
    # Private experimental entry point. Production callers never supply it.
    # Only live, sequence-replayed single-overlap observations may be passed
    # by the experimental scenario driver. Ordinary clustering and observers
    # remain forbidden. Coherent projection may follow admitted cuts explicitly.
    recovered = dict(_experimental_recovered or {})
    if type(_experimental_port_tolerance) is not int or not 0 <= _experimental_port_tolerance <= MAX_BREAKPOINT_TOLERANCE_BP:
        raise ValueError("Invalid experimental port tolerance.")
    if _experimental_port_tolerance and (settings.breakpoint_tolerance_bp or audit is not None):
        raise ValueError("Shared-port projection requires exact mode without an observer.")
    if recovered and (settings.breakpoint_tolerance_bp or audit is not None):
        raise ValueError("Experimental recovered links require exact mode without an observer.")
    if type(_experimental_reference_continuity) is not bool:
        raise ValueError("Invalid experimental reference continuity switch.")
    if _experimental_reference_continuity:
        from genomeloom.reference_continuity import (
            ANCHOR, METHOD as CONTINUITY_METHOD, SCOPE as CONTINUITY_SCOPE,
            policy as continuity_policy, reference_support_class,
        )
        if (settings.reference_anchor != ANCHOR or settings.breakpoint_tolerance_bp
                or _experimental_port_tolerance != 20 or recovered or audit is not None):
            raise ValueError("Bounded reference continuity requires the coherent 20 bp baseline without recovery or observer.")
    recovered_seen={}
    blocked=set(blocked_keys)
    diag=Counter(fetch_diagnostics or {})
    unique={}
    conflicting=set()
    sa_total=0
    for i,r in enumerate(records,1):
        if i>settings.max_fetched_records:
            raise ValueError("Alignment record budget exceeded; no partial graph.")
        sa_total+=len(r.sa_geometries)
        if sa_total>MAX_SA_GEOMETRIES:
            raise ValueError("SA geometry budget exceeded; reduce regions. No partial graph.")
        if r.alignment.mapq==255 or r.alignment.mapq<settings.min_mapq or r.alignment.aligned_bases<settings.min_aligned_bases:
            blocked.add(r.read_key)
            diag["pure_input_excluded_mapq_or_length"]+=1
            continue
        key=(r.read_key,r.alignment.geometry)
        if key in conflicting:
            continue
        if key in unique:
            if unique[key]!=r:
                # Conflicting detailed records of one geometry cannot silently
                # contribute depth or structural evidence.
                del unique[key]
                conflicting.add(key)
                blocked.add(r.read_key)
                diag["conflicting_duplicate_geometries"]+=1
            else:
                diag["duplicate_observed_geometries"]+=1
            continue
        unique[key]=r
    groups=defaultdict(list)
    for r in unique.values():
        groups[r.read_key].append(r)
    diag["unique_eligible_alignment_records"]=len(unique)
    diag["unique_eligible_read_keys"]=len(groups)
    variant_support=defaultdict(set)
    variant_gap=defaultdict(list)
    linked={}
    for key,rows in sorted(groups.items()):
        ordered,why=_states_for_group(rows,settings,key in blocked)
        diag["read_keys_"+why]+=1
        if audit is not None:
            audit.note_group(key,rows,why,regions,settings)
        if key in recovered:
            if why!="ambiguous_query_order_or_gap":
                raise ValueError("Recovered key not in original strict query-failure group.")
            # Check actual original boundaries and the one declared overlap.
            from genomeloom.overlap_evidence import _move_inward
            from genomeloom.terminal_anchor_evidence import MAX_OVERLAP, ordered_records
            rr=ordered_records(rows)
            overlaps=[(r.alignment,s.alignment) for r,s in zip(rr,rr[1:])
                      if r.alignment.qend>s.alignment.qstart]
            if len(overlaps)!=1:
                raise ValueError("Recovered admission requires exactly one overlap.")
            a,b=overlaps[0]
            n=a.qend-b.qstart
            pair=recovered[key]
            possible={_pair(_move_inward(_exit(a),t),_move_inward(_entry(b),n-t))
                      for t in range(n+1)} if 0<n<=MAX_OVERLAP else set()
            if pair not in possible or _reference_connection(*pair) or not all(
                    _port_in_regions(p,regions) for p in pair):
                raise ValueError("Recovered pair is not an in-region actual overlap cut.")
            recovered_seen[key]=pair
        if ordered is None:
            continue
        links=[]
        for r,s in zip(ordered,ordered[1:]):
            a,b=r.alignment,s.alignment
            x,y=_exit(a),_entry(b)
            if _reference_connection(x,y):
                diag["contiguous_reference_split_pairs"]+=1
                links.append(None)
                if audit is not None:
                    audit.note_link(key,"contiguous_reference_split")
            elif not (_port_in_regions(x,regions) and _port_in_regions(y,regions)):
                diag["split_pairs_outside_declared_regions"]+=1
                links.append(None)
                if audit is not None:
                    audit.note_link(key,"outside_declared_regions")
            else:
                pair=_pair(x,y)
                if pair not in variant_support and len(variant_support)>=MAX_VARIANT_LINKS:
                    raise ValueError("Distinct exact split-link budget exceeded; reduce regions.")
                variant_support[pair].add(key)
                variant_gap[pair].append(b.qstart-a.qend)
                links.append((x,y,pair))
                if audit is not None:
                    audit.note_link(key,"in_region_variant")
        linked[key]=(ordered,links)
    if recovered_seen != recovered:
        raise ValueError("Experimental recovered read keys missing from actual records.")
    strict_counts={p:len(keys) for p,keys in variant_support.items()} if recovered else {}
    additional=defaultdict(set)
    for key,pair in recovered_seen.items():
        # A query-failure group cannot also have strict accepted transitions.
        additional[pair].add(key)
    for pair,keys in additional.items():
        variant_support[pair].update(keys)
        variant_gap[pair].extend([0]*len(keys))  # overlap resolved by the selected cut
        if len(variant_support[pair])<settings.min_variant_read_keys:
            raise ValueError("Selected experimental pair below original union support threshold.")
    if len(variant_support)>MAX_VARIANT_LINKS:
        raise ValueError("Distinct exact split-link budget exceeded.")
    if recovered:
        diag["experimental_recovered_read_keys"]=len(recovered)
        diag["experimental_selected_pairs"]=len(additional)
    raw_support, raw_gap = variant_support, variant_gap
    diag["distinct_observed_variant_links"]=len(raw_support)
    cluster_rows = None
    coherent_rows = None
    if _experimental_port_tolerance:
        from genomeloom.coherent_ports import coherent_port_plan, preview_from_counts
        counts = {p:len(keys) for p,keys in raw_support.items()}
        port_map, mapping, groups = coherent_port_plan(counts, regions, _experimental_port_tolerance)
        coherent_rows = preview_from_counts(counts, regions, _experimental_port_tolerance,
                                           _plan=(port_map,mapping,groups))
        # Recompute union support from actual detailed records, never from
        # preview count bounds. Keep each original pair correlated.
        variant_support = defaultdict(set)
        variant_gap = defaultdict(list)
        for p,q in mapping.items():
            variant_support[q].update(raw_support[p])
            variant_gap[q].extend(raw_gap[p])
        for row in coherent_rows["projected_pairs"]:
            q = (tuple(row["boundary_a"]),tuple(row["boundary_b"]))
            row["n_distinct_read_keys"] = len(variant_support[q])
        if recovered:
            # Original exact support and recovered (conditional) support form
            # disjoint read-key sets. Project each set with the SAME original
            # pair map and take actual unions, not sums of member counts.
            projected_strict = defaultdict(set)
            projected_additional = defaultdict(set)
            for p,q in mapping.items():
                projected_strict[q].update(raw_support[p] - additional.get(p,set()))
                projected_additional[q].update(additional.get(p,set()))
            for row in coherent_rows["projected_pairs"]:
                q = (tuple(row["boundary_a"]),tuple(row["boundary_b"]))
                a,b = projected_strict[q],projected_additional[q]
                if a & b or a | b != variant_support[q]:
                    raise ValueError("Conditional projected support union differs.")
                row["n_original_strict_read_keys"] = len(a)
                row["n_experimental_recovered_read_keys"] = len(b)
                row["present_in_conditional_input"] = row.pop("observed_exact_pair")
                row["observed_exact_pair"] = bool(strict_counts.get(q,0))
                row["n_conditional_input_pairs"] = row.pop("n_exact_pairs")
                for member in row["members"]:
                    p = (tuple(member["boundary_a"]),tuple(member["boundary_b"]))
                    member["n_original_strict_read_keys"] = strict_counts.get(p,0)
                    member["n_experimental_recovered_read_keys"] = len(additional.get(p,set()))
            for group in coherent_rows["port_groups"]:
                group["strongest_conditional_input_pair_read_keys"] = group.pop("strongest_exact_pair_read_keys")
            strict_counts = {p:len(keys) for p,keys in projected_strict.items()}
            additional = projected_additional
            # Each selected cut still contributes exactly one projected
            # transition. Do not infer the rest of the recovered read chain.
            recovered_seen = {key:mapping[p] for key,p in recovered_seen.items()}
            coherent_rows["conditional_overlap_inputs"] = True
        diag["distinct_coherent_variant_links"] = len(variant_support)
        linked = {key: (ordered, [
            None if link is None else (port_map[link[0]],port_map[link[1]],mapping[link[2]])
            for link in links]) for key,(ordered,links) in linked.items()}
    if settings.breakpoint_tolerance_bp:
        mapping, clusters = cluster_variant_links(raw_support, regions, settings.breakpoint_tolerance_bp)
        variant_support = {c["representative"]: c["keys"] for c in clusters}
        variant_gap = {c["representative"]: [g for p in c["members"] for g in raw_gap[p]]
                       for c in clusters}
        diag["distinct_clustered_variant_links"] = len(clusters)
        cluster_rows = []
        for c in clusters:
            p = c["representative"]
            members = [dict(boundary_a=list(m[0]), boundary_b=list(m[1]),
                            n_distinct_read_keys=len(raw_support[m]),
                            min_query_gap_bp=min(raw_gap[m]), max_query_gap_bp=max(raw_gap[m]))
                       for m in sorted(c["members"])]
            cluster_rows.append(dict(boundary_a=list(p[0]), boundary_b=list(p[1]),
                n_distinct_read_keys=len(c["keys"]), n_exact_pairs=len(members),
                n_read_pair_observations=sum(m["n_distinct_read_keys"] for m in members),
                endpoint_spans_bp=[c["bounds"][1]-c["bounds"][0], c["bounds"][3]-c["bounds"][2]],
                members=members))
        # Keep the direction of each original read transition during projection.
        # Only exact actual middle-record tiling can join projected transitions.
        linked = {key: (ordered, [
            None if link is None else (*project_link(link[0], link[1], link[2], mapping[link[2]]),
                                       mapping[link[2]])
            for link in links]) for key, (ordered, links) in linked.items()}
    accepted={p:keys for p,keys in variant_support.items() if len(keys)>=settings.min_variant_read_keys}
    diag["accepted_variant_links"]=len(accepted)
    cuts=defaultdict(set)
    for pair in accepted:
        for chrom,pos,_ in pair:
            cuts[chrom].add(pos)

    segments=[]
    by_chrom=defaultdict(list)
    ports={}
    ref_pairs=[]
    for region in regions:
        points=sorted({region.start0,region.end0}|{p for p in cuts[region.chrom] if region.start0<p<region.end0})
        local=[]
        for a,b in zip(points,points[1:]):
            sid=f"S{len(segments)+1}"
            s=dict(id=sid,chrom=region.chrom,start0=a,end0=b)
            segments.append(s)
            local.append(s)
            by_chrom[region.chrom].append(s)
            ports[region.chrom,a,"L"]=(sid,"L")
            ports[region.chrom,b,"R"]=(sid,"R")
        for a,b in zip(local,local[1:]):
            ref_pairs.append((a,b))
    if len(segments)>MAX_SEGMENTS:
        raise ValueError("Too many exact breakpoint fragments; raise variant support or reduce regions.")
    evidence={s["id"]:dict(segment_id=s["id"],chrom=s["chrom"],start0=s["start0"],end0=s["end0"],
               matched_alignment_bases=0,keys=set()) for s in segments}
    ref_support=defaultdict(set)
    exact_ref_support=defaultdict(set) if _experimental_reference_continuity else None
    # Calculate coverage only from actual detailed records, clipping at each
    # segment. Multiple distinct alignments of one read can contribute bases.
    # This is deliberately not a depth-to-copy-number calibration.
    for r in unique.values():
        a=r.alignment
        for s in by_chrom.get(a.chrom,()):
            if s["end0"]<=a.start0 or s["start0"]>=a.end0:
                continue
            bases=sum(max(0,min(s["end0"],hi)-max(s["start0"],lo)) for lo,hi in r.matched_blocks)
            if bases:
                e=evidence[s["id"]]
                e["matched_alignment_bases"]+=bases
                e["keys"].add(r.read_key)
        if not r.structural_eligible or r.read_key in blocked:
            continue
        for left,right in ref_pairs:
            if left["chrom"]!=a.chrom:
                continue
            if _experimental_reference_continuity:
                kind=reference_support_class(r,left["end0"],settings.reference_anchor)
                if kind is not None:
                    pair=(left["id"],right["id"])
                    ref_support[pair].add(r.read_key)
                    if kind=="Contiguous_anchor":
                        exact_ref_support[pair].add(r.read_key)
            elif _block_spans(r.matched_blocks,left["end0"],settings.reference_anchor):
                ref_support[left["id"],right["id"]].add(r.read_key)
    depth=[]
    for s in segments:
        e=evidence[s["id"]]
        n=len(e.pop("keys"))
        depth.append(dict(e,n_distinct_read_keys=n,
                          mean_matched_alignment_depth=e["matched_alignment_bases"]/(s["end0"]-s["start0"])))

    junctions=[]
    edge_evidence=[]
    variant_ids={}
    ref_ids={}
    def add(a,b,kind,n,**extra):
        jid=f"J{len(junctions)+1}"
        junctions.append(dict(id=jid,a=dict(segment=a[0],side=a[1]),b=dict(segment=b[0],side=b[1]),kind=kind))
        edge_evidence.append(dict(junction_id=jid,kind=kind,a_segment=a[0],a_side=a[1],
                                  b_segment=b[0],b_side=b[1],n_distinct_read_keys=n,**extra))
        return jid
    for p,keys in sorted(accepted.items()):
        extra=(dict(n_original_strict_read_keys=strict_counts.get(p,0),
                    n_experimental_recovered_read_keys=len(additional.get(p,set())))
               if recovered else {})
        variant_ids[p]=add(ports[p[0]],ports[p[1]],"variant",len(keys),
                           boundary_a=list(p[0]),boundary_b=list(p[1]),
                           min_query_gap_bp=min(variant_gap[p]),max_query_gap_bp=max(variant_gap[p]),**extra)
    for left,right in ref_pairs:
        pair=(left["id"],right["id"])
        keys=ref_support[pair]
        if len(keys)>=settings.min_reference_read_keys:
            extra=(dict(n_contiguous_read_keys=len(exact_ref_support[pair]),
                        n_bounded_only_read_keys=len(keys-exact_ref_support[pair]))
                   if _experimental_reference_continuity else {})
            ref_ids[pair]=add((pair[0],"R"),(pair[1],"L"),"reference",len(keys),
                               boundary_a=[left["chrom"],left["end0"],"R"],
                               boundary_b=[right["chrom"],right["start0"],"L"],
                               min_query_gap_bp=None,max_query_gap_bp=None,**extra)
        else:
            diag["reference_boundaries_below_support"]+=1
    if len(junctions)>MAX_JUNCTIONS:
        raise ValueError("Too many graph junctions; reduce regions.")

    # For adjacent accepted variant links, tile their shared middle alignment
    # with whole fragments and require this actual record to span every
    # intervening (accepted) reference boundary. Otherwise split constraints.
    def middle(record,first,last,key):
        a=record.alignment
        rows=[s for s in by_chrom[a.chrom] if a.start0<=s["start0"] and s["end0"]<=a.end0]
        if not rows or rows[0]["start0"]!=a.start0 or rows[-1]["end0"]!=a.end0:
            if audit is not None:
                audit.note_bridge(key,"middle_alignment_does_not_tile_whole_segments")
            return None
        edges=[]
        for x,y in zip(rows,rows[1:]):
            pair=(x["id"],y["id"])
            if x["end0"]!=y["start0"]:
                if audit is not None:
                    audit.note_bridge(key,"nonadjacent_middle_segments")
                return None
            if pair not in ref_ids:
                if audit is not None:
                    audit.note_bridge(key,"missing_accepted_reference_edge")
                return None
            spans=(reference_support_class(record,x["end0"],settings.reference_anchor) is not None
                   if _experimental_reference_continuity else
                   _block_spans(record.matched_blocks,x["end0"],settings.reference_anchor))
            if not spans:
                if audit is not None:
                    audit.note_bridge(key,"middle_record_lacks_reference_anchor")
                return None
            edges.append(ref_ids[pair])
        states=[s["id"]+a.strand for s in rows]
        if a.strand=="-":
            states.reverse()
            edges.reverse()
        if states[0]!=first or states[-1]!=last:
            if audit is not None:
                audit.note_bridge(key,"middle_orientation_or_projected_endpoint_mismatch")
            return None
        if audit is not None:
            audit.note_bridge(key,"joined")
        return states,edges

    chain_keys=defaultdict(set)
    audit_variant_ids=set(variant_ids.values()) if audit is not None else None
    def retain(key,states,edges):
        if not edges:
            return
        if len(edges)>64:
            raise ValueError("An ordered constraint exceeds 64 transitions; reduce declared regions.")
        signature=_chain_signature(states,edges)
        chain_keys[signature].add(key)
        if audit is not None:
            audit.note_run(key,signature,sum(j in audit_variant_ids for j in edges))
    for key,(ordered,links) in linked.items():
        if audit is not None:
            audit.note_projected_links(key,links,variant_ids)
        states=[]
        edges=[]
        for i,link in enumerate(links):
            if link is None or link[2] not in variant_ids:
                retain(key,states,edges)
                states,edges=[],[]
                continue
            x,y,pair=link
            first,last=_token(ports[x],False),_token(ports[y],True)
            jid=variant_ids[pair]
            if states:
                bridge=middle(ordered[i],states[-1],first,key)
                if bridge is not None:
                    ss,ee=bridge
                    states.extend(ss[1:]+[last])
                    edges.extend(ee+[jid])
                    continue
                retain(key,states,edges)
            states,edges=[first,last],[jid]
        retain(key,states,edges)
    # Only a one-transition constraint is added for a recovered read. No
    # projected middle-record bridge, non-overlap transition or long chain is
    # inferred from experimental evidence.
    for key,pair in sorted(recovered_seen.items()):
        retain(key,[_token(ports[pair[0]],False),_token(ports[pair[1]],True)],
               [variant_ids[pair]])
    chain_rows=[]
    chains=[]
    for i,((states,edges),keys) in enumerate(sorted(chain_keys.items()),1):
        name=f"C{i}"
        chains.append(dict(id=name,segments=list(states),junctions=list(edges)))
        chain_rows.append(dict(chain_id=name,n_distinct_read_keys=len(keys),
                               n_transitions=len(edges),segments=list(states),junctions=list(edges)))
    graph=dict(schema_version=1,sample=sample,assembly=assembly,coordinate_system="0-based half-open",
               segments=segments,junctions=junctions,chains=chains)
    validate_graph(graph)
    recorded_settings=asdict(settings)
    if not settings.breakpoint_tolerance_bp:
        # Preserve the exact-mode report schema for baseline replay.
        recorded_settings.pop("breakpoint_tolerance_bp")
    report = dict(schema_version=1,method=METHOD if cluster_rows is None else
                  "GenomeLoom regional clustered split-alignment evidence graph v0.2",
                scope=SCOPE if cluster_rows is None else CLUSTER_SCOPE,source=source,
                settings=recorded_settings,regions=[asdict(r) for r in regions],
                diagnostics=dict(sorted(diag.items())),graph=graph,
                segment_depth=depth,junction_evidence=edge_evidence,chain_evidence=chain_rows,
                below_threshold_variant_links=[dict(boundary_a=list(p[0]),boundary_b=list(p[1]),
                    n_distinct_read_keys=len(keys)) for p,keys in sorted(variant_support.items()) if p not in accepted])
    if recovered:
        report["method"]="GenomeLoom experimental ambiguity-aware regional graph v0.1"
        report["scope"]=("Experimental conditional graph with selected single-overlap cuts from a "
            "live sequence-anchor replay. Strict exact variant support is retained; experimental "
            "support is counted separately and each recovered read key contributes one chosen "
            "transition. Coverage and reference edges use the original detailed alignments. "
            "Not a production reconstruction, biological classification or calibrated dosage.")
    if coherent_rows is not None:
        report["method"] = "GenomeLoom experimental shared-port evidence graph v0.1"
        report["scope"] = (
            "Conditional same-side breakpoint projection across observed pairs. "
            "Projected coordinates may not be exact observed pairs. Original actual "
            "record read-key unions and directed transitions are preserved; reference "
            "support and bridges are recalculated using the original matched blocks. "
            "No fabricated pair combinations, sequence realignment, absolute dosage "
            "or physical ecDNA classification. Nearby distinct events may be merged."
        )
        if recovered:
            report["method"] = "GenomeLoom experimental overlap-recovered coherent port graph v0.1"
            report["scope"] = (
                "Conditional sequence-supported selected single-overlap cuts followed by shared same-side "
                "port projection. Input pairs include strict observations AND selected cut hypotheses; "
                "projected coordinates need not be exact observed pairs. Actual strict and recovered "
                "read-key unions are separate; recovered reads contribute one projected transition only. "
                "Reference support and depth are recomputed from original detailed alignments. "
                "Not production reconstruction, biological classification or calibrated dosage."
            )
        for row in coherent_rows["projected_pairs"]:
            q = (tuple(row["boundary_a"]),tuple(row["boundary_b"]))
            row["junction_id"] = variant_ids.get(q)
            row["accepted"] = q in accepted
        coherent_rows["scope"] = report["scope"]
        report["coherent_port_projection"] = coherent_rows
    if cluster_rows is not None:
        for row in cluster_rows:
            p = (tuple(row["boundary_a"]), tuple(row["boundary_b"]))
            row["junction_id"] = variant_ids.get(p)
            row["accepted"] = p in accepted
        report["breakpoint_clustering"] = dict(method=CLUSTER_METHOD,
            tolerance_bp=settings.breakpoint_tolerance_bp,
            representative_policy="Highest exact distinct-read support; coordinate tie-break.",
            support_policy="Union of actual read keys across member pairs; originals retained.",
            endpoint_span_order="Chromosome, boundary side, coordinate order.",
            scope="Geometric grouping only, potentially distinct events; no realignment or physical ecDNA classification.",
            clusters=cluster_rows)
    if _experimental_reference_continuity:
        report["method"]=CONTINUITY_METHOD
        report["scope"]=CONTINUITY_SCOPE
        report["reference_continuity_policy"]=continuity_policy()
        report["coherent_port_projection"]["scope"]=CONTINUITY_SCOPE
    return report


def read_bam_evidence_records(path,regions,*,confirmed=False,settings=EvidenceSettings(),audit=None,
                              metadata_observer=None):
    """Read once for exact and clustered graph comparisons using identical filters."""
    if confirmed is not True:
        raise ValueError("Confirm the BAM is unpaired ONT genomic sequencing for the declared sample/reference.")
    settings.validate()
    regions=validate_regions(regions)
    try:
        import pysam
    except ImportError as exc:
        raise ValueError("pysam is required for regional BAM reconstruction.") from exc
    p=Path(path).expanduser().resolve(strict=True)
    if not p.is_file() or p.suffix.lower()!=".bam":
        raise ValueError("Provide a local coordinate-sorted indexed BAM.")
    index=next((x for x in (Path(str(p)+".bai"),p.with_suffix(".bai")) if x.is_file()),None)
    if index is None:
        raise ValueError("Adjacent BAM .bai index not found.")
    stamps={"bam":_stamp(p),"bai":_stamp(index)}
    records=[]
    sa_total=0
    blocked=set()
    diag=Counter()
    with pysam.AlignmentFile(str(p),"rb",require_index=True,index_filename=str(index)) as bam:
        if not bam.is_bam or not bam.check_index() or bam.header.to_dict().get("HD",{}).get("SO")!="coordinate":
            raise ValueError("Use a coordinate-sorted indexed BAM.")
        refs=dict(zip(bam.references,bam.lengths))
        for region in regions:
            if region.chrom not in refs or region.end0>refs[region.chrom]:
                raise ValueError("Declared region exceeds the exact BAM reference dictionary.")
        header_sha256=hashlib.sha256(str(bam.header).encode()).hexdigest()
        for region in regions:
            for r in bam.fetch(region.chrom,region.start0,region.end0):
                diag["fetched_records"]+=1
                if diag["fetched_records"]>settings.max_fetched_records:
                    raise ValueError("BAM fetch record budget exceeded; reduce regions. No partial graph.")
                if r.is_unmapped or r.is_secondary or not r.query_name or r.query_name=="*":
                    diag["excluded_unmapped_secondary_or_name"]+=1
                    continue
                key=(str(r.get_tag("RG")) if r.has_tag("RG") else "",r.query_name)
                if audit is not None:
                    audit.note_fetch(key,r.reference_name,r.reference_start,r.is_reverse,r.cigarstring)
                if r.is_paired or r.is_duplicate or r.is_qcfail:
                    blocked.add(key)
                    diag["excluded_flags"]+=1
                    if audit is not None:
                        audit.note_rejection(key,"excluded_flags")
                    continue
                try:
                    a=alignment_from_cigar(r.reference_name,r.reference_start+1,
                        "-" if r.is_reverse else "+",r.cigarstring or "",r.mapping_quality)
                    if a.end0>refs[a.chrom] or a.end0!=r.reference_end:
                        raise ValueError("Reference span outside header or CIGAR mismatch.")
                except (ValueError,TypeError):
                    blocked.add(key)
                    diag["excluded_cigar_or_span"]+=1
                    if audit is not None:
                        audit.note_rejection(key,"excluded_cigar_or_span")
                    continue
                if a.mapq==255 or a.mapq<settings.min_mapq or a.aligned_bases<settings.min_aligned_bases:
                    blocked.add(key)
                    diag["excluded_mapq_or_length"]+=1
                    if audit is not None:
                        audit.note_rejection(key,"excluded_mapq_or_length")
                    continue
                sa=r.get_tag("SA") if r.has_tag("SA") else ""
                record=observed_record(key,a,not r.is_supplementary,sa,settings,audit=audit,
                                       metadata_observer=metadata_observer)
                sa_total+=len(record.sa_geometries)
                if sa_total>MAX_SA_GEOMETRIES:
                    raise ValueError("SA geometry budget exceeded; reduce regions. No partial graph.")
                records.append(record)
    if not _same_inputs(stamps):
        raise ValueError("BAM or index changed during extraction.")
    if audit is not None:
        audit.mark_fetch_complete()
    return records, regions, dict(blocked_keys=blocked,source=dict(input_stamps=stamps,
        bam_header_sha256=header_sha256,platform="User-declared Oxford Nanopore",
        reference_scope="Assembly user-declared; exact header contig bounds checked, reference sequence identity not verified.",
        identity_scope="File stamps and BAM header hash, not full BAM checksum."),fetch_diagnostics=diag)


def build_graph_from_bam(path,regions,*,sample,assembly,confirmed=False,settings=EvidenceSettings()):
    """Read an indexed local BAM, with an explicit fetch cap and no disk writes."""
    records, regions, provenance = read_bam_evidence_records(
        path,regions,confirmed=confirmed,settings=settings)
    return build_graph_from_records(records,regions,sample=sample,assembly=assembly,
                                    settings=settings,**provenance)


def reconstruct_regional_evidence(evidence,limits=SearchLimits()):
    """Generate bounded candidates from an already constructed regional graph."""
    result=reconstruct(evidence["graph"],limits)
    result["candidate_engine_scope"]=result["scope"]
    result["scope"]=evidence["scope"]+" Circular candidates are generated by bounded oriented-walk enumeration, not a physical ecDNA classification."
    result["bam_evidence"]=evidence
    return result

def reconstruct_bam_regions(path,regions,*,sample,assembly,confirmed=False,
                            settings=EvidenceSettings(),limits=SearchLimits()):
    """Direct bounded local BAM → independent graph → generated candidates."""
    evidence=build_graph_from_bam(path,regions,sample=sample,assembly=assembly,
                                 confirmed=confirmed,settings=settings)
    return reconstruct_regional_evidence(evidence,limits)
