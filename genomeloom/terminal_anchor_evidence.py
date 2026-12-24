"""Read-only, cut-specific terminal-anchor diagnostics for rejected overlaps.

Unlike the earlier all-cuts audit, a candidate cut is evaluated individually.
All reported alternatives must extend to a complete compatible read chain.
No edge is selected, graph modified, or biological topology inferred.
"""
from __future__ import annotations

from collections import Counter, defaultdict
from dataclasses import dataclass
import re

from genomeloom.bam_reconstruction import (
    MAX_RECORDS_PER_KEY, _entry, _exit, _pair, _port_in_regions,
    _reference_connection,
)
from genomeloom.overlap_evidence import _move_inward

ANCHORS = (5, 10, 15, 20)
MAX_OVERLAP = 10
SCOPE = (
    "Experimental terminal-anchor and cut-specific geometry audit of actual "
    "original-region strict query failures. All supported cuts must extend to "
    "a complete compatible read chain; alternative coordinates and families "
    "reuse read keys and are not additive. Optional reference/SEQ comparison "
    "describes observed aligned columns, not realignment or proof of "
    "microhomology. No threshold change to production, new accepted junction, "
    "graph change, physical localisation or biological accuracy validation."
)
_CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")


@dataclass(frozen=True)
class Terminal:
    aligned_run: int
    next_op: str
    next_op_bp: int


def terminal_context(a, end):
    """Traverse the actual detailed CIGAR inward from an original-query end."""
    if a.coordinate_basis!="record_CIGAR" or end not in ("left","right"):
        raise ValueError("Actual detailed CIGAR and query side required.")
    ops=[(int(n),op) for n,op in _CIGAR.findall(a.cigar) if op not in "SH"]
    if (end=="right")== (a.strand=="+"):
        ops.reverse()
    run=0
    for n,op in ops:
        if op not in "M=X":
            return Terminal(run,op,n)
        run+=n
    return Terminal(run,"alignment_end",0)


@dataclass(frozen=True)
class Choice:
    early_trim: int
    late_trim: int
    pair: tuple|None
    early_anchor_query_bp: int = 0
    late_anchor_query_bp: int = 0


def compatible_choices(rows, settings, regions, anchor, *, anchor_extent=None):
    """All cut choices contained in some complete feasible chain.

    A two-pass dynamic program tests adjacent choices jointly: the middle
    record needs sufficient retained aligned bases and query span after both
    trims. No exponential enumeration or arbitrarily chosen breakpoint.
    Strict first-failure groups alone are passed by the validator; all other
    group checks are re-evaluated. If any locally feasible alternative would
    be reference-contiguous or outside regions, fail closed instead of
    preferentially retaining variant or in-region alternatives.
    Experimental anchor_extent(record, side, trim) may return the required
    retained query span or None. Default contiguous-anchor behavior is unchanged.
    """
    if type(anchor) is not int or anchor not in ANCHORS:
        raise ValueError("Use a declared anchor in 5, 10, 15 or 20 bp.")
    if not 2<=len(rows)<=MAX_RECORDS_PER_KEY:
        return {}, "record_count"
    if any(not r.structural_eligible or r.alignment.coordinate_basis!="record_CIGAR"
           or r.alignment.mapq==255 or r.alignment.mapq<settings.min_mapq
           or r.alignment.aligned_bases<settings.min_aligned_bases for r in rows):
        return {}, "ineligible_record"
    if sum(r.primary for r in rows)!=1:
        return {}, "ambiguous_primary"
    ordered=sorted(rows,key=lambda r:(r.alignment.qstart,r.alignment.qend,r.alignment.geometry))
    aa=[r.alignment for r in ordered]
    geom={a.geometry for a in aa}
    if len(geom)!=len(aa) or len({a.qlength for a in aa})!=1:
        return {}, "ambiguous_geometry_or_length"
    if any(r.sa_geometries-geom for r in ordered):
        return {}, "missing_actual_partner"

    choices=[]
    overlaps={}
    def retains(a, left, right):
        return (a.aligned_bases-left-right>=settings.min_aligned_bases and
                a.qend-a.qstart-left-right>=anchor)
    for i,(r,s) in enumerate(zip(ordered,ordered[1:])):
        a,b=r.alignment,s.alignment
        if not (a.qstart<b.qstart and a.qend<b.qend):
            return {}, "nonmonotone_or_contained"
        if b.geometry not in r.sa_geometries or a.geometry not in s.sa_geometries:
            return {}, "missing_reciprocal_SA"
        gap=b.qstart-a.qend
        if gap>settings.max_query_gap:
            return {}, "query_gap_above_limit"
        if gap>=0:
            choices.append([Choice(0,0,None)])
            continue
        n=-gap
        if n>MAX_OVERLAP:
            return {}, "overlap_above_limit"
        early=terminal_context(a,"right").aligned_run
        late=terminal_context(b,"left").aligned_run
        options=[]
        for offset in range(n+1):
            t,u=n-offset,offset
            if anchor_extent is None:
                if early-t<anchor or late-u<anchor:
                    continue
                x=y=0
            else:
                x=anchor_extent(r,"right",t)
                y=anchor_extent(s,"left",u)
                if x is None or y is None:
                    continue
            if not (retains(a,0,t) and retains(b,u,0)):
                continue
            p,q=_move_inward(_exit(a),t),_move_inward(_entry(b),u)
            if not (_port_in_regions(p,regions) and _port_in_regions(q,regions)):
                return {}, "feasible_cut_outside_declared_regions"
            if _reference_connection(p,q):
                return {}, "feasible_reference_contiguous_choice"
            options.append(Choice(t,u,_pair(p,q),x,y))
        if not options:
            return {}, "no_locally_feasible_cut"
        choices.append(options)
        overlaps[i]=n
    if not overlaps:
        return {}, "no_overlap"

    # All choices compatible with some valid prefix and suffix. Joint record
    # feasibility is local, so prefix AND suffix implies a complete path.
    def joint(a,left,right):
        l=left.late_trim if left else 0
        r=right.early_trim if right else 0
        span=a.qend-a.qstart-l-r
        return (retains(a,l,r) and
                (left is None or left.late_anchor_query_bp<=span) and
                (right is None or right.early_anchor_query_bp<=span))
    forward=[set() for _ in choices]
    forward[0]={j for j,c in enumerate(choices[0]) if joint(aa[0],None,c)}
    for i in range(1,len(choices)):
        forward[i]={j for j,c in enumerate(choices[i]) if any(
            joint(aa[i],choices[i-1][k],c) for k in forward[i-1])}
    reverse=[set() for _ in choices]
    reverse[-1]={j for j,c in enumerate(choices[-1]) if joint(aa[-1],c,None)}
    for i in range(len(choices)-2,-1,-1):
        reverse[i]={j for j,c in enumerate(choices[i]) if any(
            joint(aa[i+1],c,choices[i+1][k]) for k in reverse[i+1])}
    if not forward[-1]&reverse[-1]:
        return {}, "no_complete_compatible_chain"
    return {i+1:tuple(choices[i][j] for j in sorted(forward[i]&reverse[i]))
            for i in overlaps}, "geometrically_compatible"


def ordered_records(rows):
    return sorted(rows,key=lambda r:(r.alignment.qstart,r.alignment.qend,r.alignment.geometry))


def terminal_rows(groups, read_ids):
    """Inventory *all* positive overlapping adjacent transitions, including failures."""
    data=[]
    for key,rows in sorted(groups.items()):
        ordered=ordered_records(rows)
        for i,(r,s) in enumerate(zip(ordered,ordered[1:]),1):
            a,b=r.alignment,s.alignment
            n=a.qend-b.qstart
            if n<=0:
                continue
            x,y=terminal_context(a,"right"),terminal_context(b,"left")
            data.append(dict(audit_read_id=read_ids[key],transition_index=i,
                observed_pair=_pair(_exit(a),_entry(b)),early_query=[a.qstart,a.qend],
                late_query=[b.qstart,b.qend],overlap_bp=n,
                early_mapq=a.mapq,late_mapq=b.mapq,early_aligned_bp=a.aligned_bases,
                late_aligned_bp=b.aligned_bases,early_terminal_run_bp=x.aligned_run,
                late_terminal_run_bp=y.aligned_run,early_next_op=x.next_op,
                early_next_op_bp=x.next_op_bp,late_next_op=y.next_op,
                late_next_op_bp=y.next_op_bp,
                monotone=a.qstart<b.qstart and a.qend<b.qend,
                reciprocal_SA=b.geometry in r.sa_geometries and a.geometry in s.sa_geometries))
    return data


def slice_counts(mask,trim,anchor):
    """Count reference/SEQ comparisons at retained aligned anchor; no bases exported."""
    if mask is None or len(mask)<trim+anchor:
        return None
    cols=mask[trim:trim+anchor]
    return dict(matches=cols.count("="),mismatches=cols.count("X"),
                ambiguous=cols.count("?"))


def audit_anchor(groups, strict_support, regions, settings, anchor, read_ids, masks=None):
    """Read-key union compatibility; optional sequence counts are descriptive."""
    status=Counter(); observations=[]; fam=defaultdict(set); pairs=defaultdict(set)
    mask_audit=Counter()
    for key,rows in sorted(groups.items()):
        choices,why=compatible_choices(rows,settings,regions,anchor)
        status[why]+=1
        ordered=ordered_records(rows)
        for i,cs in sorted(choices.items()):
            a,b=ordered[i-1].alignment,ordered[i].alignment
            f=tuple(sorted({c.pair for c in cs}))
            fam[f].add(key)
            for p in f:pairs[p].add(key)
            cut_counts=[]
            for c in cs:
                seq=None
                if masks is not None:
                    left=slice_counts(masks.get((key,a.geometry,"right")),c.early_trim,anchor)
                    right=slice_counts(masks.get((key,b.geometry,"left")),c.late_trim,anchor)
                    if left is not None and right is not None:
                        seq={"early":left,"late":right}
                        exact=all(v["matches"]==anchor for v in (left,right))
                        mask_audit["both_anchors_exact_match" if exact else "both_anchors_compared_nonexact"]+=1
                    else:mask_audit["anchor_sequence_unavailable"]+=1
                cut_counts.append(dict(early_trim_bp=c.early_trim,late_trim_bp=c.late_trim,
                    pair=c.pair,sequence_comparison=seq))
            observations.append(dict(audit_read_id=read_ids[key],transition_index=i,
                observed_pair=_pair(_exit(a),_entry(b)),overlap_bp=a.qend-b.qstart,
                correlated_alternatives=f,cut_observations=cut_counts))
    threshold=settings.min_variant_read_keys
    family_rows=[dict(correlated_alternatives=f,n_overlap_read_keys=len(keys),
        meets_original_read_threshold=len(keys)>=threshold,interchromosomal=f[0][0][0]!=f[0][1][0])
        for f,keys in sorted(fam.items())]
    pair_rows=[dict(boundary_a=p[0],boundary_b=p[1],n_overlap_read_keys=len(keys),
        n_strict_read_keys=len(strict_support.get(p,set())),
        n_union_read_keys=len(keys|strict_support.get(p,set())),
        hypothetical_union_meets_threshold=len(keys|strict_support.get(p,set()))>=threshold,
        strict_threshold_already_met=len(strict_support.get(p,set()))>=threshold,
        interchromosomal=p[0][0]!=p[1][0]) for p,keys in sorted(pairs.items())]
    summary=dict(anchor_bp=anchor,max_overlap_bp=MAX_OVERLAP,
        compatible_read_groups=status["geometrically_compatible"],overlap_transitions=len(observations),
        distinct_families=len(fam),recurrent_families=sum(x["meets_original_read_threshold"] for x in family_rows),
        recurrent_interchromosomal_families=sum(x["interchromosomal"] and x["meets_original_read_threshold"] for x in family_rows),
        hypothetical_new_threshold_pair_hypotheses=sum(x["hypothetical_union_meets_threshold"] and not x["strict_threshold_already_met"] for x in pair_rows),
        dispositions=dict(sorted(status.items())),sequence_cut_observation_counts=dict(mask_audit))
    return summary,observations,family_rows,pair_rows
