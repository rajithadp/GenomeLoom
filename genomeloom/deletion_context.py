"""Research-only bounded grouping and local reference spanning evidence.

Support is a read-key partition, not variant allele frequency, copy number,
a somatic-call criterion, or physical topology classification.
"""
from __future__ import annotations

from bisect import bisect_left,bisect_right
from collections import Counter,defaultdict
import hashlib
import json

from genomeloom.bam_reconstruction import EvidenceSettings,validate_regions
from genomeloom.breakpoint_clustering import cluster_variant_links,MAX_BREAKPOINT_TOLERANCE_BP
from genomeloom.cigar_event_evidence import _split_inventory

METHOD="GenomeLoom bounded CIGAR deletion context v0.1"
SCOPE=(
    "All anchored exact CIGAR deletion pairs, including singletons, enter deterministic "
    "orientation-preserving, region-bounded grouping with observed representatives and "
    "both endpoint spans at most the specified tolerance. Groups are coordinate hypotheses, "
    "not confirmed equivalent alleles. Distinct actual read keys are unioned within each "
    "group; the same read key can contribute to multiple competing groups. For recurrent "
    "groups only, reference-spanning means one contiguous aligned M/=/X block spans the "
    "entire envelope of all member deletion intervals plus the original anchor on each "
    "side, in a retained detailed record. It is local alignment evidence, not an independently "
    "validated reference sequence or a reference allele call. Deletion-only, reference-only "
    "and both-channel keys are counted separately; the conditional deletion-only fraction "
    "excludes both-channel and uninformative keys. Not allele frequency, absolute dosage, "
    "independent molecule support or evidence of absence when unobserved. Exact and nearby "
    "compatible split pairs are listed, not merged or added. All graph/candidate outputs "
    "are unchanged. No biological, somatic or physical ecDNA/HSR classification."
)


def _check(ok,message):
    if not ok:
        raise ValueError("Deletion context reconciliation failed: "+message)


def _pair(chrom,start,end):
    return ((chrom,start,"R"),(chrom,end,"L"))


def _deletion_geometry(pair):
    if len(pair)!=2:
        return None
    r=[p for p in pair if p[2]=="R"]
    l=[p for p in pair if p[2]=="L"]
    if len(r)!=1 or len(l)!=1 or r[0][0]!=l[0][0] or r[0][1]>=l[0][1]:
        return None
    return r[0][0],r[0][1],l[0][1]


class DeletionContextObserver:
    """Collect actual retained records and read-key memberships, never exported.

    Use once with audit_cigar_events, then evaluate multiple grouping scenarios
    against that same record snapshot. No additional BAM fetch is required.
    """
    def __init__(self):
        self._records=[]
        self._support=defaultdict(set)
        self._observations=Counter()
        self._validated=False
        self._event_rows={}
        self._eligible_keys=set()
        self._audit_digest=None

    def note_record(self,record):
        _check(not self._validated,"observer already finalized")
        self._records.append(record)
        self._eligible_keys.add(record.read_key)

    def note_event(self,event,record):
        _check(not self._validated,"observer already finalized")
        if event.kind=="deletion":
            pair=_pair(event.chrom,event.start0,event.end0)
            self._support[pair].add(record.read_key)
            self._observations[pair]+=1

    def reconcile(self,audit):
        _check(not self._validated,"observer already finalized")
        rows={}
        for e in audit["events"]:
            if e["kind"]=="deletion":
                p=_pair(e["chrom"],e["start0"],e["end0"])
                _check(p not in rows,"duplicate exact deletion inventory")
                rows[p]=e
        _check(len(self._records)==audit["diagnostics"].get("inspected_unique_records",0),
               "retained record inventory")
        _check(set(rows)==set(self._support),"exact deletion inventory")
        _check(all(len(self._support[p])==r["n_distinct_read_keys"] and
                   self._observations[p]==r["n_record_observations"] and
                   self._support[p]<=self._eligible_keys
                   for p,r in rows.items()),"exact event support and occurrences")
        self._event_rows=rows
        self._audit_digest=hashlib.sha256(json.dumps(audit,sort_keys=True,allow_nan=False).encode()).hexdigest()
        self._validated=True

    def evaluate(self,audit,tolerance_bp,*,split_evidence=None):
        _check(self._validated,"reconcile exact CIGAR inventory first")
        if type(tolerance_bp) is not int or not 0<=tolerance_bp<=MAX_BREAKPOINT_TOLERANCE_BP:
            raise ValueError("Invalid deletion endpoint tolerance.")
        from genomeloom.bam_reconstruction import Region
        regions=validate_regions([Region(**r) for r in audit["regions"]])
        settings=EvidenceSettings(**audit["settings"])
        settings.validate()
        _check(settings.breakpoint_tolerance_bp==0,"exact input setting")
        _check(self._audit_digest==hashlib.sha256(json.dumps(audit,sort_keys=True,allow_nan=False).encode()).hexdigest(),
               "reconciled exact audit snapshot")
        if split_evidence is not None:
            _check(split_evidence["graph"]["sample"]==audit["sample"] and
                   split_evidence["graph"]["assembly"]==audit["assembly"] and
                   split_evidence["regions"]==audit["regions"] and
                   EvidenceSettings(**split_evidence["settings"])==settings,
                   "split sample, assembly, regions and settings")
        split=_split_inventory(split_evidence)
        anchor=settings.reference_anchor
        minimum=settings.min_variant_read_keys
        if tolerance_bp:
            mapping,clusters=cluster_variant_links(self._support,regions,tolerance_bp)
        else:
            mapping={p:p for p in self._support}
            clusters=[dict(representative=p,members=[p],keys=keys)
                      for p,keys in sorted(self._support.items())]
        members=[p for c in clusters for p in c["members"]]
        _check(len(members)==len(set(members)) and set(members)==set(self._support) and
               set(mapping)==set(self._support),"complete nonduplicated cluster partition")
        pending=defaultdict(list)
        prepared=[]
        for i,c in enumerate(clusters,1):
            pairs=sorted(c["members"])
            geom=[_deletion_geometry(p) for p in pairs]
            _check(all(x is not None for x in geom),"deletion orientation")
            chrom=geom[0][0]
            _check(all(x[0]==chrom for x in geom),"mixed chromosome cluster")
            starts=[x[1] for x in geom]
            ends=[x[2] for x in geom]
            left_min,left_max=min(starts),max(starts)
            right_min,right_max=min(ends),max(ends)
            _check(max(left_max-left_min,right_max-right_min)<=tolerance_bp,
                   "bounded endpoint span")
            union=set().union(*(self._support[p] for p in pairs))
            _check(union==c["keys"] and c["representative"] in pairs and
                   all(mapping[p]==c["representative"] for p in pairs),
                   "observed representative and support union")
            _check(c["representative"]==min(pairs,key=lambda p:(-len(self._support[p]),p)),
                   "strongest observed representative")
            recurrent=len(union)>=minimum
            start,end=left_min-anchor,right_max+anchor
            _check(any(r.chrom==chrom and r.start0<=start and end<=r.end0 for r in regions),
                   "complete reference envelope outside region")
            idx=len(prepared)
            prepared.append(dict(group_id=f"D{i}",chrom=chrom,
                representative_start0=_deletion_geometry(c["representative"])[1],
                representative_end0=_deletion_geometry(c["representative"])[2],
                left_min0=left_min,left_max0=left_max,right_min0=right_min,right_max0=right_max,
                reference_envelope_start0=start,reference_envelope_end0=end,
                pairs=pairs,representative=c["representative"],keys=union,recurrent=recurrent))
            if recurrent:
                pending[chrom].append((start,end,idx))

        # One contiguous aligned block must cover the ENTIRE group envelope.
        # Index recurrent group starts for interval containment; do not infer
        # support from coverage depth, two disjoint blocks or separate records.
        starts_by_chrom={}
        for chrom,items in pending.items():
            items.sort()
            starts_by_chrom[chrom]=[x[0] for x in items]
        reference=defaultdict(set)
        for record in self._records:
            chrom=record.alignment.chrom
            if chrom not in pending:
                continue
            items=pending[chrom]
            starts=starts_by_chrom[chrom]
            for lo,hi in record.matched_blocks:
                a=bisect_left(starts,lo)
                b=bisect_right(starts,hi)
                for j in range(a,b):
                    _,end,idx=items[j]
                    if end<=hi:
                        reference[idx].add(record.read_key)

        # Only deletion-oriented split links can be compared with the
        # bounded group. No support pooling between channels in this version.
        split_by_chrom=defaultdict(list)
        if split is not None:
            for pair,(status,count) in split.items():
                g=_deletion_geometry(pair)
                if g is not None:
                    split_by_chrom[g[0]].append((g[1],g[2],status,count))
        rows=[]
        for idx,c in enumerate(prepared):
            union=c["keys"]
            recurrent=c["recurrent"]
            row={k:v for k,v in c.items() if k not in (
                "pairs","representative","keys","recurrent")}
            row.update(
                representative_event_id=self._event_rows[c["representative"]]["event_id"],
                n_exact_members=len(c["pairs"]),
                n_sum_member_read_key_counts=sum(len(self._support[p]) for p in c["pairs"]),
                n_deletion_read_keys=len(union),
                meets_channel_support_threshold=recurrent,
                members=[dict(event_id=self._event_rows[p]["event_id"],
                              start0=_deletion_geometry(p)[1],end0=_deletion_geometry(p)[2],
                              n_distinct_read_keys=len(self._support[p])) for p in c["pairs"]])
            row.update(reference_assessment="assessed" if recurrent else "not_assessed_below_support",
                       n_reference_spanning_read_keys=None,n_deletion_only_read_keys=None,
                       n_reference_only_read_keys=None,n_both_read_keys=None,
                       n_directionally_informative_read_keys=None,conditional_deletion_only_fraction=None,
                       deletion_only_meets_channel_threshold=None)
            if recurrent:
                ref=reference[idx]
                a,b,both=union-ref,ref-union,union&ref
                _check(ref<=self._eligible_keys and len(a)+len(both)==len(union) and
                       len(b)+len(both)==len(ref),"within-group read key partition")
                n=len(a)+len(b)
                row.update(n_reference_spanning_read_keys=len(ref),
                           n_deletion_only_read_keys=len(a),n_reference_only_read_keys=len(b),
                           n_both_read_keys=len(both),n_directionally_informative_read_keys=n,
                           conditional_deletion_only_fraction=len(a)/n if n else None,
                           deletion_only_meets_channel_threshold=len(a)>=minimum)
            compatible=[]
            if split is not None and recurrent:
                for s,e,status,count in split_by_chrom[row["chrom"]]:
                    # Adding the observed split pair must still satisfy both
                    # full endpoint ranges, not just match a representative.
                    if (max(row["left_max0"],s)-min(row["left_min0"],s)<=tolerance_bp and
                            max(row["right_max0"],e)-min(row["right_min0"],e)<=tolerance_bp):
                        compatible.append(dict(start0=s,end0=e,status=status,n_distinct_read_keys=count))
            row["compatible_split_pairs"]=(sorted(compatible,key=lambda d:(d["start0"],d["end0"]))
                                          if recurrent and split is not None else None)
            rows.append(row)
        recurrent=[r for r in rows if r["meets_channel_support_threshold"]]
        summary=dict(exact_deletion_groups=len(self._support),grouped_deletion_pairs=len(rows),
                     recurrent_groups=len(recurrent),
                     recurrent_groups_with_multiple_exact_members=sum(r["n_exact_members"]>1 for r in recurrent),
                     recurrent_groups_with_reference_spanning=sum(r["n_reference_spanning_read_keys"]>0 for r in recurrent),
                     recurrent_groups_with_both_read_keys=sum(r["n_both_read_keys"]>0 for r in recurrent),
                     recurrent_groups_deletion_only_meets_threshold=sum(r["deletion_only_meets_channel_threshold"] for r in recurrent),
                     recurrent_groups_with_compatible_accepted_split=sum(
                         any(s["status"]=="accepted" for s in r["compatible_split_pairs"] or [])
                         for r in recurrent) if split is not None else None,
                     recurrent_groups_with_compatible_below_threshold_split=sum(
                         any(s["status"]=="below_threshold" for s in r["compatible_split_pairs"] or [])
                         for r in recurrent) if split is not None else None)
        return dict(schema_version=1,method=METHOD,scope=SCOPE,sample=audit["sample"],
                    assembly=audit["assembly"],coordinate_system="0-based half-open",
                    min_event_bp=audit["min_event_bp"],aligned_anchor_bp=anchor,
                    min_channel_read_keys=minimum,tolerance_bp=tolerance_bp,
                    split_comparison="Supplied" if split is not None else "Not_supplied",
                    regions=audit["regions"],summary=summary,groups=rows)
