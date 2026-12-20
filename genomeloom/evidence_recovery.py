"""Opt-in aggregate attrition audit of the existing regional graph builder.

This observer changes no filtering, geometry, support thresholds, graph or
candidate output. Internal read keys are never placed in the exported audit.
"""
from __future__ import annotations

from collections import Counter, defaultdict
from dataclasses import dataclass, field
import hashlib
from statistics import median

METHOD = "GenomeLoom ordered evidence recovery audit v0.1"
SCOPE = (
    "Aggregate diagnostic of actual fetched BAM records, existing strict read-key grouping, "
    "observed variant transitions, accepted support, exact reference bridges and retained chains. "
    "Counts refer to the same declared regional fetch only. A fetched alignment representation "
    "is not a unique biological molecule; raw geometry fingerprints deduplicate repeat fetches "
    "but may distinguish equivalent CIGAR encodings. SA-reported missing geometries are hints, "
    "not observed BAM records or new evidence. All first-failure reasons follow the existing "
    "filter order; overlapping rejection categories are not additive. Multi-variant chains "
    "contain at least two accepted variant transitions, not necessarily different junction IDs. "
    "No threshold relaxation, inferred bridge, SA-only junction, genome-wide read completion, "
    "physical topology classification or biological accuracy assessment."
)


def _check(ok,message):
    if not ok:
        raise ValueError("Recovery audit reconciliation failed: "+message)


def _counts(counter):
    return dict(sorted(counter.items()))


def _bucket(n):
    return str(n) if n<3 else "3_plus"


def _gap_bin(n):
    for limit in (10,50,100,250,1000):
        if n<=limit:
            return f"1_to_{limit}" if limit==10 else {
                50:"11_to_50",100:"51_to_100",250:"101_to_250",1000:"251_to_1000"
            }[limit]
    return "above_1000"


@dataclass
class _Read:
    eligible: int=0
    status: str="no_eligible_geometry"
    query_length: int|None=None
    reported_or_observed: int=0
    missing_overlap: bool=False
    missing_outside: bool=False
    first_query_failure: str|None=None
    links: Counter=field(default_factory=Counter)
    accepted: int=0
    below: int=0
    adjacent_accepted: int=0
    bridges: Counter=field(default_factory=Counter)
    retained_variants: list=field(default_factory=list)


class RecoveryAudit:
    """Collect aggregate-only diagnostic information from optional builder hooks.

    A completed raw fetch can be shared read-only by independent graph scenarios.
    The per-scenario state is new for every fork. Never reuse a scenario observer
    for a second builder invocation.
    """
    def __init__(self):
        self._raw=defaultdict(set)
        self._fetch_rejected=defaultdict(set)
        self._fetch_counts=Counter()
        self._structural_rejected=defaultdict(set)
        self._structural_counts=Counter()
        self._fetch_complete=False
        self._reads=defaultdict(_Read)
        self._chain_keys=defaultdict(set)
        self._finished=False

    def note_fetch(self,key,chrom,start,reverse,cigar):
        # Record representation, independent of fetch interval and alignment
        # flags. Do not retain CIGAR strings or raw names in the report.
        self._raw[key].add(hashlib.sha256(repr((chrom,start,reverse,cigar)).encode()).digest())

    def note_rejection(self,key,reason):
        self._fetch_counts[reason]+=1
        self._fetch_rejected[reason].add(key)

    def note_structural(self,key,valid_sa,max_indel,limit):
        for reason,failed in (("invalid_or_excessive_SA_metadata",not valid_sa),
                               ("internal_indel_above_limit",max_indel>limit)):
            if failed:
                self._structural_counts[reason]+=1
                self._structural_rejected[reason].add(key)

    def mark_fetch_complete(self):
        self._fetch_complete=True

    def fork(self):
        result=RecoveryAudit()
        result._raw=self._raw
        result._fetch_rejected=self._fetch_rejected
        result._fetch_counts=self._fetch_counts
        result._structural_rejected=self._structural_rejected
        result._structural_counts=self._structural_counts
        result._fetch_complete=self._fetch_complete
        return result

    def note_group(self,key,rows,why,regions,settings):
        r=self._reads[key]
        _check(r.status=="no_eligible_geometry","duplicate group observer")
        r.eligible=len(rows)
        r.status=why
        lengths={x.alignment.qlength for x in rows}
        r.query_length=next(iter(lengths)) if len(lengths)==1 else None
        actual={x.alignment.geometry for x in rows}
        hinted={v for x in rows for v in x.sa_geometries}
        r.reported_or_observed=len(actual|hinted)
        for chrom,start,end,*_ in hinted-actual:
            overlap=any(p.chrom==chrom and p.start0<end and start<p.end0 for p in regions)
            r.missing_overlap|=overlap
            r.missing_outside|=not overlap
        if why=="ambiguous_query_order_or_gap":
            ordered=sorted(rows,key=lambda x:(x.alignment.qstart,x.alignment.qend,x.alignment.geometry))
            for a,b in zip(ordered,ordered[1:]):
                x,y=a.alignment,b.alignment
                gap=y.qstart-x.qend
                if x.qstart>=y.qstart:
                    r.first_query_failure="nonincreasing_query_start"
                elif gap<0:
                    r.first_query_failure="overlap_"+_gap_bin(-gap)
                elif gap>settings.max_query_gap:
                    r.first_query_failure="gap_"+_gap_bin(gap)
                if r.first_query_failure:
                    break
            _check(r.first_query_failure is not None,"query order first failure unavailable")

    def note_link(self,key,reason):
        self._reads[key].links[reason]+=1

    def note_projected_links(self,key,links,variant_ids):
        r=self._reads[key]
        accepted=[p is not None and p[2] in variant_ids for p in links]
        r.accepted=sum(accepted)
        r.below=sum(p is not None for p in links)-r.accepted
        r.adjacent_accepted=sum(a and b for a,b in zip(accepted,accepted[1:]))

    def note_bridge(self,key,reason):
        self._reads[key].bridges[reason]+=1

    def note_run(self,key,signature,n_variants):
        _check(n_variants>=1,"retained run without variant transition")
        self._reads[key].retained_variants.append(n_variants)
        self._chain_keys[signature].add(key)

    def finish(self,evidence):
        _check(not self._finished,"scenario already exported")
        self._finished=True
        diag=evidence["diagnostics"]
        groups=Counter(r.status for r in self._reads.values())
        _check(len(self._reads)==diag["unique_eligible_read_keys"] and
               sum(r.eligible for r in self._reads.values())==diag["unique_eligible_alignment_records"],
               "eligible group inventory")
        _check(all(diag.get("read_keys_"+k,0)==v for k,v in groups.items()),"group first-failure counts")
        if self._fetch_complete:
            _check(set(self._reads)<=set(self._raw),"eligible group without raw fetch")
            _check(all(self._fetch_counts[k]==diag.get(k,0) for k in (
                "excluded_flags","excluded_cigar_or_span","excluded_mapq_or_length")),"fetch rejection counts")
        variant_ids={j["id"] for j in evidence["graph"]["junctions"] if j["kind"]=="variant"}
        observed_chains={(tuple(c["segments"]),tuple(c["junctions"])):c for c in evidence["chain_evidence"]}
        _check(set(observed_chains)==set(self._chain_keys),"retained chain signatures")
        chain_summary=[]
        multi_keys=set()
        all_keys=set()
        for signature,c in observed_chains.items():
            support=self._chain_keys[signature]
            _check(len(support)==c["n_distinct_read_keys"],"chain distinct read support")
            nv=sum(j in variant_ids for j in signature[1])
            chain_summary.append(dict(chain_id=c["chain_id"],variant_transitions=nv,
                                      total_transitions=c["n_transitions"],n_distinct_read_keys=len(support)))
            all_keys.update(support)
            if nv>=2:
                multi_keys.update(support)
        link_counts=Counter()
        bridge_counts=Counter()
        bridge_key_counts=Counter()
        query_failures=Counter()
        by_eligible=defaultdict(Counter)
        by_raw_three=Counter()
        lost_after_two=Counter()
        hint_counts=Counter()
        lengths=defaultdict(list)
        funnel=Counter()
        for key,r in self._reads.items():
            link_counts.update(r.links)
            bridge_counts.update(r.bridges)
            bridge_key_counts.update(r.bridges.keys())
            by_eligible[_bucket(r.eligible)][r.status]+=1
            if r.query_length is not None:
                lengths[_bucket(r.eligible)].append(r.query_length)
            if r.first_query_failure:
                query_failures[r.first_query_failure]+=1
            if r.reported_or_observed>=3:
                hint_counts["three_or_more_distinct_observed_or_SA_reported_geometries"]+=1
                if r.eligible<3:
                    hint_counts["three_or_more_hinted_but_fewer_than_three_eligible"]+=1
            if r.missing_overlap or r.missing_outside:
                hint_counts["any_missing_SA_geometry"]+=1
                if r.missing_overlap:
                    hint_counts["missing_SA_geometry_overlaps_declared_region"]+=1
                if r.missing_outside:
                    hint_counts["missing_SA_geometry_outside_all_declared_regions"]+=1
                if r.status=="single_observed_alignment":
                    hint_counts["single_eligible_geometry_with_missing_SA_hint"]+=1
            if r.eligible>=3:
                funnel["eligible_three_plus"]+=1
            if r.status=="linked_actual_records":
                _check(sum(r.links.values())==r.eligible-1,"linked pair inventory")
                _check(r.accepted+r.below==r.links["in_region_variant"],"variant acceptance partition")
                _check(sum(r.bridges.values())==r.adjacent_accepted,"adjacent accepted bridge inventory")
                _check(sum(r.retained_variants)==r.accepted,"retained variant observation conservation")
                _check(r.bridges["joined"]==sum(n-1 for n in r.retained_variants),"joined bridge conservation")
                if r.eligible>=3:
                    funnel["linked_three_plus"]+=1
                if r.links["in_region_variant"]>=2:
                    funnel["two_plus_local_variant_observations"]+=1
                if r.accepted>=2:
                    funnel["two_plus_accepted_variant_observations"]+=1
                    if r.adjacent_accepted:
                        funnel["two_plus_consecutive_accepted_variants"]+=1
                    if any(n>=2 for n in r.retained_variants):
                        funnel["retained_multi_variant_chain"]+=1
                    else:
                        lost_after_two["nonconsecutive_accepted_variants" if not r.adjacent_accepted
                                       else "all_attempted_bridges_failed"]+=1
            else:
                _check(not r.links and not r.bridges and not r.retained_variants,"rejected group contributed chain")
        if self._fetch_complete:
            for key,geometries in self._raw.items():
                if len(geometries)>=3:
                    funnel["fetched_three_plus_record_representations"]+=1
                    by_raw_three[self._reads[key].status if key in self._reads else "no_eligible_geometry"]+=1
            by_eligible["0"]["no_eligible_geometry"]=len(set(self._raw)-set(self._reads))
        ordered_funnel=["eligible_three_plus","linked_three_plus","two_plus_local_variant_observations",
                        "two_plus_accepted_variant_observations","two_plus_consecutive_accepted_variants",
                        "retained_multi_variant_chain"]
        numbers=[funnel[k] for k in ordered_funnel]
        _check(all(a>=b for a,b in zip(numbers,numbers[1:])),"multi-variant funnel not nested")
        _check(funnel["retained_multi_variant_chain"]==len(multi_keys),"multi-variant key inventory")
        _check(link_counts["contiguous_reference_split"]==diag.get("contiguous_reference_split_pairs",0) and
               link_counts["outside_declared_regions"]==diag.get("split_pairs_outside_declared_regions",0),
               "original pair diagnostics")
        return dict(schema_version=1,method=METHOD,scope=SCOPE,settings=evidence["settings"],
                    sample=evidence["graph"]["sample"],assembly=evidence["graph"]["assembly"],regions=evidence["regions"],
                    fetch_audit_status="Complete" if self._fetch_complete else "Not_supplied",
                    n_total_fetched_record_occurrences=diag.get("fetched_records") if self._fetch_complete else None,
                    n_named_nonsecondary_mapped_fetched_keys=len(self._raw) if self._fetch_complete else None,
                    funnel_read_keys=dict(fetched_three_plus_record_representations=
                        funnel["fetched_three_plus_record_representations"] if self._fetch_complete else None,
                        **{k:funnel[k] for k in ordered_funnel}),
                    first_failure_by_eligible_geometry_count={k:_counts(v) for k,v in sorted(by_eligible.items())},
                    fetched_three_plus_first_group_status=_counts(by_raw_three) if self._fetch_complete else None,
                    fetch_rejections={k:dict(fetched_record_occurrences=v,distinct_read_keys=len(self._fetch_rejected[k]),
                        read_keys_with_three_plus_raw_representations=sum(len(self._raw[key])>=3 for key in self._fetch_rejected[k]))
                                      for k,v in sorted(self._fetch_counts.items())} if self._fetch_complete else None,
                    structural_rejections={k:dict(fetched_record_occurrences=v,distinct_read_keys=len(self._structural_rejected[k]),
                        read_keys_with_three_plus_raw_representations=sum(len(self._raw[key])>=3 for key in self._structural_rejected[k]))
                                           for k,v in sorted(self._structural_counts.items())} if self._fetch_complete else None,
                    missing_SA_hints=_counts(hint_counts),first_query_order_or_gap_failures=_counts(query_failures),
                    eligible_geometry_query_lengths={k:dict(n_consistent_keys=len(v),median_bp=median(v))
                                                     for k,v in sorted(lengths.items())},
                    link_observations=dict(_counts(link_counts),
                        accepted_variant=sum(r.accepted for r in self._reads.values()),
                        below_threshold_variant=sum(r.below for r in self._reads.values())),
                    bridge_attempts={k:dict(attempts=v,distinct_read_keys=bridge_key_counts[k]) for k,v in sorted(bridge_counts.items())},
                    two_plus_accepted_but_no_multi_variant_chain=_counts(lost_after_two),
                    n_distinct_chains=len(chain_summary),
                    n_distinct_multi_variant_chains=sum(c["variant_transitions"]>=2 for c in chain_summary),
                    n_read_keys_with_any_retained_chain=len(all_keys),n_read_keys_with_multi_variant_chain=len(multi_keys),
                    chain_summary=chain_summary,
                    reconciliation="Passed",physical_localisation="Not_assessed")
