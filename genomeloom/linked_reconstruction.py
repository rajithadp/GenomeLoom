"""Experimental end-to-end fixed-policy reconstruction from local indexed BAM.

The original depth inventory is retained; linked expansion changes only the
regional fetch plan. All graph edges are reconstructed from actual regional
records under the existing strict/coherent/conditional rules. A sequence
overlap scenario is never merged with another graph. Report unions are exact
architecture inventories, not new walks. No production defaults change.
"""
from __future__ import annotations

from collections import defaultdict
from copy import deepcopy
from dataclasses import asdict
import hashlib
from pathlib import Path
import re

from genomeloom import automatic_discovery as ad
from genomeloom import experimental_protocol as exp
from genomeloom import linked_region_expansion as lr
from genomeloom.analysis_job import _same_inputs, _stamp, _bam_and_reference
from genomeloom.bam_reconstruction import (
    Region, EvidenceSettings, read_bam_evidence_records, build_graph_from_records,
    _states_for_group, _entry, _exit, _pair, _reference_connection, _port_in_regions,
)
from genomeloom.evidence_recovery import RecoveryAudit
from genomeloom.junction_evidence import alignment_from_cigar
from genomeloom.terminal_anchor_evidence import MAX_OVERLAP, ordered_records
from genomeloom.indel_anchor_evidence import audit_indel_anchors, sequence_track
from genomeloom.ambiguity_graph import ambiguity_components, scenario_plan, selected_read_pairs
from genomeloom.reference_run_search import ReferenceRunLimits, reconstruct_reference_runs
from genomeloom.candidate_prioritisation import architecture_key

METHOD = "GenomeLoom experimental linked reconstruction v1"
LIMITS = ReferenceRunLimits(8,3,300,100000)
SETTINGS = EvidenceSettings()
COMPLETE = "Complete_within_declared_protocol"
EMPTY = "Not_searched_no_discovery_regions"
INCOMPLETE = "Incomplete_observed_hypotheses"
SCOPE = (
    "Experimental depth and actual-record linked region expansion, followed by "
    "independent strict and coherent 20 bp graph reconstruction and primary zero-indel "
    "sequence-supported conditional overlap scenarios. Exact architecture unions "
    "and ambiguity-aware review are not physical localisation, calibrated abundance fitting, "
    "a classifier, or evidence that all candidates coexist. Truncated or incomplete "
    "scenarios do not establish absence. Original alignment reference identity "
    "is user-declared; checksum and BAM/FASTA dictionary are verified."
)

def check(ok, message):
    if not ok:
        raise ValueError(message)


def hash_file(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for chunk in iter(lambda: f.read(1024**2), b""):
            h.update(chunk)
    return h.hexdigest()


def protocol_policy():
    return dict(depth=exp.policy(), linked=deepcopy(lr.POLICY),
                evidence=asdict(SETTINGS), limits=asdict(LIMITS),
                indel_budgets=[exp.PRIMARY_INDEL_BUDGET_BP])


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


class OverlapCapture(StrictCapture):
    def __init__(self):
        super().__init__()
        self.query_failures = {}

    def note_group(self, key, rows, why, regions, settings):
        super().note_group(key, rows, why, regions, settings)
        # Existing builder has already excluded blocked groups, conflicting
        # records, missing partners and other earlier first failures.
        if why == "ambiguous_query_order_or_gap":
            self.query_failures[key] = tuple(rows)



def sequence_tracks(source,regions,groups,settings,reference):
    """Read only the required original CIGAR terminal columns, using verified FASTA."""
    import pysam
    stamps=reference["input_stamps"]
    reference_path=Path(stamps["reference"]["path"])
    check(_same_inputs(stamps) and _same_inputs(source["input_stamps"]),
          "Reference or BAM inputs changed before sequence comparison.")
    desired={}
    for key,rows in groups.items():
        ordered=ordered_records(rows)
        for r,s in zip(ordered,ordered[1:]):
            a,b=r.alignment,s.alignment
            if 0<a.qend-b.qstart<=MAX_OVERLAP:
                desired.setdefault((key,a.geometry),{})["right"]=a
                desired.setdefault((key,b.geometry),{})["left"]=b
    masks={}; fetched=0
    with pysam.FastaFile(str(reference_path)) as ref, pysam.AlignmentFile(
            source["input_stamps"]["bam"]["path"],"rb",require_index=True,
            index_filename=source["input_stamps"]["bai"]["path"]) as bam:
        check(hashlib.sha256(str(bam.header).encode()).hexdigest()==source["bam_header_sha256"],
              "BAM header changed during sequence comparison.")
        for region in regions:
            check(region.chrom in ref.references and ref.get_reference_length(region.chrom)==
                bam.get_reference_length(region.chrom),"Reference/BAM contig lengths differ.")
        for region in regions:
            for r in bam.fetch(region.chrom,region.start0,region.end0):
                fetched+=1
                check(fetched<=settings.max_fetched_records,"Sequence fetch exceeded original budget.")
                if r.is_unmapped or r.is_secondary or r.is_paired or r.is_duplicate or r.is_qcfail:
                    continue
                key=(str(r.get_tag("RG")) if r.has_tag("RG") else "",r.query_name)
                if key not in groups:continue
                try:
                    a=alignment_from_cigar(r.reference_name,r.reference_start+1,
                        "-" if r.is_reverse else "+",r.cigarstring or "",r.mapping_quality)
                except (ValueError,TypeError):
                    continue
                for side,expected in desired.get((key,a.geometry),{}).items():
                    if a!=expected:continue
                    k=(key,a.geometry,side)
                    mask=sequence_track(r,a,side,ref)
                    if k not in masks:masks[k]=mask
                    elif masks[k]!=mask:masks[k]=None  # conflicting SEQ, fail closed
    check(_same_inputs(stamps) and _same_inputs(source["input_stamps"]),
          "Reference or BAM inputs changed during sequence comparison.")
    return masks,dict(reference_sha256=reference["sha256"],reference_fai_sha256=reference["fai_sha256"],
        desired_terminal_ends=sum(len(v) for v in desired.values()),
        compared_terminal_ends=sum(v is not None for v in masks.values()),
        sequence_fetch_occurrences=fetched)


def independent_reference_check(records,blocked,ev,settings):
    """Independently inventory verified spanning read keys at every graph cut.

    No projected boundary, variant read union or dosage is accepted as evidence
    for reference continuity. Handle duplicate/conflicting records separately.
    """
    seen={}
    conflicts=set()
    blocked=set(blocked)
    for r in records:
        a=r.alignment
        if a.mapq==255 or a.mapq<settings.min_mapq or a.aligned_bases<settings.min_aligned_bases:
            blocked.add(r.read_key)
            continue
        key=(r.read_key,a.geometry)
        if key in conflicts:
            continue
        if key in seen and seen[key]!=r:
            conflicts.add(key)
            blocked.add(r.read_key)
            del seen[key]
        else:
            seen[key]=r
    s=ev["graph"]["segments"]
    left={(r["chrom"],r["end0"]):r["id"] for r in s}
    right={(r["chrom"],r["start0"]):r["id"] for r in s}
    cuts=set(left)&set(right)
    actual={(j["boundary_a"][0],j["boundary_a"][1]):j["n_distinct_read_keys"]
            for j in ev["junction_evidence"] if j["kind"]=="reference"}
    # Iterate per chromosome, with binary lookup of possible anchored cuts.
    from bisect import bisect_left,bisect_right
    from collections import defaultdict
    by_chrom=defaultdict(list)
    for c,p in sorted(cuts):
        by_chrom[c].append(p)
    support=defaultdict(set)
    anchor=settings.reference_anchor
    for r in seen.values():
        if not r.structural_eligible or r.read_key in blocked:
            continue
        c=r.alignment.chrom
        pos=by_chrom[c]
        for lo,hi in r.matched_blocks:
            if hi-lo<2*anchor:
                continue
            for x in pos[bisect_left(pos,lo+anchor):bisect_right(pos,hi-anchor)]:
                support[c,x].add(r.read_key)
    expected={p:len(keys) for p,keys in support.items() if len(keys)>=settings.min_reference_read_keys}
    check(expected==actual,"Independent reference support replay differs.")
    check(ev["diagnostics"].get("reference_boundaries_below_support",0)==len(cuts)-len(expected),
          "Independent unsupported-reference boundary inventory differs.")


def pair(row):
    return tuple(sorted((tuple(row["boundary_a"]),tuple(row["boundary_b"]))))


def check_joint_projection(ev,strict_support,chosen,threshold):
    """Independently union strict and chosen read keys over the reported input partition."""
    added=defaultdict(set)
    for key,p in chosen.items():
        added[p].add(key)
    check(not (set(chosen) & set().union(*strict_support.values())),
            "Recovered key also used as strict evidence.")
    raw=set(strict_support)|set(added)
    projection=ev["coherent_port_projection"]
    check(projection["conditional_overlap_inputs"] is True,"Missing conditional-input declaration.")
    seen=set()
    accepted={pair(j):j for j in ev["junction_evidence"] if j["kind"]=="variant"}
    expected=set()
    for row in projection["projected_pairs"]:
        q=pair(row)
        a,b=set(),set()
        for member in row["members"]:
            p=pair(member)
            check(p in raw and p not in seen,"Raw pair duplicated or fabricated.")
            seen.add(p)
            s,r=strict_support.get(p,set()),added.get(p,set())
            check(member["n_original_strict_read_keys"]==len(s) and
                    member["n_experimental_recovered_read_keys"]==len(r) and
                    member["n_distinct_read_keys"]==len(s|r),"Member support differs.")
            a.update(s)
            b.update(r)
        check(not a&b and row["n_original_strict_read_keys"]==len(a) and
                row["n_experimental_recovered_read_keys"]==len(b) and
                row["n_distinct_read_keys"]==len(a|b),"Projected support differs.")
        check(row["observed_exact_pair"]==(q in strict_support),"Exact observation label differs.")
        check(row["accepted"]==(len(a|b)>=threshold),"Projected threshold differs.")
        if row["accepted"]:
            expected.add(q)
            j=accepted[q]
            check(j["n_distinct_read_keys"]==len(a|b) and
                    j["n_original_strict_read_keys"]==len(a) and
                    j["n_experimental_recovered_read_keys"]==len(b),"Accepted support differs.")
    check(raw==seen and expected==set(accepted),"Projected inventory differs.")


def verify_reference(path, expected_sha, source):
    """Check declared exact reference before attempting any sequence-backed cuts."""
    check(isinstance(expected_sha,str) and re.fullmatch(r"[a-fA-F0-9]{64}",expected_sha),
          "Provide the original reference FASTA SHA-256.")
    p=Path(path).expanduser().resolve(strict=True)
    check(p.is_file() and p.suffix.lower() in (".fa",".fasta",".fna"),
          "Use the uncompressed original alignment reference FASTA.")
    fai=Path(str(p)+".fai")
    check(fai.is_file(),"Adjacent FASTA .fai required; run samtools faidx first.")
    stamps={"reference":_stamp(p),"fai":_stamp(fai)}
    check(hash_file(p)==expected_sha.lower(),"Reference FASTA SHA-256 mismatch.")
    mapping=_bam_and_reference(Path(source["input_stamps"]["bam"]["path"]),
        Path(source["input_stamps"]["bai"]["path"]),p,fai)
    check(mapping["bam_header_sha256"]==source["bam_header_sha256"],
          "Reference check BAM header differs from the original discovery.")
    check(_same_inputs(stamps) and _same_inputs(source["input_stamps"]),
          "Reference or BAM inputs changed during preflight.")
    return dict(sha256=expected_sha.lower(),fai_sha256=mapping["fasta_index_sha256"],
                input_stamps=stamps,mapping=mapping,
                identity_scope="Declared original FASTA; checksum and contig names/lengths verified, not independent alignment-reference certification.")


def exact_support(evidence):
    rows=[j for j in evidence["junction_evidence"] if j["kind"]=="variant"]
    rows+=evidence["below_threshold_variant_links"]
    counts={pair(j):j["n_distinct_read_keys"] for j in rows}
    check(len(counts)==len(rows),"Duplicate exact pair.")
    return counts


def graph_pairs(graph):
    seg={s["id"]:s for s in graph["segments"]}
    def endpoint(p):
        s=seg[p["segment"]]
        return (s["chrom"],s["start0"] if p["side"]=="L" else s["end0"],p["side"])
    return {tuple(sorted((endpoint(j["a"]),endpoint(j["b"]))))
            for j in graph["junctions"] if j["kind"]=="variant"}


class Inventory:
    """Collect exact architecture keys, never keep or join raw graphs."""
    def __init__(self):
        self.all=set()
        self.review=set()
        self.expanded=set()
        self.opens=set()
        self.pairs=set()
        self.issues=[]
        self.alias_issues=[]
        self.scenarios=[]

    def add(self,sid,evidence,report):
        review=exp.review_circular_candidates(evidence,report,confirmed=True)
        cs={c["id"]:architecture_key(c,True) for c in report["circular_candidates"]}
        self.all.update(cs.values())
        self.review.update(cs[i] for i in review["original_review_ids"])
        self.expanded.update(cs[i] for i in review["ambiguity_aware_ids"])
        self.opens.update(architecture_key(c,False) for c in report["open_candidates"])
        self.pairs.update(graph_pairs(report["source_graph"]))
        if any(report[k]["status"]!="Complete_within_declared_bounds"
               for k in ("circular_search","open_search")):
            self.issues.append("Truncated_search:"+sid)
        if review["alias_audit_status"] not in ("Complete_within_declared_audit_bounds",
                                                "No_emitted_circular_candidates"):
            self.alias_issues.append(sid+":"+review["alias_audit_status"])
        self.scenarios.append(dict(id=sid,status="Searched",graph_sha256=report["graph_sha256"],
            circles=len(cs),open=report["n_open_candidates"],
            review=len(review["original_review_ids"]),
            ambiguity_aware=len(review["ambiguity_aware_ids"]),
            circular_search=report["circular_search"]["status"],
            open_search=report["open_search"]["status"],alias_audit_status=review["alias_audit_status"]))
        return review

    def result(self,empty=False):
        check(self.review<=self.expanded<=self.all,"Invalid review inventory.")
        status=EMPTY if empty else INCOMPLETE if self.issues else COMPLETE
        common=dict(junction=sorted(self.pairs),open=sorted(self.opens),
                    status=status,issues=list(self.issues))
        return {k:dict(common,circle=sorted(c)) for k,c in
                zip(("full","review","ambiguity_aware"),(self.all,self.review,self.expanded))}


def reconstruct_linked_bam(bam, *, sample, assembly, reference, reference_sha256,
                           variant, confirmed=False, discovery=None, emit=None, progress=None):
    """Run the primary fixed linked reconstruction protocol, with no truth access.

    If discovery is supplied it must be the replayable *unexpanded experimental
    v1* snapshot from the same BAM. Otherwise perform live depth discovery.
    Optional emit(kind, id, data) streams each independent report to a consumer;
    a consumer must not mutate supplied data. With no consumer, retain only the
    exact aggregate inventory and provenance, avoiding large per-scenario files.
    The input BAM/index/reference are never changed. Errors during preflight or
    baseline construction propagate; conditional limits/failures are reported
    explicitly with the usable coherent baseline retained.
    """
    check(confirmed is True,"Explicitly opt into experimental linked reconstruction.")
    check(variant in lr.METHODS,"Choose strict or local linked region expansion.")
    if discovery is None:
        discovery=exp.replan_discovery(ad.discover_bam(
            bam,sample=sample,assembly=assembly,confirmed=True,progress=progress),confirmed=True)
    check(discovery["method"]==exp.METHOD and discovery["source"]["sample"]==sample
          and discovery["source"]["assembly"]==assembly,"Use the matching unexpanded experimental v1 discovery.")
    source=discovery["source"]
    expansion=lr.expand_linked_regions(bam,discovery,variant=variant,confirmed=True)
    effective=lr.linked_discovery_plan(discovery,expansion)
    ref=verify_reference(reference,reference_sha256,source)
    regions=[Region(**r) for r in effective["plan"]["regions"]]
    result=dict(method=METHOD,schema_version=1,scope=SCOPE,policy=protocol_policy(),
                sample=sample,assembly=assembly,variant=variant,
                source=deepcopy(source),reference=ref,expansion=expansion,
                regions=effective["plan"]["regions"],physical_localisation="Not_assessed")
    inv=Inventory()

    def send(kind,name,value):
        if emit is not None:
            emit(kind,name,value)

    def verify_inputs():
        check(_same_inputs(source["input_stamps"]) and _same_inputs(ref["input_stamps"]),
              "BAM/index or reference changed during reconstruction.")

    send("discovery","depth",discovery)
    send("discovery","effective",effective)
    if not regions:
        verify_inputs()
        result.update(status=EMPTY,methods=inv.result(empty=True),alias_issues=[],
                      scenarios=[],plans=[],strict_baseline=None)
        return result

    capture=OverlapCapture()
    records,regions,provenance=read_bam_evidence_records(bam,regions,confirmed=True,
                                                       settings=SETTINGS,audit=capture)
    check(all(provenance["source"][k]==source[k] for k in ("input_stamps","bam_header_sha256")),
          "Discovery and reconstruction BAM snapshots differ.")
    args=dict(sample=sample,assembly=assembly,settings=SETTINGS,**provenance)
    strict=build_graph_from_records(records,regions,**args,audit=capture)
    capture.finish(strict)
    check(strict==build_graph_from_records(records,regions,**args),
          "Observer changed exact evidence.")
    check({p:len(keys) for p,keys in capture.support.items()}==exact_support(strict),
          "Exact support inventory differs.")
    independent_reference_check(records,provenance["blocked_keys"],strict,SETTINGS)
    strict_report=reconstruct_reference_runs(strict["graph"],LIMITS,regions=strict["regions"])
    result["strict_baseline"]=dict(graph_sha256=strict_report["graph_sha256"],
        circles=strict_report["n_circular_candidates"],opens=strict_report["n_open_candidates"],
        circular_search=strict_report["circular_search"]["status"],
        open_search=strict_report["open_search"]["status"])
    send("scenario","strict_0",dict(evidence=strict,report=strict_report))
    del strict_report
    coherent=build_graph_from_records(records,regions,**args,
                                      _experimental_port_tolerance=exp.PORT_TOLERANCE_BP)
    independent_reference_check(records,provenance["blocked_keys"],coherent,SETTINGS)
    report=reconstruct_reference_runs(coherent["graph"],LIMITS,regions=coherent["regions"])
    review=inv.add("coherent_20",coherent,report)
    send("scenario","coherent_20",dict(evidence=coherent,report=report,review=review))
    del coherent,report,review
    groups=capture.query_failures
    ids={k:f"R{i:05d}" for i,k in enumerate(sorted(groups),1)}
    tracks,seq=sequence_tracks(provenance["source"],regions,groups,SETTINGS,ref)
    result["sequence_validation"]=seq
    budget=exp.PRIMARY_INDEL_BUDGET_BP
    plans=[]
    try:
        summary,observations,_,_=audit_indel_anchors(
            groups,capture.support,regions,SETTINGS,ids,tracks,budget)
        components,support,withheld=ambiguity_components(
            observations,capture.support,ids,SETTINGS.min_variant_read_keys)
        scenarios,plan=scenario_plan(components,support,capture.support)
    except ValueError as exc:
        # Keep the coherent baseline but disclose incomplete conditional analysis.
        inv.issues.append("Conditional_planning_failed:"+str(exc))
        result.update(status=INCOMPLETE,methods=inv.result(),alias_issues=inv.alias_issues,
                      scenarios=inv.scenarios,plans=plans)
        verify_inputs()
        return result

    planrec=dict(budget=budget,audit_summary=summary,plan=plan,
        withheld_multi_overlap_read_keys=len(withheld),
        planned_scenario_ids=[f"indel_{budget}_{sc.id}" for sc in scenarios] or
                             [f"indel_{budget}_no_admission"],
        components=[dict(id=c.id,policy=c.policy,strict_accepted=c.strict_accepted,
            members=[dict(pair=p,eligible=p in c.eligible,
                      n_original_strict_read_keys=len(capture.support.get(p,set())),
                      n_recovered_read_keys=len(support[p])) for p in c.members]) for c in components])
    plans.append(planrec)
    send("audit",f"indel_{budget}",dict(plan=planrec,observations=observations))
    if plan["joint_design"]=="one_factor_joint_examples_not_exhaustive":
        inv.issues.append("Joint_plan_not_exhaustive")
    if not scenarios:
        inv.scenarios.append(dict(id=f"indel_{budget}_no_admission",status="Reused_coherent",
                                  source_scenario="coherent_20"))
    total=sum(x["matched_alignment_bases"] for x in strict["segment_depth"])
    del strict,tracks,observations
    for sc in scenarios:
        name=f"indel_{budget}_{sc.id}"
        verify_inputs()
        try:
            chosen=selected_read_pairs(sc,components,support)
            ev=build_graph_from_records(records,regions,**args,_experimental_recovered=chosen,
                                        _experimental_port_tolerance=exp.PORT_TOLERANCE_BP)
            check_joint_projection(ev,capture.support,chosen,SETTINGS.min_variant_read_keys)
            independent_reference_check(records,provenance["blocked_keys"],ev,SETTINGS)
            check(sum(x["matched_alignment_bases"] for x in ev["segment_depth"])==total,
                  "Matched-base total changed.")
            report=reconstruct_reference_runs(ev["graph"],LIMITS,regions=ev["regions"])
        except ValueError as exc:
            inv.issues.append("Conditional_scenario_failed:"+name)
            inv.scenarios.append(dict(id=name,status="Failed",message=str(exc),
                                      design=sc.design,selection=sc.selected))
            continue
        review=inv.add(name,ev,report)
        inv.scenarios[-1].update(design=sc.design,selection=sc.selected)
        send("scenario",name,dict(evidence=ev,report=report,review=review))
        del ev,report,review
    verify_inputs()
    result.update(status=INCOMPLETE if inv.issues else COMPLETE,
                  methods=inv.result(),alias_issues=inv.alias_issues,
                  scenarios=inv.scenarios,plans=plans)
    return result
