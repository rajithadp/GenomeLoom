"""Audit terminal-anchor losses and cut-specific geometry; optional FASTA/SEQ comparison.

Replays the original graph and all four saved overlap scenarios. No graph change.
The optional reference must be the exact original FASTA and have an adjacent FAI.
"""
from __future__ import annotations

import argparse
import csv
from dataclasses import replace
import hashlib
import json
from pathlib import Path
import zipfile

from genomeloom.analysis_job import _same_inputs, _stamp
from genomeloom.bam_reconstruction import (
    EvidenceSettings, Region, build_graph_from_records, read_bam_evidence_records,
    reconstruct_regional_evidence,
)
from genomeloom.junction_evidence import alignment_from_cigar
from genomeloom.overlap_evidence import OVERLAP_LIMITS, audit_scenario, resolve_group
from genomeloom.reconstruction_engine import SearchLimits
from genomeloom.terminal_anchor_evidence import (
    ANCHORS, MAX_OVERLAP, SCOPE, audit_anchor, compatible_choices, ordered_records,
    terminal_context, terminal_rows,
)
from validation.validate_breakpoint_clustering import exact_inventory
from validation.validate_evidence_recovery import check, load_report, report_equal
from validation.validate_overlap_evidence import OverlapCapture
from validation.validate_targeted_link_audit import write_tsv


def sha(path):
    h=hashlib.sha256()
    with Path(path).open("rb") as f:
        for chunk in iter(lambda:f.read(1024**2),b""):h.update(chunk)
    return h.hexdigest()


def read_tsv(z,name):
    check(z.namelist().count(name)==1,"Missing or duplicate saved overlap table.")
    info=z.getinfo(name)
    check(info.file_size<=64*1024**2,"Oversized saved overlap table.")
    return list(csv.DictReader(z.read(info).decode().splitlines(),delimiter="\t"))


def replay_overlap(archive,sample,baseline,baseline_sha,groups,strict,regions,settings,ids):
    with zipfile.ZipFile(archive) as z:
        prefix=sample+"/"
        m=load_report(archive,prefix+"manifest.json")
        check(m["source_graph_sha256"]==baseline["graph_sha256"] and
              m["baseline_archive_sha256"]==baseline_sha and
              m["source_header_sha256"]==baseline["bam_evidence"]["source"]["bam_header_sha256"] and
              m["source_bam_bytes"]==baseline["bam_evidence"]["source"]["input_stamps"]["bam"]["bytes"] and
              m["source_bai_bytes"]==baseline["bam_evidence"]["source"]["input_stamps"]["bai"]["bytes"] and
              m["assembly"]==baseline["source_graph"]["assembly"] and m["sample"]==sample and
              m["settings"]==baseline["bam_evidence"]["settings"] and
              m["regions"]==baseline["bam_evidence"]["regions"] and
              m["unchanged_candidate_count"]==baseline["n_candidates"] and m["strict_replay"]=="PASS",
              "Saved overlap manifest differs from declared baseline.")
        check([r["max_overlap_bp"] for r in m["scenarios"]]==list(OVERLAP_LIMITS),
              "Saved overlap bounds differ.")
        for t,old in zip(OVERLAP_LIMITS,m["scenarios"]):
            s,obs,raw,families,pairs=audit_scenario(groups,strict,regions,settings,t,ids)
            check(dict(sample=sample,**s)==old,"Saved overlap scenario summary differs.")
            for name,rows in zip(("observations","observed_pairs","correlated_families","compatible_pairs"),
                                 (obs,raw,families,pairs)):
                prior=read_tsv(z,prefix+f"overlap_{t}bp/{name}.tsv")
                expected=[{k:json.dumps(v,allow_nan=False) if isinstance(v,(tuple,list,dict))
                    else str(v) for k,v in row.items()} for row in rows]
                check(expected==prior,"Saved overlap table differs: "+name)
    return m


def aligned_mask(record,alignment,side,reference,limit):
    """Compare actual stored SEQ in reference orientation to exact FASTA.

    pysam query_alignment_start/end index the stored sequence, not original
    unclipped coordinates. Hard clips consume no stored bases. Convert the
    original-query side into a reference side, then walk inward along that
    terminal contiguous M/=/X run. No raw bases leave this function.
    """
    seq=record.query_sequence
    if seq is None or record.infer_query_length()!=len(seq):
        return None
    n=min(limit,terminal_context(alignment,side).aligned_run)
    if n<=0:return None
    ref_left=(side=="left")== (alignment.strand=="+")
    if ref_left:
        start=record.query_alignment_start
        query=seq[start:start+n]
        bases=reference.fetch(alignment.chrom,alignment.start0,alignment.start0+n)
    else:
        end=record.query_alignment_end
        query=seq[end-n:end][::-1]
        bases=reference.fetch(alignment.chrom,alignment.end0-n,alignment.end0)[::-1]
    if len(query)!=n or len(bases)!=n:return None
    return "".join("?" if x not in "ACGT" or y not in "ACGT" else "=" if x==y else "X"
                   for x,y in zip(query.upper(),bases.upper()))


def sequence_masks(source,regions,groups,settings,reference_path,expected_sha,*,mask_builder=aligned_mask):
    import pysam
    check(isinstance(expected_sha,str) and len(expected_sha)==64 and
          all(c in "0123456789abcdef" for c in expected_sha.lower()),"Provide a SHA-256 digest.")
    reference_path=Path(reference_path).resolve(strict=True)
    fai=Path(str(reference_path)+".fai")
    check(fai.is_file(),"Adjacent FASTA .fai required; run samtools faidx first.")
    stamps={"reference":_stamp(reference_path),"fai":_stamp(fai)}
    check(sha(reference_path)==expected_sha.lower(),"Reference FASTA SHA-256 mismatch.")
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
                    mask=mask_builder(r,a,side,ref,max(ANCHORS)+MAX_OVERLAP)
                    if k not in masks:masks[k]=mask
                    elif masks[k]!=mask:masks[k]=None  # conflicting SEQ, fail closed
    check(_same_inputs(stamps) and _same_inputs(source["input_stamps"]),
          "Reference or BAM inputs changed during sequence comparison.")
    return masks,dict(reference_sha256=expected_sha.lower(),reference_fai_sha256=sha(fai),
        desired_terminal_ends=sum(len(v) for v in desired.values()),
        compared_terminal_ends=sum(v is not None for v in masks.values()),
        sequence_fetch_occurrences=fetched)


def prepare_audit(bam,bundle,overlap_bundle,*,confirmed=False,include_records=False):
    check(confirmed is True,"Explicit BAM confirmation required.")
    bundle,overlap_bundle=Path(bundle),Path(overlap_bundle)
    for p in (bundle,overlap_bundle):
        check(p.stat().st_size<=64*1024**2,"Input archive exceeds bound.")
    with zipfile.ZipFile(bundle) as z:names=z.namelist()
    choices=[n for n in ("expanded_report_0bp.json","report_0bp.json","exact_reconstruction.json") if n in names]
    check(len(choices)==1,"Supply exactly one saved exact baseline report.")
    prior=load_report(bundle,choices[0]); ev0=prior["bam_evidence"]; graph=prior["source_graph"]
    settings=EvidenceSettings(**ev0["settings"])
    check(settings.breakpoint_tolerance_bp==0 and settings.reference_anchor==20,
          "This anchor audit requires the original exact 20 bp anchor baseline.")
    capture=OverlapCapture()
    print("Replaying strict original graph and saved overlap audit…",flush=True)
    records,regions,provenance=read_bam_evidence_records(bam,[Region(**r) for r in ev0["regions"]],
        confirmed=True,settings=settings,audit=capture)
    source=provenance["source"]
    check(source["bam_header_sha256"]==ev0["source"]["bam_header_sha256"] and
          all(source["input_stamps"][k]["bytes"]==ev0["source"]["input_stamps"][k]["bytes"] for k in ("bam","bai")),
          "Original BAM header or BAM/BAI size differs.")
    args=dict(sample=graph["sample"],assembly=graph["assembly"],settings=settings,**provenance)
    ev=build_graph_from_records(records,regions,**args,audit=capture)
    check(ev==build_graph_from_records(records,regions,**args),"Observer changed strict evidence.")
    report_equal(reconstruct_regional_evidence(ev,SearchLimits(**prior["limits"])),prior)
    capture.finish(ev)
    check({p:len(keys) for p,keys in capture.support.items()}==exact_inventory(ev0),"Strict support differs.")
    ids={k:f"R{i:05d}" for i,k in enumerate(sorted(capture.query_failures),1)}
    groups=capture.query_failures
    baseline_sha=sha(bundle)
    replay_overlap(overlap_bundle,graph["sample"],prior,baseline_sha,groups,capture.support,regions,settings,ids)
    print("Strict graph, candidate, pair support and all saved overlap tables: PASS",flush=True)
    result=(prior,settings,source,regions,groups,capture.support,ids,baseline_sha)
    return (*result,records,provenance) if include_records else result


def terminal_scenarios(groups,support,regions,settings,ids,masks):
    inventory=terminal_rows(groups,ids)
    # Diagnostic per-read rows for both failed and retained groups. Each
    # row can be reconciled with scenario observations using its ID/index.
    by_transition={(v["audit_read_id"],v["transition_index"]):v for v in inventory}
    scenarios=[]
    for anchor in ANCHORS:
        result=audit_anchor(groups,support,regions,settings,anchor,ids,masks)
        summary,obs,_,_=result
        old_compatible=0
        for key,rows in sorted(groups.items()):
            old,old_why=resolve_group(rows,replace(settings,reference_anchor=anchor),regions,MAX_OVERLAP)
            new,new_why=compatible_choices(rows,settings,regions,anchor)
            if old:
                old_compatible+=1
                check({t.transition_index:tuple(t.cut_pairs) for t in old}==
                      {i:tuple(c.pair for c in cs) for i,cs in new.items()},
                      "All-cuts compatibility was lost or changed.")
            ordered=ordered_records(rows)
            for i in range(1,len(ordered)):
                row=by_transition.get((ids[key],i))
                if row is not None:
                    row[f"all_cuts_group_status_anchor_{anchor}"]=old_why
                    row[f"cut_specific_group_status_anchor_{anchor}"]=new_why
                    row[f"feasible_cut_count_anchor_{anchor}"]=len(new.get(i,()))
        summary["all_cuts_compatible_read_groups"]=old_compatible
        scenarios.append(result)
        print(f"{anchor} bp anchor | all cuts {old_compatible} | cut-specific {summary['compatible_read_groups']} | "
              f"recurrent families {summary['recurrent_families']} | interchromosomal {summary['recurrent_interchromosomal_families']}",flush=True)
    return inventory,scenarios


def validate(bam,bundle,overlap_bundle,out,*,confirmed=False,reference=None,reference_sha256=None):
    check(confirmed is True,"Explicit BAM confirmation required.")
    check((reference is None)==(reference_sha256 is None),"Supply both reference and reference SHA-256, or neither.")
    bundle,overlap_bundle,out=Path(bundle),Path(overlap_bundle),Path(out)
    check(not out.exists(),"Choose a new output directory.")
    for p in (bundle,overlap_bundle):
        check(p.stat().st_size<=64*1024**2,"Input archive exceeds bound.")
    prior,settings,source,regions,groups,support,ids,baseline_sha=prepare_audit(
        bam,bundle,overlap_bundle,confirmed=confirmed)
    ev0=prior["bam_evidence"];graph=prior["source_graph"]
    masks=None;seq_provenance=None
    if reference is not None:
        print("Checking exact FASTA and actual BAM terminal sequence columns…",flush=True)
        masks,seq_provenance=sequence_masks(source,regions,groups,settings,reference,reference_sha256)
    inventory,scenarios=terminal_scenarios(groups,support,regions,settings,ids,masks)
    check(_same_inputs(source["input_stamps"]),"BAM/BAI changed during audit.")
    out.mkdir(parents=True,exist_ok=False)
    write_tsv(out/"terminal_context.tsv",inventory,["audit_read_id","transition_index","observed_pair","overlap_bp"])
    for s,obs,families,pairs in scenarios:
        root=out/f"anchor_{s['anchor_bp']}bp";root.mkdir()
        write_tsv(root/"observations.tsv",obs,["audit_read_id","transition_index","observed_pair",
            "overlap_bp","correlated_alternatives","cut_observations"])
        write_tsv(root/"families.tsv",families,["correlated_alternatives","n_overlap_read_keys",
            "meets_original_read_threshold","interchromosomal"])
        write_tsv(root/"pairs.tsv",pairs,["boundary_a","boundary_b","n_overlap_read_keys",
            "n_strict_read_keys","n_union_read_keys","hypothetical_union_meets_threshold",
            "strict_threshold_already_met","interchromosomal"])
    summaries=[dict(sample=graph["sample"],**s[0]) for s in scenarios]
    write_tsv(out/"summary.tsv",summaries,[])
    manifest=dict(scope=SCOPE,sample=graph["sample"],assembly=graph["assembly"],
        baseline_archive_sha256=baseline_sha,overlap_archive_sha256=sha(overlap_bundle),
        source_graph_sha256=prior["graph_sha256"],source_header_sha256=source["bam_header_sha256"],
        settings=ev0["settings"],regions=ev0["regions"],source_bam_bytes=source["input_stamps"]["bam"]["bytes"],
        source_bai_bytes=source["input_stamps"]["bai"]["bytes"],unchanged_candidate_count=prior["n_candidates"],
        strict_and_overlap_replay="PASS",sequence_validation=seq_provenance,scenarios=summaries)
    (out/"manifest.json").write_text(json.dumps(manifest,indent=2,allow_nan=False)+"\n")
    print("ALL TERMINAL ANCHOR AUDIT CHECKS PASSED — no graph changes.",flush=True)
    print("Output:",out)
    return manifest


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--bam",type=Path,required=True)
    p.add_argument("--bundle",type=Path,required=True)
    p.add_argument("--overlap-bundle",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--reference",type=Path)
    p.add_argument("--reference-sha256")
    p.add_argument("--confirm-bam",required=True,action="store_true")
    a=p.parse_args()
    validate(a.bam,a.bundle,a.overlap_bundle,a.out,confirmed=a.confirm_bam,
             reference=a.reference,reference_sha256=a.reference_sha256)
