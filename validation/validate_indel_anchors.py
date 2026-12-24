"""Experimental indel-aware 20 bp terminal anchors; replay saved sequence audit first.

Original graph, candidate and overlap evidence remain unchanged. Mandatory
verified original FASTA with adjacent FAI. Only original declared regions
are fetched; budgets 0/1/2/3 bp of total I+D per anchor are explored.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import zipfile

from genomeloom.analysis_job import _same_inputs
from genomeloom.indel_anchor_evidence import (
    ANCHOR_BP, INDEL_BUDGETS, SCOPE, audit_indel_anchors, sequence_track,
)
from validation.validate_evidence_recovery import check, load_report
from validation.validate_targeted_link_audit import write_tsv
from validation.validate_terminal_anchors import (
    aligned_mask, prepare_audit, read_tsv, sequence_masks, sha, terminal_scenarios,
)


def dual_mask(record, alignment, side, reference, limit):
    return (aligned_mask(record,alignment,side,reference,limit),
            sequence_track(record,alignment,side,reference))


def compare_rows(z,name,rows):
    expected=[{k:json.dumps(v,allow_nan=False) if isinstance(v,(tuple,list,dict))
               else str(v) for k,v in row.items()} for row in rows]
    check(expected==read_tsv(z,name),"Saved terminal anchor table differs: "+name)


def replay_terminal(archive,prior,baseline_sha,overlap_sha,source,seq_provenance,inventory,scenarios):
    graph=prior["source_graph"]
    ev=prior["bam_evidence"]
    sample=graph["sample"]
    prefix=sample+"/"
    m=load_report(archive,prefix+"manifest.json")
    summaries=[dict(sample=sample,**s) for s,*_ in scenarios]
    expected=dict(sample=sample,assembly=graph["assembly"],
        baseline_archive_sha256=baseline_sha,overlap_archive_sha256=overlap_sha,
        source_graph_sha256=prior["graph_sha256"],source_header_sha256=source["bam_header_sha256"],
        settings=ev["settings"],regions=ev["regions"],
        source_bam_bytes=source["input_stamps"]["bam"]["bytes"],
        source_bai_bytes=source["input_stamps"]["bai"]["bytes"],
        unchanged_candidate_count=prior["n_candidates"],strict_and_overlap_replay="PASS",
        sequence_validation=seq_provenance,scenarios=summaries)
    for k,v in expected.items():
        check(m.get(k)==v,"Saved terminal anchor manifest differs: "+k)
    with zipfile.ZipFile(archive) as z:
        compare_rows(z,prefix+"terminal_context.tsv",inventory)
        compare_rows(z,prefix+"summary.tsv",summaries)
        for s,obs,families,pairs in scenarios:
            base=prefix+f"anchor_{s['anchor_bp']}bp/"
            for name,rows in (("observations",obs),("families",families),("pairs",pairs)):
                compare_rows(z,base+name+".tsv",rows)
    return summaries


def cuts(rows):
    return {(r["audit_read_id"],r["transition_index"],c["early_trim_bp"],c["late_trim_bp"],
             tuple(tuple(p) for p in c["pair"])):c
            for r in rows for c in r["cut_observations"]}


def verify_zero(old,new):
    a,b=cuts(old),cuts(new)
    check(a.keys()==b.keys(),"Zero-indel cut inventory differs from original 20 bp replay.")
    for key,c in a.items():
        seq=c["sequence_comparison"]
        got=b[key]
        if seq is None:
            check(got["local_sequence_status"]=="unavailable","Zero-indel sequence availability differs.")
        else:
            for name in ("early","late"):
                counts=got[name+"_sequence"]
                check(counts is not None and
                      {k:counts[k] for k in ("matches","mismatches","ambiguous")}==seq[name],
                      "Zero-indel sequence counts differ.")
                check(counts["inserted_bp"]==counts["deleted_bp"]==0 and counts["aligned_bp"]==20,
                      "Invalid zero-indel anchor.")


def replay_inputs(bam,bundle,overlap_bundle,terminal_bundle,*,reference,reference_sha256,confirmed):
    """Live prior graph and complete indel audit replay; retain records in memory."""
    prior,settings,source,regions,groups,support,ids,baseline_sha,records,provenance=prepare_audit(
        bam,bundle,overlap_bundle,confirmed=confirmed,include_records=True)
    sample=prior["source_graph"]["sample"]
    print("Comparing original contiguous and bounded gapped sequence columns in one regional pass…",flush=True)
    combined,seq_provenance=sequence_masks(source,regions,groups,settings,reference,reference_sha256,
                                            mask_builder=dual_mask)
    masks={k:v[0] if v is not None else None for k,v in combined.items()}
    tracks={k:v[1] if v is not None else None for k,v in combined.items()}
    seq_provenance["compared_terminal_ends"]=sum(v is not None for v in masks.values())
    inventory,old_scenarios=terminal_scenarios(groups,support,regions,settings,ids,masks)
    overlap_sha=sha(overlap_bundle)
    previous=replay_terminal(terminal_bundle,prior,baseline_sha,overlap_sha,source,
                             seq_provenance,inventory,old_scenarios)
    print("All saved sequence-anchor manifests, scenarios and tables: PASS",flush=True)
    results=[]
    zero=None
    for budget in INDEL_BUDGETS:
        result=audit_indel_anchors(groups,support,regions,settings,ids,tracks,budget)
        s,obs,_,_=result
        current=cuts(obs)
        if budget==0:
            verify_zero(old_scenarios[-1][1],obs)
            check(s["compatible_read_groups"]==previous[-1]["compatible_read_groups"],
                  "Zero-indel group inventory differs.")
            zero=current
            print("Zero-budget 20 bp geometry and per-cut nucleotide comparison: PASS",flush=True)
        s["read_keys_with_new_geometry_cuts_vs_zero"]=len({k[0] for k in current.keys()-zero.keys()})
        s["new_geometry_read_groups_vs_zero"]=len({k[0] for k in current}-{k[0] for k in zero})
        s["read_keys_with_lost_geometry_cuts_vs_zero"]=len({k[0] for k in zero.keys()-current.keys()})
        exact_now={k for k,c in current.items() if c["complete_chain_exact"]}
        exact_zero={k for k,c in zero.items() if c["complete_chain_exact"]}
        s["read_keys_with_new_exact_chain_cuts_vs_zero"]=len({k[0] for k in exact_now-exact_zero})
        s["new_exact_chain_read_groups_vs_zero"]=len({k[0] for k in exact_now}-{k[0] for k in exact_zero})
        s["read_keys_with_lost_exact_chain_cuts_vs_zero"]=len({k[0] for k in exact_zero-exact_now})
        results.append(result)
        print(f"{budget} bp indels | geometry groups {s['compatible_read_groups']} | "
              f"exact chain groups {s['exact_complete_chain_read_groups']} | "
              f"exact chains using indels {s['exact_chain_read_keys_using_indels']} | "
              f"recurrent exact pairs {s['recurrent_exact_pairs']} | "
              f"interchromosomal {s['recurrent_exact_interchromosomal_pairs']}",flush=True)

    return prior,settings,source,regions,groups,support,ids,baseline_sha,overlap_sha,seq_provenance,tracks,records,provenance,results


def validate(bam,bundle,overlap_bundle,terminal_bundle,out,*,reference,reference_sha256,confirmed=False):
    check(confirmed is True,"Explicit BAM confirmation required.")
    terminal_bundle,out=Path(terminal_bundle),Path(out)
    check(not out.exists(),"Choose a new output directory.")
    check(terminal_bundle.stat().st_size<=64*1024**2,"Input archive exceeds bound.")
    prior,settings,source,regions,groups,support,ids,baseline_sha,overlap_sha,seq_provenance,tracks,records,provenance,results=replay_inputs(
        bam,bundle,overlap_bundle,terminal_bundle,reference=reference,reference_sha256=reference_sha256,confirmed=confirmed)
    sample=prior["source_graph"]["sample"]
    check(_same_inputs(source["input_stamps"]),"BAM/BAI changed during audit.")
    out.mkdir(parents=True,exist_ok=False)
    for s,obs,families,pairs in results:
        root=out/f"indel_{s['max_indel_bp_per_anchor']}bp";root.mkdir()
        write_tsv(root/"observations.tsv",obs,["audit_read_id","transition_index","observed_pair",
            "overlap_bp","correlated_alternatives","exact_chain_alternatives","cut_observations"])
        write_tsv(root/"families.tsv",families,["evidence_type","correlated_alternatives","n_read_keys",
            "meets_original_read_threshold","interchromosomal"])
        write_tsv(root/"pairs.tsv",pairs,["boundary_a","boundary_b","n_geometry_read_keys",
            "n_exact_chain_read_keys","n_original_strict_read_keys","geometry_meets_threshold",
            "exact_chain_meets_threshold","interchromosomal"])
    summaries=[dict(sample=sample,**s) for s,*_ in results]
    write_tsv(out/"summary.tsv",summaries,[])
    manifest=dict(scope=SCOPE,sample=sample,assembly=prior["source_graph"]["assembly"],
        baseline_archive_sha256=baseline_sha,overlap_archive_sha256=overlap_sha,
        terminal_archive_sha256=sha(terminal_bundle),source_graph_sha256=prior["graph_sha256"],
        source_header_sha256=source["bam_header_sha256"],settings=prior["bam_evidence"]["settings"],
        regions=prior["bam_evidence"]["regions"],unchanged_candidate_count=prior["n_candidates"],
        source_bam_bytes=source["input_stamps"]["bam"]["bytes"],
        source_bai_bytes=source["input_stamps"]["bai"]["bytes"],
        sequence_validation=seq_provenance,gapped_sequence_ends=sum(v is not None for v in tracks.values()),
        strict_overlap_terminal_replay="PASS",zero_budget_replay="PASS",scenarios=summaries)
    (out/"manifest.json").write_text(json.dumps(manifest,indent=2,allow_nan=False)+"\n")
    print("ALL INDEL-AWARE TERMINAL ANCHOR AUDIT CHECKS PASSED — no graph changes.",flush=True)
    print("Output:",out)
    return manifest


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--bam",type=Path,required=True)
    p.add_argument("--bundle",type=Path,required=True)
    p.add_argument("--overlap-bundle",type=Path,required=True)
    p.add_argument("--terminal-bundle",type=Path,required=True)
    p.add_argument("--reference",type=Path,required=True)
    p.add_argument("--reference-sha256",required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--confirm-bam",required=True,action="store_true")
    a=p.parse_args()
    validate(a.bam,a.bundle,a.overlap_bundle,a.terminal_bundle,a.out,
             reference=a.reference,reference_sha256=a.reference_sha256,confirmed=a.confirm_bam)
