"""Experimental ambiguity-aware graph scenarios after live replay of saved indel audit.

Preserve the strict original graph and run independent circular/open searches
for selected recurrent exact cut hypotheses. Default indel budget: 2 bp.
"""
from __future__ import annotations

import argparse
from dataclasses import asdict
import json
from pathlib import Path
import tempfile
import zipfile

from genomeloom.analysis_job import _same_inputs
from genomeloom.ambiguity_graph import (
    SCOPE, ambiguity_components, scenario_plan, build_scenario, graph_variant_inventory,
)
from genomeloom.indel_anchor_evidence import INDEL_BUDGETS
from genomeloom.reconstruction_engine import SearchLimits
from genomeloom.topology_competition import compare_topologies
from validation.validate_evidence_recovery import check, load_report
from validation.validate_indel_anchors import compare_rows, replay_inputs
from validation.validate_targeted_link_audit import write_tsv
from validation.validate_terminal_anchors import sha


def write_json(path,value):
    with path.open("x",encoding="utf-8") as f:
        json.dump(value,f,indent=2,allow_nan=False)
        f.write("\n")


def replay_saved_indel(bundle,prior,source,baseline_sha,overlap_sha,seq_provenance,tracks,results):
    sample=prior["source_graph"]["sample"]
    prefix=sample+"/"
    m=load_report(bundle,prefix+"manifest.json")
    ev=prior["bam_evidence"]
    summaries=[dict(sample=sample,**s) for s,*_ in results]
    expected=dict(sample=sample,assembly=prior["source_graph"]["assembly"],
        baseline_archive_sha256=baseline_sha,overlap_archive_sha256=overlap_sha,
        source_graph_sha256=prior["graph_sha256"],source_header_sha256=source["bam_header_sha256"],
        source_bam_bytes=source["input_stamps"]["bam"]["bytes"],
        source_bai_bytes=source["input_stamps"]["bai"]["bytes"],
        settings=ev["settings"],regions=ev["regions"],unchanged_candidate_count=prior["n_candidates"],
        sequence_validation=seq_provenance,gapped_sequence_ends=sum(v is not None for v in tracks.values()),
        strict_overlap_terminal_replay="PASS",zero_budget_replay="PASS",scenarios=summaries)
    for k,v in expected.items():
        check(m.get(k)==v,"Saved indel manifest differs: "+k)
    # Kaggle may extract a ZIP and the user may repackage the same contents.
    # The original terminal byte digest is recorded, not asserted equal to a
    # newly compressed archive; replay_inputs already checks every data table.
    check(isinstance(m.get("terminal_archive_sha256"),str) and
          len(m["terminal_archive_sha256"])==64,"Saved terminal archive provenance missing.")
    with zipfile.ZipFile(bundle) as z:
        compare_rows(z,prefix+"summary.tsv",summaries)
        for s,obs,families,pairs in results:
            base=prefix+f"indel_{s['max_indel_bp_per_anchor']}bp/"
            for name,rows in (("observations",obs),("families",families),("pairs",pairs)):
                compare_rows(z,base+name+".tsv",rows)
    return m


def validate(bam,bundle,overlap_bundle,terminal_bundle,indel_bundle,out,*,
             reference,reference_sha256,budgets=(2,),confirmed=False):
    check(confirmed is True,"Explicit BAM confirmation required.")
    out=Path(out)
    check(not out.exists(),"Choose a new output directory.")
    budgets=tuple(budgets)
    check(bool(budgets) and len(set(budgets))==len(budgets) and
          all(type(b) is int and b in INDEL_BUDGETS for b in budgets),"Invalid indel budgets.")
    check(all(Path(p).stat().st_size<=64*1024**2 for p in (terminal_bundle,indel_bundle)),
          "Input archive exceeds bound.")
    (prior,settings,source,regions,groups,support,ids,baseline_sha,overlap_sha,seq_provenance,
     tracks,records,provenance,results)=replay_inputs(
        bam,bundle,overlap_bundle,terminal_bundle,reference=reference,
        reference_sha256=reference_sha256,confirmed=confirmed)
    previous=replay_saved_indel(indel_bundle,prior,source,baseline_sha,overlap_sha,seq_provenance,tracks,results)
    print("All saved indel manifests, four scenarios and tables: PASS",flush=True)
    sample=prior["source_graph"]["sample"]
    limits=SearchLimits(**prior["limits"])
    args=dict(sample=sample,assembly=prior["source_graph"]["assembly"],settings=settings,**provenance)
    baseline_topology=compare_topologies(prior)
    baseline_info=dict(n_variant_links=len(graph_variant_inventory(prior["bam_evidence"])),
        n_circular_candidates=prior["n_candidates"],n_open_candidates=baseline_topology["n_open_candidates"],
        circular_search=prior["search"]["status"],open_search=baseline_topology["open_search"]["status"])
    print("Strict baseline:",baseline_info,flush=True)
    out.parent.mkdir(parents=True,exist_ok=True)
    plans=[];summaries=[]
    # Stage all outputs; no final report directory appears after a failed replay
    # or partial graph construction. Searches may be bounded/truncated and are
    # explicitly recorded; this is not an exhaustive biological inference.
    with tempfile.TemporaryDirectory(prefix=".ambiguity_stage_",dir=out.parent) as temp:
        stage=Path(temp)/"report";stage.mkdir()
        write_json(stage/"strict_reconstruction.json",prior)
        write_json(stage/"strict_topology.json",baseline_topology)
        for budget in sorted(budgets):
            _,obs,_,_=results[INDEL_BUDGETS.index(budget)]
            components,read_support,withheld=ambiguity_components(obs,support,ids,settings.min_variant_read_keys)
            scenarios,plan=scenario_plan(components,read_support,support)
            plan.update(max_indel_bp_per_anchor=budget,n_components=len(components),
                n_multi_overlap_read_keys_withheld=len(withheld))
            plans.append(plan)
            root=stage/f"indel_{budget}bp";root.mkdir()
            rows=[]
            for c in components:
                rows.append(dict(component_id=c.id,policy=c.policy,
                    n_members=len(c.members),n_eligible=len(c.eligible),strict_accepted=c.strict_accepted,
                    member_pairs=[dict(pair=p,n_strict_read_keys=len(support.get(p,set())),
                        recovered_audit_read_ids=sorted(ids[k] for k in read_support[p]),
                        n_union_read_keys=len(support.get(p,set())|read_support[p]),
                        eligible=p in c.eligible) for p in c.members]))
            write_json(root/"components.json",dict(plan=plan,components=rows))
            print(f"{budget} bp | {plan['n_active_components']} active components | "
                  f"{plan['n_scenarios']} scenarios | joint space {plan['joint_full_component_combination_space']} | "
                  f"{plan['joint_design']}",flush=True)
            for sc in scenarios:
                summary,details,report,topo=build_scenario(records,regions,args,limits,prior,baseline_topology,
                                                          sc,components,read_support,support)
                summary=dict(sample=sample,max_indel_bp_per_anchor=budget,**summary)
                summaries.append(summary)
                folder=root/sc.id;folder.mkdir()
                write_json(folder/"selection.json",dict(scope=SCOPE,scenario=asdict(sc),selected_pairs=details,
                                                        summary=summary))
                write_json(folder/"reconstruction.json",report)
                write_json(folder/"topology.json",topo)
                print(f"  {sc.id} {sc.design} | +{summary['n_new_variant_links']} links | "
                      f"{summary['n_circular_candidates']} circular | {summary['n_open_candidates']} open | "
                      f"{summary['n_circular_using_new_variants']} circles with new links",flush=True)
        check(_same_inputs(source["input_stamps"]),"BAM/BAI changed during scenarios.")
        write_tsv(stage/"scenarios.tsv",summaries,["sample","max_indel_bp_per_anchor","scenario_id","design"])
        manifest=dict(scope=SCOPE,sample=sample,assembly=prior["source_graph"]["assembly"],
            source_graph_sha256=prior["graph_sha256"],baseline_archive_sha256=baseline_sha,
            overlap_archive_sha256=overlap_sha,terminal_archive_sha256=sha(terminal_bundle),
            saved_indel_terminal_archive_sha256=previous["terminal_archive_sha256"],
            indel_archive_sha256=sha(indel_bundle),sequence_validation=seq_provenance,
            strict_overlap_terminal_indel_replay="PASS",strict_baseline=baseline_info,
            original_settings=prior["bam_evidence"]["settings"],limits=prior["limits"],
            plans=plans,n_total_scenarios=len(summaries))
        write_json(stage/"manifest.json",manifest)
        check(not out.exists(),"Output directory appeared during validation.")
        stage.rename(out)
    print("ALL AMBIGUITY GRAPH SCENARIO CHECKS PASSED — experimental reconstructions only.",flush=True)
    print("Output:",out)
    return manifest


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--bam",type=Path,required=True)
    p.add_argument("--bundle",type=Path,required=True)
    p.add_argument("--overlap-bundle",type=Path,required=True)
    p.add_argument("--terminal-bundle",type=Path,required=True)
    p.add_argument("--indel-bundle",type=Path,required=True)
    p.add_argument("--reference",type=Path,required=True)
    p.add_argument("--reference-sha256",required=True)
    p.add_argument("--budgets",type=int,nargs="+",choices=INDEL_BUDGETS,default=[2])
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--confirm-bam",required=True,action="store_true")
    a=p.parse_args()
    validate(a.bam,a.bundle,a.overlap_bundle,a.terminal_bundle,a.indel_bundle,a.out,
             reference=a.reference,reference_sha256=a.reference_sha256,
             budgets=a.budgets,confirmed=a.confirm_bam)
