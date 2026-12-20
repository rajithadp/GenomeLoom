"""Replay the matching-to-junction UI data workflow against prior validated reports."""
from __future__ import annotations

import argparse
import csv
import io
import json
from pathlib import Path

from genomeloom.amplicon_matching import ORIGINS, PROVENANCE, load_graph_directory
from genomeloom.amplicon_matching_view_data import matching_snapshot
from genomeloom.reconciliation_workspace_data import (
    build_group_snapshot, candidate_table, candidate_tsv, group_key, group_query_snapshot,
    junction_table,
)
from validation.validate_junction_uncertainty import _read_snapshot, require


def run(root, out, *, sample, assembly, proximity_bp, confirmed):
    require(confirmed,"Acknowledge exploratory comparison only")
    folders={"A":root/"inputs"/"AA","B":root/"inputs"/"CoRAL"}
    snapshot=matching_snapshot(*(load_graph_directory(folders[s]) for s in ("A","B")),
         caller_a="AmpliconArchitect",caller_b="CoRAL",sample_a=sample,sample_b=sample,
         assembly_a=assembly,assembly_b=assembly,origin_a=ORIGINS[0],origin_b=ORIGINS[0],
         provenance=PROVENANCE[0],origin_confirmed=False,confirmed=True,compare_alternate=True)
    prior_plans,_=_read_snapshot(root/"junction_evidence_reconciliation"/"junction_query_plans.json")
    plans={(x["origin_scenario"],x["group_id"]):x for x in prior_plans}
    require(len(plans)==len(prior_plans),"Unique prior query plan inventory")
    rows=[]
    for origin,key,label in ((0,"primary","Primary"),(1,"alternate","Alternative B origin")):
        report=snapshot[key]
        matching,_=_read_snapshot(root/"matching_validation"/f"matching_origin{origin}.json")
        require(report==matching,"Exact previous graph matching snapshot")
        previous,_=_read_snapshot(root/"junction_disagreement"/f"junction_disagreement_origin{origin}.json")
        groups={group_key(g["overlap_group"]):g for g in previous["groups"]}
        require(set(groups)=={group_key(g) for g in report["groups"]},"Exact original overlap groups")
        for group in report["groups"]:
            group_id=group["group_id"]
            old=groups[group_key(group)]
            prior=plans[origin,group_id]
            require(prior["BAM_assessment"]=="Not_requested","Real BAM evidence was not attached")
            row=dict(origin_scenario=origin,group_id=group_id,relationship=group["relationship"],
                     exact_oriented_pairs=None,near_oriented_pairs=None,orientation_discordant_pairs=None,
                     n_candidates=None,n_side_junction_keys=None,assessment_status="Not assessed",
                     validation_pass=True)
            if group["A_graphs"] and group["B_graphs"]:
                selected=build_group_snapshot(snapshot,scenario=label,group_id=group_id,
                                              folders=folders,confirmed=True)
                require(selected["graph"]==old["junction_graph"],"Exact prior junction graph and source incidence")
                q=group_query_snapshot(selected,proximity_bp=proximity_bp)
                plan=q["plan"]
                require(plan==prior["plan"],"Exact prior validated geometry query plan at selected window")
                require(json.loads(json.dumps(q,allow_nan=False))==q,"Workspace JSON roundtrip")
                rows_table=candidate_table(plan)
                tsv=list(csv.DictReader(io.StringIO(candidate_tsv(plan)),delimiter="\t"))
                require(tsv==[{k:str(v) for k,v in x.items()} for x in rows_table],"Complete candidate TSV replay")
                require(len(rows_table)==len(plan["proximity"]["pairs"]),"Every candidate retained")
                require(all(x["n_mappings"]==len(p["mappings"])
                            for x,p in zip(rows_table,plan["proximity"]["pairs"])),
                        "Every admissible endpoint mapping retained")
                require(len(junction_table(plan))==len(plan["side_junctions"]),"All source-side keys retained")
                s=plan["proximity"]["summary"]
                row.update(exact_oriented_pairs=s["exact_oriented_pairs"],
                           near_oriented_pairs=s["near_oriented_pairs"],
                           orientation_discordant_pairs=s["coordinate_near_orientation_discordant_pairs"],
                           n_candidates=s["n_candidate_pairs"],n_side_junction_keys=plan["summary"]["n_side_junction_keys"],
                           assessment_status=s["assessment_status"])
            else:
                require(old["junction_graph"] is None and prior["plan"] is None,
                        "Unmatched overlap group remains unassessed")
            rows.append(row)
    require(set(plans)=={(r["origin_scenario"],r["group_id"]) for r in rows},"Full previous query plan coverage")
    out.mkdir(parents=True,exist_ok=True)
    with (out/"workspace_validation_summary.tsv").open("w",newline="") as handle:
        writer=csv.DictWriter(handle,fieldnames=list(rows[0]),delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    print("Both graph matching scenarios and selected source checksums — PASS")
    print("Complete selected-group junction graphs equal prior validation — PASS")
    print("All dataset-independent query plans equal prior evidence validation — PASS")
    print("All candidate mappings, counts, JSON and TSV exports — PASS")
    print("Unmatched groups retained without assessment — PASS")
    print(f"Groups replayed: {len(rows)}; compared: {sum(r['assessment_status']=='Compared' for r in rows)}")
    print(f"Output: {out}")
    print("ALL RECONCILIATION WORKSPACE DATA CHECKS PASSED")
    print("Scope: UI data replay only. No real BAM or biological validation performed.")


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root",type=Path,required=True)
    ap.add_argument("--out",type=Path,required=True)
    ap.add_argument("--sample",required=True)
    ap.add_argument("--assembly",choices=("GRCh37","GRCh38"),required=True)
    ap.add_argument("--proximity-bp",type=int,required=True)
    ap.add_argument("--confirm-exploratory",action="store_true")
    args=ap.parse_args()
    run(args.root,args.out,sample=args.sample,assembly=args.assembly,
        proximity_bp=args.proximity_bp,confirmed=args.confirm_exploratory)
