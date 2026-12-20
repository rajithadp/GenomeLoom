"""Replay exact path junction incidence in the previously validated AA–CoRAL groups."""
from __future__ import annotations

import argparse
import csv
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

from genomeloom.amplicon_matching import (
    ASSEMBLIES, ORIGINS, PROVENANCE, build_amplicon_matching, load_graph_directory,
)
from genomeloom.amplicons import parse_cycles
from genomeloom.junction_disagreement import build_junction_disagreement
from genomeloom.unified_architecture import build_cycles_inventory, read_source


def require(condition,label):
    if not condition:
        raise ValueError(f"{label}: FAIL")


def _endpoint(row):
    return row["chrom"],row["boundary0"],row["retained_side"]


def _edge_keys(report):
    nodes={x["node_id"]:_endpoint(x) for x in report["nodes"]}
    require(len(nodes)==len(report["nodes"]),"Distinct node inventory")
    keys={e["edge_id"]:tuple(sorted((nodes[e["node_A"]],nodes[e["node_B"]])))
          for e in report["edges"]}
    require(len(keys)==len(set(keys.values()))==len(report["edges"]),"Distinct edge inventory")
    return keys


def _expected_transitions(raw,origin):
    """Independent adjacency arithmetic directly on original cycles fragments."""
    parsed=parse_cycles(raw.decode("utf-8-sig"))
    segment_lines={}
    for n,line in enumerate(raw.decode("utf-8-sig").splitlines(),1):
        s=line.strip().split()
        if s and s[0]=="Segment":
            segment_lines[int(s[1])]=n
    base=int(origin=="1-based inclusive")
    result={}
    for p in parsed.paths:
        rows=[(f.segment.chrom,f.segment.start-base,f.segment.end+1-base,
               f.orientation,f.segment.id) for f in p.fragments]
        offset=0
        direct=[]
        collinear=0
        closure="Linear (no closure)"
        for i,(c,x,y,s,fid) in enumerate(rows):
            offset+=y-x
            j=i+1
            if j==len(rows):
                if not p.circular:
                    break
                j=0
            d,u,v,t,gid=rows[j]
            # Equivalent to base-level consecutive forward/reverse adjacency,
            # without expanding megabase-sized segments.
            lbase=y-1 if s=="+" else x
            rbase=u if t=="+" else v-1
            if c==d and s==t and rbase-lbase==(1 if s=="+" else -1):
                collinear+=1
                if j==0:
                    closure="Collinear continuation"
                continue
            exit=(c,lbase+1,"L") if s=="+" else (c,lbase,"R")
            entry=(d,rbase,"R") if t=="+" else (d,rbase+1,"L")
            key=tuple(sorted((exit,entry)))
            if j==0:
                closure="Non-collinear junction"
            direct.append((key,i+1,j+1,str(fid),str(gid),segment_lines[fid],segment_lines[gid],
                           offset,j==0,exit,entry))
        result[str(p.id)]=(direct,collinear,closure,p)
    return result


def replay_graph(report, raw_by_side):
    """Check all memberships, occurrence counts, edge statuses, and path metadata."""
    source_rows={x["source_id"]:x for x in report["sources"]}
    observed_sources={(x["side"],x["file"]) for x in report["sources"]}
    require(observed_sources=={(s,f) for s in ("A","B") for f in raw_by_side[s]},
            "Complete selected source inventory")
    path_index={p["path_key"]:p for p in report["paths"]}
    require(len(path_index)==len(report["paths"]),"Unique source-qualified path identifiers")
    expected_all=Counter()
    for source_id,source in source_rows.items():
        side,file=source["side"],source["file"]
        raw=raw_by_side[side][file]
        require(sha256(raw).hexdigest()==source["raw_file_sha256"],"Exact path source digest")
        expected=_expected_transitions(raw,source["coordinate_declaration"]["origin"])
        actual={p["record_id"]:p for p in report["paths"] if p["source_id"]==source_id}
        require(set(actual)==set(expected) and source["n_paths"]==len(expected),"Exact source path inventory")
        for record,(items,collinear,closure,p) in expected.items():
            row=actual[record]
            require(row["side"]==side and row["native_id"]==p.id
                    and row["n_fragment_occurrences"]==len(p.fragments)
                    and row["traversal_length_bp"]==p.length_bp
                    and row["source_record_type"]==p.source_record_type
                    and row["abundance"]["parsed_copy_count"]==p.copy_count
                    and row["n_collinear_transitions"]==collinear
                    and row["closure_type"]==closure
                    and row["n_junction_occurrences"]==len(items)
                    and row["n_distinct_junctions"]==len({x[0] for x in items}),
                    f"{file} record {record} exact native path and transition counts")
            for item in items:
                expected_all[(row["path_key"],side,source_id,*item)]+=1
    keys=_edge_keys(report)
    actual_all=Counter()
    class_counts=Counter()
    for edge in report["edges"]:
        key=keys[edge["edge_id"]]
        counts=Counter()
        for o in edge["occurrences"]:
            require(o["path_key"] in path_index,"Occurrence path exists")
            actual_all[(o["path_key"],o["side"],o["source_id"],key,
                o["from_occurrence"],o["to_occurrence"],o["from_fragment_id"],o["to_fragment_id"],
                o["from_source_line"],o["to_source_line"],o["path_boundary0"],o["circular_closure"],
                _endpoint(o["exit_endpoint"]),_endpoint(o["entry_endpoint"]))]+=1
            counts[(o["side"],o["path_key"])]+=1
        require(dict(counts)=={(r["side"],r["path_key"]):r["occurrences"] for r in edge["path_membership"]},
                "Exact per-path edge membership")
        for side in ("A","B"):
            require(edge[side+"_occurrences"]==sum(n for (s,_),n in counts.items() if s==side)
                and edge[side+"_path_count"]==sum(s==side for s,_ in counts),
                "Exact per-side edge occurrence counts")
        na,nb=edge["A_occurrences"],edge["B_occurrences"]
        compared=bool(report["summary"]["n_paths_A"] and report["summary"]["n_paths_B"])
        status=("Not assessed against empty path inventory" if not compared else
            "Shared reported junction" if na and nb else "A only reported" if na else "B only reported")
        require(edge["relationship"]==status,"Exact descriptive relationship")
        class_counts[status]+=1
    require(actual_all==expected_all,"Complete independent native transition multiset")
    summary=report["summary"]
    if summary["assessment_status"]=="Compared reported junctions":
        require(summary["n_shared_reported_junctions"]==class_counts["Shared reported junction"]
            and summary["n_A_only_reported_junctions"]==class_counts["A only reported"]
            and summary["n_B_only_reported_junctions"]==class_counts["B only reported"],
            "Summary relationship totals")
    require(json.loads(json.dumps(report,allow_nan=False))==report,"JSON roundtrip")


def _validate_sources(root,expected):
    with (root/"source_manifest.tsv").open(newline="") as handle:
        rows=list(csv.DictReader(handle,delimiter="\t"))
    graphs,cycles={},{}
    for side in ("AA","CoRAL"):
        graphs[side]=load_graph_directory(root/"inputs"/side)
        files=sorted((root/"inputs"/side).glob("*_cycles.txt"))
        cycles[side]={f.name:read_source(f) for f in files}
        require(len(graphs[side])==len(cycles[side])==expected[side],
                f"{side} complete graph/cycles inventory")
        require(set(cycles[side])=={n.removesuffix("_graph.txt")+"_cycles.txt" for n in graphs[side]},
                f"{side} same-stem candidate cycles files")
        data={**graphs[side],**cycles[side]}
        relevant=[r for r in rows if r["caller"]==side and (
            r["extracted_file"].endswith("_cycles.txt") or r["extracted_file"].endswith("_graph.txt"))]
        manifest={r["extracted_file"]:r for r in relevant}
        require(len(manifest)==len(relevant) and set(manifest)=={f"inputs/{side}/{n}" for n in data},
                f"{side} exact source manifest")
        for name,raw in data.items():
            row=manifest[f"inputs/{side}/{name}"]
            require(len(raw)==int(row["bytes"]) and sha256(raw).hexdigest()==row["sha256"],
                    f"{side} {name} raw checksum")
    return graphs,cycles


def run(root,out,*,sample,assembly,confirmed,expected_aa=7,expected_coral=6):
    require(confirmed,"Acknowledge exploratory comparisons, not independently paired specimens")
    graphs,cycles=_validate_sources(root,{"AA":expected_aa,"CoRAL":expected_coral})
    scenarios=[]
    summary_rows=[]
    for idx,origin_b in enumerate(ORIGINS):
        matching=build_amplicon_matching(graphs["AA"],graphs["CoRAL"],
            caller_a="AmpliconArchitect",caller_b="CoRAL",sample_a=sample,sample_b=sample,
            assembly_a=assembly,assembly_b=assembly,origin_a=ORIGINS[0],origin_b=origin_b,
            provenance=PROVENANCE[0],origin_confirmed=False,confirmed=True)
        prior=json.loads((root/"matching_validation"/f"matching_origin{idx}.json").read_text())
        require(matching==prior,f"Origin {idx} prior complete graph-matching report replay")
        model={}
        for side,caller,origin in (("AA","AmpliconArchitect",ORIGINS[0]),("CoRAL","CoRAL",origin_b)):
            model[side]={name:build_cycles_inventory(raw,caller=caller,file_name=name,assembly=assembly,
                sample=sample,origin=origin,origin_status="Exploratory assumption")
                for name,raw in cycles[side].items()}
        groups=[]
        for group in matching["groups"]:
            selected={}
            raws={}
            for side,caller in (("A","AA"),("B","CoRAL")):
                names=[n.removesuffix("_graph.txt")+"_cycles.txt" for n in group[side+"_graphs"]]
                selected[side]=[model[caller][n] for n in names]
                raws[side]={n:cycles[caller][n] for n in names}
            row=dict(origin_scenario=idx,group_id=group["group_id"],overlap_relationship=group["relationship"],
                A_cycle_files=";".join(raws["A"]),B_cycle_files=";".join(raws["B"]),
                n_paths_A=sum(x["n_paths"] for x in selected["A"]),
                n_paths_B=sum(x["n_paths"] for x in selected["B"]),
                n_shared_reported_junctions=None,n_A_only_reported_junctions=None,n_B_only_reported_junctions=None)
            if selected["A"] and selected["B"]:
                report=build_junction_disagreement(selected["A"],selected["B"],
                    specimen_pairing=PROVENANCE[0],acknowledged=True)
                replay_graph(report,raws)
                require(report["exploratory"],"Exploratory status preserved")
                for key in ("n_paths_A","n_paths_B"):
                    require(row[key]==report["summary"][key],"Group path inventory")
                row.update({k:report["summary"][k] for k in ("n_shared_reported_junctions",
                            "n_A_only_reported_junctions","n_B_only_reported_junctions")})
                row["assessment_status"]=report["summary"]["assessment_status"]
            else:
                report=None
                row["assessment_status"]="Not compared: unmatched overlap group"
            groups.append(dict(overlap_group=group,junction_graph=report))
            summary_rows.append(row)
        scenarios.append(dict(origin_scenario=idx,origin_A=ORIGINS[0],origin_B=origin_b,
                              matching_summary=matching["summary"],groups=groups))
        compared=[g["junction_graph"] for g in groups if g["junction_graph"] is not None]
        print(f"Origin {idx}: {len(groups)} overlap groups; {len(compared)} with both caller inventories; "
            f"{sum((g['summary']['n_shared_reported_junctions'] or 0) for g in compared)} "
            "shared exact junction keys across groups — PASS")
    # Keep both scenarios instead of optimizing for the one with more agreements.
    out.mkdir(parents=True,exist_ok=True)
    for scenario in scenarios:
        raw=json.dumps(scenario,indent=2,allow_nan=False)
        require(json.loads(raw)==scenario,"Scenario JSON roundtrip")
        (out/f"junction_disagreement_origin{scenario['origin_scenario']}.json").write_text(raw+"\n")
    with (out/"junction_group_summary.tsv").open("w",newline="") as handle:
        writer=csv.DictWriter(handle,fieldnames=list(summary_rows[0]),delimiter="\t")
        writer.writeheader()
        writer.writerows(summary_rows)
    print("All independent path transitions and source-qualified memberships — PASS")
    print(f"Output: {out}")
    print("ALL JUNCTION DISAGREEMENT GRAPH REPLAY CHECKS PASSED")
    print("Scope: exact reported junctions under exploratory coordinate and specimen declarations only. "
          "No independent read support, biological absence or caller accuracy inference.")


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root",type=Path,required=True)
    ap.add_argument("--out",type=Path,required=True)
    ap.add_argument("--sample",required=True)
    ap.add_argument("--assembly",choices=ASSEMBLIES,required=True)
    ap.add_argument("--confirm-exploratory",action="store_true")
    args=ap.parse_args()
    run(args.root,args.out,sample=args.sample,assembly=args.assembly,
        confirmed=args.confirm_exploratory)
