"""Replay coordinate-window sensitivity over validated AA–CoRAL junction groups."""
from __future__ import annotations

import argparse
import csv
from hashlib import sha256
import itertools
import json
from pathlib import Path

from genomeloom.junction_uncertainty import (
    CLASSES, MAX_TOLERANCE_BP, compare_origin_scenarios,
)

MAX_INPUT_BYTES=50*1024**2
MAX_ORACLE_PAIRS=2000000


def require(condition,label):
    if not condition:
        raise ValueError(f"{label}: FAIL")


def _read_snapshot(path):
    with path.open("rb") as handle:
        raw=handle.read(MAX_INPUT_BYTES+1)
    require(len(raw)<=MAX_INPUT_BYTES,f"{path.name} bounded snapshot")
    return json.loads(raw),sha256(raw).hexdigest()


def _group_key(group):
    o=group["overlap_group"]
    return tuple(sorted(o["A_graphs"])),tuple(sorted(o["B_graphs"]))


def _groups(snapshot):
    result={_group_key(g):g for g in snapshot["groups"]}
    require(bool(result) and len(result)==len(snapshot["groups"]),"Unique nonempty source-file overlap groups")
    return result


def _endpoints(row):
    return [(x["chrom"],x["boundary0"],x["retained_side"]) for x in row["endpoints"]]


def oracle(proximity):
    """Independent exhaustive pair/endpoint-permutation replay on bounded groups."""
    tol=proximity["tolerance_bp"]
    a,b=proximity["junctions_A"],proximity["junctions_B"]
    require(len(a)*len(b)<=MAX_ORACLE_PAIRS,"Independent comparison oracle work limit")
    candidates={}
    if proximity["summary"]["assessment_status"]=="Compared":
        for x,y in itertools.product(a,b):
            ax,by=_endpoints(x),_endpoints(y)
            matches=[]
            for order in itertools.permutations(range(2)):
                if order==(1,0) and by[0]==by[1]:
                    continue
                signed=[by[j][1]-ax[i][1] for i,j in enumerate(order)]
                if any(ax[i][0]!=by[j][0] or abs(signed[i])>tol for i,j in enumerate(order)):
                    continue
                side_matches=[ax[i][2]==by[j][2] for i,j in enumerate(order)]
                matches.append(dict(B_endpoint_order=[j+1 for j in order],
                    signed_B_minus_A_bp=signed,max_absolute_endpoint_distance_bp=max(map(abs,signed)),
                    retained_side_matches=side_matches,orientation_compatible=all(side_matches)))
            if matches:
                category=(CLASSES[0] if ax==by else CLASSES[1] if any(
                    m["orientation_compatible"] for m in matches) else CLASSES[2])
                candidates[(x["lineage_id"],y["lineage_id"])]=(category,matches)
    observed={(p["A_lineage_id"],p["B_lineage_id"]):(p["relationship"],p["mappings"])
              for p in proximity["pairs"]}
    require(len(observed)==len(proximity["pairs"]) and observed==candidates,
            "All indexed candidates and endpoint mappings equal exhaustive oracle")
    return {key:val[0] for key,val in candidates.items()}


def run(root,out,*,tolerances,confirmed):
    require(confirmed,"Acknowledge declared-window sensitivity only")
    require(bool(tolerances) and len(tolerances)<=20 and 0 in tolerances
            and len(tolerances)==len(set(tolerances)) and
            all(type(t) is int and 0<=t<=MAX_TOLERANCE_BP for t in tolerances),
            "Use unique bounded integer windows including zero")
    tolerances=sorted(tolerances)
    before,hash0=_read_snapshot(root/"junction_disagreement_origin0.json")
    after,hash1=_read_snapshot(root/"junction_disagreement_origin1.json")
    require((before["origin_scenario"],before["origin_A"],before["origin_B"])==
            (0,"0-based inclusive","0-based inclusive")
            and (after["origin_scenario"],after["origin_A"],after["origin_B"])==
            (1,"0-based inclusive","1-based inclusive"),
            "Expected two original exploratory coordinate scenarios")
    a,b=_groups(before),_groups(after)
    require(set(a)==set(b),"Overlap group composition differs; no forced cross-group comparison")
    snapshots=[]
    rows=[]
    for group_key in sorted(a):
        g0,g1=a[group_key],b[group_key]
        x,y=g0["junction_graph"],g1["junction_graph"]
        require((x is None)==(y is None),"Comparison eligibility differs between identical source groups")
        item=dict(A_graphs=list(group_key[0]),B_graphs=list(group_key[1]),
                  before_group_id=g0["overlap_group"]["group_id"],
                  after_group_id=g1["overlap_group"]["group_id"],windows=[])
        previous=[set(),set()]
        for t in tolerances:
            row=dict(group_id=item["before_group_id"],A_graphs=";".join(group_key[0]),
                B_graphs=";".join(group_key[1]),tolerance_bp=t,
                exact_0=None,near_oriented_0=None,orientation_discordant_0=None,
                exact_1=None,near_oriented_1=None,orientation_discordant_1=None,
                category_changes=None,exact_changes=None,exact_0_to_near_1=None,
                assessment_status="Not compared: unmatched overlap group")
            if x is not None:
                require(x["exploratory"] and y["exploratory"],"Exploratory status preserved")
                for snapshot,g in ((before,x),(after,y)):
                    require(all(source["coordinate_declaration"]["origin"]==snapshot["origin_"+source["side"]]
                                and source["coordinate_declaration"]["status"]=="Exploratory assumption"
                                for source in g["sources"]), "Exact source coordinate declarations")
                change=compare_origin_scenarios(x,y,tolerance_bp=t)
                p0,p1=change["before"],change["after"]
                expected0,expected1=oracle(p0),oracle(p1)
                for k,expected,old in ((0,expected0,x),(1,expected1,y)):
                    require(previous[k]<=set(expected),"Candidate pair inventory monotone in window size")
                    previous[k]=set(expected)
                    if old["summary"]["assessment_status"]=="Compared reported junctions":
                        require(sum(v==CLASSES[0] for v in expected.values())==
                                old["summary"]["n_shared_reported_junctions"],
                                "Exact graph agreement preserved at every window")
                require({(c["A_lineage_id"],c["B_lineage_id"]):(c["before"],c["after"])
                    for c in change["candidate_changes"]} ==
                    {key:(expected0.get(key,"No candidate within declared window"),
                          expected1.get(key,"No candidate within declared window"))
                     for key in set(expected0)|set(expected1)},
                    "All origin-dependent candidate transitions replay")
                # This specific scenario translates all B endpoints by -1 bp.
                if t>=1:
                    require(all(c["after"]==CLASSES[1] for c in change["candidate_changes"]
                                if c["before"]==CLASSES[0]),
                            "All prior exact keys persist as one-base nearby oriented candidates")
                row.update(exact_0=p0["summary"]["exact_oriented_pairs"],
                    near_oriented_0=p0["summary"]["near_oriented_pairs"],
                    orientation_discordant_0=p0["summary"]["coordinate_near_orientation_discordant_pairs"],
                    exact_1=p1["summary"]["exact_oriented_pairs"],
                    near_oriented_1=p1["summary"]["near_oriented_pairs"],
                    orientation_discordant_1=p1["summary"]["coordinate_near_orientation_discordant_pairs"],
                    category_changes=change["summary"]["n_category_changes"],
                    exact_changes=change["summary"]["n_exact_agreement_changes"],
                    exact_0_to_near_1=(sum(c["before"]==CLASSES[0] and c["after"]==CLASSES[1]
                                          for c in change["candidate_changes"])
                                       if change["summary"]["assessment_status"]=="Compared" else None),
                    assessment_status=change["summary"]["assessment_status"])
                item["windows"].append(change)
            rows.append(row)
        snapshots.append(item)
    out.mkdir(parents=True,exist_ok=True)
    report=dict(schema_version=1,before_snapshot_sha256=hash0,after_snapshot_sha256=hash1,
                tolerances_bp=tolerances,groups=snapshots,
                scope="Exploratory declared coordinate-window replay, no matching assignment or origin selection.")
    require(json.loads(json.dumps(report,allow_nan=False))==report,"JSON roundtrip")
    (out/"junction_uncertainty_report.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    with (out/"junction_uncertainty_summary.tsv").open("w",newline="") as handle:
        writer=csv.DictWriter(handle,fieldnames=list(rows[0]),delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    print("Both coordinate scenarios and exact source groups retained — PASS")
    print("All indexed candidate mappings match independent Cartesian replay — PASS")
    print("Exact counts retained and candidate inventories monotone across windows — PASS")
    print("Native lineage and expected coordinate shift replay — PASS")
    print("Window (bp) | Exact 0 | Near 0 | Exact 1 | Near 1 | Exact 0 → near 1")
    for t in tolerances:
        r=[x for x in rows if x["tolerance_bp"]==t and x["assessment_status"]=="Compared"]
        sums=[sum(x[k] for x in r) for k in ("exact_0","near_oriented_0","exact_1",
                                           "near_oriented_1","exact_0_to_near_1")]
        print(t,"|"," | ".join(str(s) for s in sums))
    print(f"Output: {out}")
    print("ALL JUNCTION COORDINATE SENSITIVITY CHECKS PASSED")
    print("Scope: reported junction coordinate proximity only, not breakpoint uncertainty estimation, "
          "verified coordinate origin, specimen pairing or biological support.")


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root",type=Path,required=True,help="Directory with two junction disagreement JSON snapshots")
    ap.add_argument("--out",type=Path,required=True)
    ap.add_argument("--tolerances",type=int,nargs="+",required=True)
    ap.add_argument("--confirm-exploratory",action="store_true")
    args=ap.parse_args()
    run(args.root,args.out,tolerances=args.tolerances,confirmed=args.confirm_exploratory)
