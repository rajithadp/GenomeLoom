"""Replay native Decoil viewer fields against pinned toy data and invented comparisons.

No real cross-caller specimen pairing, BAM scans or biological validation.
"""
import argparse
import csv
import io
import json
from collections import defaultdict
from pathlib import Path

from genomeloom.amplicon_matching import PROVENANCE
from genomeloom.native_workspace_data import (
    load_native_files, demo_inventory, path_rows, path_inventory_table, path_tsv,
    compare_native_paths,
)
from validation.validate_unified_architecture import BED_NAME, SUMMARY_NAME, validate_decoil


def require(condition,label):
    if not condition:
        raise AssertionError(label)


def run(root,prior,out):
    reference=validate_decoil(root)
    previous=json.loads(prior.read_text(encoding="utf-8"))
    require(reference==previous,"Prior unified model snapshot exact replay")
    groups=defaultdict(list)
    with (root/BED_NAME).open(encoding="utf-8-sig",newline="") as handle:
        for i,row in enumerate(csv.DictReader(handle,delimiter="\t"),2):
            groups[row["circ_id"]].append((i,row))
    records=[]
    snapshots=[]
    for expected in reference:
        coord=expected["coordinate_declaration"]
        origin=coord["origin"]
        current=load_native_files(root/BED_NAME,caller="Decoil",summary_path=root/SUMMARY_NAME,
            assembly=expected["declared_assembly"],sample=expected["declared_sample"],
            origin=origin,origin_status=coord["status"],evidence_note=coord["evidence_note"])
        require(current==expected,"Native local load exactly equals prior validated inventory")
        require(json.loads(json.dumps(current,allow_nan=False))==current,"Native JSON roundtrip")
        snapshots.append(current)
        table=path_inventory_table(current)
        require([r["record"] for r in table]==list(groups),"Native visible record inventory")
        for t in table:
            circ=t["record"]
            original=groups[circ]
            rows=path_rows(current,circ)
            offset=0
            require(len(rows)==len(original),"Occurrence count")
            for n,(r,(line,raw)) in enumerate(zip(rows,original),1):
                start,end=int(raw["start"]),int(raw["end"])
                expected_fields=dict(record_id=circ,occurrence=n,fragment_id=raw["fragment_id"],
                    chromosome=raw["#chr"],source_start=start,source_end=end,strand=raw["strand"],
                    length_bp=end-start,path_start0=offset,path_end0=offset+end-start,source_line=line,
                    reported_fragment_coverage=raw["coverage"],
                    reported_estimated_proportion=raw["estimated_proportions"])
                if origin is not None:
                    base=int(origin.startswith("1-based"))
                    expected_fields.update(reference_start0=start-base,reference_end0=end-base)
                require(r==expected_fields,f"{circ}: exact independent native field replay")
                offset+=end-start
            require(t["traversal_bp"]==offset and t["fragment_occurrences"]==len(rows),"Native displayed totals")
            require(t["summary_status"]=="Matched" and t["summary_size_status"]=="Exact_end_minus_start",
                    "Published summary status and size retained")
            require(list(csv.DictReader(io.StringIO(path_tsv(current,circ)),delimiter="\t"))==
                    [{k:str(v) for k,v in row.items()} for row in rows],"Complete native TSV replay")
            records.append(dict(origin=origin or "Unresolved",record=circ,traversal_bp=offset,
                occurrences=len(rows),reported_estimated_proportions=t["reported_estimated_proportions"],
                validation_pass=True))
    print("Published Decoil checksums, prior inventory and all 3 coordinate snapshots — PASS")
    print("All ordered native fragment fields, traversal offsets, abundance and TSV exports — PASS")
    demos=[]
    a=demo_inventory("Decoil")
    for caller in ("AmpliconArchitect","CoRAL"):
        b=demo_inventory(caller)
        r=compare_native_paths(a,b,record_a="0",record_b="4",
            specimen_pairing=PROVENANCE[0],confirmed=True,proximity_bp=1)
        m=r["metrics"]
        require(m["exact_normalized_traversal"] and m["shared_unique_reference_bp"]==1500
                and m["shared_multiplicity_bp"]==2500 and m["shared_unique_junctions"]==3,
                "Invented cross-format exact traversal and repeat-aware overlap")
        require(r["path_A"]["abundance"]["raw_values"]==["109"]
                and r["path_B"]["abundance"]["raw_values"]==["03.500"]
                and r["BAM_assessment"]=="Not_requested","Independent abundance fields and no BAM")
        require(json.loads(json.dumps(r,allow_nan=False))==r,"Comparison JSON roundtrip")
        demos.append(r)
    print("Invented Decoil–AA/CoRAL exact traversal and repeat-aware comparisons — PASS")
    out.mkdir(parents=True,exist_ok=True)
    with (out/"native_workspace_summary.tsv").open("w",newline="",encoding="utf-8") as handle:
        writer=csv.DictWriter(handle,fieldnames=list(records[0]),delimiter="\t")
        writer.writeheader()
        writer.writerows(records)
    for name,obj in (("decoil_native_view_snapshots.json",snapshots),("invented_native_comparison.json",demos)):
        (out/name).write_text(json.dumps(obj,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    print(f"Output: {out}")
    print("ALL NATIVE RECONSTRUCTION WORKSPACE DATA CHECKS PASSED")
    print("Scope: published toy import and display-data replay; invented cross-format comparisons only.")


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root",type=Path,required=True)
    ap.add_argument("--prior",type=Path,required=True)
    ap.add_argument("--out",type=Path,required=True)
    args=ap.parse_args()
    run(args.root,args.prior,args.out)
