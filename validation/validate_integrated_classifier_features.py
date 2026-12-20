#!/usr/bin/env python3
"""Replay a previously validated classifier feature snapshot in the integrated report.

Requires the feature_validation JSON produced by validation/validate_classifier_features.py
from the same genuine run (or an explicit invented test fixture).
"""
import argparse
import csv
from hashlib import sha256
import io
import json
from pathlib import Path
import zipfile

from genomeloom.integrated_report import build_amplicon_report, build_report_bundle, report_tables


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prior-validation",type=Path,required=True)
    parser.add_argument("--profiles",type=Path,required=True)
    parser.add_argument("--cycles",type=Path,required=True)
    parser.add_argument("--graph",type=Path,required=True)
    parser.add_argument("--path-id",type=int,required=True)
    parser.add_argument("--confirm-pairing",action="store_true",required=True)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    prior=json.loads(args.prior_validation.read_text(encoding="utf-8"))
    expected=prior["feature_run"]
    args.out.mkdir(parents=True,exist_ok=True)
    results=[]
    def check(label,obs,exp):
        ok=obs==exp
        print(f"{label}: {'PASS' if ok else 'FAIL'}",flush=True)
        results.append(dict(validation=label,expected=exp,observed=obs,validation_pass=ok))
    def digest(p):
        return sha256(p.read_bytes()).hexdigest()
    check("Original cycles raw checksum",digest(args.cycles),prior["paired_input_raw_hashes"]["cycles_sha256"])
    check("Original graph raw checksum",digest(args.graph),prior["paired_input_raw_hashes"]["graph_sha256"])
    check("Original profile raw checksum",digest(args.profiles),expected["profile"]["raw_file_sha256"])
    if not all(x["validation_pass"] for x in results):
        raise SystemExit("Input checksum mismatch; do not compare unrelated runs.")
    context=dict(cycles_text=args.cycles.read_text(encoding="utf-8-sig"),
                 graph_text=args.graph.read_text(encoding="utf-8-sig"),
                 cycles_file=args.cycles.name,graph_file=args.graph.name,
                 assembly=expected["declared_assembly"],origin=prior["declared_cycles_origin"],
                 sample=expected["declared_sample"],path_id=args.path_id,
                 classifier_file=args.profiles,classifier_amplicon=expected["declared_amplicon"],
                 classifier_assembly=expected["declared_assembly"],
                 classifier_version=expected["declared_classifier_version"],
                 classifier_confirmed=args.confirm_pairing)
    baseline=build_amplicon_report(**context)
    report=build_amplicon_report(**context,include_classifier_features=True)
    section=report["classifier_features"]
    check("Legacy report schema preserved",baseline["schema_version"],2)
    check("Feature-enabled report schema",report["schema_version"],3)
    check("Existing evidence exactly unchanged",
          {k:v for k,v in report.items() if k not in {"classifier_features","schema_version"}} ==
          {k:v for k,v in baseline.items() if k!="schema_version"},True)
    check("Complete imported feature snapshot equals prior independent validation",
          section["feature_run"]==expected,True)
    wanted={r["feature"]:r for r in prior["spatial_overlap_summaries"] if r["path_id"]==args.path_id}
    check("Previously validated selected path feature count",len(wanted),len(expected["features"]))
    check("Feature overlap assessment count",len(section["selected_path_overlaps"]),len(wanted))
    for o in section["selected_path_overlaps"]:
        name=o["feature"]
        if name not in wanted:
            check(name+" prior spatial row present",False,True)
            continue
        row=wanted[name]
        p=o["projection"] or {}
        check(name+" prior independent validation passed",row["validation_pass"],True)
        check(name+" overlap status",o["status"],"Assessed")
        check(name+" unique reference overlap",p.get("unique_reference_overlap_bp"),row["unique_reference_overlap_bp"])
        check(name+" path occurrence overlap",p.get("path_occurrence_overlap_bp"),row["path_occurrence_overlap_bp"])
        check(name+" projected pieces",len(p.get("pieces",[])),row["n_pieces"])
    bundle=build_report_bundle(report)
    with zipfile.ZipFile(io.BytesIO(bundle)) as z:
        check("Integrated JSON roundtrip",json.loads(z.read("amplicon_evidence_report.json"))==report,True)
        for name,rows in report_tables(report).items():
            if not name.startswith("classifier_feature_") or not rows:
                continue
            actual=list(csv.DictReader(io.StringIO(z.read("tables/"+name+".tsv").decode()),delimiter="\t"))
            values=[{k:json.dumps(v,ensure_ascii=False) if isinstance(v,(dict,list)) else "" if v is None else str(v)
                     for k,v in row.items()} for row in rows]
            # csv.DictReader supplies blank columns for keys absent from individual rows.
            check(name+" complete TSV roundtrip",len(actual)==len(values) and
                  all(all(a.get(k)==v for k,v in b.items()) for a,b in zip(actual,values)),True)
        html=z.read("amplicon_evidence_report.html")
        check("HTML feature section included",b"Classifier feature overlap" in html,True)
        (args.out/"integrated_feature_report.html").write_bytes(html)
        (args.out/"integrated_feature_report.json").write_bytes(z.read("amplicon_evidence_report.json"))
    (args.out/"integrated_feature_report.zip").write_bytes(bundle)
    with (args.out/"01_final_validation.csv").open("w",encoding="utf-8",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=list(results[0]))
        writer.writeheader()
        writer.writerows(results)
    print("Output:",args.out.resolve())
    print("Scope: exact report assembly and export fidelity; no new classification or biological validation.")
    if not all(r["validation_pass"] for r in results):
        raise SystemExit("INTEGRATED FEATURE REPORT VALIDATION FAILED")
    print("ALL INTEGRATED FEATURE REPORT VALIDATION CHECKS PASSED")


if __name__=="__main__":
    main()
