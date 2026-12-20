#!/usr/bin/env python3
"""Compare classifier feature import and spatial overlap to independent arithmetic.

Requires original paired AA inputs and a classifier run already generated on
them. This verifies import fidelity, not caller accuracy or physical ecDNA.
"""
import argparse
from collections import defaultdict
import csv
from hashlib import sha256
import json
from pathlib import Path

from genomeloom.amplicons import parse_cycles
from genomeloom.classifier_features import load_feature_run, project_classifier_feature


def length_by_events(intervals):
    events = defaultdict(lambda: defaultdict(int))
    for chrom, lo, hi in intervals:
        events[chrom][lo] += 1
        events[chrom][hi] -= 1
    total = 0
    for changes in events.values():
        level, previous = 0, None
        for position, delta in sorted(changes.items()):
            if level:
                total += position-previous
            level += delta
            previous = position
        assert level == 0
    return total


def independent_projection(path, rows, origin):
    shift = int(origin == "1-based inclusive")
    offset, pieces = 0, []
    for order, fragment in enumerate(path.fragments, 1):
        segment = fragment.segment
        lo, hi = segment.start-shift, segment.end-shift+1
        assert 0 <= lo < hi
        for line, chrom, a, b, raw_fields in rows:
            if chrom != segment.chrom:
                continue
            start, end = max(a,lo), min(b,hi)
            if start >= end:
                continue
            if fragment.orientation == "+":
                x,y = offset+start-lo, offset+end-lo
            else:
                x,y = offset+hi-end, offset+hi-start
            pieces.append((line,order,chrom,start,end,x,y))
        offset += hi-lo
    return (sorted(pieces),
            length_by_events((p[2],p[3],p[4]) for p in pieces),
            length_by_events(("path",p[5],p[6]) for p in pieces))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run",type=Path,required=True)
    parser.add_argument("--prefix",required=True)
    parser.add_argument("--sample",required=True)
    parser.add_argument("--amplicon-number",required=True)
    parser.add_argument("--cycles",type=Path,required=True)
    parser.add_argument("--graph",type=Path,required=True)
    parser.add_argument("--assembly",choices=("GRCh37","GRCh38"),required=True)
    parser.add_argument("--origin",choices=("0-based inclusive","1-based inclusive"),required=True)
    parser.add_argument("--classifier-version")
    parser.add_argument("--confirm-pairing",action="store_true",required=True)
    parser.add_argument("--out",type=Path,required=True)
    args = parser.parse_args()
    args.out.mkdir(parents=True,exist_ok=True)
    checks = []
    summaries = []
    def check(label, observed, expected):
        ok = observed == expected
        checks.append(dict(validation=label,expected=expected,observed=observed,validation_pass=ok))
        print(f"{label}: {'PASS' if ok else 'FAIL'}",flush=True)
    def digest(p):
        return sha256(p.read_bytes()).hexdigest()
    def write_csv(name, rows):
        if not rows:
            return
        with (args.out/name).open("w",encoding="utf-8",newline="") as f:
            writer = csv.DictWriter(f,fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)

    paths = parse_cycles(args.cycles.read_text(encoding="utf-8-sig"),assembly=args.assembly).paths
    graph_hash = digest(args.graph)
    cycles_hash = digest(args.cycles)
    result = load_feature_run(args.run,prefix=args.prefix,sample=args.sample,
                              amplicon=args.amplicon_number,assembly=args.assembly,
                              confirmed=args.confirm_pairing,classifier_version=args.classifier_version,
                              graph_name=args.graph.name)
    base = args.sample+"_"+args.amplicon_number+"_"
    beds = args.run/(args.prefix+"_classification_bed_files")
    expected_beds = sorted(p.name for p in beds.iterdir() if p.is_file()
                           and p.name.startswith(base) and p.name.endswith("_intervals.bed"))
    check("Exact BED inventory",[f["bed"]["file"] for f in result["features"]],expected_beds)
    profile = args.run/(args.prefix+"_amplicon_classification_profiles.tsv")
    with profile.open(encoding="utf-8-sig",newline="") as fh:
        reader = csv.DictReader(fh,delimiter="\t")
        matches = [(reader.line_num,row) for row in reader if
                   (row["sample_name"],row["amplicon_number"])==(args.sample,args.amplicon_number)]
    check("Profile exact row",(result["profile"]["source_line"],result["profile"]["reported_row"]),matches[0])
    check("Profile checksum",result["profile"]["raw_file_sha256"],digest(profile))
    for kind, source in result["metadata_sources"].items():
        check(kind+" source parsed",source["status"],"Parsed")
        if source["status"]=="Parsed":
            check(kind+" source checksum",source["raw_file_sha256"],digest(args.run/source["file"]))
    total_pieces = 0
    for feature in result["features"]:
        feature_id, name = feature["feature_id"], feature["feature"]
        path = beds/feature["bed"]["file"]
        independent = []
        for line, raw in enumerate(path.read_text(encoding="utf-8-sig").splitlines(),1):
            if not raw.strip() or raw.lstrip().startswith("#") or raw.startswith(("track ","browser ")):
                continue
            fields = raw.split("\t")
            independent.append((line,fields[0],int(fields[1]),int(fields[2]),fields))
        incoming = [(r["source_line"],r["chrom"],r["start0"],r["end0"],r["raw_fields"])
                    for r in feature["intervals"]]
        check(name+" BED source rows",incoming,independent)
        check(name+" BED checksum",feature["bed"]["raw_file_sha256"],digest(path))
        check(name+" BED unique span",feature["unique_reference_bp"],
              length_by_events((r[1],r[2],r[3]) for r in independent))
        for kind, source in result["metadata_sources"].items():
            if source["status"]!="Parsed":
                continue
            with (args.run/source["file"]).open(encoding="utf-8-sig",newline="") as fh:
                if kind in {"context","graph_links"}:
                    columns = (["feature_ID","context"] if kind=="context" else
                               ["reported_bed_path","reported_graph_path"])
                    reader = csv.DictReader(fh,fieldnames=columns,delimiter="\t")
                else:
                    reader = csv.DictReader(fh,delimiter="\t")
                wanted = []
                for r in reader:
                    if kind in {"context","basic_properties"}:
                        match = r["feature_ID"]==feature_id
                    elif kind=="graph_links":
                        match = r["reported_bed_path"].replace("\\","/").rsplit("/",1)[-1]==path.name
                    elif kind=="genes" or ("sample_name" in r and "amplicon_number" in r):
                        match = (r["sample_name"],r["amplicon_number"],r["feature"])==(args.sample,args.amplicon_number,name)
                    else:
                        match = (r["sample"],r["amplicon"],r["feature"])==(args.sample,args.amplicon_number,name)
                    if match:
                        wanted.append((reader.line_num,r))
            actual = [(r["source_line"],r["reported_row"]) for r in feature["metadata"][kind]["rows"]]
            check(name+" "+kind+" raw records",actual,wanted)
            expected_status = ("No_matching_record" if not wanted else
                               "Ambiguous_match" if len(wanted)>1 and kind in {"context","basic_properties","complexity"}
                               else "Matched")
            check(name+" "+kind+" status",feature["metadata"][kind]["status"],expected_status)
        for aa_path in paths:
            projected = project_classifier_feature(feature,aa_path,origin=args.origin,
                                                   path_assembly=args.assembly,feature_assembly=args.assembly)
            pieces, ref_bp, path_bp = independent_projection(aa_path,independent,args.origin)
            actual_pieces = sorted((p["source_line"],p["fragment_order"],p["chrom"],p["overlap_start0"],
                                    p["overlap_end0"],p["path_start0"],p["path_end0"]) for p in projected["pieces"])
            ok = (pieces==actual_pieces and projected["unique_reference_overlap_bp"]==ref_bp
                  and projected["path_occurrence_overlap_bp"]==path_bp)
            total_pieces += len(pieces)
            summaries.append(dict(feature=name,path_id=aa_path.id,topology=aa_path.topology,
                                  unique_reference_overlap_bp=ref_bp,path_occurrence_overlap_bp=path_bp,
                                  n_pieces=len(pieces),validation_pass=ok))
    check("Feature-path comparisons",len(summaries),len(paths)*len(expected_beds))
    check("All exact overlap calculations",sum(r["validation_pass"] for r in summaries),len(summaries))
    check("JSON roundtrip",json.loads(json.dumps(result))==result,True)
    check("Graph unchanged",digest(args.graph),graph_hash)
    check("Cycles unchanged",digest(args.cycles),cycles_hash)
    serial = dict(feature_run=result,paired_input_raw_hashes=dict(graph_sha256=graph_hash,cycles_sha256=cycles_hash),
                  declared_cycles_origin=args.origin,spatial_overlap_summaries=summaries)
    (args.out/"classifier_feature_validation.json").write_text(json.dumps(serial,indent=2,ensure_ascii=False),encoding="utf-8")
    # Keep CSV concise while exact field checks are performed in memory.
    for r in checks:
        for column in ("expected","observed"):
            if isinstance(r[column],(list,dict,tuple)):
                r[column] = "Exact structured records" if r["validation_pass"] else repr(r[column])
    write_csv("01_final_validation.csv",checks)
    write_csv("02_feature_path_overlap.csv",summaries)
    print("Feature BED files:",len(expected_beds))
    print("Paths:",len(paths))
    print("Feature/path overlaps audited:",len(summaries))
    print("Total overlap pieces:",total_pieces)
    print("Scope: exact import and spatial overlap only; no classifier, read or ecDNA validation.")
    if not all(r["validation_pass"] for r in checks):
        raise SystemExit("FEATURE IMPORT VALIDATION FAILED")
    print("ALL FEATURE IMPORT VALIDATION CHECKS PASSED")


if __name__=="__main__":
    main()
