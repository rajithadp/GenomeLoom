#!/usr/bin/env python3
"""Verify external profile import and bundle fidelity (not biological accuracy).

The default run generates entirely invented inputs. Optionally compare an
actual profile and its paired AA results using exact declared identifiers.
Do not pair a historical AA archive with a different classifier run.
"""
import argparse
import csv
import hashlib
import io
import json
from pathlib import Path
import zipfile

from genomeloom.amplicons import parse_cycles
from genomeloom.integrated_report import build_amplicon_report, build_report_bundle

SAMPLE = "INVENTED_TEST_ONLY"
HEADER = "sample_name\tamplicon_number\tamplicon_decomposition_class\tecDNA+\tBFB+\tFAN+\tecDNA_amplicons\tcustom_score"
ROW = SAMPLE+"\tamplicon3\tCyclic\tPositive\tPositive\tNone detected\t02\t1.2300"
GRAPH = """SequenceEdge: StartPosition, EndPosition, PredictedCopyCount, AverageCoverage, Size, NumberReadsMapped
sequence\tchr8:1001-\tchr8:3100+\t8\t32\t2099\t12000
BreakpointEdge: StartPosition->EndPosition, PredictedCopyCount, NumberOfReadPairs, HomologySizeIfAvailable(<0ForInsertions), Homology/InsertionSequence
discordant\tchr8:3100+->chr8:1001-\t8\t18\t0\t
"""
CYCLES = "Segment\t1\tchr8\t1001\t3100\nCycle=1;Copy_count=3;Segments=1+\n"


def independent_match(path, sample, amplicon):
    with path.open(encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        matches = [(reader.line_num, row) for row in reader
                   if row.get("sample_name")==sample and row.get("amplicon_number")==amplicon]
    return matches


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,default=Path.home()/"genomeloom_validation"/"amplicon_classifier_import")
    parser.add_argument("--profiles",type=Path)
    parser.add_argument("--cycles",type=Path)
    parser.add_argument("--graph",type=Path)
    parser.add_argument("--sample")
    parser.add_argument("--amplicon-number")
    parser.add_argument("--assembly",choices=("GRCh37","GRCh38"))
    parser.add_argument("--classifier-version")
    parser.add_argument("--confirm-pairing",action="store_true")
    args = parser.parse_args()
    real = any((args.profiles,args.cycles,args.graph,args.sample,args.amplicon_number,args.assembly,args.classifier_version,args.confirm_pairing))
    if real and not all((args.profiles,args.cycles,args.graph,args.sample,args.amplicon_number,args.assembly,args.confirm_pairing)):
        parser.error("Actual input mode requires --profiles, --cycles, --graph, --sample, --amplicon-number, --assembly and --confirm-pairing.")
    out=args.out
    out.mkdir(parents=True,exist_ok=True)
    results=[]
    def check(label, observed, expected):
        passed=observed==expected
        print(f"{label}: {'PASS' if passed else 'FAIL'}",flush=True)
        results.append(dict(validation=label,expected=expected,observed=observed,validation_pass=passed))
    c=out/"INVENTED_TEST_ONLY_cycles.txt"; c.write_text(CYCLES)
    g=out/"INVENTED_TEST_ONLY_graph.txt"; g.write_text(GRAPH)
    p=out/"INVENTED_TEST_ONLY_amplicon_classification_profiles.tsv"
    p.write_text(HEADER+"\n"+ROW+"\nOTHER_INVENTED_SAMPLE\tamplicon3\tLinear\tNone detected\tNone detected\t\t0\tNA\n")
    def report(c,g,p=None,*,sample=SAMPLE,amp="amplicon3",assembly="GRCh38",version=None):
        ct=c.read_text(encoding="utf-8-sig")
        gt=g.read_text(encoding="utf-8-sig")
        paths=parse_cycles(ct).paths
        return build_amplicon_report(ct,gt,cycles_file=c.name,graph_file=g.name,
            assembly=assembly,path_id=paths[0].id if paths else None,origin=None,
            sample=sample,classifier_file=p,classifier_amplicon=amp,
            classifier_assembly=assembly,classifier_confirmed=bool(p),classifier_version=version)
    def matched_validation(label,c,g,p,sample,amp,assembly,version,outfile):
        r=report(c,g,p,sample=sample,amp=amp,assembly=assembly,version=version)
        cls=r["classifier"]
        matches=independent_match(p,sample,amp)
        check(label+" independent exact match count",len(matches),1)
        check(label+" matched status",cls["status"],"Matched")
        check(label+" source SHA-256",cls["raw_file_sha256"],hashlib.sha256(p.read_bytes()).hexdigest())
        if len(matches)==1:
            line,row=matches[0]
            check(label+" source line",cls["source_line"],line)
            check(label+" all raw row fields identical",cls["reported_row"]==row,True)
        baseline=report(c,g,sample=sample,amp=amp,assembly=assembly)
        before=["selected_path","structure","flow","annotations","reads","reconstruction"]
        check(label+" existing evidence unchanged",all(r[k]==baseline[k] for k in before),True)
        bundle=build_report_bundle(r)
        with zipfile.ZipFile(io.BytesIO(bundle)) as z:
            check(label+" JSON bundle roundtrip",json.loads(z.read("amplicon_evidence_report.json"))==r,True)
            if cls["reported_row"] is not None:
                rows=list(csv.DictReader(io.StringIO(z.read("tables/classifier_reported_row.tsv").decode()),delimiter="\t"))
                check(label+" TSV all fields roundtrip",rows==[cls["reported_row"]],True)
            else:
                check(label+" TSV all fields roundtrip",False,True)
            if label=="Invented fixture":
                r["provenance"]["validation_fixture_note"]="Entirely invented input and classifier labels; not biological data."
                bundle=build_report_bundle(r)
            outfile.write_bytes(bundle)
        return r
    r=matched_validation("Invented fixture",c,g,p,SAMPLE,"amplicon3","GRCh38","invented",out/"INVENTED_TEST_ONLY_integrated_report.zip")
    row=r["classifier"]["reported_row"]
    check("Independent positive ecDNA/BFB flags retained",row["ecDNA+"]==row["BFB+"]=="Positive",True)
    check("FAN flag retained",row["FAN+"],"None detected")
    check("No number coercion",row["ecDNA_amplicons"]+"|"+row["custom_score"],"02|1.2300")
    check("Wrong amplicon does not match",report(c,g,p,amp="amplicon1")["classifier"]["status"],"No_matching_record")
    check("Wrong sample does not match",report(c,g,p,sample="invented_test_only")["classifier"]["status"],"No_matching_record")
    q=out/"INVENTED_duplicate_profiles.tsv"; q.write_text(HEADER+"\n"+ROW+"\n"+ROW+"\n")
    check("Duplicate identical key is ambiguous",report(c,g,q)["classifier"]["status"],"Ambiguous_match")
    q=out/"INVENTED_legacy_profiles.tsv";q.write_text("\t".join(HEADER.split("\t")[:5])+"\n"+SAMPLE+"\tamplicon3\tCyclic\tNone detected\tPositive\n")
    rr=report(c,g,q)["classifier"]
    check("Legacy profile matches",rr["status"],"Matched")
    check("Missing FAN is not imputed","FAN+" not in rr["reported_row"],True)
    check("None detected retained verbatim",rr["reported_row"]["ecDNA+"],"None detected")
    q=out/"INVENTED_malformed_profiles.tsv";q.write_text(HEADER+"\n"+ROW+"\textra\n")
    check("Malformed profile not assessed",report(c,g,q)["classifier"]["status"],"Not_assessed")
    if real:
        matched_validation("User-declared actual profile",args.cycles,args.graph,args.profiles,args.sample,
                           args.amplicon_number,args.assembly,args.classifier_version,out/"user_declared_integrated_report.zip")
    with (out/"01_final_validation.csv").open("w",encoding="utf-8",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(results[0])); w.writeheader(); w.writerows(results)
    print("Output:",out.resolve())
    print("Scope: exact profile matching, raw field retention and export fidelity. No classifier performance or physical ecDNA validation.")
    if not all(x["validation_pass"] for x in results):
        raise SystemExit("CLASSIFIER IMPORT VALIDATION FAILED")
    print("ALL CLASSIFIER IMPORT VALIDATION CHECKS PASSED")


if __name__=="__main__":
    main()
