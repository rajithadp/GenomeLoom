"""Invented detailed-record and indexed-BAM evidence graph replay.

The BAM fixture is synthetic; it does not represent a specimen or true
physical ecDNA. By default an actual tiny indexed BAM is written and read.
"""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

from genomeloom.bam_reconstruction import (
    Region, EvidenceSettings, observed_record, build_graph_from_records,
    reconstruct_bam_regions,
)
from genomeloom.junction_evidence import alignment_from_cigar
from genomeloom.reconstruction_engine import SearchLimits, reconstruct
from validation.validate_genomeloom_reconstruction import oracle, signatures

REGIONS=(Region("chr8",1000,1200),Region("chr11",2000,2100))
LIMITS=SearchLimits(4,2)
SETTINGS=EvidenceSettings()


def fixture_specs():
    # A and B are adjacent chr8 100 bp fragments; C is chr11.
    # C- -> AB+ -> C- supplies both split links plus the internal reference link.
    m=[("chr11",2000,"-",100),("chr8",1000,"+",200),("chr11",2000,"-",100)]
    rc=[(c,p,"-" if o=="+" else "+",n) for c,p,o,n in reversed(m)]
    a=[("chr8",1000,"+",100)]*2
    weak=[("chr11",2000,"+",100),("chr8",1000,"+",100)]
    # Same read name across two RGs is deliberately two distinct read keys.
    for rg,name,parts,primary,retain in [
        ("R1","long",m,1,None),("R2","long",rc,1,None),
        ("R1","short1",a,0,None),("R1","short2",a,0,None),
        ("R1","weak",weak,0,None),("R1","missing",weak,0,{0}),
    ]:
        length=sum(n for _,_,_,n in parts)
        offset=0
        aligns=[]
        for c,p,o,n in parts:
            left=offset if o=="+" else length-offset-n
            right=length-left-n
            cigar=(f"{left}S" if left else "")+f"{n}M"+(f"{right}S" if right else "")
            aligns.append(alignment_from_cigar(c,p+1,o,cigar,60))
            offset+=n
        for i,al in enumerate(aligns):
            if retain is not None and i not in retain:
                continue
            sa="".join(f"{b.chrom},{b.start0+1},{b.strand},{b.cigar},60,0;"
                       for j,b in enumerate(aligns) if i!=j)
            yield (rg,name),al,i==primary,sa


def fixture_records():
    return [observed_record(key,al,primary,sa,SETTINGS)
            for key,al,primary,sa in fixture_specs()]


def create_fixture_bam(path):
    import pysam
    path=Path(path)
    unsorted=path.with_name("invented_unsorted.bam")
    header={"HD":{"VN":"1.6","SO":"unsorted"},
            "SQ":[{"SN":c,"LN":10000} for c in ("chr8","chr11")],
            "RG":[{"ID":r,"SM":"Invented","PL":"ONT"} for r in ("R1","R2")]}
    with pysam.AlignmentFile(str(unsorted),"wb",header=header) as bam:
        for (rg,name),a,primary,sa in fixture_specs():
            r=pysam.AlignedSegment(bam.header)
            r.query_name=name
            r.flag=(16 if a.strand=="-" else 0)|(0 if primary else 2048)
            r.reference_id=bam.get_tid(a.chrom)
            r.reference_start=a.start0
            r.mapping_quality=a.mapq
            r.cigarstring=a.cigar
            r.query_sequence="A"*a.qlength
            r.query_qualities=pysam.qualitystring_to_array("I"*a.qlength)
            r.set_tag("RG",rg)
            r.set_tag("SA",sa)
            bam.write(r)
    pysam.sort("-o",str(path),str(unsorted))
    pysam.index(str(path))
    unsorted.unlink()
    return path


def validate(out=None,records_only=False):
    checks=[]
    def check(label,expected,observed):
        passed=expected==observed
        checks.append(dict(validation=label,expected=expected,observed=observed,validation_pass=passed))
        if not passed:
            raise AssertionError(f"{label}: expected {expected!r}, observed {observed!r}")
    ev=build_graph_from_records(fixture_records(),REGIONS,sample="Invented",assembly="Synthetic")
    g=ev["graph"]
    check("Exact segmentation", [("chr11",2000,2100),("chr8",1000,1100),("chr8",1100,1200)],
          [(s["chrom"],s["start0"],s["end0"]) for s in g["segments"]])
    expected={
        frozenset((("chr11",2000,"L"),("chr8",1000,"L"))):("variant",2),
        frozenset((("chr11",2100,"R"),("chr8",1200,"R"))):("variant",2),
        frozenset((("chr8",1000,"L"),("chr8",1100,"R"))):("variant",2),
        frozenset((("chr8",1100,"R"),("chr8",1100,"L"))):("reference",2),
    }
    observed={frozenset((tuple(x["boundary_a"]),tuple(x["boundary_b"]))):
              (x["kind"],x["n_distinct_read_keys"]) for x in ev["junction_evidence"]}
    check("Hand-specified accepted oriented links and support",True,expected==observed)
    check("One weak variant excluded",1,len(ev["below_threshold_variant_links"]))
    check("Weak-link actual support only",1,ev["below_threshold_variant_links"][0]["n_distinct_read_keys"])
    check("SA-only partner not counted",1,ev["diagnostics"]["read_keys_single_observed_alignment"])
    check("Exact distinct read-group/name keys",6,ev["diagnostics"]["unique_eligible_read_keys"])
    check("Matched bases by segment",[600,700,200],[x["matched_alignment_bases"] for x in ev["segment_depth"]])
    check("Distinct read keys by segment",[4,5,2],[x["n_distinct_read_keys"] for x in ev["segment_depth"]])
    check("No inferred dosage",True,all("capacity" not in s for s in g["segments"]+g["junctions"]))
    check("Distinct constraints and separate support",[(1,2),(3,2)],
          sorted((c["n_transitions"],c["n_distinct_read_keys"]) for c in ev["chain_evidence"]))
    result=reconstruct(g,LIMITS)
    result["bam_evidence"]=ev
    check("Exhaustive independent walk oracle",True,signatures(result)==oracle(g,4,2))
    check("Candidate lengths",[100,300,400],sorted(x["traversal_length_bp"] for x in result["candidates"]))
    check("Complete bounded search","Complete_within_declared_bounds",result["search"]["status"])
    check("Main circle compatible with long chain",1,next(c for c in result["candidates"]
          if c["traversal_length_bp"]==300)["chain_compatibility"]["n_matched_chains"])
    check("JSON roundtrip",True,json.loads(json.dumps(result,allow_nan=False))==result)
    if not records_only:
        bam=create_fixture_bam(out/"invented_evidence.bam")
        actual=reconstruct_bam_regions(bam,REGIONS,sample="Invented",assembly="Synthetic",
                                       confirmed=True,limits=LIMITS)
        for k in ("graph","segment_depth","junction_evidence","chain_evidence","below_threshold_variant_links"):
            check(f"Indexed BAM exact {k}",True,actual["bam_evidence"][k]==ev[k])
        check("Indexed BAM exact generated candidates",True,actual["candidates"]==result["candidates"])
        check("Indexed BAM fetched records",len(fixture_records()),actual["bam_evidence"]["diagnostics"]["fetched_records"])
        check("BAM source stamps retained",{"bam","bai"},set(actual["bam_evidence"]["source"]["input_stamps"]))
        check("Header checksum length",64,len(actual["bam_evidence"]["source"]["bam_header_sha256"]))
        result=actual
    return result,checks


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",required=True,type=Path)
    parser.add_argument("--records-only",action="store_true",help="Skip actual BAM I/O (limited dependency environment)")
    args=parser.parse_args()
    args.out.mkdir(parents=True,exist_ok=False)
    report,checks=validate(args.out,args.records_only)
    (args.out/"generated_bam_report.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    with (args.out/"01_final_validation.csv").open("x",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=("validation","expected","observed","validation_pass"))
        writer.writeheader()
        writer.writerows(checks)
    print("Invented actual-record geometry, exact support, reference bridge and independent walk oracle — PASS")
    print("Indexed BAM replay:","NOT TESTED (records-only)" if args.records_only else "PASS")
    print(f"ALL {len(checks)} {'RECORD-ONLY' if args.records_only else 'SYNTHETIC BAM'} RECONSTRUCTION CHECKS PASSED")
    print("Scope: invented alignment evidence and bounded candidate generation; no biological validation.")
    print("Output:",args.out)


if __name__=="__main__":
    main()
