"""Plan experimental linked BAM regions or replay every saved v3 planning decision.

Neither operation accesses ground truth or constructs a graph. The v3 preview
script is not a dependency: the core implementation replays the saved baseline
source and original/expanded region decisions for both variants.
"""
from __future__ import annotations

import argparse
from collections import Counter
from dataclasses import asdict
import json
from pathlib import Path
import tempfile

from genomeloom.independent_simulation import sha256, write_json
from genomeloom.linked_region_expansion import (
    expand_linked_regions, linked_discovery_plan, discover_linked_bam, POLICY, METHODS, SETTINGS,
)


def require(ok,message):
    if not ok:
        raise ValueError(message)


def load(path):
    return json.loads(Path(path).read_text())


def equal(a,b):
    return json.dumps(a,sort_keys=True,allow_nan=False)==json.dumps(b,sort_keys=True,allow_nan=False)


def save(path,data):
    path=Path(path).resolve()
    require(not path.exists(),"Choose a new output file.")
    path.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".linked_plan_",dir=path.parent) as temp:
        p=Path(temp)/"report.json"
        write_json(p,data)
        require(not path.exists(),"Destination appeared.")
        p.rename(path)


def plan(bam, discovery, variant, out, confirmed):
    require(not Path(out).exists(),"Choose a new output file.")
    d=load(discovery)
    expansion=expand_linked_regions(bam,d,variant=variant,confirmed=confirmed)
    effective=linked_discovery_plan(d,expansion)
    save(out,dict(expansion=expansion,effective_discovery=effective))
    r=expansion["result"]
    print("Original regions:",len(expansion["original_regions"]))
    print("Expanded regions:",len(r["regions"]))
    print("Status:",r["status"])
    print("SAVED LINKED REGION PLAN:",out,"— no graph or accepted junction changes.")


def discover(bam,sample,assembly,depth_policy,variant,out,confirmed):
    require(not Path(out).exists(),"Choose a new output file.")
    result=discover_linked_bam(bam,sample=sample,assembly=assembly,depth_policy=depth_policy,
                               variant=variant,confirmed=confirmed)
    save(out,result)
    r=result["expansion"]["result"]
    print("Original regions:",len(result["expansion"]["original_regions"]))
    print("Expanded regions:",len(r["regions"]))
    print("Status:",r["status"])
    print("SAVED LIVE LINKED REGION PLAN:",out,"— no graph or accepted junction changes.")


def replay_v3(base,plan_path,out,confirmed):
    require(confirmed is True,"Explicitly confirm the original synthetic BAMs.")
    base,plan_path,out=map(lambda p:Path(p).resolve(),(base,plan_path,out))
    require(not out.exists(),"Choose a new output file.")
    saved=load(plan_path)
    run_path=base/"results/run_manifest.json"
    run=load(run_path)
    require(saved["policy"]==POLICY and saved["run_manifest_sha256"]==sha256(run_path)
            and saved["protocol"]==run["protocol"] and saved["input_manifest"]==run["input_manifest"],
            "Saved v3 plan or input identity differs.")
    ids=[f"GL-V3-{i:03d}" for i in range(1,33)]
    require([r["sample"] for r in saved["samples"]]==ids and sorted(run["input_manifest"]["samples"])==ids,
            "Expected all 32 v3 samples.")
    input_path=base/"dataset/inputs/manifest.json"
    require(sha256(input_path)==run["input_manifest_sha256"] and
            load(input_path)==run["input_manifest"],"Input manifest differs.")
    require(sha256(base/"dataset/inputs/reference.fa")==run["input_manifest"]["reference_sha256"],
            "Reference checksum differs.")
    require({p.stem for p in (base/"results/status").glob("*.json")}==set(ids),
            "All 32 terminal records required.")
    results=[]
    for row in saved["samples"]:
        s=row["sample"]
        folder=base/"results/experimental/baseline"/s
        m=load(folder/"manifest.json");d=load(folder/"discovery.json")
        state=load(base/"results/experimental/status"/(s+".json"))
        require(state["sample"]==s and state["baseline_status"]=="Recorded" and
                state["baseline_manifest_sha256"]==row["manifest_sha256"] and
                m["settings"]==asdict(SETTINGS) and
                sha256(folder/"manifest.json")==row["manifest_sha256"] and
                sha256(folder/"discovery.json")==m["discovery_sha256"] and
                m["sample"]==d["source"]["sample"]==s and d["source"]["assembly"]=="Synthetic" and
                d["plan"]["regions"]==row["original"] and m["reference_sha256"]==run["input_manifest"]["reference_sha256"] and
                all(m[k]==v==row[k] for k,v in run["input_manifest"]["samples"][s].items()),
                "Saved source discovery or sample identity differs.")
        bam=base/"results/original"/s/"aligned.bam"
        branches={}
        for variant in METHODS:
            result=expand_linked_regions(bam,d,variant=variant,confirmed=True)
            require(equal(result["result"],row["branches"][variant]),
                    f"{s} {variant}: integrated region planning differs from the saved preview.")
            effective=linked_discovery_plan(d,result)
            require(equal(effective["plan"]["regions"],row["branches"][variant]["regions"]),
                    "Effective regions differ.")
            branches[variant]=dict(status=result["result"]["status"],n_regions=len(result["result"]["regions"]),
                                   added_bp=effective["plan"]["combined_span_bp"]-d["plan"]["combined_span_bp"],
                                   rounds=len(result["result"]["rounds"]),replay="PASS")
            print(s,variant,branches[variant],flush=True)
        results.append(dict(sample=s,branches=branches))
    save(out,dict(scope=__doc__,policy=POLICY,source_plan_sha256=sha256(plan_path),
                  original_run_manifest_sha256=sha256(run_path),n_samples=len(results),
                  n_branch_replays=2*len(results),results=results,
                  statuses={v:dict(Counter(r["branches"][v]["status"] for r in results)) for v in METHODS}))
    print("ALL 64 LINKED REGION PLAN REPLAYS PASSED — truth not accessed:",out)


def main():
    parser=argparse.ArgumentParser(description=__doc__);sub=parser.add_subparsers(dest="command",required=True)
    p=sub.add_parser("plan")
    p.add_argument("--bam",type=Path,required=True);p.add_argument("--discovery",type=Path,required=True)
    p.add_argument("--variant",choices=METHODS,required=True);p.add_argument("--out",type=Path,required=True)
    p.add_argument("--confirm-bam",action="store_true")
    d=sub.add_parser("discover")
    d.add_argument("--bam",type=Path,required=True);d.add_argument("--sample",required=True)
    d.add_argument("--assembly",choices=("GRCh37","GRCh38","Synthetic"),required=True)
    d.add_argument("--depth-policy",choices=("original","experimental_v1"),required=True)
    d.add_argument("--variant",choices=METHODS,required=True);d.add_argument("--out",type=Path,required=True)
    d.add_argument("--confirm-bam",action="store_true")
    r=sub.add_parser("replay-v3")
    r.add_argument("--base",type=Path,required=True);r.add_argument("--plan",type=Path,required=True)
    r.add_argument("--out",type=Path,required=True);r.add_argument("--confirm-bam",action="store_true")
    a=parser.parse_args()
    if a.command=="plan":plan(a.bam,a.discovery,a.variant,a.out,a.confirm_bam)
    elif a.command=="discover":discover(a.bam,a.sample,a.assembly,a.depth_policy,a.variant,a.out,a.confirm_bam)
    else:replay_v3(a.base,a.plan,a.out,a.confirm_bam)


if __name__=="__main__":
    main()
