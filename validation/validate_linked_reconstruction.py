"""Run the opt-in linked reconstruction protocol, or replay the saved v3 review.

The live command requires the declared original FASTA and checksum. The replay
compares exact hypothesis inventories without opening truth. Original evaluation
files remain unchanged; all outputs go to a new directory.
"""
from __future__ import annotations

import argparse
import hashlib
from dataclasses import asdict
import json
from pathlib import Path
import tempfile

from genomeloom import linked_reconstruction as core
from genomeloom import linked_region_expansion as planner

SAMPLES=tuple(f"GL-V3-{i:03d}" for i in range(1,33))


def load(p):
    return json.loads(Path(p).read_text())


def put(p,data):
    with Path(p).open("x") as f:
        json.dump(data,f,indent=2,allow_nan=False)
        f.write("\n")


def atomic(p,data):
    with tempfile.TemporaryDirectory(prefix=".linked_record_",dir=p.parent) as temp:
        q=Path(temp)/"report.json";put(q,data)
        core.check(not p.exists(),"Output already exists.")
        q.rename(p)


def equal(a,b):
    return json.dumps(a,sort_keys=True,allow_nan=False)==json.dumps(b,sort_keys=True,allow_nan=False)


def inventory_digest(r):
    # Exactly the compared fields; issue strings may differ by executor.
    fields={k:r[k] for k in ("circle","open","junction","status")}
    return hashlib.sha256(json.dumps(fields,sort_keys=True,allow_nan=False).encode()).hexdigest()


def run(bam,reference,reference_sha256,sample,assembly,variant,out,confirmed):
    out=Path(out).resolve()
    core.check(not out.exists(),"Choose a new output directory.")
    out.parent.mkdir(parents=True,exist_ok=True)
    # A failed preflight/baseline or interrupted write never looks complete.
    with tempfile.TemporaryDirectory(prefix=".linked_protocol_",dir=out.parent) as temp:
        stage=Path(temp)/"reports";stage.mkdir()
        artifacts=[]
        def emit(kind,name,data):
            p=stage/f"{kind}_{name}.json";put(p,data)
            artifacts.append(dict(kind=kind,id=name,file=p.name,sha256=core.hash_file(p)))
            if kind=="scenario":
                r=data["report"]
                print(name,"| circles",r["n_circular_candidates"],"| opens",r["n_open_candidates"],flush=True)
        result=core.reconstruct_linked_bam(bam,sample=sample,assembly=assembly,
            reference=reference,reference_sha256=reference_sha256,variant=variant,
            confirmed=confirmed,emit=emit)
        result["artifacts"]=artifacts
        put(stage/"manifest.json",result)
        core.check(not out.exists(),"Output already exists.")
        stage.rename(out)
    print("Status:",result["status"])
    print("Circular hypotheses:",len(result["methods"]["full"]["circle"]))
    print("Ambiguity-aware hypotheses:",len(result["methods"]["ambiguity_aware"]["circle"]))
    print("SAVED EXPERIMENTAL LINKED RECONSTRUCTION:",out)


def replay_context(base,prior_review,variant):
    plan_path=base/"linked_region_plan_v1.json"
    run_path=base/"results/run_manifest.json"
    input_path=base/"dataset/inputs/manifest.json"
    replay_path=base/"integrated_linked_region_replay_v1.json"
    plan,run,inputs,replayed=map(load,(plan_path,run_path,input_path,replay_path))
    plan_sha=core.hash_file(plan_path);run_sha=core.hash_file(run_path)
    core.check(plan["policy"]==planner.POLICY and plan["run_manifest_sha256"]==run_sha and
          plan["protocol"]==run["protocol"] and plan["input_manifest"]==run["input_manifest"]==inputs and
          run["input_manifest_sha256"]==core.hash_file(input_path) and
          core.hash_file(base/"dataset/inputs/reference.fa")==inputs["reference_sha256"],
          "Saved planning or reference identity differs.")
    core.check(replayed["source_plan_sha256"]==plan_sha and
          replayed["original_run_manifest_sha256"]==run_sha and replayed["n_branch_replays"]==64 and
          [r["sample"] for r in replayed["results"]]==list(SAMPLES) and
          all(r["branches"][v]["replay"]=="PASS" for r in replayed["results"] for v in planner.METHODS),
          "Replay all 64 linked plans before this reconstruction check.")
    if prior_review is None:
        candidates=[]
        for p in sorted(base.glob("*review*.json")):
            r=load(p)
            if r.get("identity",{}).get("plan_sha256")==plan_sha:
                candidates.append(p)
        core.check(len(candidates)==1,
                   f"Expected one previous linked reconstruction review; specify --prior-review. Found: {candidates}")
        prior_review=candidates[0]
    prior_review=Path(prior_review).resolve()
    prior=load(prior_review)
    core.check(prior["identity"]["plan_sha256"]==plan_sha and
          prior["identity"]["run_manifest_sha256"]==run_sha and
          prior["identity"]["protocol"]==run["protocol"] and prior["identity"]["policy"]==plan["policy"] and
          prior["input_manifest"]==inputs and
          [r["sample"] for r in plan["samples"]]==[r["sample"] for r in prior["samples"]]==list(SAMPLES),
          "Prior linked reconstruction review identity differs.")
    import pysam
    import sys
    root=Path(__file__).resolve().parents[1]
    code={str(p.relative_to(root)):core.hash_file(p)
          for part in ("genomeloom","validation") for p in sorted((root/part).glob("*.py"))}
    identity=dict(method=core.METHOD,policy=core.protocol_policy(),variant=variant,
                  code_sha256=code,python=sys.version,pysam=pysam.__version__,
                  plan_sha256=plan_sha,prior_review_sha256=core.hash_file(prior_review),
                  prior_review_path=str(prior_review),run_manifest_sha256=run_sha,
                  planning_replay_sha256=core.hash_file(replay_path))
    return plan,prior,inputs,identity


def replay_v3(base,prior_review,variant,out,next_n,confirmed):
    core.check(confirmed is True,"Explicitly confirm the original synthetic BAMs.")
    core.check(variant in planner.METHODS and 1<=next_n<=32,"Invalid variant or batch size.")
    base,out=map(lambda p:Path(p).resolve(),(base,out))
    core.check(out!=base and out not in base.parents and
               (base not in out.parents or out.parent==base),"Use a new sibling or immediate child output directory.")
    plan,prior,inputs,identity=replay_context(base,prior_review,variant)
    if not out.exists():
        out.mkdir(parents=True)
        (out/"samples").mkdir()
        atomic(out/"run_manifest.json",identity)
    else:
        core.check((out/"run_manifest.json").is_file() and (out/"samples").is_dir() and
                   load(out/"run_manifest.json")==identity,"Run identity changed.")
    sample_dir=out/"samples"
    core.check({p.stem for p in sample_dir.glob("*.json")}<=set(SAMPLES),"Unexpected result inventory.")
    pending=[(row,old) for row,old in zip(plan["samples"],prior["samples"])
             if not (sample_dir/(row["sample"]+".json")).exists()]
    for row,old in pending[:next_n]:
        s=row["sample"]
        folder=base/"results/experimental/baseline"/s
        m=load(folder/"manifest.json");d=load(folder/"discovery.json")
        core.check(core.hash_file(folder/"manifest.json")==row["manifest_sha256"] and
            core.hash_file(folder/"discovery.json")==m["discovery_sha256"] and
            m["settings"]==asdict(core.SETTINGS) and m["limits"]==asdict(core.LIMITS) and
            m["sample"]==d["source"]["sample"]==s and m["assembly"]==d["source"]["assembly"]=="Synthetic" and
            m["reference_sha256"]==inputs["reference_sha256"] and d["plan"]["regions"]==row["original"] and
            all(m[k]==v==old[k]==row[k] for k,v in inputs["samples"][s].items()),
            "Original baseline sample identity differs.")
        result=core.reconstruct_linked_bam(base/"results/original"/s/"aligned.bam",
            sample=s,assembly="Synthetic",reference=base/"dataset/inputs/reference.fa",
            reference_sha256=inputs["reference_sha256"],variant=variant,confirmed=True,discovery=d)
        core.check(equal(result["expansion"]["result"],row["branches"][variant]),
                   s+": exact linked plan differs.")
        counts={}
        for method,r in result["methods"].items():
            expected=old["methods"][variant+"_"+method]
            for field in ("circle","open","junction","status"):
                core.check(equal(r[field],expected[field]),
                           f"{s} {method} {field}: saved inventory differs.")
            counts[method]=dict(circles=len(r["circle"]),opens=len(r["open"]),
                                junctions=len(r["junction"]),status=r["status"],
                                inventory_sha256=inventory_digest(r))
        core.check(bool(result["alias_issues"])==bool(old["alias_issues"][variant]),
                   s+": alias audit completeness differs.")
        # Compact replay receipt only; full reports remain in the earlier run.
        atomic(sample_dir/(s+".json"),dict(sample=s,variant=variant,comparison="PASS",
               counts=counts,scenarios=result["scenarios"],alias_issues=result["alias_issues"]))
        print(s,"exact circular/open/junction inventories and status: PASS",flush=True)
    records=[]
    for old in prior["samples"]:
        s=old["sample"];p=sample_dir/(s+".json")
        if not p.is_file():continue
        r=load(p)
        core.check(r["sample"]==s and r["comparison"]=="PASS" and r["variant"]==variant and
                   set(r["counts"])=={"full","review","ambiguity_aware"} and
                   all(v["inventory_sha256"]==inventory_digest(old["methods"][variant+"_"+k])
                       for k,v in r["counts"].items()),
                   "Invalid saved comparison record.")
        records.append(r)
    print(f"LINKED RECONSTRUCTION REPLAY PROGRESS: {len(records)}/32 — truth not accessed.")
    if len(records)==32:
        summary_path=out/"summary.json"
        summary=dict(identity=identity,n_samples=32,comparison="PASS",results=records)
        if summary_path.exists():
            core.check(equal(load(summary_path),summary),"Saved summary differs.")
        else:atomic(summary_path,summary)
        print("ALL 32 LINKED RECONSTRUCTION INVENTORY REPLAYS PASSED:",summary_path)


def main():
    p=argparse.ArgumentParser(description=__doc__);sub=p.add_subparsers(dest="command",required=True)
    r=sub.add_parser("run")
    r.add_argument("--bam",type=Path,required=True)
    r.add_argument("--reference",type=Path,required=True)
    r.add_argument("--reference-sha256",required=True)
    r.add_argument("--sample",required=True)
    r.add_argument("--assembly",choices=("GRCh37","GRCh38","Synthetic"),required=True)
    r.add_argument("--variant",choices=planner.METHODS,required=True)
    r.add_argument("--out",type=Path,required=True)
    r.add_argument("--confirm-bam",action="store_true")
    v=sub.add_parser("replay-v3")
    v.add_argument("--base",type=Path,required=True)
    v.add_argument("--prior-review",type=Path)
    v.add_argument("--variant",choices=planner.METHODS,required=True)
    v.add_argument("--out",type=Path,required=True)
    v.add_argument("--next",type=int,default=4)
    v.add_argument("--confirm-bam",action="store_true")
    a=p.parse_args()
    if a.command=="run":
        run(a.bam,a.reference,a.reference_sha256,a.sample,a.assembly,a.variant,a.out,a.confirm_bam)
    else:
        replay_v3(a.base,a.prior_review,a.variant,a.out,a.next,a.confirm_bam)


if __name__=="__main__":
    main()
