"""Replay the saved V4 post-hoc gap preview against the opt-in live core.

Run in a separate worktree at the original V4 commit, with only the new
gap-completion files added. No truth is opened. No previous outputs change.
BAMs are re-aligned only for the 11 samples with bounded candidate gaps.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

import pysam

from genomeloom import reference_gap_completion as gap
from genomeloom.independent_simulation import sha256
from validation.run_independent_simulation import align

SAMPLES=tuple(f"GL-V4-{i:03d}" for i in range(1,33))
HARNESS={"genomeloom/linked_evaluation_v4.py","validation/run_linked_evaluation_v4.py",
         "tests/test_linked_evaluation_v4.py","docs/LINKED_EVALUATION_V4.md"}
NEW={"genomeloom/reference_gap_completion.py","validation/validate_reference_gap_completion.py",
     "tests/test_reference_gap_completion.py","docs/REFERENCE_GAP_COMPLETION.md"}


def check(ok,message):
    if not ok:raise ValueError(message)


def load(p):
    return json.loads(Path(p).read_text())


def equal(a,b):
    return gap.digest(a)==gap.digest(b)


def atomic(p,d):
    check(not p.exists(),f"Output already exists: {p}")
    with tempfile.TemporaryDirectory(prefix=".gap_record_",dir=p.parent) as tmp:
        q=Path(tmp)/"report.json"
        q.write_text(json.dumps(d,indent=2,allow_nan=False)+"\n")
        q.rename(p)


def source_identity(protocol):
    root=Path(__file__).resolve().parents[1]
    check(Path.cwd().resolve()==root,"Run from separate evaluation worktree root")
    check(subprocess.run(["git","symbolic-ref","-q","HEAD"],capture_output=True).returncode==1,
          "Use a detached worktree")
    check(subprocess.check_output(["git","rev-parse","HEAD"],text=True).strip()==protocol["commit"],
          "Use the original V4 commit")
    check(subprocess.run(["git","diff","--quiet","HEAD","--"]).returncode==0,
          "Tracked source changed")
    old=protocol["code_sha256"]
    for path,expected in old.items():
        if path in HARNESS and not (root/path).exists():
            continue
        check((root/path).is_file() and sha256(root/path)==expected,
              "Original code hash differs: "+path)
    paths={str(p.relative_to(root)) for folder in ("genomeloom","validation","tests")
           for p in (root/folder).glob("*.py")}
    check(paths<=set(old)|NEW and all((root/p).is_file() for p in NEW),
          "Unexpected or missing evaluation source")
    return {p:sha256(root/p) for p in sorted(NEW)}


def environment():
    versions={}
    for exe in ("minimap2","samtools"):
        check(shutil.which(exe),exe+" unavailable")
        versions[exe]=subprocess.check_output([exe,"--version"],text=True,
                                             errors="replace").splitlines()[0]
    return dict(versions=versions,python=sys.version,pysam=pysam.__version__)


def context(base,preview):
    run=load(base/"results/run_manifest.json")
    m=load(base/"dataset/inputs/manifest.json")
    review=load(base/"review.json")
    pm=load(preview/"manifest.json")
    pe=load(preview/"evaluation.json")
    check(run["input_manifest"]==m==review["input_manifest"] and
          run["protocol"]==m["frozen_protocol"]==review["protocol"],
          "Original frozen input/protocol differs")
    check(sha256(base/"dataset/inputs/manifest.json")==run["input_manifest_sha256"] and
          sha256(base/"results/run_manifest.json")==review["run_manifest_sha256"],
          "Original manifest checksum differs")
    check(pm["original_review_sha256"]==sha256(base/"review.json") and
          pm["original_run_manifest_sha256"]==sha256(base/"results/run_manifest.json") and
          pm["frozen_protocol"]==run["protocol"] and pm["policy"]==pe["policy"]==gap.POLICY,
          "Saved preview identity differs")
    check(environment()==run["environment"]==pm["environment"],"Software environment differs")
    new_sources=source_identity(run["protocol"])
    inputs=base/"dataset/inputs"
    check(sha256(inputs/"reference.fa")==m["reference_sha256"] and
          sha256(inputs/"reference.fa.fai")==m["reference_fai_sha256"],
          "Reference/FAI checksum differs")
    rows={r["sample"]:r for r in review["samples"]}
    check(set(rows)==set(m["samples"])==set(pe["record_sha256"])==set(SAMPLES)
          and len(review["samples"])==32,"Original/preview sample inventory differs")
    for s,r in rows.items():
        op=base/"results/samples"/(s+".json")
        pp=preview/"samples"/(s+".json")
        check(sha256(op)==r["record_sha256"] and sha256(pp)==pe["record_sha256"][s],
              "Original or preview record changed: "+s)
        old=load(op);pre=load(pp)
        check(pre["original_record_sha256"]==r["record_sha256"] and pre["sample"]==s and
              old["sample"]==s and old["methods"]==r["methods"] and old["plans"]==r["plans"],
              "Saved record identity differs: "+s)
    return m,rows,dict(scope="Live replay of the post-hoc V4 gap preview; truth not accessed",
                      policy=gap.POLICY,new_sources=new_sources,original_commit=run["protocol"]["commit"],
                      original_review_sha256=sha256(base/"review.json"),
                      preview_manifest_sha256=sha256(preview/"manifest.json"),
                      preview_evaluation_sha256=sha256(preview/"evaluation.json"),
                      preview_record_sha256=pe["record_sha256"])


def replay_one(base,preview,out,s,m):
    old=load(base/"results/samples"/(s+".json"))
    expected=load(preview/"samples"/(s+".json"))
    rows=old["plans"]["linked"]
    candidates=gap.gaps_for(rows)
    check(equal(candidates,expected["candidate_gaps"]),"Candidate gap inventory differs")
    if not candidates:
        check(expected["status"]=="No_candidate_gaps" and expected["expanded"] is None,
              "Unexpected non-gap preview")
        return dict(sample=s,status="Saved_no_candidate_gaps_replayed",new_graphs=0)
    inputs=base/"dataset/inputs";reads=inputs/(s+".fastq.gz");ref=inputs/"reference.fa"
    check(sha256(reads)==m["samples"][s]["reads_sha256"],"Read checksum differs")
    with tempfile.TemporaryDirectory(prefix=f".{s}_",dir=out) as tmp:
        bam=align(ref,reads,Path(tmp),2)
        result=gap.reconstruct_gap_augmented_bam(bam,sample=s,assembly="Synthetic",
            reference=ref,reference_sha256=m["reference_sha256"],confirmed=True)
        baseline=result["original_linked"];actual=result["gap_completion"]
        check(equal(baseline["regions"],rows),"Live linked region replay differs")
        for key in ("full","review","ambiguity_aware"):
            check(equal(baseline["methods"][key],old["methods"]["linked_"+key]),
                  "Original linked inventory replay differs: "+key)
        for key in ("candidate_gaps","audits","original_regions","proposed_regions","status","expanded"):
            check(equal(actual[key],expected[key]),"Gap preview replay differs: "+key)
        if expected.get("original_coherent") is not None:
            check(equal(actual["original_coherent"],expected["original_coherent"]),
                  "Original coherent replay differs")
        original=old["methods"]["linked_full"]
        augmented=gap.union_hypotheses(original,expected["expanded"]) if expected["expanded"] else original
        check(all(equal(result["augmented_full"][k],augmented[k]) for k in gap.KEYS),
              "Augmented inventory replay differs")
        check(sha256(reads)==m["samples"][s]["reads_sha256"] and sha256(ref)==m["reference_sha256"]
              and sha256(str(ref)+".fai")==m["reference_fai_sha256"],"Input changed during replay")
        return dict(sample=s,status="Live_gap_preview_replayed",gap_status=actual["status"],
                    new_graphs=int(actual["expanded"] is not None),candidate_gaps=candidates)


def replay(base,preview,out,next_n):
    check(1<=next_n<=32,"Choose batch size 1–32")
    check(out.parent==base and out not in (preview,base/"results",base/"dataset"),
          "Choose new sibling output directory")
    m,rows,identity=context(base,preview)
    if not out.exists():
        (out/"samples").mkdir(parents=True)
        atomic(out/"manifest.json",identity)
    else:
        check(load(out/"manifest.json")==identity,"Replay identity differs")
    folder=out/"samples"
    check({p.stem for p in folder.glob("*.json")}<=set(SAMPLES),"Unexpected replay record")
    for s in [s for s in SAMPLES if not (folder/(s+".json")).exists()][:next_n]:
        r=replay_one(base,preview,out,s,m)
        check(sha256(base/"results/samples"/(s+".json"))==rows[s]["record_sha256"] and
              sha256(preview/"samples"/(s+".json"))==identity["preview_record_sha256"][s],
              "Saved result changed during replay")
        atomic(folder/(s+".json"),r)
        print(s,r["status"],r.get("gap_status",""),"PASS",flush=True)
    records=[load(p) for p in sorted(folder.glob("*.json"))]
    for r in records:
        check(r["status"] in ("Saved_no_candidate_gaps_replayed","Live_gap_preview_replayed"),
              "Unknown replay status")
    print(f"GAP COMPLETION INTEGRATION REPLAY: {len(records)}/32 — truth not accessed.")
    if len(records)==32:
        summary=dict(identity=identity,samples=32,
             live_replays=sum(r["status"]=="Live_gap_preview_replayed" for r in records),
             saved_no_gap_replays=sum(r["status"]=="Saved_no_candidate_gaps_replayed" for r in records),
             new_coherent_graphs=sum(r["new_graphs"] for r in records))
        if not (out/"summary.json").exists():atomic(out/"summary.json",summary)
        else:check(load(out/"summary.json")==summary,"Replay summary differs")
        print("ALL GAP COMPLETION INTEGRATION REPLAYS PASSED:",out/"summary.json")


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--base",required=True,type=Path)
    p.add_argument("--preview",required=True,type=Path)
    p.add_argument("--out",required=True,type=Path)
    p.add_argument("--next",default=4,type=int)
    a=p.parse_args()
    replay(a.base.resolve(),a.preview.resolve(),a.out.resolve(),a.next)


if __name__=="__main__":
    main()
