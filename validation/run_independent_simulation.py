"""Generate, align and reconstruct, then separately evaluate fixed synthetic samples.

Run receives only the inputs directory, not the truth directory. All scenarios
are fixed; none is chosen using truth. Existing GenomeLoom defaults are unchanged.
"""
from __future__ import annotations

import argparse
import csv
import json
import shutil
import subprocess
import sys
from dataclasses import asdict, replace
from pathlib import Path

from genomeloom.independent_simulation import (
    SCHEMA, SCENARIOS, TOLERANCES, generate, sha256, write_json,
    discovery_coverage, truth_pairs, pair_matches, maximum_matching, metrics,
    candidate_runs, traversal_matches,
)
from genomeloom.analysis_job import _same_inputs
from genomeloom.automatic_discovery import discover_bam
from genomeloom.bam_reconstruction import EvidenceSettings, Region, read_bam_evidence_records, build_graph_from_records
from genomeloom.reference_run_search import ReferenceRunLimits, reconstruct_reference_runs

LIMITS = ReferenceRunLimits(8,3,300,100000)


def load(path):
    return json.loads(Path(path).read_text())


def require(condition,message):
    if not condition:
        raise ValueError(message)


def align(reference, reads, out, threads):
    """Stream ONT alignments into a low-memory sort; check both exit statuses."""
    import pysam
    bam = out/"aligned.bam"
    part = out/"aligned.partial.bam"
    with (out/"alignment.log").open("x") as log:
        with subprocess.Popen(["minimap2","-ax","map-ont","-t",str(threads),"-K","50M",
                               str(reference),str(reads)],stdout=subprocess.PIPE,stderr=log) as mapper:
            try:
                sorter = subprocess.run(["samtools","sort","-@","1","-m","256M",
                                         "-T",str(out/"sort"),"-o",str(part),"-"],
                                        stdin=mapper.stdout,stderr=log)
            finally:
                mapper.stdout.close()
            status=mapper.wait()
    require(status==0 and sorter.returncode==0,
            f"Alignment or sort failed ({status}, {sorter.returncode}); see alignment.log.")
    pysam.quickcheck(str(part))
    part.rename(bam)
    pysam.index(str(bam))
    with pysam.AlignmentFile(bam,"rb",require_index=True) as f:
        require(f.check_index(),"BAM index failure.")
    return bam


def reconstruct_sample(bam,sample,out):
    discovery=discover_bam(bam,sample=sample,assembly="Synthetic",confirmed=True)
    write_json(out/"discovery.json",discovery)
    regions=[Region(**r) for r in discovery["plan"]["regions"]]
    state={}
    if not regions:
        return {name:dict(status="Not_searched_no_discovery_regions") for name in SCENARIOS}
    defaults=EvidenceSettings()
    records,regions,provenance=read_bam_evidence_records(bam,regions,confirmed=True,settings=defaults)
    require(provenance["source"]["input_stamps"]==discovery["source"]["input_stamps"] and
            provenance["source"]["bam_header_sha256"]==discovery["source"]["bam_header_sha256"],
            "Discovery and reconstruction BAM snapshots differ.")
    for name in SCENARIOS:
        kind,t=name.rsplit("_",1)
        t=int(t)
        try:
            settings=replace(defaults,breakpoint_tolerance_bp=t if kind=="ordinary" else 0)
            extra={"_experimental_port_tolerance":t} if kind=="coherent" else {}
            ev=build_graph_from_records(records,regions,sample=sample,assembly="Synthetic",
                                       settings=settings,**provenance,**extra)
            report=reconstruct_reference_runs(ev["graph"],LIMITS,regions=ev["regions"])
            write_json(out/(name+".json"),dict(evidence=ev,report=report))
            state[name]=dict(status="Searched",sha256=sha256(out/(name+".json")),
                             circles=report["n_circular_candidates"],opens=report["n_open_candidates"],
                             circular_search=report["circular_search"]["status"],
                             open_search=report["open_search"]["status"])
        except ValueError as exc:
            # Bounds/invalid graph remain visible; never convert failure to a zero prediction.
            state[name]=dict(status="Failed",message=str(exc))
        print(sample,name,state[name],flush=True)
    require(_same_inputs(provenance["source"]["input_stamps"]),"BAM changed during reconstruction.")
    return state


def run(inputs,out,samples=None,threads=2):
    inputs,out=Path(inputs).resolve(),Path(out).resolve()
    require(1<=threads<=4,"Choose 1–4 alignment threads.")
    for exe in ("minimap2","samtools"):
        require(shutil.which(exe),f"{exe} not found on PATH.")
    manifest=load(inputs/"manifest.json")
    require(manifest["schema_version"]==SCHEMA and manifest["assembly"]=="Synthetic","Invalid input manifest.")
    samples=list(manifest["samples"]) if samples is None else list(samples)
    require(samples and len(samples)==len(set(samples)) and set(samples)<=manifest["samples"].keys(),
            "Choose distinct identifiers in the input manifest.")
    reference=inputs/"reference.fa"
    require(sha256(reference)==manifest["reference_sha256"],"Reference checksum differs.")
    out.mkdir(parents=True,exist_ok=True)
    # Pin observed tool versions; repository commit is descriptive, not a clean-tree assertion.
    versions={x:subprocess.check_output([x,"--version"],text=True,errors="replace").splitlines()[0]
              for x in ("minimap2","samtools")}
    import pysam
    versions.update(python=sys.version.split()[0],pysam=pysam.__version__)
    git=subprocess.run(["git","rev-parse","HEAD"],capture_output=True,text=True)
    versions["genomeloom_commit"]=git.stdout.strip() if git.returncode==0 else None
    for sample in samples:
        reads=inputs/(sample+".fastq.gz")
        require(sha256(reads)==manifest["samples"][sample]["reads_sha256"],"Read checksum differs.")
        path=out/sample
        path.mkdir(exist_ok=False)
        print("Aligning",sample,flush=True)
        bam=align(reference,reads,path,threads)
        scenarios=reconstruct_sample(bam,sample,path)
        write_json(path/"manifest.json",dict(schema_version=SCHEMA,assembly="Synthetic",sample=sample,
            reference_sha256=manifest["reference_sha256"],**manifest["samples"][sample],
            versions=versions,limits=asdict(LIMITS),settings=asdict(EvidenceSettings()),
            discovery_sha256=sha256(path/"discovery.json"),scenarios=scenarios))
        print("Saved",path,flush=True)


def graph_pairs(graph):
    seg={s["id"]:s for s in graph["segments"]}
    def endpoint(p):
        s=seg[p["segment"]]
        return (s["chrom"],s["start0"] if p["side"]=="L" else s["end0"],p["side"])
    return sorted(tuple(sorted((endpoint(j["a"]),endpoint(j["b"]))))
                  for j in graph["junctions"] if j["kind"]=="variant")


def evaluate_sample(truth,result):
    m=load(result/"manifest.json")
    for k in ("schema_version","assembly","sample","reference_sha256","reads_sha256","n_reads"):
        require(m[k]==truth[k],f"Truth and result identity differ: {k}")
    require(m["limits"]==asdict(LIMITS) and m["settings"]==asdict(EvidenceSettings()),
            "Benchmark settings differ.")
    require(set(m["scenarios"])==set(SCENARIOS),"Scenario panel differs.")
    require(sha256(result/"discovery.json")==m["discovery_sha256"],"Discovery checksum differs.")
    discovery=load(result/"discovery.json")
    require(discovery["source"]["sample"]==truth["sample"] and discovery["source"]["assembly"]=="Synthetic",
            "Discovery identity differs.")
    regions=discovery["plan"]["regions"]
    molecules=truth["molecules"]
    coverage=discovery_coverage(molecules,regions)
    tp=truth_pairs(molecules)
    for name in SCENARIOS:
        state=m["scenarios"][name]
        status=state["status"]
        if status=="Failed":
            for tol in TOLERANCES:
                yield dict(sample=truth["sample"],case=truth["label"],scenario=name,tolerance_bp=tol,
                           status=status,discovery_fraction=coverage["fraction"],message=state["message"])
            continue
        if status=="Searched":
            path=result/(name+".json")
            require(sha256(path)==state["sha256"],"Scenario checksum differs.")
            payload=load(path)
            ev,report=payload["evidence"],payload["report"]
            require(ev["regions"]==regions and report["source_graph"]==ev["graph"],"Graph/regions differ.")
            kind,t=name.rsplit("_",1)
            t=int(t)
            require(EvidenceSettings(**ev["settings"])==replace(EvidenceSettings(),
                    breakpoint_tolerance_bp=t if kind=="ordinary" else 0),"Scenario evidence settings differ.")
            require(("coherent_port_projection" in ev)==(kind=="coherent"),"Coherent projection mode differs.")
            if kind=="coherent":
                require(ev["coherent_port_projection"]["tolerance_bp"]==t,"Coherent tolerance differs.")
            require(report["source_graph"]["sample"]==truth["sample"] and
                    report["source_graph"]["assembly"]=="Synthetic","Scenario identity differs.")
            require(json.dumps(report,sort_keys=True)==json.dumps(reconstruct_reference_runs(ev["graph"],LIMITS,regions=regions),sort_keys=True),
                    "Saved candidate replay differs.")
            # Score the actual graph edges, not an external caller or SA hints.
            pp=graph_pairs(ev["graph"])
            circles,opens=report["circular_candidates"],report["open_candidates"]
            cstatus,ostatus=report["circular_search"]["status"],report["open_search"]["status"]
        else:
            require(status=="Not_searched_no_discovery_regions" and not regions,"Inconsistent search status.")
            pp,circles,opens=[],[],[]
            cstatus=ostatus=status
        for tol in TOLERANCES:
            j=metrics(len(tp),len(pp),len(maximum_matching(tp,pp,lambda a,b:pair_matches(a,b,tol))))
            row=dict(sample=truth["sample"],case=truth["label"],scenario=name,tolerance_bp=tol,
                     status=status,discovery_fraction=coverage["fraction"],
                     truth_unique_bp=coverage["truth_unique_bp"],covered_truth_bp=coverage["covered_bp"],
                     circular_search=cstatus,open_search=ostatus,
                     **{"junction_"+k:v for k,v in j.items()})
            matches={}
            for circ,candidates,prefix in ((True,circles,"circle"),(False,opens,"open")):
                targets=[x for x in molecules if x["circular"]==circ]
                runs=[candidate_runs(c,circ) for c in candidates]
                pairs=maximum_matching(targets,runs,lambda a,b:traversal_matches(a["fragments"],b,circ,tol))
                row.update({prefix+"_"+k:v for k,v in metrics(len(targets),len(runs),len(pairs)).items()})
                matches[prefix]=[dict(truth_id=targets[i]["id"],candidate_id=candidates[j]["id"]) for i,j in pairs]
            row["matched_architectures"]=matches
            yield row


def evaluate(truth_dir,results,out):
    truth_dir,results,out=map(Path,(truth_dir,results,out))
    out.mkdir(parents=True,exist_ok=False)
    rows=[]
    for path in sorted(results.iterdir()):
        if not path.is_dir():
            continue
        require((path/"manifest.json").is_file(),f"Incomplete sample output: {path}")
        truth=load(truth_dir/(path.name+".json"))
        rows.extend(evaluate_sample(truth,path))
        print("Evaluated",path.name,flush=True)
    require(rows,"No complete sample results.")
    fields=list(dict.fromkeys(k for r in rows for k in r if k!="matched_architectures"))
    with (out/"summary.tsv").open("x",newline="") as f:
        w=csv.DictWriter(f,fieldnames=fields,delimiter="\t",extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    write_json(out/"evaluation.json",dict(schema_version=SCHEMA,primary_tolerance_bp=TOLERANCES[0],
        sensitivity_tolerance_bp=TOLERANCES[1],rows=rows,
        scope="Fixed synthetic truth geometry, candidate availability only. Candidate precision is a matching fraction over hypotheses, not a calibrated classifier. No physical or biological validation."))
    print("Saved",out/"summary.tsv")


def main():
    p=argparse.ArgumentParser(description=__doc__)
    sub=p.add_subparsers(dest="command",required=True)
    g=sub.add_parser("generate")
    g.add_argument("--out",type=Path,required=True)
    g.add_argument("--samples",nargs="+")
    r=sub.add_parser("run")
    r.add_argument("--inputs",type=Path,required=True)
    r.add_argument("--out",type=Path,required=True)
    r.add_argument("--samples",nargs="+")
    r.add_argument("--threads",type=int,default=2)
    e=sub.add_parser("evaluate")
    e.add_argument("--truth",type=Path,required=True)
    e.add_argument("--results",type=Path,required=True)
    e.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    if a.command=="generate":
        generate(a.out,a.samples)
    elif a.command=="run":
        run(a.inputs,a.out,a.samples,a.threads)
    else:
        evaluate(a.truth,a.results,a.out)


if __name__=="__main__":
    main()
