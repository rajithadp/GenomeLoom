"""Run/replay the opt-in v1 development protocol on indexed synthetic BAMs.

Run uses an existing standard discovery/alignment result and input manifest,
never truth. Replay produces truth-free review inventories from the conditional
reports. Evaluate only after replay, with exact-coordinate union hypotheses.
"""
from __future__ import annotations

import argparse
from collections import Counter
from dataclasses import asdict
from pathlib import Path
import re
import sys
import tempfile

from genomeloom.analysis_job import _same_inputs
from genomeloom.bam_reconstruction import (Region, EvidenceSettings,
    read_bam_evidence_records, build_graph_from_records)
from genomeloom.candidate_prioritisation import architecture_key
from genomeloom.experimental_protocol import (METHOD, SCOPE, policy, replan_discovery,
    review_circular_candidates, PRIMARY_INDEL_BUDGET_BP, PORT_TOLERANCE_BP)
from genomeloom.independent_simulation import (sha256, write_json, truth_pairs,
    pair_matches, maximum_matching, traversal_matches, metrics)
from genomeloom.reference_run_search import reconstruct_reference_runs
from validation import run_independent_simulation as base
from validation import validate_joint_overlap_ports as joint
from validation.validate_local_profile_fit import independent_fit_audit
from validation.validate_architecture_identifiability import independent_witness_audit


def require(ok, message):
    if not ok:
        raise ValueError(message)


def original_plan(folder, sample):
    m = base.load(folder/"manifest.json")
    require(m["sample"] == sample and m["assembly"] == "Synthetic" and
            m["settings"] == asdict(EvidenceSettings()) and m["limits"] == asdict(base.LIMITS),
            "Original manifest identity/settings differ.")
    p = folder/"discovery.json"
    require(sha256(p) == m["discovery_sha256"], "Original discovery checksum differs.")
    d = base.load(p)
    require(d["source"]["sample"] == sample and d["source"]["assembly"] == "Synthetic",
            "Original discovery source identity differs.")
    return m, replan_discovery(d, confirmed=True)


def build_baseline(folder, out, sample, m, d):
    bam = folder/"aligned.bam"
    require(_same_inputs(d["source"]["input_stamps"]) and
            bam.resolve(strict=True) == Path(d["source"]["input_stamps"]["bam"]["path"]),
            "Original BAM or index snapshot changed.")
    (out/"aligned.bam").symlink_to(bam.resolve())
    write_json(out/"discovery.json", d)
    settings = EvidenceSettings()
    regions = [Region(**r) for r in d["plan"]["regions"]]
    scenarios = {}
    if not regions:
        scenarios = {n: dict(status="Not_searched_no_discovery_regions") for n in ("strict_0", "coherent_20")}
    else:
        records, regions, provenance = read_bam_evidence_records(bam, regions, confirmed=True, settings=settings)
        require(provenance["source"]["input_stamps"] == d["source"]["input_stamps"] and
                provenance["source"]["bam_header_sha256"] == d["source"]["bam_header_sha256"],
                "Discovery and reconstruction BAM snapshots differ.")
        for name, extra in (("strict_0", {}), ("coherent_20", {"_experimental_port_tolerance": PORT_TOLERANCE_BP})):
            ev = build_graph_from_records(records, regions, sample=sample, assembly="Synthetic",
                settings=settings, **provenance, **extra)
            report = reconstruct_reference_runs(ev["graph"], base.LIMITS, regions=ev["regions"])
            p = out/(name+".json")
            write_json(p, dict(evidence=ev, report=report))
            scenarios[name] = dict(status="Searched", sha256=sha256(p))
        require(_same_inputs(provenance["source"]["input_stamps"]), "BAM changed during reconstruction.")
    write_json(out/"manifest.json", dict(m, discovery_sha256=sha256(out/"discovery.json"),
                                        scenarios=scenarios, experimental_policy=policy()))


def run(inputs, baseline, out, next_n):
    inputs, baseline, out = (Path(p).resolve() for p in (inputs, baseline, out))
    require(type(next_n) is int and 1 <= next_n <= 24, "Choose a 1–24 sample batch.")
    require(out != baseline and baseline not in out.parents and out not in baseline.parents,
            "Use a separate output directory.")
    m = base.load(inputs/"manifest.json")
    require(m["assembly"] == "Synthetic" and m["schema_version"] == 1 and
            sha256(inputs/"reference.fa") == m["reference_sha256"], "Input identity differs.")
    samples = sorted(m["samples"])
    require(bool(samples) and all(re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]{0,79}", s) for s in samples),
            "Invalid sample inventory.")
    require({p.name for p in baseline.iterdir() if p.is_dir()} == set(samples), "Original sample inventory differs.")
    import pysam
    root = Path(__file__).resolve().parents[1]
    code = {str(p.relative_to(root)):sha256(p) for part in ("genomeloom", "validation")
            for p in sorted((root/part).glob("*.py"))}
    identity = dict(method=METHOD, policy=policy(), scope=SCOPE,
                    input_manifest_sha256=sha256(inputs/"manifest.json"),
                    original_manifests={s: sha256(baseline/s/"manifest.json") for s in samples},
                    code_sha256=code, python=sys.version, pysam=pysam.__version__,
                    samtools=pysam.__samtools_version__)
    if not out.exists():
        for part in ("baseline", "joint", "status"):
            (out/part).mkdir(parents=True)
        write_json(out/"run_manifest.json", identity)
    else:
        require(base.load(out/"run_manifest.json") == identity, "Run inputs or policy changed.")
    require(all(p.name in {s+".json" for s in samples} for p in (out/"status").iterdir()),
            "Unexpected status file.")
    ref = inputs/"reference.fa"
    if not Path(str(ref)+".fai").is_file():
        pysam.faidx(str(ref))
    pending = [s for s in samples if not (out/"status"/(s+".json")).exists()]
    for s in pending[:next_n]:
        old, a, b = baseline/s, out/"baseline"/s, out/"joint"/s
        require(not a.exists() and not b.exists(), f"Interrupted sample {s}; preserve partial directories before retrying.")
        bm, d = original_plan(old, s)
        require(bm["reference_sha256"] == m["reference_sha256"] and all(bm[k] == v for k,v in m["samples"][s].items()),
                "Original input and manifest differ.")
        a.mkdir(); b.mkdir()
        state = dict(sample=s, status="Failed", baseline_status="Failed")
        try:
            build_baseline(old, a, s, bm, d)
            state.update(baseline_status="Recorded", baseline_manifest_sha256=sha256(a/"manifest.json"))
            joint.run_sample(inputs, a, b, s, m)
            state.update(status="Recorded", manifest_sha256=sha256(b/"manifest.json"))
        except ValueError as exc:
            state["message"] = str(exc)
        with tempfile.TemporaryDirectory(prefix=".state_", dir=out) as temp:
            p = Path(temp)/"state.json"
            write_json(p, state)
            p.rename(out/"status"/(s+".json"))
        print(s, state["status"], flush=True)
    done = sum((out/"status"/(s+".json")).is_file() for s in samples)
    print(f"EXPERIMENTAL PROTOCOL PROGRESS: {done}/{len(samples)}; truth not accessed.")


def verified_payload(folder, scenario, regions, sample, source):
    sid = scenario["id"]
    require(re.fullmatch(r"[A-Za-z0-9_]+", sid) is not None, "Invalid scenario ID.")
    p = folder/(sid+".json")
    require(sha256(p) == scenario["sha256"], "Saved scenario checksum differs.")
    payload = base.load(p)
    ev, report = payload["evidence"], payload["report"]
    require(ev["graph"]["sample"] == sample and ev["graph"]["assembly"] == "Synthetic" and
            ev["regions"] == regions and EvidenceSettings(**ev["settings"]) == EvidenceSettings() and
            report["limits"] == asdict(base.LIMITS), "Saved scenario identity/limits differ.")
    require(all(ev["source"][k] == source[k] for k in ("input_stamps", "bam_header_sha256")),
            "Saved evidence source snapshot differs.")
    projection = ev.get("coherent_port_projection")
    require((projection is None if sid == "strict_0" else
             projection is not None and projection["tolerance_bp"] == PORT_TOLERANCE_BP),
            "Saved coherent-port setting differs.")
    require(joint.equal(report, reconstruct_reference_runs(ev["graph"],base.LIMITS,regions=regions)),
            "Saved search replay differs.")
    return payload


def collected_review(original, results, sample):
    old, a, b = original/sample, results/"baseline"/sample, results/"joint"/sample
    om, expected = original_plan(old, sample)
    state = base.load(results/"status"/(sample+".json"))
    require(state["sample"] == sample and state["status"] in ("Recorded", "Failed"), "Unexpected terminal status.")
    payloads, issues = [], []
    no_discovery = not expected["plan"]["regions"]
    if state["status"] == "Recorded" or state.get("baseline_status") == "Recorded":
        bm = base.load(a/"manifest.json")
        if "baseline_manifest_sha256" in state:
            require(sha256(a/"manifest.json") == state["baseline_manifest_sha256"], "Regional manifest changed.")
        d = base.load(a/"discovery.json")
        require(sha256(a/"discovery.json") == bm["discovery_sha256"] and
                all(d[k] == expected[k] for k in ("plan", "depth_windows", "source", "settings", "threshold",
                                                  "median_primary_depth", "discovered_regions")),
                "Experimental discovery plan differs from replay.")
        require(all(bm[k] == om[k] for k in ("sample", "assembly", "reference_sha256", "reads_sha256", "n_reads", "settings", "limits")),
                "Regional manifest identity differs.")
        for name in ("strict_0", "coherent_20"):
            rec = bm["scenarios"][name]
            if no_discovery:
                require(rec["status"] == "Not_searched_no_discovery_regions", "Inconsistent empty discovery.")
            else:
                require(rec["status"] == "Searched", "Missing required baseline report.")
                payload = verified_payload(a, dict(rec, id=name), expected["plan"]["regions"], sample, expected["source"])
                if name == "coherent_20":
                    payloads.append((name, payload))
    if state["status"] == "Failed":
        issues.append("Execution_failed:"+state.get("message", "unspecified"))
    else:
        require(sha256(b/"manifest.json") == state["manifest_sha256"], "Conditional manifest changed.")
        jm = base.load(b/"manifest.json")
        require(jm["baseline_manifest_sha256"] == sha256(a/"manifest.json") and
                all(jm[k] == om[k] for k in ("sample", "assembly", "reference_sha256", "reads_sha256", "n_reads", "settings", "limits")) and
                jm["port_tolerance_bp"] == PORT_TOLERANCE_BP and jm["indel_budgets"] == list(joint.BUDGETS),
                "Conditional manifest identity differs.")
        if no_discovery:
            require(jm["status"] == "Not_searched_no_discovery_regions" and not jm["scenarios"],
                    "Inconsistent conditional discovery status.")
        else:
            require(jm["status"] == "Searched", "Invalid conditional search status.")
            plans = jm["plans"]
            require(len(plans) == len(joint.BUDGETS) and {p["budget"] for p in plans} == set(joint.BUDGETS),
                    "Incomplete scenario plans.")
            scenarios = jm["scenarios"]
            require(len({s["id"] for s in scenarios}) == len(scenarios) and
                    [s["id"] for s in scenarios if s["budget"] is None] == ["coherent_20"] and
                    all(s["budget"] in (*joint.BUDGETS, None) for s in scenarios), "Invalid scenario inventory.")
            for p in plans:
                ids = [s["id"] for s in scenarios if s["budget"] == p["budget"]]
                require(ids == p["planned_scenario_ids"] and len(ids) == max(1,p["plan"]["n_scenarios"]) and
                        sha256(b/f"audit_{p['budget']}.json") == p["audit_sha256"], "Scenario plan differs.")
                require(joint.equal(base.load(b/f"audit_{p['budget']}.json")["plan"],
                            {k:v for k,v in p.items() if k != "audit_sha256"}), "Saved plan content differs.")
                if p["budget"] == PRIMARY_INDEL_BUDGET_BP and p["plan"]["joint_design"] == "one_factor_joint_examples_not_exhaustive":
                    issues.append("Joint_plan_not_exhaustive")
            for s in scenarios:
                if s["budget"] not in (PRIMARY_INDEL_BUDGET_BP, None):
                    continue
                if s["status"] != "Searched":
                    require(s["status"] == "Failed", "Invalid scenario status.")
                    issues.append("Conditional_scenario_failed:"+s["id"])
                    continue
                payload = verified_payload(b,s,expected["plan"]["regions"],sample,expected["source"])
                if s["budget"] is None:
                    require(joint.equal(payloads[0][1],payload), "Coherent baseline differs from conditional baseline.")
                else:
                    payloads.append((s["id"],payload))
    all_c, review, expanded, opens, pairs = set(),set(),set(),set(),set()
    scenario_reviews = []
    review_issues = []
    for sid, payload in payloads:
        report, ev = payload["report"], payload["evidence"]
        r = review_circular_candidates(ev,report,confirmed=True)
        independent_fit_audit(r["fit"])
        independent_witness_audit(r["alias_audit"],report)
        cs = {c["id"]:architecture_key(c,True) for c in report["circular_candidates"]}
        all_c.update(cs.values());review.update(cs[i] for i in r["original_review_ids"])
        expanded.update(cs[i] for i in r["ambiguity_aware_ids"])
        opens.update(architecture_key(c,False) for c in report["open_candidates"])
        pairs.update(base.graph_pairs(report["source_graph"]))
        if any(report[k]["status"] != "Complete_within_declared_bounds" for k in ("circular_search","open_search")):
            issues.append("Truncated_search:"+sid)
        if r["alias_audit_status"] not in ("Complete_within_declared_audit_bounds", "No_emitted_circular_candidates"):
            review_issues.append(sid+":"+r["alias_audit_status"])
        scenario_reviews.append({k:v for k,v in r.items() if k not in ("fit","alias_audit")} | {"scenario":sid})
    require(review <= expanded <= all_c, "Invalid aggregate review inventory.")
    status = ("Incomplete_observed_hypotheses" if issues and payloads else "No_usable_report" if issues else
              "Not_searched_no_discovery_regions" if no_discovery else "Complete_within_declared_protocol")
    return dict(sample=sample, reference_sha256=om["reference_sha256"],reads_sha256=om["reads_sha256"],
                n_reads=om["n_reads"],status=status,issues=issues,review_issues=review_issues,
                policy=policy(),plan=expected["plan"],
                all=sorted(all_c),review=sorted(review),ambiguity_aware=sorted(expanded),
                open=sorted(opens),junction=sorted(pairs),scenarios=scenario_reviews)


def replay(baseline, results, out):
    baseline,results,out = map(lambda p:Path(p).resolve(),(baseline,results,out))
    require(not out.exists() and results not in out.parents and baseline not in out.parents,
            "Choose a new review directory outside the input results.")
    samples = sorted(p.name for p in baseline.iterdir() if p.is_dir())
    require(samples and {p.name for p in (results/"status").iterdir()} == {s+".json" for s in samples},
            "Every original sample must have a terminal record.")
    out.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".review_",dir=out.parent) as temp:
        stage=Path(temp)/"review";stage.mkdir()
        rows=[]
        for s in samples:
            r=collected_review(baseline,results,s);rows.append(r)
            print(s,"| full",len(r["all"]),"| review",len(r["review"]),"| ambiguity-aware",len(r["ambiguity_aware"]),"|",r["status"],flush=True)
        write_json(stage/"review.json",dict(method=METHOD,scope=SCOPE,policy=policy(),samples=rows))
        require(not out.exists(),"Review destination appeared during replay.")
        stage.rename(out)
    print("EXPERIMENTAL PROTOCOL REVIEW SAVED:",out,"— truth not accessed.")


def evaluate(truth, review, out):
    truth,review,out=map(Path,(truth,review,out))
    require(not out.exists(),"Choose a new evaluation file.")
    data=base.load(review/"review.json")
    require(data["policy"]==policy(),"Review policy differs.")
    rows=data["samples"]
    samples = {r["sample"] for r in rows}
    # Design metadata has no sample identity; every actual truth record must be scored.
    truth_samples = {t["sample"] for p in truth.glob("*.json") if "sample" in (t := base.load(p))}
    require(samples == truth_samples and len(samples) == len(rows), "Truth or review sample inventory differs.")
    scores=[]
    for r in rows:
        t=base.load(truth/(r["sample"]+".json"))
        require(all(t[k]==r[k] for k in ("sample","reference_sha256","reads_sha256","n_reads")),"Truth identity differs.")
        def keys(field):
            value = {tuple(tuple(f) for f in k) for k in r[field]}
            require(len(value) == len(r[field]), "Duplicate exact architecture.")
            return value
        require(keys("review") <= keys("ambiguity_aware") <= keys("all"), "Review inventory differs.")
        molecules=t["molecules"]; circles=[m for m in molecules if m["circular"]]; opens=[m for m in molecules if not m["circular"]]
        for tol in (10,50):
            stats={}
            for field, targets, circ in (("all",circles,True),("review",circles,True),("ambiguity_aware",circles,True),("open",opens,False)):
                paths=r[field]
                n=len(maximum_matching(targets,paths,lambda a,b:traversal_matches(a["fragments"],b,circ,tol)))
                stats[field]=metrics(len(targets),len(paths),n)
            expected=truth_pairs(molecules)
            n=len(maximum_matching(expected,r["junction"],lambda a,b:pair_matches(a,b,tol)))
            stats["junction"]=metrics(len(expected),len(r["junction"]),n)
            scores.append(dict(sample=r["sample"],status=r["status"],review_issues=r["review_issues"],
                               case=t.get("label"),regime=t.get("regime"),tolerance_bp=tol,stats=stats))
    write_json(out,dict(scope=SCOPE,policy=policy(),review_sha256=sha256(review/"review.json"),scores=scores))
    for field in ("junction","all","review","ambiguity_aware","open"):
        rs=[r["stats"][field] for r in scores if r["tolerance_bp"]==10]
        print(field,"| hypotheses:",sum(r["predicted"] for r in rs),"| recovered:",f"{sum(r['matched'] for r in rs)}/{sum(r['truth'] for r in rs)}")
    primary=[r for r in scores if r["tolerance_bp"]==10]
    negatives=[r for r in primary if r["stats"]["all"]["truth"]==0]
    print("Negative controls with circular hypotheses:",
          f"{sum(r['stats']['all']['predicted']>0 for r in negatives)}/{len(negatives)}")
    print("Execution statuses:",dict(Counter(r["status"] for r in primary)))
    print("Samples with incomplete alias audits:",sum(bool(r["review_issues"]) for r in primary))
    print("EVALUATION SAVED:",out)


def main():
    p=argparse.ArgumentParser(description=__doc__);sub=p.add_subparsers(dest="command",required=True)
    r=sub.add_parser("run");r.add_argument("--inputs",required=True,type=Path);r.add_argument("--baseline",required=True,type=Path);r.add_argument("--out",required=True,type=Path);r.add_argument("--next",type=int,default=4)
    v=sub.add_parser("replay");v.add_argument("--baseline",required=True,type=Path);v.add_argument("--results",required=True,type=Path);v.add_argument("--out",required=True,type=Path)
    e=sub.add_parser("evaluate");e.add_argument("--truth",required=True,type=Path);e.add_argument("--review",required=True,type=Path);e.add_argument("--out",required=True,type=Path)
    a=p.parse_args()
    if a.command=="run":run(a.inputs,a.baseline,a.out,a.next)
    elif a.command=="replay":replay(a.baseline,a.results,a.out)
    else:evaluate(a.truth,a.review,a.out)

if __name__=="__main__":
    main()
