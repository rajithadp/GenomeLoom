"""Saved-graph validation of experimental reference-run bounds.

No BAM/FASTA access, altered graph, physical classification or dosage fitting.
Replay every native report; independently enumerate completed run-count layers
when the bounded oracle can finish. Record exact lifts of prior paths even when
the new enumeration truncates. Output summaries plus detailed representative
reports; original archives are read-only.
"""
from __future__ import annotations

import argparse
from collections import Counter
import csv
from dataclasses import replace
import hashlib
import io
import json
from pathlib import Path
import re
import tempfile
import zipfile

from genomeloom.reference_run_search import (
    ReferenceRunLimits, reconstruct_reference_runs, refinement_witness, SCOPE,
)
from genomeloom.ambiguity_graph import graph_variant_inventory, candidate_key
from validation.validate_topology_competition import validate_report, _flat, _has
from validation.validate_evidence_recovery import check
from validation.validate_targeted_link_audit import write_tsv

ORACLE_MAX_EDGES = 500000
MAX_ARCHIVE_BYTES = 64*1024**2
MAX_MEMBER_BYTES = 16*1024**2
SAMPLES = ("COLO320DM", "GBM39HSR")


def _reverse(walk):
    return tuple((x[0], "+" if x[1]=="-" else "-", walk[(i-1)%len(walk)][2])
                 for i,x in reversed(list(enumerate(walk))))


def _circle_key(tokens):
    # Independent exhaustive rotations; restrict to the minimal state/edge
    # only as an equivalence optimisation, not as a search start restriction.
    rev = _reverse(tokens)
    low=min(min(tokens),min(rev))
    return min(t[i:]+t[:i] for t in (tokens,rev)
               for i in range(len(t)) if t[i]==low)


def _open_key(tokens):
    rev = tuple((tokens[i][0], "+" if tokens[i][1]=="-" else "-",
                 tokens[i-1][2] if i else None)
                for i in reversed(range(len(tokens))))
    return min(tokens,rev)


def oracle(graph, limits, circular, *, max_edges=ORACLE_MAX_EDGES):
    """Independent raw-port DFS from all oriented states (circles).

    Unlike production it closes through either edge kind, does not layer or
    restrict variant-entry order, and builds its own adjacency. No graph-engine
    canonicalisation functions are used. Returns None on the oracle work cap.
    """
    ports = {(s["id"], d): [] for s in graph["segments"] for d in ("L", "R")}
    variants = set()
    for j in graph["junctions"]:
        a,b=((j[k]["segment"],j[k]["side"]) for k in ("a","b"))
        ports[a].append((b,j["id"]))
        if a!=b:
            ports[b].append((a,j["id"]))
        if j["kind"]=="variant":
            variants.add(j["id"])
    def entry(s):
        return (s[0],"L" if s[1]=="+" else "R")
    def exit_(s):
        return (s[0],"R" if s[1]=="+" else "L")
    starts = [(s["id"],d) for s in graph["segments"] for d in ("+","-")]
    found = set()
    work = 0
    for start in starts:
        if not circular and ports[entry(start)]:
            continue
        pending = [((start,), (), 0)]
        while pending:
            states,edges,n = pending.pop()
            links = ports[exit_(states[-1])]
            if not circular and not links and n and n+1<=limits.max_reference_runs:
                found.add(_open_key(tuple((*s,j) for s,j in zip(states,edges+(None,)))))
            counts = Counter(s[0] for s in states)
            for port,j in links:
                work += 1
                if work > max_edges:
                    return None
                nxt = (port[0],"+" if port[1]=="L" else "-")
                total = n + int(j in variants)
                if total + int(not circular) > limits.max_reference_runs:
                    continue
                if circular and nxt==start and total:
                    key = _circle_key(tuple((*s,e) for s,e in zip(states,edges+(j,))))
                    m = len(key)
                    if not any(m%k==0 and key==key[:k]*(m//k) for k in range(1,m)):
                        found.add(key)
                if counts[nxt[0]] < limits.max_segment_occurrences:
                    pending.append((states+(nxt,),edges+(j,),total))
    return found


def _token_set(rows):
    return {tuple(tuple(t) for t in c["canonical_tokens"]) for c in rows}


def _verify_candidates(report, limits, circular):
    graph = report["source_graph"]
    candidates = report["circular_candidates" if circular else "open_candidates"]
    search = report["circular_search" if circular else "open_search"]
    tokens = _token_set(candidates)
    check(len(tokens)==len(candidates), "Duplicate candidate token inventory.")
    # Verify exact graph feasibility of emitted paths, independent of production
    # starting anchors; the lift is also required to equal the stored tokens.
    for c in candidates:
        w=refinement_witness(c,graph,limits,circular=circular,enumeration=tokens)
        check(w["feasible"] and w["emitted"] and
              w["canonical_tokens"]==c["canonical_tokens"] and
              w["reference_run_occurrences"]==c["reference_run_occurrences"] and
              sum(f["end0"]-f["start0"] for f in c["fragments"])==c["traversal_length_bp"],
              "Emitted candidate failed exact graph witness.")
    completed = search["completed_reference_run_bound"]
    if completed < (1 if circular else 2):
        return "No_nonempty_layer_completed"
    expected=oracle(graph,replace(limits,max_reference_runs=completed),circular)
    if expected is None:
        return "Not_assessed_oracle_work_limit"
    got={tuple(tuple(t) for t in c["canonical_tokens"]) for c in candidates
         if c["reference_run_occurrences"]<=completed}
    check(expected==got, "Completed reference-run layer differs from independent oracle.")
    return "PASS"


def _verify_chains(report):
    result=report["chain_comparison"]
    if result["status"]!="Compared_explored_candidates":
        return result["status"]
    chains={c["id"]:c for c in report["source_graph"].get("chains",[])}
    for row in result["assignments"]:
        chain=chains[row["chain_id"]]
        needle=tuple(v for pair in zip(chain["segments"],chain["junctions"]) for v in pair)+(chain["segments"][-1],)
        for circular in (True,False):
            label="circular" if circular else "open"
            hits=[]
            for c in report[label+"_candidates"]:
                walk=_flat(c["canonical_tokens"],circular)
                if circular:
                    period=walk[:-1]
                    walk=period*(1+(len(needle)+len(period)-1)//len(period))+(period[0],)
                if _has(walk,needle):
                    hits.append(c["id"])
            check(sorted(hits)==row[label+"_ids"],"Exact ordered-chain compatibility differs.")
    return "PASS"


def _read(z,name):
    matches=[i for i in z.infolist() if i.filename==name]
    check(len(matches)==1 and matches[0].file_size<=MAX_MEMBER_BYTES,
          "Missing, duplicate or oversized member: "+name)
    return z.read(matches[0])


def _json(z,name):
    return json.loads(_read(z,name))


def _verify_saved(r,t,manifest):
    check(r["source_graph"]["sample"]==manifest["sample"] and
          r["source_graph"]["assembly"]==manifest["assembly"] and
          r["limits"]==manifest["limits"] and
          r["bam_evidence"]["settings"]==manifest["original_settings"] and
          r["source_graph"]==r["bam_evidence"]["graph"],
          "Saved graph or source declarations differ.")
    check(validate_report(r)==t, "Saved native topology replay differs.")


def _paths(r,t):
    return ((True,r["candidates"]), (False,t["open_candidates"]))


def _audit_one(r,t,strict,strict_topology,limits,sample,scenario_id,budget,design):
    graph = r["source_graph"]
    new = reconstruct_reference_runs(graph,limits,regions=r["bam_evidence"]["regions"])
    check(new["source_graph"]==graph and new["graph_sha256"]==r["graph_sha256"],
          "Experimental search modified original graph.")
    summary = dict(sample=sample, scenario_id=scenario_id, indel_budget_bp=budget,
                   design=design, max_reference_runs=limits.max_reference_runs,
                   graph_sha256=r["graph_sha256"],chain_comparison_check=_verify_chains(new))
    witnesses=[]
    for circular,old in _paths(r,t):
        label = "circular" if circular else "open"
        rows = new[label+"_candidates"]
        search=new[label+"_search"]
        inventory=_token_set(rows)
        summary.update({
            "native_"+label+"_candidates":len(old),
            "run_"+label+"_candidates":len(rows),
            label+"_search":search["status"],
            label+"_stop_reason":search["stop_reason"] or "",
            label+"_completed_run_bound":search["completed_reference_run_bound"],
            label+"_raw_edge_expansions":search["expansions"],
            label+"_oracle":_verify_candidates(new,limits,circular),
        })
        old_keys={candidate_key(c,circular) for c in old}
        new_keys={candidate_key(c,circular) for c in rows}
        summary["new_"+label+"_architectures_vs_same_graph_native"]=len(new_keys-old_keys)
        for tag,source in (("same_graph_native",old),
                           ("strict_baseline",strict["candidates"] if circular else strict_topology["open_candidates"])):
            results=[]
            for c in source:
                w=refinement_witness(c,graph,limits,circular=circular,enumeration=inventory)
                if w["feasible"] and w["reference_run_occurrences"]<=search["completed_reference_run_bound"]:
                    check(w["emitted"], "A feasible original path was absent from a completed layer.")
                # Save compact fields; raw witness tokens retain exact refined
                # traversal separately as TSV JSON (blank for infeasible rows).
                results.append(w)
                witnesses.append(dict(sample=sample,scenario_id=scenario_id,indel_budget_bp=budget,
                    max_reference_runs=limits.max_reference_runs,topology=label,source=tag,
                    candidate_id=c["id"],original_length_bp=c["traversal_length_bp"],
                    source_atom_occurrences=c["fragment_occurrences"],
                    status=w["status"],feasible=w["feasible"],emitted=w["emitted"],
                    reference_run_occurrences=w.get("reference_run_occurrences"),
                    reconstructed_atom_occurrences=w.get("reconstructed_atom_occurrences"),
                    max_atom_multiplicity=w.get("max_atom_multiplicity"),
                    canonical_tokens=w.get("canonical_tokens",[]),
                    failure_detail={k:v for k,v in w.items() if k in
                        ("fragment_occurrence","from_state","to_state","required_kind")}))
            summary[tag+"_"+label+"_total"]=len(source)
            summary[tag+"_"+label+"_feasible"]=sum(w["feasible"] for w in results)
            summary[tag+"_"+label+"_emitted"]=sum(w["emitted"] is True for w in results)
            summary[tag+"_"+label+"_failure_reasons"]=dict(sorted(Counter(
                w["status"] for w in results if not w["feasible"]).items()))
    return summary,witnesses,new


def validate(bundle,out,run_bounds=(4,6,8)):
    bundle,out=Path(bundle),Path(out)
    check(not out.exists(),"Choose a new output directory.")
    check(bundle.stat().st_size<=MAX_ARCHIVE_BYTES,"Input archive exceeds bound.")
    run_bounds=tuple(run_bounds)
    check(1<=len(run_bounds)<=4 and len(set(run_bounds))==len(run_bounds) and
          all(type(n) is int and 1<=n<=32 for n in run_bounds),"Invalid run bounds.")
    results=[];witnesses=[]
    out.parent.mkdir(parents=True,exist_ok=True)
    with zipfile.ZipFile(bundle) as z, tempfile.TemporaryDirectory(prefix=".reference_runs_",dir=out.parent) as tmp:
        check(len(z.infolist())<=4096 and len(z.namelist())==len(set(z.namelist())) and
              sum(i.file_size for i in z.infolist())<=512*1024**2,
              "Archive inventory or uncompressed size exceeds bound.")
        stage=Path(tmp)/"report";stage.mkdir()
        counts={}
        for sample in SAMPLES:
            m=_json(z,sample+"/manifest.json")
            check(m["sample"]==sample and m["strict_overlap_terminal_indel_replay"]=="PASS",
                  "Expected saved ambiguity graph validation for "+sample)
            strict=_json(z,sample+"/strict_reconstruction.json")
            st=_json(z,sample+"/strict_topology.json")
            _verify_saved(strict,st,m)
            check(strict["graph_sha256"]==m["source_graph_sha256"],"Strict graph digest differs.")
            original=graph_variant_inventory(strict["bam_evidence"])
            native_limits=m["limits"]
            all_rows=list(csv.DictReader(io.StringIO(_read(z,sample+"/scenarios.tsv").decode()),delimiter="\t"))
            check(len(all_rows)==m["n_total_scenarios"]<=512,"Invalid scenario inventory.")
            scenario_keys=set()
            representative=set()
            reports=[("strict",None,"strict",strict,st,None)]
            for row in all_rows:
                sid=row["scenario_id"]
                b=int(row["max_indel_bp_per_anchor"])
                check(re.fullmatch(r"A\d{3}",sid) is not None and b in (0,1,2,3) and
                      (b,sid) not in scenario_keys and row["sample"]==sample,
                      "Invalid scenario identity.")
                scenario_keys.add((b,sid))
                prefix=f"{sample}/indel_{b}bp/{sid}/"
                sel=_json(z,prefix+"selection.json")
                r=_json(z,prefix+"reconstruction.json")
                t=_json(z,prefix+"topology.json")
                _verify_saved(r,t,m)
                check(all(str(sel["summary"][k])==v for k,v in row.items()),
                      "Saved scenario summary differs.")
                after=graph_variant_inventory(r["bam_evidence"])
                new_pairs={tuple(sorted(tuple(x) for x in p["pair"])) for p in sel["selected_pairs"]}
                check(set(after)==set(original)|new_pairs and all(
                    after[k]["n_original_strict_read_keys"]==original[k]["n_distinct_read_keys"]
                    for k in original) and all(
                    after[k]["n_distinct_read_keys"]==original[k]["n_distinct_read_keys"]
                    for k in original if k not in new_pairs),
                    "Scenario failed original strict edge/support preservation.")
                check(len(new_pairs)==len(sel["selected_pairs"]) and
                      all(after[tuple(sorted(tuple(x) for x in p["pair"]))]["n_distinct_read_keys"]
                          ==p["union_read_keys"] for p in sel["selected_pairs"]),
                      "Scenario selected support differs.")
                check(r["bam_evidence"]["regions"]==strict["bam_evidence"]["regions"],
                      "Scenario regions changed.")
                reports.append((sid,b,row["design"],r,t,sel))
            counts[sample]=len(reports)
            print(f"{sample}: native strict and {len(reports)-1} scenario graph/topology replays PASS",flush=True)
            for sid,b,design,r,t,sel in reports:
                for n in sorted(run_bounds):
                    limits=ReferenceRunLimits(n,native_limits["max_segment_occurrences"],
                                             native_limits["max_candidates"],native_limits["max_expansions"])
                    summary,w,new=_audit_one(r,t,strict,st,limits,sample,sid,b,design)
                    results.append(summary);witnesses.extend(w)
                    # Preserve full audited output for strict and first joint
                    # example for each budget/bound; summaries/lift witnesses
                    # cover all other graphs. No user data leaves the workspace.
                    key=(b,n)
                    if sid=="strict" or (design.startswith("joint") and key not in representative):
                        representative.add(key)
                        folder=stage/sample/("strict" if b is None else f"indel_{b}bp")/sid
                        folder.mkdir(parents=True,exist_ok=True)
                        (folder/f"run_{n}.json").write_text(json.dumps(new,allow_nan=False,indent=2)+"\n")
                    print(f"  {sid} | {n} runs | {summary['run_circular_candidates']} circular "
                          f"({summary['circular_search']}) | {summary['run_open_candidates']} open "
                          f"({summary['open_search']}) | strict circles "
                          f"{summary['strict_baseline_circular_emitted']}/{summary['strict_baseline_circular_total']} | "
                          f"oracle {summary['circular_oracle']}/{summary['open_oracle']}",flush=True)
        write_tsv(stage/"summary.tsv",results,[])
        write_tsv(stage/"witnesses.tsv",witnesses,[])
        h=hashlib.sha256()
        with bundle.open("rb") as f:
            for chunk in iter(lambda:f.read(1024**2),b""):
                h.update(chunk)
        manifest=dict(scope=SCOPE,input_archive_sha256=h.hexdigest(),run_bounds=sorted(run_bounds),
            graphs=counts,n_comparisons=len(results),native_saved_graph_topology_replay="PASS",
            verified_candidate_witnesses="PASS",
            oracle_status_counts=dict(sorted(Counter(row[k] for row in results for k in
                ("circular_oracle","open_oracle")).items())),
            representative_reports="Strict and first joint example per indel budget/run bound; all graphs in TSV.",
            physical_localisation="Not_assessed")
        (stage/"manifest.json").write_text(json.dumps(manifest,indent=2,allow_nan=False)+"\n")
        check(not out.exists(),"Output directory appeared during validation.")
        stage.rename(out)
    print("ALL SAVED REFERENCE-RUN VALIDATION CHECKS PASSED (see oracle and truncation status).",flush=True)
    print("Output:",out,flush=True)
    return manifest


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--bundle",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--run-bounds",type=int,nargs="+",default=[4,6,8])
    a=p.parse_args()
    validate(a.bundle,a.out,a.run_bounds)
