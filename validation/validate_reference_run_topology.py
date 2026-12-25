"""Audit full-lap embeddings on saved ambiguity graphs and reference-run replays.

Independent rotation-pattern lookup and variant-count audit. No BAM/FASTA,
graph edits, dosage or physical topology classification.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import io
import json
from pathlib import Path
import re
import tempfile
import zipfile

from genomeloom.reference_run_search import ReferenceRunLimits
from genomeloom.reference_run_topology import (
    reconstruct_and_compare_reference_runs, SCOPE,
)
from genomeloom.ambiguity_graph import graph_variant_inventory
from validation.validate_reference_run_search import (
    SAMPLES, MAX_ARCHIVE_BYTES, _read, _json, _verify_saved, _verify_chains,
)
from validation.validate_evidence_recovery import check
from validation.validate_targeted_link_audit import write_tsv

ORACLE_WORK = 20_000_000


def _raw(c):
    return tuple(tuple(t) for t in c["canonical_tokens"])


def lap_oracle(report, max_work=ORACLE_WORK):
    """Match every rotation in both directions using exact token patterns.

    No production canonicalisation or repeated-state window generator.
    Include the closing edge; verify the next atom is the start state.
    """
    circles = report["circular_candidates"]
    opens = report["open_candidates"]
    work = 2*sum(len(_raw(c))**2 for c in circles)
    if work > max_work:
        return None
    patterns = defaultdict(dict)
    for c in circles:
        t = _raw(c)
        rev = tuple((t[i][0], "-" if t[i][1]=="+" else "+", t[i-1][2])
                    for i in reversed(range(len(t))))
        for seq in (t, rev):
            for i in range(len(seq)):
                rot = seq[i:]+seq[:i]
                key = (rot[0],len(rot))
                old = patterns[key].setdefault(rot,c["id"])
                check(old==c["id"],"Two different circles share an exact rotation.")
    lengths = defaultdict(set)
    for first,n in patterns:
        lengths[first].add(n)
    pairs = {}
    for p in opens:
        t = _raw(p)
        for i,first in enumerate(t):
            for n in lengths[first]:
                if i+n>=len(t):
                    continue
                work += n
                if work > max_work:
                    return None
                cid = patterns[first,n].get(t[i:i+n])
                if cid is None or t[i+n][:2]!=first[:2]:
                    continue
                pair=(cid,p["id"])
                a=p["fragments"][i]["path_start0"]
                b=p["fragments"][i+n]["path_start0"]
                witness=dict(start_atom_occurrence=i+1,return_atom_occurrence=i+n+1,
                    open_path_start0=a,open_path_end0=b,
                    returned_segment_id=first[0],returned_orientation=first[1])
                if pair not in pairs:
                    pairs[pair]=[0,witness]
                pairs[pair][0]+=1
    return pairs


def audit_comparison(report, result, max_work=ORACLE_WORK):
    """Independently verify all assessed pair lists, bounds and witness counts."""
    oracle=lap_oracle(report,max_work)
    circles={c["id"]:c for c in report["circular_candidates"]}
    opens={p["id"]:p for p in report["open_candidates"]}
    rows={r["circular_id"]:r for r in result["circular_comparison"]}
    orows={r["open_id"]:r for r in result["open_comparison"]}
    check(set(rows)==set(circles) and set(orows)==set(opens),"Comparison inventory differs.")
    pairs=result["full_lap_pairs"]
    if pairs is None:
        check(result["n_full_lap_pairs"] is None and
              all(r["full_lap_open_ids"] is None for r in rows.values()) and
              all(r["embedded_circular_ids"] is None for r in orows.values()),
              "Unassessed lap result contains partial matches.")
        lap_status="Not_assessed_comparison_work_limit"
    elif oracle is None:
        lap_status="Not_assessed_oracle_work_limit"
    else:
        got={(r["circular_id"],r["open_id"]):[r["n_full_lap_windows"],r["first_window"]]
             for r in pairs}
        check(got==oracle and len(got)==len(pairs)==result["n_full_lap_pairs"],
              "Full-lap pair or witness inventory differs from rotation oracle.")
        check(sum(v[0] for v in oracle.values())==result["n_full_lap_windows"],"Window total differs.")
        for cid,row in rows.items():
            check(sorted(p for c,p in oracle if c==cid)==row["full_lap_open_ids"],"Circle lap list differs.")
        for pid,row in orows.items():
            check(sorted(c for c,p in oracle if p==pid)==row["embedded_circular_ids"],"Open lap list differs.")
        check(sum(bool(r["full_lap_open_ids"]) for r in rows.values())==result["n_circles_with_full_lap"]
              and sum(bool(r["embedded_circular_ids"]) for r in orows.values())==result["n_opens_with_full_lap"],
              "Full-lap candidate totals differ.")
        lap_status="PASS"
    variants={j["id"] for j in report["source_graph"]["junctions"] if j["kind"]=="variant"}
    def counts(c):
        return Counter(t[2] for t in _raw(c) if t[2] in variants)
    cc={c:counts(r) for c,r in circles.items()}
    oc={p:counts(r) for p,r in opens.items()}
    if result["variant_comparison"]["status"]!="Compared_explored_candidates":
        check(all(r["all_variant_types_open_ids"] is None and r["all_variant_multiplicities_open_ids"] is None
                  for r in rows.values()),"Unassessed variant results contain partial lists.")
        variant_status="Not_assessed_comparison_work_limit"
    elif len(opens)*sum(len(v) for v in cc.values())*2>max_work:
        variant_status="Not_assessed_oracle_work_limit"
    else:
        for cid,row in rows.items():
            v=cc[cid]
            types=sorted(p for p,w in oc.items() if set(v)<=set(w))
            mult=sorted(p for p,w in oc.items() if not (v-w))
            check(row["all_variant_types_open_ids"]==types and row["all_variant_multiplicities_open_ids"]==mult,
                  "Variant coverage differs from independent token counts.")
        variant_status="PASS"
    chain_status=_verify_chains(report)
    check(result["chain_comparison"]["status"]==report["chain_comparison"]["status"],
          "Chain comparison status differs.")
    by_c=defaultdict(set);by_p=defaultdict(set)
    for a,b in zip(report["chain_comparison"]["assignments"],result["chain_comparison"]["assignments"],strict=True):
        check(all(a[k]==b[k] for k in ("chain_id","circular_ids","open_ids")),"Chain assignment differs.")
        for c in a["circular_ids"] or []: by_c[c].add(a["chain_id"])
        for p in a["open_ids"] or []: by_p[p].add(a["chain_id"])
    if pairs is not None:
        for pair in pairs:
            a,b=by_c[pair["circular_id"]],by_p[pair["open_id"]]
            expected=(len(a&b),len(a-b),len(b-a)) if chain_status=="PASS" else (None,None,None)
            check(tuple(pair[k] for k in ("n_shared_matched_chains","n_circle_only_matched_chains",
                                         "n_open_only_matched_chains"))==expected,"Pair chain totals differ.")
    limits=report["limits"]
    for cid,row in rows.items():
        t=_raw(circles[cid]); n=sum(cc[cid].values())+1
        repeat=Counter(x[0] for x in t)
        reasons=[]
        if n>limits["max_reference_runs"]: reasons.append("Reference_run_limit")
        if min(repeat.values())>=limits["max_segment_occurrences"]: reasons.append("Atom_multiplicity_limit")
        check(row["minimum_open_reference_runs_for_full_lap"]==n and
              row["minimum_open_atom_occurrences_for_full_lap"]==len(t)+1 and
              row["full_lap_exclusion_reasons"]==reasons and
              not (reasons and row["full_lap_open_ids"]),"Necessary full-lap bounds differ.")
        expected=None
        if chain_status=="PASS" and row["full_lap_open_ids"] is not None and by_c[cid]:
            expected=[p for p in row["full_lap_open_ids"] if by_c[cid]<=by_p[p]]
        check(row["full_lap_open_ids_covering_all_circle_matched_chains"]==expected,
              "Pair all-chain compatibility differs.")
    return dict(lap_oracle=lap_status,variant_oracle=variant_status,chain_oracle=chain_status)


def _sha(path):
    h=hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda:f.read(1024**2),b""): h.update(chunk)
    return h.hexdigest()


def _local_json(p):
    check(p.stat().st_size<=64*1024**2,"Oversized saved JSON.")
    return json.loads(p.read_text())


def _verify_previous(new, row, r, t):
    for circular,saved in ((True,r["candidates"]),(False,t["open_candidates"])):
        label="circular" if circular else "open"
        s=new[label+"_search"]
        expected={f"native_{label}_candidates":len(saved),
            f"run_{label}_candidates":len(new[label+"_candidates"]),
            f"{label}_search":s["status"],f"{label}_stop_reason":s["stop_reason"] or "",
            f"{label}_completed_run_bound":s["completed_reference_run_bound"],
            f"{label}_raw_edge_expansions":s["expansions"]}
        check(all(str(v)==row[k] for k,v in expected.items()),"Previous reference-run summary differs.")
    check(new["source_graph"]==r["source_graph"] and
          new["graph_sha256"]==r["graph_sha256"]==row["graph_sha256"] and
          _verify_chains(new)==row["chain_comparison_check"],"Previous graph or chain replay differs.")


def validate(bundle,reference_run_dir,out,run_bounds=(4,6,8), *, on_comparison=None):
    bundle,prior,out=map(Path,(bundle,reference_run_dir,out))
    check(not out.exists(),"Choose a new output directory.")
    check(bundle.stat().st_size<=MAX_ARCHIVE_BYTES,"Input archive exceeds bound.")
    pm=_local_json(prior/"manifest.json")
    archive_sha=_sha(bundle)
    check(pm["input_archive_sha256"]==archive_sha and
          pm["native_saved_graph_topology_replay"]==pm["verified_candidate_witnesses"]=="PASS",
          "Previous reference-run validation archive or status differs.")
    bounds=sorted(run_bounds)
    check(1<=len(bounds)<=4 and len(set(bounds))==len(bounds) and
          set(bounds)<=set(pm["run_bounds"]) and all(type(n) is int and 1<=n<=32 for n in bounds),
          "Requested run bounds must exist in the previous validation.")
    check((prior/"summary.tsv").stat().st_size<=16*1024**2,"Previous summary too large.")
    with (prior/"summary.tsv").open() as f:
        old=list(csv.DictReader(f,delimiter="\t"))
    def key(r): return (r["sample"],r["scenario_id"],r["indel_budget_bp"],int(r["max_reference_runs"]))
    old_index={key(r):r for r in old}
    check(len(old)==len(old_index)==pm["n_comparisons"],"Previous comparison inventory differs.")
    seen=set();summary=[];circle_rows=[];witnesses=[];counts={}
    out.parent.mkdir(parents=True,exist_ok=True)
    with zipfile.ZipFile(bundle) as z, tempfile.TemporaryDirectory(prefix=".run_topology_",dir=out.parent) as tmp:
        check(len(z.infolist())<=4096 and len(z.namelist())==len(set(z.namelist())) and
              sum(i.file_size for i in z.infolist())<=512*1024**2,"Invalid archive inventory.")
        stage=Path(tmp)/"reports";stage.mkdir()
        for sample in SAMPLES:
            m=_json(z,f"{sample}/manifest.json")
            check(m["sample"]==sample and m["strict_overlap_terminal_indel_replay"]=="PASS","Unexpected manifest.")
            strict=_json(z,f"{sample}/strict_reconstruction.json")
            st=_json(z,f"{sample}/strict_topology.json")
            _verify_saved(strict,st,m)
            check(strict["graph_sha256"]==m["source_graph_sha256"],"Strict digest differs.")
            original=graph_variant_inventory(strict["bam_evidence"])
            inventory=list(csv.DictReader(io.StringIO(_read(z,f"{sample}/scenarios.tsv").decode()),delimiter="\t"))
            check(len(inventory)==m["n_total_scenarios"]<=512,"Invalid scenario inventory.")
            scenario_keys=set();representative=set()
            sources=[("strict",None,"strict",strict,st)]
            for row in inventory:
                sid=row["scenario_id"]; b=int(row["max_indel_bp_per_anchor"])
                check(re.fullmatch(r"A\d{3}",sid) and b in (0,1,2,3) and (b,sid) not in scenario_keys
                      and row["sample"]==sample,"Invalid scenario identity.")
                scenario_keys.add((b,sid)); prefix=f"{sample}/indel_{b}bp/{sid}/"
                sel=_json(z,prefix+"selection.json")
                r=_json(z,prefix+"reconstruction.json");t=_json(z,prefix+"topology.json")
                _verify_saved(r,t,m)
                check(all(str(sel["summary"][k])==v for k,v in row.items()),"Scenario summary differs.")
                after=graph_variant_inventory(r["bam_evidence"])
                new_pairs={tuple(sorted(tuple(x) for x in p["pair"])) for p in sel["selected_pairs"]}
                check(set(after)==set(original)|new_pairs and all(
                    after[k]["n_original_strict_read_keys"]==original[k]["n_distinct_read_keys"]
                    for k in original) and all(after[k]["n_distinct_read_keys"]==original[k]["n_distinct_read_keys"]
                    for k in original if k not in new_pairs) and len(new_pairs)==len(sel["selected_pairs"]) and all(
                    after[tuple(sorted(tuple(x) for x in p["pair"]))]["n_distinct_read_keys"]==p["union_read_keys"]
                    for p in sel["selected_pairs"]) and r["bam_evidence"]["regions"]==strict["bam_evidence"]["regions"],
                    "Original strict support, selected support or regions differ.")
                sources.append((sid,b,row["design"],r,t))
            counts[sample]=len(sources)
            check(counts[sample]==pm["graphs"][sample],"Prior graph count differs.")
            for sid,b,design,r,t in sources:
                for n in bounds:
                    k=(sample,sid,"" if b is None else str(b),n);seen.add(k)
                    prev=old_index[k]
                    check(prev["design"]==design,"Prior scenario design differs.")
                    native=m["limits"]
                    limits=ReferenceRunLimits(n,native["max_segment_occurrences"],native["max_candidates"],native["max_expansions"])
                    new,comparison=reconstruct_and_compare_reference_runs(r["source_graph"],limits,
                        regions=r["bam_evidence"]["regions"])
                    _verify_previous(new,prev,r,t)
                    audit=audit_comparison(new,comparison)
                    ident=dict(sample=sample,scenario_id=sid,indel_budget_bp=b,design=design,max_reference_runs=n)
                    sr=dict(**ident,graph_sha256=new["graph_sha256"],
                        circular_search=new["circular_search"]["status"],open_search=new["open_search"]["status"],
                        **{k:comparison[k] for k in ("n_circular_candidates","n_open_candidates",
                            "n_full_lap_pairs","n_full_lap_windows","n_circles_with_full_lap","n_opens_with_full_lap")},
                        lap_comparison=comparison["lap_comparison"]["status"],
                        variant_comparison=comparison["variant_comparison"]["status"],
                        circle_lap_statuses=dict(Counter(x["full_lap_status"] for x in comparison["circular_comparison"])),
                        **audit)
                    summary.append(sr)
                    if on_comparison is not None:
                        on_comparison(ident,new,comparison,r["bam_evidence"])
                    circle_rows.extend(dict(**ident,**x) for x in comparison["circular_comparison"])
                    witnesses.extend(dict(**ident,**x) for x in comparison["full_lap_pairs"] or [])
                    rep=(b,n)
                    if sid=="strict" or (design.startswith("joint") and rep not in representative):
                        representative.add(rep)
                        sub=Path(sample)/("strict" if b is None else f"indel_{b}bp")/sid
                        check(_local_json(prior/sub/f"run_{n}.json")==new,"Representative source report differs.")
                        folder=stage/sub;folder.mkdir(parents=True,exist_ok=True)
                        (folder/f"comparison_{n}.json").write_text(json.dumps(comparison,indent=2,allow_nan=False)+"\n")
                    print(f"{sample} {sid} | {n} runs | {sr['n_circles_with_full_lap']}/{sr['n_circular_candidates']} "
                          f"embedded circles | {sr['n_full_lap_pairs']} pairs | "
                          f"lap oracle {audit['lap_oracle']} | {sr['open_search']}",flush=True)
        check(seen=={k for k in old_index if k[-1] in bounds},"Prior scenario/bound coverage differs.")
        write_tsv(stage/"summary.tsv",summary,[])
        write_tsv(stage/"circular_comparison.tsv",circle_rows,["sample","circular_id","full_lap_status"])
        write_tsv(stage/"full_lap_pairs.tsv",witnesses,["sample","circular_id","open_id","n_full_lap_windows"])
        result=dict(scope=SCOPE,input_archive_sha256=archive_sha,
            prior_manifest_sha256=_sha(prior/"manifest.json"),prior_summary_sha256=_sha(prior/"summary.tsv"),
            graphs=counts,run_bounds=bounds,n_comparisons=len(summary),
            saved_graph_and_prior_reference_run_replay="PASS",
            oracle_status_counts={k:dict(Counter(r[k] for r in summary)) for k in
                                  ("lap_oracle","variant_oracle","chain_oracle")},
            complete_both_searches=sum(r["circular_search"]==r["open_search"]=="Complete_within_declared_bounds" for r in summary),
            physical_localisation="Not_assessed")
        (stage/"manifest.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
        check(not out.exists(),"Output directory appeared during validation.")
        stage.rename(out)
    print("ALL SAVED REFERENCE-RUN TOPOLOGY CHECKS PASSED (see oracle and truncation status).",flush=True)
    print("Output:",out,flush=True)
    return result


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--bundle",type=Path,required=True)
    p.add_argument("--reference-run-dir",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--run-bounds",type=int,nargs="+",default=[4,6,8])
    a=p.parse_args()
    validate(a.bundle,a.reference_run_dir,a.out,a.run_bounds)
