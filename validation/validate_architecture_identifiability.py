"""Audit saved joint-overlap circular candidate aliases without BAM or truth access."""
from __future__ import annotations

import argparse
import csv
from collections import Counter
import json
from pathlib import Path
import tempfile

from genomeloom.architecture_identifiability import circular_aliases, SCOPE
from genomeloom.independent_simulation import sha256, write_json
from genomeloom.reference_run_search import reconstruct_reference_runs, ReferenceRunLimits
from validation.run_independent_simulation import load, require
from validation.validate_joint_overlap_ports import equal


def independent_witness_audit(result, report):
    """Check all reported witnesses directly against the ordered fragment lists."""
    candidates = {c["id"]: c for c in report["circular_candidates"]}
    profiles = {p["candidate_id"]: p for p in result["profiles"]}
    require(len(profiles) == len(result["profiles"]) and set(profiles) == set(candidates),
            "Audit profile inventory differs.")
    seen = set()
    for r in result["relations"]:
        target = r["target_id"]
        parts = [(p["candidate_id"], p["coefficient"]) for p in r["components"]]
        require(target in candidates and len(parts) in (1,2) and
                len({c for c,_ in parts}) == len(parts) and
                all(c in candidates and c != target and type(k) is int and
                    1 <= k <= result["settings"]["coefficient_bound"] for c,k in parts),
                "Invalid witness components.")
        key = (target, tuple(sorted(parts)))
        require(key not in seen, "Duplicate witness.")
        seen.add(key)
        expected_kind = ("Two_component_sum" if len(parts)==2 else
                         "Equal_vector" if parts[0][1]==1 else "Integer_multiple")
        require(r["kind"] == expected_kind, "Witness kind differs.")
        lhs = candidates[target]["fragments"]
        # Expand the bounded components as lists rather than using vector columns.
        rhs = [f for c,k in parts for _ in range(k) for f in candidates[c]["fragments"]]
        for field in ("segment_id", "outgoing_junction"):
            require(Counter(f[field] for f in lhs) == Counter(f[field] for f in rhs),
                    "Exact fragment occurrence witness differs.")
        require(sum(f["length_bp"] for f in lhs) == sum(f["length_bp"] for f in rhs),
                "Witness traversal length differs.")
        if result["chain_comparison_status"] == "Compared_explored_candidates":
            left = set(candidates[target]["chain_compatibility"]["matched_chain_ids"])
            right = set().union(*(set(candidates[c]["chain_compatibility"]["matched_chain_ids"])
                                  for c,_ in parts))
            require(r["target_only_chain_ids"] == sorted(left-right) and
                    r["component_only_chain_ids"] == sorted(right-left) and
                    r["chain_status"] == ("Same_reported_chain_compatibility_union" if left==right
                                          else "Different_reported_chain_compatibility_union"),
                    "Chain union witness differs.")
        else:
            require(r["chain_status"] == result["chain_comparison_status"] and
                    r["target_only_chain_ids"] is None and r["component_only_chain_ids"] is None,
                    "Unassessed chain status differs.")
    require(len(seen) == result["n_relations"], "Witness summary differs.")


def write_tsv(path, rows, fields):
    with path.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def validate(source, out):
    source, out = Path(source).resolve(), Path(out).resolve()
    require(source.is_dir() and not out.exists() and source not in out.parents,
            "Choose an existing scenario root and a new output directory outside it.")
    folders = sorted(p for p in source.iterdir() if p.is_dir())
    require(bool(folders), "Missing sample folders.")
    summary, relations = [], []
    out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".identifiability_", dir=out.parent) as temp:
        stage = Path(temp)/"reports"
        stage.mkdir()
        for folder in folders:
            m = load(folder/"manifest.json")
            require(m["sample"] == folder.name and m["assembly"] == "Synthetic" and
                    m["schema_version"] == 1, "Saved development manifest identity differs.")
            scenarios = m["scenarios"]
            if m["status"] == "Not_searched_no_discovery_regions":
                require(not scenarios, "Unsearched sample contains scenarios.")
                summary.append(dict(sample=folder.name,scenario="no_discovery",budget=None,
                                    audit_status=m["status"]))
                print(folder.name,m["status"],flush=True)
                continue
            require(m["status"] == "Searched" and scenarios and
                    len({s["id"] for s in scenarios}) == len(scenarios), "Invalid scenario inventory.")
            # Detect missing declared scenarios instead of silently omitting them.
            for p in m["plans"]:
                require([s["id"] for s in scenarios if s["budget"] == p["budget"]] ==
                        p["planned_scenario_ids"], "Incomplete saved plan.")
                require(sha256(folder/f"audit_{p['budget']}.json") == p["audit_sha256"],
                        "Saved audit digest differs.")
            require([s["id"] for s in scenarios if s["budget"] is None] == ["coherent_20"] and
                    len(m["plans"]) == len(m["indel_budgets"]) and
                    {p["budget"] for p in m["plans"]} == set(m["indel_budgets"]) and
                    all(s["budget"] is None or s["budget"] in m["indel_budgets"] for s in scenarios),
                    "Missing baseline or budget.")
            sub = stage/folder.name
            sub.mkdir()
            for s in scenarios:
                sid=s["id"]
                require(isinstance(sid,str) and sid not in ("",".","..") and
                        Path(sid).name == sid, "Invalid scenario name.")
                common = dict(sample=folder.name,scenario=sid,budget=s["budget"])
                if s["status"] != "Searched":
                    require(s["status"] == "Failed", "Unknown scenario state.")
                    summary.append(dict(common,audit_status="Input_scenario_failed"))
                    continue
                path = folder/(sid+".json")
                require(sha256(path) == s["sha256"], "Saved scenario digest differs.")
                payload = load(path)
                ev, report = payload["evidence"], payload["report"]
                require(ev["graph"]["sample"] == folder.name and ev["graph"]["assembly"] == m["assembly"] and
                        report["limits"] == m["limits"], "Saved scenario identity differs.")
                replay = reconstruct_reference_runs(ev["graph"],ReferenceRunLimits(**report["limits"]),
                                                    regions=ev["regions"])
                require(equal(report,replay), "Saved search replay differs.")
                audit = circular_aliases(ev,report)
                independent_witness_audit(audit,report)
                audit.update(source_sha256=s["sha256"],scenario=sid,budget=s["budget"],
                             saved_search_replay="PASS",independent_witness_audit="PASS")
                write_json(sub/(sid+".json"),audit)
                rs = audit["relations"]
                row = dict(common,audit_status=audit["status"],
                           circular_search=audit["circular_search_status"],
                           candidates=audit["n_candidates"],distinct_vectors=audit["n_distinct_vectors"],
                           multi_transition_chains=audit["n_multi_transition_chains"],
                           relations=len(rs),
                           same_chain_union=sum(r["chain_status"]=="Same_reported_chain_compatibility_union" for r in rs),
                           different_chain_union=sum(r["chain_status"]=="Different_reported_chain_compatibility_union" for r in rs),
                           chains_unassessed=sum(r["chain_status"] not in (
                               "Same_reported_chain_compatibility_union","Different_reported_chain_compatibility_union") for r in rs))
                summary.append(row)
                for r in rs:
                    relations.append(dict(common,target_id=r["target_id"],kind=r["kind"],
                        components=json.dumps(r["components"],separators=(",",":")),
                        chain_status=r["chain_status"],
                        target_only_chain_ids=json.dumps(r["target_only_chain_ids"]),
                        component_only_chain_ids=json.dumps(r["component_only_chain_ids"])))
                print(f"{folder.name} | {sid} | {row['candidates']} circles | "
                      f"{row['relations']} aliases | {row['same_chain_union']} same chain union | "
                      f"{row['audit_status']} | replay and witnesses PASS",flush=True)
        write_tsv(stage/"summary.tsv",summary,(
            "sample","scenario","budget","audit_status","circular_search","candidates","distinct_vectors",
            "multi_transition_chains","relations","same_chain_union","different_chain_union","chains_unassessed"))
        write_tsv(stage/"relations.tsv",relations,(
            "sample","scenario","budget","target_id","kind","components","chain_status",
            "target_only_chain_ids","component_only_chain_ids"))
        write_json(stage/"manifest.json",dict(schema_version=1,scope=SCOPE,
            source_manifests={p.name:sha256(p/"manifest.json") for p in folders},
            n_summary_rows=len(summary),n_relations=len(relations),
            saved_search_replay="PASS_for_searched_inputs",
            independent_witness_audit="PASS_for_reported_witnesses",
            physical_localisation="Not_assessed"))
        require(not out.exists(),"Output directory appeared during audit.")
        stage.rename(out)
    print("SAVED ARCHITECTURE IDENTIFIABILITY AUDIT:",out)
    return summary


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--results",type=Path,required=True,help="Saved joint-overlap scenario root")
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    validate(a.results,a.out)
