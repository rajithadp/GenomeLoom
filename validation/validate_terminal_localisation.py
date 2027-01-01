"""Exact truth-free replay of the sealed RCV2 terminal proposal development panel."""
import argparse
from collections import Counter
import hashlib
import io
import json
from pathlib import Path
import zipfile

import numpy as np

from genomeloom.terminal_localisation import POLICIES, review_terminal_hypotheses


ARCHIVE = "GenomeLoom_rcv2_terminal_evidence_checkpoint.bundle"
AUDIT = "rcv2_terminal_boundary_maxima_audit_v1.json"
POLICY = "rcv2_terminal_localisation_policy_v1.json"
REFERENCE = "rcv2_terminal_localisation_hypotheses_v1.json"
FROZEN = {
    ARCHIVE: "42c814d40d90eece9d3c21b66e9672eb53e13433900dc24284792064b63e3d2c",
    AUDIT: "1a584e7fd396f97d100ce4595fab945273be8c4d65a4f76fc873d1762d53705c",
    POLICY: "2978d8ab0f9cdf1f7cc8ae04fed15f1f8994bf015504ba656f6a95c9a8fa60f0",
    REFERENCE: "c4305eb4dc64238ffb1282c549cd7fb76cc28fd3b4431e0e9fd9d69a2534b754",
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def verify_inputs(root):
    for name, expected in FROZEN.items():
        require(sha(root / name) == expected, f"Frozen checksum mismatch: {name}")
        print("VERIFIED:", name)


def accumulate(records):
    totals = {name: Counter() for name in POLICIES}
    for record in records:
        members = record["candidate_members"]
        for name in POLICIES:
            stats = totals[name]
            proposals = record["policies"][name]["coordinate_hypotheses"]
            stats["hypotheses"] += 1
            if proposals:
                stats["hypotheses_with_proposals"] += 1
                stats["coordinate_proposals"] += len(proposals)
                stats["candidate_membership_occurrences"] += len(members)
                stats["edge_proposals"] += sum(p["at_interval_edge"] for p in proposals)
                if len(proposals) > 1:
                    stats["tied_hypotheses"] += 1
            else:
                stats["abstained_hypotheses"] += 1
    return {name: dict(stats) for name, stats in totals.items()}


def replay(root):
    verify_inputs(root)
    expected = json.loads((root / REFERENCE).read_text())
    policy = json.loads((root / POLICY).read_text())
    audit = json.loads((root / AUDIT).read_text())
    require(all(x["evaluation_truth_accessed"] is False
                for x in (expected, policy, audit)), "Truth-free input required")
    require(expected["policy_sha256"] == FROZEN[POLICY], "Policy provenance mismatch")
    require(expected["source_archive_sha256"] == FROZEN[ARCHIVE],
            "Archive provenance mismatch")
    require(expected["source_audit_sha256"] == FROZEN[AUDIT],
            "Audit provenance mismatch")
    require(expected["source_script_sha256"] == policy["implementation_sha256"],
            "Development script provenance mismatch")
    require(expected["original_intervals_preserved"] is True
            and expected["candidate_geometry_modified"] is False
            and expected["graph_modified"] is False, "Unexpected source changes")
    old_maxima = {(r["sample_id"], r["hypothesis_id"]):
                  sorted(m["coordinate0"] for m in r["maxima"])
                  for r in audit["hypothesis_records"]}
    require(len(old_maxima) == 351, "Unexpected audit inventory")
    records, summaries = [], []
    with zipfile.ZipFile(root / ARCHIVE) as archive:
        manifest = json.loads(archive.read("checkpoint_manifest.json"))
        require(manifest["evaluation_truth_included"] is False,
                "Truth-free evidence required")
        require(manifest["completed_evidence_samples"] == 24,
                "Unexpected evidence sample count")
        files = {name: value["sha256"] if isinstance(value, dict) else value
                 for name, value in manifest["files"].items()}

        def read_verified(name):
            raw = archive.read(name)
            require(hashlib.sha256(raw).hexdigest() == files[name],
                    f"Archived member checksum mismatch: {name}")
            return raw

        plan = json.loads(read_verified("terminal_localisation_plan.json"))
        require(len(plan["samples"]) == 27, "Unexpected sample inventory")
        require(len({s["sample_id"] for s in plan["samples"]}) == 27,
                "Duplicate sample IDs")
        require(sum(s["open_candidates"] for s in plan["samples"]) == 4651,
                "Unexpected open candidate inventory")

        for sample in plan["samples"]:
            sid = sample["sample_id"]
            hypotheses = sample["terminal_hypotheses"]
            if not hypotheses:
                summaries.append({"sample_id": sid, "status": "No_terminal_hypotheses"})
                continue
            prefix = f"boundary_evidence/{sid}/"
            names = sorted(name for name in files
                           if name.startswith(prefix) and name.endswith("_boundary_grid.npz"))
            require(len(names) == sample["merged_scan_region_count"],
                    f"Unexpected grid count: {sid}")
            grids = []
            for name in names:
                with np.load(io.BytesIO(read_verified(name)), allow_pickle=False) as data:
                    grids.append({key: data[key].copy() for key in data.files})
            sample_records = review_terminal_hypotheses(sid, hypotheses, grids)
            for record in sample_records:
                maxima = sorted(p["coordinate0"] for p in
                                record["policies"]["depth_only"]["coordinate_hypotheses"])
                require(maxima == old_maxima[(sid, record["hypothesis_id"])],
                        f"Boundary maxima mismatch: {sid} {record['hypothesis_id']}")
            records.extend(sample_records)
            summaries.append({"sample_id": sid, "status": "Evidence_complete",
                              "policies": accumulate(sample_records)})
            print(sid, "| hypotheses:", len(sample_records), "| maxima replay: PASS")

    require(len(records) == 351, "Hypothesis inventory mismatch")
    require(sum(len(r["candidate_members"]) for r in records) == 18604,
            "Candidate membership inventory mismatch")
    require(len({(r["sample_id"], r["hypothesis_id"]) for r in records}) == 351,
            "Duplicate replay records")
    require(len(records) == len(expected["hypothesis_records"]),
            "Unexpected frozen record count")
    for actual, previous in zip(records, expected["hypothesis_records"]):
        require(actual == previous,
                f"Exact proposal record mismatch: {actual['sample_id']} {actual['hypothesis_id']}")
    overall = accumulate(records)
    require(summaries == expected["sample_summaries"], "Sample summary mismatch")
    require(overall == expected["overall"], "Overall summary mismatch")
    return {
        "validation_status": "Posthoc_RCV2_development_regression",
        "source_sha256": FROZEN,
        "module_sha256": sha(Path(__file__).resolve().parents[1] /
                             "genomeloom" / "terminal_localisation.py"),
        "samples": len(summaries),
        "evidence_samples": sum(s["status"] == "Evidence_complete" for s in summaries),
        "open_candidates_in_source_plan": 4651,
        "terminal_hypotheses_preserved": len(records),
        "candidate_membership_occurrences_preserved": sum(
            len(r["candidate_members"]) for r in records),
        "exact_proposal_record_reproduction": True,
        "exact_sample_and_overall_summary_reproduction": True,
        "evaluation_truth_accessed": False,
        "physical_terminal_coordinates_selected": False,
        "candidate_geometry_modified": False,
        "graph_modified": False,
        "original_intervals_preserved": True,
        "overall": overall,
        "sample_summaries": summaries,
        "hypothesis_records": records,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", required=True, type=Path,
                        help="Directory holding the four frozen development inputs")
    parser.add_argument("--out", required=True, type=Path,
                        help="A new regression report path")
    args = parser.parse_args()
    require(not args.out.exists(), "Choose a new output file")
    result = replay(args.root)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("x") as f:
        json.dump(result, f, indent=2, allow_nan=False)
        f.write("\n")
    print("\n===== EXACT TERMINAL LOCALISATION REPLAY =====")
    for key in ("samples", "evidence_samples", "open_candidates_in_source_plan",
                "terminal_hypotheses_preserved", "candidate_membership_occurrences_preserved"):
        print(key, ":", result[key])
    print(json.dumps(result["overall"], indent=2))
    print("ALL PROPOSAL RECORDS AND SUMMARIES: EXACT MATCH")
    print("GROUND TRUTH ACCESSED: NO")
    print("SOURCE CANDIDATE GEOMETRY CHANGED: NO")
    print("Saved:", args.out)
    print("SHA256:", sha(args.out))
    print("FULL TERMINAL LOCALISATION DEVELOPMENT REPLAY: PASS")


if __name__ == "__main__":
    main()
