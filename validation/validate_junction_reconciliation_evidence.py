"""Reproduce the geometry plan on real AA–CoRAL snapshots and inspect invented BAMs.

No download or real BAM association is attempted; synthetic evidence is never
attached to the real reports. The small BAMs are generated in a temp directory.
"""
from __future__ import annotations

import argparse
from collections import Counter
import csv
from dataclasses import replace
import json
from pathlib import Path
import tempfile

from genomeloom.amplicon_matching import PROVENANCE
from genomeloom.junction_disagreement import build_junction_disagreement
from genomeloom.junction_evidence import Endpoint, Settings, scan_bam
from genomeloom.junction_reconciliation_evidence import (
    DatasetDeclaration, build_junction_query_plan, inspect_junction_datasets,
)
from genomeloom.unified_architecture import build_cycles_inventory
from validation.validate_junction_uncertainty import _read_snapshot, _groups, require


def fixture_graph():
    # A repeats the exact cyclic join twice; B reports it once plus a nearby
    # shifted hypothesis and a third no-coverage region.
    def make(caller, intervals, tokens):
        text = "".join(f"Segment {i} chr8 {lo} {hi}\n"
                       for i, (lo, hi) in enumerate(intervals, 1))
        text += "".join(f"Cycle={i};Copy_count=1;Segments={seq}\n"
                        for i, seq in enumerate(tokens, 1))
        return build_cycles_inventory(text.encode(), caller=caller, assembly="Synthetic",
                                      sample="Invented", origin="1-based inclusive",
                                      origin_status="User-attested origin",
                                      evidence_note="Invented 1-based inclusive coordinates")
    a = make("AmpliconArchitect", [(1001, 3100)], ["1+,1+"])
    b = make("CoRAL", [(1001, 3100), (1002, 3101), (8001, 9000)],
             ["1+", "2+", "3+"])
    return build_junction_disagreement([a], [b], specimen_pairing=PROVENANCE[0], acknowledged=True)


def make_bam(directory, name, shift):
    """Two genuine alignment records for one invented read (same key in both BAMs)."""
    import pysam
    raw = directory / (name + "_unsorted.bam")
    path = directory / (name + ".bam")
    header = {"HD": {"VN": "1.6"}, "SQ": [{"SN": "chr8", "LN": 10000}],
              "RG": [{"ID": "rg", "SM": "Invented"}]}
    with pysam.AlignmentFile(str(raw), "wb", header=header) as out:
        for start0, cigar, flag, sa in (
                (3000+shift, "100M100S", 0, f"chr8,{1001+shift},+,100S100M,60,0;"),
                (1000+shift, "100H100M", 2048, f"chr8,{3001+shift},+,100M100S,60,0;")):
            r = pysam.AlignedSegment(out.header)
            r.query_name = "same_name_in_separate_BAMs"
            r.reference_id = 0
            r.reference_start = start0
            r.cigarstring = cigar
            r.flag = flag
            r.mapping_quality = 60
            r.query_sequence = "A" * r.infer_query_length()
            r.set_tag("RG", "rg")
            r.set_tag("SA", sa)
            out.write(r)
    pysam.sort("-o", str(path), str(raw))
    pysam.index(str(path))
    return path


def geometry_oracle(graph, plan):
    nodes = {n["node_id"]: n for n in graph["nodes"]}
    scans = {s["scan_id"]: s for s in plan["scans"]}
    observed = Counter()
    for r in plan["side_junctions"]:
        observed[(r["edge_id"], r["side"])] += r["n_occurrences"]
    for e in graph["edges"]:
        ends = []
        for field in ("node_A", "node_B"):
            n = nodes[e[field]]
            # Independent coordinate replay via the retained adjacent base.
            base0 = n["boundary0"] if n["retained_side"] == "R" else n["boundary0"] - 1
            end = "L" if n["retained_side"] == "R" else "R"
            ends.append((n["chrom"], base0 + 1, end))
        eligible = all(x[1] > 0 for x in ends) and ends[0] != ends[1]
        scan = scans.get(e["edge_id"])
        require((scan is not None) == eligible, "Exact graph key eligibility")
        if scan:
            actual = sorted((scan[k]["chrom"], scan[k]["pos1"], scan[k]["side"])
                            for k in ("endpoint_A", "endpoint_B"))
            require(actual == sorted(ends), "Independent retained-base/end coordinate replay")
        for side in ("A", "B"):
            require(observed[e["edge_id"], side] == e[side+"_occurrences"],
                    "Source-side junction incidence retained")
    require(plan["summary"]["n_exact_graph_keys"] == len(graph["edges"]), "Exact edge inventory")
    require(len(scans) == len(plan["scans"]), "Unique scan IDs")
    require(json.loads(json.dumps(plan, allow_nan=False)) == plan, "Query plan JSON roundtrip")


def synthetic_replay(directory):
    graph = fixture_graph()
    paths = {"A": make_bam(directory, "invented_A", 0),
             "B": make_bam(directory, "invented_B", 1)}
    declarations = [DatasetDeclaration(s, s, "Invented", "Synthetic",
                                       "Invented dataset; no biological provenance", include_other_side=True)
                    for s in ("A", "B")]
    settings = Settings(window=50, tolerance=0, min_aligned_bases=50,
                        max_query_gap=10, max_query_overlap=10)
    reports = []
    for tolerance in (0, 1):
        chosen = replace(settings, tolerance=tolerance)
        report = inspect_junction_datasets(graph, declarations, paths, proximity_bp=1,
                                           settings=chosen, acknowledged=True)
        for dataset in report["dataset_reports"]:
            label = dataset["declaration"]["dataset_id"]
            expect = {1001: int(label == "A" or tolerance == 1),
                      1002: int(label == "B" or tolerance == 1), 8001: 0}
            require(len(dataset["scans"]) == 3, "Three exact geometries per dataset")
            for s in dataset["scans"]:
                a, b = Endpoint(**s["endpoint_A"]), Endpoint(**s["endpoint_B"])
                manual = scan_bam(paths[label], a, b, chosen)
                require(s["result"] == manual, "Complete direct scanner replay")
                require(s["n_candidate_read_keys"] == expect[a.pos1] and
                        s["n_partner_geometry_observed"] == expect[a.pos1],
                        "Known invented direct and partner counts")
                if a.pos1 == 8001:
                    require(s["coverage_status"] == "At_least_one_window_no_mapped_records",
                            "Empty coverage separate from candidate count")
            pairs = {r["relationship"]: r for r in dataset["candidate_queries"]}
            exact, near = pairs["Exact oriented"], pairs["Near oriented"]
            require(exact["A_scan_id"] == exact["B_scan_id"]
                    and exact["overlap_status"] == "Same_exact_scan",
                    "Shared exact query deduplicated within each dataset")
            require(near["A_scan_id"] != near["B_scan_id"] and
                    near["n_read_keys_in_both_queries"] == tolerance,
                    "Nearby queries kept separate; same-BAM read-key overlap")
            require(dataset["totals"]["n_unique_candidate_keys_across_completed_scans"] == 1,
                    "Read names deduplicated within each dataset only")
        require(json.loads(json.dumps(report, allow_nan=False)) == report, "Evidence JSON roundtrip")
        reports.append(report)
    # Own-side-only queries must not implicitly populate the other side.
    own = inspect_junction_datasets(graph, [replace(declarations[0],include_other_side=False)],
                                    {"A": paths["A"]}, proximity_bp=1, settings=settings,
                                    acknowledged=True)
    require(len(own["dataset_reports"][0]["scans"]) == 1, "Own-side query scope")
    require(all(r["scan_id"] is None and r["n_candidate_read_keys"] is None
                for r in own["dataset_reports"][0]["side_junctions"] if r["side"] == "B"),
            "Other-side evidence unrequested, including exact common coordinates")
    return dict(invented=True, tolerance_replays=reports, own_side_only=own)


def run(root, out, *, proximity_bp, confirmed):
    require(confirmed, "Acknowledge exploratory geometry and invented BAM replay only")
    plans = []
    rows = []
    groups_by_origin = []
    for origin in (0, 1):
        snapshot, digest = _read_snapshot(root / f"junction_disagreement_origin{origin}.json")
        require(snapshot["origin_scenario"] == origin, "Source origin scenario")
        groups = _groups(snapshot)
        groups_by_origin.append(set(groups))
        for key, group in sorted(groups.items()):
            g = group["junction_graph"]
            entry = dict(origin_scenario=origin, group_id=group["overlap_group"]["group_id"],
                         A_graphs=list(key[0]), B_graphs=list(key[1]), source_snapshot_sha256=digest)
            plan = build_junction_query_plan(g, proximity_bp=proximity_bp) if g is not None else None
            if plan is not None:
                geometry_oracle(g, plan)
            plans.append(dict(**entry, plan=plan, BAM_assessment="Not_requested"))
            rows.append(dict(origin_scenario=origin, group_id=entry["group_id"],
                             n_exact_graph_keys=plan["summary"]["n_exact_graph_keys"] if plan else None,
                             n_eligible_unique_queries=plan["summary"]["n_eligible_unique_queries"] if plan else None,
                             n_side_junction_keys=plan["summary"]["n_side_junction_keys"] if plan else None,
                             BAM_assessment="Not_requested" if plan else "Unmatched group"))
    require(groups_by_origin[0] == groups_by_origin[1], "Both original overlap group inventories")
    print("Real AA–CoRAL geometry plans, exact endpoint conversion and native incidence — PASS")
    print("No real-specimen BAM evidence requested or attached")
    with tempfile.TemporaryDirectory(prefix="genomeloom_invented_bams_") as tmp:
        synthetic = synthetic_replay(Path(tmp))
    print("Invented indexed-BAM direct scanner replay, separate dataset counts — PASS")
    print("Exact scan reuse, near-query read overlap and unrequested status — PASS")
    print("JSON roundtrips — PASS")
    out.mkdir(parents=True, exist_ok=True)
    (out/"junction_query_plans.json").write_text(json.dumps(plans, indent=2, allow_nan=False)+"\n")
    (out/"invented_dataset_evidence.json").write_text(json.dumps(synthetic, indent=2, allow_nan=False)+"\n")
    with (out/"query_plan_summary.tsv").open("w", newline="") as handle:
        writer=csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    print(f"Real overlap groups across scenarios: {len(rows)} (no real BAM scans)")
    print(f"Output: {out}")
    print("ALL JUNCTION EVIDENCE RECONCILIATION REPLAY CHECKS PASSED")
    print("Scope: real reported geometry plus invented independent BAMs; no biological validation.")


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--proximity-bp", required=True, type=int)
    parser.add_argument("--confirm-exploratory", action="store_true")
    args=parser.parse_args()
    run(args.root, args.out, proximity_bp=args.proximity_bp, confirmed=args.confirm_exploratory)
