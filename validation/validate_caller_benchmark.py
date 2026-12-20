"""Compare saved independent GenomeLoom candidates with one declared AA amplicon.

Offline only: replay saved depth and graph search, not BAM or biological truth.
"""
from __future__ import annotations

import argparse
import csv
from dataclasses import replace
import hashlib
import json
from pathlib import Path
import zipfile

from genomeloom.amplicons import parse_cycles
from genomeloom.breakpoint_graph import parse_graph
from genomeloom.graph_consistency import GraphIndex, audit_path
from genomeloom.automatic_discovery import discovery_from_depths
from genomeloom.bam_reconstruction import EvidenceSettings, Region, validate_regions, reconstruct_regional_evidence
from genomeloom.reconstruction_engine import SearchLimits
from genomeloom.caller_benchmark import build_benchmark
from validation.validate_breakpoint_clustering import exact_inventory
from validation.validate_evidence_recovery import check, load_report, report_equal

TOLERANCES = (0, 2, 5, 10, 20)
MAX_MEMBER = 16 * 1024**2
MAX_ARCHIVE = 64 * 1024**2


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def archive_digest(path):
    check(path.stat().st_size <= MAX_ARCHIVE, "Archive exceeds size bound.")
    return sha(path.read_bytes())


def load_aa(path, cycles_member, graph_member):
    with zipfile.ZipFile(path) as z:
        infos = z.infolist()
        names = [i.filename for i in infos]
        check(len(names) <= 1000 and len(set(names)) == len(names)
              and sum(i.file_size for i in infos) <= MAX_ARCHIVE
              and all(i.file_size <= MAX_MEMBER for i in infos), "Invalid AA archive inventory.")
        manifest = json.loads(z.read("manifest.json"))
        entries = {m["file"]: m for m in manifest}
        check(len(entries) == len(manifest) and set(entries) == set(names)-{"manifest.json"},
              "AA manifest does not describe every member exactly once.")
        check(cycles_member.endswith("_cycles.txt") and
              graph_member == cycles_member.removesuffix("_cycles.txt") + "_graph.txt"
              and cycles_member in entries and graph_member in entries,
              "Select an exact paired cycles/graph member prefix.")
        selected = {}
        for name, row in entries.items():
            raw = z.read(name)
            check(len(raw) == row["bytes"] and sha(raw) == row["sha256"],
                  "AA manifest checksum or size mismatch: " + name)
            if name in (cycles_member, graph_member):
                selected[name] = raw.decode("utf-8")
    return selected[cycles_member], selected[graph_member], {
        "selected_members": [entries[cycles_member], entries[graph_member]],
        "ignored_members": sorted(set(entries)-{cycles_member, graph_member})}


def source_identity(source):
    return (source["bam_header_sha256"], source["input_stamps"]["bam"]["bytes"],
            source["input_stamps"]["bai"]["bytes"])


def validate_reports(breakpoint_bundle, discovery_bundle, assembly):
    reports = {t: load_report(breakpoint_bundle, f"report_{t}bp.json") for t in TOLERANCES}
    baseline = reports[0]
    ev0 = baseline["bam_evidence"]
    settings = EvidenceSettings(**ev0["settings"])
    check(settings.breakpoint_tolerance_bp == 0, "Original exact report required.")
    limits = SearchLimits(**baseline["limits"])
    sample = baseline["source_graph"]["sample"]
    check(baseline["source_graph"]["assembly"] == assembly, "Declared assemblies differ.")
    regions = validate_regions([Region(**r) for r in ev0["regions"]])
    original = exact_inventory(ev0)
    for t, report in reports.items():
        ev = report["bam_evidence"]
        current = replace(settings, breakpoint_tolerance_bp=t)
        current.validate()
        check(EvidenceSettings(**ev["settings"]) == current and report["limits"] == baseline["limits"]
              and ev["regions"] == ev0["regions"] and ev["source"] == ev0["source"]
              and report["source_graph"]["sample"] == sample and report["source_graph"]["assembly"] == assembly
              and ev["graph"] == report["source_graph"]
              and report["comparison_provenance"]["exact_graph_sha256"] == baseline["graph_sha256"],
              "Scenario inputs, source, settings, or exact graph provenance differ.")
        report_equal(reconstruct_regional_evidence(ev, limits), report)
        if t:
            clusters = ev["breakpoint_clustering"]["clusters"]
            members = [m for c in clusters for m in c["members"]]
            inventory = {tuple(sorted((tuple(m["boundary_a"]), tuple(m["boundary_b"])))): m["n_distinct_read_keys"]
                         for m in members}
            check(len(members) == len(inventory) and inventory == original,
                  "Cluster exact member inventory differs.")
            for c in clusters:
                support = [m["n_distinct_read_keys"] for m in c["members"]]
                check(max(c["endpoint_spans_bp"]) <= t and
                      max(support) <= c["n_distinct_read_keys"] <= sum(support) and
                      c["accepted"] == (c["n_distinct_read_keys"] >= current.min_variant_read_keys),
                      "Cluster span or support threshold differs.")
            grouped = {tuple(sorted((tuple(c["boundary_a"]), tuple(c["boundary_b"])))): c["n_distinct_read_keys"]
                       for c in clusters}
            accepted_pairs = {tuple(sorted((tuple(j["boundary_a"]), tuple(j["boundary_b"]))))
                              for j in ev["junction_evidence"] if j["kind"] == "variant"}
            cluster_accepted = {tuple(sorted((tuple(c["boundary_a"]), tuple(c["boundary_b"]))))
                                for c in clusters if c["accepted"]}
            check(len(grouped) == len(clusters) and grouped == exact_inventory(ev)
                  and accepted_pairs == cluster_accepted,
                  "Cluster representative inventory or acceptance differs from evidence.")
        print(f"Saved {t} bp graph and candidate search replay: PASS", flush=True)
    dosage = load_report(discovery_bundle, "exact_reconstruction.json")
    report_equal(dosage, baseline)
    discovery = load_report(discovery_bundle, "discovery.json")
    rendered_depths = "\n".join("\t".join(map(str, r)) for r in discovery["depth_windows"])
    replay = discovery_from_depths(rendered_depths, discovery["autosome_lengths"])
    check(replay == {k:v for k,v in discovery.items() if k != "source"},
          "Saved depth discovery does not replay exactly.")
    check(discovery["plan"]["regions"] == ev0["regions"]
          and discovery["source"]["sample"] == sample and discovery["source"]["assembly"] == assembly
          and source_identity(discovery["source"]) == source_identity(ev0["source"])
          == source_identity(dosage["bam_evidence"]["source"]),
          "Discovery and breakpoint inputs do not describe the same saved source and plan.")
    print("Exact discovery depth, region plan and saved source agreement: PASS", flush=True)
    return reports, discovery, regions


def write_tsv(path, rows, fields):
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def validate(args):
    check(args.confirm_exploratory, "Confirm exploratory comparison without specimen or truth validation.")
    check(not args.out.exists(), "Choose a new output directory.")
    check(bool(args.aa_sample.strip()), "Declare the AA sample label.")
    provenance = {k: archive_digest(v) for k,v in
                  (("aa_bundle_sha256", args.aa_bundle),
                   ("breakpoint_bundle_sha256", args.breakpoint_bundle),
                   ("discovery_bundle_sha256", args.discovery_bundle))}
    cyc, g, manifest = load_aa(args.aa_bundle, args.cycles_member, args.graph_member)
    cycles = parse_cycles(cyc, source="AmpliconArchitect", assembly=args.aa_assembly)
    graph = parse_graph(g, assembly=args.aa_assembly)
    index = GraphIndex(graph)
    check(bool(cycles.paths) and all(audit_path(index, args.cycles_member, p)[0]["graph_consistent"]
                                   for p in cycles.paths), "AA graph/path consistency failed.")
    print("AA manifest, selected pair and every reported path: PASS", flush=True)
    reports, discovery, regions = validate_reports(args.breakpoint_bundle, args.discovery_bundle, args.aa_assembly)
    result = build_benchmark(cycles, graph, reports, discovery, regions, args.evaluation_bp)
    result["provenance"] = dict(**provenance, **manifest, aa_sample_label=args.aa_sample,
                                gl_sample_label=reports[0]["source_graph"]["sample"],
                                declared_assembly=args.aa_assembly, discovery_plan=discovery["plan"],
                                source_identity=reports[0]["bam_evidence"]["source"],
                                origin_status="Two inclusive-coordinate hypotheses; neither independently verified.")
    summary, matches, footprints = [], [], []
    for origin in result["origin_scenarios"]:
        label = origin["origin"]
        footprints.extend(dict(origin=label, **r) for r in origin["region_footprints"])
        for scenario in origin["scenarios"]:
            g = scenario["junction_comparisons"]["graph"]
            near = [r for r in scenario["architecture_pairs"] if r["within_fixed_tolerance"]]
            row = dict(origin=label, clustering_bp=scenario["clustering_bp"], evaluation_bp=args.evaluation_bp,
                       candidates=scenario["n_candidates"], search_status=scenario["search"]["status"],
                       accepted_variants=g["fixed_tolerance"]["gl_count"],
                       aa_eligible_variants=g["fixed_tolerance"]["aa_count"],
                       exact_junction_matches=g["exact"]["one_to_one_count"],
                       near_junction_matches=g["fixed_tolerance"]["one_to_one_count"],
                       gl_any_near_match=g["fixed_tolerance"]["gl_any_match"],
                       aa_any_near_match=g["aa_near_accepted"], aa_below_only=g["aa_near_below_only"],
                       aa_neither=g["aa_neither"],
                       exact_architecture_pairs=sum(r["exact_normalized_traversal"] for r in near),
                       near_architecture_pairs=len(near), near_distinct_aa_paths=len({r["aa_path_id"] for r in near}),
                       near_distinct_gl_candidates=len({r["gl_candidate_id"] for r in near}),
                       **scenario["circular_footprint"])
            summary.append(row)
            matches.extend(dict(origin=label, clustering_bp=scenario["clustering_bp"], **r) for r in near)
            print(f"{label} | clustering {row['clustering_bp']} bp | {row['candidates']} circles | "
                  f"{row['near_junction_matches']} one-to-one junction matches | "
                  f"{row['near_architecture_pairs']} near full-traversal pairs", flush=True)
    # Serialize before creating the output directory so failed validation leaves no reports.
    encoded = json.dumps(result, indent=2, allow_nan=False)
    args.out.mkdir(parents=True, exist_ok=False)
    (args.out/"benchmark.json").write_text(encoded)
    write_tsv(args.out/"summary.tsv", summary, list(summary[0]))
    fields = ["origin", "clustering_bp", "aa_path_id", "gl_candidate_id", "aa_length_bp",
              "gl_length_bp", "max_endpoint_distance_bp", "within_fixed_tolerance",
              "A_unique_reference_bp", "B_unique_reference_bp", "shared_unique_reference_bp",
              "A_only_reference_bp", "B_only_reference_bp", "A_traversal_bp", "B_traversal_bp",
              "shared_multiplicity_bp", "A_excess_multiplicity_bp", "B_excess_multiplicity_bp",
              "unique_reference_jaccard", "multiplicity_jaccard", "same_reported_topology",
              "exact_normalized_traversal", "A_normalized_blocks", "B_normalized_blocks",
              "A_unique_junctions", "B_unique_junctions", "shared_unique_junctions",
              "A_junction_occurrences", "B_junction_occurrences", "shared_junction_occurrences",
              "junction_multiset_equal", "junction_set_jaccard"]
    write_tsv(args.out/"architecture_matches.tsv", matches, fields)
    write_tsv(args.out/"region_footprints.tsv", footprints, list(footprints[0]))
    print("ALL SAVED CALLER CONCORDANCE CHECKS PASSED")
    print("Scope:", result["scope"])
    print("Output:", args.out)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("aa-bundle", "breakpoint-bundle", "discovery-bundle", "out"):
        parser.add_argument("--"+name, type=Path, required=True)
    for name in ("aa-sample", "cycles-member", "graph-member"):
        parser.add_argument("--"+name, required=True)
    parser.add_argument("--aa-assembly", required=True, choices=["GRCh37", "GRCh38"])
    parser.add_argument("--evaluation-bp", type=int, default=10)
    parser.add_argument("--confirm-exploratory", action="store_true")
    validate(parser.parse_args())
