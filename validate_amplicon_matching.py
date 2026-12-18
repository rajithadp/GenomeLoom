"""Replay the exploratory AA–CoRAL overlap table with both CoRAL origin assumptions."""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
from pathlib import Path
import re

from genomeloom.amplicon_matching import (
    ASSEMBLIES, ORIGINS, PROVENANCE, build_amplicon_matching, load_graph_directory,
)


def load_rows(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write_json(path, report):
    path.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")


def write_table(path, rows):
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def indexed_pairs(report):
    def ident(name):
        match = re.fullmatch(r".+_amplicon(\d+)_graph\.txt", name)
        if not match:
            raise ValueError(f"Unexpected graph filename: {name}")
        return int(match[1])
    rows = report["pairs"]
    result = {(ident(r["A_graph"]), ident(r["B_graph"])): r for r in rows}
    if len(result) != len(rows):
        raise ValueError("Nonunique numeric amplicon identifiers in prior table replay.")
    return result


def require(condition, label):
    print(f"{label}: {'PASS' if condition else 'FAIL'}")
    if not condition:
        raise ValueError(label)


def run(root, out, *, sample, assembly, expected_a, expected_b, confirmed):
    if not confirmed:
        raise ValueError("Acknowledge this is exploratory, not verified specimen pairing.")
    graphs = {side: load_graph_directory(root / "inputs" / side)
              for side in ("AA", "CoRAL")}
    require(len(graphs["AA"]) == expected_a, "AA graph inventory")
    require(len(graphs["CoRAL"]) == expected_b, "CoRAL graph inventory")
    manifest = load_rows(root / "source_manifest.tsv")
    expected = {}
    for row in manifest:
        if row["caller"] in graphs and row["extracted_file"].endswith("_graph.txt"):
            name = Path(row["extracted_file"]).name
            if row["extracted_file"] != f'inputs/{row["caller"]}/{name}':
                raise ValueError("Unexpected extracted path in manifest.")
            key = row["caller"], name
            if key in expected:
                raise ValueError("Duplicate graph manifest entry.")
            expected[key] = row
    actual = {(caller, name): raw for caller, files in graphs.items() for name, raw in files.items()}
    require(set(actual) == set(expected), "Exact source manifest graph inventory")
    require(all(hashlib.sha256(raw).hexdigest() == expected[key]["sha256"]
                and len(raw) == int(expected[key]["bytes"])
                for key, raw in actual.items()), "All graph checksums and byte counts")
    prior = load_rows(root / "01_cross_caller_overlap_preliminary.tsv")
    old = {(int(r["AA_amplicon"]), int(r["CoRAL_amplicon"])): r for r in prior}
    require(len(old) == len(prior) == expected_a*expected_b, "Prior complete pair inventory")
    reports = [
        build_amplicon_matching(graphs["AA"], graphs["CoRAL"], caller_a="AmpliconArchitect",
            caller_b="CoRAL", sample_a=sample, sample_b=sample,
            assembly_a=assembly, assembly_b=assembly, origin_a=ORIGINS[0], origin_b=origin,
            provenance=PROVENANCE[0], origin_confirmed=False, confirmed=True)
        for origin in ORIGINS
    ]
    p0, p1 = map(indexed_pairs, reports)
    require(set(p0) == set(p1) == set(old), "Exact Cartesian pair keys")
    for n, pairs in enumerate((p0, p1)):
        require(all(
            r["A_unique_bp"] == int(old[k]["AA_unique_bp"])
            and r["B_unique_bp"] == int(old[k]["CoRAL_unique_bp"])
            and r["shared_bp"] == int(old[k][f"overlap_origin{n}_bp"])
            and round(r["jaccard"], 8) == float(old[k][f"jaccard_origin{n}"])
            for k, r in pairs.items()
        ), f"Origin {n}: all prior length, intersection and Jaccard replays")
    require(all(round(100*r["shared_bp"]/r["A_unique_bp"], 4) == float(old[k]["AA_coverage_percent"])
                and round(100*r["shared_bp"]/r["B_unique_bp"], 4) == float(old[k]["CoRAL_coverage_percent"])
                for k, r in p0.items()), "Origin 0: all prior reciprocal coverage replays")
    require(all(json.loads(json.dumps(r, allow_nan=False)) == r for r in reports),
            "JSON report roundtrips")
    out.mkdir(parents=True, exist_ok=True)
    for n, report in enumerate(reports):
        write_json(out / f"matching_origin{n}.json", report)
        write_table(out / f"matching_origin{n}_pairs.tsv", report["pairs"])
    positives = [{k for k, r in p.items() if r["shared_bp"] > 0} for p in (p0, p1)]
    max_delta = max(abs(p0[k]["shared_bp"] - p1[k]["shared_bp"]) for k in p0)
    print("===== ORIGIN SENSITIVITY =====")
    print("Origin 0 positive links:", len(positives[0]))
    print("Origin 1 positive links:", len(positives[1]))
    print("Positive links identical:", positives[0] == positives[1])
    print("Overlap-connected groups identical:", reports[0]["groups"] == reports[1]["groups"])
    print("Maximum intersection difference (bp):", max_delta)
    print("===== ORIGIN 0 OVERLAP-CONNECTED GROUPS =====")
    for group in reports[0]["groups"]:
        print(group["relationship"], "|",
              ", ".join(group["A_graphs"]) or "—", "|",
              ", ".join(group["B_graphs"]) or "—",
              "| positive links:", group["positive_links"])
    print("Output:", out)
    print("ALL AMPLICON MATCHING REPLAY CHECKS PASSED")
    print("Scope: checksums and descriptive interval-overlap replay only; "
          "not confirmed coordinate origin, specimen pairing, or validation of reconstruction accuracy.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--sample", required=True, help="Common reported cell-line label, not sample identity")
    parser.add_argument("--assembly", required=True, choices=ASSEMBLIES)
    parser.add_argument("--expected-a", type=int, required=True)
    parser.add_argument("--expected-b", type=int, required=True)
    parser.add_argument("--confirm-exploratory", action="store_true")
    args = parser.parse_args()
    run(args.root, args.out, sample=args.sample, assembly=args.assembly,
        expected_a=args.expected_a, expected_b=args.expected_b, confirmed=args.confirm_exploratory)


if __name__ == "__main__":
    main()
