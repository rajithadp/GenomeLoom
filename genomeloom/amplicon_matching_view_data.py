"""Pure presentation data and optional coordinate-sensitivity snapshot."""
from __future__ import annotations

import csv
import io
import re

from genomeloom.amplicon_matching import ORIGINS, PROVENANCE, build_amplicon_matching

METRICS = {
    "Jaccard similarity": "jaccard",
    "Fraction of input A shared": "A_coverage",
    "Fraction of input B shared": "B_coverage",
}


def matching_snapshot(graphs_a, graphs_b, *, compare_alternate=False, **declarations):
    primary = build_amplicon_matching(graphs_a, graphs_b, **declarations)
    snapshot = dict(schema_version=1, primary=primary, alternate=None,
                    sensitivity=dict(status="Not requested"))
    if not compare_alternate:
        return snapshot
    origin = ORIGINS[1-ORIGINS.index(declarations["origin_b"])]
    # An alternative origin is always an assumption, even when the primary
    # coordinates were user-confirmed. Never reuse that confirmation.
    alternate_args = dict(declarations, origin_b=origin, origin_confirmed=False)
    try:
        alternate = build_amplicon_matching(graphs_a, graphs_b, **alternate_args)
    except ValueError as exc:
        snapshot["sensitivity"] = dict(status="Not assessed",
                                       alternate_origin_B=origin, reason=str(exc))
        return snapshot
    def pairs(report):
        return {(r["A_graph"], r["B_graph"]): r["shared_bp"] for r in report["pairs"]}
    a, b = pairs(primary), pairs(alternate)
    if a.keys() != b.keys():
        raise ValueError("Alternative origin changed the pair inventory.")
    positive_a = {k for k, v in a.items() if v}
    positive_b = {k for k, v in b.items() if v}
    snapshot["alternate"] = alternate
    snapshot["sensitivity"] = dict(
        status="Assessed", alternate_origin_B=origin,
        primary_positive_links=len(positive_a), alternate_positive_links=len(positive_b),
        positive_links_identical=positive_a == positive_b,
        groups_identical=primary["groups"] == alternate["groups"],
        maximum_shared_bp_difference=max(abs(a[k]-b[k]) for k in a),
        added_links=[list(k) for k in sorted(positive_b-positive_a)],
        removed_links=[list(k) for k in sorted(positive_a-positive_b)],
    )
    return snapshot


def _labels(names):
    suffixes = [re.search(r"(amplicon\d+)_graph\.txt$", name) for name in names]
    if all(suffixes):
        short = [m[1] for m in suffixes]
        if len(set(short)) == len(names):
            return short
    return [name.removesuffix("_graph.txt") for name in names]


def matrix_data(report, metric):
    """Retain exact pair names in hover data; matrix order follows inventory."""
    field = METRICS[metric]
    a = [r["graph"] for r in report["input_A"]["graphs"]]
    b = [r["graph"] for r in report["input_B"]["graphs"]]
    pairs = {(r["A_graph"], r["B_graph"]): r for r in report["pairs"]}
    if len(pairs) != len(a)*len(b):
        raise ValueError("Matrix requires an entire Cartesian pair inventory.")
    return dict(x=_labels(b), y=_labels(a),
                z=[[pairs[i,j][field] for j in b] for i in a],
                customdata=[[[i, j, pairs[i,j]["shared_bp"],
                              pairs[i,j]["A_coverage"], pairs[i,j]["B_coverage"],
                              pairs[i,j]["jaccard"]] for j in b] for i in a])


def pair_table(report, *, positive_only=False):
    """Stable descriptive sorting; not a best-match selection."""
    return sorted(
        (dict(r) for r in report["pairs"] if not positive_only or r["shared_bp"]>0),
        key=lambda r: (-r["jaccard"], r["A_graph"], r["B_graph"]),
    )


def group_table(report):
    return [dict(g, A_graphs="; ".join(g["A_graphs"]) or "—",
                 B_graphs="; ".join(g["B_graphs"]) or "—") for g in report["groups"]]


def pair_tsv(report):
    rows = report["pairs"]
    f = io.StringIO(newline="")
    writer = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t")
    writer.writeheader()
    writer.writerows(rows)
    return f.getvalue()


def demo_snapshot():
    def graph(chrom, start, end):
        return (f"SequenceEdge: invented\nsequence\t{chrom}:{start}-\t{chrom}:{end}+"
                f"\t1\t1\t{end-start+1}\t1\n").encode()
    a = {
        "demo_A_amplicon1_graph.txt": graph("chr1", 10, 24),
        "demo_A_amplicon2_graph.txt": graph("chr1", 30, 39),
        "demo_A_amplicon3_graph.txt": graph("chr2", 40, 59),
        "demo_A_amplicon4_graph.txt": graph("chr3", 50, 69),
    }
    b = {
        "demo_B_amplicon1_graph.txt": graph("chr1", 10, 39),
        "demo_B_amplicon2_graph.txt": graph("chr2", 40, 59),
        "demo_B_amplicon3_graph.txt": graph("chr4", 50, 69),
    }
    return matching_snapshot(a,b,caller_a="AmpliconArchitect",caller_b="CoRAL",
        sample_a="Synthetic",sample_b="Synthetic",assembly_a="Synthetic",
        assembly_b="Synthetic",origin_a=ORIGINS[0],origin_b=ORIGINS[0],
        provenance=PROVENANCE[0],origin_confirmed=False,confirmed=True,compare_alternate=True)
