"""Replay a saved exact regional BAM graph and audit short query overlaps.

All thresholds except the experimental overlap bound remain fixed. Export
correlated possible cuts and read-key compatibility, not accepted junctions.
No graph construction from the audit evidence or external-caller targets.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import zipfile

from genomeloom.analysis_job import _same_inputs
from genomeloom.bam_reconstruction import (
    EvidenceSettings, Region, build_graph_from_records, read_bam_evidence_records,
    reconstruct_regional_evidence,
)
from genomeloom.overlap_evidence import OVERLAP_LIMITS, SCOPE, audit_scenario
from genomeloom.reconstruction_engine import SearchLimits
from validation.validate_breakpoint_clustering import exact_inventory
from validation.validate_evidence_recovery import check, load_report, report_equal
from validation.validate_targeted_link_audit import StrictCapture, write_tsv


class OverlapCapture(StrictCapture):
    def __init__(self):
        super().__init__()
        self.query_failures = {}

    def note_group(self, key, rows, why, regions, settings):
        super().note_group(key, rows, why, regions, settings)
        # Existing builder has already excluded blocked groups, conflicting
        # records, missing partners and other earlier first failures.
        if why == "ambiguous_query_order_or_gap":
            self.query_failures[key] = tuple(rows)


def validate(bam, bundle, out, *, confirmed=False):
    check(confirmed is True, "Explicit BAM confirmation required.")
    bundle, out = Path(bundle), Path(out)
    check(not out.exists(), "Choose a new output directory.")
    check(bundle.stat().st_size <= 64*1024**2, "Input archive exceeds bound.")
    with zipfile.ZipFile(bundle) as z:
        names = z.namelist()
    choices = [n for n in ("expanded_report_0bp.json", "report_0bp.json",
                           "exact_reconstruction.json") if n in names]
    check(len(choices)==1, "Supply one exact adaptive, breakpoint or dosage report.")
    prior = load_report(bundle, choices[0])
    ev0, graph = prior["bam_evidence"], prior["source_graph"]
    settings = EvidenceSettings(**ev0["settings"])
    check(settings.breakpoint_tolerance_bp==0, "Original exact report required.")
    capture = OverlapCapture()
    print("Replaying strict original regional evidence and candidate search…", flush=True)
    records, regions, provenance = read_bam_evidence_records(
        bam, [Region(**r) for r in ev0["regions"]], confirmed=True,
        settings=settings, audit=capture)
    source = provenance["source"]
    check(source["bam_header_sha256"]==ev0["source"]["bam_header_sha256"] and
          all(source["input_stamps"][k]["bytes"]==ev0["source"]["input_stamps"][k]["bytes"]
              for k in ("bam", "bai")), "BAM header or BAM/BAI byte sizes differ.")
    args = dict(sample=graph["sample"], assembly=graph["assembly"],
                settings=settings, **provenance)
    ev = build_graph_from_records(records, regions, **args, audit=capture)
    check(ev==build_graph_from_records(records, regions, **args),
          "Overlap observer changed strict evidence.")
    report_equal(reconstruct_regional_evidence(ev, SearchLimits(**prior["limits"])), prior)
    capture.finish(ev)
    check({p:len(keys) for p, keys in capture.support.items()}==exact_inventory(ev0),
          "Strict exact read-key support totals differ.")
    print("Saved exact graph, candidate, pair support and observer invariance: PASS", flush=True)
    groups = capture.query_failures
    read_ids = {k:f"R{i:05d}" for i,k in enumerate(sorted(groups),1)}
    scenarios = []
    for limit in OVERLAP_LIMITS:
        result = audit_scenario(groups, capture.support, regions, settings, limit, read_ids)
        summary = result[0]
        if scenarios:
            check(summary["geometrically_compatible_groups"]>=
                  scenarios[-1][0]["geometrically_compatible_groups"],
                  "Increasing overlap bound removed a compatible group.")
            check(set(x["audit_read_id"] for x in scenarios[-1][1]) <=
                  set(x["audit_read_id"] for x in result[1]), "Group monotonicity failed.")
        scenarios.append(result)
        print(f"{limit} bp | compatible groups {summary['geometrically_compatible_groups']} | "
              f"recurrent families {summary['recurrent_correlated_families']} | "
              f"interchromosomal recurrent families {summary['recurrent_interchromosomal_families']}",
              flush=True)
    check(_same_inputs(source["input_stamps"]), "BAM or BAI changed during audit.")
    out.mkdir(parents=True, exist_ok=False)
    for summary, obs, raw, families, pairs in scenarios:
        root = out/f"overlap_{summary['max_overlap_bp']}bp"
        root.mkdir()
        write_tsv(root/"observations.tsv", obs, ["audit_read_id","transition_index","overlap_bp",
            "query_cut_start0","query_cut_end0_inclusive","observed_pair",
            "correlated_cut_pairs_in_query_order"])
        write_tsv(root/"observed_pairs.tsv", raw, ["boundary_a","boundary_b",
            "n_distinct_overlap_read_keys","interchromosomal"])
        write_tsv(root/"correlated_families.tsv", families, ["correlated_alternatives","observed_pairs",
            "n_distinct_overlap_read_keys","overlap_keys_meet_threshold","interchromosomal"])
        write_tsv(root/"compatible_pairs.tsv", pairs, ["boundary_a","boundary_b",
            "n_overlap_compatible_read_keys","n_strict_exact_read_keys","n_distinct_union_read_keys",
            "strict_threshold_already_met","hypothetical_union_meets_threshold","interchromosomal"])
    summaries = [dict(sample=graph["sample"], **r[0]) for r in scenarios]
    write_tsv(out/"summary.tsv", summaries, [])
    manifest = dict(scope=SCOPE, sample=graph["sample"], assembly=graph["assembly"],
        source_header_sha256=source["bam_header_sha256"],
        source_bam_bytes=source["input_stamps"]["bam"]["bytes"],
        source_bai_bytes=source["input_stamps"]["bai"]["bytes"],
        baseline_archive_sha256=hashlib.sha256(bundle.read_bytes()).hexdigest(),
        source_graph_sha256=prior["graph_sha256"], baseline_report=choices[0],
        settings=ev0["settings"], regions=ev0["regions"], unchanged_candidate_count=prior["n_candidates"],
        strict_replay="PASS", scenarios=summaries)
    (out/"manifest.json").write_text(json.dumps(manifest, indent=2, allow_nan=False)+"\n")
    print("ALL OVERLAP GEOMETRY AUDIT CHECKS PASSED — no graph changes.", flush=True)
    print("Output:", out)
    return manifest


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--bam", type=Path, required=True)
    p.add_argument("--bundle", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--confirm-bam", required=True, action="store_true")
    a = p.parse_args()
    validate(a.bam, a.bundle, a.out, confirmed=a.confirm_bam)
