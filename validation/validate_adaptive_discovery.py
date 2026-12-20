"""Experimental adaptive discovery and exact original/expanded graph comparison.

With --depth-bundle, replay the already saved 10 kb table (no genome-wide
BAM scan). Without it, scan from the declared indexed BAM. Verify the original
coarse plan and saved evidence, then compare bounded reconstruction scenarios.
No new junction rules, physical topology classification or accuracy validation.
"""
from __future__ import annotations

import argparse
import csv
from dataclasses import replace
import json
from pathlib import Path
import zipfile

from genomeloom.adaptive_discovery import discover_adaptive_bam, MAX_FINE_TEXT
from genomeloom.analysis_job import _same_inputs
from genomeloom.bam_reconstruction import (
    Region, EvidenceSettings, read_bam_evidence_records,
    build_graph_from_records, reconstruct_regional_evidence,
)
from genomeloom.reconstruction_engine import SearchLimits
from validation.validate_evidence_recovery import check, load_report, report_equal


def _member(bundle, name):
    with zipfile.ZipFile(bundle) as z:
        matches = [i for i in z.infolist() if i.filename == name]
        check(len(matches) == 1 and matches[0].file_size <= MAX_FINE_TEXT,
              "Missing, duplicate or oversized member: "+name)
        return z.read(matches[0]).decode()


def _covered(c, s, e, regions):
    return any(r["chrom"] == c and r["start0"] <= s and e <= r["end0"] for r in regions)


def _accepted(report):
    return [j for j in report["bam_evidence"]["junction_evidence"] if j["kind"] == "variant"]


def _uses_seed(candidate, selected):
    return any(f["chromosome"] == s["chrom"] and f["start0"] < s["end0"]
               and s["start0"] < f["end0"]
               for s in selected for f in candidate["fragments"])


def validate(bam, bundle, out, *, depth_bundle=None, ranking=None, confirmed=False,
             tolerances=(0, 2, 5, 10, 20)):
    out = Path(out)
    check(not out.exists(), "Choose a new output directory.")
    prior = load_report(bundle, "report_0bp.json")
    ev0 = prior["bam_evidence"]
    settings = EvidenceSettings(**ev0["settings"])
    check(settings.breakpoint_tolerance_bp == 0, "Original exact report required.")
    limits = SearchLimits(**prior["limits"])
    graph = prior["source_graph"]
    tolerances = tuple(sorted(set(tolerances) | {0}))
    check(len(tolerances) <= 6, "Too many tolerance scenarios.")
    for t in tolerances:
        replace(settings, breakpoint_tolerance_bp=t).validate()
    text = _member(depth_bundle, "depth_10kb.tsv") if depth_bundle else None
    d, text = discover_adaptive_bam(
        bam, sample=graph["sample"], assembly=graph["assembly"],
        confirmed=confirmed, depth_text=text, progress=lambda s: print(s, flush=True))
    source = d["source"]
    check(source["bam_header_sha256"] == ev0["source"]["bam_header_sha256"],
          "BAM header differs from the original report.")
    check(all(source["input_stamps"][k]["bytes"] == ev0["source"]["input_stamps"][k]["bytes"]
              for k in ("bam", "bai")), "BAM or BAI sizes differ from the original report.")
    original = ev0["regions"]
    coarse = d["coarse_discovery"]
    check(coarse["plan"]["regions"] == original, "Original coarse region plan differs.")
    print("Original coarse region plan: PASS")
    if depth_bundle:
        saved = json.loads(_member(depth_bundle, "fine_scale_seeds.json"))
        check(saved["window_bp"] == d["settings"]["fine_window_bp"]
              and saved["median_primary_depth"] == coarse["median_primary_depth"]
              and saved["threshold"] == coarse["threshold"]
              and saved["original_regions"] == original
              and saved["additional_seeds"] == d["additional_seeds"],
              "Saved fine-scale depth discovery differs.")
        print("Saved complete fine-scale seed inventory: PASS")
    if ranking:
        check(Path(ranking).stat().st_size <= MAX_FINE_TEXT, "Ranking exceeds size limit.")
        check(json.loads(Path(ranking).read_text()) == d["ranked_seeds"],
              "Saved linkage ranking differs.")
        print("Every saved seed rank and verified read-key count: PASS")
    expanded = d["plan"]["regions"]
    check(all(_covered(r["chrom"], r["start0"], r["end0"], expanded) for r in original),
          "An original coarse region was lost.")
    print(f"Fine windows: {d['n_fine_windows']} | additional seeds: {len(d['additional_seeds'])}")
    print("Linkage diagnostics:", d["linkage_diagnostics"])
    selected = [s for s in d["plan"]["seed_decisions"] if s["status"] == "Selected"]
    print(f"Original regions: {len(original)} | expanded regions: {len(expanded)} | selected fine seeds: {len(selected)}")
    for s in selected:
        print(f"  {s['chrom']}:{s['start0']}-{s['end0']} | "
              f"verified read keys={s['verified_read_keys']} | "
              f"padded={s['padded_start0']}-{s['padded_end0']}")
    print("Fetching original and expanded regions…", flush=True)

    def fetch(plan):
        records, regions, provenance = read_bam_evidence_records(
            bam, [Region(**r) for r in plan], confirmed=confirmed, settings=settings)
        check(provenance["source"]["input_stamps"] == source["input_stamps"]
              and provenance["source"]["bam_header_sha256"] == source["bam_header_sha256"],
              "Input snapshot changed between discovery and graph extraction.")
        return records, regions, provenance

    old_input = fetch(original)
    new_input = old_input if original == expanded else fetch(expanded)
    summaries, reports = [], {}
    for t in tolerances:
        check(_same_inputs(source["input_stamps"]), "Input changed during comparison.")
        def run(inputs):
            records, regions, provenance = inputs
            evidence = build_graph_from_records(
                records, regions, sample=graph["sample"], assembly=graph["assembly"],
                settings=replace(settings, breakpoint_tolerance_bp=t), **provenance)
            return reconstruct_regional_evidence(evidence, limits)
        old, new = run(old_input), run(new_input)
        report_equal(old, load_report(bundle, f"report_{t}bp.json"))
        print(f"Original {t} bp baseline replay: PASS")
        def port_in(regions, port):
            c, p, _ = port
            return any(r["chrom"] == c and r["start0"] <= p <= r["end0"] for r in regions)
        added = [j for j in _accepted(new)
                 if any(port_in(expanded, p) and not port_in(original, p)
                        for p in (j["boundary_a"], j["boundary_b"]))]
        users = [c for c in new["candidates"] if _uses_seed(c, selected)]
        summary = dict(tolerance_bp=t, original_junctions=len(_accepted(old)),
                       expanded_junctions=len(_accepted(new)), added_region_junctions=len(added),
                       original_candidates=old["n_candidates"], expanded_candidates=new["n_candidates"],
                       candidates_overlapping_selected_fine_seeds=len(users),
                       original_search=old["search"]["status"], expanded_search=new["search"]["status"])
        summaries.append(summary)
        print(summary)
        for j in added:
            print("  Additional-region junction:", j["boundary_a"], j["boundary_b"],
                  "support:", j["n_distinct_read_keys"])
        for c in users:
            print("  Fine-seed-overlapping candidate:", c["id"], c["traversal_length_bp"], "bp")
        reports[t] = new
    check(_same_inputs(source["input_stamps"]), "Input changed before output.")
    out.mkdir(parents=True, exist_ok=False)
    (out/"adaptive_discovery.json").write_text(json.dumps(d, indent=2, allow_nan=False)+"\n")
    (out/"depth_10kb.tsv").write_text(text)
    for t, report in reports.items():
        (out/f"expanded_report_{t}bp.json").write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    with (out/"summary.tsv").open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(summaries[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(summaries)
    print("ALL ADAPTIVE DISCOVERY REPLAY CHECKS PASSED")
    print("Scope: experimental seed selection, actual-record geometry linkage and regional graph replay only.")
    print("Output:", out)
    return summaries


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--bam", type=Path, required=True)
    p.add_argument("--bundle", type=Path, required=True, help="Original breakpoint archive")
    p.add_argument("--depth-bundle", type=Path, help="Saved 10 kb depth archive; omit for live scan")
    p.add_argument("--ranking", type=Path, help="Optional saved ranking JSON for exact replay")
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--tolerances", type=int, nargs="+", default=[0,2,5,10,20])
    p.add_argument("--confirm-bam", action="store_true", required=True)
    a = p.parse_args()
    validate(a.bam, a.bundle, a.out, depth_bundle=a.depth_bundle, ranking=a.ranking,
             confirmed=a.confirm_bam, tolerances=a.tolerances)
