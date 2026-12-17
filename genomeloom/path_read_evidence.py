"""Plan and audit direct SA-link evidence for one reported path.

Each structural junction-check occurrence is retained. One scan is performed
per distinct unordered pair of oriented endpoints; scans cannot distinguish
parallel graph lines or repeated occurrences on a molecule.
"""
from __future__ import annotations

from collections import Counter
from dataclasses import asdict
from pathlib import Path
from typing import Callable

from genomeloom.graph_consistency import GraphIndex, audit_path, pair, vkey
from genomeloom.graph_read_evidence import ORIGINS, graph_edge_endpoints, inspectable
from genomeloom.junction_evidence import Endpoint, Settings, scan_bam


def endpoint_key(e):
    return e.chrom, e.pos1, e.side


def plan_path_evidence(graph, path, origin: str, *, cycles_file: str = "") -> dict:
    """Retain every audited check, including source, non-discordant and absent edges."""
    if origin not in ORIGINS:
        raise ValueError("Declare the graph coordinate origin explicitly.")
    summary, fragments, checks = audit_path(GraphIndex(graph), cycles_file, path)
    by_line = {e.line_no: e for e in graph.breakpoint_edges}
    rows, scans, by_pair = [], [], {}
    for occurrence_id, check in enumerate(checks, 1):
        row = dict(check, occurrence_id=occurrence_id, scan_id=None,
                   eligible_graph_lines=[], plan_status=None)
        matches = [by_line[int(line)] for line in check["candidate_graph_lines"].split(";") if line]
        eligible = [e for e in matches if inspectable(e)]
        row["eligible_graph_lines"] = [e.line_no for e in eligible]
        if check["status"] != "Present":
            row["plan_status"] = "Graph_check_not_present"
        elif check["vertex_b"] == "External/unknown":
            row["plan_status"] = "External_source"
        elif not eligible:
            row["plan_status"] = ("Identical_oriented_endpoints"
                                  if any(e.kind == "discordant" for e in matches)
                                  and vkey(check["vertex_a"]) == vkey(check["vertex_b"])
                                  else "No_selectable_discordant_edge")
        else:
            expected = pair(vkey(check["vertex_a"]), vkey(check["vertex_b"]))
            if any(pair(vkey(e.start.token), vkey(e.end.token)) != expected for e in eligible):
                raise ValueError("Path audit candidate vertices do not match graph endpoints.")
            try:
                a, b = sorted(graph_edge_endpoints(eligible[0], origin), key=endpoint_key)
            except ValueError:
                row["plan_status"] = "Invalid_coordinate_for_origin"
            else:
                key = (a, b)
                if key not in by_pair:
                    by_pair[key] = len(scans) + 1
                    scans.append(dict(scan_id=by_pair[key], endpoint_A=asdict(a),
                                      endpoint_B=asdict(b), occurrence_ids=[], graph_lines=[]))
                scan = scans[by_pair[key] - 1]
                scan["occurrence_ids"].append(occurrence_id)
                scan["graph_lines"] = sorted(set(scan["graph_lines"]) | set(row["eligible_graph_lines"]))
                row.update(plan_status="Eligible", scan_id=scan["scan_id"])
        rows.append(row)
    return dict(graph_coordinate_origin=origin, path_summary=summary,
                fragment_checks=fragments, occurrences=rows, scans=scans)


def profile_path_evidence(plan: dict, bam_path: str | Path, settings: Settings = Settings(), *,
                          max_unique_junctions: int = 50,
                          progress: Callable[[int, int], None] | None = None) -> dict:
    """Run bounded complete single-junction scans, with explicit per-pair failures.

    Invalid/unindexed BAM aborts the run. A pair with missing contigs or a
    scanner failure has null counts, never zero. No partial counts are returned
    from a failed scan. Coverage is kept separate from evidence.
    """
    import pysam

    scans = plan["scans"]
    if not 1 <= max_unique_junctions <= 500:
        raise ValueError("Unique junction limit must be between 1 and 500.")
    if len(scans) > max_unique_junctions:
        raise ValueError(f"{len(scans)} unique junctions exceed the selected limit "
                         f"({max_unique_junctions}); no scans performed.")
    local = Path(bam_path).expanduser()
    if not local.is_file() or local.suffix.lower() != ".bam":
        raise ValueError("Provide a local indexed BAM file (.bam).")
    # Open once for global input validation; the existing bounded scanner
    # remains unchanged and owns each individual inspection.
    with pysam.AlignmentFile(str(local), "rb", require_index=True) as bam:
        if not bam.is_bam or not bam.check_index():
            raise ValueError("A valid indexed BAM is required.")
        lengths = dict(zip(bam.references, bam.lengths))
    before = local.stat()
    results = []
    candidate_keys, partner_keys = set(), set()
    for i, scan in enumerate(scans, 1):
        a, b = Endpoint(**scan["endpoint_A"]), Endpoint(**scan["endpoint_B"])
        item = dict(scan, scan_status=None, coverage_status=None, evidence_status=None,
                    n_candidate_read_keys=None, n_partner_geometry_observed=None,
                    n_SA_only=None, mapped_A=None, mapped_B=None, eligible_A=None,
                    eligible_B=None, error=None, result=None)
        if any(e.chrom not in lengths or e.pos1 > lengths[e.chrom] for e in (a, b)):
            item.update(scan_status="Endpoint_not_in_BAM",
                        error="At least one endpoint is absent from the BAM reference dictionary or outside its bounds.")
        else:
            try:
                result = scan_bam(local, a, b, settings)
            except (OSError, ValueError, RuntimeError) as exc:
                item.update(scan_status="Scan_failed", error=str(exc))
            else:
                n = result["n_supporting_read_keys"]
                observed = result["n_partner_geometry_observed"]
                wa, wb = result["windows"]
                if not min(wa["mapped_records"], wb["mapped_records"]):
                    coverage = "At_least_one_window_no_mapped_records"
                elif not min(wa["eligible_records"], wb["eligible_records"]):
                    coverage = "At_least_one_window_no_eligible_records"
                else:
                    coverage = "Both_windows_have_eligible_records"
                evidence = "Observed_partner" if observed else "SA_only" if n else "No_candidate_detected"
                item.update(scan_status="Completed", coverage_status=coverage,
                            evidence_status=evidence, n_candidate_read_keys=n,
                            n_partner_geometry_observed=observed, n_SA_only=n-observed,
                            mapped_A=wa["mapped_records"], mapped_B=wb["mapped_records"],
                            eligible_A=wa["eligible_records"], eligible_B=wb["eligible_records"],
                            result=result)
                for r in result["support"]:
                    key = (r["read_group"], r["read_name"])
                    candidate_keys.add(key)
                    if r["evidence"] == "SA_link_and_partner_geometry_observed":
                        partner_keys.add(key)
        results.append(item)
        if progress is not None:
            progress(i, len(scans))
    after = local.stat()
    if (before.st_size, before.st_mtime_ns, before.st_ino) != (after.st_size, after.st_mtime_ns, after.st_ino):
        raise ValueError("BAM metadata changed during inspection; discard this run.")
    by_id = {r["scan_id"]: r for r in results}
    fields = ("scan_status", "coverage_status", "evidence_status", "n_candidate_read_keys",
              "n_partner_geometry_observed", "n_SA_only", "mapped_A", "mapped_B",
              "eligible_A", "eligible_B", "error")
    occurrences = []
    for row in plan["occurrences"]:
        r = by_id.get(row["scan_id"])
        # Counts on repeated occurrences refer to the same scan, not new evidence.
        occurrences.append(dict(row, **{k: r[k] if r else None for k in fields}))
    status = Counter(r["scan_status"] for r in results)
    evidence = Counter(r["evidence_status"] for r in results)
    totals = dict(n_structural_checks=len(occurrences),
                  n_eligible_occurrences=sum(r["scan_id"] is not None for r in occurrences),
                  n_unique_junctions=len(scans), n_completed=status["Completed"],
                  n_failed=status["Scan_failed"], n_endpoint_unavailable=status["Endpoint_not_in_BAM"],
                  n_observed_partner_junctions=evidence["Observed_partner"],
                  n_SA_only_junctions=evidence["SA_only"],
                  n_no_candidate_junctions=evidence["No_candidate_detected"],
                  n_unique_candidate_keys_across_completed_scans=len(candidate_keys),
                  n_unique_observed_partner_keys_across_completed_scans=len(partner_keys))
    return dict(plan, occurrences=occurrences, scans=results, totals=totals,
                source_bam=local.name, source_bam_size_bytes=before.st_size,
                source_bam_mtime_ns=before.st_mtime_ns, settings=asdict(settings),
                scope="Independent pairwise alignment inspections; no full-path read phasing or ecDNA confirmation.")
