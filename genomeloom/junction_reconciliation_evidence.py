"""Dataset-scoped SA-link evidence for reported junction hypotheses.

This layer joins the existing descriptive junction/proximity inventory to the
existing bounded BAM scanner. Retained reference sides are NOT alignment-end
labels. No breakpoint is moved, no choice is made among candidate pairs, and
different BAMs are never pooled or scored against one another.
"""
from __future__ import annotations

from collections import defaultdict
from copy import deepcopy
from dataclasses import asdict, dataclass
from pathlib import Path

from genomeloom.junction_evidence import Endpoint, Settings
from genomeloom.junction_uncertainty import build_proximity
from genomeloom.path_read_evidence import profile_path_evidence

SCOPE = (
    "Dataset-specific direct SA-link alignment inspection at reported coordinates. "
    "Dataset linkage is user-attested, not inferred specimen identity. Queries of "
    "another caller's coordinates in this BAM are not evidence from that caller's "
    "dataset. Coordinate proximity and scan endpoint tolerance are separate. "
    "Exact repeated hypotheses share a scan only within a dataset; near hypotheses "
    "remain separate. Shared read keys within a BAM are not independent support, "
    "and no read keys or counts are pooled across datasets. Missing scans, zero "
    "candidates and incomplete coverage do not establish junction absence. "
    "No paired-end read support, realignment, full-path phasing, caller ranking, "
    "consensus or physical ecDNA validation."
)
ASSAY = "Unpaired long-read alignments"
MAX_DATASETS = 8
MAX_READ_KEY_COMPARISONS = 2000000


def alignment_endpoint(node: dict) -> Endpoint:
    """Map an interbase boundary/retained side to an included 1-based base.

    With retained sequence on the right, the adjacent included base is b+1
    and the alignment lies to the right of its LEFT reference end. With
    retained sequence on the left, that base is b and the alignment ends
    at its RIGHT reference end. The labels must therefore be inverted.
    """
    chrom, boundary, side = node["chrom"], node["boundary0"], node["retained_side"]
    if (not isinstance(chrom, str) or not chrom or type(boundary) is not int
            or boundary < 0 or side not in ("L", "R")):
        raise ValueError("Invalid normalized reference boundary.")
    return Endpoint(chrom, boundary + (side == "R"), "L" if side == "R" else "R")


def _key(e: Endpoint):
    return e.chrom, e.pos1, e.side


def build_junction_query_plan(graph: dict, *, proximity_bp: int) -> dict:
    """BAM-free exhaustive query plan for the exact keys in one graph snapshot."""
    proximity = build_proximity(graph, tolerance_bp=proximity_bp)
    by_edge = {}
    occurrences = []
    for side in ("A", "B"):
        for row in proximity["junctions_" + side]:
            edge_id = row["edge_id"]
            if edge_id not in by_edge:
                try:
                    a, b = sorted(map(alignment_endpoint, row["endpoints"]), key=_key)
                except ValueError:
                    by_edge[edge_id] = dict(scan_id=None, plan_status="Invalid_included_base",
                                            endpoint_A=None, endpoint_B=None)
                else:
                    status = "Identical_oriented_endpoints" if a == b else "Eligible"
                    by_edge[edge_id] = dict(scan_id=edge_id if a != b else None,
                                            plan_status=status,
                                            endpoint_A=asdict(a), endpoint_B=asdict(b))
            occurrences.append(dict(side=side, **deepcopy(row), **deepcopy(by_edge[edge_id])))
    membership = defaultdict(list)
    for row in occurrences:
        membership[row['edge_id']].append(row)
    scans = []
    for edge_id, row in sorted(by_edge.items()):
        if row["scan_id"] is None:
            continue
        members = membership[edge_id]
        scans.append(dict(scan_id=edge_id, endpoint_A=row["endpoint_A"],
                          endpoint_B=row["endpoint_B"],
                          lineage_membership=[dict(side=r["side"], lineage_id=r["lineage_id"],
                                                   n_reported_occurrences=r["n_occurrences"])
                                              for r in members]))
    if len({(tuple(s["endpoint_A"].values()), tuple(s["endpoint_B"].values()))
            for s in scans}) != len(scans):
        raise ValueError("Exact graph keys must have distinct eligible scan geometries.")
    return dict(schema_version=1, scope=SCOPE, proximity=proximity,
                side_junctions=occurrences, scans=scans,
                summary=dict(n_exact_graph_keys=len(by_edge),
                             n_side_junction_keys=len(occurrences),
                             n_eligible_unique_queries=len(scans),
                             n_ineligible_exact_keys=len(by_edge)-len(scans)))


@dataclass(frozen=True)
class DatasetDeclaration:
    dataset_id: str
    linked_side: str
    sample: str
    assembly: str
    provenance_note: str
    assay: str = ASSAY
    include_other_side: bool = False

    def validate(self, plan: dict):
        if (not all(isinstance(s, str) and s.strip() for s in
                    (self.dataset_id, self.sample, self.assembly, self.provenance_note))
                or self.linked_side not in ("A", "B") or self.assay != ASSAY
                or type(self.include_other_side) is not bool):
            raise ValueError("Declare a named unpaired long-read dataset, source side and provenance.")
        p = plan["proximity"]
        if (self.sample != p["input_" + self.linked_side]["sample"]
                or self.assembly != p["reference_assembly"]):
            raise ValueError("Declared BAM sample and assembly must match the linked source side.")


def plan_dataset_queries(plan: dict, declaration: DatasetDeclaration) -> dict:
    """Select own-side hypotheses, optionally all other-side coordinate queries.

    The same exact geometry can appear with two native lineages. If just the
    own side is requested, the other lineage remains explicitly unrequested,
    even when its exact coordinate is identical.
    """
    declaration.validate(plan)
    rows = []
    for original in plan["side_junctions"]:
        row = deepcopy(original)
        is_own = row["side"] == declaration.linked_side
        requested = is_own or declaration.include_other_side
        row.update(query_scope="Linked-side coordinate" if is_own else
                   "Other-side coordinate (not other-dataset evidence)",
                   requested=requested, eligible_scan_id=row["scan_id"])
        if not requested:
            row.update(scan_id=None, plan_status="Not_requested_on_dataset")
        rows.append(row)
    ids = {r["scan_id"] for r in rows if r["scan_id"] is not None}
    scans = [deepcopy(s) for s in plan["scans"] if s["scan_id"] in ids]
    for scan in scans:
        scan["lineage_membership"] = [m for m in scan["lineage_membership"]
                                       if declaration.include_other_side
                                       or m["side"] == declaration.linked_side]
    return dict(declaration=asdict(declaration), occurrences=rows, scans=scans)


def _read_keys(item):
    if item is None or item["scan_status"] != "Completed":
        return None
    keys = {(r["read_group"], r["read_name"]) for r in item["result"]["support"]}
    if len(keys) != item["n_candidate_read_keys"]:
        raise ValueError("Completed scan read-key inventory differs from count.")
    return keys


def summarize_candidate_queries(plan: dict, dataset_result: dict) -> list:
    """Join both query references for every candidate, without assignment.

    When both requested scans completed, report overlap of candidate read keys
    *in this BAM only*. Even distinct nearby coordinate requests may share
    reads under the scanner's endpoint tolerance.
    """
    rows = {(r["side"], r["lineage_id"]): r for r in dataset_result["occurrences"]}
    scans = {s["scan_id"]: s for s in dataset_result["scans"]}
    keys = {i: _read_keys(s) for i, s in scans.items()}
    out = []
    work = 0
    for p in plan["proximity"]["pairs"]:
        a = rows["A", p["A_lineage_id"]]
        b = rows["B", p["B_lineage_id"]]
        i, j = a["scan_id"], b["scan_id"]
        ka, kb = keys.get(i), keys.get(j)
        n = None
        if not a["requested"] or not b["requested"]:
            status = "At_least_one_coordinate_query_not_requested"
        elif ka is None or kb is None:
            status = "At_least_one_query_unavailable"
        elif i == j:
            status = "Same_exact_scan"
            n = len(ka)
        elif work + min(len(ka), len(kb)) > MAX_READ_KEY_COMPARISONS:
            status = "Read_key_overlap_work_limit"
        else:
            status = "Distinct_completed_queries"
            work += min(len(ka), len(kb))
            n = len(ka & kb)
        out.append(dict(A_lineage_id=p["A_lineage_id"], B_lineage_id=p["B_lineage_id"],
                        relationship=p["relationship"], A_scan_id=i, B_scan_id=j,
                        A_plan_status=a["plan_status"], B_plan_status=b["plan_status"],
                        A_scan_status=a["scan_status"], B_scan_status=b["scan_status"],
                        A_candidate_read_keys=a["n_candidate_read_keys"],
                        B_candidate_read_keys=b["n_candidate_read_keys"],
                        overlap_status=status, n_read_keys_in_both_queries=n))
    return out


def inspect_junction_datasets(graph: dict, declarations, bam_paths, *,
                              proximity_bp: int, settings: Settings,
                              acknowledged: bool, max_unique_queries_per_dataset: int = 50) -> dict:
    """Run one independent bounded profile per explicitly declared local BAM.

    Validate all declarations, file identities and plan budgets before work.
    This does not verify a specimen or reference assembly from a BAM header.
    Only the user's asserted association to an individual source is recorded.
    """
    if acknowledged is not True:
        raise ValueError("Acknowledge sample, assembly and declared coordinate alignment assumptions.")
    if type(max_unique_queries_per_dataset) is not int or not 1 <= max_unique_queries_per_dataset <= 500:
        raise ValueError("Unique query limit must be between 1 and 500 per dataset.")
    if not isinstance(settings, Settings):
        raise ValueError("Provide explicit BAM scan settings.")
    plan = build_junction_query_plan(graph, proximity_bp=proximity_bp)
    declarations = list(declarations)
    names = [d.dataset_id for d in declarations]
    if not 1 <= len(names) <= MAX_DATASETS or len(set(names)) != len(names) or set(names) != set(bam_paths):
        raise ValueError("Provide 1–8 uniquely named dataset declarations and their matching BAM paths.")
    prepared = []
    identities = set()
    for declaration in declarations:
        dataset = plan_dataset_queries(plan, declaration)
        if len(dataset["scans"]) > max_unique_queries_per_dataset:
            raise ValueError("Unique query budget exceeded; no scans performed.")
        path = Path(bam_paths[declaration.dataset_id]).expanduser().resolve()
        if not path.is_file() or path.suffix.lower() != ".bam":
            raise ValueError("Provide local indexed BAM files (.bam).")
        stat = path.stat()
        identity = (stat.st_dev, stat.st_ino)
        if identity in identities:
            raise ValueError("The same BAM cannot be declared as multiple datasets.")
        identities.add(identity)
        prepared.append((dataset, path, (stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns)))
    import pysam
    # Global index/schema preflight; no automatic index building or downloading.
    for dataset, path, _ in prepared:
        with pysam.AlignmentFile(str(path), "rb", require_index=True) as bam:
            if not bam.is_bam or not bam.check_index():
                raise ValueError("A valid indexed BAM is required.")
            dataset["bam_header_read_groups"] = deepcopy(bam.header.to_dict().get("RG", []))
    reports = []
    for dataset, path, _ in prepared:
        result = profile_path_evidence(dataset, path, settings,
                                       max_unique_junctions=max_unique_queries_per_dataset)
        # Reuse the scanner's exact status accounting, but these rows are
        # side-specific junction keys, not individual path occurrences.
        totals = result["totals"]
        totals["n_side_junction_keys"] = totals.pop("n_structural_checks")
        totals["n_eligible_side_junction_keys"] = totals.pop("n_eligible_occurrences")
        totals["n_requested_side_junction_keys"] = sum(r["requested"] for r in result["occurrences"])
        result["side_junctions"] = result["occurrences"]
        result["candidate_queries"] = summarize_candidate_queries(plan, result)
        del result["occurrences"]
        result["scope"] = SCOPE
        reports.append(result)
    for _, path, before in prepared:
        s = path.stat()
        if (s.st_dev, s.st_ino, s.st_size, s.st_mtime_ns) != before:
            raise ValueError("A BAM changed during inspection; discard this report.")
    return dict(schema_version=1, scope=SCOPE, plan=plan, settings=asdict(settings),
                dataset_reports=reports, n_datasets=len(reports))
