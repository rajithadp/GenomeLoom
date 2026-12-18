"""Pure data functions for the matching-to-junction reconciliation workspace."""
from __future__ import annotations

from collections import defaultdict
from copy import deepcopy
import csv
from hashlib import sha256
import io
import json
from pathlib import Path

from genomeloom.amplicon_matching import MAX_TOTAL_BYTES
from genomeloom.junction_disagreement import build_junction_disagreement
from genomeloom.junction_reconciliation_evidence import build_junction_query_plan
from genomeloom.junction_uncertainty import compare_origin_scenarios
from genomeloom.unified_architecture import build_cycles_inventory, CYCLES_CALLERS, read_source

SCOPE = (
    "Overlap-connected group of reported paths, selected from the matching snapshot. "
    "Matching graph checksums are rechecked for the selected group; same-stem "
    "cycles pairing is user-attested, not structural graph-to-path validation. "
    "Coordinate declarations remain exploratory for this workspace. Junction "
    "agreement and proximity are descriptive, not physical ecDNA validation."
)
SCENARIOS = {"Primary": "primary", "Alternative B origin": "alternate"}


def digest(value):
    return sha256(json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()).hexdigest()


def group_key(group):
    return tuple(sorted(group["A_graphs"])), tuple(sorted(group["B_graphs"]))


def _safe_name(name):
    if (not isinstance(name, str) or Path(name).name != name or "\\" in name
            or not name.endswith("_graph.txt")):
        raise ValueError("Invalid graph filename in matching selection.")
    return name


def _read_regular(folder, name):
    f = Path(folder).expanduser() / name
    if not f.is_file() or f.is_symlink():
        raise ValueError(f"Missing regular, non-symlink paired file: {name}")
    return read_source(f)


def _demo_cycles(name):
    """Invented paths within the invented matching graph footprints."""
    data = {
        "demo_A_amplicon1_graph.txt": [("chr1", 10, 24)],
        "demo_A_amplicon2_graph.txt": [("chr1", 30, 39)],
        "demo_A_amplicon3_graph.txt": [("chr2", 40, 59)],
        "demo_A_amplicon4_graph.txt": [("chr3", 50, 69)],
        "demo_B_amplicon1_graph.txt": [("chr1", 10, 24), ("chr1", 30, 38), ("chr1", 30, 39)],
        "demo_B_amplicon2_graph.txt": [("chr2", 40, 59)],
        "demo_B_amplicon3_graph.txt": [("chr4", 50, 69)],
    }
    fragments = data[name]
    return ("".join(f"Segment {i} {c} {lo} {hi}\n"
                    for i,(c,lo,hi) in enumerate(fragments, 1)) +
            "".join(f"Cycle={i};Copy_count=1;Segments={i}+\n"
                    for i in range(1,len(fragments)+1))).encode()


def _get_report(snapshot, scenario):
    if scenario not in SCENARIOS or snapshot.get(SCENARIOS[scenario]) is None:
        raise ValueError("Selected matching scenario is not available.")
    return snapshot[SCENARIOS[scenario]]


def _find_group(report, group_id):
    groups = [g for g in report["groups"] if g["group_id"] == group_id]
    if len(groups) != 1:
        raise ValueError("Selected overlap group is not unique.")
    return groups[0]


def build_group_snapshot(snapshot, *, scenario, group_id, folders=None, demo=False, confirmed=False):
    """Read only the selected group's files, once; replay other origin on same bytes."""
    if confirmed is not True:
        raise ValueError("Confirm the cycles/graph/source and coordinate declarations.")
    report = _get_report(snapshot, scenario)
    group = _find_group(report, group_id)
    if not group["A_graphs"] or not group["B_graphs"]:
        raise ValueError("Unmatched overlap groups have no two-caller junction comparison.")
    if not demo and (not folders or set(folders) != {"A", "B"}):
        raise ValueError("Both original matching folders are required.")
    if demo and (report["assembly"] != "Synthetic" or folders is not None):
        raise ValueError("Invented demonstration must not access local project files.")
    callers = [report["input_"+s]["caller"] for s in ("A","B")]
    if len(set(callers)) != 2 or not all(c in CYCLES_CALLERS for c in callers):
        raise ValueError("This workspace currently supports AmpliconArchitect and CoRAL cycles/graph folders.")
    raw_by_side = {}
    graph_inputs = []
    total = 0
    for side in ("A", "B"):
        names = group[side+"_graphs"]
        graph_rows = {r["graph"]:r for r in report["input_"+side]["graphs"]}
        if len(set(names)) != len(names) or not set(names) <= set(graph_rows):
            raise ValueError("Invalid selected matching graph inventory.")
        raw_by_side[side] = {}
        for name in names:
            _safe_name(name)
            cycle_name = name.removesuffix("_graph.txt")+"_cycles.txt"
            row = graph_rows[name]
            if demo:
                raw = _demo_cycles(name)
            else:
                graph_raw = _read_regular(folders[side], name)
                if sha256(graph_raw).hexdigest() != row["sha256"]:
                    raise ValueError(f"Graph changed since matching: {name}. Rerun graph matching.")
                raw = _read_regular(folders[side], cycle_name)
            total += len(raw)
            if total > MAX_TOTAL_BYTES:
                raise ValueError("Selected cycles inventory exceeds the total byte limit.")
            raw_by_side[side][cycle_name] = raw
            graph_inputs.append(dict(side=side, graph_file=name, graph_sha256=row["sha256"],
                                     cycles_file=cycle_name, cycles_sha256=sha256(raw).hexdigest(),
                                     cycles_bytes=len(raw)))
    def build(r):
        inventories = {}
        for side in ("A","B"):
            spec = r["input_"+side]
            inventories[side] = [
                build_cycles_inventory(raw, caller=spec["caller"],file_name=name,
                    assembly=r["assembly"],sample=spec["sample"],origin=spec["origin"],
                    origin_status="Exploratory assumption")
                for name,raw in sorted(raw_by_side[side].items())]
        return build_junction_disagreement(inventories["A"], inventories["B"],
                    specimen_pairing=r["specimen_pairing"], acknowledged=True)
    graph = build(report)
    # Match the alternative by entire group membership, never by group number
    # or by choosing the origin with better coordinate agreement.
    other_scenario = "Alternative B origin" if scenario == "Primary" else "Primary"
    other_report = snapshot.get(SCENARIOS[other_scenario])
    other_graph = None
    other_group = None
    status = "Alternative scenario not available"
    if other_report is not None:
        matched=[g for g in other_report["groups"] if group_key(g)==group_key(group)]
        status = "Group membership differs; no same-group origin replay"
        if len(matched)==1:
            other_group = matched[0]
            try:
                # The matching engine's alternative changes only B origin.
                for side in ("A","B"):
                    a,b=report["input_"+side],other_report["input_"+side]
                    selected_names=set(group[side+"_graphs"])
                    ar={x["graph"]:x["sha256"] for x in a["graphs"] if x["graph"] in selected_names}
                    br={x["graph"]:x["sha256"] for x in b["graphs"] if x["graph"] in selected_names}
                    if ar!=br or (a["caller"],a["sample"])!=(b["caller"],b["sample"]):
                        raise ValueError("Other scenario input provenance changed.")
                if report["assembly"] != other_report["assembly"] or report["specimen_pairing"] != other_report["specimen_pairing"]:
                    raise ValueError("Other scenario assembly or pairing declaration changed.")
                other_graph = build(other_report)
                status = "Same-group origin replay available"
            except ValueError as exc:
                status = f"Other scenario not assessed: {exc}"
    return dict(schema_version=1, scope=SCOPE, invented=demo, scenario=scenario,
                matching_snapshot_sha256=digest(snapshot), overlap_group=deepcopy(group),
                graph_inputs=graph_inputs, graph=graph,
                other_scenario=other_scenario, other_group=deepcopy(other_group),
                other_graph=other_graph, other_status=status)


def group_query_snapshot(group_snapshot, *, proximity_bp):
    graph=group_snapshot["graph"]
    plan=build_junction_query_plan(graph,proximity_bp=proximity_bp)
    other=group_snapshot["other_graph"]
    sensitivity=dict(status=group_snapshot["other_status"])
    if other is not None:
        before,after=(graph,other) if group_snapshot["scenario"]=="Primary" else (other,graph)
        try:
            comparison=compare_origin_scenarios(before,after,tolerance_bp=proximity_bp)
            sensitivity=dict(status="Assessed", before=comparison["before"]["summary"],
                             after=comparison["after"]["summary"],
                             changes=comparison["candidate_changes"], summary=comparison["summary"],
                             primary_graph_sha256=comparison["before"]["canonical_graph_json_sha256"],
                             alternative_graph_sha256=comparison["after"]["canonical_graph_json_sha256"])
        except ValueError as exc:
            sensitivity=dict(status=f"Not assessed: {exc}")
    return dict(schema_version=1, group=group_snapshot, plan=plan, sensitivity=sensitivity)


def endpoint_label(e):
    return f'{e["chrom"]}:{e["boundary0"]} {e["retained_side"]}'


def junction_label(row):
    return " ↔ ".join(endpoint_label(e) for e in row["endpoints"])


def candidate_table(plan):
    p=plan["proximity"]
    index={(s,r["lineage_id"]):r for s in ("A","B") for r in p["junctions_"+s]}
    rows=[]
    for i,c in enumerate(p["pairs"],1):
        a,b=index["A",c["A_lineage_id"]],index["B",c["B_lineage_id"]]
        mappings=[]
        for m in c["mappings"]:
            delta=", ".join(f"{d:+d}" for d in m["signed_B_minus_A_bp"])
            order=",".join(map(str,m["B_endpoint_order"]))
            sides="/".join("same" if x else "different" for x in m["retained_side_matches"])
            mappings.append(f"B({order}): {delta} bp; sides {sides}")
        rows.append(dict(candidate=i,A_junction=f'J{a["edge_id"]}',B_junction=f'J{b["edge_id"]}',
                         relationship=c["relationship"],A_endpoints=junction_label(a),
                         B_endpoints=junction_label(b),endpoint_mappings=" | ".join(mappings),
                         n_mappings=len(mappings),A_occurrences=a["n_occurrences"],
                         B_occurrences=b["n_occurrences"]))
    return rows


def junction_table(plan):
    return [dict(input=r["side"],junction=f'J{r["edge_id"]}',endpoints=junction_label(r),
                 reported_occurrences=r["n_occurrences"],reported_paths=r["n_path_records"],
                 candidate_count=r["n_candidates"],relationship=r["status"],query_plan=r["plan_status"])
            for r in plan["side_junctions"]]


def candidate_tsv(plan):
    rows=candidate_table(plan)
    f=io.StringIO(newline="")
    fields=("candidate","A_junction","B_junction","relationship","A_endpoints","B_endpoints",
            "endpoint_mappings","n_mappings","A_occurrences","B_occurrences")
    writer=csv.DictWriter(f,fieldnames=fields,delimiter="\t")
    writer.writeheader()
    writer.writerows(rows)
    return f.getvalue()


def candidate_links(plan):
    """Return all linked side-specific nodes (including nonunique candidates)."""
    p=plan["proximity"]
    pairs=p["pairs"]
    linked=defaultdict(set)
    for x in pairs:
        linked["A"].add(x["A_lineage_id"])
        linked["B"].add(x["B_lineage_id"])
    return dict(nodes={side:[r for r in p["junctions_"+side]
                             if r["lineage_id"] in linked[side]] for side in ("A","B")},
                pairs=pairs)
