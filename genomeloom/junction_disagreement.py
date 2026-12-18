"""Descriptive caller-independent junction incidence graph.

Exact oriented adjacency identity uses retained reference sides at 0-based
interbase boundaries. Collinear continuation is not a breakpoint. This graph
records reported path transitions, not aligned reads or graph edge support.
"""
from __future__ import annotations

from collections import Counter, defaultdict
from copy import deepcopy

from genomeloom.amplicon_matching import PROVENANCE
from genomeloom.architecture_compare import ASSEMBLIES, Span
from genomeloom.unified_architecture import INCLUSIVE_ORIGINS, HALF_OPEN_ORIGINS

MAX_INVENTORIES = 100
MAX_OCCURRENCES = 100000
SCOPE = (
    "Exact oriented non-collinear junction incidence among selected caller-reported paths. "
    "Caller agreement is not read support, biological agreement, phasing, ecDNA detection, "
    "or a preferred architecture. A caller-only junction is not evidence that the other "
    "caller or specimen lacks it. Occurrence counts are unweighted repeated path transitions, "
    "not counts of independent molecules or comparable abundance. "
    "No tolerance, breakpoint realignment, forced match or consensus is applied."
)


def _endpoint(row):
    return row["chrom"], row["boundary0"], row["retained_side"]


def _endpoint_dict(endpoint):
    return dict(chrom=endpoint[0], boundary0=endpoint[1], retained_side=endpoint[2])


def _source(inventory):
    source = inventory["source"]
    if source["format"] == "Decoil reconstruction TSV":
        return source["reconstruction_source"]
    if source["format"] == "AA-compatible cycles text":
        return source
    raise ValueError("Unsupported unified source format.")


def _checked_side(inventories):
    if not 1 <= len(inventories) <= MAX_INVENTORIES:
        raise ValueError("Select 1–100 source inventories for each comparison side.")
    callers = {i["declared_caller"] for i in inventories}
    assemblies = {i["declared_assembly"] for i in inventories}
    samples = {i["declared_sample"] for i in inventories}
    if (len(callers) != 1 or not callers <= {"AmpliconArchitect", "CoRAL", "Decoil"}
            or len(assemblies) != 1 or not assemblies <= set(ASSEMBLIES)
            or len(samples) != 1 or not all(isinstance(s, str) and s.strip() for s in samples)):
        raise ValueError("Declare one caller, sample label and supported assembly per side.")
    caller, assembly, sample = next(iter(callers)), next(iter(assemblies)), next(iter(samples))
    for inv in inventories:
        if inv["schema_version"] != 1:
            raise ValueError("Unsupported unified architecture schema.")
        declaration = inv["coordinate_declaration"]
        allowed = HALF_OPEN_ORIGINS if caller == "Decoil" else INCLUSIVE_ORIGINS
        if (declaration["origin"] not in allowed
                or declaration["normalized_convention"] != "0-based half-open"
                or declaration["status"] not in ("Exploratory assumption", "User-attested origin")
                or (declaration["status"] == "User-attested origin"
                    and not (declaration["evidence_note"] or "").strip())):
            raise ValueError("Resolve each coordinate convention explicitly before junction analysis.")
        if inv["n_paths"] != len(inv["paths"]):
            raise ValueError("Unified path inventory count mismatch.")
    names = [_source(x)["file"] for x in inventories]
    if len(set(names)) != len(names) or not all(names):
        raise ValueError("Source file names must be distinct within each side.")
    return caller, assembly, sample


def _ordered_spans(path, origin):
    geometry = path["geometry"]
    if geometry is None:
        raise ValueError("Unresolved path coordinates.")
    native, rows = path["native_occurrences"], geometry["ordered_occurrences"]
    if not len(native) == len(rows) == path["n_fragment_occurrences"] or not rows:
        raise ValueError("Path fragment occurrence inventory mismatch.")
    spans = []
    offset = 0
    base = int(origin.startswith("1-based"))
    inclusive = int(origin in INCLUSIVE_ORIGINS)
    for n, (raw, row) in enumerate(zip(native,rows),1):
        block = Span(raw["chrom"],raw["source_start"]-base,
                     raw["source_end"]-base+inclusive,raw["orientation"])
        actual = (row["occurrence"], row["chrom"], row["reference_start0"],
                  row["reference_end0"], row["orientation"], row["path_start0"], row["path_end0"])
        expected = (n,block.chrom,block.start0,block.end0,block.orientation,offset,offset+block.length)
        if (raw["occurrence"] != n or block.start0 < 0 or block.length <= 0
                or block.orientation not in ("+", "-") or actual != expected):
            raise ValueError("Source and normalized fragment occurrence coordinates disagree.")
        spans.append(block)
        offset += block.length
    if offset != path["traversal_length_bp"]:
        raise ValueError("Path traversal length mismatch.")
    return native, rows, spans


def _collinear(a,b):
    return a.chrom == b.chrom and a.orientation == b.orientation and (
        a.end0 == b.start0 if a.orientation == "+" else a.start0 == b.end0)


def _path_transitions(path, origin):
    """Derive exact source-occurrence transitions and replay canonical multiset."""
    native, rows, spans = _ordered_spans(path,origin)
    expected = Counter()
    for rec in path["geometry"]["oriented_junctions"]:
        key = tuple(sorted((_endpoint(rec["A"]), _endpoint(rec["B"]))))
        if rec["occurrences"] <= 0 or key in expected:
            raise ValueError("Invalid unified oriented junction inventory.")
        expected[key] = rec["occurrences"]
    actual = Counter()
    occurrences = []
    collinear = 0
    closure_type = "Linear (no closure)"
    n = len(spans)
    for i in range(n if path["circular"] else n-1):
        j = (i+1) % n
        a,b = spans[i],spans[j]
        closure = j == 0
        if _collinear(a,b):
            collinear += 1
            if closure:
                closure_type = "Collinear continuation"
            continue
        key = tuple(sorted((a.exit,b.entry)))
        actual[key] += 1
        if closure:
            closure_type = "Non-collinear junction"
        occurrences.append((key,dict(
            from_occurrence=i+1,to_occurrence=j+1,
            from_fragment_id=native[i]["fragment_id"],to_fragment_id=native[j]["fragment_id"],
            from_source_line=native[i]["source_line"],to_source_line=native[j]["source_line"],
            exit_endpoint=_endpoint_dict(a.exit),entry_endpoint=_endpoint_dict(b.entry),
            path_boundary0=rows[i]["path_end0"],circular_closure=closure)))
    if actual != expected:
        raise ValueError("Source transition inventory differs from unified normalized junction multiset.")
    return occurrences, collinear, closure_type


def _node_row(node, index):
    return dict(node_id=index, chrom=node[0], boundary0=node[1], retained_side=node[2])


def build_junction_disagreement(inventories_a, inventories_b, *, specimen_pairing, acknowledged):
    """Compare explicit two-caller groups; preserve each source path and occurrence.

    Distinct filenames distinguish different amplicons, even if they reuse
    numeric path IDs. Caller-only categories require both sides to report paths.
    """
    if not acknowledged or specimen_pairing not in PROVENANCE:
        raise ValueError("Explicit comparison acknowledgement and pairing status required.")
    a,b = list(inventories_a),list(inventories_b)
    ca,aa,sa = _checked_side(a)
    cb,ab,sb = _checked_side(b)
    if ca == cb or aa != ab:
        raise ValueError("Select two different declared callers on the same supported assembly.")
    if specimen_pairing == PROVENANCE[1] and sa != sb:
        raise ValueError("Attested specimen pairing requires identical sample labels.")
    total = sum(len(p["native_occurrences"]) for i in a+b for p in i["paths"])
    if total > MAX_OCCURRENCES:
        raise ValueError("Selected inventories exceed the fragment occurrence limit.")
    sources,paths = [],[]
    incidence = defaultdict(list)
    by_path = defaultdict(Counter)
    n_paths = Counter()
    for side,inventories in (("A",a),("B",b)):
        for f,inv in enumerate(sorted(inventories,key=lambda x:_source(x)["file"]),1):
            source_id = f"{side}{f}"
            source = _source(inv)
            summary_source=inv["source"].get("summary_source")
            summary_provenance=({k:summary_source[k] for k in ("file","raw_file_sha256","bytes")}
                                if summary_source is not None else None)
            sources.append(dict(source_id=source_id,side=side,file=source["file"],
                raw_file_sha256=source["raw_file_sha256"],bytes=source["bytes"],
                coordinate_declaration=deepcopy(inv["coordinate_declaration"]),
                format=inv["source"]["format"],n_paths=inv["n_paths"],
                summary_source=summary_provenance))
            ids = set()
            count = 0
            for p in inv["paths"]:
                record = p["record_id"]
                if not record or record in ids:
                    raise ValueError("Duplicate or empty record ID within a source inventory.")
                ids.add(record)
                path_key = f"{source_id}:{record}"
                if p["circular"] not in (True,False) or p["reported_topology"] != (
                        "Cyclic" if p["circular"] else "Linear"):
                    raise ValueError("Unified path topology mismatch.")
                items, collinear, closure_type = _path_transitions(p,inv["coordinate_declaration"]["origin"])
                for key,occ in items:
                    incidence[key].append(dict(side=side,path_key=path_key,source_id=source_id,**occ))
                    by_path[path_key][key] += 1
                paths.append(dict(path_key=path_key,side=side,source_id=source_id,
                    record_id=record,native_id=p["native_id"],reported_topology=p["reported_topology"],
                    source_record_type=p["native_metadata"].get("source_record_type"),
                    source_path_line=p["native_metadata"].get("source_line"),
                    abundance=deepcopy(p["abundance"]),n_fragment_occurrences=p["n_fragment_occurrences"],
                    traversal_length_bp=p["traversal_length_bp"],n_collinear_transitions=collinear,
                    n_junction_occurrences=len(items),n_distinct_junctions=len(by_path[path_key]),
                    closure_type=closure_type))
                count += p["n_fragment_occurrences"]
                n_paths[side] += 1
            if count != inv["n_fragment_occurrences"]:
                raise ValueError("Unified source occurrence inventory mismatch.")
    compared = bool(n_paths["A"] and n_paths["B"])
    endpoints = sorted({v for edge in incidence for v in edge})
    node_id = {v:i for i,v in enumerate(endpoints,1)}
    nodes = [_node_row(v,node_id[v]) for v in endpoints]
    edges = []
    classes = Counter()
    status_by_key = {}
    for edge_id,key in enumerate(sorted(incidence),1):
        occurrences = incidence[key]
        keys_by_side = {side:Counter(o["path_key"] for o in occurrences if o["side"]==side)
                        for side in ("A","B")}
        na,nb = (sum(keys_by_side[s].values()) for s in ("A","B"))
        status = ("Not assessed against empty path inventory" if not compared else
            "Shared reported junction" if na and nb else "A only reported" if na else "B only reported")
        classes[status] += 1
        status_by_key[key] = status
        edges.append(dict(edge_id=edge_id,node_A=node_id[key[0]],node_B=node_id[key[1]],
            relationship=status,A_occurrences=na,B_occurrences=nb,
            A_path_count=len(keys_by_side["A"]),B_path_count=len(keys_by_side["B"]),
            path_membership=[dict(side=side,path_key=p,occurrences=c)
                for side in ("A","B") for p,c in sorted(keys_by_side[side].items())],
            occurrences=occurrences))
    for path in paths:
        counts=Counter()
        for key,n in by_path[path["path_key"]].items():
            counts[status_by_key[key]]+=n
        path["junction_occurrences_by_relationship"]=dict(sorted(counts.items()))
    exploratory = (specimen_pairing==PROVENANCE[0] or
        any(x["coordinate_declaration"]["status"]=="Exploratory assumption" for x in sources))
    summary=dict(assessment_status="Compared reported junctions" if compared else "No comparison path pairs",
        n_paths_A=n_paths["A"],n_paths_B=n_paths["B"],n_nodes=len(nodes),n_edges=len(edges),
        n_shared_reported_junctions=classes["Shared reported junction"] if compared else None,
        n_A_only_reported_junctions=classes["A only reported"] if compared else None,
        n_B_only_reported_junctions=classes["B only reported"] if compared else None,
        n_not_assessed_junctions=classes["Not assessed against empty path inventory"],
        n_junction_occurrences_A=sum(e["A_occurrences"] for e in edges),
        n_junction_occurrences_B=sum(e["B_occurrences"] for e in edges))
    return dict(schema_version=1,scope=SCOPE,reference_assembly=aa,
        specimen_pairing=specimen_pairing,exploratory=exploratory,
        input_A=dict(caller=ca,sample=sa),input_B=dict(caller=cb,sample=sb),
        summary=summary,sources=sources,paths=paths,nodes=nodes,edges=edges)
