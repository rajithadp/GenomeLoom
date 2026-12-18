"""Declared-coordinate proximity and cross-origin sensitivity of reported junctions.

The distance window is an exploratory parameter, not inferred uncertainty in
a biological breakpoint. No nearest-neighbour assignment, optimal matching,
coordinate-origin selection or evidence weighting is performed.
"""
from __future__ import annotations

from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
from copy import deepcopy
from hashlib import sha256
import json

MAX_TOLERANCE_BP = 10000
MAX_EXAMINED_PAIRS = 2000000
MAX_CANDIDATE_PAIRS = 100000
CLASSES = ("Exact oriented", "Near oriented", "Coordinate-near orientation-discordant")
NO_CANDIDATE = "No candidate within declared window"
NOT_ASSESSED = "Not assessed against empty path inventory"
SCOPE = (
    "Descriptive junction-coordinate sensitivity, under declared origin and specimen assumptions. "
    "A candidate requires both endpoint chromosomes and coordinates within the selected maximum "
    "per-endpoint distance. Retained sides are assessed independently for all admissible endpoint "
    "mappings. Candidate pairs are not unique assignments, read evidence, estimated breakpoint "
    "uncertainty, caller ranking or biological absence. No origin is selected by agreement."
)


def _endpoint(row):
    x=(row["chrom"],row["boundary0"],row["retained_side"])
    if (not isinstance(x[0],str) or not x[0] or type(x[1]) is not int
            or x[1]<0 or x[2] not in ("L","R")):
        raise ValueError("Invalid oriented reference endpoint.")
    return x


def _endpoint_dict(x):
    return dict(chrom=x[0],boundary0=x[1],retained_side=x[2])


def _lineage(occ,source):
    """Stable raw transition identity; deliberately excludes derived coordinates."""
    return (occ["side"],source["file"],source["raw_file_sha256"],occ["path_key"],
        occ["from_occurrence"],occ["to_occurrence"],occ["from_fragment_id"],occ["to_fragment_id"],
        occ["from_source_line"],occ["to_source_line"],occ["path_boundary0"],occ["circular_closure"])


def _lineage_id(items):
    return sha256(json.dumps(sorted(items),separators=(",",":"),ensure_ascii=False).encode()).hexdigest()


def _prepare(graph):
    if graph["schema_version"] != 1:
        raise ValueError("Unsupported junction disagreement schema.")
    sources={x["source_id"]:x for x in graph["sources"]}
    paths={x["path_key"]:x for x in graph["paths"]}
    nodes={x["node_id"]:_endpoint(x) for x in graph["nodes"]}
    if (len(sources)!=len(graph["sources"]) or len(paths)!=len(graph["paths"])
            or len(nodes)!=len(graph["nodes"]) or len(nodes)!=len(set(nodes.values()))):
        raise ValueError("Nonunique source, path or endpoint ID.")
    for source in sources.values():
        coordinate=source["coordinate_declaration"]
        _base(coordinate["origin"])
        if (coordinate["normalized_convention"]!="0-based half-open"
                or coordinate["status"] not in ("Exploratory assumption","User-attested origin")):
            raise ValueError("Junction graph requires explicit coordinate declarations.")
    n_paths=Counter(p["side"] for p in paths.values())
    if any(n_paths[s]!=graph["summary"]["n_paths_"+s] for s in ("A","B")):
        raise ValueError("Path count mismatch.")
    compared=bool(n_paths["A"] and n_paths["B"])
    side_records={"A":{},"B":{}}
    transitions={}
    edge_ids,edge_keys=set(),set()
    for edge in graph["edges"]:
        ident=edge["edge_id"]
        key=tuple(sorted((nodes[edge["node_A"]],nodes[edge["node_B"]])))
        if ident in edge_ids or key in edge_keys:
            raise ValueError("Nonunique exact junction edge inventory.")
        edge_ids.add(ident)
        edge_keys.add(key)
        per_side=defaultdict(list)
        for o in edge["occurrences"]:
            side=o["side"]
            path=paths[o["path_key"]]
            source=sources[o["source_id"]]
            if side not in ("A","B") or side!=path["side"] or side!=source["side"] or (
                    o["source_id"]!=path["source_id"]):
                raise ValueError("Junction occurrence source mismatch.")
            exit,entry=_endpoint(o["exit_endpoint"]),_endpoint(o["entry_endpoint"])
            if tuple(sorted((exit,entry)))!=key:
                raise ValueError("Junction occurrence endpoint mismatch.")
            lineage=_lineage(o,source)
            if lineage in transitions:
                raise ValueError("Duplicate raw transition lineage.")
            transitions[lineage]=(exit,entry,source["coordinate_declaration"]["origin"])
            per_side[side].append(lineage)
        if not per_side:
            raise ValueError("Empty exact junction edge.")
        for side in ("A","B"):
            items=per_side[side]
            if len(items)!=edge[side+"_occurrences"] or (
                    len({x[3] for x in items})!=edge[side+"_path_count"]):
                raise ValueError("Exact junction incidence counts disagree.")
            if items:
                lid=_lineage_id(items)
                if lid in side_records[side]:
                    raise ValueError("Nonunique junction lineage.")
                side_records[side][lid]=dict(lineage_id=lid,edge_id=ident,key=key,
                    n_occurrences=len(items),n_path_records=len({x[3] for x in items}))
    if (len(edge_ids)!=graph["summary"]["n_edges"]
            or len(nodes)!=graph["summary"]["n_nodes"]):
        raise ValueError("Exact junction graph summary mismatch.")
    keys_a={v["key"] for v in side_records["A"].values()}
    keys_b={v["key"] for v in side_records["B"].values()}
    if compared and len(keys_a&keys_b)!=graph["summary"]["n_shared_reported_junctions"]:
        raise ValueError("Exact shared junction count mismatch.")
    for side in ("A","B"):
        if (sum(r["n_occurrences"] for r in side_records[side].values())
                !=graph["summary"]["n_junction_occurrences_"+side]):
            raise ValueError("Exact side junction occurrence total mismatch.")
    return side_records,transitions,compared


def _mappings(a,b,tolerance_bp):
    mappings=[]
    for order in ((0,1),(1,0)):
        if order==(1,0) and b[0]==b[1]:
            continue
        if any(a[i][0]!=b[j][0] for i,j in enumerate(order)):
            continue
        delta=[b[j][1]-a[i][1] for i,j in enumerate(order)]
        if max(map(abs,delta))>tolerance_bp:
            continue
        sides=[a[i][2]==b[j][2] for i,j in enumerate(order)]
        mappings.append(dict(B_endpoint_order=[j+1 for j in order],
            signed_B_minus_A_bp=delta,max_absolute_endpoint_distance_bp=max(map(abs,delta)),
            retained_side_matches=sides,orientation_compatible=all(sides)))
    return mappings


def _category(mappings):
    if any(m["orientation_compatible"] and m["max_absolute_endpoint_distance_bp"]==0 for m in mappings):
        return CLASSES[0]
    if any(m["orientation_compatible"] for m in mappings):
        return CLASSES[1]
    return CLASSES[2]


def _record_row(r):
    return dict(lineage_id=r["lineage_id"],edge_id=r["edge_id"],
        endpoints=[_endpoint_dict(x) for x in r["key"]],
        n_occurrences=r["n_occurrences"],n_path_records=r["n_path_records"])


def build_proximity(graph, *, tolerance_bp):
    """Enumerate all chromosome-compatible pairs inside an explicit window.

    Endpoint order is arbitrary. Sorting by chromosome and coordinate allows
    first-endpoint filtering even for same-chromosome swapped alignments:
    if either mapping has both distances <= T, sorted coordinates also do.
    Both admissible mappings are subsequently evaluated without assignment.
    """
    if type(tolerance_bp) is not int or not 0<=tolerance_bp<=MAX_TOLERANCE_BP:
        raise ValueError("Declare integer per-endpoint tolerance between 0 and 10000 bp.")
    sides,_,compared=_prepare(graph)
    index=defaultdict(list)
    for r in sides["B"].values():
        key=r["key"]
        index[(key[0][0],key[1][0])].append(r)
    for values in index.values():
        values.sort(key=lambda r:(r["key"],r["lineage_id"]))
    positions={k:[r["key"][0][1] for r in values] for k,values in index.items()}
    pairs=[]
    examined=0
    by_side={"A":defaultdict(Counter),"B":defaultdict(Counter)}
    for a in sorted(sides["A"].values(),key=lambda r:r["key"]):
        if not compared:
            break
        key=a["key"]
        chrom=(key[0][0],key[1][0])
        x=key[0][1]
        vals=index.get(chrom,[])
        coords=positions.get(chrom,[])
        lo,hi=bisect_left(coords,x-tolerance_bp),bisect_right(coords,x+tolerance_bp)
        examined+=hi-lo
        if examined>MAX_EXAMINED_PAIRS:
            raise ValueError("Candidate examination limit exceeded; use a smaller source group/window.")
        for b in vals[lo:hi]:
            mappings=_mappings(key,b["key"],tolerance_bp)
            if not mappings:
                continue
            category=_category(mappings)
            row=dict(A_lineage_id=a["lineage_id"],B_lineage_id=b["lineage_id"],
                A_edge_id=a["edge_id"],B_edge_id=b["edge_id"],relationship=category,
                mappings=mappings)
            pairs.append(row)
            if len(pairs)>MAX_CANDIDATE_PAIRS:
                raise ValueError("Candidate inventory limit exceeded; no partial inventory returned.")
            for side,r in (("A",a),("B",b)):
                by_side[side][r["lineage_id"]][category]+=1
    counts=Counter(p["relationship"] for p in pairs)
    if compared and counts[CLASSES[0]]!=graph["summary"]["n_shared_reported_junctions"]:
        raise ValueError("Exact oriented candidate count must equal exact graph agreement.")
    inventory={}
    for side in ("A","B"):
        rows=[]
        for r in sorted(sides[side].values(),key=lambda r:r["key"]):
            c=by_side[side][r["lineage_id"]]
            rows.append(dict(**_record_row(r),candidate_counts={k:c[k] if compared else None for k in CLASSES},
                n_candidates=sum(c.values()) if compared else None,
                status=(NOT_ASSESSED if not compared else
                        next((k for k in CLASSES if c[k]),NO_CANDIDATE))))
        inventory[side]=rows
    return dict(schema_version=1,scope=SCOPE,tolerance_bp=tolerance_bp,
        reference_assembly=graph["reference_assembly"],specimen_pairing=graph["specimen_pairing"],
        exploratory=graph["exploratory"],input_A=deepcopy(graph["input_A"]),input_B=deepcopy(graph["input_B"]),
        sources=deepcopy(graph["sources"]),
        canonical_graph_json_sha256=sha256(json.dumps(graph,sort_keys=True,separators=(",",":"),
                                                      allow_nan=False).encode()).hexdigest(),
        summary=dict(assessment_status="Compared" if compared else "Not assessed",
            n_junction_keys_A=len(inventory["A"]),n_junction_keys_B=len(inventory["B"]),
            n_candidate_pairs=len(pairs) if compared else None,
            exact_oriented_pairs=counts[CLASSES[0]] if compared else None,
            near_oriented_pairs=counts[CLASSES[1]] if compared else None,
            coordinate_near_orientation_discordant_pairs=counts[CLASSES[2]] if compared else None,
            n_A_keys_without_candidates=sum(not r["n_candidates"] for r in inventory["A"]) if compared else None,
            n_B_keys_without_candidates=sum(not r["n_candidates"] for r in inventory["B"]) if compared else None),
        junctions_A=inventory["A"],junctions_B=inventory["B"],pairs=pairs)


def _base(origin):
    if origin not in ("0-based inclusive","1-based inclusive","0-based half-open","1-based half-open"):
        raise ValueError("Origin sensitivity requires declared coordinate origins.")
    return int(origin.startswith("1-based"))


def compare_origin_scenarios(before,after,*,tolerance_bp):
    """Compare candidate identities by stable native transition lineage.

    Same group, sources, path records, native transition partitions and uniform
    declared shifts are required. If a changed declaration merges/splits a
    side's exact-key partition, no unique lineage mapping is asserted.
    """
    for field in ("reference_assembly","specimen_pairing","input_A","input_B"):
        if before[field]!=after[field]:
            raise ValueError("Origin scenarios have different source group declarations.")
    def source_rows(graph):
        return {s["source_id"]:{k:v for k,v in s.items() if k!="coordinate_declaration"}
                for s in graph["sources"]}
    def path_rows(graph):
        return {p["path_key"]:{k:v for k,v in p.items() if k!="junction_occurrences_by_relationship"}
                for p in graph["paths"]}
    if source_rows(before)!=source_rows(after) or path_rows(before)!=path_rows(after):
        raise ValueError("Origin scenarios have different native source or path inventories.")
    a,ta,comparable_a=_prepare(before)
    b,tb,comparable_b=_prepare(after)
    if set(ta)!=set(tb) or comparable_a!=comparable_b or any(set(a[s])!=set(b[s]) for s in ("A","B")):
        raise ValueError("Native junction lineage partition changed; no unique origin replay.")
    for lineage,(exit,entry,origin) in ta.items():
        new_exit,new_entry,new_origin=tb[lineage]
        if origin.endswith("inclusive")!=new_origin.endswith("inclusive"):
            raise ValueError("Changing endpoint inclusivity is not a coordinate-origin-only replay.")
        shift=_base(origin)-_base(new_origin)
        if ((exit[0],exit[1]+shift,exit[2])!=new_exit
                or (entry[0],entry[1]+shift,entry[2])!=new_entry):
            raise ValueError("Observed endpoint shift differs from declared origin conversion.")
    p0,p1=(build_proximity(g,tolerance_bp=tolerance_bp) for g in (before,after))
    by0,by1=({(r["A_lineage_id"],r["B_lineage_id"]):r["relationship"] for r in p["pairs"]}
             for p in (p0,p1))
    rows=[]
    for i,j in sorted(set(by0)|set(by1)):
        prior,next_ = by0.get((i,j),NO_CANDIDATE),by1.get((i,j),NO_CANDIDATE)
        rows.append(dict(A_lineage_id=i,B_lineage_id=j,before=prior,after=next_,
            category_changed=prior!=next_,
            exact_agreement_changed=(prior==CLASSES[0])!=(next_==CLASSES[0])))
    return dict(schema_version=1,scope=SCOPE,tolerance_bp=tolerance_bp,
        before=p0,after=p1,candidate_changes=rows,
        summary=dict(assessment_status="Compared" if comparable_a else "Not assessed",
            n_union_candidate_pairs=len(rows) if comparable_a else None,
            n_category_changes=sum(r["category_changed"] for r in rows) if comparable_a else None,
            n_exact_agreement_changes=sum(r["exact_agreement_changed"] for r in rows) if comparable_a else None))
