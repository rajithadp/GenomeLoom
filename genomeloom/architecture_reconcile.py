"""All-pairs comparison and exact equivalence classes of reported traversals.

No assignment, threshold, optimal pairing, caller ranking or biological
inference is performed. Duplicate exact representations remain separate
reported path records within their common equivalence class.
"""
from __future__ import annotations

from collections import Counter, defaultdict
from dataclasses import dataclass
import hashlib
import json

from genomeloom.amplicons import parse_cycles
from genomeloom.path_annotations import ORIGINS, fragment_positions
from genomeloom.architecture_compare import (
    ASSEMBLIES, SCOPE, normalize_path, canonical_path, breakpoint_occurrences,
    _coverage, _span_row,
)

MAX_PAIRS = 10000
MAX_TOTAL_FRAGMENTS = 100000
MAX_WORK = 5000000
RELATIONSHIPS = (
    "Exact normalized traversal",
    "Same nonempty junction multiset",
    "Shared oriented junction",
    "Reference overlap only",
    "No shared reference or junction",
)
RECONCILIATION_SCOPE = SCOPE + (
    " All Cartesian path pairs are compared. Exact classes preserve duplicate report records; "
    " non-exact overlap is not a match assignment, and absent reported counterparts do not establish "
    " biological absence."
)


@dataclass
class _Prepared:
    path: object
    canon: tuple
    junctions: Counter
    blocks: int
    coverage: list
    unique_bp: int
    origin: str
    group: int = 0


def _prepare(path,origin):
    spans=normalize_path(path,origin)
    runs,metrics=_coverage(spans,())
    if metrics["A_traversal_bp"]!=path.length_bp:
        raise ValueError("Reference profile traversal length mismatch.")
    return _Prepared(path,canonical_path(spans,path.circular),breakpoint_occurrences(spans,path.circular),
                     len(spans),runs,metrics["A_unique_reference_bp"],origin)


def _shared_coverage(a,b):
    """Intersect precomputed, disjoint reference multiplicity runs in linear time."""
    i=j=shared=shared_occ=0
    while i<len(a) and j<len(b):
        x,y=a[i],b[j]
        if x["chrom"]<y["chrom"]:
            i+=1
            continue
        if x["chrom"]>y["chrom"]:
            j+=1
            continue
        length=max(0,min(x["end0"],y["end0"])-max(x["start0"],y["start0"]))
        shared+=length
        shared_occ+=length*min(x["A_occurrences"],y["A_occurrences"])
        if x["end0"]<=y["end0"]:
            i+=1
        if y["end0"]<=x["end0"]:
            j+=1
    return shared,shared_occ


def _metrics(a,b):
    shared,occ=_shared_coverage(a.coverage,b.coverage)
    u,v=a.unique_bp,b.unique_bp
    p,q=a.path.length_bp,b.path.length_bp
    ja,jb=a.junctions,b.junctions
    common=len(ja.keys() & jb.keys())
    shared_junction_occ=sum((ja & jb).values())
    union=len(ja)+len(jb)-common
    exact=a.group==b.group
    m=dict(A_unique_reference_bp=u,B_unique_reference_bp=v,shared_unique_reference_bp=shared,
           A_only_reference_bp=u-shared,B_only_reference_bp=v-shared,
           A_traversal_bp=p,B_traversal_bp=q,shared_multiplicity_bp=occ,
           A_excess_multiplicity_bp=p-occ,B_excess_multiplicity_bp=q-occ,
           unique_reference_jaccard=shared/(u+v-shared),multiplicity_jaccard=occ/(p+q-occ),
           same_reported_topology=a.path.circular==b.path.circular,
           exact_normalized_traversal=exact,A_normalized_blocks=a.blocks,B_normalized_blocks=b.blocks,
           A_unique_junctions=len(ja),B_unique_junctions=len(jb),shared_unique_junctions=common,
           A_junction_occurrences=sum(ja.values()),B_junction_occurrences=sum(jb.values()),
           shared_junction_occurrences=shared_junction_occ,junction_multiset_equal=ja==jb,
           junction_set_jaccard=common/union if union else None)
    if exact and not (ja==jb and m["unique_reference_jaccard"]==m["multiplicity_jaccard"]==1):
        raise ValueError("Exact class conflicts with reference or oriented junction metrics.")
    if exact:
        category=RELATIONSHIPS[0]
    elif ja and ja==jb:
        category=RELATIONSHIPS[1]
    elif common:
        category=RELATIONSHIPS[2]
    elif shared:
        category=RELATIONSHIPS[3]
    else:
        category=RELATIONSHIPS[4]
    return dict(A_path_id=a.path.id,B_path_id=b.path.id,A_group_id=a.group,B_group_id=b.group,
                relationship=category,**m)


def reconcile_paths(paths_a,paths_b,*,origin_a,origin_b,assembly_a,assembly_b,sample_a,sample_b,confirmed):
    """Return all pairs, canonical equivalence classes, and per-input path inventories.

    Comparisons are unweighted by caller-reported copy counts; group cardinality
    counts records, not molecules. Empty inventories yield no assessed matches.
    """
    if not confirmed or not sample_a or not sample_b or not sample_a.strip() or sample_a.strip()!=sample_b.strip():
        raise ValueError("Confirm the same sample for both compared inputs.")
    if assembly_a not in ASSEMBLIES or assembly_a!=assembly_b:
        raise ValueError("Declare the same supported reference assembly for both inputs.")
    if origin_a not in ORIGINS or origin_b not in ORIGINS:
        raise ValueError("Declare both original coordinate origins explicitly.")
    aa=sorted(paths_a,key=lambda p:p.id)
    bb=sorted(paths_b,key=lambda p:p.id)
    if len({p.id for p in aa})!=len(aa) or len({p.id for p in bb})!=len(bb):
        raise ValueError("Path IDs must be unique within each input.")
    n_pairs=len(aa)*len(bb)
    if n_pairs>MAX_PAIRS:
        raise ValueError(f"{n_pairs:,} Cartesian pairs exceed the {MAX_PAIRS:,} pair limit; no partial matrix produced.")
    if sum(len(p.fragments) for p in aa+bb)>MAX_TOTAL_FRAGMENTS:
        raise ValueError(f"Combined fragment inventory exceeds {MAX_TOTAL_FRAGMENTS:,}; no partial matrix produced.")
    a=[_prepare(p,origin_a) for p in aa]
    b=[_prepare(p,origin_b) for p in bb]
    # Bound total reference-profile, junction and length traversal work before comparing.
    work=lambda rows:sum(len(x.coverage)+len(x.junctions)+len(x.canon) for x in rows)
    if len(b)*work(a)+len(a)*work(b)>MAX_WORK:
        raise ValueError("Comparison exceeds the profile traversal work limit; no partial matrix produced.")
    classes=defaultdict(lambda: {"A":[],"B":[]})
    for side,rows in (("A",a),("B",b)):
        for p in rows:
            classes[(p.path.circular,p.canon)][side].append(p)
    groups=[]
    for group_id,((cyclic,canon),members) in enumerate(sorted(classes.items()),1):
        ids={side:[p.path.id for p in members[side]] for side in ("A","B")}
        for p in members["A"]+members["B"]:
            p.group=group_id
        na,nb=len(ids["A"]),len(ids["B"])
        status=("One-to-one exact class" if na==nb==1 else
                "Non-unique exact class" if na and nb else "A only" if na else "B only")
        groups.append(dict(group_id=group_id,topology="Reported cyclic path" if cyclic else "Reported linear path",
                           status=status,A_path_ids=ids["A"],B_path_ids=ids["B"],A_records=na,B_records=nb,
                           canonical_blocks=[_span_row(s) for s in canon]))
    by_group={g["group_id"]:g for g in groups}
    pairs=[]
    counts_a=defaultdict(Counter)
    counts_b=defaultdict(Counter)
    for x in a:
        for y in b:
            r=_metrics(x,y)
            pairs.append(r)
            counts_a[x.path.id][r["relationship"]]+=1
            counts_b[y.path.id][r["relationship"]]+=1

    def inventory(rows,other,side,counts):
        opposite="B" if side=="A" else "A"
        out=[]
        for x in rows:
            g=by_group[x.group]
            candidate_ids=g[opposite+"_path_ids"]
            if not other:
                status="No comparison paths reported"
            elif not candidate_ids:
                status="No exact counterpart"
            else:
                status=g["status"]
            c=counts[x.path.id]
            out.append(dict(path_id=x.path.id,group_id=x.group,topology=x.path.topology,
                            length_bp=x.path.length_bp,reported_copy_count=x.path.copy_count,
                            unique_reference_bp=x.unique_bp,original_fragment_occurrences=len(x.path.fragments),
                            normalized_blocks=x.blocks,junction_occurrences=sum(x.junctions.values()),
                            unique_junctions=len(x.junctions),status=status,exact_candidate_ids=list(candidate_ids),
                            relationship_counts={k:c[k] for k in RELATIONSHIPS},
                            source_tokens=list(x.path.source_tokens),coordinate_origin=x.origin,
                            original_fragments=fragment_positions(x.path,x.origin)))
        return out

    inv_a=inventory(a,b,"A",counts_a)
    inv_b=inventory(b,a,"B",counts_b)
    gc=Counter(g["status"] for g in groups)
    rc=Counter(p["relationship"] for p in pairs)
    shared=gc["One-to-one exact class"]+gc["Non-unique exact class"]
    assessed=bool(a and b)
    summary=dict(assessment_status="Compared" if assessed else "No comparison path pairs",
                 n_paths_A=len(a),n_paths_B=len(b),n_pairs=n_pairs,
                 n_exact_classes_A=shared+gc["A only"],n_exact_classes_B=shared+gc["B only"],
                 n_shared_exact_classes=shared,n_one_to_one_exact_classes=gc["One-to-one exact class"],
                 n_nonunique_exact_classes=gc["Non-unique exact class"],
                 n_A_only_exact_classes=gc["A only"],n_B_only_exact_classes=gc["B only"],
                 n_A_paths_with_exact_counterpart=sum(bool(x["exact_candidate_ids"]) for x in inv_a),
                 n_B_paths_with_exact_counterpart=sum(bool(x["exact_candidate_ids"]) for x in inv_b),
                 n_A_paths_without_exact_counterpart=sum(not x["exact_candidate_ids"] for x in inv_a) if assessed else None,
                 n_B_paths_without_exact_counterpart=sum(not x["exact_candidate_ids"] for x in inv_b) if assessed else None,
                 exact_class_set_equal=(not gc["A only"] and not gc["B only"]) if assessed else None,
                 exact_class_record_multiset_equal=all(g["A_records"]==g["B_records"] for g in groups) if assessed else None,
                 pair_relationship_counts={k:rc[k] for k in RELATIONSHIPS})
    if (len(pairs)!=n_pairs or sum(rc.values())!=n_pairs or
            rc[RELATIONSHIPS[0]]!=sum(g["A_records"]*g["B_records"] for g in groups)):
        raise ValueError("Reconciliation pair inventory mismatch.")
    return dict(schema_version=1,scope=RECONCILIATION_SCOPE,reference_assembly=assembly_a,
                declared_sample=sample_a.strip(),pairing_confirmed=True,summary=summary,
                paths_A=inv_a,paths_B=inv_b,exact_classes=groups,pairs=pairs)


def build_reconciliation(text_a,text_b,*,caller_a,caller_b,file_a,file_b,origin_a,origin_b,
                         assembly_a,assembly_b,sample_a,sample_b,confirmed,raw_sha256_a=None,raw_sha256_b=None):
    """Retain whole-input provenance alongside the complete, bounded pair inventory."""
    a=parse_cycles(text_a,source=caller_a,assembly=assembly_a)
    b=parse_cycles(text_b,source=caller_b,assembly=assembly_b)
    r=reconcile_paths(a.paths,b.paths,origin_a=origin_a,origin_b=origin_b,assembly_a=assembly_a,
                      assembly_b=assembly_b,sample_a=sample_a,sample_b=sample_b,confirmed=confirmed)
    r["inputs"]={}
    for side,text,caller,file,origin,raw in (("A",text_a,caller_a,file_a,origin_a,raw_sha256_a),
                                             ("B",text_b,caller_b,file_b,origin_b,raw_sha256_b)):
        r["inputs"][side]=dict(declared_caller=caller,file=file,original_coordinate_origin=origin,
                              raw_file_sha256=raw,decoded_text_sha256=hashlib.sha256(text.encode("utf-8")).hexdigest())
    r["identical_decoded_input_text"]=text_a==text_b
    return json.loads(json.dumps(r,allow_nan=False))
