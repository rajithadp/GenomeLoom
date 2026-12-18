"""Presentation and selected-record comparison of native reported architectures.

No artificial cycles conversion, breakpoint graph reconstruction or caller
abundance conversion. Native traversal offsets can be displayed even when
the reference assembly or coordinate origin remains unresolved.
"""
from __future__ import annotations

from copy import deepcopy
import csv
import io
from pathlib import Path

from genomeloom.amplicon_matching import PROVENANCE
from genomeloom.architecture_compare import (
    _span_row, canonical_path, compare_normalized_geometry, normalize_spans,
)
from genomeloom.junction_disagreement import _ordered_spans, build_junction_disagreement
from genomeloom.junction_reconciliation_evidence import build_junction_query_plan
from genomeloom.unified_architecture import (
    CYCLES_CALLERS, HALF_OPEN_ORIGINS, INCLUSIVE_ORIGINS,
    build_cycles_inventory, build_decoil_inventory, read_source,
)

CALLERS = ("Decoil", *CYCLES_CALLERS)
SCOPE = (
    "Native caller-reported paths only. Length and path-relative offsets preserve "
    "reported occurrences without inferring the original reference coordinate origin. "
    "Native abundance values remain distinct. Coordinate-based comparison requires "
    "explicit compatible declarations; agreement is not read support, caller accuracy, "
    "consensus or physical ecDNA localisation."
)

# Independent invented demonstration: same cyclic traversal described with a
# split interval, different cycle start, reversed whole traversal and repeat.
DEMO_CYCLES = (
    b"Segment 1 chr8 1001 2000\nSegment 2 chr11 3001 3500\n"
    b"Cycle=4;Copy_count=03.500;Segments=1+,2-,1+\n"
)
DEMO_BED = (
    b"#chr\tstart\tend\tcirc_id\tfragment_id\tstrand\tcoverage\testimated_proportions\n"
    b"chr8\t1000\t1500\t0\t93.101\t-\t02.00\t109\n"
    b"chr8\t1000\t2000\t0\trepeat\t-\t5\t109\n"
    b"chr11\t3000\t3500\t0\t7\t+\t6\t109\n"
    b"chr8\t1500\t2000\t0\t93.105\t-\t2\t109\n"
    b"chr8\t1001\t2001\t18\tother\t+\t4\t52\n"
)
DEMO_SUMMARY = (
    b"circ_id\tchr_origin\tsize(MB)\tlabel\ttopology_idx\ttopology_name\testimated_proportions\n"
    b"0\tchr8\t0.0025\tecDNA\t4\tmulti_chr\t109\n"
    b"18\tchr8\t0.001\tecDNA\t1\tsingle_chr\t52\n"
)


def allowed_origins(caller):
    if caller not in CALLERS:
        raise ValueError("Select a supported native caller format.")
    return HALF_OPEN_ORIGINS if caller == "Decoil" else INCLUSIVE_ORIGINS


def load_native_files(path, *, caller, summary_path=None, assembly=None, sample=None,
                      origin=None, origin_status="Unresolved", evidence_note=None):
    """Read only explicitly named local output files, using bounded raw reads."""
    allowed_origins(caller)
    local=Path(path).expanduser()
    if not local.is_file():
        raise ValueError("Select an existing local reconstruction file.")
    raw=read_source(local)
    opts=dict(file_name=local.name,assembly=assembly,sample=sample,origin=origin,
              origin_status=origin_status,evidence_note=evidence_note)
    if caller=="Decoil":
        summary=Path(summary_path).expanduser() if summary_path else None
        if summary is not None and not summary.is_file():
            raise ValueError("Selected Decoil summary file does not exist.")
        return build_decoil_inventory(raw,summary_raw=read_source(summary) if summary else None,
                                      summary_name=summary.name if summary else "summary.txt",**opts)
    if summary_path:
        raise ValueError("The optional native summary is for Decoil only.")
    return build_cycles_inventory(raw,caller=caller,**opts)


def demo_inventory(caller):
    note="Invented fixture coordinates defined by GenomeLoom; not biological data."
    opts=dict(assembly="Synthetic",sample="Invented",origin_status="User-attested origin",evidence_note=note)
    if caller=="Decoil":
        return build_decoil_inventory(DEMO_BED,file_name="invented_reconstruct.bed",
            summary_raw=DEMO_SUMMARY,summary_name="invented_summary.txt",origin=HALF_OPEN_ORIGINS[0],**opts)
    if caller in CYCLES_CALLERS:
        return build_cycles_inventory(DEMO_CYCLES,caller=caller,file_name="invented_cycles.txt",
                                      origin="1-based inclusive",**opts)
    raise ValueError("Unknown demonstration caller.")


def source_details(inventory):
    source=inventory["source"]
    native=source["reconstruction_source"] if source["format"]=="Decoil reconstruction TSV" else source
    out=dict(caller=inventory["declared_caller"],sample=inventory["declared_sample"],
             assembly=inventory["declared_assembly"],coordinate_declaration=deepcopy(inventory["coordinate_declaration"]),
             file=native["file"],raw_file_sha256=native["raw_file_sha256"],bytes=native["bytes"],
             n_reported_paths=inventory["n_paths"])
    summary=source.get("summary_source")
    out["summary_source"]={k:summary[k] for k in ("file","raw_file_sha256","bytes")} if summary is not None else None
    return out


def selected_path(inventory, record_id):
    hits=[p for p in inventory["paths"] if p["record_id"]==record_id]
    if len(hits)!=1:
        raise ValueError("Select an existing unique native record ID.")
    return hits[0]


def path_rows(inventory, record_id):
    """Exact source-coordinate occurrences plus path-relative half-open offsets.

    Decoil end-minus-start and AA/CoRAL inclusive-length conventions remain
    distinct. Unresolved absolute coordinates never prevent a native plot.
    """
    p=selected_path(inventory,record_id)
    caller=inventory["declared_caller"]
    if caller not in CALLERS:
        raise ValueError("Unsupported native caller.")
    rows=[]
    offset=0
    normalized=p["geometry"]["ordered_occurrences"] if p["geometry"] is not None else None
    if normalized is not None and len(normalized)!=len(p["native_occurrences"]):
        raise ValueError("Native/normalized fragment inventory differs.")
    for i,r in enumerate(p["native_occurrences"],1):
        length=r["source_end"]-r["source_start"]+int(caller!="Decoil")
        if length<=0 or r["occurrence"]!=i:
            raise ValueError("Invalid native path occurrence length/order.")
        row=dict(record_id=p["record_id"],occurrence=i,fragment_id=r["fragment_id"],
                 chromosome=r["chrom"],source_start=r["source_start"],source_end=r["source_end"],
                 strand=r["orientation"],length_bp=length,path_start0=offset,path_end0=offset+length,
                 source_line=r["source_line"])
        if caller=="Decoil":
            row.update(reported_fragment_coverage=r["raw_fields"]["coverage"],
                       reported_estimated_proportion=r["raw_fields"]["estimated_proportions"])
        if normalized is not None:
            n=normalized[i-1]
            if ((n["occurrence"],n["chrom"],n["orientation"],n["path_start0"],n["path_end0"])
                    !=(i,r["chrom"],r["orientation"],offset,offset+length)):
                raise ValueError("Native and normalized path offset replay differs.")
            row.update(reference_start0=n["reference_start0"],reference_end0=n["reference_end0"])
        rows.append(row)
        offset+=length
    if len(rows)!=p["n_fragment_occurrences"] or offset!=p["traversal_length_bp"]:
        raise ValueError("Native reported path inventory differs from traversal accounting.")
    return rows


def path_inventory_table(inventory):
    caller=inventory["declared_caller"]
    rows=[]
    for p in inventory["paths"]:
        r=dict(record=p["record_id"],topology=p["reported_topology"],
               traversal_bp=p["traversal_length_bp"],fragment_occurrences=p["n_fragment_occurrences"])
        if caller=="Decoil":
            meta=p["native_metadata"]
            r.update(reported_estimated_proportions="; ".join(p["abundance"]["raw_values"]),
                     summary_status=meta["summary_status"],summary_size_status=meta["summary_size_status"])
        else:
            r["reported_copy_count"]="; ".join(p["abundance"]["raw_values"])
        rows.append(r)
    return rows


def path_tsv(inventory, record_id):
    rows=path_rows(inventory,record_id)
    f=io.StringIO(newline="")
    writer=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter="\t")
    writer.writeheader()
    writer.writerows(rows)
    return f.getvalue()


def _subset(inventory, record_id):
    path=selected_path(inventory,record_id)
    # Do not rewrite the native source or synthesize an amplicon graph.
    return dict(inventory,paths=[path],n_paths=1,n_fragment_occurrences=path["n_fragment_occurrences"])


def _normalized(inventory, path):
    _,_,spans=_ordered_spans(path,inventory["coordinate_declaration"]["origin"])
    norm=normalize_spans(spans,path["circular"],expected_length=path["traversal_length_bp"])
    if ([_span_row(s) for s in norm]!=path["geometry"]["normalized_blocks"]
            or [_span_row(s) for s in canonical_path(norm,path["circular"])]
            !=path["geometry"]["canonical_blocks"]):
        raise ValueError("Normalized geometry was not retained exactly.")
    return norm


def compare_native_paths(a,b,*,record_a,record_b,specimen_pairing,confirmed,proximity_bp):
    """Compare two explicitly selected paths via native adapters, not fake AA files."""
    if confirmed is not True:
        raise ValueError("Acknowledge supported reference assembly, origin and specimen declarations.")
    if specimen_pairing not in PROVENANCE:
        raise ValueError("Declare specimen pairing status.")
    pa,pb=selected_path(a,record_a),selected_path(b,record_b)
    # Reuse the cross-caller gate (different callers, same known assembly,
    # nonempty explicit sample labels, declared origin), exact native incidence
    # replay and structural-only read-query planning.
    graph=build_junction_disagreement([_subset(a,record_a)],[_subset(b,record_b)],
                                       specimen_pairing=specimen_pairing,acknowledged=True)
    plan=build_junction_query_plan(graph,proximity_bp=proximity_bp)
    m,coverage,junctions,_,_=compare_normalized_geometry(_normalized(a,pa),_normalized(b,pb),
        circular_a=pa["circular"],circular_b=pb["circular"],
        length_a=pa["traversal_length_bp"],length_b=pb["traversal_length_bp"])
    if m["shared_unique_junctions"]!=graph["summary"]["n_shared_reported_junctions"]:
        raise ValueError("Selected-path geometry and native junction incidence disagree.")
    return dict(schema_version=1,scope=SCOPE,inputs=dict(A=source_details(a),B=source_details(b)),
                specimen_pairing=specimen_pairing,exploratory=graph["exploratory"],
                path_A=deepcopy(pa),path_B=deepcopy(pb),metrics=m,reference_multiplicity=coverage,
                oriented_junctions=junctions,junction_graph=graph,query_plan=plan,
                BAM_assessment="Not_requested")
