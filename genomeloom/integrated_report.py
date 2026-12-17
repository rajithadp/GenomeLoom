"""Compose existing amplicon audits without a composite score or biological call."""
from __future__ import annotations

from collections import Counter
import csv
from dataclasses import asdict
from hashlib import sha256
from html import escape
import io
import json
from pathlib import Path
import gzip
import zipfile

from genomeloom import __version__
from genomeloom.amplicons import parse_cycles, fragment_rows
from genomeloom.breakpoint_graph import parse_graph
from genomeloom.copy_number_flow import (
    audit_copy_number_flow, TIGHT_ABS, TIGHT_REL, REVIEW_ABS, REVIEW_REL,
)
from genomeloom.graph_consistency import GraphIndex, audit_path
from genomeloom.graph_read_evidence import ORIGINS, graph_text_sha256
from genomeloom.path_annotations import parse_features, project_features
from genomeloom.path_read_evidence import plan_path_evidence, profile_path_evidence
from genomeloom.junction_evidence import Settings
from genomeloom.classifier_profiles import SCOPE as CLASSIFIER_SCOPE, match_profile_file
from genomeloom.classifier_feature_report import build_feature_section, feature_report_tables

SCOPE = ("Research inspection of caller-reported paths, numerical allocation and pairwise alignment "
         "evidence only. No independent reconstruction, read realignment, full-path phasing, "
         "functional regulatory inference, ecDNA score or physical ecDNA classification.")


def read_annotation_file(filename, fmt, track):
    """Parse local text/gzip and hash original file bytes; no alias inference."""
    path = Path(filename).expanduser()
    before = path.stat()
    digest = sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            digest.update(chunk)
    opener = gzip.open if path.name.lower().endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8-sig") as f:
        features = parse_features(f, fmt, track)
    after = path.stat()
    if (before.st_size, before.st_mtime_ns, before.st_ino) != (after.st_size, after.st_mtime_ns, after.st_ino):
        raise ValueError("Annotation file changed during import.")
    return features, dict(file=path.name, format=fmt, track=track, bytes=before.st_size,
                          raw_file_sha256=digest.hexdigest(), n_records=len(features))


def _selected_groups(groups, fragments, junctions, path):
    """Count selected-path traversals without replacing all-path demand."""
    by_line = {int(line): i for i,g in enumerate(groups)
               for line in g["graph_lines"].split(";")}
    count = Counter()
    for row in fragments:
        for line in row["graph_sequence_lines"].split(";"):
            count[by_line[int(line)]] += 1
    for row in junctions:
        ids = {by_line[int(line)] for line in row["candidate_graph_lines"].split(";")}
        if len(ids) != 1:
            raise ValueError("Junction does not map to a single pooled capacity group.")
        count[next(iter(ids))] += 1
    return [dict(g, selected_path_id=path.id, selected_path_traversals=count[i],
                 selected_path_demand=count[i]*path.copy_count)
            for i,g in enumerate(groups) if count[i]]


def build_amplicon_report(cycles_text, graph_text, *, cycles_file, graph_file,
                          assembly, path_id=None, origin=None, sample=None,
                          annotation_files=(), annotation_assembly=None,
                          demo_annotations=(), bam_path=None, bam_sample=None,
                          bam_assembly=None, confirmed=False, settings=Settings(),
                          max_unique_junctions=50, progress=None,
                          classifier_file=None, classifier_amplicon=None, classifier_assembly=None,
                          classifier_version=None, classifier_confirmed=False,
                          include_classifier_features=False):
    """Create one immutable JSON-compatible snapshot by invoking established audits.

    Flow is always evaluated across ALL reported paths. Optional tracks and BAM
    scans are separately assessed, and failures never become zero support.
    Origin and compatibility declarations are required for external overlays.
    The optional feature section discovers only the conventional siblings of
    the matched local classifier profile, without new pairing declarations.
    """
    cycles = parse_cycles(cycles_text, source="AmpliconArchitect", assembly=assembly)
    graph = parse_graph(graph_text, assembly=assembly)
    if origin is not None and origin not in ORIGINS:
        raise ValueError("Declare a supported paired-input coordinate origin.")
    if cycles.paths:
        path = next((p for p in cycles.paths if p.id == path_id), None)
        if path is None:
            raise ValueError("Select an existing path ID.")
    else:
        if path_id is not None:
            raise ValueError("No reported paths to select.")
        path = None
    if demo_annotations and assembly != "Synthetic":
        raise ValueError("Invented annotation tracks require synthetic inputs.")
    if (annotation_files or bam_path) and (
            not confirmed or not sample or not sample.strip()
            or assembly not in ("GRCh37","GRCh38") or origin not in ORIGINS):
        raise ValueError("External evidence requires confirmed pairing, sample, assembly and coordinate origin.")
    if annotation_files and annotation_assembly != assembly:
        raise ValueError("Annotation and paired-input assemblies must match.")
    if bam_path and (bam_assembly != assembly or not bam_sample or bam_sample.strip() != sample.strip()):
        raise ValueError("BAM and paired-input sample/assembly declarations must match.")
    if not path and (annotation_files or demo_annotations or bam_path):
        raise ValueError("No reported path for annotation or BAM inspection.")
    sample = sample.strip() if sample else None
    if classifier_file and (
            not classifier_confirmed or not sample or not classifier_amplicon
            or not classifier_amplicon.strip() or assembly not in ("GRCh37", "GRCh38")
            or classifier_assembly != assembly):
        raise ValueError("External classifier import requires exact sample/amplicon declarations, matching assembly and confirmation.")
    report = dict(schema_version=2, genomeloom_version=__version__, scope=SCOPE,
                  provenance=dict(cycles_file=cycles_file, graph_file=graph_file,
                                  cycles_text_sha256=graph_text_sha256(cycles_text),
                                  graph_text_sha256=graph_text_sha256(graph_text),
                                  reference_assembly=assembly, coordinate_origin=origin,
                                  declared_sample=sample, external_compatibility_confirmed=bool(confirmed),
                                  synthetic=assembly=="Synthetic"),
                  reconstruction=dict(caller_format="AmpliconArchitect-compatible",
                                      n_paths=len(cycles.paths), n_graph_edges=len(graph.edges),
                                      n_source_intervals=len(cycles.intervals)),
                  selected_path=None)
    report["classifier"] = (match_profile_file(
        classifier_file, sample=sample, amplicon_number=classifier_amplicon.strip(),
        assembly=classifier_assembly,
        classifier_version=(classifier_version or "").strip() or None)
        if classifier_file else dict(status="Not_requested", scope=CLASSIFIER_SCOPE,
                                     reported_row=None, warnings=[], error=None))
    if classifier_file:
        report["classifier"]["pairing_confirmed"] = True
    if include_classifier_features:
        report["schema_version"] = 3
        report["classifier_features"] = build_feature_section(
            classifier_file, report["classifier"], path, origin=origin,
            assembly=assembly, graph_name=graph_file)
    index=GraphIndex(graph)
    summaries=[]
    selected_fragments,selected_junctions=[],[]
    for p in cycles.paths:
        summary, fragments, junctions=audit_path(index,cycles_file,p)
        summaries.append(summary)
        if path and p.id==path.id:
            selected_fragments,selected_junctions=fragments,junctions
            report["selected_path"]=dict(summary,source_tokens=list(p.source_tokens),
                                         linear_path_rotated=p.linear_path_rotated,
                                         caller_metadata=dict(p.metadata), ordered_fragments=fragment_rows(p))
    report["structure"]=dict(status=("Assessed" if path else "No_reported_paths"),
                             all_path_summaries=summaries, fragment_checks=selected_fragments,
                             junction_checks=selected_junctions,
                             closure_checks=[r for r in selected_junctions if r["check_type"]=="Circular_closure"])
    flow=dict(status="Not_assessed", error=None, summary=None, groups=[], vertices=[], selected_groups=[],
              scope="All reported paths; selected group contribution is shown separately.",
              tolerances=dict(strict_absolute=TIGHT_ABS,strict_relative=TIGHT_REL,
                              review_absolute=REVIEW_ABS,review_relative=REVIEW_REL))
    try:
        if not graph.sequence_edges:
            raise ValueError("No reported sequence edges.")
        f,g,v=audit_copy_number_flow(cycles,graph,cycles_file)
        selected=_selected_groups(g,selected_fragments,selected_junctions,path) if path else []
        flow.update(status=f["status"],summary=f,groups=g,vertices=v,selected_groups=selected)
    except (ValueError,OverflowError) as exc:
        flow["error"]=str(exc)
    report["flow"]=flow
    ann=dict(status="Not_requested" if path else "No_reported_paths",declared_assembly=assembly if demo_annotations else annotation_assembly,tracks=[],
             fragment_map=[],pieces=[],summaries=[])
    if annotation_files or demo_annotations:
        features=[]
        for filename,fmt,track in annotation_files:
            try:
                ff,meta=read_annotation_file(filename,fmt,track)
            except (OSError,ValueError,UnicodeError,EOFError) as exc:
                ann["tracks"].append(dict(file=Path(filename).name,format=fmt,track=track,
                                          status="Not_assessed",error=str(exc),n_records=None))
                continue
            ann["tracks"].append(dict(meta,status="Imported",error=None))
            features.extend(ff)
        for text,fmt,track in demo_annotations:
            ff=parse_features(io.StringIO(text),fmt,track)
            ann["tracks"].append(dict(file="invented demonstration",format=fmt,track=track,
                                      decoded_text_sha256=graph_text_sha256(text),n_records=len(ff),
                                      status="Imported",error=None))
            features.extend(ff)
        if features:
            try:
                f,p,s=project_features(path,features,origin=origin,path_assembly=assembly,
                                       annotation_assembly=assembly if demo_annotations else annotation_assembly)
            except ValueError as exc:
                ann.update(status="Not_assessed",error=str(exc))
            else:
                ann.update(status="Assessed" if all(t["status"]=="Imported" for t in ann["tracks"]) else "Partially_assessed",
                           fragment_map=f,pieces=p,summaries=s)
                chroms={r["chrom"] for r in f}
                for track in ann["tracks"]:
                    if track["status"]!="Imported":
                        continue
                    present=[x for x in features if x.track==track["track"]]
                    hits=[r for r in s if r["track"]==track["track"]]
                    track.update(status="Projected",n_overlapping_records=len(hits),
                                 n_full_reference_coverage=sum(x["full_reference_coverage"] for x in hits),
                                 n_projected_pieces=sum(x["track"]==track["track"] for x in p),
                                 exact_chromosome_match=any(x.chrom in chroms for x in present))
        else:
            ann["status"]="Not_assessed"
    for track in ("Genes","Regulatory intervals"):
        if not any(t["track"]==track for t in ann["tracks"]):
            ann["tracks"].append(dict(track=track,status="Not_requested" if path else "No_reported_paths"))
    report["annotations"]=ann
    reads=dict(status="Not_requested" if path else "No_reported_paths",error=None,plan=None,profile=None)
    if path and origin is not None:
        plan=plan_path_evidence(graph,path,origin,cycles_file=cycles_file)
        reads["plan"]=plan
        if not plan["scans"]:
            reads["status"]="No_eligible_junctions"
        elif bam_path:
            try:
                profile=profile_path_evidence(plan,bam_path,settings,
                                              max_unique_junctions=max_unique_junctions,progress=progress)
            except (OSError,ValueError,RuntimeError,ImportError) as exc:
                reads.update(status="Not_assessed",error=str(exc))
            else:
                profile.update(declared_sample=bam_sample.strip(),declared_assembly=bam_assembly)
                completed=profile["totals"]["n_completed"]
                reads.update(profile=profile,status=("Not_assessed" if not completed else
                                                      "Assessed" if completed==profile["totals"]["n_unique_junctions"]
                                                      else "Partially_assessed"))
    if bam_path:
        reads.update(requested_bam=Path(bam_path).name,requested_settings=asdict(settings),
                     declared_bam_sample=bam_sample.strip(),declared_bam_assembly=bam_assembly,
                     max_unique_junctions=max_unique_junctions)
    report["reads"]=reads
    # Round-trip normalizes tuples and rejects non-finite arithmetic rather
    # than exporting ambiguous invalid JSON.
    return json.loads(json.dumps(report,allow_nan=False))


def report_summary(report):
    """Human-readable factual rows; no aggregate confidence or pass score."""
    p=report["selected_path"]
    structure=report["structure"]; flow=report["flow"]; ann=report["annotations"]; reads=report["reads"]
    f=flow["summary"]; profile=reads["profile"]; t=profile["totals"] if profile else None
    rows=[
        ("Reported topology",p["topology"] if p else "No reported paths"),
        ("Path ID",p["path_id"] if p else None),
        ("Reported path length (bp)",p["length_bp"] if p else None),
        ("Reported path copy count",p["path_copy_count"] if p else None),
        ("Structural assessment",structure["status"]),
        ("Selected path graph consistent",p["graph_consistent"] if p else None),
        ("Selected path present junction checks",f'{p["present_junctions"]}/{p["n_junction_checks"]}' if p else None),
        ("Circular closure in graph",structure["closure_checks"][0]["status"] if structure["closure_checks"] else "Not applicable"),
        ("Copy-number flow (all paths)",flow["status"]),
        ("All-path overallocated groups (review)",f["n_overallocated_review"] if f and f["n_paths"] else None),
        ("Groups used by selected path overallocated (review)",sum(g["review_status"]=="Overallocated" for g in flow["selected_groups"]) if f and p else None),
        ("Negative-capacity groups (all paths)",f["n_negative_capacity_groups"] if f else None),
        ("Annotation projection",ann["status"]),
        ("Read profile",reads["status"]),
        ("Eligible unique junctions planned",len(reads["plan"]["scans"]) if reads["plan"] is not None else None),
        ("Unique junction scans completed",t["n_completed"] if t else None),
        ("Unique junctions with observed partner",t["n_observed_partner_junctions"] if t and t["n_completed"] else None),
        ("Unique junctions with SA-only candidates",t["n_SA_only_junctions"] if t and t["n_completed"] else None),
        ("Unique junctions with no candidates detected",t["n_no_candidate_junctions"] if t and t["n_completed"] else None),
        ("Distinct candidate read keys across completed scans",t["n_unique_candidate_keys_across_completed_scans"] if t and t["n_completed"] else None),
    ]
    classifier = report.get("classifier", {})
    if classifier.get("status", "Not_requested") != "Not_requested":
        raw = classifier.get("reported_row") or {}
        rows.extend([
            ("External classifier (amplicon level)", classifier["status"]),
            ("Classifier-reported decomposition class (amplicon)", raw.get("amplicon_decomposition_class") or None),
            ("Classifier-reported ecDNA+ (amplicon)", raw.get("ecDNA+") or None),
            ("Classifier-reported BFB+ (amplicon)", raw.get("BFB+") or None),
            ("Classifier-reported FAN+ (amplicon)", raw.get("FAN+") or None),
        ])
    feature_section = report.get("classifier_features")
    if feature_section:
        run = feature_section["feature_run"]
        overlaps = feature_section["selected_path_overlaps"]
        rows.extend([
            ("External classifier features (reference intervals)", feature_section["status"]),
            ("Matching classifier feature BED files", len(run["features"]) if run else None),
            ("Selected path feature overlaps assessed", sum(x["status"]=="Assessed" for x in overlaps)
             if run and p and report["provenance"]["coordinate_origin"] is not None else None),
        ])
    if p and p["topology"]=="Reported cyclic path":
        occurrences=(profile or reads["plan"] or {}).get("occurrences",[])
        closure=next((x for x in occurrences if x["check_type"]=="Circular_closure"),None)
        rows.append(("Circular closure read assessment",
                     (closure.get("evidence_status") or closure.get("scan_status") or
                      (reads["status"] if closure["plan_status"]=="Eligible" else closure["plan_status"])) if closure else "Not assessed"))
    return [{"measure":a,"value":b} for a,b in rows]


def report_tables(report):
    structure,flow,ann,reads=(report[k] for k in ("structure","flow","annotations","reads"))
    profile=reads["profile"]
    scan_info=[{k:v for k,v in s.items() if k!="result"} for s in (profile or reads["plan"] or {}).get("scans",[])]
    candidates=[dict(scan_id=s["scan_id"],**r) for s in (profile or {}).get("scans",[])
                for r in (s.get("result") or {}).get("support",[])]
    classifier = report.get("classifier", {})
    return dict(summary=report_summary(report),
                classifier_provenance=[{k:v for k,v in classifier.items() if k!="reported_row"}]
                    if classifier.get("status", "Not_requested")!="Not_requested" else [],
                classifier_reported_row=[classifier["reported_row"]] if classifier.get("reported_row") is not None else [],
                all_path_summaries=structure["all_path_summaries"],
                ordered_fragments=(report["selected_path"] or {}).get("ordered_fragments",[]),
                fragment_checks=structure["fragment_checks"],junction_checks=structure["junction_checks"],
                flow_summary=[flow["summary"]] if flow["summary"] else [],
                flow_all_groups=flow["groups"],flow_all_vertices=flow["vertices"],
                flow_selected_groups=flow["selected_groups"],annotation_tracks=ann["tracks"],
                annotation_fragment_map=ann["fragment_map"],annotation_pieces=ann["pieces"],
                annotation_summaries=ann["summaries"],read_unique_scans=scan_info,
                read_occurrences=(profile or reads["plan"] or {}).get("occurrences",[]),
                candidate_reads=candidates,
                **feature_report_tables(report.get("classifier_features")))


def _display(v):
    if v is None:
        return "Not assessed / unavailable"
    if isinstance(v,(dict,list)):
        return json.dumps(v,ensure_ascii=False,sort_keys=True)
    return str(v)


def render_report_html(report):
    """Portable escaped static HTML; full data are in the accompanying JSON/TSV."""
    sections=[]
    prov=report["provenance"]
    def table(title,rows,columns=None,limit=50):
        if not rows:
            return f"<h2>{escape(title)}</h2><p>No rows included; see assessment status.</p>"
        fields=columns or list(dict.fromkeys(k for r in rows for k in r))
        header="".join(f"<th>{escape(k.replace('_',' '))}</th>" for k in fields)
        body="".join("<tr>"+"".join(f"<td>{escape(_display(r.get(k)))}</td>" for k in fields)+"</tr>" for r in rows[:limit])
        return (f"<h2>{escape(title)}</h2><p>Showing {min(limit,len(rows))} of {len(rows)} rows; full rows in JSON/TSV.</p>"
                f'<div class="scroll"><table><thead><tr>{header}</tr></thead><tbody>{body}</tbody></table></div>')
    tabs=report_tables(report)
    sections.append(table("Evidence overview",tabs["summary"],limit=100))
    sections.append(table("Input provenance",[{"field":k,"value":v} for k,v in prov.items()],limit=100))
    sections.append("<p>Sample, reference and coordinate declarations are user attestations. "
                    "BAM provenance uses filename and file metadata, not a content checksum. "
                    "Annotation coverage describes reference overlap, not gene integrity. "
                    "All-path allocation and balance thresholds are numerical review conventions.</p>")
    if tabs["classifier_provenance"]:
        classifier = report["classifier"]
        sections.append(f"<p class=\"notice\">{escape(classifier['scope'])}</p>")
        sections.append(table("External classifier provenance (amplicon level)",
                              [{"field":k,"value":v} for k,v in tabs["classifier_provenance"][0].items()],limit=100))
        sections.append(table("External classifier reported fields (amplicon level)",
                              [{"field":k,"value":v} for k,v in (classifier["reported_row"] or {}).items()]))
    if tabs["classifier_feature_assessment"]:
        feature_section = report["classifier_features"]
        sections.append(f'<p class="notice">{escape(feature_section["scope"])}</p>')
        sections.append(table("External classifier feature import", tabs["classifier_feature_assessment"]))
        sections.append(table("Classifier feature inventory", tabs["classifier_feature_inventory"],
                              ["feature","bed_status","chromosomes","n_intervals","unique_reference_bp","metadata_statuses"]))
        sections.append(table("Classifier feature overlap — selected original AA path", tabs["classifier_feature_path_summary"],
                              ["feature","path_id","status","unique_reference_overlap_bp","path_occurrence_overlap_bp",
                               "feature_reference_fraction","path_overlap_fraction","error"]))
        sections.append(table("Classifier-reported feature metadata",tabs["classifier_feature_metadata"],
                              ["feature_id","table","status","source_line","reported_row"]))
        sections.append(table("Classifier feature metadata provenance",tabs["classifier_feature_metadata_sources"]))
    sections.append(table("Reported fragment order",tabs["ordered_fragments"],
                          ["order","segment_id","chrom","source_start","source_end","orientation","length_bp"]))
    sections.append(table("Selected path structural junctions",tabs["junction_checks"],
                          ["check_type","order","vertex_a","vertex_b","status","candidate_graph_lines"]))
    sections.append(table("All-path flow summary", [report["flow"]["summary"]] if report["flow"]["summary"] else [],
                         ["n_paths","n_capacity_groups","n_overallocated_review","n_graph_unbalanced_review","n_path_demand_unbalanced","n_negative_capacity_groups"]))
    sections.append(table("All-path allocation on groups traversed by selected path",tabs["flow_selected_groups"],
                          ["group_type","vertex_a","vertex_b","graph_CN","reported_path_demand","selected_path_demand","review_status"]))
    sections.append(table("Annotation track status",tabs["annotation_tracks"],
                          ["track","file","status","n_records","n_overlapping_records","n_full_reference_coverage","exact_chromosome_match","error"]))
    sections.append(table("Overlapping annotation records",tabs["annotation_summaries"],
                          ["track","feature_name","chrom","n_fragment_occurrences","unique_reference_fraction","full_reference_coverage"]))
    sections.append(table("Unique junction scan plan / results",tabs["read_unique_scans"],
                          ["scan_id","endpoint_A","endpoint_B","occurrence_ids","scan_status","evidence_status","coverage_status","n_candidate_read_keys","n_partner_geometry_observed","error"]))
    sections.append(table("Read evidence by occurrence (including closure)",tabs["read_occurrences"],
                          ["check_type","order","vertex_a","vertex_b","scan_id","plan_status","scan_status","evidence_status","coverage_status"]))
    errors=[{"assessment":k,"message":report[k]["error"]} for k in ("flow","annotations","reads") if report[k].get("error")]
    if errors:
        sections.append(table("Assessment limitations and errors",errors))
    return """<!doctype html><html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1"><title>GenomeLoom amplicon evidence report</title>
<style>body{font-family:system-ui,sans-serif;max-width:1120px;margin:32px auto;padding:0 20px;color:#20303b;background:#fff}
h1{font-size:30px;margin-bottom:8px}h2{font-size:21px;margin-top:32px}p{line-height:1.55;color:#52636e}
.notice{background:#fff5df;border-left:4px solid #bc8431;padding:13px 18px;color:#604812}
.scroll{overflow:auto}table{border-collapse:collapse;width:100%;font-size:13px}th,td{text-align:left;padding:9px 10px;border-bottom:1px solid #dfe5e9;overflow-wrap:anywhere;vertical-align:top}
th{background:#e8eef2;color:#253744}tr:nth-child(even){background:#f7f9fa}@media print{body{margin:0;padding:0}h2{break-after:avoid}.scroll{overflow:visible}tr{break-inside:avoid}}</style></head><body>
<h1>GenomeLoom amplicon evidence report</h1>""" + f"<p>{escape(prov['cycles_file'])} · {escape(prov['reference_assembly'])}</p>" + (
        '<p class="notice">Invented demonstration inputs; not biological data.</p>' if prov["synthetic"] else "") + (
        f'<p class="notice">{escape(SCOPE)} Missing evidence is not evidence of ecDNA absence. '
        'Read identifiers in full JSON/TSV may be sensitive; share only when authorized.</p>') + "".join(sections)+"</body></html>"


def build_report_bundle(report):
    """In-memory ZIP: report HTML, complete JSON, and loss-preserving tabular views."""
    output=io.BytesIO()
    with zipfile.ZipFile(output,"w",compression=zipfile.ZIP_DEFLATED) as z:
        z.writestr("amplicon_evidence_report.html",render_report_html(report))
        z.writestr("amplicon_evidence_report.json",json.dumps(report,indent=2,allow_nan=False))
        for name,rows in report_tables(report).items():
            if not rows:
                continue
            fields=list(dict.fromkeys(k for r in rows for k in r))
            f=io.StringIO()
            w=csv.DictWriter(f,fieldnames=fields,delimiter="\t")
            w.writeheader()
            for row in rows:
                w.writerow({k:json.dumps(v,ensure_ascii=False) if isinstance(v,(dict,list)) else v for k,v in row.items()})
            z.writestr("tables/"+name+".tsv",f.getvalue())
        z.writestr("README.txt",SCOPE+"\nHTML tables are previews. Full data and input provenance are in JSON; "
                    "TSV null values are blank. External classifier profile rows are amplicon-level predictions; "
                   "optional feature BEDs and spatial overlaps do not classify paths. Candidate read identifiers may be sensitive.\n")
    return output.getvalue()
