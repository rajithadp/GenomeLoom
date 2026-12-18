"""Read-only replay of one explicitly selected local project."""
import argparse
import csv
from hashlib import sha256
import io
from pathlib import Path
import zipfile
import json

from genomeloom.integrated_report import build_amplicon_report, build_report_bundle
from genomeloom.project_inputs import scan_project, activate_project, check_project_profile


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", required=True)
    parser.add_argument("--pair", required=True, help="Root-relative AA prefix, without _cycles.txt")
    parser.add_argument("--profile", required=True, help="Root-relative classifier profile TSV")
    parser.add_argument("--sample", required=True)
    parser.add_argument("--amplicon", required=True)
    parser.add_argument("--assembly", required=True, choices=["GRCh37","GRCh38"])
    parser.add_argument("--origin", required=True, choices=["0-based inclusive","1-based inclusive"])
    parser.add_argument("--classifier-version", required=True)
    parser.add_argument("--path-id", required=True, type=int)
    for kind in ("cycles", "graph", "profile"):
        parser.add_argument("--"+kind+"-sha256", required=True)
    parser.add_argument("--confirm-pairing", action="store_true")
    parser.add_argument("--dashboard", action="store_true", help="Also compare dashboard values with the existing report")
    parser.add_argument("--multilayer", action="store_true", help="Compare plotted coordinates with the same report")
    parser.add_argument("--gene-gtf", help="Optional compatible local gene GTF or GTF.gz for the multilayer check")
    parser.add_argument("--regulatory-bed", help="Optional compatible local regulatory BED or BED.gz for the multilayer check")
    args = parser.parse_args()
    if (args.gene_gtf or args.regulatory_bed) and not args.multilayer:
        parser.error("Annotation paths require --multilayer.")
    if not args.confirm_pairing:
        parser.error("Confirm the AA pair and classifier share the declared sample/reference.")
    n = 0

    def check(label, condition):
        nonlocal n
        if not condition:
            raise SystemExit(label + ": FAIL")
        print(label + ": PASS")
        n += 1

    scan = scan_project(args.root)
    for warning in scan["warnings"]:
        print("Inventory warning:", warning)
    print("Discovered AA pair candidates:", len(scan["pairs"]))
    print("Discovered profile files:", len(scan["profiles"]))
    project = activate_project(scan, pair_id=args.pair, assembly=args.assembly, origin=args.origin,
             confirmed=True, profile_id=args.profile, classifier_confirmed=True,
             classifier_version=args.classifier_version)
    check("Exact project sample", project["sample"] == args.sample)
    check("Exact project amplicon", project["amplicon"] == args.amplicon)
    root = Path(scan["root"])
    a = (root / (args.pair+"_cycles.txt")).read_bytes()
    b = (root / (args.pair+"_graph.txt")).read_bytes()
    c = (root / args.profile).read_bytes()
    for kind, raw in (("cycles", a), ("graph", b), ("profile", c)):
        check(f"{kind} raw SHA-256 versus declared prior checksum",
              sha256(raw).hexdigest() == project[kind+"_sha256"] == getattr(args,kind+"_sha256"))
    check("Cycles text retained", a.decode("utf-8-sig")==project["cycles_text"])
    check("Graph text retained", b.decode("utf-8-sig")==project["graph_text"])
    rows = [r for r in csv.DictReader(io.StringIO(c.decode("utf-8-sig")),delimiter="\t")
            if r["sample_name"]==args.sample and r["amplicon_number"]==args.amplicon]
    check("Exact independent raw profile match", len(rows)==1)

    opts = dict(path_id=args.path_id, include_classifier_features=True, classifier_confirmed=True)
    if args.gene_gtf or args.regulatory_bed:
        files=[]
        if args.gene_gtf:
            files.append((args.gene_gtf,"GTF","Genes"))
        if args.regulatory_bed:
            files.append((args.regulatory_bed,"BED","Regulatory intervals"))
        opts.update(confirmed=True,annotation_assembly=args.assembly,annotation_files=files)
    shared = build_amplicon_report(project["cycles_text"],project["graph_text"],
               cycles_file=project["cycles_name"],graph_file=project["graph_name"],
               sample=project["sample"],assembly=project["assembly"],origin=project["origin"],
               classifier_file=str(check_project_profile(project)),classifier_amplicon=project["amplicon"],
               classifier_assembly=project["assembly"],classifier_version=project["classifier_version"],**opts)
    manual = build_amplicon_report(a.decode("utf-8-sig"),b.decode("utf-8-sig"),
               cycles_file=Path(args.pair+"_cycles.txt").name,graph_file=Path(args.pair+"_graph.txt").name,
               sample=args.sample,assembly=args.assembly,origin=args.origin,
               classifier_file=str(root/args.profile),classifier_amplicon=args.amplicon,
               classifier_assembly=args.assembly,classifier_version=args.classifier_version,**opts)
    check("Shared project and manual report equality", shared==manual)
    check("Matched profile and exact raw row", shared["classifier"]["status"]=="Matched" and
          shared["classifier"]["reported_row"]==rows[0])
    check("Classifier feature inventory retained", bool(shared["classifier_features"]["feature_run"]))
    with zipfile.ZipFile(io.BytesIO(build_report_bundle(shared))) as z:
        check("Report bundle JSON roundtrip", json.loads(z.read("amplicon_evidence_report.json"))==shared)
    if args.dashboard:
        from genomeloom.amplicons import parse_cycles
        from genomeloom.breakpoint_graph import parse_graph
        from genomeloom.dashboard_data import (
            summarize_amplicon, allocation_display_values, project_profile_overview,
        )
        cycles = parse_cycles(project["cycles_text"], source="AmpliconArchitect", assembly=project["assembly"])
        graph = parse_graph(project["graph_text"], assembly=project["assembly"])
        overview = summarize_amplicon(cycles,graph,project["cycles_name"])
        prior_rows = manual["structure"]["all_path_summaries"]
        check("Dashboard path/graph inventory equals report",
              overview["n_paths"]==manual["reconstruction"]["n_paths"] and
              overview["n_graph_edges"]==manual["reconstruction"]["n_graph_edges"])
        check("Dashboard topology counts equal report",
              overview["n_cyclic"]==sum(r["topology"]=="Reported cyclic path" for r in prior_rows) and
              overview["n_linear"]==sum(r["topology"]=="Reported linear path" for r in prior_rows))
        check("Dashboard all path summaries equal report", overview["path_summaries"]==prior_rows)
        check("Dashboard graph-consistent count equals report",
              overview["n_graph_consistent"]==sum(r["graph_consistent"] for r in prior_rows))
        check("Dashboard selected path equals report",
              all(manual["selected_path"][k]==v for k,v in next(
                  r for r in overview["path_summaries"] if r["path_id"]==args.path_id).items()))
        check("Dashboard all-path flow summary equals report",
              overview["flow_summary"]==manual["flow"]["summary"] and overview["flow_error"]==manual["flow"]["error"])
        flow = manual["flow"]["summary"]
        expected = dict(overallocated_review=None,sequence_capacity_covered_ratio=None)
        if flow and flow["n_paths"] and not flow["n_negative_capacity_groups"]:
            expected["overallocated_review"] = flow["n_overallocated_review"]
            ratio = flow["sequence_capacity_covered_ratio"]
            expected["sequence_capacity_covered_ratio"] = ratio if ratio != "" else None
        check("Dashboard allocation display values equal report", allocation_display_values(overview)==expected)
        profile = project_profile_overview(project)
        check("Dashboard external profile equals report",
              profile["status"]==manual["classifier"]["status"]=="Matched" and
              profile["reported_row"]==manual["classifier"]["reported_row"] and
              profile["raw_file_sha256"]==manual["classifier"]["raw_file_sha256"])
        print("Dashboard reported paths:", overview["n_paths"])
        print("Dashboard graph-consistent paths:", overview["n_graph_consistent"])
        print("Selected path length (bp):", manual["selected_path"]["length_bp"])
        print("Selected fragment occurrences:", manual["selected_path"]["n_fragments"])
        print("External amplicon-level ecDNA+:", profile["reported_row"].get("ecDNA+","Not reported"))
    if args.multilayer:
        from genomeloom.multilayer_data import build_multilayer_data
        data=build_multilayer_data(shared)
        check("Multilayer replay from manual report is identical",data==build_multilayer_data(manual))
        raw=manual["selected_path"]["ordered_fragments"]
        check("Multilayer exact selected path identity",
              data["path_id"]==args.path_id and data["path_length_bp"]==manual["selected_path"]["length_bp"]
              and data["topology"]==manual["selected_path"]["topology"])
        offset=0
        expected=[]
        for r in raw:
            length=r["source_end"]-r["source_start"]+1
            expected.append(dict(r,path_start0=offset,path_end0=offset+length))
            offset+=length
        check("Multilayer fragment coordinates and exact length",
              data["fragments"]==expected and offset==data["path_length_bp"])
        check("Multilayer annotation piece records retained exactly",
              data["annotation_pieces"]==manual["annotations"]["pieces"])
        if args.gene_gtf or args.regulatory_bed:
            check("Requested annotation inputs successfully projected",
                  all(any(t["track"]==track and t["status"]=="Projected" for t in manual["annotations"]["tracks"])
                      for _,_,track in files))
        check("Multilayer classifier piece records retained exactly",
              data["classifier_pieces"]==[p for o in manual["classifier_features"]["selected_path_overlaps"]
                                          if o["projection"] for p in o["projection"]["pieces"]])
        checks=manual["structure"]["junction_checks"]
        check("Multilayer every original junction occurrence retained",
              len(data["junctions"])==len(checks) and
              all(r["occurrence_id"]==i and all(r[k]==v for k,v in c.items())
                  for i,(r,c) in enumerate(zip(data["junctions"],checks),1)))
        bounds_ok=True
        for r in data["junctions"]:
            f=expected[r["order"]-1]
            kind=r["check_type"]
            if kind=="Circular_closure":
                want=[0,offset]
            elif kind=="Linear_start_source":
                want=[0]
            elif kind=="Linear_end_source":
                want=[offset]
            elif kind=="Between_fragments":
                want=[f["path_end0"]]
            else:
                vertex=int(r["vertex_a"].rsplit(":",1)[1][:-1])
                want=[f["path_start0"]+(vertex-f["source_start"]+1 if f["orientation"]=="+"
                                       else f["source_end"]-vertex)]
            bounds_ok &= r["path_positions0"]==want
        check("Multilayer exact oriented junction coordinates",bounds_ok)
        check("Multilayer closure occurrence count preserved",
              sum(r["check_type"]=="Circular_closure" for r in data["junctions"])==
              len(manual["structure"]["closure_checks"]))
        check("Multilayer unrequested BAM counts remain unavailable",
              all(r["scan_status"] is None and r["n_candidate_read_keys"] is None and
                  r["n_partner_geometry_observed"] is None and r["n_SA_only"] is None for r in data["junctions"]))
        check("Multilayer figure data JSON roundtrip",json.loads(json.dumps(data,allow_nan=False))==data)
        from genomeloom.multilayer_plot import make_multilayer_figure
        figure=make_multilayer_figure(data)
        bars=[(int(a),int(a+b)) for t in figure.data if t.type=="bar" and t.name in {r["chrom"] for r in raw}
              for a,b in zip(t.base,t.x)]
        check("Multilayer rendered fragment coordinates",sorted(bars)==sorted((r["path_start0"],r["path_end0"]) for r in expected))
        from collections import Counter
        def spans(rows):
            return Counter((r["path_start0"],r["path_end0"]) for r in rows)
        intervals_ok=True
        for layer in ("Genes","Regulatory intervals","Classifier feature intervals"):
            actual=Counter((int(a),int(a+b)) for t in figure.data if t.type=="bar" and t.name.startswith(layer+" · ")
                           for a,b in zip(t.base,t.x))
            intervals_ok &= actual==spans([r for r in data["annotation_pieces"]+data["classifier_pieces"] if r["track"]==layer])
        check("Multilayer rendered interval coordinates",intervals_ok)
        print("Multilayer annotation pieces:",len(data["annotation_pieces"]))
        print("Multilayer classifier pieces:",len(data["classifier_pieces"]))
        print("Multilayer structural junction occurrences:",len(data["junctions"]))
    label="PROJECT LOADER"+(" AND DASHBOARD" if args.dashboard else "")+(" AND MULTILAYER" if args.multilayer else "")
    print(f"ALL {n} {label} VALIDATION CHECKS PASSED")
    print("Scope: discovery, confirmed input reuse and report regression only; no new biological validation.")


if __name__ == "__main__":
    main()
