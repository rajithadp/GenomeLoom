"""Saved exact-depth family assessment and optional live BAM interval audit.

Saved mode reproduces the complete prior candidate review. Archive reuse
requires explicit confirmation of the matching declared source; mount stamps
may differ. Live mode replays the strict graph, compares every autosomal
depth window and saved segment sum, and independently audits new BAM counts.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict, deque
import csv
import json
from pathlib import Path
import tempfile
import zipfile

from genomeloom.family_dosage import (
    SCOPE, ExactDepthIndex, assess_families, depth_atoms, digest,
    footprint, profile_inventory, requested_intervals,
)
from genomeloom.relative_dosage import relative_dosage_from_counts, PRIMITIVE, _parse_segments
from genomeloom.automatic_discovery import discover_bam, MIN_MAPQ, EXCLUDED_FLAGS
from genomeloom.analysis_job import _same_inputs
from genomeloom.bam_reconstruction import Region, EvidenceSettings, reconstruct_bam_regions
from genomeloom.reconstruction_engine import SearchLimits
from validation.validate_relative_dosage import direct_primary_counts
from validation.validate_candidate_prioritisation import validate as replay_review, _same_tree
from validation.validate_reference_run_search import _json, MAX_ARCHIVE_BYTES
from validation.validate_reference_run_topology import _sha
from validation.validate_evidence_recovery import check, report_equal
from validation.validate_targeted_link_audit import write_tsv

MAX_PLAN_BYTES=32*1024**2
SAMPLES=("COLO320DM","GBM39HSR")


def load_dosage(path):
    check(Path(path).stat().st_size<=MAX_ARCHIVE_BYTES,"Dosage archive exceeds size bound.")
    with zipfile.ZipFile(path) as z:
        check(len(z.namelist())==len(set(z.namelist())),"Duplicate dosage archive member.")
        d,r,m,dose=(_json(z,n+".json") for n in
                    ("discovery","exact_reconstruction","primary_measurement","relative_dosage"))
    check(relative_dosage_from_counts(r,d,m,min_segment_bp=dose["settings"]["min_segment_bp"])==dose,
          "Archived dosage report replay differs.")
    return d,r,m,dose


def _identity(a,b):
    # Remounted files can have new inode/device/mtime/path. These comparisons
    # are not cryptographic BAM identity; do not imply that they are.
    check(a["bam_header_sha256"]==b["bam_header_sha256"] and all(
          a["input_stamps"][k]["bytes"]==b["input_stamps"][k]["bytes"] for k in ("bam","bai")),
          "BAM header or BAM/BAI byte sizes differ.")
    return "Exact_saved_file_stamps_and_header" if a["input_stamps"]==b["input_stamps"] else "Confirmed_declared_source_header_and_sizes_not_full_checksum"


def saved_rows(d,r,m):
    return [tuple(x) for x in d["depth_windows"]]+[
        (s["chrom"],s["start0"],s["end0"],m["matched_alignment_bases"][s["id"]])
        for s in r["source_graph"]["segments"]]


def independent_footprint(runs):
    # Independent endpoint enumeration and interval containment, no delta sweep.
    answer=[]
    chroms=sorted({x[0] for x in runs})
    for c in chroms:
        spans=[(a,b) for chrom,a,b,_ in runs if chrom==c]
        ends=sorted({x for a,b in spans for x in (a,b)})
        for a,b in zip(ends,ends[1:]):
            n=sum(s<=a and b<=e for s,e in spans)
            if n:
                if answer and answer[-1][0]==c and answer[-1][2]==a and answer[-1][3]==n:
                    answer[-1]=(c,answer[-1][1],b,n)
                else:
                    answer.append((c,a,b,n))
    return tuple(answer)


def independent_counts(rows,intervals):
    # Signed breadth-first traversal from each requested start, rather than
    # assigning all endpoint potentials up front.
    links=defaultdict(list)
    for c,a,b,n in rows:
        links[c,a].append((b,n));links[c,b].append((a,-n))
    result={}
    by_start=defaultdict(list)
    for c,a,b in intervals:
        by_start[c,a].append(b)
    for (c,a),ends in by_start.items():
        seen={a:0};pending=deque([a]);left=set(ends)
        while pending and left:
            x=pending.popleft()
            left.discard(x)
            for y,n in links[c,x]:
                if y not in seen:
                    seen[y]=seen[x]+n;pending.append(y)
        for b in ends:
            result[c,a,b]=seen.get(b)
    return result


def _audit_assessment(families,result,rows_by,baselines,lengths):
    groups,members=profile_inventory(families)
    for f,_ in members:
        check(footprint(f["exact_reference_runs"])==independent_footprint(f["exact_reference_runs"]),
              "Independent family footprint differs.")
    oracle={}
    for k,raw in rows_by.items():
        fs=[f for f in families if (f["sample"],f["assembly"])==k]
        oracle[k]=independent_counts(raw,requested_intervals(fs))
    actual={p["dosage_profile_id"]:p for p in result["profiles"]}
    mapping={r["family_id"]:r for r in result["families"]}
    check(set(actual)==set(groups) and len(actual)==len(result["profiles"]),"Profile inventory differs.")
    for f,pid in members:
        x=mapping[f["family_id"]]
        check(x["review_order"]==f["review_order"] and x["dosage_profile_id"]==pid and
              x["conditional_relative_ceiling"]==actual[pid]["conditional_relative_ceiling"],
              "Family annotation or review order differs.")
    n_checked=0
    for p in actual.values():
        k=(p["sample"],p["assembly"]);terms=[];used=0;bp=0
        for row in p["interval_depth"]:
            c,a,b=(row[x] for x in ("chrom","start0","end0"))
            n=row["multiplicity"]
            value=oracle[k][c,a,b]
            check(row["matched_primary_alignment_bases"]==value,"Independent exact depth sum differs.")
            n_checked+=1;bp+=b-a
            eligible=(value is not None and c in lengths[k] and b<=lengths[k][c] and
                      baselines[k]>0 and b-a>=result["min_interval_bp"])
            check((row["capacity_status"]=="Assessed")==eligible,"Interval assessment differs.")
            if eligible:
                term=(value/(b-a)/baselines[k])/n
                check(row["relative_depth_per_occurrence"]==term,"Independent depth arithmetic differs.")
                terms.append(term);used+=b-a
            else:
                check(row["relative_depth_per_occurrence"] is None,"Unassessed interval acquired capacity.")
        expected=min(terms,default=None)
        check(p["conditional_relative_ceiling"]==expected and p["assessed_footprint_bp"]==used and
              p["assessed_footprint_fraction"]==used/bp and
              p["capacity_status"]==("Not_assessed" if not terms else "All_intervals_assessed" if len(terms)==len(p["interval_depth"]) else "Partial"),
              "Independent ceiling or assessed footprint differs.")
    return dict(identity_checks=len(members),profile_interval_checks=n_checked,
                distinct_exact_interval_queries=sum(len(x) for x in oracle.values()),status="PASS")


def _families(path):
    check(path.stat().st_size<=MAX_PLAN_BYTES,"Family table too large.")
    with path.open() as f:
        rows=list(csv.DictReader(f,delimiter="\t"))
    return [{**{k:r[k] for k in ("sample","assembly","topology","family_id","review_tier")},
             **{k:int(r[k]) for k in ("reference_run_occurrences","traversal_length_bp","review_order")},
             "exact_reference_runs":json.loads(r["exact_reference_runs"])} for r in rows]


def _strict(bundle,sample):
    check(bundle.stat().st_size<=MAX_ARCHIVE_BYTES,"Ambiguity archive exceeds size limit.")
    with zipfile.ZipFile(bundle) as z:
        return _json(z,sample+"/strict_reconstruction.json")


def _regions_cover(regions,intervals):
    # Permit contiguous region unions but never measure outside declared regions.
    by=defaultdict(list)
    for r in regions:
        by[r["chrom"]].append((r["start0"],r["end0"]))
    for c,a,b in intervals:
        end=a
        for lo,hi in sorted(by[c]):
            if lo<=end<hi: end=hi
            if end>=b: break
        check(end>=b,"Requested dosage interval outside saved declared regions.")


def _plan(bundle,prior,families):
    samples={s:{"strict_graph_sha256":_strict(bundle,s)["graph_sha256"]} for s in SAMPLES}
    raw=dict(schema_version=1,input_archive_sha256=_sha(bundle),
             candidate_review_manifest_sha256=_sha(prior/"manifest.json"),
             family_table_sha256=_sha(prior/"families.tsv"),samples=samples,families=families)
    for s in SAMPLES:
        fs=[f for f in families if f["sample"]==s]
        _regions_cover(_strict(bundle,s)["bam_evidence"]["regions"],requested_intervals(fs))
    return dict(**raw,plan_sha256=digest(raw))


def _read_plan(path,bundle,sample):
    check(path.stat().st_size<=MAX_PLAN_BYTES,"Dosage plan too large.")
    p=json.loads(path.read_text());raw={k:v for k,v in p.items() if k!="plan_sha256"}
    check(p["plan_sha256"]==digest(raw) and p["schema_version"]==1 and p["input_archive_sha256"]==_sha(bundle),
          "Dosage plan digest or source archive differs.")
    families=[f for f in p["families"] if f["sample"]==sample]
    strict=_strict(bundle,sample)
    check(p["samples"][sample]["strict_graph_sha256"]==strict["graph_sha256"] and
          all(f["assembly"]==strict["source_graph"]["assembly"] for f in families),"Plan graph or assembly differs.")
    _regions_cover(strict["bam_evidence"]["regions"],requested_intervals(families))
    return p,families,strict


def _write_assessment(stage,result,manifest):
    # Compact profiles table plus a long per-profile interval table.
    write_tsv(stage/"families.tsv",result["families"],[])
    write_tsv(stage/"profiles.tsv",[{k:v for k,v in p.items() if k!="interval_depth"} for p in result["profiles"]],[])
    write_tsv(stage/"profile_intervals.tsv",[dict(sample=p["sample"],dosage_profile_id=p["dosage_profile_id"],**r)
              for p in result["profiles"] for r in p["interval_depth"]],[])
    (stage/"manifest.json").write_text(json.dumps(manifest,indent=2,allow_nan=False)+"\n")


def _manifest(result,audit,plan,mode,source_status,baselines):
    counts=defaultdict(Counter)
    for f in result["families"]: counts[f["sample"]][f["capacity_status"]]+=1
    return dict(scope=SCOPE,mode=mode,plan_sha256=plan["plan_sha256"],min_interval_bp=result["min_interval_bp"],
        source_identity=source_status,baseline_primary_depth=baselines,n_families=len(result["families"]),
        n_exact_dosage_profiles=len(result["profiles"]),
        n_profiles_shared_between_circular_and_open=sum(p["same_profile_in_both_topologies"] for p in result["profiles"]),
        family_capacity_status_by_sample={s:dict(v) for s,v in sorted(counts.items())},
        independent_assessment_audit=audit,review_order_changed=False,
        physical_localisation="Not_assessed",absolute_copy_number="Not_assessed")


def validate_saved(bundle,reference_run_dir,topology_dir,candidate_dir,dosage_bundles,out,*,confirmed=False):
    check(confirmed is True,"Explicit confirmation of matching declared archived BAM source required.")
    bundle,reference_run_dir,topology_dir,candidate_dir,out=map(Path,(bundle,reference_run_dir,topology_dir,candidate_dir,out))
    check(not out.exists(),"Choose a new output directory.")
    out.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".family_dose_",dir=out.parent) as temp:
        temp=Path(temp)
        replay_review(bundle,reference_run_dir,topology_dir,temp/"review")
        n_files=_same_tree(temp/"review",candidate_dir)
        print("Saved family review byte-for-byte replay: PASS",flush=True)
        families=_families(temp/"review/families.tsv")
        plan=_plan(bundle,candidate_dir,families)
        depths={};rows={};baselines={};lengths={};source_status={};archive_hashes={}
        for path in dosage_bundles:
            d,r,m,dose=load_dosage(path);s=d["source"]["sample"];a=d["source"]["assembly"]
            check(s in SAMPLES and (s,a) not in depths,"Unexpected or duplicate dosage sample.")
            strict=_strict(bundle,s)
            check(strict["source_graph"]["assembly"]==a,"Archived assembly differs.")
            source_status[s]=_identity(strict["bam_evidence"]["source"],d["source"])
            k=(s,a);rows[k]=saved_rows(d,r,m)
            depths[k]=ExactDepthIndex(rows[k]);baselines[k]=d["median_primary_depth"];lengths[k]=d["autosome_lengths"]
            archive_hashes[s]=_sha(Path(path))
        check(set(depths)=={(f["sample"],f["assembly"]) for f in families},"Missing or unexpected dosage sources.")
        result=assess_families(families,depths,baselines,lengths)
        audit=_audit_assessment(families,result,rows,baselines,lengths)
        manifest=_manifest(result,audit,plan,"Saved_exact_interval_sums_conditional_on_declared_source",
                           source_status,{s:v for (s,_),v in baselines.items()})
        manifest.update(saved_family_review_files_replayed=n_files,dosage_archive_sha256=archive_hashes,
                        live_bam_validation="Not_assessed")
        stage=temp/"reports";stage.mkdir()
        (stage/"family_dosage_plan.json").write_text(json.dumps(plan,indent=2,allow_nan=False)+"\n")
        _write_assessment(stage,result,manifest)
        check(not out.exists(),"Output directory appeared during validation.")
        stage.rename(out)
    print("ALL SAVED FAMILY DOSAGE CHECKS PASSED (conditional archived source; no new BAM measurement).")
    print("Output:",out,flush=True)
    return manifest


def _measure_atoms(atoms,source):
    import pysam
    check(_same_inputs(source["input_stamps"]),"BAM/BAI changed before measurement.")
    graph={"segments":[dict(id=f"D{i}",chrom=c,start0=a,end0=b) for i,(c,a,b) in enumerate(atoms)]}
    stamps=source["input_stamps"];bam=stamps["bam"]["path"];idx=stamps["bai"]["path"]
    with tempfile.TemporaryDirectory(prefix="genomeloom-family-depth-") as temp:
        bed=Path(temp)/"atoms.bed"
        bed.write_text("".join(f"{c}\t{a}\t{b}\n" for c,a,b in atoms))
        text=pysam.bedcov("-Q",str(MIN_MAPQ),"-G",hex(EXCLUDED_FLAGS),"-j","-X",str(bed),bam,idx)
    counts=_parse_segments(text,graph["segments"])
    audit=direct_primary_counts(graph,source)
    check(audit==counts and _same_inputs(stamps),"Independent live atom counts or file stamps differ.")
    return [(r["chrom"],r["start0"],r["end0"],counts[r["id"]]) for r in graph["segments"]]


def validate_live(plan_path,bundle,dosage_bundle,bam,sample,out,*,confirmed=False):
    check(confirmed is True,"Explicit BAM confirmation required.")
    plan_path,bundle,dosage_bundle,bam,out=map(Path,(plan_path,bundle,dosage_bundle,bam,out))
    check(not out.exists(),"Choose a new output directory.")
    plan,fs,strict=_read_plan(plan_path,bundle,sample)
    d,old,m,dose=load_dosage(dosage_bundle);a=strict["source_graph"]["assembly"];k=(sample,a)
    check((d["source"]["sample"],d["source"]["assembly"])==k,"Dosage source sample/assembly differs.")
    ev=strict["bam_evidence"]
    live=reconstruct_bam_regions(bam,[Region(**r) for r in ev["regions"]],sample=sample,assembly=a,
        confirmed=True,settings=EvidenceSettings(**ev["settings"]),limits=SearchLimits(**strict["limits"]))
    _identity(ev["source"],live["bam_evidence"]["source"]);_identity(d["source"],live["bam_evidence"]["source"])
    report_equal(live,strict)
    print("Live strict regional graph/evidence replay: PASS",flush=True)
    def progress(done,total,chrom):
        print(f"Depth scan: {chrom} ({done+1}/{total})" if chrom else "Depth scan complete",flush=True)
    fresh=discover_bam(bam,sample=sample,assembly=a,confirmed=True,progress=progress)
    source=fresh["source"]
    check(source["input_stamps"]==live["bam_evidence"]["source"]["input_stamps"] and
          source["bam_header_sha256"]==live["bam_evidence"]["source"]["bam_header_sha256"] and
          source["coverage_primitive"]==PRIMITIVE,"Live graph and coverage snapshot differ.")
    check(all(fresh[k]==d[k] for k in ("depth_windows","autosome_lengths","median_primary_depth")),
          "Live autosomal depth windows differ from archived baseline.")
    print("Every live autosomal depth window equals archived baseline: PASS",flush=True)
    intervals=requested_intervals(fs)
    old_iv=[(s["chrom"],s["start0"],s["end0"]) for s in old["source_graph"]["segments"]]
    atoms=depth_atoms(intervals+old_iv)
    raw=_measure_atoms(atoms,source)
    idx=ExactDepthIndex(raw)
    for s in old["source_graph"]["segments"]:
        check(idx.count(s["chrom"],s["start0"],s["end0"])==m["matched_alignment_bases"][s["id"]],
              "Live atom sums differ from old segment measurement.")
    check(all(idx.count(c,x,y) is not None for c,x,y in intervals),"Live dosage interval not completely measured.")
    print("All live atom counts match independent CIGAR replay; archived segment sums replay: PASS",flush=True)
    baseline=fresh["median_primary_depth"];lengths={k:fresh["autosome_lengths"]}
    result=assess_families(fs,{k:idx},{k:baseline},lengths)
    audit=_audit_assessment(fs,result,{k:raw},{k:baseline},lengths)
    manifest=_manifest(result,audit,plan,"Live_exact_interval_sums",
        {sample:"Same_live_graph_and_coverage_stamps_header_and_saved_depth_replay_not_full_checksum"},
        {sample:baseline})
    manifest.update(live_bam_validation="PASS",n_live_atoms=len(atoms),archive_depth_windows_replay="PASS",
        archived_segment_count_replay="PASS",live_atom_cigar_oracle="PASS",strict_graph_replay="PASS",
        dosage_archive_sha256=_sha(dosage_bundle),live_source=source)
    out.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".live_family_dose_",dir=out.parent) as temp:
        stage=Path(temp)/"reports";stage.mkdir()
        _write_assessment(stage,result,manifest)
        write_tsv(stage/"live_atom_depth.tsv",[dict(chrom=c,start0=x,end0=y,matched_primary_alignment_bases=n)
                  for c,x,y,n in raw],[])
        check(not out.exists(),"Output directory appeared during validation.")
        stage.rename(out)
    print("ALL LIVE FAMILY DOSAGE CHECKS PASSED (conditional model only).")
    print("Output:",out,flush=True)
    return manifest


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    sp=p.add_subparsers(dest="mode",required=True)
    saved=sp.add_parser("saved")
    saved.add_argument("--bundle",type=Path,required=True)
    saved.add_argument("--reference-run-dir",type=Path,required=True)
    saved.add_argument("--topology-dir",type=Path,required=True)
    saved.add_argument("--candidate-dir",type=Path,required=True)
    saved.add_argument("--dosage-bundles",type=Path,nargs="+",required=True)
    saved.add_argument("--out",type=Path,required=True)
    saved.add_argument("--confirm-matching-source",action="store_true",required=True)
    live=sp.add_parser("live")
    live.add_argument("--plan",type=Path,required=True)
    live.add_argument("--bundle",type=Path,required=True)
    live.add_argument("--dosage-bundle",type=Path,required=True)
    live.add_argument("--bam",type=Path,required=True)
    live.add_argument("--sample",choices=SAMPLES,required=True)
    live.add_argument("--out",type=Path,required=True)
    live.add_argument("--confirm-bam",action="store_true",required=True)
    a=p.parse_args()
    if a.mode=="saved":
        validate_saved(a.bundle,a.reference_run_dir,a.topology_dir,a.candidate_dir,a.dosage_bundles,a.out,confirmed=a.confirm_matching_source)
    else:
        validate_live(a.plan,a.bundle,a.dosage_bundle,a.bam,a.sample,a.out,confirmed=a.confirm_bam)
