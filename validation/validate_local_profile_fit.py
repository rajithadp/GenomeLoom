"""Saved-report local single-architecture proportionality validation.

Replay every saved conditional native and reference-run graph. Fit the same
segment set across emitted candidates and independently audit each fit using
exact rational arithmetic. No BAM access, ground-truth inputs, graph edits,
absolute copy number, mixture abundance or classifier.
"""
from __future__ import annotations
import argparse
import csv
from fractions import Fraction
import hashlib
import json
import math
from pathlib import Path
import zipfile

from genomeloom.local_profile_fit import fit_local_profiles,TIE_ATOL
from genomeloom.reconstruction_engine import reconstruct,SearchLimits
from genomeloom.reference_run_search import reconstruct_reference_runs,ReferenceRunLimits
from validation.validate_evidence_recovery import check,load_report


def independent_fit_audit(fit):
    """Closed-form rational oracle, independent of floating residual code."""
    obs=fit["observations"]
    lens=[r["length_bp"] for r in obs]
    bases=[r["matched_alignment_bases"] for r in obs]
    total=sum((Fraction(b*b,l) for l,b in zip(lens,bases)),Fraction())
    for topology in ("circular","open"):
        layer=fit[topology]
        by_id={p["profile_id"]:p for p in layer["profiles"]}
        members={c["candidate_id"]:c for c in layer["candidates"]}
        membership={}
        exact={}
        for pid,p in by_id.items():
            m=p["primitive_multiplicities"]
            check(len(m)==len(lens) and math.gcd(*m)==1,"Nonprimitive local profile.")
            den=sum(l*v*v for l,v in zip(lens,m))
            dot=sum(b*v for b,v in zip(bases,m))
            scale=Fraction(dot,den)
            loss=1-Fraction(dot*dot,den)/total
            check(0<=loss<=1 and math.isclose(float(scale),p["depth_per_primitive_occurrence"],rel_tol=1e-12,abs_tol=1e-12)
                  and math.isclose(float(loss),p["relative_squared_residual"],rel_tol=1e-10,abs_tol=1e-12)
                  and math.isclose(math.sqrt(float(loss)),p["relative_rms_residual"],rel_tol=1e-10,abs_tol=1e-12)
                  and len(p["predicted_depth"])==len(m)
                  and all(math.isclose(float(scale*v),d,rel_tol=1e-12,abs_tol=1e-12)
                          for v,d in zip(m,p["predicted_depth"])),"Independent proportional fit differs.")
            exact[pid]=float(loss)
            check(len(p["candidate_ids"])==p["n_candidates"],"Profile member count differs.")
            for cid in p["candidate_ids"]:
                check(cid not in membership and cid in members,"Duplicate or unknown profile member.")
                row=members[cid]
                check(row["profile_id"]==pid and row["rank"]==p["rank"] and
                      row["assessed_multiplicities"]==[v*row["profile_multiplier"] for v in m]
                      and row["profile_multiplier"]>0,"Profile proportional witness differs.")
                membership[cid]=pid
        vectors=[tuple(p["primitive_multiplicities"]) for p in by_id.values()]
        check(len(set(vectors))==len(vectors),"Proportional profiles were split.")
        expected={cid for cid,c in members.items() if sum(b>0 for b in bases)>=2
                  and any(c["assessed_multiplicities"])}
        check(set(membership)==expected=={cid for cid,c in members.items() if c["profile_id"] is not None},
              "Assessed member inventory differs.")
        # Verify ranked groups from the rational losses. Permit only tiny
        # floating uncertainty at the declared numerical-tie boundary.
        ranks={}
        for pid,loss in exact.items():
            ranks.setdefault(by_id[pid]["rank"],[]).append(loss)
        check(sorted(ranks)==list(range(1,len(ranks)+1)),"Independent rank labels differ.")
        previous=None
        for k in sorted(ranks):
            lo,hi=min(ranks[k]),max(ranks[k])
            check(hi-lo<=TIE_ATOL+1e-14,"Independent profile tie differs.")
            if previous is not None:
                check(lo-previous[0]>=TIE_ATOL-1e-14 and lo>=previous[1]-1e-14,
                      "Independent profile rank order differs.")
            previous=lo,hi
        check(layer["n_best_candidates"]==sum(c["rank"]==1 for c in members.values()) and
              layer["n_unassessed"]==sum(c["rank"] is None for c in members.values()),"Candidate summary differs.")


def validate(bundle,out,*,min_segment_bp=(1000,10000,50000),confirmed=False):
    bundle,out=Path(bundle),Path(out)
    check(confirmed,"Confirm the conditional single-architecture model.")
    check(not out.exists(),"Choose a new output directory.")
    thresholds=tuple(sorted(set(min_segment_bp)))
    check(1<=len(thresholds)<=6 and all(type(x) is int and 1<=x<=5_000_000 for x in thresholds),
          "Choose up to six valid segment length thresholds.")
    with zipfile.ZipFile(bundle) as z:
        names=z.namelist()
    manifests=[m for m in ("reports/manifest.json","manifest.json") if m in names]
    check(len(manifests)==1,"Coherent-port validation archive required.")
    mi=manifests[0]
    prefix=mi.removesuffix("manifest.json")
    manifest=load_report(bundle,mi)
    check(manifest["mode"]=="Live_conditional_graph_replay" and manifest["strict_graph_replay"]=="PASS",
          "Live conditional graph archive required, not saved-count-only preview.")
    tolerances=manifest["tolerances"]
    check(isinstance(tolerances,list) and 1<=len(tolerances)<=6 and sorted(set(tolerances))==tolerances
          and all(type(t) is int and 1<=t<=100 for t in tolerances),"Invalid scenario inventory.")
    summaries=[];profile_rows=[];candidate_rows=[];reports={}
    for t in tolerances:
        n=load_report(bundle,prefix+f"conditional_native_{t}bp.json")
        e=n["bam_evidence"]
        g=e["graph"]
        check(g==n["source_graph"] and g["sample"]==manifest["sample"] and g["assembly"]==manifest["assembly"]
              and e["coherent_port_projection"]["tolerance_bp"]==t,"Scenario identity differs.")
        native=reconstruct(g,SearchLimits(**n["limits"]))
        check(all(native[k]==n[k] for k in ("graph_sha256","search","input_counts","n_candidates",
                                           "chain_comparison","candidates")),"Native candidate replay differs.")
        saved=load_report(bundle,prefix+f"conditional_reference_runs_{t}bp.json")
        limits=ReferenceRunLimits(**saved["limits"])
        check(limits.max_reference_runs==manifest["run_bound"],"Reference-run bound differs.")
        r=reconstruct_reference_runs(g,limits,regions=e["regions"])
        check(r==saved,"Reference-run candidate replay differs.")
        print(f"{t} bp | saved native and reference-run candidate replay: PASS",flush=True)
        for size in thresholds:
            f=fit_local_profiles(e,r,min_segment_bp=size,confirmed=True)
            independent_fit_audit(f)
            reports[f"fit_{t}bp_min_{size}bp.json"]=f
            for topology in ("circular","open"):
                layer=f[topology]
                profiles=layer["profiles"]
                summary=dict(tolerance_bp=t,min_segment_bp=size,topology=topology,
                             n_assessed_segments=f["n_assessed_segments"],n_positive_depth_segments=f["n_positive_depth_segments"],
                             n_candidates=layer["n_candidates"],n_profiles=layer["n_profiles"],
                             n_unassessed=layer["n_unassessed"],n_best_profiles=layer["n_best_profiles"],
                             n_best_candidates=layer["n_best_candidates"],
                             best_relative_rms_residual=profiles[0]["relative_rms_residual"] if profiles else None,
                             search_status=layer["search_status"],status=layer["status"])
                summaries.append(summary)
                by_id={c["candidate_id"]:c for c in layer["candidates"]}
                for p in profiles:
                    lengths=[by_id[cid]["traversal_length_bp"] for cid in p["candidate_ids"]]
                    profile_rows.append(dict(tolerance_bp=t,min_segment_bp=size,topology=topology,
                        profile_id=p["profile_id"],rank=p["rank"],n_candidates=p["n_candidates"],
                        min_traversal_bp=min(lengths),max_traversal_bp=max(lengths),
                        depth_per_primitive_occurrence=p["depth_per_primitive_occurrence"],
                        relative_squared_residual=p["relative_squared_residual"],
                        relative_rms_residual=p["relative_rms_residual"],
                        primitive_multiplicities=json.dumps(p["primitive_multiplicities"],separators=(",",":"))))
                for c in layer["candidates"]:
                    candidate_rows.append(dict(tolerance_bp=t,min_segment_bp=size,topology=topology,
                         candidate_id=c["candidate_id"],profile_id=c["profile_id"],rank=c["rank"],
                         traversal_length_bp=c["traversal_length_bp"],reference_run_occurrences=c["reference_run_occurrences"],
                         min_variant_read_keys=c["min_variant_read_keys"],fit_status=c["fit_status"]))
                print(f"  {size} bp min | {topology} | {layer['n_profiles']} profiles | "
                      f"{layer['n_best_candidates']} rank-1 candidates | rational audit PASS",flush=True)
    digest=hashlib.sha256()
    with bundle.open("rb") as f:
        for chunk in iter(lambda:f.read(1024**2),b""):
            digest.update(chunk)
    reports["manifest.json"]=dict(schema_version=1,input_archive_sha256=digest.hexdigest(),
        sample=manifest["sample"],assembly=manifest["assembly"],tolerances=tolerances,min_segment_bp=list(thresholds),
        saved_graph_replay="PASS",independent_rational_fit_audit="PASS",physical_localisation="Not_assessed",
        model="Conditional single-architecture zero-background proportional depth; no biological classification.")
    out.mkdir(parents=True,exist_ok=False)
    for name,r in reports.items():
        (out/name).write_text(json.dumps(r,indent=2,allow_nan=False)+"\n")
    for filename,rows in (("summary.tsv",summaries),("profiles.tsv",profile_rows),("candidates.tsv",candidate_rows)):
        with (out/filename).open("x",newline="") as stream:
            if rows:
                writer=csv.DictWriter(stream,fieldnames=list(rows[0]),delimiter="\t")
                writer.writeheader()
                writer.writerows(rows)
            else:
                stream.write("# No assessed rows\n")
    print("ALL LOCAL PROFILE FIT REPLAY CHECKS PASSED — conditional model only.")
    print("Output:",out)
    return summaries


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--bundle",type=Path,required=True,help="Live coherent-port validation ZIP")
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--min-segment-bp",type=int,nargs="+",default=[1000,10000,50000])
    p.add_argument("--confirm-single-architecture-model",action="store_true",required=True)
    a=p.parse_args()
    validate(a.bundle,a.out,min_segment_bp=a.min_segment_bp,confirmed=a.confirm_single_architecture_model)
