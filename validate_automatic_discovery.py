"""Replay the saved COLO320DM validation bundle; optionally rescan its original BAM.

Report-level replay verifies stored depth inventory, seed selection and graph
outputs. It does not establish biological accuracy or reverify raw alignments.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
from pathlib import Path
from zipfile import ZipFile

from genomeloom.automatic_discovery import (
    discovery_from_depths, lengths_from_bed, discover_bam, reconstruct_discovered,
)
from genomeloom.reconstruction_engine import SearchLimits, reconstruct

FILES = {
    "windows": "COLO320DM_discovery_v1/windows_100kb.bed",
    "depth": "COLO320DM_discovery_v1/depth_100kb.tsv",
    "seeds": "COLO320DM_discovery_v1/amplified_candidate_regions.tsv",
    "manual": "COLO320DM_independent_v1/reconstruction_report.json",
    "automatic": "COLO320DM_automatic_reconstruction_v1/reconstruction_report.json",
}


def _read_bundle(path):
    with ZipFile(path) as z:
        names=z.namelist()
        if len(names)!=len(FILES) or set(names)!=set(FILES.values()):
            raise ValueError("Unexpected or duplicate archive members; use the validated five-file bundle.")
        if any(n.file_size>6*1024**2 for n in z.infolist()):
            raise ValueError("Unexpected large validation member.")
        return {key:z.read(name) for key,name in FILES.items()}


def _seeds(raw):
    rows=[]
    for r in csv.DictReader(io.StringIO(raw.decode()),delimiter="\t"):
        rows.append(dict(chrom=r["chrom"],start0=int(r["start0"]),end0=int(r["end0"]),
                         length_bp=int(r["length_bp"]),windows=int(r["windows"]),
                         mean_depth=float(r["mean_depth"]),fold_over_baseline=float(r["fold_over_baseline"]) if r["fold_over_baseline"] else None))
    return rows


def _signature(c, report):
    boundaries={j["junction_id"]:tuple(sorted((tuple(j["boundary_a"]),tuple(j["boundary_b"]))))
                for j in report["bam_evidence"]["junction_evidence"]}
    rows=tuple((f["chromosome"],f["start0"],f["end0"],f["orientation"],f["junction_kind"],boundaries[f["outgoing_junction"]]) for f in c["fragments"])
    rev=tuple((chrom,a,b,"-" if strand=="+" else "+",rows[i-1][4],rows[i-1][5])
              for i,(chrom,a,b,strand,_,_) in reversed(list(enumerate(rows))))
    return min(r[i:]+r[:i] for r in (rows,rev) for i in range(len(r)))


def _architectures(report):
    return {_signature(c,report) for c in report["candidates"]}


def _variant_links(report):
    return {tuple(sorted((tuple(j["boundary_a"]),tuple(j["boundary_b"])))):j["n_distinct_read_keys"]
            for j in report["bam_evidence"]["junction_evidence"] if j["kind"]=="variant"}


def validate(bundle, out, *, bam=None, confirmed=False):
    raw=_read_bundle(bundle)
    checks=[]
    def check(label, condition):
        if not condition:
            raise AssertionError(label+": FAIL")
        checks.append(label)
        print(label+": PASS",flush=True)
    manual=json.loads(raw["manual"]); auto=json.loads(raw["automatic"])
    d=discovery_from_depths(raw["depth"].decode(),lengths_from_bed(raw["windows"].decode()),legacy_progress=True)
    check("All 28,823 exact autosomal windows",d["n_windows"]==28823 and d["legacy_progress_lines"]==22)
    check("Original depth median and threshold",d["median_primary_depth"]==0.36881 and d["threshold"]==3.0)
    check("All seven original ranked seed records",d["discovered_regions"]==_seeds(raw["seeds"]) and len(d["discovered_regions"])==7)
    check("Exact chromosome-8 highest-depth seed",(d["discovered_regions"][0]["chrom"],d["discovered_regions"][0]["start0"],d["discovered_regions"][0]["end0"])==("chr8",127400000,129000000))
    check("Exact padded 4.5 Mb selected regions",d["plan"]["regions"]==auto["bam_evidence"]["regions"] and d["plan"]["combined_span_bp"]==4500000 and d["plan"]["n_omitted_seeds"]==0)
    for label, saved in (("Manual",manual),("Automatic",auto)):
        check(label+" source graph inventory",saved["source_graph"]==saved["bam_evidence"]["graph"])
        replay=reconstruct(saved["source_graph"],SearchLimits(**saved["limits"]))
        check(label+" graph search exact replay",all(replay[k]==saved[k] for k in ("graph_sha256","search","input_counts","n_candidates","chain_comparison","candidates")))
    check("Same declared BAM snapshot and unchanged evidence/search settings",
          manual["bam_evidence"]["source"]==auto["bam_evidence"]["source"] and
          manual["bam_evidence"]["settings"]==auto["bam_evidence"]["settings"] and manual["limits"]==auto["limits"])
    check("Exact manual versus automatic structural set",_architectures(manual)==_architectures(auto) and len(_architectures(auto))==2)
    a,b=_variant_links(manual),_variant_links(auto)
    check("All four manual junctions and support totals retained with two additional links",len(a)==4 and len(b)==6 and all(b.get(k)==v for k,v in a.items()))
    live=None
    if bam is not None:
        if not confirmed:
            raise ValueError("Use --confirm-bam to attest live input pairing.")
        print("Scanning the declared original BAM (may take time)…",flush=True)
        live_d=discover_bam(bam,sample="COLO320DM",assembly="GRCh37",confirmed=True,
            progress=lambda i,n,c: print(f"Depth scan: {c} ({i+1}/{n})" if c else "Depth scan complete",flush=True))
        check("Live BAM header hash versus saved reconstruction",live_d["source"]["bam_header_sha256"]==auto["bam_evidence"]["source"]["bam_header_sha256"])
        check("Every live depth window equals saved baseline",live_d["depth_windows"]==d["depth_windows"])
        check("Live discovery reproduces seed plan",live_d["plan"]==d["plan"])
        live=reconstruct_discovered(live_d)
        check("Live independent graph and candidate search equal saved automatic report",live is not None and all(live[k]==auto[k] for k in ("source_graph","graph_sha256","search","input_counts","n_candidates","chain_comparison","candidates")))
        check("Live exact variant junction read-key totals",_variant_links(live)==b)
    dst=Path(out)
    dst.mkdir(parents=True,exist_ok=False)
    summary=dict(validation_checks=checks,scope="Saved coverage and graph replay, plus live BAM scan only if explicitly requested. Not biological validation.",
                 live_bam_assessed=live is not None,bundle_file_sha256={FILES[k]:hashlib.sha256(v).hexdigest() for k,v in raw.items()},
                 discovered_regions=d["discovered_regions"],selected_plan=d["plan"],median_primary_depth=d["median_primary_depth"],threshold=d["threshold"])
    (dst/"validation.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")
    if live is not None:
        (dst/"live_automatic_reconstruction.json").write_text(json.dumps(live,indent=2,allow_nan=False)+"\n")
    print(f"ALL {len(checks)} AUTOMATIC DISCOVERY VALIDATION CHECKS PASSED",flush=True)
    print("Scope: "+summary["scope"],flush=True)
    print("Output:",dst,flush=True)
    return summary


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--bundle",required=True,type=Path)
    p.add_argument("--out",required=True,type=Path)
    p.add_argument("--bam",type=Path)
    p.add_argument("--confirm-bam",action="store_true")
    a=p.parse_args()
    validate(a.bundle,a.out,bam=a.bam,confirmed=a.confirm_bam)
