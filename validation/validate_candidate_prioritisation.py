"""Reproduce the saved topology replay, then audit exact candidate families.

No BAM/FASTA access. All emitted candidate identities are checked by a separate
variant-cut coordinate oracle. Exact projection is checked against the prior
refinement witness on a deterministic stratified subset; the full replay is
also compared to the prior saved topology output byte for byte.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import hashlib
import json
from pathlib import Path
import tempfile

from genomeloom.candidate_prioritisation import CandidateReview, architecture_key, family_id, SCOPE
from genomeloom.reference_run_search import ReferenceRunLimits, refinement_witness
from validation.validate_reference_run_topology import validate as replay_topology, _sha
from validation.validate_targeted_link_audit import write_tsv
from validation.validate_evidence_recovery import check


def independent_key(candidate, graph, circular):
    """Independent decomposition at variant-edge indexes from raw graph tokens."""
    segments={s["id"]:s for s in graph["segments"]}
    variants={j["id"] for j in graph["junctions"] if j["kind"]=="variant"}
    t=[tuple(x) for x in candidate["canonical_tokens"]]
    breaks=[i+1 for i,x in enumerate(t) if x[2] in variants]
    check(bool(breaks),"Expected variant transition.")
    if circular:
        groups=[(t+t)[a:b] for a,b in zip(breaks,breaks[1:]+[breaks[0]+len(t)])]
    else:
        cuts=[0]+breaks+[len(t)]
        groups=[t[a:b] for a,b in zip(cuts,cuts[1:])]
    spans=[]
    for group in groups:
        ss=[segments[x[0]] for x in group]
        check(len({x["chrom"] for x in ss})==1 and len({x[1] for x in group})==1,"Invalid reference run.")
        a=min(x["start0"] for x in ss);b=max(x["end0"] for x in ss)
        check(sum(x["end0"]-x["start0"] for x in ss)==b-a,"Reference run not a contiguous interval.")
        spans.append((ss[0]["chrom"],a,b,group[0][1]))
    spans=tuple(spans)
    rev=tuple((c,a,b,{"+":"-","-":"+"}[d]) for c,a,b,d in reversed(spans))
    if circular:
        orientations=[tuple(s[(i+k)%len(s)] for k in range(len(s))) for s in (spans,rev) for i in range(len(s))]
        return min(orientations)
    return min(spans,rev)


def projection_oracle(review,result,per_stratum=8):
    """Deterministic stratification by graph, topology and projection outcome.

    Cross-check the previous exact witness with merged run spans as its input,
    without reusing the production projection adjacency or tiling index.
    """
    strata=defaultdict(list)
    for row in result["projections"]:
        k=(row["sample"],row["assembly"],row["graph_sha256"],row["topology"],row["projection_status"])
        strata[k].append(row)
    checked=Counter()
    for k,rows in sorted(strata.items()):
        g=review.graphs[k[:3]]
        circular=k[3]=="circular"
        for row in sorted(rows,key=lambda x:hashlib.sha256(x["family_id"].encode()).hexdigest())[:per_stratum]:
            _,_,_,key=review.families[row["family_id"]]
            f=[dict(chromosome=c,start0=a,end0=b,orientation=d,junction_kind="variant") for c,a,b,d in key]
            if not circular: f[-1]["junction_kind"]=None
            original=dict(id=row["family_id"],fragments=f,fragment_occurrences=len(f))
            witness=refinement_witness(original,g["graph"],ReferenceRunLimits(32,g["repeat"]),circular=circular)
            expected=k[4]
            actual=witness["status"]
            if expected.startswith("Required_") and expected.endswith("_transition_not_declared"):
                kind=expected[len("Required_"):-len("_transition_not_declared")]
                check(actual=="Required_transition_not_declared" and witness["required_kind"]==kind,
                      "Projection missing transition differs from prior witness.")
            else:
                check(actual==expected,"Projection outcome differs from prior witness.")
            if actual=="Feasible":
                check(witness["max_atom_multiplicity"]==row["max_atom_multiplicity"],
                      "Projection atom multiplicity differs.")
                # Cross-check full tokens when family was emitted at any bound.
                for b in sorted(g["bounds"]):
                    inventory=review.by_graph_bound[(*k[:3],b,circular)][0]
                    if row["family_id"] in inventory:
                        check(tuple(tuple(t) for t in witness["canonical_tokens"])==inventory[row["family_id"]],
                              "Prior witness tokens differ from emitted candidate.")
            checked[expected]+=1
    return dict(n_projection_checks=sum(checked.values()),n_projection_strata=len(strata),
                max_checks_per_stratum=per_stratum,checked_outcomes=dict(sorted(checked.items())),status="PASS")


def _same_tree(replayed,saved):
    paths={p.relative_to(replayed) for p in replayed.rglob("*") if p.is_file()}
    old={p.relative_to(saved) for p in saved.rglob("*") if p.is_file()}
    check(paths==old,"Saved topology report directory inventory differs.")
    for p in sorted(paths):
        a,b=replayed/p,saved/p
        check(a.stat().st_size==b.stat().st_size and _sha(a)==_sha(b),f"Saved topology report differs: {p}")
    return len(paths)


def validate(bundle,reference_run_dir,topology_dir,out, *, on_comparison=None):
    bundle,reference_run_dir,topology_dir,out=map(Path,(bundle,reference_run_dir,topology_dir,out))
    check(not out.exists(),"Choose a new output directory.")
    prior=json.loads((topology_dir/"manifest.json").read_text())
    check(prior["saved_graph_and_prior_reference_run_replay"]=="PASS","Expected validated topology report.")
    bounds=prior["run_bounds"];review=CandidateReview();identity_checks=0
    def collect(ident,r,c,evidence):
        nonlocal identity_checks
        for circular in (True,False):
            for candidate in r["circular_candidates" if circular else "open_candidates"]:
                expected=independent_key(candidate,r["source_graph"],circular)
                check(expected==architecture_key(candidate,circular),"Family geometry differs from independent variant-cut oracle.")
                identity_checks+=1
        review.add(ident,r,c,evidence)
        if on_comparison is not None:
            on_comparison(ident,r,c,evidence)
    out.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".candidate_review_",dir=out.parent) as temp:
        temp=Path(temp)
        replay=replay_topology(bundle,reference_run_dir,temp/"replay",bounds,on_comparison=collect)
        n_files=_same_tree(temp/"replay",topology_dir)
        check(replay==prior,"Prior topology manifest differs.")
        print("Saved topology reports byte-for-byte replay: PASS",flush=True)
        result=review.finish()
        audit=projection_oracle(review,result)
        print(f"Exact family identities: {identity_checks} PASS; sampled projection witnesses: {audit['n_projection_checks']} PASS",flush=True)
        stage=temp/"reports";stage.mkdir()
        for name in ("families","bounds","projections","observations"):
            write_tsv(stage/(name+".tsv"),result[name],[])
        counts=defaultdict(Counter)
        for f in result["families"]:
            counts[f["sample"]][f["topology"]]+=1
        manifest=dict(scope=SCOPE,input_archive_sha256=_sha(bundle),
            prior_topology_manifest_sha256=_sha(topology_dir/"manifest.json"),
            saved_topology_files_replayed=n_files,run_bounds=bounds,
            n_comparisons=len(review.scenario_keys),n_candidate_observations=identity_checks,
            n_exact_families=len(result["families"]),families_by_sample={s:dict(c) for s,c in sorted(counts.items())},
            n_distinct_graph_digests=len(review.graphs),n_family_graph_projections=result["n_family_graph_projections"],
            identity_oracle="PASS",projection_oracle=audit,review_order_scope="Within sample, assembly and topology; no learned or fitted score.",
            dosage_status="Not_assessed",physical_localisation="Not_assessed")
        check(identity_checks==len(result["observations"]),"Observation identity count differs.")
        (stage/"manifest.json").write_text(json.dumps(manifest,indent=2,allow_nan=False)+"\n")
        check(not out.exists(),"Output directory appeared during validation.")
        stage.rename(out)
    print("ALL CANDIDATE PRIORITISATION REPLAY CHECKS PASSED (see sampled oracle scope).",flush=True)
    print("Output:",out,flush=True)
    return manifest


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--bundle",type=Path,required=True)
    p.add_argument("--reference-run-dir",type=Path,required=True)
    p.add_argument("--topology-dir",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    validate(a.bundle,a.reference_run_dir,a.topology_dir,a.out)
