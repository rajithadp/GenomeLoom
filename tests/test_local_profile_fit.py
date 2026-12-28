"""No truth-dependent inputs; exact replay and conditional-depth safeguards."""
from copy import deepcopy
import json
import zipfile

import pytest

from genomeloom.local_profile_fit import fit_local_profiles,primitive_profile,proportional_fit
from genomeloom.reference_run_search import reconstruct_reference_runs,ReferenceRunLimits
from genomeloom.bam_reconstruction import reconstruct_regional_evidence
from validation.validate_local_profile_fit import independent_fit_audit,validate


def fixture():
    # A and B have an observed head-to-tail cycle, B also has a repeat edge.
    # Z is an unused observed background segment. Topology and multiplicities
    # are enumerated by the actual reference-run engine.
    graph=dict(schema_version=1,sample="Invented",assembly="Synthetic",
               coordinate_system="0-based half-open",
               segments=[dict(id=s,chrom=c,start0=0,end0=100000)
                         for s,c in (("A","chrA"),("B","chrB"),("Z","chrZ"))],
               junctions=[
                   dict(id="AB",a=dict(segment="A",side="R"),b=dict(segment="B",side="L"),kind="variant"),
                   dict(id="BA",a=dict(segment="B",side="R"),b=dict(segment="A",side="L"),kind="variant"),
                   dict(id="BB",a=dict(segment="B",side="R"),b=dict(segment="B",side="L"),kind="variant"),
               ],chains=[])
    evidence=dict(graph=graph,regions=[dict(chrom=c,start0=0,end0=100000) for c in ("chrA","chrB","chrZ")],
                  segment_depth=[dict(segment_id=s,chrom=c,start0=0,end0=100000,
                   matched_alignment_bases=d*100000,mean_matched_alignment_depth=d,n_distinct_read_keys=int(d))
                  for s,c,d in (("A","chrA",100),("B","chrB",200),("Z","chrZ",0))],
                  junction_evidence=[dict(junction_id=j,kind="variant",n_distinct_read_keys=n)
                                     for j,n in (("AB",9),("BA",7),("BB",4))])
    return evidence,reconstruct_reference_runs(graph,ReferenceRunLimits(6,4,300,100000),
                                                regions=evidence["regions"])


def test_ratio_and_scale_nonidentifiability():
    assert primitive_profile([1,2,0])==((1,2,0),1)
    assert primitive_profile([2,4,0])==((1,2,0),2)
    assert primitive_profile([0,0])==(None,0)
    with pytest.raises(ValueError):
        primitive_profile([True,1])


def test_depth_prioritises_repeat_profile_without_truth():
    e,r=fixture()
    f=fit_local_profiles(e,r,confirmed=True)
    independent_fit_audit(f)
    assert f["observations"][-1]["segment_id"]=="Z"
    assert f["observations"][-1]["mean_matched_alignment_depth"]==0
    best=f["circular"]["profiles"][0]
    assert best["primitive_multiplicities"]==[1,2,0]
    assert best["relative_squared_residual"]==0
    assert best["depth_per_primitive_occurrence"]==100
    # Every proportional profile ties regardless of scale/structural differences.
    members=[c for c in f["circular"]["candidates"] if c["rank"]==1]
    assert len(members)==best["n_candidates"]>=2
    assert {c["profile_multiplier"] for c in members}=={1,2}
    assert all(c["assessed_multiplicities"]==[c["profile_multiplier"],2*c["profile_multiplier"],0]
               for c in members)
    assert f==json.loads(json.dumps(f))
    assert {j["junction_id"] for j in f["junction_review"]}=={"AB","BA","BB"}


def test_missing_high_depth_and_unused_zero_depth_are_not_ignored():
    obs=[dict(length_bp=100,mean_matched_alignment_depth=x) for x in (100,200,0)]
    true=proportional_fit([1,2,0],obs)
    missing=proportional_fit([0,2,0],obs)
    background=proportional_fit([1,2,1],obs)
    assert true["relative_squared_residual"]==0
    assert missing["relative_squared_residual"]>0
    assert background["relative_squared_residual"]>0


def test_abstention_confirmation_and_bad_depth():
    e,r=fixture()
    with pytest.raises(ValueError,match="Explicitly confirm"):
        fit_local_profiles(e,r)
    f=fit_local_profiles(e,r,confirmed=True,min_segment_bp=100001)
    assert f["observation_status"].startswith("Not_assessed")
    assert f["circular"]["n_profiles"]==0
    assert all(c["rank"] is None for c in f["circular"]["candidates"])
    independent_fit_audit(f)
    e["segment_depth"][0]["mean_matched_alignment_depth"]+=1
    with pytest.raises(ValueError,match="Depth arithmetic"):
        fit_local_profiles(e,r,confirmed=True)


def test_truncated_search_not_promoted_to_complete():
    e,_=fixture()
    r=reconstruct_reference_runs(e["graph"],ReferenceRunLimits(6,4,1,100000),regions=e["regions"])
    f=fit_local_profiles(e,r,confirmed=True)
    assert f["circular"]["search_status"]=="Truncated"
    assert f["circular"]["status"]=="Ranked_emitted_profiles_search_truncated"
    independent_fit_audit(f)


def test_end_to_end_archive_replay_and_rational_oracle(tmp_path):
    e,r=fixture()
    e.update(scope="Invented conditional evidence fixture",coherent_port_projection={"tolerance_bp":20})
    n=reconstruct_regional_evidence(e)
    z=tmp_path/"fixture.zip"
    with zipfile.ZipFile(z,"w") as a:
        a.writestr("reports/manifest.json",json.dumps(dict(
            mode="Live_conditional_graph_replay",strict_graph_replay="PASS",sample="Invented",
            assembly="Synthetic",tolerances=[20],run_bound=6)))
        a.writestr("reports/conditional_native_20bp.json",json.dumps(n))
        a.writestr("reports/conditional_reference_runs_20bp.json",json.dumps(r))
    output=tmp_path/"result"
    summary=validate(z,output,min_segment_bp=(1000,10000),confirmed=True)
    assert len(summary)==4
    f=json.loads((output/"fit_20bp_min_10000bp.json").read_text())
    assert f["circular"]["profiles"][0]["primitive_multiplicities"]==[1,2,0]
    bad=deepcopy(f)
    bad["circular"]["profiles"][0]["relative_squared_residual"]=0.3
    with pytest.raises(ValueError,match="Independent proportional fit"):
        independent_fit_audit(bad)
