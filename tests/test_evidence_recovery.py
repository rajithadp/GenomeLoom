"""Aggregate evidence recovery observer, invented reads and actual indexed BAM."""
from dataclasses import replace
import json
import zipfile

import pytest

from genomeloom.bam_reconstruction import (
    Region,EvidenceSettings,observed_record,build_graph_from_records,
    read_bam_evidence_records,reconstruct_bam_regions,
)
from genomeloom.evidence_recovery import RecoveryAudit
from genomeloom.junction_evidence import alignment_from_cigar
from validation.validate_bam_reconstruction import fixture_records,create_fixture_bam,REGIONS,LIMITS
from test_breakpoint_clustering import detail_specs,REGIONS as CLUSTER_REGIONS


def run(rows,regions=REGIONS,settings=EvidenceSettings(),**kwargs):
    a=RecoveryAudit()
    ev=build_graph_from_records(rows,regions,sample="Invented",assembly="Synthetic",settings=settings,audit=a,**kwargs)
    assert ev==build_graph_from_records(rows,regions,sample="Invented",assembly="Synthetic",settings=settings,**kwargs)
    r=a.finish(ev)
    assert json.loads(json.dumps(r,allow_nan=False))==r
    return r


def test_known_long_chain_and_duplicate_read_name_in_two_groups():
    r=run(fixture_records())
    f=r["funnel_read_keys"]
    assert f["fetched_three_plus_record_representations"] is None
    assert [f[k] for k in ("eligible_three_plus","linked_three_plus","two_plus_local_variant_observations",
                         "two_plus_accepted_variant_observations","two_plus_consecutive_accepted_variants",
                         "retained_multi_variant_chain")]==[2]*6
    assert r["bridge_attempts"]=={"joined":{"attempts":2,"distinct_read_keys":2}}
    assert r["n_distinct_multi_variant_chains"]==1
    assert r["n_read_keys_with_multi_variant_chain"]==2
    assert r["n_read_keys_with_any_retained_chain"]==4
    assert r["missing_SA_hints"]["single_eligible_geometry_with_missing_SA_hint"]==1
    assert not r["two_plus_accepted_but_no_multi_variant_chain"]


def test_support_threshold_attrition_is_not_bridge_failure():
    r=run(fixture_records(),settings=EvidenceSettings(min_variant_read_keys=3))
    f=r["funnel_read_keys"]
    assert f["two_plus_local_variant_observations"]==2
    assert f["two_plus_accepted_variant_observations"]==0
    assert not r["bridge_attempts"]
    assert r["link_observations"]["below_threshold_variant"]==7


def test_exact_and_clustered_bridge_failure_reasons():
    for t,reason in [(0,"missing_accepted_reference_edge"),(2,"middle_alignment_does_not_tile_whole_segments")]:
        settings=EvidenceSettings(breakpoint_tolerance_bp=t)
        rows=[observed_record(k,a,p,s,settings) for k,a,p,s in detail_specs()]
        r=run(rows,CLUSTER_REGIONS,settings)
        f=r["funnel_read_keys"]
        assert f["two_plus_consecutive_accepted_variants"]==1
        assert f["retained_multi_variant_chain"]==0
        assert r["bridge_attempts"]=={reason:{"attempts":1,"distinct_read_keys":1}}
        assert r["two_plus_accepted_but_no_multi_variant_chain"]=={"all_attempted_bridges_failed":1}


def specs(name,positions,offsets,qlength):
    aligns=[]
    for p,o in zip(positions,offsets):
        cigar=(f"{o}S" if o else "")+"100M"+(f"{qlength-o-100}S" if qlength-o-100 else "")
        aligns.append(alignment_from_cigar("chr7",p+1,"+",cigar,60))
    for i,a in enumerate(aligns):
        sa="".join(f"{b.chrom},{b.start0+1},+,{b.cigar},60,0;" for j,b in enumerate(aligns) if i!=j)
        yield ("RG",name),a,i==0,sa


def test_overlap_gap_and_missing_geometry_are_not_links():
    s=EvidenceSettings()
    rows=[observed_record(k,a,p,sa,s) for name,offsets,length in [
        ("overlap",[0,90,210],400),("gap",[0,250,350],450)]
        for k,a,p,sa in specs(name,[100,400,700],offsets,length)]
    a=alignment_from_cigar("chr7",101,"+","100M200S",60)
    # A single fetched alignment with two SA hints outside all regions.
    sa="chr9,101,+,100S100M100S,60,0;chr9,401,+,200S100M,60,0;"
    rows.append(observed_record(("RG","single"),a,True,sa,s))
    r=run(rows,CLUSTER_REGIONS,s)
    assert r["first_query_order_or_gap_failures"]=={"gap_101_to_250":1,"overlap_1_to_10":1}
    assert r["funnel_read_keys"]["eligible_three_plus"]==2
    assert r["funnel_read_keys"]["linked_three_plus"]==0
    assert r["missing_SA_hints"]["missing_SA_geometry_outside_all_declared_regions"]==1
    assert r["missing_SA_hints"]["three_or_more_hinted_but_fewer_than_three_eligible"]==1
    assert r["n_distinct_chains"]==0


def test_nonconsecutive_accepted_variants_stay_separate():
    s=EvidenceSettings()
    rows=[observed_record(k,a,p,sa,s) for name in ("one","two")
          for k,a,p,sa in specs(name,[100,400,500,700],[0,100,200,300],400)]
    r=run(rows,CLUSTER_REGIONS,s)
    f=r["funnel_read_keys"]
    assert f["two_plus_accepted_variant_observations"]==2
    assert f["two_plus_consecutive_accepted_variants"]==0
    assert f["retained_multi_variant_chain"]==0
    assert r["two_plus_accepted_but_no_multi_variant_chain"]=={"nonconsecutive_accepted_variants":2}
    assert r["link_observations"]["contiguous_reference_split"]==2


def test_live_fetch_raw_inventory_and_scenario_forks(tmp_path):
    pytest.importorskip("pysam")
    bam=create_fixture_bam(tmp_path/"invented.bam")
    raw=RecoveryAudit()
    rows,regions,provenance=read_bam_evidence_records(bam,REGIONS,confirmed=True,audit=raw)
    plain_rows,plain_regions,plain_provenance=read_bam_evidence_records(bam,REGIONS,confirmed=True)
    assert (rows,regions,provenance)==(plain_rows,plain_regions,plain_provenance)
    for t in (0,2):
        audit=raw.fork()
        ev=build_graph_from_records(rows,regions,sample="Invented",assembly="Synthetic",
            settings=EvidenceSettings(breakpoint_tolerance_bp=t),audit=audit,**provenance)
        r=audit.finish(ev)
        assert r["fetch_audit_status"]=="Complete"
        assert r["n_named_nonsecondary_mapped_fetched_keys"]==6
        assert r["funnel_read_keys"]["fetched_three_plus_record_representations"]==2
        assert r["fetched_three_plus_first_group_status"]=={"linked_actual_records":2}
        assert r["n_read_keys_with_multi_variant_chain"]==2
        # Export is aggregate only: these invented source read names/RGs must not leak.
        encoded=json.dumps(r)
        assert '"short1"' not in encoded and '"R1"' not in encoded and '"long"' not in encoded


def test_structural_and_fetch_rejection_counters(tmp_path):
    pysam=pytest.importorskip("pysam")
    raw_bam=tmp_path/"raw.bam"
    bam=tmp_path/"filtered.bam"
    hdr={"HD":{"SO":"unsorted"},"SQ":[{"SN":"chr7","LN":1000}]}
    with pysam.AlignmentFile(raw_bam,"wb",header=hdr) as out:
        for i,(k,a,p,sa) in enumerate(specs("blocked",[100,400,700],[0,100,200],300)):
            r=pysam.AlignedSegment(out.header)
            r.query_name=k[1];r.reference_id=0;r.reference_start=a.start0;r.flag=0 if p else 2048
            r.mapping_quality=5 if i==1 else 60
            r.query_sequence="A"*a.qlength;r.cigarstring=a.cigar;r.set_tag("SA",sa)
            out.write(r)
        r=pysam.AlignedSegment(out.header)
        r.query_name="internal_indel";r.reference_id=0;r.reference_start=100;r.flag=0
        r.mapping_quality=60;r.query_sequence="A"*261;r.cigarstring="100M61I100M"
        out.write(r)
    pysam.sort("-o",str(bam),str(raw_bam));pysam.index(str(bam))
    raw=RecoveryAudit()
    rows,regions,provenance=read_bam_evidence_records(bam,CLUSTER_REGIONS,confirmed=True,audit=raw)
    a=raw.fork()
    ev=build_graph_from_records(rows,regions,sample="Invented",assembly="Synthetic",audit=a,**provenance)
    r=a.finish(ev)
    assert r["fetch_rejections"]["excluded_mapq_or_length"]==dict(
        fetched_record_occurrences=1,distinct_read_keys=1,read_keys_with_three_plus_raw_representations=1)
    assert r["structural_rejections"]["internal_indel_above_limit"]["distinct_read_keys"]==1
    assert r["funnel_read_keys"]["fetched_three_plus_record_representations"]==1
    assert r["fetched_three_plus_first_group_status"]=={"excluded_or_unsupported_alignment":1}


def test_validator_exact_saved_archive_and_unchanged_graph(tmp_path):
    pytest.importorskip("pysam")
    from validation.validate_evidence_recovery import validate
    bam=create_fixture_bam(tmp_path/"invented.bam")
    baseline=reconstruct_bam_regions(bam,REGIONS,sample="Invented",assembly="Synthetic",confirmed=True,limits=LIMITS)
    bundle=tmp_path/"baseline.zip"
    with zipfile.ZipFile(bundle,"w") as z:
        z.writestr("exact_reconstruction.json",json.dumps(baseline))
    out=tmp_path/"audit"
    reports=validate(bam,bundle,out,(0,2))
    assert [r["saved_scenario_replayed"] for r in reports]==[True,False]
    assert all(r["observer_invariance"]=="Passed" for r in reports)
    assert all(r["n_read_keys_with_multi_variant_chain"]==2 for r in reports)
    assert (out/"summary.tsv").is_file()
