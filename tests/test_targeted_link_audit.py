"""Invented indexed BAM checks of strict-versus-diagnostic linkage."""
import csv
import json
from pathlib import Path
import zipfile

import pytest

from genomeloom.bam_reconstruction import EvidenceSettings, Region, reconstruct_bam_regions
from validation.validate_targeted_link_audit import (
    validate, summarize_targets, COLO320DM_TARGETS
)


def fixture(tmp_path):
    pysam=pytest.importorskip("pysam")
    header={"HD":{"VN":"1.6","SO":"coordinate"},"SQ":[
        {"SN":"chr6","LN":10000},{"SN":"chr8","LN":10000}], "RG":[{"ID":"invented"}]}
    path=tmp_path/"invented.bam"
    raw=tmp_path/"unsorted.bam"
    with pysam.AlignmentFile(raw,"wb",header=header) as b:
        def make(name, spec, other, primary):
            chrom,start,cigar,mq,flag=spec
            r=pysam.AlignedSegment(b.header)
            r.query_name=name
            r.flag=flag | (0 if primary else 2048)
            r.reference_id=b.get_tid(chrom)
            r.reference_start=start
            r.mapping_quality=mq
            r.cigarstring=cigar
            r.query_sequence="A"*r.infer_query_length()
            r.set_tag("RG","invented")
            if other:
                c,s,cig,m,_=other
                r.set_tag("SA",f"{c},{s+1},+,{cig},{m},0;")
            b.write(r)
        a=("chr6",1000,"100M300S",60,0)
        partner=("chr8",2000,"100S100M200S",60,0)
        def pair(name,x,y,emit_y=True):
            make(name,x,y,True)
            if emit_y:make(name,y,x,False)
        pair("strict_READ_1",a,partner)
        pair("strict_READ_2",a,partner)
        pair("strict_singleton",a,("chr8",2100,"100S100M200S",60,0))
        pair("low_mapq",a,("chr8",2000,"100S100M200S",5,0))
        pair("overlap",a,("chr8",2000,"95S100M205S",60,0))
        pair("gap",a,("chr8",2000,"250S100M50S",60,0))
        pair("large_indel",("chr6",1000,"50M55D50M300S",60,0),partner)
        pair("found_outside",a,("chr8",3000,"100S100M200S",60,0))
        pair("missing_SA",a,("chr8",4000,"100S100M200S",60,0),False)
        pair("secondary_only",a,("chr8",5000,"100S100M200S",60,256))
        # Same reference start/end/strand, but query geometry differs from SA.
        hinted=("chr8",6000,"100S100M200S",60,0)
        make("locus_only",a,hinted,True)
        make("locus_only",("chr8",6000,"101S100M199S",60,0),a,False)
        # SA hint toward focus chromosome on another-region record; actual chr6
        # record is absent. Must not create an actual cross-chromosome pair.
        make("hint_only_focus",partner,a,True)
    pysam.sort("-o",str(path),str(raw));pysam.index(str(path))
    regions=[Region("chr6",900,1300),Region("chr8",1900,2300)]
    report=reconstruct_bam_regions(path,regions,sample="Invented",assembly="Synthetic",confirmed=True)
    bundle=tmp_path/"baseline.zip"
    with zipfile.ZipFile(bundle,"w") as z:z.writestr("expanded_report_0bp.json",json.dumps(report))
    return path,bundle,report


def read_tsv(p):
    return list(csv.DictReader(p.open(),delimiter="\t"))


def test_end_to_end_actual_only_diagnostics(tmp_path):
    bam,bundle,report=fixture(tmp_path)
    out=tmp_path/"result"
    summary=validate(bam,bundle,out,"chr6",True)
    assert summary["saved_exact_candidates"]==report["n_candidates"]
    assert summary["focused_read_keys"]==12
    assert summary["focused_keys_with_only_SA_focus_hint"]==1
    assert summary["missing_SA_outcomes"]["outside_saved_regions:exact_actual_geometry_found"]==1
    assert summary["missing_SA_outcomes"]["outside_saved_regions:locus_only_no_exact_detailed_geometry"]==1
    assert summary["missing_SA_outcomes"]["outside_saved_regions:no_actual_record_found_at_requested_start"]==2
    assert summary["missing_SA_outcomes"]["overlaps_saved_region:no_actual_record_found_at_requested_start"]==1
    pairs=read_tsv(out/"actual_pair_summary.tsv")
    pairs_by_end={tuple(json.loads(x["boundary_b"])):x for x in pairs
                  if tuple(json.loads(x["boundary_a"]))==("chr6",1100,"R")}
    a=pairs_by_end["chr8",2000,"L"]
    assert int(a["distinct_actual_read_keys"])==5
    assert int(a["strict_accepted_read_keys"])==2
    assert json.loads(a["reason_read_key_counts"])["query_overlap"]==1
    assert json.loads(a["reason_read_key_counts"])["query_gap_above_limit"]==1
    assert json.loads(a["reason_read_key_counts"])["mapq"]==1
    assert int(pairs_by_end["chr8",2100,"L"]["strict_below_threshold_read_keys"])==1
    assert int(pairs_by_end["chr8",3000,"L"]["lookup_only_read_keys"])==1
    assert int(pairs_by_end["chr8",3000,"L"]["strict_accepted_read_keys"])==0
    assert int(pairs_by_end["chr8",6000,"L"]["lookup_only_read_keys"])==1
    assert ("chr8",4000,"L") not in pairs_by_end
    assert ("chr8",5000,"L") not in pairs_by_end
    hints=read_tsv(out/"SA_hint_pair_observations.tsv")
    unresolved=[h for h in hints if tuple(json.loads(h["boundary_b"]))==("chr8",4000,"L")]
    assert unresolved and all(h["exact_partner_actual_after_lookup"]=="False" for h in unresolved)
    assert any(h["exact_partner_actual_after_lookup"]=="True" for h in hints
               if tuple(json.loads(h["boundary_b"]))==("chr8",3000,"L"))
    rows=read_tsv(out/"actual_pair_observations.tsv")
    assert any("internal_deletion_above_limit" in json.loads(x["pair_diagnostic_failures"]) for x in rows)
    # No actual read names, read groups, or read sequences in delivered files.
    for p in out.iterdir():
        data=p.read_text()
        assert "strict_READ_1" not in data and "missing_SA\t" not in data and '"invented"' not in data and "AAAAAA" not in data


def test_reject_stale_source_and_existing_directory(tmp_path):
    bam,bundle,_=fixture(tmp_path)
    with pytest.raises(ValueError,match="new output"):
        validate(bam,bundle,tmp_path,"chr6",True)
    with pytest.raises(ValueError,match="Explicit BAM confirmation"):
        validate(bam,bundle,tmp_path/"unconfirmed","chr6",False)
    with zipfile.ZipFile(bundle) as z:
        r=json.loads(z.read("expanded_report_0bp.json"))
    r["bam_evidence"]["source"]["bam_header_sha256"]="0"*64
    bad=tmp_path/"bad.zip"
    with zipfile.ZipFile(bad,"w") as z:z.writestr("expanded_report_0bp.json",json.dumps(r))
    with pytest.raises(ValueError,match="header or BAM/BAI"):
        validate(bam,bad,tmp_path/"bad-result","chr6",True)
    assert not (tmp_path/"bad-result").exists()


def test_target_counts_are_distinct_key_unions_and_side_sensitive():
    p=COLO320DM_TARGETS["inverted_sign_chr6_chr8"]
    base=dict(audit_read_id="R01",boundary_a=p[0],boundary_b=p[1],origin="regional_actual_records",
              pair_diagnostic_failures=["query_overlap"],baseline_group_status="ambiguous_query_order_or_gap",
              baseline_exact_status="not_in_strict_exact_pair_support")
    wrong=dict(base,boundary_a=(p[0][0],p[0][1],"L" if p[0][2]=="R" else "R"),audit_read_id="R02")
    found=dict(base,origin="includes_SA_lookup_actual_record")
    result=summarize_targets([base,base,found,wrong],{},EvidenceSettings(),{"target":p})
    assert all(r["actual_pair_read_keys"]==1 and r["lookup_only_read_keys"]==0 and
               r["reason_read_key_counts"]=={"query_overlap":1} and r["strict_matching_actual_read_keys"]==0 for r in result)
