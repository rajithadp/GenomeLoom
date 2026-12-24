"""Synthetic original-CIGAR evidence, not biological truth."""
import hashlib
import json
from types import SimpleNamespace
import zipfile

import pytest

from genomeloom.indel_anchor_evidence import (
    anchor_counts, audit_indel_anchors, geometry_track, sequence_track, MAX_COLUMNS,
)
from genomeloom.junction_evidence import alignment_from_cigar
from genomeloom.terminal_anchor_evidence import compatible_choices
from validation.validate_indel_anchors import validate
from validation.validate_terminal_anchors import validate as validate_terminal
from test_terminal_anchor_evidence import S, REGIONS, records, make_fixture


def test_indel_budget_and_no_trim_across_gap():
    t="="*6+"I"+"="*5+"DD"+"="*20
    assert anchor_counts(t,0,2) is None
    v=anchor_counts(t,0,3)
    assert (v.matches,v.inserted_bp,v.deleted_bp,v.retained_query_bp,v.retained_reference_bp)==(20,1,2,21,22)
    assert v.exact
    assert anchor_counts(t,6,3) is None
    assert anchor_counts(t,7,3) is None
    assert anchor_counts("="*19+"D",0,3) is None
    assert anchor_counts("="*20+"DDDD",0,0).exact
    assert not anchor_counts("="*19+"?",0,0).exact
    assert not anchor_counts("="*19+"X",0,0).exact
    assert not anchor_counts("M"*20,0,0).exact
    assert anchor_counts(None,0,3) is None
    with pytest.raises(ValueError):
        anchor_counts("="*20,0,4)


@pytest.mark.parametrize("strand",["+","-"])
def test_sequence_track_reference_orientation_with_both_indel_types(strand):
    # Stored SEQ is reference-oriented for both strands. Real sequence contains
    # a one-base insertion and one skipped reference base.
    a=alignment_from_cigar("chr6",101,strand,"6H2S3M1I4M1D25M3S4H",60)
    ref_bases="ACGTTGCA"+"ATGCGTACCAAGTTCGAATCGGTCA"
    assert len(ref_bases)==33
    query=ref_bases[:3]+"C"+ref_bases[3:7]+ref_bases[8:]
    seq="NN"+query+"NNN"
    r=SimpleNamespace(query_sequence=seq,query_alignment_start=2,
        query_alignment_end=2+len(query),infer_query_length=lambda:len(seq))
    ref=SimpleNamespace(fetch=lambda chrom,start,end:ref_bases[start-100:end-100])
    t="==="+"I"+"===="+"D"+"="*25
    left=sequence_track(r,a,"left",ref)
    right=sequence_track(r,a,"right",ref)
    assert (left,right)==(t[:MAX_COLUMNS],t[::-1][:MAX_COLUMNS]) if strand=="+" else (left,right)==(t[::-1][:MAX_COLUMNS],t[:MAX_COLUMNS])
    side="left" if strand=="+" else "right"
    v=anchor_counts(sequence_track(r,a,side,ref),0,2)
    assert v.exact and v.inserted_bp==v.deleted_bp==1
    assert anchor_counts(sequence_track(r,a,side,ref),0,1) is None
    r.query_sequence=None
    assert sequence_track(r,a,side,ref) is None


def test_recovers_exact_interchromosomal_alternatives_without_double_counting():
    # 2 bp overlap; early anchor needs a 1 bp deletion and late a 1 bp
    # insertion. Both remain structurally eligible under original settings.
    a=("chr6",1000,"+","192M1D8M300S",60)
    b=("chr16",2000,"-","102S193M1I6M198S",60)
    rows=records((a,b))
    key=rows[0].read_key
    groups={key:rows}
    tracks={(key,r.alignment.geometry,side):geometry_track(r.alignment,side).replace("M","=")
            for r in rows for side in ("left","right")}
    args=(groups,{},REGIONS,S,{key:"R00001"},tracks)
    assert not compatible_choices(rows,S,REGIONS,20)[0]
    z,*_=audit_indel_anchors(*args,0)
    assert z["compatible_read_groups"]==0
    s,obs,families,pairs=audit_indel_anchors(*args,1)
    assert s["compatible_read_groups"]==s["exact_complete_chain_read_groups"]==1
    assert s["exact_chain_read_keys_using_indels"]==1
    assert len(obs)==1 and len(obs[0]["cut_observations"])==3
    assert all(p["n_exact_chain_read_keys"]==1 for p in pairs)
    assert s["recurrent_exact_pairs"]==0
    assert all(not f["meets_original_read_threshold"] for f in families)
    # Change actual sequence on one side, preserving geometry.
    tracks[(key,rows[0].alignment.geometry,"right")]=tracks[(key,rows[0].alignment.geometry,"right")].replace("=","X")
    s,*_=audit_indel_anchors(*args,1)
    assert s["compatible_read_groups"]==1 and s["exact_complete_chain_read_groups"]==0


def test_joint_query_extent_enforced():
    # Anchor extension is checked against the retained query span, not just
    # original alignment length. Synthetic callback forces an incompatible
    # demand on a middle segment after opposite-end trims.
    a=("chr6",1000,"+","200M400S",60)
    b=("chr16",2000,"+","198S102M300S",60)
    c=("chr6",1300,"+","298S200M102S",60)
    rows=records((a,b,c))
    def extent(r,side,trim):
        # Only allow 1 bp trims; middle record has two trims (100 bp left).
        return (101 if r is rows[1] else 20) if trim==1 else None
    choices,status=compatible_choices(rows,S,REGIONS,20,anchor_extent=extent)
    assert not choices and status=="no_complete_compatible_chain"


def test_full_saved_sequence_replay_and_new_scenarios(tmp_path):
    bam,bundle,overlap,fasta=make_fixture(tmp_path)
    fsha=hashlib.sha256(fasta.read_bytes()).hexdigest()
    old=tmp_path/"old"
    validate_terminal(bam,bundle,overlap,old/"fixture",confirmed=True,reference=fasta,reference_sha256=fsha)
    archive=tmp_path/"terminal.zip"
    with zipfile.ZipFile(archive,"w") as z:
        for p in old.rglob("*"):
            if p.is_file():z.write(p,p.relative_to(old))
    out=tmp_path/"indels"
    m=validate(bam,bundle,overlap,archive,out,reference=fasta,reference_sha256=fsha,confirmed=True)
    assert m["strict_overlap_terminal_replay"]==m["zero_budget_replay"]=="PASS"
    assert [r["max_indel_bp_per_anchor"] for r in m["scenarios"]]==[0,1,2,3]
    assert m["scenarios"][0]["exact_chain_read_keys_using_indels"]==0
    assert m["scenarios"][1]["exact_chain_read_keys_using_indels"]==2
    for p in out.rglob("*"):
        if p.is_file():
            assert "private_" not in p.read_text()
            assert "AAAAAAAA" not in p.read_text()
    bad=tmp_path/"bad.zip"
    with zipfile.ZipFile(archive) as src,zipfile.ZipFile(bad,"w") as dst:
        for n in src.namelist():
            data=src.read(n)
            if n=="fixture/manifest.json":
                d=json.loads(data);d["sequence_validation"]["compared_terminal_ends"]+=1
                data=json.dumps(d)
            dst.writestr(n,data)
    with pytest.raises(ValueError,match="Saved terminal anchor manifest differs"):
        validate(bam,bundle,overlap,bad,tmp_path/"rejected",
            reference=fasta,reference_sha256=fsha,confirmed=True)
    assert not (tmp_path/"rejected").exists()


def test_local_exact_is_not_complete_chain_exact():
    a=("chr6",1000,"+","200M400S",60)
    b=("chr16",2000,"+","198S150M252S",60)
    c=("chr6",1300,"+","346S200M54S",60)
    rows=records((a,b,c))
    key=rows[0].read_key
    tracks={(key,r.alignment.geometry,side):geometry_track(r.alignment,side).replace("M","=")
            for r in rows for side in ("left","right")}
    tracks[(key,rows[2].alignment.geometry,"left")]="X"*MAX_COLUMNS
    s,obs,_,pairs=audit_indel_anchors({key:rows},{},REGIONS,S,{key:"R00001"},tracks,0)
    assert s["compatible_read_groups"]==1 and s["exact_complete_chain_read_groups"]==0
    assert len(obs)==2
    assert all(c["local_sequence_status"]=="exact_both_anchors" for c in obs[0]["cut_observations"])
    assert all(not c["complete_chain_exact"] for r in obs for c in r["cut_observations"])
    assert all(p["n_exact_chain_read_keys"]==0 for p in pairs)
