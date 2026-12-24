"""Invented read chains and FASTA; no biological or external caller truth."""
import csv
from dataclasses import replace
import hashlib
import json
from types import SimpleNamespace
import zipfile

import pytest

from genomeloom.bam_reconstruction import EvidenceSettings, Region, observed_record, reconstruct_bam_regions
from genomeloom.junction_evidence import alignment_from_cigar
from genomeloom.overlap_evidence import resolve_group
from genomeloom.terminal_anchor_evidence import compatible_choices, terminal_context, terminal_rows, slice_counts
from validation.validate_overlap_evidence import validate as validate_overlap
from validation.validate_terminal_anchors import validate, aligned_mask

S=EvidenceSettings()
REGIONS=(Region("chr6",900,1700),Region("chr16",1900,2600))
A=("chr6",1000,"+","200M300S",60)
B=("chr16",2000,"-","102S200M198S",60)
PART_A=("chr6",1000,"+","179M1D21M300S",60)
PART_B=("chr16",2000,"-","102S178M1I21M198S",60)


def actual(spec):
    c,s,strand,cigar,mq=spec
    return alignment_from_cigar(c,s+1,strand,cigar,mq)


def sa(spec):
    c,s,strand,cigar,mq=spec
    return f"{c},{s+1},{strand},{cigar},{mq},0;"


def records(specs):
    return tuple(observed_record(("rg","private_read"),actual(s),i==0,
        "".join(sa(t) for j,t in enumerate(specs) if i!=j),S) for i,s in enumerate(specs))


def test_exactly_one_anchor_feasible_cut_but_all_cuts_rejected():
    rows=records((PART_A,PART_B))
    assert resolve_group(rows,S,REGIONS,2)[1]=="terminal_ungapped_anchor_insufficient"
    choices,status=compatible_choices(rows,S,REGIONS,20)
    assert status=="geometrically_compatible"
    c,=choices[1]
    assert (c.early_trim,c.late_trim)==(1,1)
    assert c.pair==(("chr16",2198,"R"),("chr6",1200,"R"))
    assert len(compatible_choices(rows,S,REGIONS,15)[0][1])==3
    r,=terminal_rows({rows[0].read_key:rows},{rows[0].read_key:"R1"})
    assert (r["early_terminal_run_bp"],r["late_terminal_run_bp"])==(21,21)
    assert (r["early_next_op"],r["late_next_op"])==("D","I")


def test_reverse_query_orientation_mirrors_alternatives():
    normal=compatible_choices(records((PART_A,PART_B)),S,REGIONS,20)[0]
    backwards=records(((*PART_B[:2],"+",*PART_B[3:]),(*PART_A[:2],"-",*PART_A[3:])))
    reverse=compatible_choices(backwards,S,REGIONS,20)[0]
    assert tuple(c.pair for c in normal[1])==tuple(reversed([c.pair for c in reverse[1]]))


def test_joint_cut_feasibility():
    # Middle span retains 101 aligned bases before trimming. Both neighboring
    # overlaps individually require at least one middle-base trim at 20 bp,
    # leaving 99 bases overall. A pair-wise test alone would be incorrect.
    a=("chr6",1000,"+","179M1D21M400S",60)
    b=("chr16",2000,"+","198S101M301S",60)
    c=("chr6",1300,"+","297S21M1I178M103S",60)
    rows=records((a,b,c))
    assert compatible_choices(rows,S,REGIONS,20)[1]=="no_complete_compatible_chain"
    ts,status=compatible_choices(rows,S,REGIONS,15)
    assert status=="geometrically_compatible"
    assert set(ts)=={1,2}
    assert max(x.late_trim for x in ts[1])<=1
    assert max(x.early_trim for x in ts[2])<=1


def test_recheck_reciprocity_and_reference_choices():
    rows=records((A,B))
    assert compatible_choices((rows[0],replace(rows[1],sa_geometries=frozenset())),
        S,REGIONS,20)[1]=="missing_reciprocal_SA"
    same=("chr6",1198,"+","198S200M102S",60)
    assert compatible_choices(records((A,same)),S,REGIONS,20)[1]=="feasible_reference_contiguous_choice"
    assert compatible_choices(rows,S,(Region("chr6",900,1199),REGIONS[1]),20)[1]=="feasible_cut_outside_declared_regions"


@pytest.mark.parametrize("strand",["+","-"])
def test_mask_uses_reference_orientation_and_stored_soft_clip(strand):
    # Stored SEQ is reference-oriented for either BAM strand. Each call
    # walks inward from the corresponding reference side.
    a=alignment_from_cigar("chr6",101,strand,"6H2S6M3S4H",60)
    r=SimpleNamespace(query_sequence="NNACGTTCNNN",query_alignment_start=2,
        query_alignment_end=8,infer_query_length=lambda:11)
    ref=SimpleNamespace(fetch=lambda chrom,start,end:"ACGTAC"[start-100:end-100])
    left=aligned_mask(r,a,"left",ref,6)
    right=aligned_mask(r,a,"right",ref,6)
    assert (left,right)==("====X=","=X====") if strand=="+" else (left,right)==("=X====","====X=")
    assert slice_counts(left,0,6)==dict(matches=5,mismatches=1,ambiguous=0)
    assert slice_counts(left,1,6) is None


def make_fixture(tmp_path):
    pysam=pytest.importorskip("pysam")
    raw=tmp_path/"raw.bam";bam=tmp_path/"fixture.bam"
    header={"HD":{"VN":"1.6","SO":"coordinate"},"SQ":[
        {"SN":"chr6","LN":10000},{"SN":"chr16","LN":10000}]}
    with pysam.AlignmentFile(raw,"wb",header=header) as f:
        def emit(name,spec,other,primary):
            c,s,strand,cigar,mq=spec
            r=pysam.AlignedSegment(f.header)
            r.query_name=name
            r.flag=(16 if strand=="-" else 0)|(0 if primary else 2048)
            r.reference_id=f.get_tid(c);r.reference_start=s;r.mapping_quality=mq
            r.cigarstring=cigar;r.query_sequence="A"*r.infer_query_length()
            r.set_tag("SA",sa(other));f.write(r)
        for label,x,y in (("normal1",A,B),("normal2",A,B),
            ("partial1",PART_A,PART_B),("partial2",PART_A,PART_B),
            ("strict",("chr6",1000,"+","198M302S",60),B)):
            emit("private_"+label,x,y,True);emit("private_"+label,y,x,False)
    pysam.sort("-o",str(bam),str(raw));pysam.index(str(bam))
    baseline=reconstruct_bam_regions(bam,REGIONS,sample="fixture",assembly="Synthetic",confirmed=True)
    bundle=tmp_path/"original.zip"
    with zipfile.ZipFile(bundle,"w") as z:
        z.writestr("expanded_report_0bp.json",json.dumps(baseline))
    intermediate=tmp_path/"overlap"
    validate_overlap(bam,bundle,intermediate/"fixture",confirmed=True)
    overlap=tmp_path/"overlap.zip"
    with zipfile.ZipFile(overlap,"w") as z:
        for p in intermediate.rglob("*"):
            if p.is_file():z.write(p,p.relative_to(intermediate))
    fasta=tmp_path/"ref.fa"
    fasta.write_text(">chr6\n"+"A"*10000+"\n>chr16\n"+"A"*10000+"\n")
    pysam.faidx(str(fasta))
    return bam,bundle,overlap,fasta


def test_replay_and_reference_sequence_end_to_end(tmp_path):
    bam,bundle,overlap,fasta=make_fixture(tmp_path)
    out=tmp_path/"terminal"
    fsha=hashlib.sha256(fasta.read_bytes()).hexdigest()
    result=validate(bam,bundle,overlap,out,confirmed=True,reference=fasta,reference_sha256=fsha)
    assert result["strict_and_overlap_replay"]=="PASS"
    assert result["sequence_validation"]["compared_terminal_ends"]==8
    s=result["scenarios"][-1]
    assert s["anchor_bp"]==20 and s["all_cuts_compatible_read_groups"]==2
    assert s["compatible_read_groups"]==4 and s["recurrent_interchromosomal_families"]>=1
    assert s["sequence_cut_observation_counts"]=={"both_anchors_exact_match":8}
    for path in out.rglob("*"):
        if path.is_file():
            assert "private_" not in path.read_text()
            assert "AAAAAAAA" not in path.read_text()
    with (out/"terminal_context.tsv").open() as f:
        rows=list(csv.DictReader(f,delimiter="\t"))
    assert sum(x["all_cuts_group_status_anchor_20"]=="terminal_ungapped_anchor_insufficient" for x in rows)==2
    assert sum(x["feasible_cut_count_anchor_20"]=="1" for x in rows)==2
    with pytest.raises(ValueError,match="SHA-256 mismatch"):
        validate(bam,bundle,overlap,tmp_path/"bad",confirmed=True,reference=fasta,reference_sha256="0"*64)
    with pytest.raises(ValueError,match="Supply both"):
        validate(bam,bundle,overlap,tmp_path/"bad2",confirmed=True,reference=fasta)


def test_wrong_saved_overlap_archive_rejected(tmp_path):
    bam,bundle,overlap,_=make_fixture(tmp_path)
    bad=tmp_path/"bad.zip"
    with zipfile.ZipFile(overlap) as src,zipfile.ZipFile(bad,"w") as dst:
        for n in src.namelist():
            data=src.read(n)
            if n=="fixture/manifest.json":
                m=json.loads(data);m["scenarios"][0]["geometrically_compatible_groups"]+=1
                data=json.dumps(m)
            dst.writestr(n,data)
    with pytest.raises(ValueError,match="Saved overlap scenario summary differs"):
        validate(bam,bundle,bad,tmp_path/"result",confirmed=True)
    assert not (tmp_path/"result").exists()
