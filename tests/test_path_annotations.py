import io

import pytest

from genomeloom.amplicons import parse_cycles
from genomeloom.path_annotations import parse_features, project_features, fragment_positions

DEFS = ("Segment\t1\tchr1\t101\t200\n"
        "Segment\t2\tchr1\t201\t300\n"
        "Segment\t3\tchr2\t1\t1\n")

def path(tokens="1+,2-,1-,3+"):
    return parse_cycles(DEFS+"Cycle=1;Copy_count=3;Segments="+tokens).paths[0]

def project(bed,tokens="1+,2-,1-,3+"):
    f=parse_features(io.StringIO(bed),"BED","Regulatory intervals")
    return project_features(path(tokens),f,origin="1-based inclusive",
                            path_assembly="GRCh38",annotation_assembly="GRCh38")

def test_gtf_and_bed_coordinate_equivalence():
    gtf='chr1\tx\tgene\t101\t110\t.\t+\t.\tgene_id "g1"; gene_name "Example"; gene_type "lncRNA";\n'
    gtf+=gtf.replace("\tgene\t","\ttranscript\t")
    g=parse_features(io.StringIO(gtf),"GTF","Genes")[0]
    b=parse_features(io.StringIO("chr1\t100\t110\tExample\t0\t+\n"),"BED","Regulatory intervals")[0]
    assert (g.chrom,g.start,g.end,g.strand)==(b.chrom,b.start,b.end,b.strand)==("chr1",100,110,"+")
    assert (g.feature_id,g.feature_type,g.feature_name)==("g1","lncRNA","Example")

def test_forward_reverse_and_repeat():
    _,p,s=project("chr1\t105\t115\tf\t0\t+\n")
    assert [(r["fragment_order"],r["path_start0"],r["path_end0"],r["projected_strand"]) for r in p]==[
        (1,5,15,"+"),(3,285,295,"-")]
    assert s[0]["unique_reference_bp"]==10
    assert s[0]["projected_occurrence_bp"]==20
    assert s[0]["n_complete_fragment_occurrences"]==2
    assert s[0]["full_reference_coverage"]

def test_spanning_feature_partial_pieces_full_union_not_contiguous_claim():
    _,p,s=project("chr1\t190\t210\tf\t0\t-\n")
    assert [(r["path_start0"],r["path_end0"],r["projected_strand"]) for r in p]==[
        (90,100,"-"),(190,200,"+"),(200,210,"+")]
    assert all(not r["complete_in_one_fragment"] for r in p)
    assert s[0]["unique_reference_bp"]==20 and s[0]["projected_occurrence_bp"]==30
    assert s[0]["full_reference_coverage"] and s[0]["n_complete_fragment_occurrences"]==0

def test_boundary_exact_one_base_and_no_chrom_alias():
    _,p,s=project("chr2\t0\t1\tone\nchr2\t1\t2\toutside\n2\t0\t1\talias\n")
    assert len(p)==len(s)==1
    assert (p[0]["path_start0"],p[0]["path_end0"],p[0]["projected_strand"])==(300,301,".")

def test_distinct_records_same_name_and_clipped_coverage():
    _,p,s=project("chr1\t90\t110\tsame\nchr1\t90\t110\tsame\n")
    assert len(p)==4 and len(s)==2
    assert all(r["unique_reference_fraction"]==.5 and r["projected_occurrence_bp"]==20 for r in s)
    assert len(set(r["record_key"] for r in s))==2

def test_origins_and_source_zero():
    p=parse_cycles("Segment\t1\tchr1\t0\t9\nCycle=1;Copy_count=1;Segments=1+").paths[0]
    assert fragment_positions(p,"0-based inclusive")[0]["reference_end0"]==10
    with pytest.raises(ValueError,match="invalid"):
        fragment_positions(p,"1-based inclusive")
    with pytest.raises(ValueError,match="explicit"):
        fragment_positions(p,"Unknown")

@pytest.mark.parametrize("pa,aa",[("GRCh37","GRCh38"),("Unspecified","Unspecified"),("Other","Other")])
def test_mismatched_unknown_assembly_refused(pa,aa):
    with pytest.raises(ValueError,match="assemblies"):
        project_features(path(),(),origin="1-based inclusive",path_assembly=pa,annotation_assembly=aa)

@pytest.mark.parametrize("fmt,text",[
    ("BED","chr1\t-1\t10\n"),("BED","chr1\t10\t10\n"),
    ("BED","chr1\t0\t10\tx\t0\tunknown\n"),("GTF","chr1\tx\tgene\t0\t10\t.\t+\t.\tgene_id \"x\";\n"),
    ("GTF","chr1\tx\ttranscript\t1\t10\t.\t+\t.\tgene_id \"x\";\n")])
def test_bad_annotation(fmt,text):
    with pytest.raises(ValueError):
        parse_features(io.StringIO(text),fmt,"Test")

def test_bed3_header_and_bed12_extra_fields_ignored():
    f=parse_features(io.StringIO("track name=test\n# test\nchr1\t0\t20\nchr1\t10\t20\ttx\t0\t-\t10\t20\t0\t1\t10\t0\n"),"BED","Test")
    assert f[0].strand=="." and f[0].start==0
    assert f[1].feature_name=="tx" and f[1].end==20 and f[1].strand=="-"
