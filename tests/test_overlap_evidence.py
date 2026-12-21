"""Invented CIGAR/read fixtures: correlated possible cuts, never a graph call."""
from dataclasses import replace
import csv
import json
import zipfile

import pytest

from genomeloom.bam_reconstruction import (
    EvidenceSettings, Region, observed_record, reconstruct_bam_regions,
)
from genomeloom.junction_evidence import alignment_from_cigar
from genomeloom.overlap_evidence import resolve_group, audit_scenario
from validation.validate_overlap_evidence import validate

SETTINGS = EvidenceSettings()
REGIONS = (Region("chr6", 900, 1500), Region("chr16", 1900, 2500))
A = ("chr6", 1000, "+", "200M300S", 60)
B = ("chr16", 2000, "-", "102S200M198S", 60)


def actual(spec):
    c, s, strand, cigar, mq = spec
    return alignment_from_cigar(c, s+1, strand, cigar, mq)


def sa(spec):
    c, s, strand, cigar, mq = spec
    return f"{c},{s+1},{strand},{cigar},{mq},0;"


def records(specs, key=("rg", "invented"), settings=SETTINGS):
    return tuple(observed_record(key, actual(s), i==0,
                "".join(sa(t) for j,t in enumerate(specs) if i!=j), settings)
                for i,s in enumerate(specs))


def expected():
    return (
        (("chr16",2200,"R"),("chr6",1198,"R")),
        (("chr16",2199,"R"),("chr6",1199,"R")),
        (("chr16",2198,"R"),("chr6",1200,"R")),
    )


def test_correlated_reverse_strand_projection():
    rows = records((A,B))
    assert resolve_group(rows, SETTINGS, REGIONS, 1)[1]=="overlap_above_limit"
    transitions, status = resolve_group(rows, SETTINGS, REGIONS, 2)
    assert status=="geometrically_compatible"
    t, = transitions
    assert t.cut_pairs==expected()
    assert (t.query_cut_start0,t.query_cut_end0)==(198,200)
    assert t.observed_pair not in t.cut_pairs
    # Reverse original-query traversal: same correlated family, reversed cut order.
    reversed_rows=records((("chr16",2000,"+","102S200M198S",60),
                           ("chr6",1000,"-","200M300S",60)))
    rt, = resolve_group(reversed_rows, SETTINGS, REGIONS, 2)[0]
    assert rt.cut_pairs==tuple(reversed(expected()))


@pytest.mark.parametrize("strand_a,strand_b", [("+","+"),("+","-"),("-","+"),("-","-")])
def test_all_strand_combinations_and_hard_clipping(strand_a,strand_b):
    early=("chr6",1000,strand_a,"200M300H" if strand_a=="+" else "300H200M",60)
    late=("chr16",2000,strand_b,"198H200M102H" if strand_b=="+" else "102H200M198H",60)
    t,=resolve_group(records((early,late)),SETTINGS,REGIONS,2)[0]
    for i,p in enumerate(t.cut_pairs):
        a,b=p[1],p[0]  # lexical order chr16 before chr6
        assert a==("chr6",1200-(2-i),"R") if strand_a=="+" else a==("chr6",1000+(2-i),"L")
        assert b==("chr16",2000+i,"L") if strand_b=="+" else b==("chr16",2200-i,"R")


def test_reject_indel_near_cut_and_preserve_minimum_length():
    near=("chr6",1000,"+","195M2D5M300S",60)
    assert resolve_group(records((near,B)),SETTINGS,REGIONS,2)[1]=="terminal_ungapped_anchor_insufficient"
    short=("chr6",1000,"+","100M400S",60)
    late=("chr16",2000,"+","98S200M202S",60)
    assert resolve_group(records((short,late)),SETTINGS,REGIONS,2)[1]=="retained_alignment_too_short"


def test_recheck_all_other_group_constraints():
    rows=records((A,B))
    assert resolve_group((rows[0],replace(rows[1],sa_geometries=frozenset())),
                         SETTINGS,REGIONS,2)[1]=="missing_reciprocal_SA"
    assert resolve_group((rows[0],replace(rows[1],primary=True)),
                         SETTINGS,REGIONS,2)[1]=="ambiguous_primary"
    assert resolve_group((rows[0],replace(rows[1],structural_eligible=False)),
                         SETTINGS,REGIONS,2)[1]=="ineligible_record"
    assert resolve_group((rows[0],replace(rows[1],sa_geometries=
                         rows[1].sa_geometries|{("chr1",100,200,"+",0,100,500)})),
                         SETTINGS,REGIONS,2)[1]=="missing_actual_partner"
    nested=("chr16",2000,"+","10S180M310S",60)
    assert resolve_group(records((A,nested)),SETTINGS,REGIONS,10)[1]=="nonmonotone_or_contained"
    # First overlap is valid; a subsequent unreciprocated link must fail.
    c=("chr16",2300,"+","398S102M",60)
    three=records((A,B,c))
    three=three[:2]+(replace(three[2],sa_geometries=frozenset()),)
    assert resolve_group(three,SETTINGS,REGIONS,2)[1]=="missing_reciprocal_SA"


def test_region_bounds_and_reference_contiguous_choice():
    assert resolve_group(records((A,B)), SETTINGS,
                         (Region("chr6",900,1199),REGIONS[1]),2)[1]=="cut_outside_declared_regions"
    same=("chr6",1198,"+","198S200M102S",60)
    assert resolve_group(records((A,same)), SETTINGS,REGIONS,2)[1]=="reference_contiguous_choice"


def test_two_overlaps_in_one_complete_chain():
    a=("chr6",1000,"+","200M400S",60)
    b=("chr16",2000,"+","198S200M202S",60)
    c=("chr6",1250,"+","396S200M4S",60)
    ts, status=resolve_group(records((a,b,c)),SETTINGS,REGIONS,2)
    assert status=="geometrically_compatible" and len(ts)==2
    assert [t.transition_index for t in ts]==[1,2]
    # Both worst-case cuts must be considered simultaneously.
    b=("chr16",2000,"+","198S102M300S",60)
    c=("chr6",1250,"+","298S200M102S",60)
    assert resolve_group(records((a,b,c)),SETTINGS,REGIONS,2)[1]=="retained_alignment_too_short"


def test_family_support_is_not_sum_of_alternatives():
    keys=[("rg","a"),("rg","b")]
    groups={k:records((A,B),k) for k in keys}
    strict={expected()[0]:{("rg","baseline")}}
    s,obs,raw,families,pairs=audit_scenario(groups,strict,REGIONS,SETTINGS,2,
                                           dict(zip(keys,("R1","R2"))))
    assert s["geometrically_compatible_groups"]==2
    assert s["recurrent_interchromosomal_families"]==1
    assert s["hypothetical_new_threshold_pair_hypotheses"]==3
    assert len(obs)==2 and len(raw)==len(families)==1 and len(pairs)==3
    assert families[0]["n_distinct_overlap_read_keys"]==2
    assert {p["n_overlap_compatible_read_keys"] for p in pairs}=={2}
    assert sorted(p["n_distinct_union_read_keys"] for p in pairs)==[2,2,3]


def test_bam_replay_and_output(tmp_path):
    pysam=pytest.importorskip("pysam")
    raw=tmp_path/"raw.bam"
    bam=tmp_path/"fixture.bam"
    header={"HD":{"VN":"1.6","SO":"coordinate"},"SQ":[
        {"SN":"chr6","LN":10000},{"SN":"chr16","LN":10000}]}
    with pysam.AlignmentFile(raw,"wb",header=header) as f:
        def emit(name,spec,other,primary):
            c,s,strand,cigar,mq=spec
            r=pysam.AlignedSegment(f.header)
            r.query_name=name
            r.flag=(16 if strand=="-" else 0)|(0 if primary else 2048)
            r.reference_id=f.get_tid(c)
            r.reference_start=s
            r.mapping_quality=mq
            r.cigarstring=cigar
            r.query_sequence="A"*r.infer_query_length()
            r.set_tag("SA",sa(other))
            f.write(r)
        for name,x,y in (
            ("private_overlap_1",A,B),("private_overlap_2",A,B),
            ("private_strict",("chr6",1000,"+","198M302S",60),B),
            ("private_low",A,(*B[:4],5)),
        ):
            emit(name,x,y,True);emit(name,y,x,False)
    pysam.sort("-o",str(bam),str(raw));pysam.index(str(bam))
    baseline=reconstruct_bam_regions(bam,REGIONS,sample="fixture",assembly="Synthetic",confirmed=True)
    bundle=tmp_path/"baseline.zip"
    with zipfile.ZipFile(bundle,"w") as z:
        z.writestr("expanded_report_0bp.json",json.dumps(baseline))
    out=tmp_path/"result"
    result=validate(bam,bundle,out,confirmed=True)
    assert result["unchanged_candidate_count"]==baseline["n_candidates"]
    assert result["strict_replay"]=="PASS"
    assert [s["geometrically_compatible_groups"] for s in result["scenarios"]]==[0,2,2,2]
    assert result["scenarios"][1]["recurrent_interchromosomal_families"]==1
    for p in out.rglob("*"):
        if p.is_file():
            assert "private_" not in p.read_text()
    with (out/"overlap_2bp"/"compatible_pairs.tsv").open() as f:
        pairs=list(csv.DictReader(f,delimiter="\t"))
    assert sorted(int(x["n_distinct_union_read_keys"]) for x in pairs)==[2,2,3]
    with pytest.raises(ValueError,match="new output"):
        validate(bam,bundle,out,confirmed=True)
    with pytest.raises(ValueError,match="Explicit BAM confirmation"):
        validate(bam,bundle,tmp_path/"unconfirmed")
