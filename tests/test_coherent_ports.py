from collections import Counter
import json
import pytest

from genomeloom.bam_reconstruction import (
    Region,EvidenceSettings,observed_record,build_graph_from_records,
)
from genomeloom.coherent_ports import coherent_port_plan,preview_from_counts,exact_pair_counts
from genomeloom.junction_evidence import alignment_from_cigar
from genomeloom.reference_run_search import reconstruct_reference_runs,ReferenceRunLimits

REGIONS=(Region("chr1",0,1000),)
SETTINGS=EvidenceSettings()


def pair(a,b,sides=("L","R")):
    return tuple(sorted((("chr1",a,sides[0]),("chr1",b,sides[1]))))


def test_coherent_across_different_junctions():
    a,b,c=pair(500,300),pair(501,699),pair(100,700)
    counts={a:5,b:3,c:5}
    pm, projected, groups=coherent_port_plan(counts,REGIONS,2)
    assert projected[b]==pair(500,700)
    assert projected[b] not in counts
    assert pm[("chr1",501,"L")]==("chr1",500,"L")
    assert pm[("chr1",699,"R")]==("chr1",700,"R")
    assert (pm,projected,groups)==coherent_port_plan(dict(reversed(list(counts.items()))),REGIONS,2)
    assert max(g["span_bp"] for g in groups)<=2


def test_protect_distinct_same_side_and_reference_equivalent():
    counts={pair(100,102,("L","L")):2,pair(100,300):10,
            pair(400,402,("L","R")):2,pair(400,600):10,pair(200,400):10}
    pm,projected,groups=coherent_port_plan(counts,REGIONS,3)
    assert projected[pair(100,102,("L","L"))]==pair(100,102,("L","L"))
    assert projected[pair(400,402,("L","R"))]==pair(400,402,("L","R"))
    assert any(g["protected"] for g in groups)


def test_no_chaining_or_cross_region_side_moves():
    regions=(Region("chr1",0,150),Region("chr1",152,1000))
    counts={pair(130,300):1,pair(140,310):10,pair(154,320):1,
            pair(140,330,("R","R")):1,pair(150,330,("R","R")):5,
            pair(0,600):1,pair(3,600):5}
    pm,_,groups=coherent_port_plan(counts,regions,20)
    assert pm[("chr1",0,"L")]==("chr1",0,"L")
    assert pm[("chr1",154,"L")]==("chr1",154,"L")
    assert pm[("chr1",140,"R")]==("chr1",140,"R")
    assert all(g["span_bp"]<=20 for g in groups)
    counts={pair(x,700):n for x,n in [(100,1),(108,5),(116,1)]}
    _,projected,groups=coherent_port_plan(counts,REGIONS,10)
    assert len(set(projected.values()))==2


def record_fixture():
    # A -> B, B -> B (jittered), B -> A; independent read keys.
    # No normal background: neither B-internal cut has spanning 20bp anchors.
    rows=[]
    for label,parts,count in [
        ("ab",[(100,300),(500,700)],5),
        ("bb",[(501,699),(501,699)],3),
        ("ba",[(500,700),(100,300)],5),
    ]:
        for i in range(count):
            total=sum(b-a for a,b in parts)
            offset=0
            aa=[]
            for a,b in parts:
                n=b-a
                cigar=(f"{offset}S" if offset else "")+f"{n}M"
                if total-offset-n:
                    cigar+=f"{total-offset-n}S"
                aa.append(alignment_from_cigar("chr1",a+1,"+",cigar,60))
                offset+=n
            for j,a in enumerate(aa):
                sa="".join(f"{b.chrom},{b.start0+1},+,{b.cigar},60,0;" for k,b in enumerate(aa) if k!=j)
                rows.append(observed_record(("RG",label+str(i)),a,j==0,sa,SETTINGS))
    return rows


def test_live_record_rebuild_restores_feasible_repeated_segment_without_new_reference():
    rows=record_fixture()
    kw=dict(sample="Invented",assembly="Synthetic",settings=SETTINGS)
    strict=build_graph_from_records(rows,REGIONS,**kw)
    exp=build_graph_from_records(rows,REGIONS,**kw,_experimental_port_tolerance=2)
    assert strict==build_graph_from_records(rows,REGIONS,**kw)
    assert "coherent_port_projection" not in strict
    assert exp["settings"]==strict["settings"]
    assert sum(x["matched_alignment_bases"] for x in exp["segment_depth"])==sum(x["matched_alignment_bases"] for x in strict["segment_depth"])
    assert not any(j["kind"]=="reference" for j in exp["junction_evidence"])
    lim=ReferenceRunLimits(4,3,300,100000)
    assert not any(c["variant_junction_occurrences"]==3 and c["traversal_length_bp"]==600
                   for c in reconstruct_reference_runs(strict["graph"],lim)["circular_candidates"])
    cs=reconstruct_reference_runs(exp["graph"],lim)["circular_candidates"]
    assert any(c["traversal_length_bp"]==600 and c["variant_junction_occurrences"]==3
               and sorted(c["segment_multiplicities"].values())==[1,2] for c in cs)
    pp=exp["coherent_port_projection"]["projected_pairs"]
    dup=next(r for r in pp if r["boundary_a"]==["chr1",500,"L"] and r["boundary_b"]==["chr1",700,"R"])
    assert dup["n_distinct_read_keys"]==3 and not dup["observed_exact_pair"]
    assert exp==json.loads(json.dumps(exp))
    preview=preview_from_counts(exact_pair_counts(strict),REGIONS,2)
    assert preview["port_groups"]==exp["coherent_port_projection"]["port_groups"]


def test_exact_mode_only_and_preview_bounds():
    from dataclasses import replace
    rows=record_fixture()
    with pytest.raises(ValueError):
        build_graph_from_records(rows,REGIONS,sample="Invented",assembly="Synthetic",
            settings=replace(SETTINGS,breakpoint_tolerance_bp=2),_experimental_port_tolerance=2)
    counts={pair(100,300):2,pair(101,301):2}
    r=preview_from_counts(counts,REGIONS,2)["projected_pairs"][0]
    assert (r["union_lower_bound"],r["union_upper_bound"])==(2,4)
    for t in (0,-1,True,101):
        with pytest.raises(ValueError):
            coherent_port_plan(counts,REGIONS,t)


def test_actual_union_deduplicates_one_read_with_two_projected_transitions():
    specs=[
        ("r1",[(100,300),(100,300)]),
        ("r2",[(100,300),(100,300)]),
        ("r3",[(100,300),(100,301),(101,300)]),
        ("r4",[(100,301),(101,300)]),
    ]
    rows=[]
    for name,parts in specs:
        total=sum(b-a for a,b in parts)
        offset=0
        aa=[]
        for a,b in parts:
            n=b-a
            cigar=(f"{offset}S" if offset else "")+f"{n}M"
            if total-offset-n:
                cigar+=f"{total-offset-n}S"
            aa.append(alignment_from_cigar("chr1",a+1,"+",cigar,60))
            offset+=n
        for j,a in enumerate(aa):
            sa="".join(f"{b.chrom},{b.start0+1},+,{b.cigar},60,0;" for k,b in enumerate(aa) if k!=j)
            rows.append(observed_record(("RG",name),a,j==0,sa,SETTINGS))
    e=build_graph_from_records(rows,REGIONS,sample="Invented",assembly="Synthetic",
                               _experimental_port_tolerance=2)
    p=e["coherent_port_projection"]["projected_pairs"]
    assert len(p)==1 and p[0]["union_upper_bound"]==5 and p[0]["n_distinct_read_keys"]==4


def test_live_validator_and_strict_invariance(tmp_path):
    pytest.importorskip("pysam")
    from validation.validate_bam_reconstruction import create_fixture_bam,REGIONS as rr
    from genomeloom.bam_reconstruction import reconstruct_bam_regions
    from validation.validate_coherent_ports import validate
    bam=create_fixture_bam(tmp_path/"fixture.bam")
    base=reconstruct_bam_regions(bam,rr,sample="Invented",assembly="Synthetic",confirmed=True)
    path=tmp_path/"exact.json"
    path.write_text(json.dumps(base))
    preview=validate(path,tmp_path/"preview",tolerances=(2,))
    assert preview[0]["live_reference_replay"]=="Not_assessed"
    live=validate(path,tmp_path/"live",bam=bam,confirmed=True,tolerances=(2,))
    assert live[0]["live_reference_replay"]=="PASS"
    assert json.loads(path.read_text())==base
