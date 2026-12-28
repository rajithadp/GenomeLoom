import gzip
import json
import random
from pathlib import Path
import pytest

from genomeloom import independent_simulation as sim
from validation.run_independent_simulation import evaluate_sample, reconstruct_sample, LIMITS
from genomeloom.bam_reconstruction import EvidenceSettings
from dataclasses import asdict


def test_fixed_cases_and_truth():
    assert len(sim.CASES)==8
    assert len(sim.CASES["GL-SIM-06"][1])==2
    assert sim.CASES["GL-SIM-07"][1][0][0] is False
    assert sim.CASES["GL-SIM-08"][1]==[]
    for _,molecules in sim.CASES.values():
        for _,fs,_ in molecules:
            assert all(0<=a<b<=sim.CHROM_LENGTH for c,a,b,d in fs)
    a,b=sim.A,sim.B
    m=dict(circular=True,fragments=[a,b,b])
    assert len(sim.truth_pairs([m]))==3
    assert len(sim.truth_pairs([dict(m,circular=False)]))==2
    assert sim.template_sequence({"chr1":"ACGTTA"},[("chr1",0,3,"-")])=="CGT"


def test_read_simulation_and_deterministic_generation(tmp_path,monkeypatch):
    assert sim.source_read("ACGT",3,6,True)=="TACGTA"
    with pytest.raises(ValueError):
        sim.source_read("ACGT",3,2,False)
    assert sum(n for _,n,_ in sim.read_jobs(30000,2,True,random.Random(0)))==60000
    assert sim.mutate("ACGT"*100,random.Random(42))==sim.mutate("ACGT"*100,random.Random(42))
    monkeypatch.setattr(sim,"CHROM_LENGTH",10000)
    for name in ("one","two"):
        sim.generate(tmp_path/name,["GL-SIM-08"])
    p=tmp_path/"one"/"inputs"
    q=tmp_path/"two"/"inputs"
    assert sim.sha256(p/"reference.fa")==sim.sha256(q/"reference.fa")
    assert sim.sha256(p/"GL-SIM-08.fastq.gz")==sim.sha256(q/"GL-SIM-08.fastq.gz")
    assert not list(p.glob("*truth*"))
    with gzip.open(p/"GL-SIM-08.fastq.gz","rt") as f:
        lines=f.read().splitlines()
    assert len(lines)%4==0 and all(lines[i].startswith("@READ") and len(lines[i+1])==len(lines[i+3])
                                   for i in range(0,len(lines),4))
    with pytest.raises(FileExistsError):
        sim.generate(tmp_path/"one",["GL-SIM-08"])


def test_one_to_one_matching_and_empty_metrics():
    # Greedy first-fit loses one of these two matches.
    assert len(sim.maximum_matching([0,2],[1,0],lambda a,b:abs(a-b)<=1))==2
    assert sim.metrics(0,0,0)["f1"] is None
    assert sim.metrics(1,0,0)["recall"]==0
    p=(("chr1",10,"L"),("chr2",20,"R"))
    assert sim.pair_matches(p,(("chr2",25,"R"),("chr1",15,"L")),5)
    assert not sim.pair_matches(p,(("chr2",25,"L"),("chr1",15,"L")),5)


def test_full_path_orientation_order_repeat_and_coverage():
    a,b,c=sim.A,sim.B,sim.C
    t=[a,b,c,c]
    assert sim.traversal_matches(t,t[1:]+t[:1],True,0)
    rev=[(*x[:3],"-" if x[3]=="+" else "+") for x in t[::-1]]
    assert sim.traversal_matches(t,rev,True,0)
    assert not sim.traversal_matches(t,t[1:]+t[:1],False,0)
    assert not sim.traversal_matches(t,[a,b,c],True,50)
    assert not sim.traversal_matches(t,[a,c,b,c],True,50)
    assert sim.discovery_coverage([dict(fragments=[a,a])],[dict(chrom=a[0],start0=a[1],end0=a[2])])["fraction"]==1


def test_live_fixture_and_saved_evaluation(tmp_path):
    pysam=pytest.importorskip("pysam")
    from test_automatic_discovery import _bam
    p=_bam(tmp_path/"fixture.bam",closure=True)
    sample="Fixture"
    d=tmp_path/sample
    d.mkdir()
    scenarios=reconstruct_sample(p,sample,d)
    assert all(v["status"]=="Searched" for v in scenarios.values()),scenarios
    assert scenarios["strict_0"]["circles"]>=1
    truth=dict(schema_version=1,assembly="Synthetic",sample=sample,reference_sha256="fixture",
               reads_sha256="fixture",n_reads=1,label="fixture",
               molecules=[dict(id="T1",circular=True,fragments=[["chr8",100000,300000,"+"]])])
    sim.write_json(d/"manifest.json",dict(**{k:truth[k] for k in ("schema_version","assembly","sample",
                    "reference_sha256","reads_sha256","n_reads")}, limits=asdict(LIMITS),
                    settings=asdict(EvidenceSettings()),discovery_sha256=sim.sha256(d/"discovery.json"),
                    scenarios=scenarios))
    rows=list(evaluate_sample(truth,d))
    assert len(rows)==len(sim.SCENARIOS)*2
    assert rows[0]["junction_matched"]==1 and rows[0]["circle_matched"]==1
    assert rows[0]["discovery_fraction"]==1
    # Corrupted provenance must fail.
    with pytest.raises(ValueError,match="identity"):
        list(evaluate_sample(dict(truth,reads_sha256="other"),d))


def test_no_regions_is_not_a_completed_search(tmp_path):
    pysam=pytest.importorskip("pysam")
    p=tmp_path/"negative.bam"
    header={"HD":{"SO":"coordinate"},"SQ":[{"SN":"chr1","LN":400000}]}
    with pysam.AlignmentFile(p,"wb",header=header) as f:
        for i in range(4):
            r=pysam.AlignedSegment()
            r.query_name=f"r{i}"
            r.query_sequence="A"*1000
            r.flag=0
            r.reference_id=0
            r.reference_start=i*100000
            r.mapping_quality=60
            r.cigarstring="1000M"
            f.write(r)
    pysam.index(str(p))
    d=tmp_path/"result"
    d.mkdir()
    scenarios=reconstruct_sample(p,"Fixture",d)
    assert all(v["status"]=="Not_searched_no_discovery_regions" for v in scenarios.values())
    assert not list(d.glob("strict*"))
