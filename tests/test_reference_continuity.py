"""Development policy, graph accounting, exact-default and indexed replay regressions."""
from dataclasses import replace
from copy import deepcopy
import json

import pytest

from genomeloom.bam_reconstruction import (
    EvidenceSettings, observed_record, build_graph_from_records, read_bam_evidence_records,
)
from genomeloom.junction_evidence import alignment_from_cigar
from genomeloom.reference_continuity import (
    reference_support_class, verify_reference_inventory, rebuild_from_saved_coherent, policy,
)
from genomeloom.linked_reconstruction import LIMITS, SETTINGS
from genomeloom.reference_run_search import reconstruct_reference_runs
from validation.validate_bam_reconstruction import REGIONS, fixture_records, create_fixture_bam
from validation.validate_reference_continuity import run


def record(cigar):
    a=alignment_from_cigar("chr8",1001,"+",cigar,60)
    return observed_record(("",cigar),a,True,"",SETTINGS)


@pytest.mark.parametrize("cigar,expected", [
    ("200M","Contiguous_anchor"),
    ("100M3I100M","Bounded_local_indels"),
    ("100M10I100M","Bounded_local_indels"),
    ("100M11I100M",None),
    ("95M8D100M",None),
    ("90M3D100M","Bounded_local_indels"),
    ("100M5I5M5I5M5I5M5I5M5I100M",None),
    ("100M10I10M10I100M","Bounded_local_indels"),
    ("100M",None),
    ("30M11I170M","Contiguous_anchor"),
    ("100M3I20M3I80M","Bounded_local_indels"),
])
def test_cigar_rule(cigar,expected):
    assert reference_support_class(record(cigar),1100)==expected


def test_eligible_record_and_fixed_policy():
    r=record("100M3I100M")
    assert reference_support_class(replace(r,structural_eligible=False),1100) is None
    with pytest.raises(ValueError,match="20 bp"):
        reference_support_class(r,1100,5)
    p=policy();p["anchor"]=5
    assert policy()["anchor"]==20


def interrupted_records():
    """Two actual linked chains with a small insertion at an interior atom cut."""
    rows=[r for r in fixture_records() if r.read_key[1]!="long"]
    for rg,orientation in (("R1","+"),("R2","-")):
        parts=[("chr11",2000,"-" if orientation=="+" else "+","100M",100),
               ("chr8",1000,orientation,"100M3I100M",203),
               ("chr11",2000,"-" if orientation=="+" else "+","100M",100)]
        length=sum(n for _,_,_,_,n in parts)
        alignments=[];offset=0
        for chrom,start,strand,cigar,n in parts:
            left=offset if strand=="+" else length-offset-n
            right=length-left-n
            text=(f"{left}S" if left else "")+cigar+(f"{right}S" if right else "")
            alignments.append(alignment_from_cigar(chrom,start+1,strand,text,60))
            offset+=n
        for i,a in enumerate(alignments):
            sa="".join(f"{b.chrom},{b.start0+1},{b.strand},{b.cigar},60,0;"
                       for j,b in enumerate(alignments) if j!=i)
            rows.append(observed_record((rg,"interrupted"),a,i==1,sa,SETTINGS))
    return rows


def build(rows, **kwargs):
    return build_graph_from_records(rows,REGIONS,sample="Invented",assembly="Synthetic",
                                    _experimental_port_tolerance=20,**kwargs)


def preview(rows, **kwargs):
    return build(rows,_experimental_reference_continuity=True,**kwargs)


def refs(ev):
    return [j for j in ev["junction_evidence"] if j["kind"]=="reference"]


def test_graph_rebuild_recovers_spanning_and_middle_record_bridge():
    rows=interrupted_records()
    base=build(rows)
    trial=preview(rows)
    assert not refs(base)
    assert len(refs(trial))==1
    assert refs(trial)[0]["n_distinct_read_keys"]==2
    assert refs(trial)[0]["n_contiguous_read_keys"]==0
    assert refs(trial)[0]["n_bounded_only_read_keys"]==2
    assert base["graph"]["segments"]==trial["graph"]["segments"]
    assert base["segment_depth"]==trial["segment_depth"]
    assert [j for j in base["junction_evidence"] if j["kind"]=="variant"]==[
        j for j in trial["junction_evidence"] if j["kind"]=="variant"]
    assert not any(c["n_transitions"]==3 for c in base["chain_evidence"])
    assert any(c["n_transitions"]==3 and c["n_distinct_read_keys"]==2 for c in trial["chain_evidence"])
    assert verify_reference_inventory(rows,(),trial,SETTINGS)["supported_cuts"]==1
    assert "reference_continuity_policy" not in base
    assert "reference_continuity_policy" in trial
    assert build(rows)==base


def test_distinct_keys_blocking_and_default_preservation():
    rows=interrupted_records()
    trial=preview(rows+rows)
    assert refs(trial)[0]["n_distinct_read_keys"]==2
    blocked=[("R1","interrupted")]
    trial=preview(rows,blocked_keys=blocked)
    assert refs(trial)[0]["n_distinct_read_keys"]==1
    assert verify_reference_inventory(rows,blocked,trial,SETTINGS)["status"]=="PASS"
    trial=preview(rows,blocked_keys=[("R1","interrupted"),("R2","interrupted")])
    assert not refs(trial)
    exact=fixture_records()
    base=build(exact)
    assert base==build(exact,_experimental_reference_continuity=False)
    trial=preview(exact)
    assert base["graph"]==trial["graph"]
    assert refs(trial)[0]["n_contiguous_read_keys"]==2
    assert refs(trial)[0]["n_bounded_only_read_keys"]==0
    bad=deepcopy(trial);refs(bad)[0]["n_bounded_only_read_keys"]=9
    with pytest.raises(ValueError,match="inventory replay"):
        verify_reference_inventory(exact,(),bad,SETTINGS)


def test_switch_requires_coherent_frozen_policy():
    rows=fixture_records()
    with pytest.raises(ValueError,match="coherent 20 bp"):
        build_graph_from_records(rows,REGIONS,sample="Invented",assembly="Synthetic",
                                  _experimental_reference_continuity=True)
    with pytest.raises(ValueError,match="coherent 20 bp"):
        preview(rows,settings=EvidenceSettings(reference_anchor=5))
    with pytest.raises(ValueError,match="switch"):
        build(rows,_experimental_reference_continuity=1)
    with pytest.raises(ValueError,match="opt into"):
        rebuild_from_saved_coherent("missing",{},confirmed=False)


def test_indexed_replay_and_output_protection(tmp_path):
    pytest.importorskip("pysam")
    bam=create_fixture_bam(tmp_path/"fixture.bam")
    records,regions,provenance=read_bam_evidence_records(bam,REGIONS,confirmed=True,settings=SETTINGS)
    base=build_graph_from_records(records,regions,sample="Invented",assembly="Synthetic",
                                  _experimental_port_tolerance=20,settings=SETTINGS,**provenance)
    report=reconstruct_reference_runs(base["graph"],LIMITS,regions=base["regions"])
    saved=dict(evidence=base,report=report)
    inp=tmp_path/"scenario_coherent_20.json";inp.write_text(json.dumps(saved))
    output=tmp_path/"bounded.json"
    result=run(bam,inp,output,confirmed=True)
    assert result["baseline_replay"]=="PASS"
    assert result["reference_inventory_replay"]["status"]=="PASS"
    assert result["physical_localisation"]=="Not_assessed"
    assert result["report"]["graph_sha256"]==report["graph_sha256"]
    assert json.loads(output.read_text())==result
    with pytest.raises(ValueError,match="new output"):
        run(bam,inp,output,confirmed=True)
    bad=deepcopy(saved);bad["report"]["n_open_candidates"]+=1
    with pytest.raises(ValueError,match="search report mismatch"):
        rebuild_from_saved_coherent(bam,bad,confirmed=True)
