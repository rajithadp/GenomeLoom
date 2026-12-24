"""Synthetic graph-integration and complete saved-audit replay."""
from dataclasses import replace
import hashlib
import json
import zipfile

import pytest

from genomeloom.ambiguity_graph import (
    ambiguity_components, scenario_plan, selected_read_pairs, build_scenario,
    graph_variant_inventory, candidate_key, Scenario,
)
from genomeloom.bam_reconstruction import build_graph_from_records, reconstruct_regional_evidence
from genomeloom.reconstruction_engine import SearchLimits
from genomeloom.topology_competition import compare_topologies
from validation.validate_ambiguity_graph import validate
from validation.validate_indel_anchors import validate as validate_indel
from validation.validate_terminal_anchors import validate as validate_terminal
from test_terminal_anchor_evidence import S, REGIONS, records, make_fixture


def p(n):
    return (("chr16",2000+n,"R"),("chr6",1200-n,"R"))


def observation(rid,ps,i=1):
    return dict(audit_read_id=rid,transition_index=i,exact_chain_alternatives=ps,
        cut_observations=[dict(pair=x,complete_chain_exact=True,local_sequence_status="exact_both_anchors") for x in ps])


def test_transitive_ambiguity_and_distinct_union():
    ids={("rg",str(i)):str(i) for i in range(1,5)}
    a,b,c=p(0),p(1),p(2)
    obs=[observation("1",[a,b]),observation("2",[b,c]),observation("3",[c]),
         observation("4",[a]),observation("4",[c],2)]
    comps,support,withheld=ambiguity_components(obs,{},ids,2)
    f,=comps
    assert f.members==tuple(sorted((a,b,c)))
    assert set(f.eligible)=={b,c}
    assert len(support[a])==1 and len(support[b])==len(support[c])==2
    assert withheld=={("rg","4")}
    ss,plan=scenario_plan(comps,support,{})
    assert len(ss)==2 and plan["joint_full_component_combination_space"]==2
    assert all(len(selected_read_pairs(x,comps,support))==2 for x in ss)
    with pytest.raises(ValueError,match="Invalid scenario"):
        selected_read_pairs(Scenario("bad","bad",((f.id,b),(f.id,c))),comps,support)


def test_strict_anchor_and_below_threshold_union():
    a,b=p(0),p(1)
    ids={("rg","x"):"x"}
    obs=[observation("x",[a,b])]
    strict={a:{("rg","s")}}
    comps,_,_=ambiguity_components(obs,strict,ids,2)
    assert comps[0].eligible==(a,)
    strict[a].add(("rg","s2"))
    comps,_,_=ambiguity_components(obs,strict,ids,2)
    assert comps[0].policy=="strict_accepted_position_only"
    assert comps[0].eligible==(a,)
    strict[b]={("rg","s3"),("rg","s4")}
    comps,_,_=ambiguity_components(obs,strict,ids,2)
    assert comps[0].eligible==()
    assert comps[0].policy=="withheld_multiple_strict_accepted"


def test_one_factor_joint_design_has_all_positions():
    ids={};obs=[]
    for i in range(4):
        for j in range(2):
            rid=f"{i}-{j}"
            ids[("rg",rid)]=rid
            obs.append(observation(rid,[p(10*i+k) for k in range(3)]))
    comps,sp,_=ambiguity_components(obs,{},ids,2)
    ss,plan=scenario_plan(comps,sp,{})
    assert plan["joint_full_component_combination_space"]==81
    assert plan["joint_design"]=="one_factor_joint_examples_not_exhaustive"
    assert plan["n_joint_scenarios"]==9
    for c in comps:
        assert {p for x in ss if x.design.startswith("joint") for f,p in x.selected if f==c.id}==set(c.eligible)


def test_real_record_scenario_preserves_strict_support_and_adds_only_selected_pair():
    a=("chr6",1000,"+","192M1D8M300S",60)
    b=("chr16",2000,"-","102S193M1I6M198S",60)
    strict=records((("chr6",1000,"+","198M302S",60),b))
    recovered=records((a,b))
    raw=[]
    for name,group in (("s1",strict),("s2",strict),("r1",recovered),("r2",recovered)):
        raw.extend(replace(r,read_key=("rg",name)) for r in group)
    args=dict(sample="fixture",assembly="Synthetic",settings=S)
    base=reconstruct_regional_evidence(build_graph_from_records(raw,REGIONS,**args))
    old=graph_variant_inventory(base["bam_evidence"])
    assert len(old)==1
    oldpair=next(iter(old))
    # Original endpoints 1201 and 2199; 2 bp overlap; trim 1 each.
    from genomeloom.bam_reconstruction import _exit,_entry,_pair
    from genomeloom.overlap_evidence import _move_inward
    target=_pair(_move_inward(_exit(recovered[0].alignment),1),
                 _move_inward(_entry(recovered[1].alignment),1))
    assert target!=oldpair
    ids={("rg","r1"):"1",("rg","r2"):"2"}
    ss={oldpair:{("rg","s1"),("rg","s2")}}
    comps,support,_=ambiguity_components([observation("1",[target]),observation("2",[target])],ss,ids,2)
    sc,=scenario_plan(comps,support,ss)[0]
    summary,details,report,topo=build_scenario(raw,REGIONS,args,SearchLimits(),base,compare_topologies(base),
                                              sc,comps,support,ss)
    assert summary["n_new_variant_links"]==summary["n_original_strict_variants_retained"]==1
    assert details[0]["union_read_keys"]==2
    assert graph_variant_inventory(report["bam_evidence"])[oldpair]["n_original_strict_read_keys"]==2
    assert base["bam_evidence"]==build_graph_from_records(raw,REGIONS,**args)
    with pytest.raises(ValueError,match="not in original strict query-failure"):
        build_graph_from_records(raw,REGIONS,**args,_experimental_recovered={("rg","s1"):target})


def test_normalized_architecture_ignores_new_reference_partition():
    def f(a,b):
        return dict(chromosome="chr8",start0=a,end0=b,orientation="+")
    a=dict(fragments=[f(0,20)],traversal_length_bp=20)
    b=dict(fragments=[f(0,7),f(7,20)],traversal_length_bp=20)
    assert candidate_key(a,True)==candidate_key(b,True)
    assert candidate_key(a,False)==candidate_key(b,False)


def pack(root,dest):
    with zipfile.ZipFile(dest,"w") as z:
        for p in root.rglob("*"):
            if p.is_file():z.write(p,p.relative_to(root))
    return dest


def test_live_replay_and_graph_scenarios(tmp_path):
    bam,bundle,overlap,fasta=make_fixture(tmp_path)
    fsha=hashlib.sha256(fasta.read_bytes()).hexdigest()
    term=tmp_path/"term"
    validate_terminal(bam,bundle,overlap,term/"fixture",confirmed=True,reference=fasta,reference_sha256=fsha)
    terminal=pack(term,tmp_path/"terminal.zip")
    old=tmp_path/"old"
    validate_indel(bam,bundle,overlap,terminal,old/"fixture",confirmed=True,reference=fasta,reference_sha256=fsha)
    indel=pack(old,tmp_path/"indel.zip")
    out=tmp_path/"new"
    m=validate(bam,bundle,overlap,terminal,indel,out,confirmed=True,reference=fasta,reference_sha256=fsha)
    assert m["strict_overlap_terminal_indel_replay"]=="PASS"
    assert m["n_total_scenarios"]>0
    assert m["plans"][0]["max_indel_bp_per_anchor"]==2
    for p in out.rglob("selection.json"):
        selection=json.loads(p.read_text())
        assert len({x["component_id"] for x in selection["selected_pairs"]})==len(selection["selected_pairs"])
        assert "private_" not in p.read_text()
    bad=tmp_path/"bad.zip"
    with zipfile.ZipFile(indel) as source,zipfile.ZipFile(bad,"w") as target:
        for name in source.namelist():
            content=source.read(name)
            if name=="fixture/manifest.json":
                m=json.loads(content);m["zero_budget_replay"]="FAIL";content=json.dumps(m)
            target.writestr(name,content)
    with pytest.raises(ValueError,match="Saved indel manifest differs"):
        validate(bam,bundle,overlap,terminal,bad,tmp_path/"badout",confirmed=True,reference=fasta,reference_sha256=fsha)
    assert not (tmp_path/"badout").exists()
