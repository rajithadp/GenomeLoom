"""Experimental ambiguity-component choices from live exact-anchor evidence.

The strict graph remains a separate baseline. A scenario chooses at most one
pair per conservative connected component of correlated cut alternatives.
No coordinate proximity or external target is used to form a component.
"""
from __future__ import annotations

from collections import Counter, defaultdict
from dataclasses import dataclass
from itertools import product
from math import prod

from genomeloom.architecture_compare import Span, canonical_path, normalize_spans
from genomeloom.bam_reconstruction import build_graph_from_records, reconstruct_regional_evidence
from genomeloom.topology_competition import compare_topologies

JOINT_EXHAUSTIVE_LIMIT = 32
MAX_SCENARIOS = 128
SCOPE = (
    "Experimental ambiguity-aware scenario reconstruction from live exact-anchor replay. "
    "Connected components join cut hypotheses only through observed co-alternatives; "
    "a component may conservatively include distinct biological events. Select at most one "
    "pair per component. Multi-overlap read groups are withheld from graph admission. "
    "Original strict accepted edges are retained, support is a union of original read keys, "
    "and recovered chain constraints contain one transition only. No new physical or "
    "biological classification, validated accuracy, or fitted dosage. Graph and walk "
    "search bounds apply; a non-exhaustive scenario design cannot establish absence."
)


def pair_key(pair):
    return tuple(tuple(x) for x in pair)


@dataclass(frozen=True)
class Component:
    id: str
    members: tuple
    eligible: tuple
    strict_accepted: tuple
    policy: str


@dataclass(frozen=True)
class Scenario:
    id: str
    design: str
    selected: tuple


def ambiguity_components(observations, strict_support, ids, threshold):
    """Build read-key support and conservative connected components.

    Exact *complete-chain* alternatives from every observed overlap contribute
    ambiguity edges; only groups with exactly one observed overlap contribute
    admission support. This avoids using marginal choices of multiple cuts as
    if they were jointly realizable. The read key is never used twice.
    """
    if type(threshold) is not int or threshold<1:
        raise ValueError("Invalid original support threshold.")
    inverse={v:k for k,v in ids.items()}
    if len(inverse)!=len(ids):
        raise ValueError("Audit read IDs not unique.")
    strict_keys=set().union(*strict_support.values())
    counts=Counter(r["audit_read_id"] for r in observations)
    parents={}
    support=defaultdict(set)
    by_transition=set()
    withheld=set()

    def find(p):
        parents.setdefault(p,p)
        x=p
        while parents[x]!=x:
            x=parents[x]
        while parents[p]!=p:
            nxt=parents[p]
            parents[p]=x
            p=nxt
        return x

    def union(a,b):
        x,y=find(a),find(b)
        if x!=y:
            parents[max(x,y)]=min(x,y)

    for r in observations:
        rid=r["audit_read_id"]
        key=inverse[rid]
        if (rid,r["transition_index"]) in by_transition:
            raise ValueError("Duplicate observed overlap transition.")
        by_transition.add((rid,r["transition_index"]))
        if key in strict_keys:
            raise ValueError("Recovered and strict read-key groups must be disjoint.")
        alternatives=tuple(sorted({pair_key(p) for p in r["exact_chain_alternatives"]}))
        verified={pair_key(c["pair"]) for c in r["cut_observations"]
                  if c["complete_chain_exact"] and c["local_sequence_status"]=="exact_both_anchors"}
        if set(alternatives)!=verified:
            raise ValueError("Exact cut alternatives disagree with replay observations.")
        for p in alternatives:
            union(p,alternatives[0])
            if counts[rid]==1:
                support[p].add(key)
            else:
                withheld.add(key)
    groups=defaultdict(list)
    for p in sorted(parents):
        groups[find(p)].append(p)
    components=[]
    for i,ps in enumerate(sorted(tuple(ps) for ps in groups.values()),1):
        strict=tuple(p for p in ps if len(strict_support.get(p,set()))>=threshold)
        # Preserve strict edges even if more than one is present in a
        # component. Do not select any additional ambiguous pair in that case.
        if len(strict)>1:
            eligible=()
            policy="withheld_multiple_strict_accepted"
        elif strict:
            eligible=tuple(p for p in strict if support[p])
            policy="strict_accepted_position_only"
        else:
            eligible=tuple(p for p in ps if support[p] and
                           len(support[p]|strict_support.get(p,set()))>=threshold)
            policy="one_position_per_component" if eligible else "below_original_union_threshold"
        components.append(Component(f"F{i:03d}",ps,eligible,strict,policy))

    # Assert different components cannot share an admissible read key.
    seen=set()
    for c in components:
        keys=set().union(*(support[p] for p in c.members))
        if seen & keys:
            raise ValueError("Admission read key crosses ambiguity components.")
        seen.update(keys)
    return tuple(components),support,withheld


def scenario_plan(components,support,strict_support):
    """All single-component choices and bounded joint sensitivity scenarios.

    Exhaustive joint combinations only if small. Otherwise every eligible
    position appears in a joint example through one-factor substitution,
    with other choices fixed to the highest-union-support coordinate-tied
    representative. Representatives are computational examples, not winners.
    """
    active=[c for c in components if c.eligible]
    if sum(len(c.eligible) for c in active)>MAX_SCENARIOS:
        raise ValueError("Single-component scenario limit exceeded; no partial plan.")
    selections=[]
    for c in active:
        selections.extend(("single_component",((c.id,p),)) for p in c.eligible)
    joint_space=prod(len(c.eligible) for c in active) if active else 0
    if len(active)<2:
        design="no_additional_joint_scenarios"
    elif joint_space<=JOINT_EXHAUSTIVE_LIMIT:
        design="exhaustive_joint_all_active_components"
        selections.extend(("joint_exhaustive",tuple((c.id,p) for c,p in zip(active,ps)))
                          for ps in product(*(c.eligible for c in active)))
    else:
        design="one_factor_joint_examples_not_exhaustive"
        rep=[min(c.eligible,key=lambda p:(-len(support[p]|strict_support.get(p,set())),p)) for c in active]
        selections.append(("joint_reference_example",tuple((c.id,p) for c,p in zip(active,rep))))
        for i,c in enumerate(active):
            for p in c.eligible:
                if p==rep[i]:
                    continue
                ps=list(rep)
                ps[i]=p
                selections.append(("joint_one_factor",tuple((d.id,q) for d,q in zip(active,ps))))
    if len(selections)>MAX_SCENARIOS:
        raise ValueError("Total scenario limit exceeded; no partial plan.")
    scenarios=tuple(Scenario(f"A{i:03d}",mode,sel) for i,(mode,sel) in enumerate(selections,1))
    return scenarios,dict(joint_full_component_combination_space=joint_space,
                          joint_design=design,n_scenarios=len(scenarios),
                          n_active_components=len(active),
                          n_joint_scenarios=sum(x.design.startswith("joint") for x in scenarios))


def selected_read_pairs(scenario,components,support):
    families={c.id:c for c in components}
    seen=set()
    mapping={}
    for fid,pair in scenario.selected:
        if fid in seen or pair not in families[fid].eligible:
            raise ValueError("Invalid scenario component selection.")
        seen.add(fid)
        for key in support[pair]:
            if key in mapping:
                raise ValueError("Recovered read key reused in scenario.")
            mapping[key]=pair
    if not mapping:
        raise ValueError("Empty experimental scenario.")
    return mapping


def graph_variant_inventory(evidence):
    return {pair_key((j["boundary_a"],j["boundary_b"])):j
            for j in evidence["junction_evidence"] if j["kind"]=="variant"}


def candidate_key(candidate,circular):
    spans=tuple(Span(f["chromosome"],f["start0"],f["end0"],f["orientation"])
                for f in candidate["fragments"])
    return canonical_path(normalize_spans(spans,circular,
                          expected_length=candidate["traversal_length_bp"]),circular)


def topology_keys(report,topology):
    return ({candidate_key(c,True) for c in report["candidates"]},
            {candidate_key(c,False) for c in topology["open_candidates"]})


def build_scenario(records,regions,graph_args,limits,baseline,baseline_topology,
                   scenario,components,support,strict_support):
    """Rebuild real partition/coverage/reference support with selected cuts."""
    chosen=selected_read_pairs(scenario,components,support)
    ev=build_graph_from_records(records,regions,**graph_args,_experimental_recovered=chosen)
    before=graph_variant_inventory(baseline["bam_evidence"])
    after=graph_variant_inventory(ev)
    selected={p for _,p in scenario.selected}
    expected=set(before)|selected
    if set(after)!=expected:
        raise ValueError("Experimental graph changed unselected strict variant inventory.")
    for p,j in after.items():
        strict=len(strict_support.get(p,set()))
        extra=len(support[p]) if p in selected else 0
        union=strict_support.get(p,set())|(support[p] if p in selected else set())
        if (j["n_distinct_read_keys"]!=len(union) or
            j["n_original_strict_read_keys"]!=strict or
            j["n_experimental_recovered_read_keys"]!=extra):
            raise ValueError("Variant support union does not replay.")
        if p in before and before[p]["n_distinct_read_keys"]!=strict:
            raise ValueError("Original strict support differs.")

    report=reconstruct_regional_evidence(ev,limits)
    topo=compare_topologies(report)
    bc,bo=topology_keys(baseline,baseline_topology)
    cc,oo=topology_keys(report,topo)
    selected_ids={after[p]["junction_id"] for p in selected}
    n_circle=sum(bool(selected_ids&set(c["junction_multiplicities"])) for c in report["candidates"])
    n_open=sum(bool(selected_ids&set(c["junction_multiplicities"])) for c in topo["open_candidates"])
    additions=selected-set(before)
    new_ids={after[p]["junction_id"] for p in additions}
    details=[]
    for fid,p in scenario.selected:
        j=after[p]
        jid=j["junction_id"]
        details.append(dict(component_id=fid,pair=p,junction_id=jid,
            strict_read_keys=j["n_original_strict_read_keys"],
            recovered_read_keys=j["n_experimental_recovered_read_keys"],
            union_read_keys=j["n_distinct_read_keys"],new_variant=p in additions,
            circular_candidates_using_pair=sum(jid in c["junction_multiplicities"] for c in report["candidates"]),
            open_candidates_using_pair=sum(jid in c["junction_multiplicities"] for c in topo["open_candidates"])))
    summary=dict(scenario_id=scenario.id,design=scenario.design,n_selected_pairs=len(selected),
        n_new_variant_links=len(additions),n_original_strict_variants_retained=len(before),
        n_recovered_read_keys=len(chosen),n_segments=len(ev["graph"]["segments"]),
        n_variant_links=len(after),n_ordered_chains=len(ev["graph"]["chains"]),
        n_circular_candidates=report["n_candidates"],n_open_candidates=topo["n_open_candidates"],
        circular_search=report["search"]["status"],open_search=topo["open_search"]["status"],
        n_circular_using_selected_pairs=n_circle,n_open_using_selected_pairs=n_open,
        n_circular_using_new_variants=sum(bool(new_ids&set(c["junction_multiplicities"])) for c in report["candidates"]),
        n_open_using_new_variants=sum(bool(new_ids&set(c["junction_multiplicities"])) for c in topo["open_candidates"]),
        n_original_circular_architectures_reobserved=len(bc&cc),
        n_original_open_architectures_reobserved=len(bo&oo),
        n_new_circular_observed_architectures=len(cc-bc),n_new_open_observed_architectures=len(oo-bo),
        n_original_circular_not_reobserved=len(bc-cc),n_original_open_not_reobserved=len(bo-oo))
    return summary,details,report,topo
