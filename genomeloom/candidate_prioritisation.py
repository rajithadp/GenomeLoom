"""Experimental, exact architecture recurrence and evidence review inventory.

Merge only explicit collinear reference edges. Preserve every variant
transition, order, orientation and multiplicity. No scoring probabilities,
physical classification, dosage fitting or graph edits.
"""
from __future__ import annotations

from collections import Counter, defaultdict
from dataclasses import dataclass
import hashlib

from genomeloom.reconstruction_engine import (
    _json_bytes, validate_graph, canonical_cycle, _primitive,
)
from genomeloom.topology_competition import canonical_open

SCOPE = (
    "Exact ordered reference-run families; circular rotations and reverse complements "
    "are equivalent. Distinct graph digests are not independent biological replicates. "
    "Observed recurrence is not a probability. Ineligible paths and incomplete layers "
    "are separated from observed paths. Review order is descriptive, not a classifier. "
    "No physical localisation, fitted dosage, read assignment or ranking accuracy validation."
)


def _reverse(spans):
    return tuple((c,a,b,"-" if d=="+" else "+") for c,a,b,d in reversed(spans))


def _canonical(spans,circular):
    if not circular:
        return min(spans,_reverse(spans))
    rev=_reverse(spans)
    return min(t[i:]+t[:i] for t in (spans,rev) for i in range(len(t)))


def architecture_key(candidate, circular):
    """Return ordered maximal reference runs, retaining collinear variants."""
    f=candidate["fragments"]
    if not f or not any(x["junction_kind"]=="variant" for x in f):
        raise ValueError("Architecture requires at least one variant.")
    if circular:
        i=next(i for i,x in enumerate(f) if x["junction_kind"]=="variant")+1
        f=f[i:]+f[:i]
    spans=[]
    prev=None
    for x in f:
        c,a,b,d=(x[k] for k in ("chromosome","start0","end0","orientation"))
        if d not in ("+","-") or a>=b:
            raise ValueError("Invalid fragment geometry.")
        if prev=="reference":
            pc,pa,pb,pd=spans[-1]
            if pc!=c or pd!=d or (pb!=a if d=="+" else pa!=b):
                raise ValueError("Noncollinear declared reference transition.")
            spans[-1]=(c,min(pa,a),max(pb,b),d)
        else:
            spans.append((c,a,b,d))
        prev=x["junction_kind"]
    if (circular and prev!="variant") or (not circular and prev is not None):
        raise ValueError("Invalid final reference-run transition.")
    if len(spans)!=candidate["reference_run_occurrences"] or sum(b-a for _,a,b,_ in spans)!=candidate["traversal_length_bp"]:
        raise ValueError("Reference-run geometry does not preserve candidate length or run count.")
    return _canonical(tuple(spans),circular)


def family_id(sample,assembly,circular,key):
    return "GL-family-"+hashlib.sha256(_json_bytes([sample,assembly,circular,key])).hexdigest()[:24]


@dataclass(frozen=True)
class Projection:
    status: str
    tokens: tuple | None = None
    max_atom_multiplicity: int | None = None


class GraphProjection:
    """Exact run-to-atom projection using declared reference and variant edges."""
    def __init__(self,graph):
        self.segments,self.junctions,self.adj,_=validate_graph(graph)
        self.starts={(s.chrom,s.start0):s for s in self.segments.values()}
        self.transitions={(a,b,self.junctions[j].kind):j
                          for a,links in self.adj.items() for b,j in links}
        self.cache={}

    def tile(self,span):
        if span in self.cache:
            return self.cache[span]
        chrom,a,b,d=span
        states=[]
        while a<b:
            s=self.starts.get((chrom,a))
            if s is None or s.end0>b:
                self.cache[span]=None
                return None
            states.append((s.id,d))
            a=s.end0
        if d=="-":
            states.reverse()
        ans=tuple(states)
        self.cache[span]=ans
        return ans

    def project(self,key,circular,repeat_limit):
        states=[]; kinds=[]
        for span in key:
            atoms=self.tile(span)
            if not atoms:
                return Projection("Reference_interval_not_exactly_tiled")
            states.extend(atoms)
            kinds.extend(["reference"]*(len(atoms)-1)+["variant"])
        if not circular:
            kinds.pop()
        edges=[]
        for a,b,kind in zip(states,states[1:]+(states[:1] if circular else []),kinds):
            j=self.transitions.get((a,b,kind))
            if j is None:
                return Projection("Required_"+kind+"_transition_not_declared")
            edges.append(j)
        if not circular:
            first=(states[0][0],"-" if states[0][1]=="+" else "+")
            if self.adj.get(first) or self.adj.get(states[-1]):
                return Projection("Original_open_end_no_longer_exposed")
        repeat=max(Counter(s for s,_ in states).values())
        if repeat>repeat_limit:
            return Projection("Atom_multiplicity_limit",max_atom_multiplicity=repeat)
        tokens=canonical_cycle(tuple(states),tuple(edges)) if circular else canonical_open(tuple(states),tuple(edges))
        if circular and not _primitive(tokens):
            return Projection("Periodic_lap")
        return Projection("Feasible",tokens,repeat)


def _support(c,inventory):
    variants={f["outgoing_junction"] for f in c["fragments"] if f["junction_kind"]=="variant"}
    if inventory is None:
        return (None,None,None)
    values=[inventory[j] for j in variants]
    return (min(v[0] for v in values),min(v[1] for v in values),
            sum(v[1]==0 for v in values))


class CandidateReview:
    """Collect freshly replayed comparisons, then review exact family recurrence.

    This internal collector requires actual replayed reports, not caller-edited
    summary records. The saved-data validation CLI performs those replays.
    """
    def __init__(self,max_family_graph_pairs=2_000_000,max_observations=250_000):
        self.max_pairs=max_family_graph_pairs
        self.max_observations=max_observations
        self.families={}
        self.graphs={}
        self.observations=[]
        self.by_graph_bound={}
        self.scenario_keys=set()

    def add(self,ident,report,comparison,evidence=None):
        sample=ident["sample"]; assembly=report["source_graph"]["assembly"]
        digest=report["graph_sha256"]; bound=ident["max_reference_runs"]
        gkey=(sample,assembly,digest)
        scenario=(sample,ident["scenario_id"],ident["indel_budget_bp"],bound)
        if scenario in self.scenario_keys or report["source_graph"]["sample"]!=sample or report["limits"]["max_reference_runs"]!=bound or comparison["graph_sha256"]!=digest:
            raise ValueError("Duplicate or mismatched comparison identity.")
        self.scenario_keys.add(scenario)
        g=self.graphs.setdefault(gkey,dict(graph=report["source_graph"],repeat=report["limits"]["max_segment_occurrences"],bounds=set()))
        if g["graph"]!=report["source_graph"] or g["repeat"]!=report["limits"]["max_segment_occurrences"]:
            raise ValueError("Graph digest or atom-repeat bound differs.")
        g["bounds"].add(bound)
        if evidence is not None:
            if evidence["graph"]!=report["source_graph"]:
                raise ValueError("Evidence graph differs from replay.")
            inventory={j["junction_id"]:(j["n_distinct_read_keys"],
                j.get("n_original_strict_read_keys",j["n_distinct_read_keys"]))
                for j in evidence["junction_evidence"] if j["kind"]=="variant"}
            if set(inventory)!={j["id"] for j in g["graph"]["junctions"] if j["kind"]=="variant"} or any(
                type(n) is not int or type(s) is not int or not 0<=s<=n for n,s in inventory.values()):
                raise ValueError("Variant support inventory differs.")
        else:
            inventory=None
        chain_steps={c["id"]:len(c["junctions"]) for c in g["graph"].get("chains",[])}
        for circular in (True,False):
            label="circular" if circular else "open"
            search=report[label+"_search"]
            if circular:
                comp={x["circular_id"]:x for x in comparison["circular_comparison"]}
            else:
                comp={x["open_id"]:x for x in comparison["open_comparison"]}
            found={}
            for c in report[label+"_candidates"]:
                key=architecture_key(c,circular)
                fid=family_id(sample,assembly,circular,key)
                identity=(sample,assembly,circular,key)
                if self.families.setdefault(fid,identity)!=identity or fid in found:
                    raise ValueError("Family identity collision or nonunique exact walk within graph.")
                tokens=tuple(tuple(x) for x in c["canonical_tokens"])
                found[fid]=tokens
                n,strict,experimental=_support(c,inventory)
                chains=c["chain_compatibility"]["matched_chain_ids"]
                x=comp[c["id"]]
                if circular:
                    lap=x["full_lap_open_ids"]
                    lap_status=x["full_lap_status"]
                    all_chains=x["full_lap_open_ids_covering_all_circle_matched_chains"]
                    n_mult=None if x["all_variant_multiplicities_open_ids"] is None else len(x["all_variant_multiplicities_open_ids"])
                else:
                    lap=x["embedded_circular_ids"];lap_status=x["status"];all_chains=None;n_mult=None
                self.observations.append(dict(**ident,assembly=assembly,graph_sha256=digest,topology=label,
                    family_id=fid,candidate_id=c["id"],traversal_length_bp=c["traversal_length_bp"],
                    reference_run_occurrences=len(key),candidate_search_status=search["status"],
                    completed_candidate_run_bound=search["completed_reference_run_bound"],
                    minimum_variant_read_keys=n,minimum_original_strict_read_keys=strict,
                    n_variant_types_without_strict_support=experimental,
                    matched_chain_constraints=None if chains is None else len(chains),
                    matched_multi_transition_constraints=None if chains is None else sum(chain_steps[i]>1 for i in chains),
                    lap_status=lap_status,n_full_lap_partners=None if lap is None else len(lap),
                    n_open_variant_multiplicity_partners=n_mult,
                    n_full_lap_open_partners_covering_all_matched_chains=None if all_chains is None else len(all_chains),
                    dosage_status="Not_assessed"))
                if len(self.observations)>self.max_observations:
                    raise ValueError("Candidate observation limit exceeded; no partial review.")
            bk=(*gkey,bound,circular)
            v=(found,search["completed_reference_run_bound"],search["status"],report["limits"])
            if self.by_graph_bound.setdefault(bk,v)!=v:
                raise ValueError("Same graph/bound emitted different candidate inventories or limits.")

    def finish(self):
        graphs_by_sample=defaultdict(list)
        for gk,g in self.graphs.items():
            graphs_by_sample[gk[:2]].append((gk,g,GraphProjection(g["graph"])))
        work=sum(len(graphs_by_sample[(s,a)]) for s,a,_,_ in self.families.values())
        if work>self.max_pairs:
            raise ValueError("Family/graph projection limit exceeded; no partial review.")
        obs_by=defaultdict(list)
        for row in self.observations:
            obs_by[row["family_id"]].append(row)
        families=[];bounds_rows=[];projection_rows=[]
        for fid,(sample,assembly,circular,key) in sorted(self.families.items()):
            label="circular" if circular else "open"; n=len(key)
            obs=obs_by[fid]
            bound_counts=defaultdict(Counter)
            graph_observed=set()
            for gk,g,proj in graphs_by_sample[sample,assembly]:
                p=proj.project(key,circular,g["repeat"])
                graph_found=False
                for b in sorted(g["bounds"]):
                    found,complete,status,_=self.by_graph_bound[(*gk,b,circular)]
                    emitted=fid in found
                    if emitted:
                        if p.status!="Feasible" or p.tokens!=found[fid] or n>b:
                            raise ValueError("Observed family failed exact graph projection.")
                        outcome="Observed"
                        graph_found=True
                    elif p.status!="Feasible":
                        outcome=p.status
                    elif n>b:
                        outcome="Reference_run_limit"
                    elif complete>=n:
                        raise ValueError("Feasible family missing from a completed search layer.")
                    else:
                        outcome="Feasible_not_observed_in_incomplete_layer"
                    bound_counts[b][outcome]+=1
                if graph_found: graph_observed.add(gk[-1])
                projection_rows.append(dict(sample=sample,assembly=assembly,topology=label,family_id=fid,
                    graph_sha256=gk[-1],projection_status=p.status,max_atom_multiplicity=p.max_atom_multiplicity,
                    observed_at_any_bound=graph_found))
            for b,counts in sorted(bound_counts.items()):
                bounds_rows.append(dict(sample=sample,assembly=assembly,topology=label,family_id=fid,
                    max_reference_runs=b,n_distinct_graphs=sum(counts.values()),n_observed=counts["Observed"],
                    n_feasible_not_observed_in_incomplete_layer=counts["Feasible_not_observed_in_incomplete_layer"],
                    outcome_counts=dict(sorted(counts.items()))))
            def extrema(k):
                v=[r[k] for r in obs if r[k] is not None]
                return (min(v),max(v)) if v else (None,None)
            junction_min,junction_max=extrema("minimum_variant_read_keys")
            strict_min,strict_max=extrema("minimum_original_strict_read_keys")
            chain_min,chain_max=extrema("matched_chain_constraints")
            multi_min,multi_max=extrema("matched_multi_transition_constraints")
            observed_strict=any(r["scenario_id"]=="strict" for r in obs)
            tier="Observed_in_strict_graph" if observed_strict else (
                "Observed_in_multiple_distinct_graphs" if len(graph_observed)>1 else "Observed_in_one_distinct_graph")
            families.append(dict(sample=sample,assembly=assembly,topology=label,family_id=fid,
                review_tier=tier,exact_reference_runs=[list(s) for s in key],reference_run_occurrences=n,
                traversal_length_bp=sum(b-a for _,a,b,_ in key),
                observed_in_strict_graph=observed_strict,n_distinct_graphs_observed=len(graph_observed),
                n_scenario_bound_observations=len(obs),
                observed_run_bounds=sorted({r["max_reference_runs"] for r in obs}),
                weakest_variant_support_min=junction_min,weakest_variant_support_max=junction_max,
                weakest_strict_support_min=strict_min,weakest_strict_support_max=strict_max,
                n_observations_using_variant_without_strict_support=sum(r["n_variant_types_without_strict_support"] is not None and r["n_variant_types_without_strict_support"]>0 for r in obs),
                matched_chain_constraints_min=chain_min,matched_chain_constraints_max=chain_max,
                matched_multi_transition_constraints_min=multi_min,matched_multi_transition_constraints_max=multi_max,
                n_observations_with_full_lap_partner=sum((r["n_full_lap_partners"] or 0)>0 for r in obs),
                n_observations_lap_not_assessed=sum(r["n_full_lap_partners"] is None for r in obs),
                dosage_status="Not_assessed",physical_localisation="Not_assessed"))
        # Explicit review order, not a fitted score. Do not rank absence of an
        # open partner as positive circular evidence. Do not mix topologies.
        families.sort(key=lambda r:(r["sample"],r["assembly"],r["topology"],
            not r["observed_in_strict_graph"],-r["n_distinct_graphs_observed"],
            -(r["weakest_variant_support_min"] if r["weakest_variant_support_min"] is not None else -1),
            -(r["matched_multi_transition_constraints_min"] if r["matched_multi_transition_constraints_min"] is not None else -1),
            r["reference_run_occurrences"],r["family_id"]))
        ranks=Counter()
        for r in families:
            k=(r["sample"],r["assembly"],r["topology"]);ranks[k]+=1;r["review_order"]=ranks[k]
        return dict(scope=SCOPE,families=families,bounds=bounds_rows,projections=projection_rows,
                    observations=self.observations,n_family_graph_projections=work)
