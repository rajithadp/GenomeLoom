"""Experimental topology comparison on a previously reconstructed graph.

Enumerates variant-containing open walks whose two outer ports are exposed
in the declared graph. No extra edges, physical ends or chromosome attachments
are inferred. A full-lap embedding is a structural ambiguity witness, not
evidence of a physical linear molecule. No copy-number or abundance fitting.
"""
from __future__ import annotations

from collections import Counter, defaultdict
from copy import deepcopy
import hashlib

from genomeloom.reconstruction_engine import (
    SearchLimits, MAX_CHAIN_WORK, validate_graph, reconstruct, canonical_cycle,
    _flip, _entry, _exit, _json_bytes, _capacity_details,
)

METHOD = "GenomeLoom bounded circular/open-walk comparison v0.1"
SCOPE = (
    "Open walks start and finish at exposed (no incident junction) graph ports, "
    "contain at least one variant junction and use the same fragment, repeat, "
    "candidate and expansion limits as the circular search, with a separate "
    "budget for each search. Exposed ports may reflect region boundaries, absent "
    "evidence or incomplete graph construction; they are not physical ends. "
    "A full-lap embedding shows that the circular traversal can be embedded in "
    "an explored open walk. Chain compatibility is exact and not a likelihood, "
    "read assignment or physical localisation. A missing alternative is not "
    "evidence for ecDNA. No calibrated copy number or abundance fitting."
)


def canonical_open(states, edges):
    """Preserve both endpoints, direction-normalise only; never rotate/wrap."""
    if not states or len(edges) != len(states)-1:
        raise ValueError("An open walk requires one fewer edge than states.")
    forward=tuple((*s,j) for s,j in zip(states,tuple(edges)+(None,)))
    reverse=tuple((*_flip(s),j) for s,j in zip(reversed(states),tuple(reversed(edges))+(None,)))
    # The final token in both sequences has None and all preceding tokens
    # have a string. Consequently positional comparison is well defined.
    return min(forward,reverse)


def _open_chain_matches(tokens, chain):
    n=len(tokens)
    length=len(chain.states)
    for ss,ee in ((chain.states,chain.junctions),
                  (tuple(_flip(s) for s in reversed(chain.states)),tuple(reversed(chain.junctions)))):
        for i in range(n-length+1):
            if all(tokens[i+k]==(*s,j) for k,(s,j) in enumerate(zip(ss,ee))) and tokens[i+length-1][:2]==ss[-1]:
                return True
    return False


def _endpoint(port,segments,region_boundaries):
    sid,side=port
    s=segments[sid]
    pos=s.start0 if side=="L" else s.end0
    return dict(segment=sid,side=side,chrom=s.chrom,position0=pos,
                selected_region_boundary=(s.chrom,pos,side) in region_boundaries
                if region_boundaries is not None else None)


def _open_candidate(tokens,segments,junctions,assembly,region_boundaries):
    sc=Counter(t[0] for t in tokens)
    jc=Counter(t[2] for t in tokens if t[2] is not None)
    geometry=[]
    offset=0
    rows=[]
    for i,(sid,strand,jid) in enumerate(tokens,1):
        segment=segments[sid]
        kind=junctions[jid].kind if jid is not None else None
        geometry.append([sid,segment.chrom,segment.start0,segment.end0,strand,jid,kind])
        rows.append(dict(occurrence=i,segment_id=sid,chromosome=segment.chrom,start0=segment.start0,
                         end0=segment.end0,orientation=strand,length_bp=segment.length,
                         path_start0=offset,path_end0=offset+segment.length,
                         outgoing_junction=jid,junction_kind=kind,closes_cycle=False))
        offset+=segment.length
    return dict(id="GL-open-"+hashlib.sha256(_json_bytes([assembly,geometry])).hexdigest()[:20],
                canonical_tokens=[list(t) for t in tokens],
                traversal_length_bp=offset,fragment_occurrences=len(tokens),
                unique_reference_span_bp=sum(segments[s].length for s in sc),
                segment_multiplicities=dict(sorted(sc.items())),
                junction_multiplicities=dict(sorted(jc.items())),
                variant_junction_occurrences=sum(n for j,n in jc.items() if junctions[j].kind=="variant"),
                start_port=_endpoint(_entry(tokens[0][:2]),segments,region_boundaries),
                end_port=_endpoint(_exit(tokens[-1][:2]),segments,region_boundaries),
                fragments=rows,capacity=_capacity_details(sc,jc,segments,junctions))


def _open_search(segments,junctions,adj,limits):
    """Enumerate all bounded exposed-to-exposed variant walks, unless truncated."""
    starts=sorted((sid,o) for sid in segments for o in ("+","-")
                  if not adj.get(_flip((sid,o)),()))
    found=set()
    stats=dict(expansions=0,terminal_walks_examined=0,reference_only_skipped=0,
               duplicate_walks=0,length_pruned=0,multiplicity_pruned=0)
    stop=None

    def dfs(states,edges,counts,variant):
        nonlocal stop
        outgoing=adj.get(states[-1],())
        if not outgoing:
            stats["terminal_walks_examined"]+=1
            if not variant:
                stats["reference_only_skipped"]+=1
            else:
                tokens=canonical_open(tuple(states),tuple(edges))
                if tokens in found:
                    stats["duplicate_walks"]+=1
                elif len(found)>=limits.max_candidates:
                    stop="Candidate_limit"
                else:
                    found.add(tokens)
            return
        if len(states)>=limits.max_occurrences:
            stats["length_pruned"]+=1
            return
        for nxt,j in outgoing:
            if stop:
                return
            if stats["expansions"]>=limits.max_expansions:
                stop="Expansion_limit"
                return
            stats["expansions"]+=1
            if counts[nxt[0]]>=limits.max_segment_occurrences:
                stats["multiplicity_pruned"]+=1
                continue
            states.append(nxt)
            edges.append(j)
            counts[nxt[0]]+=1
            dfs(states,edges,counts,variant or junctions[j].kind=="variant")
            counts[nxt[0]]-=1
            edges.pop()
            states.pop()

    for start in starts:
        if stop:
            break
        dfs([start],[],Counter({start[0]:1}),False)
    return sorted(found), starts, dict(
        status="Truncated" if stop else "Complete_within_declared_bounds",
        stop_reason=stop,**stats,scope="Only variant-containing exposed-port to exposed-port open walks.")


def _lap_hits(tokens, cycle_by_token, cycle_lengths):
    # A full closed turn needs n edges and n+1 states in an open walk,
    # including the traversal of the circular closing junction. Rotation
    # and reverse traversal may both differ from the stored circular order.
    hits=set()
    for n in cycle_lengths:
        for i in range(len(tokens)-n):
            if tokens[i][:2]!=tokens[i+n][:2]:
                continue
            window=tokens[i:i+n]
            key=canonical_cycle(tuple(t[:2] for t in window),tuple(t[2] for t in window))
            if key in cycle_by_token:
                hits.add(cycle_by_token[key])
    return sorted(hits)


def compare_topologies(report):
    """Compare exact replay of a circular report with a bounded open search.

    The input is not modified. Replaying all original graph-engine fields
    prevents a stale or edited candidate/chain list entering the comparison.
    BAM-specific provenance remains in the original report; no BAM is read.
    """
    graph=report["source_graph"]
    limits=SearchLimits(**report["limits"])
    limits.validate()
    replay=reconstruct(graph,limits,raw_sha256=report["source_raw_sha256"])
    for k,value in replay.items():
        # Regional/automatic wrappers replace scope only.
        if k!="scope" and report.get(k)!=value:
            raise ValueError("Circular report failed exact graph replay: "+k)
    segments,junctions,adj,chains=validate_graph(graph)
    evidence=report.get("bam_evidence")
    region_boundaries=None
    if evidence is not None:
        if evidence["graph"]!=graph:
            raise ValueError("BAM evidence graph differs from circular report.")
        region_boundaries={(r["chrom"],r[k],side) for r in evidence["regions"]
                           for k,side in (("start0","L"),("end0","R"))}
    tokens,starts,search=_open_search(segments,junctions,adj,limits)
    opened=[_open_candidate(t,segments,junctions,graph["assembly"],region_boundaries) for t in tokens]
    if len({c["id"] for c in opened})!=len(opened):
        raise ValueError("Open candidate ID collision.")
    circular=replay["candidates"]
    circle_by_token={tuple(tuple(t) for t in c["canonical_tokens"]):c["id"] for c in circular}
    cycle_lengths=sorted({len(t) for t in circle_by_token})
    lap_by_circle=defaultdict(list)
    variant_by_circle=defaultdict(list)
    circle_variants={c["id"]:set(j for j in c["junction_multiplicities"] if junctions[j].kind=="variant") for c in circular}
    for t,p in zip(tokens,opened):
        hit=_lap_hits(t,circle_by_token,cycle_lengths)
        p["embedded_circular_ids"]=hit
        for cid in hit:
            lap_by_circle[cid].append(p["id"])
        variants={j for j in p["junction_multiplicities"] if junctions[j].kind=="variant"}
        for cid,v in circle_variants.items():
            if v<=variants:
                variant_by_circle[cid].append(p["id"])
    by_chain={r["chain_id"]:r for r in replay["chain_comparison"]["assignments"]}
    open_work=2*sum(len(t) for t in tokens)*sum(len(c.states) for c in chains.values())
    compared=bool(chains) and open_work<=MAX_CHAIN_WORK and replay["chain_comparison"]["status"]=="Compared_explored_candidates"
    complete=(search["status"]==replay["search"]["status"]=="Complete_within_declared_bounds")
    assignments=[]
    hits_by_open=defaultdict(list)
    for key,chain in sorted(chains.items()):
        circle_ids=by_chain[key]["candidate_ids"]
        open_ids=[p["id"] for t,p in zip(tokens,opened) if _open_chain_matches(t,chain)] if compared else None
        if compared:
            for pid in open_ids:
                hits_by_open[pid].append(key)
            status=("Both_explored_topologies" if circle_ids and open_ids else
                    "Circular_only_within_explored_set" if circle_ids else
                    "Open_only_within_explored_set" if open_ids else
                    "Neither_explored_topology")
        else:
            status="Not_assessed_work_limit"
        assignments.append(dict(chain_id=key,status=status,circular_ids=circle_ids,open_ids=open_ids))
    for p in opened:
        ids=hits_by_open[p["id"]] if compared else None
        p["chain_compatibility"]=dict(matched_chain_ids=ids,n_matched_chains=len(ids) if ids is not None else None)
    opened.sort(key=lambda c:(-(c["chain_compatibility"]["n_matched_chains"] or 0),c["fragment_occurrences"],c["id"]))
    rows=[]
    for c in circular:
        cid=c["id"]
        laps=sorted(lap_by_circle[cid])
        variants=sorted(variant_by_circle[cid])
        if laps:
            status="Full_lap_embedded_in_explored_open_walk"
        elif variants:
            status="All_variant_types_present_in_explored_open_walk"
        else:
            status="No_embedding_found_within_declared_bounds" if complete else "No_embedding_found_in_partial_search"
        min_fragments=c["fragment_occurrences"]+1
        fits_repeat=any(n<limits.max_segment_occurrences for n in c["segment_multiplicities"].values())
        rows.append(dict(circular_id=cid,traversal_length_bp=c["traversal_length_bp"],
                         minimum_open_occurrences_for_full_lap=min_fragments,
                         full_lap_not_excluded_by_fragment_and_repeat_bounds=(
                             min_fragments<=limits.max_occurrences and fits_repeat),
                         full_lap_open_ids=laps,all_variant_types_open_ids=variants,
                         n_full_lap_open=len(laps),n_all_variant_types_open=len(variants),status=status))
    return dict(schema_version=1,method=METHOD,scope=SCOPE,
                source_graph=deepcopy(graph),graph_sha256=replay["graph_sha256"],
                source_raw_sha256=replay["source_raw_sha256"],limits=replay["limits"],
                circular_search=replay["search"],open_search=search,
                both_searches_complete_within_bounds=complete,
                exposed_ports=[_endpoint(_entry(s),segments,region_boundaries) for s in starts],
                n_circular_candidates=len(circular),n_open_candidates=len(opened),
                circular_comparison=rows,open_candidates=opened,
                chain_comparison=dict(status="Not_supplied" if not chains else
                      "Compared_explored_candidates" if compared else "Not_assessed_work_limit",
                      open_work_upper_bound=open_work,assignments=assignments,
                      counts=dict(sorted(Counter(a["status"] for a in assignments).items()))),
                physical_localisation="Not_assessed")
