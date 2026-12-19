"""GenomeLoom's experimental, caller-independent oriented-graph reconstruction.

This is a bounded *candidate generator*, not a BAM-to-ecDNA caller. Inputs
are a declared, already segmented graph, optional dosage capacities and
optional exact ordered graph-walk constraints. No imported cycles are used.
The engine does not infer a graph, fit abundance, verify alignments, assess
physical localisation, or certify biological truth.
"""
from __future__ import annotations

from collections import Counter, defaultdict
from copy import deepcopy
from dataclasses import asdict, dataclass
import hashlib
import json
import math
import re

METHOD = "GenomeLoom bounded oriented-walk reconstruction v0.1"
SCOPE = (
    "Candidate circular walks generated independently from a declared segmented graph; "
    "at least one declared variant junction, bounded traversal length and fragment multiplicity. "
    "Rotation, reverse-complement and exact periodic-lap redundancy are removed. "
    "Optional supplied ordered chains and dosage capacities describe compatibility only. "
    "No graph inference from BAM, fitted abundance, independent read verification, clinical or "
    "physical ecDNA classification. Missing candidates do not establish ecDNA absence."
)
MAX_GRAPH_BYTES = 1024**2
MAX_SEGMENTS = 200
MAX_JUNCTIONS = 1000
MAX_CHAINS = 500
MAX_CHAIN_STEPS = 5000
MAX_CHAIN_WORK = 5_000_000
_TOKEN = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.-]{0,79}\Z")
_CHROM = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.:-]{0,99}\Z")


@dataclass(frozen=True)
class SearchLimits:
    max_occurrences: int = 12
    max_segment_occurrences: int = 3
    max_candidates: int = 300
    max_expansions: int = 100000

    def validate(self):
        for name,lo,hi in (
            ("max_occurrences",1,32), ("max_segment_occurrences",1,6),
            ("max_candidates",1,500), ("max_expansions",1,200000),
        ):
            n=getattr(self,name)
            if type(n) is not int or not lo<=n<=hi:
                raise ValueError(f"{name} must be an integer in [{lo}, {hi}].")


@dataclass(frozen=True)
class Segment:
    id: str
    chrom: str
    start0: int
    end0: int
    capacity: float | None = None

    @property
    def length(self):
        return self.end0-self.start0


@dataclass(frozen=True)
class Junction:
    id: str
    a: tuple[str,str]
    b: tuple[str,str]
    kind: str
    capacity: float | None = None


@dataclass(frozen=True)
class Chain:
    id: str
    states: tuple[tuple[str,str],...]
    junctions: tuple[str,...]


def _strict_object(pairs):
    out={}
    for key,value in pairs:
        if key in out:
            raise ValueError(f"Duplicate JSON key: {key}")
        out[key]=value
    return out


def _invalid_constant(value):
    raise ValueError(f"Invalid JSON number: {value}")


def _json_bytes(value):
    return json.dumps(value,ensure_ascii=False,sort_keys=True,separators=(",",":"),allow_nan=False).encode("utf-8")


def _schema(value,required,optional=()):
    if not isinstance(value,dict):
        raise ValueError("Expected a JSON object.")
    required=set(required)
    if not required<=value.keys() or set(value)-required-set(optional):
        raise ValueError("Missing or unexpected fields: "+", ".join(sorted(
            required-set(value) | (set(value)-required-set(optional)))))
    return value


def _id(value):
    if not isinstance(value,str) or not _TOKEN.fullmatch(value):
        raise ValueError("IDs must contain 1–80 letters, digits, '.', '_' or '-'.")
    return value


def _coord(value):
    if type(value) is not int or not 0<=value<=10**12:
        raise ValueError("Coordinates must be nonnegative integers at most 10^12.")
    return value


def _capacity(value):
    if value is None:
        return None
    if type(value) not in (int,float) or not 0<=value<=10**9 or not math.isfinite(value):
        raise ValueError("Optional capacities must be finite nonnegative numbers <= 10^9.")
    return float(value)


def _list(value,limit,what):
    if not isinstance(value,list) or len(value)>limit:
        raise ValueError(f"Expected a list of at most {limit} {what}.")
    return value


def _port(value,segments):
    p=_schema(value,("segment","side"))
    sid=_id(p["segment"])
    if sid not in segments or p["side"] not in ("L","R"):
        raise ValueError("Junction port must identify an existing segment and L/R boundary.")
    return (sid,p["side"])


def _flip(state):
    return (state[0],"-" if state[1]=="+" else "+")


def _entry(state):
    return (state[0],"L" if state[1]=="+" else "R")


def _exit(state):
    return (state[0],"R" if state[1]=="+" else "L")


def _state_from_port(port,*,entering):
    sid,side=port
    return (sid,"+" if (side=="L")==entering else "-")


def _state(token,segments):
    if not isinstance(token,str) or len(token)<2 or token[-1] not in ("+","-") or token[:-1] not in segments:
        raise ValueError("Chain state must be an existing segment ID followed by '+' or '-'.")
    return (token[:-1],token[-1])


def _port_pair(a,b):
    return tuple(sorted((a,b)))


def _reference_junction(a,b,segments):
    if a[1]==b[1]:
        return False
    right,left=(a,b) if a[1]=="R" else (b,a)
    r,l=segments[right[0]],segments[left[0]]
    return r.chrom==l.chrom and r.end0==l.start0


def parse_graph_document(raw: bytes):
    """Bounded, strict UTF-8 JSON. Preserve raw checksum separately."""
    if not isinstance(raw,bytes) or not raw or len(raw)>MAX_GRAPH_BYTES:
        raise ValueError("Graph JSON must be nonempty and <= 1 MiB.")
    try:
        graph=json.loads(raw.decode("utf-8-sig"),object_pairs_hook=_strict_object,
                         parse_constant=_invalid_constant)
    except (UnicodeError,json.JSONDecodeError,RecursionError) as exc:
        raise ValueError("Invalid UTF-8 graph JSON.") from exc
    return graph


def validate_graph(graph):
    """Validate geometry, ports, undirected junction identity and chain order."""
    _schema(graph,("schema_version","sample","assembly","coordinate_system","segments","junctions"),("chains",))
    if type(graph["schema_version"]) is not int or graph["schema_version"]!=1:
        raise ValueError("Expected graph schema_version 1.")
    _id(graph["sample"])
    if graph["assembly"] not in ("GRCh37","GRCh38","Synthetic"):
        raise ValueError("Declare GRCh37, GRCh38 or Synthetic.")
    if graph["coordinate_system"]!="0-based half-open":
        raise ValueError("Declare 0-based half-open segment coordinates.")
    segments={}
    by_chrom=defaultdict(list)
    for row in _list(graph["segments"],MAX_SEGMENTS,"segments"):
        _schema(row,("id","chrom","start0","end0"),("capacity",))
        name=_id(row["id"])
        chrom=row["chrom"]
        a,b=_coord(row["start0"]),_coord(row["end0"])
        if name in segments or not isinstance(chrom,str) or not _CHROM.fullmatch(chrom) or a>=b:
            raise ValueError("Duplicate segment ID or invalid chromosome/segment interval.")
        s=Segment(name,chrom,a,b,_capacity(row.get("capacity")))
        segments[name]=s
        by_chrom[chrom].append(s)
    if not segments:
        raise ValueError("At least one segment is required.")
    for rows in by_chrom.values():
        rows.sort(key=lambda s:(s.start0,s.end0,s.id))
        if any(a.end0>b.start0 for a,b in zip(rows,rows[1:])):
            raise ValueError("Segments must be nonoverlapping within each chromosome.")
    junctions={}
    pairs=set()
    adj=defaultdict(set)
    for row in _list(graph["junctions"],MAX_JUNCTIONS,"junctions"):
        _schema(row,("id","a","b","kind"),("capacity",))
        name=_id(row["id"])
        a,b=_port(row["a"],segments),_port(row["b"],segments)
        pair=_port_pair(a,b)
        kind=row["kind"]
        if name in junctions or pair in pairs or kind not in ("reference","variant"):
            raise ValueError("Duplicate junction ID/port pair or invalid junction kind.")
        if kind=="reference" and not _reference_junction(a,b,segments):
            raise ValueError("Reference junction must connect adjacent collinear segments.")
        pairs.add(pair)
        # One undirected physical junction allows both opposite oriented
        # traversals. Same-port fold-back edges yield one transition.
        junctions[name]=Junction(name,*pair,kind,_capacity(row.get("capacity")))
        for x,y in ((a,b),(b,a)):
            adj[_state_from_port(x,entering=False)].add((_state_from_port(y,entering=True),name))
    adjacency={k:tuple(sorted(v)) for k,v in adj.items()}
    chains={}
    total_steps=0
    for row in _list(graph.get("chains",[]),MAX_CHAINS,"ordered chains"):
        _schema(row,("id","segments","junctions"))
        name=_id(row["id"])
        if name in chains:
            raise ValueError("Duplicate ordered chain ID.")
        states=tuple(_state(x,segments) for x in _list(row["segments"],65,"chain states"))
        edges=tuple(_id(x) for x in _list(row["junctions"],64,"chain junctions"))
        if len(states)<2 or len(edges)!=len(states)-1:
            raise ValueError("A chain needs >= 2 states and exactly one fewer junction IDs.")
        for a,b,j in zip(states,states[1:],edges):
            if (b,j) not in adjacency.get(a,()):
                raise ValueError(f"Chain {name} has a transition inconsistent with the graph.")
        total_steps+=len(edges)
        if total_steps>MAX_CHAIN_STEPS:
            raise ValueError("Total ordered-chain transition budget exceeded.")
        chains[name]=Chain(name,states,edges)
    return segments,junctions,adjacency,chains


def canonical_cycle(states,edges):
    """Canonical cyclic occurrence/exit-junction tokens, including RC.

    Reverse traversal uses the opposite orientation of each occurrence and
    its *previous* junction in the original path. This is not a set-based
    normalization; nonperiodic multiplicities and order are retained.
    """
    if not states or len(states)!=len(edges):
        raise ValueError("Closed traversal needs one outgoing junction per occurrence.")
    n=len(states)
    forward=tuple((s[0],s[1],j) for s,j in zip(states,edges))
    reverse=tuple((*_flip(states[i]),edges[(i-1)%n]) for i in reversed(range(n)))
    return min(t[i:]+t[:i] for t in (forward,reverse) for i in range(n))


def _primitive(tokens):
    n=len(tokens)
    return not any(n%k==0 and tokens==tokens[:k]*(n//k) for k in range(1,n))


def _candidate_id(tokens,segments,junctions,assembly):
    # Include source geometry and edge kind; do not make a short ID depend
    # on capacity, chain support, input order or search parameters. Local
    # segment/junction IDs still matter: not a cross-graph equivalence ID.
    geometry=[
        [sid,segments[sid].chrom,segments[sid].start0,segments[sid].end0,strand,jid,junctions[jid].kind]
        for sid,strand,jid in tokens
    ]
    return "GL-"+hashlib.sha256(_json_bytes([assembly,geometry])).hexdigest()[:20]


def _capacity_details(segment_counts,junction_counts,segments,junctions):
    known=[]
    missing=[]
    for kind,counts,records in (("segment",segment_counts,segments),("junction",junction_counts,junctions)):
        for name,n in sorted(counts.items()):
            v=records[name].capacity
            row=dict(kind=kind,id=name,occurrences=n,declared_capacity=v)
            if v is None:
                missing.append(row)
            else:
                known.append(dict(row,capacity_per_traversal=v/n))
    ceiling=min((r["capacity_per_traversal"] for r in known),default=None)
    return dict(status="Not_supplied" if not known else "Partial" if missing else "All_supplied",
                known_capacity_ceiling=ceiling,known=known,missing=missing,
                limiting=[dict(r) for r in known if r["capacity_per_traversal"]==ceiling],
                scope="Necessary ceiling from supplied per-edge/segment dosage capacities only; not a fitted abundance or probability.")


def _candidate(tokens,segments,junctions,assembly):
    rows=[]
    offset=0
    for i,(sid,strand,jid) in enumerate(tokens,1):
        segment=segments[sid]
        rows.append(dict(occurrence=i,segment_id=sid,chromosome=segment.chrom,start0=segment.start0,
                         end0=segment.end0,orientation=strand,length_bp=segment.length,
                         path_start0=offset,path_end0=offset+segment.length,
                         outgoing_junction=jid,junction_kind=junctions[jid].kind,
                         closes_cycle=i==len(tokens)))
        offset+=segment.length
    sc=Counter(r["segment_id"] for r in rows)
    jc=Counter(r["outgoing_junction"] for r in rows)
    return dict(id=_candidate_id(tokens,segments,junctions,assembly),canonical_tokens=[list(x) for x in tokens],
                traversal_length_bp=offset,fragment_occurrences=len(rows),
                unique_reference_span_bp=sum(segments[s].length for s in sc),
                segment_multiplicities=dict(sorted(sc.items())),junction_multiplicities=dict(sorted(jc.items())),
                variant_junction_occurrences=sum(r["junction_kind"]=="variant" for r in rows),
                fragments=rows,capacity=_capacity_details(sc,jc,segments,junctions))


def _chain_matches(tokens,chain):
    """Exact contiguous ordered states/junctions, allowing circular wrap.

    Reverse-complement direction is accepted. A long chain may wrap more than
    once; that is compatibility with a periodic traversal, not proof of length.
    """
    n=len(tokens)
    states=chain.states
    edges=chain.junctions
    for ss,ee in ((states,edges),(tuple(_flip(s) for s in reversed(states)),tuple(reversed(edges)))):
        for i in range(n):
            if all(tokens[(i+k)%n]==(*s,j) for k,(s,j) in enumerate(zip(ss,ee))) and tokens[(i+len(ee))%n][:2]==ss[-1]:
                return True
    return False


def reconstruct(graph,limits=SearchLimits(),*,raw_sha256=None):
    """Generate bounded primitive circular walks and assess declared chains.

    Deterministic DFS enumerates closed occurrences, permitting nonperiodic
    revisits. Graph/chain records are not derived from any caller path file.
    """
    limits.validate()
    segments,junctions,adj,chains=validate_graph(graph)
    graph_digest=hashlib.sha256(_json_bytes(graph)).hexdigest()
    stats=dict(expansions=0,closures_examined=0,periodic_laps_skipped=0,
               reference_only_skipped=0,duplicate_closures=0,
               length_pruned=0,multiplicity_pruned=0,start_order_pruned=0)
    found={}
    stop=None

    def dfs(start,states,edges,counts):
        nonlocal stop
        for nxt,j in adj.get(states[-1],()):
            if stop:
                return
            if stats["expansions"]>=limits.max_expansions:
                stop="Expansion_limit"
                return
            stats["expansions"]+=1
            if nxt<start:
                stats["start_order_pruned"]+=1
                continue
            if nxt==start:
                stats["closures_examined"]+=1
                tokens=canonical_cycle(tuple(states),tuple(edges)+(j,))
                if not any(junctions[t[2]].kind=="variant" for t in tokens):
                    stats["reference_only_skipped"]+=1
                elif not _primitive(tokens):
                    stats["periodic_laps_skipped"]+=1
                elif tokens in found:
                    stats["duplicate_closures"]+=1
                elif len(found)>=limits.max_candidates:
                    stop="Candidate_limit"
                    return
                else:
                    found[tokens]=None
            # A closure does not terminate exploration. Continue through the
            # start state (within multiplicity/length limits) to find complex
            # circles with nonperiodic repeated fragments.
            if len(states)>=limits.max_occurrences:
                stats["length_pruned"]+=1
                continue
            if counts[nxt[0]]>=limits.max_segment_occurrences:
                stats["multiplicity_pruned"]+=1
                continue
            states.append(nxt)
            edges.append(j)
            counts[nxt[0]]+=1
            dfs(start,states,edges,counts)
            counts[nxt[0]]-=1
            edges.pop()
            states.pop()

    for start in sorted((sid,strand) for sid in segments for strand in ("+","-")):
        if stop:
            break
        dfs(start,[start],[],Counter({start[0]:1}))
    candidates=[_candidate(t,segments,junctions,graph["assembly"]) for t in sorted(found)]
    if len({c["id"] for c in candidates})!=len(candidates):
        raise ValueError("Generated candidate ID collision; no report produced.")
    ordered_tokens=sorted(found)
    complete=stop is None
    # Bound exact chain comparisons in advance; no selective or partial
    # chain matching on budget exhaustion. Count records, not molecules.
    work=2*sum(len(t) for t in ordered_tokens)*sum(len(c.junctions)+1 for c in chains.values())
    assignments=[]
    per_candidate=defaultdict(list)
    if not chains:
        chain_status="Not_supplied"
    elif work>MAX_CHAIN_WORK:
        chain_status="Not_assessed_work_limit"
        assignments=[dict(chain_id=k,status=chain_status,candidate_ids=None) for k in sorted(chains)]
    else:
        chain_status="Compared_explored_candidates"
        for key,chain in sorted(chains.items()):
            hits=[c["id"] for tokens,c in zip(ordered_tokens,candidates) if _chain_matches(tokens,chain)]
            status=("No_compatible_explored_candidate" if not hits else
                    "One_compatible_explored_candidate" if len(hits)==1 else "Multiple_compatible_explored_candidates")
            assignments.append(dict(chain_id=key,status=status,candidate_ids=hits))
            for cid in hits:
                per_candidate[cid].append(key)
    by_chain={r["chain_id"]:r for r in assignments}
    for c in candidates:
        hit=per_candidate[c["id"]]
        c["chain_compatibility"]=dict(status=chain_status,
            matched_chain_ids=hit if chain_status=="Compared_explored_candidates" else None,
            n_matched_chains=len(hit) if chain_status=="Compared_explored_candidates" else None,
            n_single_match_within_explored_set=sum(len(by_chain[k]["candidate_ids"])==1 for k in hit)
                if chain_status=="Compared_explored_candidates" else None)
    # Display ordering only; no confidence score or preferred reconstruction.
    candidates.sort(key=lambda c:(-(c["chain_compatibility"]["n_matched_chains"] or 0),
                                  c["fragment_occurrences"],c["id"]))
    return dict(schema_version=1,method=METHOD,scope=SCOPE,source_graph=deepcopy(graph),
        graph_sha256=graph_digest,source_raw_sha256=raw_sha256,limits=asdict(limits),
        search=dict(status="Complete_within_declared_bounds" if complete else "Truncated",
                    stop_reason=stop,**stats,scope="Length and repeat limits always apply; completeness is only within those bounds."),
        input_counts=dict(segments=len(segments),junctions=len(junctions),ordered_chains=len(chains)),
        n_candidates=len(candidates),candidate_id_scope="Graph-local token/geometry ID; not cross-graph equivalence or biological identity.",chain_comparison=dict(status=chain_status,work_upper_bound=work,
            assignments=assignments,scope="Exact compatibility with supplied chain records; counts are not independently verified reads or assignments."),
        candidates=candidates)


def reconstruct_bytes(raw,limits=SearchLimits()):
    graph=parse_graph_document(raw)
    return reconstruct(graph,limits,raw_sha256=hashlib.sha256(raw).hexdigest())


def demo_graph():
    """Invented graph with two simple circles and a repeat-containing alternative."""
    def port(s,side):
        return dict(segment=s,side=side)
    def j(name,a,sa,b,sb,capacity):
        return dict(id=name,a=port(a,sa),b=port(b,sb),kind="variant",capacity=capacity)
    return dict(schema_version=1,sample="Invented",assembly="Synthetic",
        coordinate_system="0-based half-open",
        segments=[dict(id="A",chrom="chr8",start0=10000,end0=11000,capacity=12),
                  dict(id="B",chrom="chr11",start0=20000,end0=20700,capacity=6),
                  dict(id="C",chrom="chr8",start0=13000,end0=13800,capacity=6)],
        junctions=[j("AB","A","R","B","R",6),j("BA","B","L","A","L",6),
                   j("AC","A","R","C","L",6),j("CA","C","R","A","L",6)],
        chains=[dict(id="Invented_chain_1",segments=["B-","A+","C+"],junctions=["BA","AC"]),
                dict(id="Invented_chain_2",segments=["C-","A-","B+"],junctions=["AC","BA"])])
