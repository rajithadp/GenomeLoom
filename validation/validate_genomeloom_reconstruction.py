"""Small independent synthetic-ground-truth validation of GenomeLoom graph walks.

No public cancer dataset, external caller path, BAM, or biological truth is used.
The oracle is an exhaustive Cartesian product of oriented states on tiny graphs,
independently checks each pair of ports and canonicalizes its own cycle strings.
"""
from __future__ import annotations

import argparse
from collections import Counter
import csv
from copy import deepcopy
from itertools import product,combinations_with_replacement
import json
from pathlib import Path
import random

from genomeloom.reconstruction_engine import SearchLimits,demo_graph,reconstruct


def oracle(graph,limit,repeat):
    ports={}
    kinds={}
    ids=[r["id"] for r in graph["segments"]]
    for j in graph["junctions"]:
        a=(j["a"]["segment"],j["a"]["side"])
        b=(j["b"]["segment"],j["b"]["side"])
        ports[frozenset((a,b))]=j["id"]
        kinds[j["id"]]=j["kind"]
    choices=list(product(ids,("+","-")))
    out=set()
    for n in range(1,limit+1):
        for states in product(choices,repeat=n):
            if max(Counter(s for s,_ in states).values())>repeat:
                continue
            joints=[]
            for (s,o),(t,p) in zip(states,states[1:]+states[:1]):
                x=(s,"R" if o=="+" else "L")
                y=(t,"L" if p=="+" else "R")
                j=ports.get(frozenset((x,y)))
                if j is None:
                    break
                joints.append(j)
            if len(joints)!=n or all(kinds[j]=="reference" for j in joints):
                continue
            # Explicitly compare rotations and independent reverse path tokens.
            f=tuple((s,o,j) for (s,o),j in zip(states,joints))
            rev_states=tuple((s,"+" if o=="-" else "-") for s,o in states[::-1])
            rev_joints=tuple(joints[-2::-1]+joints[-1:])
            r=tuple((s,o,j) for (s,o),j in zip(rev_states,rev_joints))
            if any(f[:k]*(n//k)==f for k in range(1,n) if n%k==0):
                continue
            out.add(min(seq[i:]+seq[:i] for seq in (f,r) for i in range(n)))
    return out


def signatures(report):
    return {tuple(tuple(t) for t in c["canonical_tokens"]) for c in report["candidates"]}


def _random_graph(seed):
    rng=random.Random(seed)
    segments=[dict(id="A",chrom="chr8",start0=100,end0=200),dict(id="B",chrom="chr11",start0=300,end0=450)]
    ports=list(product(("A","B"),("L","R")))
    pairs=list(combinations_with_replacement(ports,2))
    selected=rng.sample(pairs,seed%len(pairs)+1)
    junctions=[]
    for i,(a,b) in enumerate(selected):
        junctions.append(dict(id=f"J{i}",a=dict(segment=a[0],side=a[1]),
                              b=dict(segment=b[0],side=b[1]),kind="variant"))
    return dict(schema_version=1,sample="Invented",assembly="Synthetic",coordinate_system="0-based half-open",
                segments=segments,junctions=junctions)


def validate():
    g=demo_graph()
    limits=SearchLimits(max_occurrences=4,max_segment_occurrences=2)
    result=reconstruct(g,limits)
    checks=[]
    def check(label,expected,observed):
        passed=expected==observed
        checks.append(dict(validation=label,expected=expected,observed=observed,validation_pass=passed))
        if not passed:
            raise AssertionError(f"{label}: expected {expected!r}, observed {observed!r}")
    expected={
        (("A","+","AB"),("B","-","BA")),
        (("A","+","AC"),("C","+","CA")),
        (("A","+","AB"),("B","-","BA"),("A","+","AC"),("C","+","CA")),
    }
    check("Hand-specified synthetic candidate inventory",True,signatures(result)==expected)
    check("Independent Cartesian oracle",True,signatures(result)==oracle(g,4,2))
    by_length={c["traversal_length_bp"]:c for c in result["candidates"]}
    check("Exact traversal lengths",[1700,1800,3500],sorted(by_length))
    c=by_length[3500]
    check("Repeated fragment multiplicity",{"A":2,"B":1,"C":1},c["segment_multiplicities"])
    check("Distinct reference span",2500,c["unique_reference_span_bp"])
    check("Capacity ceiling, not fitted abundance",6.0,c["capacity"]["known_capacity_ceiling"])
    check("Forward/reverse chain compatibility",["Invented_chain_1","Invented_chain_2"],
          c["chain_compatibility"]["matched_chain_ids"])
    check("Simple alternatives retained without chain matches",[0,0],
          [by_length[n]["chain_compatibility"]["n_matched_chains"] for n in (1700,1800)])
    check("Both chain records linked only to complex candidate within search",True,
          all(x["candidate_ids"]==[c["id"]] for x in result["chain_comparison"]["assignments"]))
    perm=deepcopy(g)
    perm["segments"].reverse()
    perm["junctions"].reverse()
    for j in perm["junctions"]:
        j["a"],j["b"]=j["b"],j["a"]
    check("Input-order and junction-direction invariance",True,result["candidates"]==reconstruct(perm,limits)["candidates"])
    check("JSON roundtrip",True,json.loads(json.dumps(result,allow_nan=False))==result)
    for i in range(10):
        graph=_random_graph(i)
        replay=reconstruct(graph,limits)
        check(f"Independent Cartesian graph {i+1:02d}",True,signatures(replay)==oracle(graph,4,2))
        check(f"Search complete within bounds {i+1:02d}","Complete_within_declared_bounds",replay["search"]["status"])
    return result,checks


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,required=True,help="New output directory")
    args=parser.parse_args()
    result,checks=validate()
    args.out.mkdir(parents=True,exist_ok=False)
    (args.out/"generated_candidates.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    with (args.out/"01_final_validation.csv").open("x",newline="") as out:
        w=csv.DictWriter(out,fieldnames=("validation","expected","observed","validation_pass"))
        w.writeheader()
        w.writerows(checks)
    print("Invented graph: 3 generated candidates (2 simple, 1 repeated) — PASS")
    print("Independent exhaustive tiny-graph replays: 11/11 — PASS")
    print(f"ALL {len(checks)} SYNTHETIC RECONSTRUCTION CHECKS PASSED")
    print("Scope: supplied graph candidate generation, geometry, bounded search and chain compatibility; no real sequencing or physical ecDNA validation.")
    print("Output:",args.out)


if __name__=="__main__":
    main()
