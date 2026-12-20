"""Validate saved breakpoint reports using an independent small-graph open-walk oracle.

No BAM access, new discovery, physical topology labels or biological validation.
"""
from __future__ import annotations

import argparse
from collections import Counter, deque
import csv
import json
from pathlib import Path
import re
import zipfile

from genomeloom.topology_competition import compare_topologies

ORACLE_MAX_TRANSITIONS=500000
MAX_REPORT_BYTES=16*1024**2
REPORT_NAME=re.compile(r"report_(\d+)bp\.json\Z")


def _require(ok,what):
    if not ok:
        raise ValueError(what)


def _reverse(walk):
    # Alternating state,junction,state,... tokens. Reverse state strand.
    return tuple(x[:-1]+("-" if x[-1]=="+" else "+") if i%2==0 else x
                 for i,x in enumerate(reversed(walk)))


def _normal(walk):
    return min(walk,_reverse(walk))


def _flat(tokens,closed=False):
    items=[]
    for sid,orientation,jid in tokens:
        items.append(sid+orientation)
        if jid is not None:
            items.append(jid)
    if closed:
        items.append(items[0])
    return tuple(items)


def _has(walk,needle):
    return any(walk[i:i+len(needle)]==needle or walk[i:i+len(needle)]==_reverse(needle)
               for i in range(0,len(walk)-len(needle)+1,2))


def _walk_oracle(graph,limits):
    """Breadth-first enumeration from explicitly unused entry ports.

    Uses an independently constructed raw-port adjacency list and flattened
    walks, not the production DFS, canonicalisation or chain matcher.
    """
    sids=[s["id"] for s in graph["segments"]]
    variant={j["id"] for j in graph["junctions"] if j["kind"]=="variant"}
    ports={(s,side):[] for s in sids for side in ("L","R")}
    for j in graph["junctions"]:
        a=(j["a"]["segment"],j["a"]["side"])
        b=(j["b"]["segment"],j["b"]["side"])
        ports[a].append((b,j["id"]))
        if a!=b:
            ports[b].append((a,j["id"]))
    entry=lambda x:(x[:-1],"L" if x[-1]=="+" else "R")
    exit=lambda x:(x[:-1],"R" if x[-1]=="+" else "L")
    enter=lambda p:p[0]+("+" if p[1]=="L" else "-")
    pending=deque((s+d,) for s in sids for d in ("+","-") if not ports[entry(s+d)])
    complete=set()
    work=0
    while pending:
        walk=pending.popleft()
        links=ports[exit(walk[-1])]
        if not links:
            if variant.intersection(walk[1::2]):
                complete.add(_normal(walk))
            continue
        if len(walk[::2])>=limits["max_occurrences"]:
            continue
        counts=Counter(s[:-1] for s in walk[::2])
        for end,jid in links:
            work+=1
            _require(work<=ORACLE_MAX_TRANSITIONS,"Independent oracle exceeded its work limit.")
            state=enter(end)
            if counts[state[:-1]]<limits["max_segment_occurrences"]:
                pending.append(walk+(jid,state))
    return complete


def validate_report(report):
    result=compare_topologies(report)
    _require(result["both_searches_complete_within_bounds"],"Cannot certify complete inventories for a truncated search.")
    oracle=_walk_oracle(report["source_graph"],report["limits"])
    opened={p["id"]:_flat(p["canonical_tokens"]) for p in result["open_candidates"]}
    _require(len(opened)==len(oracle) and {_normal(w) for w in opened.values()}==oracle,"Open walk inventory differs from independent oracle.")
    circles={p["id"]:_flat(p["canonical_tokens"],True) for p in report["candidates"]}
    seg={s["id"]:s for s in report["source_graph"]["segments"]}
    variants={j["id"] for j in report["source_graph"]["junctions"] if j["kind"]=="variant"}
    for p in result["open_candidates"]:
        walk=opened[p["id"]]
        expected=[]
        for cid,c in circles.items():
            n=len(c)-1
            shifts=[c[i:n]+c[:i]+(c[i],) for i in range(0,n,2)]
            if any(_has(walk,v) for v in shifts):
                expected.append(cid)
        _require(sorted(expected)==p["embedded_circular_ids"],"Full-lap embedding differs.")
        offset=0
        for row,state in zip(p["fragments"],walk[::2]):
            s=seg[state[:-1]]
            length=s["end0"]-s["start0"]
            _require((row["chromosome"],row["start0"],row["end0"],row["orientation"],
                      row["path_start0"],row["path_end0"],row["length_bp"])==
                     (s["chrom"],s["start0"],s["end0"],state[-1],offset,offset+length,length),
                     "Open traversal coordinates differ.")
            offset+=length
        _require(offset==p["traversal_length_bp"] and p["fragments"][-1]["outgoing_junction"] is None,
                 "Open traversal length or final endpoint differs.")
    for row in result["circular_comparison"]:
        cid=row["circular_id"]
        covered=variants.intersection(circles[cid][1::2])
        expected=sorted(pid for pid,w in opened.items() if covered<=set(w[1::2]))
        _require(row["all_variant_types_open_ids"]==expected,"Variant-type coverage differs.")
        _require(row["full_lap_open_ids"]==sorted(p["id"] for p in result["open_candidates"]
                    if cid in p["embedded_circular_ids"]),"Reciprocal full-lap inventory differs.")
    chain_map={c["id"]:c for c in report["source_graph"].get("chains",[])}
    _require(not chain_map or result["chain_comparison"]["status"]=="Compared_explored_candidates",
             "Cannot validate unassessed chain assignments.")
    for a in result["chain_comparison"]["assignments"]:
        chain=chain_map[a["chain_id"]]
        tokens=tuple(v for pair in zip(chain["segments"],chain["junctions"]) for v in pair)+(chain["segments"][-1],)
        expect=sorted(pid for pid,w in opened.items() if _has(w,tokens))
        _require(sorted(a["open_ids"])==expect,"Open chain compatibility differs.")
        expect_c=[]
        for cid,w in circles.items():
            period=w[:-1]
            repeated=period*(1+(len(tokens)+len(period)-1)//len(period))+(period[0],)
            if _has(repeated,tokens):
                expect_c.append(cid)
        _require(sorted(a["circular_ids"])==sorted(expect_c),"Circular chain compatibility differs.")
        expect_status=("Both_explored_topologies" if expect_c and expect else
                       "Circular_only_within_explored_set" if expect_c else
                       "Open_only_within_explored_set" if expect else "Neither_explored_topology")
        _require(a["status"]==expect_status,"Topology compatibility label differs.")
    _require(json.loads(json.dumps(result,allow_nan=False))==result,"JSON roundtrip differs.")
    return result


def run(bundles,out):
    out=Path(out)
    out.mkdir(parents=True,exist_ok=False)
    rows=[]
    for path in bundles:
        with zipfile.ZipFile(path) as z:
            infos=[i for i in z.infolist() if REPORT_NAME.fullmatch(i.filename)]
            _require(bool(infos) and len({i.filename for i in infos})==len(infos),"Missing or duplicate report members.")
            for info in sorted(infos,key=lambda i:int(REPORT_NAME.fullmatch(i.filename).group(1))):
                _require(info.file_size<=MAX_REPORT_BYTES,"Report exceeds validation input limit.")
                t=int(REPORT_NAME.fullmatch(info.filename).group(1))
                report=json.loads(z.read(info))
                ev=report["bam_evidence"]
                _require(ev["settings"].get("breakpoint_tolerance_bp",0)==t,"Tolerance and report name differ.")
                result=validate_report(report)
                sample=result["source_graph"]["sample"]
                dest=out/f"{sample}_{t}bp_topology.json"
                _require(not dest.exists(),"Duplicate sample/tolerance in supplied bundles.")
                dest.write_text(json.dumps(result,indent=2,allow_nan=False))
                counts=result["chain_comparison"]["counts"]
                row=dict(sample=sample,tolerance_bp=t,circular_candidates=result["n_circular_candidates"],
                    open_candidates=result["n_open_candidates"],
                    circles_with_full_lap=sum(c["n_full_lap_open"]>0 for c in result["circular_comparison"]),
                    circles_with_all_variant_types=sum(c["n_all_variant_types_open"]>0 for c in result["circular_comparison"]),
                    full_lap_excluded_by_necessary_bounds=sum(not c["full_lap_not_excluded_by_fragment_and_repeat_bounds"] for c in result["circular_comparison"]),
                    both_chains=counts.get("Both_explored_topologies",0),
                    circular_only_chains=counts.get("Circular_only_within_explored_set",0),
                    open_only_chains=counts.get("Open_only_within_explored_set",0),
                    neither_chains=counts.get("Neither_explored_topology",0))
                rows.append(row)
                print(f"{sample} {t} bp | {row['circular_candidates']} circular | {row['open_candidates']} open | "
                      f"{row['circles_with_full_lap']} full-lap embeddings | independent replay PASS")
    with (out/"summary.tsv").open("w",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    print(f"ALL {len(rows)} TOPOLOGY COMPARISON REPORTS PASSED")
    print("Scope: saved graph replay, bounded open-walk enumeration, structural embeddings and chain compatibility. No physical or biological classification.")
    print("Output:",out)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--bundles",nargs="+",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    run(a.bundles,a.out)
