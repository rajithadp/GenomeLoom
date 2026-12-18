"""Read-only invariance and discrimination checks on an existing cycles file.

Generated comparison variants are software fixtures, not independent
reconstructions. No sample files are written or modified.
"""
import argparse
from hashlib import sha256
from pathlib import Path
import math

from genomeloom.amplicons import parse_cycles
from genomeloom.architecture_compare import compare_paths


def transformed(path, origin, *, repeat=1, flip_topology=False):
    """Independently split each raw span, reverse, and rotate cyclic traversal."""
    shift=int(origin=="1-based inclusive")
    fragments=[]
    for f in reversed(path.fragments):
        s=f.segment
        lo,hi=s.start-shift,s.end+1-shift
        if lo<0:
            raise ValueError("Invalid source coordinates for declared origin.")
        orientation="-" if f.orientation=="+" else "+"
        parts=[(lo,hi)]
        if hi-lo>1:
            mid=(lo+hi)//2
            parts=[(lo,mid),(mid,hi)]
            if orientation=="-":
                parts.reverse()
        fragments.extend((s.chrom,a,b,orientation) for a,b in parts)
    fragments*=repeat
    cyclic=path.circular != flip_topology
    if cyclic and len(fragments)>1:
        fragments=fragments[1:]+fragments[:1]
    opposite=1-shift
    text="".join(f"Segment {i} {c} {a+opposite} {b-1+opposite}\n"
                 for i,(c,a,b,_) in enumerate(fragments,1))
    tokens=",".join(f"{i}{s}" for i,(*_,s) in enumerate(fragments,1))
    if not cyclic:
        tokens="0+,"+tokens+",0-"
    text+=f"Cycle=1;Copy_count=1;Segments={tokens}\n"
    return parse_cycles(text,source="Invented transformed variant").paths[0]


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cycles",required=True)
    p.add_argument("--sha256",required=True)
    p.add_argument("--assembly",choices=["GRCh37","GRCh38"],required=True)
    p.add_argument("--origin",choices=["0-based inclusive","1-based inclusive"],required=True)
    p.add_argument("--sample",required=True)
    p.add_argument("--expected-paths",type=int,required=True)
    p.add_argument("--confirm-origin",action="store_true")
    args=p.parse_args()
    if not args.confirm_origin:
        p.error("Confirm the declared source coordinate origin.")
    raw=Path(args.cycles).read_bytes()
    if sha256(raw).hexdigest()!=args.sha256:
        raise SystemExit("Source checksum: FAIL")
    print("Source checksum: PASS")
    paths=parse_cycles(raw.decode("utf-8-sig"),source="Declared AA-compatible").paths
    if args.expected_paths<=0 or len(paths)!=args.expected_paths:
        raise SystemExit("Source path inventory: FAIL")
    print(f"Source path inventory: {len(paths)}/{args.expected_paths} PASS")
    opposite="1-based inclusive" if args.origin=="0-based inclusive" else "0-based inclusive"
    opts=dict(origin_a=args.origin,origin_b=opposite,assembly_a=args.assembly,assembly_b=args.assembly,
              sample_a=args.sample,sample_b=args.sample,confirmed=True)
    counts=dict(invariance=0,repeat_discrimination=0,topology_discrimination=0)
    for path in paths:
        m=compare_paths(path,transformed(path,args.origin),**opts)["metrics"]
        if not (m["exact_normalized_traversal"] and m["junction_multiset_equal"] and
                m["unique_reference_jaccard"]==m["multiplicity_jaccard"]==1 and
                m["A_traversal_bp"]==m["B_traversal_bp"]==path.length_bp):
            raise SystemExit(f"Path {path.id} invariance: FAIL")
        counts["invariance"]+=1
        m=compare_paths(path,transformed(path,args.origin,repeat=2),**opts)["metrics"]
        if not (not m["exact_normalized_traversal"] and m["same_reported_topology"] and
                m["unique_reference_jaccard"]==1 and math.isclose(m["multiplicity_jaccard"],.5) and
                m["B_traversal_bp"]==2*path.length_bp):
            raise SystemExit(f"Path {path.id} repeat discrimination: FAIL")
        counts["repeat_discrimination"]+=1
        m=compare_paths(path,transformed(path,args.origin,flip_topology=True),**opts)["metrics"]
        if m["same_reported_topology"] or m["exact_normalized_traversal"] or m["unique_reference_jaccard"]!=1:
            raise SystemExit(f"Path {path.id} topology discrimination: FAIL")
        counts["topology_discrimination"]+=1
    for label,count in counts.items():
        print(f"{label}: {count}/{len(paths)} PASS")
    print(f"ALL {sum(counts.values())} PATH TRANSFORMATION COMPARISONS PASSED")
    print("Scope: deterministic transformation invariance and discrimination; no independent caller or biological validation.")


if __name__=="__main__":
    main()
