"""Reconcile the source inventory with self and transformed fixture inventories.

Transformed records deliberately change IDs, coordinate origin, orientation
and segmentation, and include one extra exact record. These are not new
caller reconstructions or independently acquired biological evidence.
"""
import argparse
from dataclasses import replace
from hashlib import sha256
import json
from pathlib import Path

from genomeloom.amplicons import parse_cycles
from genomeloom.architecture_compare import compare_paths
from genomeloom.architecture_reconcile import reconcile_paths, RELATIONSHIPS
from validation.validate_architecture_comparison import transformed


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cycles",required=True)
    parser.add_argument("--sha256",required=True)
    parser.add_argument("--assembly",choices=["GRCh37","GRCh38"],required=True)
    parser.add_argument("--origin",choices=["0-based inclusive","1-based inclusive"],required=True)
    parser.add_argument("--sample",required=True)
    parser.add_argument("--expected-paths",type=int,required=True)
    parser.add_argument("--confirm-origin",action="store_true")
    args=parser.parse_args()
    if not args.confirm_origin:
        parser.error("Confirm the declared source coordinate origin.")
    n=0

    def check(label,condition):
        nonlocal n
        if not condition:
            raise SystemExit(label+": FAIL")
        print(label+": PASS")
        n+=1

    raw=Path(args.cycles).read_bytes()
    check("Source checksum",sha256(raw).hexdigest()==args.sha256)
    paths=parse_cycles(raw.decode("utf-8-sig"),source="Declared AA-compatible").paths
    check("Source path inventory",args.expected_paths>0 and len(paths)==args.expected_paths)
    common=dict(assembly_a=args.assembly,assembly_b=args.assembly,sample_a=args.sample,sample_b=args.sample,
                confirmed=True,origin_a=args.origin)
    opposite="1-based inclusive" if args.origin=="0-based inclusive" else "0-based inclusive"

    def replay(label,a,b,opts):
        result=reconcile_paths(a,b,**opts)
        pairs={(r["A_path_id"],r["B_path_id"]):r for r in result["pairs"]}
        check(label+" complete Cartesian pair inventory",
              set(pairs)=={(x.id,y.id) for x in a for y in b} and len(result["pairs"])==len(pairs))
        ids_a={p.id:p for p in a}
        ids_b={p.id:p for p in b}
        exact=set()
        count=0
        for key,row in pairs.items():
            direct=compare_paths(ids_a[key[0]],ids_b[key[1]],**opts)["metrics"]
            if any(row[k]!=v for k,v in direct.items()):
                raise SystemExit(f"{label} pair {key}: FAIL")
            if direct["exact_normalized_traversal"]:
                exact.add(key)
            count+=1
        check(f"{label} all {count} pairwise metric replays",count==len(a)*len(b))
        grouped={(x,y) for g in result["exact_classes"] for x in g["A_path_ids"] for y in g["B_path_ids"]}
        check(label+" exact pairs and class membership agree",exact==grouped)
        for side,source in (("A",a),("B",b)):
            check(label+f" all input {side} records retained",
                  [p["path_id"] for p in result["paths_"+side]]==sorted(p.id for p in source))
            check(label+f" input {side} candidate lists retained",
                  all(set(r["exact_candidate_ids"])=={y if side=="A" else x for x,y in exact
                      if (x if side=="A" else y)==r["path_id"]} for r in result["paths_"+side]))
        check(label+" exact pair count retained",result["summary"]["pair_relationship_counts"][RELATIONSHIPS[0]]==len(exact))
        check(label+" JSON roundtrip",json.loads(json.dumps(result,allow_nan=False))==result)
        return result,exact

    same,exact=replay("Self",paths,paths,dict(common,origin_b=args.origin))
    check("Every source self-pair present and exact",all((p.id,p.id) in exact for p in paths))
    check("Self exact class records and sets identical",same["summary"]["exact_class_set_equal"] and
          same["summary"]["exact_class_record_multiset_equal"])

    variants=tuple(replace(transformed(p,args.origin),id=1000000+i) for i,p in enumerate(paths,1))
    duplicate=replace(variants[0],id=2000001,copy_count=99.0)
    generated=tuple(reversed(variants))+(duplicate,)
    other,exact2=replay("Transformed",paths,generated,dict(common,origin_b=opposite))
    wanted={(p.id,q.id) for p,q in zip(paths,variants)}
    check("Every transformed counterpart retained",wanted<=exact2)
    check("Duplicate equivalent candidate retained",(paths[0].id,duplicate.id) in exact2)
    g=next(g for g in other["exact_classes"] if duplicate.id in g["B_path_ids"])
    check("Duplicate class is explicitly non-unique",g["status"]=="Non-unique exact class" and g["B_records"]==g["A_records"]+1)
    check("All exact class types retained",other["summary"]["exact_class_set_equal"])
    check("Extra report-record multiplicity distinguished",other["summary"]["exact_class_record_multiset_equal"] is False)
    check("No unmatched reported paths in transformed fixture",not other["summary"]["n_A_paths_without_exact_counterpart"] and
          not other["summary"]["n_B_paths_without_exact_counterpart"])
    print("Self Cartesian pairs:",same["summary"]["n_pairs"])
    print("Transformed Cartesian pairs:",other["summary"]["n_pairs"])
    print("Transformed non-unique exact classes:",other["summary"]["n_nonunique_exact_classes"])
    print(f"ALL {n} RECONCILIATION VALIDATION CHECKS PASSED")
    print("Scope: self-comparison, transformed fixtures and prior pairwise metric replay only; no independent caller or biological validation.")


if __name__=="__main__":
    main()
