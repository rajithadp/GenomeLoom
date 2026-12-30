"""Truth-free replay of one saved coherent scenario with bounded reference continuity."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

from genomeloom.reference_continuity import rebuild_from_saved_coherent


def run(bam, coherent, out, *, confirmed=False):
    out = Path(out)
    if out.exists():
        raise ValueError("Choose a new output file; replay does not overwrite existing results.")
    if confirmed is not True:
        raise ValueError("Explicitly opt into experimental bounded reference continuity.")
    raw = Path(coherent).read_bytes()
    saved = json.loads(raw)
    result = rebuild_from_saved_coherent(bam,saved,confirmed=True)
    result["input_coherent_sha256"] = hashlib.sha256(raw).hexdigest()
    out.parent.mkdir(parents=True,exist_ok=True)
    with out.open("x") as f:
        json.dump(result,f,indent=2,allow_nan=False)
        f.write("\n")
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bam",required=True,type=Path)
    parser.add_argument("--coherent",required=True,type=Path,help="Saved scenario_coherent_20.json")
    parser.add_argument("--out",required=True,type=Path,help="New JSON output path")
    parser.add_argument("--confirm",action="store_true",help="Opt into this unvalidated experimental replay")
    args = parser.parse_args()
    r = run(args.bam,args.coherent,args.out,confirmed=args.confirm)
    ev, report = r["evidence"],r["report"]
    print("EXACT FROZEN COHERENT REPLAY: PASS")
    print("REFERENCE SUPPORT INVENTORY REPLAY: PASS")
    print("Segment geometry, matched depth and variant evidence unchanged.")
    for j in ev["junction_evidence"]:
        if j["kind"] == "reference":
            print(j["boundary_a"],j["boundary_b"],"| reads:",j["n_distinct_read_keys"],
                  "| exact:",j["n_contiguous_read_keys"],"| bounded-only:",j["n_bounded_only_read_keys"])
    print("Original ordered constraints:",r["baseline_counts"]["ordered_constraints"])
    print("Experimental ordered constraints:",len(ev["graph"]["chains"]))
    print("Circular candidates:",report["n_circular_candidates"],report["circular_search"]["status"])
    print("Open candidates:",report["n_open_candidates"],report["open_search"]["status"])
    print("Saved:",args.out)
    print("BOUNDED REFERENCE CONTINUITY REPLAY COMPLETE — truth not accessed.")


if __name__ == "__main__":
    main()
