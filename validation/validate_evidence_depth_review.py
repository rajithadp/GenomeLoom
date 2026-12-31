"""Replay verified reports and write a separate tie-aware evidence review."""
import argparse
import json
from pathlib import Path

from genomeloom.evidence_depth_review import replay_evidence_depth_review


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("baseline", "bounded", "conditional", "out"):
        p.add_argument("--"+name, required=True, type=Path)
    p.add_argument("--confirm", action="store_true")
    args = p.parse_args()
    if args.out.exists():
        raise ValueError("Choose a new output file.")
    review = replay_evidence_depth_review(args.baseline.read_bytes(), args.bounded.read_bytes(),
                                          args.conditional.read_bytes(), confirmed=args.confirm)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("x") as f:
        json.dump(review, f, indent=2, allow_nan=False)
        f.write("\n")
    print("EXACT FROZEN SEARCH REPLAY: PASS")
    for topology, result in review["review"].items():
        print(topology, "candidates:", result["n_candidates"], "evidence groups:", len(result["evidence_groups"]))
        for policy, r in result["policies"].items():
            print(" ", policy, r["status"], "groups:", len(r["groups"]))
    print("Saved:", args.out)
    print("NO CANDIDATES REMOVED — NO TRUTH ACCESSED — NO SOURCE RANKINGS CHANGED")


if __name__ == "__main__":
    main()
