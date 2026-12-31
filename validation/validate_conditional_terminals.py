"""Replay conditional terminal hypotheses from saved reports without truth or BAM."""
import argparse
import hashlib
import json
from pathlib import Path

from genomeloom.conditional_terminals import replay_conditional_terminals


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--baseline", required=True, type=Path)
    p.add_argument("--bounded", required=True, type=Path)
    p.add_argument("--out", required=True, type=Path)
    p.add_argument("--confirm", action="store_true")
    a = p.parse_args()
    if a.out.exists():
        raise ValueError("Choose a new output file.")
    baseline_raw, bounded_raw = a.baseline.read_bytes(), a.bounded.read_bytes()
    baseline, bounded = json.loads(baseline_raw), json.loads(bounded_raw)
    if hashlib.sha256(baseline_raw).hexdigest() != bounded["input_coherent_sha256"]:
        raise ValueError("Baseline report byte provenance mismatch.")
    result = replay_conditional_terminals(baseline, bounded, confirmed=a.confirm)
    result["input_baseline_sha256"] = hashlib.sha256(baseline_raw).hexdigest()
    result["input_bounded_sha256"] = hashlib.sha256(bounded_raw).hexdigest()
    a.out.parent.mkdir(parents=True, exist_ok=True)
    with a.out.open("x") as f:
        json.dump(result, f, indent=2, allow_nan=False)
        f.write("\n")
    print("FROZEN SEARCH REPLAY: PASS")
    print("Conditional terminal ports:", json.dumps(result["policy"]["lost_exposure"], indent=2))
    print("Search comparison:", json.dumps(result["comparison"], indent=2))
    print("Saved:", a.out)
    print("CONDITIONAL TERMINAL DEVELOPMENT REPLAY — no truth accessed, no graph change.")


if __name__ == "__main__":
    main()
