"""Package a non-destructive primary/supplemental candidate inventory."""
import argparse
import json
from pathlib import Path

from genomeloom.supplemental_terminals import replay_supplemental_terminals


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("baseline","bounded","conditional","out"):
        p.add_argument("--"+name,required=True,type=Path)
    p.add_argument("--confirm",action="store_true")
    args = p.parse_args()
    if args.out.exists():
        raise ValueError("Choose a new output file.")
    result = replay_supplemental_terminals(
        args.baseline.read_bytes(),args.bounded.read_bytes(),args.conditional.read_bytes(),
        confirmed=args.confirm)
    args.out.parent.mkdir(parents=True,exist_ok=True)
    with args.out.open("x") as f:
        json.dump(result,f,indent=2,allow_nan=False)
        f.write("\n")
    print("EXACT FROZEN REPORT REPLAY: PASS")
    print("PRIMARY / SUPPLEMENTAL INVENTORY:",json.dumps(result["inventory"],indent=2))
    print("INDEPENDENT OPEN SEARCH ACCOUNTING:",json.dumps(result["open_search_accounting"],indent=2))
    print("Saved:",args.out)
    print("NO GROUND TRUTH ACCESSED — PRIMARY REPORT PRESERVED")


if __name__ == "__main__":
    main()
