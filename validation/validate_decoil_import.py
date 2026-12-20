"""Replay the exact Decoil-viz published Zenodo example (record 10679429)."""
from __future__ import annotations

import argparse
import csv
from collections import defaultdict
from decimal import Decimal
from hashlib import sha256
import json
from pathlib import Path

from genomeloom.decoil_import import import_decoil_files

BED_NAME = "reconstruct.ecDNA.filtered.bed"
SUMMARY_NAME = "summary.txt"
EXPECTED = {
    BED_NAME: (744, "972f28d77b19ea8a30cb2675fd3eed8f988a39827e16e14c679c4811e731e8a6"),
    SUMMARY_NAME: (186, "c31d068aedb76dc30fb76186d4784082e04b5b68297f0521d51427f2f4e8d3f1"),
}
EXPECTED_PATHS = {
    "9": (1691816, "239"),
    "18": (3192656, "108"),
}


def require(passed, label):
    print(f"{label}: {'PASS' if passed else 'FAIL'}")
    if not passed:
        raise ValueError(label)


def _records(path):
    # Independent row reader for the small checksum-pinned published TSVs.
    # Preserve the physical line number and every original field.
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        return [dict(source_line=reader.line_num, raw_fields=row) for row in reader]


def run(root, out):
    bed, summary = root / BED_NAME, root / SUMMARY_NAME
    for path in (bed, summary):
        expected_size, expected_digest = EXPECTED[path.name]
        require(path.stat().st_size == expected_size, f"{path.name} exact source size")
        require(sha256(path.read_bytes()).hexdigest() == expected_digest,
                f"{path.name} exact source checksum")

    bed_rows, summary_rows = _records(bed), _records(summary)
    independent = defaultdict(list)
    for record in bed_rows:
        independent[record["raw_fields"]["circ_id"]].append(record)
    by_id = defaultdict(list)
    for record in summary_rows:
        by_id[record["raw_fields"]["circ_id"]].append(record)

    report = import_decoil_files(bed, summary)
    require(report["reconstruction_source"]["rows"] == bed_rows,
            "All original reconstruction records retained")
    require(report["summary_source"]["rows"] == summary_rows,
            "All original summary records retained")
    require(report["n_fragment_occurrences"] == len(bed_rows)
            and report["n_reconstructions"] == len(EXPECTED_PATHS)
            and [path["circ_id"] for path in report["paths"]] == list(independent)
            and set(independent) == set(EXPECTED_PATHS),
            "Circular ID inventory and occurrence counts")
    require(report["coordinate_origin"] == "Unresolved", "Origin not inferred from length")
    require(report["summary_only_ids"] == [x for x in by_id if x not in independent],
            "Summary-only inventory retained")

    for path in report["paths"]:
        circ = path["circ_id"]
        expected_length, expected_prop = EXPECTED_PATHS[circ]
        rows = independent[circ]
        counted = sum(int(r["raw_fields"]["end"]) - int(r["raw_fields"]["start"]) for r in rows)
        require(path["n_fragment_occurrences"] == len(rows)
                and [(f["source_line"], f["raw_fields"]) for f in path["fragments"]]
                    == [(r["source_line"], r["raw_fields"]) for r in rows]
                and [f["occurrence"] for f in path["fragments"]] == list(range(1, len(rows) + 1)),
                f"Reconstruction {circ} exact ordered occurrence replay")
        require(all(f["start"] == int(r["raw_fields"]["start"])
                    and f["end"] == int(r["raw_fields"]["end"])
                    and f["end_minus_start_bp"] == int(r["raw_fields"]["end"]) - int(r["raw_fields"]["start"])
                    for f, r in zip(path["fragments"], rows)),
                f"Reconstruction {circ} exact source coordinates")
        require(path["end_minus_start_bp"] == counted == expected_length,
                f"Reconstruction {circ} end-minus-start length")
        require(len(by_id[circ]) == 1 and path["summary_matches"] == by_id[circ]
                and path["summary_status"] == "Matched",
                f"Reconstruction {circ} exact summary row")
        meta = by_id[circ][0]["raw_fields"]
        require(Decimal(meta["size(MB)"]) * 1000000 == counted
                and path["summary_size_status"] == "Exact_end_minus_start",
                f"Reconstruction {circ} reported size agreement")
        require(meta["estimated_proportions"] == expected_prop
                and {r["raw_fields"]["estimated_proportions"] for r in rows} == {expected_prop}
                and path["reported_proportion_values"] == [expected_prop]
                and path["fragment_proportion_status"] == path["summary_proportion_status"]
                    == "Consistent_numeric_value",
                f"Reconstruction {circ} separate abundance retention")
        print(f"  {circ}: {len(rows)} fragment occurrences, {counted:,} bp, "
              f"reported proportion {expected_prop}")
    require(any(r["raw_fields"]["fragment_id"] == "93.101.105" for r in bed_rows)
            and any(f["raw_fields"]["fragment_id"] == "93.101.105"
                    for p in report["paths"] for f in p["fragments"]),
            "Compound fragment ID retained")
    require(json.loads(json.dumps(report, allow_nan=False)) == report, "JSON roundtrip")
    out.mkdir(parents=True, exist_ok=True)
    (out / "decoil_import_report.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    print(f"Output: {out}")
    print("ALL PUBLISHED DECOIL EXAMPLE IMPORT CHECKS PASSED")
    print("Scope: exact source and ordered record replay, arithmetic and export only; "
          "not established coordinate origin, specimen pairing or biological validity.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    run(args.root, args.out)


if __name__ == "__main__":
    main()
