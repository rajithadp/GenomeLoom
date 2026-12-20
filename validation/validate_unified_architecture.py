"""Replay caller-native inventories without asserting comparable specimens/origins."""
from __future__ import annotations

import argparse
import csv
from collections import defaultdict
from hashlib import sha256
import json
from pathlib import Path

from genomeloom.amplicons import parse_cycles
from genomeloom.architecture_compare import (
    normalize_path, canonical_path, breakpoint_occurrences,
)
from genomeloom.path_annotations import fragment_positions
from genomeloom.unified_architecture import (
    build_cycles_inventory, build_decoil_inventory, read_source,
    INCLUSIVE_ORIGINS, HALF_OPEN_ORIGINS,
)
from validation.validate_decoil_import import BED_NAME, SUMMARY_NAME, EXPECTED, EXPECTED_PATHS


def require(condition, label):
    if not condition:
        raise ValueError(f"{label}: FAIL")


def _block_tuple(rows):
    return [(x["chrom"], x["start0"], x["end0"], x["orientation"]) for x in rows]


def _span_tuple(spans):
    return [(x.chrom, x.start0, x.end0, x.orientation) for x in spans]


def _junction_map(rows):
    def endpoint(row):
        return row["chrom"], row["boundary0"], row["retained_side"]
    result = {(endpoint(row["A"]), endpoint(row["B"])): row["occurrences"] for row in rows}
    require(len(result) == len(rows), "No duplicate junction keys")
    return result


def validate_cycles(raw, caller, name):
    """Check all caller-native paths against the pre-existing AA comparison engine."""
    text = raw.decode("utf-8-sig")
    old = parse_cycles(text, source=caller, assembly="GRCh38")
    # Independent lexical inventory of the reported Cycle=/Path= labels and IDs.
    # In particular, do not let an omitted Path= record disappear from both
    # the legacy and unified inventories.
    source_records = []
    for line_no, line in enumerate(text.splitlines(), 1):
        line = line.strip()
        if line.startswith(("Cycle=", "Path=")):
            key, _, ident = line.split(";", 1)[0].partition("=")
            source_records.append((line_no, key, int(ident)))
    opts = dict(caller=caller, file_name=name, assembly="GRCh38", sample="COLO320DM")
    unresolved = build_cycles_inventory(raw, **opts)
    require(unresolved["coordinate_declaration"]["status"] == "Unresolved"
            and all(p["geometry"] is None for p in unresolved["paths"]),
            f"{name} unresolved coordinates withheld")
    require(unresolved["source"]["raw_text"].encode("utf-8") == raw
            and unresolved["source"]["raw_file_sha256"] == sha256(raw).hexdigest(),
            f"{name} raw provenance")
    require([p["native_id"] for p in unresolved["paths"]] == [p.id for p in old.paths],
            f"{name} native path IDs and order")
    require([(p["native_metadata"]["source_line"],
              p["native_metadata"]["source_record_type"], p["native_id"])
             for p in unresolved["paths"]] == source_records,
            f"{name} exact independent Cycle/Path record inventory")
    require([(p.source_record_type, p.id) for p in old.paths]
            == [(key, ident) for _, key, ident in source_records],
            f"{name} original parser Cycle/Path labels")
    origin_counts = {}
    for origin in INCLUSIVE_ORIGINS:
        # A zero coordinate cannot be represented under a one-based declaration.
        if origin == INCLUSIVE_ORIGINS[1] and any(
                f.segment.start == 0 for p in old.paths for f in p.fragments):
            origin_counts[origin] = "Invalid zero boundary"
            continue
        model = build_cycles_inventory(raw, **opts, origin=origin,
                                       origin_status="Exploratory assumption")
        for native, path in zip(old.paths, model["paths"]):
            label = f"{name} path {native.id}, {origin}"
            require(path["native_id"] == native.id and path["circular"] == native.circular
                    and path["traversal_length_bp"] == native.length_bp
                    and path["abundance"]["parsed_copy_count"] == native.copy_count
                    and path["native_metadata"]["original_tokens"] == list(native.source_tokens),
                    label + " native path metadata")
            require([(x["native_segment_id"], x["source_start"], x["source_end"],
                      x["chrom"], x["orientation"]) for x in path["native_occurrences"]]
                    == [(f.segment.id, f.segment.start, f.segment.end, f.segment.chrom, f.orientation)
                        for f in native.fragments],
                    label + " native fragment occurrence order")
            expected = fragment_positions(native, origin)
            geom = path["geometry"]
            keys=("chrom", "reference_start0", "reference_end0", "orientation", "path_start0", "path_end0")
            require([tuple(x[k] for k in keys) for x in geom["ordered_occurrences"]]
                    == [tuple(x[k] for k in keys) for x in expected],
                    label + " ordered coordinates")
            normal = normalize_path(native, origin)
            require(_block_tuple(geom["normalized_blocks"]) == _span_tuple(normal),
                    label + " legacy normalized blocks")
            require(_block_tuple(geom["canonical_blocks"]) ==
                    _span_tuple(canonical_path(normal,native.circular)),
                    label + " legacy canonical blocks")
            require(_junction_map(geom["oriented_junctions"]) ==
                    breakpoint_occurrences(normal,native.circular),
                    label + " legacy junction multiset")
        require(json.loads(json.dumps(model, allow_nan=False)) == model, f"{name} JSON roundtrip")
        origin_counts[origin] = len(old.paths)
    return dict(caller=caller, file=name, raw_file_sha256=sha256(raw).hexdigest(),
                n_paths=len(old.paths), n_fragment_occurrences=unresolved["n_fragment_occurrences"],
                origin_replays=origin_counts)


def validate_decoil(root):
    sources = {}
    for name in (BED_NAME,SUMMARY_NAME):
        raw = read_source(root / name)
        require((len(raw),sha256(raw).hexdigest()) == EXPECTED[name], f"{name} pinned provenance")
        sources[name] = raw
    raw, summary = sources[BED_NAME], sources[SUMMARY_NAME]
    opts = dict(file_name=BED_NAME, summary_raw=summary, summary_name=SUMMARY_NAME,
                sample="Zenodo toy example 10679429")
    rows = defaultdict(list)
    for row in csv.DictReader(raw.decode("utf-8-sig").splitlines(), delimiter="\t"):
        rows[row["circ_id"]].append(row)
    unresolved = build_decoil_inventory(raw, **opts)
    require(unresolved["declared_assembly"] is None
            and all(p["geometry"] is None for p in unresolved["paths"]),
            "Toy example assembly and original coordinate origin unresolved")
    require([p["native_id"] for p in unresolved["paths"]] == list(rows)
            and set(rows) == set(EXPECTED_PATHS), "Exact toy circular ID inventory")
    scenarios = [unresolved]
    for origin in HALF_OPEN_ORIGINS:
        model = build_decoil_inventory(raw, **opts, origin=origin,
            origin_status="Exploratory assumption",
            evidence_note="Toy dataset has no reported Decoil version; hypothetical convention only.")
        base = int(origin.startswith("1-based"))
        for path in model["paths"]:
            circ = path["native_id"]
            orig = rows[circ]
            expected_length, estimated_prop = EXPECTED_PATHS[circ]
            require(path["n_fragment_occurrences"] == len(orig)
                and path["traversal_length_bp"] == expected_length
                and path["abundance"]["raw_values"] == [estimated_prop]
                and [x["raw_fields"] for x in path["native_occurrences"]] == orig,
                f"Toy {circ} exact source, occurrence and abundance retention")
            offset = 0
            expected = []
            for row in orig:
                start, end = int(row["start"]) - base, int(row["end"]) - base
                expected.append((row["#chr"],start,end,row["strand"],offset,offset+end-start))
                offset += end-start
            keys=("chrom","reference_start0","reference_end0","orientation","path_start0","path_end0")
            require([tuple(x[k] for k in keys) for x in path["geometry"]["ordered_occurrences"]]
                    == expected and offset == expected_length, f"Toy {circ} independent origin replay")
            require(sum(r["length_bp"] for r in path["geometry"]["normalized_blocks"])
                    == expected_length, f"Toy {circ} normalized length preserved")
            require("parsed_copy_count" not in path["abundance"], "Decoil abundance kept distinct")
        require(json.loads(json.dumps(model,allow_nan=False))==model, "Toy scenario JSON roundtrip")
        scenarios.append(model)
    for a,b in zip(scenarios[1]["paths"],scenarios[2]["paths"]):
        ra,rb=a["geometry"]["ordered_occurrences"],b["geometry"]["ordered_occurrences"]
        require(all(x["reference_start0"]-1==y["reference_start0"]
                    and x["reference_end0"]-1==y["reference_end0"]
                    and x["path_start0"]==y["path_start0"] and x["path_end0"]==y["path_end0"]
                    for x,y in zip(ra,rb)), "One-base origin sensitivity preserved")
    return scenarios


def run(cross_root, decoil_root, out, *, expected_aa=7, expected_coral=6):
    with (cross_root/"source_manifest.tsv").open(newline="") as handle:
        rows=list(csv.DictReader(handle, delimiter="\t"))
    inventory=[]
    for side,caller,expected in (("AA","AmpliconArchitect",expected_aa),
                                 ("CoRAL","CoRAL",expected_coral)):
        paths=sorted((cross_root/"inputs"/side).glob("*_cycles.txt"))
        manifest_rows=[r for r in rows if r["caller"]==side
                       and r["extracted_file"].endswith("_cycles.txt")]
        manifest={r["extracted_file"]:r for r in manifest_rows}
        require(len(paths)==expected and len(manifest)==len(manifest_rows)==expected
                and set(manifest)=={str(p.relative_to(cross_root)) for p in paths},
                f"{caller} complete source inventory")
        records=[]
        for path in paths:
            raw=read_source(path)
            row=manifest[str(path.relative_to(cross_root))]
            require(len(raw)==int(row["bytes"]) and sha256(raw).hexdigest()==row["sha256"],
                    f"{caller} {path.name} manifest provenance")
            records.append(validate_cycles(raw, caller, path.name))
        inventory.extend(records)
        print(f"{caller}: {len(records)} cycle files, "
              f"{sum(x['n_paths'] for x in records)} reported paths, "
              f"{sum(x['n_fragment_occurrences'] for x in records)} fragment occurrences — PASS")
    scenarios=validate_decoil(decoil_root)
    print(f"Decoil: {scenarios[0]['n_paths']} reconstructions, "
          f"{scenarios[0]['n_fragment_occurrences']} fragment occurrences, "
          "unresolved plus two exploratory origin snapshots — PASS")
    print("Exact legacy geometry and native abundance preservation — PASS")
    print("Coordinate declaration sensitivity and JSON roundtrip — PASS")
    out.mkdir(parents=True,exist_ok=True)
    (out/"cycles_inventory_replay.json").write_text(json.dumps(inventory,indent=2,allow_nan=False)+"\n")
    (out/"decoil_origin_snapshots.json").write_text(json.dumps(scenarios,indent=2,allow_nan=False)+"\n")
    print(f"Output: {out}")
    print("ALL UNIFIED ARCHITECTURE MODEL REPLAY CHECKS PASSED")
    print("Scope: source retention and declared-coordinate geometry replay only. "
          "No independent caller pairing, coordinate-origin verification or biological validation.")


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--cross-caller-root",type=Path,required=True)
    ap.add_argument("--decoil-root",type=Path,required=True)
    ap.add_argument("--out",type=Path,required=True)
    args=ap.parse_args()
    run(args.cross_caller_root,args.decoil_root,args.out)
