"""Invented fixtures exercise format adaptation, not caller accuracy."""
import contextlib
import csv
import io
import json
import tempfile
import unittest
from hashlib import sha256
from pathlib import Path
from unittest.mock import patch

from validation import validate_unified_architecture as validator

from genomeloom.amplicons import parse_cycles
from genomeloom.architecture_compare import normalize_path, canonical_path, breakpoint_occurrences
from genomeloom.unified_architecture import build_cycles_inventory, build_decoil_inventory

AA = (b"Interval 1 chr1 11 20\nSegment 1 chr1 11 20\n"
      b"Segment 2 chr2 31 35\n"
      b"Cycle=4;Copy_count=03.500;Segments=1+,2-,1+;Test=raw\n")
BED_HEADER = "#chr\tstart\tend\tcirc_id\tfragment_id\tstrand\tcoverage\testimated_proportions\n"
# Same cyclic geometry as AA, different start and direction, one split interval,
# same genomic fragment traversed twice, compound fragment identifier.
BED = (BED_HEADER +
       "chr1\t10\t15\t0\t93.101\t-\t02.00\t109\n"
       "chr1\t10\t20\t0\trepeat\t-\t5\t109\n"
       "chr2\t30\t35\t0\t7\t+\t6\t109\n"
       "chr1\t15\t20\t0\t93.105\t-\t2\t109\n").encode()
SUMMARY = (b"circ_id\tchr_origin\tsize(MB)\tlabel\ttopology_idx\ttopology_name\testimated_proportions\n"
           b"0\tchr1\t0.000025\tecDNA\t4\tmulti_chr\t109\n")


def aa(**kw):
    return build_cycles_inventory(AA, caller="AmpliconArchitect", **kw)


def dec(**kw):
    return build_decoil_inventory(BED, summary_raw=SUMMARY, **kw)


class UnifiedArchitectureTests(unittest.TestCase):
    def test_unresolved_is_not_normalized(self):
        for result in (aa(), dec()):
            self.assertIsNone(result["declared_sample"])
            self.assertIsNone(result["declared_assembly"])
            self.assertEqual(result["coordinate_declaration"]["status"], "Unresolved")
            self.assertIsNone(result["coordinate_declaration"]["normalized_convention"])
            self.assertIsNone(result["paths"][0]["geometry"])
            self.assertEqual(result["paths"][0]["traversal_length_bp"], 25)
            self.assertEqual(json.loads(json.dumps(result, allow_nan=False)), result)

    def test_cross_format_geometry_and_native_abundance(self):
        a = aa(origin="1-based inclusive", origin_status="Exploratory assumption")
        b = dec(origin="0-based half-open", origin_status="Exploratory assumption")
        pa, pb = a["paths"][0], b["paths"][0]
        self.assertEqual(pa["geometry"]["canonical_blocks"], pb["geometry"]["canonical_blocks"])
        self.assertEqual(pa["geometry"]["oriented_junctions"], pb["geometry"]["oriented_junctions"])
        self.assertEqual(pa["native_id"], 4)
        self.assertEqual(pb["native_id"], "0")
        self.assertEqual(pa["n_fragment_occurrences"], 3)
        self.assertEqual(pb["n_fragment_occurrences"], 4)
        self.assertEqual(pa["abundance"]["raw_values"], ["03.500"])
        self.assertEqual(pb["abundance"]["raw_values"], ["109"])
        self.assertEqual(pb["abundance"]["fragment_coverage_raw"][0], "02.00")
        self.assertNotIn("parsed_copy_count", pb["abundance"])
        self.assertEqual(pb["native_occurrences"][0]["fragment_id"], "93.101")
        self.assertEqual(b["source"]["reconstruction_source"]["raw_file_sha256"], sha256(BED).hexdigest())
        self.assertEqual(a["source"]["raw_file_sha256"], sha256(AA).hexdigest())
        self.assertEqual(a["source"]["raw_text"].encode(), AA)
        self.assertEqual(pb["native_metadata"]["summary_matches"][0]["raw_fields"]["label"], "ecDNA")
        self.assertEqual([x["path_end0"] for x in pb["geometry"]["ordered_occurrences"]], [5,15,20,25])

    def test_legacy_geometry_replay_for_both_callers_and_origins(self):
        original = parse_cycles(AA.decode()).paths[0]
        for caller in ("AmpliconArchitect", "CoRAL"):
            for origin in ("0-based inclusive", "1-based inclusive"):
                with self.subTest(caller=caller, origin=origin):
                    result = build_cycles_inventory(AA, caller=caller, origin=origin,
                                                    origin_status="Exploratory assumption")
                    path = result["paths"][0]
                    spans = normalize_path(original, origin)
                    self.assertEqual([(x["chrom"],x["start0"],x["end0"],x["orientation"])
                                      for x in path["geometry"]["normalized_blocks"]],
                                     [(x.chrom,x.start0,x.end0,x.orientation) for x in spans])
                    self.assertEqual(len(path["geometry"]["canonical_blocks"]),
                                     len(canonical_path(spans, True)))
                    self.assertEqual(sum(r["occurrences"] for r in path["geometry"]["oriented_junctions"]),
                                     sum(breakpoint_occurrences(spans, True).values()))

    def test_alternate_decoil_origin_is_not_equivalent_absolute_geometry(self):
        a, b = [dec(origin=origin, origin_status="Exploratory assumption")["paths"][0]
                for origin in ("0-based half-open", "1-based half-open")]
        self.assertEqual(a["traversal_length_bp"], b["traversal_length_bp"])
        for x,y in zip(a["geometry"]["ordered_occurrences"],b["geometry"]["ordered_occurrences"]):
            self.assertEqual(x["reference_start0"]-1,y["reference_start0"])
            self.assertEqual(x["reference_end0"]-1,y["reference_end0"])
            self.assertEqual(x["path_end0"],y["path_end0"])

    def test_explicit_coordinate_and_assembly_gates(self):
        for opts in (dict(origin="0-based inclusive"),
                     dict(origin="0-based inclusive",origin_status="User-attested origin"),
                     dict(origin_status="Exploratory assumption"),
                     dict(origin="0-based half-open",origin_status="Exploratory assumption"),
                     dict(assembly="hg19")):
            with self.subTest(opts=opts), self.assertRaises(ValueError):
                aa(**opts)
        with self.assertRaises(ValueError):
            dec(origin="1-based inclusive",origin_status="Exploratory assumption")
        confirmed=aa(origin="1-based inclusive",origin_status="User-attested origin",
                     evidence_note="Invented fixture coordinates defined by test")
        self.assertEqual(confirmed["coordinate_declaration"]["status"],"User-attested origin")

    def test_single_base_linear_and_pathless(self):
        result = build_cycles_inventory(b"Segment 1 chr1 1 1\nCycle=1;Copy_count=2;Segments=0+,1-,0-\n",
            caller="CoRAL", origin="1-based inclusive", origin_status="Exploratory assumption")
        path = result["paths"][0]
        self.assertFalse(path["circular"])
        self.assertEqual(path["traversal_length_bp"], 1)
        self.assertEqual(path["geometry"]["oriented_junctions"], [])
        self.assertEqual(path["geometry"]["ordered_occurrences"][0]["reference_start0"], 0)
        empty=build_cycles_inventory(b"Interval 1 chr1 4 5\n",caller="AmpliconArchitect")
        self.assertEqual(empty["n_paths"],0)
        self.assertEqual(build_decoil_inventory(BED_HEADER.encode())["n_paths"],0)

    def test_validation_script_with_invented_inputs(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            cross, decoil = root/"cross", root/"decoil"
            decoil.mkdir()
            rows=[]
            for caller in ("AA","CoRAL"):
                path = cross/"inputs"/caller/"invented_cycles.txt"
                path.parent.mkdir(parents=True)
                path.write_bytes(AA)
                rows.append(dict(caller=caller, extracted_file=str(path.relative_to(cross)),
                                 bytes=len(AA), sha256=sha256(AA).hexdigest()))
            with (cross/"source_manifest.tsv").open("w",newline="") as handle:
                writer=csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
                writer.writeheader()
                writer.writerows(rows)
            (decoil/validator.BED_NAME).write_bytes(BED)
            (decoil/validator.SUMMARY_NAME).write_bytes(SUMMARY)
            expected={name:(len(raw),sha256(raw).hexdigest()) for name,raw in
                      ((validator.BED_NAME,BED),(validator.SUMMARY_NAME,SUMMARY))}
            with patch.object(validator,"EXPECTED",expected), patch.object(
                    validator,"EXPECTED_PATHS",{"0":(25,"109")}), contextlib.redirect_stdout(io.StringIO()):
                validator.run(cross,decoil,root/"out",expected_aa=1,expected_coral=1)
            snapshots=json.loads((root/"out/decoil_origin_snapshots.json").read_text())
            self.assertEqual(len(snapshots),3)
            self.assertIsNone(snapshots[0]["paths"][0]["geometry"])
            self.assertEqual(len(json.loads((root/"out/cycles_inventory_replay.json").read_text())),2)

    def test_zero_boundary_invalid_under_one_based_declaration(self):
        with self.assertRaises(ValueError):
            build_decoil_inventory((BED_HEADER+"chr1\t0\t5\t0\ta\t+\t1\t1\n").encode(),
                origin="1-based half-open",origin_status="Exploratory assumption")


if __name__ == "__main__":
    unittest.main()
