import csv
import io
import json
import tempfile
import unittest
from hashlib import sha256
from pathlib import Path
from copy import deepcopy

from genomeloom.amplicon_matching import PROVENANCE
from genomeloom.native_workspace_data import (
    DEMO_BED, DEMO_SUMMARY, DEMO_CYCLES, demo_inventory, load_native_files,
    path_rows, path_inventory_table, path_tsv, source_details, compare_native_paths,
)
from genomeloom.unified_architecture import build_decoil_inventory, build_cycles_inventory


class NativeWorkspaceTests(unittest.TestCase):
    def setUp(self):
        self.a = demo_inventory("Decoil")
        self.b = demo_inventory("AmpliconArchitect")

    def compare(self, a=None, b=None, **opts):
        kwargs = dict(record_a="0", record_b="4", specimen_pairing=PROVENANCE[0],
                      confirmed=True, proximity_bp=1)
        kwargs.update(opts)
        return compare_native_paths(a or self.a, b or self.b, **kwargs)

    def test_native_unresolved_and_offsets(self):
        a = build_decoil_inventory(DEMO_BED, summary_raw=DEMO_SUMMARY)
        rows = path_rows(a, "0")
        self.assertEqual([x["fragment_id"] for x in rows], ["93.101", "repeat", "7", "93.105"])
        self.assertEqual([x["strand"] for x in rows], ["-", "-", "+", "-"])
        self.assertEqual([x["path_start0"] for x in rows], [0, 500, 1500, 2000])
        self.assertEqual([x["path_end0"] for x in rows], [500, 1500, 2000, 2500])
        self.assertEqual(rows[0]["reported_fragment_coverage"], "02.00")
        self.assertEqual(rows[0]["reported_estimated_proportion"], "109")
        self.assertTrue(all("reference_start0" not in x for x in rows))
        self.assertEqual(path_inventory_table(a)[1]["traversal_bp"], 1000)
        self.assertEqual(path_inventory_table(a)[0]["summary_status"], "Matched")
        self.assertIsNone(a["paths"][0]["geometry"])
        self.assertEqual(list(csv.DictReader(io.StringIO(path_tsv(a, "0")), delimiter="\t")),
                         [{k: str(v) for k,v in row.items()} for row in rows])
        self.assertEqual(json.loads(json.dumps(a, allow_nan=False)), a)

    def test_native_equivalence_repeat_and_raw_abundance(self):
        for caller in ("AmpliconArchitect", "CoRAL"):
            with self.subTest(caller=caller):
                r = self.compare(b=demo_inventory(caller))
                m = r["metrics"]
                self.assertTrue(m["exact_normalized_traversal"])
                self.assertEqual(m["shared_unique_reference_bp"], 1500)
                self.assertEqual(m["shared_multiplicity_bp"], 2500)
                self.assertEqual(m["shared_junction_occurrences"], 3)
                self.assertEqual(m["shared_unique_junctions"], 3)
                self.assertEqual(r["query_plan"]["proximity"]["summary"]["exact_oriented_pairs"], 3)
                self.assertEqual(r["path_A"]["abundance"]["raw_values"], ["109"])
                self.assertNotIn("parsed_copy_count", r["path_A"]["abundance"])
                self.assertEqual(r["path_B"]["abundance"]["raw_values"], ["03.500"])
                self.assertEqual(r["BAM_assessment"], "Not_requested")
                self.assertEqual(json.loads(json.dumps(r, allow_nan=False)), r)

    def test_different_path_and_shifted_origin(self):
        r = self.compare(record_a="18")
        self.assertFalse(r["metrics"]["exact_normalized_traversal"])
        shift = build_decoil_inventory(DEMO_BED, summary_raw=DEMO_SUMMARY,
            assembly="Synthetic", sample="Invented", origin="1-based half-open",
            origin_status="Exploratory assumption")
        self.assertEqual([x["length_bp"] for x in path_rows(shift, "0")],
                         [x["length_bp"] for x in path_rows(self.a, "0")])
        r = self.compare(a=shift)
        self.assertFalse(r["metrics"]["exact_normalized_traversal"])
        self.assertEqual(r["query_plan"]["proximity"]["summary"]["exact_oriented_pairs"], 0)
        self.assertEqual(r["query_plan"]["proximity"]["summary"]["near_oriented_pairs"], 3)
        self.assertTrue(r["exploratory"])

    def test_comparison_gates(self):
        for key,value in (("confirmed", False), ("specimen_pairing", "Assumed"),
                          ("record_a", "missing"), ("proximity_bp", -1)):
            with self.subTest(key=key):
                with self.assertRaises(ValueError):
                    self.compare(**{key:value})
        for b in (build_cycles_inventory(DEMO_CYCLES,caller="AmpliconArchitect"),
                  dict(self.b,declared_assembly="GRCh38"),
                  dict(self.b,declared_sample=None)):
            with self.assertRaises(ValueError):
                self.compare(b=b)
        with self.assertRaises(ValueError):
            self.compare(b=dict(self.b,declared_sample="Other"),specimen_pairing=PROVENANCE[1])
        with self.assertRaises(ValueError):
            self.compare(b=self.a,record_b="0")
        self.assertTrue(self.compare(b=dict(self.b,declared_sample="Other"))["exploratory"])

    def test_empty_native_and_one_base_linear(self):
        empty = build_decoil_inventory(DEMO_BED.splitlines(keepends=True)[0], summary_raw=DEMO_SUMMARY)
        self.assertEqual(path_inventory_table(empty), [])
        self.assertEqual(empty["source"]["summary_only_ids"], ["0", "18"])
        for caller in ("AmpliconArchitect","CoRAL"):
            a = build_cycles_inventory(b"Segment 1 chr8 100 100\nCycle=1;Copy_count=2;Segments=0+,1+,0-\n",
                                       caller=caller)
            self.assertFalse(a["paths"][0]["circular"])
            self.assertEqual(path_rows(a,"1")[0]["length_bp"],1)

    def test_file_provenance_and_invalid_input(self):
        with tempfile.TemporaryDirectory() as tmp:
            bed,summary = Path(tmp)/"source.bed",Path(tmp)/"summary.txt"
            bed.write_bytes(DEMO_BED)
            summary.write_bytes(DEMO_SUMMARY)
            a = load_native_files(bed,caller="Decoil",summary_path=summary)
            self.assertEqual(source_details(a)["raw_file_sha256"],sha256(DEMO_BED).hexdigest())
            self.assertEqual(source_details(a)["summary_source"]["raw_file_sha256"],
                             sha256(DEMO_SUMMARY).hexdigest())
            with self.assertRaises(ValueError):
                load_native_files(bed,caller="Decoil",summary_path=summary.with_suffix(".missing"))
            bed.write_bytes(b"malformed")
            with self.assertRaises(ValueError):
                load_native_files(bed,caller="Decoil")

    def test_normalized_lineage_not_silently_modified(self):
        modified = deepcopy(self.a)
        modified["paths"][0]["geometry"]["ordered_occurrences"][0]["path_end0"] += 1
        with self.assertRaises(ValueError):
            path_rows(modified,"0")


if __name__ == "__main__":
    unittest.main()
