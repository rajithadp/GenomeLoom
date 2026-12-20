import contextlib
import io
import json
import tempfile
import unittest
from hashlib import sha256
from pathlib import Path
from unittest.mock import patch

from validation import validate_decoil_import as validator

from genomeloom.decoil_import import import_decoil, import_decoil_files

BED_HEADER = "#chr\tstart\tend\tcirc_id\tfragment_id\tstrand\tcoverage\testimated_proportions\n"
SUMMARY_HEADER = "circ_id\tchr_origin\tsize(MB)\tlabel\ttopology_idx\ttopology_name\testimated_proportions\n"

# Invented test fixture; not a reconstruction from the published dataset.
BED = (BED_HEADER +
       "chr1\t10\t30\t0\t93.101.105\t-\t02.00\t1.2300\n"
       "chr2\t0\t10\t18\t1\t+\t3\t7\n"
       "chr1\t10\t30\t0\t93.101.105\t-\t02.00\t1.23\n").encode()
SUMMARY = (SUMMARY_HEADER +
           "0\tchr1\t0.000040\t\t3\tcustom\t1.23\n"
           "18\tchr2\t0.000010\tecDNA\t0\tsimple\t7\n"
           "99\tchr3\t0.000010\t\t0\tsimple\t9\n").encode()


class DecoilImportTests(unittest.TestCase):
    def test_inventory_order_repeat_and_raw_fields(self):
        report = import_decoil(BED, summary_raw=SUMMARY)
        self.assertEqual(report["coordinate_origin"], "Unresolved")
        self.assertEqual(report["n_reconstructions"], 2)
        self.assertEqual(report["n_fragment_occurrences"], 3)
        self.assertEqual([x["circ_id"] for x in report["paths"]], ["0", "18"])
        first = report["paths"][0]
        self.assertEqual(first["end_minus_start_bp"], 40)
        self.assertEqual(first["n_fragment_occurrences"], 2)
        self.assertEqual([f["source_line"] for f in first["fragments"]], [2, 4])
        self.assertEqual([f["occurrence"] for f in first["fragments"]], [1, 2])
        self.assertEqual(first["fragments"][0]["raw_fields"]["fragment_id"], "93.101.105")
        self.assertEqual(first["fragments"][0]["raw_fields"]["coverage"], "02.00")
        self.assertEqual(first["fragments"][0]["raw_fields"]["strand"], "-")
        self.assertEqual(first["reported_proportion_values"], ["1.2300", "1.23"])
        self.assertEqual(first["summary_matches"][0]["raw_fields"]["label"], "")
        self.assertEqual(first["summary_size_status"], "Exact_end_minus_start")
        self.assertEqual(first["summary_proportion_status"], "Consistent_numeric_value")
        self.assertEqual(report["summary_only_ids"], ["99"])
        self.assertEqual(report["reconstruction_source"]["raw_file_sha256"], sha256(BED).hexdigest())
        self.assertEqual(json.loads(json.dumps(report, allow_nan=False)), report)
        self.assertNotIn("copy_count", first)

    def test_optional_missing_ambiguous_and_empty(self):
        self.assertEqual(import_decoil(BED)["paths"][0]["summary_status"], "Not_supplied")
        empty_summary = SUMMARY_HEADER.encode()
        self.assertEqual(import_decoil(BED, summary_raw=empty_summary)["paths"][0]["summary_status"],
                         "No_matching_record")
        duplicate = SUMMARY + SUMMARY.splitlines(keepends=True)[1]
        first = import_decoil(BED, summary_raw=duplicate)["paths"][0]
        self.assertEqual(first["summary_status"], "Ambiguous_match")
        self.assertEqual(len(first["summary_matches"]), 2)
        self.assertEqual(first["summary_size_status"], "Not_assessed")
        self.assertEqual(import_decoil(BED_HEADER.encode())["n_reconstructions"], 0)

    def test_conflicts_not_silently_overwritten(self):
        data = BED.replace(b"1.23\n", b"2\n")
        first = import_decoil(data, summary_raw=SUMMARY.replace(b"0.000040", b"0.000041"))["paths"][0]
        self.assertEqual(first["fragment_proportion_status"], "Conflicting_numeric_values")
        self.assertEqual(first["summary_proportion_status"], "Conflicting_numeric_values")
        self.assertEqual(first["summary_size_status"], "Different_end_minus_start")

    def test_unknown_columns_preserved(self):
        lines = BED.decode().splitlines()
        extra = "\n".join(line + "\textra" if i == 0 else line + "\t007"
                           for i, line in enumerate(lines)).encode()
        report = import_decoil(extra)
        self.assertEqual(report["paths"][0]["fragments"][0]["raw_fields"]["extra"], "007")

    def test_bad_rows_rejected(self):
        for bad in (b"", BED.replace(b"#chr", b"chrom"), BED.replace(b"\t10\t30", b"\t30\t10"),
                    BED.replace(b"\t10\t30", b"\t30\t30"), BED.replace(b"\t-\t", b"\t?\t"),
                    BED.replace(b"02.00", b"NaN"), BED.replace(b"02.00", b"-1"),
                    BED.replace(b"1.2300", b"Infinity"), BED + b"bad\n"):
            with self.subTest(bad=bad):
                with self.assertRaises(ValueError):
                    import_decoil(bad)
        with self.assertRaises(ValueError):
            import_decoil(BED, summary_raw=SUMMARY.replace(b"0.000040", b"NaN"))

    def test_independent_replay_with_invented_fixture(self):
        # Exercise the replay algorithm without pretending this is Zenodo data.
        data = BED.replace(b"1.2300", b"1.23")
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / validator.BED_NAME).write_bytes(data)
            (root / validator.SUMMARY_NAME).write_bytes(SUMMARY)
            expected = {name: (len(raw), sha256(raw).hexdigest())
                        for name, raw in [(validator.BED_NAME, data),
                                          (validator.SUMMARY_NAME, SUMMARY)]}
            with patch.object(validator, "EXPECTED", expected), patch.object(
                    validator, "EXPECTED_PATHS", {"0": (40, "1.23"), "18": (10, "7")}), contextlib.redirect_stdout(io.StringIO()):
                validator.run(root, root / "out")
                self.assertEqual(json.loads((root / "out/decoil_import_report.json").read_text())[
                    "n_reconstructions"], 2)
                (root / validator.BED_NAME).write_bytes(data + b"\n")
                with self.assertRaises(ValueError):
                    validator.run(root, root / "bad")

    def test_local_files(self):
        with tempfile.TemporaryDirectory() as tmp:
            bed = Path(tmp) / "reconstruct.ecDNA.filtered.bed"
            summary = Path(tmp) / "summary.txt"
            bed.write_bytes(BED)
            summary.write_bytes(SUMMARY)
            report = import_decoil_files(bed, summary)
            self.assertEqual(report["reconstruction_source"]["file"], bed.name)
            self.assertEqual(report["summary_source"]["raw_file_sha256"], sha256(SUMMARY).hexdigest())
            self.assertEqual(bed.read_bytes(), BED)
            self.assertEqual(summary.read_bytes(), SUMMARY)


if __name__ == "__main__":
    unittest.main()
