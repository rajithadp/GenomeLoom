"""End-to-end synthetic preliminary-table replay with independent set arithmetic."""
import contextlib
import csv
import hashlib
import io
import json
from pathlib import Path
import tempfile
import unittest

from validation.validate_amplicon_matching import run


class ReplayTests(unittest.TestCase):
    def test_replay_and_checksum_failure(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            spans = {"AA": {1: (1, 5), 2: (10, 15)}, "CoRAL": {3: (3, 12), 4: (40, 42)}}
            manifest = []
            for side, records in spans.items():
                dest = root / "inputs" / side
                dest.mkdir(parents=True)
                for i, (start, end) in records.items():
                    name = f"fixture_amplicon{i}_graph.txt"
                    raw = (f"SequenceEdge: example\nsequence\tchr1:{start}-\tchr1:{end-1}+\t1\t2\t999\t3\n").encode()
                    (dest / name).write_bytes(raw)
                    manifest.append(dict(caller=side, extracted_file=f"inputs/{side}/{name}",
                                         bytes=len(raw), sha256=hashlib.sha256(raw).hexdigest()))
            def write(name, rows):
                with (root/name).open("w", newline="") as f:
                    writer = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t")
                    writer.writeheader()
                    writer.writerows(rows)
            write("source_manifest.tsv", manifest)
            prior = []
            for aid, (s, e) in spans["AA"].items():
                a = set(range(s, e))
                for bid, (s, e) in spans["CoRAL"].items():
                    b0, b1 = set(range(s, e)), set(range(s-1, e-1))
                    o = len(a & b0)
                    prior.append(dict(AA_amplicon=aid, CoRAL_amplicon=bid,
                        AA_unique_bp=len(a), CoRAL_unique_bp=len(b0),
                        overlap_origin0_bp=o, overlap_origin1_bp=len(a & b1),
                        AA_coverage_percent=round(100*o/len(a), 4),
                        CoRAL_coverage_percent=round(100*o/len(b0), 4),
                        jaccard_origin0=round(o/len(a | b0), 8),
                        jaccard_origin1=round(len(a & b1)/len(a | b1), 8)))
            write("01_cross_caller_overlap_preliminary.tsv", prior)
            out = root/"out"
            args = dict(sample="Invented", assembly="Synthetic", expected_a=2,
                        expected_b=2, confirmed=True)
            with contextlib.redirect_stdout(io.StringIO()) as log:
                run(root, out, **args)
            self.assertIn("ALL AMPLICON MATCHING REPLAY CHECKS PASSED", log.getvalue())
            for n in (0, 1):
                r = json.loads((out/f"matching_origin{n}.json").read_text())
                self.assertEqual(r["summary"]["n_pairs"], 4)
                self.assertEqual(r["specimen_pairing"], "Unverified specimen pairing")
                self.assertFalse(r["origin_confirmed"])
            # The replay must not accept changed raw input even if it still parses.
            path = root/"inputs/AA/fixture_amplicon1_graph.txt"
            path.write_bytes(path.read_bytes()+b"\n")
            with contextlib.redirect_stdout(io.StringIO()), self.assertRaisesRegex(ValueError, "checksums"):
                run(root, out, **args)


if __name__ == "__main__":
    unittest.main()
