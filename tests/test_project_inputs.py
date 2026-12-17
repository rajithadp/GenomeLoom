"""Filesystem discovery and project selection without UI dependencies."""
from hashlib import sha256
from pathlib import Path
import tempfile
import unittest

from genomeloom.project_inputs import scan_project, profile_candidates, activate_project, check_project_profile
from genomeloom.integrated_report import build_amplicon_report, build_report_bundle

SAMPLE = "Fixture_hg19"
AMP = "amplicon3"
PREFIX = SAMPLE + "_" + AMP
CYCLES = "Segment 1 chr8 100 149\nCycle=1;Copy_count=3;Segments=1+\n"
GRAPH = """SequenceEdge: StartPosition, EndPosition, PredictedCopyCount, AverageCoverage, Size, NumberReadsMapped
sequence\tchr8:100-\tchr8:149+\t8\t32\t49\t80
BreakpointEdge: StartPosition->EndPosition, PredictedCopyCount, NumberOfReadPairs, HomologySizeIfAvailable(<0ForInsertions), Homology/InsertionSequence
discordant\tchr8:149+->chr8:100-\t8\t18\t0\t
"""
HEADER = "sample_name\tamplicon_number\tamplicon_decomposition_class\tecDNA+\tBFB+\n"
ROW = SAMPLE + "\t" + AMP + "\tCyclic\tPositive\tNone detected\n"


class ProjectTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.pair("inputs")
        self.profile = self.write("run/test_amplicon_classification_profiles.tsv", HEADER + ROW)
        self.write(f"run/test_classification_bed_files/{PREFIX}_ecDNA_1_intervals.bed",
                   "chr8\t110\t125\n")

    def write(self, name, text):
        p = self.root / name
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(text, encoding="utf-8")
        return p

    def pair(self, folder):
        self.write(f"{folder}/{PREFIX}_cycles.txt", CYCLES)
        self.write(f"{folder}/{PREFIX}_graph.txt", GRAPH)

    def activate(self, **kw):
        opts = dict(pair_id=f"inputs/{PREFIX}", assembly="GRCh37", origin="0-based inclusive",
                    confirmed=True, profile_id=self.profile.relative_to(self.root).as_posix(),
                    classifier_confirmed=True, classifier_version="2.0.1")
        opts.update(kw)
        return activate_project(scan_project(self.root), **opts)

    def test_duplicates_incomplete_and_exact_matches(self):
        self.pair("run/files")
        self.write("unpaired/" + PREFIX + "_graph.txt", GRAPH)
        self.write("elsewhere/" + PREFIX + "_cycles.txt", CYCLES)
        dup = self.write("duplicate/test_amplicon_classification_profiles.tsv", HEADER + ROW + ROW)
        self.write("wrong/test_amplicon_classification_profiles.tsv",
                   HEADER + ROW.replace(SAMPLE, SAMPLE.lower()))
        self.write("wrong_amp/test_amplicon_classification_profiles.tsv",
                   HEADER + ROW.replace(AMP, "amplicon03"))
        (self.root/"link").symlink_to(self.root/"inputs", target_is_directory=True)
        self.pair(".hidden")
        scan = scan_project(self.root)
        self.assertEqual([p["id"] for p in scan["pairs"]],
                         [f"inputs/{PREFIX}", f"run/files/{PREFIX}"])
        self.assertEqual(len(scan["unmatched"]), 2)
        candidates = profile_candidates(scan, scan["pairs"][0])
        self.assertEqual({p["id"]:p["n_matches"] for p in candidates},
                         {self.profile.relative_to(self.root).as_posix():1,
                          dup.relative_to(self.root).as_posix():2})
        with self.assertRaisesRegex(ValueError, "unique exact"):
            self.activate(profile_id=dup.relative_to(self.root).as_posix())

    def test_explicit_attestations_and_no_profile(self):
        for args in (dict(confirmed=False), dict(assembly="Unspecified"),
                     dict(origin="guess"), dict(pair_id="missing"), dict(classifier_confirmed=False)):
            with self.subTest(args=args), self.assertRaises(ValueError):
                self.activate(**args)
        project = self.activate(profile_id=None, classifier_confirmed=False, origin=None)
        self.assertIsNone(project["profile_path"])
        self.assertIsNone(project["origin"])

    def test_snapshot_and_real_report_equivalence(self):
        project = self.activate()
        self.assertEqual(project["sample"], SAMPLE)
        self.assertEqual(project["amplicon"], AMP)
        self.assertEqual(project["cycles_text"], CYCLES)
        self.assertEqual(project["graph_sha256"], sha256(GRAPH.encode()).hexdigest())
        self.assertEqual(project["profile_sha256"], sha256(self.profile.read_bytes()).hexdigest())
        # The optional report path uses the same previously validated API.
        p = project
        shared = build_amplicon_report(p["cycles_text"], p["graph_text"],
                    cycles_file=p["cycles_name"], graph_file=p["graph_name"],
                    sample=p["sample"], assembly=p["assembly"], path_id=1, origin=p["origin"],
                    classifier_file=str(check_project_profile(p)), classifier_amplicon=p["amplicon"],
                    classifier_assembly=p["assembly"], classifier_version=p["classifier_version"],
                    classifier_confirmed=True, include_classifier_features=True)
        manual = build_amplicon_report(CYCLES, GRAPH, cycles_file=PREFIX+"_cycles.txt",
                    graph_file=PREFIX+"_graph.txt", sample=SAMPLE, assembly="GRCh37", path_id=1,
                    origin="0-based inclusive", classifier_file=str(self.profile), classifier_amplicon=AMP,
                    classifier_assembly="GRCh37", classifier_version="2.0.1", classifier_confirmed=True,
                    include_classifier_features=True)
        self.assertEqual(shared, manual)
        self.assertTrue(build_report_bundle(shared))
        self.write(f"inputs/{PREFIX}_cycles.txt", CYCLES.replace("Copy_count=3", "Copy_count=4"))
        self.assertEqual(project["cycles_text"], CYCLES)
        self.assertNotEqual(project["id"], self.activate()["id"])

    def test_changed_profile_and_invalid_pair(self):
        old = scan_project(self.root)
        project = self.activate()
        self.profile.write_text(HEADER + ROW.replace("Positive", "None detected"))
        with self.assertRaisesRegex(ValueError, "changed"):
            check_project_profile(project)
        with self.assertRaisesRegex(ValueError, "changed"):
            activate_project(old, pair_id=f"inputs/{PREFIX}", assembly="GRCh37", confirmed=True,
                             profile_id=self.profile.relative_to(self.root).as_posix(), classifier_confirmed=True)
        self.write(f"inputs/{PREFIX}_graph.txt", "invalid graph contents\n")
        with self.assertRaises(ValueError):
            self.activate()

    def test_limits_and_malformed_profiles(self):
        self.write("run/invalid_amplicon_classification_profiles.tsv", "missing columns\n")
        scan = scan_project(self.root)
        self.assertTrue(any(p["error"] for p in scan["profiles"]))
        self.assertEqual(len(profile_candidates(scan,scan["pairs"][0])),1)
        for limits in (dict(max_entries=0),dict(max_depth=0),dict(max_profiles=0),
                       dict(max_profile_bytes=1)):
            with self.subTest(limits=limits):
                self.assertTrue(scan_project(self.root, **limits)["warnings"])
        with self.assertRaises(ValueError):
            scan_project("")


if __name__ == "__main__":
    unittest.main()
