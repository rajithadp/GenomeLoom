"""Integration tests requiring only stdlib and the existing computational core."""
import csv
from hashlib import sha256
import io
import json
from pathlib import Path
import shutil
import unittest
from unittest.mock import patch
import zipfile

from genomeloom.integrated_report import build_amplicon_report, build_report_bundle, report_tables
from genomeloom.classifier_feature_report import build_feature_section
from genomeloom.classifier_features import load_feature_run
from genomeloom.amplicons import parse_cycles
import test_classifier_features as fixture

CYCLES = "Segment 1 chr8 100 149\nCycle=1;Copy_count=3;Segments=1+,1+\n"
GRAPH = """SequenceEdge: StartPosition, EndPosition, PredictedCopyCount, AverageCoverage, Size, NumberReadsMapped
sequence\tchr8:100-\tchr8:149+\t8\t32\t49\t80
BreakpointEdge: StartPosition->EndPosition, PredictedCopyCount, NumberOfReadPairs, HomologySizeIfAvailable(<0ForInsertions), Homology/InsertionSequence
discordant\tchr8:149+->chr8:100-\t8\t18\t0\t
"""


class FeatureReportTests(unittest.TestCase):
    def setUp(self):
        self.fixture = fixture.ClassifierFeatureTests()
        self.fixture.setUp()
        self.addCleanup(self.fixture.doCleanups)

    def build(self, **kw):
        opts = dict(cycles_text=CYCLES, graph_text=GRAPH, cycles_file="fixture_cycles.txt",
                    graph_file="fixture_graph.txt", assembly="GRCh37", path_id=1,
                    origin="0-based inclusive", sample=fixture.SAMPLE,
                    classifier_file=self.fixture.profile, classifier_amplicon=fixture.AMP,
                    classifier_assembly="GRCh37", classifier_version="invented",
                    classifier_confirmed=True, include_classifier_features=True)
        opts.update(kw)
        return build_amplicon_report(**opts)

    def test_feature_evidence_and_existing_report_preserved(self):
        base = self.build(include_classifier_features=False)
        r = self.build()
        self.assertEqual(base["schema_version"],2)
        self.assertEqual(r["schema_version"],3)
        self.assertNotIn("classifier_features",base)
        self.assertEqual({k:v for k,v in base.items() if k!="schema_version"},
                         {k:v for k,v in r.items() if k not in {"schema_version","classifier_features"}})
        section = r["classifier_features"]
        self.assertEqual(section["status"],"Imported")
        f,u=section["selected_path_overlaps"]
        self.assertEqual(f["status"],"Assessed")
        self.assertEqual(f["projection"]["unique_reference_overlap_bp"],35)
        self.assertEqual(f["projection"]["path_occurrence_overlap_bp"],70)
        self.assertEqual(u["projection"]["unique_reference_overlap_bp"],0)
        self.assertEqual(section["feature_run"]["profile"]["raw_file_sha256"],
                         r["classifier"]["raw_file_sha256"])

    def test_json_tsv_and_html_preserve_all_feature_rows(self):
        r=self.build()
        tables=report_tables(r)
        with zipfile.ZipFile(io.BytesIO(build_report_bundle(r))) as z:
            self.assertEqual(json.loads(z.read("amplicon_evidence_report.json")),r)
            for name in ("classifier_feature_assessment","classifier_feature_inventory",
                         "classifier_feature_intervals","classifier_feature_metadata_sources",
                         "classifier_feature_metadata","classifier_feature_path_summary",
                         "classifier_feature_path_pieces"):
                reader=csv.DictReader(io.StringIO(z.read("tables/"+name+".tsv").decode()),delimiter="\t")
                rows=list(reader)
                self.assertEqual(len(rows),len(tables[name]))
                for actual, expected in zip(rows,tables[name]):
                    for k,v in expected.items():
                        if isinstance(v,(dict,list)):
                            self.assertEqual(json.loads(actual[k]),v)
                        elif v is None:
                            self.assertEqual(actual[k],"")
                        else:
                            self.assertEqual(actual[k],str(v))
            self.assertIn("Classifier feature overlap",z.read("amplicon_evidence_report.html").decode())
            self.assertIn("Classifier-reported feature metadata",z.read("amplicon_evidence_report.html").decode())

    def test_origin_optional_and_no_fabricated_zero(self):
        r=self.build(origin=None)
        section=r["classifier_features"]
        self.assertEqual(section["status"],"Imported")
        self.assertTrue(all(x["status"]=="Origin_not_declared" and x["projection"] is None
                            for x in section["selected_path_overlaps"]))
        self.assertTrue(all(x["unique_reference_overlap_bp"] is None
                            for x in report_tables(r)["classifier_feature_path_summary"]))

    def test_pathless_report_inventory_only(self):
        r=self.build(cycles_text="Interval 1 chr8 100 149\n",path_id=None)
        self.assertIsNone(r["selected_path"])
        self.assertEqual(r["classifier_features"]["status"],"Imported")
        self.assertTrue(all(x["status"]=="No_reported_paths"
                            for x in r["classifier_features"]["selected_path_overlaps"]))

    def test_optional_failure_unmatched_and_unavailable_prefix(self):
        for opts in (dict(classifier_file=None),dict(classifier_amplicon="amplicon99")):
            with self.subTest(opts=opts):
                r=self.build(**opts)
                self.assertEqual(r["classifier_features"]["status"],"Not_assessed")
                self.assertIsNone(r["classifier_features"]["feature_run"])
                self.assertIsNotNone(r["selected_path"])
        renamed=self.fixture.root/"renamed.tsv"
        shutil.copyfile(self.fixture.profile,renamed)
        r=self.build(classifier_file=renamed)
        self.assertEqual(r["classifier"]["status"],"Matched")
        self.assertEqual(r["classifier_features"]["status"],"Not_assessed")

    def test_partial_optional_failure_and_bed_unavailable(self):
        self.fixture.context.unlink()
        self.fixture.ec.write_text("invalid BED\n")
        r=self.build()
        f,u=r["classifier_features"]["selected_path_overlaps"]
        self.assertEqual(r["classifier_features"]["status"],"Partially_assessed")
        self.assertEqual(f["status"],"Not_assessed")
        self.assertIsNone(f["projection"])
        self.assertEqual(u["status"],"Assessed")
        self.assertEqual(u["projection"]["unique_reference_overlap_bp"],0)

    def test_source_stability_profile_digest_mismatch(self):
        c=self.build(include_classifier_features=False)["classifier"]
        run=load_feature_run(self.fixture.root,prefix=fixture.PREFIX,sample=fixture.SAMPLE,
                             amplicon=fixture.AMP,assembly="GRCh37",confirmed=True)
        run["profile"]["raw_file_sha256"]=sha256(b"changed").hexdigest()
        with patch("genomeloom.classifier_feature_report.load_feature_run",return_value=run):
            section=build_feature_section(self.fixture.profile,c,parse_cycles(CYCLES).paths[0],
                   origin="0-based inclusive",assembly="GRCh37",graph_name="fixture_graph.txt")
        self.assertEqual(section["status"],"Not_assessed")
        self.assertIn("changed",section["error"])
        self.assertIsNone(section["feature_run"])

    def test_metadata_text_escaped_in_html(self):
        self.fixture.genes.write_text(self.fixture.genes.read_text().replace("GENE_A","<script>alert(1)</script>"))
        with zipfile.ZipFile(io.BytesIO(build_report_bundle(self.build()))) as z:
            html=z.read("amplicon_evidence_report.html").decode()
            self.assertNotIn("<script>",html)
            self.assertIn("&lt;script&gt;",html)

    def test_old_report_has_no_new_export_tables(self):
        r=self.build(include_classifier_features=False)
        with zipfile.ZipFile(io.BytesIO(build_report_bundle(r))) as z:
            self.assertFalse(any("classifier_feature_" in name for name in z.namelist()))


if __name__=="__main__":
    unittest.main()
