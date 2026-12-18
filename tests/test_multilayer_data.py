"""Coordinate, occurrence and missing-evidence regressions for figure snapshots."""
import copy
import hashlib
import json
import unittest

import test_project_inputs as fixture
from test_dashboard_data import TWO_PATHS
from genomeloom.integrated_report import build_amplicon_report
from genomeloom.multilayer_data import build_multilayer_data

CYCLES = "Segment 1 chr8 100 149\nCycle=1;Copy_count=3;Segments=1+,1-\n"
GRAPH = """SequenceEdge: StartPosition, EndPosition, PredictedCopyCount, AverageCoverage, Size, NumberReadsMapped
sequence\tchr8:100-\tchr8:119+\t8\t32\t19\t80
sequence\tchr8:120-\tchr8:149+\t8\t32\t29\t80
BreakpointEdge: StartPosition->EndPosition, PredictedCopyCount, NumberOfReadPairs, HomologySizeIfAvailable(<0ForInsertions), Homology/InsertionSequence
concordant\tchr8:119+->chr8:120-\t8\t18\t0\t
discordant\tchr8:149+->chr8:149+\t4\t18\t0\t
discordant\tchr8:100-->chr8:100-\t4\t18\t0\t
"""


def report(cycles=CYCLES, graph=GRAPH, **kw):
    opts = dict(cycles_file="fixture_cycles.txt", graph_file="fixture_graph.txt",
                assembly="GRCh37", path_id=1, origin="0-based inclusive",
                sample=fixture.SAMPLE, confirmed=True)
    return build_amplicon_report(cycles, graph, **dict(opts, **kw))


class MultilayerTests(unittest.TestCase):
    def annotated(self, **kw):
        f = fixture.ProjectTests()
        f.setUp()
        self.addCleanup(f.doCleanups)
        genes = f.write("gene.gtf", 'chr8\tdemo\tgene\t111\t125\t.\t+\t.\tgene_id "X"; gene_name "Test";\n')
        regulatory = f.write("reg.bed", "chr8\t118\t130\tReg\n")
        return report(annotation_files=[(str(genes),"GTF","Genes"),
                                        (str(regulatory),"BED","Regulatory intervals")],
                      annotation_assembly="GRCh37", classifier_file=str(f.profile),
                      classifier_amplicon=fixture.AMP, classifier_assembly="GRCh37",
                      classifier_confirmed=True, classifier_version="2.0.1",
                      include_classifier_features=True, **kw)

    def test_exact_oriented_multilayer_snapshot(self):
        r = self.annotated()
        original = copy.deepcopy(r)
        d = build_multilayer_data(r)
        self.assertEqual(r, original)
        self.assertEqual(d["path_length_bp"],100)
        self.assertEqual([(x["path_start0"],x["path_end0"],x["orientation"]) for x in d["fragments"]],
                         [(0,50,"+"),(50,100,"-")])
        self.assertEqual(d["annotation_pieces"],r["annotations"]["pieces"])
        self.assertEqual(d["classifier_pieces"],r["classifier_features"]["selected_path_overlaps"][0]["projection"]["pieces"])
        for layer, expected in {
                "Genes":[(10,25),(75,90)],
                "Regulatory intervals":[(18,30),(70,82)],
                "Classifier feature intervals":[(10,25),(75,90)]}.items():
            with self.subTest(layer=layer):
                actual=[(p["path_start0"],p["path_end0"]) for p in d["annotation_pieces"]+d["classifier_pieces"] if p["track"]==layer]
                self.assertEqual(actual,expected)
        self.assertEqual([x["path_positions0"] for x in d["junctions"]],[[20],[80],[50],[0,100]])
        self.assertTrue(all(x["status"]=="Present" for x in d["junctions"]))
        self.assertTrue(all(x["n_candidate_read_keys"] is None for x in d["junctions"]))
        self.assertEqual(d["source_report_sha256"],hashlib.sha256(json.dumps(r,sort_keys=True,ensure_ascii=False,allow_nan=False).encode()).hexdigest())
        self.assertEqual(json.loads(json.dumps(d)),d)

    def test_origin_conversion_preserves_geometry(self):
        import re
        # Translate raw AA coordinates only; BED/GTF inputs are unchanged.
        c=CYCLES.replace("100 149","101 150")
        g=re.sub(r"chr8:(\d+)",lambda m: "chr8:"+str(int(m[1])+1),GRAPH)
        a=build_multilayer_data(self.annotated())
        b=build_multilayer_data(self.annotated(cycles=c,graph=g,origin="1-based inclusive"))
        self.assertEqual(a["annotation_pieces"],b["annotation_pieces"])
        self.assertEqual(a["classifier_pieces"],b["classifier_pieces"])
        self.assertEqual([x["path_positions0"] for x in a["junctions"]],
                         [x["path_positions0"] for x in b["junctions"]])

    def test_shared_scan_occurrences_and_no_read_names(self):
        r=report(TWO_PATHS,fixture.GRAPH,path_id=2)
        d=build_multilayer_data(r)
        self.assertEqual([x["scan_id"] for x in d["junctions"]],[1,1])
        self.assertTrue(all(x["read_display_status"]=="Not_requested" for x in d["junctions"]))
        profile=copy.deepcopy(r["reads"]["plan"])
        profile["totals"]={"n_completed":1}
        profile["source_bam"]="invented.bam"
        result=dict(scan_status="Completed",coverage_status="Both_windows_have_eligible_records",
                    evidence_status="Observed_partner",n_candidate_read_keys=1,
                    n_partner_geometry_observed=1,n_SA_only=0,error=None)
        for x in profile["occurrences"]:
            x.update(result)
        profile["scans"][0]["result"]={"support":[{"read_name":"PRIVATE-FIXTURE-READ"}]}
        r["reads"].update(profile=profile,status="Assessed")
        d=build_multilayer_data(r)
        self.assertEqual([x["n_candidate_read_keys"] for x in d["junctions"]],[1,1])
        self.assertEqual([x["scan_id"] for x in d["junctions"]],[1,1])
        self.assertNotIn("PRIVATE-FIXTURE-READ",json.dumps(d))
        for x in profile["occurrences"]:
            x.update(evidence_status="No_candidate_detected",coverage_status="At_least_one_window_no_mapped_records",
                     n_candidate_read_keys=0,n_partner_geometry_observed=0)
        d=build_multilayer_data(r)
        self.assertEqual(d["junctions"][0]["n_candidate_read_keys"],0)
        self.assertEqual(d["junctions"][0]["coverage_status"],"At_least_one_window_no_mapped_records")
        for x in profile["occurrences"]:
            x.update(scan_status="Scan_failed",evidence_status=None,coverage_status=None,
                     n_candidate_read_keys=None,n_partner_geometry_observed=None,n_SA_only=None)
        d=build_multilayer_data(r)
        self.assertEqual(d["junctions"][0]["read_display_status"],"Scan_failed")
        self.assertIsNone(d["junctions"][0]["n_candidate_read_keys"])

    def test_corrupted_evidence_rejected(self):
        r=self.annotated()
        r["annotations"]["pieces"][0]["path_start0"]+=1
        with self.assertRaisesRegex(ValueError,"oriented fragment"):
            build_multilayer_data(r)
        r=report(TWO_PATHS,fixture.GRAPH,path_id=2)
        r["reads"]["plan"]["occurrences"][0]["vertex_a"]="chr8:999+"
        with self.assertRaisesRegex(ValueError,"structural check"):
            build_multilayer_data(r)

    def test_linear_source_markers_and_unknown_origin(self):
        r=report("Segment 1 chr8 100 149\nCycle=1;Copy_count=3;Segments=0+,1+,0-\n",
                 fixture.GRAPH,origin=None)
        d=build_multilayer_data(r)
        self.assertEqual([x["path_positions0"] for x in d["junctions"]],[[0],[50]])
        self.assertTrue(all(x["read_display_status"]=="Origin_not_declared" for x in d["junctions"]))
        self.assertTrue(all(x["n_candidate_read_keys"] is None for x in d["junctions"]))
        self.assertFalse(d["annotation_pieces"])

    def test_pathless(self):
        d=build_multilayer_data(report("Interval 1 chr8 100 149\n",fixture.GRAPH,path_id=None))
        self.assertIsNone(d["path_id"])
        self.assertFalse(d["fragments"])
        self.assertFalse(d["junctions"])
