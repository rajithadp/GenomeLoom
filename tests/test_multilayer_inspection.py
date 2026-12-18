"""Report-faithful, occurrence-aware graph CN and fragment inspector."""
import copy
import json
import unittest

from genomeloom.multilayer_data import build_multilayer_data
from genomeloom.multilayer_inspection import CN_LAYER, fragment_inspection
from test_multilayer_data import report, GRAPH, CYCLES
import test_multilayer_data as fixtures


class InspectionTests(unittest.TestCase):
    def test_exact_tiling_and_repeats(self):
        graph=GRAPH.replace("chr8:119+\t8","chr8:119+\t7").replace("chr8:149+\t8","chr8:149+\t12")
        r=report(graph=graph)
        original=copy.deepcopy(r)
        d=build_multilayer_data(r)
        rows=d["sequence_copy_number"]
        self.assertEqual([(x["graph_line"],x["path_start0"],x["path_end0"],x["graph_CN"]) for x in rows],
                         [(2,0,20,7),(3,20,50,12),(3,50,80,12),(2,80,100,7)])
        self.assertTrue(all(x["selected_path_group_traversals"]==2 for x in rows))
        self.assertTrue(all(x["selected_path_group_demand"]==6 for x in rows))
        self.assertEqual(d["path_copy_count"],3)
        self.assertEqual(r,original)
        self.assertEqual(d,json.loads(json.dumps(d)))
        self.assertEqual(rows,build_multilayer_data(report(graph=graph,origin=None))["sequence_copy_number"])

    def test_unavailable_not_zero(self):
        cycles=CYCLES.replace("Cycle=1","Segment 2 chrX 10 20\nCycle=1")+"Cycle=2;Copy_count=2;Segments=2+\n"
        d=build_multilayer_data(report(cycles=cycles))
        self.assertEqual(d["sequence_copy_number"],[])
        s=next(x for x in d["track_status"] if x["layer"]==CN_LAYER)
        self.assertEqual(s["status"],"Not_assessed")
        self.assertIsNone(s["n_sequence_occurrences"])
        self.assertTrue(d["fragments"])
        self.assertEqual(fragment_inspection(d,1)["sequence_copy_number"],[])

    def test_negative_native_values(self):
        d=build_multilayer_data(report(graph=GRAPH.replace("chr8:119+\t8","chr8:119+\t-1")))
        self.assertEqual([x["graph_CN"] for x in d["sequence_copy_number"]],[-1,8,8,-1])
        self.assertEqual(d["track_status"][0]["n_negative_occurrences"],2)

    def test_corrupt_audit_or_tiling_rejected(self):
        r=report()
        r["structure"]["fragment_checks"][1]["graph_sequence_lines"]="2;3"
        with self.assertRaisesRegex(ValueError,"oriented fragment"):
            build_multilayer_data(r)
        r=report()
        next(g for g in r["flow"]["selected_groups"] if g["group_type"]=="sequence")["selected_path_traversals"]=1
        with self.assertRaisesRegex(ValueError,"allocation"):
            build_multilayer_data(r)

    def test_inspector_keeps_native_occurrences(self):
        f=fixtures.MultilayerTests()
        self.addCleanup(f.doCleanups)
        d=build_multilayer_data(f.annotated())
        a,b=fragment_inspection(d,1),fragment_inspection(d,2)
        self.assertEqual(a["fragment"]["segment_id"],b["fragment"]["segment_id"])
        self.assertEqual([r["graph_line"] for r in b["sequence_copy_number"]],[3,2])
        self.assertTrue(all(r["fragment_order"]==2 for r in b["annotation_pieces"]+b["classifier_pieces"]))
        self.assertEqual([r["occurrence_id"] for r in a["junctions"]],[1,3,4])
        self.assertEqual([r["occurrence_id"] for r in b["junctions"]],[2,3,4])
        self.assertTrue(all(r["n_candidate_read_keys"] is None for r in b["junctions"]))
        with self.assertRaisesRegex(ValueError,"existing"):
            fragment_inspection(d,99)
