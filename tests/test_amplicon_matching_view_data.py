"""Presentation and sensitivity checks without Streamlit dependencies."""
import csv
import io
import json
import unittest

from genomeloom.amplicon_matching import ORIGINS, PROVENANCE
from genomeloom.amplicon_matching_view_data import (
    demo_snapshot, group_table, matching_snapshot, matrix_data, pair_table, pair_tsv,
)


def raw(start,end):
    return f"SequenceEdge: demo\nsequence\tchr1:{start}-\tchr1:{end}+\t1\t1\t1\t1\n".encode()


def snapshot(a,b,**overrides):
    args=dict(caller_a="A",caller_b="B",sample_a="fixture",sample_b="fixture",
              assembly_a="Synthetic",assembly_b="Synthetic",
              origin_a=ORIGINS[0],origin_b=ORIGINS[0],provenance=PROVENANCE[0],
              origin_confirmed=True,confirmed=True,compare_alternate=True)
    args.update(overrides)
    return matching_snapshot({"a_graph.txt":a},{"b_graph.txt":b},**args)


class ViewDataTests(unittest.TestCase):
    def test_demo_complete_matrix(self):
        snap=demo_snapshot()
        r=snap["primary"]
        self.assertEqual(r["summary"]["n_pairs"],12)
        self.assertEqual(r["summary"]["n_positive_links"],3)
        m=matrix_data(r,"Jaccard similarity")
        self.assertEqual(m["x"],["amplicon1","amplicon2","amplicon3"])
        self.assertEqual(m["y"],["amplicon1","amplicon2","amplicon3","amplicon4"])
        self.assertEqual(m["z"],[[.5,0,0],[1/3,0,0],[0,1,0],[0,0,0]])
        self.assertEqual(m["customdata"][2][1][:3],
                         ["demo_A_amplicon3_graph.txt","demo_B_amplicon2_graph.txt",20])
        self.assertEqual(matrix_data(r,"Fraction of input A shared")["z"][0][0],1)
        self.assertEqual(matrix_data(r,"Fraction of input B shared")["z"][0][0],.5)

    def test_groups_and_downloads_preserve_zero_rows(self):
        snap=demo_snapshot()
        r=snap["primary"]
        self.assertEqual(len(pair_table(r,positive_only=True)),3)
        self.assertEqual(len(pair_table(r)),12)
        self.assertEqual(len(list(csv.DictReader(io.StringIO(pair_tsv(r)),delimiter="\t"))),12)
        self.assertEqual({g["relationship"] for g in group_table(r)},
                         {"One-to-one","Many-to-one","Unmatched A","Unmatched B"})
        self.assertEqual(json.loads(json.dumps(snap,allow_nan=False)),snap)
        self.assertTrue(snap["sensitivity"]["groups_identical"])

    def test_alternate_can_change_links(self):
        s=snapshot(raw(10,10),raw(11,11))
        self.assertTrue(s["primary"]["origin_confirmed"])
        self.assertFalse(s["alternate"]["origin_confirmed"])
        self.assertEqual(s["primary"]["summary"]["n_positive_links"],0)
        self.assertEqual(s["alternate"]["summary"]["n_positive_links"],1)
        self.assertEqual(s["sensitivity"]["added_links"],[["a_graph.txt","b_graph.txt"]])
        self.assertFalse(s["sensitivity"]["groups_identical"])
        self.assertEqual(s["sensitivity"]["maximum_shared_bp_difference"],1)

    def test_invalid_alternate_keeps_primary(self):
        s=snapshot(raw(0,0),raw(0,0))
        self.assertIsNone(s["alternate"])
        self.assertEqual(s["sensitivity"]["status"],"Not assessed")
        self.assertEqual(s["primary"]["summary"]["n_positive_links"],1)

    def test_no_alternate_requested(self):
        s=snapshot(raw(2,2),raw(2,2),compare_alternate=False)
        self.assertEqual(s["sensitivity"]["status"],"Not requested")
        self.assertIsNone(s["alternate"])


if __name__=="__main__":
    unittest.main()
