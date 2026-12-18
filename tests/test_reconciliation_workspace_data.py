"""Pure workspace checks, including source snapshot integrity and origin replay."""
import csv
from copy import deepcopy
import io
import json
from pathlib import Path
import tempfile
import unittest

from genomeloom.amplicon_matching import ORIGINS, PROVENANCE, load_graph_directory
from genomeloom.amplicon_matching_view_data import demo_snapshot, matching_snapshot
from genomeloom.reconciliation_workspace_data import (
    build_group_snapshot, candidate_links, candidate_table, candidate_tsv, group_query_snapshot,
    junction_table,
)


def make_inputs(root, *, b_pathless=False):
    folders={s:root/s for s in ("A","B")}
    for s,path in folders.items():
        path.mkdir()
        (path/"sample_amplicon1_graph.txt").write_text(
            "SequenceEdge: invented\nsequence\tchr8:1001-\tchr8:3100+\t1\t1\t2100\t1\n")
        cycles="Segment 1 chr8 1001 3100\nCycle=1;Copy_count=2;Segments=1+\n"
        if s=="B" and b_pathless:
            cycles="Interval 1 chr8 1001 3100\n"
        (path/"sample_amplicon1_cycles.txt").write_text(cycles)
    snapshot=matching_snapshot(*(load_graph_directory(folders[s]) for s in ("A","B")),
        caller_a="AmpliconArchitect",caller_b="CoRAL",sample_a="Invented",sample_b="Invented",
        assembly_a="GRCh38",assembly_b="GRCh38",origin_a=ORIGINS[1],origin_b=ORIGINS[1],
        provenance=PROVENANCE[0],origin_confirmed=True,confirmed=True,compare_alternate=True)
    return snapshot,folders


class ReconciliationWorkspaceDataTests(unittest.TestCase):
    def test_invented_many_to_one_and_nonunique_links(self):
        g=build_group_snapshot(demo_snapshot(),scenario="Primary",group_id=1,demo=True,confirmed=True)
        self.assertTrue(g["invented"])
        self.assertEqual(g["overlap_group"]["relationship"],"Many-to-one")
        q=group_query_snapshot(g,proximity_bp=1)
        p=q["plan"]
        self.assertEqual(p["proximity"]["summary"]["exact_oriented_pairs"],2)
        self.assertEqual(p["proximity"]["summary"]["near_oriented_pairs"],1)
        self.assertEqual(q["sensitivity"]["status"],"Assessed")
        self.assertEqual(q["sensitivity"]["before"]["exact_oriented_pairs"],2)
        self.assertEqual(q["sensitivity"]["after"]["exact_oriented_pairs"],0)
        self.assertEqual(len(candidate_table(p)),3)
        self.assertEqual(len(candidate_links(p)["nodes"]["A"]),2)
        self.assertEqual(len(candidate_links(p)["nodes"]["B"]),3)
        self.assertEqual(len(junction_table(p)),5)
        tsv=list(csv.DictReader(io.StringIO(candidate_tsv(p)),delimiter="\t"))
        self.assertEqual(len(tsv),3)
        self.assertIn("-1 bp",tsv[1]["endpoint_mappings"])
        self.assertEqual(json.loads(json.dumps(q,allow_nan=False)),q)

    def test_alternate_display_retains_primary_before_direction(self):
        s=demo_snapshot()
        a=group_query_snapshot(build_group_snapshot(s,scenario="Primary",group_id=1,
                               demo=True,confirmed=True),proximity_bp=1)
        b=group_query_snapshot(build_group_snapshot(s,scenario="Alternative B origin",group_id=1,
                               demo=True,confirmed=True),proximity_bp=1)
        self.assertEqual(a["sensitivity"],b["sensitivity"])
        self.assertEqual(b["plan"]["proximity"]["summary"]["exact_oriented_pairs"],0)
        self.assertEqual(a["plan"]["proximity"]["summary"]["exact_oriented_pairs"],2)

    def test_local_reuse_exact_source_and_fail_after_change(self):
        with tempfile.TemporaryDirectory() as tmp:
            snapshot,folders=make_inputs(Path(tmp))
            g=build_group_snapshot(snapshot,scenario="Primary",group_id=1,folders=folders,confirmed=True)
            self.assertFalse(g["invented"])
            for r in g["graph_inputs"]:
                self.assertEqual(r["cycles_sha256"],next(x["raw_file_sha256"] for x in g["graph"]["sources"]
                                if x["side"]==r["side"]))
            self.assertTrue(g["graph"]["exploratory"])
            self.assertEqual(group_query_snapshot(g,proximity_bp=0)["plan"]["proximity"]["summary"]["exact_oriented_pairs"],1)
            (folders["A"]/"sample_amplicon1_graph.txt").write_text("changed")
            with self.assertRaisesRegex(ValueError,"Graph changed"):
                build_group_snapshot(snapshot,scenario="Primary",group_id=1,folders=folders,confirmed=True)

    def test_missing_cycles_and_pairing_confirmation(self):
        with tempfile.TemporaryDirectory() as tmp:
            snapshot,folders=make_inputs(Path(tmp))
            with self.assertRaisesRegex(ValueError,"Confirm"):
                build_group_snapshot(snapshot,scenario="Primary",group_id=1,folders=folders)
            (folders["A"]/"sample_amplicon1_cycles.txt").unlink()
            with self.assertRaisesRegex(ValueError,"Missing regular"):
                build_group_snapshot(snapshot,scenario="Primary",group_id=1,folders=folders,confirmed=True)

    def test_pathless_assessment_null_and_unmatched_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            snapshot,folders=make_inputs(Path(tmp),b_pathless=True)
            q=group_query_snapshot(build_group_snapshot(snapshot,scenario="Primary",group_id=1,
                        folders=folders,confirmed=True),proximity_bp=1)
            self.assertIsNone(q["plan"]["proximity"]["summary"]["n_candidate_pairs"])
            self.assertIsNone(junction_table(q["plan"])[0]["candidate_count"])
            self.assertEqual(len(list(csv.DictReader(io.StringIO(candidate_tsv(q["plan"])),delimiter="\t"))),0)
        s=demo_snapshot()
        group=next(g for g in s["primary"]["groups"] if g["relationship"]=="Unmatched A")
        with self.assertRaisesRegex(ValueError,"Unmatched"):
            build_group_snapshot(s,scenario="Primary",group_id=group["group_id"],demo=True,confirmed=True)

    def test_other_group_membership_change_is_unassessed(self):
        s=deepcopy(demo_snapshot())
        s["alternate"]["groups"][0]["B_graphs"]=[]
        g=build_group_snapshot(s,scenario="Primary",group_id=1,demo=True,confirmed=True)
        self.assertIsNone(g["other_graph"])
        self.assertIn("membership differs",g["other_status"])
        self.assertEqual(group_query_snapshot(g,proximity_bp=1)["sensitivity"]["status"],g["other_status"])


if __name__=="__main__":
    unittest.main()
