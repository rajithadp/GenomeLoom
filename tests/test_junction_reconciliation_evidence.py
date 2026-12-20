"""Geometry, dataset scoping and bounded synthetic/actual scanner replay."""
import copy
from dataclasses import replace
import importlib.util
import json
from pathlib import Path
import tempfile
import types
import unittest
from unittest.mock import patch

from genomeloom.amplicon_matching import PROVENANCE
from genomeloom.junction_disagreement import build_junction_disagreement
from genomeloom.junction_evidence import Endpoint, Settings
from genomeloom.junction_reconciliation_evidence import (
    DatasetDeclaration, alignment_endpoint, build_junction_query_plan,
    inspect_junction_datasets, plan_dataset_queries, summarize_candidate_queries,
)
from genomeloom.unified_architecture import build_cycles_inventory
from validation.validate_junction_reconciliation_evidence import fixture_graph, geometry_oracle, synthetic_replay


def declaration(side="A", **kwargs):
    return DatasetDeclaration(side, side, "Invented", "Synthetic", "Invented test only", **kwargs)


def inventory(caller, text):
    return build_cycles_inventory(text.encode(), caller=caller, assembly="Synthetic",
        sample="Invented", origin="0-based inclusive", origin_status="Exploratory assumption")


class DatasetEvidenceTests(unittest.TestCase):
    def setUp(self):
        self.graph = fixture_graph()
        self.plan = build_junction_query_plan(self.graph, proximity_bp=1)

    def test_retained_side_to_included_base_and_alignment_end(self):
        def node(b, s):
            return dict(chrom="chr8", boundary0=b, retained_side=s)
        for b,s,pos,end in [(0,"R",1,"L"), (1,"L",1,"R"), (3100,"L",3100,"R"),
                            (1000,"R",1001,"L")]:
            with self.subTest(b=b,s=s):
                self.assertEqual(alignment_endpoint(node(b,s)), Endpoint("chr8",pos,end))
        for b,s in [(0,"L"),(-1,"R"),(2,"?"),(True,"R")]:
            with self.subTest(b=b,s=s), self.assertRaises(ValueError):
                alignment_endpoint(node(b,s))

    def test_plan_exact_dedup_near_separate_repeated_occurrences(self):
        geometry_oracle(self.graph, self.plan)
        self.assertEqual(self.plan["summary"]["n_eligible_unique_queries"], 3)
        rows=self.plan["side_junctions"]
        a=next(r for r in rows if r["side"]=="A")
        shared=next(r for r in rows if r["side"]=="B" and r["edge_id"]==a["edge_id"])
        self.assertEqual(a["scan_id"],shared["scan_id"])
        self.assertEqual(a["n_occurrences"], 2)
        self.assertNotEqual(a["lineage_id"],shared["lineage_id"])
        self.assertEqual(len(self.plan["scans"][0]["lineage_membership"]),2)
        self.assertEqual(json.loads(json.dumps(self.plan,allow_nan=False)),self.plan)

    def test_identical_oriented_and_empty_path_inventory(self):
        a=inventory("AmpliconArchitect", "Segment 1 chr8 0 99\nCycle=1;Copy_count=1;Segments=0+,1+,1-,0-\n")
        b=inventory("CoRAL", "Interval 1 chr8 0 99\n")
        g=build_junction_disagreement([a],[b],specimen_pairing=PROVENANCE[0],acknowledged=True)
        p=build_junction_query_plan(g,proximity_bp=1)
        geometry_oracle(g,p)
        self.assertEqual(p["summary"]["n_ineligible_exact_keys"],1)
        self.assertEqual(p["side_junctions"][0]["plan_status"],"Identical_oriented_endpoints")
        self.assertIsNone(p["side_junctions"][0]["scan_id"])
        self.assertIsNone(p["proximity"]["summary"]["n_candidate_pairs"])

    def test_own_side_only_does_not_assign_shared_coordinates_to_other_side(self):
        own=plan_dataset_queries(self.plan,declaration())
        both=plan_dataset_queries(self.plan,declaration(include_other_side=True))
        self.assertEqual(len(own["scans"]),1)
        self.assertEqual(len(both["scans"]),3)
        self.assertEqual(len(own["scans"][0]["lineage_membership"]),1)
        for r in own["occurrences"]:
            if r["side"]=="B":
                self.assertFalse(r["requested"])
                self.assertIsNone(r["scan_id"])
                self.assertEqual(r["plan_status"],"Not_requested_on_dataset")
        self.assertEqual(len(self.plan["scans"][0]["lineage_membership"]),2)
        for r in both["occurrences"]:
            self.assertTrue(r["requested"])
            if r["side"]=="B":
                self.assertIn("not other-dataset",r["query_scope"])

    def test_orientation_discordant_queries_not_collapsed(self):
        a=inventory("AmpliconArchitect", "Segment 1 chr8 0 99\nSegment 2 chr2 200 299\nCycle=1;Copy_count=1;Segments=0+,1+,2+,0-\n")
        b=inventory("CoRAL", "Segment 1 chr8 0 99\nSegment 2 chr2 100 199\nCycle=1;Copy_count=1;Segments=0+,1+,2-,0-\n")
        graph=build_junction_disagreement([a],[b],specimen_pairing=PROVENANCE[0],acknowledged=True)
        plan=build_junction_query_plan(graph,proximity_bp=0)
        geometry_oracle(graph,plan)
        self.assertEqual(len(plan["scans"]),2)
        self.assertEqual(plan["proximity"]["pairs"][0]["relationship"],
                         "Coordinate-near orientation-discordant")
        # At the same interbase boundary, opposite retained sides use
        # different adjacent reference bases and different alignment ends.
        ends={ (s["endpoint_A"]["pos1"],s["endpoint_A"]["side"]) for s in plan["scans"] }
        self.assertEqual(ends,{(200,"R"),(201,"L")})

    def test_overlap_work_limit_is_not_zero_evidence(self):
        result=plan_dataset_queries(self.plan,declaration(include_other_side=True))
        for s in result["scans"]:
            s.update(scan_status="Completed",n_candidate_read_keys=1,
                     result={"support":[{"read_group":"rg","read_name":"r"}]})
        for row in result["occurrences"]:
            row.update(scan_status="Completed",n_candidate_read_keys=1)
        with patch("genomeloom.junction_reconciliation_evidence.MAX_READ_KEY_COMPARISONS",0):
            pairs={r["relationship"]:r for r in summarize_candidate_queries(self.plan,result)}
        self.assertEqual(pairs["Exact oriented"]["n_read_keys_in_both_queries"],1)
        self.assertEqual(pairs["Near oriented"]["overlap_status"],"Read_key_overlap_work_limit")
        self.assertIsNone(pairs["Near oriented"]["n_read_keys_in_both_queries"])

    def test_incompatible_declarations(self):
        d=declaration()
        for bad in (replace(d,sample="Different"),replace(d,assembly="GRCh38"),
                    replace(d,assay="Paired-end"),replace(d,provenance_note=""),
                    replace(d,linked_side="C"),replace(d,include_other_side=1)):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                plan_dataset_queries(self.plan,bad)

    def test_candidate_overlap_unavailable_and_same_scan(self):
        result=plan_dataset_queries(self.plan,declaration(include_other_side=True))
        for s in result["scans"]:
            if s["scan_id"]==2:
                s.update(scan_status="Scan_failed",n_candidate_read_keys=None,result=None)
            else:
                s.update(scan_status="Completed",n_candidate_read_keys=1,
                         result={"support":[{"read_group":"rg","read_name":"r"}]})
        by={s["scan_id"]:s for s in result["scans"]}
        for row in result["occurrences"]:
            s=by[row["scan_id"]]
            row.update(scan_status=s["scan_status"],n_candidate_read_keys=s["n_candidate_read_keys"])
        pairs={r["relationship"]:r for r in summarize_candidate_queries(self.plan,result)}
        self.assertEqual(pairs["Exact oriented"]["overlap_status"],"Same_exact_scan")
        self.assertEqual(pairs["Exact oriented"]["n_read_keys_in_both_queries"],1)
        near=pairs["Near oriented"]
        self.assertEqual(near["overlap_status"],"At_least_one_query_unavailable")
        self.assertIsNone(near["n_read_keys_in_both_queries"])
        self.assertIsNone(near["B_candidate_read_keys"])

    def test_preflight_guards_before_any_scanner(self):
        with tempfile.TemporaryDirectory() as temp:
            path=Path(temp)/"same.bam"
            path.touch()
            other=path.with_name("alias.bam")
            other.hardlink_to(path)
            base=dict(proximity_bp=1,settings=Settings(),acknowledged=True)
            with patch("genomeloom.junction_reconciliation_evidence.profile_path_evidence") as scanner:
                with self.assertRaisesRegex(ValueError,"same BAM"):
                    inspect_junction_datasets(self.graph,[declaration(),declaration("B")],
                                              {"A":path,"B":other},**base)
                with self.assertRaisesRegex(ValueError,"budget"):
                    inspect_junction_datasets(self.graph,[declaration(include_other_side=True)],
                                              {"A":path},max_unique_queries_per_dataset=1,**base)
                with self.assertRaisesRegex(ValueError,"Acknowledge"):
                    inspect_junction_datasets(self.graph,[declaration()],{"A":path},
                                              **dict(base,acknowledged=False))
                scanner.assert_not_called()

    def test_dataset_isolation_with_mock_profile(self):
        """Exercise orchestration without requiring pysam in the unit-test host."""
        class FakeBam:
            is_bam=True
            header=types.SimpleNamespace(to_dict=lambda:{"RG":[{"ID":"rg","SM":"Invented"}]})
            def __enter__(self): return self
            def __exit__(self,*args): return False
            def check_index(self): return True
        def fake_profile(dataset, path, settings, **kwargs):
            result=copy.deepcopy(dataset)
            # Same raw read name in two BAMs, different supported geometry.
            wanted=1 if path.stem=="A" else 2
            for s in result["scans"]:
                n=int(s["scan_id"]==wanted)
                s.update(scan_status="Completed",n_candidate_read_keys=n,
                         result={"support":[{"read_group":"rg","read_name":"same"}] if n else []})
            by={s["scan_id"]:s for s in result["scans"]}
            for row in result["occurrences"]:
                item=by.get(row["scan_id"],{})
                row.update(scan_status=item.get("scan_status"),
                           n_candidate_read_keys=item.get("n_candidate_read_keys"))
            result["totals"]={"n_structural_checks":len(result["occurrences"]),
                              "n_eligible_occurrences":len(result["occurrences"])}
            return result
        with tempfile.TemporaryDirectory() as temp:
            paths={k:Path(temp)/(k+".bam") for k in ("A","B")}
            for path in paths.values(): path.touch()
            with patch.dict("sys.modules",{"pysam":types.SimpleNamespace(AlignmentFile=lambda *a,**k:FakeBam())}), \
                 patch("genomeloom.junction_reconciliation_evidence.profile_path_evidence",side_effect=fake_profile) as scan:
                r=inspect_junction_datasets(self.graph,[declaration("A",include_other_side=True),
                            declaration("B",include_other_side=True)],paths,
                            proximity_bp=1,settings=Settings(tolerance=0),acknowledged=True)
            self.assertEqual(scan.call_count,2)
            self.assertNotIn("totals",r)
            a,b=r["dataset_reports"]
            self.assertEqual([x["n_candidate_read_keys"] for x in a["scans"]],[1,0,0])
            self.assertEqual([x["n_candidate_read_keys"] for x in b["scans"]],[0,1,0])
            self.assertEqual([x["n_read_keys_in_both_queries"] for x in a["candidate_queries"]],[1,0])
            self.assertEqual([x["n_read_keys_in_both_queries"] for x in b["candidate_queries"]],[0,0])

    @unittest.skipUnless(importlib.util.find_spec("pysam"),"Requires pysam for invented indexed BAM replay")
    def test_invented_real_bam_replay(self):
        with tempfile.TemporaryDirectory() as tmp:
            report=synthetic_replay(Path(tmp))
            self.assertTrue(report["invented"])
            self.assertEqual(len(report["tolerance_replays"]),2)


if __name__=="__main__":
    unittest.main()
