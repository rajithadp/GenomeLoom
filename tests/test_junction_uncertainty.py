"""Small invented fixtures and independent all-pairs proximity oracle."""
import contextlib
import copy
import csv
import io
import tempfile
from pathlib import Path
import itertools
import json
import random
import unittest

from genomeloom.amplicon_matching import PROVENANCE
from validation.validate_junction_uncertainty import run
from genomeloom.junction_disagreement import build_junction_disagreement
from genomeloom.unified_architecture import build_cycles_inventory
from genomeloom.junction_uncertainty import (
    CLASSES, NO_CANDIDATE, build_proximity, compare_origin_scenarios,
)


def inventory(caller, intervals, tokens=None, *, origin="0-based inclusive"):
    # Each tuple is a separate tiny one- or two-fragment path by default.
    text=""
    idx=0
    for i,frags in enumerate(intervals,1):
        uses=[]
        for chrom,start,end,strand in frags:
            idx+=1
            text+=f"Segment {idx} {chrom} {start} {end-1}\n"
            uses.append(f"{idx}{strand}")
        sequence=",".join(uses)
        if tokens=="linear":
            sequence="0+,"+sequence+",0-"
        text+=f"Cycle={i};Copy_count=1;Segments={sequence}\n"
    return build_cycles_inventory(text.encode(),caller=caller,assembly="Synthetic",sample="Invented",
        origin=origin,origin_status="Exploratory assumption")


def graph(a,b):
    return build_junction_disagreement([a],[b],specimen_pairing=PROVENANCE[0],acknowledged=True)


def endpoints(row):
    return tuple((x["chrom"],x["boundary0"],x["retained_side"]) for x in row["endpoints"])


class JunctionUncertaintyTests(unittest.TestCase):
    def test_exact_to_one_base_near_and_stable_native_lineage(self):
        spec=[[("chr1",10,20,"+")]]
        a=inventory("AmpliconArchitect",spec)
        g0=graph(a,inventory("CoRAL",spec))
        g1=graph(a,inventory("CoRAL",spec,origin="1-based inclusive"))
        at0=compare_origin_scenarios(g0,g1,tolerance_bp=0)
        self.assertEqual(at0["before"]["summary"]["exact_oriented_pairs"],1)
        self.assertEqual(at0["after"]["summary"]["n_candidate_pairs"],0)
        self.assertEqual(at0["candidate_changes"][0]["after"],NO_CANDIDATE)
        at1=compare_origin_scenarios(g0,g1,tolerance_bp=1)
        self.assertEqual(at1["before"]["summary"]["exact_oriented_pairs"],1)
        self.assertEqual(at1["after"]["summary"]["near_oriented_pairs"],1)
        self.assertEqual(at1["summary"]["n_exact_agreement_changes"],1)
        self.assertEqual(at1["after"]["pairs"][0]["mappings"][0]["signed_B_minus_A_bp"],[-1,-1])
        self.assertEqual(at1["candidate_changes"][0]["after"],CLASSES[1])
        self.assertEqual(json.loads(json.dumps(at1,allow_nan=False)),at1)

    def test_nonunique_candidates_not_forced(self):
        a=inventory("AmpliconArchitect",[[("chr1",10,20,"+")]])
        b=inventory("CoRAL",[[("chr1",9,19,"+")],[("chr1",11,21,"+")]])
        r=build_proximity(graph(a,b),tolerance_bp=1)
        self.assertEqual(r["summary"]["near_oriented_pairs"],2)
        self.assertEqual(r["junctions_A"][0]["n_candidates"],2)
        self.assertEqual(len(r["pairs"]),2)

    def test_coordinate_equal_orientation_discordance(self):
        a=inventory("AmpliconArchitect",[[("chr1",10,20,"+"),("chr2",30,40,"+")]],tokens="linear")
        b=inventory("CoRAL",[[("chr1",10,20,"+"),("chr2",20,30,"-")]],tokens="linear")
        r=build_proximity(graph(a,b),tolerance_bp=0)
        self.assertEqual(r["summary"]["coordinate_near_orientation_discordant_pairs"],1)
        self.assertEqual(r["pairs"][0]["mappings"][0]["retained_side_matches"],[True,False])
        self.assertEqual(r["summary"]["exact_oriented_pairs"],0)

    def test_same_chromosome_two_admissible_endpoint_mappings(self):
        a=inventory("AmpliconArchitect",[[("chr1",10,11,"+")]])
        b=inventory("CoRAL",[[("chr1",10,11,"+")]])
        r=build_proximity(graph(a,b),tolerance_bp=1)
        self.assertEqual(r["summary"]["exact_oriented_pairs"],1)
        self.assertEqual(len(r["pairs"][0]["mappings"]),2)
        self.assertEqual([x["orientation_compatible"] for x in r["pairs"][0]["mappings"]],[True,False])

    def test_empty_path_inventory_and_chromosome_mismatch(self):
        a=inventory("AmpliconArchitect",[[("chr1",10,20,"+")]])
        empty=build_cycles_inventory(b"Interval 1 chr1 1 20\n",caller="CoRAL",
            assembly="Synthetic",sample="Invented",origin="0-based inclusive",
            origin_status="Exploratory assumption")
        r=build_proximity(graph(a,empty),tolerance_bp=10)
        self.assertIsNone(r["summary"]["n_candidate_pairs"])
        self.assertIsNone(r["summary"]["n_A_keys_without_candidates"])
        self.assertIsNone(r["junctions_A"][0]["n_candidates"])
        b=inventory("CoRAL",[[("chr2",10,20,"+")]])
        r=build_proximity(graph(a,b),tolerance_bp=100)
        self.assertEqual(r["summary"]["n_candidate_pairs"],0)
        self.assertEqual(r["summary"]["n_A_keys_without_candidates"],1)

    def test_reject_lineage_and_coordinate_corruption(self):
        a=inventory("AmpliconArchitect",[[("chr1",10,20,"+")]])
        b=inventory("CoRAL",[[("chr1",10,20,"+")]])
        g=graph(a,b)
        for t in (True,-1,1.5,10001):
            with self.subTest(t=t),self.assertRaises(ValueError):
                build_proximity(g,tolerance_bp=t)
        bad=copy.deepcopy(g)
        bad["sources"][1]["raw_file_sha256"]="different"
        with self.assertRaises(ValueError):
            compare_origin_scenarios(g,bad,tolerance_bp=1)
        bad=copy.deepcopy(g)
        bad["sources"][1]["coordinate_declaration"]["origin"]="1-based inclusive"
        with self.assertRaisesRegex(ValueError,"shift"):
            compare_origin_scenarios(g,bad,tolerance_bp=1)
        bad=copy.deepcopy(g)
        bad["edges"][0]["occurrences"][0]["from_occurrence"]=9
        with self.assertRaises(ValueError):
            compare_origin_scenarios(g,bad,tolerance_bp=1)

    def test_complete_replay_and_unmatched_group_retention(self):
        spec=[[("chr1",10,20,"+")]]
        a=inventory("AmpliconArchitect",spec)
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp)
            for i,origin in enumerate(("0-based inclusive","1-based inclusive")):
                g=graph(a,inventory("CoRAL",spec,origin=origin))
                data=dict(origin_scenario=i,origin_A="0-based inclusive",origin_B=origin,groups=[
                    dict(overlap_group=dict(group_id=1,A_graphs=["aa"],B_graphs=["coral"]),junction_graph=g),
                    dict(overlap_group=dict(group_id=2,A_graphs=["unmatched"],B_graphs=[]),junction_graph=None)])
                (root/f"junction_disagreement_origin{i}.json").write_text(json.dumps(data))
            out=root/"out"
            with contextlib.redirect_stdout(io.StringIO()):
                run(root,out,tolerances=[0,1,5],confirmed=True)
            with (out/"junction_uncertainty_summary.tsv").open(newline="") as handle:
                rows=list(csv.DictReader(handle,delimiter="\t"))
            self.assertEqual(len(rows),6)
            self.assertEqual(len([r for r in rows if r["assessment_status"]=="Compared"]),3)
            row=next(r for r in rows if r["group_id"]=="1" and r["tolerance_bp"]=="1")
            self.assertEqual(row["exact_0"],"1")
            self.assertEqual(row["exact_1"],"0")
            self.assertEqual(row["exact_0_to_near_1"],"1")
            self.assertEqual(len([r for r in rows if r["exact_0"]==""]),3)
            with self.assertRaises(ValueError):
                run(root,out,tolerances=[1],confirmed=True)

    def test_indexed_candidates_against_independent_cartesian_oracle(self):
        rng=random.Random(822)
        for i in range(60):
            def spec():
                return [[(rng.choice(("chr1","chr2")),x,x+rng.randrange(1,5),rng.choice(("+","-")))
                         for x in (rng.randrange(10,18) for j in range(2))]
                        for _ in range(5)]
            r=build_proximity(graph(inventory("AmpliconArchitect",spec()),
                                    inventory("CoRAL",spec())),tolerance_bp=i%5)
            expected={}
            for a,b in itertools.product(r["junctions_A"],r["junctions_B"]):
                admissible=[]
                for b_order in itertools.permutations(endpoints(b)):
                    endpoints_a=endpoints(a)
                    if all(x[0]==y[0] and abs(x[1]-y[1])<=i%5 for x,y in zip(endpoints_a,b_order)):
                        admissible.append(all(x[2]==y[2] for x,y in zip(endpoints_a,b_order)))
                if admissible:
                    expected[a["lineage_id"],b["lineage_id"]]=(CLASSES[0] if endpoints(a)==endpoints(b)
                        else CLASSES[1] if any(admissible) else CLASSES[2])
            actual={(p["A_lineage_id"],p["B_lineage_id"]):p["relationship"] for p in r["pairs"]}
            self.assertEqual(actual,expected)


if __name__=="__main__":
    unittest.main()
