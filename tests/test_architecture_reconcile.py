"""Reconciliation retains every pair and never invents unique assignments."""
from dataclasses import replace
import json
import random
import unittest
from unittest.mock import patch

from genomeloom.architecture_compare import compare_paths
from genomeloom.architecture_reconcile import reconcile_paths, build_reconciliation, RELATIONSHIPS
import test_architecture_compare as fixture

OPTS=dict(origin_a="0-based inclusive",origin_b="0-based inclusive",assembly_a="GRCh37",
          assembly_b="GRCh37",sample_a="Fixture",sample_b="Fixture",confirmed=True)
A=[("chr8",10,20,"+"),("chr11",50,55,"-")]
B=[("chr1",100,110,"+")]
C=[("chr2",0,10,"+")]
D=[("chr8",12,16,"+"),("chr11",50,55,"-")]


def p(ident,spec,**kw):
    return replace(fixture.path(spec,**kw),id=ident)


def reconcile(a,b,**kw):
    return reconcile_paths(a,b,**dict(OPTS,**kw))


class ReconciliationTests(unittest.TestCase):
    def test_many_to_many_exact_groups_preserve_all_pair_rows(self):
        a=[p(3,A),p(1,fixture.reverse(A)),p(2,B)]
        b=[p(11,A),p(10,fixture.reverse(A)),p(12,D),p(13,C)]
        r=reconcile(a,b)
        m=r["summary"]
        self.assertEqual(m["n_pairs"],12)
        self.assertEqual(m["n_nonunique_exact_classes"],1)
        self.assertEqual(m["n_one_to_one_exact_classes"],0)
        self.assertEqual(m["n_A_paths_with_exact_counterpart"],2)
        self.assertEqual(m["n_A_paths_without_exact_counterpart"],1)
        self.assertEqual(m["n_B_paths_with_exact_counterpart"],2)
        self.assertEqual(m["n_B_paths_without_exact_counterpart"],2)
        self.assertEqual(m["pair_relationship_counts"][RELATIONSHIPS[0]],4)
        g=next(g for g in r["exact_classes"] if g["status"]=="Non-unique exact class")
        self.assertEqual((g["A_path_ids"],g["B_path_ids"]),([1,3],[10,11]))
        self.assertEqual(r["paths_A"][0]["exact_candidate_ids"],[10,11])
        self.assertEqual(r["paths_B"][0]["exact_candidate_ids"],[1,3])
        self.assertEqual(r["paths_A"][1]["status"],"No exact counterpart")
        self.assertEqual(set((q["A_path_id"],q["B_path_id"]) for q in r["pairs"]),
                         {(x.id,y.id) for x in a for y in b})
        self.assertEqual(r,reconcile(a[::-1],b[::-1]))

    def test_one_to_many_and_record_multiplicity_not_biological_copy_count(self):
        a=[p(1,A,count=100)]
        b=[p(10,A,count=2),p(11,A,count=60)]
        r=reconcile(a,b)
        self.assertTrue(r["summary"]["exact_class_set_equal"])
        self.assertFalse(r["summary"]["exact_class_record_multiset_equal"])
        self.assertEqual(r["paths_B"][0]["exact_candidate_ids"],[1])
        self.assertEqual(r["paths_B"][0]["status"],"Non-unique exact class")
        self.assertEqual(r["paths_A"][0]["reported_copy_count"],100)
        one=reconcile(a,b[:1])
        self.assertEqual(one["summary"]["n_one_to_one_exact_classes"],1)
        self.assertTrue(one["summary"]["exact_class_record_multiset_equal"])

    def test_metrics_exactly_match_existing_pairwise_implementation(self):
        rng=random.Random(582)
        specs=[]
        for i in range(14):
            specs.append([(rng.choice(("chr8","chr11")),k,k+rng.randint(1,8),rng.choice(("+","-")))
                          for k in (rng.randint(0,20) for _ in range(rng.randint(1,6)))])
        a=[p(i+1,s,cyclic=i%3!=0) for i,s in enumerate(specs)]
        b=[p(i+101,fixture.reverse(s),cyclic=i%3!=0,origin=1) for i,s in enumerate(specs)]
        r=reconcile(a,b,origin_b="1-based inclusive")
        for row in r["pairs"]:
            x=a[row["A_path_id"]-1]
            y=b[row["B_path_id"]-101]
            m=compare_paths(x,y,**dict(OPTS,origin_b="1-based inclusive"))["metrics"]
            self.assertEqual({k:row[k] for k in m},m)
        self.assertEqual(r["summary"]["n_pairs"],196)
        self.assertTrue(r["summary"]["exact_class_record_multiset_equal"])

    def test_same_junctions_different_order_not_exact_class(self):
        a,b,c,d=[("chr8",i*10,i*10+5,"+") for i in range(4)]
        r=reconcile([p(1,[a,b,a,c,a,d])],[p(2,[a,c,a,b,a,d])])
        row=r["pairs"][0]
        self.assertFalse(row["exact_normalized_traversal"])
        self.assertEqual(row["relationship"],RELATIONSHIPS[1])
        self.assertEqual(r["summary"]["n_shared_exact_classes"],0)

    def test_empty_junction_sets_are_not_evidence_of_shared_junction(self):
        a=p(1,[("chr8",0,10,"+")],cyclic=False)
        b=p(2,[("chr8",5,15,"+")],cyclic=False)
        c=p(3,[("chr11",5,15,"+")],cyclic=False)
        r=reconcile([a],[b,c])
        self.assertEqual(r["pairs"][0]["relationship"],RELATIONSHIPS[3])
        self.assertEqual(r["pairs"][1]["relationship"],RELATIONSHIPS[4])
        self.assertIsNone(r["pairs"][0]["junction_set_jaccard"])
        self.assertTrue(r["pairs"][0]["junction_multiset_equal"])

    def test_shared_nonidentical_junction_inventory(self):
        r=reconcile([p(1,A)],[p(2,A+A)])
        row=r["pairs"][0]
        self.assertEqual(row["relationship"],RELATIONSHIPS[2])
        self.assertFalse(row["junction_multiset_equal"])
        self.assertEqual(row["multiplicity_jaccard"],.5)
        self.assertEqual(row["unique_reference_jaccard"],1)

    def test_pathless_inputs_are_unassessed_not_equal_or_negative(self):
        r=reconcile([p(1,A)],[])
        self.assertEqual(r["summary"]["assessment_status"],"No comparison path pairs")
        self.assertIsNone(r["summary"]["exact_class_set_equal"])
        self.assertIsNone(r["summary"]["exact_class_record_multiset_equal"])
        self.assertIsNone(r["summary"]["n_A_paths_without_exact_counterpart"])
        self.assertEqual(r["paths_A"][0]["status"],"No comparison paths reported")
        self.assertEqual(r["pairs"],[])
        q=reconcile([],[])
        self.assertEqual(q["exact_classes"],[])
        self.assertIsNone(q["summary"]["exact_class_set_equal"])

    def test_resource_limits_and_compatibility(self):
        a=[p(1,A),p(2,B)]
        for kw in (dict(confirmed=False),dict(sample_b="Other"),dict(assembly_b="GRCh38"),dict(origin_a=None)):
            with self.subTest(kw=kw),self.assertRaises(ValueError):
                reconcile(a,a,**kw)
        with self.assertRaisesRegex(ValueError,"unique"):
            reconcile([a[0],a[0]],a)
        for setting,budget,reason in (("MAX_PAIRS",3,"pair limit"),("MAX_TOTAL_FRAGMENTS",1,"fragment inventory"),
                                       ("MAX_WORK",1,"work limit")):
            with self.subTest(setting=setting),patch("genomeloom.architecture_reconcile."+setting,budget):
                with self.assertRaisesRegex(ValueError,reason):
                    reconcile(a,a)

    def test_provenance_json_and_self_comparison(self):
        text="Segment 1 chr8 0 4\nCycle=1;Copy_count=3;Segments=1+\n"
        r=build_reconciliation(text,text,caller_a="A",caller_b="B",file_a="a.txt",file_b="b.txt",
                               raw_sha256_a="declared-prior-hash",**OPTS)
        self.assertTrue(r["identical_decoded_input_text"])
        self.assertEqual(r["inputs"]["A"]["raw_file_sha256"],"declared-prior-hash")
        self.assertEqual(r["inputs"]["A"]["decoded_text_sha256"],r["inputs"]["B"]["decoded_text_sha256"])
        self.assertEqual(r["summary"]["n_pairs"],1)
        self.assertEqual(r,json.loads(json.dumps(r,allow_nan=False)))


if __name__=="__main__":
    unittest.main()
