"""Tests for independently generated graph walks; no external caller or BAM."""
from copy import deepcopy
import json
import unittest
from unittest.mock import patch

from genomeloom.reconstruction_engine import (
    SearchLimits, canonical_cycle, demo_graph, reconstruct, reconstruct_bytes,
)
from validation.validate_genomeloom_reconstruction import signatures,oracle,validate


L=SearchLimits(max_occurrences=4,max_segment_occurrences=2)


class ReconstructionTests(unittest.TestCase):
    def test_synthetic_ground_truth_and_independent_oracle(self):
        r,checks=validate()
        self.assertEqual(len(checks),31)
        self.assertTrue(all(c["validation_pass"] for c in checks))
        self.assertEqual(r["n_candidates"],3)

    def test_simple_circle_with_reference_edge_and_open_branch(self):
        g=demo_graph()
        g["chains"]=[]
        g["segments"][1].update(chrom="chr8",start0=11000,end0=11700)
        g["junctions"][0].update(b={"segment":"B","side":"L"},kind="reference")
        g["junctions"][1].update(a={"segment":"B","side":"R"})
        del g["junctions"][3]
        r=reconstruct(g,L)
        self.assertEqual(r["n_candidates"],1)
        self.assertEqual(signatures(r),{(("A","+","AB"),("B","+","BA"))})
        self.assertEqual(r["candidates"][0]["variant_junction_occurrences"],1)
        self.assertIsNone(r["candidates"][0]["chain_compatibility"]["n_matched_chains"])

    def test_foldback_ports_and_single_fragment_circle(self):
        g=demo_graph()
        g["segments"]=g["segments"][:1]
        g["chains"]=[]
        def j(name,a,b):
            return dict(id=name,a=dict(segment="A",side=a),b=dict(segment="A",side=b),kind="variant")
        g["junctions"]=[j("left","L","L"),j("right","R","R")]
        r=reconstruct(g,SearchLimits(max_occurrences=2,max_segment_occurrences=2))
        self.assertEqual(r["n_candidates"],1)
        self.assertEqual(signatures(r),{(("A","+","right"),("A","-","left"))})
        g["junctions"]=[j("circle","L","R")]
        r=reconstruct(g,L)
        self.assertEqual(r["n_candidates"],1)
        self.assertEqual(r["candidates"][0]["fragment_occurrences"],1)
        self.assertGreater(r["search"]["periodic_laps_skipped"],0)

    def test_chain_wrap_and_capacity_status(self):
        g=demo_graph()
        g["chains"]=[dict(id="wrap",segments=["C+","A+","B-"],junctions=["CA","AB"])]
        r=reconstruct(g,L)
        self.assertEqual(r["chain_comparison"]["assignments"][0]["candidate_ids"],
                         [r["candidates"][0]["id"]])
        self.assertEqual(r["candidates"][0]["traversal_length_bp"],3500)
        del g["segments"][0]["capacity"]
        g["junctions"][0]["capacity"]=0
        r=reconstruct(g,L)
        self.assertEqual(r["candidates"][0]["capacity"]["status"],"Partial")
        self.assertEqual(r["candidates"][0]["capacity"]["known_capacity_ceiling"],0)
        with patch("genomeloom.reconstruction_engine.MAX_CHAIN_WORK",1):
            r=reconstruct(g,L)
        self.assertEqual(r["chain_comparison"]["status"],"Not_assessed_work_limit")
        self.assertTrue(all(c["chain_compatibility"]["n_matched_chains"] is None for c in r["candidates"]))

    def test_equal_multiplicity_alternative_order_discriminated_by_chain(self):
        g=demo_graph()
        g["segments"].append(dict(id="D",chrom="chr16",start0=40000,end0=40700))
        g["junctions"] += [
            dict(id="AD",a=dict(segment="A",side="R"),b=dict(segment="D",side="L"),kind="variant"),
            dict(id="DA",a=dict(segment="D",side="R"),b=dict(segment="A",side="L"),kind="variant"),
        ]
        g["chains"]=[dict(id="phase_B_to_C",segments=["B-","A+","C+"],junctions=["BA","AC"])]
        r=reconstruct(g,SearchLimits(6,3))
        equal=[c for c in r["candidates"] if c["segment_multiplicities"]=={"A":3,"B":1,"C":1,"D":1}]
        self.assertEqual(len(equal),2)
        self.assertEqual(equal[0]["junction_multiplicities"],equal[1]["junction_multiplicities"])
        self.assertEqual(equal[0]["traversal_length_bp"],equal[1]["traversal_length_bp"])
        self.assertEqual(sorted(c["chain_compatibility"]["n_matched_chains"] for c in equal),[0,1])
        self.assertNotEqual(equal[0]["id"],equal[1]["id"])

    def test_limits_and_no_candidates_distinct(self):
        g=demo_graph()
        r=reconstruct(g,SearchLimits(4,2,1,100000))
        self.assertEqual(r["search"]["status"],"Truncated")
        self.assertEqual(r["search"]["stop_reason"],"Candidate_limit")
        self.assertEqual(r["n_candidates"],1)
        r=reconstruct(g,SearchLimits(4,2,300,1))
        self.assertEqual(r["search"]["stop_reason"],"Expansion_limit")
        self.assertEqual(r["search"]["expansions"],1)
        r=reconstruct(g,SearchLimits(1,1))
        self.assertEqual(r["n_candidates"],0)
        self.assertEqual(r["search"]["status"],"Complete_within_declared_bounds")
        for limits in (SearchLimits(0),SearchLimits(33),SearchLimits(4,0),
                       SearchLimits(4,2,501),SearchLimits(4,2,300,True)):
            with self.subTest(limits=limits),self.assertRaises(ValueError):
                reconstruct(g,limits)

    def test_invalid_graphs(self):
        def modify(fn):
            g=demo_graph()
            fn(g)
            return g
        cases=[
            modify(lambda g:g["segments"][2].update(start0=10500)),
            modify(lambda g:g["segments"][0].update(end0=10000)),
            modify(lambda g:g["segments"][0].update(start0=True)),
            modify(lambda g:g["segments"][0].update(capacity=float("inf"))),
            modify(lambda g:g["segments"][0].update(capacity=-1)),
            modify(lambda g:g["junctions"].append(deepcopy(g["junctions"][0]))),
            modify(lambda g:g["junctions"][0].update(kind="reference")),
            modify(lambda g:g["junctions"][0]["a"].update(segment="unknown")),
            modify(lambda g:g["chains"][0].update(junctions=["AC","BA"])),
            modify(lambda g:g["chains"].append(deepcopy(g["chains"][0]))),
            modify(lambda g:g.update(coordinate_system="inclusive")),
        ]
        for graph in cases:
            with self.subTest(graph=graph),self.assertRaises(ValueError):
                reconstruct(graph,L)
        for raw in (b'{"sample":"x","sample":"y"}',b'{"v":NaN}',b'bad',b'',b'[]'):
            with self.subTest(raw=raw),self.assertRaises(ValueError):
                reconstruct_bytes(raw,L)

    def test_reverse_and_rotation_invariance(self):
        states=(("A","+"),("B","-"),("A","+"),("C","+"))
        edges=("AB","BA","AC","CA")
        key=canonical_cycle(states,edges)
        for k in range(4):
            self.assertEqual(canonical_cycle(states[k:]+states[:k],edges[k:]+edges[:k]),key)
        reverse=(("C","-"),("A","-"),("B","+"),("A","-"))
        self.assertEqual(canonical_cycle(reverse,("AC","BA","AB","CA")),key)

    def test_raw_checksum_and_no_input_mutation(self):
        import hashlib
        g=demo_graph()
        before=deepcopy(g)
        r=reconstruct(g,L)
        self.assertEqual(g,before)
        raw=json.dumps(g,indent=3).encode()
        q=reconstruct_bytes(raw,L)
        self.assertEqual(r["candidates"],q["candidates"])
        self.assertEqual(q["source_raw_sha256"],hashlib.sha256(raw).hexdigest())
        self.assertEqual(q["source_graph"],g)
        self.assertEqual(q["graph_sha256"],r["graph_sha256"])


if __name__=="__main__":
    unittest.main()
