"""Non-destructive supplemental inventory, provenance and budget regressions."""
from copy import deepcopy
import hashlib
import json
import unittest

from genomeloom.reference_run_search import ReferenceRunLimits, reconstruct_reference_runs
from genomeloom.conditional_terminals import replay_conditional_terminals
from genomeloom.supplemental_terminals import replay_supplemental_terminals


def raw(x):
    return json.dumps(x,sort_keys=True).encode()


def sha(x):
    return hashlib.sha256(x).hexdigest()


def fixture(cap=300, with_new_edge=True):
    def seg(sid, chrom, a, b):
        return dict(id=sid,chrom=chrom,start0=a,end0=b)
    def edge(jid,a,side_a,b,side_b,kind):
        return dict(id=jid,a=dict(segment=a,side=side_a),b=dict(segment=b,side=side_b),kind=kind)
    g = dict(schema_version=1,sample="Invented",assembly="Synthetic",
             coordinate_system="0-based half-open",
             segments=[seg("X","chr1",0,100),seg("A","chr1",100,200),seg("B","chr2",0,100)],
             junctions=[edge("v","A","R","B","L","variant")],chains=[])
    limits = ReferenceRunLimits(max_reference_runs=2,max_candidates=cap)
    def evidence(graph,refs):
        return dict(graph=graph,regions=[],segment_depth=[],junction_evidence=refs)
    baseline = dict(evidence=evidence(g,[]),report=reconstruct_reference_runs(g,limits,regions=[]))
    ng = deepcopy(g)
    refs = []
    if with_new_edge:
        ng["junctions"].append(edge("r","X","R","A","L","reference"))
        refs.append(dict(kind="reference",boundary_a=["chr1",100,"L"],boundary_b=["chr1",100,"R"],
                         n_contiguous_read_keys=0,n_bounded_only_read_keys=3,n_distinct_read_keys=3))
    bounded = dict(evidence=evidence(ng,refs),
                   report=reconstruct_reference_runs(ng,limits,regions=[]),
                   baseline_graph_sha256=baseline["report"]["graph_sha256"],
                   input_coherent_sha256=sha(raw(baseline)))
    conditional = replay_conditional_terminals(baseline,bounded,confirmed=True)
    conditional.update(input_baseline_sha256=sha(raw(baseline)),input_bounded_sha256=sha(raw(bounded)))
    return tuple(map(raw,(baseline,bounded,conditional)))


class SupplementalTerminalTests(unittest.TestCase):
    def test_primary_complete_and_shared_ids_deduplicated(self):
        base, bounded, conditional = fixture()
        result = replay_supplemental_terminals(base,bounded,conditional,confirmed=True)
        self.assertEqual(result["primary"],json.loads(bounded))
        counts = result["inventory"]
        self.assertEqual(counts["primary_opens"],1)
        self.assertEqual(counts["conditional_source_opens"],2)
        self.assertEqual(counts["shared_opens"],1)
        self.assertEqual(counts["supplemental_distinct_opens"],1)
        self.assertEqual(counts["supplemental_with_conditional_endpoint"],1)
        self.assertEqual(counts["combined_distinct_opens"],2)
        extra = result["supplemental"]["additions"][0]
        self.assertNotIn(extra["candidate"]["id"],result["supplemental"]["shared_primary_open_ids"])
        self.assertGreaterEqual(extra["conditional_report_rank"],1)
        self.assertEqual(result["input_report_sha256"]["conditional"],sha(conditional))

    def test_truncation_cannot_hide_primary(self):
        base,bounded,conditional = fixture(cap=1)
        result = replay_supplemental_terminals(base,bounded,conditional,confirmed=True)
        self.assertEqual(result["primary"],json.loads(bounded))
        counts = result["inventory"]
        self.assertEqual(counts["primary_not_emitted_by_conditional"],1)
        self.assertEqual(counts["primary_omitted_from_combined"],0)
        self.assertEqual(counts["combined_distinct_opens"],2)
        accounting = result["open_search_accounting"]
        self.assertEqual(accounting["primary_status"],"Complete_within_declared_bounds")
        self.assertEqual(accounting["conditional_status"],"Truncated")
        self.assertEqual(accounting["sum_of_independent_open_candidate_caps"],2)
        self.assertEqual(accounting["recorded_open_expansions_total"],
                         accounting["primary_expansions"]+accounting["conditional_expansions"])

    def test_empty_supplement_does_not_change_primary(self):
        base,bounded,conditional = fixture(with_new_edge=False)
        r = replay_supplemental_terminals(base,bounded,conditional,confirmed=True)
        self.assertEqual(r["primary"],json.loads(bounded))
        self.assertEqual(r["inventory"]["supplemental_distinct_opens"],0)
        self.assertEqual(r["supplemental"]["additions"],[])

    def test_explicit_opt_in_and_byte_provenance(self):
        b,e,c = fixture()
        with self.assertRaises(ValueError):
            replay_supplemental_terminals(b,e,c)
        with self.assertRaisesRegex(ValueError,"provenance"):
            replay_supplemental_terminals(b,e+b" ",c,confirmed=True)

    def test_tampered_conditional_report_rejected(self):
        b,e,c = fixture()
        bad = json.loads(c)
        bad["report"]["open_candidates"][0]["id"] = "tampered"
        with self.assertRaisesRegex(ValueError,"conditional report mismatch"):
            replay_supplemental_terminals(b,e,raw(bad),confirmed=True)


if __name__ == "__main__":
    unittest.main()
