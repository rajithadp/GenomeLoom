"""Synthetic-only regression tests for the opt-in evidence/depth review."""
from copy import deepcopy
import hashlib
import json
import unittest

from genomeloom.conditional_terminals import replay_conditional_terminals
from genomeloom.evidence_depth_review import (
    BACKGROUND, ZERO, _blocks, fit_profile, replay_evidence_depth_review,
)
from genomeloom.reference_run_search import ReferenceRunLimits, reconstruct_reference_runs


def raw(obj):
    return json.dumps(obj, sort_keys=True).encode()


def sha(b):
    return hashlib.sha256(b).hexdigest()


def fixture(*, cap=300, length=20_000, chains=True):
    def seg(sid, chrom, a, b):
        return dict(id=sid, chrom=chrom, start0=a, end0=b)
    def edge(jid, a, sa, b, sb, kind):
        return dict(id=jid, a=dict(segment=a, side=sa), b=dict(segment=b, side=sb), kind=kind)
    graph = dict(schema_version=1, sample="Invented", assembly="Synthetic",
                 coordinate_system="0-based half-open",
                 segments=[seg("X", "chr1", 0, length), seg("A", "chr1", length, 2*length),
                           seg("B", "chr2", 0, length)],
                 junctions=[edge("v", "A", "R", "B", "L", "variant")],
                 chains=[dict(id="C1", segments=["A+", "B+"], junctions=["v"])] if chains else [])
    depths = [dict(segment_id=s["id"], chrom=s["chrom"], start0=s["start0"], end0=s["end0"],
                   matched_alignment_bases=length*d, mean_matched_alignment_depth=d,
                   n_distinct_read_keys=d) for s, d in zip(graph["segments"], [4, 19, 19])]
    limits = ReferenceRunLimits(max_reference_runs=2, max_candidates=cap)
    def evidence(g, refs):
        return dict(graph=g, regions=[], segment_depth=deepcopy(depths),
                    junction_evidence=[dict(kind="variant", junction_id="v", n_distinct_read_keys=3)]+refs)
    baseline = dict(evidence=evidence(graph, []), report=reconstruct_reference_runs(graph, limits, regions=[]))
    ng = deepcopy(graph)
    ng["junctions"].append(edge("r", "X", "R", "A", "L", "reference"))
    refs = [dict(kind="reference", boundary_a=["chr1", length, "L"], boundary_b=["chr1", length, "R"],
                 n_contiguous_read_keys=0, n_bounded_only_read_keys=3, n_distinct_read_keys=3)]
    bounded = dict(evidence=evidence(ng, refs), report=reconstruct_reference_runs(ng, limits, regions=[]),
                   baseline_graph_sha256=baseline["report"]["graph_sha256"], input_coherent_sha256=sha(raw(baseline)))
    extra = replay_conditional_terminals(baseline, bounded, confirmed=True)
    extra.update(input_baseline_sha256=sha(raw(baseline)), input_bounded_sha256=sha(raw(bounded)))
    return tuple(map(raw, (baseline, bounded, extra)))


class EvidenceDepthReviewTests(unittest.TestCase):
    def test_exact_nonnegative_intercept_and_origin(self):
        result = fit_profile([0, 1, 2], [4, 19, 34], [10_000]*3)
        self.assertAlmostEqual(result["background_depth"], 4)
        self.assertAlmostEqual(result["amplification_scale"], 15)
        self.assertAlmostEqual(result[BACKGROUND], 0)
        self.assertGreater(result[ZERO], 0)
        result = fit_profile([1, 2, 3], [1, 3, 5], [10_000]*3)
        self.assertEqual(result["background_depth"], 0)
        self.assertAlmostEqual(result[BACKGROUND], result[ZERO])

    def test_boundary_constant_missing_and_nonfinite(self):
        result = fit_profile([0, 1, 2], [30, 20, 10], [10_000]*3)
        self.assertEqual(result["status"], "No_positive_amplification_in_fit")
        self.assertEqual(result["amplification_scale"], 0)
        result = fit_profile([1, 1, 1], [4, 19, 34], [10_000]*3)
        self.assertEqual(result["status"], "Constant_multiplicity_unidentifiable")
        self.assertIsNone(result["background_depth"])
        self.assertEqual(fit_profile([], [], [])["status"], "No_eligible_positive_depth")
        self.assertEqual(fit_profile([0, 0], [1, 2], [10_000]*2)["status"], "No_assessed_candidate_segments")
        with self.assertRaises(ValueError):
            fit_profile([1], [float("nan")], [10_000])

    def test_ties_chain_priority_and_anchor(self):
        def row(cid, chains, value):
            return dict(candidate_id=cid, matched_chains=chains, depth_fit={ZERO: value})
        rows = [row("Z", 3, .9), row("A", 2, 0), row("B", 2, .75e-12), row("C", 2, 1.5e-12)]
        result = _blocks(rows, "chain_then_depth_zero")
        self.assertEqual([x["candidate_ids"] for x in result["groups"]], [["Z"], ["A", "B"], ["C"]])
        self.assertEqual([(x["first_position"], x["last_position"]) for x in result["groups"]], [(1, 1), (2, 3), (4, 4)])
        self.assertEqual(_blocks(rows+[row("N", None, 0)], "chain_then_depth_zero")["status"],
                         "Not_assessed_incomplete_chain_comparison")
        self.assertEqual(_blocks(rows+[dict(candidate_id="U", matched_chains=2, depth_fit={})],
                                 "chain_then_depth_zero")["status"], "Not_assessed_incomplete_depth_comparison")

    def test_replay_preserves_primary_and_supplemental_under_cap(self):
        for cap in (1, 300):
            with self.subTest(cap=cap):
                b, e, c = fixture(cap=cap)
                r = replay_evidence_depth_review(b, e, c, confirmed=True)
                self.assertEqual(r["input_report_sha256"], {"baseline":sha(b), "bounded":sha(e), "conditional":sha(c)})
                self.assertEqual(r["original_candidates_removed"], 0)
                self.assertEqual(r["graph_sha256"], json.loads(e)["report"]["graph_sha256"])
                self.assertFalse(r["source_rankings_modified"])
                self.assertFalse(r["evaluation_truth_accessed"])
                opens = r["review"]["open"]
                self.assertEqual(opens["n_candidates"], 2)
                self.assertEqual([x["pool"] for x in opens["candidates"]], ["primary", "supplemental"])
                primary_id = json.loads(e)["report"]["open_candidates"][0]["id"]
                self.assertEqual(opens["candidates"][0]["candidate_id"], primary_id)
                self.assertEqual(opens["candidates"][0]["source_report_rank"], 1)
                self.assertEqual(len(opens["evidence_groups"]), 1)
                self.assertEqual(len(opens["evidence_groups"][0]["candidate_ids"]), 2)
                groups = opens["policies"]["chain_then_depth_zero"]["groups"]
                self.assertEqual(groups[0]["candidate_ids"], [opens["candidates"][1]["candidate_id"]])
                self.assertEqual(groups[1]["candidate_ids"], [primary_id])
                self.assertEqual(r["review"]["circular"]["policies"]["chain_then_depth_zero"]["status"],
                                 "No_emitted_candidates")

    def test_circular_replay_and_length_weighted_proportional_fit(self):
        from genomeloom.local_profile_fit import proportional_fit
        b, _, _ = fixture()
        baseline = json.loads(b)
        graph = baseline["evidence"]["graph"]
        graph["junctions"].append(dict(id="v2", a=dict(segment="B", side="R"),
                                       b=dict(segment="A", side="L"), kind="variant"))
        baseline["evidence"]["junction_evidence"].append(dict(kind="variant", junction_id="v2", n_distinct_read_keys=3))
        limits = ReferenceRunLimits(max_reference_runs=2)
        baseline["report"] = reconstruct_reference_runs(graph, limits, regions=[])
        bounded = deepcopy(baseline)
        bounded.update(baseline_graph_sha256=baseline["report"]["graph_sha256"], input_coherent_sha256=sha(raw(baseline)))
        extra = replay_conditional_terminals(baseline, bounded, confirmed=True)
        extra.update(input_baseline_sha256=sha(raw(baseline)), input_bounded_sha256=sha(raw(bounded)))
        result = replay_evidence_depth_review(*map(raw, (baseline, bounded, extra)), confirmed=True)
        circles = result["review"]["circular"]
        self.assertEqual(circles["n_candidates"], 1)
        row = circles["candidates"][0]
        expected = proportional_fit(row["primitive_multiplicity_profile"], result["observations"])
        self.assertAlmostEqual(row["depth_fit"][ZERO], expected["relative_squared_residual"], places=12)
        self.assertEqual(circles["policies"]["chain_then_depth_zero"]["groups"][0]["candidate_ids"], [row["candidate_id"]])
        # Different overall multiplicity scales give the same fitted residuals.
        one = fit_profile([0, 1, 2], [4, 19, 34], [10_000, 20_000, 30_000])
        two = fit_profile([0, 2, 4], [4, 19, 34], [10_000, 20_000, 30_000])
        self.assertAlmostEqual(one[ZERO], two[ZERO], places=12)
        self.assertAlmostEqual(one[BACKGROUND], two[BACKGROUND], places=12)

    def test_missing_chain_and_short_segment_abstention(self):
        r = replay_evidence_depth_review(*fixture(chains=False), confirmed=True)
        policies = r["review"]["open"]["policies"]
        self.assertEqual(policies["chain_then_depth_zero"]["status"], "Not_assessed_incomplete_chain_comparison")
        self.assertEqual(policies["depth_zero"]["status"], "Grouped_emitted_candidates")
        r = replay_evidence_depth_review(*fixture(length=100), confirmed=True)
        policies = r["review"]["open"]["policies"]
        self.assertEqual(policies["chain_then_depth_zero"]["status"], "Not_assessed_incomplete_depth_comparison")
        self.assertEqual(policies["chain_only"]["status"], "Grouped_emitted_candidates")

    def test_opt_in_and_tamper(self):
        b, e, c = fixture()
        with self.assertRaises(ValueError):
            replay_evidence_depth_review(b, e, c)
        with self.assertRaisesRegex(ValueError, "provenance"):
            replay_evidence_depth_review(b, e+b" ", c, confirmed=True)
        changed = json.loads(c)
        changed["report"]["open_candidates"][0]["id"] = "tampered"
        with self.assertRaisesRegex(ValueError, "conditional report mismatch"):
            replay_evidence_depth_review(b, e, raw(changed), confirmed=True)


if __name__ == "__main__":
    unittest.main()
