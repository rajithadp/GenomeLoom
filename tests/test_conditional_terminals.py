"""Unit tests of open DFS endpoint mechanics and the truth-free port derivation."""
from copy import deepcopy
from types import SimpleNamespace
import unittest

from genomeloom.reference_run_search import (
    ReferenceRunLimits, _search, _conditional_end_states, reconstruct_reference_runs,
)
from genomeloom.topology_competition import canonical_open
from genomeloom.conditional_terminals import conditional_ports, replay_conditional_terminals


def linear_fixture():
    # X --> A --variant--> B. The old exposed A:L becomes connected.
    segments = {s: object() for s in "XAB"}
    junctions = {"r": SimpleNamespace(kind="reference"),
                 "v": SimpleNamespace(kind="variant")}
    adj = {("X", "+"): [( ("A", "+"), "r")],
           ("A", "-"): [( ("X", "-"), "r")],
           ("A", "+"): [( ("B", "+"), "v")],
           ("B", "-"): [( ("A", "-"), "v")]}
    return segments, junctions, adj


class ConditionalTerminalTests(unittest.TestCase):
    def test_connected_port_can_end_or_continue_in_both_orientations(self):
        s, j, a = linear_fixture()
        limits = ReferenceRunLimits(max_reference_runs=2)
        original, starts, stats = _search(s, j, a, limits, False)
        default, default_starts, default_stats = _search(s, j, a, limits, False, conditional_ends=())
        self.assertEqual((original, starts, stats), (default, default_starts, default_stats))
        ends = _conditional_end_states(s, a, [("A", "L")])
        self.assertEqual(ends, {("A", "-")})
        opt, opt_starts, opt_stats = _search(s, j, a, limits, False, conditional_ends=ends)
        short = canonical_open((("A", "+"), ("B", "+")), ("v",))
        long = canonical_open((("X", "+"), ("A", "+"), ("B", "+")), ("r", "v"))
        self.assertEqual(set(original), {long})
        self.assertEqual(set(opt), {short, long})
        self.assertIn(("A", "+"), opt_starts)
        self.assertEqual(opt_stats["status"], "Complete_within_declared_bounds")
        self.assertEqual(opt_stats["duplicate_walks"], 2)  # one reverse traversal per path
        self.assertEqual(_search(s, j, a, limits, True)[0], [])

    def test_invalid_or_already_exposed_ports(self):
        s, _, a = linear_fixture()
        for ports in ([('Z','L')], [('A','X')], [('X','L')], [('A','L'),('A','L')]):
            with self.subTest(ports=ports), self.assertRaises(ValueError):
                _conditional_end_states(s, a, ports)

    def test_prefix_and_continuation_can_coexist(self):
        # Both canonical walks start at A+. The short walk ends on the
        # conditional B:R; the extended walk has a reference token there.
        segments = {s: object() for s in "ABC"}
        junctions = {"v": SimpleNamespace(kind="variant"), "r": SimpleNamespace(kind="reference")}
        adj = {("A","+"):[(("B","+"),"v")], ("B","-"):[(("A","-"),"v")],
               ("B","+"):[(("C","+"),"r")], ("C","-"):[(("B","-"),"r")]}
        opt, _, stats = _search(segments,junctions,adj,ReferenceRunLimits(2),False,
            conditional_ends=_conditional_end_states(segments,adj,[("B","R")]))
        self.assertEqual(len(opt),2)
        self.assertEqual([len(t) for t in opt],[2,3])
        self.assertEqual(stats["status"],"Complete_within_declared_bounds")

    def test_candidate_budget_preserved(self):
        s, j, a = linear_fixture()
        limits = ReferenceRunLimits(max_reference_runs=2, max_candidates=1)
        found, _, stats = _search(s, j, a, limits, False, conditional_ends={("A","-")})
        self.assertEqual(len(found), 1)
        self.assertEqual(stats["status"], "Truncated")
        self.assertEqual(stats["stop_reason"], "Candidate_limit")

    def test_full_report_and_frozen_replay(self):
        def seg(sid, chrom, a, b):
            return dict(id=sid, chrom=chrom, start0=a, end0=b)
        def edge(jid, a, sa, b, sb, kind):
            return dict(id=jid, a=dict(segment=a, side=sa), b=dict(segment=b, side=sb), kind=kind)
        g = dict(schema_version=1, sample="Invented", assembly="Synthetic",
                 coordinate_system="0-based half-open",
                 segments=[seg("X","chr1",0,100),seg("A","chr1",100,200),seg("B","chr2",0,100)],
                 junctions=[edge("v","A","R","B","L","variant")],chains=[])
        limits = ReferenceRunLimits(2)
        def evidence(graph, refs):
            return dict(graph=graph, regions=[], segment_depth=[], junction_evidence=refs)
        original = dict(evidence=evidence(g,[]), report=reconstruct_reference_runs(g,limits,regions=[]))
        ng = deepcopy(g)
        ng["junctions"].append(edge("r","X","R","A","L","reference"))
        refs = [dict(kind="reference",boundary_a=["chr1",100,"L"],boundary_b=["chr1",100,"R"],
                     n_contiguous_read_keys=0,n_bounded_only_read_keys=3,n_distinct_read_keys=3)]
        bounded = dict(evidence=evidence(ng,refs),
                       report=reconstruct_reference_runs(ng,limits,regions=[]),
                       baseline_graph_sha256=original["report"]["graph_sha256"])
        prev = deepcopy(bounded)
        with self.assertRaises(ValueError):
            replay_conditional_terminals(original,bounded)
        result = replay_conditional_terminals(original,bounded,confirmed=True)
        self.assertEqual(bounded,prev)
        self.assertEqual(result["policy"]["ports"],[["A","L"],["X","R"]])
        report = result["report"]
        self.assertEqual(report["n_open_candidates"],2)
        self.assertEqual(report["exposed_ports"],bounded["report"]["exposed_ports"])
        self.assertEqual(report["circular_candidates"],bounded["report"]["circular_candidates"])
        self.assertEqual(result["comparison"]["not_emitted_original_open_count"],0)
        self.assertTrue(any("Conditional" in c["terminal_eligibility"].values()
                            for c in report["open_candidates"]))
        self.assertNotIn("terminal_policy", bounded["report"])
        self.assertEqual(reconstruct_reference_runs(ng,limits,regions=[]),bounded["report"])

    def test_truth_free_consumed_port_derivation(self):
        port = dict(segment="A", side="L", chrom="chr1", position0=100)
        base = dict(evidence=dict(graph=dict(segments=[{"id":"A"}],sample="S",assembly="Synthetic",
                    coordinate_system="0-based half-open"), segment_depth=[], regions=[], junction_evidence=[]),
                    report=dict(exposed_ports=[port]))
        bounded = deepcopy(base)
        bounded["report"]["exposed_ports"] = []
        bounded["evidence"]["junction_evidence"] = [dict(kind="reference", boundary_a=["chr1",100,"L"],
            boundary_b=["chr1",100,"R"], n_contiguous_read_keys=0, n_bounded_only_read_keys=3,
            n_distinct_read_keys=3)]
        self.assertEqual(conditional_ports(base, bounded)["ports"], [["A","L"]])
        bad = deepcopy(bounded)
        bad["evidence"]["junction_evidence"] = []
        with self.assertRaises(ValueError):
            conditional_ports(base, bad)
        bad = deepcopy(bounded)
        bad["evidence"]["junction_evidence"][0]["n_contiguous_read_keys"] = 1
        with self.assertRaises(ValueError):
            conditional_ports(base, bad)


if __name__ == "__main__":
    unittest.main()
