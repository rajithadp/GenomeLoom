"""Non-UI regression checks for the project dashboard."""
import unittest

from genomeloom.amplicons import parse_cycles
from genomeloom.breakpoint_graph import parse_graph
from genomeloom.dashboard_data import (
    summarize_amplicon, allocation_display_values, project_profile_overview,
)
from genomeloom.integrated_report import build_amplicon_report
from genomeloom.graph_consistency import GraphIndex, audit_path
from genomeloom.copy_number_flow import audit_copy_number_flow
import test_project_inputs as fixture

TWO_PATHS = fixture.CYCLES + "Cycle=2;Copy_count=2;Segments=1+,1+\n"


class DashboardDataTests(unittest.TestCase):
    def overview(self, text=TWO_PATHS, graph_text=fixture.GRAPH):
        cycles = parse_cycles(text, source="AmpliconArchitect", assembly="GRCh37")
        graph = parse_graph(graph_text, assembly="GRCh37")
        return summarize_amplicon(cycles,graph,"fixture_cycles.txt"), cycles, graph

    def test_exact_existing_audit_and_report_equivalence(self):
        overview, cycles, graph = self.overview()
        self.assertEqual(overview["n_paths"],2)
        self.assertEqual(overview["n_cyclic"],2)
        self.assertEqual(overview["n_linear"],0)
        self.assertEqual(overview["n_graph_consistent"],2)
        self.assertEqual(overview["path_summaries"],
                         [audit_path(GraphIndex(graph),"fixture_cycles.txt",p)[0] for p in cycles.paths])
        self.assertEqual(overview["flow_summary"],audit_copy_number_flow(cycles,graph,"fixture_cycles.txt")[0])
        for path_id in (1,2):
            with self.subTest(path_id=path_id):
                report = build_amplicon_report(TWO_PATHS,fixture.GRAPH,cycles_file="fixture_cycles.txt",
                                               graph_file="fixture_graph.txt",assembly="GRCh37",path_id=path_id)
                self.assertEqual(overview["path_summaries"], report["structure"]["all_path_summaries"])
                self.assertEqual(overview["flow_summary"], report["flow"]["summary"])
        self.assertEqual(overview["path_summaries"][1]["length_bp"],100)
        self.assertEqual(overview["path_summaries"][1]["n_fragments"],2)
        self.assertEqual(allocation_display_values(overview),
                         dict(overallocated_review=0,sequence_capacity_covered_ratio=0.875))

    def test_discrepancies_do_not_become_zero_allocation(self):
        overview, _, _ = self.overview(TWO_PATHS.replace("chr8","chr9"))
        self.assertEqual(overview["n_graph_consistent"],0)
        self.assertIsNone(overview["flow_summary"])
        self.assertTrue(overview["flow_error"])
        self.assertEqual(allocation_display_values(overview),
                         dict(overallocated_review=None,sequence_capacity_covered_ratio=None))

    def test_pathless_and_missing_sequence_graph(self):
        overview, _, _ = self.overview("Interval 1 chr8 100 149\n")
        self.assertEqual(overview["n_paths"],0)
        self.assertIsNone(overview["n_graph_consistent"])
        self.assertFalse(overview["path_summaries"])
        self.assertIsNone(allocation_display_values(overview)["overallocated_review"])
        # A graph with no sequence edges is recognized but cannot support allocation.
        without_sequence = "\n".join(l for l in fixture.GRAPH.splitlines() if not l.startswith("sequence\t")) + "\n"
        overview, _, _ = self.overview(TWO_PATHS,without_sequence)
        self.assertIsNone(overview["flow_summary"])
        self.assertIn("No reported sequence edges",overview["flow_error"])

    def test_negative_graph_capacity_not_displayed_as_physical_capacity(self):
        overview, _, _ = self.overview(graph_text=fixture.GRAPH.replace("\t8\t","\t-8\t"))
        self.assertIsNotNone(overview["flow_summary"])
        self.assertGreater(overview["flow_summary"]["n_negative_capacity_groups"],0)
        self.assertEqual(allocation_display_values(overview),
                         dict(overallocated_review=None,sequence_capacity_covered_ratio=None))

    def test_classifier_raw_row_and_changed_checksum(self):
        f = fixture.ProjectTests()
        f.setUp()
        self.addCleanup(f.doCleanups)
        project = f.activate()
        result = project_profile_overview(project)
        self.assertEqual(result["status"],"Matched")
        self.assertEqual(result["reported_row"]["ecDNA+"],"Positive")
        self.assertEqual(result["reported_row"]["BFB+"],"None detected")
        self.assertNotIn("FAN+",result["reported_row"])
        self.assertEqual(result["raw_file_sha256"],project["profile_sha256"])
        self.assertEqual(project_profile_overview(f.activate(profile_id=None))["status"],"Not_requested")
        f.profile.write_text(fixture.HEADER+fixture.ROW.replace("Positive","None detected"))
        changed = project_profile_overview(project)
        self.assertEqual(changed["status"],"Not_assessed")
        self.assertIsNone(changed["reported_row"])
        self.assertIn("changed",changed["error"])


if __name__ == "__main__":
    unittest.main()
