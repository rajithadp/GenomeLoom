"""Synthetic-only tests for the terminal boundary proposal sidecar."""
from copy import deepcopy
import json
import unittest

import numpy as np

from genomeloom.terminal_localisation import POLICIES, review_terminal_hypotheses


def fixture():
    # The unique depth maximum is at 100; two weaker coordinates have
    # identical minima across windows and stronger query-end evidence.
    n = 5
    cuts = np.array([100, 200, 300, 400, 500])
    grid = {
        "chrom": np.array("chr1"), "start0": np.array(0), "end0": np.array(600),
        "cut_positions0": cuts, "window_sizes_bp": np.array([1000, 5000, 20000]),
        "log2_right_over_left": np.array([
            [3., 4., 5.], [2., 4., 3.], [4., 2., 3.], [1., 1., 1.], [5., 8., 0.],
        ]),
        "left_ambiguous_reference_bases": np.zeros((n, 3), dtype=np.int64),
        "right_ambiguous_reference_bases": np.zeros((n, 3), dtype=np.int64),
    }
    for side in ("L", "R"):
        grid[f"{side}_alignment_centre_events"] = np.array([10, 11, 12, 13, 14])
        grid[f"{side}_query_centre_events"] = np.array([0, 4, 4, 3, 5])
        grid[f"{side}_query_left_control_events"] = np.array([0, 1, 1, 3, 0])
        grid[f"{side}_query_right_control_events"] = np.array([0, 2, 2, 1, 0])
    h = {
        "hypothesis_id": "invented",
        "chrom": "chr1",
        "side": "L",
        "lower_cut0_inclusive": 100,
        "upper_cut0_inclusive": 500,
        "candidate_members": [
            {"candidate_id": "candidate-A", "endpoint": "first", "interval_method": "run"},
            {"candidate_id": "candidate-A", "endpoint": "first", "interval_method": "atom"},
        ],
    }
    return h, grid


def run(h, g):
    return review_terminal_hypotheses("Synthetic", [h], [g])[0]


def coordinates(result, policy):
    return [p["coordinate0"] for p in result["policies"][policy]["coordinate_hypotheses"]]


class TerminalLocalisationTests(unittest.TestCase):
    def test_exact_frozen_policy_examples(self):
        h, g = fixture()
        result = run(h, g)
        self.assertEqual(coordinates(result, "depth_only"), [100])
        self.assertEqual(coordinates(result, "depth_peak_corroboration"), [])
        self.assertEqual(coordinates(result, "query_conditioned_depth"), [200, 300])
        self.assertEqual(result["grid_coordinates"], 5)
        self.assertEqual(result["positive_grid_coordinates"], 4)
        self.assertEqual(result["corroborated_grid_coordinates"], 2)
        self.assertEqual(result["policies"]["query_conditioned_depth"]["tie_count"], 2)
        self.assertEqual(result["policies"]["depth_peak_corroboration"]["status"],
                         "Abstain_preserve_original_interval")
        p = result["policies"]["depth_only"]["coordinate_hypotheses"][0]
        self.assertEqual(p["consensus_score"], 3.0)
        self.assertEqual(p["directional_log2_contrast"], [3., 4., 5.])
        self.assertEqual(p["directional_alignment_events"], 10)
        self.assertEqual(p["directional_query_end_events"], 0)
        self.assertEqual(p["query_end_control_events"], [0, 0])
        self.assertTrue(p["at_interval_edge"])
        self.assertFalse(p["query_corroborated"])

    def test_all_exact_ties_kept_but_near_ties_not_merged(self):
        h, g = fixture()
        g["log2_right_over_left"][0] = [2., 3., 4.]
        self.assertEqual(coordinates(run(h, g), "depth_only"), [100, 200, 300])
        g["log2_right_over_left"][0, 0] = np.nextafter(2., 3.)
        self.assertEqual(coordinates(run(h, g), "depth_only"), [100])

    def test_right_side_uses_signed_contrast_and_right_events(self):
        h, g = fixture()
        h["side"] = "R"
        self.assertEqual(coordinates(run(h, g), "depth_only"), [])
        g["log2_right_over_left"] *= -1
        g["R_query_centre_events"][0] = 9
        result = run(h, g)
        for policy in POLICIES:
            self.assertEqual(coordinates(result, policy), [100])
        self.assertEqual(result["policies"]["depth_only"]["coordinate_hypotheses"][0]
                         ["directional_query_end_events"], 9)

    def test_incomplete_nonfinite_and_nonpositive_windows_excluded(self):
        h, g = fixture()
        g["log2_right_over_left"][:] = [
            [np.nan, 99., 99.], [99., np.inf, 99.],
            [-1., 99., 99.], [99., 0., 99.], [1., 1., 1.]
        ]
        result = run(h, g)
        self.assertEqual(result["positive_grid_coordinates"], 1)
        self.assertEqual(coordinates(result, "depth_only"), [500])
        json.dumps(result, allow_nan=False)
        g["log2_right_over_left"][4, 0] = -1
        result = run(h, g)
        for policy in POLICIES:
            self.assertEqual(coordinates(result, policy), [])
            self.assertEqual(result["policies"][policy]["tie_count"], 0)
            self.assertEqual(result["policies"][policy]["status"],
                             "Abstain_preserve_original_interval")

    def test_ambiguous_reference_and_unavailable_control_only_gate_query_policies(self):
        h, g = fixture()
        g["L_query_centre_events"][0] = 8
        g["left_ambiguous_reference_bases"][0, 2] = 1
        g["L_query_left_control_events"][1] = -1
        g["right_ambiguous_reference_bases"][2, 0] = -1
        result = run(h, g)
        self.assertEqual(coordinates(result, "depth_only"), [100])
        self.assertFalse(result["policies"]["depth_only"]["coordinate_hypotheses"][0]
                         ["reference_windows_unambiguous"])
        self.assertEqual(coordinates(result, "depth_peak_corroboration"), [])
        self.assertEqual(coordinates(result, "query_conditioned_depth"), [])

    def test_inclusive_edges_and_single_cut(self):
        h, g = fixture()
        h["lower_cut0_inclusive"] = 200
        h["upper_cut0_inclusive"] = 300
        result = run(h, g)
        for policy in POLICIES:
            self.assertEqual(coordinates(result, policy), [200, 300])
            self.assertTrue(all(p["at_interval_edge"] for p in result["policies"][policy]
                                ["coordinate_hypotheses"]))
        h["upper_cut0_inclusive"] = 200
        result = run(h, g)
        self.assertEqual(result["original_interval_width_bp"], 0)
        self.assertEqual(result["grid_coordinates"], 1)
        self.assertEqual(coordinates(result, "depth_only"), [200])

    def test_preservation_order_members_and_nonmutation(self):
        h, g = fixture()
        h2 = deepcopy(h)
        h2["hypothesis_id"] = "second"
        h2["candidate_members"].reverse()
        original_h = deepcopy([h, h2])
        original_g = {key: value.copy() for key, value in g.items()}
        result = review_terminal_hypotheses("Synthetic", [h, h2], [g])
        self.assertEqual([r["hypothesis_id"] for r in result], ["invented", "second"])
        for r, source in zip(result, original_h):
            self.assertEqual(r["candidate_members"], source["candidate_members"])
            self.assertEqual(r["original_lower_cut0_inclusive"], source["lower_cut0_inclusive"])
            self.assertEqual(r["original_upper_cut0_inclusive"], source["upper_cut0_inclusive"])
        result[0]["candidate_members"][0]["candidate_id"] = "changed"
        self.assertEqual([h, h2], original_h)
        for key in g:
            np.testing.assert_array_equal(g[key], original_g[key])
        self.assertEqual(review_terminal_hypotheses("No_regions", [], []), [])

    def test_bad_interval_and_missing_exact_edge_rejected(self):
        h, g = fixture()
        for lower, upper in [(200, 100), (100.5, 500), (110, 500), (-1, 500)]:
            changed = dict(h, lower_cut0_inclusive=lower, upper_cut0_inclusive=upper)
            with self.subTest(lower=lower, upper=upper), self.assertRaises(ValueError):
                run(changed, g)
        with self.assertRaises(ValueError):
            run(dict(h, side="unknown"), g)

    def test_grid_association_and_duplicate_hypothesis_validation(self):
        h, g = fixture()
        with self.assertRaises(ValueError):
            run(dict(h, chrom="chr2"), g)
        with self.assertRaises(ValueError):
            review_terminal_hypotheses("Synthetic", [h], [g, g])
        with self.assertRaises(ValueError):
            review_terminal_hypotheses("Synthetic", [h, h], [g])
        other = dict(g, chrom=np.array("chr2"))
        self.assertEqual(review_terminal_hypotheses("Synthetic", [h], [other, g]),
                         [run(h, g)])

    def test_invalid_grid_shape_order_and_window_policy(self):
        h, g = fixture()
        for key, value in [
            ("cut_positions0", np.array([100, 300, 200, 400, 500])),
            ("cut_positions0", np.array([100, 200, 200, 400, 500])),
            ("window_sizes_bp", np.array([1000, 5000, 10000])),
            ("log2_right_over_left", np.zeros((5, 2))),
            ("L_query_centre_events", np.zeros(4, dtype=int)),
            ("right_ambiguous_reference_bases", np.zeros((5, 2), dtype=int)),
        ]:
            with self.subTest(key=key), self.assertRaises(ValueError):
                run(h, dict(g, **{key: value}))


if __name__ == "__main__":
    unittest.main()
