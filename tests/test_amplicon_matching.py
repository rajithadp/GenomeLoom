"""No additional dependencies: synthetic coordinate/overlap regression checks."""
import random
import unittest

from genomeloom.amplicon_matching import (
    ORIGINS, PROVENANCE, build_amplicon_matching, intersection_bp, parse_footprint,
)


def graph(*intervals, offset=0):
    return ("SequenceEdge: example\n" + "".join(
        f"sequence\t{c}:{s+offset}-\t{c}:{e-1+offset}+\t1\t2\t999\t3\n"
        for c, s, e in intervals
    ) + "BreakpointEdge: example\nPath constraint\tunused\n").encode()


def compare(a, b, **kwargs):
    args = dict(caller_a="AA", caller_b="CoRAL", sample_a="Cell line",
                sample_b="Cell line", assembly_a="Synthetic", assembly_b="Synthetic",
                origin_a=ORIGINS[0], origin_b=ORIGINS[0],
                provenance=PROVENANCE[0], origin_confirmed=False, confirmed=True)
    args.update(kwargs)
    return build_amplicon_matching(a, b, **args)


class MatchingTests(unittest.TestCase):
    def test_merge_duplicates_and_adjacent(self):
        f = parse_footprint("a", graph(("chr1", 1, 5), ("chr1", 1, 5),
                           ("chr1", 4, 8), ("chr1", 8, 9), ("chr2", 0, 1)), ORIGINS[0])
        self.assertEqual(f.intervals, (("chr1", 1, 9), ("chr2", 0, 1)))
        self.assertEqual(f.length_bp, 9)
        self.assertEqual(f.sequence_edges, 5)

    def test_origin_conversion(self):
        a = parse_footprint("a", graph(("chr1", 0, 5)), ORIGINS[0])
        b = parse_footprint("b", graph(("chr1", 0, 5), offset=1), ORIGINS[1])
        self.assertEqual(intersection_bp(a, b), 5)

    def test_no_aliasing_or_genomic_gap_fill(self):
        a = parse_footprint("a", graph(("chr1", 1, 4), ("chr1", 6, 8)), ORIGINS[0])
        b = parse_footprint("b", graph(("1", 1, 8), ("chr1", 4, 6)), ORIGINS[0])
        self.assertEqual(intersection_bp(a, b), 0)

    def test_many_to_one_and_isolated_records(self):
        a = {"A4": graph(("chr8", 0, 10)), "A7": graph(("chr8", 12, 14)),
             "A6": graph(("chr9", 0, 10))}
        b = {"B3": graph(("chr8", 0, 20)), "B7": graph(("chr2", 10, 20))}
        r = compare(a, b)
        self.assertEqual(r["summary"]["n_pairs"], 6)
        self.assertEqual(r["summary"]["n_positive_links"], 2)
        groups = {g["relationship"]: g for g in r["groups"]}
        self.assertEqual(groups["Many-to-one"]["A_graphs"], ["A4", "A7"])
        self.assertEqual(groups["Unmatched A"]["A_graphs"], ["A6"])
        self.assertEqual(groups["Unmatched B"]["B_graphs"], ["B7"])
        self.assertEqual(r["origin_status"], "Exploratory assumptions")
        self.assertEqual(r["specimen_pairing"], PROVENANCE[0])

    def test_indirect_component_does_not_invent_direct_edge(self):
        a = {"A1": graph(("chr1", 0, 10)), "A2": graph(("chr1", 10, 20))}
        b = {"B1": graph(("chr1", 5, 15)), "B2": graph(("chr1", 15, 20))}
        r = compare(a, b)
        self.assertEqual(r["groups"][0]["relationship"], "Many-to-many")
        self.assertEqual(r["groups"][0]["positive_links"], 3)
        self.assertEqual(r["pairs"][1]["shared_bp"], 0)

    def test_invalid_input(self):
        with self.assertRaises(ValueError):
            parse_footprint("empty", b"SequenceEdge: x\n", ORIGINS[0])
        with self.assertRaises(ValueError):
            parse_footprint("bad", graph(("chr1", 0, 1)), ORIGINS[1])
        g = {"a": graph(("chr1", 0, 1))}
        for kwargs in ({"confirmed": False}, {"assembly_b": "GRCh38"},
                       {"provenance": PROVENANCE[1], "sample_b": "Other"}):
            with self.subTest(kwargs=kwargs), self.assertRaises(ValueError):
                compare(g, g, **kwargs)

    def test_independent_per_base_oracle(self):
        rng = random.Random(12)
        for i in range(50):
            inputs = []
            for side in range(2):
                intervals = []
                for _ in range(8):
                    s = rng.randrange(20)
                    intervals.append((rng.choice(["chr1", "chr2"]), s, s+rng.randrange(1, 6)))
                inputs.append(intervals)
            a, b = inputs
            sa, sb = ({(c, p) for c, s, e in spans for p in range(s, e)}
                      for spans in inputs)
            row = compare({"a": graph(*a)}, {"b": graph(*b)})["pairs"][0]
            with self.subTest(i=i):
                self.assertEqual(row["A_unique_bp"], len(sa))
                self.assertEqual(row["B_unique_bp"], len(sb))
                self.assertEqual(row["shared_bp"], len(sa & sb))
                self.assertEqual(row["jaccard"], len(sa & sb)/len(sa | sb))


if __name__ == "__main__":
    unittest.main()
