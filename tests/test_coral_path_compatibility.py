"""CoRAL explicit Path= records, using small invented coordinate fixtures."""
import unittest

from genomeloom.amplicons import parse_cycles
from genomeloom.unified_architecture import build_cycles_inventory
from validation.validate_unified_architecture import validate_cycles

DEFS = ("List of cycle segments\n"
        "Segment\t1\tchr1\t100\t149\n"
        "Segment\t2\tchr1\t150\t179\n"
        "Segment\t3\tchr2\t300\t309\n")
MIXED = DEFS + (
    "List of longest subpath constraints\n"
    "Path constraint 1\te1+:1,c2-:1,e3+:1\tSupport=19\tSatisfied\n"
    "List of extracted cycles/paths\n"
    "Path=1;Copy_count=3.437975511865803;Segments=0+,1+,2+,0-;Path_constraints_satisfied=\n"
    "Cycle=2;Copy_count=2.089638453904002;Segments=1+,3-;Path_constraints_satisfied=1\n"
    "Path=3;Copy_count=2.876370082978317;Segments=0+,1+,3-,2-,1-,0-\n"
)


class CoralPathCompatibilityTests(unittest.TestCase):
    def test_mixed_inventory_and_native_labels(self):
        data = parse_cycles(MIXED, source="CoRAL")
        self.assertEqual([p.id for p in data.paths], [1, 2, 3])
        self.assertEqual([p.source_record_type for p in data.paths], ["Path", "Cycle", "Path"])
        self.assertEqual([p.circular for p in data.paths], [False, True, False])
        self.assertEqual([p.length_bp for p in data.paths], [80, 60, 140])
        self.assertEqual(data.paths[0].source_tokens, ("0+", "1+", "2+", "0-"))
        self.assertEqual(data.paths[0].metadata, (("Path_constraints_satisfied", ""),))
        self.assertEqual(len(data.path_constraints), 1)
        self.assertEqual([(f.segment.id, f.orientation) for f in data.paths[2].fragments],
                         [(1, "+"), (3, "-"), (2, "-"), (1, "-")])
        self.assertEqual(data.paths[2].metadata, ())

    def test_unified_model_includes_original_path_fields(self):
        model = build_cycles_inventory(MIXED.encode(), caller="CoRAL",
            origin="0-based inclusive", origin_status="Exploratory assumption")
        self.assertEqual(model["n_paths"], 3)
        self.assertEqual(model["n_fragment_occurrences"], 8)
        first = model["paths"][0]
        self.assertEqual(first["native_metadata"]["source_record_type"], "Path")
        self.assertEqual(first["native_metadata"]["raw_fields"]["Path"], "1")
        self.assertNotIn("Cycle", first["native_metadata"]["raw_fields"])
        self.assertEqual(first["abundance"]["raw_values"], ["3.437975511865803"])
        self.assertEqual(first["geometry"]["oriented_junctions"], [])
        self.assertEqual(model["paths"][1]["native_metadata"]["source_record_type"], "Cycle")
        self.assertEqual(model["paths"][1]["native_metadata"]["raw_fields"]["Cycle"], "2")
        self.assertEqual(model["source"]["raw_text"], MIXED)

    def test_validator_replays_mixed_records_under_both_origins(self):
        replay = validate_cycles(MIXED.encode(), "CoRAL", "invented_cycles.txt")
        self.assertEqual(replay["n_paths"], 3)
        self.assertEqual(replay["n_fragment_occurrences"], 8)
        self.assertEqual(replay["origin_replays"], {"0-based inclusive": 3, "1-based inclusive": 3})

    def test_legacy_cycle_and_explicit_path_linear_geometry_match(self):
        for label in ("Cycle", "Path"):
            p = parse_cycles(DEFS + f"{label}=1;Copy_count=3;Segments=3-,0-,0+,1+").paths[0]
            self.assertEqual(p.source_record_type, label)
            self.assertFalse(p.circular)
            self.assertTrue(p.linear_path_rotated)
            self.assertEqual(p.length_bp, 60)
            self.assertEqual([(f.segment.id, f.orientation) for f in p.fragments], [(1,"+"),(3,"-")])

    def test_invalid_or_ambiguous_path_records_fail_closed(self):
        for record in (
            "Path=1;Copy_count=3;Segments=1+",
            "Path=1;Copy_count=3;Segments=0+,1+",
            "Path=1;Copy_count=3;Segments=0+,1+,0-,2+",
            "Path=1;Copy_count=3;Segments=0+,0-",
            "Path=1;Copy_count=3;Segments=0+,9+,0-",
            "Path=1;Copy_count=3;Segments=0+,1+,0-;Cycle=2",
            "Cycle=1;Copy_count=3;Segments=1+;Path=2",
            "Path=1;Copy_count=3;Segments=0+,1+,0-\nCycle=1;Copy_count=3;Segments=1+",
        ):
            with self.subTest(record=record), self.assertRaises(ValueError):
                parse_cycles(DEFS + record)


if __name__ == "__main__":
    unittest.main()
