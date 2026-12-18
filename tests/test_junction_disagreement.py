"""Invented fixtures; exact oriented junction incidence, not caller accuracy."""
import copy
import json
import random
import unittest
from collections import Counter

from genomeloom.amplicon_matching import PROVENANCE
from genomeloom.junction_disagreement import build_junction_disagreement
from genomeloom.unified_architecture import build_cycles_inventory, build_decoil_inventory

# Source intervals are interpreted as 0-based inclusive for AA/CoRAL.
DEFS = ("Segment 1 chr1 10 19\n"
        "Segment 2 chr2 30 39\n"
        "Segment 3 chr1 20 29\n"
        "Segment 4 chr1 10 14\n"
        "Segment 5 chr1 15 19\n")


def cycles(caller, records, name="fixture_cycles.txt", origin="0-based inclusive", **opts):
    return build_cycles_inventory((DEFS+records).encode(),caller=caller,file_name=name,
        assembly=opts.get("assembly","Synthetic"),sample=opts.get("sample","Invented"),
        origin=origin,origin_status="Exploratory assumption" if origin else "Unresolved")


def build(a,b,**opts):
    return build_junction_disagreement(a,b,
        **dict(dict(specimen_pairing=PROVENANCE[0],acknowledged=True),**opts))


def edge_key(report, edge):
    nodes={n["node_id"]:(n["chrom"],n["boundary0"],n["retained_side"])
           for n in report["nodes"]}
    return nodes[edge["node_A"]],nodes[edge["node_B"]]


class JunctionDisagreementTests(unittest.TestCase):
    def test_exact_rotation_reverse_split_and_caller_native_abundance(self):
        a=cycles("AmpliconArchitect","Cycle=1;Copy_count=3.500;Segments=1+,2-\n")
        # Same cyclic traversal, reversed and split 1 across closure.
        b=cycles("CoRAL","Cycle=1;Copy_count=77;Segments=4-,2+,5-\n")
        r=build([a],[b])
        self.assertTrue(r["exploratory"])
        self.assertEqual(r["summary"]["n_shared_reported_junctions"],2)
        self.assertEqual(r["summary"]["n_A_only_reported_junctions"],0)
        self.assertEqual(r["summary"]["n_B_only_reported_junctions"],0)
        self.assertEqual(r["paths"][0]["abundance"]["raw_values"],["3.500"])
        self.assertEqual(r["paths"][1]["abundance"]["raw_values"],["77"])
        self.assertEqual(r["paths"][1]["closure_type"],"Collinear continuation")
        self.assertEqual(r["paths"][1]["n_collinear_transitions"],1)
        self.assertEqual(sum(o["circular_closure"] for e in r["edges"] for o in e["occurrences"]),1)
        self.assertEqual(json.loads(json.dumps(r,allow_nan=False)),r)

    def test_repeated_junctions_nonunique_paths_and_qualified_source_ids(self):
        a=cycles("AmpliconArchitect","Cycle=1;Copy_count=1;Segments=1+,2-,1+,2-\n",name="a1")
        a2=cycles("AmpliconArchitect","Cycle=1;Copy_count=2;Segments=1+,2-\n",name="a2")
        b=cycles("CoRAL","Cycle=1;Copy_count=8;Segments=1+,2-\n")
        r=build([a2,a],[b])
        self.assertEqual([p["path_key"] for p in r["paths"]],["A1:1","A2:1","B1:1"])
        for edge in r["edges"]:
            self.assertEqual((edge["A_occurrences"],edge["B_occurrences"]),(3,1))
            self.assertEqual((edge["A_path_count"],edge["B_path_count"]),(2,1))
            self.assertEqual(len(edge["occurrences"]),4)
        self.assertEqual(build([a,a2],[b]),r)

    def test_oriented_self_loop_and_linear_no_closure(self):
        a=cycles("AmpliconArchitect","Cycle=1;Copy_count=1;Segments=0+,1+,1-,0-\n")
        b=cycles("CoRAL","Path=1;Copy_count=2;Segments=0+,1+,2+,0-\n")
        r=build([a],[b])
        self.assertEqual(r["summary"]["n_edges"],2)
        self.assertEqual(r["summary"]["n_A_only_reported_junctions"],1)
        self.assertEqual(r["summary"]["n_B_only_reported_junctions"],1)
        self.assertTrue(any(e["node_A"]==e["node_B"] for e in r["edges"]))
        self.assertTrue(all(not o["circular_closure"] for e in r["edges"] for o in e["occurrences"]))

    def test_zero_junction_path_and_empty_inventory_not_absence(self):
        a=cycles("AmpliconArchitect","Cycle=1;Copy_count=1;Segments=1+\n")
        b=cycles("CoRAL","Path=1;Copy_count=2;Segments=0+,1+,3+,0-\n")
        r=build([a],[b])
        self.assertEqual(r["summary"]["n_A_only_reported_junctions"],1)
        self.assertEqual(r["paths"][1]["n_junction_occurrences"],0)
        empty=build_cycles_inventory(b"Interval 1 chr1 1 20\n",
            caller="CoRAL",assembly="Synthetic",sample="Invented",origin="0-based inclusive",
            origin_status="Exploratory assumption")
        r=build([a],[empty])
        self.assertIsNone(r["summary"]["n_A_only_reported_junctions"])
        self.assertEqual(r["summary"]["n_not_assessed_junctions"],1)
        self.assertEqual(r["edges"][0]["relationship"],"Not assessed against empty path inventory")

    def test_decoil_adapter_and_compound_id_preserved(self):
        a=cycles("AmpliconArchitect","Cycle=1;Copy_count=1;Segments=1+,2-\n")
        data=(b"#chr\tstart\tend\tcirc_id\tfragment_id\tstrand\tcoverage\testimated_proportions\n"
              b"chr1\t10\t20\t0\t93.101\t+\t500\t239\n"
              b"chr2\t30\t40\t0\t8\t-\t400\t239\n")
        b=build_decoil_inventory(data,assembly="Synthetic",sample="Invented",
            origin="0-based half-open",origin_status="Exploratory assumption")
        r=build([a],[b])
        self.assertEqual(r["summary"]["n_shared_reported_junctions"],2)
        self.assertTrue(any(o["from_fragment_id"]=="93.101" for e in r["edges"] for o in e["occurrences"]))
        self.assertNotIn("parsed_copy_count",r["paths"][1]["abundance"])
        self.assertEqual(r["paths"][1]["native_id"],"0")

    def test_explicit_compatibility_and_corrupt_inventory_rejected(self):
        a=cycles("AmpliconArchitect","Cycle=1;Copy_count=1;Segments=1+\n")
        b=cycles("CoRAL","Cycle=1;Copy_count=1;Segments=1+\n")
        bad=copy.deepcopy(b)
        bad["paths"][0]["geometry"]["oriented_junctions"][0]["occurrences"]=2
        for x,y,opts in (
            ([a],[b],{"acknowledged":False}),
            ([a],[a],{}),
            ([a,a],[b],{}),
            ([a],[bad],{}),
            ([a],[cycles("CoRAL","Cycle=1;Copy_count=1;Segments=1+\n",origin=None)],{}),
            ([a],[cycles("CoRAL","Cycle=1;Copy_count=1;Segments=1+\n",assembly="GRCh38")],{}),
            ([a],[cycles("CoRAL","Cycle=1;Copy_count=1;Segments=1+\n",sample="Other")],
                 {"specimen_pairing":PROVENANCE[1]}),
        ):
            with self.subTest(opts=opts),self.assertRaises(ValueError):
                build(x,y,**opts)

    def test_independent_random_small_base_traversal_oracle(self):
        # Expand only invented tiny paths. Consecutive reference bases in the
        # same direction are not breakpoint transitions. Preserve repeats.
        coords={1:("chr1",10,20),2:("chr2",30,40),3:("chr1",20,30),
                4:("chr1",10,15),5:("chr1",15,20)}
        rng=random.Random(137)
        def oracle(tokens,circular):
            bases=[]
            for ident,strand in tokens:
                c,x,y=coords[ident]
                bases.extend((c,k,strand) for k in (range(x,y) if strand=="+" else range(y-1,x-1,-1)))
            edges=Counter()
            for u,v in zip(bases,bases[1:]+(bases[:1] if circular else [])):
                c,k,s=u
                d,l,t=v
                if c==d and s==t and l-k==(1 if s=="+" else -1):
                    continue
                exit=(c,k+1,"L") if s=="+" else (c,k,"R")
                entry=(d,l,"R") if t=="+" else (d,l+1,"L")
                edges[tuple(sorted((exit,entry)))]+=1
            return edges
        for i in range(120):
            items=[]
            expected=[]
            for caller in ("AmpliconArchitect","CoRAL"):
                tokens=[(rng.randrange(1,6),rng.choice(("+","-"))) for _ in range(rng.randrange(1,7))]
                circular=rng.choice((True,False))
                spec=",".join(f"{n}{s}" for n,s in tokens)
                if not circular:
                    spec="0+,"+spec+",0-"
                items.append(cycles(caller,f"Cycle=1;Copy_count=3;Segments={spec}\n"))
                expected.append(oracle(tokens,circular))
            report=build([items[0]],[items[1]])
            for side,oracle_counts in zip(("A","B"),expected):
                actual={edge_key(report,e):e[side+"_occurrences"] for e in report["edges"] if e[side+"_occurrences"]}
                self.assertEqual(actual,oracle_counts)


if __name__=="__main__":
    unittest.main()
