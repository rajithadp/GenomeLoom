"""Independent short-span and canonicalization checks for path comparison."""
from collections import Counter
import itertools
import json
import random
import unittest

from genomeloom.amplicons import parse_cycles
from genomeloom.architecture_compare import (
    Span, normalize_path, canonical_path, least_rotation, compare_paths, build_comparison,
)


def path(spec, *, cyclic=True, origin=0, count=3):
    """Build a fixture from (chrom, half-open start, half-open end, strand)."""
    text="".join(f"Segment {i} {chrom} {a+origin} {b-1+origin}\n"
                 for i,(chrom,a,b,_) in enumerate(spec,1))
    seq=",".join(f"{i}{s}" for i,(*_,s) in enumerate(spec,1))
    if not cyclic:
        seq="0+,"+seq+",0-"
    return parse_cycles(text+f"Cycle=1;Copy_count={count};Segments={seq}\n").paths[0]


def compare(a,b,**kw):
    opts=dict(origin_a="0-based inclusive",origin_b="0-based inclusive",
              assembly_a="GRCh37",assembly_b="GRCh37",sample_a="Fixture",sample_b="Fixture",confirmed=True)
    return compare_paths(a,b,**dict(opts,**kw))


def reverse(spec):
    return [(c,a,b,"-" if s=="+" else "+") for c,a,b,s in reversed(spec)]


def base_seq(spec):
    """Independent tiny-fixture oracle: expand every traversed reference base."""
    out=[]
    for c,a,b,s in spec:
        out.extend((c,k,s) for k in (range(a,b) if s=="+" else range(b-1,a-1,-1)))
    return tuple(out)


def brute_canonical(seq,cyclic):
    rev=tuple((c,k,"-" if s=="+" else "+") for c,k,s in reversed(seq))
    if cyclic:
        return min(x[i:]+x[:i] for x in (seq,rev) for i in range(len(x)))
    return min(seq,rev)


class ArchitectureCompareTests(unittest.TestCase):
    def test_least_rotation_exhaustive(self):
        for n in range(1,8):
            for seq in itertools.product(range(3),repeat=n):
                self.assertEqual(least_rotation(seq),min(seq[i:]+seq[:i] for i in range(n)))

    def test_rotation_reverse_origin_and_split_across_closure(self):
        a=[("chr8",100,200,"+"),("chr11",300,350,"-")]
        b=[("chr8",100,150,"-"),("chr11",300,350,"+"),("chr8",150,200,"-")]
        r=compare(path(a),path(b,origin=1,count=10),origin_b="1-based inclusive")
        m=r["metrics"]
        self.assertTrue(m["exact_normalized_traversal"])
        self.assertEqual(m["shared_unique_reference_bp"],150)
        self.assertEqual(m["shared_multiplicity_bp"],150)
        self.assertEqual(m["A_normalized_blocks"],2)
        self.assertEqual(m["B_normalized_blocks"],2)
        self.assertEqual(m["shared_junction_occurrences"],2)
        self.assertEqual(r["path_B"]["reported_copy_count"],10)
        self.assertEqual(len(r["path_B"]["original_fragments"]),3)

    def test_linear_not_rotation_and_topology_difference(self):
        a=[("chr8",0,10,"+"),("chr11",0,5,"+")]
        self.assertTrue(compare(path(a,cyclic=False),path(reverse(a),cyclic=False))["metrics"]["exact_normalized_traversal"])
        self.assertFalse(compare(path(a,cyclic=False),path(a[::-1],cyclic=False))["metrics"]["exact_normalized_traversal"])
        self.assertFalse(compare(path(a),path(a,cyclic=False))["metrics"]["same_reported_topology"])

    def test_repeated_traversal_and_copy_count_not_confused(self):
        a=[("chr8",100,200,"+")]
        r=compare(path(a),path(a+a,count=1))
        m=r["metrics"]
        self.assertEqual(m["unique_reference_jaccard"],1)
        self.assertEqual(m["multiplicity_jaccard"],.5)
        self.assertEqual(m["shared_unique_junctions"],1)
        self.assertEqual(m["shared_junction_occurrences"],1)
        self.assertEqual(m["B_junction_occurrences"],2)
        self.assertFalse(m["exact_normalized_traversal"])
        self.assertFalse(m["junction_multiset_equal"])

    def test_same_junction_multiset_can_hide_order_difference(self):
        a,b,c,d=[("chr8",i*10,i*10+5,"+") for i in range(4)]
        r=compare(path([a,b,a,c,a,d]),path([a,c,a,b,a,d]))
        self.assertTrue(r["metrics"]["junction_multiset_equal"])
        self.assertEqual(r["metrics"]["multiplicity_jaccard"],1)
        self.assertFalse(r["metrics"]["exact_normalized_traversal"])

    def test_distinct_chromosomes_and_partial_overlap(self):
        a=[("chr8",0,10,"+"),("chr8",5,15,"-")]
        b=[("chr8",8,20,"+"),("8",0,10,"+")]
        m=compare(path(a),path(b))["metrics"]
        self.assertEqual(m["A_unique_reference_bp"],15)
        self.assertEqual(m["B_unique_reference_bp"],22)
        self.assertEqual(m["shared_unique_reference_bp"],7)
        self.assertEqual(m["shared_multiplicity_bp"],7)

    def test_merge_only_collinear_and_empty_junction_jaccard(self):
        a=[("chr8",0,5,"+"),("chr8",5,10,"+")]
        b=[("chr8",0,10,"+")]
        m=compare(path(a,cyclic=False),path(b,cyclic=False))["metrics"]
        self.assertTrue(m["exact_normalized_traversal"])
        self.assertIsNone(m["junction_set_jaccard"])
        self.assertEqual(normalize_path(path(a,cyclic=False),"0-based inclusive"),(Span("chr8",0,10,"+"),))
        for spec in (a[::-1], [a[0],("chr8",5,10,"-")], [a[0],("chr8",6,10,"+")]):
            self.assertEqual(len(normalize_path(path(spec,cyclic=False),"0-based inclusive")),2)

    def test_random_small_base_level_oracle(self):
        rng=random.Random(144)
        for i in range(200):
            a=[(rng.choice(("chr8","chr11")),k,k+rng.randint(1,5),rng.choice(("+","-")))
               for k in (rng.randint(0,8) for _ in range(rng.randint(1,5)))]
            if i%2==0:
                spec=reverse(a) if i%4==0 else a[:]
                b=[]
                for c,x,y,s in spec:
                    if y-x>1:
                        h=x+1
                        pieces=[(c,x,h,s),(c,h,y,s)]
                        b.extend(pieces if s=="+" else pieces[::-1])
                    else:
                        b.append((c,x,y,s))
                cut=rng.randrange(len(b))
                b=b[cut:]+b[:cut]
            else:
                b=a[:]+[a[0]]
                rng.shuffle(b)
            r=compare(path(a),path(b))
            sa,sb=base_seq(a),base_seq(b)
            ca=Counter((c,k) for c,k,_ in sa)
            cb=Counter((c,k) for c,k,_ in sb)
            m=r["metrics"]
            self.assertEqual(m["exact_normalized_traversal"],brute_canonical(sa,True)==brute_canonical(sb,True))
            self.assertEqual(m["shared_unique_reference_bp"],len(ca.keys() & cb.keys()))
            self.assertEqual(m["shared_multiplicity_bp"],sum((ca & cb).values()))

    def test_compatibility_and_bad_coordinate(self):
        a=path([("chr8",0,5,"+")])
        for kw in (dict(confirmed=False),dict(sample_b="Other"),dict(sample_b=None),
                   dict(assembly_b="GRCh38"),dict(origin_a=None),dict(origin_a="1-based inclusive")):
            with self.subTest(kw=kw),self.assertRaises(ValueError):
                compare(a,a,**kw)

    def test_build_provenance_json(self):
        a="Segment 1 chr8 0 4\nCycle=1;Copy_count=3;Segments=1+\n"
        b=a.replace("Cycle=1","Cycle=7")
        r=build_comparison(a,b,path_a_id=1,path_b_id=7,assembly_a="GRCh37",assembly_b="GRCh37",
            sample_a="Fixture",sample_b="Fixture",confirmed=True,caller_a="A",caller_b="B",
            file_a="a.txt",file_b="b.txt",origin_a="0-based inclusive",origin_b="0-based inclusive")
        self.assertTrue(r["metrics"]["exact_normalized_traversal"])
        self.assertNotEqual(r["inputs"]["A"]["decoded_text_sha256"],r["inputs"]["B"]["decoded_text_sha256"])
        self.assertEqual(r["path_B"]["path_id"],7)
        self.assertIsNone(r["inputs"]["A"]["raw_file_sha256"])
        self.assertEqual(r,json.loads(json.dumps(r,allow_nan=False)))
