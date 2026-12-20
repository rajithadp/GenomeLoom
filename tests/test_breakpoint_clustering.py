"""Clustering from actual detailed records, including a tiny indexed BAM."""
from collections import Counter
import json
from pathlib import Path
import tempfile
import unittest

from genomeloom.bam_reconstruction import (
    Region, EvidenceSettings, observed_record, build_graph_from_records,
    build_graph_from_bam, reconstruct_bam_regions,
)
from genomeloom.breakpoint_clustering import cluster_variant_links, project_link
from genomeloom.junction_evidence import alignment_from_cigar
from genomeloom.reconstruction_engine import reconstruct

REGIONS = (Region("chr7", 0, 1000),)


def pair(x, y, sides=("L","R")):
    return tuple(sorted((("chr7", x, sides[0]), ("chr7", y, sides[1]))))


def detail_specs():
    # r3 crosses two nearby original junctions. Its support is counted once.
    # Modal exact pair is (100 L, 300 R), with one weaker pair (101 L, 301 R).
    for name, parts in (
        ("r1", [(100,300),(100,300)]),
        ("r2", [(100,300),(100,300)]),
        ("r3", [(100,300),(100,301),(101,300)]),
        ("r4", [(100,301),(101,300)]),
        # Nearby opposite orientation must not join the head-to-tail group.
    ):
        qlen = sum(b-a for a,b in parts)
        offset = 0
        aligns = []
        for a,b in parts:
            n=b-a
            cigar=(f"{offset}S" if offset else "")+f"{n}M"
            if qlen-offset-n:
                cigar+=f"{qlen-offset-n}S"
            aligns.append(alignment_from_cigar("chr7",a+1,"+",cigar,60))
            offset+=n
        for i,a in enumerate(aligns):
            sa="".join(f"{b.chrom},{b.start0+1},{b.strand},{b.cigar},60,0;"
                       for j,b in enumerate(aligns) if i!=j)
            yield ("RG",name),a,i==0,sa


def build(tolerance):
    settings=EvidenceSettings(breakpoint_tolerance_bp=tolerance)
    rows=[observed_record(k,a,p,s,settings) for k,a,p,s in detail_specs()]
    return build_graph_from_records(rows,REGIONS,sample="Invented",assembly="Synthetic",settings=settings)


class ClusteringTests(unittest.TestCase):
    def test_strongest_observed_pair_and_union(self):
        support={pair(100,300):{"a","b","c"},pair(101,301):{"c","d"}}
        mapping, cs=cluster_variant_links(support,REGIONS,2)
        self.assertEqual(len(cs),1)
        self.assertEqual(mapping[pair(101,301)],pair(100,300))
        self.assertEqual(cs[0]["keys"],{"a","b","c","d"})
        self.assertEqual(project_link(pair(101,301)[1],pair(101,301)[0],
                                     pair(101,301),pair(100,300)),pair(100,300)[::-1])

    def test_no_transitive_chaining_and_both_endpoints(self):
        support={pair(100,300):{"a","b"},pair(108,308):{"c","d","e"},
                 pair(116,316):{"f"},pair(100,330):{"g"}}
        mapping, cs=cluster_variant_links(support,REGIONS,10)
        self.assertEqual(len(cs),3)
        self.assertEqual(mapping[pair(100,300)],pair(108,308))
        self.assertNotEqual(mapping[pair(116,316)],mapping[pair(108,308)])
        for c in cs:
            a,b,d,e=c["bounds"]
            self.assertLessEqual(max(b-a,e-d),10)
        other, _=cluster_variant_links(dict(reversed(list(support.items()))),REGIONS,10)
        self.assertEqual(mapping,other)

    def test_orientation_regions_coincident(self):
        support={pair(100,300):{"a"},pair(101,301,("R","L")):{"b"},
                 pair(100,100,("R","R")):{"c"},pair(100,101,("R","R")):{"d"}}
        _, cs=cluster_variant_links(support,REGIONS,5)
        self.assertEqual(len(cs),4)
        support={pair(100,300):{"a"},pair(104,300):{"b"}}
        _, cs=cluster_variant_links(support,(Region("chr7",0,102),Region("chr7",103,1000)),5)
        self.assertEqual(len(cs),2)

    def test_threshold_applied_after_grouping(self):
        # Neither exact pair reaches threshold four, but their union does.
        # Shared read keys do not inflate support.
        settings=EvidenceSettings(breakpoint_tolerance_bp=2,min_variant_read_keys=4)
        rows=[observed_record(k,a,p,s,settings) for k,a,p,s in detail_specs()]
        ev=build_graph_from_records(rows,REGIONS,sample="Invented",assembly="Synthetic",settings=settings)
        self.assertEqual(ev["diagnostics"]["accepted_variant_links"],1)
        c=ev["breakpoint_clustering"]["clusters"][0]
        self.assertEqual(c["n_distinct_read_keys"],4)
        self.assertEqual(c["n_read_pair_observations"],5)
        self.assertEqual(c["n_exact_pairs"],2)
        self.assertEqual(c["boundary_a"],["chr7",100,"L"])
        self.assertEqual(c["boundary_b"],["chr7",300,"R"])
        self.assertTrue(c["accepted"])
        self.assertEqual(c["endpoint_spans_bp"],[1,1])

    def test_graph_geometry_and_actual_bam_replay(self):
        exact, grouped=build(0),build(2)
        self.assertNotIn("breakpoint_clustering",exact)
        self.assertNotIn("breakpoint_tolerance_bp",exact["settings"])
        self.assertEqual(exact["diagnostics"]["accepted_variant_links"],2)
        self.assertEqual(grouped["diagnostics"]["accepted_variant_links"],1)
        self.assertEqual([(s["start0"],s["end0"]) for s in grouped["graph"]["segments"]],
                         [(0,100),(100,300),(300,1000)])
        self.assertEqual(len(grouped["chain_evidence"]),1)
        self.assertEqual(grouped["chain_evidence"][0]["n_distinct_read_keys"],4)
        self.assertEqual(reconstruct(grouped["graph"])["n_candidates"],1)
        self.assertEqual(grouped,json.loads(json.dumps(grouped)))
        try:
            import pysam
        except ImportError:
            self.skipTest("pysam unavailable")
        with tempfile.TemporaryDirectory() as tmp:
            raw=Path(tmp)/"raw.bam"; bam=Path(tmp)/"test.bam"
            hdr={"HD":{"SO":"unsorted"},"SQ":[{"SN":"chr7","LN":1000}],"RG":[{"ID":"RG","SM":"Invented","PL":"ONT"}]}
            with pysam.AlignmentFile(str(raw),"wb",header=hdr) as out:
                for key,a,primary,sa in detail_specs():
                    r=pysam.AlignedSegment(out.header)
                    r.query_name=key[1];r.flag=0 if primary else 2048
                    r.reference_id=0;r.reference_start=a.start0;r.mapping_quality=60
                    r.query_sequence="A"*a.qlength;r.cigarstring=a.cigar
                    r.set_tag("RG",key[0]);r.set_tag("SA",sa);out.write(r)
            pysam.sort("-o",str(bam),str(raw));pysam.index(str(bam))
            result=reconstruct_bam_regions(bam,REGIONS,sample="Invented",assembly="Synthetic",
                confirmed=True,settings=EvidenceSettings(breakpoint_tolerance_bp=2))
            self.assertEqual(result["n_candidates"],1)
            for k in ("graph","segment_depth","junction_evidence","chain_evidence","breakpoint_clustering"):
                self.assertEqual(result["bam_evidence"][k],grouped[k])
            self.assertIn("projected",result["scope"])
            baseline=reconstruct_bam_regions(bam,REGIONS,sample="Invented",assembly="Synthetic",confirmed=True)
            from validation.validate_breakpoint_clustering import compare
            comparison=compare(bam,baseline,Path(tmp)/"sensitivity",(2,5))
            self.assertEqual([r["tolerance_bp"] for r in comparison],[0,2,5])
            self.assertEqual([r["tiny_segments"] for r in comparison],[2,0,0])
            self.assertEqual([r["accepted_variants"] for r in comparison],[2,1,1])


    def test_invalid_tolerance(self):
        for v in (-1,101,True,2.5):
            with self.assertRaises(ValueError):
                EvidenceSettings(breakpoint_tolerance_bp=v).validate()
