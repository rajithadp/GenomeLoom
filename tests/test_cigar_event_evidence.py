"""Hand-computed oriented I/D geometry, support and baseline invariance."""
import json
from pathlib import Path
import tempfile
import unittest
import zipfile

from genomeloom.bam_reconstruction import (
    EvidenceSettings, Region, observed_record, build_graph_from_records,
    reconstruct_bam_regions,
)
from genomeloom.cigar_event_evidence import internal_events,audit_cigar_events
from genomeloom.junction_evidence import alignment_from_cigar,parse_sa_entry

SETTINGS=EvidenceSettings()
REGIONS=(Region("chr8",100,2000),)


def row(name,cigar,pos=201,strand="+",primary=True,rg="RG",sa="",mapq=60):
    return observed_record((rg,name),alignment_from_cigar("chr8",pos,strand,cigar,mapq),
                           primary,sa,SETTINGS)


def audit(rows,**kwargs):
    r=audit_cigar_events(rows,REGIONS,sample="Invented",assembly="Synthetic",**kwargs)
    assert json.loads(json.dumps(r,allow_nan=False))==r
    return r


class CigarEventsTests(unittest.TestCase):

    def test_exact_coordinates_reverse_and_clipping(self):
        for strand in ("+","-"):
            a=alignment_from_cigar("chr8",201,strand,"10H20S40M60D25=5X70I50M15S5H",60)
            d,i=list(internal_events(a))
            self.assertEqual((d.start0,d.end0,d.length_bp),(240,300,60))
            self.assertEqual(d.deletion_boundaries,(("chr8",240,"R"),("chr8",300,"L")))
            self.assertEqual((d.left_anchor_bp,d.right_anchor_bp),(40,30))
            self.assertEqual((i.start0,i.end0,i.length_bp),(330,330,70))
            self.assertIsNone(i.deletion_boundaries)
            self.assertEqual((i.left_anchor_bp,i.right_anchor_bp),(30,50))
            self.assertEqual(a.qlength,240)
            self.assertEqual((d.query_start0,d.query_end0),
                             (70,70) if strand=="+" else (170,170))
            self.assertEqual((i.query_start0,i.query_end0),
                             (100,170) if strand=="+" else (70,140))

    def test_never_use_condensed_sa_cigar(self):
        with self.assertRaisesRegex(ValueError,"actual detailed CIGAR"):
            list(internal_events(parse_sa_entry("chr8,201,+,100M60D,60,0")))

    def test_duplicate_alignment_and_read_group_support(self):
        a=row("same","100M60D100M")
        b=row("same","100M60D100M",rg="RG2")
        c=row("same","100M60D100M",strand="-",primary=False)
        r=audit([a,a,b,c])
        g=r["events"][0]
        self.assertEqual(r["diagnostics"]["duplicate_observed_geometries"],1)
        self.assertEqual(g["n_record_observations"],3)
        self.assertEqual(g["n_distinct_read_keys"],2)
        self.assertEqual(g["n_primary_read_keys"],2)
        self.assertEqual(g["n_supplementary_read_keys"],1)
        self.assertEqual(g["n_read_keys_with_strict_split_ineligible_record"],2)
        self.assertTrue(g["meets_channel_support_threshold"])
        self.assertEqual(g["exact_split_status"],"not_supplied")

    def test_required_anchors_size_and_region(self):
        rows=[row("small","100M50D100M"),row("compound","100M60D70I100M"),
              row("short_anchor","19M90D100M"),row("outside","100M60D100M",pos=1),
              row("valid","100M100D100M")]
        d=audit(rows)
        self.assertEqual(d["diagnostics"]["below_event_size"],1)
        self.assertEqual(d["diagnostics"]["insufficient_adjacent_aligned_anchor"],3)
        self.assertEqual(d["diagnostics"]["event_or_required_anchor_outside_one_region"],1)
        self.assertEqual(d["diagnostics"]["retained_event_observations"],1)
        self.assertEqual(d["events"][0]["length_bp"],100)

    def test_insertions_not_deletion_edges_or_sequence_groups(self):
        r=audit([row("a","100M80I100M"),row("b","100M80I100M"),
                 row("c","100M90I100M")])
        self.assertEqual(r["summary"]["insertion_site_length_groups"],2)
        self.assertEqual(r["summary"]["recurrent_insertion_site_length_groups"],1)
        self.assertEqual(r["summary"]["deletion_groups"],0)
        self.assertTrue(all(x["boundary_a"] is None and x["boundary_b"] is None and
                            x["exact_split_status"]=="not_applicable" for x in r["events"]))

    def test_same_record_order_is_not_cross_record_chain(self):
        r=audit([row("a","100M60D100M70D100M"),
                 row("b","100M60D100M70D100M",strand="-"),
                 row("separate","100M60D100M"),
                 row("separate","100M70D100M",pos=361,primary=False)])
        self.assertEqual(r["summary"]["recurrent_deletion_groups"],2)
        self.assertEqual(r["summary"]["same_record_multi_deletion_read_keys"],2)
        self.assertEqual(r["summary"]["same_record_two_plus_recurrent_deletion_read_keys"],2)
        pattern={p["strand"]:p["event_ids"] for p in r["same_record_deletion_patterns"]}
        self.assertEqual(pattern["+"] , ["E1","E2"])
        self.assertEqual(pattern["-"] , ["E2","E1"])

    def test_blocked_and_conflicting_records_fail_closed(self):
        a=row("conflict","100M60D100M")
        good=row("good","100M60D100M")
        blocked=row("blocked","100M60D100M")
        low=row("low","100M60D100M",mapq=10)
        # A distinct CIGAR with the same geometry is a conflicting
        # detailed-record representation, even though both fail the split gate.
        b=row("conflict","99M1X60D100M")
        r=audit([a,b,good,blocked,low],blocked_keys=[("RG","blocked")])
        self.assertEqual(r["diagnostics"]["conflicting_duplicate_geometries"],1)
        self.assertEqual(r["diagnostics"]["excluded_mapq_or_length"],1)
        self.assertEqual(r["events"][0]["n_distinct_read_keys"],1)

    def test_exact_split_comparison_separate_support_no_graph_mutation(self):
        # A+ [200,300) to B+ [360,460), reciprocal exact observed records.
        rows=[]
        for key in ("split1","split2"):
            rows.extend([row(key,"100M100S",sa="chr8,361,+,100S100M,60,0;"),
                row(key,"100S100M",pos=361,primary=False,sa="chr8,201,+,100M100S,60,0;")])
        rows.extend([row("deletion1","100M60D100M"),row("deletion2","100M60D100M")])
        ev=build_graph_from_records(rows,REGIONS,sample="Invented",assembly="Synthetic")
        result=audit(rows,split_evidence=ev)
        self.assertEqual(result["summary"]["recurrent_deletion_groups_exact_split_accepted"],1)
        e=result["events"][0]
        self.assertEqual(e["n_distinct_read_keys"],2)
        self.assertEqual(e["exact_split_read_key_support"],2)
        self.assertEqual(ev,build_graph_from_records(rows,REGIONS,sample="Invented",assembly="Synthetic"))

    def test_below_threshold_and_unreported_split_status(self):
        rows=[row("split","100M100S",sa="chr8,361,+,100S100M,60,0;"),
              row("split","100S100M",pos=361,primary=False,sa="chr8,201,+,100M100S,60,0;")]
        for n in ("d1","d2"):
            rows.extend([row(n,"100M60D100M"),row(n,"100M90D100M",pos=601,primary=False)])
        ev=build_graph_from_records(rows,REGIONS,sample="Invented",assembly="Synthetic")
        result=audit(rows,split_evidence=ev)
        self.assertEqual(result["summary"]["recurrent_deletion_groups_exact_split_below_threshold"],1)
        self.assertEqual(result["summary"]["recurrent_deletion_groups_not_observed_in_exact_split"],1)
        self.assertEqual([x["exact_split_read_key_support"] for x in result["events"]],[1,None])

    def test_indexed_bam_end_to_end_when_pysam_available(self):
        try:
            import pysam
        except ImportError:
            self.skipTest("pysam unavailable")
        from validation.validate_cigar_event_evidence import validate
        with tempfile.TemporaryDirectory() as d:
            root=Path(d)
            bam=root/"example.bam"
            hdr={"HD":{"SO":"coordinate"},"SQ":[{"SN":"chr8","LN":3000}]}
            with pysam.AlignmentFile(bam,"wb",header=hdr) as out:
                for name in ("R1","R2"):
                    r=pysam.AlignedSegment(out.header)
                    r.query_name=name
                    r.reference_id=0
                    r.reference_start=200
                    r.flag=0
                    r.mapping_quality=60
                    r.query_sequence="A"*300
                    r.cigarstring="100M60D100M70D100M"
                    out.write(r)
            pysam.index(str(bam))
            prior=reconstruct_bam_regions(bam,REGIONS,sample="Invented",assembly="Synthetic",confirmed=True)
            bundle=root/"saved.zip"
            with zipfile.ZipFile(bundle,"w") as z:
                z.writestr("report_0bp.json",json.dumps(prior))
            result=validate(bam,bundle,root/"out")
            self.assertEqual(result["summary"]["recurrent_deletion_groups"],2)
            self.assertEqual(result["summary"]["same_record_multi_deletion_read_keys"],2)
            self.assertEqual(result["graph_invariance"],"Passed")
            self.assertTrue((root/"out/events.tsv").is_file())


if __name__=="__main__":
    unittest.main()
