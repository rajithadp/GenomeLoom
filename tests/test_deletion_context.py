"""Invented exact support, bounded grouping, contiguous envelope and replay."""
import json
from pathlib import Path
import tempfile
import unittest
import zipfile

from genomeloom.bam_reconstruction import (
    EvidenceSettings,Region,observed_record,build_graph_from_records,reconstruct_bam_regions,
)
from genomeloom.cigar_event_evidence import audit_cigar_events
from genomeloom.deletion_context import DeletionContextObserver
from genomeloom.junction_evidence import alignment_from_cigar

SET=EvidenceSettings()
REG=(Region("chr8",100,2000),)


def row(name,cigar,pos=201,strand="+",primary=True,rg="RG",sa=""):
    return observed_record((rg,name),alignment_from_cigar("chr8",pos,strand,cigar,60),
                           primary,sa,SET)


def run(rows,ts=(0,2,5,10),**extra):
    args=dict(sample="Invented",assembly="Synthetic",settings=SET)
    ob=DeletionContextObserver()
    report=audit_cigar_events(rows,REG,**args,observer=ob,**extra)
    assert report==audit_cigar_events(rows,REG,**args,**extra)
    ob.reconcile(report)
    result=[ob.evaluate(report,t,split_evidence=extra.get("split_evidence")) for t in ts]
    assert json.loads(json.dumps(result,allow_nan=False))==result
    return result


class DeletionContextTests(unittest.TestCase):

    def test_exact_and_bounded_grouping_deduplicates_read_keys(self):
        # A=(300,360), B=(302,362), C=(306,366); 5 bp cannot merge all.
        rows=[row("same","100M60D100M"),row("same","102M60D98M",primary=False,strand="-"),
              row("a","100M60D100M"),row("b","102M60D98M"),row("c","106M60D94M")]
        exact,two,five,ten=run(rows,(0,2,5,10))
        self.assertEqual(exact["summary"]["exact_deletion_groups"],3)
        self.assertEqual(exact["summary"]["recurrent_groups"],2)
        self.assertEqual(two["summary"]["grouped_deletion_pairs"],2)
        self.assertEqual(five["summary"]["grouped_deletion_pairs"],2)
        self.assertEqual(ten["summary"]["grouped_deletion_pairs"],1)
        g=ten["groups"][0]
        self.assertEqual(g["n_sum_member_read_key_counts"],5)
        self.assertEqual(g["n_deletion_read_keys"],4)
        self.assertEqual(g["representative_start0"],300)
        self.assertEqual((g["left_min0"],g["left_max0"],g["right_min0"],g["right_max0"]),
                         (300,306,360,366))

    def test_singletons_can_become_recurrent_without_sum_inflation(self):
        rows=[row("one","100M60D100M"),row("two","102M60D98M")]
        zero,two=run(rows,(0,2))
        self.assertEqual(zero["summary"]["recurrent_groups"],0)
        self.assertIsNone(zero["groups"][0]["n_reference_spanning_read_keys"])
        self.assertEqual(two["summary"]["recurrent_groups"],1)
        self.assertEqual(two["groups"][0]["n_deletion_read_keys"],2)

    def test_reference_support_requires_one_contiguous_envelope_and_partitions(self):
        rows=[row("alt","100M60D100M"),row("both","100M60D100M"),
              row("both","300M",primary=False),row("ref","300M"),
              row("broken","110M5D185M"),row("insert","110M5I190M"),
              row("separate","120M",pos=201),row("separate","180M",pos=321,primary=False),
              row("blocked","300M")]
        g=run(rows,(0,),blocked_keys=[("RG","blocked")])[0]["groups"][0]
        self.assertEqual((g["reference_envelope_start0"],g["reference_envelope_end0"]),(280,380))
        self.assertEqual(g["n_deletion_read_keys"],2)
        self.assertEqual(g["n_reference_spanning_read_keys"],2)
        self.assertEqual(g["n_deletion_only_read_keys"],1)
        self.assertEqual(g["n_reference_only_read_keys"],1)
        self.assertEqual(g["n_both_read_keys"],1)
        self.assertEqual(g["conditional_deletion_only_fraction"],0.5)
        self.assertFalse(g["deletion_only_meets_channel_threshold"])

    def test_envelope_not_representative_and_zero_denominator(self):
        rows=[row("a","100M60D100M"),row("b","102M60D98M"),
              row("a","180M",primary=False),row("b","182M",primary=False)]
        zero,two=run(rows,(0,2))
        self.assertEqual(zero["summary"]["recurrent_groups"],0)
        g=two["groups"][0]
        self.assertEqual(g["reference_envelope_end0"],382)
        self.assertEqual(g["n_reference_spanning_read_keys"],1)
        self.assertEqual(g["n_both_read_keys"],1)
        self.assertEqual(g["n_deletion_only_read_keys"],1)
        self.assertEqual(g["conditional_deletion_only_fraction"],1.0)
        rows=[row("a","100M60D100M"),row("b","100M60D100M"),
              row("a","300M",primary=False),row("b","300M",primary=False)]
        g=run(rows,(0,))[0]["groups"][0]
        self.assertEqual(g["n_directionally_informative_read_keys"],0)
        self.assertIsNone(g["conditional_deletion_only_fraction"])

    def test_compatible_split_is_full_span_bounded_never_sums_support(self):
        # Group member starts 300,302; split start 305 is near 302 but
        # would exceed group range at 2 bp, compatible at 5 bp.
        rows=[row("a","100M60D100M"),row("b","102M60D98M")]
        for n in ("s1","s2"):
            rows.extend([row(n,"105M100S",sa="chr8,363,+,105S100M,60,0;"),
                row(n,"105S100M",pos=363,primary=False,sa="chr8,201,+,105M100S,60,0;")])
        ev=build_graph_from_records(rows,REG,sample="Invented",assembly="Synthetic")
        two,five=run(rows,(2,5),split_evidence=ev)
        self.assertEqual(two["groups"][0]["compatible_split_pairs"],[])
        self.assertEqual(five["summary"]["recurrent_groups_with_compatible_accepted_split"],1)
        self.assertEqual(five["groups"][0]["n_deletion_read_keys"],2)
        self.assertEqual(five["groups"][0]["compatible_split_pairs"][0]["n_distinct_read_keys"],2)

    def test_insertions_do_not_enter_grouping_and_snapshot_binding(self):
        rows=[row("a","100M80I100M"),row("b","100M80I100M")]
        ob=DeletionContextObserver()
        report=audit_cigar_events(rows,REG,sample="Invented",assembly="Synthetic",observer=ob)
        ob.reconcile(report)
        self.assertEqual(ob.evaluate(report,10)["groups"],[])
        report["sample"]="Changed"
        with self.assertRaisesRegex(ValueError,"snapshot"):
            ob.evaluate(report,10)

    def test_archive_replay_with_injected_detailed_record_snapshot(self):
        # Exercise both validation/report writers with an invented, immutable
        # detailed-record snapshot even if pysam is not installed. This is not
        # a live BAM scanner test (the next test covers that separately).
        from unittest.mock import patch
        from genomeloom.analysis_job import _stamp
        from genomeloom.bam_reconstruction import reconstruct_regional_evidence
        from validation.validate_cigar_event_evidence import validate as validate_cigar
        from validation.validate_deletion_context import validate
        rows=[row("a","100M60D100M"),row("b","102M60D98M"),row("ref","300M")]
        with tempfile.TemporaryDirectory() as d:
            root=Path(d)
            bam=root/"snapshot.bam"
            bam.write_bytes(b"invented snapshot")
            bai=root/"snapshot.bam.bai"
            bai.write_bytes(b"invented index")
            source=dict(bam_header_sha256="invented",input_stamps={"bam":_stamp(bam),"bai":_stamp(bai)})
            provenance=dict(blocked_keys=set(),source=source,fetch_diagnostics={})
            prior=reconstruct_regional_evidence(build_graph_from_records(
                rows,REG,sample="Invented",assembly="Synthetic",**provenance))
            bundle=root/"saved.zip"
            with zipfile.ZipFile(bundle,"w") as z:
                z.writestr("report_0bp.json",json.dumps(prior))
            with patch("validation.validate_cigar_event_evidence.read_bam_evidence_records",
                       return_value=(rows,REG,provenance)):
                validate_cigar(bam,bundle,root/"cigar")
            with patch("validation.validate_deletion_context.read_bam_evidence_records",
                       return_value=(rows,REG,provenance)):
                reports=validate(bam,bundle,root/"cigar/cigar_event_evidence.json",root/"context",(0,2))
            self.assertEqual(reports[1]["groups"][0]["n_reference_only_read_keys"],1)
            self.assertEqual(reports[1]["groups"][0]["n_deletion_only_read_keys"],2)
            self.assertTrue((root/"context/summary.tsv").is_file())
            self.assertTrue((root/"context/groups_2bp.tsv").is_file())

    def test_indexed_bam_previous_report_and_context_replay(self):
        try:
            import pysam
        except ImportError:
            self.skipTest("pysam unavailable")
        from validation.validate_cigar_event_evidence import validate as validate_cigar
        from validation.validate_deletion_context import validate
        with tempfile.TemporaryDirectory() as d:
            root=Path(d)
            bam=root/"example.bam"
            hdr={"HD":{"SO":"coordinate"},"SQ":[{"SN":"chr8","LN":3000}]}
            with pysam.AlignmentFile(bam,"wb",header=hdr) as out:
                for name,cigar,ql in (("R1","100M60D100M",200),
                                       ("R2","102M60D98M",200),
                                       ("REF","300M",300)):
                    r=pysam.AlignedSegment(out.header)
                    r.query_name=name
                    r.reference_id=0
                    r.reference_start=200
                    r.flag=0
                    r.mapping_quality=60
                    r.query_sequence="A"*ql
                    r.cigarstring=cigar
                    out.write(r)
            pysam.index(str(bam))
            prior=reconstruct_bam_regions(bam,REG,sample="Invented",assembly="Synthetic",confirmed=True)
            bundle=root/"saved.zip"
            with zipfile.ZipFile(bundle,"w") as z:
                z.writestr("report_0bp.json",json.dumps(prior))
            validate_cigar(bam,bundle,root/"cigar")
            reports=validate(bam,bundle,root/"cigar/cigar_event_evidence.json",root/"context",(0,2))
            self.assertEqual(reports[0]["summary"]["recurrent_groups"],0)
            g=reports[1]["groups"][0]
            self.assertEqual(g["n_deletion_only_read_keys"],2)
            self.assertEqual(g["n_reference_only_read_keys"],1)
            self.assertAlmostEqual(g["conditional_deletion_only_fraction"],2/3)
            self.assertTrue((root/"context/groups_2bp.tsv").is_file())


if __name__=="__main__":
    unittest.main()
