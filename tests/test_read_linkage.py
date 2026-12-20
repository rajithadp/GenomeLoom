"""Hand-computed read linkage and exact-channel replay fixtures."""
import json
import tempfile
import unittest
import zipfile
from pathlib import Path

from genomeloom.bam_reconstruction import (
    EvidenceSettings, Region, observed_record, build_graph_from_records, reconstruct_bam_regions,
)
from genomeloom.cigar_event_evidence import audit_cigar_events
from genomeloom.junction_evidence import alignment_from_cigar
from genomeloom.read_linkage import ReadLinkageObserver

SET=EvidenceSettings()
REG=(Region("chr8",100,2000),)
ARGS=dict(sample="Invented",assembly="Synthetic",settings=SET)


def row(o,name,pos,cigar,sa="",*,primary=True,strand="+",rg="RG"):
    return observed_record((rg,name),alignment_from_cigar("chr8",pos,strand,cigar,60),
                           primary,sa,SET,metadata_observer=o)


def mixed(o,name,strand="+",rg="RG",cigar="100M60D100M100S",bad_sa=False,partner=True):
    # The long deletion lies at [300,360); split from [200,460) to [800,900).
    a=row(o,name,201,cigar,f"chr8,801,{strand},200S100M,60,0;"+("bad;" if bad_sa else ""),
          strand=strand,rg=rg)
    b=row(o,name,801,"200S100M",f"chr8,201,{strand},{cigar},60,0;",
          primary=False,strand=strand,rg=rg)
    return [a,b] if partner else [a]


def strict(o,name,rg="RG"):
    return [row(o,name,361,"100M100S","chr8,801,+,100S100M,60,0;",rg=rg),
            row(o,name,801,"100S100M","chr8,361,+,100M100S,60,0;",primary=False,rg=rg)]


def run(o,rows,t=0,blocked=()):
    ev=build_graph_from_records(rows,REG,**ARGS,blocked_keys=blocked)
    audit=audit_cigar_events(rows,REG,**ARGS,blocked_keys=blocked,split_evidence=ev,observer=o)
    o.reconcile(audit)
    ctx=o.evaluate(audit,t,split_evidence=ev)
    result=o.evaluate_linkage(audit,ctx,split_evidence=ev)
    assert ev==build_graph_from_records(rows,REG,**ARGS,blocked_keys=blocked)
    assert json.loads(json.dumps(result,allow_nan=False))==result
    return result,ctx,ev,audit


class LinkageTests(unittest.TestCase):
    def test_strict_gate_and_deletion_aware_ordered_rescue(self):
        o=ReadLinkageObserver()
        a=mixed(o,"a")
        rows=a+a+mixed(o,"b")+strict(o,"s1")+strict(o,"s2")
        r,ctx,ev,_=run(o,rows)
        self.assertEqual(len(ev["junction_evidence"])-sum(j["kind"]=="reference" for j in ev["junction_evidence"]),1)
        self.assertEqual(r["summary"]["recurrent_deletion_read_keys_linked"],2)
        self.assertEqual(r["summary"]["recurrent_deletion_read_keys_with_baseline_accepted_split"],2)
        p=r["split_pairs"][0]
        self.assertEqual((p["n_strict_split_read_keys"],p["n_added_split_read_keys"],p["n_exact_union_read_keys"]),(2,2,4))
        self.assertEqual(r["associations"][0]["n_deletion_before_split"],2)
        self.assertEqual(r["ordered_patterns"][0]["n_distinct_read_keys"],2)

    def test_reverse_original_query_order_and_rg_identity(self):
        o=ReadLinkageObserver()
        rows=mixed(o,"same")+mixed(o,"same",strand="-",rg="other")
        r,_,_,_=run(o,rows)
        a=r["associations"][0]
        self.assertEqual(a["n_distinct_read_keys"],2)
        self.assertEqual((a["n_deletion_before_split"],a["n_split_before_deletion"],a["n_both_orders"]),(1,1,0))
        self.assertEqual(a["baseline_status"],"not_observed")
        self.assertEqual(r["summary"]["new_split_pairs"],1)

    def test_missing_partner_bad_sa_blocked_and_large_insertion(self):
        o=ReadLinkageObserver()
        rows=mixed(o,"a",partner=False)+mixed(o,"b",bad_sa=True)+mixed(o,"blocked")
        # A large I elsewhere in this actual record is not an allowed rescue.
        rows += [row(o,"insertion",201,"100M60D100M70I100M"),
                 row(o,"unanchored",201,"100M60D100M80D10M"),
                 row(o,"reference",201,"300M")]
        r,_,_,_=run(o,rows,blocked=[("RG","blocked")])
        self.assertEqual(r["summary"]["recurrent_deletion_read_keys_linked"],0)
        self.assertEqual(r["summary"]["recurrent_deletion_read_keys"],4)
        self.assertEqual(r["deletion_bearing_read_rejections"]["large_insertion"],1)
        self.assertEqual(r["deletion_bearing_read_rejections"]["large_deletion_not_retained"],1)
        self.assertEqual(r["deletion_bearing_read_rejections"]["invalid_missing_or_conflicting_SA_metadata"],1)
        self.assertEqual(r["recurrent_read_dispositions"]["single_observed_alignment"],1)

    def test_query_overlap_remains_rejected(self):
        o=ReadLinkageObserver()
        rows=[]
        for n in ("a","b"):
            rows += [row(o,n,201,"100M60D100M100S","chr8,801,+,190S110M,60,0;"),
                     row(o,n,801,"190S110M","chr8,201,+,100M60D100M100S,60,0;",primary=False)]
        r,_,_,_=run(o,rows)
        self.assertEqual(r["recurrent_read_dispositions"],{"ambiguous_query_order_or_gap":2})
        self.assertEqual(r["associations"],[])

    def test_exact_union_deduplicates_channels_on_repeated_locus(self):
        o=ReadLinkageObserver()
        rows=[]
        for n in ("x","y"):
            # First actual record has D [300,360), returns to that region
            # through third record, and then crosses the same pair by split.
            # q spans 0-200,200-300,300-400; same oriented deletion pair occurs
            # internally and at split boundary.
            a="100M60D100M200S"; b="200S100M100S"; c="300S100M"
            rows.extend([row(o,n,201,a,f"chr8,201,+,{b},60,0;chr8,361,+,{c},60,0;"),
                         row(o,n,201,b,f"chr8,201,+,{a},60,0;chr8,361,+,{c},60,0;",primary=False),
                         row(o,n,361,c,f"chr8,201,+,{a},60,0;chr8,201,+,{b},60,0;",primary=False)])
        r,_,_,_=run(o,rows)
        p=next(x for x in r["split_pairs"] if x["boundary_a"]==["chr8",300,"R"])
        self.assertEqual(p["n_exact_cigar_deletion_read_keys"],2)
        self.assertEqual(p["n_split_and_exact_cigar_read_keys"],2)
        self.assertEqual(p["n_exact_union_read_keys"],2)

    def test_nearby_group_and_below_threshold_link_not_promoted(self):
        o=ReadLinkageObserver()
        rows=mixed(o,"a")+mixed(o,"b",cigar="102M60D98M100S")+strict(o,"s1")
        r,ctx,ev,_=run(o,rows,t=2)
        self.assertEqual(ctx["summary"]["recurrent_groups"],1)
        self.assertEqual(r["summary"]["recurrent_group_split_associations"],1)
        self.assertEqual(r["summary"]["recurrent_mixed_ordered_patterns"],0)
        self.assertEqual(r["split_pairs"][0]["baseline_status"],"below_threshold")
        self.assertEqual(r["split_pairs"][0]["n_exact_union_read_keys"],3)
        self.assertEqual(ev["diagnostics"]["accepted_variant_links"],0)
        self.assertEqual(r["summary"]["recurrent_deletion_read_keys_with_baseline_accepted_split"],0)

    def test_metadata_conflict_is_never_rescued(self):
        o=ReadLinkageObserver()
        a=mixed(o,"a")
        b=mixed(o,"b")
        # Reduced geometry and structural eligibility are identical even
        # though the original SA validity differs. The audit fails closed.
        o.note_alignment_metadata(a[0],False)
        r,_,_,_=run(o,a+b)
        self.assertEqual(r["recurrent_read_dispositions"],
                         {"excluded_or_unsupported_alignment":1,"linked_actual_records":1})
        self.assertEqual(r["summary"]["recurrent_group_split_associations"],0)

    def test_saved_context_mismatch_fails_closed(self):
        o=ReadLinkageObserver()
        _,ctx,ev,audit=run(o,mixed(o,"a")+mixed(o,"b"))
        ctx["groups"][0]["n_deletion_read_keys"]+=1
        with self.assertRaisesRegex(ValueError,"context snapshot"):
            o.evaluate_linkage(audit,ctx,split_evidence=ev)

    def test_bam_archive_replay(self):
        try:
            import pysam
        except ImportError:
            self.skipTest("pysam unavailable")
        from validation.validate_cigar_event_evidence import validate as cigar
        from validation.validate_deletion_context import validate as context
        from validation.validate_read_linkage import validate
        with tempfile.TemporaryDirectory() as d:
            root=Path(d); bam=root/"example.bam"
            hdr={"HD":{"SO":"coordinate"},"SQ":[{"SN":"chr8","LN":3000}]}
            with pysam.AlignmentFile(bam,"wb",header=hdr) as out:
                for pos,cig,sa,flag in (
                    (200,"100M60D100M100S","chr8,801,+,200S100M,60,0;",0),
                    (800,"200S100M","chr8,201,+,100M60D100M100S,60,0;",2048)):
                    for name in ("R1","R2"):
                        a=pysam.AlignedSegment(out.header)
                        a.query_name=name; a.reference_id=0; a.reference_start=pos
                        a.flag=flag; a.mapping_quality=60; a.cigarstring=cig
                        a.query_sequence="A"*300; a.set_tag("SA",sa); out.write(a)
            pysam.index(str(bam))
            prior=reconstruct_bam_regions(bam,REG,confirmed=True,**ARGS)
            baseline=root/"baseline.zip"
            with zipfile.ZipFile(baseline,"w") as z:
                z.writestr("report_0bp.json",json.dumps(prior))
            c=root/"cigar"; d=root/"context"
            cigar(bam,baseline,c)
            context(bam,baseline,c/"cigar_event_evidence.json",d,(0,10))
            cz=root/"cigar.zip"; dz=root/"context.zip"
            with zipfile.ZipFile(cz,"w") as z:
                z.write(c/"cigar_event_evidence.json","Invented/cigar_event_evidence.json")
            with zipfile.ZipFile(dz,"w") as z:
                for t in (0,10):
                    z.write(d/f"context_{t}bp.json",f"Invented/context_{t}bp.json")
            r=validate(bam,baseline,cz,dz,root/"out",(0,10))
            self.assertEqual(r[1]["summary"]["recurrent_deletion_read_keys_with_local_split"],2)
            self.assertEqual(r[1]["unchanged_candidate_count"],prior["n_candidates"])
            self.assertTrue((root/"out/associations_10bp.tsv").is_file())


if __name__=="__main__":
    unittest.main()
