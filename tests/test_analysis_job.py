"""Deterministic worker integration tests; no biological engine or user data."""
import importlib.util
import os
from pathlib import Path
import tempfile
import time
import unittest
from unittest.mock import patch

from genomeloom import analysis_job as J
from genomeloom.native_workspace_data import DEMO_BED, DEMO_SUMMARY


class GuidedAnalysisTests(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root=Path(self.temp.name)
        self.bam=self.root/"original alignment.bam"
        self.ref=self.root/"reference.fa"
        for p in (self.bam,Path(str(self.bam)+".bai"),self.ref,Path(str(self.ref)+".fai")):
            p.write_bytes(b"INVENTED preflight fixture; not a sequencing file")
        self.output=self.root/"runs"
        self.engine=self.root/"fixture-conda"
        self.engine.write_text("""#!/usr/bin/env python3
import os,sys,time
from pathlib import Path
a=sys.argv[1:]
assert a[:4]==['run','--no-capture-output','-n','fixture']
a=a[4:]
mode=os.environ.get('FIXTURE_MODE','success')
if a[0]=='python':
    print('0.0.0' if mode=='bad_version' else '2.0.2')
elif a[-1]=='--help':
    print('--bam --outputdir --name --reference-genome --threads --annotation-gtf --skip')
else:
    assert a[:2]==['decoil-pipeline','sv-reconstruct']
    assert '--skip' in a
    assert a[a.index('--name')+1]=='Demo'
    assert Path(a[a.index('--bam')+1]).is_symlink()
    assert Path(a[a.index('--reference-genome')+1]).is_symlink()
    out=Path(a[a.index('--outputdir')+1])/'nested'
    out.mkdir()
    print('INVENTED subprocess fixture, not Decoil',flush=True)
    if mode=='failed': sys.exit(7)
    if mode=='sleep': time.sleep(120)
    if mode!='missing':
        bed=DEMO_BED
        if mode=='malformed': bed=b'invalid'
        if mode=='empty': bed=bed.splitlines()[0]+b'\\n'
        (out/'reconstruct.ecDNA.filtered.bed').write_bytes(bed)
        (out/'summary.txt').write_bytes(DEMO_SUMMARY)
        if mode=='duplicate':
            (out.parent/'reconstruct.ecDNA.filtered.bed').write_bytes(bed)
""".replace('import os,sys,time','import os,sys,time\nDEMO_BED='+repr(DEMO_BED)+'\nDEMO_SUMMARY='+repr(DEMO_SUMMARY)))
        self.engine.chmod(0o700)
        for target,kw in [
            ("_conda",dict(return_value=str(self.engine))),
            ("storage",dict(return_value={"minimum_free_bytes":100*J.GIB})),
            ("_bam_and_reference",dict(return_value={"n_bam_contigs":2})),
        ]:
            m=patch.object(J,target,**kw)
            m.start()
            self.addCleanup(m.stop)
        m=patch.dict(os.environ,{"FIXTURE_MODE":"success","GENOMELOOM_ENABLE_ANALYSIS":"1"})
        m.start()
        self.addCleanup(m.stop)

    def prepare(self,**changes):
        args=dict(sample="Demo",assembly="GRCh38",bam_path=str(self.bam),
                  reference_path=str(self.ref),output_root=str(self.output),
                  environment="fixture",confirmed=True)
        args.update(changes)
        return J.preflight(**args)

    def run_fixture(self,mode):
        p=self.prepare()
        root=J.prepare_job(p)
        with patch.dict(os.environ,{"FIXTURE_MODE":mode}):
            original_sleep=time.sleep
            with patch.object(J.time,"sleep",side_effect=lambda n:original_sleep(.03)):
                state=J.run_job(root)
        return root,state

    def test_exact_input_and_successful_worker(self):
        prepared=self.prepare()
        self.assertFalse(self.output.exists())
        root=J.prepare_job(prepared)
        self.assertEqual((root/"inputs/input.bam").resolve(),self.bam)
        self.assertEqual((root/"inputs/input.bam.bai").resolve(),Path(str(self.bam)+".bai"))
        self.assertEqual((root/"inputs/reference.fa").resolve(),self.ref)
        self.assertEqual(J.read_job(root)[2]["status"],"Queued")
        state=J.run_job(root)
        self.assertEqual(state["status"],"Completed",state)
        self.assertEqual(state["n_candidates"],2)
        self.assertEqual(state["n_occurrences"],5)
        inv=J.load_completed(root)
        self.assertEqual(inv["paths"][0]["traversal_length_bp"],2500)
        self.assertEqual(inv["paths"][0]["abundance"]["raw_values"],["109"])
        self.assertIn("INVENTED subprocess fixture",J.tail_log(root))
        with self.assertRaises(ValueError):
            J.run_job(root)
        bed=root/state["outputs"]["filtered"]["path"]
        bed.write_bytes(bed.read_bytes()+b"\n")
        with self.assertRaisesRegex(ValueError,"checksum"):
            J.load_completed(root)

    def test_invalid_inputs_and_bad_engine(self):
        for args in ({"sample":"../escape"},{"confirmed":False},{"threads":0},
                     {"assembly":"unknown"},{"environment":"../../env"}):
            with self.subTest(args=args), self.assertRaises(ValueError):
                self.prepare(**args)
        with patch.dict(os.environ,{"FIXTURE_MODE":"bad_version"}):
            with self.assertRaisesRegex(ValueError,"requires Decoil"):
                self.prepare()
        with patch.object(J,"storage",return_value={"minimum_free_bytes":14*J.GIB}):
            with self.assertRaisesRegex(ValueError,"Insufficient"):
                self.prepare()
        self.assertFalse(self.output.exists())

    def test_missing_duplicate_malformed_and_empty_are_distinct(self):
        for mode,expected in [("missing","Output_unavailable"),("duplicate","Output_unavailable"),
                              ("malformed","Output_unavailable"),("failed","Failed"),("empty","Completed")]:
            with self.subTest(mode=mode):
                root,state=self.run_fixture(mode)
                self.assertEqual(state["status"],expected,state)
                if mode=="empty":
                    self.assertEqual(J.load_completed(root)["n_paths"],0)
                else:
                    with self.assertRaises(ValueError):
                        J.load_completed(root)

    def test_changed_input_cancel_and_low_space(self):
        root=J.prepare_job(self.prepare())
        J.request_cancel(root)
        self.assertEqual(J.run_job(root)["status"],"Cancelled")
        root=J.prepare_job(self.prepare())
        with patch.object(J,"storage",return_value={"minimum_free_bytes":4*J.GIB}):
            self.assertEqual(J.run_job(root)["status"],"Stopped_low_space")
        root=J.prepare_job(self.prepare())
        self.bam.write_bytes(b"changed input")
        self.assertEqual(J.run_job(root)["status"],"Input_changed")
        self.assertFalse((root/"engine.log").exists())

    def test_disabled_start(self):
        with patch.dict(os.environ,{"GENOMELOOM_ENABLE_ANALYSIS":"0"}):
            with self.assertRaisesRegex(ValueError,"disabled"):
                J.start_job(self.prepare())


@unittest.skipUnless(importlib.util.find_spec("pysam"),"pysam unavailable")
class ActualSmallIndexedFixtureTests(unittest.TestCase):
    def test_bam_index_reference_header_preflight(self):
        import pysam
        with tempfile.TemporaryDirectory() as work:
            root=Path(work)
            ref=root/"ref.fa"
            ref.write_text(">chr8\n"+"A"*200+"\n")
            pysam.faidx(str(ref))
            bam=root/"tiny.bam"
            with pysam.AlignmentFile(str(bam),"wb",header={"HD":{"VN":"1.6","SO":"coordinate"},"SQ":[{"SN":"chr8","LN":200}]}) as out:
                row=pysam.AlignedSegment()
                row.query_name="invented"
                row.query_sequence="A"*20
                row.flag=0
                row.reference_id=0
                row.reference_start=0
                row.mapping_quality=60
                row.cigar=[(0,20)]
                out.write(row)
            pysam.index(str(bam))
            result=J._bam_and_reference(bam,Path(str(bam)+".bai"),ref,Path(str(ref)+".fai"))
            self.assertEqual(result["n_bam_contigs"],1)
            ref2=root/"wrong.fa"
            ref2.write_text(">chr8\n"+"A"*201+"\n")
            pysam.faidx(str(ref2))
            with self.assertRaisesRegex(ValueError,"names or lengths differ"):
                J._bam_and_reference(bam,Path(str(bam)+".bai"),ref2,Path(str(ref2)+".fai"))


if __name__=="__main__":
    unittest.main()
