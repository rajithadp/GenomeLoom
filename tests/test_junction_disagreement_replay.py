"""Small independent source-manifest and overlap-group replay fixture."""
import contextlib
import csv
from hashlib import sha256
import io
import json
from pathlib import Path
import tempfile
import unittest

from genomeloom.amplicon_matching import ORIGINS, PROVENANCE, build_amplicon_matching
from validation.validate_junction_disagreement import run


class JunctionReplayTests(unittest.TestCase):
    def test_many_to_one_unmatched_origin_sensitivity_and_checksum(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            graphs={"AA":{},"CoRAL":{}}
            spans={"AA":{1:(10,19),2:(20,29)},"CoRAL":{1:(10,29),2:(100,109)}}
            manifest=[]
            for side,entries in spans.items():
                dest=root/"inputs"/side
                dest.mkdir(parents=True)
                for ident,(start,end) in entries.items():
                    stem=f"invented_amplicon{ident}"
                    graph=(f"SequenceEdge: example\nsequence\tchr1:{start}-\tchr1:{end}+\t1\t2\t999\t3\n").encode()
                    if side=="CoRAL" and ident==1:
                        text=("Segment 1 chr1 10 19\nSegment 2 chr1 20 29\n"
                              "Cycle=1;Copy_count=7;Segments=1+\nCycle=2;Copy_count=8;Segments=2+\n")
                    else:
                        text=f"Segment 1 chr1 {start} {end}\nCycle=1;Copy_count=2;Segments=1+\n"
                    graphs[side][stem+"_graph.txt"]=graph
                    for name,raw in ((stem+"_graph.txt",graph),(stem+"_cycles.txt",text.encode())):
                        (dest/name).write_bytes(raw)
                        manifest.append(dict(caller=side,extracted_file=f"inputs/{side}/{name}",
                            bytes=len(raw),sha256=sha256(raw).hexdigest()))
            with (root/"source_manifest.tsv").open("w",newline="") as handle:
                writer=csv.DictWriter(handle,fieldnames=list(manifest[0]),delimiter="\t")
                writer.writeheader()
                writer.writerows(manifest)
            matching=root/"matching_validation"
            matching.mkdir()
            for idx,origin in enumerate(ORIGINS):
                report=build_amplicon_matching(graphs["AA"],graphs["CoRAL"],
                    caller_a="AmpliconArchitect",caller_b="CoRAL",sample_a="Invented",sample_b="Invented",
                    assembly_a="Synthetic",assembly_b="Synthetic",origin_a=ORIGINS[0],origin_b=origin,
                    provenance=PROVENANCE[0],origin_confirmed=False,confirmed=True)
                (matching/f"matching_origin{idx}.json").write_text(json.dumps(report))
            args=dict(sample="Invented",assembly="Synthetic",confirmed=True,expected_aa=2,expected_coral=2)
            out=root/"out"
            with contextlib.redirect_stdout(io.StringIO()):
                run(root,out,**args)
            for idx in (0,1):
                report=json.loads((out/f"junction_disagreement_origin{idx}.json").read_text())
                assessed=[g for g in report["groups"] if g["junction_graph"] is not None]
                self.assertEqual(len(assessed),1)
                self.assertEqual(assessed[0]["overlap_group"]["relationship"],"Many-to-one")
                self.assertEqual(assessed[0]["junction_graph"]["summary"]["n_shared_reported_junctions"],
                                 2 if idx==0 else 0)
                self.assertEqual(len([g for g in report["groups"] if g["junction_graph"] is None]),1)
            with (out/"junction_group_summary.tsv").open(newline="") as handle:
                rows=list(csv.DictReader(handle,delimiter="\t"))
            self.assertEqual(len(rows),4)
            self.assertEqual(sum(r["n_shared_reported_junctions"]=="" for r in rows),2)
            file=root/"inputs/AA/invented_amplicon1_cycles.txt"
            file.write_bytes(file.read_bytes()+b"\n")
            with contextlib.redirect_stdout(io.StringIO()),self.assertRaisesRegex(ValueError,"checksum"):
                run(root,out,**args)


if __name__=="__main__":
    unittest.main()
