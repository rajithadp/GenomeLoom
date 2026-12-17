"""Standard-library tests also runnable without the optional app dependencies."""
import json
from hashlib import sha256
from pathlib import Path
import tempfile
import unittest

from genomeloom.amplicons import parse_cycles
from genomeloom.classifier_features import load_feature_run, parse_feature_bed, project_classifier_feature


PREFIX = "invented_run"
SAMPLE = "invented_sample"
AMP = "amplicon3"
FEATURE = f"{SAMPLE}_{AMP}_ecDNA_1"
CYCLES = """Segment 1 chr8 100 149
Segment 2 chr8 180 199
Segment 3 chr2 0 9
Cycle=1;Copy_count=3;Segments=1+,2-,1+,3+
"""


class ClassifierFeatureTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.beds = self.root / f"{PREFIX}_classification_bed_files"
        self.beds.mkdir()
        self.ec = self.beds / (FEATURE+"_intervals.bed")
        self.ec.write_text("chr8\t110\t130\nchr8\t120\t145\nchr8\t185\t205\nchr2\t0\t5\n")
        self.unknown = self.beds / f"{SAMPLE}_{AMP}_unknown_1_intervals.bed"
        self.unknown.write_text("chr5\t0\t10\n")
        (self.beds / f"{SAMPLE}_amplicon30_ecDNA_1_intervals.bed").write_text("bad ignored")
        self.profile = self.write("_amplicon_classification_profiles.tsv",
            "sample_name\tamplicon_number\tamplicon_decomposition_class\tecDNA+\tBFB+\n"
            f"{SAMPLE}\t{AMP}\tCyclic\tPositive\tNone detected\n")
        self.basic = self.write("_feature_basic_properties.tsv",
            "feature_ID\tcaptured_region_size_bp\tmedian_feature_CN\tmax_feature_CN\tborderline_flag\n"
            f"{FEATURE}\t60\t01.200\tNA\tNone\n")
        self.complexity = self.write("_feature_complexity.tsv",
            "sample\tamplicon\tfeature\tfeature_complexity\tdecomp_complexity\tnseg_complexity\n"
            f"{SAMPLE}\t{AMP}\tecDNA_1\t1.2300\t0.100\t1.13\n")
        self.genes = self.write("_gene_list.tsv",
            "sample_name\tamplicon_number\tfeature\tgene\tgene_cn\ttruncated\tis_canonical_oncogene\tncbi_id\n"
            f"{SAMPLE}\t{AMP}\tecDNA_1\tGENE_A\t02.50\tNone\tTrue\tNM_INVENTED\n"
            f"{SAMPLE}\t{AMP}\tecDNA_1\tGENE_A\tNA\t3p\tFalse\tNR_INVENTED\n"
            f"{SAMPLE}\t{AMP}\tunknown\tGENE_B\t1\tNone\tFalse\tNA\n"
            f"{SAMPLE}\tamplicon30\tecDNA_1\tOTHER\t1\tNone\tFalse\tNA\n")
        self.context = self.write("_ecDNA_context_calls.tsv", f"{FEATURE}\tBFB-like\n")
        self.links = self.write("_features_to_graph.txt",
            f"/not/a/local/path/{self.ec.name}\t/also/not/local/fixture_graph.txt\n")

    def write(self, suffix, text):
        p = self.root / (PREFIX+suffix)
        p.write_text(text)
        return p

    def load(self, **kw):
        opts = dict(prefix=PREFIX, sample=SAMPLE, amplicon=AMP, assembly="GRCh37",
                    confirmed=True, graph_name="fixture_graph.txt", classifier_version="invented")
        opts.update(kw)
        return load_feature_run(self.root, **opts)

    def test_exact_inventory_raw_values_and_source_hashes(self):
        run = self.load()
        self.assertEqual([f["feature"] for f in run["features"]], ["ecDNA_1","unknown_1"])
        f,u = run["features"]
        self.assertEqual(f["n_intervals"],4)
        self.assertEqual(f["summed_interval_bp"],70)
        self.assertEqual(f["unique_reference_bp"],60)
        self.assertEqual(f["bed"]["raw_file_sha256"],sha256(self.ec.read_bytes()).hexdigest())
        self.assertEqual(f["metadata"]["basic_properties"]["rows"][0]["reported_row"]["median_feature_CN"],"01.200")
        self.assertEqual(f["metadata"]["complexity"]["rows"][0]["reported_row"]["feature_complexity"],"1.2300")
        self.assertEqual(run["metadata_sources"]["genes"]["raw_file_sha256"],sha256(self.genes.read_bytes()).hexdigest())
        self.assertEqual(json.loads(json.dumps(run)),run)
        self.assertEqual(u["metadata"]["basic_properties"]["status"],"No_matching_record")
        self.assertEqual(u["metadata"]["genes"]["status"],"No_matching_record")  # no unknown alias

    def test_multiple_gene_records_and_context_distinct_from_amplicon_flags(self):
        run = self.load()
        f = run["features"][0]
        rows = f["metadata"]["genes"]["rows"]
        self.assertEqual(len(rows),2)
        self.assertEqual([r["reported_row"]["truncated"] for r in rows],["None","3p"])
        self.assertEqual([r["source_line"] for r in rows],[2,3])
        self.assertEqual(f["metadata"]["context"]["rows"][0]["reported_row"]["context"],"BFB-like")
        self.assertEqual(run["profile"]["reported_row"]["BFB+"],"None detected")

    def test_reported_paths_are_not_followed(self):
        link = self.load()["features"][0]["metadata"]["graph_links"]["rows"][0]
        self.assertTrue(link["declared_graph_basename_matches"])
        self.assertTrue(link["reported_row"]["reported_graph_path"].startswith("/also/not/local"))
        mismatch = self.load(graph_name="different_graph.txt")["features"][0]["metadata"]["graph_links"]["rows"][0]
        self.assertFalse(mismatch["declared_graph_basename_matches"])

    def test_documented_complexity_key_alias(self):
        self.complexity.write_text(self.complexity.read_text().replace("sample\tamplicon\t", "sample_name\tamplicon_number\t"))
        self.assertEqual(self.load()["features"][0]["metadata"]["complexity"]["status"],"Matched")

    def test_duplicate_single_record_table_not_selected(self):
        self.basic.write_text(self.basic.read_text()+self.basic.read_text().splitlines()[1]+"\n")
        m = self.load()["features"][0]["metadata"]["basic_properties"]
        self.assertEqual(m["status"],"Ambiguous_match")
        self.assertEqual(len(m["rows"]),2)

    def test_missing_and_malformed_optional_metadata(self):
        self.context.unlink()
        self.complexity.write_text("sample\tamplicon\tfeature\nmalformed\n")
        f = self.load()["features"][0]
        self.assertEqual(f["metadata"]["context"]["status"],"Not_available")
        self.assertEqual(f["metadata"]["complexity"]["status"],"Not_assessed")
        self.assertEqual(f["n_intervals"],4)

    def test_malformed_bed_no_false_zero(self):
        self.ec.write_text("chr8\t10\t9\n")
        f = self.load()["features"][0]
        self.assertEqual(f["bed"]["status"],"Not_assessed")
        self.assertIsNone(f["unique_reference_bp"])

    def test_empty_bed_explicit(self):
        self.ec.write_text("# empty\n")
        f = self.load()["features"][0]
        self.assertEqual(f["bed"]["status"],"No_intervals")
        self.assertEqual(f["unique_reference_bp"],0)

    def test_reject_malformed_bed_cases(self):
        for text in ["chr8 1 4", "chr8\t1\t1", "chr8\t-1\t5", "\t0\t5", "chr 8\t1\t4", "chr8\t3.5\t5"]:
            with self.subTest(text=text), self.assertRaises(ValueError):
                parse_feature_bed(text)

    def test_bed_rows_keep_extras_and_line_identity(self):
        rows = parse_feature_bed("#comment\nchr8\t0\t10\textra\nchr8\t0\t10\textra\n")
        self.assertEqual([r["source_line"] for r in rows],[2,3])
        self.assertEqual(rows[1]["raw_fields"],["chr8","0","10","extra"])

    def test_pairing_key_and_assembly_gates(self):
        for kw in [dict(confirmed=False),dict(assembly="Unspecified"),dict(sample="../x"),
                   dict(prefix="../x"),dict(amplicon="3"),dict(sample="Invented_sample"),
                   dict(amplicon="amplicon30")]:
            with self.subTest(kw=kw), self.assertRaises(ValueError):
                self.load(**kw)

    def test_duplicate_profile_rejected(self):
        self.profile.write_text(self.profile.read_text()+self.profile.read_text().splitlines()[1]+"\n")
        with self.assertRaisesRegex(ValueError,"found 2"):
            self.load()

    def test_path_overlap_distinguishes_reference_and_occurrence_union(self):
        f = self.load()["features"][0]
        p = parse_cycles(CYCLES).paths[0]
        result = project_classifier_feature(f,p,origin="0-based inclusive",
                                            path_assembly="GRCh37",feature_assembly="GRCh37")
        # chr8 [110,145) overlaps twice; reverse chr8 [185,200) and chr2 [0,5).
        self.assertEqual(result["unique_reference_overlap_bp"],55)
        self.assertEqual(result["path_occurrence_overlap_bp"],90)
        self.assertEqual(result["feature_reference_fraction"],55/60)
        self.assertEqual(result["path_overlap_fraction"],90/130)
        self.assertTrue(any(r["fragment_orientation"]=="-" and r["path_start0"]==50
                            and r["path_end0"]==65 for r in result["pieces"]))
        self.assertEqual(result["path_length_bp"],130)
        self.assertNotIn("classification",result)

    def test_spatial_zero_is_not_inferred_classification(self):
        f = self.load()["features"][1]
        result = project_classifier_feature(f,parse_cycles(CYCLES).paths[0],
                                            origin="0-based inclusive",path_assembly="GRCh37",
                                            feature_assembly="GRCh37")
        self.assertEqual(result["path_occurrence_overlap_bp"],0)
        self.assertEqual(result["pieces"],[])
        self.assertNotIn("classification",result)

    def test_wrong_assembly_or_unspecified_origin_rejected(self):
        f = self.load()["features"][0]
        p = parse_cycles(CYCLES).paths[0]
        for origin,assembly in [(None,"GRCh37"),("0-based inclusive","GRCh38")]:
            with self.subTest(origin=origin,assembly=assembly), self.assertRaises(ValueError):
                project_classifier_feature(f,p,origin=origin,path_assembly="GRCh37",
                                           feature_assembly=assembly)

    def test_one_based_origin_equivalent(self):
        f = self.load()["features"][0]
        p0 = parse_cycles(CYCLES).paths[0]
        p1 = parse_cycles(CYCLES.replace("100 149","101 150").replace("180 199","181 200")
                          .replace("chr2 0 9","chr2 1 10")).paths[0]
        results = [project_classifier_feature(f,p,origin=origin,path_assembly="GRCh37",
                                              feature_assembly="GRCh37")
                   for p,origin in [(p0,"0-based inclusive"),(p1,"1-based inclusive")]]
        self.assertEqual(results[0]["pieces"],results[1]["pieces"])
        self.assertEqual(results[0]["path_occurrence_overlap_bp"],results[1]["path_occurrence_overlap_bp"])


if __name__ == "__main__":
    unittest.main()
