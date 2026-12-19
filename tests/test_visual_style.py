"""Palette regression tests: scientific data and geometry must remain unchanged."""
import unittest
from genomeloom.visual_style import (
    SV_COLORS, HP_COLORS, CN_SEGMENT, CN_BASELINE, TRACK_COLORS, CHROMOSOME_COLORS,
    EVIDENCE_COLORS, MATCH_COLORS, chromosome_color, chromosome_palette,
    cn_colorscale, overlap_colorscale, exact_colorscale, plot_style,
)
from genomeloom.topology_style import circular_layout, linear_layout


class SharedPaletteTests(unittest.TestCase):
    def test_original_genome_viewer_palette_is_preserved(self):
        self.assertEqual(SV_COLORS,{"DEL":"#d62728","DUP":"#1f77b4","INV":"#ff7f0e",
                                   "BND":"#9467bd","INS":"#2ca02c","UNK":"#7f7f7f"})
        self.assertEqual(HP_COLORS,{"Aggregate":"#444444","Unphased":"#8c8c8c","HP1":"#e377c2",
                                   "HP2":"#17becf","Tumour":"#e6550d","Normal":"#3182bd"})
        self.assertEqual((CN_SEGMENT,CN_BASELINE),("#0b3d91","#9aa5b1"))

    def test_chromosome_color_independent_of_subset_and_order(self):
        whole=chromosome_palette(["chr1","chr8","chr11","chrX","chrY","chrM","GL000220.1"])
        for c in whole:
            self.assertEqual(chromosome_palette([c])[c],whole[c])
        self.assertEqual(chromosome_palette(reversed(list(whole))),whole)
        self.assertEqual(chromosome_color("8"),chromosome_color("chr8"))
        self.assertEqual(chromosome_color("chrM"),chromosome_color("MT"))
        self.assertEqual(chromosome_color("chr8"),CN_SEGMENT)
        self.assertEqual(chromosome_color("chr11"),HP_COLORS["HP1"])
        self.assertEqual(len(CHROMOSOME_COLORS),25)
        self.assertEqual(len(set(CHROMOSOME_COLORS.values())),25)

    def test_semantics_and_chart_layout(self):
        self.assertEqual(TRACK_COLORS["Genes"],SV_COLORS["BND"])
        self.assertEqual(TRACK_COLORS["Regulatory intervals"],SV_COLORS["INV"])
        self.assertEqual(TRACK_COLORS["Classifier feature intervals"],SV_COLORS["INS"])
        self.assertEqual(len(set(EVIDENCE_COLORS.values())),len(EVIDENCE_COLORS))
        self.assertEqual(len(set(MATCH_COLORS.values())),len(MATCH_COLORS))
        self.assertEqual(overlap_colorscale()[-1],[1,CN_SEGMENT])
        self.assertEqual(cn_colorscale()[-1],[1,CN_SEGMENT])
        self.assertEqual(exact_colorscale()[-1],[1,MATCH_COLORS["exact"]])
        self.assertEqual(linear_layout(2500)["xaxis"]["range"],[0,2500])
        self.assertIn("2,500 bp",circular_layout(2500,"reported circle")["annotations"][0]["text"])
        self.assertEqual(circular_layout(2500,"reported circle")["paper_bgcolor"],plot_style()["paper_bgcolor"])

    def test_scales_and_layout_not_shared_mutable_state(self):
        x=overlap_colorscale()
        x[0][1]="changed"
        self.assertNotEqual(overlap_colorscale()[0][1],"changed")
        x=plot_style()
        x["font"]["color"]="changed"
        self.assertNotEqual(plot_style()["font"]["color"],"changed")


if __name__=="__main__":
    unittest.main()
