"""Cross-workspace palette and unchanged rendered geometry."""
import copy
import unittest
import importlib.util
from genomeloom.visual_style import (
    chromosome_color, TRACK_COLORS, CN_SEGMENT, HP_COLORS,
    PLOT_BACKGROUND, EVIDENCE_COLORS,
)


@unittest.skipUnless(importlib.util.find_spec("plotly"),"plotly not available")
class PalettePlotTests(unittest.TestCase):
    def test_multilayer_linear_circular_same_colors_and_exact_geometry(self):
        from test_multilayer_data import MultilayerTests
        from genomeloom.multilayer_data import build_multilayer_data
        from genomeloom.multilayer_plot import make_multilayer_figure
        from genomeloom.multilayer_circular_plot import make_circular_multilayer_figure
        f=MultilayerTests()
        self.addCleanup(f.doCleanups)
        data=build_multilayer_data(f.annotated())
        before=copy.deepcopy(data)
        linear=make_multilayer_figure(data)
        ring=make_circular_multilayer_figure(data)
        a=next(t for t in linear.data if t.name=="chr8")
        b=next(t for t in ring.data if t.name=="chr8")
        self.assertEqual(a.marker.color,b.marker.color)
        self.assertEqual(a.marker.color,chromosome_color("chr8"))
        self.assertEqual(list(a.x),[50,50])
        self.assertEqual(list(a.base),[0,50])
        self.assertEqual(list(b.width),[180,180])
        self.assertEqual(list(b.theta),[90,270])
        for track,color in TRACK_COLORS.items():
            for fig in (linear,ring):
                traces=[t for t in fig.data if (t.name or "").startswith(track+" · ")]
                self.assertTrue(traces)
                self.assertTrue(all(t.marker.color==color for t in traces))
                self.assertEqual(fig.layout.paper_bgcolor,PLOT_BACKGROUND)
        cn=next(t for t in linear.data if t.name=="Reported graph sequence CN")
        self.assertEqual(cn.line.color,CN_SEGMENT)
        self.assertEqual(list(cn.y),[8,8,8,None]*4)
        cn=next(t for t in ring.data if t.name=="Reported graph sequence CN")
        self.assertEqual(list(cn.marker.color),[8,8,8,8])
        for fig in (linear,ring):
            markers=next(t for t in fig.data if t.name=="Not scanned / unavailable")
            self.assertEqual(markers.marker.color,EVIDENCE_COLORS["unavailable"])
            self.assertEqual(markers.marker.symbol,"x")
        self.assertEqual(data,before)


@unittest.skipUnless(all(importlib.util.find_spec(x) for x in
                         ("plotly","streamlit","pandas")),"UI dependencies unavailable")
class SharedWorkspacePlots(unittest.TestCase):
    def test_guided_decoil_and_native_use_same_shared_chromosomes(self):
        from genomeloom.native_workspace_data import demo_inventory
        from genomeloom.native_workspace_view import make_native_figure
        native=demo_inventory("Decoil")
        for record,circular in [("0",True),("0",False),("18",True)]:
            fig=make_native_figure(native,record,circular_layout=circular)
            bars=[t for t in fig.data if t.type in ("bar","barpolar")]
            self.assertTrue(bars)
            self.assertTrue(all(t.marker.color==chromosome_color(t.name) for t in bars))
        fig=make_native_figure(native,"0")
        self.assertEqual(next(t.marker.color for t in fig.data if t.name=="chr11"),HP_COLORS["HP1"])

    def test_aa_topology_and_annotation_palette_alignment(self):
        import io
        from genomeloom.amplicons import DEMO_CYCLES, parse_cycles
        from genomeloom.amplicon_view import make_path_figure
        from genomeloom.annotation_view import DEMO_GTF, DEMO_BED, make_annotation_figure
        from genomeloom.path_annotations import parse_features,project_features
        p=parse_cycles(DEMO_CYCLES).paths[0]
        features=parse_features(io.StringIO(DEMO_GTF),"GTF","Genes")+parse_features(io.StringIO(DEMO_BED),"BED","Regulatory intervals")
        fragments,pieces,_=project_features(p,features,origin="1-based inclusive",
                    path_assembly="Synthetic",annotation_assembly="Synthetic")
        fig=make_path_figure(p)
        for t in fig.data:
            if t.type in ("bar","barpolar"):
                self.assertEqual(t.marker.color,chromosome_color(t.name))
        fig=make_annotation_figure(fragments,pieces,p.circular)
        for t in fig.data:
            if t.name.startswith("chr"):
                self.assertEqual(t.marker.color,chromosome_color(t.name))
            else:
                track=t.name.split(" — ")[0]
                self.assertEqual(t.marker.color,TRACK_COLORS[track])
        self.assertEqual(list(fig.layout.xaxis.range),[0,p.length_bp])


if __name__=="__main__":
    unittest.main()
