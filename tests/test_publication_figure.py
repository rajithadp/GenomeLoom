"""Presets change only presentation; packages retain every original record."""
import copy
from hashlib import sha256
import io
import json
import unittest
from zipfile import ZipFile

from genomeloom.multilayer_data import build_multilayer_data, LAYERS
from genomeloom.multilayer_inspection import CN_LAYER
from genomeloom.multilayer_plot import make_multilayer_figure
from genomeloom.multilayer_circular_plot import make_circular_multilayer_figure
from genomeloom.publication_figure import (
    PROFILES, prepare_publication_figure, build_figure_package,
)
import test_multilayer_data as fixtures


class PublicationFigureTests(unittest.TestCase):
    def annotated(self):
        f=fixtures.MultilayerTests()
        self.addCleanup(f.doCleanups)
        return build_multilayer_data(f.annotated())

    @staticmethod
    def geometry(figure):
        # Exclude only presentation-specific typography. Everything identifying
        # records (even hover data) must remain byte-identical.
        result=[]
        for t in json.loads(figure.to_json())["data"]:
            result.append({k:v for k,v in t.items() if k!="textfont"})
        return result

    def test_exact_geometry_all_profiles_both_layouts(self):
        data=self.annotated()
        original=copy.deepcopy(data)
        for layout,source in (
            ("Linear tracks",make_multilayer_figure(data,selected_fragment=2,focus=True)),
            ("Circular tracks",make_circular_multilayer_figure(data,selected_fragment=2)),
        ):
            baseline=source.to_json()
            for profile in PROFILES:
                with self.subTest(layout=layout,profile=profile):
                    pub=prepare_publication_figure(data,source,visible_layers=LAYERS,layout=layout,
                        selected_fragment=2,focus=layout=="Linear tracks",profile=profile,title="<My title>")
                    self.assertEqual(self.geometry(pub["figure"]),self.geometry(source))
                    self.assertEqual(source.to_json(),baseline)
                    self.assertEqual(data,original)
                    self.assertIn("&lt;My title&gt;",pub["figure"].layout.title.text)
                    self.assertEqual(pub["config"]["toImageButtonOptions"]["format"],"svg")
                    self.assertEqual(pub["figure"].layout.width,pub["settings"]["svg_width_px"])
                    self.assertEqual(pub["figure"].layout.height,pub["settings"]["svg_height_px"])
                    self.assertEqual(pub["figure"].layout.width,pub["config"]["toImageButtonOptions"]["width"])
                    if layout=="Linear tracks":
                        self.assertEqual(tuple(pub["figure"].layout.xaxis.range),(50,100))
                    elif profile!="Interactive":
                        ax=pub["figure"].layout.polar.angularaxis
                        self.assertEqual(tuple(ax.tickvals),(0,90,180,270))
                        self.assertEqual(tuple(ax.ticktext),("0 bp","25 bp","50 bp","75 bp"))
                        self.assertTrue(any("Outer → inner:" in a.text for a in pub["figure"].layout.annotations))

    def test_package_complete_data_and_hashes(self):
        data=self.annotated()
        layers=("Genes",CN_LAYER)
        base=make_multilayer_figure(data,layers,labels=False,selected_fragment=2,focus=True)
        pub=prepare_publication_figure(data,base,visible_layers=layers,layout="Linear tracks",
            labels=False,selected_fragment=2,focus=True,profile="Manuscript")
        binary=build_figure_package(data,pub)
        self.assertEqual(binary,build_figure_package(data,pub))
        with ZipFile(io.BytesIO(binary)) as archive:
            manifest=json.loads(archive.read("manifest.json"))
            self.assertEqual(set(archive.namelist()),{"manifest.json","figure_data.json","figure_caption.txt","plotly_figure.json",
                                                       pub["filename_stem"]+".html"})
            self.assertEqual(manifest["source_report_sha256"],data["source_report_sha256"])
            self.assertEqual(manifest["figure_config"],pub["config"])
            self.assertEqual(manifest["figure_settings"],pub["settings"])
            for f in manifest["files"]:
                raw=archive.read(f["name"])
                self.assertEqual(f["bytes"],len(raw))
                self.assertEqual(f["sha256"],sha256(raw).hexdigest())
            payload=json.loads(archive.read("figure_data.json"))
            self.assertTrue(all(payload[k]==v for k,v in data.items()))
            self.assertEqual(payload["visible_layers"],[CN_LAYER,"Genes"])
            self.assertEqual(payload["selected_fragment"],2)
            self.assertTrue(payload["focus_selected_fragment"])
            self.assertEqual(json.loads(archive.read("plotly_figure.json")),json.loads(pub["figure"].to_json()))
            caption=archive.read("figure_caption.txt").decode()
            self.assertIn("Hidden layers (retained in full JSON): Regulatory intervals",caption)
            self.assertIn("4 sequence traversal tiles, 2 distinct source graph lines",caption)
            self.assertIn("Figure viewport is focused on this occurrence",caption)
            self.assertIn("closure markers at the two ends represent the same occurrence",caption)
            self.assertIn("not establish physical ecDNA",caption)
            self.assertNotIn("read_name",payload.__repr__())
        changed=copy.deepcopy(data)
        changed["path_length_bp"]+=1
        with self.assertRaisesRegex(ValueError,"snapshot"):
            build_figure_package(changed,pub)

    def test_blank_cn_and_synthetic_caption(self):
        cycles=fixtures.CYCLES.replace("Cycle=1","Segment 2 chrX 10 20\nCycle=1")+"Cycle=2;Copy_count=2;Segments=2+\n"
        data=build_multilayer_data(fixtures.report(cycles=cycles,assembly="Synthetic",origin=None))
        base=make_circular_multilayer_figure(data)
        pub=prepare_publication_figure(data,base,visible_layers=LAYERS,layout="Circular tracks",
                                       profile="Manuscript",title="My selected path")
        self.assertIn("Synthetic demonstration",pub["figure"].layout.title.text)
        self.assertIn("Synthetic demonstration (invented data)",pub["caption"])
        self.assertIn("Graph CN is not assessed; no values are imputed",pub["caption"])
        self.assertIn("Empty tracks do not establish biological absence",pub["caption"])
        self.assertIn("circular closure is drawn once",pub["caption"])
        self.assertNotIn("sequence traversal tiles",pub["caption"])
        self.assertFalse(any(t.name=="Reported graph sequence CN" for t in pub["figure"].data))

    def test_bad_settings_rejected(self):
        data=self.annotated()
        fig=make_multilayer_figure(data)
        base=dict(visible_layers=LAYERS,layout="Linear tracks")
        for changed in (dict(profile="Unknown"),dict(visible_layers=["Genes","Genes"]),dict(title="two\nlines"),
                        dict(title="x"*121),dict(selected_fragment=9),dict(focus=True),
                        dict(layout="Circular tracks",focus=True,selected_fragment=1)):
            with self.subTest(changed=changed), self.assertRaises(ValueError):
                prepare_publication_figure(data,fig,**dict(base,**changed))
