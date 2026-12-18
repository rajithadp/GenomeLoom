from navigation_helpers import navigate_amplicon
import gzip
from pathlib import Path
import pytest

pytest.importorskip("streamlit")
pytest.importorskip("plotly")


def test_demo_and_local_annotation_ui(tmp_path,monkeypatch):
    from streamlit.testing.v1 import AppTest
    app=Path(__file__).resolve().parents[1]/"genomeloom"/"app.py"
    monkeypatch.chdir(tmp_path)
    at=AppTest.from_file(str(app),default_timeout=30).run()
    at.sidebar.radio(key="workspace_mode").set_value("Amplicon Explorer").run()
    navigate_amplicon(at, "Path annotations")
    assert not at.error and not at.exception
    assert len(at.metric)==4
    pieces=at.dataframe[3].value
    assert pieces[pieces.feature_name=="Demo gene B"].shape[0]==2
    assert set(pieces[pieces.feature_name=="Demo gene B"].projected_strand)=={"+"}
    at.text_input(key="annot_search").set_value("Demo gene B").run()
    assert at.dataframe[3].value.shape[0]==2
    at.selectbox(key="amplicon_path_id").set_value(2).run()
    assert not at.exception and not at.error
    cycle=tmp_path/"local_cycles.txt"
    cycle.write_text("Segment\t1\tchr1\t1\t100\nCycle=1;Copy_count=3;Segments=1-\n")
    gtf=tmp_path/"genes.gtf.gz"
    with gzip.open(gtf,"wt") as f:
        f.write('chr1\ttest\tgene\t1\t10\t.\t+\t.\tgene_id "G";\n')
    at.radio(key="amplicon_source_mode").set_value("Local cycles file").run()
    at.text_input(key="amplicon_local_path").set_value(str(cycle)).run()
    assert any("explicit" in w.value for w in at.warning)
    at.selectbox(key="amplicon_assembly").set_value("GRCh38").run()
    at.selectbox(key="annot_origin").set_value("1-based inclusive").run()
    at.selectbox(key="annot_assembly").set_value("GRCh37").run()
    assert not at.metric
    at.selectbox(key="annot_assembly").set_value("GRCh38").run()
    at.checkbox(key="annot_confirm_reference").check().run()
    at.radio(key="annot_genes_mode").set_value("Local file").run()
    at.text_input(key="annot_genes_local").set_value(str(gtf)).run()
    assert not at.error and not at.exception
    # Search widget state may be reset while the input UI is hidden.
    at.text_input(key="annot_search").set_value("").run()
    row=at.dataframe[3].value.iloc[0]
    assert (row.path_start0,row.path_end0,row.projected_strand)==(90,100,"-")


def test_annotation_plot_reserves_legend_space():
    import io
    from genomeloom.amplicons import DEMO_CYCLES, parse_cycles
    from genomeloom.annotation_view import DEMO_GTF, DEMO_BED, make_annotation_figure
    from genomeloom.path_annotations import parse_features, project_features
    p=parse_cycles(DEMO_CYCLES).paths[0]
    features=parse_features(io.StringIO(DEMO_GTF),"GTF","Genes")+parse_features(io.StringIO(DEMO_BED),"BED","Regulatory intervals")
    fragments,pieces,_=project_features(p,features,origin="1-based inclusive",path_assembly="Synthetic",annotation_assembly="Synthetic")
    fig=make_annotation_figure(fragments,pieces,p.circular)
    assert fig.layout.legend.yref=="container"
    assert fig.layout.legend.yanchor=="bottom"
    assert fig.layout.margin.b>=150 and fig.layout.height>=470
