"""Presentation-only styling and source-aware, self-contained figure packages.

No caller, projection, graph audit or read scan is run here. The data are the
existing validated multilayer snapshot, including any hidden tracks.
"""
from __future__ import annotations

from collections import Counter
import hashlib
from html import escape
import io
import json
import textwrap
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED

import plotly
import plotly.graph_objects as go

from genomeloom import __version__
from genomeloom.multilayer_data import LAYERS
from genomeloom.multilayer_inspection import CN_LAYER
from genomeloom.multilayer_plot import figure_config

PROFILES = ("Interactive", "Manuscript", "Presentation")
_SHORT_LAYER = {CN_LAYER: "Graph CN", "Genes": "Genes",
                "Regulatory intervals": "Regulatory", "Classifier feature intervals": "Classifier",
                "Graph junction checks": "Graph checks", "BAM candidate scans": "BAM scans"}


def _text(value):
    """Plain, single-line source metadata; do not treat it as HTML."""
    return " ".join(str(value).split()) if value is not None else "Not declared"


def _settings(data, visible_layers, layout, labels, selected_fragment, focus, profile, title):
    if profile not in PROFILES:
        raise ValueError("Unknown figure profile.")
    visible=list(visible_layers)
    if len(set(visible))!=len(visible) or any(t not in LAYERS for t in visible):
        raise ValueError("Invalid visible layers.")
    if layout not in ("Linear tracks","Circular tracks"):
        raise ValueError("Unknown reconstruction layout.")
    if layout=="Circular tracks" and data["topology"]!="Reported cyclic path":
        raise ValueError("Circular tracks require a reported cyclic path.")
    if selected_fragment is not None and selected_fragment not in {f["order"] for f in data["fragments"]}:
        raise ValueError("Unknown selected fragment.")
    if focus and (layout!="Linear tracks" or selected_fragment is None):
        raise ValueError("Focus requires a selected fragment in linear tracks.")
    if not isinstance(title,str) or len(title)>120 or any(c in title for c in "\n\r"):
        raise ValueError("Figure title must be a single line of at most 120 characters.")
    return dict(profile=profile, layout=layout, visible_layers=[t for t in LAYERS if t in visible],
                show_labels=bool(labels), selected_fragment=selected_fragment,
                focus_selected_fragment=bool(focus), custom_title=title.strip())


def _style(fig, data, settings):
    """Copy the base figure; change only typography, axis labels and layout."""
    styled=go.Figure(fig)
    circular=settings["layout"]=="Circular tracks"
    profile=settings["profile"]
    title=settings["custom_title"]
    default_title=styled.layout.title.text
    # Invented data must stay visibly identified even with a custom title.
    if title:
        default_title="<br>".join(escape(line,quote=True) for line in
                                  textwrap.wrap(title,width=65 if circular else 90))
    if data["provenance"]["synthetic"]:
        default_title="Synthetic demonstration · "+default_title
    title_extra=25*default_title.count("<br>")
    styled.update_layout(title=dict(text=default_title))

    base_height=styled.layout.height or 600
    if profile=="Interactive":
        width,height=1600,base_height+title_extra
        if title_extra:
            styled.update_layout(margin=dict(t=65+title_extra))
    else:
        manuscript=profile=="Manuscript"
        font=14 if manuscript else 17
        width=(1200 if circular else 1600) if manuscript else (1440 if circular else 1920)
        height=max(base_height+125,(900 if circular else 700) if manuscript else (1000 if circular else 800))+title_extra
        styled.update_layout(font=dict(family="Arial, Helvetica, sans-serif",size=font,color="#233545"),
            title=dict(font=dict(size=font+5),x=.02,xanchor="left"),
            legend=dict(font=dict(size=font-1),orientation="h"),
            margin=dict(l=115 if circular else 30,r=140 if circular else 45,t=85+title_extra,b=225 if circular else 180),
            paper_bgcolor="#ffffff",height=height)
        if circular:
            # Four traversal landmarks, located at exact integer offsets. No
            # interpolation of fragment widths or source coordinates.
            total=data["path_length_bp"]
            offsets=sorted({(k*total)//4 for k in range(4)})
            styled.update_layout(polar=dict(angularaxis=dict(visible=True,showgrid=False,
                showline=False,ticks="",tickmode="array",tickvals=[360*x/total for x in offsets],
                ticktext=[f"{x:,} bp" for x in offsets],tickfont=dict(size=font-2))))
            names=["Fragments"]+[_SHORT_LAYER[t] for t in settings["visible_layers"]]
            # This ordering is part of the figure, not just surrounding web UI.
            lines=["Outer → inner: "+" · ".join(names[:4])]
            if len(names)>4:
                lines.append(" · ".join(names[4:]))
            styled.add_annotation(text="<br>".join(lines),xref="paper",yref="paper",x=.5,y=-.06,
                showarrow=False,xanchor="center",yanchor="top",align="center",font=dict(size=font-2))
        else:
            styled.update_layout(xaxis=dict(tickfont=dict(size=font-1),title_font=dict(size=font)),
                                 yaxis=dict(tickfont=dict(size=font-1)))
        # Retain exact bar labels and all trace geometry. Increase text size for
        # labels already admitted by the base plot; never force tiny labels.
        for trace in styled.data:
            if trace.type=="scatterpolar" and trace.mode=="text":
                trace.update(textfont=dict(size=font-1))
            if trace.type=="bar":
                trace.update(textfont=dict(size=font-1))
    styled.update_layout(width=width,height=height)
    return styled,(width,height)


def figure_caption(data, settings):
    """Plain-text caption draft tied to the exact figure-data snapshot."""
    p=data["provenance"]
    declared=("Synthetic demonstration (invented data)" if p["synthetic"] else
              f'Declared sample: {_text(p["declared_sample"])}')
    desc=[f'{declared}; reference: {_text(p["reference_assembly"])}; '
          f'declared AA coordinate convention: {_text(p["coordinate_origin"])}.',
          f'Path {data["path_id"]}: {data["topology"].lower()}, '
          f'{data["path_length_bp"]:,} bp and {len(data["fragments"]):,} ordered fragment occurrences; '
          f'reported path copy count {data["path_copy_count"]}.',
          'Fragments are colored by source chromosome; dark outlines mark reverse orientation and occurrence identity is retained. '
          'Coordinates along the reported traversal are 0-based half-open offsets, not genomic positions.']
    if settings["layout"]=="Circular tracks":
        desc.append('Concentric tracks run from outside to inside in this order: Fragments'+
                    ''.join('; '+t for t in settings["visible_layers"])+
                    '. Overlapping pieces occupy separate rings; circular closure is drawn once per visible junction layer.')
    elif data["topology"]=="Reported cyclic path":
        desc.append('The cyclic path is shown linearized; closure markers at the two ends represent the same occurrence.')
    if settings["selected_fragment"] is not None:
        f=next(r for r in data["fragments"] if r["order"]==settings["selected_fragment"])
        desc.append(f'Highlighted occurrence {f["order"]}: S{f["segment_id"]}{f["orientation"]}, '
                    f'path [{f["path_start0"]:,}, {f["path_end0"]:,}) bp.'+
                    (' Figure viewport is focused on this occurrence; the export data retain the complete path.'
                     if settings["focus_selected_fragment"] else ''))
    for layer in settings["visible_layers"]:
        statuses=[r["status"] for r in data["track_status"] if r["layer"]==layer]
        state="; ".join(f"{_text(s)} ({n} source/status record{'s' if n!=1 else ''})"
                        for s,n in sorted(Counter(statuses).items())) or "No assessment record"
        if layer==CN_LAYER:
            if data["sequence_copy_number"]:
                n=len(data["sequence_copy_number"])
                distinct=len({r["graph_line"] for r in data["sequence_copy_number"]})
                detail=f'{n:,} sequence traversal tiles, {distinct:,} distinct source graph lines. ' \
                       'Values are native graph CN retained by the all-path audit, not independently estimated cellular dosage.'
                if any(r["has_negative_reported_CN"] for r in data["sequence_copy_number"]):
                    detail+=' Negative native CN values are retained.'
            else:
                detail='Graph CN is not assessed; no values are imputed.'
        elif layer in ("Genes","Regulatory intervals","Classifier feature intervals"):
            count=sum(r["track"]==layer for r in data["annotation_pieces"]+data["classifier_pieces"])
            detail=f'{count:,} retained projected pieces along the complete path. Hatching denotes partial pieces.'
            if not count:
                detail+=' Empty tracks do not establish biological absence.'
        elif layer=="Graph junction checks":
            detail=f'{len(data["junctions"]):,} original graph-check occurrences along the complete path; checks assess reported graph structure.'
        else:
            states=Counter(r["read_display_status"] for r in data["junctions"])
            detail='Occurrence statuses: '+(', '.join(f'{_text(k)}={v}' for k,v in sorted(states.items())) or 'No junction occurrences')+'. '
            detail+='Repeated occurrences may share a scan ID; counts are not added as independent reads.'
        desc.append(f'{layer} — {state}. {detail}')
    hidden=[t for t in LAYERS if t not in settings["visible_layers"]]
    if hidden:
        desc.append('Hidden layers (retained in full JSON): '+', '.join(hidden)+'.')
    desc.append('All displayed paths and classifier intervals are computational reports or coordinate projections. '
                'They do not establish physical ecDNA localization, independent reconstruction accuracy, full-path phasing or gene function.')
    desc.append('Integrated report snapshot SHA-256: '+data["source_report_sha256"]+'.')
    return "\n\n".join(desc)+"\n"


def _json_text(obj):
    return json.dumps(obj,ensure_ascii=False,allow_nan=False,indent=2,sort_keys=True)+"\n"


def prepare_publication_figure(data, base_figure, *, visible_layers, layout, labels=True,
                               selected_fragment=None, focus=False, profile="Interactive", title=""):
    """Build styled preview and individual exports from one report-backed figure."""
    settings=_settings(data,visible_layers,layout,labels,selected_fragment,focus,profile,title)
    styled,(width,height)=_style(base_figure,data,settings)
    config=figure_config(data,styled,layout="circular" if layout=="Circular tracks" else "linear")
    stem=config["toImageButtonOptions"]["filename"]
    if profile!="Interactive":
        stem+="_"+profile.lower()
    config["toImageButtonOptions"].update(width=width,height=height,filename=stem)
    settings["svg_width_px"]=width
    settings["svg_height_px"]=height
    # Explicit, deterministic div ID; the HTML is self-contained and network-free.
    html=styled.to_html(full_html=True,include_plotlyjs=True,config=config,div_id="genomeloom-reconstruction")
    # Keep historical fields and add style metadata; no data filtered by visibility.
    export=dict(data,visible_layers=settings["visible_layers"],show_labels=settings["show_labels"],
                layout=layout,selected_fragment=selected_fragment,focus_selected_fragment=focus,
                figure_settings=settings)
    return dict(figure=styled,config=config,settings=settings,filename_stem=stem,
                html=html,figure_data_json=_json_text(export),caption=figure_caption(data,settings),
                plotly_json=_json_text(json.loads(styled.to_json())))


def build_figure_package(data, publication):
    """Create a checksummed ZIP whose figure and full data belong to one snapshot."""
    stem=publication["filename_stem"]
    files={
        stem+".html":publication["html"].encode("utf-8"),
        "figure_data.json":publication["figure_data_json"].encode("utf-8"),
        "figure_caption.txt":publication["caption"].encode("utf-8"),
        "plotly_figure.json":publication["plotly_json"].encode("utf-8"),
    }
    manifest=dict(package_schema_version=1,genomeloom_version=__version__,plotly_version=plotly.__version__,
                  source_report_sha256=data["source_report_sha256"],path_id=data["path_id"],
                  figure_settings=publication["settings"],figure_config=publication["config"],
                  source_provenance=data["provenance"],
                  scope="Presentation export only; not independent reconstruction or biological validation.",
                  svg_export="Use the camera in the interactive figure; SVG is not embedded in this ZIP.",
                  files=[dict(name=name,bytes=len(raw),sha256=hashlib.sha256(raw).hexdigest())
                         for name,raw in sorted(files.items())])
    payload=json.loads(publication["figure_data_json"])
    if (any(payload.get(k)!=v for k,v in data.items())
            or payload.get("figure_settings")!=publication["settings"]):
        raise ValueError("Figure data and report snapshot or presentation settings do not match.")
    files["manifest.json"]=_json_text(manifest).encode("utf-8")
    stream=io.BytesIO()
    with ZipFile(stream,"w",compression=ZIP_DEFLATED,compresslevel=6) as archive:
        for name,raw in sorted(files.items()):
            # Fixed metadata for reproducible packaging in the same software version.
            entry=ZipInfo(name,date_time=(1980,1,1,0,0,0))
            entry.compress_type=ZIP_DEFLATED
            archive.writestr(entry,raw)
    return stream.getvalue()
