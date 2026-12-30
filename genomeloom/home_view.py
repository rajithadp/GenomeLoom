"""Data-free entry point for GenomeLoom; no analysis runs on the landing page."""
from pathlib import Path

import streamlit as st

from genomeloom import __version__

WORKSPACES = ("Home", "Genome viewer", "ecDNA analysis", "Amplicon Explorer")
REPOSITORY = "https://github.com/rajithadp/GenomeLoom"
_PREVIEW = Path(__file__).with_name("assets") / "home_genome_preview.png"
GENOMELOOM_LOGO = Path(__file__).with_name("assets") / "genomeloom_logo.png"


def _navigate(workspace, workflow=None, input_mode=None):
    # Button callbacks run before the next script render. In particular, do not
    # mutate the sidebar radio's value after it has already been instantiated.
    if workspace not in WORKSPACES:
        raise ValueError("Unknown GenomeLoom workspace.")
    st.session_state["workspace_mode"] = workspace
    if workflow is not None:
        st.session_state["guided_workflow"] = workflow
    if input_mode is not None:
        st.session_state["independent_input_mode"] = input_mode


def show_home():
    """Present GenomeLoom workspaces without running an analysis."""

    if GENOMELOOM_LOGO.is_file():
        icon, title = st.columns([1, 12], gap="small")
        with icon:
            st.image(str(GENOMELOOM_LOGO), width=72)
        with title:
            st.title("GenomeLoom")
    else:
        st.title("GenomeLoom")
    st.subheader("Explore genomic architecture")

    st.markdown(
        "An interactive workspace for long-read genome visualization, "
        "amplified DNA analysis and structural interpretation."
    )

    st.caption(
        f"v{__version__} · Open-source research software · MIT license"
    )

    st.subheader("Choose a workspace")

    genome, ecdna, amplicon = st.columns(3, gap="medium")

    with genome:
        with st.container(border=True):
            st.markdown("#### Genome viewer")
            st.write(
                "Explore copy number, structural variants, "
                "genes and methylation."
            )
            st.caption("EPI2ME outputs or individual genomic tracks.")
            st.button(
                "Open genome viewer",
                key="home_genome",
                on_click=_navigate,
                args=("Genome viewer",)
            )

    with ecdna:
        with st.container(border=True):
            st.markdown("#### ecDNA analysis")
            st.write(
                "Discover amplified regions and reconstruct "
                "candidate architectures."
            )
            st.caption("ONT BAM or graph · Experimental")
            st.button(
                "Open ecDNA analysis",
                key="home_ecdna",
                on_click=_navigate,
                args=("ecDNA analysis",)
            )

    with amplicon:
        with st.container(border=True):
            st.markdown("#### Amplicon Explorer")
            st.write(
                "Visualize, annotate and compare "
                "reconstructed architectures."
            )
            st.caption("AmpliconArchitect, CoRAL or Decoil outputs.")
            st.button(
                "Open Amplicon Explorer",
                key="home_amplicon",
                on_click=_navigate,
                args=("Amplicon Explorer",)
            )

    st.divider()

    demo, preview = st.columns([1, 1], gap="medium")

    with demo:
        st.subheader("Try GenomeLoom")
        st.write(
            "Explore an invented reconstruction example "
            "without uploading sequencing data."
        )

        st.button(
            "Try a reconstruction example",
            key="home_demo",
            type="primary",
            on_click=_navigate,
            args=(
                "ecDNA analysis",
                "GenomeLoom reconstruction",
                "Invented example"
            )
        )

        st.markdown(
            f"[User guide]({REPOSITORY}/blob/main/docs/USER_GUIDE.md)"
            f" · [GitHub repository]({REPOSITORY})"
        )

    with preview:
        if _PREVIEW.is_file():
            st.image(
                str(_PREVIEW),
                caption="Genome viewer example."
            )

    st.divider()
    st.caption(
        "Research use only. Circular graph hypotheses are not "
        "proof of physical ecDNA. Bounded searches may omit "
        "valid structures."
    )
