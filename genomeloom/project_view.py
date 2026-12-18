"""Opt-in shared local project selector; manual workflows remain available."""
from hashlib import sha256

import streamlit as st

from genomeloom.project_inputs import scan_project, profile_candidates, activate_project
from genomeloom.path_annotations import ORIGINS
from genomeloom.amplicon_navigation import queue_navigation, VIEW_KEY

_KEY = "amplicon_project"
_SCAN = "amplicon_project_scan"


def _clear_snapshots():
    for key in ("integrated_amplicon_snapshot", "classifier_feature_snapshot",
                "graph_junction_scan_result", "path_junction_scan_result", "path_profile_result",
                "project_path_selection", "project_path_id", "architecture_reconciliation_snapshot"):
        st.session_state.pop(key, None)


def show_project_loader():
    project = st.session_state.get(_KEY)
    if project:
        a, b = st.columns([4, 1])
        a.success(f'{project["sample"]} · {project["amplicon"]} · {project["assembly"]}')
        if b.button("Clear project", key="project_clear"):
            for key in (_KEY, _SCAN):
                st.session_state.pop(key, None)
            _clear_snapshots()
            if st.session_state.get(VIEW_KEY) == "Dashboard":
                queue_navigation(st.session_state, "Reconstructed paths")
            st.rerun()
        with st.expander("Loaded project details"):
            st.caption(project["root"])
            st.text(f'Cycles: {project["cycles_relative"]}\nGraph: {project["graph_relative"]}')
            st.caption("AA origin: " + (project["origin"] or "Unspecified"))
            st.text("Classifier: " + (project.get("profile_relative") or "Not selected"))
            st.caption("AA texts are retained as a session snapshot. Clear and rescan to change inputs. "
                       "Classifier outputs are read when requested.")
        return project
    with st.expander("Load a project folder (optional)"):
        st.caption("Select a local directory containing paired AmpliconArchitect results and optional classifier outputs. "
                   "File names identify candidates only; you confirm pairing and reference.")
        directory = st.text_input("Local project folder", key="project_root")
        if st.button("Scan project folder", key="project_scan"):
            st.session_state.pop(_SCAN, None)
            try:
                with st.spinner("Finding AA pairs and classifier profiles…"):
                    scan = scan_project(directory)
                # New scan token prevents stale confirmations even for the same folder.
                generation = st.session_state.get("project_scan_generation", 0) + 1
                st.session_state["project_scan_generation"] = generation
                st.session_state[_SCAN] = scan
            except (OSError, ValueError) as exc:
                st.error(f"Cannot scan project: {exc}")
        scan = st.session_state.get(_SCAN)
        if scan is None:
            return None
        st.caption(f'Scanned: {scan["root"]} · {len(scan["pairs"])} complete AA pair(s)')
        for warning in scan["warnings"]:
            st.warning(warning)
        if scan["unmatched"]:
            st.caption(f'{len(scan["unmatched"])} incomplete AA pair candidate(s) excluded.')
        for profile in scan["profiles"]:
            if profile["error"]:
                st.warning(f'{profile["id"]}: {profile["error"]}')
        pairs = {p["id"]:p for p in scan["pairs"]}
        if not pairs:
            st.info("No complete conventionally named AA pairs found. Use manual inputs below for other layouts.")
            return None
        generation = str(st.session_state["project_scan_generation"])
        pair_id = st.selectbox("AA pair", list(pairs), index=None, key="project_pair_"+generation)
        if pair_id is None:
            return None
        pair = pairs[pair_id]
        suffix = generation + "_" + sha256(pair_id.encode()).hexdigest()[:16]
        st.caption(f'Discovered sample: {pair["sample"]} · {pair["amplicon"]}')
        candidates = profile_candidates(scan, pair)
        valid = [p["id"] for p in candidates if p["n_matches"] == 1]
        for p in candidates:
            if p["n_matches"] != 1:
                st.warning(f'{p["id"]}: {p["n_matches"]} exact rows; ambiguous profile excluded.')
        with st.form("project_activate_"+suffix):
            assembly = st.selectbox("Project reference assembly", [None, "GRCh37", "GRCh38"],
                                    format_func=lambda x:x or "Select assembly")
            origin = st.selectbox("Original AA coordinate origin", [None,*ORIGINS],
                                  format_func=lambda x:x or "Unspecified (no spatial projection)")
            selected = st.selectbox("Classifier profile (optional)", [None,*valid],
                                    format_func=lambda x:x or "Do not import classifier outputs")
            version = st.text_input("Classifier version (optional)")
            confirmed = st.checkbox("Confirm cycles and graph refer to the displayed sample, amplicon and declared reference/origin")
            classifier_confirmed = st.checkbox("If a profile is selected, confirm it was generated from these paired inputs and reference")
            load = st.form_submit_button("Load selected project")
        if load:
            try:
                project = activate_project(scan, pair_id=pair_id, assembly=assembly, origin=origin,
                                           confirmed=confirmed, profile_id=selected,
                                           classifier_confirmed=classifier_confirmed,
                                           classifier_version=version.strip())
                _clear_snapshots()
                st.session_state[_KEY] = project
                queue_navigation(st.session_state, "Dashboard")
                st.rerun()
            except (OSError, UnicodeError, ValueError) as exc:
                st.error(f"Cannot load project: {exc}")
    return None
