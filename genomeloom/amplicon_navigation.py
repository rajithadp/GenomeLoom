"""Small navigation model for the independent Amplicon Explorer workspace.

Widget state is temporary in Streamlit; remembered section/view choices and
queued project actions live separately. No scientific inputs are modified.
"""
from __future__ import annotations

SECTIONS = {
    "Explore": ("Reconstructed paths", "Dashboard", "Integrated visualisation",
                "Path annotations", "Breakpoint graph"),
    "Evidence": ("Graph-to-path consistency", "Copy-number flow",
                 "Breakpoint read evidence", "Classifier features"),
    "Native & compare": ("Native reconstructions", "Architecture comparison",
                         "Cross-caller amplicon matching"),
    "Report": ("Integrated report",),
}
DEFAULT_SECTION = "Explore"
SECTION_KEY = "amplicon_section"
VIEW_KEY = "amplicon_view_mode"
MEMORY_KEY = "amplicon_navigation_memory"
PENDING_KEY = "amplicon_pending_view"
INDEPENDENT_VIEWS = frozenset(("Native reconstructions", "Cross-caller amplicon matching"))


def section_for(view: str) -> str:
    """Return the sole owning section of an existing view."""
    for section, views in SECTIONS.items():
        if view in views:
            return section
    raise ValueError(f"Unknown Amplicon Explorer view: {view}")


def resolve_navigation(memory=None, *, widget_section=None, widget_view=None, pending=None):
    """Resolve the current controls against durable navigation and queued actions.

    A queued project action has priority. Otherwise keep a valid current
    widget choice; on a section change restore that section's last view or
    use its first view. Off-screen widget cleanup cannot lose the memory.
    """
    memory = memory or {}
    remembered = memory.get("views", {})
    if pending is not None:
        return section_for(pending), pending
    section = widget_section if widget_section in SECTIONS else memory.get("section")
    if section not in SECTIONS:
        section = DEFAULT_SECTION
    views = SECTIONS[section]
    if widget_view in views:
        return section, widget_view
    last = remembered.get(section)
    return section, last if last in views else views[0]


def remember_navigation(memory, section, view):
    """Keep the last selected view of each section, retaining no widget IDs."""
    if section_for(view) != section:
        raise ValueError("View is not in the selected section.")
    remembered = dict((memory or {}).get("views", {}))
    remembered[section] = view
    return dict(section=section, views=remembered)


def queue_navigation(state, view):
    """Schedule an intentional route transition before the next widget render."""
    section_for(view)
    state[PENDING_KEY] = view


def show_navigation():
    """Render a compact sidebar menu, keeping the previous public view names."""
    import streamlit as st

    state = st.session_state
    memory = state.get(MEMORY_KEY, {})
    pending = state.pop(PENDING_KEY, None)
    section, view = resolve_navigation(memory,
        widget_section=state.get(SECTION_KEY), widget_view=state.get(VIEW_KEY),
        pending=pending)
    # Set only before widget construction; a project loader below must queue
    # changes, not mutate an already-instantiated widget.
    if state.get(SECTION_KEY) != section:
        state[SECTION_KEY] = section
    st.sidebar.markdown("**Amplicon Explorer**")
    chosen_section = st.sidebar.radio("Section", list(SECTIONS), key=SECTION_KEY)
    if chosen_section != section:
        # Defensive for a first render/default normalization.
        section, view = resolve_navigation(memory, widget_section=chosen_section,
                                           widget_view=state.get(VIEW_KEY))
    if state.get(VIEW_KEY) != view:
        state[VIEW_KEY] = view
    chosen_view = st.sidebar.radio("Inspect", list(SECTIONS[section]), key=VIEW_KEY)
    state[MEMORY_KEY] = remember_navigation(memory, section, chosen_view)
    return chosen_view
