"""Drive the public sidebar controls rather than mutating test session state."""
from genomeloom.amplicon_navigation import SECTION_KEY, VIEW_KEY, section_for


def navigate_amplicon(at, view):
    section=section_for(view)
    if at.sidebar.radio(key=SECTION_KEY).value != section:
        at.sidebar.radio(key=SECTION_KEY).set_value(section).run()
    if at.sidebar.radio(key=VIEW_KEY).value != view:
        at.sidebar.radio(key=VIEW_KEY).set_value(view).run()
    assert at.sidebar.radio(key=VIEW_KEY).value == view
    return at
