"""Pure routing regression: every existing view is reachable, no input changes."""
import unittest
from genomeloom.amplicon_navigation import (
    SECTIONS, DEFAULT_SECTION, INDEPENDENT_VIEWS, section_for, resolve_navigation,
    remember_navigation, queue_navigation, PENDING_KEY,
)
from genomeloom.topology_style import (
    chromosome_palette, occurrence_label, circular_layout, linear_layout, topology_plot_config,
)


class NavigationTests(unittest.TestCase):
    def test_existing_views_have_exactly_one_section(self):
        actual=[v for values in SECTIONS.values() for v in values]
        self.assertEqual(len(actual),13)
        self.assertEqual(set(actual),{
            "Reconstructed paths","Dashboard","Breakpoint graph","Graph-to-path consistency",
            "Copy-number flow","Path annotations","Breakpoint read evidence","Integrated report",
            "Classifier features","Integrated visualisation","Architecture comparison",
            "Cross-caller amplicon matching","Native reconstructions",
        })
        for section,views in SECTIONS.items():
            for view in views:
                self.assertEqual(section_for(view),section)
        self.assertEqual(INDEPENDENT_VIEWS,{"Native reconstructions","Cross-caller amplicon matching"})

    def test_switch_and_restore(self):
        self.assertEqual(resolve_navigation(),(DEFAULT_SECTION,"Reconstructed paths"))
        memory=remember_navigation(None,"Explore","Dashboard")
        self.assertEqual(resolve_navigation(memory,widget_section="Evidence",widget_view="Dashboard"),
                         ("Evidence","Graph-to-path consistency"))
        memory=remember_navigation(memory,"Evidence","Classifier features")
        self.assertEqual(resolve_navigation(memory,widget_section="Explore",widget_view="Classifier features"),
                         ("Explore","Dashboard"))
        self.assertEqual(resolve_navigation(memory),("Evidence","Classifier features"))
        self.assertEqual(resolve_navigation(memory,widget_section="Report",widget_view="Classifier features"),
                         ("Report","Integrated report"))

    def test_project_action_prioritizes_pending_without_mutating_data(self):
        state={"amplicon_project":{"id":"fixture"},"project_path_selection":{"path_id":15}}
        queue_navigation(state,"Dashboard")
        self.assertEqual(state[PENDING_KEY],"Dashboard")
        self.assertEqual(resolve_navigation(widget_section="Report",widget_view="Integrated report",
                                            pending=state[PENDING_KEY]),("Explore","Dashboard"))
        self.assertEqual(state["project_path_selection"],{"path_id":15})
        self.assertEqual(state["amplicon_project"],{"id":"fixture"})
        with self.assertRaises(ValueError):
            queue_navigation(state,"Not a view")
        with self.assertRaises(ValueError):
            remember_navigation({},"Report","Dashboard")

    def test_invalid_stale_widget_choices_recover(self):
        self.assertEqual(resolve_navigation({"section":"Removed","views":{}},
                                            widget_section="Removed",widget_view="Stale"),
                         ("Explore","Reconstructed paths"))
        self.assertEqual(resolve_navigation({"section":"Explore","views":{"Explore":"Removed"}}),
                         ("Explore","Reconstructed paths"))


class TopologyStyleTests(unittest.TestCase):
    def test_shared_display_configuration(self):
        self.assertEqual(chromosome_palette(["chr8","chr11","chr8"]),chromosome_palette(["chr11","chr8"]))
        self.assertEqual(occurrence_label(1,"-"),"1-")
        self.assertEqual(circular_layout(1691816,"reported circle")["annotations"][0]["text"],
                         "1,691,816 bp<br>reported circle")
        self.assertEqual(linear_layout(2500)["xaxis"]["range"],[0,2500])
        self.assertEqual(topology_plot_config()["toImageButtonOptions"]["format"],"svg")


if __name__=="__main__":
    unittest.main()
