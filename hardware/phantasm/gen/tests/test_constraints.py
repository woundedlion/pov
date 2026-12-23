import json
import sys
import unittest
from pathlib import Path

GEN = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(GEN))

from committed_boards import committed_project  # noqa: E402
from constraints import (DEFAULT_CLASS_MINIMUMS, NEW_LAYOUT_RULES, REQUIRED_SEVERITIES,  # noqa: E402
                         ERROR_IF_PRESENT, PARITY_IF_PRESENT, RULE_MINIMUMS,
                         UNPLACED_DEFAULT_CLASS, UNPLACED_RULES,
                         rule_checks, rule_shortfalls, apply_project_floors)

UNPLACED_PROJECT = committed_project("1.2") / "phantasm.kicad_pro"


def default_class(project):
    return next(item for item in project["net_settings"]["classes"]
                if item["name"] == "Default")


class UnplacedProjectConstraintTests(unittest.TestCase):
    """Captured unplaced values that the generator's constraint floors must not undercut."""

    def setUp(self):
        self.project = json.loads(UNPLACED_PROJECT.read_text(encoding="utf-8"))

    def test_rules_match_the_captured_values(self):
        rules = self.project["board"]["design_settings"]["rules"]
        for field, expected in UNPLACED_RULES.items():
            with self.subTest(field=field):
                self.assertEqual(rules[field], expected)

    def test_unplaced_project_satisfies_new_layout_floors(self):
        settings = self.project["board"]["design_settings"]
        for field, minimum in NEW_LAYOUT_RULES.items():
            with self.subTest(field=field):
                self.assertGreaterEqual(settings["rules"][field], minimum)
        for name, required in REQUIRED_SEVERITIES.items():
            with self.subTest(severity=name):
                self.assertEqual(settings["rule_severities"][name], required)

    def test_default_net_class_matches_the_captured_values(self):
        default = default_class(self.project)
        for field, expected in UNPLACED_DEFAULT_CLASS.items():
            with self.subTest(field=f"Default.{field}"):
                self.assertEqual(default[field], expected)

    def test_constraints_stay_wider_than_the_routed_board(self):
        rules = self.project["board"]["design_settings"]["rules"]
        for field, minimum in RULE_MINIMUMS.items():
            with self.subTest(field=field):
                self.assertGreaterEqual(rules[field], minimum)
        default = default_class(self.project)
        for field, minimum in DEFAULT_CLASS_MINIMUMS.items():
            with self.subTest(field=f"Default.{field}"):
                self.assertGreaterEqual(default[field], minimum)


class RuleCheckTests(unittest.TestCase):
    def project(self):
        return {
            "board": {"design_settings": {
                "rules": {**RULE_MINIMUMS, **NEW_LAYOUT_RULES},
                "rule_severities": dict(REQUIRED_SEVERITIES)}},
            "net_settings": {"classes": [dict(DEFAULT_CLASS_MINIMUMS, name="Default")]},
        }

    def test_checks_every_floor_and_severity(self):
        checks = rule_checks(self.project(), RULE_MINIMUMS, DEFAULT_CLASS_MINIMUMS)
        self.assertEqual(
            set(checks),
            {*RULE_MINIMUMS, *NEW_LAYOUT_RULES,
             *(f"rule_severities.{name}" for name in REQUIRED_SEVERITIES),
             *(f"Default.{field}" for field in DEFAULT_CLASS_MINIMUMS)})
        self.assertTrue(all(met for _, _, met in checks.values()))
        self.assertEqual(rule_shortfalls(self.project(), RULE_MINIMUMS,
                                         DEFAULT_CLASS_MINIMUMS), {})

    def test_nonnumeric_rule_and_class_values_are_unmet_and_repaired(self):
        for value in ("0.2", True, False, None, [], {}):
            with self.subTest(value=value):
                project = self.project()
                project["board"]["design_settings"]["rules"]["min_clearance"] = value
                project["net_settings"]["classes"][0]["via_drill"] = value
                checks = rule_checks(project, RULE_MINIMUMS, DEFAULT_CLASS_MINIMUMS)
                self.assertFalse(checks["min_clearance"][2])
                self.assertFalse(checks["Default.via_drill"][2])
                apply_project_floors(project, RULE_MINIMUMS, DEFAULT_CLASS_MINIMUMS)
                self.assertEqual(rule_shortfalls(project, RULE_MINIMUMS, DEFAULT_CLASS_MINIMUMS), {})

    def test_nondict_class_entries_are_skipped(self):
        project = self.project()
        project["net_settings"]["classes"][:0] = [None, True, "Default", []]
        self.assertTrue(all(met for _, _, met in rule_checks(
            project, RULE_MINIMUMS, DEFAULT_CLASS_MINIMUMS).values()))
        apply_project_floors(project, RULE_MINIMUMS, DEFAULT_CLASS_MINIMUMS)
        self.assertEqual(rule_shortfalls(project, RULE_MINIMUMS, DEFAULT_CLASS_MINIMUMS), {})

    def test_omitted_drilled_pad_courtyard_severities_are_unmet(self):
        project = self.project()
        names = ("pth_inside_courtyard", "npth_inside_courtyard")
        for name in names:
            project["board"]["design_settings"]["rule_severities"].pop(name, None)
        self.assertEqual(rule_shortfalls(project, RULE_MINIMUMS, DEFAULT_CLASS_MINIMUMS),
                         {f"rule_severities.{name}": (None, "error") for name in names})

    def test_only_explicit_severity_downgrades_need_repair(self):
        project = self.project()
        severities = project["board"]["design_settings"]["rule_severities"]
        apply_project_floors(project, RULE_MINIMUMS, DEFAULT_CLASS_MINIMUMS)
        self.assertEqual(severities, REQUIRED_SEVERITIES)
        overrides = dict.fromkeys(ERROR_IF_PRESENT, "warning")
        overrides.update(clearance="ignore", track_width=None)
        severities.update(overrides)
        self.assertEqual(rule_shortfalls(project, RULE_MINIMUMS, DEFAULT_CLASS_MINIMUMS),
                         {f"rule_severities.{key}": (value, "error") for key, value in overrides.items()})
        apply_project_floors(project, RULE_MINIMUMS, DEFAULT_CLASS_MINIMUMS)
        for key in overrides:
            self.assertEqual(severities[key], "error")

    def test_shortfalls_are_the_unmet_checks(self):
        project = self.project()
        project["board"]["design_settings"]["rule_severities"]["silk_over_copper"] = "warning"
        del project["board"]["design_settings"]["rule_severities"]["hole_to_hole"]
        project["net_settings"]["classes"][0]["via_drill"] = 0
        self.assertEqual(
            rule_shortfalls(project, RULE_MINIMUMS, DEFAULT_CLASS_MINIMUMS),
            {"rule_severities.silk_over_copper": ("warning", "error"),
             "rule_severities.hole_to_hole": (None, "error"),
             "Default.via_drill": (0, DEFAULT_CLASS_MINIMUMS["via_drill"])})

    def test_parity_checks_require_a_reported_severity(self):
        for severity in ("ignore", "warning", "error"):
            with self.subTest(severity=severity):
                project = self.project()
                severities = project["board"]["design_settings"]["rule_severities"]
                severities.update(dict.fromkeys(PARITY_IF_PRESENT, severity))
                expected = ({f"rule_severities.{name}": ("ignore", "warning")
                             for name in PARITY_IF_PRESENT} if severity == "ignore" else {})
                self.assertEqual(
                    rule_shortfalls(project, RULE_MINIMUMS, DEFAULT_CLASS_MINIMUMS), expected)
                apply_project_floors(project, RULE_MINIMUMS, DEFAULT_CLASS_MINIMUMS)
                self.assertEqual(
                    {name: severities[name] for name in PARITY_IF_PRESENT},
                    dict.fromkeys(PARITY_IF_PRESENT, "warning" if severity == "ignore" else severity))


if __name__ == "__main__":
    unittest.main()
