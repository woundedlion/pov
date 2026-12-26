"""Phantasm project fixtures and committed board paths."""

from pathlib import Path
import sys

GEN = Path(__file__).resolve().parents[1]
if str(GEN) not in sys.path:
    sys.path.insert(0, str(GEN))

from constraints import (  # noqa: E402
    DEFAULT_CLASS_MINIMUMS, NEW_LAYOUT_RULES, REQUIRED_SEVERITIES, ROUTED_REVISION, RULE_MINIMUMS,
)

PROJECTS = Path(__file__).resolve().parents[2]


def compliant_project():
    return {
        "board": {"design_settings": {
            "rules": {**RULE_MINIMUMS, **NEW_LAYOUT_RULES},
            "rule_severities": dict(REQUIRED_SEVERITIES)}},
        "net_settings": {"classes": [dict(DEFAULT_CLASS_MINIMUMS, name="Default")]},
    }


def committed_project(revision=ROUTED_REVISION):
    return PROJECTS / revision


def committed_board(revision=ROUTED_REVISION):
    return committed_project(revision) / "phantasm.kicad_pcb"
