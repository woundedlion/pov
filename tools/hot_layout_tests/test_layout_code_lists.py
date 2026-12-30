# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Cache-key and build-input source lists cover the modules that their entry points import."""

from __future__ import annotations

import ast
from collections.abc import Iterable, Iterator
import configparser
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import layout_audit
import layout_benchmark
import layout_experiments
import layout_pipeline
import layout_search
import layout_trg
from teensy_size_trail import BUILD_INPUTS

TOOLS = Path(__file__).resolve().parent.parent

_PROGRAM_READERS = {
    "cpp_roster.py": "reads the playlist of the keyed image",
    "elf32.py": "reads the keyed image",
    "teensy_gate.py": "gates the firmware link",
}
_MANIFEST_READERS = {
    "layout_cache.py": "writes the manifest without changing it",
    "layout_calibration.py": "judges a model's calibration, which the link and its manifest do not use",
}
_CAPTURE_EXCLUSIONS = {
    "cpp_roster.py": "the playlist is in the evidence digest",
    "hot_layout.py": "the roster and playlist are in the evidence digest",
    "layout_audit.py": "looks up the image for a new run",
    "layout_cache.py": "digests the files in the evidence key",
    "phantasm_report.py": "formats a finished sweep",
}
_CAPTURE_READERS = {
    "layout_capture.py": "parses calibration captures, and the fitted model is in the key",
    "layout_qualify.py": "supplies control names for calibration, and the fitted model is in the key",
    "qualify_phantasm.py": "parses calibration captures, and the fitted model is in the key",
}


def build_hooks() -> set[str]:
    """Return the image-changing Python hooks declared by PlatformIO."""
    config = configparser.RawConfigParser(inline_comment_prefixes=(";",))
    config.read_string((TOOLS.parent / "platformio.ini").read_text(encoding="utf-8"))
    config.read([TOOLS.parent / path for path in config.get("platformio", "extra_configs", fallback="").split()],
                encoding="utf-8")
    paths = {item.split(":", 1)[-1] for section in config.values()
             for item in section.get("extra_scripts", "").split()}
    # pio_ccache.py only wraps compiler invocations in ccache.
    return {path.removeprefix("tools/") for path in paths if path.startswith("tools/")} - {"pio_ccache.py"}


def link_hook_dependencies() -> set[str]:
    """Return the Python files that `teensy_hot_layout.py` relinks for."""
    tree = ast.parse((TOOLS / "teensy_hot_layout.py").read_text(encoding="utf-8"))
    values = [node.value for node in ast.walk(tree) if isinstance(node, ast.Assign)
              and any(isinstance(target, ast.Name) and target.id == "_deps" for target in node.targets)]
    return {node.value for value in values for node in ast.walk(value)
            if isinstance(node, ast.Constant) and str(node.value).endswith(".py")}


def runtime_nodes(node: ast.AST) -> Iterator[ast.AST]:
    """Walk `node`, including function bodies, without its `TYPE_CHECKING` blocks."""
    yield node
    typing_only = isinstance(node, ast.If) and isinstance(node.test, ast.Name) and node.test.id == "TYPE_CHECKING"
    for child in node.orelse if typing_only else ast.iter_child_nodes(node):
        yield from runtime_nodes(child)


def imported_tools(name: str) -> set[str]:
    """Return the modules in `tools/` that a tool imports at any scope."""
    names: set[str] = set()
    for node in runtime_nodes(ast.parse((TOOLS / name).read_text(encoding="utf-8"))):
        if isinstance(node, ast.Import):
            names.update(alias.name for alias in node.names)
        elif isinstance(node, ast.ImportFrom) and node.module:
            names.add(node.module)
    return {f"{module}.py" for module in names if (TOOLS / f"{module}.py").is_file()}


def import_closure(entries: Iterable[str], excluded: Iterable[str]) -> tuple[set[str], set[str]]:
    """Return the modules reachable without entering `excluded`, and the exclusions met on the way."""
    reached: set[str] = set()
    met: set[str] = set()
    pending = list(entries)
    while pending:
        name = pending.pop()
        if name in excluded:
            met.add(name)
        elif name not in reached:
            reached.add(name)
            pending.extend(imported_tools(name))
    return reached, met


class CodeListTests(unittest.TestCase):
    def test_search_helpers_do_not_import_the_driver(self) -> None:
        helpers = ("layout_alias.py", "layout_neighborhood.py", "layout_workload.py")
        reached, _ = import_closure(helpers, ())
        self.assertNotIn("layout_search.py", reached)

    def test_capture_keys_exclude_qualification_policy(self) -> None:
        for modules in (layout_experiments.CAPTURE_CODE, layout_pipeline.CAPTURE_CODE):
            self.assertIn("layout_capture.py", modules)
            self.assertNotIn("layout_qualify.py", modules)

    def test_code_lists_cover_the_import_closure_of_their_entry_modules(self) -> None:
        hooks = build_hooks()
        self.assertTrue(hooks)
        # Exclusions also cut off everything that only they import.
        for label, listed, entries, excluded in (
            ("floors", layout_pipeline.FLOOR_CODE, ("layout_model.py",), {
                **_PROGRAM_READERS,
                "layout_cache.py": "stores the floors without changing them",
                "layout_calibration.py": "the replacement policy and refill cost it accepts are in the key",
            }),
            ("traces", layout_pipeline.TRACE_CODE, ("armv7m_trace.py", "layout_payloads.py"), {
                "layout_model.py": "FLOOR_CODE keys the floors, and evidence is classified again before a search",
                "layout_compact.py": "compact copies carry their own schema and source version",
                "layout_cache.py": "writes the trace without changing it",
                "layout_calibration.py": "a trace does not depend on refill costs",
            }),
            ("archived captures", layout_experiments.CAPTURE_CODE, ("layout_capture.py",), {
                **_CAPTURE_EXCLUSIONS,
                "layout_calibration.py": "validates calibration models independently of capture parsing",
                "teensy_memory.py": "defines memory regions for placement records",
            }),
            ("archived placements", layout_experiments.PLACEMENT_CODE, ("layout_audit.py", "layout_model.py"), {
                **_MANIFEST_READERS,
                "layout_native.py": "replays traces without reading placements from a manifest",
            }),
            ("render hashes", layout_pipeline.RENDER_HASH_CODE, ("teensy_render_hash.py", "teensy_upload.py"), {
                "layout_calibration.py": "validates cost models independently of device hashes",
                "teensy_memory.py": "defines memory regions for placement records",
            }),
            ("device captures", layout_pipeline.CAPTURE_CODE,
             ("layout_capture.py", "profile_capture.py", "teensy_upload.py"), {
                **_CAPTURE_EXCLUSIONS,
                "layout_records.py": "validates captures whose stored values come from the log or key",
                "teensy_memory.py": "supplies the clock for counter validation outside device capture parsing",
            }),
            ("manifests", layout_audit.MANIFEST_CODE, ("layout_audit.py",), _MANIFEST_READERS),
            ("relinks", layout_pipeline.RELINK_CODE, hooks, _MANIFEST_READERS),
            ("search", layout_search.SEARCH_CODE, ("layout_search.py", "layout_payloads.py"), {
                **_PROGRAM_READERS, **_CAPTURE_READERS,
                "armv7m_trace.py": "the traces it writes are in the key",
                "layout_cache.py": "stores results without changing them",
            }),
            ("reuse graphs", layout_trg.TRG_CODE, ("layout_trg.py",), {
                **_PROGRAM_READERS,
                "armv7m_trace.py": "the compact runs are in the key",
                "layout_cache.py": "stores the graphs without changing them",
                "layout_model.py": "decodes compact runs keyed by digest and checks graphs against replay",
                "layout_records.py": "supplies the episode limit and identifies ITCM selectors, both in the key",
                "layout_reference.py": "the reference placement is in the key",
            }),
            ("campaign", layout_benchmark.CAMPAIGN_CODE, ("layout_benchmark.py", "flash_layout.py"), {
                "device_lock_guard.py": "serializes ledger updates outside benchmark trials",
                "phantasm_report.py": "formats a finished sweep",
            }),
            ("link hook", link_hook_dependencies(), ("teensy_hot_layout.py",), _MANIFEST_READERS),
            ("firmware inputs", {item.removeprefix("tools/") for item in BUILD_INPUTS}, hooks,
             _MANIFEST_READERS),
        ):
            with self.subTest(label):
                if label != "firmware inputs":
                    self.assertEqual([name for name in listed if not (TOOLS / name).is_file()], [])
                reached, met = import_closure(entries, excluded)
                self.assertEqual(reached - set(listed), set(), "imported but not listed")
                self.assertEqual(set(excluded) - met, set(), "excluded but not imported")
                self.assertEqual(set(excluded) & set(listed), set(), "excluded but listed")


if __name__ == "__main__":
    unittest.main()
