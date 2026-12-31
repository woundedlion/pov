# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Tests for relinked finalist verification."""

from __future__ import annotations

from dataclasses import replace
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))
from fixtures import make_trace  # noqa: E402
import hot_layout as hl  # noqa: E402
import layout_model as lm  # noqa: E402
import layout_records as lr  # noqa: E402
import layout_relink  # noqa: E402
import layout_search as ls  # noqa: E402


class FinalistRelinkTests(unittest.TestCase):
    def test_relink_benchmark_requires_the_complete_shortlist_and_evidence(self):
        roster = ["Knotwork", *(f"effect{i}" for i in range(45))]
        manifest = {"playlist": roster, "gates": {e: ["g"] for e in [*roster, "Knotwork.columns"]}}
        workloads = [ls.SearchWorkload(e, e) for e in roster]
        reports = {str(i): {
            "completed": True, "passed": True,
            "shortlist_finalist": {"candidate_id": str(i), "hex_sha256": str(i) * 64},
            "finalist_hex_sha256": str(i) * 64, "recomputed_floors": {
                w: {"two_way_refills": 3, "optimal_refills": 2, "accesses": 10} for w in roster
            },
        } for i in range(4)}
        self.assertEqual(layout_relink.relink_qualification(reports, manifest, workloads)["status"], "pass")
        pair = {key: reports[key] for key in ("0", "1")}
        qualification = layout_relink.relink_qualification(pair, manifest, workloads, expected_finalists=2)
        self.assertEqual(qualification["status"], "pass")
        self.assertEqual(qualification["verified_finalist_ids"], ["0", "1"])
        failing = {**pair, "0": {**pair["0"], "passed": False}}
        qualification = layout_relink.relink_qualification(failing, manifest, workloads, expected_finalists=2)
        self.assertEqual(qualification["status"], "fail")
        self.assertFalse(qualification["roster_reasons"])
        self.assertEqual(qualification["verified_finalist_ids"], ["1"])
        self.assertEqual(layout_relink.relink_qualification(reports, manifest, [])["status"], "unverified")
        workloads[0] = replace(workloads[0], is_transition=True)
        self.assertEqual(layout_relink.relink_qualification(reports, manifest, workloads)["status"], "unverified")
        workloads[0] = replace(workloads[0], warmup_runs=(lr.ByteRun("g", 0, 2),))
        self.assertEqual(layout_relink.relink_qualification(reports, manifest, workloads)["status"], "pass")
        del reports["0"]["recomputed_floors"]["Knotwork"]
        self.assertEqual(layout_relink.relink_qualification(reports, manifest, workloads)["status"], "unverified")
        reports["0"]["passed"] = False
        self.assertEqual(layout_relink.relink_qualification(reports, manifest, workloads)["status"], "fail")
        del reports["0"]
        self.assertEqual(layout_relink.relink_qualification(reports, manifest, workloads)["status"], "unverified")

    def test_relink_requires_column_gates_for_configured_playlist_effects(self):
        workloads = [ls.SearchWorkload("demo", "Demo")]
        manifest = {"playlist": ["Demo"], "gates": {"Demo": ["g"]}}
        with patch.dict(hl.COLUMN_CALLEES, {"Demo": {}, "OffPlaylist": {}}):
            missing = layout_relink.relink_qualification({}, manifest, workloads)
            self.assertTrue(missing["roster_reasons"])
            manifest["gates"]["Demo.columns"] = ["g"]
            complete = layout_relink.relink_qualification({}, manifest, workloads)
            self.assertFalse(complete["roster_reasons"])

    def test_relinked_gates_count_distinct_physical_lines(self):
        manifest = {"inputs": {s: {} for s in "abc"}, "gates": {"Knotwork.columns": list("abc")}}
        placement = {"a": (0x60000000, 8), "b": (0x60000008, 8), "c": (0x60004000, 8)}
        self.assertFalse(layout_relink._relink_manifest_issues(manifest, placement))
        placement["b"] = (0x60008000, 8)
        self.assertIn("Knotwork.columns", layout_relink._relink_manifest_issues(manifest, placement)[0])

    def schema1_args(self) -> dict:
        """Arguments of a schema 1 relink verification that passes."""
        recipe = {
            "schema": 1,
            "inputs": {"a": ["1" * 64, 32, 32, ["ForkFest"]], "b": ["2" * 64, 32, 32, ["ForkFest"]]},
            "intervals": [{"zone": "hot", "anchor": "previous_end", "before": ["a", "b"], "after": ["b", "a"]}],
        }
        ref_img = lr.ImageRecord(
            source_tree="t" * 40,
            source_commit="c" * 40,
            toolchain="gcc-11",
            flags=("-O2",),
            object_digests={"ForkFest.o": "d" * 64},
            playlist=("ForkFest",),
            recipe={"schema": 1, "inputs": {}, "intervals": []},
            recipe_status="applied",
            elf_sha256="e1" * 32,
            map_sha256="m1" * 32,
            hex_sha256="a1" * 32,
            manifest_sha256="f1" * 32,
        )
        fin_img = replace(
            ref_img,
            recipe=recipe,
            elf_sha256="e2" * 32,
            map_sha256="m2" * 32,
            hex_sha256="a2" * 32,
            manifest_sha256="f2" * 32,
        )
        ref_manifest = {
            "schema": 1,
            "playlist": ["ForkFest"],
            "regions": {hl.FLASH_OUTPUT: [0x60010000, 0x10000, "r" * 64]},
            "inputs": {
                "a": {"address": 0x60010000, "size": 32, "owners": ["ForkFest"], "sha256": "s1" * 32},
                "b": {"address": 0x60010020, "size": 32, "owners": ["ForkFest"], "sha256": "s2" * 32},
                "g": {"address": 0x60014000, "size": 32, "owners": ["ForkFest"], "sha256": "s3" * 32},
            },
            "veneers": {
                "v_stub": {"address": 0x60018000, "size": 8, "owners": ["ForkFest"], "sha256": "v1" * 32},
            },
            "gates": {"ForkFest": ["g"]},
        }
        # Relink places `a` in set 1 and `v_stub` in set 2.
        fin_manifest = json.loads(json.dumps(ref_manifest))
        fin_manifest["inputs"]["b"]["address"] = 0x60010000
        fin_manifest["inputs"]["a"]["address"] = 0x60010020
        fin_manifest["veneers"]["v_stub"]["address"] = 0x60018040

        runs = tuple(
            r
            for _ in range(20)
            for r in (
                lr.ByteRun("a", 0, 32, 1, 0x60010000),
                lr.ByteRun("g", 0, 32, 1, 0x60014000),
                lr.ByteRun("veneer:v_stub", 0, 8, 1, 0x60018000),
            )
        )
        trace = make_trace("w_fork", runs, anchor_us=57_000.0)
        model = lr.ModelRecord("lru", True, (5.0, 5.0), (5.0, 5.0), True)
        predicted_pl = {
            "b": (0x60010000, 32),
            "a": (0x60010020, 32),
            "g": (0x60014000, 32),
        }
        return dict(
            candidate_id="cand_01",
            reference_image=ref_img,
            reference_manifest=ref_manifest,
            finalist_image=fin_img,
            finalist_manifest=fin_manifest,
            proposed_recipe=recipe,
            predicted_placement=predicted_pl,
            workloads=[ls.SearchWorkload("w_fork", "ForkFest", trace=trace, allowances_us=200.0)],
            model=model,
            objective="max_min",
        )

    def test_relink_rejects_a_finalist_that_breaks_fidelity(self) -> None:
        args = self.schema1_args()
        image, manifest, workload = args["finalist_image"], args["finalist_manifest"], args["workloads"][0]
        inputs = manifest["inputs"]
        self.assertTrue(layout_relink.verify_relinked_finalist(**args).passed)
        rebuilt = "relinked from identical source, objects"
        cases = [
            (field, {"finalist_image": replace(image, **{field: value})}, rebuilt)
            for field, value in (
                ("source_tree", "u" * 40),
                ("source_commit", "d" * 40),
                ("toolchain", "gcc-12"),
                ("flags", ("-O3",)),
                ("object_digests", {"ForkFest.o": "e" * 64}),
                ("playlist", ("ForkFest", "AshCloud")),
            )
        ]
        cases += [
            ("unapplied recipe",
             {"finalist_image": replace(image, recipe_status="reference layout, requalify")},
             "did not apply cleanly"),
            ("another recipe",
             {"finalist_image": replace(image, recipe={"schema": 1, "inputs": {}, "intervals": []})},
             "differs from proposed recipe"),
            ("gate drift", {"finalist_manifest": {**manifest, "gates": {"ForkFest": ["a"]}}},
             "gate memberships drifted"),
            ("input set", {"finalist_manifest": {**manifest, "inputs": {
                **inputs, "extra": {**inputs["g"], "address": 0x60014020}}}},
             "input set differs"),
            ("input size", {"finalist_manifest": {**manifest, "inputs": {
                **inputs, "g": {**inputs["g"], "size": 64}}}},
             "input 'g' changed size on relink"),
            ("address drift", {"predicted_placement": {**args["predicted_placement"], "a": (0x60010040, 32)}},
             "non-cold input 'a' drifted from predicted address"),
            ("missing gated input", {"finalist_manifest": {**manifest, "inputs": {
                sel: entry for sel, entry in inputs.items() if sel != "g"}}},
             "ForkFest: missing gated input"),
            ("duplicate trace", {"workloads": [workload, workload]}, "w_fork: duplicate trace identity"),
            ("transition without warmup", {"workloads": [replace(workload, is_transition=True)]},
             "w_fork: missing predecessor-specific warmup"),
            ("warmup selector", {"workloads": [replace(workload, warmup_runs=(lr.ByteRun("veneer:deleted", 0, 2),))]},
             "w_fork: invalid warmup selector 'veneer:deleted'"),
        ]
        for label, changes, reason in cases:
            with self.subTest(label):
                result = layout_relink.verify_relinked_finalist(**{**args, **changes})
                self.assertFalse(result.passed)
                self.assertTrue(any(reason in r for r in result.reasons), result.reasons)

    def test_path_and_inline_traces_pass_the_same_transfer_checks(self) -> None:
        args = self.schema1_args()
        workload, manifest = args["workloads"][0], args["finalist_manifest"]
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "fork.json"
            path.write_text(json.dumps(workload.trace.to_dict()))
            itcm_path = Path(tmp) / "itcm.json"
            window = workload.trace.windows[0]
            itcm = replace(workload.trace, windows=(
                replace(window, runs=(*window.runs, lr.ByteRun("itcm:f", 0, 4))),))
            itcm_path.write_text(json.dumps(itcm.to_dict()))
            unvalidated = replace(itcm, device_validated=False, control_flow_matched=False, render_output_matched=False)
            unvalidated_path = Path(tmp) / "unvalidated.json"
            unvalidated_path.write_text(json.dumps(unvalidated.to_dict()))
            inputs, veneer = manifest["inputs"], manifest["veneers"]["v_stub"]
            cases = (
                ("unchanged", workload.trace, path, {}, None),
                ("grown veneer", workload.trace, path, {"veneers": {"v_stub": {**veneer, "size": 16}}}, None),
                ("shrunk veneer", workload.trace, path,
                 {"veneers": {"v_stub": {**veneer, "size": 4}}}, "exceeds size 4"),
                ("missing digest", workload.trace, path,
                 {"inputs": {**inputs, "a": {**inputs["a"], "sha256": ""}}}, "instruction sha256 changed"),
                ("missing ITCM region", itcm, itcm_path, {}, "in both manifests"),
                ("unvalidated", unvalidated, unvalidated_path, {}, None),
            )
            for name, trace, trace_path, changes, reason in cases:
                for source in ({"trace": trace}, {"trace": None, "trace_path": trace_path}):
                    with self.subTest(name, source=list(source)):
                        checked = layout_relink.verify_relinked_finalist(**{
                            **args, "finalist_manifest": {**manifest, **changes},
                            "workloads": [replace(workload, **source)],
                        })
                        self.assertEqual(checked.passed, reason is None, checked.reasons)
                        if reason is not None:
                            self.assertTrue(any("trace transfer failed" in r and reason in r
                                                for r in checked.reasons), checked.reasons)
                        elif trace is unvalidated:
                            self.assertEqual(checked.shortlist_finalist.required_unknown_workloads, ("w_fork",))
                            self.assertFalse(checked.recomputed_floors)
                            duplicate = layout_relink.verify_relinked_finalist(**{
                                **args, "workloads": [replace(workload, **source), workload],
                            })
                            self.assertIn("w_fork: duplicate trace identity", duplicate.reasons)
            absent = replace(workload, trace=None, trace_path=Path(tmp) / "absent.json")
            checked = layout_relink.verify_relinked_finalist(**{**args, "workloads": [absent]})
            self.assertFalse(checked.passed)
            self.assertIn("w_fork: missing trace file", checked.reasons[0])

    def test_fixed_phase_can_follow_a_fully_preserved_applied_partition(self):
        args = self.schema1_args()
        recipe = {"schema": 2, "zones": {"hot": ["g"], "warm": [], "cold": ["a", "b"]}}
        reference = replace(args["reference_image"], recipe=recipe)
        manifest = args["finalist_manifest"]
        args.update(
            reference_image=reference, reference_manifest=manifest,
            finalist_image=replace(args["finalist_image"], recipe=recipe), proposed_recipe=recipe,
            predicted_placement=lm.placement_from_manifest(manifest),
            schema2_extra_placement={"veneer:v_stub": (0x60018000, 8), "itcm:f": (0, 4)},
        )
        checked = layout_relink.verify_relinked_finalist(**args)
        self.assertTrue(checked.passed, checked.reasons)
        for image in (replace(reference, recipe_status="drift"),
                      replace(reference, recipe={**recipe, "stub_group_bytes": 1024})):
            rejected = layout_relink.verify_relinked_finalist(**dict(args, reference_image=image))
            self.assertTrue(any("phase" in reason for reason in rejected.reasons))
        args["predicted_placement"]["veneer:v_stub"] = (0x60018000, 8)
        rejected = layout_relink.verify_relinked_finalist(**args)
        self.assertTrue(any("drifted" in reason for reason in rejected.reasons))

    def test_verify_relinked_finalist_updates_veneers_and_recomputes_floor(self) -> None:
        args = self.schema1_args()
        ref_img, ref_manifest = args["reference_image"], args["reference_manifest"]
        fin_manifest, model = args["finalist_manifest"], args["model"]
        fin_img, trace = args["finalist_image"], args["workloads"][0].trace
        ver = layout_relink.verify_relinked_finalist(**args)
        self.assertTrue(ver.passed)
        self.assertIn("w_fork", ver.recomputed_floors)
        self.assertIsNotNone(ver.shortlist_finalist)
        assert ver.shortlist_finalist is not None
        self.assertEqual(ver.shortlist_finalist.affected_workloads, ("w_fork",))

        schema2 = {"schema": 2, "zones": {"hot": ["g"], "warm": [], "cold": ["a", "b"]}}
        final = replace(fin_img, recipe=schema2)
        placement = lm.placement_from_manifest(fin_manifest)
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "fork.json"
            trace = replace(trace, windows=trace.windows + (replace(trace.windows[0], frame=3),))
            path.write_text(json.dumps(trace.to_dict()))
            args = dict(
                candidate_id="global", reference_image=ref_img, reference_manifest=ref_manifest,
                finalist_image=final, finalist_manifest=fin_manifest, proposed_recipe=schema2,
                predicted_placement=placement, cold_selectors=("a", "b"),
                workloads=[ls.SearchWorkload("w_fork", "ForkFest", trace_path=path)],
                schema2_extra_placement={"veneer:v_stub": placement["veneer:v_stub"]}, model=model,
                objective="max_min",
            )
            checked = layout_relink.verify_relinked_finalist(**args)
            self.assertTrue(checked.passed, checked.reasons)
            floor = checked.recomputed_floors["w_fork"]
            self.assertEqual(floor.two_way_refills, 6)
            warm = replace(args["workloads"][0], is_transition=True, warmup_runs=(lr.ByteRun("a", 0, 32),))
            checked = layout_relink.verify_relinked_finalist(**dict(args, workloads=[warm]))
            self.assertTrue(checked.passed, checked.reasons)
            self.assertEqual(checked.recomputed_floors["w_fork"].two_way_refills, 4)
            previous = replace(warm, warmup_runs=(), warmup_path=path, warmup_frame=3)
            checked = layout_relink.verify_relinked_finalist(**dict(args, workloads=[previous]))
            self.assertTrue(checked.passed, checked.reasons)
            self.assertEqual(checked.recomputed_floors["w_fork"].two_way_refills, 0)
            bad_frame = replace(previous, warmup_frame=99)
            self.assertFalse(layout_relink.verify_relinked_finalist(**dict(args, workloads=[bad_frame])).passed)
            missing_hash = {**fin_manifest, "veneers": {"v_stub": {"address": 0x60018040, "size": 8}}}
            rejected = layout_relink.verify_relinked_finalist(**dict(args, finalist_manifest=missing_hash))
            self.assertFalse(rejected.passed)
            self.assertIn("invalid relinked veneer", rejected.reasons[0])
            missing = layout_relink.verify_relinked_finalist(
                **dict(args, reference_manifest={**ref_manifest, "veneers": {}})
            )
            self.assertFalse(missing.passed)
            self.assertTrue(any("missing veneer selector" in r for r in missing.reasons))
            args["schema2_extra_placement"] = {"veneer:v_stub": (0x60018000, 8)}
            args["predicted_placement"] = {**placement, "a": (0x60010024, 32)}
            rejected = layout_relink.verify_relinked_finalist(**args)
            self.assertFalse(rejected.passed)
            self.assertTrue(any("phase" in r for r in rejected.reasons))
            self.assertTrue(any("'a' drifted" in r for r in rejected.reasons))


if __name__ == "__main__":
    unittest.main()
