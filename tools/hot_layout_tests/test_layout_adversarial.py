# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Adversarial acceptance tests for flash layout optimization."""

from __future__ import annotations

from dataclasses import replace
import hashlib
import json
from pathlib import Path
import struct
import sys
import tempfile
import unittest
from unittest.mock import patch

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))
import armv7m_trace as at  # noqa: E402
import hot_layout as hl  # noqa: E402
import layout_model as lm  # noqa: E402
import layout_qualify as lq  # noqa: E402
import layout_records as lr  # noqa: E402
import layout_relink  # noqa: E402
import layout_reference as lref  # noqa: E402
import layout_search as ls  # noqa: E402
from test_layout_qualify import make_run, make_slot, make_trace, write_sweep_dir  # noqa: E402


def _make_run(
    slots: list[lq.SlotCapture],
    *,
    hex_sha: str = "b" * 64,
    run_order: int = 1,
) -> lq.HardwareRun:
    run = make_run(slots, run_order=run_order)
    return replace(run, hex_sha256=hex_sha)


class AdversarialAcceptanceSuite(unittest.TestCase):
    def test_joint_replay_detects_combined_third_line_across_consumers(self) -> None:
        # B and C each compete with two fixed lines in different sets. Both swaps target A's set.
        sizes = {"sec_a": 32, "pad_b": 32, "sec_b": 32, "pad_c": 64, "sec_c": 32}
        ref = lref.build_reference_zones(
            zones={"hot": [
                "sec_a", hl.CACHE_WAY_BYTES - 32,
                "pad_b", "sec_b", hl.CACHE_WAY_BYTES - 64,
                "pad_c", "sec_c",
            ]},
            sizes=sizes,
            alignments={k: 32 for k in sizes},
            gated=("sec_a",),
            start=0x60010000,
            extra_placement={"fixed_1": (0x6001C020, 64), "fixed_2": (0x60020020, 64)},
        )

        def run(name: str) -> lr.ByteRun:
            address, size = ref.reference_placement[name]
            return lr.ByteRun(name, 0, size, 1, address)

        a, b, c = run("sec_a"), run("sec_b"), run("sec_c")
        fixed = (run("fixed_1"), run("fixed_2"))
        runs_w1 = ((a, b, c) * 4 + fixed) * 40
        runs_w2 = ((c, b, a) * 4 + fixed) * 25
        keys = ref.key_by_selector
        m1 = {("hot", 2, 4): ((keys["sec_b"], keys["pad_b"]), "previous_end")}
        m2 = {("hot", 5, 7): ((keys["sec_c"], keys["pad_c"]), "previous_end")}
        trials = [m1, m2, m1 | m2]
        res_m1, res_m2, res_m12 = (
            lref.resolve_recipe_against_reference(ref, ls.build_recipe_from_intervals(ref, move))
            for move in trials
        )

        for runs in (runs_w1, runs_w2):
            st_ref = lm.full_replay_two_way(runs, ref.reference_placement)
            st_m1 = lm.incremental_replay_two_way(st_ref, runs, res_m1.placement)
            st_m2 = lm.incremental_replay_two_way(st_ref, runs, res_m2.placement)
            st_m12 = lm.incremental_replay_two_way(st_ref, runs, res_m12.placement)
            self.assertLess(st_m1.refills, st_ref.refills)
            self.assertLess(st_m2.refills, st_ref.refills)
            self.assertGreater(st_m12.refills, st_ref.refills)

        model = lr.ModelRecord("lru", True, (10.0, 10.0), (10.0, 10.0), True)
        workloads = [
            ls.SearchWorkload("w1", "ForkFest", trace=make_trace("w1", runs_w1, anchor_us=55_000.0), allowances_us=100.0),
            ls.SearchWorkload("w2", "AshCloud", trace=make_trace("w2", runs_w2, anchor_us=54_000.0), allowances_us=100.0),
        ]
        with patch.object(ls, "propose_neighbor_moves", return_value=trials):
            search_res = ls.run_seeded_local_search(
                ref, workloads, model=model, budgets=ls.SearchBudgets(max_steps_per_seed=1),
            )
        self.assertTrue(search_res.shortlist)
        self.assertIn(res_m12.canonical_key, {c.resolved.canonical_key for c in search_res.evaluated_candidates})
        for cand in search_res.shortlist:
            for runs in (runs_w1, runs_w2):
                actual = lm.full_replay_two_way(runs, cand.resolved.placement)
                reference = lm.full_replay_two_way(runs, ref.reference_placement)
                self.assertLess(actual.refills, reference.refills)

    def test_shared_physical_line_counted_once_and_straddling_thumb2_counted_in_both_lines(self) -> None:
        # Both sections share the first line. MOVW at [0x6001001E, 0x60010022)
        # crosses into the second.
        base = 0x60010000
        left_code = struct.pack("<8H", *([0xBF00] * 8))
        movw_bytes = struct.pack("<HH", 0xF240, 0x0001)
        right_code = struct.pack("<7H", *([0xBF00] * 7)) + movw_bytes + struct.pack("<H", 0x4770)

        manifest = {
            "schema": 1,
            "playlist": ["ForkFest"],
            "regions": {
                hl.FLASH_OUTPUT: [
                    base,
                    len(left_code) + len(right_code),
                    hashlib.sha256(left_code + right_code).hexdigest(),
                ]
            },
            "inputs": {
                "sec_left": {
                    "address": base,
                    "size": len(left_code),
                    "owners": ["ForkFest"],
                    "sha256": hashlib.sha256(left_code).hexdigest(),
                },
                "sec_right": {
                    "address": base + len(left_code),
                    "size": len(right_code),
                    "owners": ["ForkFest"],
                    "sha256": hashlib.sha256(right_code).hexdigest(),
                },
            },
            "veneers": {},
            "gates": {},
        }
        mem = at.MemoryHarness({base: left_code + right_code})
        emu = at.Armv7mEmulator(mem, at.SelectorAddressMap.from_manifest(manifest))
        frame_res = emu.run_function(base, frame=2)
        self.assertEqual(frame_res.return_value, 1)

        placement = lm.placement_from_manifest(manifest)
        line0 = base // 32
        line1 = line0 + 1
        self.assertEqual(lm.instruction_flash_lines(base + 30, 4), (line0, line1))

        replay = lm.full_replay_two_way(frame_res.window.runs, placement)
        self.assertEqual(replay.first_touches, 2)
        self.assertEqual(replay.refills, 2)

    def test_displaced_veneer_or_inactive_recipe_rejected(self) -> None:
        base_manifest = {
            "schema": 1,
            "playlist": ["ForkFest"],
            "regions": {hl.FLASH_OUTPUT: [0x60010000, 0x20000, "r" * 64]},
            "inputs": {
                "a": {"address": 0x60010000, "size": 32, "owners": ["ForkFest"], "sha256": "1" * 64},
                "b": {"address": 0x60014000, "size": 32, "owners": ["ForkFest"], "sha256": "2" * 64},
            },
            "veneers": {
                "v": {"address": 0x60010020, "size": 8, "owners": ["ForkFest"], "sha256": "3" * 64},
            },
            "gates": {"ForkFest": ["b"]},
        }
        runs = tuple(
            r
            for _ in range(30)
            for r in (
                lr.ByteRun("a", 0, 32, 1, 0x60010000, call_targets=("veneer:v",)),
                lr.ByteRun("b", 0, 32, 1, 0x60014000),
                lr.ByteRun("veneer:v", 0, 8, 1, 0x60010020),
            )
        )
        trace = make_trace("w_fork", runs, anchor_us=58_000.0)

        # Unapplied recipe
        with self.assertRaises(lr.TraceTransferError):
            lr.transfer_trace(
                trace,
                base_manifest,
                base_manifest,
                recipe_status="reference layout, requalify: changed neighborhood",
            )

        # Displaced veneer shares set 0 with `a` and `b`
        displaced_manifest = json.loads(json.dumps(base_manifest))
        displaced_manifest["veneers"]["v"]["address"] = 0x60018000
        img_ref = lr.ImageRecord(
            "t" * 40, "c" * 40, "gcc", ("-O2",), {"o": "1" * 64}, ("ForkFest",),
            {"schema": 1, "inputs": {}, "intervals": []}, "applied",
            "e" * 64, "m" * 64, "a" * 64, "f" * 64,
        )
        ver = layout_relink.verify_relinked_finalist(
            candidate_id="cand_veneer_clash",
            reference_image=img_ref,
            reference_manifest=base_manifest,
            finalist_image=img_ref,
            finalist_manifest=displaced_manifest,
            proposed_recipe={"schema": 1, "inputs": {}, "intervals": []},
            predicted_placement={"a": (0x60010000, 32), "b": (0x60014000, 32)},
            workloads=[ls.SearchWorkload("w_fork", "ForkFest", trace=trace, allowances_us=100.0)],
            model=lr.ModelRecord("lru", True, (25.0, 25.0), (25.0, 25.0), True),
        )
        self.assertFalse(ver.passed)

    def test_copied_tuning_log_under_new_name_rejected_for_acceptance(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            code_sha = "2" * 40
            tree_sha = "1" * 40
            base_hex = "3" * 64
            build_meta: dict[str, str] = {"commit": code_sha, "key": "win"}
            artifacts = {"hex": b"winner-hex", "elf": b"winner-elf", "map": b"winner-map"}

            ev_dir = root / "accept"
            write_sweep_dir(ev_dir, build_meta, (53_000, 52_000), artifacts)

            tuning_copy = root / "tuning_trial_01.log"
            tuning_copy.write_text(
                (ev_dir / "full-sweep-COM3.log").read_text(encoding="utf-8")
                + "profile provenance: note=tuning_trial\n",
                encoding="utf-8",
            )
            ledger = lq.CaptureLedger()
            ledger.register_capture(tuning_copy)

            w0 = lq.ProtectedWorkload("w0", "ForkFest", 0, "boot")
            pol = lq.EvaluationPolicy("pol-9", (w0,), {("w0", "*"): 200}, {"w0": 500})
            ctrl = _make_run(
                [make_slot("ForkFest", 0, "boot", end_frame=40, default_us=55_000)],
                hex_sha=base_hex, run_order=2,
            )
            cand = _make_run(
                [make_slot("ForkFest", 0, "boot", end_frame=40, default_us=53_000)],
                hex_sha=build_meta["hex_sha256"], run_order=1,
            )
            reg = lq.evaluate_candidate_against_controls(pol, [cand], {c: [ctrl] for c in lq.REQUIRED_CONTROLS})

            challenge = lq.FrozenChallenge(
                winner_hex_sha256=build_meta["hex_sha256"],
                winner_recipe={"schema": 1, "inputs": {}, "intervals": []},
                source_tree=tree_sha,
                source_commit=code_sha,
                baseline_hex_sha256=base_hex,
                policy_sha256=pol.policy_digest(),
            )
            decision = lq.verify_acceptance_challenge(
                challenge,
                build_meta=build_meta,
                evidence_dir=ev_dir,
                roster=("ForkFest", "AshCloud"),
                capture_ledger=ledger,
                regression_report=reg,
                current_source_tree=tree_sha,
                current_source_commit=code_sha,
                current_baseline_hex_sha256=base_hex,
            )
            self.assertTrue(decision.rejected_reuse)
            self.assertFalse(decision.recommend)
            self.assertTrue(decision.preserve_baseline)

    def test_exhausted_search_budget_missing_evidence_or_superseded_source_preserves_baseline(self) -> None:
        ref = lref.build_reference_zones(
            zones={"hot": ["a", "b"], "warm": [], "cold": []},
            sizes={"a": 32, "b": 32},
            alignments={"a": 32, "b": 32},
        )
        tr = make_trace("w0", (lr.ByteRun("a", 0, 32, 10, 0x60010000),), anchor_us=57_000.0)
        # Exhausted candidate budget
        exhausted = ls.run_seeded_local_search(
            ref,
            [ls.SearchWorkload("w0", "ForkFest", trace=tr)],
            model=lr.ModelRecord("lru", True, (5.0, 5.0), (5.0, 5.0), True),
            budgets=ls.SearchBudgets(max_candidates=0, max_steps_per_seed=5),
        )
        self.assertEqual(exhausted.status, "unresolved")
        self.assertEqual(exhausted.decision, "unresolved_budget_exhausted")
        self.assertEqual(exhausted.shortlist, ())

        with tempfile.TemporaryDirectory() as tmp:
            missing_dir = Path(tmp) / "nonexistent"
            ledger = lq.CaptureLedger()
            # No checked candidate
            d_none = lq.verify_acceptance_challenge(
                None,
                build_meta={"commit": "a" * 40},
                evidence_dir=missing_dir,
                roster=("ForkFest",),
                capture_ledger=ledger,
                regression_report=None,
                current_source_tree="t" * 40,
                current_source_commit="a" * 40,
                current_baseline_hex_sha256="0" * 64,
            )
            self.assertFalse(d_none.recommend)
            self.assertTrue(d_none.preserve_baseline)

            ch = lq.FrozenChallenge("f" * 64, {"schema": 1}, "t" * 40, "a" * 40, "0" * 64, "p" * 64)
            # Missing evidence directory
            d_missing = lq.verify_acceptance_challenge(
                ch,
                build_meta={"commit": "a" * 40, "hex_sha256": "f" * 64},
                evidence_dir=missing_dir,
                roster=("ForkFest",),
                capture_ledger=ledger,
                regression_report=None,
                current_source_tree="t" * 40,
                current_source_commit="a" * 40,
                current_baseline_hex_sha256="0" * 64,
            )
            self.assertEqual(d_missing.status, "retain_incumbent")
            self.assertTrue(d_missing.preserve_baseline)

            # Newer source commit
            d_sup = lq.verify_acceptance_challenge(
                ch,
                build_meta={"commit": "a" * 40, "hex_sha256": "f" * 64},
                evidence_dir=missing_dir,
                roster=("ForkFest",),
                capture_ledger=ledger,
                regression_report=None,
                current_source_tree="t" * 40,
                current_source_commit="b" * 40,
                current_baseline_hex_sha256="0" * 64,
            )
            self.assertEqual(d_sup.status, "superseded")
            self.assertFalse(d_sup.recommend)
            self.assertTrue(d_sup.preserve_baseline)

    def test_host_or_instrumented_trace_offered_as_ordered_downgraded_to_sampled_and_ranks_nothing(self) -> None:
        ref = lref.build_reference_zones(
            zones={"hot": ["a", "b"], "warm": [], "cold": []},
            sizes={"a": 32, "b": 32},
            alignments={"a": 32, "b": 32},
        )
        for non_shipping in ("host", "host_build", "instrumented", "instrumented_build"):
            offered = make_trace(
                "w_fork",
                (lr.ByteRun("a", 0, 32, 10, 0x60010000),),
                anchor_us=56_000.0,
                trace_source=non_shipping,
                evidence_level="ordered",
            )
            self.assertEqual(offered.evidence_level, "sampled")
            self.assertEqual(offered.offered_evidence_level, "ordered")
            self.assertFalse(offered.device_validated)

            val = at.validate_ordered_trace_against_device(
                offered,
                {"source": "teensy40_hardware"},
            )
            self.assertEqual(val.status, "downgraded_to_sampled")

            res = ls.run_seeded_local_search(
                ref,
                [ls.SearchWorkload("w_fork", "ForkFest", trace=offered)],
                model=lr.ModelRecord("lru", True, (5.0, 5.0), (5.0, 5.0), True),
            )
            self.assertEqual(res.status, "insufficient_evidence")
            self.assertEqual(res.ranking.status, "insufficient_evidence")
            self.assertEqual(res.ranking.ranked, ())

    def test_candidate_moving_input_owned_by_untraced_workload_held_for_direct_measurement(self) -> None:
        # `islamic_partner` belongs to `IslamicStars`, which has no validated ordered trace.
        ref = lref.build_reference_zones(
            zones={
                "hot": ["fork_hot", "islamic_partner", 16_384 - 64, "g1", 16_384 - 32, "g2"],
                "warm": [],
                "cold": [],
            },
            sizes={"fork_hot": 32, "islamic_partner": 32, "g1": 32, "g2": 32},
            alignments={k: 32 for k in ("fork_hot", "islamic_partner", "g1", "g2")},
            owners={
                "fork_hot": ("ForkFest",),
                "islamic_partner": ("IslamicStars",),
                "g1": ("ForkFest",),
                "g2": ("ForkFest",),
            },
            gated=("g1", "g2"),
            start=0x60010000,
        )
        fork_runs = tuple(
            r
            for _ in range(40)
            for r in (
                lr.ByteRun("fork_hot", 0, 32, 1, 0x60010000),
                lr.ByteRun("g1", 0, 32, 1, 0x60014000),
                lr.ByteRun("g2", 0, 32, 1, 0x60018000),
            )
        )
        res = ls.run_seeded_local_search(
            ref,
            [
                ls.SearchWorkload("w_fork", "ForkFest", trace=make_trace("w_fork", fork_runs, anchor_us=58_000.0)),
                ls.SearchWorkload("w_islamic", "IslamicStars", trace=None),
            ],
            model=lr.ModelRecord("lru", True, (10.0, 10.0), (10.0, 10.0), True),
            min_gain_us=100.0,
            seeds=(1,),
            budgets=ls.SearchBudgets(max_candidates=12, max_steps_per_seed=5),
        )
        self.assertEqual(res.shortlist, ())
        self.assertGreaterEqual(len(res.held_candidates), 1)
        self.assertIn("w_islamic", res.ranking.scheduled_measurements)

        # Device shortlist also holds the candidate until `w_islamic` has a hardware run.
        held_cand = res.held_candidates[0]
        finalist = lq.ShortlistFinalist(
            candidate_id=held_cand.candidate_id,
            hex_sha256="c" * 64,
            affected_workloads=("w_fork",),
            predicted_headroom_us={"w_fork": 5_000.0},
            required_unknown_workloads=("w_islamic",),
        )
        pol = lq.EvaluationPolicy(
            "pol-15",
            (
                lq.ProtectedWorkload("w_fork", "ForkFest", 0, "boot"),
                lq.ProtectedWorkload("w_islamic", "IslamicStars", 1, "ForkFest"),
            ),
            {("w_fork", "*"): 200, ("w_islamic", "*"): 200},
            {"w_fork": 300},
        )
        ctrl = _make_run(
            [
                make_slot("ForkFest", 0, "boot", end_frame=40, default_us=58_000),
                make_slot("IslamicStars", 1, "ForkFest", end_frame=40, default_us=51_000),
            ],
            hex_sha="0" * 64,
            run_order=2,
        )
        fork_only_cand = _make_run(
            [make_slot("ForkFest", 0, "boot", end_frame=40, default_us=54_000)],
            hex_sha="c" * 64,
            run_order=1,
        )
        sel = lq.evaluate_device_shortlist(
            pol,
            [finalist],
            control_runs={c: [ctrl] for c in lq.REQUIRED_CONTROLS},
            capture_ledger=lq.CaptureLedger(),
            candidate_runs_by_workload={(held_cand.candidate_id, "w_fork"): [fork_only_cand]},
        )
        self.assertTrue(sel.retain_incumbent)
        self.assertEqual(sel.trials[0].status, "held_pending_measurement")
        self.assertEqual(sel.trials[0].evaluation_order[0], "w_islamic")

    def test_quarantined_workload_is_excluded_from_search(self) -> None:
        ref = lref.build_reference_zones(
            zones={"hot": ["ash_a", "ash_b", 16_384 - 64, "g1", 16_384 - 32, "g2"], "warm": [], "cold": []},
            sizes={"ash_a": 32, "ash_b": 32, "g1": 32, "g2": 32},
            alignments={k: 32 for k in ("ash_a", "ash_b", "g1", "g2")},
            owners={"ash_a": ("AshCloud",), "ash_b": ("AshCloud",), "g1": ("AshCloud",), "g2": ("AshCloud",)},
            gated=("g1", "g2"),
        )
        ash_runs = tuple(
            r
            for _ in range(30)
            for r in (
                lr.ByteRun("ash_a", 0, 32, 1, 0x60010000),
                lr.ByteRun("g1", 0, 32, 1, 0x60014000),
                lr.ByteRun("g2", 0, 32, 1, 0x60018000),
            )
        )
        res = ls.run_seeded_local_search(
            ref,
            [ls.SearchWorkload("w_ash", "AshCloud", trace=make_trace("w_ash", ash_runs, anchor_us=57_500.0))],
            model=lr.ModelRecord("lru", True, (10.0, 10.0), (10.0, 10.0), True),
            quarantined_workloads=("w_ash",),
        )
        self.assertEqual(res.status, "insufficient_evidence")
        self.assertIn("w_ash", res.ranking.quarantined_workloads)
        self.assertIn("w_ash", res.ranking.unknown_workloads)
        self.assertEqual(res.ranking.modeled_workloads, ())


if __name__ == "__main__":
    unittest.main()
