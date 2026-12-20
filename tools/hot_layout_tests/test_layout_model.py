# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Behavioral and adversarial contracts for the temporal flash layout model."""

from __future__ import annotations

from collections import Counter
from pathlib import Path
import sys
from types import SimpleNamespace
import unittest

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))

import layout_model as lm  # noqa: E402

FLASH_BASE = 0x60008000


class CacheGeometryAndByteRunTests(unittest.TestCase):
    def test_cortex_m7_geometry_and_way_recurrence(self) -> None:
        self.assertEqual(lm.CACHE_LINE_BYTES, 32)
        self.assertEqual(lm.CACHE_SETS, 512)
        self.assertEqual(lm.CACHE_WAYS, 2)
        self.assertEqual(lm.CACHE_WAY_BYTES, 16384)
        self.assertEqual(lm.FULL_CACHE_LINES, 1024)
        base_line = lm.line_of(FLASH_BASE)
        next_way_line = lm.line_of(FLASH_BASE + lm.CACHE_WAY_BYTES)
        self.assertEqual(lm.set_of_line(base_line), lm.set_of_line(next_way_line))
        self.assertNotEqual(base_line, next_way_line)

    def test_straddling_four_byte_thumb_instruction_touches_both_lines(self) -> None:
        lines = lm.instruction_flash_lines(FLASH_BASE + 30, 4)
        self.assertEqual(lines, (FLASH_BASE // 32, (FLASH_BASE + 32) // 32))
        halfword = lm.instruction_flash_lines(FLASH_BASE + 30, 2)
        self.assertEqual(halfword, (FLASH_BASE // 32,))

    def test_two_sections_sharing_one_physical_line_count_once(self) -> None:
        placement = {
            "sec_a": (FLASH_BASE, 16),
            "sec_b": (FLASH_BASE + 16, 16),
            "sec_comp": (FLASH_BASE + lm.CACHE_WAY_BYTES, 32),
        }
        static = lm.score_static_workload(
            [lm.StaticScenario("live", ("sec_a", "sec_b", "sec_comp"))],
            placement,
        )
        self.assertEqual(static.distinct_lines, 2)
        self.assertEqual(static.sets_over_two, 0)
        self.assertEqual(static.excess_lines, 0)

        sampled = lm.score_sampled_workload(
            [
                lm.SampledPath(
                    name="hot_loop",
                    weight=10.0,
                    provenance="pc_2khz",
                    spans=(("sec_a", 0, 16), ("sec_b", 0, 16), ("sec_comp", 0, 16)),
                )
            ],
            placement,
        )
        self.assertEqual(sampled.weighted_set_excess, 0.0)
        self.assertEqual(sampled.path_reports[0].distinct_lines, 2)

        runs = [
            lm.ByteRunSpan("sec_comp", 0, 4),
            lm.ByteRunSpan("sec_a", 0, 4),
            lm.ByteRunSpan("sec_b", 4, 4),
            lm.ByteRunSpan("sec_comp", 0, 4),
        ]
        ordered = lm.score_ordered_workload(runs, placement)
        self.assertEqual(ordered.first_touches, 2)
        self.assertEqual(ordered.recurrent_conflicts, 0)

        replay = lm.full_replay_two_way(runs, placement, policy="lru")
        self.assertEqual(replay.first_touches, 2)
        self.assertEqual(replay.refills, 2)

    def test_adversarial_two_byte_shift_splits_executed_run_into_new_line(self) -> None:
        window = lm.FrameTraceWindow(
            frame=7,
            anchor_us=51_000.0,
            runs=(
                SimpleNamespace(selector="loop_body", offset=0, length=32, repeat=40),
            ),
        )
        aligned = {"loop_body": (FLASH_BASE, 32)}
        shifted_two_bytes = {"loop_body": (FLASH_BASE + 2, 32)}

        aligned_lines = lm.resolve_run_lines(window, aligned)
        self.assertEqual(len(aligned_lines), 40)
        self.assertEqual(len(set(aligned_lines)), 1)
        aligned_replay = lm.full_replay_two_way(window, aligned)
        self.assertEqual(aligned_replay.first_touches, 1)
        self.assertEqual(aligned_replay.refills, 1)

        shifted_lines = lm.resolve_run_lines(window, shifted_two_bytes)
        self.assertEqual(len(shifted_lines), 80)
        self.assertEqual(set(shifted_lines), {FLASH_BASE // 32, (FLASH_BASE + 32) // 32})
        shifted_replay = lm.incremental_replay_two_way(
            aligned_replay,
            window,
            shifted_two_bytes,
        )
        self.assertEqual(shifted_replay.first_touches, 2)
        self.assertEqual(shifted_replay.refills, 2)
        self.assertEqual(shifted_replay.sequential_refills, 1)
        self.assertEqual(shifted_replay.nonsequential_refills, 1)

    def test_itcm_excluded_and_finalist_veneers_update_from_manifest(self) -> None:
        self.assertEqual(lm.instruction_flash_lines(0x00000100, 8), ())
        manifest = {
            "schema": 1,
            "inputs": {
                "libm.a|s_sin.o|.text.sinf": {"address": FLASH_BASE, "size": 64},
                "src/isr.o||.text.gpt2_isr": {"address": FLASH_BASE + 64, "size": 32},
            },
            "veneers": {
                "__sinf_veneer": {"address": FLASH_BASE + 96, "size": 8},
            },
        }
        placement = lm.placement_from_manifest(
            manifest,
            itcm_selectors=("src/Phantasm.ino.cpp.o||.text.itcm.draw",),
        )
        relinked_manifest = {
            "schema": 1,
            "veneers": {
                "__sinf_veneer": {"address": FLASH_BASE + 256, "size": 8},
            },
        }
        updated = lm.update_veneer_placement(placement, relinked_manifest)

        runs = [
            SimpleNamespace(selector="itcm:fast_entry", offset=0, length=4, repeat=2),
            SimpleNamespace(
                selector="src/Phantasm.ino.cpp.o||.text.itcm.draw",
                offset=16,
                length=4,
                repeat=1,
            ),
            lm.ByteRunSpan("veneer:__sinf_veneer", 0, 8),
            lm.ByteRunSpan("libm.a|s_sin.o|.text.sinf", 0, 4),
            lm.ByteRunSpan("src/isr.o||.text.gpt2_isr", 0, 4),
        ]
        self.assertEqual(
            lm.resolve_run_lines(runs, updated),
            [
                (FLASH_BASE + 256) // 32,
                FLASH_BASE // 32,
                (FLASH_BASE + 64) // 32,
            ],
        )

    def test_rejects_data_regions_and_out_of_bounds_spans(self) -> None:
        for bad_addr in (0x20000000, 0x20200000, 0x40000000):
            with self.assertRaises(ValueError):
                lm.instruction_flash_lines(bad_addr, 4)
        with self.assertRaises(ValueError):
            lm.instruction_flash_lines(FLASH_BASE, 0)
        with self.assertRaises(ValueError):
            lm.instruction_flash_lines(0x0007FFFE, 4)
        placement = {"sec": (FLASH_BASE, 16)}
        with self.assertRaises(ValueError):
            lm.resolve_run_lines([("sec", 14, 4)], placement)
        with self.assertRaises(ValueError):
            lm.resolve_run_lines([("sec", -2, 4)], placement)


class StaticAndSampledDiagnosticTests(unittest.TestCase):
    def test_setup_and_mutually_exclusive_scenarios_are_not_co_resident(self) -> None:
        placement = {
            "shared": (FLASH_BASE, 32),
            "branch_a": (FLASH_BASE + lm.CACHE_WAY_BYTES, 32),
            "branch_b": (FLASH_BASE + 2 * lm.CACHE_WAY_BYTES, 32),
            "setup_ctor": (FLASH_BASE + 3 * lm.CACHE_WAY_BYTES, 64),
        }
        scenarios = [
            lm.StaticScenario("setup", ("setup_ctor", "shared"), is_setup=True),
            lm.StaticScenario("preset_a", ("shared", "branch_a")),
            lm.StaticScenario("preset_b", ("shared", "branch_b")),
        ]
        score = lm.score_static_workload(scenarios, placement)
        self.assertEqual(score.sets_over_two, 0)
        self.assertEqual(score.excess_lines, 0)
        self.assertEqual(score.distinct_lines, 2)
        self.assertEqual(score.setup_distinct_lines, 3)

    def test_static_locality_counts_straddles_crossings_and_flash_jumps(self) -> None:
        placement = {
            "a": (FLASH_BASE, 64),
            "b": (FLASH_BASE + 256, 32),
            "fast": (0x00000200, 32),
        }
        scenario = lm.StaticScenario(
            name="live",
            selectors=("a", "b", "fast"),
            edges=(
                ("a", 28, "b", 0, 5),
                ("a", 0, "fast", 0, 20),
            ),
            sequential_spans=(
                ("a", 0, 16, 3),
                ("a", 30, 4, 3),
                ("fast", 0, 4, 3),
                ("b", 0, 4, 3),
            ),
        )
        score = lm.score_static_workload([scenario], placement)
        self.assertEqual(score.line_crossings, 3)
        self.assertEqual(score.jump_distance, 5 * ((FLASH_BASE + 256) - (FLASH_BASE + 28)))

    def test_split_pc_windows_and_sampled_diagnostics_and_refill_rise_check(self) -> None:
        windows = lm.split_pc_windows(
            [0x10, 0x20, 0x30, 0x40, 0x50],
            lost_tick_indices=[0, 2, 2, 5],
            truncated=True,
        )
        self.assertEqual(len(windows), 2)
        self.assertTrue(windows.truncated)
        self.assertEqual(windows[0].samples, (0x10, 0x20))
        self.assertFalse(windows[0].truncated)
        self.assertEqual(windows[1].samples, (0x30, 0x40, 0x50))
        self.assertTrue(windows[1].truncated)

        placement = {
            "s0": (FLASH_BASE, 32),
            "s1": (FLASH_BASE + lm.CACHE_WAY_BYTES, 32),
            "s2": (FLASH_BASE + 2 * lm.CACHE_WAY_BYTES, 32),
            "s_tail": (FLASH_BASE + 64, 32),
        }
        score = lm.score_sampled_workload(
            [
                lm.SampledPath(
                    name="main_column",
                    weight=0.75,
                    provenance="pc_2khz:slot_12",
                    spans=(("s0", 0, 16), ("s1", 0, 16), ("s2", 0, 16)),
                )
            ],
            placement,
            reachable_selectors=("s0", "s1", "s2", "s_tail"),
            sampled_selectors=("s0", "s1", "s2"),
            lost_events=windows,
        )
        self.assertAlmostEqual(score.weighted_set_excess, 0.75)
        self.assertEqual(score.unsampled_selectors, ("s_tail",))
        self.assertTrue(score.truncated_tail)
        self.assertIn("truncated_tail", score.unknowns)

        consistent_check = lm.compare_sampled_refill_rise(
            {"shade_column": 14.0, "idle_helper": 0.2},
            {"shade_column": 420},
            min_sample_rise=2.0,
        )
        self.assertTrue(consistent_check.consistent)
        self.assertEqual(consistent_check.matched_refill_rises, ("shade_column",))

        mismatch_check = lm.compare_sampled_refill_rise(
            {"shade_column": 14.0, "sample_grid": 8.0},
            {"shade_column": 420, "sample_grid": -50},
            min_sample_rise=2.0,
        )
        self.assertFalse(mismatch_check.consistent)
        self.assertEqual(mismatch_check.unexplained_sample_rises, ("sample_grid",))
        self.assertEqual(mismatch_check.contradicted_functions, ("sample_grid",))


class TwoWayReplayIncrementalAndFloorTests(unittest.TestCase):
    def test_abac_experiment_distinguishes_lru_two_refills_from_round_robin_three(self) -> None:
        a, b, c = 0, 512, 1024
        warmup = [a, b, a, c]
        periods = 10
        measured = [a, b, a, c] * periods

        lru = lm.full_replay_two_way(measured, policy="lru", warmup_lines=warmup)
        rr = lm.full_replay_two_way(measured, policy="round_robin", warmup_lines=warmup)
        self.assertEqual(lru.refills, 2 * periods)
        self.assertEqual(rr.refills, 3 * periods)
        self.assertEqual(lm.identify_replacement_policy_abac(lru.refills / periods), "lru")
        self.assertEqual(lm.identify_replacement_policy_abac(rr.refills / periods), "round_robin")
        self.assertEqual(lm.identify_replacement_policy_abac(2.5), "other")

    def test_adversarial_initial_state_exposes_round_robin_phase_loss(self) -> None:
        b1, a, b2 = 0, 512, 1024
        stream = [b1, a, b1, b2, a]
        cold = lm.full_replay_two_way(stream, policy="round_robin", initial_state="cold")
        adv = lm.full_replay_two_way(stream, policy="round_robin", initial_state="adversarial")
        self.assertEqual(cold.refills, 3)
        self.assertEqual(adv.refills, 4)

    def test_adversarial_two_individually_safe_moves_collide_under_joint_replay(self) -> None:
        reference = {
            "a": (FLASH_BASE, 32),
            "b": (FLASH_BASE + lm.CACHE_WAY_BYTES + 32, 32),
            "c": (FLASH_BASE + 2 * lm.CACHE_WAY_BYTES + 64, 32),
        }
        move_one = dict(reference, b=(FLASH_BASE + lm.CACHE_WAY_BYTES, 32))
        move_two = dict(reference, c=(FLASH_BASE + 2 * lm.CACHE_WAY_BYTES, 32))
        joint = dict(
            reference,
            b=(FLASH_BASE + lm.CACHE_WAY_BYTES, 32),
            c=(FLASH_BASE + 2 * lm.CACHE_WAY_BYTES, 32),
        )

        consumer_one = [lm.ByteRunSpan("a", 0, 4), lm.ByteRunSpan("b", 0, 4), lm.ByteRunSpan("c", 0, 4)] * 20
        consumer_two = [lm.ByteRunSpan("c", 0, 4), lm.ByteRunSpan("a", 0, 4), lm.ByteRunSpan("b", 0, 4)] * 10

        for stream in (consumer_one, consumer_two):
            self.assertEqual(lm.score_ordered_workload(stream, reference).recurrent_conflicts, 0)
            self.assertEqual(lm.score_ordered_workload(stream, move_one).recurrent_conflicts, 0)
            self.assertEqual(lm.score_ordered_workload(stream, move_two).recurrent_conflicts, 0)

        joint_one = lm.score_ordered_workload(consumer_one, joint, dma_stall_events=2)
        joint_two = lm.score_ordered_workload(consumer_two, joint)
        self.assertEqual(joint_one.recurrent_conflicts, 3 * 19)
        self.assertEqual(joint_two.recurrent_conflicts, 3 * 9)
        self.assertEqual(joint_one.dma_stall_events, 2)

    def test_adversarial_incremental_replay_matches_full_replay_across_every_set(self) -> None:
        placement_before = {
            "hot_a": (FLASH_BASE, 32),
            "hot_b": (FLASH_BASE + lm.CACHE_WAY_BYTES, 32),
            "hot_c": (FLASH_BASE + 2 * lm.CACHE_WAY_BYTES + 64, 32),
            "split_me": (FLASH_BASE + 96, 32),
            "clean_1": (FLASH_BASE + 320, 64),
            "clean_2": (FLASH_BASE + lm.CACHE_WAY_BYTES + 320, 32),
            "clean_3": (FLASH_BASE + 2 * lm.CACHE_WAY_BYTES + 320, 32),
            "itcm_step": (0x00000400, 32),
        }
        placement_after = dict(
            placement_before,
            hot_c=(FLASH_BASE + 2 * lm.CACHE_WAY_BYTES, 32),
            split_me=(FLASH_BASE + 98, 32),
        )
        runs = [
            lm.ByteRunSpan("hot_a", 0, 16, repeat=2),
            lm.ByteRunSpan("split_me", 0, 32, repeat=3),
            lm.ByteRunSpan("itcm_step", 0, 16, repeat=4),
            lm.ByteRunSpan("clean_1", 0, 64, repeat=2),
            lm.ByteRunSpan("hot_b", 0, 16, repeat=1),
            lm.ByteRunSpan("clean_2", 0, 16, repeat=1),
            lm.ByteRunSpan("hot_c", 0, 16, repeat=1),
            lm.ByteRunSpan("clean_3", 0, 16, repeat=1),
        ] * 12

        warmup = [lm.line_of(FLASH_BASE + 320)]
        for policy in ("lru", "round_robin", "plru"):
            for state in ("cold", "warmup", "adversarial"):
                base_state = lm.full_replay_two_way(
                    runs,
                    placement_before,
                    policy=policy,
                    warmup_lines=warmup,
                    initial_state=state,
                )
                inc_state = lm.incremental_replay_two_way(
                    base_state,
                    runs,
                    placement_after,
                )
                full_state = lm.full_replay_two_way(
                    runs,
                    placement_after,
                    policy=policy,
                    warmup_lines=warmup,
                    initial_state=state,
                )
                self.assertLess(len(inc_state.replayed_sets), 10)
                self.assertEqual(
                    inc_state.reused_set_count,
                    lm.CACHE_SETS - len(inc_state.replayed_sets),
                )
                self.assertEqual(inc_state.accesses, full_state.accesses)
                self.assertEqual(inc_state.first_touches, full_state.first_touches)
                self.assertEqual(inc_state.refills, full_state.refills)
                self.assertEqual(inc_state.first_touches_by_set, full_state.first_touches_by_set)
                self.assertEqual(inc_state.refills_by_set, full_state.refills_by_set)
                self.assertEqual(inc_state.sequential_refills, full_state.sequential_refills)
                self.assertEqual(
                    inc_state.nonsequential_refills,
                    full_state.nonsequential_refills,
                )

    def test_fast_tracker_matches_materialized_hyperedges_and_cold_lru_refills(self) -> None:
        placement = {
            "a0": (FLASH_BASE, 32),
            "b0": (FLASH_BASE + lm.CACHE_WAY_BYTES, 32),
            "c0": (FLASH_BASE + 2 * lm.CACHE_WAY_BYTES, 32),
            "x1": (FLASH_BASE + 32, 32),
            "y1": (FLASH_BASE + lm.CACHE_WAY_BYTES + 32, 32),
        }
        pattern = [
            ("a0", 0, 4),
            ("a0", 8, 4),
            ("x1", 0, 4),
            ("b0", 0, 4),
            ("y1", 0, 4),
            ("c0", 0, 4),
            ("x1", 0, 4),
            ("a0", 0, 4),
            ("b0", 0, 4),
        ] * 15
        lines = lm.resolve_run_lines(pattern, placement)
        hyperedges = lm.extract_reuse_hyperedges(lines)
        self.assertIsInstance(hyperedges, Counter)

        expected_conflicts = sum(
            count
            for (target, between), count in hyperedges.items()
            if sum(1 for other in between if lm.set_of_line(other) == lm.set_of_line(target)) >= 2
        )
        ordered = lm.score_ordered_workload(pattern, placement)
        two_way = lm.full_replay_two_way(pattern, placement, policy="lru")
        self.assertEqual(ordered.recurrent_conflicts, expected_conflicts)
        self.assertEqual(ordered.lru_refills, two_way.refills)

    def test_adversarial_placement_beats_fa_lru_while_belady_optimal_floor_holds(self) -> None:
        cycle = list(range(lm.FULL_CACHE_LINES + 1))
        stream = cycle + cycle

        floor = lm.compute_workload_floor(stream, upper_refill_cost_us=0.25)
        self.assertTrue(floor.beats_fa_lru)
        self.assertEqual(floor.fa_lru_refills, 2050)
        self.assertEqual(floor.two_way_refills, 1028)
        self.assertEqual(floor.optimal_refills, 1026)
        self.assertGreaterEqual(floor.two_way_refills, floor.optimal_refills)
        self.assertEqual(floor.refills_above_floor, 2)
        self.assertAlmostEqual(floor.recoverable_us, 0.5)
        self.assertTrue(floor.skip_below_min_gain(1.0))
        self.assertFalse(floor.skip_below_min_gain(0.25))

        self.assertEqual(floor.vs_optimal.two_way_miss_fa_hit, 3)
        self.assertEqual(floor.vs_optimal.two_way_hit_fa_miss, 1)
        self.assertLess(
            floor.vs_fa_lru.two_way_misses,
            floor.vs_fa_lru.fully_associative_misses,
        )


class ModelParametersAndHeadroomRankingTests(unittest.TestCase):
    def test_refill_cost_calibration_provisional_fitting_and_multi_assumption_hold(self) -> None:
        seq_c, nonseq_c, split = lm.calibrate_refill_costs_from_experiment(0.08, 0.19)
        self.assertTrue(split)
        self.assertAlmostEqual(seq_c, 0.08)
        self.assertAlmostEqual(nonseq_c, 0.19)

        same_seq, same_nonseq, same_split = lm.calibrate_refill_costs_from_experiment(0.12, 0.12)
        self.assertFalse(same_split)
        self.assertAlmostEqual(same_seq, 0.12)
        self.assertAlmostEqual(same_nonseq, 0.12)

        low_us, high_us = lm.fit_provisional_refill_costs(
            [(-10_000, -1200.0), (5_000, 1100.0), {"delta_refills": -4000, "delta_us": -640.0}]
        )
        self.assertAlmostEqual(low_us, 0.12)
        self.assertAlmostEqual(high_us, 0.22)

        ref_placement = {
            "a": (FLASH_BASE, 32),
            "b": (FLASH_BASE + lm.CACHE_WAY_BYTES, 32),
            "c": (FLASH_BASE + 2 * lm.CACHE_WAY_BYTES, 32),
        }
        good_placement = dict(ref_placement, c=(FLASH_BASE + 2 * lm.CACHE_WAY_BYTES + 32, 32))
        runs = [lm.ByteRunSpan("a", 0, 8), lm.ByteRunSpan("b", 0, 8), lm.ByteRunSpan("c", 0, 8)] * 30
        workloads = {
            "ForkFest": lm.WorkloadAssumptionSpec(
                runs=runs,
                anchor_us=58_000.0,
                allowance_us=0.0,
                warmup_lines=(FLASH_BASE // 32,),
            )
        }
        hold_good = lm.candidate_holds_across_assumptions(
            workloads,
            ref_placement,
            good_placement,
            policy_measured=False,
            refill_cost_measured=False,
            seq_cost_us=(low_us, high_us),
            nonseq_cost_us=(low_us, high_us),
        )
        self.assertTrue(bool(hold_good))
        self.assertEqual(len(hold_good.checked_assumptions), 9)

        hold_bad = lm.candidate_holds_across_assumptions(
            workloads,
            good_placement,
            ref_placement,
            policy_measured=False,
            refill_cost_measured=False,
        )
        self.assertFalse(bool(hold_bad))
        self.assertGreater(len(hold_bad.failing_assumptions), 0)

    def test_assumptions_use_the_active_objective_and_per_control_allowances(self) -> None:
        """A measured gain near the live limit can justify spending abundant headroom."""
        ref = {
            name: (FLASH_BASE + idx * lm.CACHE_WAY_BYTES, 32)
            for idx, name in enumerate("abcdef")
        }
        cand = dict(ref)
        cand["c"] = (cand["c"][0] + 32, 32)
        ref["f"] = (ref["f"][0] + 32, 32)
        gain = [lm.ByteRunSpan(name, 0, 4) for name in "abc"]
        loss = [lm.ByteRunSpan(name, 0, 4) for name in "def"]
        costs = dict(
            seq_cost_us=100 / 3, nonseq_cost_us=100 / 3, refill_cost_measured=True,
            policy_measured=True, measured_policy="round_robin", initial_states=("cold",),
        )
        workloads = {
            "tight": lm.WorkloadAssumptionSpec(gain * 11, 59_000),
            "fast": lm.WorkloadAssumptionSpec(loss * 101, 25_000),
        }
        report = lm.candidate_holds_across_assumptions(
            workloads, ref, cand, objective="headroom_value", **costs
        )
        self.assertTrue(report, report.failing_assumptions)
        self.assertAlmostEqual(report.min_headroom_by_assumption[("round_robin", "cold")], 2_000)
        workloads["fast"] = lm.WorkloadAssumptionSpec(
            loss * 101, 25_000,
            allowance_us={"reference": 30_000, "fixed_baseline": 10_000},
            control_peaks_us={"fixed_baseline": 24_900},
        )
        report = lm.candidate_holds_across_assumptions(
            workloads, ref, cand, objective="headroom_value", **costs
        )
        self.assertIn("fixed_baseline", report.failing_assumptions[0])

        workloads = {
            "tight": lm.WorkloadAssumptionSpec(loss * 2, 59_000),
            "fast": lm.WorkloadAssumptionSpec(gain * 21, 48_000),
        }
        for objective, holds in (("headroom_value", True), ("max_min", False)):
            report = lm.candidate_holds_across_assumptions(
                workloads, ref, cand, objective=objective, **costs
            )
            self.assertEqual(report.holds, holds, report.failing_assumptions)

    def test_assumption_checks_account_for_peak_frame_changes(self) -> None:
        """A previously faster frame can become the limiting frame."""
        ref = {
            name: (FLASH_BASE + idx * lm.CACHE_WAY_BYTES, 32)
            for idx, name in enumerate("abc")
        }
        cand = dict(ref)
        ref["c"] = (ref["c"][0] + 32, 32)
        runs = [lm.ByteRunSpan(name, 0, 4) for name in "abc"]
        workload = lm.WorkloadAssumptionSpec(windows=((runs, 58_000), (runs * 2, 57_900)))
        report = lm.candidate_holds_across_assumptions(
            {"tight": workload}, ref, cand, objective="headroom_value",
            policy_measured=True, measured_policy="round_robin", calibrated=False,
            seq_cost_us=80, nonseq_cost_us=80,
        )
        self.assertEqual(len(report.checked_assumptions), 3)
        self.assertEqual(report.min_headroom_by_assumption[("round_robin", "cold")], 1_800)
        self.assertIn("+200.00 us vs reference exceeds allowance 150.00 us", report.failing_assumptions[0])

    def test_peak_allowance_and_safe_ceiling_apply_across_assumptions(self) -> None:
        """Neither nonpeak frame gains nor gains elsewhere waive peak constraints."""
        pred = lm.predict_workload_headroom(
            [lm.FrameRefillDelta(0, 42_000, 0, 3000, 0, 0),
             lm.FrameRefillDelta(1, 58_000, 0, 0, 0, 200)],
            calibrated=True, seq_cost_us=1, nonseq_cost_us=1,
        )
        self.assertEqual(pred.predicted_delta_vs_anchor_us, 200)
        fast = lm.predict_workload_headroom(
            [lm.FrameRefillDelta(0, 25_000, 0, 0, 0, 30_200)],
            calibrated=True, seq_cost_us=1, nonseq_cost_us=1,
        )
        report = lm.check_assumption_predictions(
            {("lru", "cold"): {"tight": pred, "fast": fast}},
            {"tight": lm.WorkloadAssumptionSpec(), "fast": lm.WorkloadAssumptionSpec()},
            objective="headroom_value",
        )
        self.assertIn("exceeds allowance 150.00 us", report.failing_assumptions[0])
        self.assertIn("exceeds allowance 30000.00 us", report.failing_assumptions[1])

    def test_targeted_peak_credits_gain_when_a_replayed_neighbor_overtakes_it(self):
        options = dict(calibrated=True, seq_cost_us=1, nonseq_cost_us=1,
                       untraced_anchor_peak_us=58900, targeted=True)
        frames = [lm.FrameRefillDelta(100, 59000, 0, 20000, 0, 0)]
        pred = lm.predict_workload_headroom(frames, **options)
        self.assertEqual(pred.predicted_peak_u_us, 39000)
        self.assertEqual(pred.predicted_delta_vs_anchor_us, -20000)
        self.assertTrue(pred.untraced_frames_unverified)
        frames.append(lm.FrameRefillDelta(101, 58900, 0, 10000, 0, 0))
        expanded = lm.predict_workload_headroom(frames, **{**options, "untraced_anchor_peak_us": 58700})
        self.assertEqual(expanded.predicted_peak_u_us, 39000)
        self.assertEqual(expanded.predicted_headroom_us, 21000)
        self.assertEqual(max(expanded.frame_predictions_us), 48900)
        frames.append(lm.FrameRefillDelta(102, 59000, 0, 15000, 0, 0))
        self.assertEqual(lm.predict_workload_headroom(frames, **options).predicted_peak_u_us, 44000)
        self.assertEqual(lm.predict_workload_headroom([], **options).predicted_peak_u_us, 58900)

    def test_faster_target_cannot_hide_a_neighbor_above_the_live_limit(self):
        pred = lm.predict_workload_headroom(
            [lm.FrameRefillDelta(100, 59000, 0, 20000, 0, 0),
             lm.FrameRefillDelta(101, 58900, 0, 0, 0, 2100)],
            calibrated=True, seq_cost_us=1, nonseq_cost_us=1,
        )
        self.assertEqual(pred.targeted_frames().predicted_peak_u_us, 39000)
        safety = lm.check_assumption_predictions(
            {("round_robin", "cold"): {"effect": pred}},
            {"effect": lm.WorkloadAssumptionSpec()}, objective="headroom_value",
        )
        self.assertFalse(safety.holds)
        self.assertIn("live limit", safety.failing_assumptions[0])

    def test_provisional_headroom_applies_upper_to_added_and_lower_to_removed_and_keeps_untraced_peak(
        self,
    ) -> None:
        pred = lm.predict_workload_headroom(
            [
                lm.FrameRefillDelta(
                    frame=0,
                    anchor_us=55_000.0,
                    anchor_seq_refills=100,
                    anchor_nonseq_refills=2_000,
                    candidate_seq_refills=300,
                    candidate_nonseq_refills=1_000,
                )
            ],
            calibrated=False,
            seq_cost_us=(0.05, 0.20),
            nonseq_cost_us=(0.10, 0.30),
            untraced_anchor_peak_us=58_200.0,
        )
        self.assertTrue(pred.provisional)
        self.assertTrue(pred.untraced_frames_unverified)
        self.assertAlmostEqual(pred.frame_predictions_us[0], 54_940.0)
        self.assertAlmostEqual(pred.predicted_peak_u_us, 58_200.0)
        self.assertAlmostEqual(pred.predicted_headroom_us, 1_800.0)

    def test_adversarial_host_and_instrumented_traces_downgrade_to_sampled_and_rank_nothing(
        self,
    ) -> None:
        for non_shipping in ("host", "host_build", "instrumented", "instrumented_build"):
            self.assertEqual(
                lm.classify_trace_evidence("ordered", trace_source=non_shipping),
                "sampled",
            )

        reference = lm.CandidateLayout(
            "reference",
            {
                "ForkFest": lm.WorkloadEvaluation(
                    "ordered",
                    True,
                    predicted_peak_u_us=58_000.0,
                    trace_source="host_build",
                ),
                "AshCloud": lm.WorkloadEvaluation(
                    "ordered",
                    True,
                    predicted_peak_u_us=57_000.0,
                    trace_source="instrumented_build",
                ),
                "Knotwork": lm.WorkloadEvaluation("sampled", True),
            },
        )
        challenger = lm.CandidateLayout(
            "cand_host",
            {
                "ForkFest": lm.WorkloadEvaluation(
                    "ordered",
                    True,
                    predicted_peak_u_us=52_000.0,
                    trace_source="host_build",
                    affected=True,
                ),
                "AshCloud": lm.WorkloadEvaluation(
                    "ordered",
                    True,
                    predicted_peak_u_us=51_000.0,
                    trace_source="instrumented_build",
                ),
                "Knotwork": lm.WorkloadEvaluation("sampled", True),
            },
            moved_bytes=64,
        )
        report = lm.rank_candidates([reference, challenger])
        self.assertEqual(report.status, "insufficient_evidence")
        self.assertEqual(report.ranked, ())
        self.assertEqual(report.modeled_workloads, ())
        self.assertEqual(
            report.downgraded_to_sampled_workloads,
            ("AshCloud", "ForkFest"),
        )
        self.assertEqual(
            report.unknown_workloads,
            ("AshCloud", "ForkFest", "Knotwork"),
        )
        self.assertEqual(report.scheduled_measurements, ("ForkFest",))

    def test_adversarial_falsified_dev_workload_is_quarantined_and_not_ranked(self) -> None:
        quarantined = lm.quarantine_falsified_workloads(
            [
                ("ForkFest", -1800.0, +450.0),
                ("AshCloud", -1200.0, -950.0),
            ]
        )
        self.assertEqual(quarantined, frozenset({"ForkFest"}))

        reference = lm.CandidateLayout(
            "reference",
            {
                "ForkFest": lm.WorkloadEvaluation("ordered", True, predicted_peak_u_us=58_000.0),
                "AshCloud": lm.WorkloadEvaluation("ordered", True, predicted_peak_u_us=57_500.0),
            },
        )
        cand_fake = lm.CandidateLayout(
            "cand_fake_forkfest",
            {
                "ForkFest": lm.WorkloadEvaluation(
                    "ordered",
                    True,
                    predicted_peak_u_us=50_000.0,
                    allowances_us=200.0,
                ),
                "AshCloud": lm.WorkloadEvaluation(
                    "ordered",
                    True,
                    predicted_peak_u_us=57_600.0,
                    allowances_us=200.0,
                ),
            },
            moved_bytes=32,
        )
        report = lm.rank_candidates(
            [reference, cand_fake],
            quarantined_workloads=quarantined,
        )
        self.assertEqual(report.quarantined_workloads, ("ForkFest",))
        self.assertEqual(report.modeled_workloads, ("AshCloud",))
        self.assertIn("ForkFest", report.unknown_workloads)
        self.assertEqual([r.candidate_id for r in report.ranked], ["reference", "cand_fake_forkfest"])

    def test_adversarial_candidate_touching_unknown_workload_is_held_for_direct_measurement(
        self,
    ) -> None:
        reference = lm.CandidateLayout(
            "reference",
            {
                "ForkFest": lm.WorkloadEvaluation("ordered", True, predicted_peak_u_us=58_500.0),
                "UntracedSlot": lm.WorkloadEvaluation("static", True),
            },
        )
        touches_unknown = lm.CandidateLayout(
            "cand_touches_unknown",
            {
                "ForkFest": lm.WorkloadEvaluation(
                    "ordered",
                    True,
                    predicted_peak_u_us=55_000.0,
                    allowances_us=0.0,
                ),
                "UntracedSlot": lm.WorkloadEvaluation("static", True, affected=True),
            },
            moved_bytes=64,
        )
        clean_gain = lm.CandidateLayout(
            "cand_clean_gain",
            {
                "ForkFest": lm.WorkloadEvaluation(
                    "ordered",
                    True,
                    predicted_peak_u_us=56_500.0,
                    allowances_us=0.0,
                ),
                "UntracedSlot": lm.WorkloadEvaluation("static", True, affected=False),
            },
            moved_bytes=64,
        )

        report = lm.rank_candidates([reference, touches_unknown, clean_gain])
        self.assertEqual(report.held_candidates, ("cand_touches_unknown",))
        self.assertEqual(report.scheduled_measurements, ("UntracedSlot",))
        self.assertEqual(
            [r.candidate_id for r in report.ranked],
            ["cand_clean_gain", "reference", "cand_touches_unknown"],
        )
        held_entry = report.ranked[2]
        self.assertTrue(held_entry.held_for_direct_measurement)
        self.assertEqual(held_entry.required_direct_measurements, ("UntracedSlot",))

    def test_adversarial_tradeoff_losing_smallest_headroom_within_allowance_ranks_below_reference(
        self,
    ) -> None:
        reference = lm.CandidateLayout(
            "reference",
            {
                "Easy12ms": lm.WorkloadEvaluation("ordered", True, predicted_peak_u_us=12_000.0),
                "Tight59_5ms": lm.WorkloadEvaluation("ordered", True, predicted_peak_u_us=59_500.0),
            },
        )
        tradeoff = lm.CandidateLayout(
            "cand_tradeoff",
            {
                "Easy12ms": lm.WorkloadEvaluation(
                    "ordered",
                    True,
                    predicted_peak_u_us=10_000.0,
                    allowances_us=200.0,
                ),
                "Tight59_5ms": lm.WorkloadEvaluation(
                    "ordered",
                    True,
                    predicted_peak_u_us=59_600.0,
                    allowances_us=200.0,
                ),
            },
            moved_bytes=32,
        )
        report = lm.rank_candidates([reference, tradeoff])
        self.assertEqual([r.candidate_id for r in report.ranked], ["reference", "cand_tradeoff"])
        self.assertTrue(report.ranked[1].admissible)
        self.assertAlmostEqual(report.ranked[0].min_headroom_us, 500.0)
        self.assertAlmostEqual(report.ranked[1].min_headroom_us, 400.0)

    def test_fixed_baseline_blocks_cumulative_drift_and_exploratory_routes_coverage_loss(
        self,
    ) -> None:
        reference = lm.CandidateLayout(
            "reference",
            {
                "ForkFest": lm.WorkloadEvaluation("ordered", True, predicted_peak_u_us=54_150.0),
                "AshCloud": lm.WorkloadEvaluation("ordered", True, predicted_peak_u_us=56_000.0),
            },
        )
        cumulative_loss = lm.CandidateLayout(
            "cand_second_150us_loss",
            {
                "ForkFest": lm.WorkloadEvaluation(
                    "ordered",
                    True,
                    predicted_peak_u_us=54_300.0,
                    control_peaks_us={
                        "reference": 54_150.0,
                        "last_qualified": 54_150.0,
                        "fixed_baseline": 54_000.0,
                    },
                    allowances_us={
                        "reference": 200.0,
                        "last_qualified": 200.0,
                        "fixed_baseline": 200.0,
                    },
                ),
                "AshCloud": lm.WorkloadEvaluation(
                    "ordered",
                    True,
                    predicted_peak_u_us=55_000.0,
                    allowances_us=200.0,
                ),
            },
            moved_bytes=32,
        )
        degraded = lm.CandidateLayout(
            "cand_degraded",
            {
                "ForkFest": lm.WorkloadEvaluation("ordered", False, predicted_peak_u_us=53_000.0),
                "AshCloud": lm.WorkloadEvaluation("ordered", True, predicted_peak_u_us=55_000.0),
            },
        )
        report = lm.rank_candidates([reference, cumulative_loss, degraded])
        self.assertEqual(report.exploratory, ("cand_degraded",))
        self.assertEqual(report.inadmissible_candidates, ("cand_second_150us_loss",))
        self.assertEqual(
            [r.candidate_id for r in report.ranked],
            ["reference", "cand_second_150us_loss"],
        )
        self.assertFalse(report.ranked[1].admissible)

    def test_requires_reference_and_breaks_ties_by_bottom_three_mean_and_moved_bytes(self) -> None:
        with self.assertRaises(ValueError):
            lm.rank_candidates(
                [
                    lm.CandidateLayout(
                        "cand_only",
                        {"w1": lm.WorkloadEvaluation("ordered", True, predicted_peak_u_us=50_000.0)},
                    )
                ]
            )

        reference = lm.CandidateLayout(
            "reference",
            {
                "w1": lm.WorkloadEvaluation("ordered", True, predicted_peak_u_us=58_000.0),
                "w2": lm.WorkloadEvaluation("ordered", True, predicted_peak_u_us=57_000.0),
            },
        )
        tie_few_bytes = lm.CandidateLayout(
            "cand_small_move",
            {
                "w1": lm.WorkloadEvaluation("ordered", True, predicted_peak_u_us=57_000.0),
                "w2": lm.WorkloadEvaluation("ordered", True, predicted_peak_u_us=56_000.0),
            },
            moved_bytes=32,
        )
        tie_more_bytes = lm.CandidateLayout(
            "cand_large_move",
            {
                "w1": lm.WorkloadEvaluation("ordered", True, predicted_peak_u_us=57_000.0),
                "w2": lm.WorkloadEvaluation("ordered", True, predicted_peak_u_us=56_000.0),
            },
            moved_bytes=128,
        )
        report = lm.rank_candidates([reference, tie_more_bytes, tie_few_bytes])
        self.assertEqual(
            [r.candidate_id for r in report.ranked],
            ["cand_small_move", "cand_large_move", "reference"],
        )

    def test_unreciped_reference_must_preserve_incumbent_allowances(self) -> None:
        """A reference that drops a useful incumbent placement can be inadmissible."""
        candidates = [
            lm.CandidateLayout(
                name,
                {"Knotwork": lm.WorkloadEvaluation(
                    "ordered", predicted_peak_u_us=peak, anchor_peak_us=56_000,
                )},
            )
            for name, peak in (("reference", 62_920), ("incumbent", 56_000), ("challenger", 60_100))
        ]
        report = lm.rank_candidates(candidates, objective="headroom_value")
        self.assertEqual(report.ranked[0].candidate_id, "incumbent")
        self.assertTrue(report.ranked[0].admissible)
        for item in report.ranked[1:]:
            self.assertFalse(item.admissible)
            self.assertTrue(any("live limit" in reason for reason in item.inadmissible_reasons))
            self.assertTrue(any("allowance" in reason for reason in item.inadmissible_reasons))

    def test_headroom_value_objective_values_tight_headroom_above_abundant_headroom(self) -> None:
        reference = lm.CandidateLayout(
            "reference",
            {
                "Fast25ms": lm.WorkloadEvaluation("ordered", True, predicted_peak_u_us=25_000.0),
                "Tight59ms": lm.WorkloadEvaluation("ordered", True, predicted_peak_u_us=59_000.0),
            },
        )
        # Trading 10 ms on a 25 ms effect for +1 ms on a 59 ms effect is a clear net win.
        good_trade = lm.CandidateLayout(
            "cand_good_trade",
            {
                "Fast25ms": lm.WorkloadEvaluation(
                    "ordered", True, predicted_peak_u_us=35_000.0, allowances_us=30_000.0
                ),
                "Tight59ms": lm.WorkloadEvaluation(
                    "ordered", True, predicted_peak_u_us=58_000.0, allowances_us=150.0
                ),
            },
            moved_bytes=64,
        )
        # Saving 10 ms on a 25 ms effect at the cost of 0.5 ms on a 59 ms effect is a net loss.
        bad_trade = lm.CandidateLayout(
            "cand_bad_trade",
            {
                "Fast25ms": lm.WorkloadEvaluation(
                    "ordered", True, predicted_peak_u_us=15_000.0, allowances_us=30_000.0
                ),
                "Tight59ms": lm.WorkloadEvaluation(
                    "ordered", True, predicted_peak_u_us=59_500.0, allowances_us=600.0
                ),
            },
            moved_bytes=32,
        )
        # Pushing a tight effect to the 60 ms ceiling remains inadmissible even with huge fast gains.
        spill_trade = lm.CandidateLayout(
            "cand_spill",
            {
                "Fast25ms": lm.WorkloadEvaluation(
                    "ordered", True, predicted_peak_u_us=5_000.0, allowances_us=30_000.0
                ),
                "Tight59ms": lm.WorkloadEvaluation(
                    "ordered", True, predicted_peak_u_us=60_000.0, allowances_us=2_000.0
                ),
            },
            moved_bytes=32,
        )
        report = lm.rank_candidates(
            [reference, bad_trade, spill_trade, good_trade],
            objective="headroom_value",
        )
        self.assertEqual(report.mode, "headroom_value")
        self.assertEqual(
            [r.candidate_id for r in report.ranked],
            ["cand_good_trade", "reference", "cand_bad_trade", "cand_spill"],
        )
        self.assertTrue(report.ranked[0].admissible)
        self.assertFalse(report.ranked[3].admissible)
        self.assertGreater(report.ranked[0].headroom_value, report.ranked[1].headroom_value)
        self.assertLess(report.ranked[2].headroom_value, report.ranked[1].headroom_value)
        # Non-positive headroom continuation stays strictly ordered and finite.
        self.assertLess(
            lm.compute_headroom_value([-500.0]),
            lm.compute_headroom_value([0.0]),
        )
        self.assertLess(
            lm.compute_headroom_value([0.0]),
            lm.compute_headroom_value([1.0]),
        )


class FalsificationEvaluationTests(unittest.TestCase):
    def _build_case(
        self,
        case_id: str,
        family: str,
        *,
        held_out: bool = True,
        unmeasured_bad: bool = False,
    ) -> lm.FalsificationCase:
        win = lm.FalsificationLayout(
            layout_id="win",
            worst_peak_us=54_600.0,
            predicted_peak_us=54_850.0,
            safe_gain=True,
            independently_qualified=True,
            device_minutes=5.0,
            strategy_scores={"temporal": 0, "planner": 2, "locality": 2, "static_occupancy": 3},
        )
        masked_regression = lm.FalsificationLayout(
            layout_id="masked_regression",
            worst_peak_us=59_000.0,
            predicted_peak_us=56_000.0,
            safe_gain=True,
            independently_qualified=False,
            allowance_violated=True,
            device_minutes=5.0,
            strategy_scores={"temporal": 3, "planner": 3, "locality": 0, "static_occupancy": 1},
        )
        exact_limit = lm.FalsificationLayout(
            layout_id="exact_60ms",
            worst_peak_us=None if unmeasured_bad else 60_000.0,
            predicted_peak_us=58_000.0,
            safe_gain=False,
            independently_qualified=False,
            device_minutes=5.0,
            strategy_scores={"temporal": 2, "planner": 1, "locality": 1, "static_occupancy": 0},
        )
        neutral = lm.FalsificationLayout(
            layout_id="neutral",
            worst_peak_us=58_000.0,
            predicted_peak_us=57_900.0,
            safe_gain=False,
            independently_qualified=False,
            device_minutes=5.0,
            strategy_scores={"temporal": 1, "planner": 0, "locality": 3, "static_occupancy": 2},
        )
        return lm.FalsificationCase(
            case_id=case_id,
            family=family,
            layouts=(win, masked_regression, exact_limit, neutral),
            held_out=held_out,
        )

    def test_held_out_advancement_reports_prediction_error_and_flags_harmful_picks(self) -> None:
        dev_case = self._build_case("dev_forkfest", "forkfest_writer", held_out=False)
        held_out_case = self._build_case("heldout_ashcloud", "ashcloud_sampler", held_out=True)

        report = lm.evaluate_falsification(
            [dev_case, held_out_case],
            shortlist_size=1,
            device_budget_minutes=10.0,
        )
        self.assertEqual(report.verdict, "advance")
        self.assertEqual(report.evaluated_cases, ("heldout_ashcloud",))
        self.assertEqual(report.held_out_families, ("ashcloud_sampler",))

        temporal = report.summaries["temporal"]
        self.assertEqual(temporal.safe_gains_shortlisted, 1)
        self.assertEqual(temporal.qualified_improvements, 1)
        self.assertEqual(temporal.harmful_recommendations, 0)
        self.assertAlmostEqual(temporal.worst_headroom_us, 5_400.0)
        self.assertAlmostEqual(temporal.safe_gains_per_device_minute, 0.2)
        self.assertAlmostEqual(temporal.prediction_error_us, 250.0)

        self.assertEqual(report.summaries["locality"].harmful_recommendations, 1)
        self.assertEqual(report.summaries["static_occupancy"].harmful_recommendations, 1)
        self.assertAlmostEqual(report.summaries["static_occupancy"].worst_headroom_us, 0.0)

        dev_only = lm.evaluate_falsification([dev_case], shortlist_size=1)
        self.assertEqual(dev_only.verdict, "retain_manual")

    def test_missing_measurement_coverage_mismatch_is_inconclusive(self) -> None:
        case = self._build_case("heldout_unmeasured", "knotwork_cb", unmeasured_bad=True)
        report = lm.evaluate_falsification([case], shortlist_size=1)
        self.assertEqual(report.summaries["temporal"].missing_measurements, 0)
        self.assertEqual(report.summaries["static_occupancy"].missing_measurements, 1)
        self.assertEqual(report.verdict, "inconclusive")


if __name__ == "__main__":
    unittest.main()
