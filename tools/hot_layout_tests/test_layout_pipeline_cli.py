# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Command-line validation and defaults for the layout pipeline."""

from __future__ import annotations

import io
from pathlib import Path
import sys
import unittest
from unittest import mock

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))

from fixtures import TempDirCase  # noqa: E402
import layout_pipeline as lp  # noqa: E402


class LayoutPipelineCliTests(TempDirCase):
    def test_solver_flags_match_between_pipeline_and_offline_search(self) -> None:
        """Both entry points default to Schema 2 and accept the local solver."""
        cfg = lp.PipelineConfig(TOOLS.parent)
        for parser, base in (
            (lp.build_parser(), []),
            (lp.fl.build_parser(), ["search", "--input", "in.json", "--output-dir", "out"]),
        ):
            given = {k: v for k, v in vars(parser.parse_args(base)).items() if v is not None}
            defaults = lp.fl.solver_defaults() | given
            for key in ("solver", "max_added_padding_bytes", "cpsat_time_limit_s", "max_episodes_per_window",
                        "search_variant", "minimum_margin_us", "indexed_replay"):
                self.assertEqual(defaults[key], getattr(cfg, key))
            self.assertEqual(defaults["solver"], "cpsat")
            trial = parser.parse_args(base + [
                "--search-variant", "population", "--indexed-replay", "--minimum-margin-us", "25",
                "--elite-recipe", "pilot.json", "--candidate-log", "events.jsonl",
            ])
            self.assertEqual(trial.search_variant, "population")
            self.assertEqual(trial.minimum_margin_us, 25)
            self.assertTrue(trial.indexed_replay)
            self.assertEqual(trial.elite_recipe, [Path("pilot.json")])
            self.assertEqual(trial.candidate_log, Path("events.jsonl"))
            custom = parser.parse_args(base + [
                "--solver", "local", "--max-added-padding-bytes", "4096",
                "--cpsat-time-limit-s", "1.25", "--max-episodes-per-window", "250",
            ])
            self.assertEqual(custom.solver, "local")
            self.assertEqual(custom.max_added_padding_bytes, 4096)
            self.assertEqual(custom.cpsat_time_limit_s, 1.25)
            self.assertEqual(custom.max_episodes_per_window, 250)

    def test_extra_seeds_need_a_variant_with_local_moves(self) -> None:
        def seeds(*options: str) -> tuple[int, ...]:
            return lp._pipeline_config(lp.build_parser().parse_args(options)).seeds

        self.assertEqual(seeds(), (1, 2, 3))
        self.assertEqual(seeds("--search-variant", "population"), (1,))
        self.assertEqual(seeds("--search-variant", "population", "--seeds", "7"), (7,))
        with self.assertRaisesRegex(ValueError, "single seed"):
            seeds("--search-variant", "population", "--seeds", "1", "2")

    def test_cli_normalizes_com_ports_only(self) -> None:
        args = lp.build_parser().parse_args(["--ports", "com3", "/dev/ttyACM0"])
        self.assertEqual(lp._pipeline_config(args).ports, ("COM3", "/dev/ttyACM0"))

    def test_cli_optimizes_only_the_checkout_that_holds_the_tool(self) -> None:
        parser = lp.build_parser()
        self.assertEqual(lp._pipeline_config(parser.parse_args([])).repo_root, TOOLS.parent)
        with mock.patch.object(sys, "stderr", new_callable=io.StringIO), self.assertRaises(SystemExit):
            parser.parse_args(["--repo-root", str(self.root)])

    def test_cli_coverage_budgets_require_adaptive_coverage(self) -> None:
        budgets = (("coverage_rounds", 8), ("coverage_frames", 3), ("coverage_error_us", 1.5))
        enablers = (["--adaptive-coverage"], ["--coverage-bins", "0"], ["--coverage-phases", "p.csv"],
                    ["--coverage-failures", "f.json"])
        for name, value in budgets:
            flags = [f"--{name.replace('_', '-')}", str(value)]
            with (
                self.subTest(name),
                mock.patch.object(lp, "run_pipeline", return_value=mock.Mock(exit_code=0)) as run,
                mock.patch.object(sys, "stderr", new_callable=io.StringIO) as stderr,
            ):
                with self.assertRaises(SystemExit):
                    lp.main(flags)
                self.assertIn(f"{flags[0]} requires --adaptive-coverage", stderr.getvalue())
                run.assert_not_called()
                for enabler in enablers:
                    self.assertEqual(lp.main([*flags, *enabler]), 0)
                    self.assertEqual(getattr(run.call_args.args[0], name), value)

    def test_cli_rejects_invalid_budgets_before_starting_a_pass(self) -> None:
        for flag, *values in (
            ("--ports", "COM3", "com3"),
            ("--workers", "0"), ("--workers", "-2"), ("--coverage-bins", "-1"),
            ("--min-gain-us", "-1"), ("--shortlist-size", "0"), ("--minimum-margin-us", "-1"),
            ("--max-added-padding-bytes", "-1"), ("--max-episodes-per-window", "0"),
            ("--cpsat-time-limit-s", "nan"), ("--max-candidates", "-1"), ("--time-limit", "-1"),
            ("--coverage-rounds", "-1"), ("--coverage-frames", "0"), ("--coverage-error-us", "-1"),
            ("--device-budget-minutes", "-1"), ("--trace-frames", "2", "1"), ("--effects", "ForkFest", "ForkFest"),
        ):
            with (
                self.subTest(flag), mock.patch.object(sys, "stderr", new_callable=io.StringIO) as errors,
                mock.patch.object(lp, "_run_pipeline_pass", return_value=mock.Mock(status="done", exit_code=0)) as run,
            ):
                self.assertEqual(lp.main(["--adaptive-coverage", flag, *values]), lp.EXIT_USAGE)
                run.assert_not_called()
                self.assertIn(flag, errors.getvalue())

    def test_cli_accepts_minimum_budgets(self) -> None:
        with mock.patch.object(lp, "_run_pipeline_pass", return_value=mock.Mock(status="done", exit_code=0)) as run:
            self.assertEqual(lp.main([
                "--min-gain-us", "0", "--shortlist-size", "1", "--minimum-margin-us", "0",
                "--max-added-padding-bytes", "0", "--max-episodes-per-window", "1",
                "--cpsat-time-limit-s", "0", "--max-candidates", "0", "--time-limit", "0",
                "--adaptive-coverage", "--coverage-rounds", "0", "--coverage-frames", "1",
                "--coverage-error-us", "0", "--device-budget-minutes", "0",
            ]), 0)
            run.assert_called_once()

    def test_cli_rejects_a_negative_or_nan_capture_age(self) -> None:
        for value in ("-1", "nan"):
            errors = io.StringIO()
            with (self.subTest(value=value), mock.patch.object(sys, "stderr", errors),
                  mock.patch.object(lp, "_run_pipeline_pass") as run):
                self.assertEqual(lp.main([f"--capture-max-age-days={value}"]), lp.EXIT_USAGE)
                run.assert_not_called()
                self.assertIn("--capture-max-age-days must be finite and non-negative", errors.getvalue())

    def test_cli_reports_missing_or_malformed_elite_recipe(self) -> None:
        recipe = self.root / "elite.json"
        for expected in (lp.EXIT_FAILED, lp.EXIT_USAGE):
            with mock.patch.object(sys, "stderr", new_callable=io.StringIO) as stderr:
                self.assertEqual(lp.main(["--elite-recipe", str(recipe)]), expected)
            self.assertEqual(len(stderr.getvalue().splitlines()), 1)
            recipe.write_text("{", encoding="utf-8")

    def test_objective_option_defaults_to_headroom_value(self) -> None:
        args_default = lp.build_parser().parse_args([])
        self.assertEqual(args_default.objective, "headroom_value")
        args_max_min = lp.build_parser().parse_args(["--objective", "max_min"])
        self.assertEqual(args_max_min.objective, "max_min")


if __name__ == "__main__":
    unittest.main()
