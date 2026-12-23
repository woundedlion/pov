# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Typed capture fixture generation contracts."""

import copy
import json
from pathlib import Path
import re
import struct
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import gen_chain_capture_fixtures as generator
from generate_pullback_manifest_header import load_and_validate, protocol_definition
from pullback_capture import operation_specs, oracle_operation_specs


class ChainCaptureFixtureTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        root = Path(__file__).resolve().parents[2]
        seeds = (root / "core/render/pullback/runtime_seeds.h").read_text(encoding="utf-8")
        match = re.search(r"\bHUE_NOISE_SEED\s*=\s*(\d+)\s*;", seeds)
        if not match:
            raise AssertionError("Cannot find HUE_NOISE_SEED in runtime_seeds.h")
        cls.hue_noise_seed = int(match[1])
        path = root / "tests/data/chain_capture_fixtures.jsonl"
        cls.records = [
            json.loads(line) for line in path.read_text(encoding="utf-8").splitlines()
        ]

    def test_authored_corpus_is_complete_and_emits_typed_state(self):
        directory = Path(__file__).resolve().parents[2] / "tests/data/pullback"
        programs, oracles, _ = load_and_validate(directory)
        codes = protocol_definition()[1]
        expected = set()
        for width, height in programs["corpus"]["resolutions"]:
            for spec in operation_specs(programs):
                expected.add(("frame", spec["name"], width, height,
                              spec["preset"], codes[spec["mapping"]],
                              struct.pack("<f", 0.0)))
            for spec in oracle_operation_specs(oracles):
                expected.add(("oracle", spec["oracle"], width, height,
                              spec["preset"], codes[spec["mapping"]],
                              struct.pack("<f", spec["hue_noise_phase"])))
        actual = [
            (record["kind"], record["name"], record["width"], record["height"],
             record["preset"], record["operation"],
             struct.pack("<f", record.get("hueNoisePhase", 0.0)))
            for record in self.records
        ]
        self.assertEqual(set(actual), expected)
        self.assertEqual(len(actual), len(expected))
        output = generator.generate(self.records)
        self.assertIn("SpatialWalkSnapshot", output)
        self.assertIn("GeneratedPaletteBank::Snapshot", output)
        self.assertIn('"sample.grid.v4"', output)
        self.assertIn("ColorModulation::Config", output)
        self.assertIn("Pullback::Modulation::State", output)
        self.assertIn("Pullback::Interp::ModulationClockSnapshot", output)
        self.assertNotIn("reinterpret_cast", output)
        self.assertIn("ChainSnapshot{5,{", output)
        self.assertNotIn("ChainSnapshot::SCHEMA_VERSION", output)

    def test_corpus_uses_canonical_recipes_and_typed_clocks(self):
        for record in self.records:
            snapshot = record["snapshot"]
            with self.subTest(name=record["name"]):
                self.assertEqual(snapshot["schemaVersion"], 5)
                displacement, spatial = snapshot["modulation"]
                clocks = {entry["instance"]: entry for entry in snapshot["runtime"]}
                for entry in (displacement, spatial):
                    recipe = entry["recipe"]
                    clock = clocks[entry["instance"]]
                    self.assertEqual(recipe["seed"], self.hue_noise_seed)
                    self.assertEqual(clock["kind"], "modulation-clock-v1")
                    self.assertEqual(clock["state"]["source"], recipe["source"])
                    self.assertEqual(clock["state"]["version"], recipe["version"])
                self.assertEqual(displacement["recipe"]["source"], 4)
                self.assertEqual(displacement["recipe"]["evaluation"], 0)
                self.assertEqual(clocks[displacement["instance"]]["state"]["phaseTurns"], 0)
                self.assertEqual(clocks["colorize"]["kind"], "color-clock-v3")
                self.assertEqual(set(clocks["colorize"]["state"]), {"oscillationPhase"})
                self.assertTrue(all("hue-shift" not in entry["name"]
                                    for entry in snapshot["parameters"]))
                path = displacement["recipe"]["enabled"]
                self.assertEqual(spatial["recipe"]["enabled"], not path)
                if not path:
                    self.assertEqual(displacement["recipe"]["mechanic"]["amount"], 0)

    def test_duplicate_case_is_rejected(self):
        with self.assertRaisesRegex(ValueError, "duplicate"):
            generator.generate([self.records[0], self.records[0]])

    def test_noise_controls_round_trip_through_cpp(self):
        for record in self.records:
            out = generator.generate([record])
            snapshot = record["snapshot"]
            clocks = {entry["instance"]: entry for entry in snapshot["runtime"]}
            for entry in snapshot["modulation"]:
                recipe = entry["recipe"]
                clock = clocks[entry["instance"]]
                for value in (recipe["noise"]["scale"], recipe["noise"]["speed"],
                              recipe["mechanic"]["amount"], clock["state"]["phaseTurns"]):
                    with self.subTest(case=record["name"], instance=entry["instance"], value=value):
                        self.assertIn(generator.float_cpp(value), out)
                self.assertIn(
                    "Pattern::NoiseParams{" + generator.float_cpp(recipe["noise"]["scale"])
                    + "," + generator.float_cpp(recipe["noise"]["speed"]) + ",", out)
                self.assertIn(
                    "ColorModulation::Params{static_cast<ColorModulation::Mechanic>("
                    + str(recipe["mechanic"]["kind"]) + "),"
                    + generator.float_cpp(recipe["mechanic"]["amount"]) + "}", out)
                self.assertIn(
                    "Pattern::PhaseState{" + generator.float_cpp(clock["state"]["phaseTurns"])
                    + "}", out)

    def test_palette_clock_sub_frame_round_trips_through_cpp(self):
        record = copy.deepcopy(self.records[0])
        clock = record["snapshot"]["paletteBank"]["cycles"][1]
        fields = "{" + ",".join([
            str(clock["frame"]), str(clock["nextSequence"]),
            str(clock["fadeActive"]).lower(), str(clock["displayDirty"]).lower(),
        ]) + ","
        clock.pop("subFrame", None)
        self.assertIn(fields + generator.float_cpp(0.0) + "}", generator.generate([record]))
        clock["subFrame"] = 0.25
        self.assertIn(fields + generator.float_cpp(0.25) + "}", generator.generate([record]))

    def test_unknown_pattern_and_retired_runtime_are_rejected(self):
        self.assertIn("ColorModulation::Config", generator.generate([self.records[0]]))
        record = copy.deepcopy(self.records[0])
        record["snapshot"]["modulation"][0]["recipe"]["source"] = 5
        with self.assertRaisesRegex(ValueError, "invalid Pattern::SourceKind"):
            generator.generate([record])
        record = copy.deepcopy(self.records[0])
        clock = next(entry for entry in record["snapshot"]["runtime"]
                     if entry["kind"] == "color-clock-v3")
        for kind, state in (
            ("color-clock-v2", clock["state"]),
            ("ripple-clock-v1", {"phase": 0.125}),
        ):
            clock.update(kind=kind, state=state)
            with self.subTest(kind=kind), self.assertRaisesRegex(
                ValueError, "unknown capture runtime kind"
            ):
                generator.generate([record])

    def test_wire_and_metadata_refusals(self):
        for field, value in (
            ("operation", 65536),
            ("preset", -1),
            ("width", 0),
            ("kind", "other"),
        ):
            record = copy.deepcopy(self.records[0])
            record[field] = value
            with self.subTest(field=field), self.assertRaises(ValueError):
                generator.generate([record])
        for version in (0, 1, 2, 3, 4, 6):
            record = copy.deepcopy(self.records[0])
            record["snapshot"]["schemaVersion"] = version
            with self.subTest(version=version), self.assertRaisesRegex(
                ValueError, "version-five"
            ):
                generator.generate([record])

    def test_float_payload_is_binary32_exact(self):
        for bits in (0, 0x80000000, 0x3F49BA5E, 1, 0x7F7FFFFF):
            value = struct.unpack("<f", struct.pack("<I", bits))[0]
            self.assertEqual(generator.float_cpp(value), f"f(0x{bits:08x}u)")
        for value in (float("nan"), float("inf")):
            with self.assertRaisesRegex(ValueError, "finite"):
                generator.float_cpp(value)


if __name__ == "__main__":
    unittest.main()
