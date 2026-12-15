#!/usr/bin/env python3
"""Validate pullback manifests and generate their native-test header."""

from __future__ import annotations

import argparse
import json
import math
import re
from functools import cache
from pathlib import Path


CASE_IDS = {"default", "endpoint_min", "endpoint_max", "interior"}
CONFIGURATIONS = ("native-debug", "wasm-release", "wasm-strict-fp")
RESOLUTIONS = ((96, 20), (288, 144))
RESOLUTION_KEYS = {f"{width}x{height}" for width, height in RESOLUTIONS}
PROTOCOL_DEFINITION = Path(__file__).with_name("pullback_operations.def")
SCHEMA_DRAFT = "https://json-schema.org/draft/2020-12/schema"
SCHEMA_ROOT_REFS = {"#/$defs/programManifest", "#/$defs/oracleManifest"}
SCHEMA_CLOSED_DEFS = ("parameterCase", "probes",
                      "program", "programManifest", "metric",
                      "resolutionBaselines", "oracleManifest")
SCHEMA_KEYWORDS = {
    "$defs", "$id", "$ref", "$schema", "additionalProperties", "const",
    "enum", "items", "maxItems", "maximum", "minItems", "minLength",
    "minimum", "minProperties", "oneOf", "pattern", "properties",
    "required", "title", "type", "uniqueItems",
}


def _load_protocol_definition(path: Path):
    try:
        source = path.read_text(encoding="utf-8")
    except OSError as error:
        raise ManifestError(f"{path}: {error}") from error
    preset_matches = re.findall(r"^HS_PULLBACK_PRESET_COUNT\((\d+)\)$",
                                source, re.MULTILINE)
    operations = re.findall(r"^HS_PULLBACK_OPERATION\(([A-Z0-9_]+)\)$",
                            source, re.MULTILINE)
    _require(len(preset_matches) == 1 and operations and
             len(operations) == len(set(operations)),
             f"{path}: invalid pullback protocol definition")
    return int(preset_matches[0]), {
        name: index for index, name in enumerate(operations)
    }


class ManifestError(ValueError):
    """A manifest violates the checked schema or cross-file contract."""


def _require(condition: bool, message: str) -> None:
    if not condition:
        raise ManifestError(message)


@cache
def protocol_definition():
    return _load_protocol_definition(PROTOCOL_DEFINITION)


def _reject_json_constant(token: str):
    raise ValueError(f"non-JSON numeric constant {token}")


def _unique_object(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"duplicate JSON key: {key}")
        result[key] = value
    return result


def _load(path: Path) -> dict:
    try:
        value = json.loads(path.read_text(encoding="utf-8"),
                           parse_constant=_reject_json_constant,
                           object_pairs_hook=_unique_object)
    except (OSError, ValueError) as error:
        raise ManifestError(f"{path}: {error}") from error
    _require(isinstance(value, dict), f"{path}: root must be an object")
    return value


def _schema_type_matches(value, expected: str) -> bool:
    if expected == "object":
        return isinstance(value, dict)
    if expected == "array":
        return isinstance(value, list)
    if expected == "string":
        return isinstance(value, str)
    if expected == "integer":
        return isinstance(value, int) and not isinstance(value, bool)
    if expected == "number":
        return _is_number(value)
    if expected == "boolean":
        return isinstance(value, bool)
    if expected == "null":
        return value is None
    raise ManifestError(f"schema uses unsupported type {expected}")


def _json_equal(first, second) -> bool:
    return type(first) is type(second) and first == second


def _is_number(value) -> bool:
    return (isinstance(value, (int, float)) and not isinstance(value, bool) and
            math.isfinite(value))


def _resolve_ref(root: dict, reference: str) -> dict:
    _require(reference.startswith("#/$defs/"),
             f"unsupported schema reference {reference}")
    name = reference.removeprefix("#/$defs/")
    resolved = root.get("$defs", {}).get(name)
    _require(isinstance(resolved, dict), f"missing schema definition {name}")
    return resolved


def _validate_schema(value, schema: dict, root: dict, location: str) -> None:
    if "$ref" in schema:
        _validate_schema(value, _resolve_ref(root, schema["$ref"]), root,
                         location)
    if "oneOf" in schema:
        matches = 0
        errors = []
        for alternative in schema["oneOf"]:
            try:
                _validate_schema(value, alternative, root, location)
                matches += 1
            except ManifestError as error:
                errors.append(str(error))
        _require(matches == 1,
                 f"{location}: expected exactly one schema alternative; "
                 f"matched {matches}: {'; '.join(errors)}")
    if "const" in schema:
        _require(_json_equal(value, schema["const"]),
                 f"{location}: expected {schema['const']!r}")
    if "enum" in schema:
        _require(any(_json_equal(value, allowed) for allowed in schema["enum"]),
                 f"{location}: value is outside the allowed enum")
    expected_types = schema.get("type")
    if expected_types is not None:
        if isinstance(expected_types, str):
            expected_types = [expected_types]
        _require(any(_schema_type_matches(value, expected)
                     for expected in expected_types),
                 f"{location}: expected type {' or '.join(expected_types)}")
    if isinstance(value, str):
        _require(len(value) >= schema.get("minLength", 0),
                 f"{location}: string is too short")
        if "pattern" in schema:
            _require(re.fullmatch(schema["pattern"], value) is not None,
                     f"{location}: string does not match {schema['pattern']}")
    if _is_number(value):
        _require(value >= schema.get("minimum", value),
                 f"{location}: value is below minimum")
        _require(value <= schema.get("maximum", value),
                 f"{location}: value is above maximum")
    if isinstance(value, list):
        _require(len(value) >= schema.get("minItems", 0),
                 f"{location}: array is too short")
        _require(len(value) <= schema.get("maxItems", len(value)),
                 f"{location}: array is too long")
        if schema.get("uniqueItems"):
            canonical = [json.dumps(item, sort_keys=True) for item in value]
            _require(len(canonical) == len(set(canonical)),
                     f"{location}: array entries must be unique")
        if "items" in schema:
            for index, item in enumerate(value):
                _validate_schema(item, schema["items"], root,
                                 f"{location}[{index}]")
    if isinstance(value, dict):
        required = schema.get("required", [])
        missing = sorted(set(required) - value.keys())
        _require(not missing, f"{location}: missing fields {missing}")
        properties = schema.get("properties", {})
        for name, item in value.items():
            if name in properties:
                _validate_schema(item, properties[name], root,
                                 f"{location}.{name}")
                continue
            additional = schema.get("additionalProperties", True)
            _require(additional is not False,
                     f"{location}: unexpected field {name}")
            if isinstance(additional, dict):
                _validate_schema(item, additional, root,
                                 f"{location}.{name}")
        _require(len(value) >= schema.get("minProperties", 0),
                 f"{location}: object has too few fields")


def _validate_programs(document: dict, path: Path) -> None:
    preset_count, _ = protocol_definition()
    corpus = document["corpus"]
    _require(corpus["resolutions"] == [list(size) for size in RESOLUTIONS],
             f"{path}: both roster resolutions are required")
    programs = document["programs"]
    ids = [program["id"] for program in programs]
    _require(len(ids) == len(set(ids)), f"{path}: program IDs must be unique")
    covered_presets: list[int] = []
    referenced_probes: set[str] = set()
    for program in programs:
        program_id = program["id"]
        presets = program["presets"]
        _require(all(index < preset_count for index in presets),
                 f"{path}: {program_id}.presets contains an invalid index")
        covered_presets.extend(presets)
        _require({case["id"] for case in program["parameter_cases"]} == CASE_IDS,
                 f"{path}: {program_id} must define default, endpoints, and interior cases")
        for category, probes in program["probes"].items():
            referenced_probes.update(f"{category}:{probe}" for probe in probes)
    _require(sorted(covered_presets) == list(range(preset_count)),
             f"{path}: presets must be covered exactly once")
    _require(set(corpus["probe_operations"]) == referenced_probes,
             f"{path}: probe operation mappings must exactly cover referenced probes")


def _validate_oracle(document: dict, path: Path) -> None:
    corpus = document["corpus"]
    corpus_presets = corpus["presets"]
    preset_count, _ = protocol_definition()
    _require(all(preset < preset_count for preset in corpus_presets),
             f"{path}: oracle presets contain an invalid index")
    probe_presets = []
    for probe in corpus["framebuffer"]["probes"]:
        _require("FULL_FRAME" in probe["operations"],
                 f"{path}: each framebuffer probe must render a full frame")
        probe_presets.append(probe["preset"])
    _require(sorted(probe_presets) == sorted(corpus_presets),
             f"{path}: framebuffer probes must cover each oracle preset once")

    metric_keys = set()
    for metric in document["metrics"]:
        key = (metric["domain"], metric["aggregation"])
        _require(key not in metric_keys, f"{path}: duplicate metric key {key}")
        metric_keys.add(key)
        measured = metric["measured_baseline"]
        _require(metric["accepted_limit"] >= measured,
                 f"{path}: accepted_limit must cover measured_baseline")
        configurations = metric.get("configuration_baselines")
        resolutions = metric.get("resolution_baselines")
        if metric["domain"] == "FRAMEBUFFER":
            _require(configurations is not None and set(configurations) == set(CONFIGURATIONS),
                     f"{path}: framebuffer configuration baselines are required")
            _require(max(configurations.values()) == measured,
                     f"{path}: framebuffer baseline must aggregate configurations")
            _require(resolutions is not None and set(resolutions) == set(configurations) and
                     all(set(values) == RESOLUTION_KEYS for values in resolutions.values()),
                     f"{path}: framebuffer resolution baselines are required")
            _require(all(max(resolutions[configuration].values()) == baseline
                         for configuration, baseline in configurations.items()),
                     f"{path}: configuration baselines must aggregate resolutions")
        else:
            _require(configurations is None and resolutions is None,
                     f"{path}: only framebuffer metrics have configuration baselines")
    _require(("FRAMEBUFFER", "MAXIMUM") in metric_keys,
             f"{path}: a FRAMEBUFFER/MAXIMUM metric is required")


def _validate_schema_shape(schema: dict, path: Path) -> None:
    operation_names = protocol_definition()[1]

    def check_keywords(node: dict, location: str) -> None:
        unknown = sorted(set(node) - SCHEMA_KEYWORDS)
        _require(not unknown,
                 f"{path}: {location} uses unsupported schema keywords {unknown}")
        if location.endswith((".probe_operations.additionalProperties",
                              ".operations.items")):
            _require(isinstance(node.get("enum"), list) and
                     all(name in operation_names for name in node["enum"]),
                     f"{path}: {location} must enumerate protocol operations")
        for container in ("$defs", "properties"):
            for name, child in node.get(container, {}).items():
                check_keywords(child, f"{location}.{container}.{name}")
        for index, child in enumerate(node.get("oneOf", [])):
            check_keywords(child, f"{location}.oneOf[{index}]")
        for keyword in ("items", "additionalProperties"):
            child = node.get(keyword)
            if isinstance(child, dict):
                check_keywords(child, f"{location}.{keyword}")

    check_keywords(schema, "schema")
    _require(schema.get("$schema") == SCHEMA_DRAFT,
             f"{path}: unsupported JSON Schema draft")
    definitions = schema.get("$defs")
    _require(isinstance(definitions, dict), f"{path}: $defs must be an object")
    missing = sorted(set(SCHEMA_CLOSED_DEFS) - definitions.keys())
    _require(not missing, f"{path}: missing schema definitions {missing}")
    alternatives = schema.get("oneOf")
    _require(isinstance(alternatives, list) and
             {alternative.get("$ref") for alternative in alternatives
              if isinstance(alternative, dict)} == SCHEMA_ROOT_REFS,
             f"{path}: the root must select between the manifest kinds")
    for name in SCHEMA_CLOSED_DEFS:
        definition = definitions[name]
        _require(isinstance(definition, dict) and
                 definition.get("additionalProperties") is False and
                 bool(definition.get("required")) and
                 bool(definition.get("properties")),
                 f"{path}: $defs.{name} must be a closed object with "
                 "required fields")


def load_and_validate(directory: Path) -> tuple[dict, list[dict], dict]:
    protocol_definition()
    schema_path = directory / "schema.json"
    schema = _load(schema_path)
    _validate_schema_shape(schema, schema_path)
    programs_path = directory / "programs.json"
    programs = _load(programs_path)
    _validate_schema(programs, schema, schema, str(programs_path))
    _require("programs" in programs, f"{programs_path}: expected a program manifest")
    _validate_programs(programs, programs_path)
    oracle_paths = sorted(
        (path for path in directory.glob("*.json")
         if path.name not in {schema_path.name, programs_path.name}),
        key=lambda path: path.name,
    )
    _require(oracle_paths, f"{directory}: at least one oracle manifest is required")
    oracles = []
    oracle_ids = set()
    for path in oracle_paths:
        oracle = _load(path)
        _validate_schema(oracle, schema, schema, str(path))
        _require("oracle_id" in oracle, f"{path}: expected an oracle manifest")
        _validate_oracle(oracle, path)
        oracle_id = oracle["oracle_id"]
        _require(oracle_id not in oracle_ids, f"{path}: duplicate oracle ID {oracle_id}")
        oracle_ids.add(oracle_id)
        _require(oracle["corpus"]["framebuffer"]["resolutions"] ==
                 programs["corpus"]["resolutions"],
                 f"{path}: framebuffer resolutions must match the capture roster")
        oracles.append(oracle)
    return programs, oracles, schema


def generate_header(oracles: list[dict]) -> str:
    metric_entries = []
    for oracle in oracles:
        for metric in oracle["metrics"]:
            metric_entries.append(
                "    {"
                f'"{oracle["oracle_id"]}", "{metric["domain"]}", '
                f'"{metric["aggregation"]}", '
                f'{metric["accepted_limit"]}, '
                f'{json.dumps(metric["unit"])}'
                "},")
    return "\n".join((
        "#pragma once",
        "",
        "#include <array>",
        "#include <string_view>",
        "",
        "namespace PullbackManifest {",
        "struct OracleMetric {",
        "  std::string_view oracle_id;",
        "  std::string_view domain;",
        "  std::string_view aggregation;",
        "  float accepted_limit;",
        "  std::string_view unit;",
        "};",
        "",
        f"inline constexpr std::array<OracleMetric, {len(metric_entries)}> ORACLE_METRICS{{{{",
        *metric_entries,
        "}};",
        "}",
        "",
    ))


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest-dir", type=Path,
                        default=Path(__file__).resolve().parents[1] /
                        "tests/data/pullback")
    parser.add_argument("--output", type=Path)
    parser.add_argument("--validate-only", action="store_true")
    args = parser.parse_args(argv)
    try:
        _, oracles, _ = load_and_validate(args.manifest_dir)
    except ManifestError as error:
        parser.error(str(error))
    header = None
    if args.validate_only or args.output is not None:
        try:
            header = generate_header(oracles)
        except (KeyError, TypeError) as error:
            parser.error(f"header generation failed: {error}")
    if args.validate_only:
        return 0
    if args.output is None:
        parser.error("--output is required")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(header, encoding="utf-8", newline="\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
