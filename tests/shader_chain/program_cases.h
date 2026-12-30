/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/**
 * @file
 * @brief Shader chain program and operator catalog tests.
 */

#include "tests/shader_chain_fixture.h"
#include "tests/json_test_util.h"
#include "tests/shader_chain/default_chain_mirror.h"
#include "tests/shader_chain/lifecycle.h"

namespace hs_test::shader_chain_tests {

// --- cases ----------------------------------------------------------------

/** @brief The program initializes and destroys operator state once. */
inline void test_shader_chain_program_lifetime() {
  static_assert(!std::is_copy_constructible_v<In::ChainProgram>);
  static_assert(!std::is_copy_assignable_v<In::ChainProgram>);

  CountLifecycle::reset();
  auto fixture =
      std::make_unique<ProgramFixture>(In::CHAIN_ARENA_BYTES, extended_table());
  const In::ChainEntryRequest CHAIN[] = {
      {"counter", "test.count-a.v2"},
      {"camera", "sphere.rotate.v2"},
      {"project", "project.stereographic.v2"},
      {"sample", "sample.grid.v4"},
      {"colorize", "colorize.generated-palette.v4"},
  };
  if (!expect_compiled(fixture->program.compile(CHAIN)))
    return;
  HS_EXPECT_EQ(CountLifecycle::inits, 1);
  HS_EXPECT_EQ(CountLifecycle::destroys, 0);

  fixture.reset();
  HS_EXPECT_EQ(CountLifecycle::destroys, 1);
}

/** @brief Each operator yields repeatable, visible output with valid alpha. */
inline void test_shader_chain_table_behavior() {
  const auto ctx = shared_resources().context();
  for (const auto &op : In::OPERATOR_TABLE) {
    HS_CONTEXT(op.operator_id);
    size_t lit = 0;
    auto fixture = std::make_unique<ProgramFixture>();
    std::array<In::ChainEntryRequest, 5> chain{};
    size_t count = 0;
    const auto append = [&](const char *instance, const char *id) {
      chain[count++] = {instance, id};
    };
    if (op.fragment_input != PB::FragmentConvention::NONE)
      append("sample", In::Op::SampleSphericalKnotwork::ID);
    else {
      if (op.input != In::CarrierId::SPHERE)
        append("project", "project.stereographic.v2");
      if (op.input == In::CarrierId::FIELD || op.input == In::CarrierId::COLOR)
        append("sample", "sample.grid.v4");
    }
    if (op.input == In::CarrierId::COLOR)
      append("colorize", "colorize.generated-palette.v4");
    append("subject", op.operator_id);
    if (op.output == In::CarrierId::SPHERE)
      append("project", "project.stereographic.v2");
    if (op.output == In::CarrierId::SPHERE || op.output == In::CarrierId::PLANE)
      append("sample", "sample.grid.v4");
    if (op.output != In::CarrierId::COLOR)
      append("colorize", "colorize.generated-palette.v4");
    const auto status = fixture->program.compile(
        std::span<const In::ChainEntryRequest>(chain.data(), count));
    if (!expect_compiled(status))
      continue;
    for (int frame = 0; frame < 3; ++frame) {
      fixture->program.advance();
      fixture->program.prepare(ctx);
      for (const auto &view : sweep_views()) {
        const auto color = fixture->program.evaluate(view, ctx);
        lit += carrier_live(color);
        const auto repeated = fixture->program.evaluate(view, ctx);
        HS_EXPECT_EQ(repeated.color, color.color);
        HS_EXPECT_EQ(repeated.alpha, color.alpha);
        HS_EXPECT_TRUE(std::isfinite(color.alpha));
        HS_EXPECT_GE(color.alpha, 0.0f);
        HS_EXPECT_LE(color.alpha, 1.0f);
      }
    }
    HS_EXPECT_GT(lit, size_t{0});
  }
}

/**
 * @brief Verifies each stateful operator's snapshot restores every captured
 *        field into a differently seeded instance.
 */
inline void test_shader_chain_state_restore_values() {
  constexpr int FRAMES = 37;
  for (const In::OperatorDescriptor &op : In::OPERATOR_TABLE) {
    if (!expects_clock_state(op))
      continue;
    HS_CONTEXT(op.operator_id);
    auto params = erased_block(op.runtime.param.size);
    op.runtime.construct_params(params.data());
    for (uint16_t index = 0; index < op.schema_count; ++index) {
      const In::ParamFieldInfo &field = op.schema[index];
      if (field.enum_count == 0)
        *static_cast<float *>(op.runtime.param_address(params.data(), index)) =
            field.min + 0.37f * (field.max - field.min);
    }
    if (std::string_view(op.operator_id) == In::Op::ModulateColorV1::ID) {
      auto &modulation = static_cast<In::Op::ModulationParams *>(
                             static_cast<void *>(params.data()))
                             ->modulation;
      modulation.noise.variant = Pattern::NoiseVariant::OCTAVE_CONTOUR;
      modulation.evaluation = Pattern::Evaluation::BAKED_CUBE;
      modulation.noise.scale = 4.0f;
    }
    const auto *param_bytes = reinterpret_cast<const uint8_t *>(params.data());
    auto advanced = erased_block(op.runtime.state.size);
    auto fresh = erased_block(op.runtime.state.size);
    auto restored = erased_block(op.runtime.state.size);
    op.runtime.init(advanced.data(), {"a", op.operator_id, 1337});
    op.runtime.init(fresh.data(), {"a", op.operator_id, 1337});
    op.runtime.init(restored.data(), {"b", op.operator_id, 4242});
    for (int frame = 0; frame < FRAMES; ++frame)
      op.runtime.advance(advanced.data(), param_bytes);
    const auto a = op.runtime.capture_state(advanced.data());
    HS_EXPECT_TRUE(snapshot_words(a) !=
                   snapshot_words(op.runtime.capture_state(fresh.data())));
    HS_EXPECT_TRUE(op.runtime.restore_state(restored.data(), a));
    HS_EXPECT_TRUE(snapshot_words(op.runtime.capture_state(restored.data())) ==
                   snapshot_words(a));
    op.runtime.destroy(advanced.data());
    op.runtime.destroy(fresh.data());
    op.runtime.destroy(restored.data());
  }

  const auto check_field = []<typename State>(const State &source,
                                              State &target,
                                              FastNoiseLite State::*field) {
    using Codec = In::RuntimeStateCodec<State>;
    const auto sample = [field](const State &state) {
      return (state.*field).GetNoise(0.25f, -0.5f, 0.75f);
    };
    HS_EXPECT_NE(sample(source), sample(target));
    HS_EXPECT_TRUE(Codec::restore(target, Codec::capture(source)));
    HS_EXPECT_EQ(sample(source), sample(target));
  };
  In::Op::NoisePhaseState noise{}, restored_noise{};
  In::Op::init_noise_phase(noise, {"a", "sample.projected-noise.v2", 1337});
  In::Op::init_noise_phase(restored_noise,
                           {"b", "sample.projected-noise.v2", 4242});
  check_field(noise, restored_noise, &In::Op::NoisePhaseState::noise);

  In::Op::SpatialWalkState walk{}, restored_walk{};
  In::Op::init_walk(walk, 1337);
  In::Op::init_walk(restored_walk, 4242);
  check_field(walk, restored_walk, &In::Op::SpatialWalkState::walk_noise);
}

/** @brief Checks each operator's runtime and schema for consistency. */
inline void test_shader_chain_table_integrity() {
  for (const In::OperatorDescriptor &op : In::OPERATOR_TABLE) {
    HS_CONTEXT(op.operator_id);
    HS_EXPECT_TRUE(op.operator_id != nullptr && op.display_name != nullptr);
    HS_EXPECT_LE(static_cast<int>(op.input), static_cast<int>(op.output));
    HS_EXPECT_TRUE(op.runtime.construct_params != nullptr);
    HS_EXPECT_TRUE(op.runtime.init != nullptr);
    HS_EXPECT_TRUE(op.runtime.migrate != nullptr);
    HS_EXPECT_TRUE(op.runtime.destroy != nullptr);
    HS_EXPECT_TRUE(op.runtime.advance != nullptr);
    HS_EXPECT_TRUE(op.runtime.prepare != nullptr);
    HS_EXPECT_TRUE(op.runtime.run != nullptr);
    HS_EXPECT_TRUE(op.runtime.param_address != nullptr);
    HS_EXPECT_TRUE(op.runtime.capture_state != nullptr);
    HS_EXPECT_TRUE(op.runtime.restore_state != nullptr);
    HS_EXPECT_GT(op.runtime.param.size, 0u);
    HS_EXPECT_GT(op.runtime.state.size, 0u);
    auto state = erased_block(op.runtime.state.size);
    op.runtime.init(state.data(), {"snapshot", op.operator_id, 1337});
    const auto captured = op.runtime.capture_state(state.data());
    HS_EXPECT_EQ(std::holds_alternative<std::monostate>(captured),
                 !expects_clock_state(op));
    HS_EXPECT_TRUE(op.runtime.restore_state(state.data(), captured));
    op.runtime.destroy(state.data());
    for (uint16_t index = 0; index < op.schema_count; ++index) {
      const In::ParamFieldInfo &field = op.schema[index];
      HS_EXPECT_TRUE(field.id != nullptr);
      if (field.topology)
        HS_EXPECT_GE(field.enum_count, 2);
      else
        HS_EXPECT_LE(field.min, field.max);
    }
    const bool wants_oracle = op.approximate;
    HS_EXPECT_EQ(op.oracle != PB::ApproximationOracleId::NONE, wants_oracle);
    HS_EXPECT_EQ(op.metric_count > 0, wants_oracle);
  }
  HS_EXPECT_TRUE(In::find_operator("sample.grid.v4") != nullptr);
  HS_EXPECT_TRUE(In::find_operator("sphere.displace.curl.v2") != nullptr);
  HS_EXPECT_TRUE(In::find_operator("sphere.displace.ripple.v2") != nullptr);
  HS_EXPECT_TRUE(In::find_operator("sphere.lens.kaleidoscope.v2") != nullptr);
  const auto *rotate_operator = require_operator("sphere.rotate.v2");
  if (!rotate_operator)
    return;
  HS_EXPECT_FALSE(rotate_operator->approximate);
  const auto *peirce_operator = require_operator("project.peirce.v3");
  if (!peirce_operator)
    return;
  HS_EXPECT_FALSE(peirce_operator->approximate);
  const auto *colorize_found =
      require_operator("colorize.generated-palette.v4");
  if (!colorize_found)
    return;
  const In::OperatorDescriptor &colorize = *colorize_found;
  HS_EXPECT_FALSE(colorize.approximate);
  const auto *modulate = require_operator("color.modulate.v1");
  if (!modulate)
    return;
  HS_EXPECT_TRUE(modulate->approximate);
  HS_EXPECT_EQ(modulate->oracle,
               PB::ApproximationOracleId::HUE_ROTATION_AND_NOISE_LUTS);
  const auto *peirce_fast_found =
      require_operator("project.peirce-square-fast.v3");
  if (!peirce_fast_found)
    return;
  const In::OperatorDescriptor &peirce_fast = *peirce_fast_found;
  HS_EXPECT_TRUE(peirce_fast.approximate);
  HS_EXPECT_EQ(peirce_fast.oracle,
               PB::ApproximationOracleId::PEIRCE_FAST_SQUARE);
}

/** @brief Check the coverage alias and reject mismatched defaults and duplicate ids. */
inline void test_shader_chain_schema_invariants() {
  static_assert(std::is_same_v<In::Op::ProjectionCoverageMode,
                               PB::ProjectionCoverageMode>);
  static_assert(!In::topology_defaults_match<MismatchedTopologyDefaults>());
  static constexpr const char *DUPLICATE_IDS[] = {"same", "same"};
  static constexpr auto DUPLICATE_SCHEMA = [] {
    std::array<PB::ParamFieldInfo, 1> schema{};
    schema[0].topology = true;
    schema[0].enum_count = 2;
    schema[0].enum_ids = DUPLICATE_IDS;
    return schema;
  }();
  static_assert(!In::topology_wellformed(DUPLICATE_SCHEMA));
}

/** @brief Every sphere-to-plane operator has a frame topology, and every
 * projected sample carries the edge and crossing fields. */
inline void test_shader_chain_schema_shared_fields() {
  for (const auto &op : In::OPERATOR_TABLE) {
    if (op.input != In::CarrierId::SPHERE || op.output != In::CarrierId::PLANE)
      continue;
    HS_CONTEXT(op.operator_id);
    const auto *frame = schema_field(op, "frame");
    HS_EXPECT_TRUE(frame != nullptr);
    if (frame != nullptr)
      HS_EXPECT_TRUE(frame->topology);
  }
  size_t samples = 0;
  for (const auto &op : In::OPERATOR_TABLE) {
    if (op.input != In::CarrierId::PLANE || op.output != In::CarrierId::FIELD)
      continue;
    HS_CONTEXT(op.operator_id);
    ++samples;
    for (const char *field : {"edge-width", "weight-mode", "coverage-mode"}) {
      HS_CONTEXT(field);
      HS_EXPECT_TRUE(schema_field(op, field) != nullptr);
    }
  }
  HS_EXPECT_GT(samples, 0u);
}

/** @brief Instance IDs obey the naming rules and length limit. */
inline void test_shader_chain_instance_id_wellformed() {
  HS_EXPECT_TRUE(In::instance_id_wellformed("camera"));
  HS_EXPECT_TRUE(In::instance_id_wellformed("warp1"));
  HS_EXPECT_TRUE(In::instance_id_wellformed("a"));
  HS_EXPECT_TRUE(In::instance_id_wellformed("wave-shear-2"));
  HS_EXPECT_FALSE(In::instance_id_wellformed(""));
  HS_EXPECT_FALSE(In::instance_id_wellformed("Camera"));
  HS_EXPECT_FALSE(In::instance_id_wellformed("1cam"));
  HS_EXPECT_FALSE(In::instance_id_wellformed("cam.era"));
  HS_EXPECT_FALSE(In::instance_id_wellformed("cam--x"));
  HS_EXPECT_FALSE(In::instance_id_wellformed("cam-"));
  HS_EXPECT_FALSE(In::instance_id_wellformed("-cam"));
  HS_EXPECT_FALSE(In::instance_id_wellformed("cam era"));
  const std::string at_cap(In::MAX_INSTANCE_ID, 'a');
  HS_EXPECT_TRUE(In::instance_id_wellformed(at_cap));
  HS_EXPECT_FALSE(In::instance_id_wellformed(at_cap + "a"));
}

/** @brief Pins carrier slot layout and instance hash boundaries. */
inline void test_shader_chain_slot_and_hash_contract() {
  static_assert(In::SLOT_SIZE == sizeof(PB::ColorSample));
  static_assert(In::SLOT_ALIGN == alignof(PB::ColorSample));
  static_assert(In::SLOT_SIZE >= sizeof(Color4));
  HS_EXPECT_LE(In::SLOT_SIZE, sizeof(void *) == 8 ? 96u : 76u);
  HS_EXPECT_EQ(In::SLOT_ALIGN, alignof(void *));
  HS_EXPECT_EQ(In::carrier_id_of<PB::SphereSample>(), In::CarrierId::SPHERE);
  HS_EXPECT_EQ(In::carrier_id_of<PB::ColorSample>(), In::CarrierId::COLOR);
  constexpr uint32_t HASH = In::instance_hash("camera", "sphere.rotate.v2");
  static_assert(HASH == 0x220a459au);
  HS_EXPECT_NE(HASH, In::instance_hash("camera2", "sphere.rotate.v2"));
  HS_EXPECT_NE(HASH, In::instance_hash("camera", "project.stereographic.v2"));
  // The separator keeps ("ab", "c") and ("a", "bc") distinct.
  HS_EXPECT_NE(In::instance_hash("ab", "c"), In::instance_hash("a", "bc"));
}

/** @brief Parses catalog JSON text; a parse failure fails the calling test.
 * @param text Catalog JSON.
 * @return The parsed root. */
inline JsonValue parse_catalog(const std::string &text) {
  JsonParser parser{text};
  JsonValue root = parser.parse_value();
  HS_EXPECT_TRUE(parser.complete());
  return root;
}

/** @brief The building ABI's catalog, exported in-process and parsed.
 * @return The parsed root. */
inline JsonValue native_catalog() {
  std::string text;
  In::append_catalog_json(text);
  return parse_catalog(text);
}

/** @brief A required member of a parsed catalog object.
 * @param object Object to read.
 * @param key Member name.
 * @return The member, or a null value after failing the calling test. */
inline const JsonValue &catalog_member(const JsonValue &object,
                                       const char *key) {
  static const JsonValue missing;
  const JsonValue *value = object.find(key);
  HS_EXPECT(value != nullptr, key);
  return value != nullptr ? *value : missing;
}

/** @brief A block member as an unsigned size.
 * @param block Parsed `{"size", "align"}` object.
 * @param key `"size"` or `"align"`.
 * @return The member's value. */
inline size_t catalog_block_field(const JsonValue &block, const char *key) {
  return static_cast<size_t>(catalog_member(block, key).number);
}

/** @brief Whether two parsed JSON values are equal, member order included.
 * @param a First value.
 * @param b Second value.
 * @return True when kind, scalar and every child agree. */
inline bool json_equal(const JsonValue &a, const JsonValue &b) {
  if (a.kind != b.kind || a.boolean != b.boolean || a.number != b.number ||
      a.text != b.text || a.items.size() != b.items.size() ||
      a.member_keys != b.member_keys)
    return false;
  for (size_t index = 0; index < a.items.size(); ++index)
    if (!json_equal(a.items[index], b.items[index]))
      return false;
  for (size_t index = 0; index < a.member_values.size(); ++index)
    if (!json_equal(a.member_values[index], b.member_values[index]))
      return false;
  return true;
}

/** @brief A parsed operator entry without its ABI-dependent `blocks` member.
 * @param op Parsed operator entry.
 * @return The entry's copy minus `blocks`. */
inline JsonValue without_blocks(const JsonValue &op) {
  JsonValue copy;
  copy.kind = op.kind;
  for (size_t index = 0; index < op.member_keys.size(); ++index) {
    if (op.member_keys[index] == "blocks")
      continue;
    copy.member_keys.push_back(op.member_keys[index]);
    copy.member_values.push_back(op.member_values[index]);
  }
  return copy;
}

/** @brief Cataloged runtime block names. */
inline constexpr const char *CATALOG_BLOCKS[] = {"param", "prepared", "state",
                                                 "interval"};

/** @brief Every cataloged operator is named, and its id is unique and ends in
 * `.v<N>`. */
inline void test_shader_chain_catalog_ids_versioned_and_unique() {
  const JsonValue root = native_catalog();
  const auto &operators = catalog_member(root, "operators").items;
  HS_EXPECT_EQ(operators.size(), In::OPERATOR_TABLE.size());
  std::vector<std::string> seen;
  for (const JsonValue &op : operators) {
    const std::string &id = catalog_member(op, "id").text;
    HS_CONTEXT(id.c_str());
    HS_EXPECT_FALSE(catalog_member(op, "name").text.empty());
    const size_t mark = id.rfind(".v");
    HS_EXPECT_TRUE(mark != std::string::npos && mark > 0);
    if (mark == std::string::npos || mark == 0)
      continue;
    const std::string_view version = std::string_view(id).substr(mark + 2);
    HS_EXPECT_FALSE(version.empty());
    HS_EXPECT_TRUE(version.empty() || version.front() != '0');
    HS_EXPECT_TRUE(std::all_of(version.begin(), version.end(),
                               [](char c) { return c >= '0' && c <= '9'; }));
    HS_EXPECT_TRUE(std::find(seen.begin(), seen.end(), id) == seen.end());
    seen.push_back(id);
  }
}

/** @brief Every numeric default lies in [min, max] and every topology default
 * is one of its values. */
inline void test_shader_chain_catalog_defaults_within_domain() {
  const JsonValue root = native_catalog();
  size_t numeric = 0;
  size_t topology = 0;
  for (const JsonValue &op : catalog_member(root, "operators").items) {
    HS_CONTEXT(catalog_member(op, "id").text.c_str());
    for (const JsonValue &param : catalog_member(op, "params").items) {
      HS_CONTEXT(catalog_member(param, "id").text.c_str());
      const JsonValue &def = catalog_member(param, "default");
      if (param.find("topology") != nullptr) {
        ++topology;
        const auto &values = catalog_member(param, "values").items;
        HS_EXPECT_FALSE(values.empty());
        HS_EXPECT_TRUE(def.kind == JsonValue::Kind::STRING);
        HS_EXPECT_TRUE(std::any_of(
            values.begin(), values.end(),
            [&def](const JsonValue &value) { return value.text == def.text; }));
      } else {
        ++numeric;
        HS_EXPECT_TRUE(def.kind == JsonValue::Kind::NUMBER);
        HS_EXPECT_LE(catalog_member(param, "min").number, def.number);
        HS_EXPECT_LE(def.number, catalog_member(param, "max").number);
      }
    }
  }
  HS_EXPECT_GT(numeric, 0u);
  HS_EXPECT_GT(topology, 0u);
}

/** @brief Whether a table entry carries its model's id and block layouts.
 * @tparam Model Operator model.
 * @param op Table entry.
 * @return True when id, param, prepared and state layouts match. */
template <typename Model>
consteval bool entry_matches_model(const In::OperatorDescriptor &op) {
  const auto matches = [](const In::BlockLayout &block, size_t size,
                          size_t align) {
    return block.size == size && block.align == align;
  };
  using Params = typename Model::Params;
  using Prepared = typename Model::Prepared;
  using State = typename Model::State;
  return std::string_view(op.operator_id) == Model::ID &&
         matches(op.runtime.param, sizeof(Params), alignof(Params)) &&
         matches(op.runtime.prepared, sizeof(Prepared), alignof(Prepared)) &&
         matches(op.runtime.state, sizeof(State), alignof(State));
}

/** @brief Whether every table entry matches the model at its list position.
 * @tparam Models Operator models.
 * @return True when every entry matches. */
template <typename... Models>
consteval bool table_matches_models(PB::Detail::TypeList<Models...>) {
  size_t index = 0;
  return (entry_matches_model<Models>(In::OPERATOR_TABLE[index++]) && ...);
}

static_assert(table_matches_models(In::OperatorModels{}));

/** @brief Cataloged block layouts equal the operator table's. */
inline void test_shader_chain_catalog_blocks_match_layouts() {
  const JsonValue root = native_catalog();
  const auto &operators = catalog_member(root, "operators").items;
  HS_EXPECT_SIZE_OR_RETURN(operators, In::OPERATOR_TABLE.size());
  for (size_t index = 0; index < operators.size(); ++index) {
    const In::OperatorDescriptor &expected = In::OPERATOR_TABLE[index];
    HS_CONTEXT(expected.operator_id);
    const auto &op = operators[index];
    if (expected.fragment_input != PB::FragmentConvention::NONE)
      HS_EXPECT_TRUE(catalog_member(op, "fragment_input").text ==
                     PB::fragment_convention_name(expected.fragment_input));
    else
      HS_EXPECT_TRUE(op.find("fragment_input") == nullptr);
    if (expected.fragment_output != PB::FragmentConvention::NONE)
      HS_EXPECT_TRUE(catalog_member(op, "fragment_output").text ==
                     PB::fragment_convention_name(expected.fragment_output));
    else
      HS_EXPECT_TRUE(op.find("fragment_output") == nullptr);
    const JsonValue &blocks = catalog_member(operators[index], "blocks");
    if (expected.fragment_input != PB::FragmentConvention::NONE) {
      const auto &binding = catalog_member(blocks, "fragment_binding");
      HS_EXPECT_EQ(catalog_block_field(binding, "size"),
                   sizeof(In::FragmentBinding));
      HS_EXPECT_EQ(catalog_block_field(binding, "align"),
                   alignof(In::FragmentBinding));
    } else
      HS_EXPECT_TRUE(blocks.find("fragment_binding") == nullptr);
    const In::BlockLayout layouts[] = {
        expected.runtime.param, expected.runtime.prepared,
        expected.runtime.state, expected.runtime.interval};
    for (size_t kind = 0; kind < std::size(CATALOG_BLOCKS); ++kind) {
      HS_CONTEXT(CATALOG_BLOCKS[kind]);
      const JsonValue &block = catalog_member(blocks, CATALOG_BLOCKS[kind]);
      HS_EXPECT_EQ(catalog_block_field(block, "size"), layouts[kind].size);
      HS_EXPECT_EQ(catalog_block_field(block, "align"), layouts[kind].align);
    }
  }
}

/** @brief A full chain's fixed overhead and every operator's single-entry
 * footprint fit the cataloged arena. */
inline void test_shader_chain_catalog_fits_arena() {
  const JsonValue root = native_catalog();
  const JsonValue &budgets = catalog_member(root, "budgets");
  const auto budget = [&budgets](const char *key) {
    return static_cast<size_t>(catalog_member(budgets, key).number);
  };
  const size_t arena = budget("arena_bytes");
  const size_t per_op = budget("per_op_overhead_bytes");
  const size_t per_param = budget("per_param_name_bytes");
  HS_EXPECT_LE(budget("max_chain_ops") * per_op +
                   budget("max_params") * per_param,
               arena);
  for (const JsonValue &op : catalog_member(root, "operators").items) {
    HS_CONTEXT(catalog_member(op, "id").text.c_str());
    const JsonValue &blocks = catalog_member(op, "blocks");
    const JsonValue &interval = catalog_member(blocks, "interval");
    size_t cursor = 0;
    for (const char *kind : {"param", "prepared", "state"}) {
      const JsonValue &block = catalog_member(blocks, kind);
      size_t size = catalog_block_field(block, "size");
      size_t align = catalog_block_field(block, "align");
      if (std::string_view(kind) == "prepared") {
        size = std::max(size, catalog_block_field(interval, "size"));
        align = std::max(align, catalog_block_field(interval, "align"));
      }
      HS_EXPECT_GT(align, 0u);
      if (align == 0)
        break;
      cursor = (cursor + align - 1) / align * align + size;
    }
    cursor += per_op + catalog_member(op, "params").items.size() * per_param;
    HS_EXPECT_LE(cursor, arena);
  }
}

/** @brief The native catalog equals the wasm32 one outside block layouts,
 * where only pointer-bearing blocks widen. */
inline void test_shader_chain_catalog_matches_wasm_outside_blocks() {
  const std::string wasm_text = read_text_file(HS_ENGINE_CATALOG_PATH);
  HS_EXPECT_FALSE(wasm_text.empty());
  const JsonValue wasm = parse_catalog(wasm_text);
  const JsonValue native = native_catalog();
  for (const char *key : {"catalog_version", "budgets", "carriers"}) {
    HS_CONTEXT(key);
    HS_EXPECT_TRUE(
        json_equal(catalog_member(native, key), catalog_member(wasm, key)));
  }
  const auto &native_ops = catalog_member(native, "operators").items;
  const auto &wasm_ops = catalog_member(wasm, "operators").items;
  HS_EXPECT_SIZE_OR_RETURN(wasm_ops, native_ops.size());
  size_t widest = 0;
  for (size_t index = 0; index < native_ops.size(); ++index) {
    const JsonValue &host_op = native_ops[index];
    const JsonValue &wasm_op = wasm_ops[index];
    HS_CONTEXT(catalog_member(host_op, "id").text.c_str());
    HS_EXPECT_TRUE(
        json_equal(without_blocks(host_op), without_blocks(wasm_op)));
    size_t widening = 0;
    const auto *host_binding =
        catalog_member(host_op, "blocks").find("fragment_binding");
    const auto *wasm_binding =
        catalog_member(wasm_op, "blocks").find("fragment_binding");
    HS_EXPECT_EQ(host_binding != nullptr, wasm_binding != nullptr);
    if (wasm_binding && host_binding) {
      const size_t alignment = catalog_block_field(*wasm_binding, "align");
      const size_t bytes = catalog_block_field(*wasm_binding, "size");
      HS_EXPECT_TRUE(alignment >= 4 && (alignment & (alignment - 1)) == 0);
      if (alignment >= 4)
        HS_EXPECT_EQ(bytes, ((3 * 4 + alignment - 1) / alignment) * alignment);
      const size_t native_bytes = catalog_block_field(*host_binding, "size");
      HS_EXPECT_LE(bytes, native_bytes);
      if (native_bytes >= bytes)
        widening += native_bytes - bytes;
    }
    for (const char *kind : CATALOG_BLOCKS) {
      HS_CONTEXT(kind);
      const JsonValue &host_block =
          catalog_member(catalog_member(host_op, "blocks"), kind);
      const JsonValue &wasm_block =
          catalog_member(catalog_member(wasm_op, "blocks"), kind);
      const size_t host_size = catalog_block_field(host_block, "size");
      const size_t wasm_size = catalog_block_field(wasm_block, "size");
      const size_t host_align = catalog_block_field(host_block, "align");
      const size_t wasm_align = catalog_block_field(wasm_block, "align");
      if (std::string_view(kind) == "param")
        HS_EXPECT_TRUE(json_equal(host_block, wasm_block));
      HS_EXPECT_LE(wasm_size, host_size);
      if (host_size == wasm_size && host_align == wasm_align)
        continue;
      // wasm32 pointers are 4-byte aligned.
      HS_EXPECT_EQ(host_align, alignof(void *));
      HS_EXPECT_EQ(wasm_align, 4u);
      if (host_size >= wasm_size)
        widening += host_size - wasm_size;
    }
    widest = std::max(widest, widening);
  }
  const JsonValue &budgets = catalog_member(wasm, "budgets");
  HS_EXPECT_LT(
      widest *
          static_cast<size_t>(catalog_member(budgets, "max_chain_ops").number),
      static_cast<size_t>(catalog_member(budgets, "arena_bytes").number));
}

/** @brief The default chain fits the arena and renders visible output. */
inline void test_shader_chain_default_chain_renders() {
  auto fixture = std::make_unique<ProgramFixture>();
  In::ChainProgram &program = fixture->program;
  HS_EXPECT_FALSE(program.compiled());
  if (!arm_default_chain(program, 3, ValueSet::DEFAULTS))
    return;
  HS_EXPECT_TRUE(program.compiled());
  HS_EXPECT_SIZE_OR_RETURN(program.ops(), 4);
  HS_EXPECT_STREQ(program.ops()[0].instance, "camera");
  HS_EXPECT_STREQ(program.ops()[3].instance, "colorize");
  HS_EXPECT_EQ(program.ops()[0].stable_hash,
               In::instance_hash("camera", "sphere.rotate.v2"));
  HS_EXPECT_GT(program.used_bytes(), 0u);
  HS_EXPECT_LE(program.used_bytes(), In::CHAIN_ARENA_BYTES);
  const In::FrameContext ctx = shared_resources().context();
  program.prepare(ctx);
  bool any_visible = false;
  for (const math::Vector &view : sweep_views()) {
    const Color4 color = program.evaluate(view, ctx);
    HS_EXPECT_TRUE(std::isfinite(color.alpha));
    HS_EXPECT_GE(color.alpha, 0.0f);
    if (carrier_live(color))
      any_visible = true;
  }
  HS_EXPECT_TRUE(any_visible);
  program.clear();
  HS_EXPECT_FALSE(program.compiled());
}

/** @brief Schema addresses target the fields used during rendering. */
inline void test_shader_chain_param_address_channel() {
  const auto verify_crossing_address = []<typename Model>() {
    typename Model::Params params;
    const auto before = params;
    const auto *descriptor_found = require_operator(Model::ID);
    if (!descriptor_found)
      return;
    const auto &descriptor = *descriptor_found;
    constexpr size_t FIELDS = Model::Params::FIELDS.size();
    auto *coverage = static_cast<uint8_t *>(
        descriptor.runtime.param_address(&params, FIELDS + 1));
    *coverage = static_cast<uint8_t>(In::Op::ProjectionCoverageMode::NONE);
    HS_EXPECT_EQ(params.coverage_mode, 0);
    for (const auto &field : Model::Params::FIELDS)
      HS_EXPECT_EQ(params.*field.member, before.*field.member);
  };
  verify_crossing_address.template operator()<In::Op::SampleGridV4>();
  verify_crossing_address.template operator()<In::Op::SampleTwinWaveV3>();
  verify_crossing_address.template operator()<In::Op::SampleSpiralV3>();
  verify_crossing_address.template operator()<In::Op::SampleBands>();
  auto fixture = std::make_unique<ProgramFixture>();
  In::ChainProgram &program = fixture->program;
  if (!arm_default_chain(program, 1, ValueSet::DEFAULTS))
    return;
  const In::OperatorDescriptor &sample_op = *program.ops()[2].op;
  uint8_t *block = program.param_block(2);
  auto &typed = *reinterpret_cast<In::Op::GridSampleParams *>(block);
  // Every schema index resolves inside the block.
  for (uint16_t index = 0; index < sample_op.schema_count; ++index) {
    const uint8_t *address = static_cast<const uint8_t *>(
        sample_op.runtime.param_address(block, index));
    HS_EXPECT_GE(address, block);
    HS_EXPECT_LT(address, block + sample_op.runtime.param.size);
  }
  auto *freq = static_cast<float *>(sample_op.runtime.param_address(block, 0));
  *freq = 5.5f;
  HS_EXPECT_EQ(typed.pattern_freq, 5.5f);
  constexpr size_t GRID_FIELDS = In::Op::GridSampleParams::FIELDS.size();
  auto *coverage_mode = static_cast<uint8_t *>(
      sample_op.runtime.param_address(block, GRID_FIELDS + 1));
  *coverage_mode =
      static_cast<uint8_t>(In::Op::ProjectionCoverageMode::EDGE_FADE);
  HS_EXPECT_EQ(typed.coverage_mode,
               static_cast<uint8_t>(In::Op::ProjectionCoverageMode::EDGE_FADE));
  // The write is visible to the render: identical view, different coverage.
  const In::FrameContext ctx = shared_resources().context();
  program.prepare(ctx);
  const math::Vector VIEW = math::Y_AXIS;
  const Color4 faded = program.evaluate(VIEW, ctx);
  *coverage_mode = static_cast<uint8_t>(In::Op::ProjectionCoverageMode::NONE);
  program.prepare(ctx);
  const Color4 full = program.evaluate(VIEW, ctx);
  HS_EXPECT_LT(faded.alpha, full.alpha);
  HS_EXPECT_LT(faded.alpha, 0.5f);
  program.clear();
}

/** @brief Rotation and projection match the typed stages. */
inline void test_shader_chain_parity_rotate_project() {
  for_each_value_set_program([&](In::ChainProgram &program, ValueSet set) {
    if (!arm_default_chain(program, 5, set))
      return;
    const In::FrameContext ctx = shared_resources().context();
    program.prepare(ctx);
    // The erased prepared conjugates equal the same composition recomputed
    // from the state blocks.
    const MirrorFrame mirror = mirror_from(program, ctx);
    const auto &camera_prepared =
        prepared_as<In::Op::Rotate::Prepared>(program, 0);
    const auto &project_prepared =
        prepared_as<In::Op::ProjectStereographic::Prepared>(program, 1);
    HS_EXPECT_EQ(std::memcmp(&camera_prepared.conjugate,
                             &mirror.camera_conjugate,
                             sizeof(math::Quaternion)),
                 0);
    HS_EXPECT_EQ(std::memcmp(&project_prepared.conjugate,
                             &mirror.projection_conjugate,
                             sizeof(math::Quaternion)),
                 0);
    // Op-level kernel parity of the erased camera and projection.
    using BoundRotate = PB::Stage::Rotate<MirrorCamera>::Bind<MirrorBinding>;
    using BoundProject = PB::Stage::Project<
        PB::Projection::Stereographic<MirrorProjection>>::Bind<MirrorBinding>;
    expect_op_parity<BoundRotate>(
        program, ctx, 0, mirror,
        [](const math::Vector &view) { return PB::SphereSample{view, 0.0f}; },
        sphere_identical);
    expect_op_parity<BoundProject>(
        program, ctx, 1, mirror,
        [&](const math::Vector &view) {
          return run_entry<PB::SphereSample>(program, ctx, 0,
                                             PB::SphereSample{view, 0.0f});
        },
        plane_identical);
  });
}

/** @brief Erased parameter defaults match every registered schema field. */
inline void test_shader_chain_schema_defaults_match_params() {
  for (const auto &op : In::OPERATOR_TABLE) {
    HS_CONTEXT(op.operator_id);
    auto storage = erased_block(op.runtime.param.size);
    op.runtime.construct_params(storage.data());
    const auto begin = reinterpret_cast<uintptr_t>(storage.data());
    const auto end = begin + op.runtime.param.size;
    for (uint16_t index = 0; index < op.schema_count; ++index) {
      const auto &field = op.schema[index];
      HS_CONTEXT(field.id);
      const auto *address = op.runtime.param_address(storage.data(), index);
      const auto value = reinterpret_cast<uintptr_t>(address);
      const size_t bytes = field.enum_count ? sizeof(uint8_t) : sizeof(float);
      HS_EXPECT_GE(value, begin);
      HS_EXPECT_LE(value, end);
      HS_EXPECT_LE(bytes, end - value);
      if (value < begin || value > end || bytes > end - value)
        continue;
      if (field.enum_count)
        HS_EXPECT_EQ(*static_cast<const uint8_t *>(address), field.enum_def);
      else
        HS_EXPECT_TRUE(
            float_identical(*static_cast<const float *>(address), field.def));
    }
  }
}

} // namespace hs_test::shader_chain_tests
