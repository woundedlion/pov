/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 *
 * Chain-interpreter core tests.
 */
#pragma once

#include "tests/shader_chain_fixture.h"
#include "tests/shader_chain/default_chain_mirror.h"
#include "tests/shader_chain/lifecycle.h"
#include "tests/shader_chain/program_cases.h"
#include "tests/shader_chain/lifecycle_cases.h"
#include "tests/shader_chain/sphere_ops.h"
#include "tests/shader_chain/lens_displacement.h"
#include "tests/shader_chain/tangent_cases.h"
#include "tests/shader_chain/warp_ops.h"
#include "tests/shader_chain/projection_ops.h"
#include "tests/shader_chain/field_ops.h"
#include "tests/shader_chain/sample_ops.h"
#include "tests/shader_chain/spherical_sources.h"
#include "tests/shader_chain/knotwork_geometry.h"
#include "tests/shader_chain/palette_ops.h"
#include "tests/shader_chain/effect_cases.h"
#include "tests/shader_chain/parameter_ranges.h"

namespace hs_test {
namespace shader_chain_tests {

// Admission-rule constants mirrored by scripts/shader_workbench.mjs.

static_assert(PB::Warp::CURL_VECTOR_COMPONENT_MAX == 4.0f);
static_assert(In::Op::curl_intervals(In::Op::CurlIntegrator::EULER1) == 1);
static_assert(In::Op::curl_intervals(In::Op::CurlIntegrator::MIDPOINT2) == 2);
static_assert(In::Op::curl_intervals(In::Op::CurlIntegrator::MIDPOINT4) == 4);

/** @brief Layer caches retain independent fields across color-only edits. */
inline void test_shader_chain_modulation_bake_cache() {
  static_assert(In::instance_hash("mod-56428", "color.modulate.v1") ==
                In::instance_hash("mod-207280", "color.modulate.v1"));
  using WB = ShaderChainWhiteBox;
  reset_globals();
  WB::FX effect;
  effect.init();
  WB::ensure_modulation(effect, "mod-56428");
  WB::ensure_modulation(effect, "mod-207280");
  auto &first = WB::modulation_params(effect, "mod-56428").modulation;
  auto &second = WB::modulation_params(effect, "mod-207280").modulation;
  first.mechanic.amount = .5f;
  second.mechanic.amount = .25f;
  ++second.seed;
  auto ctx = WB::frame_context(effect);
  HS_EXPECT_SIZE_OR_RETURN(ctx.modulations, 2u);
  const auto key_a = WB::modulation_clocks(effect, "mod-56428").key;
  const auto key_b = WB::modulation_clocks(effect, "mod-207280").key;
  auto &cache_a = WB::layer_resources(effect, key_a);
  auto &cache_b = WB::layer_resources(effect, key_b);
  HS_EXPECT_TRUE(&cache_a != &cache_b);
  HS_EXPECT_TRUE(ctx.modulations[0].prepared != ctx.modulations[1].prepared);
  const auto a = cache_a.modulation.bake_generation;
  const auto b = cache_b.modulation.bake_generation;
  HS_EXPECT_TRUE(cache_a.modulation.prepared.cube.active);
  HS_EXPECT_TRUE(cache_b.modulation.prepared.cube.active);
  HS_EXPECT_TRUE(cache_a.modulation.table.data() !=
                 cache_b.modulation.table.data());
  first.mechanic.amount = .75f;
  second.mechanic.kind = ColorModulation::Mechanic::OPACITY;
  WB::color_params(effect).palette_chroma = .1f;
  WB::advance_without_render(effect);
  WB::frame_context(effect);
  HS_EXPECT_EQ(cache_a.modulation.bake_generation, a);
  HS_EXPECT_EQ(cache_b.modulation.bake_generation, b);
  first.noise.scale = 3.0f;
  WB::frame_context(effect);
  HS_EXPECT_EQ(cache_a.modulation.bake_generation, a + 1);
  HS_EXPECT_EQ(cache_b.modulation.bake_generation, b);
  ++second.seed;
  WB::frame_context(effect);
  HS_EXPECT_EQ(cache_a.modulation.bake_generation, a + 1);
  HS_EXPECT_EQ(cache_b.modulation.bake_generation, b + 1);
  effect.draw_frame();
  const auto check_retained = [&] {
    const auto &previous = WB::previous_context(effect);
    HS_EXPECT_SIZE_OR_RETURN(previous.modulations, 2u);
    for (size_t index = 0; index < previous.modulations.size(); ++index) {
      const auto *retained = previous.modulations[index].prepared;
      const auto *current = ctx.modulations[index].prepared;
      HS_EXPECT_TRUE(retained && retained->cube.active);
      HS_EXPECT_TRUE(current && current->cube.active);
      if (retained && current)
        HS_EXPECT_TRUE(retained->cube.data != current->cube.data);
    }
  };
  check_retained();
  effect.advance_display();
}

/** @brief Reordering preserves layer phase, disabled clocks advance, and
 * changing sources while paused still refreshes the binding and resets phase. */
inline void test_shader_chain_modulation_clock_lifecycle() {
  using WB = ShaderChainWhiteBox;
  reset_globals();
  WB::FX effect;
  effect.init();
  WB::ensure_modulation(effect, "first");
  WB::ensure_modulation(effect, "second");
  auto &first = WB::modulation_params(effect, "first").modulation;
  auto &second = WB::modulation_params(effect, "second").modulation;
  first.source = second.source = Pattern::SourceKind::DIRECTIONAL_SINE;
  first.evaluation = second.evaluation = Pattern::Evaluation::DIRECT;
  first.sine.speed = .125f;
  second.sine.speed = .25f;
  WB::advance_without_render(effect);
  HS_EXPECT_NEAR(
      WB::modulation_clocks(effect, "first").modulation.phase.phase_turns,
      .125f, 0);
  HS_EXPECT_NEAR(
      WB::modulation_clocks(effect, "second").modulation.phase.phase_turns,
      .25f, 0);
  first.enabled = false;
  WB::advance_without_render(effect);
  HS_EXPECT_NEAR(
      WB::modulation_clocks(effect, "first").modulation.phase.phase_turns, .25f,
      0);
  HS_EXPECT_NEAR(
      WB::modulation_clocks(effect, "second").modulation.phase.phase_turns, .5f,
      0);
  const auto saved_a = WB::modulation_params(effect, "first");
  const auto saved_b = WB::modulation_params(effect, "second");
  const In::ChainEntryRequest REORDERED[] = {
      {"camera", "sphere.rotate.v2"},
      {"project", "project.stereographic.v2"},
      {"sample", "sample.grid.v4"},
      {"colorize", "colorize.generated-palette.v4"},
      {"second", "color.modulate.v1"},
      {"first", "color.modulate.v1"}};
  HS_EXPECT_EQ(effect.set_chain(REORDERED).code, In::ChainStatus::OK);
  WB::modulation_params(effect, "first") = saved_a;
  WB::modulation_params(effect, "second") = saved_b;
  WB::advance_without_render(effect);
  HS_EXPECT_NEAR(
      WB::modulation_clocks(effect, "first").modulation.phase.phase_turns,
      .375f, 0);
  HS_EXPECT_NEAR(
      WB::modulation_clocks(effect, "second").modulation.phase.phase_turns,
      .75f, 0);
  effect.setAnimationsPaused(true);
  auto &paused = WB::modulation_params(effect, "first").modulation;
  paused.source = Pattern::SourceKind::DISPLACEMENT;
  WB::frame_context(effect);
  HS_EXPECT_EQ(WB::modulation_clocks(effect, "first").modulation.source,
               Pattern::SourceKind::DISPLACEMENT);
  paused.source = Pattern::SourceKind::DIRECTIONAL_SINE;
  WB::frame_context(effect);
  HS_EXPECT_NEAR(
      WB::modulation_clocks(effect, "first").modulation.phase.phase_turns, 0.0f,
      0);
}

/** @brief Source and mechanic combinations use the selected layer's scalar. */
inline void test_shader_chain_modulation_combinations() {
  using Kind = ColorModulation::Mechanic;
  const PB::FieldSample FIELD{.413f, .6f, math::X_AXIS, 4.5f};
  const auto ctx = shared_resources().context();
  In::Op::GeneratedPaletteParams params;
  const auto palette = In::Op::prepare_generated_palette(ctx, params, {});
  for (auto source :
       {Pattern::SourceKind::NOISE, Pattern::SourceKind::DIRECTIONAL_SINE,
        Pattern::SourceKind::SPHERE_INTERFERENCE,
        Pattern::SourceKind::SPHERE_SMOOTH_GRID,
        Pattern::SourceKind::DISPLACEMENT}) {
    PB::Modulation::Prepared spatial;
    spatial.config.source = source;
    spatial.evaluate = +[](const PB::Modulation::Prepared &,
                           const Pattern::SphereDirection &) { return .5f; };
    for (auto mechanic :
         {Kind::HUE_ROTATION, Kind::POSITIVE_LIGHTNESS_LIFT, Kind::OPACITY}) {
      HS_CONTEXT("source / mechanic", int(source), int(mechanic));
      PB::Color::ModulationState layer;
      layer.current = &spatial;
      layer.source = source;
      layer.mechanic = {mechanic, .4f};
      layer.enabled = true;
      auto input = PB::Color::apply_generated_palette(FIELD, palette);
      Color4 expected = input.color;
      const float scalar =
          source == Pattern::SourceKind::DISPLACEMENT ? 4.5f : .5f;
      if (mechanic == Kind::HUE_ROTATION)
        expected.color = sample_hue_rotation_lut(
            palette.hue_rotation, FIELD.value, math::wrap_t(.4f * scalar));
      else
        expected = ColorModulation::apply(expected, scalar, layer.mechanic);
      const auto actual =
          PB::Color::finish(PB::Color::apply_modulation(input, layer));
      HS_EXPECT_TRUE(color4_identical(actual, expected));
      layer.enabled = false;
      HS_EXPECT_TRUE(color4_identical(
          PB::Color::finish(PB::Color::apply_modulation(input, layer)),
          input.color));
      layer.enabled = true;
      layer.mechanic.amount = 0;
      HS_EXPECT_TRUE(color4_identical(
          PB::Color::finish(PB::Color::apply_modulation(input, layer)),
          input.color));
    }
  }
}

/** @brief Temporal columns finish one blend of deferred color endpoints. */
inline void test_shader_chain_modulation_temporal_endpoints() {
  auto blocks = std::make_unique<TemporalBlocks>();
  auto fixture = std::make_unique<ProgramFixture>();
  auto &program = fixture->program;
  program.bind_temporal_storage(blocks->history, blocks->column);
  const In::ChainEntryRequest CHAIN[] = {
      {"camera", "sphere.rotate.v2"},
      {"project", "project.stereographic.v2"},
      {"sample", "sample.grid.v4"},
      {"colorize", "colorize.generated-palette.v4"},
      {"lift", "color.modulate.v1"},
      {"hue", "color.modulate.v1"}};
  if (!expect_compiled(program.compile(CHAIN)))
    return;
  auto &lift = param_as<In::Op::ModulationParams>(program, 4).modulation;
  auto &hue = param_as<In::Op::ModulationParams>(program, 5).modulation;
  lift.evaluation = hue.evaluation = Pattern::Evaluation::DIRECT;
  lift.mechanic = {ColorModulation::Mechanic::POSITIVE_LIGHTNESS_LIFT, .6f};
  hue.mechanic = {ColorModulation::Mechanic::HUE_ROTATION, .2f};
  std::array<PB::Modulation::Prepared, 2> previous, current;
  std::array<PB::Modulation::Endpoint, 2> old_endpoints, new_endpoints;
  for (size_t index = 0; index < 2; ++index) {
    auto &old = previous[index];
    old.config = index == 0 ? lift : hue;
    old.state.phase.phase_turns = .25f;
    old.evaluate = +[](const PB::Modulation::Prepared &p,
                       const Pattern::SphereDirection &) {
      return 2 * p.state.phase.phase_turns - 1;
    };
    current[index] = old;
    current[index].state.phase.phase_turns = .75f;
    const auto key =
        state_as<In::Op::ModulationClockState>(program, index + 4).key;
    old_endpoints[index] = {key, &old};
    new_endpoints[index] = {key, &current[index]};
  }
  auto old_ctx = shared_resources().context();
  old_ctx.modulations = old_endpoints;
  old_ctx.hue_rotation_lut = nullptr;
  old_ctx.palettes[0] = old_ctx.palettes[1];
  auto ctx = shared_resources().context();
  ctx.modulations = new_endpoints;
  ctx.hue_rotation_lut = nullptr;
  program.prepare(old_ctx);
  program.capture_history();
  for (float fraction : {0.0f, .375f, 1.0f}) {
    program.prepare_column(ctx, old_ctx, fraction);
    const auto view = math::Vector(.3f, .7f, .2f).normalized();
    const auto field = run_entry<PB::FieldSample>(
        program, ctx, 2, projected_input(program, ctx, view));
    const auto base_value =
        old_ctx.palettes[0]
            ->get(field.value)
            .lerp(ctx.palettes[0]->get(field.value), fraction);
    HueRotateBase base = make_hue_rotate_base(base_value);
    base.lab.L += (1.0f - base.lab.L) * (.3f * fraction);
    auto expected =
        hue_rotate_lut_gamut(base, math::wrap_t(-.1f + .2f * fraction));
    expected.alpha *= field.coverage;
    const auto actual = program.evaluate_column(view, ctx, old_ctx, fraction);
    HS_EXPECT_NEAR(actual.color.r, expected.color.r, 1.0f);
    HS_EXPECT_NEAR(actual.color.g, expected.color.g, 1.0f);
    HS_EXPECT_NEAR(actual.color.b, expected.color.b, 1.0f);
    HS_EXPECT_NEAR(actual.alpha, expected.alpha, 1e-6f);
  }
}

/** @brief Authored source changes blend each layer's resolved mechanic. */
inline void test_shader_chain_modulation_preset_morph() {
  using WB = ShaderChainWhiteBox;
  using Op = In::Op::ModulateColorV1;
  reset_globals();
  WB::FX effect;
  effect.init();
  WB::ensure_modulation(effect);
  const ShaderChainParameterWrite noise[] = {
      {"modulation.modulation-source", 0},
      {"modulation.modulation-amount", .7f},
      {"modulation.modulation-evaluation", 0},
      {"modulation.pattern-speed", .0005f}};
  const ShaderChainParameterWrite path[] = {
      {"modulation.modulation-source", 4},
      {"modulation.modulation-amount", .2f},
      {"modulation.modulation-evaluation", 0}};
  const std::span<const ShaderChainParameterWrite> a = noise, b = path;
  PB::ColorSample input{};
  input.field = {.3f, 1.0f, math::X_AXIS, 4.7f};
  input.color.alpha = .8f;
  for (bool reverse : {false, true}) {
    auto &live = WB::modulation_params(effect);
    for (auto kind : {ColorModulation::Mechanic::HUE_ROTATION,
                      ColorModulation::Mechanic::POSITIVE_LIGHTNESS_LIFT,
                      ColorModulation::Mechanic::OPACITY}) {
      live.modulation.mechanic.kind = kind;
      for (float mix : {0.0f, .25f, .5f, .75f, 1.0f}) {
        const ShaderChainColorMorphWrite morph{"modulation", reverse ? b : a,
                                               reverse ? a : b, mix, false};
        HS_EXPECT_EQ(effect.update_parameters(reverse ? b : a, true, nullptr,
                                              std::span(&morph, 1)),
                     ParamSetResult::APPLIED);
        WB::advance_without_render(effect);
        const auto ctx = WB::frame_context(effect);
        const auto &clock = WB::modulation_clocks(effect);
        HS_EXPECT_EQ(clock.modulation.source, Pattern::SourceKind::NOISE);
        const auto *spatial =
            PB::Modulation::find_endpoint(ctx.modulations, clock.key);
        HS_EXPECT_TRUE(spatial != nullptr);
        if (!spatial)
          return;
        const float value = PB::Modulation::sample(
            *spatial, Pattern::SphereDirection::admit(input.field.sphere));
        auto noise_sample = input, path_sample = input;
        PB::Color::apply_mechanic_scalar(noise_sample, value, {kind, .7f});
        PB::Color::apply_mechanic_scalar(path_sample, input.field.path_length,
                                         {kind, .2f});
        auto expected =
            PB::blend_color_samples(reverse ? path_sample : noise_sample,
                                    reverse ? noise_sample : path_sample, mix);
        if (kind == ColorModulation::Mechanic::HUE_ROTATION) {
          const float noise_turns = .7f * value;
          const float path_turns = .2f * input.field.path_length;
          expected.pending_hue =
              math::wrap_t(hs::lerp(reverse ? path_turns : noise_turns,
                                    reverse ? noise_turns : path_turns, mix));
        }
        const auto sample =
            Op::run(input, ctx, live, Op::prepare(ctx, live, clock));
        HS_EXPECT_NEAR(sample.pending_hue, expected.pending_hue, 1e-6f);
        HS_EXPECT_NEAR(sample.pending_lift, expected.pending_lift, 1e-6f);
        HS_EXPECT_NEAR(sample.color.alpha, expected.color.alpha, 1e-6f);
      }
    }
  }
  const ShaderChainColorMorphWrite quarter{"modulation", b, a, .25f, false};
  HS_EXPECT_EQ(
      effect.update_parameters(b, true, nullptr, std::span(&quarter, 1)),
      ParamSetResult::APPLIED);
  effect.draw_frame();
  effect.advance_display();
  const auto previous = WB::previous_context(effect);
  const auto &before = WB::modulation_clocks(effect).modulation;
  const float old_phase = before.phase.phase_turns;
  const ShaderChainColorMorphWrite halfway{"modulation", b, a, .5f, false};
  HS_EXPECT_EQ(
      effect.update_parameters(b, true, nullptr, std::span(&halfway, 1)),
      ParamSetResult::APPLIED);
  WB::advance_without_render(effect);
  const auto current = WB::frame_context(effect);
  HS_EXPECT_EQ(previous.modulation_morphs.size(), 1u);
  HS_EXPECT_EQ(current.modulation_morphs.size(), 1u);
  if (!previous.modulation_morphs.empty())
    HS_EXPECT_NEAR(previous.modulation_morphs.front().mix, .25f, 0);
  if (!current.modulation_morphs.empty())
    HS_EXPECT_NEAR(current.modulation_morphs.front().mix, .5f, 0);
  HS_EXPECT_NEAR(WB::modulation_clocks(effect).modulation.phase.phase_turns,
                 math::wrap_t(old_phase + .0005f), 1e-6f);
  ShaderChainColorMorphWrite bad{"modulation", b, a, 1.1f, false};
  HS_EXPECT_EQ(effect.update_parameters({}, true, nullptr, std::span(&bad, 1)),
               ParamSetResult::INADMISSIBLE);
  HS_EXPECT_EQ(WB::frame_context(effect).modulation_morphs.size(), 1u);
  HS_EXPECT_EQ(effect.update_parameters(b), ParamSetResult::APPLIED);
  HS_EXPECT_TRUE(WB::frame_context(effect).modulation_morphs.empty());
  HS_EXPECT_EQ(WB::modulation_clocks(effect).modulation.source,
               Pattern::SourceKind::DISPLACEMENT);

  const ShaderChainParameterWrite sine[] = {
      {"modulation.modulation-source",
       static_cast<float>(Pattern::SourceKind::DIRECTIONAL_SINE)},
      {"modulation.modulation-evaluation", 0},
      {"modulation.modulation-amount", .7f},
      {"modulation.sine-axis-x", 1.0f},
      {"modulation.sine-frequency", .25f}};
  for (bool reverse : {false, true}) {
    const float mix = .25f;
    const std::span<const ShaderChainParameterWrite> spatial = sine;
    const ShaderChainColorMorphWrite morph{"modulation", reverse ? b : spatial,
                                           reverse ? spatial : b, mix, false};
    HS_EXPECT_EQ(
        effect.update_parameters(b, true, nullptr, std::span(&morph, 1)),
        ParamSetResult::APPLIED);
    WB::advance_without_render(effect);
    const auto ctx = WB::frame_context(effect);
    const auto &clock = WB::modulation_clocks(effect);
    HS_EXPECT_EQ(clock.modulation.source,
                 Pattern::SourceKind::DIRECTIONAL_SINE);
    auto &live = WB::modulation_params(effect);
    const auto prepared = Op::prepare(ctx, live, clock);
    HS_EXPECT_TRUE(prepared.current != nullptr);
    if (!prepared.current)
      return;
    const float scalar = PB::Modulation::sample(
        *prepared.current, Pattern::SphereDirection::admit(input.field.sphere));
    auto spatial_color = input, path_color = input;
    PB::Color::apply_mechanic_scalar(spatial_color, scalar,
                                     {live.modulation.mechanic.kind, .7f});
    PB::Color::apply_mechanic_scalar(path_color, input.field.path_length,
                                     {live.modulation.mechanic.kind, .2f});
    const auto expected =
        PB::blend_color_samples(reverse ? path_color : spatial_color,
                                reverse ? spatial_color : path_color, mix);
    const auto sample = Op::run(input, ctx, live, prepared);
    HS_EXPECT_NEAR(sample.color.alpha, expected.color.alpha, 1e-6f);
  }
}

/** @brief Each modulation resolves its own endpoint regardless of view order. */
inline void test_shader_chain_modulation_endpoint_identity() {
  auto fixture = std::make_unique<ProgramFixture>();
  auto &program = fixture->program;
  const In::ChainEntryRequest CHAIN[] = {
      {"camera", "sphere.rotate.v2"},
      {"project", "project.stereographic.v2"},
      {"sample", "sample.grid.v4"},
      {"colorize", "colorize.generated-palette.v4"},
      {"first", "color.modulate.v1"},
      {"second", "color.modulate.v1"}};
  if (!expect_compiled(program.compile(CHAIN)))
    return;
  std::array<PB::Modulation::Prepared, 2> prepared;
  std::array<PB::Modulation::Endpoint, 2> endpoints;
  for (size_t index = 0; index < 2; ++index) {
    auto &config =
        param_as<In::Op::ModulationParams>(program, index + 4).modulation;
    config.source = Pattern::SourceKind::DIRECTIONAL_SINE;
    config.evaluation = Pattern::Evaluation::DIRECT;
    config.mechanic = {ColorModulation::Mechanic::OPACITY,
                       index == 0 ? 1.0f : 0.5f};
    prepared[index].config = config;
    prepared[index].state.phase.phase_turns = index == 0 ? -.5f : .5f;
    prepared[index].evaluate = +[](const PB::Modulation::Prepared &source,
                                   const Pattern::SphereDirection &) {
      return source.state.phase.phase_turns;
    };
    const auto key =
        state_as<In::Op::ModulationClockState>(program, index + 4).key;
    endpoints[1 - index] = {key, &prepared[index]};
  }
  auto context = shared_resources().context();
  context.modulations = endpoints;
  program.prepare(context);
  const auto view = math::Vector(.3f, .7f, .2f).normalized();
  const auto field = run_entry<PB::FieldSample>(
      program, context, 2, projected_input(program, context, view));
  const float expected = field.coverage * .25f * .875f;
  HS_EXPECT_GT(expected, 0.0f);
  HS_EXPECT_NEAR(program.evaluate(view, context).alpha, expected, 1e-7f);
}

// The wire spellings are the JS contract.
inline const char *expected_chain_status_name(In::ChainStatus status) {
  switch (status) {
  case In::ChainStatus::OK:
    return "OK";
  case In::ChainStatus::NOT_CHAIN_EFFECT:
    return "NOT_CHAIN_EFFECT";
  case In::ChainStatus::MALFORMED_PAYLOAD:
    return "MALFORMED_PAYLOAD";
  case In::ChainStatus::EMPTY:
    return "EMPTY";
  case In::ChainStatus::TOO_LONG:
    return "TOO_LONG";
  case In::ChainStatus::UNKNOWN_OPERATOR:
    return "UNKNOWN_OPERATOR";
  case In::ChainStatus::DUPLICATE_INSTANCE:
    return "DUPLICATE_INSTANCE";
  case In::ChainStatus::MALFORMED_INSTANCE:
    return "MALFORMED_INSTANCE";
  case In::ChainStatus::ENTRY_FAMILY:
    return "ENTRY_FAMILY";
  case In::ChainStatus::EXIT_FAMILY:
    return "EXIT_FAMILY";
  case In::ChainStatus::CARRIER_MISMATCH:
    return "CARRIER_MISMATCH";
  case In::ChainStatus::FRAGMENT_MISMATCH:
    return "FRAGMENT_MISMATCH";
  case In::ChainStatus::ARENA_OVERFLOW:
    return "ARENA_OVERFLOW";
  case In::ChainStatus::PARAM_OVERFLOW:
    return "PARAM_OVERFLOW";
  case In::ChainStatus::MIGRATE_FAILED:
    return "MIGRATE_FAILED";
  }
  return nullptr;
}

/** @brief Every status byte maps to the pinned label or UNKNOWN. */
inline void test_shader_chain_status_names() {
  for (unsigned raw = 0; raw <= UINT8_MAX; ++raw) {
    const auto status = static_cast<In::ChainStatus>(raw);
    const char *const expected = expected_chain_status_name(status);
    HS_EXPECT_STREQ(In::chain_status_name(status),
                    expected ? expected : "UNKNOWN");
  }
}

/** @brief Existing modulation lookups preserve bound parameter addresses. */
inline void test_shader_chain_modulation_accessor_keeps_parameters() {
  using WB = ShaderChainWhiteBox;
  reset_globals();
  WB::FX effect;
  effect.init();
  WB::ensure_modulation(effect, "first");
  WB::ensure_modulation(effect, "second");
  auto *first = &WB::modulation_params(effect, "first");
  auto *second = &WB::modulation_params(effect, "second");
  const size_t count = WB::program(effect).ops().size();
  first->modulation.mechanic.amount = 0.37f;
  second->modulation.mechanic.amount = 0.61f;
  WB::ensure_modulation(effect, "first");
  HS_EXPECT_EQ(WB::program(effect).ops().size(), count);
  HS_EXPECT_TRUE(&WB::modulation_params(effect, "first") == first);
  HS_EXPECT_TRUE(&WB::modulation_params(effect, "second") == second);
  HS_EXPECT_EQ(first->modulation.mechanic.amount, 0.37f);
  HS_EXPECT_EQ(second->modulation.mechanic.amount, 0.61f);
}

/** @brief Restoring the chain snapshot reproduces subsequent rendered frames. */
inline void test_shader_chain_snapshot_roundtrip() {
  using WB = ShaderChainWhiteBox;
  ChainSnapshot saved;
  std::array<std::array<Pixel, 96 * 20>, 5> frames;
  reset_globals();
  {
    WB::FX effect;
    effect.init();
    const In::ChainEntryRequest TOPOLOGY[] = {
        {"camera", "sphere.rotate.v2"},
        {"project", "project.stereographic.v2"},
        {"noise", "warp.vector-noise.v2"},
        {"outer", "warp.affine.v4"},
        {"sample", "sample.grid.v4"},
        {"colorize", "colorize.generated-palette.v4"},
        {"modulation", "color.modulate.v1"}};
    if (!expect_compiled(effect.set_chain(TOPOLOGY)))
      return;
    auto &program = WB::program(effect);
    param_as<In::Op::RotateChainParams>(program, 0).wander = 0.8f;
    param_as<In::Op::RotateChainParams>(program, 0).spin_speed = 0.001f;
    param_as<In::Op::GridSampleParams>(program, 4).speed = 0.02f;
    auto &layer = WB::modulation_params(effect).modulation;
    auto &color = WB::color_params(effect);
    layer.mechanic.amount = 0.7f;
    layer.noise.scale = 1.7f;
    color.palette_chroma = 0.43f;
    color.phase_oscillation_speed = 0.004f;
    layer.noise.speed = -0.0007f;
    // Advance to a fade whose display bake is still pending, past the first
    // generated palettes.
    const auto mid_fade = [&] {
      const auto bank = WB::palette_bank(effect);
      return bank.cycles[0].next_sequence > 2 && bank.cycles[1].display_dirty;
    };
    for (int frame = 0; frame < 100000 && !mid_fade(); ++frame)
      WB::advance_without_render(effect);
    HS_EXPECT_TRUE(mid_fade());
    effect.setAnimationsPaused(true);
    saved = effect.snapshot();
    HS_EXPECT_TRUE(GeneratedPaletteBank::valid_snapshot(*saved.palette_bank));
    auto clocks = *saved.palette_bank;
    clocks.cycles[1].display_dirty = !clocks.cycles[0].display_dirty;
    HS_EXPECT_TRUE(GeneratedPaletteBank::valid_snapshot(clocks));
    clocks.cycles[1].frame =
        clocks.cycles[0].frame == 0 ? 1 : clocks.cycles[0].frame - 1;
    HS_EXPECT_FALSE(GeneratedPaletteBank::valid_snapshot(clocks));
    for (size_t index = 0; index < program.ops().size(); ++index) {
      const auto &op = program.ops()[index];
      auto storage = erased_block(op.op->runtime.state.size);
      op.op->runtime.init(storage.data(),
                          {op.instance, op.op->operator_id, op.stable_hash});
      const auto captured =
          op.op->runtime.capture_state(program.state_block(index));
      HS_EXPECT_TRUE(op.op->runtime.restore_state(storage.data(), captured));
      op.op->runtime.destroy(storage.data());
    }
    HS_EXPECT_TRUE(saved.palette_bank->cycles[0].next_sequence > 2);
    HS_EXPECT_TRUE(saved.palette_bank->cycles[1].display_dirty);
    for (size_t frame = 0; frame < frames.size(); ++frame) {
      effect.draw_frame();
      effect.advance_display();
      int lit = 0;
      for (int y = 0; y < 20; ++y)
        for (int x = 0; x < 96; ++x) {
          const auto pixel = effect.get_pixel(x, y);
          frames[frame][y * 96 + x] = pixel;
          lit += pixel.r != 0 || pixel.g != 0 || pixel.b != 0;
        }
      HS_EXPECT_GT(lit, 200);
    }
  }
  reset_globals();
  {
    WB::FX effect;
    effect.init();
    HS_EXPECT_EQ(effect.restore_snapshot(saved),
                 ChainSnapshotRestoreResult::APPLIED);
    HS_EXPECT_TRUE(effect.animations_paused());
    for (size_t frame = 0; frame < frames.size(); ++frame) {
      effect.draw_frame();
      effect.advance_display();
      for (int y = 0; y < 20; ++y)
        for (int x = 0; x < 96; ++x) {
          const auto expected = frames[frame][y * 96 + x];
          const auto actual = effect.get_pixel(x, y);
          HS_EXPECT_EQ(actual.r, expected.r);
          HS_EXPECT_EQ(actual.g, expected.g);
          HS_EXPECT_EQ(actual.b, expected.b);
        }
    }
  }
}

/** @brief
 * Each refused restore preserves parameters, palette clock, walk state and
 * schema generation.
 */
inline void test_shader_chain_snapshot_refusals() {
  using WB = ShaderChainWhiteBox;
  reset_globals();
  WB::FX effect;
  effect.init();
  WB::ensure_modulation(effect);
  const auto live = effect.snapshot();
  // Candidates derive from a state that differs from the live one in every
  // section, so any section committed before a refusal is observable.
  param_as<In::Op::RotateChainParams>(WB::program(effect), 0).wander = 0.6f;
  WB::modulation_params(effect).modulation.mechanic.amount = .75f;
  WB::modulation_params(effect).modulation.noise.scale = 2.0f;
  for (int frame = 0; frame < 64; ++frame)
    WB::advance_without_render(effect);
  const auto saved = effect.snapshot();
  HS_EXPECT_SIZE_OR_RETURN(saved.modulation, 1u);
  HS_EXPECT_SIZE_OR_RETURN(live.modulation, 1u);
  HS_EXPECT_TRUE(!saved.parameters.empty() && !live.parameters.empty());
  HS_EXPECT_TRUE(!saved.chain.empty());
  HS_EXPECT_TRUE(saved.palette_bank && live.palette_bank);
  HS_EXPECT_TRUE(saved.runtime && !saved.runtime->empty());
  if (saved.parameters.empty() || live.parameters.empty() ||
      saved.chain.empty() || !saved.palette_bank || !live.palette_bank ||
      !saved.runtime || saved.runtime->empty())
    return;
  const bool has_walk = std::holds_alternative<In::SpatialWalkSnapshot>(
      saved.runtime->front().state);
  HS_EXPECT_TRUE(has_walk);
  if (!has_walk)
    return;
  HS_EXPECT_EQ(effect.restore_snapshot(live),
               ChainSnapshotRestoreResult::APPLIED);
  const auto walk_time = [](const ChainSnapshot &snapshot) {
    if (!snapshot.runtime || snapshot.runtime->empty())
      return std::numeric_limits<float>::quiet_NaN();
    const auto *walk =
        std::get_if<In::SpatialWalkSnapshot>(&(*snapshot.runtime)[0].state);
    return walk ? walk->walk_time : std::numeric_limits<float>::quiet_NaN();
  };
  HS_EXPECT_FALSE(
      float_identical(saved.parameters[0].value, live.parameters[0].value));
  HS_EXPECT_NE(saved.palette_bank->cycles[0].frame,
               live.palette_bank->cycles[0].frame);
  HS_EXPECT_FALSE(float_identical(walk_time(saved), walk_time(live)));
  auto companion = saved;
  companion.modulation[0].recipe.mechanic.amount = 3.0f;
  HS_EXPECT_EQ(effect.restore_snapshot(companion),
               ChainSnapshotRestoreResult::APPLIED);
  const auto restored = effect.snapshot();
  HS_EXPECT_SIZE_OR_RETURN(restored.modulation, 1u);
  HS_EXPECT_EQ(restored.modulation[0].recipe.mechanic.amount, 3.0f);
  HS_EXPECT_EQ(effect.restore_snapshot(live),
               ChainSnapshotRestoreResult::APPLIED);
  const auto same_modulation = [](const ChainSnapshot &a,
                                  const ChainSnapshot &b) {
    HS_EXPECT_SIZE_OR_RETURN(a.modulation, b.modulation.size());
    for (size_t index = 0; index < a.modulation.size(); ++index) {
      HS_EXPECT_EQ(a.modulation[index].instance, b.modulation[index].instance);
      In::Op::ModulationParams left, right;
      left.modulation = a.modulation[index].recipe;
      right.modulation = b.modulation[index].recipe;
      HS_EXPECT_EQ(left.modulation.seed, right.modulation.seed);
      HS_EXPECT_EQ(left.modulation.version, right.modulation.version);
      for (size_t field = 0; field < left.EXTRA_SCHEMA.size(); ++field) {
        if (left.EXTRA_SCHEMA[field].enum_count)
          HS_EXPECT_EQ(
              *static_cast<const uint8_t *>(left.extra_address(field)),
              *static_cast<const uint8_t *>(right.extra_address(field)));
        else
          HS_EXPECT_TRUE(float_identical(
              *static_cast<const float *>(left.extra_address(field)),
              *static_cast<const float *>(right.extra_address(field))));
      }
    }
  };
  const auto generation = effect.getParameterSchemaGeneration();
  const auto refused = [&](const char *label, const ChainSnapshot &candidate,
                           ChainSnapshotRestoreResult expected) {
    HS_CONTEXT(label);
    HS_EXPECT_EQ(effect.restore_snapshot(candidate), expected);
    HS_EXPECT_EQ(effect.getParameterSchemaGeneration(), generation);
    const auto after = effect.snapshot();
    same_modulation(after, live);
    HS_EXPECT_SIZE_OR_RETURN(after.parameters, live.parameters.size());
    for (size_t index = 0; index < live.parameters.size(); ++index) {
      HS_EXPECT_TRUE(after.parameters[index].name ==
                     live.parameters[index].name);
      HS_EXPECT_TRUE(float_identical(after.parameters[index].value,
                                     live.parameters[index].value));
    }
    HS_EXPECT_TRUE(after.palette_bank.has_value());
    if (after.palette_bank)
      HS_EXPECT_EQ(after.palette_bank->cycles[0].frame,
                   live.palette_bank->cycles[0].frame);
    HS_EXPECT_TRUE(float_identical(walk_time(after), walk_time(live)));
  };
  HS_EXPECT_NE(saved.modulation[0].recipe.mechanic.amount,
               live.modulation[0].recipe.mechanic.amount);
  auto candidate = saved;
  candidate.modulation[0].recipe.mechanic.amount = 10.0f;
  refused("modulation amount", candidate,
          ChainSnapshotRestoreResult::INVALID_VALUE);
  candidate = saved;
  candidate.modulation[0].recipe.noise.speed = 100.0f;
  refused("modulation noise speed", candidate,
          ChainSnapshotRestoreResult::INVALID_VALUE);
  candidate = saved;
  candidate.modulation[0].recipe.sine.offset = 1000.0f;
  refused("modulation sine offset", candidate,
          ChainSnapshotRestoreResult::INVALID_VALUE);
  candidate = saved;
  candidate.modulation[0].recipe.sine.axis.x = 100.0f;
  refused("modulation sine axis", candidate,
          ChainSnapshotRestoreResult::INVALID_VALUE);
  candidate = saved;
  candidate.modulation[0].recipe.noise.variant =
      static_cast<Pattern::NoiseVariant>(7);
  refused("modulation noise variant", candidate,
          ChainSnapshotRestoreResult::INVALID_VALUE);
  candidate = saved;
  candidate.parameters.push_back(
      {saved.modulation[0].instance + ".modulation-amount", .75f});
  refused("duplicate modulation amount", candidate,
          ChainSnapshotRestoreResult::INVALID_VALUE);
  candidate = saved;
  candidate.modulation.push_back({"unknown", saved.modulation[0].recipe});
  refused("unknown modulation instance", candidate,
          ChainSnapshotRestoreResult::INVALID_VALUE);
  candidate = saved;
  candidate.modulation.push_back(saved.modulation[0]);
  refused("duplicate modulation instance", candidate,
          ChainSnapshotRestoreResult::INVALID_VALUE);
  candidate = saved;
  candidate.modulation.clear();
  refused("missing modulation", candidate,
          ChainSnapshotRestoreResult::INVALID_VALUE);
  candidate = saved;
  candidate.schema_version = 1;
  refused("schema version", candidate,
          ChainSnapshotRestoreResult::UNSUPPORTED_VERSION);
  candidate = saved;
  candidate.parameters[0].value = std::numeric_limits<float>::quiet_NaN();
  refused("non-finite parameter", candidate,
          ChainSnapshotRestoreResult::INVALID_VALUE);
  candidate = saved;
  candidate.parameters.push_back(candidate.parameters[0]);
  refused("duplicate parameter", candidate,
          ChainSnapshotRestoreResult::INVALID_VALUE);
  candidate = saved;
  candidate.chain[0].operator_id = "invalid";
  refused("unknown operator", candidate,
          ChainSnapshotRestoreResult::INVALID_CHAIN);
  candidate = saved;
  candidate.runtime->pop_back();
  refused("missing runtime state", candidate,
          ChainSnapshotRestoreResult::INVALID_VALUE);
  candidate = saved;
  std::get<In::SpatialWalkSnapshot>((*candidate.runtime)[0].state).wander =
      math::Quaternion(0, 0, 0, 0);
  refused("zero wander quaternion", candidate,
          ChainSnapshotRestoreResult::INVALID_VALUE);
  candidate = saved;
  for (auto &cycle : candidate.palette_bank->cycles)
    cycle.frame = GeneratedPaletteBank::FADE_FRAMES;
  refused("palette frame", candidate,
          ChainSnapshotRestoreResult::INVALID_VALUE);
  for (float bad : {-0.1f, 1.0f, std::numeric_limits<float>::quiet_NaN()}) {
    candidate = saved;
    for (auto &cycle : candidate.palette_bank->cycles)
      cycle.sub_frame = bad;
    refused("palette sub-frame", candidate,
            ChainSnapshotRestoreResult::INVALID_VALUE);
  }
  candidate = saved;
  candidate.chain.clear();
  refused("empty chain", candidate, ChainSnapshotRestoreResult::INVALID_LENGTH);
  candidate = saved;
  candidate.chain.resize(In::MAX_CHAIN_OPS + 1, saved.chain[0]);
  refused("too many stages", candidate,
          ChainSnapshotRestoreResult::INVALID_LENGTH);
  candidate = saved;
  candidate.parameters.resize(In::MAX_CHAIN_PARAMS + 1, saved.parameters[0]);
  refused("too many parameters", candidate,
          ChainSnapshotRestoreResult::INVALID_LENGTH);
  candidate = saved;
  candidate.runtime->resize(In::MAX_CHAIN_OPS + 1, (*saved.runtime)[0]);
  refused("too many runtime entries", candidate,
          ChainSnapshotRestoreResult::INVALID_LENGTH);
  candidate = saved;
  candidate.parameters.push_back({"camera.nope", 0.0f});
  refused("unknown parameter", candidate,
          ChainSnapshotRestoreResult::INVALID_VALUE);
  candidate = saved;
  candidate.parameters.clear();
  candidate.parameters.push_back({"camera.wander", 2.0f});
  refused("wander parameter", candidate,
          ChainSnapshotRestoreResult::INVALID_VALUE);
  for (float value : {5.0f, 0.5f}) {
    candidate = saved;
    candidate.parameters.clear();
    candidate.parameters.push_back({"sample.coverage-mode", value});
    refused("coverage enum range or fraction", candidate,
            ChainSnapshotRestoreResult::INVALID_VALUE);
  }
  candidate = saved;
  candidate.chain.insert(candidate.chain.begin() + 1,
                         {"lens", In::Op::LensMobius::ID});
  candidate.runtime.reset();
  candidate.parameters.clear();
  candidate.parameters.push_back({"lens.spin-x", 7.0f});
  candidate.parameters.push_back({"lens.push-x", 0.0f});
  refused("Mobius spin", candidate, ChainSnapshotRestoreResult::INVALID_VALUE);
  candidate = saved;
  candidate.chain[1].operator_id = In::Op::ProjectFoldedSinusoidal::ID;
  candidate.runtime.reset();
  candidate.parameters.clear();
  candidate.parameters.push_back({"sample.coverage-mode", 3.0f});
  refused("coverage mode for folded projection", candidate,
          ChainSnapshotRestoreResult::INVALID_VALUE);
  candidate = saved;
  candidate.runtime->push_back((*candidate.runtime)[0]);
  refused("duplicate runtime entry", candidate,
          ChainSnapshotRestoreResult::INVALID_VALUE);
  candidate = saved;
  candidate.runtime->push_back({"unknown", (*candidate.runtime)[0].state});
  refused("unknown runtime instance", candidate,
          ChainSnapshotRestoreResult::INVALID_VALUE);
  candidate = saved;
  (*candidate.runtime)[0].state = In::SourceClockSnapshot{};
  refused("runtime state type", candidate,
          ChainSnapshotRestoreResult::INVALID_VALUE);
  candidate = saved;
  std::get<In::SpatialWalkSnapshot>((*candidate.runtime)[0].state).direction =
      std::get<In::SpatialWalkSnapshot>((*candidate.runtime)[0].state).position;
  refused("parallel wander direction", candidate,
          ChainSnapshotRestoreResult::INVALID_VALUE);
  candidate = saved;
  std::get<In::SpatialWalkSnapshot>((*candidate.runtime)[0].state).spin_phase =
      7.0f;
  refused("wander spin phase", candidate,
          ChainSnapshotRestoreResult::INVALID_VALUE);
  candidate = saved;
  for (auto &runtime : *candidate.runtime)
    if (auto *clock = std::get_if<In::SourceClockSnapshot>(&runtime.state))
      clock->angle = 7.0f;
  refused("source clock angle", candidate,
          ChainSnapshotRestoreResult::INVALID_VALUE);
  candidate = saved;
  for (auto &runtime : *candidate.runtime)
    if (auto *clock = std::get_if<In::ModulationClockSnapshot>(&runtime.state))
      clock->modulation.phase.phase_turns = 1.0f;
  refused("modulation clock phase", candidate,
          ChainSnapshotRestoreResult::INVALID_VALUE);
  In::Op::NoisePhaseState noise_state;
  HS_EXPECT_FALSE(In::RuntimeStateCodec<In::Op::NoisePhaseState>::restore(
      noise_state, In::NoiseClockSnapshot{1.0f, 1337}));
  In::Op::WarpPhaseState warp_state;
  HS_EXPECT_FALSE(In::RuntimeStateCodec<In::Op::WarpPhaseState>::restore(
      warp_state, In::PhaseClockSnapshot{1.0f}));
  for (const auto &value : {In::SourceClockSnapshot{0.25f, 1.0f, 0.0f},
                            In::SourceClockSnapshot{0.25f, 0.0f, 1.0f},
                            In::SourceClockSnapshot{7.0f}}) {
    In::Op::FieldPhaseState field_state{0.5f};
    HS_EXPECT_FALSE(In::RuntimeStateCodec<In::Op::FieldPhaseState>::restore(
        field_state, value));
    HS_EXPECT_EQ(field_state.phase, 0.5f);
  }
  In::Op::RipplePhaseState ripple_state;
  HS_EXPECT_FALSE(In::RuntimeStateCodec<In::Op::RipplePhaseState>::restore(
      ripple_state, In::RippleClockSnapshot{-1.0f}));
  HS_EXPECT_FALSE(In::RuntimeStateCodec<In::Op::RipplePhaseState>::restore(
      ripple_state,
      In::RippleClockSnapshot{std::numeric_limits<double>::quiet_NaN()}));
  In::RippleClockSnapshot valid_ripple{1.0 - 0x1p-25, 23, 5, 17};
  valid_ripple.waves[0] = {12.0f, 3};
  HS_EXPECT_TRUE(In::RuntimeStateCodec<In::Op::RipplePhaseState>::restore(
      ripple_state, valid_ripple));
  for (const float age :
       {std::numeric_limits<float>::quiet_NaN(), -50.0f, 1001.0f}) {
    auto invalid_ripple = valid_ripple;
    invalid_ripple.waves[0].age = age;
    HS_EXPECT_FALSE(In::RuntimeStateCodec<In::Op::RipplePhaseState>::restore(
        ripple_state, invalid_ripple));
    HS_EXPECT_EQ(ripple_state.phase, valid_ripple.phase);
    HS_EXPECT_EQ(ripple_state.seed, valid_ripple.seed);
    HS_EXPECT_EQ(ripple_state.burst_count, valid_ripple.burst_count);
    HS_EXPECT_EQ(ripple_state.frames, valid_ripple.frames);
    for (size_t i = 0; i < valid_ripple.waves.size(); ++i) {
      HS_EXPECT_EQ(ripple_state.waves[i].age, valid_ripple.waves[i].age);
      HS_EXPECT_EQ(ripple_state.waves[i].burst, valid_ripple.waves[i].burst);
    }
  }
  In::Op::ColorClockState color_state;
  HS_EXPECT_TRUE(In::RuntimeStateCodec<In::Op::ColorClockState>::restore(
      color_state, In::ColorClockSnapshot{0.25f}));
  HS_EXPECT_FALSE(In::RuntimeStateCodec<In::Op::ColorClockState>::restore(
      color_state, In::ColorClockSnapshot{1.0f}));
  HS_EXPECT_EQ(color_state.oscillation_phase, 0.25f);
  In::Op::AffineClockState affine_state;
  HS_EXPECT_FALSE(In::RuntimeStateCodec<In::Op::AffineClockState>::restore(
      affine_state, In::AffineClockSnapshot{1.0f, 0.0f}));
  HS_EXPECT_FALSE(In::RuntimeStateCodec<In::Op::AffineClockState>::restore(
      affine_state, In::AffineClockSnapshot{0.0f, 7.0f}));
  candidate = saved;
  candidate.runtime.reset();
  candidate.palette_bank.reset();
  HS_EXPECT_EQ(effect.restore_snapshot(candidate),
               ChainSnapshotRestoreResult::APPLIED);
}

/** @brief Snapshot recipes and typed clocks retain matching source identities. */
inline void test_shader_chain_modulation_snapshot_identity() {
  using WB = ShaderChainWhiteBox;
  reset_globals();
  WB::FX effect;
  effect.init();
  WB::ensure_modulation(effect);
  auto &controls = WB::modulation_params(effect);
  controls.modulation.noise.speed = .000125f;
  WB::advance_without_render(effect);
  const ChainSnapshot saved = effect.snapshot();
  const auto clock =
      [](const ChainSnapshot &snapshot) -> const In::ModulationClockSnapshot & {
    for (const auto &runtime : *snapshot.runtime)
      if (const auto *value =
              std::get_if<In::ModulationClockSnapshot>(&runtime.state))
        return *value;
    HS_CHECK(false, "missing test modulation clock");
    return std::get<In::ModulationClockSnapshot>(
        snapshot.runtime->back().state);
  };
  HS_EXPECT_EQ(clock(saved).modulation.phase.phase_turns, .000125f);
  auto mismatched = saved;
  for (auto &runtime : *mismatched.runtime)
    if (auto *value = std::get_if<In::ModulationClockSnapshot>(&runtime.state))
      value->modulation.source = Pattern::SourceKind::DIRECTIONAL_SINE;
  HS_EXPECT_EQ(effect.restore_snapshot(mismatched),
               ChainSnapshotRestoreResult::INVALID_VALUE);
  HS_EXPECT_EQ(effect.restore_snapshot(saved),
               ChainSnapshotRestoreResult::APPLIED);
  auto uninitialized = saved;
  for (auto &runtime : *uninitialized.runtime)
    if (auto *value = std::get_if<In::ModulationClockSnapshot>(&runtime.state))
      value->modulation.initialized = false;
  HS_EXPECT_EQ(effect.restore_snapshot(uninitialized),
               ChainSnapshotRestoreResult::INVALID_VALUE);
  HS_EXPECT_EQ(effect.restore_snapshot(saved),
               ChainSnapshotRestoreResult::APPLIED);
  auto &changed = WB::modulation_params(effect).modulation;
  changed.source = Pattern::SourceKind::DIRECTIONAL_SINE;
  changed.evaluation = Pattern::Evaluation::DIRECT;
  const ChainSnapshot switched = effect.snapshot();
  HS_EXPECT_EQ(clock(switched).modulation.source,
               Pattern::SourceKind::DIRECTIONAL_SINE);
  HS_EXPECT_EQ(clock(switched).modulation.phase.phase_turns, 0.0f);
  HS_EXPECT_TRUE(clock(switched).modulation.initialized);
  HS_EXPECT_EQ(effect.restore_snapshot(switched),
               ChainSnapshotRestoreResult::APPLIED);
}

inline int run_shader_chain_tests() {
  ModuleFixture fixture("shader_chain");
  HS_RUN(test_shader_chain_table_integrity);
  HS_RUN(test_shader_chain_state_restore_values);
  HS_RUN(test_shader_chain_table_behavior);
  HS_RUN(test_shader_chain_schema_invariants);
  HS_RUN(test_shader_chain_schema_color);
  HS_RUN(test_shader_chain_schema_sphere);
  HS_RUN(test_shader_chain_schema_warp);
  HS_RUN(test_shader_chain_schema_sample);
  HS_RUN(test_shader_chain_schema_projection);
  HS_RUN(test_shader_chain_schema_field);
  HS_RUN(test_shader_chain_schema_defaults_match_params);
  HS_RUN(test_shader_chain_instance_id_wellformed);
  HS_RUN(test_shader_chain_slot_and_hash_contract);
  HS_RUN(test_shader_chain_catalog_ids_versioned_and_unique);
  HS_RUN(test_shader_chain_catalog_defaults_within_domain);
  HS_RUN(test_shader_chain_catalog_blocks_match_layouts);
  HS_RUN(test_shader_chain_catalog_fits_arena);
  HS_RUN(test_shader_chain_catalog_matches_wasm_outside_blocks);
  HS_RUN(test_shader_chain_catalog_shape);
  HS_RUN(test_shader_chain_default_chain_renders);
  HS_RUN(test_shader_chain_param_address_channel);
  HS_RUN(test_shader_chain_parity_rotate_project);
  HS_RUN(test_shader_chain_parameter_ranges);
  HS_RUN(test_shader_chain_axis_ranges);
  HS_RUN(test_shader_chain_harmonic_ranges);
  HS_RUN(test_tangent_integer_gates);
  HS_RUN(test_tangent_integer_controls);
  HS_RUN(test_symmetric_sectoral_phase);
  HS_RUN(test_symmetric_single_strength);
  HS_RUN(test_symmetric_gain_equivalence);
  HS_RUN(test_symmetric_frame_rotation);
  HS_RUN(test_symmetric_rotation_clock);
  HS_RUN(test_symmetric_snapshot_clock);
  HS_RUN(test_tangent_step_integrators);
  HS_RUN(test_tangent_antipodal_midpoint);
  HS_RUN(test_tangent_operator_admission);
  HS_RUN(test_tangent_periodic_samples_are_admissible);
  HS_RUN(test_tangent_admitted_domain);
  HS_RUN(test_tangent_mixed_boundaries);
  HS_RUN(test_tangent_phase_clock);
  HS_RUN(test_potential_invariant_drift_clock);
  HS_RUN(test_tangent_dynamic_advisory);
  HS_RUN(test_shader_chain_parity_displace_curl);
  HS_RUN(test_shader_chain_parity_displace_direct);
  HS_RUN(test_shader_chain_parity_displace_ripple);
  HS_RUN(test_shader_chain_ripple_bursts);
  HS_RUN(test_shader_chain_twist_animation);
  HS_RUN(test_shader_chain_twist_axis_short_arc);
  HS_RUN(test_shader_chain_parity_lens_ops);
  HS_RUN(test_shader_chain_twist_closed_form);
  HS_RUN(test_shader_chain_lens_controls);
  HS_RUN(test_lens_displacement_metric);
  HS_RUN(test_twist_displacement_paths);
  HS_RUN(test_mobius_displacement_paths);
  HS_RUN(test_fold_displacement_invariance);
  HS_RUN(test_lens_displacement_composition);
  HS_RUN(test_lens_displacement_modulation);
  HS_RUN(test_lens_displacement_metadata);
  HS_RUN(test_shader_chain_parity_project_ops);
  HS_RUN(test_shader_chain_atlas_full_face_edge_fade);
  HS_RUN(test_shader_chain_peirce_square_dispatch);
  HS_RUN(test_shader_chain_projection_frame_policy);
  HS_RUN(test_shader_chain_parity_project_hemispheres);
  HS_RUN(test_shader_chain_parity_field_ops);
  HS_RUN(test_shader_chain_fragment_coordinate);
  HS_RUN(test_shader_chain_fragment_conventions);
  HS_RUN(test_shader_chain_strand_layers);
  HS_RUN(test_shader_chain_probability_response);
  HS_RUN(test_shader_chain_probability_mask);
  HS_RUN(test_shader_chain_cutout_underlay);
  HS_RUN(test_shader_chain_probability_underlay);
  HS_RUN(test_shader_chain_parity_warp_affine_mirror);
  HS_RUN(test_shader_chain_affine_lattice_wrap);
  HS_RUN(test_shader_chain_affine_lattice_distance);
  HS_RUN(test_shader_chain_affine_fallback_period);
  HS_RUN(test_shader_chain_affine_hex_lattice);
  HS_RUN(test_shader_chain_affine_repeat_reduction);
  HS_RUN(test_shader_chain_affine_repeat_cells);
  HS_RUN(test_shader_chain_affine_interval);
  HS_RUN(test_shader_chain_affine_reads_source_lattice);
  HS_RUN(test_shader_chain_affine_column_lattice);
  HS_RUN(test_shader_chain_parity_warp_wave_shear);
  HS_RUN(test_shader_chain_parity_warp_vortex);
  HS_RUN(test_shader_chain_parity_warp_vector_noise);
  HS_RUN(test_shader_chain_noise_instances_decorrelate);
  HS_RUN(test_shader_chain_parity_warp_polar_chart);
  HS_RUN(test_shader_chain_parity_warp_curl_flow);
  HS_RUN(test_shader_chain_parity_sample_variants);
  HS_RUN(test_shader_chain_parity_sample_twin_wave);
  HS_RUN(test_shader_chain_parity_sample_bands);
  HS_RUN(test_shader_chain_bands_column_angle);
  HS_RUN(test_shader_chain_bands_latitudes);
  HS_RUN(test_shader_chain_parity_sample_spiral);
  HS_RUN(test_shader_chain_spiral_spherical_center);
  HS_RUN(test_shader_chain_spiral_longitude_wrap);
  HS_RUN(test_shader_chain_grid_lattice_symmetry);
  HS_RUN(test_shader_chain_grid_motion_equivalence);
  HS_RUN(test_shader_chain_spiral_rotation_equivalence);
  HS_RUN(test_shader_chain_spiral_zero_arms_rings);
  HS_RUN(test_shader_chain_parity_sample_tessellation);
  HS_RUN(test_shader_chain_large_finite_path_length);
  HS_RUN(test_shader_chain_composed_noise_domain);
  HS_RUN(test_shader_chain_noise_operator_domain);
  HS_RUN(test_shader_chain_turn_clock_reduction);
  HS_RUN(test_shader_chain_parity_sample_projected_noise);
  HS_RUN(test_shader_chain_planar_matches_single_kind_sources);
  HS_RUN(test_shader_chain_planar_column_weights_and_fields);
  HS_RUN(test_shader_chain_same_kind_endpoint_fields);
  HS_RUN(test_shader_chain_affine_morph_phase_wrap);
  HS_RUN(test_shader_chain_planar_morph_across_lattices);
  HS_RUN(test_shader_chain_planar_morph_across_lattices_through_warp);
  HS_RUN(test_shader_chain_planar_morph_across_lattices_through_affine);
  HS_RUN(test_shader_chain_planar_preview_writes_and_clock_migration);
  HS_RUN(test_shader_chain_spherical_noise_policy);
  HS_RUN(test_shader_chain_spherical_cells_policy);
  HS_RUN(test_shader_chain_spherical_fragments);
  HS_RUN(test_shader_chain_spherical_lissajous);
  HS_RUN(test_shader_chain_spherical_tiling);
  HS_RUN(test_shader_chain_spherical_tiling_morph);
  HS_RUN(test_shader_chain_spherical_tiling_legacy_output_restore);
  HS_RUN(test_shader_chain_tiling_edge_store_admission);
  HS_RUN(test_shader_chain_tiling_compact_store_admission);
  HS_RUN(test_shader_chain_tiling_compact_store_builds_every_solid);
  HS_RUN(test_shader_chain_tiling_derived_records_match_stored);
  HS_RUN(test_shader_chain_tiling_edge_store_builds_admitted);
  HS_RUN(test_shader_chain_tiling_indices_match_exhaustive_scan);
  HS_RUN(test_shader_chain_tiling_tables_match_exhaustive_scan);
  HS_RUN(test_shader_chain_spherical_source_pipeline);
  HS_RUN(test_shader_chain_spherical_noise_lifecycle);
  HS_RUN(test_shader_chain_equiangular_cube_grid);
  HS_RUN(test_shader_chain_spherical_truchet_policy);
  HS_RUN(test_shader_chain_spherical_knotwork_policy);
  HS_RUN(test_shader_chain_knotwork_port_coverage);
  HS_RUN(test_shader_chain_knotwork_curve_turns);
  HS_RUN(test_shader_chain_knotwork_cube_leaf_seam);
  HS_RUN(test_shader_chain_knotwork_lobed_turns);
  HS_RUN(test_shader_chain_knotwork_lotus_midpoints);
  HS_RUN(test_shader_chain_knotwork_route_endpoint_phases);
  HS_RUN(test_shader_chain_knotwork_arc_metrics_and_cache_reuse);
  HS_RUN(test_shader_chain_knotwork_ornament_ids);
  HS_RUN(test_shader_chain_knotwork_solid_reset);
  HS_RUN(test_shader_chain_knotwork_face_cells);
  HS_RUN(test_shader_chain_knotwork_cell_glow_scale);
  HS_RUN(test_shader_chain_knotwork_return_seams);
  HS_RUN(test_shader_chain_knotwork_vertex_shadow_seams);
  HS_RUN(test_shader_chain_knotwork_equal_value_crossing_shadow);
  HS_RUN(test_shader_chain_knotwork_cell_glow_corner);
  HS_RUN(test_shader_chain_knotwork_weave_cache_clock_wrap);
  HS_RUN(test_shader_chain_knotwork_grid_matches_scan);
  HS_RUN(test_shader_chain_knotwork_folded_exit_join);
  HS_RUN(test_shader_chain_knotwork_ring_crossings);
  HS_RUN(test_shader_chain_knotwork_medallion_cull);
  HS_RUN(test_shader_chain_knotwork_vertex_crossings);
  HS_RUN(test_shader_chain_knotwork_catalog_motif_sweep);
  HS_RUN(test_shader_chain_spherical_knotwork_crossings_alternate);
  HS_RUN(test_shader_chain_spherical_knotwork_strand_and_topology_ids);
  HS_RUN(test_shader_chain_knotwork_id_cache_solid_key);
  HS_RUN(test_shader_chain_knotwork_store_retains_live_tables);
  HS_RUN(test_shader_chain_knotwork_grid_capacity);
  HS_RUN(test_shader_chain_knotwork_overlapping_strands_blend_rgb);
  HS_RUN(test_shader_chain_knotwork_crossing_core_order);
  HS_RUN(test_shader_chain_knotwork_nested_returns_and_multistrand_overlap);
  HS_RUN(test_shader_chain_knotwork_catalan_ports);
  HS_RUN(test_shader_chain_knotwork_solid_scale);
  HS_RUN(test_shader_chain_knotwork_strand_half_width);
  HS_RUN(test_shader_chain_knotwork_ringed_star_half_width);
  HS_RUN(test_shader_chain_knotwork_center_half_width);
  HS_RUN(test_shader_chain_knotwork_vertex_loop_width_and_seam);
  HS_RUN(test_shader_chain_knotwork_grid_parity);
  HS_RUN(test_shader_chain_knotwork_mixed_face_seams);
  HS_RUN(test_shader_chain_knotwork_preset_seams);
  HS_RUN(test_spherical_truchet_region_seams);
  HS_RUN(test_shader_chain_truchet_weave_across_cube_edges);
  HS_RUN(test_shader_chain_cubed_sphere_projection);
  HS_RUN(test_shader_chain_parity_colorize_variants);
  HS_RUN(test_shader_chain_palette_selection);
  HS_RUN(test_shader_chain_palette_cycle_speed);
  HS_RUN(test_shader_chain_journey);
  HS_RUN(test_shader_chain_palette_phase_motion);
  HS_RUN(test_shader_chain_palette_gap_modes);
  HS_RUN(test_shader_chain_palette_gap_layers);
  HS_RUN(test_shader_chain_palette_gap_knotwork);
  HS_RUN(test_shader_chain_palette_gap_restore);
  HS_RUN(test_shader_chain_palette_preset_morph);
  HS_RUN(test_shader_chain_authored_palette_history);
  HS_RUN(test_shader_chain_combined_color_modulation);
  HS_RUN(test_shader_chain_combined_color_admission);
  HS_RUN(test_shader_chain_refusal_shape);
  HS_RUN(test_shader_chain_refusal_budget_overflows);
  HS_RUN(test_shader_chain_program_lifetime);
  HS_RUN(test_shader_chain_refusal_migrate_failed);
  HS_RUN(test_shader_chain_column_states_outlive_evaluation);
  HS_RUN(test_shader_chain_discrete_change_blends_columns);
  HS_RUN(test_shader_chain_held_field_keeps_one_evaluation);
  HS_RUN(test_shader_chain_state_identity_migration);
  HS_RUN(test_shader_chain_state_continuity);
  HS_RUN(test_shader_chain_operator_state_migration);
  HS_RUN(test_shader_chain_determinism);
  HS_RUN(test_shader_chain_param_names_and_budget);
  HS_RUN(test_shader_chain_segue_preview);
  HS_RUN(test_shader_chain_departure_replay);
  HS_RUN(test_shader_chain_circle);
  HS_RUN(test_shader_chain_late_fragment_cache_binding);
  HS_RUN(test_shader_chain_full_frame_palette_binding);
  HS_RUN(test_shader_chain_knotwork_solid_snap);
  HS_RUN(test_shader_chain_knotwork_fragment_coordinate);
  HS_RUN(test_shader_chain_composed_frame_parity);
  HS_RUN(test_shader_chain_composed_frame_parity_affine_through_warp);
  HS_RUN(test_shader_chain_instantaneous_clips_match_full_render);
  HS_RUN(test_shader_chain_columns_follow_sweep_time);
  HS_RUN(test_shader_chain_segmented_matches_single_engine);
  HS_RUN(test_shader_chain_discrete_changes_reset_history);
  HS_RUN(test_shader_chain_fidelity_toggle_keeps_history);
  HS_RUN(test_shader_chain_palettes_blend_across_the_frame);
  HS_RUN(test_shader_chain_topology_change_blends_across_the_frame);
  HS_RUN(test_shader_chain_column_params_interpolate);
  HS_RUN(test_shader_chain_operator_states_sample_clocks);
  HS_RUN(test_shader_chain_effect_registers_params);
  HS_RUN(test_shader_chain_parameter_admission);
  HS_RUN(test_shader_chain_edge_distance_admission);
  HS_RUN(test_shader_chain_projection_plane_bound);
  HS_RUN(test_shader_chain_warp_plane_bound);
  HS_RUN(test_shader_chain_plane_growth_admission);
  HS_RUN(test_shader_chain_source_preview_refusals);
  HS_RUN(test_shader_chain_manual_write_ends_preview);
  HS_RUN(test_shader_chain_effect_rebind_generation);
  HS_RUN(test_shader_chain_effect_refusal_keeps_schema);
  HS_RUN(test_shader_chain_pause_semantics);
  HS_RUN(test_shader_chain_modulation_bake_cache);
  HS_RUN(test_shader_chain_modulation_clock_lifecycle);
  HS_RUN(test_shader_chain_modulation_combinations);
  HS_RUN(test_shader_chain_modulation_temporal_endpoints);
  HS_RUN(test_shader_chain_modulation_endpoint_identity);
  HS_RUN(test_shader_chain_modulation_preset_morph);
  HS_RUN(test_shader_chain_status_names);
  HS_RUN(test_shader_chain_modulation_accessor_keeps_parameters);
  HS_RUN(test_shader_chain_snapshot_roundtrip);
  HS_RUN(test_shader_chain_snapshot_refusals);
  HS_RUN(test_shader_chain_modulation_snapshot_identity);
  return fixture.result();
}

} // namespace shader_chain_tests
} // namespace hs_test
