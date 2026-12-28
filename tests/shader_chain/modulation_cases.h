/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
/** @file
 * @brief Shader-chain modulation tests.
 */
#pragma once

#include "tests/shader_chain_fixture.h"
#include "tests/shader_chain/default_chain_mirror.h"

namespace hs_test::shader_chain_tests {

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

/** @brief Replacing a modulation instance releases its resource slot. */
inline void test_shader_chain_modulation_slot_reuse() {
  using WB = ShaderChainWhiteBox;
  reset_globals();
  WB::FX effect;
  effect.init();
  for (size_t i = 0; i <= WB::MAX_MODULATION_LAYERS; ++i) {
    const auto name = "layer-" + std::to_string(i);
    HS_CONTEXT(name.c_str());
    const In::ChainEntryRequest chain[] = {
        {"camera", "sphere.rotate.v2"},
        {"project", "project.stereographic.v2"},
        {"sample", "sample.grid.v4"},
        {"colorize", "colorize.generated-palette.v4"},
        {name.c_str(), In::Op::ModulateColorV1::ID}};
    HS_EXPECT_EQ(effect.set_chain(chain).code, In::ChainStatus::OK);
    const auto ctx = WB::frame_context(effect);
    HS_EXPECT_EQ(ctx.modulations.size(), 1u);
    HS_EXPECT_TRUE(PB::Modulation::find_endpoint(ctx.modulations, name) !=
                   nullptr);
  }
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
  const ShaderChainParameterWrite NOISE[] = {
      {"modulation.modulation-source",
       static_cast<float>(Pattern::SourceKind::NOISE)},
      {"modulation.modulation-amount", .7f},
      {"modulation.modulation-evaluation",
       static_cast<float>(Pattern::Evaluation::DIRECT)},
      {"modulation.pattern-speed", .0005f}};
  const ShaderChainParameterWrite PATH[] = {
      {"modulation.modulation-source",
       static_cast<float>(Pattern::SourceKind::DISPLACEMENT)},
      {"modulation.modulation-amount", .2f},
      {"modulation.modulation-evaluation",
       static_cast<float>(Pattern::Evaluation::DIRECT)}};
  const std::span<const ShaderChainParameterWrite> a = NOISE, b = PATH;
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
        HS_EXPECT_EQ(
            effect.update_parameters(
                reverse ? b : a,
                ShaderChainPreview{.modulations = std::span(&morph, 1)}),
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
      effect.update_parameters(
          b, ShaderChainPreview{.modulations = std::span(&quarter, 1)}),
      ParamSetResult::APPLIED);
  effect.draw_frame();
  effect.advance_display();
  const auto previous = WB::previous_context(effect);
  const auto &before = WB::modulation_clocks(effect).modulation;
  const float old_phase = before.phase.phase_turns;
  const ShaderChainColorMorphWrite halfway{"modulation", b, a, .5f, false};
  HS_EXPECT_EQ(
      effect.update_parameters(
          b, ShaderChainPreview{.modulations = std::span(&halfway, 1)}),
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
  HS_EXPECT_EQ(effect.update_parameters(
                   {}, ShaderChainPreview{.modulations = std::span(&bad, 1)}),
               ParamSetResult::INADMISSIBLE);
  HS_EXPECT_EQ(WB::frame_context(effect).modulation_morphs.size(), 1u);
  HS_EXPECT_EQ(effect.update_parameters(b), ParamSetResult::APPLIED);
  HS_EXPECT_TRUE(WB::frame_context(effect).modulation_morphs.empty());
  HS_EXPECT_EQ(WB::modulation_clocks(effect).modulation.source,
               Pattern::SourceKind::DISPLACEMENT);

  const ShaderChainParameterWrite SINE[] = {
      {"modulation.modulation-source",
       static_cast<float>(Pattern::SourceKind::DIRECTIONAL_SINE)},
      {"modulation.modulation-evaluation",
       static_cast<float>(Pattern::Evaluation::DIRECT)},
      {"modulation.modulation-amount", .7f},
      {"modulation.sine-axis-x", 1.0f},
      {"modulation.sine-frequency", .25f}};
  for (bool reverse : {false, true}) {
    const float mix = .25f;
    const std::span<const ShaderChainParameterWrite> spatial = SINE;
    const ShaderChainColorMorphWrite morph{"modulation", reverse ? b : spatial,
                                           reverse ? spatial : b, mix, false};
    HS_EXPECT_EQ(
        effect.update_parameters(
            b, ShaderChainPreview{.modulations = std::span(&morph, 1)}),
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

/** @brief Adjacent displacement and spatial hue layers add and cancel. */
inline void test_shader_chain_combined_color_modulation() {
  const PB::FieldSample FIELD{.413f, .6f, math::Y_AXIS, 2.0f};
  for (bool table : {false, true}) {
    auto ctx = shared_resources().context();
    if (!table)
      ctx.hue_rotation_lut = nullptr;
    const auto palette = In::Op::prepare_generated_palette(
        ctx, In::Op::GeneratedPaletteParams{}, {});
    const auto base = PB::Color::apply_generated_palette(FIELD, palette);
    PB::Color::ModulationState path;
    path.enabled = true;
    path.source = Pattern::SourceKind::DISPLACEMENT;
    path.mechanic = {ColorModulation::Mechanic::HUE_ROTATION, .125f};
    PB::Modulation::Prepared source;
    source.evaluate = +[](const PB::Modulation::Prepared &p,
                          const Pattern::SphereDirection &) {
      return p.state.phase.phase_turns;
    };
    PB::Color::ModulationState spatial;
    spatial.enabled = true;
    spatial.current = &source;
    spatial.source = Pattern::SourceKind::NOISE;
    for (float scalar : {-1.0f, 0.0f, 1.0f}) {
      source.state.phase.phase_turns = scalar;
      for (float amount : {0.0f, .125f, -.25f, .75f}) {
        spatial.mechanic = {ColorModulation::Mechanic::HUE_ROTATION, amount};
        const auto actual = PB::Color::finish(PB::Color::apply_modulation(
            PB::Color::apply_modulation(base, path), spatial));
        const float rotation = math::wrap_t(.25f + scalar * amount);
        Color4 expected = base.color;
        if (rotation != 0)
          expected.color =
              table
                  ? sample_hue_rotation_lut(palette.hue_rotation, FIELD.value,
                                            rotation)
                  : ColorModulation::HueRotation::apply(expected, 1, {rotation})
                        .color;
        HS_EXPECT_TRUE(color4_identical(actual, expected));
      }
    }
  }
}

/** @brief Displacement is an ordinary independently enabled modulation source. */
inline void test_shader_chain_combined_color_admission() {
  using WB = ShaderChainWhiteBox;
  reset_globals();
  WB::FX effect;
  effect.init();
  WB::ensure_modulation(effect, "displacement");
  WB::ensure_modulation(effect, "modulation");
  HS_EXPECT_EQ(
      effect.updateParameter("displacement.modulation-evaluation",
                             static_cast<float>(Pattern::Evaluation::DIRECT)),
      ParamSetResult::APPLIED);
  HS_EXPECT_EQ(effect.updateParameter(
                   "displacement.modulation-source",
                   static_cast<float>(Pattern::SourceKind::DISPLACEMENT)),
               ParamSetResult::APPLIED);
  HS_EXPECT_EQ(effect.updateParameter("displacement.modulation-amount", .5f),
               ParamSetResult::APPLIED);
  HS_EXPECT_EQ(effect.updateParameter("modulation.modulation-amount", .25f),
               ParamSetResult::APPLIED);
  const auto &path = WB::modulation_params(effect, "displacement").modulation;
  const auto &spatial = WB::modulation_params(effect, "modulation").modulation;
  HS_EXPECT_EQ(path.evaluation, Pattern::Evaluation::DIRECT);
  HS_EXPECT_EQ(path.source, Pattern::SourceKind::DISPLACEMENT);
  HS_EXPECT_EQ(path.mechanic.amount, .5f);
  HS_EXPECT_EQ(spatial.mechanic.amount, .25f);
  const auto toggle = [&](const char *name, const auto &layer,
                          const auto &other) {
    HS_EXPECT_EQ(effect.updateParameter(name, 0), ParamSetResult::APPLIED);
    HS_EXPECT_FALSE(layer.enabled);
    HS_EXPECT_TRUE(other.enabled);
    HS_EXPECT_EQ(effect.updateParameter(name, 1), ParamSetResult::APPLIED);
    HS_EXPECT_TRUE(layer.enabled);
    HS_EXPECT_TRUE(other.enabled);
  };
  toggle("displacement.modulation-enabled", path, spatial);
  toggle("modulation.modulation-enabled", spatial, path);
}

} // namespace hs_test::shader_chain_tests
