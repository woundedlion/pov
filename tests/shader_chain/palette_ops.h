/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
/** @file
 * @brief Shader-chain palette selection and snapshot tests.
 */
#pragma once

#include "tests/shader_chain_fixture.h"

namespace hs_test::shader_chain_tests {

/** @brief Palette phase motion uses the saved clock and signed speed. */
inline void test_shader_chain_palette_phase_motion() {
  using WB = ShaderChainWhiteBox;
  reset_globals();
  WB::FX effect;
  effect.init();
  const ShaderChainParameterWrite WRITES[] = {
      {"colorize.mapping-phase", .125f},
      {"colorize.phase-oscillation-depth", .25f},
      {"colorize.phase-oscillation-speed", 1.0f / 128.0f},
  };
  HS_EXPECT_EQ(effect.update_parameters(WRITES), ParamSetResult::APPLIED);
  for (int frame = 0; frame < 16; ++frame)
    WB::advance_without_render(effect);

  auto &program = WB::program(effect);
  const auto index = WB::colorize_index(effect);
  const auto offset = [&] {
    program.prepare(WB::frame_context(effect));
    return prepared_as<PB::Color::GeneratedPaletteState>(program, index)
        .mapping_offset;
  };
  const float sine_offset = .125f + .25f * std::sqrt(.5f);
  HS_EXPECT_NEAR(offset(), sine_offset, 5e-4f);
  auto legacy = effect.snapshot();
  std::erase_if(legacy.parameters, [](const auto &parameter) {
    return parameter.name == "colorize.phase-motion";
  });

  const ShaderChainParameterWrite TRIANGLE[] = {
      {"colorize.phase-motion",
       static_cast<float>(In::Op::PalettePhaseMotion::TRIANGLE)}};
  HS_EXPECT_EQ(effect.update_parameters(TRIANGLE), ParamSetResult::APPLIED);
  for (int frame = 0; frame < 32; ++frame)
    WB::advance_without_render(effect);
  HS_EXPECT_NEAR(offset(), .25f, 0);
  const ShaderChainParameterWrite CONTINUOUS[] = {
      {"colorize.phase-motion",
       static_cast<float>(In::Op::PalettePhaseMotion::CONTINUOUS)},
      {"colorize.phase-oscillation-speed", -1.0f / 256.0f},
  };
  HS_EXPECT_EQ(effect.update_parameters(CONTINUOUS), ParamSetResult::APPLIED);
  for (int frame = 0; frame < 97; ++frame)
    WB::advance_without_render(effect);
  constexpr float WRAPPED_OFFSET = .125f + 255.0f / 256.0f;
  HS_EXPECT_NEAR(offset(), WRAPPED_OFFSET, 0);
  const auto saved = effect.snapshot();

  HS_EXPECT_EQ(effect.restore_snapshot(legacy),
               ChainSnapshotRestoreResult::APPLIED);
  HS_EXPECT_NEAR(offset(), sine_offset, 5e-4f);
  HS_EXPECT_EQ(effect.restore_snapshot(saved),
               ChainSnapshotRestoreResult::APPLIED);
  HS_EXPECT_NEAR(offset(), WRAPPED_OFFSET, 0);

  const ShaderChainParameterWrite FAST_FORWARD[] = {
      {"colorize.phase-oscillation-speed", .01f}};
  HS_EXPECT_EQ(effect.update_parameters(FAST_FORWARD), ParamSetResult::APPLIED);
  WB::advance_without_render(effect);
  HS_EXPECT_NEAR(offset(), WRAPPED_OFFSET + .25f - 1.0f, 1e-6f);

  const ShaderChainParameterWrite FAST_REVERSE[] = {
      {"colorize.phase-oscillation-speed", -.01f}};
  HS_EXPECT_EQ(effect.update_parameters(FAST_REVERSE), ParamSetResult::APPLIED);
  WB::advance_without_render(effect);
  HS_EXPECT_NEAR(offset(), WRAPPED_OFFSET, 1e-6f);
}

/** @brief Authored palette families drive rendered colors and survive snapshots. */
inline void test_shader_chain_palette_selection() {
  using WB = ShaderChainWhiteBox;
  using Type = In::Op::PaletteType;
  reset_globals();
  WB::FX effect;
  effect.init();
  auto &params = WB::color_params(effect);
  params.palette_type = static_cast<uint8_t>(Type::GENERATED);
  params.palette_hue = .17f;
  params.palette_spread = .11f;
  params.palette_lightness = .53f;
  params.palette_lightness_range = .42f;
  params.palette_lightness_curve = static_cast<uint8_t>(AxisCurve::ASCENDING);
  constexpr float COORDINATE = 73.0f / 255.0f;
  const PB::FieldSample SAMPLE{COORDINATE, .75f, math::X_AXIS, 0};
  for (uint8_t harmony = 0; harmony < std::size(In::Op::PALETTE_HARMONY_IDS);
       ++harmony) {
    params.palette_harmony = harmony;
    PaletteRecipe recipe;
    recipe.hue.harmony = static_cast<PaletteHarmony>(harmony);
    recipe.hue.base_turns = .17f;
    recipe.hue.spread_turns = .11f;
    recipe.lightness.curve = AxisCurve::ASCENDING;
    recipe.lightness.center = .53f;
    recipe.lightness.range = .42f;
    recipe.chroma.axis.center = params.palette_chroma;
    const GenerativePalette expected(recipe);
    const auto ctx = WB::frame_context(effect);
    WB::program(effect).prepare(ctx);
    const Color4 actual = run_entry<Color4>(WB::program(effect), ctx,
                                            WB::colorize_index(effect), SAMPLE);
    HS_EXPECT_EQ(actual.color, expected.get(COORDINATE).color);
    HS_EXPECT_EQ(actual.alpha, SAMPLE.coverage);
  }
  params.palette_type = static_cast<uint8_t>(Type::PROCEDURAL);
#define HS_TEST_NAMED_PALETTE(name, A, B, C, D) &Palettes::name,
  const Palette *sources[] = {
      HS_PROCEDURAL_PALETTE_LIST(HS_TEST_NAMED_PALETTE)};
#undef HS_TEST_NAMED_PALETTE
  HS_EXPECT_EQ(std::size(sources), std::size(In::Op::PALETTE_NAME_IDS));
  for (uint8_t index = 0; index < std::size(sources); ++index) {
    params.palette_name = index;
    const auto named_ctx = WB::frame_context(effect);
    WB::program(effect).prepare(named_ctx);
    HS_EXPECT_EQ(run_entry<Color4>(WB::program(effect), named_ctx,
                                   WB::colorize_index(effect), SAMPLE)
                     .color,
                 sources[index]->get(COORDINATE).color);
  }
  params.palette_name = 0;
  auto ctx = WB::frame_context(effect);
  HS_EXPECT_EQ(ctx.palettes[0]->get(COORDINATE).color,
               sources[0]->get(COORDINATE).color);
  params.palette_type = static_cast<uint8_t>(Type::MUTATING);
  params.palette_name_b = static_cast<uint8_t>(std::size(sources) - 1);
  params.palette_mutation = .5f;
  ctx = WB::frame_context(effect);
  using Coefficients = std::array<std::array<float, 3>, 4>;
#define HS_TEST_COEFFICIENTS(name, A, B, C, D)                                 \
  Coefficients{{{HS_PALETTE_VEC3 A},                                           \
                {HS_PALETTE_VEC3 B},                                           \
                {HS_PALETTE_VEC3 C},                                           \
                {HS_PALETTE_VEC3 D}}},
  const Coefficients coefficients[] = {
      HS_PROCEDURAL_PALETTE_LIST(HS_TEST_COEFFICIENTS)};
#undef HS_TEST_COEFFICIENTS
  Coefficients mixed{};
  for (size_t term = 0; term < 4; ++term)
    for (size_t channel = 0; channel < 3; ++channel)
      mixed[term][channel] =
          .5f * (coefficients[params.palette_name][term][channel] +
                 coefficients[params.palette_name_b][term][channel]);
  const ProceduralPalette mixed_value(mixed[0], mixed[1], mixed[2], mixed[3]);
  HS_EXPECT_LE(max_channel_gap(ctx.palettes[0]->get(COORDINATE).color,
                               mixed_value.get(COORDINATE).color),
               2);
  params.palette_mutation = 1;
  ctx = WB::frame_context(effect);
  HS_EXPECT_EQ(ctx.palettes[0]->get(COORDINATE).color,
               sources[params.palette_name_b]->get(COORDINATE).color);
  params.palette_type = static_cast<uint8_t>(Type::GRADIENT);
  params.gradient_start_r = .2f;
  params.gradient_start_g = .4f;
  params.gradient_start_b = .8f;
  params.gradient_middle_r = .8f;
  params.gradient_middle_g = .2f;
  params.gradient_middle_b = .4f;
  params.gradient_end_r = .4f;
  params.gradient_end_g = .8f;
  params.gradient_end_b = .2f;
  const Gradient GRADIENT{{0, CPixel(51, 102, 204)},
                          {.5f, CPixel(204, 51, 102)},
                          {1, CPixel(102, 204, 51)}};
  ctx = WB::frame_context(effect);
  HS_EXPECT_EQ(ctx.palettes[0]->get(COORDINATE).color,
               GRADIENT.get(COORDINATE).color);
  const Pixel color = ctx.palettes[0]->get(COORDINATE).color;
  params.palette_type = static_cast<uint8_t>(Type::CYCLING_GENERATED);
  ctx = WB::frame_context(effect);
  HS_EXPECT_NE(ctx.palettes[0]->get(COORDINATE).color, color);
  params.palette_type = static_cast<uint8_t>(Type::GRADIENT);
  ctx = WB::frame_context(effect);
  HS_EXPECT_EQ(ctx.palettes[0]->get(COORDINATE).color, color);
  const ChainSnapshot saved = effect.snapshot();
  params.palette_chroma = .05f;
  ctx = WB::frame_context(effect);
  HS_EXPECT_NE(ctx.palettes[0]->get(COORDINATE).color, color);
  HS_EXPECT_EQ(effect.restore_snapshot(saved),
               ChainSnapshotRestoreResult::APPLIED);
  ctx = WB::frame_context(effect);
  HS_EXPECT_EQ(ctx.palettes[0]->get(COORDINATE).color, color);
  HS_EXPECT_EQ(WB::color_params(effect).palette_type,
               static_cast<uint8_t>(Type::GRADIENT));
}

/** @brief Authored palette rebakes preserve the retained temporal color endpoint. */
inline void test_shader_chain_authored_palette_history() {
  using WB = ShaderChainWhiteBox;
  reset_globals();
  WB::FX effect;
  effect.init();
  auto &params = WB::color_params(effect);
  params.palette_type = static_cast<uint8_t>(In::Op::PaletteType::GENERATED);
  draw_pinned_frame(effect, 0);
  const Pixel before =
      WB::previous_context(effect).palettes[0]->get(.37f).color;
  params.palette_hue = .5f;
  const auto ctx = WB::frame_context(effect);
  HS_EXPECT_NE(ctx.palettes[0]->get(.37f).color, before);
  HS_EXPECT_EQ(WB::previous_context(effect).palettes[0]->get(.37f).color,
               before);
  WB::program(effect).prepare_column(ctx, WB::previous_context(effect), .5f);
  const auto &prepared = prepared_as<PB::Color::GeneratedPaletteState>(
      WB::program(effect), WB::colorize_index(effect));
  HS_EXPECT_EQ(prepared.palette, ctx.palettes[0]);
  hs::clear_mock_time();
}

/** @brief Authored palette preview samples both endpoint LUTs. */
inline void test_shader_chain_palette_preset_morph() {
  using WB = ShaderChainWhiteBox;
  using Type = In::Op::PaletteType;
  reset_globals();
  WB::FX effect;
  effect.init();
  const ShaderChainParameterWrite MANUAL[] = {
      {"colorize.palette-type", static_cast<float>(Type::PROCEDURAL)},
      {"colorize.palette-name", 3}};
  const ShaderChainParameterWrite ORIGINAL[] = {
      {"colorize.palette-type", static_cast<float>(Type::PROCEDURAL)},
      {"colorize.palette-name", 17}};
  const ShaderChainParameterWrite GRADIENT[] = {
      {"colorize.palette-type", static_cast<float>(Type::GRADIENT)},
      {"colorize.gradient-start-r", .25f}};
  constexpr float COORDINATE = 73.0f / 255.0f;
  const PB::FieldSample SAMPLE{COORDINATE, 1.0f, math::X_AXIS, 0};
  const auto sample = [&] {
    const auto ctx = WB::frame_context(effect);
    WB::program(effect).prepare(ctx);
    return run_entry<Color4>(WB::program(effect), ctx,
                             WB::colorize_index(effect), SAMPLE)
        .color;
  };
  for (std::span<const ShaderChainParameterWrite> target :
       {std::span<const ShaderChainParameterWrite>(ORIGINAL),
        std::span<const ShaderChainParameterWrite>(GRADIENT)}) {
    HS_EXPECT_EQ(effect.update_parameters(MANUAL), ParamSetResult::APPLIED);
    const Pixel from = sample();
    HS_EXPECT_EQ(effect.update_parameters(target), ParamSetResult::APPLIED);
    const Pixel to = sample();
    HS_EXPECT_NE(from, to);
    for (float mix : {0.0f, .25f, .5f, .75f, 1.0f}) {
      ShaderChainColorMorphWrite morph{"colorize", MANUAL, target, mix, true};
      HS_EXPECT_EQ(
          effect.update_parameters(mix < 1.0f ? MANUAL : target,
                                   ShaderChainPreview{.palette = &morph}),
          ParamSetResult::APPLIED);
      const Pixel expected = mix == 0.0f   ? from
                             : mix == 1.0f ? to
                                           : from.lerp16(to, frac_to_q16(mix));
      HS_EXPECT_EQ(sample(), expected);
      morph.mix = -1.0f;
      HS_EXPECT_EQ(effect.update_parameters(
                       target, ShaderChainPreview{.palette = &morph}),
                   ParamSetResult::INADMISSIBLE);
      HS_EXPECT_EQ(sample(), expected);
    }
    HS_EXPECT_EQ(effect.update_parameters(MANUAL), ParamSetResult::APPLIED);
    HS_EXPECT_EQ(sample(), from);
  }
}

/** @brief A palette morph blends both cycles at their current clock. */
inline void test_shader_chain_cycling_palette_morph() {
  using WB = ShaderChainWhiteBox;
  using Mode = In::Op::PaletteMode;
  constexpr float SPEED = 15.0f;
  constexpr float MIX = .5f;
  const ShaderChainParameterWrite FROM[] = {
      {"colorize.palette-mode", static_cast<float>(Mode::TRIADIC)},
      {"colorize.palette-cycle-speed", SPEED}};
  const ShaderChainParameterWrite TO[] = {
      {"colorize.palette-mode", static_cast<float>(Mode::COMPLEMENTARY)},
      {"colorize.palette-cycle-speed", SPEED}};
  const ShaderChainColorMorphWrite morph{"colorize", FROM, TO, MIX, true};
  const auto sample = [&](std::span<const ShaderChainParameterWrite> values,
                          bool blend) {
    reset_globals();
    WB::FX effect;
    effect.init();
    HS_EXPECT_EQ(effect.update_parameters(values), ParamSetResult::APPLIED);
    for (int i = 0; i <= GeneratedPaletteBank::FADE_FRAMES / SPEED; ++i)
      WB::advance_without_render(effect);
    if (blend)
      HS_EXPECT_EQ(effect.update_parameters(
                       values, ShaderChainPreview{.palette = &morph}),
                   ParamSetResult::APPLIED);
    WB::advance_without_render(effect);
    const auto ctx = WB::frame_context(effect);
    WB::program(effect).prepare(ctx);
    const PB::FieldSample field{73.0f / 255.0f, 1.0f, math::X_AXIS, 0};
    return run_entry<Color4>(WB::program(effect), ctx,
                             WB::colorize_index(effect), field)
        .color;
  };
  const Pixel a = sample(FROM, false);
  const Pixel b = sample(TO, false);
  HS_EXPECT_NE(a, b);
  HS_EXPECT_EQ(sample(FROM, true), a.lerp16(b, frac_to_q16(MIX)));
}

/** @brief palette-cycle-speed pauses, scales advance, roundtrips snapshots, and follows cycling endpoints. */
inline void test_shader_chain_palette_cycle_speed() {
  using WB = ShaderChainWhiteBox;
  using Type = In::Op::PaletteType;
  reset_globals();
  WB::FX effect;
  effect.init();

  const ShaderChainParameterWrite FREEZE[] = {
      {"colorize.palette-cycle-speed", 0.0f}};
  HS_EXPECT_EQ(effect.update_parameters(FREEZE), ParamSetResult::APPLIED);
  for (int i = 0; i < 10; ++i)
    WB::advance_without_render(effect);
  auto bank = WB::palette_bank(effect);
  HS_EXPECT_EQ(bank.cycles[0].frame, 0u);
  HS_EXPECT_EQ(bank.cycles[0].next_sequence, 2u);
  HS_EXPECT_FALSE(bank.cycles[0].fade_active);
  HS_EXPECT_EQ(bank.cycles[0].sub_frame, 0.0f);

  const ShaderChainParameterWrite FAST[] = {
      {"colorize.palette-cycle-speed", 4.25f}};
  HS_EXPECT_EQ(effect.update_parameters(FAST), ParamSetResult::APPLIED);
  for (int i = 0; i < 5; ++i)
    WB::advance_without_render(effect);
  bank = WB::palette_bank(effect);
  HS_EXPECT_TRUE(bank.cycles[0].fade_active);
  HS_EXPECT_EQ(bank.cycles[0].frame, 20u);
  HS_EXPECT_NEAR(bank.cycles[0].sub_frame, 0.25f, 1e-6f);

  const ChainSnapshot saved = effect.snapshot();
  const auto expected_color =
      WB::frame_context(effect).palettes[0]->get(0.37f).color;
  for (int i = 0; i < 3; ++i)
    WB::advance_without_render(effect);
  const auto advanced = WB::palette_bank(effect).cycles[0];
  HS_EXPECT_NE(advanced.frame, bank.cycles[0].frame);
  HS_EXPECT_NE(advanced.sub_frame, bank.cycles[0].sub_frame);
  HS_EXPECT_EQ(effect.restore_snapshot(saved),
               ChainSnapshotRestoreResult::APPLIED);
  const auto restored_bank = WB::palette_bank(effect);
  HS_EXPECT_EQ(restored_bank.cycles[0].frame, bank.cycles[0].frame);
  HS_EXPECT_NEAR(restored_bank.cycles[0].sub_frame, bank.cycles[0].sub_frame,
                 1e-6f);
  HS_EXPECT_EQ(WB::frame_context(effect).palettes[0]->get(0.37f).color,
               expected_color);

  const ShaderChainParameterWrite CYCLING[] = {
      {"colorize.palette-type", static_cast<float>(Type::CYCLING_GENERATED)},
      {"colorize.palette-cycle-speed", 4.0f}};
  const ShaderChainParameterWrite PROCEDURAL[] = {
      {"colorize.palette-type", static_cast<float>(Type::PROCEDURAL)},
      {"colorize.palette-cycle-speed", 0.0f},
      {"colorize.palette-name", 3.0f}};
  const ShaderChainParameterWrite MORPH_VALUES[] = {
      {"colorize.palette-type", static_cast<float>(Type::PROCEDURAL)},
      {"colorize.palette-cycle-speed", 2.0f},
      {"colorize.palette-name", 3.0f}};
  ShaderChainColorMorphWrite morph{"colorize", CYCLING, PROCEDURAL, 0.5f, true};
  HS_EXPECT_EQ(effect.update_parameters(MORPH_VALUES,
                                        ShaderChainPreview{.palette = &morph}),
               ParamSetResult::APPLIED);
  const uint32_t before_frame = WB::palette_bank(effect).cycles[0].frame;
  WB::advance_without_render(effect);
  HS_EXPECT_EQ(WB::palette_bank(effect).cycles[0].frame, before_frame + 4u);
}

/** @brief Frozen previews rebake Journey at the held cycle position. */
inline void test_shader_chain_frozen_palette() {
  using WB = ShaderChainWhiteBox;
  using Kind = ShaderChainDeparture::Kind;
  constexpr auto MODE = In::Op::PaletteMode::JOURNEY;
  for (const auto kind : {Kind::CRUMBLE, Kind::LERP}) {
    HS_CONTEXT("kind", static_cast<int>(kind));
    reset_globals();
    WB::FX effect;
    effect.init();
    ShaderChainDeparture edge{
        .kind = kind, .duration = 10, .freeze_outgoing = true};
    const ShaderChainParameterWrite source[] = {
        {"colorize.palette-mode", static_cast<float>(MODE)},
        {"colorize.palette-cycle-speed", 15.5f},
        {"colorize.palette-chroma", 0.8f}};
    HS_EXPECT_EQ(
        effect.update_parameters(source, ShaderChainPreview{.edge = edge}),
        ParamSetResult::APPLIED);
    draw_pinned_frame(effect, 0);
    auto held = WB::palette_bank(effect);
    constexpr float TARGET = 0.25f;
    held.chroma = TARGET;
    GeneratedPaletteBank expected;
    expected.init(persistent_arena, TARGET, math::ease_in_out_sin);
    expected.restore_snapshot(held);
    const auto visible = [&]() -> const BakedPalette & {
      return *WB::frame_context(effect).palettes[static_cast<size_t>(MODE)];
    };
    HS_EXPECT_FALSE(visible().same_entries(expected.palette(MODE)));

    edge.evaluation = 7;
    edge.adopted = kind == Kind::CRUMBLE;
    const ShaderChainParameterWrite target[] = {
        {"colorize.palette-chroma", TARGET}};
    HS_EXPECT_EQ(
        effect.update_parameters(target, ShaderChainPreview{.edge = edge}),
        ParamSetResult::APPLIED);
    draw_pinned_frame(effect, edge.evaluation);
    HS_EXPECT_TRUE(visible().same_entries(expected.palette(MODE)));
    const auto clock = WB::palette_bank(effect).cycles.front();
    HS_EXPECT_EQ(clock.frame, held.cycles.front().frame);
    HS_EXPECT_EQ(clock.sub_frame, held.cycles.front().sub_frame);
    HS_EXPECT_EQ(clock.fade_active, held.cycles.front().fade_active);
    HS_EXPECT_EQ(clock.next_sequence, held.cycles.front().next_sequence);
  }
  hs::clear_mock_time();
}

/** @brief Journey restores a held fractional fade after live gradient edits. */
inline void test_shader_chain_journey() {
  using WB = ShaderChainWhiteBox;
  reset_globals();
  WB::FX effect;
  effect.init();
  constexpr auto MODE = In::Op::PaletteMode::JOURNEY;
  constexpr auto INDEX = static_cast<size_t>(MODE);
  const ShaderChainParameterWrite SETUP[] = {
      {"colorize.palette-mode", static_cast<float>(MODE)},
      {"colorize.palette-diversity", 0.7f},
      {"colorize.palette-contrast", 0.4f},
      {"colorize.palette-cycle-speed", 15.5f}};
  HS_EXPECT_EQ(effect.update_parameters(SETUP), ParamSetResult::APPLIED);
  for (int frame = 0; frame < 52; ++frame)
    WB::advance_without_render(effect);
  const auto sample = [&] {
    return WB::frame_context(effect).palettes[INDEX]->get(0.23f).color;
  };
  draw_pinned_frame(effect, 1);
  HS_EXPECT_TRUE(WB::previous_context(effect).palettes[INDEX]->same_entries(
      *WB::frame_context(effect).palettes[INDEX]));
  const auto at_draw = sample();
  const auto saved = effect.snapshot();
  const ShaderChainParameterWrite EDIT[] = {
      {"colorize.palette-cycle-speed", 0.0f},
      {"colorize.palette-diversity", 0.0f},
      {"colorize.palette-contrast", 1.0f},
      {"colorize.palette-chroma", 0.35f}};
  HS_EXPECT_EQ(effect.update_parameters(EDIT), ParamSetResult::APPLIED);
  WB::advance_without_render(effect);
  HS_EXPECT_NE(sample(), at_draw);
  HS_EXPECT_EQ(WB::previous_context(effect).palettes[INDEX]->get(0.23f).color,
               at_draw);
  HS_EXPECT_EQ(effect.restore_snapshot(saved),
               ChainSnapshotRestoreResult::APPLIED);
  HS_EXPECT_EQ(sample(), at_draw);
  hs::clear_mock_time();
}

/** @brief Initializes a gradient with a full-width gap.
 * @param effect Chain to initialize. */
inline void prepare_palette_gap(ShaderChainWhiteBox::FX &effect) {
  using Type = In::Op::PaletteType;
  effect.init();
  const ShaderChainParameterWrite SETUP[] = {
      {"colorize.palette-type", static_cast<float>(Type::GRADIENT)},
      {"colorize.gradient-start-r", 1.0f},
      {"colorize.gradient-start-g", 0.0f},
      {"colorize.gradient-start-b", 0.0f},
      {"colorize.gradient-middle-r", 0.0f},
      {"colorize.gradient-middle-g", 1.0f},
      {"colorize.gradient-middle-b", 0.0f},
      {"colorize.gradient-end-r", 0.0f},
      {"colorize.gradient-end-g", 0.0f},
      {"colorize.gradient-end-b", 1.0f},
      {"colorize.mapping-frequency", 1.0f},
      {"colorize.mapping-gap-mode",
       static_cast<float>(PB::Color::PaletteGapMode::FIT)},
      {"colorize.mapping-gap-profile",
       static_cast<float>(PB::Color::PaletteGapProfile::SYMMETRIC)},
      {"colorize.mapping-phase", 0.0f},
      {"colorize.mapping-gap", 1.0f},
  };
  HS_EXPECT_EQ(effect.update_parameters(SETUP), ParamSetResult::APPLIED);
}

/** @brief FIT rescales gradient coordinates while MASK preserves them under COMET. */
inline void test_shader_chain_palette_gap_modes() {
  using WB = ShaderChainWhiteBox;
  reset_globals();
  WB::FX effect;
  prepare_palette_gap(effect);
  const auto index = WB::colorize_index(effect);
  const auto ctx = WB::frame_context(effect);
  WB::program(effect).prepare(ctx);

  const auto mid = run_entry<Color4>(
      WB::program(effect), ctx, index,
      PB::LayeredFieldSample(0.25f, 1.0f, math::X_AXIS, 0.0f));
  HS_EXPECT_EQ(mid.color, ctx.palettes[0]->get(0.5f).color);
  HS_EXPECT_NEAR(mid.alpha, 1.0f, 1e-6f);

  const auto fade = run_entry<Color4>(
      WB::program(effect), ctx, index,
      PB::LayeredFieldSample(0.0375f, 1.0f, math::X_AXIS, 0.0f));
  HS_EXPECT_EQ(fade.color, ctx.palettes[0]->get(0.075f).color);
  HS_EXPECT_NEAR(fade.alpha, math::quintic_kernel(0.5f), 1e-5f);

  const auto gap = run_entry<Color4>(
      WB::program(effect), ctx, index,
      PB::LayeredFieldSample(0.75f, 1.0f, math::X_AXIS, 0.0f));
  HS_EXPECT_EQ(gap.alpha, 0.0f);

  // MASK preserves palette coordinates while COMET shapes the fade.
  const ShaderChainParameterWrite MASK_COMET[] = {
      {"colorize.mapping-gap-mode",
       static_cast<float>(PB::Color::PaletteGapMode::MASK)},
      {"colorize.mapping-gap-profile",
       static_cast<float>(PB::Color::PaletteGapProfile::COMET)},
  };
  HS_EXPECT_EQ(effect.update_parameters(MASK_COMET), ParamSetResult::APPLIED);
  WB::program(effect).prepare(ctx);
  const auto masked_mid = run_entry<Color4>(
      WB::program(effect), ctx, index,
      PB::LayeredFieldSample(0.15f, 1.0f, math::X_AXIS, 0.0f));
  HS_EXPECT_EQ(masked_mid.color, ctx.palettes[0]->get(0.15f).color);
  HS_EXPECT_NEAR(masked_mid.alpha, 1.0f, 1e-5f);
  const auto comet_tail = run_entry<Color4>(
      WB::program(effect), ctx, index,
      PB::LayeredFieldSample(0.3625f, 1.0f, math::X_AXIS, 0.0f));
  HS_EXPECT_NEAR(comet_tail.alpha, math::quintic_kernel(0.5f), 1e-5f);
}

/** @brief Gap profiles expose lower layers and attenuate crossing shadows. */
inline void test_shader_chain_palette_gap_layers() {
  using WB = ShaderChainWhiteBox;
  reset_globals();
  WB::FX effect;
  prepare_palette_gap(effect);
  const auto index = WB::colorize_index(effect);
  const auto ctx = WB::frame_context(effect);
  WB::program(effect).prepare(ctx);

  PB::LayeredFieldSample layered(0.75f, 1.0f, math::X_AXIS, 0.0f);
  layered.set_underlay(0.25f, 1.0f, 0.0f);
  const auto exposed =
      run_entry<Color4>(WB::program(effect), ctx, index, layered);
  HS_EXPECT_EQ(exposed.color,
               ctx.palettes[0]->get(layered.under_value() * 2.0f).color);
  HS_EXPECT_NEAR(exposed.alpha, 1.0f, 1e-5f);

  PB::LayeredFieldSample halo_gap(0.75f, 0.0f, math::X_AXIS, 0.0f);
  halo_gap.set_underlay(0.25f, 1.0f, 0.3f);
  const auto halo_unshadowed =
      run_entry<Color4>(WB::program(effect), ctx, index, halo_gap);
  HS_EXPECT_EQ(halo_unshadowed.color,
               ctx.palettes[0]->get(halo_gap.under_value() * 2.0f).color);
  HS_EXPECT_NEAR(halo_unshadowed.alpha, 1.0f, 1e-5f);

  PB::LayeredFieldSample halo_lit(0.25f, 0.0f, math::X_AXIS, 0.0f);
  halo_lit.set_underlay(0.25f, 1.0f, 0.3f);
  const auto halo_shadowed =
      run_entry<Color4>(WB::program(effect), ctx, index, halo_lit);
  HS_EXPECT_NEAR(halo_shadowed.alpha, 0.3f, 1e-4f);

  // Three overlapping layers: two upper gap layers expose the third unshadowed.
  PB::LayeredFieldSample triple(0.75f, 1.0f, math::X_AXIS, 0.0f);
  triple.set_underlay(0.80f, 1.0f, 0.0f);
  triple.set_underlay2(0.25f, 1.0f, 0.0f, 0.0f);
  const auto triple_exposed =
      run_entry<Color4>(WB::program(effect), ctx, index, triple);
  HS_EXPECT_EQ(triple_exposed.color,
               ctx.palettes[0]->get(triple.under2_value() * 2.0f).color);
  HS_EXPECT_NEAR(triple_exposed.alpha, 1.0f, 1e-5f);

  // Two shadow-only casters in gaps leave the lit bottom strand unshadowed,
  // while lit casters apply the product of both transmissions.
  PB::LayeredFieldSample dual_halo_gap(0.75f, 0.0f, math::X_AXIS, 0.0f);
  dual_halo_gap.set_underlay_caster(0.80f);
  dual_halo_gap.set_underlay2(0.25f, 1.0f, 0.4f, 0.5f);
  const auto dual_halo_clear =
      run_entry<Color4>(WB::program(effect), ctx, index, dual_halo_gap);
  HS_EXPECT_NEAR(dual_halo_clear.alpha, 1.0f, 1e-5f);

  PB::LayeredFieldSample dual_halo_lit(0.25f, 0.0f, math::X_AXIS, 0.0f);
  dual_halo_lit.set_underlay_caster(0.25f);
  dual_halo_lit.set_underlay2(0.25f, 1.0f, 0.4f, 0.5f);
  const auto dual_halo_dark =
      run_entry<Color4>(WB::program(effect), ctx, index, dual_halo_lit);
  HS_EXPECT_NEAR(dual_halo_dark.alpha, 0.2f, 1e-4f);

  // Translucent gap-fade tails must not double-attenuate an opaque underlay
  // at the crossing core, and equal-height overlaps must preserve full alpha
  // when either strand falls into a transparent gap.
  const ShaderChainParameterWrite PULSE_MODE[] = {
      {"colorize.mapping-gap-profile",
       static_cast<float>(PB::Color::PaletteGapProfile::PULSE)}};
  HS_EXPECT_EQ(effect.update_parameters(PULSE_MODE), ParamSetResult::APPLIED);
  WB::program(effect).prepare(ctx);
  // At gap=1 with PULSE, value=0.125 sits at u=0.25 where quintic(0.5)=0.5.
  PB::LayeredFieldSample pulse_core(0.125f, 1.0f, math::X_AXIS, 0.0f);
  pulse_core.set_underlay(0.25f, 1.0f, 0.0f);
  const auto pulse_core_color =
      run_entry<Color4>(WB::program(effect), ctx, index, pulse_core);
  HS_EXPECT_NEAR(pulse_core_color.alpha, 1.0f, 1e-4f);

  PB::LayeredFieldSample pulse_halo(0.125f, 0.0f, math::X_AXIS, 0.0f);
  pulse_halo.set_underlay(0.25f, 1.0f, 0.0f);
  const auto pulse_halo_color =
      run_entry<Color4>(WB::program(effect), ctx, index, pulse_halo);
  HS_EXPECT_NEAR(pulse_halo_color.alpha, 0.75f, 1e-4f);

  PB::LayeredFieldSample equal_gap_under(0.25f, 1.0f, math::X_AXIS, 0.0f);
  equal_gap_under.set_underlay(0.75f, 1.0f, 1.0f);
  equal_gap_under.set_top_z_blend(0.0f);
  const auto equal_lit_top =
      run_entry<Color4>(WB::program(effect), ctx, index, equal_gap_under);
  HS_EXPECT_NEAR(equal_lit_top.alpha, 1.0f, 1e-4f);
  HS_EXPECT_EQ(equal_lit_top.color, ctx.palettes[0]->get(0.5f).color);

  PB::LayeredFieldSample equal_gap_top(0.75f, 1.0f, math::X_AXIS, 0.0f);
  equal_gap_top.set_underlay(0.25f, 1.0f, 1.0f);
  equal_gap_top.set_top_z_blend(0.0f);
  const auto equal_lit_under =
      run_entry<Color4>(WB::program(effect), ctx, index, equal_gap_top);
  HS_EXPECT_NEAR(equal_lit_under.alpha, 1.0f, 1e-4f);
  HS_EXPECT_EQ(equal_lit_under.color,
               ctx.palettes[0]->get(equal_gap_top.under_value() * 2.0f).color);
}

/** @brief Ribbons at equal height keep their opacity as their values meet. */
inline void test_shader_chain_palette_equal_height_opacity() {
  using WB = ShaderChainWhiteBox;
  constexpr float TOP_VALUE = 0.6f;
  reset_globals();
  WB::FX effect;
  prepare_palette_gap(effect);
  const ShaderChainParameterWrite TRANSLUCENT[] = {
      {"colorize.mapping-gap", 0.0f},
      {"colorize.value-opacity-low", 0.5f},
      {"colorize.value-opacity-high", 0.5f}};
  HS_EXPECT_EQ(effect.update_parameters(TRANSLUCENT), ParamSetResult::APPLIED);
  const auto index = WB::colorize_index(effect);
  const auto ctx = WB::frame_context(effect);
  WB::program(effect).prepare(ctx);
  const auto alpha_at = [&](float bottom_value, float bottom_coverage) {
    const auto layers = PB::Source::ribbon_layers(
        {math::X_AXIS, 0.0f},
        Pattern::ribbon::compose(TOP_VALUE, 1.0f, bottom_value, bottom_coverage,
                                 0.0f));
    return run_entry<Color4>(WB::program(effect), ctx, index, layers).alpha;
  };
  for (const float coverage : {0.5f, 1.0f}) {
    const float apart = alpha_at(TOP_VALUE - 0.01f, coverage);
    HS_EXPECT_GT(apart, 0.5f);
    for (const float separation : {1.0e-3f, 2.0e-4f, 5.0e-5f, 0.0f})
      HS_EXPECT_NEAR(alpha_at(TOP_VALUE - separation, coverage), apart, 0.01f);
  }
}

/** @brief Knotwork gaps reveal unshadowed strands at crossings. */
inline void test_shader_chain_palette_gap_knotwork() {
  using WB = ShaderChainWhiteBox;
  reset_globals();
  WB::FX effect;
  prepare_palette_gap(effect);
  const auto index = WB::colorize_index(effect);
  const auto ctx = WB::frame_context(effect);
  WB::program(effect).prepare(ctx);

  Pattern::SphereKnotwork::Params knot{};
  knot.solid = static_cast<uint8_t>(Pattern::KnotworkSolid::DODECAHEDRON);
  knot.weave = 1.0f;
  knot.line_thickness = 0.06f;
  knot.line_softness = 0.25f;
  const auto knot_prepared = Pattern::SphereKnotwork::prepare(knot);
  auto knot_cache = std::make_unique<Pattern::SphereKnotwork::MetricCache>();
  const auto &knot_metrics = knot_cache->prepare(knot_prepared);
  PB::LayeredFieldSample core_hit{}, fringe_hit{}, triple_hit{};
  bool found_core = false, found_fringe = false, found_triple = false;
  for (int i = 0; i < 8192 && (!found_core || !found_fringe || !found_triple);
       ++i) {
    const auto v = math::fib_spiral(8192, 0.43f, i);
    const auto layered_s = PB::Source::sample_strands(
        {v, 0.0f}, knot_prepared, &knot_metrics,
        [](float, const auto &fragment) { return fragment.v3; });
    if (!layered_s.has_underlay())
      continue;
    if (!found_triple && layered_s.has_underlay2() &&
        layered_s.under2_coverage() >= 0.5f) {
      const float phase_shift = math::wrap_t(0.25f - layered_s.under2_value());
      const float p0 = math::wrap_t(layered_s.value + phase_shift);
      const float p1 = math::wrap_t(layered_s.under_value() + phase_shift);
      if (p0 > 0.55f && p1 > 0.55f) {
        triple_hit = layered_s;
        found_triple = true;
      }
    }
    const float sep = fabsf(layered_s.value - layered_s.under_value());
    if (sep < 0.35f || sep > 0.65f)
      continue;
    if (!found_core && !layered_s.has_underlay2() &&
        layered_s.coverage >= 0.99f && layered_s.under_coverage() >= 0.9f &&
        layered_s.under_transmission() < 0.2f) {
      core_hit = layered_s;
      found_core = true;
    }
    if (!found_fringe && !layered_s.has_underlay2() &&
        layered_s.coverage > 0.05f && layered_s.coverage < 0.95f &&
        layered_s.under_coverage() >= 0.5f &&
        layered_s.under_transmission() < 0.85f) {
      fringe_hit = layered_s;
      found_fringe = true;
    }
  }
  HS_EXPECT_TRUE(found_core);
  HS_EXPECT_TRUE(found_fringe);
  HS_EXPECT_TRUE(found_triple);
  for (const auto &hit : {core_hit, fringe_hit}) {
    const float phase_shift = math::wrap_t(0.75f - hit.value);
    const ShaderChainParameterWrite shift[] = {
        {"colorize.mapping-phase", phase_shift}};
    HS_EXPECT_EQ(effect.update_parameters(shift), ParamSetResult::APPLIED);
    WB::program(effect).prepare(ctx);
    const auto rendered =
        run_entry<Color4>(WB::program(effect), ctx, index, hit);
    HS_EXPECT_NEAR(rendered.alpha, hit.under_coverage(), 1e-4f);
  }
  if (found_triple) {
    const float phase_shift = math::wrap_t(0.25f - triple_hit.under2_value());
    const ShaderChainParameterWrite shift[] = {
        {"colorize.mapping-phase", phase_shift}};
    HS_EXPECT_EQ(effect.update_parameters(shift), ParamSetResult::APPLIED);
    WB::program(effect).prepare(ctx);
    const auto rendered =
        run_entry<Color4>(WB::program(effect), ctx, index, triple_hit);
    HS_EXPECT_NEAR(rendered.alpha, triple_hit.under2_coverage(), 1e-4f);
  }
}

/** @brief Gap snapshots default legacy widths to zero and modulation preserves transparency. */
inline void test_shader_chain_palette_gap_restore() {
  using WB = ShaderChainWhiteBox;
  reset_globals();
  WB::FX effect;
  prepare_palette_gap(effect);

  auto saved = effect.snapshot();
  auto legacy = saved;
  std::erase_if(legacy.parameters, [](const auto &parameter) {
    return parameter.name == "colorize.mapping-gap";
  });
  HS_EXPECT_EQ(effect.restore_snapshot(legacy),
               ChainSnapshotRestoreResult::APPLIED);
  HS_EXPECT_EQ(WB::color_params(effect).mapping_gap, 0.0f);
  HS_EXPECT_EQ(effect.restore_snapshot(saved),
               ChainSnapshotRestoreResult::APPLIED);
  HS_EXPECT_NEAR(WB::color_params(effect).mapping_gap, 1.0f, 1e-6f);

  WB::ensure_modulation(effect, "lift");
  WB::color_params(effect).mapping_frequency = 1.0f;
  WB::color_params(effect).mapping_gap = 1.0f;
  auto &lift = WB::modulation_params(effect, "lift").modulation;
  lift.enabled = true;
  lift.source = Pattern::SourceKind::DIRECTIONAL_SINE;
  lift.sine.frequency = 0.25f; // unit source at the Y axis
  lift.evaluation = Pattern::Evaluation::DIRECT;
  lift.mechanic = {ColorModulation::Mechanic::POSITIVE_LIGHTNESS_LIFT, 1.0f};
  const auto mod_ctx = WB::frame_context(effect);
  WB::program(effect).prepare(mod_ctx);
  const auto mod_index = WB::colorize_index(effect);
  const auto base_gap = run_entry<PB::ColorSample>(
      WB::program(effect), mod_ctx, mod_index,
      PB::LayeredFieldSample(0.75f, 1.0f, math::Y_AXIS, 0.0f));
  HS_EXPECT_EQ(base_gap.color.alpha, 0.0f);
  const auto lifted_gap = run_entry<PB::ColorSample>(
      WB::program(effect), mod_ctx, mod_index + 1, base_gap);
  HS_EXPECT_GT(lifted_gap.pending_lift, 0.0f);
  HS_EXPECT_EQ(PB::finish_color_sample(lifted_gap).alpha, 0.0f);
}

} // namespace hs_test::shader_chain_tests
