/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file
 * @brief Composed effect module cases. */

#include "core/math/spherical.h"
#include "tests/composed_effect/context.h"

namespace hs_test::composed_effect_tests {

static_assert(
    Pullback::ComposedDetail::qualified<
        Pullback::ParameterResource<"outer_warp", Pullback::WaveShearParams,
                                    Pullback::ResourceKind::WARP>,
        CollidingWarpNames>());
static_assert(
    Pullback::ComposedDetail::qualified<
        Pullback::ParameterResource<"inner_warp", Pullback::VectorNoiseParams,
                                    Pullback::ResourceKind::WARP>,
        CollidingWarpNames>());
static_assert(CoverageFixture::Metadata::COVERAGE ==
              Pullback::ProjectionCoverageMode::WEIGHT);
static_assert(TrackedFixture::Metadata::PATH_TRACKED);
static_assert(CoverageFixture::Metadata::PATH_TRACKED);
static_assert(CoverageFixture::Metadata::OUTER_CAMERA);
static_assert(!Involution<SMALL_W, SMALL_H>::Metadata::OUTER_CAMERA);

/** @brief Direct modulation noise exposes scales beyond the baked-cube limit. */
inline void test_composed_noise_modulation_scale_limits() {
  constexpr float PROBE_SCALE = 20.0f;
  static_assert(Pattern::MAX_BAKED_NOISE_SCALE < PROBE_SCALE &&
                PROBE_SCALE <= Pattern::MAX_NOISE_SCALE);
  for (const auto evaluation :
       {Pattern::Evaluation::DIRECT, Pattern::Evaluation::BAKED_CUBE}) {
    Pullback::Modulation::Config config;
    config.evaluation = evaluation;
    config.noise.scale = PROBE_SCALE;
    const auto fields = Pullback::Modulation::control_fields(config);
    HS_EXPECT_EQ(fields[1].min, Pattern::MIN_NOISE_SCALE);
    HS_EXPECT_EQ(fields[1].max, evaluation == Pattern::Evaluation::DIRECT
                                    ? Pattern::MAX_NOISE_SCALE
                                    : Pattern::MAX_BAKED_NOISE_SCALE);
    HS_EXPECT_EQ(Pullback::Modulation::valid(config),
                 evaluation == Pattern::Evaluation::DIRECT);
  }

  reset_globals();
  AshCloud<SMALL_W, SMALL_H> effect;
  effect.init();
  const auto *scale = effect.getParameters().find("modulation.Pattern Scale");
  HS_EXPECT_TRUE(scale != nullptr);
  if (scale) {
    HS_EXPECT_EQ(scale->max, Pattern::MAX_NOISE_SCALE);
    HS_EXPECT_EQ(
        effect.updateParameter("modulation.Pattern Scale", PROBE_SCALE),
        ParamSetResult::APPLIED);
    HS_EXPECT_EQ(scale->get_requested(), PROBE_SCALE);
  }
}

/** @brief Baked analytic sources inside the cube band stay within the cube's
 * error bound of direct evaluation; beyond the band only direct admits them. */
inline void test_baked_analytic_modulation_error_bound() {
  using namespace Pullback;
  constexpr float BAND = Pattern::MAX_BAKED_AXIAL_FREQUENCY;
  constexpr float ERROR_BOUND = 0.2f;
  constexpr int SAMPLE_COUNT = 4096;
  const auto set_band = [](Modulation::Config &config, float band) {
    config.sine.frequency = band;
    config.interference.frequency = band;
    config.interference.frequency_b = band;
    config.grid.frequency = 0.75f * band;
    config.grid.frequency_b = 0.25f * band;
  };
  for (const auto source : {Pattern::SourceKind::DIRECTIONAL_SINE,
                            Pattern::SourceKind::SPHERE_INTERFERENCE,
                            Pattern::SourceKind::SPHERE_SMOOTH_GRID}) {
    HS_CONTEXT("source", static_cast<int>(source));
    Modulation::Config config;
    config.source = source;
    config.evaluation = Pattern::Evaluation::BAKED_CUBE;
    config.sine.axis = math::Vector(0.36f, 0.48f, 0.8f);
    config.sine.offset = 0.21f;
    config.interference.axis = math::Vector(0.0f, 0.6f, 0.8f);
    config.interference.axis_b = math::Vector(0.8f, 0.0f, -0.6f);
    config.interference.offset_b = 0.37f;
    config.grid.axis = config.interference.axis;
    config.grid.axis_b = config.interference.axis_b;
    config.grid.offset_b = 0.37f;
    set_band(config, BAND);
    HS_EXPECT_TRUE(Modulation::valid(config));
    auto direct_config = config;
    direct_config.evaluation = Pattern::Evaluation::DIRECT;
    HS_EXPECT_EQ(Modulation::control_fields(config)[1].max, BAND);
    HS_EXPECT_EQ(Modulation::control_fields(direct_config)[1].max,
                 Pattern::MAX_AXIAL_FREQUENCY);
    float max_error = 0.0f;
    for (const float phase : {0.0f, 0.29f, 0.71f}) {
      Modulation::State clock = Modulation::init(config);
      clock.phase.phase_turns = phase;
      Modulation::BakedResources<> baked;
      Modulation::BakedResources<false> direct;
      const auto &cube = baked.prepare(config, clock);
      const auto &exact = direct.prepare(direct_config, clock);
      HS_EXPECT_TRUE(cube.evaluate == Modulation::sample_cube &&
                     cube.cube.active);
      HS_EXPECT_EQ(baked.bake_generation, 1u);
      for (int index = 0; index < SAMPLE_COUNT; ++index) {
        const auto d = Pattern::SphereDirection::from(
            math::fib_spiral(SAMPLE_COUNT, 0.5f, index));
        max_error = std::max(max_error, fabsf(Modulation::sample(cube, d) -
                                              Modulation::sample(exact, d)));
      }
    }
    HS_EXPECT_LE(max_error, ERROR_BOUND);
    set_band(config, BAND + 0.25f);
    HS_EXPECT_FALSE(Modulation::valid(config));
    set_band(direct_config, BAND + 0.25f);
    HS_EXPECT_TRUE(Modulation::valid(direct_config));
  }
}

/** @brief
 * KaleidoscopeFlowers mirror coordinates meet at the longitude seam across
 * presets and phases.
 */
inline void test_flowers_longitude_seam() {
  using FX = KaleidoscopeFlowers<SMALL_W, SMALL_H>;
  for (size_t preset = 0; preset < FX::PRESET_IDS.size(); ++preset) {
    const auto params = FX::preset(preset).params;
    for (int step = 0; step <= 128; ++step) {
      const auto prepared = Pullback::Warp::prepare(
          params.template get<"inner_warp">(), step / 128.0f);
      for (float latitude : {-1.4f, -0.7f, 0.0f, 0.7f, 1.4f}) {
        const auto left = Pullback::Warp::mirror_tile_coords(
            math::Complex(-math::PI_F, latitude),
            params.template get<"inner_warp">(), prepared);
        const auto right = Pullback::Warp::mirror_tile_coords(
            math::Complex(math::PI_F, latitude),
            params.template get<"inner_warp">(), prepared);
        HS_EXPECT_NEAR(left.re, right.re, 1e-5f);
        HS_EXPECT_NEAR(left.im, right.im, 1e-5f);
      }
    }
  }
}

/// The first frame reuses the generated palette baked at initialization.
inline void test_initial_palette_generation() {
  reset_globals();
  AlienBrain<SMALL_W, SMALL_H> effect;
  effect.init();
  const auto initial = ComposedFrameWhiteBox::palette_generation(effect);
  effect.draw_frame();
  HS_EXPECT_EQ(ComposedFrameWhiteBox::palette_generation(effect), initial);
}

/**
 * @brief AlienBrain holds its first preset for PRESET_DWELL_FRAMES, then
 * advances to preset 1.
 */
inline void test_alien_brain_preset_dwell() {
  using FX = AlienBrain<SMALL_W, SMALL_H>;
  reset_globals();
  FX effect;
  effect.init();

  HS_EXPECT_EQ(effect.getPresetIndex(), size_t(0));
  run_frames(effect, FX::PRESET_DWELL_FRAMES - 1);
  HS_EXPECT_EQ(effect.getPresetIndex(), size_t(0));

  run_frames(effect, 1);
  HS_EXPECT_EQ(effect.getPresetIndex(), size_t(1));
}

/**
 * @brief Pins exact endpoints and weighted coordinates during mapping crossfades.
 */
inline void test_palette_mapping_crossfade() {
  using namespace Pullback::Color;
  constexpr float PHASE = 0.2f;
  const auto LINEAR = PaletteMappingWeights::single(PaletteMapping::LINEAR);
  const auto CUP = PaletteMappingWeights::single(PaletteMapping::CUP);
  for (const float progress : {0.0f, 1.0f}) {
    const auto weights = PaletteMappingWeights::lerp(LINEAR, CUP, progress);
    const auto MAPPING =
        progress == 0.0f ? PaletteMapping::LINEAR : PaletteMapping::CUP;
    HS_EXPECT_EQ(weights.exact, static_cast<uint8_t>(MAPPING));
    HS_EXPECT_EQ(palette_mapping_coordinate(PHASE, weights, 1.0f, 0.0f),
                 palette_mapping_coordinate(PHASE, MAPPING, 1.0f, 0.0f));
  }
  const auto MIDPOINT = PaletteMappingWeights::lerp(LINEAR, CUP, 0.5f);
  HS_EXPECT_EQ(MIDPOINT.exact, 0xff);
  HS_EXPECT_NEAR(palette_mapping_coordinate(PHASE, MIDPOINT, 1.0f, 0.0f),
                 0.5f * PHASE + 0.5f * math::unit_cup(PHASE), 1e-6f);
  const auto BELL = PaletteMappingWeights::single(PaletteMapping::BELL);
  HS_EXPECT_NEAR(
      palette_mapping_coordinate(
          PHASE, PaletteMappingWeights::lerp(CUP, BELL, 0.5f), 1.0f, 0.0f),
      0.5f, 1e-6f);
  const auto UNCHANGED = PaletteMappingWeights::lerp(CUP, CUP, 0.3f);
  HS_EXPECT_EQ(UNCHANGED.exact, CUP.exact);
  HS_EXPECT_TRUE(UNCHANGED.values == CUP.values);
}

/** @brief Zero gap preserves the original coordinates and full alpha. */
inline void test_palette_mapping_gap_zero() {
  using namespace Pullback::Color;
  const auto LINEAR = PaletteMappingWeights::single(PaletteMapping::LINEAR);
  for (const float v : {0.0f, 0.125f, 0.5f, 0.875f, 1.0f}) {
    const auto zero = palette_mapping_sample(v, LINEAR, 1.0f, 0.0f, 0.0f);
    HS_EXPECT_EQ(zero.coordinate,
                 palette_mapping_coordinate(v, LINEAR, 1.0f, 0.0f));
    HS_EXPECT_EQ(zero.alpha, 1.0f);
    HS_EXPECT_EQ(palette_mapping_gap_alpha(v, 1.0f, 0.0f, 0.0f), 1.0f);
  }
}

/** @brief Fit mode compresses the gradient into each lit run. */
inline void test_palette_mapping_gap_fit() {
  using namespace Pullback::Color;
  const auto LINEAR = PaletteMappingWeights::single(PaletteMapping::LINEAR);
  const auto REVERSE = PaletteMappingWeights::single(PaletteMapping::REVERSE);
  const auto BELL = PaletteMappingWeights::single(PaletteMapping::BELL);
  constexpr float GAP = 1.0f;
  const auto mid = palette_mapping_sample(0.25f, LINEAR, 1.0f, 0.0f, GAP);
  HS_EXPECT_NEAR(mid.coordinate, 0.5f, 1e-6f);
  HS_EXPECT_EQ(mid.alpha, 1.0f);

  const auto in_gap = palette_mapping_sample(0.75f, LINEAR, 1.0f, 0.0f, GAP);
  HS_EXPECT_EQ(in_gap.alpha, 0.0f);
  HS_EXPECT_EQ(palette_mapping_gap_alpha(0.25f, 1.0f, 0.0f, GAP), 1.0f);
  HS_EXPECT_EQ(palette_mapping_gap_alpha(0.75f, 1.0f, 0.0f, GAP), 0.0f);

  const auto rev = palette_mapping_sample(0.125f, REVERSE, 1.0f, 0.0f, GAP);
  HS_EXPECT_NEAR(rev.coordinate, 0.75f, 1e-6f);
  HS_EXPECT_EQ(rev.alpha, 1.0f);

  const auto bell = palette_mapping_sample(0.25f, BELL, 1.0f, 0.0f, GAP);
  HS_EXPECT_NEAR(bell.coordinate, 1.0f, 1e-6f);
  HS_EXPECT_EQ(bell.alpha, 1.0f);

  const auto repeated = palette_mapping_sample(0.625f, LINEAR, 2.0f, 0.0f, GAP);
  HS_EXPECT_NEAR(repeated.coordinate, 0.5f, 1e-6f);
  HS_EXPECT_EQ(repeated.alpha, 1.0f);
  HS_EXPECT_EQ(palette_mapping_gap_alpha(0.875f, 2.0f, 0.0f, GAP), 0.0f);

  const auto wide = palette_mapping_sample(0.125f, LINEAR, 1.0f, 0.0f, 3.0f);
  HS_EXPECT_NEAR(wide.coordinate, 0.5f, 1e-6f);
  HS_EXPECT_EQ(wide.alpha, 1.0f);
  HS_EXPECT_EQ(palette_mapping_gap_alpha(0.5f, 1.0f, 0.0f, 3.0f), 0.0f);

  const auto max_gap_lit = palette_mapping_sample(
      0.5f / (1.0f + ColorControls::MAX_MAPPING_GAP), LINEAR, 1.0f, 0.0f,
      ColorControls::MAX_MAPPING_GAP);
  HS_EXPECT_NEAR(max_gap_lit.coordinate, 0.5f, 1e-6f);
  HS_EXPECT_EQ(max_gap_lit.alpha, 1.0f);
  HS_EXPECT_EQ(palette_mapping_gap_alpha(0.5f, 1.0f, 0.0f,
                                         ColorControls::MAX_MAPPING_GAP),
               0.0f);
}

/** @brief Gap edges fade smoothly even when the gap is narrow. */
inline void test_palette_mapping_gap_edge_fades() {
  using namespace Pullback::Color;
  const auto LINEAR = PaletteMappingWeights::single(PaletteMapping::LINEAR);
  constexpr float GAP = 1.0f;
  const auto start = palette_mapping_sample(0.0f, LINEAR, 1.0f, 0.0f, GAP);
  HS_EXPECT_EQ(start.coordinate, 0.0f);
  HS_EXPECT_EQ(start.alpha, 0.0f);

  const auto fade_in = palette_mapping_sample(0.0375f, LINEAR, 1.0f, 0.0f, GAP);
  HS_EXPECT_NEAR(fade_in.coordinate, 0.075f, 1e-6f);
  HS_EXPECT_NEAR(fade_in.alpha, math::quintic_kernel(0.5f), 1e-6f);

  const auto fade_out =
      palette_mapping_sample(0.4625f, LINEAR, 1.0f, 0.0f, GAP);
  HS_EXPECT_NEAR(fade_out.coordinate, 0.925f, 1e-6f);
  HS_EXPECT_NEAR(fade_out.alpha, math::quintic_kernel(0.5f), 1e-6f);

  const auto tiny = palette_mapping_sample(0.05f, LINEAR, 1.0f, 0.0f, 0.02f);
  HS_EXPECT_EQ(tiny.alpha, 1.0f);
  const auto tiny_edge =
      palette_mapping_sample(0.01f / 1.02f, LINEAR, 1.0f, 0.0f, 0.02f);
  HS_EXPECT_NEAR(tiny_edge.alpha, math::quintic_kernel(0.5f), 1e-5f);
}

/** @brief Phase offsets move the gap continuously across the loop seam. */
inline void test_palette_mapping_gap_offset() {
  using namespace Pullback::Color;
  const auto LINEAR = PaletteMappingWeights::single(PaletteMapping::LINEAR);
  const auto BELL = PaletteMappingWeights::single(PaletteMapping::BELL);
  constexpr float GAP = 1.0f;
  for (const float gap : {0.5f, 1.0f, 3.0f, ColorControls::MAX_MAPPING_GAP}) {
    const float offset = 0.29f / (1.0f + gap);
    const auto at_zero = palette_mapping_sample(0.0f, BELL, 1.0f, offset, gap);
    const auto at_end =
        palette_mapping_sample(1.0f - 1e-4f, BELL, 1.0f, offset, gap);
    HS_EXPECT_EQ(at_zero.alpha, 1.0f);
    HS_EXPECT_NEAR(at_zero.coordinate, at_end.coordinate, 2e-3f);
    HS_EXPECT_NEAR(at_zero.alpha, at_end.alpha, 2e-2f);
  }

  const auto shifted_gap =
      palette_mapping_sample(0.25f, LINEAR, 1.0f, 0.5f, GAP);
  HS_EXPECT_EQ(shifted_gap.alpha, 0.0f);
  const auto shifted_lit =
      palette_mapping_sample(0.75f, LINEAR, 1.0f, 0.5f, GAP);
  HS_EXPECT_NEAR(shifted_lit.coordinate, 0.5f, 1e-6f);
  HS_EXPECT_EQ(shifted_lit.alpha, 1.0f);
}

/** @brief Mask mode preserves cycle coordinates while applying gap alpha. */
inline void test_palette_mapping_gap_mask() {
  using namespace Pullback::Color;
  const auto LINEAR = PaletteMappingWeights::single(PaletteMapping::LINEAR);
  constexpr float GAP = 1.0f;
  const auto mask_mid = palette_mapping_sample(0.25f, LINEAR, 1.0f, 0.0f, GAP,
                                               PaletteGapMode::MASK);
  HS_EXPECT_NEAR(mask_mid.coordinate, 0.25f, 1e-6f);
  HS_EXPECT_EQ(mask_mid.alpha, 1.0f);
  const auto mask_gap = palette_mapping_sample(0.75f, LINEAR, 1.0f, 0.0f, GAP,
                                               PaletteGapMode::MASK);
  HS_EXPECT_EQ(mask_gap.alpha, 0.0f);
}

/** @brief The comet profile has a short leading fade and a long trailing fade. */
inline void test_palette_mapping_gap_comet() {
  using namespace Pullback::Color;
  const auto LINEAR = PaletteMappingWeights::single(PaletteMapping::LINEAR);
  constexpr float GAP = 1.0f;
  const auto comet_head =
      palette_mapping_sample(0.0125f, LINEAR, 1.0f, 0.0f, GAP,
                             PaletteGapMode::FIT, PaletteGapProfile::COMET);
  HS_EXPECT_NEAR(comet_head.alpha, math::quintic_kernel(0.5f), 1e-6f);
  const auto comet_body =
      palette_mapping_sample(0.15f, LINEAR, 1.0f, 0.0f, GAP,
                             PaletteGapMode::FIT, PaletteGapProfile::COMET);
  HS_EXPECT_EQ(comet_body.alpha, 1.0f);
  const auto comet_tail =
      palette_mapping_sample(0.3625f, LINEAR, 1.0f, 0.0f, GAP,
                             PaletteGapMode::FIT, PaletteGapProfile::COMET);
  HS_EXPECT_NEAR(comet_tail.alpha, math::quintic_kernel(0.5f), 1e-6f);
}

/** @brief The pulse profile peaks at the run midpoint. */
inline void test_palette_mapping_gap_pulse() {
  using namespace Pullback::Color;
  const auto LINEAR = PaletteMappingWeights::single(PaletteMapping::LINEAR);
  constexpr float GAP = 1.0f;
  const auto pulse_rise =
      palette_mapping_sample(0.125f, LINEAR, 1.0f, 0.0f, GAP,
                             PaletteGapMode::FIT, PaletteGapProfile::PULSE);
  HS_EXPECT_NEAR(pulse_rise.alpha, math::quintic_kernel(0.5f), 1e-6f);
  const auto pulse_peak =
      palette_mapping_sample(0.25f, LINEAR, 1.0f, 0.0f, GAP,
                             PaletteGapMode::FIT, PaletteGapProfile::PULSE);
  HS_EXPECT_EQ(pulse_peak.alpha, 1.0f);
  const auto pulse_fall =
      palette_mapping_sample(0.375f, LINEAR, 1.0f, 0.0f, GAP,
                             PaletteGapMode::FIT, PaletteGapProfile::PULSE);
  HS_EXPECT_NEAR(pulse_fall.alpha, math::quintic_kernel(0.5f), 1e-6f);
}

/** @brief Fractional repeats stretch the palette across the field. */
inline void test_palette_mapping_gap_fractional_repeats() {
  using namespace Pullback::Color;
  const auto LINEAR = PaletteMappingWeights::single(PaletteMapping::LINEAR);
  constexpr float GAP = 1.0f;
  const auto stretched =
      palette_mapping_sample(0.5f, LINEAR, 0.5f, 0.0f, GAP, PaletteGapMode::FIT,
                             PaletteGapProfile::SYMMETRIC);
  HS_EXPECT_NEAR(stretched.coordinate, 0.5f, 1e-6f);
  HS_EXPECT_EQ(stretched.alpha, 1.0f);
  const auto min_freq = palette_mapping_sample(
      0.5f, LINEAR, ColorControls::MIN_MAPPING_FREQUENCY, 0.0f, 0.0f);
  HS_EXPECT_NEAR(min_freq.coordinate, 0.0625f, 1e-6f);
  HS_EXPECT_EQ(min_freq.alpha, 1.0f);
}

/** @brief Every composed effect defaults to blanking displayed columns. */
inline void test_composed_strobe_roster() {
#define HS_COMPOSED_STROBE(name)                                               \
  {                                                                            \
    HS_CONTEXT(#name);                                                         \
    reset_globals();                                                           \
    name<SMALL_W, SMALL_H> effect;                                             \
    HS_EXPECT_TRUE(effect.strobe_columns());                                   \
  }
  HS_SHADER_PRODUCT_GROUP(HS_COMPOSED_STROBE)
#undef HS_COMPOSED_STROBE
}

/** @brief The typed AshCloud lens matches the dodecahedral lens. */
inline void test_ash_cloud_dodecahedral_lens() {
  struct Frame {
    struct Temporal {
      float fraction;
    } temporal;
  };
  for (const auto &view : {math::X_AXIS, -math::Y_AXIS, math::Z_AXIS,
                           math::Vector(-0.3f, 0.4f, -0.5f).normalized()}) {
    const auto expected = lenses::dodecahedral_kaleidoscope_lens(view);
    for (float fraction : {0.0f, 1.0f}) {
      const auto actual = Pullback::Lens::DodecahedralTableKaleidoscope::apply(
          view, Frame{{fraction}});
      HS_EXPECT_EQ(actual.x, expected.x);
      HS_EXPECT_EQ(actual.y, expected.y);
      HS_EXPECT_EQ(actual.z, expected.z);
    }
  }
}

static_assert(Involution<SMALL_W, SMALL_H>::authored_instance("source") ==
              "sample");

/** @brief Maximum per-channel difference for document parity.
 * @tparam FX Effect type under test. */
template <typename FX>
inline constexpr int PARITY_CHANNEL_TOLERANCE = DOCUMENT_CHANNEL_TOLERANCE;
/// Involution keeps single-step tolerance under fast math.
template <>
inline constexpr int PARITY_CHANNEL_TOLERANCE<Involution<SMALL_W, SMALL_H>> = 1;
/// LiquidWindows keeps single-step tolerance under fast math.
template <>
inline constexpr int PARITY_CHANNEL_TOLERANCE<LiquidWindows<SMALL_W, SMALL_H>> =
    1;
/// Iridescence keeps single-step tolerance under fast math.
template <>
inline constexpr int PARITY_CHANNEL_TOLERANCE<Iridescence<SMALL_W, SMALL_H>> =
    1;
/// CosmicEyeball keeps single-step tolerance under fast math.
template <>
inline constexpr int PARITY_CHANNEL_TOLERANCE<CosmicEyeball<SMALL_W, SMALL_H>> =
    1;
/// KaleidoscopeHexOil keeps single-step tolerance under fast math.
template <>
inline constexpr int
    PARITY_CHANNEL_TOLERANCE<KaleidoscopeHexOil<SMALL_W, SMALL_H>> = 1;
/// KaleidoscopeSmooth keeps single-step tolerance under fast math.
template <>
inline constexpr int
    PARITY_CHANNEL_TOLERANCE<KaleidoscopeSmooth<SMALL_W, SMALL_H>> = 1;
/// RiverStones keeps single-step tolerance under fast math.
template <>
inline constexpr int PARITY_CHANNEL_TOLERANCE<RiverStones<SMALL_W, SMALL_H>> =
    1;

/** @brief Maximum opacity difference for document parity.
 * @tparam FX Effect type under test. */
template <typename FX> inline constexpr float PARITY_ALPHA_TOLERANCE = 1e-6f;
#if HS_TEST_FAST_MATH
/// KaleidoscopeMelt opacity tolerance under fast math.
template <>
inline constexpr float
    PARITY_ALPHA_TOLERANCE<KaleidoscopeMelt<SMALL_W, SMALL_H>> = 2e-6f;
#endif

/** @brief Compares a product's typed and document-built rendering.
 * @tparam FX Effect type under test.
 */
template <typename FX> inline void document_render_parity() {
  for (size_t index = 0; index < FX::PRESET_IDS.size(); ++index)
    composed_chain_tests::verify_export<FX>(index, PARITY_CHANNEL_TOLERANCE<FX>,
                                            PARITY_ALPHA_TOLERANCE<FX>);
}

/** @brief GridWorms parity uses its own camera and column-time comparison. */
template <> inline void document_render_parity<GridWorms<SMALL_W, SMALL_H>>() {}

/** @brief Product pixels match the authored document-built chains. */
inline void test_product_document_pipelines() {
#define HS_DOCUMENT_RENDER_PARITY(name)                                        \
  {                                                                            \
    HS_CONTEXT(#name);                                                         \
    document_render_parity<name<SMALL_W, SMALL_H>>();                          \
  }
  HS_SHADER_PRODUCT_GROUP(HS_DOCUMENT_RENDER_PARITY)
#undef HS_DOCUMENT_RENDER_PARITY
}
} // namespace hs_test::composed_effect_tests
