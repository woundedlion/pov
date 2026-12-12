/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file
 * @brief Cached modulation test cases. */

#include "tests/pullback/color/fixture.h"
#include "core/render/pullback/stationary_cubic_noise.h"

namespace hs_test::pullback_tests {

/** @brief Terminal palettes match the deferred path at and between endpoints. */
inline void test_pullback_terminal_palette() {
  using namespace Pullback;
  using Policy = Color::GeneratedPalette<LabPaletteProvider>;
  TemporalPalettes<BakedPalette::required_arena_bytes()> palettes;
  palettes.bake(CoordinatePalette{1.0f},
                ConstantPalette{Color4(Pixel(32000, 44000, 13000), 0.6f)});
  PaletteFrame frame;
  palettes.bind(frame);
  const auto check_group = [&]<CodeEmission Emission>() {
    using TransferStage = Stage::Transfer<Transfer::Ridge>;
    using PaletteStage = Stage::Colorize<Policy>;
    using Group = Detail::BoundPlaced<Emission, PaletteBinding, TransferStage>;
    using PaletteGroup =
        Detail::BoundPlaced<Emission, PaletteBinding, PaletteStage>;
    using TransferNode = TransferStage::Bind<PaletteBinding>;
    using PaletteNode = PaletteStage::Bind<PaletteBinding>;
    LayeredFieldSample sample{0.4f, 0.45f, math::Y_AXIS, 0.37f};
    sample.set_underlay(0.31f, 0.75f);
    const auto field =
        TransferNode::run(sample, frame, TransferNode::prepare(frame));
    const auto grouped = Group::run(sample, frame, Group::prepare(frame));
    HS_EXPECT_TRUE(grouped.has_underlay());
    const auto prepared = PaletteGroup::prepare(frame);
    for (bool previous : {false, true}) {
      const auto expected = PaletteNode::run_endpoint(
          field, frame, std::get<0>(prepared), previous);
      const auto actual =
          previous ? PaletteGroup::run_endpoint(grouped, frame, prepared, true)
                   : PaletteGroup::run(grouped, frame, prepared);
      HS_EXPECT_EQ(actual.color.color, expected.color.color);
      HS_EXPECT_EQ(actual.color.alpha, expected.color.alpha);
    }
  };
  check_group.template operator()<CodeEmission::INLINE_ONLY>();
  check_group.template operator()<CodeEmission::OUT_OF_LINE_FLASH>();
  check_group.template operator()<CodeEmission::OUT_OF_LINE_ITCM>();
  for (bool same : {false, true}) {
    for (float t : {0.0f, 0.25f, 0.5f, 0.75f, 1.0f}) {
      frame.temporal.fraction = t;
      auto prepared = Policy::prepare(frame);
      if (same)
        prepared.previous.palette = prepared.current.palette;
      for (auto *state : {&prepared.previous, &prepared.current}) {
        state->mapping =
            Color::PaletteMappingWeights::single(Color::PaletteMapping::BELL);
        state->brightness_envelope = Color::BrightnessEnvelope::ASCENDING;
        state->opacity_low = 0.25f;
      }
      const auto check = [&](const auto &sample) {
        auto pair = Policy::apply_pair(sample, frame, prepared);
        const auto expected = finish_color_sample(
            blend_color_samples(pair.first, pair.second, t));
        const auto actual = Policy::shade_final(sample, t, prepared);
        HS_EXPECT_TRUE(actual.color == expected.color);
        HS_EXPECT_NEAR(actual.alpha, expected.alpha, 1e-6f);
      };
      for (float v : {0.0f, 0.13f, 0.5f, 0.99f, 1.0f}) {
        const FieldSample field{v, 0.45f, math::Y_AXIS, 0.37f};
        check(field);
        LayeredFieldSample layered{field};
        check(layered);
        layered.set_underlay(0.31f, 0.75f);
        check(layered);
      }
    }
  }
}

/** @brief Layered crossings preserve both ribbons through one or two modulations. */
inline void check_layered_modulation() {
  using namespace Pullback;
  using Policy = Color::GeneratedPalette<LabPaletteProvider>;
  using Layer = Stage::Modulate<Color::Modulate<DisplacementLayerProvider>>;
  using Single = Pullback::Pipeline<PaletteBinding, PaletteSampleStage,
                                    Stage::Colorize<Policy>, Layer>;
  using Double = Pullback::Pipeline<PaletteBinding, PaletteSampleStage,
                                    Stage::Colorize<Policy>, Layer, Layer>;
  using One = Detail::PipelineCore<true, PaletteBinding, Single::NodeList>;
  using Two = Detail::PipelineCore<true, PaletteBinding, Double::NodeList>;
  TemporalPalettes<> palettes;
  palettes.bake(CoordinatePalette{1.0f},
                ConstantPalette{Color4(Pixel(32000, 44000, 13000), 1.0f)});
  PaletteLabLut cache;
  cache.bake(palettes.a.view(), palettes.b.view());
  PaletteFrame frame;
  palettes.bind(frame);
  frame.lab = &cache;
  frame.temporal.fraction = 0.5f;
  frame.mechanic = {ColorModulation::Mechanic::OPACITY, 0.4f};
  const auto one = Single::prepare_stages(frame);
  const auto two = Double::prepare(frame);
  const auto column = Double::bind_modulation_stack(two);
  for (float coverage : {0.0f, 0.45f}) {
    LayeredFieldSample field{0.23f, coverage, math::Y_AXIS, 0.37f};
    field.set_underlay(0.81f, 0.75f);
    auto pair = Policy::apply_pair(field, frame, std::get<1>(one));
    const auto check = [&](const Color4 &actual) {
      Color::apply_modulation_in_place(pair.first, std::get<2>(one), true);
      Color::apply_modulation_in_place(pair.second, std::get<2>(one), false);
      const auto expected = finish_color_sample(blend_color_samples(
          pair.first, pair.second, frame.temporal.fraction));
      HS_EXPECT_EQ(actual.color, expected.color);
      HS_EXPECT_NEAR(actual.alpha, expected.alpha, 1e-6f);
    };
    check(One::shade_stage<1>(field, frame, one));
    check(Two::shade_stack<1, true>(field, two.ctx, two.prepared, column));
  }
}

/** @brief Fused cached bases retain canonical hue, opacity and inactive fallbacks. */
inline void test_pullback_fused_cached_modulation() {
  check_layered_modulation();
  using namespace Pullback;
  using Policy = Color::GeneratedPalette<LabPaletteProvider>;
  TemporalPalettes<BakedPalette::required_arena_bytes()> palettes;
  palettes.bake(CoordinatePalette{1.0f},
                ConstantPalette{Color4(Pixel(32000, 44000, 13000), 1.0f)});
  auto &a = palettes.a;
  auto &b = palettes.b;
  auto &arena = palettes.arena;
  BakedPaletteStorage translucent;
  translucent.bake(arena,
                   ConstantPalette{Color4(Pixel(32000, 44000, 13000), 0.6f)});
  PaletteLabLut cache;
  cache.bake(a.view(), b.view());
  PaletteFrame frame;
  palettes.bind(frame);
  Color::ModulationState modulation{
      nullptr,
      nullptr,
      Pattern::SourceKind::DISPLACEMENT,
      {ColorModulation::Mechanic::HUE_ROTATION, 1.5958333f},
      true};
  int cache_hits = 0;
  for (bool active : {false, true})
    for (float fraction : {0.0f, 0.25f, 0.5f, 0.75f, 1.0f})
      for (float value : {0.0f, 0.13f, 0.5f, 0.99f, 1.0f}) {
        frame.lab = active ? &cache : nullptr;
        frame.temporal.fraction = fraction;
        const auto prepared = Policy::prepare(frame);
        const FieldSample field{value, 0.45f, math::Y_AXIS, 0.37f};
        auto pair = Policy::apply_pair(field, frame, prepared);
        Color::apply_modulation_in_place(pair.first, modulation, true);
        Color::apply_modulation_in_place(pair.second, modulation, false);
        const auto canonical =
            blend_color_samples(pair.first, pair.second, fraction);
        const auto actual = Policy::apply_fused_modulation(
            field, frame, prepared, modulation, fraction);
        auto expected = canonical;
        if (actual.has_cached_lab) {
          ++cache_hits;
          HS_EXPECT_TRUE(active && fraction > 0.0f && fraction < 1.0f);
          HS_EXPECT_TRUE(
              Policy::apply_shared_base(field, frame, prepared, expected));
          expected.pending_hue = canonical.pending_hue;
          expected.pending_lift = canonical.pending_lift;
          expected.color.alpha = canonical.color.alpha;
          expected.brightness_gain = canonical.brightness_gain;
        }
        HS_EXPECT_EQ(actual.pending_hue, canonical.pending_hue);
        HS_EXPECT_EQ(actual.pending_lift, canonical.pending_lift);
        HS_EXPECT_EQ(actual.color.alpha, canonical.color.alpha);
        HS_EXPECT_EQ(actual.brightness_gain, canonical.brightness_gain);
        const auto finished = Color::finish(actual);
        const auto expected_value = Color::finish(expected);
        HS_EXPECT_EQ(finished.color, expected_value.color);
        HS_EXPECT_EQ(finished.alpha, expected_value.alpha);
        const auto direct = Policy::shade_fused_modulation(
            field, frame, prepared, modulation, fraction);
        HS_EXPECT_EQ(direct.color, finished.color);
        HS_EXPECT_EQ(direct.alpha, finished.alpha);
      }
  HS_EXPECT_GT(cache_hits, 0);
  cache.bake(a.view(), translucent.view());
  frame.palette = &translucent.view();
  frame.lab = &cache;
  frame.temporal.fraction = 0.5f;
  const auto prepared = Policy::prepare(frame);
  const auto fallback = Policy::apply_fused_modulation(
      FieldSample{0.5f, 0.45f, math::Y_AXIS, 0.37f}, frame, prepared,
      modulation, 0.5f);
  HS_EXPECT_FALSE(fallback.has_cached_lab);
}

/** @brief Direct Lab shading reuses endpoint taps through canonical gamut fallback. */
inline void test_pullback_fused_lab_direct_fallback() {
  using namespace Pullback;
  using Policy = Color::GeneratedPalette<LabPaletteProvider>;
  TemporalPalettes<> palettes;
  palettes.bake(ConstantPalette{Color4(Pixel(1626, 1306, 43097), 1.0f)},
                ConstantPalette{Color4(Pixel(1451, 1516, 42130), 1.0f)});
  auto &a = palettes.a;
  auto &b = palettes.b;
  PaletteLabLut cache;
  cache.active = true;
  std::array<Pixel, HueRotationLutView::SIZE> hue;
  hue.fill(Pixel(111, 222, 333));
  PaletteFrame frame;
  frame.palette = &b.view();
  frame.lab = &cache;
  frame.mechanic = {ColorModulation::Mechanic::HUE_ROTATION, 1.0f};
  static int calls;
  const auto source = [](const Modulation::Prepared &,
                         const Pattern::SphereDirection &) {
    ++calls;
    return 0.9814453125f;
  };
  Modulation::Prepared previous{}, current{};
  previous.evaluate = current.evaluate = source;
  frame.previous_modulation = &previous;
  frame.modulation = &current;
  const auto modulation = PaletteLayerProvider::prepare(frame);
  for (bool guard : {false, true}) {
    cache.nodes.fill(guard ? OKLab{0.431782782f, 0.00217834837f, -0.24565056f}
                           : linear_rgb_to_oklab_fast(0.3f, 0.4f, 0.5f));
    for (bool same_base : {false, true}) {
      frame.temporal.palette = same_base ? &b.view() : &a.view();
      frame.hue_rotation = frame.temporal.hue_rotation =
          same_base ? hue.data() : nullptr;
      for (float fraction : {0.25f, 0.5f, 0.75f}) {
        frame.temporal.fraction = fraction;
        const auto prepared = Policy::prepare(frame);
        const FieldSample FIELD{0.5f, 0.61689651f, math::Y_AXIS, 0.37f};
        const auto carrier = Policy::apply_fused_modulation(
            FIELD, frame, prepared, modulation, fraction);
        HS_EXPECT_EQ(carrier.has_cached_lab, !guard);
        const auto expected = finish_color_sample(carrier);
        calls = 0;
        const auto actual = Policy::shade_fused_modulation(
            FIELD, frame, prepared, modulation, fraction);
        HS_EXPECT_EQ(actual.color, expected.color);
        HS_EXPECT_EQ(actual.alpha, expected.alpha);
        HS_EXPECT_EQ(calls, 2);
        if (guard && same_base)
          HS_EXPECT_EQ(actual.color, hue.front());
      }
    }
  }
}

/** @brief Cached current endpoints sample one live source and retain exact alpha. */
inline void test_pullback_fused_lab_current_endpoint() {
  using namespace Pullback;
  using Policy = Color::GeneratedPalette<LabPaletteProvider>;
  TemporalPalettes<> palettes;
  palettes.bake(ConstantPalette{Color4(Pixel(10000, 40000, 20000), 1.0f)},
                ConstantPalette{Color4(Pixel(1451, 1516, 42130), 1.0f)});
  auto &a = palettes.a;
  auto &b = palettes.b;
  PaletteLabLut cache;
  PaletteFrame frame;
  palettes.bind(frame);
  frame.temporal.fraction = 1.0f;
  frame.lab = &cache;
  frame.mechanic = {ColorModulation::Mechanic::HUE_ROTATION, 1.0f};
  Modulation::Prepared current{};
  current.evaluate = PhaseTurnsSource::evaluate;
  frame.modulation = &current;
  for (bool guard : {false, true}) {
    cache.bake(a.view(), b.view());
    if (guard)
      cache.nodes.fill({0.431782782f, 0.00217834837f, -0.24565056f});
    for (float scalar : {-0.125f, 0.0f, 0.13f, 0.9814453125f}) {
      current.state.phase.phase_turns = scalar;
      const auto modulation = PaletteLayerProvider::prepare(frame);
      const auto prepared = Policy::prepare(frame);
      for (float coverage : {0.0f, 0.5f, 1.0f}) {
        const FieldSample field{0.5f, coverage, math::Y_AXIS, 0.0f};
        const auto reference = Policy::apply_fused_modulation(
            field, frame, prepared, modulation, 1.0f);
        const auto expected = finish_color_sample(reference);
        auto cached = reference;
        cached.cached_lab =
            PaletteLabLut::sample(prepared.lab, cached.palette_coordinate);
        cached.has_cached_lab = true;
        Color::restore_cached_palette_base_near_gamut_gate(cached, [] {});
        if (guard && scalar == 0.9814453125f)
          HS_EXPECT_FALSE(cached.has_cached_lab);
        const auto cached_value = finish_color_sample(cached);
        PhaseTurnsSource::calls = 0;
        const auto actual = Policy::shade_fused_modulation(
            field, frame, prepared, modulation, 1.0f);
        HS_EXPECT_EQ(actual.color, cached_value.color);
        HS_EXPECT_EQ(actual.alpha, expected.alpha);
        HS_EXPECT_EQ(PhaseTurnsSource::calls, 1);
        if (!guard) {
          HS_EXPECT_NEAR(actual.color.r, expected.color.r, 2);
          HS_EXPECT_NEAR(actual.color.g, expected.color.g, 2);
          HS_EXPECT_NEAR(actual.color.b, expected.color.b, 2);
        }
      }
      PhaseTurnsSource::calls = 0;
      const auto pixel = LabPalettePipeline::shade(
          math::Y_AXIS, LabPalettePipeline::prepare(frame));
      HS_EXPECT_EQ(PhaseTurnsSource::calls, 1);
      const auto direct = Policy::shade_fused_modulation(
          FieldSample{0.5f, 0.5f, math::Y_AXIS, 0.0f}, frame, prepared,
          modulation, 1.0f);
      HS_EXPECT_EQ(pixel.color, direct.color);
      HS_EXPECT_EQ(pixel.alpha, direct.alpha);
    }
  }
  frame.temporal.fraction = 0.0f;
  frame.previous_modulation = &current;
  const auto prepared_value = Policy::prepare(frame);
  const auto modulation = PaletteLayerProvider::prepare(frame);
  const FieldSample FIELD{0.5f, 0.5f, math::Y_AXIS, 0.0f};
  const auto expected = finish_color_sample(Policy::apply_fused_modulation(
      FIELD, frame, prepared_value, modulation, 0.0f));
  PhaseTurnsSource::calls = 0;
  const auto actual = Policy::shade_fused_modulation(
      FIELD, frame, prepared_value, modulation, 0.0f);
  HS_EXPECT_EQ(actual.color, expected.color);
  HS_EXPECT_EQ(actual.alpha, expected.alpha);
  HS_EXPECT_EQ(PhaseTurnsSource::calls, 1);
}

/** @brief Gamut-gate crossings restore RGB-first color without normal cache fetches. */
inline void test_pullback_cached_gamut_gate_fallback() {
  using namespace Pullback;
  const float NAN_VALUE = std::numeric_limits<float>::quiet_NaN();
  HS_EXPECT_TRUE(
      Color::near_palette_gamut_gate({NAN_VALUE, NAN_VALUE, NAN_VALUE}));
  HS_EXPECT_TRUE(Color::near_palette_gamut_gate({0.0f, 0.2f, 0.5f}));
  HS_EXPECT_FALSE(Color::near_palette_gamut_gate({0.0f, 0.01f, 0.02f}));
  ColorSample canonical{Color4(Pixel(1582, 1359, 42855), 0.61689651f), {}};
  canonical.pending_hue = 0.9814453125f;
  auto cached = canonical;
  cached.color.color = Pixel(0, 0, 0);
  cached.cached_lab = {0.431782782f, 0.00217834837f, -0.24565056f};
  cached.has_cached_lab = true;
  const auto reference = finish_color_sample(canonical);
  const auto unguarded = finish_color_sample(cached);
  auto direct = cached;
  int direct_fetches = 0;
  const auto direct_value = Color::finish_fused_color(direct, [&] {
    ++direct_fetches;
    direct.color.color = canonical.color.color;
    direct.hue_rotation = canonical.hue_rotation;
  });
  HS_EXPECT_EQ(direct_fetches, 1);
  HS_EXPECT_FALSE(direct.has_cached_lab);
  HS_EXPECT_EQ(direct_value.color, reference.color);
  HS_EXPECT_EQ(direct_value.alpha, reference.alpha);
  const Pixel expected_value = reference.color * reference.alpha;
  const Pixel wrong = unguarded.color * unguarded.alpha;
  HS_EXPECT_GT(std::max({std::abs(int(expected_value.r) - wrong.r),
                         std::abs(int(expected_value.g) - wrong.g),
                         std::abs(int(expected_value.b) - wrong.b)}),
               4000);
  int fetches = 0;
  HS_EXPECT_TRUE(
      Color::restore_cached_palette_base_near_gamut_gate(cached, [&] {
        ++fetches;
        cached.color.color = canonical.color.color;
        cached.hue_rotation = canonical.hue_rotation;
      }));
  HS_EXPECT_EQ(fetches, 1);
  HS_EXPECT_FALSE(cached.has_cached_lab);
  const auto guarded = finish_color_sample(cached);
  HS_EXPECT_EQ(guarded.color, reference.color);
  HS_EXPECT_EQ(guarded.alpha, reference.alpha);
  cached.cached_lab = linear_rgb_to_oklab_fast(0.3f, 0.4f, 0.5f);
  cached.has_cached_lab = true;
  cached.pending_hue = 0.0f;
  fetches = 0;
  HS_EXPECT_FALSE(Color::restore_cached_palette_base_near_gamut_gate(
      cached, [&] { ++fetches; }));
  HS_EXPECT_EQ(fetches, 0);
  HS_EXPECT_TRUE(cached.has_cached_lab);
  for (float hue : {0.0f, 0.13f, 0.5f, 0.9814453125f})
    for (float lift : {0.0f, 0.4f, 1.0f})
      for (float gain : {0.0f, 0.3f, 1.0f})
        for (auto lab : {linear_rgb_to_oklab_fast(0.3f, 0.4f, 0.5f),
                         OKLab{0.5f, 0.3f, -0.3f}}) {
          cached.cached_lab = lab;
          cached.pending_hue = hue;
          cached.pending_lift = lift;
          cached.brightness_gain = gain;
          cached.has_cached_lab = true;
          auto expected = cached;
          int reference_fetches = 0;
          Color::restore_cached_palette_base_near_gamut_gate(expected, [&] {
            ++reference_fetches;
            expected.color.color = canonical.color.color;
          });
          const auto finished = finish_color_sample(expected);
          int actual_fetches = 0;
          const auto fast = Color::finish_fused_color(cached, [&] {
            ++actual_fetches;
            cached.color.color = canonical.color.color;
          });
          HS_EXPECT_EQ(fast.color, finished.color);
          HS_EXPECT_EQ(fast.alpha, finished.alpha);
          HS_EXPECT_EQ(actual_fetches, reference_fetches);
          HS_EXPECT_EQ(cached.has_cached_lab, expected.has_cached_lab);
        }
}

/** @brief Opaque cached palette endpoints. */
struct OpaqueLabPaletteProvider : LabPaletteProvider {
  /** @brief Opacity at the low endpoint. @return One. */
  static float opacity_low(const PaletteFrame &) { return 1.0f; }
  /** @brief Opacity at the high endpoint. @return One. */
  static float opacity_high(const PaletteFrame &) { return 1.0f; }
};
/** @brief Field stage with partial coverage and a displacement scalar. */
struct PartialCoverageStage
    : Pullback::Stage::Contract<PartialCoverageStage, Pullback::SphereSample,
                                Pullback::FieldSample> {
  using Policies = std::tuple<>;                 ///< No policies.
  static constexpr float COVERAGE = 0.61689651f; ///< Field coverage.
  /** @brief Field sample at a direction.
   * @tparam B Pipeline binding.
   * @param input Sphere sample.
   * @return Partially covered field sample. */
  template <typename B>
  static Pullback::FieldSample run(const Pullback::SphereSample &input,
                                   const PaletteFrame &,
                                   const Pullback::NoPrepared &) {
    return {0.5f, COVERAGE, input.dir, input.path_length};
  }
};

/** @brief Cached palette with a test-selected brightness envelope. */
struct EnvelopeLabPaletteProvider : OpaqueLabPaletteProvider {
  /// Envelope the test selects.
  inline static auto envelope = Pullback::Color::BrightnessEnvelope::NONE;
  /** @brief Brightness envelope. @return The selected envelope. */
  static auto brightness_envelope(const PaletteFrame &) { return envelope; }
  /** @brief Envelope floor. @return The floor. */
  static float brightness_bottom(const PaletteFrame &) { return 0.25f; }
  /** @brief Envelope ceiling. @return The ceiling. */
  static float brightness_top(const PaletteFrame &) { return 1.0f; }
};
/** @brief Cached palette whose brightness gain is always one. */
struct UnitLabPaletteProvider : OpaqueLabPaletteProvider {
  static constexpr bool UNIT_BRIGHTNESS = true; ///< Gain is one.
};
/** @brief Phase layer reading a test-owned state.
 * @tparam SLOT Layer position in its pipeline. */
template <int SLOT> struct SlotPhaseLayerProvider : PhaseLayerProvider {
  /// State the test owns.
  inline static const Pullback::Color::PhaseModulationState *state = nullptr;
  /** @brief Layer state for a frame. @return A copy of #state. */
  static Pullback::Color::PhaseModulationState prepare(const PaletteFrame &) {
    return *state;
  }
};

/** @brief Interval palette cache tier. */
enum class GateCacheTier : uint8_t { LAB, LAB_RGB, LAB_RGB_MIDPOINT };

/** @brief Cached blue palette interval whose hue-rotated base nears the gamut
 * gate. */
struct CachedGateFixture {
  static constexpr int FRACTIONS = 24; ///< Interior interval columns.
  static constexpr int SCALARS = 129;  ///< Scalars per sweep.
  static constexpr float GATE_HUE = 0.9814453125f; ///< Gate-crossing hue.
  TemporalPalettes<> palettes;                     ///< Interval palettes.
  PaletteLabLut cache;                             ///< LAB tier.
  PaletteRgbHueLut rgb;                            ///< RGB hue tier.
  PaletteRgbHueLutImpl<true> midpoint; ///< RGB hue tier with midpoints.
  PaletteFrame frame;                  ///< Frame over the cached interval.

  /** @param tier Cache tier opted into by the effect.
   * @param lifted Whether a layer lifts lightness, which leaves the interval
   * without RGB hue tables. */
  CachedGateFixture(GateCacheTier tier, bool lifted) {
    palettes.bake(ConstantPalette{Color4(Pixel(1626, 1306, 43097), 1.0f)},
                  ConstantPalette{Color4(Pixel(1451, 1516, 42130), 1.0f)});
    cache.bake(palettes.a.view(), palettes.b.view());
    if (!lifted && tier == GateCacheTier::LAB_RGB)
      rgb.bake(cache);
    if (!lifted && tier == GateCacheTier::LAB_RGB_MIDPOINT)
      midpoint.bake(cache);
    HS_EXPECT_EQ(cache.rgb_nodes != nullptr,
                 !lifted && tier != GateCacheTier::LAB);
    palettes.bind(frame);
    frame.lab = &cache;
  }
  CachedGateFixture(const CachedGateFixture &) = delete;
  CachedGateFixture &operator=(const CachedGateFixture &) = delete;

  /** @param column Column index in [0, FRACTIONS].
   * @return Column endpoint weight; the last column ends the interval. */
  static float fraction(int column) {
    return column == FRACTIONS ? 1.0f : (column + 0.5f) / FRACTIONS;
  }
};

/** @brief One sweep of the displacement scalar driving every layer. */
struct GateSweep {
  float center; ///< Middle scalar.
  float step;   ///< Scalar spacing.
  float amount; ///< Hue turns, or the swept mechanic's strength.
  float lift;   ///< Lift per unit positive scalar of a phase lift layer.

  /** @param index Sweep index. @return Displacement scalar. */
  float scalar(int index) const {
    return center + (index - CachedGateFixture::SCALARS / 2) * step;
  }
};

/// Displacement scalar whose unit hue rotation reaches the gate hue.
inline constexpr float GATE_SCALAR = CachedGateFixture::GATE_HUE - 1.0f;

/** @brief Channel errors of one shading path against canonical colors. */
struct ModulationErrors {
  FrameErrorStats straight; ///< Straight-alpha channel gaps.
  uint32_t framebuffer = 0; ///< Worst premultiplied channel gap.

  /** @param actual Shaded color. @param expected Canonical color. */
  void add(const Color4 &actual, const Color4 &expected) {
    HS_EXPECT_EQ(actual.alpha, expected.alpha);
    straight = compare_buffers(std::span(&expected.color, 1),
                               std::span(&actual.color, 1), straight);
    framebuffer = std::max<uint32_t>(
        framebuffer, max_channel_gap(actual.color * actual.alpha,
                                     expected.color * expected.alpha));
  }

  /** @param label Configuration name. @param path Path index. */
  void expect_within_bounds(const char *label, size_t path) const {
    const auto &limits = Pullback::Color::MODULATION_LUT_METRICS;
    const double mean = straight.mean_absolute_error();
    std::printf("  %s path=%zu max=%u mean=%.3f framebuffer=%u\n", label, path,
                straight.max_absolute_error, mean, framebuffer);
    HS_EXPECT_GT(straight.compared_pixels, size_t{0});
    HS_EXPECT_LE(float(straight.max_absolute_error), limits[0].limit);
    HS_EXPECT_LE(mean, limits[1].limit);
    HS_EXPECT_LE(float(framebuffer), limits[2].limit);
  }
};

/** @brief Tests whether a carrier's cached hue- and lift-adjusted base nears
 * the gamut gate.
 * @param sample Deferred carrier.
 * @param base Cached interval rows.
 * @return Whether the base nears the gate. */
inline bool near_cached_gate(const Pullback::ColorSample &sample,
                             const PaletteLabTimeView &base) {
  return Pullback::Color::near_palette_gamut_gate(
      oklab_to_linear_rgb(Pullback::Color::rotated_palette_lab(
          PaletteLabLut::sample(base, sample.palette_coordinate),
          sample.pending_hue, sample.pending_lift)));
}

/** @brief Finishing routes taken by cached carriers. */
struct CachedRoutes {
  int rgb = 0;      ///< Unlifted carriers over RGB hue tables.
  int table = 0;    ///< Carriers left to finish through RGB hue tables.
  int settled = 0;  ///< RGB hue-table colors finished under a gain.
  int lab = 0;      ///< Carriers finishing from their OKLab base.
  int restored = 0; ///< OKLab carriers restored to the canonical base.
  int near = 0;     ///< OKLab carriers beside the gamut gate.

  /** @brief Classifies a carrier after its layers and gamut-gate restore.
   * @param carrier Deferred carrier.
   * @param over_rgb_tables Whether the carrier stays over RGB hue tables.
   * @param unit Whether its brightness gain is one.
   * @param base Cached interval rows. */
  void add(const Pullback::ColorSample &carrier, bool over_rgb_tables,
           bool unit, const PaletteLabTimeView &base) {
    if (over_rgb_tables) {
      ++rgb;
      if (unit)
        table += carrier.has_cached_lab && carrier.cached_rgb;
      else
        settled += !carrier.has_cached_lab && !carrier.cached_rgb &&
                   carrier.pending_hue == 0.0f &&
                   carrier.brightness_gain == 1.0f;
      return;
    }
    lab += carrier.has_cached_lab && !carrier.cached_rgb;
    restored += !carrier.has_cached_lab;
    near += near_cached_gate(carrier, base);
  }

  /** @param label Configuration name. @param samples Carriers classified.
   * @param unit Whether every brightness gain is one. */
  void expect_complete(const char *label, int samples, bool unit) const {
    std::printf("  %s rgb=%d table=%d settled=%d lab=%d near=%d restored=%d\n",
                label, rgb, table, settled, lab, near, restored);
    HS_EXPECT_EQ(unit ? table : settled, rgb);
    HS_EXPECT_EQ(lab + restored, samples - rgb);
    HS_EXPECT_EQ(restored, near);
  }
};

/** @brief Names a shading configuration.
 * @param buffer Destination.
 * @param path Shading path family.
 * @param provider Palette provider name.
 * @param tier Cache tier.
 * @param layers Layer composition.
 * @return `buffer`. */
template <size_t N>
inline const char *composition_label(char (&buffer)[N], const char *path,
                                     const char *provider, GateCacheTier tier,
                                     const char *layers) {
  static constexpr const char *TIERS[] = {"lab", "lab_rgb", "lab_rgb_mid"};
  std::snprintf(buffer, N, "%s %s %s %s", path, provider,
                TIERS[static_cast<int>(tier)], layers);
  return buffer;
}

/** @brief Expects a cached phase tail of hue and optional lift layers to
 * match canonical shading within the modulation bounds, finishing through the
 * RGB hue tables exactly when no lift applies.
 * @tparam Provider Palette provider.
 * @tparam LIFT Whether a lightness-lift layer follows the hue layer.
 * @param provider Provider name.
 * @param tier Cache tier. */
template <typename Provider, bool LIFT>
inline void expect_cached_phase_composition(const char *provider,
                                            GateCacheTier tier) {
  using namespace Pullback;
  using Policy = Color::GeneratedPalette<Provider>;
  using Hue = Color::Modulate<SlotPhaseLayerProvider<0>>;
  using Lift = Color::Modulate<SlotPhaseLayerProvider<1>>;
  using Pipeline = std::conditional_t<
      LIFT,
      Pullback::Pipeline<PaletteBinding, PartialCoverageStage,
                         Stage::Colorize<Policy>, Stage::Modulate<Hue>,
                         Stage::Modulate<Lift>>,
      Pullback::Pipeline<PaletteBinding, PartialCoverageStage,
                         Stage::Colorize<Policy>, Stage::Modulate<Hue>>>;
  using Core =
      Detail::PipelineCore<true, PaletteBinding, typename Pipeline::NodeList>;
  static_assert(Core::template shared_phase_base_supported<1, FieldSample>());
  char label[96];
  composition_label(label, "phase", provider, tier, LIFT ? "hue+lift" : "hue");
  CachedGateFixture fixture(tier, LIFT);
  auto &frame = fixture.frame;
  Color::PhaseModulationState hue;
  hue.source = Pattern::SourceKind::DISPLACEMENT;
  hue.enabled = true;
  hue.ready = true;
  auto lift = hue;
  SlotPhaseLayerProvider<0>::state = &hue;
  SlotPhaseLayerProvider<1>::state = &lift;
  const GateSweep sweeps[] = {{GATE_SCALAR, 0x1p-14f, 1.0f, 0x1p-4f},
                              {-GATE_SCALAR, 0x1p-14f, -1.0f, 0x1p-4f},
                              {0.3f, 0x1p-10f, 1.0f, 0.5f},
                              {-0.3f, 0x1p-10f, -1.0f, 0.5f}};
  constexpr size_t PATHS = 3;
  std::array<ModulationErrors, PATHS> errors{};
  const bool unit_gain =
      !Policy::SCALED_RGB ||
      Provider::brightness_envelope(frame) == Color::BrightnessEnvelope::NONE;
  CachedRoutes routes;
  int samples = 0;
  for (const auto &sweep : sweeps) {
    hue.mechanic = {ColorModulation::Mechanic::HUE_ROTATION, sweep.amount};
    lift.mechanic = {ColorModulation::Mechanic::POSITIVE_LIGHTNESS_LIFT,
                     sweep.lift};
    for (int column = 0; column <= CachedGateFixture::FRACTIONS; ++column) {
      const float fraction = CachedGateFixture::fraction(column);
      frame.temporal.fraction = fraction;
      const auto prepared = Pipeline::prepare_stages(frame);
      const auto &palette = std::get<1>(prepared);
      HS_EXPECT_TRUE(Policy::Core::shared_base_ready(palette));
      const auto stack = [&] {
        if constexpr (LIFT)
          return Policy::template bind_phase_stack<Hue, Lift>(
              palette, fraction, true, std::get<2>(prepared),
              std::get<3>(prepared));
        else
          return Policy::template bind_phase_stack<Hue>(palette, fraction, true,
                                                        std::get<2>(prepared));
      }();
      for (int index = 0; index < CachedGateFixture::SCALARS; ++index) {
        const float scalar = sweep.scalar(index);
        const FieldSample field{0.5f, PartialCoverageStage::COVERAGE,
                                math::Y_AXIS, scalar};
        const auto pair = Policy::apply_pair(field, frame, palette);
        auto canonical = blend_color_samples(pair.first, pair.second, fraction);
        Color::apply_mechanic_scalar(canonical, scalar, hue.mechanic);
        if constexpr (LIFT)
          Color::apply_mechanic_scalar(canonical, scalar, lift.mechanic);
        const auto expected = finish_color_sample(canonical);
        const SphereSample view{math::Y_AXIS, scalar};
        const auto composed =
            Core::template run_stage<0>(view, frame, prepared);
        const bool rgb = tier != GateCacheTier::LAB && !LIFT;
        routes.add(composed, rgb, unit_gain, palette.lab);
        const auto finished =
            Core::template run_stage<0, false>(view, frame, prepared);
        HS_EXPECT_TRUE(rgb || finished.has_cached_lab);
        const std::array<Color4, PATHS> actual{
            stack.shade(field), finish_color_sample(composed),
            Core::template shade_stage<0>(view, frame, prepared)};
        for (size_t path = 0; path < PATHS; ++path)
          errors[path].add(actual[path], expected);
        ++samples;
      }
    }
  }
  routes.expect_complete(label, samples, unit_gain);
  if (tier == GateCacheTier::LAB || LIFT)
    HS_EXPECT_GT(routes.near, 0);
  for (size_t path = 0; path < PATHS; ++path)
    errors[path].expect_within_bounds(label, path);
}

/** @brief Expects fused cached endpoints of one layer to match canonical
 * shading within the modulation bounds, keeping RGB hue tables exactly for
 * unlifted carriers.
 * @tparam Provider Palette provider.
 * @param provider Provider name.
 * @param tier Cache tier.
 * @param kind Layer mechanic.
 * @param sweeps Displacement sweeps with the mechanic's strength. */
template <typename Provider>
inline void
expect_cached_fused_composition(const char *provider, GateCacheTier tier,
                                ColorModulation::Mechanic kind,
                                std::initializer_list<GateSweep> sweeps) {
  using namespace Pullback;
  using Policy = Color::GeneratedPalette<Provider>;
  using Layer = Color::Modulate<DisplacementLayerProvider>;
  using Pipeline =
      Pullback::Pipeline<PaletteBinding, PartialCoverageStage,
                         Stage::Colorize<Policy>, Stage::Modulate<Layer>>;
  using Core =
      Detail::PipelineCore<true, PaletteBinding, typename Pipeline::NodeList>;
  static_assert(Core::template fused_color_tail_supported<1, FieldSample>());
  static constexpr const char *KINDS[] = {"hue", "lift", "mask"};
  char label[96];
  composition_label(label, "fused", provider, tier,
                    KINDS[static_cast<int>(kind)]);
  const bool lift = kind == ColorModulation::Mechanic::POSITIVE_LIGHTNESS_LIFT;
  CachedGateFixture fixture(tier, lift);
  auto &frame = fixture.frame;
  const bool unit_gain =
      !Policy::SCALED_RGB ||
      Provider::brightness_envelope(frame) == Color::BrightnessEnvelope::NONE;
  const bool plain =
      kind == ColorModulation::Mechanic::HUE_ROTATION &&
      Provider::brightness_envelope(frame) == Color::BrightnessEnvelope::NONE;
  constexpr size_t PATHS = 2;
  std::array<ModulationErrors, PATHS> errors{};
  CachedRoutes routes;
  int interior = 0;
  for (const auto &sweep : sweeps) {
    frame.mechanic = {kind, sweep.amount};
    for (int column = 0; column <= CachedGateFixture::FRACTIONS; ++column) {
      const float fraction = CachedGateFixture::fraction(column);
      frame.temporal.fraction = fraction;
      const auto prepared = Pipeline::prepare_stages(frame);
      const auto &palette = std::get<1>(prepared);
      const auto &modulation = std::get<2>(prepared);
      HS_EXPECT_TRUE(Policy::Core::shared_base_ready(palette));
      if (fraction == 1.0f && !fixture.cache.rgb_nodes)
        HS_EXPECT_TRUE(
            Color::cached_color_path(palette, modulation, fraction, false) ==
            (plain ? Color::CachedColorPath::LAB_ENDPOINT
                   : Color::CachedColorPath::CANONICAL));
      for (int index = 0; index < CachedGateFixture::SCALARS; ++index) {
        const float scalar = sweep.scalar(index);
        const FieldSample field{0.5f, PartialCoverageStage::COVERAGE,
                                math::Y_AXIS, scalar};
        auto pair = Policy::apply_pair(field, frame, palette);
        Color::apply_modulation_in_place(pair.first, modulation, true);
        Color::apply_modulation_in_place(pair.second, modulation, false);
        const auto expected = finish_color_sample(
            blend_color_samples(pair.first, pair.second, fraction));
        const SphereSample view{math::Y_AXIS, scalar};
        const auto carrier = Core::template run_stage<0>(view, frame, prepared);
        if (fraction < 1.0f) {
          ++interior;
          routes.add(carrier, tier != GateCacheTier::LAB && !lift, unit_gain,
                     palette.lab);
        }
        const std::array<Color4, PATHS> actual{
            finish_color_sample(carrier),
            Core::template shade_stage<0>(view, frame, prepared)};
        for (size_t path = 0; path < PATHS; ++path)
          errors[path].add(actual[path], expected);
      }
    }
  }
  routes.expect_complete(label, interior, unit_gain);
  if (tier == GateCacheTier::LAB ? kind != ColorModulation::Mechanic::OPACITY
                                 : lift)
    HS_EXPECT_GT(routes.near, 0);
  for (size_t path = 0; path < PATHS; ++path)
    errors[path].expect_within_bounds(label, path);
}

/** @brief Cached phase tails of every tier, brightness envelope and layer
 * composition match canonical shading within the modulation bounds beside and
 * away from the gamut gate. */
inline void test_pullback_cached_phase_composition() {
  using Envelope = Pullback::Color::BrightnessEnvelope;
  for (auto tier : {GateCacheTier::LAB, GateCacheTier::LAB_RGB,
                    GateCacheTier::LAB_RGB_MIDPOINT}) {
    expect_cached_phase_composition<UnitLabPaletteProvider, false>("unit",
                                                                   tier);
    expect_cached_phase_composition<UnitLabPaletteProvider, true>("unit", tier);
    for (auto envelope : {Envelope::NONE, Envelope::ASCENDING}) {
      EnvelopeLabPaletteProvider::envelope = envelope;
      const char *name = envelope == Envelope::NONE ? "flat" : "envelope";
      expect_cached_phase_composition<EnvelopeLabPaletteProvider, false>(name,
                                                                         tier);
      expect_cached_phase_composition<EnvelopeLabPaletteProvider, true>(name,
                                                                        tier);
    }
  }
  EnvelopeLabPaletteProvider::envelope = Envelope::NONE;
}

/** @brief Fused cached endpoints of every tier, brightness envelope and layer
 * mechanic match canonical shading within the modulation bounds beside and
 * away from the gamut gate. */
inline void test_pullback_cached_fused_composition() {
  using Envelope = Pullback::Color::BrightnessEnvelope;
  using Mechanic = ColorModulation::Mechanic;
  const auto run = [](const char *name, GateCacheTier tier, auto provider) {
    using Provider = decltype(provider);
    expect_cached_fused_composition<Provider>(
        name, tier, Mechanic::HUE_ROTATION,
        {{GATE_SCALAR, 0x1p-14f, 1.0f, 0.0f}, {0.3f, 0x1p-10f, 1.0f, 0.0f}});
    expect_cached_fused_composition<Provider>(
        name, tier, Mechanic::POSITIVE_LIGHTNESS_LIFT,
        {{0x1.cp-3f, 0x1p-13f, 1.0f, 0.0f},
         {-0.3f, 0x1p-10f, 1.0f, 0.0f},
         {0.6f, 0x1p-10f, 1.0f, 0.0f}});
    expect_cached_fused_composition<Provider>(
        name, tier, Mechanic::OPACITY,
        {{0.3f, 0x1p-10f, 0.5f, 0.0f}, {-0.3f, 0x1p-10f, 0.5f, 0.0f}});
  };
  for (auto tier : {GateCacheTier::LAB, GateCacheTier::LAB_RGB,
                    GateCacheTier::LAB_RGB_MIDPOINT}) {
    run("unit", tier, UnitLabPaletteProvider{});
    for (auto envelope : {Envelope::NONE, Envelope::ASCENDING}) {
      EnvelopeLabPaletteProvider::envelope = envelope;
      run(envelope == Envelope::NONE ? "flat" : "envelope", tier,
          EnvelopeLabPaletteProvider{});
    }
  }
  EnvelopeLabPaletteProvider::envelope = Envelope::NONE;
}

/** @brief Prepared cube-pair eligibility preserves evaluator and active-source boundaries. */
inline void test_pullback_prepared_cube_pair() {
  using namespace Pullback;
  using Layer = Color::Modulate<PaletteLayerProvider>;
  using Policy = Color::GeneratedPalette<TemporalPaletteProvider>;
  CubeModulationPair cubes;
  auto &a = cubes.previous;
  auto &b = cubes.current;
  std::array<float, Pattern::SphereLutView::SIZE> linear;
  for (size_t i = 0; i < linear.size(); ++i)
    linear[i] = 0.5f * cubes.current_cube[i] + 31.25f;
  const auto probe = Pattern::SphereDirection::from_unit(math::Y_AXIS);
  const float byte_sample = Modulation::sample(b, probe);
  b.cube.linear_data = linear.data();
  HS_EXPECT_TRUE(Modulation::sample(b, probe) != byte_sample);
  TemporalPalettes<> palettes;
  palettes.bake(CoordinatePalette{0.2f},
                ConstantPalette{Color4(Pixel(32000, 44000, 13000), 0.8f)});
  PaletteFrame frame;
  palettes.bind(frame);
  frame.previous_modulation = &a;
  frame.modulation = &b;
  frame.mechanic = {ColorModulation::Mechanic::HUE_ROTATION, 1.5958333f};
  for (bool floats : {false, true}) {
    b.cube.linear_data = floats ? linear.data() : nullptr;
    const auto prepared = Layer::prepare(frame);
    HS_EXPECT_TRUE(prepared.paired_cube_ready);
    auto dynamic = prepared;
    dynamic.paired_cube_ready = false;
    for (float fraction : {0.00001f, 0.25f, 0.75f, 0.99999f}) {
      frame.temporal.fraction = fraction;
      const auto palette = Policy::prepare(frame);
      for (int x = -3; x <= 3; ++x) {
        const FieldSample field{0.13f, 0.47f, math::Vector(x, 0.7f, -1.0f),
                                0.3f};
        const auto dir = Pattern::SphereDirection::admit(field.sphere);
        for (const auto &pair :
             {Color::sample_fused_scalars<false>(field, prepared),
              Color::sample_fused_scalars<false>(field, dynamic)}) {
          HS_EXPECT_EQ(pair.first, Modulation::sample(a, dir));
          HS_EXPECT_EQ(pair.second, Modulation::sample(b, dir));
        }
        const auto expected = Policy::apply_fused_modulation(
            field, frame, palette, dynamic, fraction);
        const auto actual = Policy::apply_fused_modulation(
            field, frame, palette, prepared, fraction);
        HS_EXPECT_EQ(actual.pending_hue, expected.pending_hue);
        HS_EXPECT_EQ(actual.color.color, expected.color.color);
        HS_EXPECT_EQ(actual.color.alpha, expected.color.alpha);
        const auto finished = Policy::shade_fused_modulation(
            field, frame, palette, prepared, fraction);
        const auto reference = finish_color_sample(expected);
        HS_EXPECT_EQ(finished.color, reference.color);
        HS_EXPECT_EQ(finished.alpha, reference.alpha);
      }
      const auto pipeline_frame = TemporalPalettePipeline::prepare(frame);
      HS_EXPECT_TRUE(std::get<2>(pipeline_frame.prepared).paired_cube_ready);
    }
  }
  auto prepared = Layer::prepare(frame);
  prepared.mechanic = {ColorModulation::Mechanic::POSITIVE_LIGHTNESS_LIFT,
                       1.0f};
  prepared.path_mix = {0.25f, 0.75f, 0.4f, false};
  const FieldSample field{0.13f, 0.47f, math::Y_AXIS, 0.3f};
  const auto direction = Pattern::SphereDirection::admit(field.sphere);
  const auto expected_scalar = [&](const Modulation::Prepared &endpoint) {
    const float spatial =
        hs::clamp(Modulation::sample_cube(endpoint, direction), 0.0f, 1.0f);
    return 0.6f * 0.25f * spatial + 0.4f * 0.75f * field.path_length;
  };
  const auto actual = Color::sample_fused_scalars(field, prepared);
  HS_EXPECT_NEAR(actual.first, expected_scalar(a), 1e-6f);
  HS_EXPECT_NEAR(actual.second, expected_scalar(b), 1e-6f);
  a.state.phase.phase_turns = -0.3f;
  b.state.phase.phase_turns = 0.7f;
  for (int custom = 1; custom <= 3; ++custom) {
    a.evaluate =
        custom & 1 ? PhaseTurnsSource::evaluate : Modulation::sample_cube;
    b.evaluate =
        custom & 2 ? PhaseTurnsSource::evaluate : Modulation::sample_cube;
    const auto prepared = Layer::prepare(frame);
    HS_EXPECT_FALSE(prepared.paired_cube_ready);
    PhaseTurnsSource::calls = 0;
    const auto palette = Policy::prepare(frame);
    (void)Policy::shade_fused_modulation(
        FieldSample{0.5f, 0.5f, math::Y_AXIS, 0.0f}, frame, palette, prepared,
        frame.temporal.fraction);
    HS_EXPECT_EQ(PhaseTurnsSource::calls, custom == 3 ? 2 : 1);
  }
  a.evaluate = b.evaluate = Modulation::sample_cube;
  for (int inactive = 1; inactive <= 3; ++inactive) {
    a.cube.active = !(inactive & 1);
    b.cube.active = !(inactive & 2);
    HS_EXPECT_FALSE(Layer::prepare(frame).paired_cube_ready);
  }
  a.cube.active = b.cube.active = true;
  frame.modulation = nullptr;
  HS_EXPECT_FALSE(Layer::prepare(frame).paired_cube_ready);
  frame.modulation = &b;
  frame.previous_modulation = nullptr;
  HS_EXPECT_FALSE(Layer::prepare(frame).paired_cube_ready);
  frame.modulation = nullptr;
  HS_EXPECT_FALSE(Layer::prepare(frame).paired_cube_ready);
  const Color::ModulationState manual{&b, &a, Pattern::SourceKind::NOISE,
                                      frame.mechanic, true};
  HS_EXPECT_FALSE(manual.paired_cube_ready);
}

/** @brief Direct unit-scale noise specializes only its phase-zero transform. */
inline void test_direct_noise_origin_binding() {
  using namespace Pullback::Modulation;
  Config recipe;
  recipe.source = Pattern::SourceKind::NOISE;
  recipe.evaluation = Pattern::Evaluation::DIRECT;
  Resources<false> resources;
  for (int change = 0; change < 4; ++change) {
    auto config = recipe;
    if (change == 1)
      config.noise.scale = 1.5f;
    if (change == 2)
      config.noise.variant = Pattern::NoiseVariant::OCTAVE_CONTOUR;
    auto state = init(config);
    if (change == 3)
      state.phase.phase_turns = 0.25f;
    const auto &prepared = resources.prepare(config, state);
    HS_EXPECT_EQ(prepared.evaluate == Detail::sample_unit_noise_origin,
                 change == 0);
    for (const auto &v :
         {math::X_AXIS, -math::Y_AXIS, math::Vector{0.37f, -0.58f, 0.81f}}) {
      const auto d = Pattern::SphereDirection::from(v);
      const auto &noise = std::get<0>(prepared.source);
      HS_EXPECT_EQ(
          sample(prepared, d),
          Pattern::bounded_scalar(Pattern::SphereNoise::sample(d, noise)));
    }
  }
}

/** @brief Immutable stationary tables retain identity across control edits. */
inline void test_stationary_noise_table_identity() {
  using namespace Pullback::Modulation;
  Config base;
  base.enabled = true;
  base.source = Pattern::SourceKind::NOISE;
  base.evaluation = Pattern::Evaluation::DIRECT;
  base.seed = Pullback::HUE_NOISE_SEED;
  StationaryCubicNoise cache, other_cache;
  Resources<false> owner;
  const auto bind = [&](const Config &config, const Prepared *retained,
                        float phase = 0.0f) -> Prepared & {
    auto clock = init(config);
    clock.phase.phase_turns = phase;
    owner.prepare(config, clock);
    cache.bind(owner.prepared, retained);
    return owner.prepared;
  };
  auto &current = bind(base, nullptr);
  HS_EXPECT_TRUE(current.evaluate == StationaryCubicNoise::sample);
  Prepared retained;
  retain(&current, retained, {});
  const auto coordinate = Pattern::sphere_face_coordinate(2, 0.24f, -0.71f);
  const float original = sample(retained, coordinate);
  HS_EXPECT_EQ(original,
               Pattern::bounded_scalar(retained.immutable_table->sample_tap(
                   retained, Pattern::prepare_sphere_lut_sample(coordinate))));
  auto edit = base;
  edit.mechanic.amount += 0.15f;
  edit.mechanic.kind = ColorModulation::Mechanic::OPACITY;
  bind(edit, &retained);
  HS_EXPECT_TRUE(same_direct_sample(retained, current));
  HS_EXPECT_EQ(sample(current, coordinate), original);

  ++edit.seed;
  edit.noise.scale = 1.01f;
  for (int frame = 0; frame < 4; ++frame) {
    bind(edit, &retained, 0.25f);
    HS_EXPECT_TRUE(current.immutable_table == nullptr);
    HS_EXPECT_EQ(sample(retained, coordinate), original);
    HS_EXPECT_FALSE(same_direct_sample(retained, current));
  }
  for (int frame = 0; frame < 6; ++frame) {
    bind(frame % 2 ? edit : base, nullptr, 0.25f);
    HS_EXPECT_TRUE(current.immutable_table == nullptr);
  }
  bind(edit, nullptr, 0.25f);
  HS_EXPECT_TRUE(current.immutable_table == &cache);
  const float rebaked = sample(current, coordinate);
  HS_EXPECT_NEAR(
      rebaked,
      Pattern::SphereNoise::sample(coordinate, std::get<0>(current.source)),
      0.005f);
  HS_EXPECT_TRUE(rebaked != original);
  retain(&current, retained, {});
  for (int change = 0; change < 4; ++change) {
    auto params = edit;
    if (change == 0)
      params.enabled = false;
    if (change == 1)
      params.noise.speed = 0.0002f;
    if (change == 2)
      params.noise.scale = 8.0f;
    if (change == 3)
      params.noise.variant = Pattern::NoiseVariant::OCTAVE_CONTOUR;
    bind(params, &retained, 0.25f);
    HS_EXPECT_TRUE(current.immutable_table == nullptr);
    HS_EXPECT_EQ(sample(current, coordinate),
                 Pattern::bounded_scalar(Pattern::SphereNoise::sample(
                     coordinate, std::get<0>(current.source))));
    HS_EXPECT_EQ(sample(retained, coordinate), rebaked);
  }
  bind(edit, &retained, 0.25f);
  HS_EXPECT_TRUE(same_direct_sample(retained, current));
  owner.prepare(base, init(base));
  other_cache.bind(current, nullptr);
  HS_EXPECT_FALSE(same_direct_sample(retained, current));
  owner.prepare(base, init(base));
  std::get<0>(current.source).noise.SetSeed(base.seed + 1);
  cache.bind(current, &retained);
  HS_EXPECT_TRUE(current.immutable_table == nullptr);
  bind(base, nullptr);
  auto custom = [](const Prepared &p, const Pattern::SphereDirection &) {
    return p.config.mechanic.amount;
  };
  retained.evaluate = custom;
  current.evaluate = custom;
  current.config.mechanic.amount += 0.1f;
  HS_EXPECT_FALSE(same_direct_sample(retained, current));
}

/** @brief Compares cubic face interiors, edges and corners with direct hue noise. */
inline void test_stationary_cubic_noise_accuracy() {
  using namespace Pullback::Modulation;
  Config config;
  config.evaluation = Pattern::Evaluation::DIRECT;
  config.seed = Pullback::HUE_NOISE_SEED;
  Resources<false> owner;
  StationaryCubicNoise cache;
  for (int variant = 0; variant < 4; ++variant) {
    HS_CONTEXT("variant", variant);
    auto clock = init(config);
    if (variant == 1)
      ++config.seed;
    if (variant == 2)
      config.noise.scale = StationaryCubicNoise::MAX_SCALE;
    if (variant == 3)
      clock.phase.phase_turns = 0.19f;
    const auto exact = owner.prepare(config, clock);
    cache.bind(owner.prepared, nullptr);
    if (variant != 0) {
      HS_EXPECT_TRUE(owner.prepared.immutable_table == nullptr);
      owner.prepare(config, clock);
      cache.bind(owner.prepared, nullptr);
    }
    HS_EXPECT_TRUE(owner.prepared.immutable_table == &cache);
    double total = 0.0;
    float maximum = 0.0f;
    for (int face = 0; face < 6; ++face)
      for (int y = 0; y <= 37; ++y)
        for (int x = 0; x <= 37; ++x) {
          const auto direction = Pattern::sphere_face_coordinate(
              face, (2 * x - 37) / 37.0f, (2 * y - 37) / 37.0f);
          const float error = fabsf(sample(exact, direction) -
                                    sample(owner.prepared, direction));
          total += error;
          maximum = std::max(maximum, error);
        }
    HS_EXPECT_LT(total / (6 * 38 * 38), 0.0002);
    HS_EXPECT_LT(maximum, variant == 0 ? 0.005f : 0.008f);
  }
}

/** @brief Neighboring cubic cells agree along their shared edges. */
inline void test_stationary_cubic_noise_shared_edges() {
  using namespace Pullback::Modulation;
  Config config;
  config.evaluation = Pattern::Evaluation::DIRECT;
  config.seed = Pullback::HUE_NOISE_SEED;
  Resources<false> owner;
  StationaryCubicNoise cache;
  owner.prepare(config, init(config));
  cache.bind(owner.prepared, nullptr);
  HS_EXPECT_TRUE(owner.prepared.immutable_table == &cache);

  constexpr int CELLS = StationaryCubicNoise::CELLS_PER_EDGE;
  constexpr float MAX_JUMP = 2.0e-6f;
  auto at = [&](int cell, float u, float v) {
    return StationaryCubicNoise::sample_byte_tap(
        owner.prepared, {0, static_cast<uint16_t>(cell), u, v});
  };
  for (int face = 0; face < 6; ++face) {
    for (int y = 0; y < CELLS; ++y)
      for (int x = 0; x < CELLS; ++x) {
        const int cell = (face * CELLS + y) * CELLS + x;
        for (const float fraction : {0.125f, 0.25f, 0.5f, 0.75f, 0.875f}) {
          if (x + 1 < CELLS)
            HS_EXPECT_NEAR(at(cell, 1.0f, fraction),
                           at(cell + 1, 0.0f, fraction), MAX_JUMP);
          if (y + 1 < CELLS)
            HS_EXPECT_NEAR(at(cell, fraction, 1.0f),
                           at(cell + CELLS, fraction, 0.0f), MAX_JUMP);
        }
      }

    for (const float side : {-1.0f, 1.0f})
      for (const bool vertical : {false, true}) {
        const float outside = side * 1.01f;
        const int neighbor =
            math::project_cube_face(
                math::cube_face_point(face, vertical ? outside : 0.0f,
                                      vertical ? 0.0f : outside))
                .face;
        const math::Vector origin = math::cube_face_point(neighbor, 0.0f, 0.0f);
        const auto u_axis =
            math::cube_face_point(neighbor, 1.0f, 0.0f) - origin;
        const auto v_axis =
            math::cube_face_point(neighbor, 0.0f, 1.0f) - origin;
        for (int i = 0; i < CELLS * 4; ++i) {
          const float along = (2.0f * i + 1.0f) / (CELLS * 4) - 1.0f;
          const float u = vertical ? side : along;
          const float v = vertical ? along : side;
          const auto point = math::cube_face_point(face, u, v);
          const auto first = Pattern::prepare_sphere_lut_face(face, u, v);
          const auto second = Pattern::prepare_sphere_lut_face(
              neighbor, math::dot(point, u_axis), math::dot(point, v_axis));
          HS_EXPECT_NEAR(
              StationaryCubicNoise::sample_byte_tap(owner.prepared, first),
              StationaryCubicNoise::sample_byte_tap(owner.prepared, second),
              MAX_JUMP);
        }
      }
  }
}

/** @brief Direct endpoint sharing respects prepared generators and opaque samplers. */
inline void test_direct_modulation_sample_identity() {
  using namespace Pullback::Modulation;
  Config config;
  config.source = Pattern::SourceKind::NOISE;
  config.evaluation = Pattern::Evaluation::DIRECT;
  Resources<false> resources;
  Prepared first = resources.prepare(config, init(config));
  auto second = first;
  second.config.mechanic.amount = first.config.mechanic.amount + 0.125f;
  HS_EXPECT_TRUE(same_direct_sample(first, second));
  auto &generator = std::get<0>(second.source).noise;
  const auto original = generator;
  generator.SetDomainWarpAmp(0.25f);
  generator.SetFractalOctaves(5);
  HS_EXPECT_TRUE(same_direct_sample(first, second));
  generator.SetFrequency(0.5f);
  HS_EXPECT_FALSE(same_direct_sample(first, second));
  generator = original;
  generator.SetRotationType3D(FastNoiseLite::RotationType3D_ImproveXYPlanes);
  HS_EXPECT_FALSE(same_direct_sample(first, second));
  generator = original;
  std::get<0>(second.source).noise.SetSeed(config.seed + 1);
  HS_EXPECT_FALSE(same_direct_sample(first, second));
  HS_EXPECT_FALSE(same_endpoint_sample(first, second));
  const auto evaluate = [](const Prepared &source,
                           const Pattern::SphereDirection &) {
    return source.cube.data[0] * (1.0f / 127.0f);
  };
  const int8_t low = -96, high = 96;
  first.evaluate = evaluate;
  first.cube.data = &low;
  second = first;
  HS_EXPECT_TRUE(same_direct_sample(first, first));
  HS_EXPECT_FALSE(same_direct_sample(first, second));

  config.source = Pattern::SourceKind::DIRECTIONAL_SINE;
  Prepared opaque = resources.prepare(config, init(config));
  opaque.evaluate = evaluate;
  opaque.cube.data = &low;
  auto copy = opaque;
  HS_EXPECT_TRUE(same_direct_sample(opaque, copy));
  copy.cube.data = &high;
  const auto direction = Pattern::SphereDirection::from_unit(math::Y_AXIS);
  HS_EXPECT_TRUE(sample(opaque, direction) < sample(copy, direction));
  HS_EXPECT_FALSE(same_direct_sample(opaque, copy));
  HS_EXPECT_FALSE(same_endpoint_sample(opaque, copy));
  copy = opaque;
  copy.config.mechanic.amount += 0.125f;
  HS_EXPECT_FALSE(same_direct_sample(opaque, copy));
  CubeModulationPair cubes;
  HS_EXPECT_FALSE(same_endpoint_sample(cubes.previous, cubes.current));
  cubes.previous_cube = cubes.current_cube;
  HS_EXPECT_TRUE(same_endpoint_sample(cubes.previous, cubes.current));
}

/** @brief Paired cube samples preserve individual samplers and custom dispatch. */
inline void test_pullback_modulation_paired_samples() {
  using namespace Pullback;
  CubeModulationPair cubes;
  auto &previous = cubes.previous;
  auto &current = cubes.current;
  std::array<float, Pattern::SphereLutView::SIZE> linear_cube;
  for (size_t i = 0; i < linear_cube.size(); ++i)
    linear_cube[i] = 0.5f * cubes.current_cube[i] + 31.25f;
  const auto probe = Pattern::SphereDirection::from_unit(math::Y_AXIS);
  const float byte_sample = Modulation::sample(current, probe);
  current.cube.linear_data = linear_cube.data();
  HS_EXPECT_TRUE(Modulation::sample(current, probe) != byte_sample);
  for (bool floats : {false, true}) {
    current.cube.linear_data = floats ? linear_cube.data() : nullptr;
    for (int x = -3; x <= 3; ++x)
      for (int y = -3; y <= 3; ++y)
        for (int z = -3; z <= 3; ++z) {
          if (x == 0 && y == 0 && z == 0)
            continue;
          const auto direction =
              Pattern::SphereDirection::admit(math::Vector(x, y, z));
          const auto pair =
              Modulation::sample_pair(previous, current, direction);
          HS_EXPECT_EQ(pair.first, Modulation::sample(previous, direction));
          HS_EXPECT_EQ(pair.second, Modulation::sample(current, direction));
        }
  }
  PhaseTurnsSource::calls = 0;
  previous.evaluate = current.evaluate = PhaseTurnsSource::evaluate;
  previous.state.phase.phase_turns = -2.0f;
  current.state.phase.phase_turns = 3.0f;
  const auto pair = Modulation::sample_pair(
      previous, current, Pattern::SphereDirection::from_unit(math::Y_AXIS));
  HS_EXPECT_EQ(PhaseTurnsSource::calls, 2);
  HS_EXPECT_EQ(pair.first, -1.0f);
  HS_EXPECT_EQ(pair.second, 1.0f);
}

/** @brief Paired modulation keeps canonical endpoint colors and mechanic order. */
inline void test_pullback_modulation_paired_colors() {
  using namespace Pullback;
  CubeModulationPair cubes;
  auto &previous = cubes.previous;
  auto &current = cubes.current;
  Color::ModulationState state{
      &current, &previous, Pattern::SourceKind::NOISE, {}, true};
  for (auto mechanic : {ColorModulation::Mechanic::HUE_ROTATION,
                        ColorModulation::Mechanic::POSITIVE_LIGHTNESS_LIFT,
                        ColorModulation::Mechanic::OPACITY})
    for (float amount : {0.0f, 0.3f, 1.5f})
      for (bool same_direction : {false, true})
        for (int x = -2; x <= 2; ++x) {
          if (amount > 1.0f &&
              mechanic != ColorModulation::Mechanic::HUE_ROTATION)
            continue;
          state.mechanic = {mechanic, amount};
          ColorSample a{Color4(Pixel(41000, 17000, 33000), 0.25f),
                        {0.3f, 0.4f, math::Vector(x, 1.0f, 0.3f), 0.7f}};
          ColorSample b{
              Color4(Pixel(27000, 53000, 9000), 0.75f),
              {0.6f, 0.8f,
               same_direction ? a.field.sphere : math::Vector(0.3f, x, 1.0f),
               0.2f}};
          a.pending_hue = 0.93f;
          b.pending_hue = 0.07f;
          a.pending_lift = 0.2f;
          b.pending_lift = 0.4f;
          const auto expected_a = Color::apply_modulation(a, state, true);
          const auto expected_b = Color::apply_modulation(b, state, false);
          Color::apply_modulation_pair_in_place(a, b, state);
          for (auto pair :
               {std::pair{a, expected_a}, std::pair{b, expected_b}}) {
            HS_EXPECT_EQ(pair.first.color.color, pair.second.color.color);
            HS_EXPECT_EQ(pair.first.color.alpha, pair.second.color.alpha);
            HS_EXPECT_EQ(pair.first.pending_hue, pair.second.pending_hue);
            HS_EXPECT_EQ(pair.first.pending_lift, pair.second.pending_lift);
            HS_EXPECT_EQ(pair.first.field.sphere, pair.second.field.sphere);
            const auto finished = Color::finish(pair.first);
            const auto expected = Color::finish(pair.second);
            HS_EXPECT_EQ(finished.color, expected.color);
            HS_EXPECT_EQ(finished.alpha, expected.alpha);
          }
        }
}

/** @brief Modulation identities retain common and selected inputs only. */
inline void test_pullback_modulation_field_identity() {
  using namespace Pullback::Modulation;
  using Pattern::SourceKind;
  Config config;
  config.version = 7;
  config.evaluation = Pattern::Evaluation::DIRECT;
  config.noise.scale = 2.0f;
  config.sine.frequency = 3.0f;
  config.interference.frequency_b = 4.0f;
  config.grid.offset_b = 0.5f;
  config.seed = 123;
  const State STATE{SourceKind::NOISE, 1, {0.25f}, true};
  for (SourceKind source :
       {SourceKind::NOISE, SourceKind::DIRECTIONAL_SINE,
        SourceKind::SPHERE_INTERFERENCE, SourceKind::SPHERE_SMOOTH_GRID,
        SourceKind::DISPLACEMENT}) {
    config.source = source;
    const FieldIdentity identity = field_identity(config, STATE);
    HS_EXPECT_EQ(identity.source, source);
    HS_EXPECT_EQ(identity.version, 7);
    HS_EXPECT_EQ(identity.evaluation, Pattern::Evaluation::DIRECT);
    HS_EXPECT_EQ(identity.phase, Pattern::PhaseState{0.25f});
    HS_EXPECT_EQ(identity.bake_layout_version,
                 Pattern::SphereLutView::LAYOUT_VERSION);
    HS_EXPECT_EQ(identity.seed, source == SourceKind::NOISE ? 123 : 0);
    HS_EXPECT_EQ(identity.noise, source == SourceKind::NOISE
                                     ? config.noise
                                     : Pattern::NoiseParams{});
    HS_EXPECT_EQ(identity.sine, source == SourceKind::DIRECTIONAL_SINE
                                    ? config.sine
                                    : Pattern::SineParams{});
    HS_EXPECT_EQ(identity.interference,
                 source == SourceKind::SPHERE_INTERFERENCE
                     ? config.interference
                     : Pattern::InterferenceParams{});
    HS_EXPECT_EQ(identity.grid, source == SourceKind::SPHERE_SMOOTH_GRID
                                    ? config.grid
                                    : Pattern::GridParams{});
  }
  config.source = static_cast<SourceKind>(255);
  const FieldIdentity unknown = field_identity(config, STATE);
  HS_EXPECT_EQ(unknown.source, static_cast<SourceKind>(255));
  HS_EXPECT_EQ(unknown.version, 7);
  HS_EXPECT_EQ(unknown.evaluation, Pattern::Evaluation::DIRECT);
  HS_EXPECT_EQ(unknown.phase, STATE.phase);
  HS_EXPECT_EQ(unknown.noise, Pattern::NoiseParams{});
  HS_EXPECT_EQ(unknown.sine, Pattern::SineParams{});
  HS_EXPECT_EQ(unknown.interference, Pattern::InterferenceParams{});
  HS_EXPECT_EQ(unknown.grid, Pattern::GridParams{});
  HS_EXPECT_EQ(unknown.seed, 0);
  HS_EXPECT_EQ(unknown.bake_layout_version,
               Pattern::SphereLutView::LAYOUT_VERSION);
}

/** @brief Modulation equality distinguishes field inputs from dormant controls. */
inline void test_pullback_modulation_field_equality() {
  using namespace Pullback::Modulation;
  using Pattern::SourceKind;
  for (SourceKind source :
       {SourceKind::NOISE, SourceKind::DIRECTIONAL_SINE,
        SourceKind::SPHERE_INTERFERENCE, SourceKind::SPHERE_SMOOTH_GRID,
        SourceKind::DISPLACEMENT}) {
    Prepared baseline{};
    baseline.config.source = source;
    baseline.config.evaluation = Pattern::Evaluation::DIRECT;
    const auto expect = [&](auto change, bool equal) {
      Prepared other = baseline;
      change(other);
      HS_EXPECT_EQ(same_field(baseline, other), equal);
      HS_EXPECT_EQ(same_field(other, baseline), equal);
      HS_EXPECT_EQ(field_identity(baseline.config, baseline.state) ==
                       field_identity(other.config, other.state),
                   equal);
    };
    HS_EXPECT_TRUE(same_field(baseline, baseline));
    expect(
        [&](auto &p) {
          p.config.source = source == SourceKind::NOISE
                                ? SourceKind::DISPLACEMENT
                                : SourceKind::NOISE;
        },
        false);
    expect([](auto &p) { ++p.config.version; }, false);
    expect(
        [](auto &p) { p.config.evaluation = Pattern::Evaluation::BAKED_CUBE; },
        false);
    expect([](auto &p) { p.state.phase.phase_turns = 0.25f; }, false);
    expect([](auto &p) { ++p.config.seed; }, source != SourceKind::NOISE);
    expect([](auto &p) { p.config.noise.scale = 2.0f; },
           source != SourceKind::NOISE);
    expect([](auto &p) { p.config.noise.speed = 0.5f; },
           source != SourceKind::NOISE);
    expect([](auto &p) { p.config.sine.frequency = 2.0f; },
           source != SourceKind::DIRECTIONAL_SINE);
    expect([](auto &p) { p.config.sine.axis.x = 0.25f; },
           source != SourceKind::DIRECTIONAL_SINE);
    expect([](auto &p) { p.config.interference.frequency = 2.0f; },
           source != SourceKind::SPHERE_INTERFERENCE);
    expect([](auto &p) { p.config.interference.axis_b.z = 0.25f; },
           source != SourceKind::SPHERE_INTERFERENCE);
    expect([](auto &p) { p.config.grid.frequency = 2.0f; },
           source != SourceKind::SPHERE_SMOOTH_GRID);
    expect([](auto &p) { p.config.grid.offset_b = 0.25f; },
           source != SourceKind::SPHERE_SMOOTH_GRID);
    expect([](auto &p) { p.config.enabled = false; }, true);
    expect(
        [](auto &p) {
          p.config.mechanic.kind = ColorModulation::Mechanic::OPACITY;
        },
        true);
    expect([](auto &p) { p.config.mechanic.amount = 0.5f; }, true);
    expect([](auto &p) { p.state.source = static_cast<SourceKind>(255); },
           true);
    expect([](auto &p) { ++p.state.version; }, true);
    expect([](auto &p) { p.state.initialized = true; }, true);
  }
  Prepared unknown{};
  unknown.config.source = static_cast<SourceKind>(255);
  HS_EXPECT_FALSE(same_field(unknown, unknown));
}

} // namespace hs_test::pullback_tests
