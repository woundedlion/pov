/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file temporal_sampling.h
 * @brief Column-time interpolation and retained-resource tests.
 */

#include "core/render/placement.h"
#include "effects/Elemental.h"
#include "effects/Knotwork.h"
#include "tests/composed_effect/context.h"
#include "tests/pixel_test_util.h"
#include <algorithm>
#include <memory>
#include <numbers>
#include <optional>

namespace hs_test::composed_effect_tests {

/** @brief Samples spatial state and clocks between consecutive frame endpoints.
 * @tparam Frame Composed temporal frame context.
 * @param from Previous frame, with retained palette and hue tables.
 * @param to Current frame.
 * @param fraction Fraction of one frame, in [0, 1].
 * @return Column context with resources borrowed from the endpoints. */
template <typename Frame>
inline Frame sample_frame_reference(const Frame &from, const Frame &to,
                                    float fraction) {
  if (fraction <= 0.0f)
    return from;
  if (fraction >= 1.0f)
    return to;
  Frame frame = to;
  frame.projection_conjugate =
      math::slerp(from.projection_conjugate, to.projection_conjugate, fraction);
  frame.outer_conjugate =
      math::slerp(from.outer_conjugate, to.outer_conjugate, fraction);
  frame.params.visit([&]<typename Resource>(auto &family) {
    const auto &start = from.params.template get<Resource::KEY>();
    const auto &end = to.params.template get<Resource::KEY>();
    if constexpr (!std::is_empty_v<typename Resource::Family>) {
      if (!(start == end))
        family = Pullback::interpolate(start, end, fraction);
    }
  });
  frame.palette_mapping = Pullback::Color::PaletteMappingWeights::lerp(
      from.palette_mapping, to.palette_mapping, fraction);
  frame.palette_oscillation_phase =
      Spacetime::sample_clock(from.palette_oscillation_phase,
                              to.palette_oscillation_phase, fraction, 1.0f);
  frame.params.visit([&]<typename Resource>(const auto &family) {
    auto &clock = frame.resources.template get<Resource::KEY>();
    const auto &a = from.resources.template get<Resource::KEY>();
    const auto &b = to.resources.template get<Resource::KEY>();
    if constexpr (Resource::KIND == Pullback::ResourceKind::SOURCE) {
      clock.primary = Spacetime::sample_clock(a.primary, b.primary, fraction,
                                              math::TWO_PI_F);
      clock.secondary = Spacetime::sample_clock(a.secondary, b.secondary,
                                                fraction, math::TWO_PI_F);
      clock.angle =
          Spacetime::sample_clock(a.angle, b.angle, fraction, math::TWO_PI_F);
      clock.noise_time =
          Spacetime::sample_clock(a.noise_time, b.noise_time, fraction, 1.0f);
    } else if constexpr (Resource::KIND == Pullback::ResourceKind::WARP) {
      clock.phase = Spacetime::sample_clock(a.phase, b.phase, fraction, 1.0f);
      if constexpr (std::is_same_v<typename Resource::Family,
                                   Pullback::AffineParams>)
        clock.rotation = Spacetime::sample_clock(a.rotation, b.rotation,
                                                 fraction, math::TWO_PI_F);
    } else if constexpr (Resource::KIND == Pullback::ResourceKind::SURFACE) {
      if constexpr (std::is_same_v<typename Resource::Family,
                                   Pullback::PeriodicRippleParams>)
        clock.phase =
            Spacetime::sample_clock(a.phase, b.phase, fraction, family.period);
      else
        clock.phase = Spacetime::sample_clock(a.phase, b.phase, fraction, 1.0f);
    } else if constexpr (std::is_same_v<typename Resource::Family,
                                        Pullback::MobiusGeneratorParams>) {
      clock.angle =
          Spacetime::sample_clock(a.angle, b.angle, fraction, math::TWO_PI_F);
      clock.magnitude = a.magnitude + (b.magnitude - a.magnitude) * fraction;
    }
  });
  frame.temporal = {from.palette, from.hue_rotation_lut, fraction};
  frame.temporal.hue_rotation_gamut = from.hue_rotation_gamut;
  return frame;
}

/** @brief
 * GridSpace spec with independently selectable persistence and temporal
 * sampling.
 * @tparam Persistent Whether prepared frame storage is persistent.
 * @tparam Temporal Whether column-time sampling is enabled.
 */
template <bool Persistent, bool Temporal>
struct PreparedFrameProbeSpec : GridSpaceSpec {
  /** @brief Whether prepared frame storage survives between draws. */
  static constexpr bool PERSISTENT_PREPARED_FRAME = Persistent;
  static constexpr auto TEMPORAL = Temporal ? Pullback::TemporalPolicy::phase()
                                            : Pullback::TemporalPolicy::off();
};

/** @brief
 * GridSpace-derived probe for comparing prepared-frame storage choices.
 * @tparam Persistent Whether prepared frame storage is persistent.
 * @tparam Temporal Whether column-time sampling is enabled.
 */
template <bool Persistent, bool Temporal>
class PreparedFrameProbe
    : public Pullback::ComposedEffect<
          SMALL_W, SMALL_H, PreparedFrameProbe<Persistent, Temporal>,
          PreparedFrameProbeSpec<Persistent, Temporal>> {
  using Base =
      Pullback::ComposedEffect<SMALL_W, SMALL_H,
                               PreparedFrameProbe<Persistent, Temporal>,
                               PreparedFrameProbeSpec<Persistent, Temporal>>;

public:
  /** @brief Stable effect identity of the probe. */
  static constexpr std::string_view EFFECT_ID = "prepared-frame-probe";
  /** @brief Stable identifiers exported for the probe presets. */
  static constexpr std::array<std::string_view, 1> PRESET_IDS{"probe"};
  /** @brief Version of the serialized parameter schema. */
  static constexpr uint32_t PARAMETER_SCHEMA_VERSION = 1;
  /** @brief Frames spent on each preset before automatic selection. */
  static constexpr uint16_t PRESET_DWELL_FRAMES = 600;
  /** @brief Builds the initial controls of the probe.
   * @return Initial parameter block.
   */
  static constexpr auto initial_params() {
    return GridSpace<SMALL_W, SMALL_H>::initial_params();
  }
  /** @brief Binds the probe choreography customizations.
   * @return Type-only list of choreography bindings.
   */
  static consteval auto choreography_hooks() {
    return Base::choreography_hooks()
        .template extend<
            PreparedFrameProbe,
            Control::HookBinding<Control::ChoreographyHook::INITIAL_PARAMS,
                                 &PreparedFrameProbe::initial_params>>();
  }
};

/** @brief
 * Renders probe pixels with the requested frame storage and sampling mode.
 * @tparam Persistent Whether prepared frame storage is persistent.
 * @tparam Temporal Whether the probe spec enables column-time sampling.
 * @param sampling Runtime column-time toggle applied while drawing.
 * @return Rendered frame pixels for the selected storage and sampling policy.
 */
template <bool Persistent, bool Temporal>
inline std::vector<Pixel> prepared_frame_pixels(bool sampling) {
  reset_globals();
  const ScopedTemporalSampling mode(sampling);
  using FX = PreparedFrameProbe<Persistent, Temporal>;
  FX effect;
  effect.init();
  const typename FX::Frame *retained = nullptr;
  if constexpr (Persistent)
    HS_EXPECT_TRUE(ComposedFrameWhiteBox::prepared_frame(effect) == nullptr);
  RenderRun run;
  for (int frame = 0; frame < 3; ++frame) {
    effect.draw_frame();
    if constexpr (Persistent) {
      const auto *prepared = ComposedFrameWhiteBox::prepared_frame(effect);
      HS_EXPECT_TRUE(prepared != nullptr);
      if (!prepared)
        break;
      if (retained)
        HS_EXPECT_TRUE(prepared == retained);
      retained = prepared;
      const typename FX::Frame owned(prepared->ctx);
      for (const math::Vector &direction :
           {math::UP, math::Vector(1, 0, 0), math::Vector(0, 0, 1)}) {
        const Color4 actual = FX::shade(direction, *prepared);
        const Color4 expected = FX::shade(direction, owned);
        HS_EXPECT_EQ(actual.color, expected.color);
        HS_EXPECT_EQ(actual.alpha, expected.alpha);
      }
    }
    effect.advance_display();
    record_frame<SMALL_W, SMALL_H>(run, effect);
  }
  return std::move(run.frames);
}

/** @brief Specs inherit phase sampling and palette base caches only where legal. */
inline void test_composed_spec_default_color_paths() {
  using Temporal = PreparedFrameProbe<false, true>;
  using Static = PreparedFrameProbe<false, false>;
  static_assert(Temporal::COLOR_PHASE && Temporal::PALETTE_LAB_CACHE);
  static_assert(Temporal::Metadata::ColorModes::LAB_CACHE);
  static_assert(!Static::COLOR_PHASE && !Static::PALETTE_LAB_CACHE);
  static_assert(!Static::Metadata::ColorModes::LAB_CACHE);
  using Fused = KaleidoscopeMelt<SMALL_W, SMALL_H>;
  static_assert(!Fused::COLOR_PHASE && Fused::PALETTE_LAB_CACHE);
  using Layer =
      Pullback::ModulationProvider<typename Temporal::Binding, "modulation",
                                   Pattern::SourceKind::NOISE>;
  static_assert(std::is_same_v<Layer::Prepared,
                               Pullback::Color::CubePhaseModulationState>);
  using StaticLayer =
      Pullback::ModulationProvider<typename Static::Binding, "modulation",
                                   Pattern::SourceKind::NOISE>;
  static_assert(
      std::is_same_v<StaticLayer::Prepared, Pullback::Color::ModulationState>);
}

/** @brief
 * Persistent and transient preparation render identical pixels with either
 * sampling mode.
 */
inline void test_composed_persistent_prepared_frame() {
  static_assert(Pullback::Spec::PERSISTENT_PREPARED_FRAME);
  for (bool sampling : {false, true}) {
    HS_EXPECT_TRUE((prepared_frame_pixels<true, true>(sampling) ==
                    prepared_frame_pixels<false, true>(sampling)));
    HS_EXPECT_TRUE((prepared_frame_pixels<true, false>(sampling) ==
                    prepared_frame_pixels<false, false>(sampling)));
  }
}

/** @brief GridSpace specification enabling factored column shaders. */
struct FactoredGridSpaceSpec : GridSpaceSpec {
  /** @brief Whether the probe prepares a factored column shader. */
  static constexpr bool FACTORED_COLUMNS = true;
};

/** @brief Custom shading remains authoritative with column factoring enabled.
 * @tparam Spec Pipeline under test. */
template <typename Spec>
class TemporalShadeProbe
    : public Pullback::ComposedEffect<96, 20, TemporalShadeProbe<Spec>, Spec> {
  using Base = Pullback::ComposedEffect<96, 20, TemporalShadeProbe<Spec>, Spec>;

public:
  using typename Base::Params;
  using typename Base::Frame;
  /** @brief Masks one row without a custom column shader. */
  struct ScreenRows : math::TrigLUT<96, 20> {
    /** @brief Uses the same mask for every parameter set. */
    explicit ScreenRows(const Params &) {}
    /** @brief Whether the shader covers a row.
     * @param y Canvas row.
     * @return False for the masked row. */
    bool contains(int y) const { return y != 1; }
  };
  /** @brief Stable identifiers exported for the probe presets. */
  static constexpr std::array<std::string_view, 1> PRESET_IDS{"custom-shade"};
  /** @brief Version of the serialized parameter schema. */
  static constexpr uint32_t PARAMETER_SCHEMA_VERSION = 1;
  /** @brief Frames spent on each preset before automatic selection. */
  static constexpr uint16_t PRESET_DWELL_FRAMES = 600;
  /** @brief Builds the initial controls of the probe.
   * @return Initial parameter block.
   */
  static constexpr Params initial_params() {
    if constexpr (std::is_same_v<Spec, KnotworkSpec>)
      return Knotwork<96, 20>::initial_params();
    else
      return GridSpace<96, 20>::initial_params();
  }
  /** @brief Binds the probe choreography customizations.
   * @return Type-only list of choreography bindings.
   */
  static consteval auto choreography_hooks() {
    return Base::choreography_hooks()
        .template extend<
            TemporalShadeProbe,
            Control::HookBinding<Control::ChoreographyHook::INITIAL_PARAMS,
                                 &TemporalShadeProbe::initial_params>>();
  }
  /** @brief Returns the marker color used to detect custom shading.
   * @return Constant marker color and opacity.
   */
  static Color4 shade(const math::Vector &, const Frame &) {
    return Color4(Pixel(1000, 2000, 3000), 0.5f);
  }
};

static_assert(
    FactoredGridSpaceSpec::FACTORED_COLUMNS &&
    TemporalShadeProbe<FactoredGridSpaceSpec>::RenderPipeline::LINEAR_COLUMNS);
static_assert(!TemporalShadeProbe<FactoredGridSpaceSpec>::factored_columns());

/** @brief GridSpace with column factoring enabled. */
class FactoredColumnProbe
    : public Pullback::ComposedEffect<96, 20, FactoredColumnProbe,
                                      FactoredGridSpaceSpec> {
public:
  /** @brief Stable identifiers exported for the probe presets. */
  static constexpr std::array<std::string_view, 1> PRESET_IDS{
      "factored-columns"};
  /** @brief Version of the serialized parameter schema. */
  static constexpr uint32_t PARAMETER_SCHEMA_VERSION = 1;
  /** @brief Frames spent on each preset before automatic selection. */
  static constexpr uint16_t PRESET_DWELL_FRAMES = 600;
  /** @brief Builds the initial controls of the probe.
   * @return Initial parameter block.
   */
  static constexpr Params initial_params() {
    return GridSpace<96, 20>::initial_params();
  }
  /** @brief Binds the probe choreography customizations.
   * @return Type-only list of choreography bindings.
   */
  static consteval auto choreography_hooks() {
    return Pullback::ComposedEffect<96, 20, FactoredColumnProbe,
                                    FactoredGridSpaceSpec>::choreography_hooks()
        .template extend<
            FactoredColumnProbe,
            Control::HookBinding<Control::ChoreographyHook::INITIAL_PARAMS,
                                 &FactoredColumnProbe::initial_params>>();
  }
};

static_assert(FactoredColumnProbe::factored_columns());

/** @brief Moving grid with interleaved frozen and live departures. */
class DepartureProbe
    : public Pullback::ComposedEffect<SMALL_W, SMALL_H, DepartureProbe,
                                      GridSpaceSpec> {
  using Base =
      Pullback::ComposedEffect<SMALL_W, SMALL_H, DepartureProbe, GridSpaceSpec>;

public:
  static constexpr std::string_view EFFECT_ID =
      "departure-probe"; ///< Probe identity.
  static constexpr std::array<std::string_view, 7> PRESET_IDS{
      "grain", "liquid", "rain", "sheet",
      "blend", "dim",    "fold"};                         ///< Stable edge keys.
  static constexpr uint32_t PARAMETER_SCHEMA_VERSION = 1; ///< Control schema.
  static constexpr uint16_t PRESET_DWELL_FRAMES = 600;    ///< Dwell duration.

  /** @param index Source preset.
   * @return Moving grid parameters and departure. */
  static constexpr PresetEntry<Params> preset(size_t index) {
    using namespace Segue::Preset;
    constexpr std::array<Departure, 7> EDGES{
        Crumble{},
        Melt{.freeze_outgoing = false},
        Crumble{.frames = 5, .freeze_outgoing = false},
        Melt{.frames = 5},
        Lerp{.frames = 5, .freeze_outgoing = true},
        Fade{.frames = 5, .freeze_outgoing = true},
        Collapse{.frames = 5, .freeze_outgoing = true}};
    auto value = GridSpace<SMALL_W, SMALL_H>::initial_params();
    value.get<"source">().cell_scale += 0.1f * static_cast<float>(index);
    value.get<"color">().palette_cycle_speed = 0.0f;
    value.get<"color">().palette_chroma =
        0.2f + 0.1f * static_cast<float>(index);
    return {value, EDGES[index]};
  }

  /** @return Probe preset binding. */
  static consteval auto choreography_hooks() {
    return Base::choreography_hooks()
        .template extend<
            DepartureProbe,
            Control::HookBinding<Control::ChoreographyHook::PRESET_ROW,
                                 &DepartureProbe::preset>>();
  }

  /** @return Progress steps consumed. */
  uint16_t elapsed() const { return transition.elapsed_frames; }
  /** @return Whether the edge is still active. */
  bool active() const { return transition.active; }
  /** @return Live grid scale. */
  float scale() const { return params.get<"source">().cell_scale; }
};

/// Interpolation is bounded by the render clip and the two arm time seams.
inline void test_elemental_circle_rows() {
  constexpr int W = 288, H = 144;
  using FX = Elemental<W, H>;
  const auto params = FX::preset(1).params;
  const FX::ScreenRows rows(params, &params);
  const Pixel sentinel(65535, 0, 0);
  for (const auto &[lo, hi] :
       std::array<std::pair<int, int>, 3>{{{0, W}, {17, 183}, {0, 35}}}) {
    reset_globals();
    StubEffect effect(W, H);
    effect.set_margin(hi == 35 ? 4 : 0);
    effect.set_clip(0, H, lo, hi);
    Canvas canvas(effect);
    std::fill_n(canvas.data(), W * H, sentinel);
    const auto clip = canvas.clip().x_clip();
    const auto value = [](int x) {
      return static_cast<uint16_t>((x < W / 2 ? 200 : 30000) + 100 * x);
    };
    Scan::Shader::draw_column_times<W, H>(
        canvas, [](int c) { return c; },
        [&](int, int x) {
          return [&, x](float, float) { return Pixel(value(x), 0, 0); };
        },
        rows);
    int worst = 0;
    for (int x = 0; x < W; ++x)
      for (int y = 0; y < H; ++y)
        worst = std::max(worst,
                         std::abs(int(canvas(x, y).r) -
                                  (clip.clipped(x) ? sentinel.r : value(x))));
    HS_EXPECT_LE(worst, 1);
  }
  HS_EXPECT_GT(rows.column_stride(0), 1);
  HS_EXPECT_EQ(rows.column_stride(H / 2), 1);
  const FX::ScreenRows still(FX::preset(0).params);
  HS_EXPECT_EQ(still.column_stride(0), 1);
}

/// On-demand noise taps reproduce the eager byte cube, including retained taps.
inline void test_elemental_circle_cube() {
  namespace M = Pullback::Modulation;
  using FX = Elemental<SMALL_W, SMALL_H>;
  for (int i : {1, 2, 3}) {
    const auto params = FX::preset(i).params;
    for (const auto &config : {params.get<"modulate">().modulation,
                               params.get<"modulate1">().modulation}) {
      M::Resources<> full, partial;
      auto clock = M::init(config);
      clock.phase.phase_turns = 0.2375f;
      full.prepare(config, clock);
      const auto &lazy = M::prepare_visible(partial, config, clock);
      HS_EXPECT_TRUE(lazy.evaluate == M::sample_partial_noise);
      HS_EXPECT_EQ(partial.table.front(), INT8_MIN);
      M::Prepared copy;
      auto retained = partial.table;
      M::retain(&lazy, copy, retained);
      constexpr int n = Pattern::SphereLutView::FACE_STEPS;
      for (int face = 0; face < 6; ++face)
        for (int y = 0; y < n; y += 2)
          for (int x = 0; x < n; x += 2)
            M::fill_noise_tap(copy, (face * n + y) * n + x);
      HS_EXPECT_EQ(partial.table.front(), INT8_MIN);
      HS_EXPECT_TRUE(full.table == retained);
    }
  }
}

/// The specialized column follows the ordered engine for the authored bank and edits.
inline void test_elemental_circle_columns() {
  using FX = Elemental<SMALL_W, SMALL_H>;
  using Lut = math::TrigLUT<SMALL_W, SMALL_H>;
  using Pipe = FX::RenderPipeline;
  for (int i : {0, 1, 2, 3, 4, 5}) {
    reset_globals();
    const ScopedTemporalSampling sampling(true);
    FX effect;
    effect.init();
    auto params = FX::preset(i < 4 ? i : 0).params;
    if (i == 4)
      params.get<"displace1">().direction = 0.2f;
    if (i == 5)
      params.get<"color">().phase_oscillation_speed = 0.01f;
    ComposedFrameWhiteBox::set_params(effect, params);
    draw_pinned_frame(effect, 0);
    const auto previous = ComposedFrameWhiteBox::current_frame(effect);
    draw_pinned_frame(effect, 1);
    const auto &current = ComposedFrameWhiteBox::current_frame(effect);
    const Pullback::FrameInterval interval(previous, current);
    std::optional<FX::Frame> cache;
    int worst = 0;
    for (int x = 0; x < SMALL_W / 2; ++x) {
      const float t = Spacetime::SamplingSurface<SMALL_W>::time(x);
      FX::Frame reference(interval, t);
      const auto basis = FX::rotation_basis(reference, x);
      const auto stack = Pipe::bind_modulation_stack<FX>(reference);
      const auto &frame = FX::prepare_interval_column(cache, interval, t);
      const auto shader = FX::prepare_column_shader(frame, x);
      for (int y = 0; y < SMALL_H; ++y) {
        const auto actual = shader(Lut::sin_phi[y], Lut::cos_phi[y]);
        const auto expected = Pipe::shade_rotated_column(
            Lut::sin_phi[y], Lut::cos_phi[y], reference, basis, stack);
        worst = std::max<int>(worst,
                              max_channel_gap(actual.color * actual.alpha,
                                              expected.color * expected.alpha));
      }
    }
    HS_EXPECT_LE(worst, DOCUMENT_CHANNEL_TOLERANCE);
    hs::clear_mock_time();
  }
}

/// Moving hue noise yields the same column before and after a full cube bake.
inline void test_elemental_lazy_hue_column() {
  namespace M = Pullback::Modulation;
  using FX = Elemental<SMALL_W, SMALL_H>;
  using Lut = math::TrigLUT<SMALL_W, SMALL_H>;
  reset_globals();
  const ScopedTemporalSampling sampling(true);
  FX effect;
  effect.init();
  auto params = FX::preset(0).params;
  auto &config = params.get<"modulate">().modulation;
  config.noise.speed = 0.0005f;
  config.mechanic.amount = 0.3f;
  ComposedFrameWhiteBox::set_params(effect, params);
  ComposedHistory<FX> history;
  history.capture(effect.frame_for_test(), persistent_arena);
  ComposedFrameWhiteBox::advance(effect);
  const auto current = effect.frame_for_test();
  const Pullback::FrameInterval interval(history.previous, current);
  const FX::Frame frame(interval, 0.5f);
  const auto &layer = std::get<6>(frame.prepared);
  const auto shade = [&] {
    const auto shader = FX::prepare_column_shader(frame, SMALL_W / 4);
    std::array<Pixel, SMALL_H> result;
    for (int y = 0; y < SMALL_H; ++y) {
      const auto value = shader(Lut::sin_phi[y], Lut::cos_phi[y]);
      result[y] = value.color * value.alpha;
    }
    return result;
  };
  const auto lazy = shade();
  for (const auto *source : {layer.previous, layer.current}) {
    HS_EXPECT_TRUE(source && source->evaluate == M::sample_partial_noise);
    if (!source || source->evaluate != M::sample_partial_noise)
      return;
    constexpr int N = Pattern::SphereLutView::FACE_STEPS;
    for (int face = 0; face < Pattern::SphereLutView::FACE_COUNT; ++face)
      for (int y = 0; y < N; y += 2)
        for (int x = 0; x < N; x += 2)
          M::fill_noise_tap(*source, (face * N + y) * N + x);
  }
  HS_EXPECT_TRUE(lazy == shade());
}

/// Circle blends two live presets at the authored rim and adopts the target.
inline void test_elemental_circle_live_endpoints() {
  using FX = Elemental<SMALL_W, SMALL_H>;
  const auto edge = std::get<Segue::Preset::Circle>(FX::preset_departure(0));
  enum class Mode { SOURCE, TARGET, REVEAL };
  const auto render = [&](Mode mode) {
    reset_globals();
    const ScopedTemporalSampling sampling(false);
    FX effect;
    effect.init();
    draw_pinned_frame(effect, 0);
    if (mode == Mode::REVEAL)
      HS_EXPECT_TRUE(effect.start_document_transition(0, 1));
    if (mode == Mode::TARGET) {
      HS_EXPECT_TRUE(effect.selectPreset(1));
      effect.setAnimationsPaused(false);
    }
    std::vector<std::vector<Pixel>> frames;
    for (int step = 1; step <= edge.frames; ++step) {
      draw_pinned_frame(effect, step);
      capture_frame<SMALL_W, SMALL_H>(effect, frames.emplace_back());
    }
    return frames;
  };
  const auto source = render(Mode::SOURCE);
  const auto target = render(Mode::TARGET);
  const auto reveal = render(Mode::REVEAL);
  const int middle = edge.frames / 2 - 1;
  const Segue::Preset::CircleRim rim(
      edge.easing(static_cast<float>(middle + 1) / edge.frames), edge.antialias,
      SMALL_H);
  size_t outgoing = 0;
  size_t incoming = 0;
  size_t blended = 0;
  int worst = 0;
  for (int y = 0; y < SMALL_H; ++y) {
    for (int x = 0; x < SMALL_W; ++x) {
      const size_t index = y * SMALL_W + x;
      const auto &old = source[middle][index];
      const auto &next = target[middle][index];
      const float z = math::pixel_to_vector<SMALL_W, SMALL_H>(x, y).z;
      const float weight = rim.weight(z);
      const Pixel wanted = old.lerp16(next, frac_to_q16(weight));
      const Pixel actual = reveal[middle][index];
      worst = std::max<int>(worst, max_channel_gap(actual, wanted));
      if (old != next) {
        outgoing += weight == 0.0f;
        incoming += weight == 1.0f;
        blended += actual != old && actual != next;
      }
    }
  }
  HS_EXPECT_GT(outgoing, size_t{0});
  HS_EXPECT_GT(incoming, size_t{0});
  HS_EXPECT_GT(blended, size_t{0});
  HS_EXPECT_LE(worst, 1);
  HS_EXPECT_TRUE(reveal.back() == target.back());
}

/// Holds the appropriate interval through each frozen motion phase.
inline void test_composed_departure_motion() {
  for (bool timed : {false, true}) {
    reset_globals();
    const ScopedTemporalSampling sampling(timed);
    const auto arrival_color = DepartureProbe::preset(1).params.get<"color">();
    const auto recipe = PaletteCycleStyle{GridSpaceSpec::HARMONY}.endpoint(
        0, 0, arrival_color.palette_chroma);
    BakedPaletteStorage arrival_palette;
    arrival_palette.bake(persistent_arena, recipe);
    DepartureProbe effect;
    effect.init();
    auto draw = [&] {
      effect.draw_frame();
      effect.advance_display();
      std::vector<Pixel> pixels;
      capture_frame<SMALL_W, SMALL_H>(effect, pixels);
      return pixels;
    };
    draw();
    const size_t storage = persistent_arena.get_offset();
    for (size_t index = 0; index < DepartureProbe::PRESET_IDS.size(); ++index) {
      HS_CONTEXT("edge", index);
      const auto edge = DepartureProbe::preset(index).segue;
      const bool frozen = Segue::Preset::freezes_outgoing(edge);
      const bool crumble = std::holds_alternative<Segue::Preset::Crumble>(edge);
      const bool frozen_arrival = frozen && crumble;
      const auto duration = Segue::Preset::frames(edge);
      const auto handoff = index < 4    ? Segue::Preset::clear_step(duration)
                           : index == 4 ? duration
                                        : 3;
      const auto next = (index + 1) % DepartureProbe::PRESET_IDS.size();
      HS_EXPECT_TRUE(effect.start_document_transition(index, next));
      const auto arm = draw();
      HS_EXPECT_EQ(effect.elapsed(), 0);
      const auto start = Timeline::frame();
      const auto scale = effect.scale();
      for (int step = 1; step <= duration; ++step) {
        HS_CONTEXT("step", step);
        const auto pixels = draw();
        HS_EXPECT_EQ(effect.elapsed(), step);
        HS_EXPECT_EQ(effect.active(), step < duration);
        if (frozen && (step <= handoff || frozen_arrival))
          HS_EXPECT_EQ(Timeline::frame(), start);
        else
          HS_EXPECT_GT(Timeline::frame(), start);
        if (index < 4) {
          if (step <= 2 && frozen)
            HS_EXPECT_TRUE(pixels == arm);
          const int arrival_probe =
              handoff + (crumble ? std::max(1, (duration - handoff) / 2) : 1);
          if (step == handoff || step == arrival_probe || step == 3 ||
              step == duration) {
            const bool black =
                std::all_of(pixels.begin(), pixels.end(),
                            [](Pixel pixel) { return pixel == Pixel{}; });
            HS_EXPECT_EQ(black, step == handoff);
          }
        }
        if (frozen_arrival && step == handoff + 1) {
          const auto &frame = ComposedFrameWhiteBox::current_frame(effect);
          HS_EXPECT_TRUE(frame.palette->same_entries(arrival_palette.view()));
        }
        if (index == 4 && step == 2)
          HS_EXPECT_GT(effect.scale(), scale);
        if (frozen && (step == 2 || (frozen_arrival && handoff - 1 <= step &&
                                     step <= handoff + 1 && step < duration))) {
          effect.setAnimationsPaused(true);
          const auto paused = draw();
          if (index <= 4)
            HS_EXPECT_TRUE(paused == pixels);
          HS_EXPECT_EQ(effect.elapsed(), step);
          HS_EXPECT_EQ(Timeline::frame(), start);
          effect.setAnimationsPaused(false);
        }
      }
      if (frozen_arrival) {
        draw();
        HS_EXPECT_EQ(Timeline::frame(), start + 1);
      }
      HS_EXPECT_EQ(
          effect.scale(),
          DepartureProbe::preset(next).params.get<"source">().cell_scale);
      HS_EXPECT_EQ(persistent_arena.get_offset(), storage);
    }
  }
}

/** @brief GridSpace joined to itself by a Fade departure, advancing a Mobius
 *         placement once per logical frame and counting its draws. */
class FadeAdvanceProbe
    : public Pullback::ComposedEffect<SMALL_W, SMALL_H, FadeAdvanceProbe,
                                      GridSpaceSpec> {
  using Base = Pullback::ComposedEffect<SMALL_W, SMALL_H, FadeAdvanceProbe,
                                        GridSpaceSpec>;

public:
  /** @brief Stable effect identity of the probe. */
  static constexpr std::string_view EFFECT_ID = "fade-advance-probe";
  /** @brief Stable identifiers exported for the probe presets. */
  static constexpr std::array<std::string_view, 2> PRESET_IDS{"first",
                                                              "second"};
  /** @brief Version of the serialized parameter schema. */
  static constexpr uint32_t PARAMETER_SCHEMA_VERSION = 1;
  /** @brief Frames spent on each preset before automatic selection. */
  static constexpr uint16_t PRESET_DWELL_FRAMES = 600;
  /** @brief Frames of each Fade departure. */
  static constexpr uint16_t FADE_FRAMES = 8;
  /** @brief Flow the placement controls follow, one step per frame. */
  static constexpr math::MobiusGenerator FLOW{
      {0.3f, 0.5f}, {0.2f, -0.1f}, {-0.15f, 0.25f}};

  /** @brief Builds the initial controls of the probe.
   * @return Initial parameter block. */
  static constexpr Params initial_params() {
    return GridSpace<SMALL_W, SMALL_H>::initial_params();
  }
  /** @brief Returns a preset departing by Fade.
   * @return The initial parameters and a FADE_FRAMES Fade. */
  static constexpr PresetEntry<Params> preset(size_t) {
    return {initial_params(), Segue::Preset::Fade{FADE_FRAMES}};
  }
  /** @brief Binds the probe choreography customizations.
   * @return Type-only list of choreography bindings. */
  static consteval auto choreography_hooks() {
    return Base::choreography_hooks()
        .template extend<
            FadeAdvanceProbe,
            Control::HookBinding<Control::ChoreographyHook::INITIAL_PARAMS,
                                 &FadeAdvanceProbe::initial_params>,
            Control::HookBinding<Control::ChoreographyHook::PRESET_ROW,
                                 &FadeAdvanceProbe::preset>>();
  }

  /** @brief Steps the controls along FLOW and advances the placement. */
  void advance_composed() {
    controls = math::mobius_exp(FLOW, 0.05f * static_cast<float>(++advances));
    placement.advance();
  }

  /** @brief Counts a draw.
   * @tparam Interval Frame-interval sampler. */
  template <typename Interval> void draw_composed(Canvas &, const Interval &) {
    ++draws;
  }

  math::MobiusParams controls;                 ///< Live placement controls.
  Render::MobiusPlacement placement{controls}; ///< Advanced placement.
  int advances = 0;                            ///< advance_composed() calls.
  int draws = 0;                               ///< draw_composed() calls.
};

static_assert(FadeAdvanceProbe::advances_frames());

/** @brief A composed placement advances on every logical frame of a Fade,
 *         including its dark frame that draws nothing, so each interval
 *         starts at the previous frame's committed endpoint. */
inline void test_composed_advance_runs_on_dark_fade_frames() {
  reset_globals();
  pin_frame_clock(0);
  const ScopedTemporalSampling sampling(true);
  auto effect = std::make_unique<FadeAdvanceProbe>();
  effect->init();
  HS_EXPECT_TRUE(effect->start_document_transition(0, 1));
  const math::Vector p = math::Vector(0.4f, -0.3f, 0.86f).normalized();
  std::optional<math::MobiusParams> committed;
  int dark = 0;
  for (int tick = 1; tick <= FadeAdvanceProbe::FADE_FRAMES; ++tick) {
    HS_CONTEXT("tick", tick);
    pin_frame_clock(tick);
    const int advances = effect->advances, draws = effect->draws;
    effect->draw_frame();
    effect->advance_display();
    HS_EXPECT_EQ(effect->advances, advances + 1);
    dark += effect->draws == draws;
    HS_EXPECT_VEC(effect->placement.at(1.0f).to_display(p),
                  math::mobius_transform(p, effect->controls), 1e-5f);
    if (committed)
      HS_EXPECT_VEC(effect->placement.at(0.0f).to_display(p),
                    math::mobius_transform(p, *committed), 1e-5f);
    committed = effect->controls;
  }
  HS_EXPECT_EQ(dark, 1);
}

/** @brief Factored columns match the ordinary GridSpace renderer. */
inline void test_composed_factored_columns_match_pixels() {
  constexpr int W = 96, H = 20, FRAMES = 5;
  const auto render = []<typename FX>(bool temporal_sampling) {
    reset_globals();
    const ScopedTemporalSampling sampling(temporal_sampling);
    FX effect;
    effect.init();
    RenderRun run;
    for (int frame = 0; frame < FRAMES; ++frame) {
      pin_frame_clock(frame);
      effect.draw_frame();
      effect.advance_display();
      record_frame<W, H>(run, effect);
    }
    return std::move(run.frames);
  };
  for (bool sampling : {false, true}) {
    HS_CONTEXT("sampling", sampling);
    const auto reference =
        render.template operator()<GridSpace<W, H>>(sampling);
    const auto factored =
        render.template operator()<FactoredColumnProbe>(sampling);
    HS_EXPECT_SIZE_OR_RETURN(factored, reference.size());
    HS_EXPECT_GT(
        expect_frames_within("factored columns", factored, reference, 1), 0);
  }
}

/** @brief Both arms use absolute column timing through clock rollover. */
inline void test_temporal_clock_sampling() {
  HS_CONTEXT("temporal clock sampling");
  for (int x = 0; x < 144; ++x) {
    HS_EXPECT_NEAR(Spacetime::SamplingSurface<288>::time(x), x / 144.0f, 0.0f);
    HS_EXPECT_NEAR(Spacetime::surface_time(x + 144, 288), x / 144.0f, 0.0f);
  }
  HS_EXPECT_NEAR(Spacetime::sample_clock(0.99f, 0.01f, 0.5f, 1.0f), 1.0f,
                 1e-6f);
  HS_EXPECT_NEAR(Spacetime::sample_clock(0.01f, 0.99f, 0.5f, 1.0f), 0.0f,
                 1e-6f);
  const float last = Spacetime::sample_clock(0.98f, 0.0f, 143.0f / 144, 1.0f);
  HS_EXPECT_NEAR(1.0f - last, 0.02f / 144, 1e-6f);

  using FX = GridSpace<96, 20>;
  typename FX::FrameState from{}, to{};
  from.params = FX::initial_params();
  to.params = from.params;
  from.resources.template get<"outer_warp">().phase = 0.99f;
  to.resources.template get<"outer_warp">().phase = 0.01f;
  from.resources.template get<"outer_warp">().rotation = 6.25f;
  to.resources.template get<"outer_warp">().rotation = 0.03f;
  to.outer_conjugate = math::make_rotation(math::Y_AXIS, 0.4f);
  const auto middle = Spacetime::sample_frame(from, to, 0.5f);
  HS_EXPECT_NEAR(middle.resources.template get<"outer_warp">().phase, 1.0f,
                 1e-6f);
  HS_EXPECT_NEAR(middle.resources.template get<"outer_warp">().rotation,
                 6.281592653589793f, 1e-6f);
  const math::Quaternion expected_value =
      math::make_rotation(math::Y_AXIS, 0.2f);
  HS_EXPECT_NEAR(math::dot(middle.outer_conjugate, expected_value), 1.0f,
                 1e-6f);
  HS_EXPECT_NEAR(Spacetime::sample_frame(from, to, 0.0f)
                     .resources.template get<"outer_warp">()
                     .phase,
                 0.99f, 0.0f);
  HS_EXPECT_NEAR(Spacetime::sample_frame(from, to, 1.0f)
                     .resources.template get<"outer_warp">()
                     .phase,
                 0.01f, 0.0f);

  from.resources.template get<"source">().primary = 6.2f;
  to.resources.template get<"source">().primary = 0.1f;
  from.resources.template get<"source">().secondary = 0.1f;
  to.resources.template get<"source">().secondary = 6.2f;
  from.resources.template get<"source">().angle = 6.25f;
  to.resources.template get<"source">().angle = 0.03f;
  from.resources.template get<"source">().noise_time = 0.99f;
  to.resources.template get<"source">().noise_time = 0.01f;
  from.palette_oscillation_phase = 0.02f;
  to.palette_oscillation_phase = 0.98f;
  for (int variant = 0; variant < 3; ++variant) {
    if (variant == 1) {
      from.palette_mapping = Pullback::Color::PaletteMappingWeights::single(
          Pullback::Color::PaletteMapping::LINEAR);
      to.palette_mapping = Pullback::Color::PaletteMappingWeights::single(
          Pullback::Color::PaletteMapping::CUP);
      to.params.template get<"source">().cell_scale = 2.7f;
      to.params.template get<"outer_warp">().rotation_rate = 0.3f;
      to.params.template get<"color">().palette_mapping =
          Pullback::Color::PaletteMapping::CUP;
    }
    if (variant == 2)
      from.params = to.params;
    for (float angle : {0.0f, 0.0001f, 0.02f, 0.4f, 3.2f, 6.2f}) {
      to.projection_conjugate = math::make_rotation(math::X_AXIS, angle);
      to.outer_conjugate = -math::make_rotation(math::Y_AXIS, angle);
      const Pullback::FrameInterval sampler(from, to);
      for (int column = 0; column <= 144; ++column) {
        const float fraction = column / 144.0f;
        const auto actual = sampler.at(fraction);
        const auto expected = sample_frame_reference(from, to, fraction);
        HS_EXPECT_EQ(actual.palette_mapping.exact,
                     expected.palette_mapping.exact);
        HS_EXPECT_TRUE(actual.palette_mapping.values ==
                       expected.palette_mapping.values);
        HS_EXPECT_QUAT(actual.projection_conjugate,
                       expected.projection_conjugate, 1e-7f);
        HS_EXPECT_QUAT(actual.outer_conjugate, expected.outer_conjugate, 1e-7f);
        HS_EXPECT_NEAR(actual.palette_oscillation_phase,
                       expected.palette_oscillation_phase, 0.0f);
        actual.params.visit([&]<typename Resource>(const auto &family) {
          const auto &expected_family =
              expected.params.template get<Resource::KEY>();
          for (const auto &field : Resource::Family::FIELDS)
            HS_EXPECT_NEAR(family.*field.member, expected_family.*field.member,
                           0.0f);
        });
        HS_EXPECT_NEAR(actual.resources.template get<"outer_warp">().rotation,
                       expected.resources.template get<"outer_warp">().rotation,
                       0.0f);
        if (column == 72)
          HS_EXPECT_NEAR(actual.resources.template get<"outer_warp">().rotation,
                         6.281592653589793f, 1e-6f);
        const auto &a = actual.resources.template get<"source">();
        const auto &b = expected.resources.template get<"source">();
        HS_EXPECT_NEAR(a.primary, b.primary, 0.0f);
        HS_EXPECT_NEAR(a.secondary, b.secondary, 0.0f);
        HS_EXPECT_NEAR(a.angle, b.angle, 0.0f);
        HS_EXPECT_NEAR(a.noise_time, b.noise_time, 0.0f);
        HS_EXPECT_NEAR(actual.resources.template get<"outer_warp">().phase,
                       expected.resources.template get<"outer_warp">().phase,
                       0.0f);
      }
    }
  }

  using SurfaceParams = Pullback::ComposedDetail::ParameterSet<
      Pullback::ComposedDetail::ResourceList<
          Pullback::ParameterResource<"surface", Pullback::SurfaceNoiseParams,
                                      Pullback::ResourceKind::SURFACE>>>;
  Pullback::FrameIntervalState<SurfaceParams> surface_from{}, surface_to{};
  surface_from.resources.template get<"surface">().phase = 0.99f;
  surface_to.resources.template get<"surface">().phase = 0.01f;
  const Pullback::FrameInterval surface_sampler(surface_from, surface_to);
  for (int column = 0; column <= 144; ++column) {
    const float fraction = column / 144.0f;
    const auto actual = surface_sampler.at(fraction);
    const auto expected =
        sample_frame_reference(surface_from, surface_to, fraction);
    HS_EXPECT_NEAR(actual.resources.template get<"surface">().phase,
                   expected.resources.template get<"surface">().phase, 0.0f);
    if (column == 72) {
      HS_EXPECT_NEAR(actual.resources.template get<"surface">().phase, 1.0f,
                     1e-6f);
      HS_EXPECT_NEAR(expected.resources.template get<"surface">().phase, 1.0f,
                     1e-6f);
    }
  }

  using RippleParams = Pullback::ComposedDetail::ParameterSet<
      Pullback::ComposedDetail::ResourceList<
          Pullback::ParameterResource<"surface", Pullback::PeriodicRippleParams,
                                      Pullback::ResourceKind::SURFACE>>>;
  Pullback::FrameIntervalState<RippleParams> ripple_from{}, ripple_to{};
  ripple_from.params.template get<"surface">().period = 2.0f;
  ripple_from.resources.template get<"surface">().phase = 1.99f;
  ripple_to.resources.template get<"surface">().phase = 0.01f;
  for (float period : {2.0f, 3.0f}) {
    ripple_to.params.template get<"surface">().period = period;
    const Pullback::FrameInterval sampler(ripple_from, ripple_to);
    for (int column = 0; column <= 144; ++column) {
      const float fraction = column / 144.0f;
      const auto actual = sampler.at(fraction);
      const auto expected =
          sample_frame_reference(ripple_from, ripple_to, fraction);
      HS_EXPECT_NEAR(actual.resources.template get<"surface">().phase,
                     expected.resources.template get<"surface">().phase, 0.0f);
      if (column == 72 && period == 3.0f)
        HS_EXPECT_NEAR(actual.resources.template get<"surface">().phase, 2.25f,
                       1e-6f);
    }
  }
}

/** @brief Affine scales and shear follow the periodic warp cycle. */
inline void test_temporal_affine_cycle() {
  HS_CONTEXT("temporal affine cycle");
  for (float phase : {0.0f, 0.25f, 0.5f, 0.99f, 1.01f}) {
    Pullback::AffineParams warp;
    for (const auto &params :
         {std::array{1.0f, 1.0f, 0.0f}, std::array{0.7f, 1.8f, 0.4f},
          std::array{1.8f, 0.7f, -0.6f}}) {
      warp.scale_x = params[0];
      warp.scale_y = params[1];
      warp.shear = params[2];
      const auto actual = Pullback::Warp::prepare(
          warp, phase, 0.3f, Pullback::square_lattice(1.2f));
      const float cycle = cosf(math::TWO_PI_F * math::wrap_t(phase));
      HS_EXPECT_NEAR(
          actual.affine.inverse_scale_x,
          warp.scale_x == 1.0f ? 1.0f : 1.0f / powf(warp.scale_x, cycle), 0.0f);
      HS_EXPECT_NEAR(
          actual.affine.inverse_scale_y,
          warp.scale_y == 1.0f ? 1.0f : 1.0f / powf(warp.scale_y, cycle), 0.0f);
      HS_EXPECT_NEAR(actual.affine.shear, warp.shear * cycle, 0.0f);
    }
  }
}

/** @brief Nested sampling guards each restore the mode they entered with. */
inline void test_scoped_temporal_sampling_restores_entering_mode() {
  HS_CONTEXT("scoped temporal sampling restores entering mode");
  Spacetime::set_flat_surface(true);
  {
    const ScopedTemporalSampling outer(false);
    HS_EXPECT_TRUE(Spacetime::flat_surface());
    {
      const ScopedTemporalSampling inner(true);
      HS_EXPECT_FALSE(Spacetime::flat_surface());
    }
    HS_EXPECT_TRUE(Spacetime::flat_surface());
  }
  HS_EXPECT_TRUE(Spacetime::flat_surface());
  {
    const ScopedTemporalSampling column_basis(true);
    HS_EXPECT_FALSE(Spacetime::flat_surface());
  }
  HS_EXPECT_TRUE(Spacetime::flat_surface());
  Spacetime::set_flat_surface(false);
}

/** @brief Custom shading and row masks apply on fixed and column-time frames. */
inline void test_temporal_custom_shade_is_authoritative() {
  HS_CONTEXT("temporal custom shade is authoritative");
  const auto check = []<typename Spec>() {
    reset_globals();
    TemporalShadeProbe<Spec> custom;
    custom.init();
    for (bool enabled : {true, false, true}) {
      Spacetime::set_flat_surface(!enabled);
      custom.draw_frame();
      custom.advance_display();
      HS_EXPECT_TRUE(custom.get_pixel(0, 0) == Pixel(500, 1000, 1500));
      HS_EXPECT_TRUE(custom.get_pixel(0, 1) == Pixel{});
      HS_EXPECT_TRUE(custom.get_pixel(47, 19) == Pixel(500, 1000, 1500));
    }
  };
  check.template operator()<FactoredGridSpaceSpec>();
  check.template operator()<KnotworkSpec>();
}

/** @brief Endpoints with equal palette tables colour as the current one. */
inline void test_temporal_equal_palettes_color_as_current() {
  HS_CONTEXT("temporal equal palettes");
  reset_globals();
  using FX = GridSpace<96, 20>;
  FX effect;
  effect.init();
  effect.draw_frame();
  effect.advance_display();
  const auto current = effect.frame_for_test();
  ComposedHistory<FX> history;
  history.capture(current, persistent_arena);
  using PathPalette = Pullback::Color::GeneratedPalette<Pullback::ColorProvider<
      FX::Binding, Pullback::Color::BrightnessEnvelope::CUP>>;
  const Pullback::FrameInterval equal(history.previous, current);
  auto sample = equal.at(0.5f);
  HS_EXPECT_TRUE(Spacetime::sample_frame(history.previous, current, 0.5f)
                     .temporal.same_palette);
  HS_EXPECT_TRUE(sample.temporal.same_palette);
  sample.params.template get<"modulation">().modulation.mechanic.amount = 0.3f;
  sample.params.template get<"modulation">().modulation.enabled = false;
  const auto prepared = PathPalette::prepare(sample);
  HS_EXPECT_NEAR(prepared.fraction, 1.0f, 0.0f);
  auto interpolated = sample;
  interpolated.temporal.same_palette = false;
  interpolated.temporal.fraction = 0.5f;
  const auto blended = PathPalette::prepare(interpolated);
  HS_EXPECT_NEAR(blended.fraction, 0.5f, 0.0f);
  for (int index = 0; index < 257; ++index) {
    Pullback::FieldSample field{};
    field.value = static_cast<float>(index) / 256;
    field.coverage = 0.75f;
    field.path_length = static_cast<float>(index) * 0.37f;
    const Color4 a = Pullback::Color::finish(
        PathPalette::apply_endpoint(field, interpolated, blended, true));
    const Color4 b = Pullback::Color::finish(
        PathPalette::apply_endpoint(field, interpolated, blended, false));
    HS_EXPECT_TRUE(a.color == b.color);
    HS_EXPECT_NEAR(a.alpha, b.alpha, 0.0f);
  }
}

/** @brief Column samples interpolate parameters as the whole set does when
 *  only some families move. */
inline void test_temporal_moving_families_interpolate() {
  HS_CONTEXT("temporal moving families");
  reset_globals();
  using FX = GridSpace<96, 20>;
  FX effect;
  effect.init();
  effect.draw_frame();
  effect.advance_display();
  const auto current = effect.frame_for_test();
  ComposedHistory<FX> history;
  history.capture(current, persistent_arena);
  auto moved = current;
  moved.params.template get<"modulation">().modulation.mechanic.amount += 0.25f;
  auto &start_config =
      history.previous.params.template get<"modulation">().modulation;
  auto &end_config = moved.params.template get<"modulation">().modulation;
  start_config.noise.scale = 1.0f;
  start_config.noise.speed = -0.001f;
  end_config.noise.scale = 4.0f;
  end_config.noise.speed = 0.001f;
  const auto midpoint =
      Pullback::interpolate(history.previous.params, moved.params, 0.5f);
  HS_EXPECT_NEAR(midpoint.template get<"modulation">().modulation.noise.scale,
                 2.0f, 1e-6f);
  HS_EXPECT_NEAR(midpoint.template get<"modulation">().modulation.noise.speed,
                 0.0f, 1e-8f);

  const Pullback::FrameInterval sampler(history.previous, moved);
  for (const float fraction : {0.1f, 0.37f, 0.5f, 0.9f}) {
    HS_CONTEXT("fraction per mille", static_cast<int>(fraction * 1000.0f));
    const auto sampled = sampler.at(fraction).params;
    const auto expected =
        Pullback::interpolate(history.previous.params, moved.params, fraction);
    sampled.visit([&]<typename Resource>(const auto &family) {
      using Family = typename Resource::Family;
      const auto &expected_family = expected.template get<Resource::KEY>();
      for (const auto &field : Family::FIELDS)
        HS_EXPECT_NEAR(family.*field.member, expected_family.*field.member,
                       0.0f);
      if constexpr (requires { Family::TOPOLOGY; })
        for (const auto &field : Family::TOPOLOGY)
          HS_EXPECT_EQ(family.*field.member, expected_family.*field.member);
      if constexpr (Resource::KIND == Pullback::ResourceKind::MODULATION)
        HS_EXPECT_TRUE(family.modulation == expected_family.modulation);
    });
  }
}

/** @brief Modulation interpolation retains discrete target topology. */
inline void test_modulation_interpolate_retains_target_topology() {
  Pullback::Modulation::Config from;
  from.source = Pattern::SourceKind::SPHERE_SMOOTH_GRID;
  from.evaluation = Pattern::Evaluation::BAKED_CUBE;
  from.grid.frequency = 0.04f;
  from.grid.frequency_b = 1.96f;
  auto to = from;
  to.grid.frequency = 1.08f;
  to.grid.frequency_b = 0.92f;
  for (int step = 0; step <= 16; ++step)
    HS_EXPECT_TRUE(Pullback::Modulation::valid(
        Pullback::Modulation::interpolate(from, to, step / 16.0f)));

  for (bool variant_mismatch : {false, true}) {
    Pullback::Modulation::Config start, end;
    start.noise.basis = Pattern::NoiseBasis::FBM3;
    start.noise.variant = Pattern::NoiseVariant::OCTAVE_CONTOUR;
    start.noise.contrast = 2.0f;
    end = start;
    if (variant_mismatch) {
      start.noise.basis = end.noise.basis = Pattern::NoiseBasis::SIMPLEX;
      end.noise.variant = Pattern::NoiseVariant::CONFIGURED_SINGLE;
      end.noise.contrast = 0.0f;
    } else {
      end.noise.basis = Pattern::NoiseBasis::RIDGED3;
      end.noise.contrast = 6.0f;
    }
    HS_EXPECT_TRUE(Pullback::Modulation::valid(start));
    HS_EXPECT_TRUE(Pullback::Modulation::valid(end));
    for (float fraction : {.25f, .5f, .75f}) {
      const auto sampled =
          Pullback::Modulation::interpolate(start, end, fraction);
      HS_EXPECT_TRUE(Pullback::Modulation::valid(sampled));
      HS_EXPECT_EQ(sampled.noise.basis, end.noise.basis);
      HS_EXPECT_EQ(sampled.noise.variant, end.noise.variant);
      HS_EXPECT_EQ(sampled.noise.contrast, end.noise.contrast);
    }
  }
}

/** @brief Retained resources survive subsequent live bakes. */
inline void test_temporal_owned_resources() {
  HS_CONTEXT("temporal owned resources");
  reset_globals();
  using FX = GridSpace<96, 20>;
  FX effect;
  effect.init();
  auto params = FX::initial_params();
  params.template get<"modulation">().modulation.noise.speed = .001f;
  ComposedFrameWhiteBox::set_params(effect, params);
  effect.draw_frame();
  effect.advance_display();
  const auto current = effect.frame_for_test();
  ComposedHistory<FX> history;
  history.capture(current, persistent_arena);
  HS_EXPECT_TRUE(history.previous.palette != current.palette);
  HS_EXPECT_TRUE(
      history.previous.resources.template get<"modulation">().modulation !=
      current.resources.template get<"modulation">().modulation);
  HS_EXPECT_TRUE(
      history.previous.resources.template get<"modulation">()
          .modulation->cube.data !=
      current.resources.template get<"modulation">().modulation->cube.data);
  std::array<float, 8> retained_samples{}, live_samples{};
  const auto direction = [](size_t index) {
    return Pattern::SphereDirection::from(
        math::Vector(1.0f, float(index) * .3f - 1.0f, .37f));
  };
  for (size_t index = 0; index < retained_samples.size(); ++index) {
    retained_samples[index] = Pullback::Modulation::sample(
        *history.previous.resources.template get<"modulation">().modulation,
        direction(index));
    live_samples[index] = Pullback::Modulation::sample(
        *current.resources.template get<"modulation">().modulation,
        direction(index));
    HS_EXPECT_EQ(retained_samples[index], live_samples[index]);
  }
  const auto table = history.resources.template get<"modulation">().table;
  const auto recipe =
      history.resources.template get<"modulation">().modulation.config;
  const Pixel palette = history.previous.palette->get(0.4f).color;
  for (int frame = 0; frame < 4; ++frame) {
    effect.draw_frame();
    effect.advance_display();
  }
  bool live_changed = false;
  for (size_t index = 0; index < retained_samples.size(); ++index) {
    HS_EXPECT_EQ(
        Pullback::Modulation::sample(
            *history.previous.resources.template get<"modulation">().modulation,
            direction(index)),
        retained_samples[index]);
    live_changed |=
        Pullback::Modulation::sample(
            *current.resources.template get<"modulation">().modulation,
            direction(index)) != live_samples[index];
  }
  HS_EXPECT_TRUE(live_changed);
  HS_EXPECT_TRUE(history.resources.template get<"modulation">().table == table);
  HS_EXPECT_TRUE(
      history.resources.template get<"modulation">().modulation.config ==
      recipe);
  HS_EXPECT_TRUE(history.previous.palette->get(0.4f).color == palette);
}

/** @brief Topology intervals select the current prepared endpoint. */
inline void test_temporal_topology_interval_selects_current_endpoint() {
  reset_globals();
  using FX = GridSpace<96, 20>;
  FX effect;
  effect.init();
  effect.draw_frame();
  effect.advance_display();
  const auto current = effect.frame_for_test();
  using namespace Pullback;
  Modulation::Config config;
  config.enabled = true;
  config.source = Pattern::SourceKind::DIRECTIONAL_SINE;
  config.evaluation = Pattern::Evaluation::DIRECT;
  config.sine.frequency = 0.0f;
  config.mechanic = {ColorModulation::Mechanic::OPACITY, 1.0f};
  Modulation::Resources<false> a, b;
  auto from = current;
  auto to = current;
  bind_modulation_endpoints<"modulation">(from, to, config, a, b, 0.75f, 0.25f);
  to.params.template get<"modulation">().modulation.source =
      Pattern::SourceKind::SPHERE_SMOOTH_GRID;
  from.params.template get<"modulation">().modulation.mechanic = {
      ColorModulation::Mechanic::OPACITY, 0.2f};
  to.params.template get<"modulation">().modulation.mechanic = {
      ColorModulation::Mechanic::OPACITY, 0.8f};
  for (float fraction : {0.0f, 0.25f, 0.5f, 1.0f}) {
    const auto column = FrameInterval(from, to).at(fraction);
    HS_EXPECT_TRUE(column.resources.template get<"modulation">().modulation ==
                   to.resources.template get<"modulation">().modulation);
    HS_EXPECT_NEAR(
        column.params.template get<"modulation">().modulation.mechanic.amount,
        0.8f, 0.0f);
  }
}

/** @brief Modulation recipes enforce admission and clock synchronization. */
inline void test_temporal_modulation_admission() {
  using namespace Pullback;
  Modulation::Config config;
  config.enabled = false;
  config.source = Pattern::SourceKind::DIRECTIONAL_SINE;
  config.evaluation = Pattern::Evaluation::DIRECT;
  config.sine.speed = -0.125f;
  auto clock = Modulation::init(config);
  Modulation::advance(clock, config);
  HS_EXPECT_NEAR(clock.phase.phase_turns, 0.875f, 0.0f);
  config.mechanic.kind = ColorModulation::Mechanic::OPACITY;
  Modulation::synchronize(clock, config);
  HS_EXPECT_NEAR(clock.phase.phase_turns, 0.875f, 0.0f);
  config.source = Pattern::SourceKind::SPHERE_SMOOTH_GRID;
  Modulation::synchronize(clock, config);
  HS_EXPECT_NEAR(clock.phase.phase_turns, 0.0f, 0.0f);
  config.grid.axis_b = config.grid.axis;
  HS_EXPECT_TRUE(Modulation::valid(config));
  config.grid.axis_b = math::Vector(0.0f, 0.0f, 0.0f);
  HS_EXPECT_TRUE(!Modulation::valid(config));
  config.grid.axis_b = math::X_AXIS;
  config.version = 2;
  HS_EXPECT_TRUE(!Modulation::valid(config));

  config = {};
  config.evaluation = Pattern::Evaluation::DIRECT;
  config.noise.variant = Pattern::NoiseVariant::OCTAVE_CONTOUR;
  for (const auto evaluation :
       {Pattern::Evaluation::DIRECT, Pattern::Evaluation::BAKED_CUBE})
    for (auto mechanic : {ColorModulation::Mechanic::HUE_ROTATION,
                          ColorModulation::Mechanic::POSITIVE_LIGHTNESS_LIFT,
                          ColorModulation::Mechanic::OPACITY}) {
      config.evaluation = evaluation;
      config.mechanic.kind = mechanic;
      HS_EXPECT_TRUE(Modulation::valid(config));
      HS_EXPECT_EQ(Modulation::init(config).source, Pattern::SourceKind::NOISE);
      config.enabled = false;
      HS_EXPECT_TRUE(Modulation::valid(config));
      config.enabled = true;
    }
  config.noise.variant = Pattern::NoiseVariant::CONFIGURED_SINGLE;
  config.mechanic.kind = ColorModulation::Mechanic::POSITIVE_LIGHTNESS_LIFT;
  config.evaluation = Pattern::Evaluation::DIRECT;
  HS_EXPECT_TRUE(Modulation::valid(config));
  config.enabled = false;
  HS_EXPECT_TRUE(Modulation::valid(config));
  config.evaluation = Pattern::Evaluation::BAKED_CUBE;
  HS_EXPECT_TRUE(Modulation::valid(config));
}

/** @brief Modulation cube generations follow source changes and resets. */
inline void test_temporal_modulation_bake_generation() {
  using namespace Pullback;
  Modulation::Config config;
  config.enabled = true;
  config.mechanic.amount = 0.4f;
  Modulation::Resources<> cube;
  auto clock = Modulation::init(config);
  cube.prepare(config, clock);
  HS_EXPECT_EQ(cube.bake_generation, uint32_t{1});
  const auto scalar_table = cube.table;
  config.mechanic.kind = ColorModulation::Mechanic::OPACITY;
  config.mechanic.amount = 0.7f;
  cube.prepare(config, clock);
  HS_EXPECT_EQ(cube.bake_generation, uint32_t{1});
  HS_EXPECT_TRUE(cube.table == scalar_table);
  config.sine.offset += 0.25f;
  cube.prepare(config, clock);
  HS_EXPECT_EQ(cube.bake_generation, uint32_t{1});
  ++config.seed;
  cube.prepare(config, clock);
  HS_EXPECT_EQ(cube.bake_generation, uint32_t{2});
  HS_EXPECT_TRUE(cube.table != scalar_table);
  cube.reset();
  cube.prepare(config, clock);
  HS_EXPECT_EQ(cube.bake_generation, uint32_t{3});
  config.evaluation = Pattern::Evaluation::DIRECT;
  clock.phase.phase_turns = 0.375f;
  Modulation::synchronize(clock, config);
  HS_EXPECT_NEAR(clock.phase.phase_turns, 0.375f, 0.0f);
  const auto direct = cube.prepare(config, clock);
  HS_EXPECT_TRUE(!direct.cube.active);
  cube.prepare(config, clock);
  HS_EXPECT_NEAR(cube.prepared.state.phase.phase_turns, 0.375f, 0.0f);
}

/** @brief Factored meridians retain the canonical projection-local geometry. */
inline void test_gridspace_column_basis_geometry() {
  HS_CONTEXT("GridSpace column basis geometry");
  reset_globals();
  using FX = GridSpace<288, 144>;
  using Pipeline = FX::RenderPipeline;
  using Policy = typename Pullback::ProjectionPolicyFor<
      Pullback::ProjectionKind::GNOMONIC_FOLDED, FX::Binding>::Type;
  static_assert(Pipeline::LINEAR_COLUMNS);
  using GroupedPrefix = Pullback::Detail::TypeList<
      Pipeline::StageAt<0>,
      Pullback::Stage::Placed<Pullback::CodeEmission::INLINE_ONLY,
                              Pipeline::StageAt<0>, Pipeline::StageAt<1>>,
      Pipeline::StageAt<2>>;
  static_assert(!Pullback::Detail::ColumnPrefix<GroupedPrefix>::SUPPORTED);
  FX effect;
  effect.init();
  effect.draw_frame();
  effect.advance_display();
  ComposedHistory<FX> history;
  float maximum_error = 0.0f;
  for (int step = 0; step < 8; ++step) {
    history.capture(effect.frame_for_test(), persistent_arena);
    effect.draw_frame();
    effect.advance_display();
    const auto current = effect.frame_for_test();
    for (int x = 0; x < 288; ++x) {
      const float time = step == 0   ? 0.0f
                         : step == 1 ? 1.0f
                                     : Spacetime::SamplingSurface<288>::time(x);
      const auto frame = Pipeline::prepare(
          Spacetime::sample_frame(history.previous, current, time));
      const float cosine = math::TrigLUT<288, 144>::cos_theta(x);
      const float sine = math::TrigLUT<288, 144>::sin_theta[x];
      const auto basis = Pipeline::column_basis(frame, cosine, sine);
      for (int y = 0; y < 144; ++y) {
        const float sin_phi = math::TrigLUT<288, 144>::sin_phi[y];
        const float cos_phi = math::TrigLUT<288, 144>::cos_phi[y];
        const math::Vector view = math::pixel_to_vector<288, 144>(x, y);
        const auto rotated =
            Pipeline::NodeAt<0>::run(Pullback::SphereSample{view, 0.0f},
                                     frame.ctx, std::get<0>(frame.prepared));
        const auto expected =
            math::rotate(rotated.dir, Policy::frame_conjugate(frame.ctx));
        const auto actual = sin_phi * basis.equator + cos_phi * basis.up;
        maximum_error = fold_worst(maximum_error, (actual - expected).length());
      }
    }
  }
  HS_EXPECT_LE(maximum_error, 1e-6f);
}

/** @brief Current context borrowing the palette base cache of the latest draw.
 * @tparam FX Composed effect specialization.
 * @param effect Effect after its latest draw.
 * @return Frame context shading the drawn interval. */
template <typename FX> typename FX::FrameState drawn_frame(FX &effect) {
  auto frame = effect.frame_for_test();
  frame.palette_lab_lut =
      ComposedFrameWhiteBox::current_frame(effect).palette_lab_lut;
  return frame;
}

/** @brief Binds a caller-owned palette cache to the retained interval.
 * @tparam Cache Retained palette cache type.
 * @param current Current frame receiving the retained palette view.
 * @param previous Previous frame owning retained palette state.
 * @param reference_cache Caller-owned storage for the blended palette cache.
 * @tparam Frame Composed temporal frame context.
 */
template <typename Frame, typename Cache>
inline void bind_retained_lab_reference(Frame &current, const Frame &previous,
                                        std::optional<Cache> &reference_cache) {
  if (current.palette_lab_lut) {
    reference_cache.emplace(
        *static_cast<const Cache *>(current.palette_lab_lut));
    reference_cache->palette_from = previous.palette;
    reference_cache->palette_to = current.palette;
    current.palette_lab_lut = &*reference_cache;
  }
}

/** @brief Product columns preserve canonical colors through gamut boundaries. */
inline void test_gridspace_canonical_columns() {
  HS_CONTEXT("GridSpace canonical columns");
  reset_globals();
  HS_EXPECT_FALSE(GridSpaceSpec::FACTORED_COLUMNS);
  using FX = GridSpace<288, 144>;
  using Pipeline = FX::RenderPipeline;
  FX effect;
  effect.init();
  effect.draw_frame();
  effect.advance_display();
  ComposedHistory<FX> history;
  int maximum_error = 0;
  int worst_step = 0, worst_x = 0, worst_y = 0;
  for (int step = 0; step <= 46; ++step) {
    history.capture(effect.frame_for_test(), persistent_arena);
    effect.draw_frame();
    effect.advance_display();
    if (step >= 8 && step != 46)
      continue;
    auto current = drawn_frame(effect);
    using Cache = PaletteLabLutStorage<FX::Spec::PALETTE_LAB_VALUES>;
    std::optional<Cache> reference_cache;
    bind_retained_lab_reference(current, history.previous, reference_cache);
    for (int x = 0; x < 288; ++x) {
      const float time = Spacetime::SamplingSurface<288>::time(x);
      const auto frame = Pipeline::prepare(
          Spacetime::sample_frame(history.previous, current, time));
      for (int y = 0; y < 144; ++y) {
        const math::Vector view = math::pixel_to_vector<288, 144>(x, y);
        const Color4 expected = Pipeline::shade(view, frame);
        const Pixel a = effect.get_pixel(x, y);
        const Pixel b = expected.color * expected.alpha;
        const int error = max_channel_gap(a, b);
        if (error > maximum_error) {
          maximum_error = error;
          worst_step = step;
          worst_x = x;
          worst_y = y;
        }
      }
    }
  }
  char location[80];
  std::snprintf(location, sizeof(location), "step=%d x=%d y=%d", worst_step,
                worst_x, worst_y);
  HS_CONTEXT(location);
  HS_EXPECT_EQ(maximum_error, 0);
}
/** @brief Temporal pixel tolerance in 16-bit channel codes. */
inline constexpr uint16_t TEMPORAL_PIXEL_TOLERANCE = 2;

/** @brief GridSpace shades each clipped column at its own sweep time. */
inline void test_gridspace_temporal_pixels() {
  HS_CONTEXT("GridSpace column-time pixels");
  reset_globals();
  constexpr int W = 96;
  constexpr int H = 20;
  using FX = GridSpace<W, H>;
  FX effect;
  effect.init();
  effect.draw_frame();
  effect.advance_display();
  ComposedHistory<FX> history;
  history.capture(effect.frame_for_test(), persistent_arena);
  effect.set_clip(3, 17, 39, 83);
  effect.draw_frame();
  effect.advance_display();
  const auto current = drawn_frame(effect);
  const auto frozen = FX::RenderPipeline::prepare(current);
  int changed = 0;
  const auto expect_pixel = [](const Pixel &actual, const Pixel &expected) {
    HS_EXPECT_LE(max_channel_gap(actual, expected), TEMPORAL_PIXEL_TOLERANCE);
  };
  for (int x = 39; x < 83; ++x) {
    const float time = Spacetime::SamplingSurface<W>::time(x);
    const auto frame = FX::RenderPipeline::prepare(
        Spacetime::sample_frame(history.previous, current, time));
    for (int y = 3; y < 17; ++y) {
      const math::Vector view = math::pixel_to_vector<W, H>(x, y);
      const Color4 expected = FX::shade(view, frame);
      const Pixel pixel = expected.color * expected.alpha;
      expect_pixel(effect.get_pixel(x, y), pixel);
      const Color4 current_value = FX::shade(view, frozen);
      if (pixel != current_value.color * current_value.alpha)
        ++changed;
    }
  }
  HS_EXPECT_TRUE(changed > 0);

  Spacetime::set_flat_surface(true);
  effect.draw_frame();
  effect.advance_display();
  const auto instantaneous =
      FX::RenderPipeline::prepare(effect.frame_for_test());
  for (int x = 39; x < 83; ++x) {
    for (int y = 3; y < 17; ++y) {
      const math::Vector view = math::pixel_to_vector<W, H>(x, y);
      const Color4 expected = FX::shade(view, instantaneous);
      expect_pixel(effect.get_pixel(x, y), expected.color * expected.alpha);
    }
  }

  history.capture(effect.frame_for_test(), persistent_arena);
  Spacetime::set_flat_surface(false);
  effect.draw_frame();
  effect.advance_display();
  const auto resumed = drawn_frame(effect);
  for (int x = 39; x < 83; ++x) {
    const auto frame = FX::RenderPipeline::prepare(Spacetime::sample_frame(
        history.previous, resumed, Spacetime::SamplingSurface<W>::time(x)));
    for (int y = 3; y < 17; ++y) {
      const math::Vector view = math::pixel_to_vector<W, H>(x, y);
      const Color4 expected = FX::shade(view, frame);
      expect_pixel(effect.get_pixel(x, y), expected.color * expected.alpha);
    }
  }
}

/**
 * @brief Authored effects retain endpoints across clipped draws and runtime toggles.
 * @tparam FX Composed effect specialization.
 * @param name Effect name for failure context.
 */
template <typename FX>
inline void check_temporal_roster_pixels(const char *name) {
  HS_CONTEXT(name);
  HS_EXPECT_TRUE(FX::TEMPORAL_SAMPLING);
  reset_globals();
  constexpr int W = 96;
  constexpr int H = 20;
  FX effect;
  effect.init();
  ComposedHistory<FX> history;
  const auto expect_pixel = [](const Pixel &actual, const Color4 &expected) {
    const Pixel pixel = expected.color * expected.alpha;
    HS_EXPECT_LE(max_channel_gap(actual, pixel), TEMPORAL_PIXEL_TOLERANCE);
  };

  effect.draw_frame();
  effect.advance_display();
  const auto initial = ComposedFrameWhiteBox::current_frame(effect);
  for (int x : {0, 1, 47, 48, 49, 95}) {
    const auto first = FX::RenderPipeline::prepare(Spacetime::sample_frame(
        initial, initial, Spacetime::SamplingSurface<W>::time(x)));
    for (int y : {1, 7, 18})
      expect_pixel(effect.get_pixel(x, y),
                   FX::shade(math::pixel_to_vector<W, H>(x, y), first));
  }
  history.capture(initial, persistent_arena);
  HS_EXPECT_TRUE(history.previous.palette != initial.palette);
  initial.params.visit([&]<typename Resource>(const auto &) {
    if constexpr (Resource::KIND == Pullback::ResourceKind::MODULATION) {
      if constexpr (Resource::Family::DYNAMIC ||
                    Resource::Family::SOURCE !=
                        Pattern::SourceKind::DISPLACEMENT) {
        const auto *current_mod =
            initial.resources.template get<Resource::KEY>().modulation;
        const auto *retained_mod =
            history.previous.resources.template get<Resource::KEY>().modulation;
        HS_EXPECT_EQ(retained_mod == nullptr, current_mod == nullptr);
        if (current_mod != nullptr && retained_mod != nullptr) {
          HS_EXPECT_TRUE(retained_mod != current_mod);
          if (current_mod->cube.active) {
            HS_EXPECT_TRUE(retained_mod->cube.active);
            HS_EXPECT_TRUE(retained_mod->cube.data != current_mod->cube.data);
          }
        }
      }
    }
  });
  if constexpr (FX::HUE_ROTATION_LUT) {
    bool active_hue = false;
    initial.params.visit([&]<typename Resource>(const auto &family) {
      if constexpr (Resource::KIND == Pullback::ResourceKind::MODULATION) {
        const auto &config = family.modulation;
        active_hue |=
            config.mechanic.kind == ColorModulation::Mechanic::HUE_ROTATION &&
            ColorModulation::active(config.enabled, config.mechanic);
      }
    });
    HS_EXPECT_EQ(initial.hue_rotation_lut != nullptr, active_hue);
    HS_EXPECT_EQ(history.previous.hue_rotation_lut == nullptr,
                 initial.hue_rotation_lut == nullptr);
    if (initial.hue_rotation_lut)
      HS_EXPECT_TRUE(history.previous.hue_rotation_lut !=
                     initial.hue_rotation_lut);
  }

  effect.set_clip(3, 17, 39, 83);
  for (bool enabled : {true, false, false, true}) {
    Spacetime::set_flat_surface(!enabled);
    effect.draw_frame();
    effect.advance_display();
    auto current = ComposedFrameWhiteBox::current_frame(effect);
    using Cache = PaletteLabLutStorage<FX::Spec::PALETTE_LAB_VALUES>;
    std::optional<Cache> reference_cache;
    bind_retained_lab_reference(current, history.previous, reference_cache);
    const auto instantaneous = FX::RenderPipeline::prepare(current);
    const auto previous = FX::RenderPipeline::prepare(history.previous);
    const auto start = FX::RenderPipeline::prepare(
        Spacetime::sample_frame(history.previous, current, 0.0f));
    const auto end = FX::RenderPipeline::prepare(
        Spacetime::sample_frame(history.previous, current, 1.0f));
    for (int x : {0, 47, 48, 95}) {
      const auto direction = math::pixel_to_vector<W, H>(x, 7);
      const Color4 before = FX::shade(direction, previous);
      const Color4 after = FX::shade(direction, instantaneous);
      expect_pixel(before.color * before.alpha, FX::shade(direction, start));
      expect_pixel(after.color * after.alpha, FX::shade(direction, end));
    }
    int changed = 0;
    for (int x = 39; x < 83; ++x) {
      const float fraction = Spacetime::SamplingSurface<W>::time(x);
      const auto frame = FX::RenderPipeline::prepare(
          Spacetime::sample_frame(history.previous, current, fraction));
      for (int y = 3; y < 17; ++y) {
        const auto direction = math::pixel_to_vector<W, H>(x, y);
        const Color4 temporal = FX::shade(direction, frame);
        const Color4 current_value = FX::shade(direction, instantaneous);
        expect_pixel(effect.get_pixel(x, y),
                     enabled ? temporal : current_value);
        if (temporal.color * temporal.alpha !=
            current_value.color * current_value.alpha)
          ++changed;
      }
    }
    HS_EXPECT_TRUE(changed > 0);
    history.capture(current, persistent_arena);
  }
  Spacetime::set_flat_surface(false);
}

/** @brief The compatible composed roster uses column-time rendering. */
inline void test_composed_temporal_roster() {
#define HS_COMPOSED_TEMPORAL(name)                                             \
  check_temporal_roster_pixels<name<96, 20>>(#name);
  HS_SHADER_PRODUCT_GROUP(HS_COMPOSED_TEMPORAL)
#undef HS_COMPOSED_TEMPORAL
}

/** @brief MobiusGrid's lens b at a continuous frame time.
 * @param time Frames since init; draw k spans [k, k + 1].
 * @return The circular warp's b at the eased phase of @p time. */
inline math::Complex mobius_grid_b_at(double time) {
  constexpr double PERIOD = MobiusGrid<SMALL_W, SMALL_H>::LENS_PERIOD_FRAMES;
  const double cycle = std::fmod(time, PERIOD) / PERIOD;
  const float angle =
      static_cast<float>(2.0 * std::numbers::pi *
                         math::ease_in_out_sin(static_cast<float>(cycle)));
  return {std::cos(angle), -std::sin(angle)};
}

/** @brief Frame the MobiusGrid schedule selects preset 0 by hand, after its
 *  first automatic Lerp departure has finished. */
inline constexpr int MOBIUS_GRID_MANUAL_PRESET =
    MobiusGrid<SMALL_W, SMALL_H>::PRESET_DWELL_FRAMES +
    Segue::Preset::frames(MobiusGrid<SMALL_W, SMALL_H>::preset_departure(0)) +
    20;

/** @brief Frames the full MobiusGrid schedule draws. */
inline constexpr int MOBIUS_GRID_FRAMES = MOBIUS_GRID_MANUAL_PRESET + 40;

/**
 * @brief Renders MobiusGrid with temporal sampling disabled through its first
 *        Lerp departure, a manual preset and an unpause.
 * @param frames Frames to draw.
 * @param clips Clip schedule to apply, or null for none.
 * @param lens_angles Receives each drawn frame's lens phase angle, or null.
 * @return Every displayed frame.
 */
inline RenderRun
mobius_grid_instantaneous_run(int frames,
                              const ClipSchedule<SMALL_W, SMALL_H> *clips,
                              std::vector<float> *lens_angles = nullptr) {
  using FX = MobiusGrid<SMALL_W, SMALL_H>;
  reset_globals();
  const ScopedTemporalSampling instantaneous(false);
  HS_EXPECT_TRUE(Spacetime::flat_surface());
  FX effect;
  effect.init();
  RenderRun run;
  for (int frame = 0; frame < frames; ++frame) {
    pin_frame_clock(frame);
    if (clips)
      clips->apply(effect, frame);
    if (frame == MOBIUS_GRID_MANUAL_PRESET)
      HS_EXPECT_TRUE(effect.selectPreset(0));
    if (frame == MOBIUS_GRID_MANUAL_PRESET + 20)
      effect.setAnimationsPaused(false);
    effect.draw_frame();
    effect.advance_display();
    record_frame<SMALL_W, SMALL_H>(run, effect);
    if (lens_angles)
      lens_angles->push_back(
          effect.frame_for_test().resources.template get<"lens">().angle);
  }
  hs::clear_mock_time();
  return run;
}

/** @brief MobiusGrid with temporal sampling disabled renders lit, keeps its
 *  lens on its eased phase through the Lerp departure, and its clipped frames
 *  match the unclipped render inside each clip. */
inline void test_mobius_grid_instantaneous_clips_match_full_render() {
  constexpr ClipSchedule<SMALL_W, SMALL_H> CLIPS{30};
  std::vector<float> lens_angles;
  const RenderRun full =
      mobius_grid_instantaneous_run(MOBIUS_GRID_FRAMES, nullptr, &lens_angles);
  expect_lit("MobiusGrid 96x20", full);
  const RenderRun clipped = mobius_grid_instantaneous_run(
      CLIPS.start + 3 * ClipSchedule<SMALL_W, SMALL_H>::SPAN, &CLIPS);
  expect_clip_matches_full<SMALL_W, SMALL_H>(
      "MobiusGrid 96x20 clips", full, clipped,
      [&](int frame) { return CLIPS.window(frame); });
  for (int draw = 0; draw < MOBIUS_GRID_MANUAL_PRESET; ++draw) {
    HS_CONTEXT("draw", draw);
    const math::Complex expected = mobius_grid_b_at(draw + 1.0);
    HS_EXPECT_NEAR(cosf(lens_angles[draw]), expected.re, 1e-6f);
    HS_EXPECT_NEAR(-sinf(lens_angles[draw]), expected.im, 1e-6f);
  }
  print_render_hash("MobiusGrid-96x20", "full", full.fold.hash);
  print_render_hash("MobiusGrid-96x20", "clipped", clipped.fold.hash);
}

/** @brief MobiusGrid's lens follows its eased animation phase at every
 *  column, across the frame seam and the phase cycle wrap. */
inline void test_mobius_grid_lens_follows_phase() {
  using FX = MobiusGrid<SMALL_W, SMALL_H>;
  reset_globals();
  FX effect;
  effect.init();
  ComposedHistory<FX> history;
  for (int draw = 0; draw < FX::LENS_PERIOD_FRAMES + 5; ++draw) {
    draw_pinned_frame(effect, draw);
    const auto current = effect.frame_for_test();
    const auto &endpoint = current.resources.template get<"lens">();
    const auto expected_endpoint = mobius_grid_b_at(draw + 1.0);
    HS_EXPECT_NEAR(cosf(endpoint.angle), expected_endpoint.re, 1e-6f);
    HS_EXPECT_NEAR(-sinf(endpoint.angle), expected_endpoint.im, 1e-6f);
    if (history.initialized) {
      const Pullback::FrameInterval sampler(history.previous, current);
      for (float fraction : {0.0f, 0.25f, 0.5f, 0.75f, 1.0f}) {
        const auto sampled = sampler.at(fraction);
        const auto &phase = sampled.resources.template get<"lens">();
        const auto reference =
            sample_frame_reference(history.previous, current, fraction);
        HS_EXPECT_NEAR(phase.angle,
                       reference.resources.template get<"lens">().angle, 1e-6f);
        verify_params_equal(sampled.params, current.params);
      }
    }
    history.capture(current, persistent_arena);
  }
  hs::clear_mock_time();
}

/** @brief Lens provider counting parameter reads during interval preparation. */
struct MobiusIntervalProbeProvider
    : Pullback::LensProvider<Pullback::Binding<
          typename MobiusGrid<SMALL_W, SMALL_H>::FrameState>> {
  /** @brief Parameter reads observed during interval preparation. */
  static inline int parameter_queries = 0;
  /** @brief Returns lens controls while recording the parameter lookup.
   * @param frame Frame context supplying the prepared resources.
   * @return Lens parameter block borrowed from the frame.
   */
  static const Pullback::MobiusGeneratorParams &
  params(const FrameState &frame) {
    ++parameter_queries;
    return frame.params.template get<"lens">();
  }
};

/** @brief Constant Mobius intervals reuse their exponential; varying controls fall back. */
inline void test_mobius_interval_exponential() {
  using FX = MobiusGrid<SMALL_W, SMALL_H>;
  using Policy = Pullback::Lens::MobiusGenerator<MobiusIntervalProbeProvider>;
  reset_globals();
  FX effect;
  effect.init();
  auto from = effect.frame_for_test();
  auto &params = from.params.template get<"lens">();
  params.spin_x = 0.7f;
  params.spin_y = -0.6f;
  params.spin_z = 0.5f;
  params.push_x = 0.6f;
  params.push_y = 0.9f;
  params.push_z = -0.4f;
  from.resources.template get<"lens">().angle = -3.13f;
  from.resources.template get<"lens">().magnitude = 1.7f;
  auto to = from;
  to.resources.template get<"lens">().angle = 3.12f;
  const auto verify = [&](bool cached) {
    const Pullback::FrameInterval interval(from, to);
    const math::MobiusParams *shared = nullptr;
    for (const float fraction : {0.0f, 0.25f, 0.5f, 0.75f, 1.0f}) {
      const auto sampled = interval.at(fraction);
      const auto &phase = sampled.resources.template get<"lens">();
      HS_EXPECT_EQ(phase.mobius_base != nullptr, cached);
      auto temporary_sample = from;
      Pullback::FrameInterval(from, to).at_into(temporary_sample, fraction);
      HS_EXPECT_TRUE(
          temporary_sample.resources.template get<"lens">().mobius_base ==
          nullptr);
      if (cached) {
        if (shared)
          HS_EXPECT_TRUE(shared == phase.mobius_base);
        shared = phase.mobius_base;
      }
      MobiusIntervalProbeProvider::parameter_queries = 0;
      const auto prepared = Policy::prepare(sampled);
      HS_EXPECT_EQ(MobiusIntervalProbeProvider::parameter_queries,
                   cached ? 0 : 1);
      const auto reference = Pullback::Lens::prepare_mobius(
          sampled.params.template get<"lens">(), phase.angle, phase.magnitude);
      for (const auto &point :
           {math::X_AXIS, math::Y_AXIS, math::Z_AXIS, -math::Y_AXIS,
            math::Vector(1, 2, 3).normalized()})
        HS_EXPECT_VEC(math::mobius_transform(point, prepared),
                      math::mobius_transform(point, reference), 2e-6f);
    }
  };
  verify(true);
  to.params.template get<"lens">().spin_x += 0.2f;
  verify(false);
  to.params = from.params;
  to.resources.template get<"lens">().magnitude += 0.1f;
  verify(false);
}

/** @brief Segmented MobiusGrid engines, including clips crossing both arm
 *  boundaries, draw the same pixels as one full-frame engine. */
inline void test_mobius_grid_segmented_matches_single_engine() {
  expect_segments_match_single_engine<MobiusGrid<SMALL_W, SMALL_H>, SMALL_W,
                                      SMALL_H>(24, [](auto &) {});
}

/** @brief Palette-base slots preserve the other endpoint and skip changed controls. */
inline void test_millefiori_palette_lab_lifetime() {
  using FX = Millefiori<SMALL_W, SMALL_H>;
  reset_globals();
  Spacetime::set_flat_surface(false);
  pin_frame_clock(0);
  FX effect;
  effect.init();
  pin_frame_clock(1);
  effect.draw_frame();
  const auto first = ComposedFrameWhiteBox::current_frame(effect);
  HS_EXPECT_TRUE(first.palette_lab_lut && first.palette_lab_lut->active);
  if (!first.palette_lab_lut)
    return;
  const auto *first_cache =
      static_cast<const PaletteLabLut *>(first.palette_lab_lut);
  const auto first_nodes = first_cache->nodes;
  PaletteLabLutStorage<256> dense;
  dense.bake(*first.palette, *first.palette);
  const auto dense_view = dense.view(0.37f);
  HS_EXPECT_EQ(dense_view.value_steps, 256);
  constexpr float DENSE_COORDINATE = 127.0f / 255.0f;
  const auto linear =
      pixel_to_linrgb(first.palette->get_color(DENSE_COORDINATE));
  const auto expected_dense =
      linear_rgb_to_oklab_fast(linear.r, linear.g, linear.b);
  const auto actual_dense = PaletteLabLut::sample(dense_view, DENSE_COORDINATE);
  HS_EXPECT_NEAR(actual_dense.L, expected_dense.L, 1e-6f);
  HS_EXPECT_NEAR(actual_dense.a, expected_dense.a, 1e-6f);
  HS_EXPECT_NEAR(actual_dense.b, expected_dense.b, 1e-6f);
  effect.advance_display();
  ComposedFrameWhiteBox::advance_palette(effect,
                                         GeneratedPaletteBank::FADE_FRAMES / 2);
  pin_frame_clock(2);
  effect.draw_frame();
  const auto second = ComposedFrameWhiteBox::current_frame(effect);
  HS_EXPECT_TRUE(second.palette_lab_lut != first.palette_lab_lut);
  HS_EXPECT_EQ(std::memcmp(first_nodes.data(), first_cache->nodes.data(),
                           sizeof(first_nodes)),
               0);
  const auto *second_cache =
      static_cast<const PaletteLabLut *>(second.palette_lab_lut);
  HS_EXPECT_TRUE(second_cache != nullptr);
  if (!second_cache)
    return;
  const auto second_nodes = second_cache->nodes;
  HS_EXPECT_TRUE(std::memcmp(first_nodes.data(), second_nodes.data(),
                             sizeof(first_nodes)) != 0);
  effect.advance_display();
  ComposedFrameWhiteBox::advance_palette(effect,
                                         GeneratedPaletteBank::FADE_FRAMES / 2);
  pin_frame_clock(3);
  effect.draw_frame();
  const auto third = ComposedFrameWhiteBox::current_frame(effect);
  HS_EXPECT_TRUE(third.palette_lab_lut == first.palette_lab_lut);
  HS_EXPECT_EQ(std::memcmp(second_nodes.data(), second_cache->nodes.data(),
                           sizeof(second_nodes)),
               0);
  const auto *third_cache =
      static_cast<const PaletteLabLut *>(third.palette_lab_lut);
  HS_EXPECT_TRUE(third_cache != nullptr);
  if (!third_cache)
    return;
  const auto third_nodes = third_cache->nodes;
  auto params = third.params;
  params.template get<"color">().palette_chroma += 0.01f;
  ComposedFrameWhiteBox::set_params(effect, params);
  effect.advance_display();
  pin_frame_clock(4);
  effect.draw_frame();
  HS_EXPECT_TRUE(ComposedFrameWhiteBox::current_frame(effect).palette_lab_lut ==
                 nullptr);
  HS_EXPECT_EQ(std::memcmp(third_nodes.data(), third_cache->nodes.data(),
                           sizeof(third_nodes)),
               0);
  HS_EXPECT_TRUE(ComposedFrameWhiteBox::frame(effect).palette_lab_lut ==
                 nullptr);
}

/** @brief Millefiori retains ripple endpoints and samples wave ages continuously. */
inline void test_millefiori_ripple_endpoints() {
  using FX = Millefiori<SMALL_W, SMALL_H>;
  using Pullback::SphereAnimation::RIPPLE_STAGGER_FRAMES;
  reset_globals();
  FX effect;
  effect.init();
  ComposedFrameWhiteBox::advance(effect);
  const auto from = ComposedFrameWhiteBox::frame(effect);
  const auto &first = from.resources.template get<"displace">();
  HS_EXPECT_EQ(first.frames, 1u);
  HS_EXPECT_EQ(first.burst_count, 1u);
  HS_EXPECT_EQ(first.seed, Pullback::Interp::instance_hash(
                               "displace", "sphere.displace.ripple.v2"));
  const uint8_t last = from.params.template get<"displace">().burst_size;
  HS_EXPECT_GT(last, 0);
  HS_EXPECT_NEAR(first.waves[0].age, 1.0f, 0.0f);
  HS_EXPECT_NEAR(first.waves[last].age, 1.0f - RIPPLE_STAGGER_FRAMES * last,
                 0.0f);
  ComposedFrameWhiteBox::advance(effect);
  const auto to = ComposedFrameWhiteBox::frame(effect);
  const Pullback::FrameInterval interval(from, to);
  const auto quarter = interval.at(0.25f);
  HS_EXPECT_NEAR(quarter.resources.template get<"displace">().waves[0].age,
                 1.25f, 0.0f);
  const auto launch = 1 + static_cast<uint32_t>(RIPPLE_STAGGER_FRAMES) * last;
  for (uint32_t frame = 2; frame < launch; ++frame)
    ComposedFrameWhiteBox::advance(effect);
  const auto later = ComposedFrameWhiteBox::frame(effect);
  HS_EXPECT_EQ(later.resources.template get<"displace">().frames, launch);
  HS_EXPECT_NEAR(later.resources.template get<"displace">().waves[last].age,
                 1.0f, 0.0f);
  const auto snapshot = effect.serialize_parameters();
  auto invalid = snapshot;
  invalid.params.template get<"displace">().burst_size =
      Pullback::SphereAnimation::RIPPLE_WAVES_PER_BURST;
  HS_EXPECT_FALSE(effect.restore_parameters(invalid));
  invalid = snapshot;
  invalid.params.template get<"displace">().random_center = 2;
  HS_EXPECT_FALSE(effect.restore_parameters(invalid));
  HS_EXPECT_TRUE(effect.restore_parameters(snapshot));
}

/** @brief Ripple curves borrow current storage with interval-specific weights. */
inline void test_millefiori_radial_table_interval() {
  using FX = Millefiori<96, 20>;
  using namespace Pullback::SphereAnimation;
  static_assert(FX::Spec::RIPPLE_RADIAL_TABLE);
  reset_globals();
  FX effect;
  effect.init();
  auto previous = effect.frame_for_test();
  ComposedFrameWhiteBox::advance(effect);
  const auto current = effect.frame_for_test();
  previous.resources.template get<"displace">().radial_tables = nullptr;
  const auto *table =
      current.resources.template get<"displace">().radial_tables;
  HS_EXPECT_TRUE(table != nullptr);
  if (!table)
    return;
  HS_EXPECT_TRUE(table->enabled);
  HS_EXPECT_LT(current.resources.template get<"displace">().radial_fraction,
               0.0f);
  using Provider = Pullback::SurfaceProvider<FX::Binding, BurstRippleParams,
                                             true, "displace">;
  HS_EXPECT_TRUE(Provider::radial_tables(current) == nullptr);

  auto &previous_params = previous.params.template get<"displace">();
  const auto &current_params = current.params.template get<"displace">();
  auto *bytes = reinterpret_cast<unsigned char *>(&previous_params);
  const auto *current_bytes =
      reinterpret_cast<const unsigned char *>(&current_params);
  const size_t end =
      reinterpret_cast<const unsigned char *>(&previous_params.random_center) -
      bytes + sizeof(previous_params.random_center);
  HS_EXPECT_LT(end, sizeof(previous_params));
  for (size_t byte = end; byte < sizeof(previous_params); ++byte)
    bytes[byte] = current_bytes[byte] ^ 0xff;
  HS_EXPECT_NE(
      std::memcmp(&previous_params, &current_params, sizeof(previous_params)),
      0);

  const Pullback::FrameInterval interval(previous, current);
  for (float fraction : {0.0f, 0.25f, 0.75f, 1.0f}) {
    const auto frame = interval.at(fraction);
    const auto &resource = frame.resources.template get<"displace">();
    if (fraction > 0.0f)
      HS_EXPECT_EQ(resource.radial_tables, table);
    HS_EXPECT_EQ(resource.radial_fraction,
                 fraction > 0.0f && fraction < 1.0f ? fraction : -1.0f);
    HS_EXPECT_EQ(Provider::radial_tables(frame),
                 fraction > 0.0f && fraction < 1.0f ? table : nullptr);
    HS_EXPECT_EQ(Provider::radial_fraction(frame), resource.radial_fraction);
  }
  const auto same = Pullback::FrameInterval(current, current).at(0.5f);
  HS_EXPECT_EQ(same.resources.template get<"displace">().radial_fraction, 1.0f);
  auto skipped = current;
  skipped.resources.template get<"displace">().frames += 2;
  for (float fraction : {0.0f, 0.5f}) {
    const auto frame = Pullback::FrameInterval(previous, skipped).at(fraction);
    HS_EXPECT_TRUE(Provider::radial_tables(frame) == nullptr);
  }
  previous.params.template get<"displace">().period += 1.0f;
  const auto changed = Pullback::FrameInterval(previous, current).at(0.5f);
  HS_EXPECT_TRUE(changed.resources.template get<"displace">().radial_tables ==
                 nullptr);
  previous_params = current_params;
  previous_params.random_center ^= 1;
  const auto changed_topology =
      Pullback::FrameInterval(previous, current).at(0.5f);
  HS_EXPECT_TRUE(Provider::radial_tables(changed_topology) == nullptr);
}

/** @brief Constant logarithmic parameter families retain their endpoint bits. */
inline void test_temporal_constant_families_are_exact() {
  using FX = GridSpace<SMALL_W, SMALL_H>;
  reset_globals();
  FX effect;
  effect.init();
  auto from = ComposedFrameWhiteBox::frame(effect);
  from.params.template get<"color">().mapping_frequency = 3.1f;
  auto to = from;
  for (bool mixed : {false, true}) {
    if (mixed)
      to.params.template get<"source">().cell_scale += 0.5f;
    const Pullback::FrameInterval interval(from, to);
    for (float fraction : {0.0f, 0.1f, 0.5f, 0.9f, 1.0f}) {
      const auto actual = interval.at(fraction);
      const auto &expected = to.params.template get<"color">();
      const auto &color = actual.params.template get<"color">();
      verify_family_equal(color, expected);
    }
  }
}

} // namespace hs_test::composed_effect_tests
