/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file
 * @brief Elemental column sampling and Circle departures. */

#include "effects/Elemental.h"
#include "tests/composed_effect/context.h"
#include "tests/composed_frame_fixture.h"
#include "tests/pixel_test_util.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <optional>
#include <utility>
#include <vector>

namespace hs_test::composed_effect_tests {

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

/** @brief Bakes every sample of a lazy noise cube.
 * @param prepared Source with a mutable noise cache.
 * @details Each tap fills a 2x2 cell. */
inline void fill_noise_cube(const Pullback::Modulation::Prepared &prepared) {
  using Lut = Pattern::SphereLutView;
  constexpr int N = Lut::FACE_STEPS;
  for (int face = 0; face < Lut::FACE_COUNT; ++face)
    for (int y = 0; y < N; y += 2)
      for (int x = 0; x < N; x += 2)
        Pullback::Modulation::fill_noise_tap(prepared, (face * N + y) * N + x);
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
      fill_noise_cube(copy);
      HS_EXPECT_EQ(partial.table.front(), INT8_MIN);
      HS_EXPECT_TRUE(full.table == retained);
    }
  }
}

/// The device noise shortcut agrees with the ordered source for each preset.
inline void test_elemental_device_source() {
  using FX = Elemental<SMALL_W, SMALL_H>;
  for (size_t i = 0; i < FX::PRESET_IDS.size(); ++i) {
    HS_CONTEXT("preset", i);
    reset_globals();
    FX effect;
    effect.init();
    ComposedFrameWhiteBox::set_params(effect, FX::preset(i).params);
    const FX::Frame frame(effect.frame_for_test());
    const auto &source =
        std::get<Pattern::SphereNoise::Prepared>(frame.prepared);
    for (const auto &v :
         {math::X_AXIS, math::Y_AXIS, math::Z_AXIS,
          math::Vector(0.3f, 0.8f, -0.6f), math::Vector(-0.9f, 0.1f, 0.4f)}) {
      const auto direction = Pattern::SphereDirection::admit(v);
      HS_EXPECT_NEAR(
          ComposedFrameWhiteBox::sample_source<FX>(direction, source),
          Pattern::SphereNoise::sample(direction, source), 1e-5f);
    }
  }
}

/// The specialized column follows the ordered engine for the authored bank and edits.
inline void test_elemental_circle_columns() {
  using FX = Elemental<SMALL_W, SMALL_H>;
  using Lut = math::TrigLUT<SMALL_W, SMALL_H>;
  using Pipe = FX::RenderPipeline;
  const auto check = [](const FX::Params &params,
                        std::optional<bool> admitted) {
    reset_globals();
    const ScopedTemporalSampling sampling(true);
    FX effect;
    effect.init();
    ComposedFrameWhiteBox::set_params(effect, params);
    draw_pinned_frame(effect, 0);
    ComposedHistory<FX> history;
    history.capture(ComposedFrameWhiteBox::current_frame(effect),
                    persistent_arena);
    draw_pinned_frame(effect, 1);
    const auto &current = ComposedFrameWhiteBox::current_frame(effect);
    const Pullback::FrameInterval interval(history.previous, current);
    std::optional<FX::Frame> cache;
    int worst = 0;
    for (int x = 0; x < SMALL_W / 2; ++x) {
      const float t = Spacetime::SamplingSurface<SMALL_W>::time(x);
      FX::Frame reference(interval, t);
      const auto basis = FX::rotation_basis(reference, x);
      const auto stack = Pipe::bind_modulation_stack<FX>(reference);
      const auto &frame = FX::prepare_interval_column(cache, interval, t);
      if (admitted && t > 0.f && t < 1.f) {
        HS_CONTEXT("column", x);
        HS_EXPECT_EQ(ComposedFrameWhiteBox::admitted<FX>(frame), *admitted);
      }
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
  };
  for (size_t i = 0; i < FX::PRESET_IDS.size(); ++i) {
    HS_CONTEXT("preset", i);
    check(FX::preset(i).params, true);
  }
  const auto refuse = [&](int preset, const char *field, auto edit) {
    HS_CONTEXT(field);
    auto params = FX::preset(preset).params;
    edit(params);
    check(params, false);
  };
  refuse(0, "direction",
         [](FX::Params &p) { p.get<"displace1">().direction = 0.2f; });
  refuse(0, "phase speed", [](FX::Params &p) {
    p.get<"color">().phase_oscillation_speed = 0.01f;
  });
  refuse(0, "phase depth", [](FX::Params &p) {
    auto &color = p.get<"color">();
    color.phase_motion =
        static_cast<uint8_t>(Pullback::Color::PalettePhaseMotion::SINE);
    color.phase_oscillation_depth = 0.25f;
    color.phase_oscillation_speed = 0.01f;
  });
  refuse(0, "mapping", [](FX::Params &p) {
    p.get<"color">().palette_mapping = Pullback::Color::PaletteMapping::LINEAR;
  });
  refuse(0, "gap", [](FX::Params &p) { p.get<"color">().mapping_gap = 0.5f; });
  refuse(0, "low opacity",
         [](FX::Params &p) { p.get<"color">().opacity_low = 0.5f; });
  refuse(0, "high opacity",
         [](FX::Params &p) { p.get<"color">().opacity_high = 0.5f; });
  refuse(0, "basis", [](FX::Params &p) { p.get<"displace1">().basis = 1; });
  refuse(0, "wave strength",
         [](FX::Params &p) { p.get<"displace2">().strength = 1.0f; });
  refuse(2, "moving hue", [](FX::Params &p) {
    p.get<"modulate2">().modulation.noise.speed = 0.001f;
  });
  refuse(0, "integrator",
         [](FX::Params &p) { p.get<"displace2">().integrator = 1; });

  const auto layer = [](float scale, ColorModulation::Params mechanic) {
    ColorModulation::Config config{};
    config.source = Pattern::SourceKind::NOISE;
    config.noise.scale = scale;
    config.mechanic = mechanic;
    return config;
  };
  using Mechanic = ColorModulation::Mechanic;
  const auto check_layers = [&](const char *label, ColorModulation::Params a,
                                ColorModulation::Params b) {
    HS_CONTEXT(label);
    auto params = FX::preset(0).params;
    params.get<"modulate">().modulation = layer(3.f, a);
    params.get<"modulate1">().modulation = layer(5.f, b);
    check(params, std::nullopt);
  };
  check_layers("opacity only", {Mechanic::POSITIVE_LIGHTNESS_LIFT, 0.f},
               {Mechanic::OPACITY, 1.f});
  check_layers("lift only", {Mechanic::POSITIVE_LIGHTNESS_LIFT, 0.6f},
               {Mechanic::OPACITY, 0.f});
  check_layers("two hue rotations", {Mechanic::HUE_ROTATION, 0.25f},
               {Mechanic::HUE_ROTATION, 0.3f});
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
  constexpr size_t MODULATE = FX::RenderPipeline::NODE_COUNT - 3;
  const auto &layer = std::get<MODULATE>(frame.prepared);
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
    fill_noise_cube(*source);
  }
  HS_EXPECT_TRUE(lazy == shade());
}

/// Circle blends two live presets at the authored rim and adopts the target.
inline void test_elemental_circle_live_endpoints() {
  using FX = Elemental<SMALL_W, SMALL_H>;
  const auto edge = std::get<Segue::Preset::Circle>(FX::preset_departure(0));
  enum class Mode { SOURCE, TARGET, REVEAL };
  const auto render = [&](Mode mode, bool timed) {
    reset_globals();
    const ScopedTemporalSampling sampling(timed);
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
  for (bool timed : {false, true}) {
    HS_CONTEXT("sampling", timed);
    const auto source = render(Mode::SOURCE, timed);
    const auto target = render(Mode::TARGET, timed);
    const auto reveal = render(Mode::REVEAL, timed);
    const int middle = edge.frames / 2 - 1;
    const float phase =
        edge.easing(static_cast<float>(middle + 1) / edge.frames);
    const Segue::Preset::CircleRim rim(phase, edge.antialias, SMALL_H);
    const float radius = math::PI_F * phase;
    constexpr float ROW = math::PI_F / SMALL_H;
    const float half_width = edge.antialias * 0.5f * ROW;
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
        const float offset = acosf(std::clamp(z, -1.0f, 1.0f)) - radius;
        if (offset < -half_width - ROW) {
          HS_EXPECT_EQ(weight, 1.0f);
        } else if (offset > half_width + ROW) {
          HS_EXPECT_EQ(weight, 0.0f);
        } else if (fabsf(offset) < half_width - ROW) {
          HS_EXPECT_GT(weight, 0.0f);
          HS_EXPECT_LT(weight, 1.0f);
        }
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
}

} // namespace hs_test::composed_effect_tests
