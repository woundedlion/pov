/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file placed_ring_field.h
 * @brief Shared material, write operations and per-visit preparation of the
 *        placed ring over its field.
 */

#include <algorithm>
#include <cmath>
#include <vector>
#include "effects/PlacedRingField.h"
#include "tests/composed_frame_fixture.h"
#include "tests/effects/fixture.h"

namespace hs_test::effects_tests {

/** @brief White-box access to PlacedRingField's material and placements. */
struct PlacedRingFieldWhiteBox {
  static constexpr int W = 96;       ///< Material case width.
  static constexpr int H = 20;       ///< Material case height.
  using FX = PlacedRingField<W, H>;  ///< Effect under test.
  using FrameState = FX::FrameState; ///< Material context.
  using Interval = Pullback::FrameInterval<FrameState>; ///< Moving interval.
  using Slot = FX::MaterialSlot<Interval>;              ///< Material slot.
  using Traversal = FX::Traversal; ///< Preparation counter key.

  /** @brief Placement with the Mobius stretch.
   * @param effect Effect owning the components.
   * @return Rotation then Mobius. */
  static auto mobius_placement(FX &effect) {
    return Render::leading_placement(effect.stages);
  }

  /** @brief Placement without the Mobius stretch.
   * @param effect Effect owning the components.
   * @return The rotation alone. */
  static auto rigid_placement(FX &effect) {
    return Render::bind_single_valued(Scan::stage_at<0>(effect.stages));
  }

  /** @brief The field's straight-alpha color at a pixel, at full coverage.
   * @param slot Material slot.
   * @param placement Placement.
   * @param x Column.
   * @param y Row.
   * @return The field column shader's color. */
  template <typename PlacementT>
  static Color4 field_color(Slot &slot, const PlacementT &placement, int x,
                            int y) {
    const float t = FX::column_time(x % (W / 2));
    slot.at<Traversal::FIELD>(t);
    const auto at = placement.at(t);
    auto shader = FX::field_column(slot, at, x, 1.0f);
    return FX::column_sample(shader, x, y);
  }

  /** @brief The ring's unmarked straight-alpha color at a local point.
   * @param slot Material slot.
   * @param local Unit local direction.
   * @param t Sweep time.
   * @return The stroke shader's color away from the origin marker. */
  static Color4 stroke_color(Slot &slot, const math::Vector &local, float t) {
    Fragment f;
    f.v0 = 0.5f;
    FX::stroke_color<Traversal::PLOT>(slot, local, f, t);
    return f.color;
  }

  /** @brief Unit display direction of a pixel center.
   * @param x Column.
   * @param y Row.
   * @return The direction the field shades at that pixel. */
  static math::Vector pixel_direction(int x, int y) {
    const float s = math::TrigLUT<W, H>::sin_phi[y];
    return {s * math::TrigLUT<W, H>::cos_theta(x),
            math::TrigLUT<W, H>::cos_phi[y],
            s * math::TrigLUT<W, H>::sin_theta[x]};
  }

  /** @brief Initializes an effect at a preset and draws a few frames, so its
   *         placement and material move.
   * @param effect Effect to drive.
   * @param preset Preset index. */
  static void drive(FX &effect, size_t preset) {
    effect.init();
    effect.profile_select_preset(preset);
    for (int frame = 0; frame < 6; ++frame) {
      pin_frame_clock(frame);
      effect.draw_frame();
      effect.advance_display();
    }
  }

  /**
   * @brief Runs a body over a moving material interval of a driven effect.
   * @param effect Driven effect.
   * @param body Callable `(const Interval &)`.
   * @details The interval runs from the retained endpoint to a frame the
   * runtime advanced past it, so its clocks differ across the interval.
   */
  template <typename Body> static void with_interval(FX &effect, Body &&body) {
    const FrameState from = ComposedFrameWhiteBox::previous_frame(effect);
    for (int step = 0; step < 8; ++step)
      ComposedFrameWhiteBox::advance(effect);
    const FrameState to = ComposedFrameWhiteBox::frame(effect);
    const Interval interval(from, to);
    body(interval);
  }

  /** @brief Largest channel or scaled alpha difference of two colors.
   * @param a First color.
   * @param b Second color.
   * @return Max of channel differences and 65535 x alpha difference. */
  static float color_difference(const Color4 &a, const Color4 &b) {
    return fmaxf(fmaxf(fabsf(float(a.color.r) - b.color.r),
                       fabsf(float(a.color.g) - b.color.g)),
                 fmaxf(fabsf(float(a.color.b) - b.color.b),
                       65535.0f * fabsf(a.alpha - b.alpha)));
  }

  /**
   * @brief Checks ring and field colors agree at matching local directions
   *        and times, and differ when either input is mismatched.
   * @param label Placement label.
   * @param slot Material slot.
   * @param placement Placement.
   * @param tolerance Largest admitted color_difference().
   */
  template <typename PlacementT>
  static void check_shared_material(const char *label, Slot &slot,
                                    const PlacementT &placement,
                                    float tolerance) {
    HS_CONTEXT(label);
    int compared = 0, unplaced_differs = 0, time_differs = 0;
    float worst = 0.0f;
    for (int x = 1; x < W; x += 7) {
      for (int y = 1; y < H - 1; y += 3) {
        const float t = FX::column_time(x % (W / 2));
        const Color4 field = field_color(slot, placement, x, y);
        const math::Vector display = pixel_direction(x, y);
        const math::Vector local = placement.at(t).to_local(display);
        const Color4 ring = stroke_color(slot, local, t);
        worst = fmaxf(worst, color_difference(field, ring));
        ++compared;
        unplaced_differs += color_difference(stroke_color(slot, display, t),
                                             field) > 8.0f * tolerance;
        const float other = t < 0.5f ? t + 0.5f : t - 0.5f;
        time_differs += color_difference(stroke_color(slot, local, other),
                                         field) > 8.0f * tolerance;
      }
    }
    HS_EXPECT_LE(worst, tolerance);
    HS_EXPECT_GT(unplaced_differs, compared / 2);
    HS_EXPECT_GT(time_differs, compared / 4);
  }

  /** @brief Ring and field share one material at matching local directions
   *         and sweep times under both placements. */
  static void check_ring_and_field_share_material() {
    for (const bool temporal : {true, false}) {
      HS_CONTEXT("temporal", temporal);
      reset_globals();
      const ScopedTemporalSampling sampling(temporal);
      FX effect;
      drive(effect, 0);
      with_interval(effect, [&](const Interval &interval) {
        ScratchScope scope(scratch_arena_a);
        FX::Preparations counts;
        Slot slot(interval, scratch_arena_a, counts);
        check_shared_material("rotation then mobius", slot,
                              mobius_placement(effect), 4.0f);
        check_shared_material("rotation", slot, rigid_placement(effect), 16.0f);
      });
    }
  }

  /** @brief Turns the progress origin marker on or off.
   * @param effect Effect to configure.
   * @param on Whether rings mark their progress origin. */
  template <typename E> static void show_origin(E &effect, bool on) {
    effect.display.show_origin = on;
  }

  /** @brief Show Origin is registered and off by default, and ring samples
   *         then equal the material; with it on, samples within ORIGIN_MARK
   *         of progress 0 take the marker color and later samples keep the
   *         material. */
  static void check_origin_marker_is_optional() {
    reset_globals();
    const ScopedTemporalSampling sampling(true);
    FX effect;
    drive(effect, 0);
    HS_EXPECT_FALSE(effect.display.show_origin);
    HS_EXPECT_TRUE(effect.getParameters().find("Show Origin") != nullptr);
    HS_EXPECT_EQ(effect.getParameters().size(), FX::PARAM_CAPACITY);
    with_interval(effect, [&](const Interval &interval) {
      ScratchScope scope(scratch_arena_a);
      FX::Preparations counts;
      Slot slot(interval, scratch_arena_a, counts);
      const float t = FX::column_time(W / 8);
      int compared = 0;
      for (const float progress : {0.0f, 0.5f * FX::ORIGIN_MARK, 0.5f}) {
        for (int k = 0; k < 6; ++k) {
          const math::Vector local =
              math::Vector(0.3f + 0.2f * k, 0.5f - 0.15f * k, -0.8f)
                  .normalized();
          Fragment material;
          FX::stroke_color<Traversal::PLOT>(slot, local, material, t);
          for (const bool on : {false, true}) {
            show_origin(effect, on);
            Fragment f;
            f.v0 = progress;
            effect.ring_color<Traversal::PLOT>(slot, local, f, t);
            const bool marked = on && progress < FX::ORIGIN_MARK;
            const Color4 expected =
                marked ? Color4(FX::ORIGIN_COLOR, 1.0f) : material.color;
            HS_EXPECT_TRUE(f.color.color == expected.color);
            HS_EXPECT_EQ(f.color.alpha, expected.alpha);
            ++compared;
          }
          HS_EXPECT_FALSE(material.color.color == FX::ORIGIN_COLOR);
        }
      }
      HS_EXPECT_EQ(compared, 36);
    });
    show_origin(effect, false);
  }

  /** @brief Re-prepares the material only on a new sweep time, in place, and
   *         counts field and Plot preparations separately. */
  static void check_per_visit_preparation() {
    reset_globals();
    const ScopedTemporalSampling sampling(true);
    FX effect;
    drive(effect, 0);
    with_interval(effect, [&](const Interval &interval) {
      ScratchScope scope(scratch_arena_a);
      FX::Preparations counts;
      Slot slot(interval, scratch_arena_a, counts);
      const math::Vector p = math::Vector(0.3f, 0.5f, -0.8f).normalized();
      const float early = FX::column_time(W / 8);
      const float late = FX::column_time(3 * W / 8);
      slot.at<Traversal::PLOT>(early);
      const Color4 first = slot.shade(p);
      slot.at<Traversal::PLOT>(early);
      HS_EXPECT_EQ(counts.plot, 1u);
      slot.at<Traversal::PLOT>(late);
      HS_EXPECT_EQ(counts.plot, 2u);
      HS_EXPECT_GT(color_difference(slot.shade(p), first), 64.0f);
      slot.at<Traversal::PLOT>(early);
      HS_EXPECT_EQ(counts.plot, 3u);
      HS_EXPECT_EQ(color_difference(slot.shade(p), first), 0.0f);
      slot.at<Traversal::FIELD>(early);
      HS_EXPECT_EQ(counts.field, 0u);

      const auto placement = mobius_placement(effect);
      {
        Canvas canvas(effect);
        effect.draw_field(canvas, slot, placement,
                          FX::FieldWrite::REPLACE_BEHIND, 1.0f);
      }
      effect.advance_display();
      HS_EXPECT_EQ(counts.field, static_cast<uint32_t>(W / 2));

      const uint32_t before = counts.plot;
      int calls = 0, changes = 0;
      float last = slot.held_time();
      const auto shader = [&](const math::Vector &local, Fragment &f, float t) {
        ++calls;
        changes += t != last;
        last = t;
        FX::stroke_color<Traversal::PLOT>(slot, local, f, t);
      };
      {
        Canvas canvas(effect);
        Plot::draw_placed_ring<W, H>(effect.plot_sink, canvas, placement,
                                     effect.local_ring(0), shader);
      }
      effect.advance_display();
      HS_EXPECT_GT(changes, W / 4);
      HS_EXPECT_EQ(counts.plot - before, static_cast<uint32_t>(changes));
      HS_EXPECT_GT(calls, changes);
    });
  }

  /** @brief The scanned stroke prepares its material once per sweep time it
   *         shades, its colors equal the material prepared afresh for each
   *         pixel, and no frame prepares it more often than its sweep times. */
  static void check_scanned_stroke_prepares_once_per_time() {
    reset_globals();
    const ScopedTemporalSampling sampling(true);
    FX effect;
    drive(effect, 3);
    HS_EXPECT_TRUE(effect.layout().stroke == FX::Stroke::SCAN);
    for (int frame = 6; frame < 9; ++frame) {
      pin_frame_clock(frame);
      const auto before = effect.preparation_counts();
      effect.draw_frame();
      const auto after = effect.preparation_counts();
      HS_EXPECT_GT(after.scan, before.scan);
      HS_EXPECT_LE(after.scan - before.scan, static_cast<uint32_t>(W / 2));
      effect.advance_display();
    }
    with_interval(effect, [&](const Interval &interval) {
      ScratchScope scope(scratch_arena_a);
      FX::Preparations counts;
      Slot slot(interval, scratch_arena_a, counts);
      std::vector<float> times;
      int changes = 0;
      float worst = 0.0f;
      const auto stroke = [&](const math::Vector &local, Fragment &f, float t) {
        changes += times.empty() || times.back() != t;
        times.push_back(t);
        const float progress = f.v0;
        FX::stroke_color<Traversal::SCAN>(slot, local, f, t);
        ScratchScope fresh_scope(scratch_arena_a);
        FX::Preparations fresh_counts;
        Slot fresh(interval, scratch_arena_a, fresh_counts);
        Fragment expected;
        expected.v0 = progress;
        FX::stroke_color<Traversal::SCAN>(fresh, local, expected, t);
        worst = fmaxf(worst, color_difference(f.color, expected.color));
      };
      {
        Canvas canvas(effect);
        Scan::rasterize<W, H>(
            effect.stages, canvas,
            SDF::Ring(effect.local_ring(0), FX::SCAN_HALF_WIDTH),
            TimedShaderRef(stroke));
      }
      effect.advance_display();
      std::vector<float> distinct = times;
      std::sort(distinct.begin(), distinct.end());
      distinct.erase(std::unique(distinct.begin(), distinct.end()),
                     distinct.end());
      HS_EXPECT_GT(times.size(), distinct.size());
      HS_EXPECT_GT(distinct.size(), size_t{W / 8});
      HS_EXPECT_EQ(changes, static_cast<int>(distinct.size()));
      HS_EXPECT_EQ(counts.scan, static_cast<uint32_t>(distinct.size()));
      HS_EXPECT_EQ(worst, 0.0f);
    });
  }
};

/** @brief Transparent, half-opaque and opaque field writes over a nonblack
 *         background, before and after a traced ring, composite as their
 *         write operations define. */
inline void test_placed_ring_field_write_operations() {
  constexpr int W = 96, H = 20;
  using FX = PlacedRingField<W, H>;
  using AA = Filter::Screen::AntiAlias<W, H>;
  const Pixel background(20000, 30000, 10000);
  const Pixel field(60000, 5000, 40000);
  const Pixel ring_color(1000, 50000, 62000);
  math::Orientation<> pose(
      math::make_rotation(math::Vector(0.3f, 1.0f, 0.2f).normalized(), 0.6f));
  Render::OrientPlacement rotation(pose);
  const auto placement = Render::Placement(rotation);
  const Render::Ring ring(
      math::make_basis(math::Quaternion(),
                       math::Vector(0.2f, 0.4f, 0.9f).normalized()),
      0.7f);
  const auto constant = [](const Color4 &color) {
    return [color](const math::Vector &) { return color; };
  };
  const auto draw_field = [&](Canvas &canvas, FX::FieldWrite write,
                              const Color4 &color, auto samples) {
    const auto prepare_time = [](int c) { return c; };
    const auto prepare = [&](int, int) { return constant(color); };
    if (write == FX::FieldWrite::REPLACE_BEHIND)
      Scan::Shader::draw_column_times<W, H>(canvas, prepare_time, prepare);
    else
      FX::draw_columns_over<decltype(samples)::value>(canvas, prepare_time,
                                                      prepare);
  };
  const auto draw_ring = [&](Canvas &canvas, float alpha) {
    Pipeline<W, H, AA> sink;
    Plot::draw_placed_ring<W, H>(sink, canvas, placement, ring,
                                 [&](const math::Vector &, Fragment &f, float) {
                                   f.color = Color4(ring_color, alpha);
                                 });
  };
  const auto render = [&](auto &&draw) {
    reset_globals();
    StubEffect effect(W, H);
    {
      Canvas canvas(effect);
      canvas.fill_display_clip(background);
      draw(canvas);
    }
    effect.advance_display();
    std::vector<Pixel> pixels;
    for (int y = 0; y < H; ++y)
      for (int x = 0; x < W; ++x)
        pixels.push_back(effect.get_pixel(x, y));
    return pixels;
  };
  const auto over = [](const Pixel &under, const Pixel &color, float alpha) {
    const auto channel = [&](uint16_t a, uint16_t b) {
      return static_cast<int>(
          std::lround(double(b) * alpha + double(a) * (1.0 - alpha)));
    };
    return std::array<int, 3>{channel(under.r, color.r),
                              channel(under.g, color.g),
                              channel(under.b, color.b)};
  };
  const auto near = [](const Pixel &p, const std::array<int, 3> &e) {
    return std::abs(p.r - e[0]) <= 1 && std::abs(p.g - e[1]) <= 1 &&
           std::abs(p.b - e[2]) <= 1;
  };
  const auto toward = [](const Pixel &p, const Pixel &from, const Pixel &to) {
    const float span = float(to.g) - float(from.g);
    return (float(p.g) - float(from.g)) / span;
  };
  using One = std::integral_constant<int, 1>;
  using Four = std::integral_constant<int, 4>;

  const auto ring_only = render([&](Canvas &canvas) { draw_ring(canvas, 1); });
  int ring_lit = 0;
  for (const Pixel &p : ring_only)
    ring_lit += !(p == background);
  HS_EXPECT_GT(ring_lit, 40);

  for (const float alpha : {0.0f, 0.5f, 1.0f}) {
    HS_CONTEXT("field alpha in halves", std::lround(2.0f * alpha));
    const auto replaced = render([&](Canvas &canvas) {
      draw_field(canvas, FX::FieldWrite::REPLACE_BEHIND, Color4(field, alpha),
                 One{});
    });
    for (const Pixel &p : replaced)
      HS_EXPECT_TRUE(p == field * alpha);

    const auto over_one = render([&](Canvas &canvas) {
      draw_field(canvas, FX::FieldWrite::OVER_IN_FRONT, Color4(field, alpha),
                 One{});
    });
    const auto over_four = render([&](Canvas &canvas) {
      draw_field(canvas, FX::FieldWrite::OVER_IN_FRONT, Color4(field, alpha),
                 Four{});
    });
    for (size_t i = 0; i < over_one.size(); ++i) {
      HS_EXPECT_TRUE(near(over_one[i], over(background, field, alpha)));
      HS_EXPECT_TRUE(near(over_four[i], over(background, field, alpha)));
    }

    const auto ring_then_field = render([&](Canvas &canvas) {
      draw_ring(canvas, 1);
      draw_field(canvas, FX::FieldWrite::OVER_IN_FRONT, Color4(field, alpha),
                 One{});
    });
    for (size_t i = 0; i < ring_only.size(); ++i)
      HS_EXPECT_TRUE(
          near(ring_then_field[i], over(ring_only[i], field, alpha)));

    const auto field_then_ring = [&](float ring_alpha) {
      return render([&](Canvas &canvas) {
        draw_field(canvas, FX::FieldWrite::REPLACE_BEHIND, Color4(field, alpha),
                   One{});
        draw_ring(canvas, ring_alpha);
      });
    };
    const auto clear = field_then_ring(0.0f);
    const auto half = field_then_ring(0.5f);
    const auto full = field_then_ring(1.0f);
    const Pixel under = field * alpha;
    float max_full = 0.0f;
    for (size_t i = 0; i < replaced.size(); ++i) {
      HS_EXPECT_TRUE(clear[i] == replaced[i]);
      const float f_full = toward(full[i], under, ring_color);
      const float f_half = toward(half[i], under, ring_color);
      HS_EXPECT_GE(f_full, -1e-3f);
      HS_EXPECT_LE(f_full, 1.0f + 1e-3f);
      HS_EXPECT_GE(f_half, 0.5f * f_full - 2e-3f);
      HS_EXPECT_LE(f_half, 1.0f - sqrtf(fmaxf(0.0f, 1.0f - f_full)) + 2e-3f);
      max_full = fmaxf(max_full, f_full);
    }
    HS_EXPECT_GT(max_full, 0.9f);
  }

  const auto varying = [](const math::Vector &v) {
    return Color4(Pixel(65535, 0, 0), v.x > 0.0f ? 1.0f : 0.25f);
  };
  const auto resolved = render([&](Canvas &canvas) {
    FX::draw_columns_over<4>(
        canvas, [](int c) { return c; }, [&](int, int) { return varying; });
  });
  Scan::Shader::SsaaGrid<W, H> grid;
  for (int y = 0; y < H; ++y) {
    grid.set_row(y);
    for (int x = 0; x < W; ++x) {
      double red = 0.0, alpha = 0.0;
      for (int i = 0; i < 4; ++i) {
        const Color4 sample = varying(grid.at(x, i));
        red += sample.color.r * sample.alpha / 4.0;
        alpha += sample.alpha / 4.0;
      }
      const auto expected = std::array<int, 3>{
          static_cast<int>(std::lround(red + background.r * (1.0 - alpha))),
          static_cast<int>(std::lround(background.g * (1.0 - alpha))),
          static_cast<int>(std::lround(background.b * (1.0 - alpha)))};
      HS_EXPECT_TRUE(near(resolved[size_t(y) * W + x], expected));
    }
  }
}

/** @brief The coaxial ring stack renders, each ring preparing the material
 *         across the sweep, and marks each ring's origin when asked. */
inline void test_placed_ring_field_revisit_preset_renders() {
  constexpr int W = DEFAULT_W, H = DEFAULT_H;
  reset_globals();
  const ScopedTemporalSampling sampling(true);
  PlacedRingField<W, H> effect;
  effect.init();
  effect.profile_select_preset(2);
  PlacedRingFieldWhiteBox::show_origin(effect, true);
  HS_EXPECT_EQ(effect.layout().rings, 3);
  std::vector<Pixel> pixels;
  uint32_t plot = 0, field = 0;
  for (int frame = 0; frame < 4; ++frame) {
    pin_frame_clock(frame);
    const auto before = effect.preparation_counts();
    effect.draw_frame();
    plot = effect.preparation_counts().plot - before.plot;
    field = effect.preparation_counts().field - before.field;
    effect.advance_display();
  }
  HS_EXPECT_EQ(field, static_cast<uint32_t>(W / 2));
  HS_EXPECT_GT(plot, static_cast<uint32_t>(W / 2));
  int marker = 0, lit = 0;
  for (int y = 0; y < H; ++y)
    for (int x = 0; x < W; ++x) {
      const Pixel p = effect.get_pixel(x, y);
      lit += !is_black(p);
      marker += p.r > 50000 && p.g > 50000 && p.b > 40000;
    }
  HS_EXPECT_GT(lit, W * H / 2);
  HS_EXPECT_GT(marker, 3);
}

/** @brief Every preset renders, including the scanned stroke under a
 *         translucent field drawn last. */
inline void test_placed_ring_field_presets_render() {
  constexpr int W = 96, H = 20;
  for (size_t preset = 0; preset < PlacedRingField<W, H>::PRESET_IDS.size();
       ++preset) {
    HS_CONTEXT("preset", preset);
    reset_globals();
    PlacedRingField<W, H> effect;
    effect.init();
    effect.profile_select_preset(preset);
    const auto before = effect.preparation_counts();
    for (int frame = 0; frame < 3; ++frame) {
      pin_frame_clock(frame);
      effect.draw_frame();
      effect.advance_display();
    }
    const auto after = effect.preparation_counts();
    int lit = 0;
    for (int y = 0; y < H; ++y)
      for (int x = 0; x < W; ++x)
        lit += !is_black(effect.get_pixel(x, y));
    HS_EXPECT_GT(lit, W * H / 2);
    HS_EXPECT_GT(after.field, before.field);
    if (effect.layout().stroke == PlacedRingField<W, H>::Stroke::SCAN)
      HS_EXPECT_GT(after.scan, before.scan);
    else
      HS_EXPECT_GT(after.plot, before.plot);
  }
}

} // namespace hs_test::effects_tests
