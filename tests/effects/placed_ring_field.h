/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file placed_ring_field.h
 * @brief Shared material, origin marker and presets of the placed ring over
 *        its field.
 */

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
  /// Bound material.
  using Material = Render::Material<FX::GridPipeline, FX, Interval>;
  using Traversal = Render::MaterialTraversal; ///< Preparation counter key.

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
   * @param material Bound material.
   * @param placement Placement.
   * @param x Column.
   * @param y Row.
   * @return The field column shader's color. */
  template <typename PlacementT>
  static Color4 field_color(Material &material, const PlacementT &placement,
                            int x, int y) {
    const float t = Spacetime::column_time<W>(x % (W / 2));
    material.at<Traversal::FIELD>(t);
    const auto at = placement.at(t);
    auto shader = material.column<W, H>(at, x, 1.0f);
    if constexpr (std::is_invocable_v<decltype(shader) &, float, float>)
      return shader(math::TrigLUT<W, H>::sin_phi[y],
                    math::TrigLUT<W, H>::cos_phi[y]);
    else
      return shader(pixel_direction(x, y));
  }

  /** @brief The ring's unmarked straight-alpha color at a local point.
   * @param material Bound material.
   * @param local Unit local direction.
   * @param t Sweep time.
   * @return The material the stroke shader receives. */
  static Color4 stroke_color(Material &material, const math::Vector &local,
                             float t) {
    return material.at<Traversal::PLOT>(t).shade(local);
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
   * @param material Bound material.
   * @param placement Placement.
   * @param tolerance Largest admitted color_difference().
   */
  template <typename PlacementT>
  static void check_shared_material(const char *label, Material &material,
                                    const PlacementT &placement,
                                    float tolerance) {
    HS_CONTEXT(label);
    int compared = 0, unplaced_differs = 0, time_differs = 0;
    float worst = 0.0f;
    for (int x = 1; x < W; x += 7) {
      for (int y = 1; y < H - 1; y += 3) {
        const float t = Spacetime::column_time<W>(x % (W / 2));
        const Color4 field = field_color(material, placement, x, y);
        const math::Vector display = pixel_direction(x, y);
        const math::Vector local = placement.at(t).to_local(display);
        const Color4 ring = stroke_color(material, local, t);
        worst = fmaxf(worst, color_difference(field, ring));
        ++compared;
        unplaced_differs += color_difference(stroke_color(material, display, t),
                                             field) > 8.0f * tolerance;
        const float other = t < 0.5f ? t + 0.5f : t - 0.5f;
        time_differs += color_difference(stroke_color(material, local, other),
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
        Render::MaterialPreparations counts;
        Material material(interval, scratch_arena_a, counts);
        check_shared_material("rotation then mobius", material,
                              mobius_placement(effect), 4.0f);
        check_shared_material("rotation", material, rigid_placement(effect),
                              16.0f);
      });
    }
  }

  /** @brief Turns the progress origin marker on or off.
   * @param effect Effect to configure.
   * @param on Whether rings mark their progress origin. */
  template <typename E> static void show_origin(E &effect, bool on) {
    effect.display.show_origin = on;
  }

  /** @brief Show Origin is registered in the Effect folder and off by
   *         default, and ring samples then equal the material; with it on,
   *         samples within ORIGIN_MARK of progress 0 take the marker color and
   *         later samples keep the material. */
  static void check_origin_marker_is_optional() {
    reset_globals();
    const ScopedTemporalSampling sampling(true);
    FX effect;
    drive(effect, 0);
    HS_EXPECT_FALSE(effect.display.show_origin);
    const ParamDef *origin = effect.getParameters().find("Show Origin");
    HS_EXPECT_TRUE(origin != nullptr);
#if HS_ENABLE_PARAM_GUI_BRIDGE
    HS_EXPECT_TRUE(origin != nullptr && origin->group != nullptr &&
                   std::string_view(origin->group->name) == "Effect");
#endif
    HS_EXPECT_EQ(effect.getParameters().size(), FX::PARAM_CAPACITY);
    with_interval(effect, [&](const Interval &interval) {
      ScratchScope scope(scratch_arena_a);
      Render::MaterialPreparations counts;
      Material material(interval, scratch_arena_a, counts);
      const float t = Spacetime::column_time<W>(W / 8);
      int compared = 0;
      for (const float progress : {0.0f, 0.5f * FX::ORIGIN_MARK, 0.5f}) {
        for (int k = 0; k < 6; ++k) {
          const math::Vector local =
              math::Vector(0.3f + 0.2f * k, 0.5f - 0.15f * k, -0.8f)
                  .normalized();
          const Color4 shaded = stroke_color(material, local, t);
          for (const bool on : {false, true}) {
            show_origin(effect, on);
            const Color4 color = effect.ring_color(shaded, progress);
            const bool marked = on && progress < FX::ORIGIN_MARK;
            const Color4 expected =
                marked ? Color4(FX::ORIGIN_COLOR, 1.0f) : shaded;
            HS_EXPECT_TRUE(color.color == expected.color);
            HS_EXPECT_EQ(color.alpha, expected.alpha);
            ++compared;
          }
          HS_EXPECT_FALSE(shaded.color == FX::ORIGIN_COLOR);
        }
      }
      HS_EXPECT_EQ(compared, 36);
    });
    show_origin(effect, false);
    HS_EXPECT_TRUE(origin != nullptr && !origin->preset);
    HS_EXPECT_TRUE(effect.advance_preset());
    HS_EXPECT_TRUE(effect.transition.active);
    HS_EXPECT_EQ(effect.updateParameter("Show Origin", 1.0f),
                 ParamSetResult::APPLIED);
    HS_EXPECT_TRUE(effect.display.show_origin);
    HS_EXPECT_TRUE(effect.transition.active);
  }

  /** @brief The scanned stroke prepares its material in every frame, never
   *         more often than the frame's sweep times. */
  static void check_scanned_stroke_preparations_bounded() {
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
  }

  /// The ring count changes during the black frame of an automatic departure.
  static void check_fade_switches_layout_at_midpoint() {
    reset_globals();
    const ScopedTemporalSampling sampling(true);
    FX effect;
    drive(effect, 1);
    HS_EXPECT_EQ(effect.layout().rings, 1);
    effect.setAnimationsPaused(false);
    HS_EXPECT_TRUE(effect.advance_preset());
    for (int tick = 1; tick <= 121; ++tick) {
      draw_pinned_frame(effect, 5 + tick);
      HS_CONTEXT("fade frame", tick);
      HS_EXPECT_EQ(effect.layout().rings, tick < 120 ? 1 : 3);
      if (tick >= 119) {
        int lit = 0;
        for (int y = 0; y < H; ++y)
          for (int x = 0; x < W; ++x)
            lit += !is_black(effect.get_pixel(x, y));
        HS_EXPECT_EQ(lit == 0, tick == 120);
      }
    }
  }
};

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

/** @brief The full-resolution rigid ring renders at frame-end sampling. */
inline void test_placed_ring_field_rigid_flat_renders() {
  constexpr int W = DEFAULT_W, H = DEFAULT_H;
  reset_globals();
  const ScopedTemporalSampling sampling(false);
  PlacedRingField<W, H> effect;
  effect.init();
  effect.profile_select_preset(1);
  PlacedRingFieldWhiteBox::show_origin(effect, true);
  draw_pinned_frame(effect, 0);

  int marker = 0;
  for (int y = 0; y < H; ++y)
    for (int x = 0; x < W; ++x) {
      const Pixel p = effect.get_pixel(x, y);
      marker += p.r > 50000 && p.g > 50000 && p.b > 40000;
    }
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
