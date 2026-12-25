/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
/** @file
 * @brief MobiusRings white-box cases. */
#pragma once

#include "effects/MobiusRings.h"
#include "tests/effects/fixture.h"

namespace hs_test::effects_tests {

/** @brief Optional device clipping and endpoint scenarios. */
struct MobiusRingsRenderOptions {
  /// -1: full frame; board `segment % 4`, arm A left (0-3) or right (4-7).
  int segment = -1;
  bool wrap = false;    ///< Cross the phase wrap.
  int count_change = 0; ///< Ring-count fade direction.
  float spread = 0.0f; ///< Opposed half-change of the 2.5 ring and line counts.
};

/** @brief White-box accessor for MobiusRings' numeric geometry. */
struct MobiusRingsWhiteBox {
  using MR = MobiusRings<DEFAULT_W, DEFAULT_H>;
  static float ring_polar(float coordinate) {
    return MR::ring_polar(coordinate);
  }
  /** @brief Independent double-precision homogeneous plane translation.
   * @details The geodesic between two plane translations translates by the
   * linearly interpolated offset, so this is the warp interval's analytic
   * reference at every frame fraction.
   * @param v Source unit vector.
   * @param real,imag Translation coefficients.
   * @return Warped direction. */
  static math::Vector translated(const math::Vector &v, double real,
                                 double imag) {
    double x = v.x, z = v.z, scale = 1.0 - v.y;
    if (x * x + z * z < math::MOBIUS_POLE_EPS &&
        scale < math::MOBIUS_POLE_EPS) {
      x = 1;
      z = 0;
      scale = 0;
    }
    const double nr = x + real * scale, ni = z + imag * scale;
    const double n2 = nr * nr + ni * ni, m2 = scale * scale;
    return {float(2 * nr * scale / (n2 + m2)), float((n2 - m2) / (n2 + m2)),
            float(2 * ni * scale / (n2 + m2))};
  }

  /** @brief Renders the production warp or independently frozen vertices.
   * @tparam W,H Canvas dimensions.
   * @param timed Whether to invoke the production moving draw.
   * @param t Frozen frame fraction.
   * @param displacement Reference shift in pixels.
   * @param direction Signed motion direction.
   * @param options Device clipping and endpoint scenario.
   * @return Row-major normalized mean RGB channels. */
  template <int W, int H>
  static std::vector<float> render(bool timed, float t, float displacement,
                                   float direction,
                                   MobiusRingsRenderOptions options = {}) {
    reset_globals();
    Spacetime::geometry_counters = {};
    pin_frame_clock(0);
    using FX = MobiusRings<W, H>;
    FX fx;
    fx.init();
    fx.params.num_rings = 2.5f;
    fx.params.num_lines = 2.5f;
    fx.params.alpha = 0.45f;
    typename FX::Endpoint start, end;
    const math::Complex start_offset(0.7f, 0.15f);
    const math::Complex end_offset(0.7f + direction * 0.025f,
                                   0.15f - direction * 0.025f);
    fx.warp_controls.b = start_offset;
    fx.warp.reset();
    fx.warp_controls.b = end_offset;
    fx.warp.advance();
    start.rotation = math::make_rotation(math::Z_AXIS, -0.13f);
    end.rotation =
        math::make_rotation(math::Z_AXIS, -0.13f + direction * 0.025f);
    start.rings = end.lines = 2.5f - options.spread;
    end.rings = start.lines = 2.5f + options.spread;
    start.phase = options.wrap ? (direction > 0 ? 0.995f : 0.005f) : 0.13f;
    end.phase = options.wrap ? (direction > 0 ? 0.005f : 0.995f) : 0.14f;
    start.alpha = 0.4f;
    end.alpha = 0.45f;
    if (options.count_change != 0) {
      start.phase = end.phase;
      if (options.count_change > 0)
        start.rings = 0.0f;
      else
        end.rings = 0.0f;
    }
    const auto first_pose = math::make_rotation(math::Y_AXIS, 0.017f);
    const auto last_pose =
        math::make_rotation(math::Y_AXIS, 0.017f + direction * 0.02f);
    if (options.segment >= 0) {
      const auto clip = device_segment_clip<W, H>(options.segment);
      fx.set_clip(clip.y0, clip.y1, clip.x0, clip.x1);
    }
    if (timed) {
      fx.orientation.set(first_pose);
      fx.orientation.push(last_pose);
      Canvas canvas(fx);
      fx.draw_timed_grid(canvas, start, end, false);
    } else {
      constexpr float DIAGONAL = 0.70710678118f;
      fx.orientation.set(
          displaced_reference_rotation<W, H>(t, displacement * DIAGONAL,
                                             displacement * DIAGONAL) *
          math::slerp(first_pose, last_pose, t));
      const double real =
          double(start_offset.re) + t * double(end_offset.re - start_offset.re);
      const double imag =
          double(start_offset.im) + t * double(end_offset.im - start_offset.im);
      const auto counter = math::slerp(start.rotation, end.rotation, t);
      const auto north =
          math::rotate(translated(math::Y_AXIS, real, imag), counter)
              .normalized();
      const auto south =
          math::rotate(translated(-math::Y_AXIS, real, imag), counter)
              .normalized();
      const auto mask = [&](const math::Vector &v, const math::Vector &origin) {
        const double distance = std::acos(std::clamp(
            double(math::dot(v, origin)) / std::sqrt(double(math::dot(v, v))),
            -1.0, 1.0));
        const double x = std::clamp(distance / 1.2, 0.0, 1.0);
        return float(x * x * x * (x * (x * 6 - 15) + 10));
      };
      Canvas canvas(fx);
      for (int axis = 0; axis < 2; ++axis)
        for (int i = 0; i < 3; ++i) {
          ScratchScope scope(scratch_arena_a);
          const float first_count = start.curve_count(axis);
          const float last_count = end.curve_count(axis);
          const float first_index =
              i / (first_count > 0.0f ? first_count : last_count);
          const float last_index =
              i / (last_count > 0.0f ? last_count : first_count);
          const float index = first_index + (last_index - first_index) * t;
          const float first_opacity = std::clamp(first_count - i, 0.0f, 1.0f);
          const float last_opacity = std::clamp(last_count - i, 0.0f, 1.0f);
          const float opacity =
              first_opacity + (last_opacity - first_opacity) * t;
          math::Basis basis;
          float radius = 1;
          if (axis == 0) {
            const float coordinate = math::wrap(
                index + start.phase +
                    std::remainder(end.phase - start.phase, 1.0f) * t,
                1.0f);
            radius = (4 / math::PI_F) * atanf(expf(2.5f - coordinate * 5));
            basis = math::make_basis(math::Quaternion(), math::Y_AXIS);
          } else {
            const float angle = index * math::PI_F;
            const math::Vector normal(cosf(angle), 0, -sinf(angle));
            basis = {math::cross(normal, math::Y_AXIS), normal, math::Y_AXIS};
          }
          Fragments source;
          source.bind(scratch_arena_a, FX::CURVE_SIDES + 2);
          Plot::Polygon<Plot::GeodesicProjection>::sample(
              source, Render::Polygon(basis, radius, FX::CURVE_SIDES));
          auto *vertices =
              scratch_arena_a.allocate_n<math::Vector>(FX::CURVE_SIDES);
          ArenaVector<Plot::Mesh::Edge> edges;
          edges.bind(scratch_arena_a, FX::CURVE_SIDES);
          for (int k = 0; k < FX::CURVE_SIDES; ++k) {
            vertices[k] =
                math::rotate(translated(source[k].pos, real, imag), counter)
                    .normalized();
            edges.push_back({uint16_t(k), uint16_t((k + 1) % FX::CURVE_SIDES)});
          }
          auto shader = [&](const math::Vector &v, Fragment &f) {
            const float phase =
                start.phase + std::remainder(end.phase - start.phase, 1.0f) * t;
            const float coordinate =
                axis == 0
                    ? index
                    : FX::conformal_coord(
                          math::fast_sinf(((f.v2 + f.v0) / FX::CURVE_SIDES +
                                           0.5f / FX::CURVE_SIDES) *
                                          2 * math::PI_F),
                          phase);
            f.color = fx.baked_palette.get(coordinate);
            f.color.alpha *= opacity * hs::lerp(start.alpha, end.alpha, t) *
                             mask(v, north) * mask(v, south);
          };
          Plot::GeometryCallback geometry;
          geometry.chained = true;
          geometry.rigid_lattice = true;
          Plot::Mesh::draw_column_edges<W, H>(
              fx.filters.template after<typename FX::SouthHole>(), canvas,
              Plot::Mesh::VertexSpan{{vertices, FX::CURVE_SIDES}}, edges,
              shader, geometry, 0);
        }
    }
    fx.advance_display();
    return capture_mean_channel<W, H>(fx);
  }

  /** @brief Warps, pole fades, grid spread and colour follow both arm cuts in
   *         both directions. */
  static void test_column_time_oracle() {
    for (float direction : {-1.0f, 1.0f}) {
      HS_CONTEXT("direction", static_cast<long long>(direction));
      seam_compare_render<96, 20>(
          [&](bool timed, float t, float shift) {
            return render<96, 20>(timed, t, shift, direction);
          },
          "MobiusRings 96x20");
      seam_compare_render<288, 144>(
          [&](bool timed, float t, float shift) {
            return render<288, 144>(timed, t, shift, direction);
          },
          "MobiusRings 288x144");
    }
    for (float direction : {-1.0f, 1.0f}) {
      HS_CONTEXT("direction", static_cast<long long>(direction));
      seam_compare_render<96, 20>(
          [&](bool timed, float t, float shift) {
            return render<96, 20>(timed, t, shift, direction, {.wrap = true});
          },
          "MobiusRings wrap 96x20", {.bidirectional = true});
      seam_compare_render<288, 144>(
          [&](bool timed, float t, float shift) {
            return render<288, 144>(timed, t, shift, direction, {.wrap = true});
          },
          "MobiusRings wrap 288x144", {.bidirectional = true});
    }
    for (int count_change : {-1, 1}) {
      HS_CONTEXT("count_change", count_change);
      seam_compare_render<96, 20>(
          [&](bool timed, float t, float shift) {
            return render<96, 20>(timed, t, shift, 1.0f,
                                  {.count_change = count_change});
          },
          "MobiusRings count change 96x20");
      seam_compare_render<288, 144>(
          [&](bool timed, float t, float shift) {
            return render<288, 144>(timed, t, shift, 1.0f,
                                    {.count_change = count_change});
          },
          "MobiusRings count change 288x144");
    }
    for (float direction : {-1.0f, 1.0f}) {
      HS_CONTEXT("direction", static_cast<long long>(direction));
      seam_compare_render<96, 20>(
          [&](bool timed, float t, float shift) {
            return render<96, 20>(timed, t, shift, direction, {.spread = 0.2f});
          },
          "MobiusRings grid spread 96x20");
      seam_compare_render<288, 144>(
          [&](bool timed, float t, float shift) {
            return render<288, 144>(timed, t, shift, direction,
                                    {.spread = 0.05f});
          },
          "MobiusRings grid spread 288x144");
    }
    // A still pose leaves the counts as the only motion.
    seam_compare_render<96, 20>(
        [&](bool timed, float t, float shift) {
          return render<96, 20>(timed, t, shift, 0.0f, {.spread = 0.05f});
        },
        "MobiusRings still grid spread 96x20");
    seam_compare_render<288, 144>(
        [&](bool timed, float t, float shift) {
          return render<288, 144>(timed, t, shift, 0.0f, {.spread = 0.05f});
        },
        "MobiusRings still grid spread 288x144");
  }

  /** @brief Every device clip preserves displayed pixels; board 1's left-arm
   *         clip stays within the evaluation budget. */
  static void test_device_clip_work() {
    const auto full = render<288, 144>(true, 1.0f, 0.0f, 1.0f);
    for (int segment = 0; segment < 8; ++segment) {
      HS_CONTEXT("segment", segment);
      const auto clipped =
          render<288, 144>(true, 1.0f, 0.0f, 1.0f, {.segment = segment});
      if (segment == 1) {
        const auto work = Spacetime::geometry_counters;
        constexpr unsigned VERTICES = 6 * MobiusRings<288, 144>::CURVE_SIDES;
        std::printf(
            "  MobiusRings device clip: callback evaluations=%u vertices=%u ratio=%.3f columns=%u culled=%u\n",
            VERTICES + work.endpoint_evaluations + work.midpoint_evaluations,
            VERTICES,
            float(VERTICES + work.endpoint_evaluations +
                  work.midpoint_evaluations) /
                VERTICES,
            work.columns_visited, work.column_edges_culled);
        HS_EXPECT_LE(work.endpoint_evaluations + work.midpoint_evaluations,
                     2 * VERTICES);
      }
      const auto clip = device_segment_clip<288, 144>(segment);
      for (int y = clip.y0; y < clip.y1; ++y)
        for (int x = clip.x0; x < clip.x1; ++x)
          HS_EXPECT_NEAR(full[y * 288 + x], clipped[y * 288 + x], 1e-5f);
    }
  }

  /** @brief The first frame holds the current endpoint. */
  static void test_first_frame_hold() {
    constexpr int W = 96, H = 20;
    reset_globals();
    pin_frame_clock(0);
    MobiusRings<W, H> effect;
    effect.init();
    effect.draw_frame();
    effect.advance_display();
    const auto first = capture_mean_channel<W, H>(effect);

    HS_EXPECT_TRUE(effect.history.initialized);
    if (!effect.history.initialized)
      return;
    const auto end = effect.history.previous;
    {
      Canvas canvas(effect);
      effect.draw_timed_grid(canvas, end, end, false);
    }
    effect.advance_display();
    const auto frozen = capture_mean_channel<W, H>(effect);

    size_t lit = 0;
    for (size_t i = 0; i < first.size(); ++i) {
      HS_EXPECT_NEAR(first[i], frozen[i], 1e-5f);
      lit += first[i] > 0.0f;
    }
    HS_EXPECT_GT(lit, 0u);
  }

  /** @brief Each column of a frame drawn during a palette wipe shades from the
   *         LUT crossfaded to its sweep time, on both arms. */
  static void test_wipe_shades_at_column_time() {
    constexpr int W = 96, H = 20;
    constexpr int CHANNEL_BOUND = 2;
    reset_globals();
    pin_frame_clock(0);
    MobiusRings<W, H> effect;
    effect.init();
    hs_test::run_frames(effect, 24);
    effect.wipe_palette();
    hs_test::run_frames(effect, effect.WIPE_FRAMES / 4);

    ScratchScope scope(scratch_arena_b);
    BakedPaletteStorage saved;
    saved.clone_from(effect.baked_palette, scratch_arena_b);
    const auto start = effect.history.previous;
    hs_test::run_frames(effect, 1);
    HS_EXPECT_TRUE(effect.drawn_palette.view().same_entries(saved.view()));
    HS_EXPECT_FALSE(effect.baked_palette.view().same_entries(saved.view()));

    std::vector<Pixel> frame;
    capture_frame<W, H>(effect, frame);
    auto end = effect.history.previous;
    const auto redraw = [&](const auto &first, const auto &last, bool moves) {
      return draw_captured<W, H>(effect, [&](Canvas &canvas) {
        effect.draw_timed_grid(canvas, first, last, moves);
      });
    };
    HS_EXPECT_GT(
        expect_frames_within("wipe frame", redraw(start, end, true), frame, 0),
        0);

    effect.orientation.collapse();
    effect.warp.reset();
    effect.warp.advance();
    end.alpha = 1.0f;
    saved.rebake_copy(effect.baked_palette);
    const auto drawn = redraw(end, end, true);
    const auto expected = column_time_oracle<W, H>([&](float u) {
      effect.baked_palette.rebake_crossfade(effect.drawn_palette, saved, u);
      const auto still = redraw(end, end, false);
      effect.baked_palette.rebake_copy(saved);
      return still;
    });
    HS_EXPECT_GT(
        expect_frames_within("wipe columns", drawn, expected, CHANNEL_BOUND),
        30);
  }

  /** @brief Each frame's warp interval starts at the previous committed
   *         endpoint, follows the translation geodesic, and its prepared
   *         maps round-trip. */
  static void test_warp_interval() {
    constexpr int W = 96, H = 20;
    reset_globals();
    MobiusRings<W, H> effect;
    effect.init();
    math::Complex previous{};
    bool moved = false;
    for (int frame = 0; frame < 24; ++frame) {
      HS_CONTEXT("frame", frame);
      draw_pinned_frame(effect, frame);
      const auto &interval = effect.warp.interval();
      const math::Complex start = math::mobius_translation(interval.from);
      const math::Complex end = math::mobius_translation(effect.warp.end());
      HS_EXPECT_EQ(effect.warp.end().b, effect.warp_controls.b);
      if (frame == 0) {
        HS_EXPECT_TRUE(interval.still);
      } else {
        HS_EXPECT_NEAR(start.re, previous.re, 1e-6f);
        HS_EXPECT_NEAR(start.im, previous.im, 1e-6f);
      }
      moved = moved || !interval.still;
      previous = end;
      for (float t : {0.0f, 0.3f, 0.7f, 1.0f}) {
        const double real = double(start.re) + t * double(end.re - start.re);
        const double imag = double(start.im) + t * double(end.im - start.im);
        const auto placed = effect.warp.at(t);
        const auto rotation = math::make_rotation(math::X_AXIS, 0.4f);
        const auto counter =
            MR::placed_warp(effect.warp.params_at(t), rotation);
        for (const math::Vector p :
             {math::Vector(0.3f, -0.5f, 0.81f).normalized(), math::Y_AXIS,
              math::Vector(-0.9f, 0.2f, -0.1f).normalized()}) {
          HS_EXPECT_VEC(placed.to_display(p), translated(p, real, imag), 2e-5f);
          HS_EXPECT_VEC(placed.to_local(placed.to_display(p)), p, 2e-5f);
          HS_EXPECT_VEC(counter.to_display(p),
                        math::rotate(translated(p, real, imag), rotation),
                        2e-5f);
          HS_EXPECT_VEC(counter.to_local(counter.to_display(p)), p, 2e-5f);
        }
      }
    }
    HS_EXPECT_TRUE(moved);
  }
  static float conformal_coord(float z, float phase) {
    return MR::conformal_coord(z, phase);
  }
  static math::Quaternion counter_rotation(const math::Vector &mid) {
    return MR::counter_rotation(mid);
  }
};

/** @brief
 * The projected rings stay conformal while their orientations counter-rotate.
 */
inline void test_mobius_rings_conformal_and_counter_rotation() {
  using WB = MobiusRingsWhiteBox;

  float previous = math::PI_F;
  for (int i = -512; i <= 1536; ++i) {
    const float coordinate = static_cast<float>(i) / 1024.0f;
    const float polar = WB::ring_polar(coordinate);
    const double log_radius = -2.5 + 5.0 * coordinate;
    const double radius_squared = std::exp(2.0 * log_radius);
    const double sphere_y = (radius_squared - 1.0) / (radius_squared + 1.0);
    HS_EXPECT_NEAR(std::cos(static_cast<double>(polar)), sphere_y, 5e-7);
    if (coordinate >= 0.05f && coordinate <= 0.95f)
      for (float phase : {0.0f, 0.25f, 0.6f, 0.95f}) {
        const float coord = WB::conformal_coord(cosf(polar), phase);
        HS_EXPECT_NEAR(
            math::centered_remainder(coord - (coordinate - phase), 1.0f), 0.0f,
            1e-5f);
      }
    HS_EXPECT_LT(polar, previous);
    previous = polar;
  }
  HS_EXPECT_NEAR(WB::ring_polar(0.5f), math::PI_F / 2.0f, 1e-7f);

  const float ZS[] = {-1.0f, -0.999999f, -0.5f, 0.0f, 0.5f, 0.999999f, 1.0f};
  for (float z : ZS) {
    for (float phase : {0.0f, 0.25f, 0.6f, 0.95f}) {
      float coord = WB::conformal_coord(z, phase);
      HS_EXPECT_TRUE(std::isfinite(coord));
      HS_EXPECT_GE(coord, 0.0f);
      HS_EXPECT_LE(coord, 1.0f);
    }
  }
  HS_EXPECT_NEAR(WB::conformal_coord(1.0f, 0.3f), 1.0f, 1e-6f);
  HS_EXPECT_NEAR(WB::conformal_coord(-1.0f, 0.7f), 1.0f, 1e-6f);

  HS_EXPECT_EQ(WB::counter_rotation(math::Vector(0.0f, 0.0f, 0.0f)),
               math::Quaternion());

  math::Vector mid(0.3f, -0.7f, 0.4f);
  math::Vector r = math::rotate(mid.normalized(), WB::counter_rotation(mid));
  HS_EXPECT_VEC(r, math::Z_AXIS, 1e-3f);
}

} // namespace hs_test::effects_tests
