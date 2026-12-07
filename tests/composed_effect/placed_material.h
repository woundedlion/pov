/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file placed_material.h
 * @brief Render::material, on_field and on_surface against freshly prepared
 *        pipeline frames, and the field write operations.
 */

#include <algorithm>
#include <cmath>
#include <vector>
#include "core/render/filter/screen_anti_alias.h"
#include "core/render/filter/world_mobius.h"
#include "core/render/filter/world_orient.h"
#include "core/render/placed_material.h"
#include "core/render/placement_binding.h"
#include "core/render/plot/placed.h"
#include "core/render/scan/raster.h"
#include "core/render/sdf/rings.h"
#include "tests/composed_effect/context.h"

namespace hs_test::composed_effect_tests {

/// Canvas width of the material binding cases.
inline constexpr int MATERIAL_W = 96;
/// Canvas height of the material binding cases.
inline constexpr int MATERIAL_H = 20;

/** @brief Moving rotation and Mobius placement stages of the material cases.
 * @tparam W,H Canvas dimensions. */
template <int W, int H> struct PlacedMaterialStages {
  math::Orientation<> orientation; ///< Rotation moving across the frame.
  math::MobiusParams controls;     ///< Live Mobius coefficients.
  Render::MobiusPlacement mobius{controls}; ///< Mobius interval.
  /// Rotation then Mobius, as world stages.
  Pipeline<W, H, Filter::World::Orient, Filter::World::Mobius> stages{
      orientation, mobius};

  /** @brief Moves both placements across one frame. */
  PlacedMaterialStages() {
    const math::Vector axis = math::Vector(0.3f, 0.9f, -0.2f).normalized();
    orientation.set(math::make_rotation(axis, 0.4f));
    orientation.push(math::make_rotation(axis, 0.9f));
    constexpr math::MobiusGenerator FLOW{
        {0.55f, 0.15f}, {0.18f, -0.06f}, {-0.12f, 0.1f}};
    controls = math::mobius_exp(FLOW, 0.3f);
    mobius.advance();
    controls = math::mobius_exp(FLOW, 0.8f);
    mobius.advance();
  }

  /** @brief Rotation then Mobius.
   * @return The stages' leading placement. */
  auto mobius_placement() { return Render::leading_placement(stages); }

  /** @brief The rotation alone.
   * @return The first stage bound as a placement. */
  auto rigid_placement() {
    return Render::bind_single_valued(Scan::stage_at<0>(stages));
  }
};

/** @brief Unit display direction of a pixel center.
 * @tparam W,H Canvas dimensions.
 * @param x Column.
 * @param y Row.
 * @return The direction a field column shades at that pixel. */
template <int W, int H> math::Vector material_pixel_direction(int x, int y) {
  const float s = math::TrigLUT<W, H>::sin_phi[y];
  return {s * math::TrigLUT<W, H>::cos_theta(x),
          math::TrigLUT<W, H>::cos_phi[y],
          s * math::TrigLUT<W, H>::sin_theta[x]};
}

/** @brief Largest channel or scaled alpha difference of two colors.
 * @param a First color.
 * @param b Second color.
 * @return Max of channel differences and 65535 x alpha difference. */
inline float material_color_difference(const Color4 &a, const Color4 &b) {
  return fmaxf(fmaxf(fabsf(float(a.color.r) - b.color.r),
                     fabsf(float(a.color.g) - b.color.g)),
               fmaxf(fabsf(float(a.color.b) - b.color.b),
                     65535.0f * fabsf(a.alpha - b.alpha)));
}

/**
 * @brief Shades one sample with a freshly prepared material frame.
 * @tparam P Render pipeline supplying the frame and shader.
 * @tparam Interval Frame-interval sampler.
 * @param interval Frame data over the interval.
 * @param local Direction in material space.
 * @param t Fraction through the interval.
 * @return Color and coverage of the sample.
 */
template <typename P, typename Interval>
Color4 fresh_material_shade(const Interval &interval, const math::Vector &local,
                            float t) {
  ScratchScope scope(scratch_arena_b);
  auto *frame = scratch_arena_b.allocate_n<typename P::Frame>(1);
  ::new (static_cast<void *>(frame)) typename P::Frame(interval, t);
  return P::shade(local, *frame);
}

/** @brief Ring geometry shared by the material sampling probes.
 * @return Tilted ring at radius 0.8. */
inline Render::Ring material_probe_ring() {
  return Render::Ring(
      math::make_basis(math::Quaternion(),
                       math::Vector(0.35f, 0.25f, 0.9f).normalized()),
      0.8f, 0.0f);
}

/** @brief Sorted distinct values.
 * @param values Values in visit order.
 * @return Each value once. */
inline std::vector<float> distinct_times(std::vector<float> values) {
  std::sort(values.begin(), values.end());
  values.erase(std::unique(values.begin(), values.end()), values.end());
  return values;
}

/**
 * @brief Field columns and surface samples of a bound material equal a frame
 *        prepared afresh at the same local direction and time.
 * @tparam FX Composed effect at MATERIAL_W x MATERIAL_H supplying the
 *         pipeline.
 * @tparam Interval Frame-interval sampler.
 * @tparam PlacementT Render::Placement type.
 * @param label Placement label.
 * @param interval Moving frame interval.
 * @param placement Placement under test.
 * @param field_tolerance Largest admitted field difference.
 */
template <typename FX, typename Interval, typename PlacementT>
void compare_bound_material(const char *label, const Interval &interval,
                            const PlacementT &placement,
                            float field_tolerance) {
  HS_CONTEXT(label);
  constexpr int W = MATERIAL_W, H = MATERIAL_H;
  using P = typename FX::RenderPipeline;
  ScratchScope scope(scratch_arena_a);
  Render::MaterialPreparations counts;
  auto material = Render::material<P, FX>(interval, scratch_arena_a, counts);

  float field_worst = 0.0f, surface_worst = 0.0f;
  int compared = 0, time_differs = 0;
  for (int x = 1; x < W; x += 7) {
    const float t = Spacetime::column_time<W>(x % (W / 2));
    material.template at<Render::MaterialTraversal::FIELD>(t);
    const auto at = placement.at(t);
    auto column = material.template column<W, H>(at, x, 0.5f);
    for (int y = 1; y < H - 1; y += 3) {
      const math::Vector local =
          at.to_local(material_pixel_direction<W, H>(x, y));
      Color4 field;
      if constexpr (std::is_invocable_v<decltype(column) &, float, float>)
        field = column(math::TrigLUT<W, H>::sin_phi[y],
                       math::TrigLUT<W, H>::cos_phi[y]);
      else
        field = column(material_pixel_direction<W, H>(x, y));
      Color4 expected = fresh_material_shade<P>(interval, local, t);
      const float other = t < 0.5f ? t + 0.5f : t - 0.5f;
      time_differs += material_color_difference(
                          fresh_material_shade<P>(interval, local, other),
                          expected) > 64.0f;
      expected.alpha *= 0.5f;
      field_worst =
          fmaxf(field_worst, material_color_difference(field, expected));
      ++compared;
    }
  }
  HS_EXPECT_LE(field_worst, field_tolerance);
  if (!Spacetime::flat_surface())
    HS_EXPECT_GT(time_differs, compared / 4);

  const auto surface = Render::on_surface<Render::MaterialTraversal::PLOT>(
      material, [](const Color4 &color, const Fragment &f) {
        return Color4(color.color, color.alpha * f.v0);
      });
  for (int k = 0; k < 24; ++k) {
    const float t =
        Spacetime::column_time<W>((k * 17) % (W / 2)); // out of time order
    const math::Vector local =
        math::Vector(0.3f + 0.1f * k, 0.5f - 0.07f * k, -0.8f + 0.05f * k)
            .normalized();
    Fragment f;
    f.v0 = 0.25f + 0.03f * k;
    surface(local, f, t);
    Color4 expected = fresh_material_shade<P>(interval, local, t);
    expected.alpha *= 0.25f + 0.03f * k;
    surface_worst =
        fmaxf(surface_worst, material_color_difference(f.color, expected));
  }
  HS_EXPECT_EQ(surface_worst, 0.0f);
}

/**
 * @brief Prepares an effect, then runs a body over a moving material
 *        interval and moving placements.
 * @tparam FX Composed effect.
 * @param temporal Whether columns sample their own sweep times.
 * @param body Callable `(FX &, const Interval &, PlacedMaterialStages &)`.
 */
template <typename FX, typename Body>
void with_material_interval(bool temporal, Body &&body) {
  reset_globals();
  const ScopedTemporalSampling sampling(temporal);
  FX effect;
  effect.init();
  for (int frame = 0; frame < 3; ++frame) {
    pin_frame_clock(frame);
    effect.draw_frame();
    effect.advance_display();
  }
  const auto from = ComposedFrameWhiteBox::previous_frame(effect);
  for (int step = 0; step < 8; ++step)
    ComposedFrameWhiteBox::advance(effect);
  const auto to = ComposedFrameWhiteBox::frame(effect);
  const Pullback::FrameInterval<typename FX::FrameState> interval(from, to);
  PlacedMaterialStages<MATERIAL_W, MATERIAL_H> stages;
  body(effect, interval, stages);
}

/** @brief Field columns and surface samples equal fresh preparations under
 *         rigid and Mobius placements, with and without temporal sampling.
 * @tparam FX Composed effect with a modulation stack. */
template <typename FX> void check_bound_material_matches_fresh() {
  for (const bool temporal : {true, false}) {
    HS_CONTEXT("temporal", temporal);
    with_material_interval<FX>(temporal, [](FX &, const auto &interval,
                                            auto &stages) {
      compare_bound_material<FX>("rotation then mobius", interval,
                                 stages.mobius_placement(), 0.0f);
      compare_bound_material<FX>("rotation", interval, stages.rigid_placement(),
                                 FX::RenderPipeline::LINEAR_COLUMNS ? 16.0f
                                                                    : 0.0f);
    });
  }
}

/** @brief A bound material is prepared once per time it holds, in place,
 *         and returns a revisited time's colors exactly. */
inline void test_material_prepares_on_new_time() {
  using FX = PlacedRingField<MATERIAL_W, MATERIAL_H>;
  with_material_interval<FX>(true, [](FX &, const auto &interval, auto &) {
    ScratchScope scope(scratch_arena_a);
    Render::MaterialPreparations counts;
    auto material = Render::material<FX::GridPipeline, FX>(
        interval, scratch_arena_a, counts);
    const math::Vector p = math::Vector(0.3f, 0.5f, -0.8f).normalized();
    const float early = Spacetime::column_time<MATERIAL_W>(MATERIAL_W / 8);
    const float late = Spacetime::column_time<MATERIAL_W>(3 * MATERIAL_W / 8);
    const Color4 first =
        material.template at<Render::MaterialTraversal::PLOT>(early).shade(p);
    material.template at<Render::MaterialTraversal::PLOT>(early);
    HS_EXPECT_EQ(counts.plot, 1u);
    HS_EXPECT_EQ(material.held_time(), early);
    const Color4 second =
        material.template at<Render::MaterialTraversal::PLOT>(late).shade(p);
    HS_EXPECT_EQ(counts.plot, 2u);
    HS_EXPECT_GT(material_color_difference(second, first), 64.0f);
    const Color4 again =
        material.template at<Render::MaterialTraversal::SCAN>(early).shade(p);
    HS_EXPECT_EQ(counts.plot, 2u);
    HS_EXPECT_EQ(counts.scan, 1u);
    HS_EXPECT_EQ(material_color_difference(again, first), 0.0f);
    material.template at<Render::MaterialTraversal::FIELD>(early);
    HS_EXPECT_EQ(counts.field, 0u);
  });
}

/**
 * @brief Field and Scan draws prepare a bound material at most once per
 *        distinct sweep time they shade, every draw prepares only when the
 *        time changes, a time-grouped Plot draw prepares for a small share of
 *        its samples, and the scan shades each sample as a fresh preparation
 *        would.
 * @tparam FX Composed effect with a modulation stack.
 */
template <typename FX> void check_bound_draws_prepare_per_time() {
  constexpr int W = MATERIAL_W, H = MATERIAL_H;
  using P = typename FX::RenderPipeline;
  for (const bool temporal : {true, false}) {
    HS_CONTEXT("temporal", temporal);
    with_material_interval<FX>(temporal, [&](FX &effect, const auto &interval,
                                             auto &stages) {
      const auto ring = material_probe_ring();
      ScratchScope scope(scratch_arena_a);
      Render::MaterialPreparations counts;
      auto material =
          Render::material<P, FX>(interval, scratch_arena_a, counts);
      const uint32_t times = Spacetime::flat_surface() ? 1u : W / 2;
      {
        Canvas canvas(effect);
        Render::on_field<W, H>(canvas, material, stages.mobius_placement(),
                               1.0f, Render::FieldWrite::REPLACE);
      }
      effect.advance_display();
      HS_EXPECT_EQ(counts.field, times);

      const auto identity = [](const Color4 &color, const Fragment &) {
        return color;
      };
      using Sink = Pipeline<W, H, Filter::Screen::AntiAlias<W, H>>;
      const auto plot_ring = [&](const char *label, const auto &placement) {
        HS_CONTEXT(label);
        constexpr bool GROUPED =
            !std::remove_cvref_t<decltype(placement)>::RIGID;
        Sink sink;
        const uint32_t before = counts.plot;
        std::vector<float> visits;
        int changes = 0;
        float last = material.held_time();
        const auto surface =
            Render::on_surface<Render::MaterialTraversal::PLOT>(material,
                                                                identity);
        const auto shader = [&](const math::Vector &local, Fragment &f,
                                float t) {
          changes += t != last;
          last = t;
          visits.push_back(t);
          surface(local, f, t);
        };
        {
          Canvas canvas(effect);
          Plot::draw_placed_ring<W, H>(sink, canvas, placement, ring, shader);
        }
        effect.advance_display();
        const auto distinct = distinct_times(visits);
        HS_EXPECT_GT(visits.size(), distinct.size());
        HS_EXPECT_EQ(counts.plot - before, static_cast<uint32_t>(changes));
        if constexpr (GROUPED) {
          HS_EXPECT_LE(distinct.size(), size_t{times} + 1);
          HS_EXPECT_LT(counts.plot - before,
                       static_cast<uint32_t>(visits.size() / 4));
        }
      };
      plot_ring("rotation then mobius", stages.mobius_placement());
      plot_ring("rotation", stages.rigid_placement());

      std::vector<float> visits;
      float worst = 0.0f;
      const auto surface = Render::on_surface<Render::MaterialTraversal::SCAN>(
          material, identity);
      const auto stroke = [&](const math::Vector &local, Fragment &f, float t) {
        visits.push_back(t);
        surface(local, f, t);
        worst = fmaxf(
            worst, material_color_difference(
                       f.color, fresh_material_shade<P>(interval, local, t)));
      };
      {
        Canvas canvas(effect);
        Scan::rasterize<W, H>(stages.stages, canvas, SDF::Ring(ring, 0.035f),
                              TimedShaderRef(stroke));
      }
      effect.advance_display();
      const auto distinct = distinct_times(visits);
      HS_EXPECT_GT(visits.size(), distinct.size());
      HS_EXPECT_LE(counts.scan, static_cast<uint32_t>(distinct.size()));
      HS_EXPECT_LE(distinct.size(), size_t{times});
      HS_EXPECT_EQ(worst, 0.0f);
    });
  }
}

/** @brief A placed Plot ring shades every sample at the frame end with the
 *         field's material on a flat surface, and at column times on a swept
 *         one, under rigid and Mobius placements. */
inline void test_placed_ring_shades_at_surface_time() {
  constexpr int W = MATERIAL_W, H = MATERIAL_H;
  using FX = PlacedRingField<W, H>;
  using P = FX::RenderPipeline;
  using Sink = Pipeline<W, H, Filter::Screen::AntiAlias<W, H>>;
  for (const bool temporal : {true, false}) {
    HS_CONTEXT("temporal", temporal);
    with_material_interval<FX>(temporal, [&](FX &effect, const auto &interval,
                                             auto &stages) {
      const auto ring = material_probe_ring();
      const auto plot_ring = [&](const char *label, const auto &placement) {
        HS_CONTEXT(label);
        ScratchScope scope(scratch_arena_a);
        Render::MaterialPreparations counts, field_counts;
        auto material =
            Render::material<P, FX>(interval, scratch_arena_a, counts);
        auto field =
            Render::material<P, FX>(interval, scratch_arena_a, field_counts);
        field.template at<Render::MaterialTraversal::FIELD>(
            Spacetime::column_time<W>(0));
        const auto surface =
            Render::on_surface<Render::MaterialTraversal::PLOT>(
                material,
                [](const Color4 &color, const Fragment &) { return color; });
        std::vector<float> visits;
        float worst = 0.0f;
        const auto shader = [&](const math::Vector &local, Fragment &f,
                                float t) {
          visits.push_back(t);
          surface(local, f, t);
          worst = fmaxf(worst,
                        material_color_difference(f.color, field.shade(local)));
        };
        Sink sink;
        {
          Canvas canvas(effect);
          Plot::draw_placed_ring<W, H>(sink, canvas, placement, ring, shader);
        }
        effect.advance_display();
        const auto distinct = distinct_times(visits);
        HS_EXPECT_GT(visits.size(), size_t{0});
        if (temporal) {
          HS_EXPECT_GT(distinct.size(), size_t{W / 8});
        } else {
          HS_EXPECT_EQ(distinct.size(), size_t{1});
          HS_EXPECT_EQ(distinct.front(), 1.0f);
          HS_EXPECT_EQ(worst, 0.0f);
        }
      };
      plot_ring("rotation", stages.rigid_placement());
      plot_ring("rotation then mobius", stages.mobius_placement());
    });
  }
}

/** @brief The binding matches fresh preparations and prepares per time on a
 *         linear-column pipeline and on a second composed pipeline. */
inline void test_placed_material_binding() {
  using Placed = PlacedRingField<MATERIAL_W, MATERIAL_H>;
  using Worms = GridWorms<MATERIAL_W, MATERIAL_H>;
  check_bound_material_matches_fresh<Placed>();
  check_bound_material_matches_fresh<Worms>();
  check_bound_draws_prepare_per_time<Placed>();
  check_bound_draws_prepare_per_time<Worms>();
}

/** @brief Transparent, half-opaque and opaque field writes over a nonblack
 *         background, before and after a traced ring, composite as their
 *         write operations define. */
inline void test_field_write_operations() {
  constexpr int W = MATERIAL_W, H = MATERIAL_H;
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
  const auto draw_field = [&](Canvas &canvas, Render::FieldWrite write,
                              const Color4 &color, auto samples) {
    const auto prepare_time = [](int c) { return c; };
    const auto prepare = [&](int, int) { return constant(color); };
    if (write == Render::FieldWrite::REPLACE)
      Scan::Shader::draw_column_times<W, H>(canvas, prepare_time, prepare);
    else
      Scan::Shader::draw_column_times_over<W, H, decltype(samples)::value>(
          canvas, prepare_time, prepare);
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
      draw_field(canvas, Render::FieldWrite::REPLACE, Color4(field, alpha),
                 One{});
    });
    for (const Pixel &p : replaced)
      HS_EXPECT_TRUE(p == field * alpha);

    const auto over_one = render([&](Canvas &canvas) {
      draw_field(canvas, Render::FieldWrite::OVER, Color4(field, alpha), One{});
    });
    const auto over_four = render([&](Canvas &canvas) {
      draw_field(canvas, Render::FieldWrite::OVER, Color4(field, alpha),
                 Four{});
    });
    for (size_t i = 0; i < over_one.size(); ++i) {
      HS_EXPECT_TRUE(near(over_one[i], over(background, field, alpha)));
      HS_EXPECT_TRUE(near(over_four[i], over(background, field, alpha)));
    }

    const auto ring_then_field = render([&](Canvas &canvas) {
      draw_ring(canvas, 1);
      draw_field(canvas, Render::FieldWrite::OVER, Color4(field, alpha), One{});
    });
    for (size_t i = 0; i < ring_only.size(); ++i)
      HS_EXPECT_TRUE(
          near(ring_then_field[i], over(ring_only[i], field, alpha)));

    const auto field_then_ring = [&](float ring_alpha) {
      return render([&](Canvas &canvas) {
        draw_field(canvas, Render::FieldWrite::REPLACE, Color4(field, alpha),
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
    Scan::Shader::draw_column_times_over<W, H, 4>(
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

} // namespace hs_test::composed_effect_tests
