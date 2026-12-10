/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once
/** @file
 * @brief Plot draws of local geometry placed forward at column time. */

#include <utility>
#include "core/render/placement_binding.h"
#include "core/render/plot/placed.h"
#include "tests/plot_scan/column_forward.h"
#include "tests/plot_scan/column_pipeline.h"

namespace hs_test {
namespace plot_scan_tests {

/** @brief Local geometry and placements shared by the placed-draw cases. */
template <int W, int H> struct PlacedScene {
  static constexpr float MARKER = 0.04f; ///< Marked progress span.
  math::Basis basis;                     ///< Local ring basis.
  Render::Ring ring;                     ///< Local marked ring.
  math::Vector line[2];                  ///< Local open line ends.
  math::Orientation<> orientation;       ///< Moving rotation history.
  math::MobiusParams controls;           ///< Mobius controls.
  Render::OrientPlacement rotation;      ///< Rigid component.
  Render::MobiusPlacement mobius;        ///< Mobius component.
  const math::MobiusGenerator flow{
      {0.12f, 0.2f}, {0.25f, -0.1f}, {-0.1f, 0.15f}}; ///< Control path.

  /** @brief Places the ring across the column seam and prepares a moving
   *         rotation and a moving Mobius interval. */
  PlacedScene()
      : basis(math::make_basis(math::Quaternion(),
                               math::pixel_to_vector<W, H>(2.0f, 0.45f * H))),
        ring(basis, 0.35f, 1.1f),
        line{math::pixel_to_vector<W, H>(0.30f * W, 0.40f * H),
             math::pixel_to_vector<W, H>(0.42f * W, 0.62f * H)},
        orientation(math::make_rotation(math::Y_AXIS, 0.1f)),
        rotation(orientation), mobius(controls) {
    for (int i = 1; i <= 3; ++i)
      orientation.push(math::make_rotation(
          math::Vector(0.2f, 1.0f, 0.1f).normalized(), 0.1f + 0.08f * i));
    controls = math::mobius_exp(flow, 0.1f);
    mobius.advance();
    controls = math::mobius_exp(flow, 0.5f);
    mobius.advance();
  }

  /** @brief The local ring at a progress, by the Render::Ring rule.
   * @param s Progress in [0, 1].
   * @return Unit local point. */
  math::Vector ring_at(float s) const {
    const float a = ring.phase_origin + 2.0f * math::PI_F * s;
    return (basis.v * cosf(ring.polar()) +
            (basis.u * cosf(a) + basis.w * sinf(a)) * sinf(ring.polar()))
        .normalized();
  }

  /** @brief Material stride the placed ring draws with.
   * @return Plot::Ring::timed_stride() of the ring's radius. */
  int stride() const {
    return Plot::Ring::timed_stride<W>(ring.radius, ring.radius);
  }

  /** @brief The local line at an arc fraction.
   * @param s Arc fraction in [0, 1].
   * @return Unit local point. */
  math::Vector line_at(float s) const {
    return Plot::EdgeWorldsheet::lattice_point(
        Plot::EdgeWorldsheet::arc(line[0], line[1]), s);
  }

  /** @brief The ring's local vertex evaluator, for draws through world
   *         stages.
   * @param source_positions Whether shaders read local positions.
   * @return Geometry callback over the W-angle grid. */
  Plot::GeometryCallback ring_geometry(bool source_positions) const {
    Plot::GeometryCallback geometry;
    geometry.evaluate = vertex;
    geometry.source_positions = source_positions;
    return geometry;
  }

  /** @brief Marks progress near zero red and the rest green.
   * @return Time-aware shader. */
  static auto marker_shader() {
    return [](const math::Vector &, Fragment &f, float) {
      f.color = f.v0 < MARKER ? Color4(Pixel(60000, 0, 0), 1.0f)
                              : Color4(Pixel(0, 40000, 0), 1.0f);
    };
  }

  /** @brief The ring's local vertex at an index. */
  std::function<math::Vector(size_t, float)> vertex = [this](size_t i, float) {
    return Plot::ring_vertex<W>(ring.progress_basis(), ring.polar(), i);
  };
};

/** @brief Lit pixels of a placed draw against the analytic placed curve at
 *         each pixel's column time. */
struct PlacedFootprint {
  int lit = 0;                   ///< Lit pixels.
  int outside = 0;               ///< Lit pixels beyond the splat footprint.
  int marker = 0;                ///< Red pixels.
  int stray_markers = 0;         ///< Red pixels far from the marked span.
  bool arms[2] = {false, false}; ///< Lit pixels in each half-turn.
  bool seam = false;             ///< Lit pixels in the first or last column.
};

/**
 * @brief Checks every lit pixel lies within a splat footprint of the placed
 *        curve at its column's time.
 * @param pixels Frame.
 * @param at Callable `(float t)` returning the placement prepared at t.
 * @param curve Callable `(float s) -> math::Vector` over local progress.
 * @param marked Callable `(float s) -> bool` naming the red span.
 * @return Footprint counts.
 */
template <int W, int H, typename At, typename Curve, typename Marked>
PlacedFootprint placed_footprint(const std::vector<Pixel> &pixels, At &&at,
                                 Curve &&curve, Marked &&marked) {
  constexpr int SAMPLES = 4096;
  constexpr float BOX = 1.02f;
  PlacedFootprint out;
  std::vector<math::PixelCoords> projected(SAMPLES + 1);
  for (int x = 0; x < W; ++x) {
    const float t = Spacetime::flat_surface()
                        ? 1.0f
                        : Spacetime::SamplingSurface<W>::time(x);
    const auto placed = at(t);
    for (int k = 0; k <= SAMPLES; ++k)
      projected[k] = math::vector_to_pixel<W, H>(
          placed.to_display(curve(float(k) / SAMPLES)));
    for (int y = 0; y < H; ++y) {
      const Pixel &p = pixels[size_t(y) * W + x];
      if (is_black(p))
        continue;
      ++out.lit;
      out.arms[x >= W / 2] = true;
      out.seam = out.seam || x == 0 || x == W - 1;
      float nearest = 1e9f;
      int best = 0;
      for (int k = 0; k <= SAMPLES; ++k) {
        const float dx =
            math::centered_remainder(projected[k].x - float(x), float(W));
        const float box = fmaxf(fabsf(dx), fabsf(projected[k].y - float(y)));
        if (box < nearest) {
          nearest = box;
          best = k;
        }
      }
      out.outside += nearest > BOX;
      if (p.r > p.g) {
        ++out.marker;
        out.stray_markers += !marked(float(best) / SAMPLES);
      }
    }
  }
  return out;
}

/** @brief A placed marked ring lands where the placement sends it at each
 *         column's time, on both arms and across the seam, under rotation,
 *         a moving Mobius interval and both orders of the two, and on a flat
 *         surface under the committed end map. */
inline void test_placed_ring_lands_at_column_time() {
  constexpr int W = 288, H = 144;
  using AA = Filter::Screen::AntiAlias<W, H>;
  PlacedScene<W, H> scene;
  const auto marked = [](float s) {
    return s <= PlacedScene<W, H>::MARKER + 0.01f || s >= 0.99f;
  };
  const auto check = [&](const char *label, const auto &placement) {
    HS_CONTEXT(label);
    for (const bool temporal : {true, false}) {
      HS_CONTEXT("temporal", temporal);
      const ScopedTemporalSampling sampling(temporal);
      Pipeline<W, H, AA> pipeline;
      const auto pixels = column_pipeline_frame<W, H>([&](Canvas &canvas) {
        Plot::draw_placed_ring<W, H>(pipeline, canvas, placement, scene.ring,
                                     PlacedScene<W, H>::marker_shader());
      });
      const PlacedFootprint footprint = placed_footprint<W, H>(
          pixels, [&](float t) { return placement.at(t); },
          [&](float s) { return scene.ring_at(s); }, marked);
      HS_EXPECT_GT(footprint.lit, 250);
      HS_EXPECT_EQ(footprint.outside, 0);
      HS_EXPECT_GT(footprint.marker, 4);
      HS_EXPECT_EQ(footprint.stray_markers, 0);
      HS_EXPECT_TRUE(footprint.arms[0] && footprint.arms[1]);
      HS_EXPECT_TRUE(footprint.seam);
    }
  };
  check("rotation", Render::Placement(scene.rotation));
  check("mobius", Render::Placement(scene.mobius));
  check("rotation then mobius",
        Render::Placement(scene.rotation, scene.mobius));
  check("mobius then rotation",
        Render::Placement(scene.mobius, scene.rotation));
}

/** @brief A placed open line lights only the finite arc between its placed
 *         ends at each column's time, each end in its own color. */
inline void test_placed_line_keeps_distinct_ends() {
  constexpr int W = 288, H = 144;
  using AA = Filter::Screen::AntiAlias<W, H>;
  const ScopedTemporalSampling sampling(true);
  PlacedScene<W, H> scene;
  const auto placement = Render::Placement(scene.rotation, scene.mobius);
  const auto endpoints = [&](size_t, float, math::Vector &a, math::Vector &b) {
    a = scene.line[0];
    b = scene.line[1];
  };
  const auto shader = [](const math::Vector &, Fragment &f, float) {
    f.color = f.v0 < 0.05f   ? Color4(Pixel(60000, 0, 0), 1.0f)
              : f.v0 > 0.95f ? Color4(Pixel(0, 0, 60000), 1.0f)
                             : Color4(Pixel(0, 40000, 0), 1.0f);
  };
  Pipeline<W, H, AA> pipeline;
  const auto pixels = column_pipeline_frame<W, H>([&](Canvas &canvas) {
    Plot::draw_placed_edges<W, H>(pipeline, canvas, placement, 1, endpoints,
                                  shader, false, false);
  });
  const PlacedFootprint footprint = placed_footprint<W, H>(
      pixels, [&](float t) { return placement.at(t); },
      [&](float s) { return scene.line_at(s); },
      [](float s) { return s <= 0.06f; });
  HS_EXPECT_GT(footprint.lit, 40);
  HS_EXPECT_EQ(footprint.outside, 0);
  HS_EXPECT_GT(footprint.marker, 0);
  HS_EXPECT_EQ(footprint.stray_markers, 0);
  int blue = 0, stray_blue = 0;
  for (int x = 0; x < W; ++x)
    for (int y = 0; y < H; ++y) {
      const Pixel &p = pixels[size_t(y) * W + x];
      if (p.b <= p.g || p.b <= p.r)
        continue;
      ++blue;
      const auto end = math::vector_to_pixel<W, H>(
          placement.at(Spacetime::SamplingSurface<W>::time(x))
              .to_display(scene.line[1]));
      const float dx = math::centered_remainder(end.x - float(x), float(W));
      stray_blue += fmaxf(fabsf(dx), fabsf(end.y - float(y))) > 6.0f;
    }
  HS_EXPECT_GT(blue, 0);
  HS_EXPECT_EQ(stray_blue, 0);
}

/** @brief A placed ring under a Mobius placement matches the same ring drawn
 *         through World::Mobius over the same component, pixel for pixel; a
 *         rigid placement matches World::Orient within blend rounding. */
inline void test_placed_ring_matches_world_stage_route() {
  constexpr int W = 288, H = 144;
  using AA = Filter::Screen::AntiAlias<W, H>;
  const ScopedTemporalSampling sampling(true);
  ScratchScope storage(persistent_arena);
  PlacedScene<W, H> scene;
  const auto shader = PlacedScene<W, H>::marker_shader();
  {
    HS_CONTEXT("mobius");
    Pipeline<W, H, AA> plain;
    Pipeline<W, H, Filter::World::Mobius, AA> staged{
        Filter::World::Mobius(scene.mobius), AA()};
    const auto placed = column_pipeline_frame<W, H>([&](Canvas &canvas) {
      Plot::draw_placed_ring<W, H>(plain, canvas,
                                   Render::Placement(scene.mobius), scene.ring,
                                   shader, false);
    });
    const auto reference = column_pipeline_frame<W, H>([&](Canvas &canvas) {
      Plot::draw_ring_columns<W, H>(staged, canvas, scene.ring_geometry(false),
                                    shader, nullptr, 0.0f, scene.stride());
    });
    HS_EXPECT_GT(count_lit(placed), size_t{250});
    HS_EXPECT_EQ(compare_buffers(reference, placed).different_channels,
                 size_t{0});
  }
  {
    HS_CONTEXT("rotation");
    Pipeline<W, H, AA> plain;
    Pipeline<W, H, Filter::World::Orient, AA> staged{
        Filter::World::Orient(scene.orientation), AA()};
    staged.init_storage(persistent_arena);
    const auto placed = column_pipeline_frame<W, H>([&](Canvas &canvas) {
      Plot::draw_placed_ring<W, H>(plain, canvas,
                                   Render::Placement(scene.rotation),
                                   scene.ring, shader, false);
    });
    const auto reference = column_pipeline_frame<W, H>([&](Canvas &canvas) {
      Plot::draw_ring_columns<W, H>(staged, canvas, scene.ring_geometry(false),
                                    shader, nullptr, 0.0f, scene.stride());
    });
    HS_EXPECT_GT(count_lit(placed), size_t{250});
    const auto diff = compare_buffers(reference, placed);
    HS_EXPECT_EQ(diff.coverage_mismatches, size_t{0});
    HS_EXPECT_LE(diff.max_absolute_error, 64u);
  }
}

/** @brief Forward edges through a pipeline led by rotation then Mobius match
 *         the same edges under the explicit placement, pixel for pixel. */
inline void test_forward_edges_hoist_leading_placement() {
  constexpr int W = 288, H = 144;
  using AA = Filter::Screen::AntiAlias<W, H>;
  using Staged =
      Pipeline<W, H, Filter::World::Orient, Filter::World::Mobius, AA>;
  static_assert(Plot::HOISTS_PLACEMENT<Staged>);
  static_assert(
      !Plot::HOISTS_PLACEMENT<Pipeline<W, H, Filter::World::Orient, AA>>);
  static_assert(
      !Plot::HOISTS_PLACEMENT<
          Pipeline<W, H, Filter::World::Hole, Filter::World::Mobius, AA>>);
  const ScopedTemporalSampling sampling(true);
  PlacedScene<W, H> scene;
  const auto endpoints = [&](size_t, float, math::Vector &a, math::Vector &b) {
    a = scene.line[0];
    b = scene.line[1];
  };
  const auto shader = [](const math::Vector &, Fragment &f, float) {
    f.color = Color4(Pixel(0, 40000, 0), 1.0f);
  };
  Pipeline<W, H, AA> plain;
  Staged staged{Filter::World::Orient(scene.orientation),
                Filter::World::Mobius(scene.mobius), AA()};
  const auto placed = column_pipeline_frame<W, H>([&](Canvas &canvas) {
    Plot::draw_placed_edges<W, H>(
        plain, canvas, Render::Placement(scene.rotation, scene.mobius), 1,
        endpoints, shader, false, false);
  });
  const auto hoisted = column_pipeline_frame<W, H>([&](Canvas &canvas) {
    Plot::draw_forward_edges<W, H>(staged, canvas, 1, endpoints, shader,
                                   nullptr, false, false);
  });
  HS_EXPECT_GT(count_lit(hoisted), size_t{40});
  HS_EXPECT_EQ(compare_buffers(placed, hoisted).different_channels, size_t{0});
}

/** @brief Every branch of a placed ring, a small ring's point route among
 *         them, hands shaders local positions on the unplaced ring when
 *         source positions are requested, and placed ones otherwise. */
inline void test_placed_ring_shades_local_positions() {
  constexpr int W = 288, H = 144;
  using AA = Filter::Screen::AntiAlias<W, H>;
  const ScopedTemporalSampling sampling(true);
  ScratchScope storage(persistent_arena);
  PlacedScene<W, H> scene;
  const auto draw = [&](auto &pipeline, const auto &placement, bool local) {
    int shaded = 0, off_ring = 0;
    const float height = cosf(scene.ring.polar());
    const auto shader = [&](const math::Vector &p, Fragment &f, float) {
      ++shaded;
      off_ring += fabsf(math::dot(p, scene.basis.v) - height) > 2e-4f;
      f.color = Color4(Pixel(40000, 40000, 40000), 1.0f);
    };
    column_pipeline_frame<W, H>([&](Canvas &canvas) {
      Plot::draw_placed_ring_columns<W, H>(
          pipeline, canvas, placement, scene.ring_geometry(local), shader, 2);
    });
    HS_EXPECT_GT(shaded, 100);
    return off_ring;
  };
  const auto check = [&](const char *label, auto &pipeline,
                         const auto &placement) {
    HS_CONTEXT(label);
    HS_EXPECT_EQ(draw(pipeline, placement, true), 0);
    HS_EXPECT_GT(draw(pipeline, placement, false), 100);
  };
  const auto rigid = Render::Placement(scene.rotation);
  Pipeline<W, H, AA> plain;
  check("rigid, no world stage", plain, rigid);
  math::Orientation<> tilt(
      math::make_rotation(math::Vector(1.0f, 0.2f, 0.0f).normalized(), 0.3f));
  Pipeline<W, H, Filter::World::Orient, AA> oriented{
      Filter::World::Orient(tilt), AA()};
  oriented.init_storage(persistent_arena);
  check("rigid, pose world stage", oriented, rigid);
  Pipeline<W, H, Filter::World::Hole, AA> holed{
      Filter::World::Hole(-scene.basis.v, 0.01f), AA()};
  check("rigid, forward world stage", holed, rigid);
  check("mobius", plain, Render::Placement(scene.rotation, scene.mobius));
  scene.ring = Render::Ring(scene.basis, 0.02f, 1.1f);
  check("rigid, point route", plain, rigid);
}

/** @brief A clipped placed draw lights only its render band and the seam
 *         column beside it, and matches the unclipped draw inside it. */
inline void test_placed_ring_respects_clip_band() {
  constexpr int W = 288, H = 144;
  using AA = Filter::Screen::AntiAlias<W, H>;
  const ScopedTemporalSampling sampling(true);
  PlacedScene<W, H> scene;
  const auto placement = Render::Placement(scene.mobius, scene.rotation);
  const auto shader = PlacedScene<W, H>::marker_shader();
  Pipeline<W, H, AA> pipeline;
  const auto draw = [&](Canvas &canvas) {
    Plot::draw_placed_ring<W, H>(pipeline, canvas, placement, scene.ring,
                                 shader);
  };
  const auto full = column_pipeline_frame<W, H>(draw);
  const auto lit = forward_lit_columns<W, H>(full);
  for (const auto &band : {std::pair{0, W / 3}, std::pair{W / 3, W}}) {
    HS_CONTEXT("band", band.first);
    const auto clipped = column_pipeline_frame<W, H>(draw, band);
    int inside = 0;
    for (int x = 0; x < W; ++x) {
      const bool in_band = x >= band.first && x < band.second;
      for (int y = 0; y < H; ++y) {
        const Pixel &got = clipped[size_t(y) * W + x];
        if (!in_band) {
          const int gap = std::min(math::fast_wrap(band.first - x, W),
                                   math::fast_wrap(x - band.second + 1, W));
          if (gap > 1)
            HS_EXPECT_TRUE(is_black(got));
          continue;
        }
        if (x < band.first + 2 || x >= band.second - 2)
          continue;
        const Pixel &want = full[size_t(y) * W + x];
        inside += !is_black(want);
        HS_EXPECT_EQ(got.r, want.r);
        HS_EXPECT_EQ(got.g, want.g);
      }
    }
    HS_EXPECT_GT(inside, 0);
  }
  HS_EXPECT_TRUE(lit[0] || lit[W - 1]);
}

/** @brief A placement taken from a pipeline's leading stages and drawn into
 *         the rest reproduces the pipeline's own draw with a mask between
 *         its transforms, and moving the mask ahead of them changes it. */
inline void test_placed_ring_preserves_mask_order() {
  constexpr int W = 288, H = 144;
  using AA = Filter::Screen::AntiAlias<W, H>;
  using Orient = Filter::World::Orient;
  using Hole = Filter::World::Hole;
  using Mobius = Filter::World::Mobius;
  const ScopedTemporalSampling sampling(true);
  ScratchScope storage(persistent_arena);
  PlacedScene<W, H> scene;
  const auto shader = PlacedScene<W, H>::marker_shader();
  const math::Vector hole_center =
      math::rotate(scene.ring_at(0.25f), scene.orientation.sample(0.5f));
  Pipeline<W, H, Orient, Hole, Mobius, AA> masked{Orient(scene.orientation),
                                                  Hole(hole_center, 0.5f),
                                                  Mobius(scene.mobius), AA()};
  masked.init_storage(persistent_arena);
  Pipeline<W, H, Hole, Orient, Mobius, AA> moved{Hole(hole_center, 0.5f),
                                                 Orient(scene.orientation),
                                                 Mobius(scene.mobius), AA()};
  moved.init_storage(persistent_arena);
  static_assert(Render::leading_placement_count<decltype(masked)> == 1);
  const auto ring = [&](auto &pipeline, Canvas &canvas) {
    Plot::draw_ring_columns<W, H>(pipeline, canvas, scene.ring_geometry(false),
                                  shader, nullptr, 0.0f, scene.stride());
  };
  const auto direct = column_pipeline_frame<W, H>(
      [&](Canvas &canvas) { ring(masked, canvas); });
  const auto placed = column_pipeline_frame<W, H>([&](Canvas &canvas) {
    Plot::draw_placed_ring<W, H>(Render::placement_suffix(masked), canvas,
                                 Render::leading_placement(masked), scene.ring,
                                 shader, false);
  });
  const auto reordered =
      column_pipeline_frame<W, H>([&](Canvas &canvas) { ring(moved, canvas); });
  const auto unmasked = column_pipeline_frame<W, H>([&](Canvas &canvas) {
    Pipeline<W, H, AA> plain;
    Plot::draw_placed_ring<W, H>(
        plain, canvas, Render::Placement(scene.rotation, scene.mobius),
        scene.ring, shader);
  });
  HS_EXPECT_GT(count_lit(placed), size_t{200});
  const auto diff = compare_buffers(direct, placed);
  HS_EXPECT_LE(diff.coverage_mismatches, size_t{4});
  HS_EXPECT_LE(diff.max_absolute_error, 64u);
  HS_EXPECT_LT(double(frame_energy(placed)),
               0.9 * double(frame_energy(unmasked)));
  HS_EXPECT_GT(compare_buffers(direct, reordered).different_pixels, size_t{50});
}

/** @brief Closed polyline endpoints fixed over the frame, counting reads. */
struct CountedStaticPolyline {
  static constexpr bool STATIC = true; ///< Endpoints ignore frame time.
  const math::Vector *vertices;        ///< Vertices in edge order.
  size_t count;                        ///< Vertex count.
  int *reads;                          ///< Incremented per endpoint read.

  /** @brief Writes an edge's endpoints and counts the read.
   * @param edge Edge index; the last edge closes onto vertex 0.
   * @param a,b Receive the endpoints. */
  void operator()(size_t edge, float, math::Vector &a, math::Vector &b) const {
    ++*reads;
    a = vertices[edge];
    b = vertices[(edge + 1) % count];
  }
};

/** @brief Static endpoints are read once per edge per draw and plot the
 *         same pixels and shader inputs, in the same order, as a per-time
 *         evaluator of the same edges under a moving Mobius placement. */
inline void test_placed_static_edges_read_once_per_edge() {
  constexpr int W = 288, H = 144;
  using AA = Filter::Screen::AntiAlias<W, H>;
  const ScopedTemporalSampling sampling(true);
  PlacedScene<W, H> scene;
  const auto placement = Render::Placement(scene.rotation, scene.mobius);
  const size_t count = W / scene.stride();
  std::vector<math::Vector> vertices(count);
  for (size_t i = 0; i < count; ++i)
    vertices[i] = scene.vertex(i * scene.stride(), 1.0f);
  struct Sample {
    math::Vector pos;
    float t, v0;
  };
  const auto draw = [&](const auto &endpoints, std::vector<Sample> &samples) {
    Pipeline<W, H, AA> pipeline;
    return column_pipeline_frame<W, H>([&](Canvas &canvas) {
      Plot::draw_placed_edges<W, H>(
          pipeline, canvas, placement, count, endpoints,
          [&](const math::Vector &p, Fragment &f, float t) {
            samples.push_back({p, t, f.v0});
            f.color = f.v0 < 0.1f ? Color4(Pixel(60000, 0, 0), 1.0f)
                                  : Color4(Pixel(0, 40000, 0), 1.0f);
          },
          true, true);
    });
  };
  int static_reads = 0, dynamic_reads = 0;
  std::vector<Sample> static_samples, dynamic_samples;
  const auto fixed =
      draw(CountedStaticPolyline{vertices.data(), count, &static_reads},
           static_samples);
  const auto evaluated = draw(
      [&](size_t edge, float, math::Vector &a, math::Vector &b) {
        ++dynamic_reads;
        a = vertices[edge];
        b = vertices[(edge + 1) % count];
      },
      dynamic_samples);
  HS_EXPECT_GT(count_lit(fixed), size_t{250});
  HS_EXPECT_EQ(compare_buffers(evaluated, fixed).different_channels, size_t{0});
  HS_EXPECT_EQ(static_reads, static_cast<int>(count));
  HS_EXPECT_GT(dynamic_reads, 10 * static_reads);
  HS_EXPECT_SIZE_OR_RETURN(static_samples, dynamic_samples.size());
  for (size_t i = 0; i < static_samples.size(); ++i) {
    const Sample &a = static_samples[i], &b = dynamic_samples[i];
    HS_EXPECT_TRUE(a.pos.x == b.pos.x && a.pos.y == b.pos.y &&
                   a.pos.z == b.pos.z && a.t == b.t && a.v0 == b.v0);
  }
}

} // namespace plot_scan_tests
} // namespace hs_test
