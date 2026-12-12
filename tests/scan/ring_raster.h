/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file
 * @brief Ring raster test cases and fixtures. */

#include "tests/scan/context.h"
#include <numbers>

namespace hs_test::scan_tests {

/** @brief Coalesced spans cover the union of independently painted columns. */
inline void test_coalesced_spans_preserve_exclusive_end_point() {
  constexpr int W = 16;
  const auto footprint = [](const auto &spans) {
    StaticCircularBuffer<SDF::Interval, 8> columns;
    Scan::coalesce_spans<W>(spans, columns);
    std::array<int, W> visits{};
    for (const auto &run : columns)
      for (int x = static_cast<int>(run.start); x < static_cast<int>(run.end);
           ++x)
        ++visits[x];
    return visits;
  };
  StaticCircularBuffer<SDF::Interval, 4> spans;
  spans.push_back({0.0f, 1.0f});
  spans.push_back({1.0f, 1.0f});
  spans.push_back({2.5f, 3.25f});
  spans.push_back({3.1f, 3.9f});
  const auto combined = footprint(spans);
  std::array<int, W> expected{};
  for (const auto &span : spans) {
    StaticCircularBuffer<SDF::Interval, 1> single;
    single.push_back(span);
    const auto individual = footprint(single);
    for (int x = 0; x < W; ++x)
      expected[x] |= individual[x];
  }
  HS_EXPECT_TRUE(combined == expected);
  HS_EXPECT_EQ(combined[1], 1);
}

// ============================================================================
// Scan::Ring::draw — SDF rasterize() path through a Pipeline sink
// ============================================================================

/**
 * @brief Verifies the SDF rasterize() path plots a complete hollow ring.
 * @details Every pixel inside the stroke core is lit and every lit pixel lies
 * within the stroke plus its AA fringe.
 */
inline void test_ring_rasterize_produces_bounded_output() {
  constexpr int W = 64, H = 48;
  constexpr float RADIUS = 0.5f, THICKNESS = 0.4f;
  hs_test::StubEffect fx(W, H);
  Pipeline<W, H> pipe; // bare 2D sink (no filters)

  {
    Canvas c(fx);
    math::Basis basis = math::make_basis(math::Quaternion(), math::Y_AXIS);
    Scan::Ring::draw<W, H, false>(
        pipe, c, Render::Ring(basis, RADIUS), THICKNESS,
        [](const math::Vector &, Fragment &f) {
          f.color = Color4(Pixel(60000, 60000, 60000), 1.0f);
        });
  }
  fx.advance_display();

  const float TARGET = RADIUS * (math::PI_F / 2.0f); // ring-centre polar angle
  const float row = math::RADIANS_PER_ROW<H>;
  // Two rows of quantization either side of the nominal stroke: inside the
  // inner bound the ring is solid, outside the outer one it is clear.
  const float core = THICKNESS - 2.0f * row;
  const float band = THICKNESS + 2.0f * row;
  size_t plotted = 0, solid = 0;
  float widest_lit = 0.0f, nearest_dark = math::PI_F;
  for (int y = 0; y < H; ++y)
    for (int x = 0; x < W; ++x) {
      HS_CONTEXT("px", x, y);
      const math::Vector v = math::pixel_to_vector<W, H>(x, y);
      const float offset = fabsf(acosf(hs::clamp(v.y, -1.0f, 1.0f)) - TARGET);
      const bool lit = !is_black(fx.get_pixel(x, y));
      if (lit) {
        ++plotted;
        widest_lit = std::max(widest_lit, offset);
        HS_EXPECT_LE(offset, band);
      } else {
        nearest_dark = std::min(nearest_dark, offset);
      }
      if (offset <= core) {
        ++solid;
        HS_EXPECT_TRUE(lit);
      }
    }
  std::printf("  [ring mask] lit %zu/%d, core %zu, widest lit %.4f, nearest "
              "dark %.4f of half-width %.4f\n",
              plotted, W * H, solid, (double)widest_lit, (double)nearest_dark,
              (double)THICKNESS);
  HS_EXPECT_GT(solid, (size_t)0);
  HS_EXPECT_LT(plotted, (size_t)(W * H));
}

/**
 * @brief Scan progress follows the supplied-basis rule, phase origin
 *        included, below, at and above radius 1, and shaded pixels stay
 *        within the half-width; collapsed rings shade around their axis point.
 */
inline void test_ring_progress_follows_supplied_basis() {
  constexpr int W = 96, H = 64;
  constexpr float THICKNESS = 0.15f;
  constexpr double PROGRESS_TOL_RAD = 0.005;
  const math::Basis basis = math::make_basis(
      math::make_rotation(math::Vector(0.3f, -0.5f, 0.8f).normalized(), 0.9f),
      math::Vector(0.3f, 0.8f, -0.5f).normalized());
  for (float radius : {0.0f, 0.45f, 1.0f, 1.4f, 2.0f})
    for (float origin : {0.0f, 2.3f, -1.1f}) {
      HS_CONTEXT("radius / origin (x100)", int(radius * 100),
                 int(origin * 100));
      const bool collapsed = radius == 0.0f || radius == 2.0f;
      const double theta = radius * (std::numbers::pi / 2.0);
      size_t lit = 0, seam = 0;
      double worst_progress = 0.0;
      hs_test::StubEffect fx(W, H);
      Pipeline<W, H> pipe;
      {
        Canvas c(fx);
        Scan::Ring::draw<W, H>(
            pipe, c, Render::Ring(basis, radius, origin), THICKNESS,
            [&](const math::Vector &p, Fragment &f) {
              const double polar = std::acos(
                  std::clamp(double(p.x) * basis.v.x + double(p.y) * basis.v.y +
                                 double(p.z) * basis.v.z,
                             -1.0, 1.0));
              HS_EXPECT_LT(std::fabs(polar - theta), THICKNESS + 2e-3);
              if (!collapsed) {
                const double expected =
                    ring_reference_progress(basis, origin, p);
                HS_EXPECT_GE(f.v0, 0.0f);
                HS_EXPECT_LT(f.v0, 1.0f);
                worst_progress = std::max(
                    worst_progress, std::fabs(progress_gap(f.v0, expected)) *
                                        2.0 * std::numbers::pi);
                if (std::fabs(progress_gap(expected, 0.0)) < 0.02)
                  ++seam;
              }
              ++lit;
              f.color = Color4(Pixel(60000, 60000, 60000), f.v2);
            });
      }
      HS_EXPECT_GT(lit, (size_t)0);
      if (!collapsed) {
        HS_EXPECT_GT(seam, (size_t)0);
        HS_EXPECT_LE(worst_progress, PROGRESS_TOL_RAD);
      }
    }
}

/**
 * @brief Verifies the rasterized ring lights the analytically predicted row.
 * @details A ring of normalized radius r is centered on the basis axis at polar
 * angle target = r*(PI/2), lighting a single latitude band whose center row is
 * phi_to_y(target). Rows well away from the band stay dark.
 */
inline void test_ring_rasterize_lights_expected_row() {
  constexpr int W = 96, H = 48;

  auto centroid_and_band = [](float radius) {
    hs_test::StubEffect fx(W, H);
    Pipeline<W, H> pipe;
    {
      Canvas c(fx);
      math::Basis basis = math::make_basis(
          math::Quaternion(), math::Y_AXIS); // axis = north pole (+Y)
      Scan::Ring::draw<W, H, false>(
          pipe, c, Render::Ring(basis, radius), /*thickness=*/0.05f,
          [](const math::Vector &, Fragment &f) {
            f.color = Color4(Pixel(60000, 60000, 60000), 1.0f);
          });
    }
    fx.advance_display();

    int lit[H] = {0};
    long total = 0, weighted = 0;
    for (int y = 0; y < H; ++y)
      for (int x = 0; x < W; ++x)
        if (!is_black(fx.get_pixel(x, y))) {
          lit[y]++;
          total++;
          weighted += y;
        }
    /** @brief Per-radius result: lit-pixel centroid row, total lit count, and per-row lit counts. */
    struct R {
      float centroid;
      int total;
      int lit[H];
    };
    R r;
    r.centroid = total ? static_cast<float>(weighted) / total : -1.0f;
    r.total = static_cast<int>(total);
    for (int y = 0; y < H; ++y)
      r.lit[y] = lit[y];
    return r;
  };

  for (float radius : {0.5f, 1.0f}) {
    float target = radius * (math::PI_F / 2.0f);
    float expected_y = math::phi_to_y<H>(target);
    auto r = centroid_and_band(radius);

    // The band lights more than W/2 pixels.
    HS_EXPECT_GT(r.total, W / 2);
    // Lit-pixel centroid lands on the analytically predicted row.
    HS_EXPECT_NEAR(r.centroid, expected_y, 1.0f);
    // Rows far from the band (> 4 px away) are dark.
    int ey = static_cast<int>(expected_y + 0.5f);
    for (int y = 0; y < H; ++y)
      if (std::abs(y - ey) > 4)
        HS_EXPECT_EQ(r.lit[y], 0);
  }
}

/**
 * @brief Verifies a degenerate clip band makes rasterize plot nothing.
 */
inline void test_ring_rasterize_empty_clip_draws_nothing() {
  constexpr int W = 64, H = 48;
  hs_test::StubEffect fx(W, H);
  Pipeline<W, H> pipe;

  const int row = static_cast<int>(math::phi_to_y<H>(math::PI_F * .25f) + .5f);
  fx.set_margin(0);

  size_t shader_calls = 0;
  const auto draw = [&](int rows) {
    fx.set_clip(row, row + rows, 0, W);
    Canvas c(fx);
    math::Basis basis = math::make_basis(math::Quaternion(), math::Y_AXIS);
    Scan::Ring::draw<W, H, false>(pipe, c, Render::Ring(basis, 0.5f), 0.4f,
                                  [&](const math::Vector &, Fragment &f) {
                                    ++shader_calls;
                                    f.color = Color4(Pixel(60000, 60000, 60000),
                                                     1.0f);
                                  });
  };
  draw(0);
  HS_EXPECT_EQ(shader_calls, size_t{0});
  fx.advance_display();

  const size_t plotted = count_lit_region<W, H>(fx);
  HS_EXPECT_EQ(plotted, (size_t)0);
  draw(1);
  HS_EXPECT_GT(shader_calls, size_t{0});
}

/**
 * @brief Verifies flat-ring rasterization matches zero knots within one code.
 */
inline void test_distorted_ring_flat_matches_zero_knot_raster() {
  constexpr int W = 96, H = 64, LUT_N = 16;
  float knots[LUT_N + 1] = {};
  math::Basis basis = math::make_basis(
      math::Quaternion(), math::Vector(0.3f, 0.8f, -0.5f).normalized());

  auto check = [&](bool partial_clip) {
    auto shader = [](const math::Vector &, Fragment &f) {
      f.color = Color4(Pixel(51000, 27000, 9000), 0.8f * f.v2);
    };
    auto setup = [partial_clip](StubEffect &fx) {
      if (partial_clip)
        apply_partial_clip(fx);
    };
    const auto expected =
        render_stub_frame<W, H>(setup, [&](auto &pipeline, Canvas &canvas) {
          Scan::DistortedRing::draw<W, H>(pipeline, canvas,
                                          Render::Ring(basis, 1.7f), 0.12f,
                                          knots, LUT_N, shader);
        });
    const auto actual =
        render_stub_frame<W, H>(setup, [&](auto &pipeline, Canvas &canvas) {
          Scan::DistortedRing::draw_flat<W, H, false>(
              pipeline, canvas, Render::Ring(basis, 1.7f), 0.12f, shader);
        });
    HS_EXPECT_GT(expect_frames_within("flat ring", actual, expected, 1), 0);
  };

  check(false);
  check(true);
}

// AA-dust ceiling of the fused ring-group scan under -ffast-math: a handful of
// stroke-edge pixels at 1/128 of full scale.
constexpr int GROUP_MAX_CHANNEL_DELTA = 512;
constexpr int GROUP_MAX_DIFF_PIXELS = 16;

/** @brief Ring colors for fused and sequential fixtures. */
inline const Color4 RING_GROUP_COLORS[] = {
    Color4(Pixel(60000, 10000, 5000), 0.9f),
    Color4(Pixel(5000, 60000, 10000), 0.6f),
    Color4(Pixel(10000, 5000, 60000), 0.4f),
    Color4(Pixel(30000, 30000, 30000), 0.7f)};

/**
 * @brief Builds a set of rings with successively rotated normals.
 * @tparam N Ring count.
 * @param shapes Destination rings.
 * @param normal Starting ring normal.
 * @param spin Rotation in radians per ring.
 * @param thickness Per-ring thickness.
 */
template <size_t N>
inline void fill_spun_ring_group(SDF::Ring (&shapes)[N],
                                 const math::Vector &normal, float spin,
                                 const float (&thickness)[N]) {
  const auto axis = math::Vector(0.2f, 0.5f, 0.8f).normalized();
  for (size_t i = 0; i < N; ++i) {
    const auto rotation = math::make_rotation(axis, spin * i);
    shapes[i] = SDF::Ring(
        Render::Ring(math::make_basis(rotation, normal), 1.0f), thickness[i]);
  }
}

/**
 * @brief Compares fused and sequential ring rendering, bit-identical under IEEE.
 * @details Under -ffast-math, per-loop reassociation differences are bounded by
 *          GROUP_MAX_* tolerances.
 */
inline void test_ring_group_matches_sequential() {
  constexpr int W = 96, H = 64;
  constexpr int N = std::size(RING_GROUP_COLORS);
  const ScopedPoleLod lod(0.0f);

  auto run_case = [&](const math::Vector &normal, bool partial_clip,
                      float spin = 0.02f, bool reaches_pole = false) {
    const float ths[N] = {reaches_pole ? 1.6f : 0.08f, 0.04f, 0.04f, 0.08f};
    SDF::Ring shapes[N];
    fill_spun_ring_group(shapes, normal, spin, ths);
    if (spin < 0.01f)
      HS_EXPECT_LT(shapes[N / 2].r_val, SDF::MIN_HORIZONTAL_PROJ);
    if (reaches_pole)
      HS_EXPECT_EQ(shapes[0].get_vertical_bounds<H>().y_min, 0);

    auto setup = [partial_clip](StubEffect &fx) {
      if (partial_clip)
        apply_partial_clip(fx);
    };
    const auto expected =
        render_stub_frame<W, H>(setup, [&](auto &pipeline, Canvas &canvas) {
          for (int s = 0; s < N; ++s) {
            auto shader = [&](const math::Vector &, Fragment &f) {
              f.color = RING_GROUP_COLORS[s];
            };
            Scan::rasterize<W, H, false>(pipeline, canvas, shapes[s], shader);
          }
        });
    const auto actual =
        render_stub_frame<W, H>(setup, [&](auto &pipeline, Canvas &canvas) {
          Scan::RingGroup::draw<W, H>(
              pipeline, canvas, shapes, N,
              [&](int s, const math::Vector &, Fragment &f) {
                f.color = RING_GROUP_COLORS[s];
              });
        });

    const FrameErrorStats stats = compare_buffers(expected, actual);
    std::printf("  [ring-group] diff_px=%zu worst_delta=%u\n",
                stats.different_pixels, stats.max_absolute_error);
    HS_CONTEXT("first differing pixel", stats.first_different_pixel);
    HS_EXPECT_LE(stats.max_absolute_error,
                 static_cast<uint32_t>(GROUP_MAX_CHANNEL_DELTA));
    HS_EXPECT_LE(stats.different_pixels,
                 static_cast<size_t>(GROUP_MAX_DIFF_PIXELS));
    HS_EXPECT_GT(stats.lit_reference_pixels, size_t{200});
#if !defined(HS_TEST_FAST_MATH)
    HS_EXPECT_TRUE(stats.exact());
#endif
  };

  run_case(math::Vector(0.3f, 0.8f, -0.5f).normalized(), false);
  run_case(math::Vector(0.3f, 0.8f, -0.5f).normalized(), true);
  const math::Vector pole_axis = math::Vector(0.005f, 1.0f, 0.0f).normalized();
  run_case(pole_axis, false, 0.002f);
  run_case(pole_axis, false, 0.002f, true);
}

/** @brief Distorted ring candidates stop at the polar bins. */
inline void test_distorted_ring_candidates_outside_poles() {
  constexpr int W = 32, H = 16, KNOTS = 8;
  const math::Basis basis = math::make_basis(math::Quaternion(), math::Y_AXIS);
  const int8_t SLOTS[] = {0};
  for (const float offset : {-4.0f, 4.0f}) {
    float knots[KNOTS + 1];
    std::fill_n(knots, KNOTS + 1, offset);
    const SDF::DistortedRing shapes[] = {SDF::DistortedRing(
        Render::Ring(basis, 1.0f), 0.01f, knots, KNOTS, nullptr)};
    Scan::DistortedRingStack::CandidateTable<W, H> table;
    for (auto &cell : table.cells)
      cell = {17, 23};
    Scan::DistortedRingStack::build_candidate_table<W, H>(1, shapes, SLOTS,
                                                          table);
    for (const auto &cell : table.cells)
      HS_EXPECT_GT(cell.lo, cell.hi);
  }
  float knots[KNOTS + 1]{};
  const SDF::DistortedRing shapes[] = {SDF::DistortedRing(
      Render::Ring(basis, 1.99f), 0.03f, knots, KNOTS, nullptr)};
  Scan::DistortedRingStack::CandidateTable<W, H> table;
  Scan::DistortedRingStack::build_candidate_table<W, H>(1, shapes, SLOTS,
                                                        table);
  for (int c = 0; c < table.CHUNKS; ++c) {
    const auto &cell = table.cells[(H - 1) * table.CHUNKS + c];
    HS_EXPECT_EQ(cell.lo, 0);
    HS_EXPECT_EQ(cell.hi, 0);
  }
}

/**
 * @brief Verifies DistortedRingStack::draw matches rasterizing the stack's
 *        rings one by one.
 * @details The per-ring path uses suppress_pole_fill. Scoped to
 * Render::pole_lod_aggressiveness 0. Lit pixels match exactly; under
 * -ffast-math each composited blend may move a channel by one 16-bit step.
 */
inline void test_distorted_ring_stack_matches_sequential() {
  constexpr int W = 96, H = 64;
  constexpr int N_RINGS = 5, LUT_N = 32;
  const ScopedPoleLod lod(0.0f);

  const Color4 colors[N_RINGS] = {Color4(Pixel(60000, 0, 5000), 0.9f),
                                  Color4(Pixel(5000, 0, 10000), 0.6f),
                                  Color4(Pixel(10000, 0, 60000), 0.4f),
                                  Color4(Pixel(30000, 0, 30000), 0.7f),
                                  Color4(Pixel(45000, 0, 20000), 1.0f)};

  auto run_case = [&](const math::Vector &normal, bool partial_clip, int culled,
                      float spin = 0.3f) {
    const float THS[N_RINGS] = {0.07f, 0.05f, 0.09f, 0.05f, 0.07f};
    math::Basis basis = math::make_basis(
        math::make_rotation(math::Vector(0.2f, 0.5f, 0.8f).normalized(), spin),
        normal);

    float knots[N_RINGS][LUT_N + 1];
    build_ring_knots<N_RINGS, LUT_N>(knots);
    // Ring i's centerline colatitude must be PI * (i + 1) / (N_RINGS + 1);
    // target_angle is radius * PI/2.
    auto ring_radius = [](int i) { return 2.0f * (i + 1) / (N_RINGS + 1); };

    DistortedRingArray<N_RINGS> rings;
    auto *shapes = rings.data();
    int8_t slot_by_ring[N_RINGS];
    Color4 slot_color[N_RINGS];
    int n_slots = 0;
    for (int i = 0; i < N_RINGS; ++i) {
      if (i == culled) {
        slot_by_ring[i] = -1;
        continue;
      }
      rings.emplace(n_slots, Render::Ring(basis, ring_radius(i)), THS[i],
                    knots[i], LUT_N, nullptr);
      slot_color[n_slots] = colors[i];
      slot_by_ring[i] = static_cast<int8_t>(n_slots);
      ++n_slots;
    }
    if (spin == 0.0f)
      HS_EXPECT_LT(shapes[N_RINGS / 2].r_val, SDF::MIN_HORIZONTAL_PROJ);

    auto shade = [&](int s, Fragment &f) {
      const uint16_t g = static_cast<uint16_t>(math::wrap_t(f.v0) * 60000.0f);
      f.color = Color4(Pixel(slot_color[s].color.r, g, slot_color[s].color.b),
                       slot_color[s].alpha * f.v2);
    };

    auto setup = [partial_clip](StubEffect &fx) {
      if (partial_clip)
        apply_partial_clip(fx);
    };
    const auto expected = render_stub_frame<W, H>(setup, [&](auto &pipeline,
                                                             Canvas &canvas) {
      for (int i = 0; i < N_RINGS; ++i) {
        const int s = slot_by_ring[i];
        if (s < 0)
          continue;
        auto shader = [&](const math::Vector &, Fragment &f) { shade(s, f); };
        Scan::DistortedRing::draw<W, H>(
            pipeline, canvas, Render::Ring(basis, ring_radius(i)), THS[i],
            knots[i], LUT_N, shader, {.suppress_pole_fill = true});
      }
    });
    const auto actual =
        render_stub_frame<W, H>(setup, [&](auto &pipeline, Canvas &canvas) {
          Scan::DistortedRingStack::CandidateTable<W, H> table;
          Scan::DistortedRingStack::draw<W, H>(
              pipeline, canvas, N_RINGS, shapes, slot_by_ring, n_slots, table,
              [&](int s, const math::Vector &, Fragment &f) { shade(s, f); });
        });

#if defined(HS_TEST_FAST_MATH)
    constexpr int CHANNEL_TOL = N_RINGS; // one 16-bit step per composited blend
#else
    constexpr int CHANNEL_TOL = 0;
#endif
    const FrameErrorStats stats = compare_buffers(expected, actual);
    HS_CONTEXT("first differing pixel", stats.first_different_pixel);
    HS_EXPECT_EQ(stats.coverage_mismatches, size_t{0});
    HS_EXPECT_LE(stats.max_absolute_error, static_cast<uint32_t>(CHANNEL_TOL));
    HS_EXPECT_GT(stats.lit_reference_pixels, size_t{200});
  };

  const math::Vector axis = math::Vector(0.3f, 0.8f, -0.5f).normalized();
  run_case(axis, false, -1);
  run_case(axis, true, -1);
  run_case(axis, false, 2);
  run_case(math::Vector(0.005f, 1.0f, 0.0f).normalized(), false, -1, 0.0f);
}

/** @brief Empty clips skip distorted ring candidate tables. */
inline void test_distorted_ring_stack_empty_clip_skips_table() {
  constexpr int W = 64, H = 48;
  hs_test::StubEffect effect(W, H);
  const int row = static_cast<int>(math::phi_to_y<H>(math::PI_F * .5f) + .5f);
  effect.set_margin(0);
  Pipeline<W, H> pipeline;
  const auto basis = math::make_basis(math::Quaternion(), math::Y_AXIS);
  float knots[9]{};
  SDF::DistortedRing ring(Render::Ring(basis, 1.0f), 0.18f, knots, 8, nullptr);
  const int8_t SLOTS[] = {0};
  Scan::DistortedRingStack::CandidateTable<W, H> table;
  for (auto &cell : table.cells)
    cell = {17, 23};
  int shaded = 0;
  const auto draw = [&](int rows) {
    effect.set_clip(row, row + rows, 0, W);
    Canvas canvas(effect);
    Scan::DistortedRingStack::draw<W, H>(
        pipeline, canvas, 1, &ring, SLOTS, 1, table,
        [&](int, const math::Vector &, Fragment &) { ++shaded; });
  };
  draw(0);
  HS_EXPECT_EQ(shaded, 0);
  for (const auto &cell : table.cells) {
    HS_EXPECT_EQ(cell.lo, 17);
    HS_EXPECT_EQ(cell.hi, 23);
  }
  effect.advance_display();
  draw(1);
  HS_EXPECT_GT(shaded, 0);
  bool built = false;
  for (const auto &cell : table.cells)
    built |= cell.lo != 17 || cell.hi != 23;
  HS_EXPECT_TRUE(built);
}

/**
 * @brief Verifies the fused RingGroup and DistortedRingStack walks ignore
 *        Render::pole_lod_aggressiveness.
 * @details Frames at aggressiveness 0 and 4 are bit-identical.
 */
inline void test_fused_walks_ignore_pole_lod() {
  constexpr int W = 96, H = 64;
  constexpr int N = std::size(RING_GROUP_COLORS), LUT_N = 32;
  const ScopedPoleLod scoped_lod(0.0f);
  const math::Vector normal = math::Vector(0.3f, 0.8f, -0.5f).normalized();
  const math::Basis basis = math::make_basis(
      math::make_rotation(math::Vector(0.2f, 0.5f, 0.8f).normalized(), 0.3f),
      normal);
  const float THS[N] = {0.08f, 0.04f, 0.06f, 0.05f};
  auto shader = [&](int s, const math::Vector &, Fragment &f) {
    f.color = RING_GROUP_COLORS[s];
  };

  auto draw_group = [&](std::vector<Pixel> &out) {
    SDF::Ring shapes[N];
    fill_spun_ring_group(shapes, normal, 0.02f, THS);
    out = render_stub_frame<W, H>([&](auto &pipeline, Canvas &canvas) {
      Scan::RingGroup::draw<W, H>(pipeline, canvas, shapes, N, shader);
    });
  };

  auto draw_stack = [&](std::vector<Pixel> &out) {
    float knots[N][LUT_N + 1];
    build_ring_knots<N, LUT_N>(knots);
    DistortedRingArray<N> rings;
    auto *shapes = rings.data();
    int8_t slot_by_ring[N];
    for (int i = 0; i < N; ++i) {
      rings.emplace(i, Render::Ring(basis, 2.0f * (i + 1) / (N + 1)), THS[i],
                    knots[i], LUT_N, nullptr);
      slot_by_ring[i] = static_cast<int8_t>(i);
    }
    Scan::DistortedRingStack::CandidateTable<W, H> table;
    out = render_stub_frame<W, H>([&](auto &pipeline, Canvas &canvas) {
      Scan::DistortedRingStack::draw<W, H>(pipeline, canvas, N, shapes,
                                           slot_by_ring, N, table, shader);
    });
  };

  auto expect_knob_independent = [&](const char *label, auto &&draw) {
    HS_CONTEXT(label);
    std::vector<Pixel> undecimated, decimated;
    Render::pole_lod_aggressiveness = 0.0f;
    draw(undecimated);
    Render::pole_lod_aggressiveness = 4.0f;
    HS_EXPECT_GT(Scan::pole_lod_run(1.0f), 1);
    draw(decimated);
    HS_EXPECT_GT(expect_frames_within(label, decimated, undecimated, 0), 200);
  };
  expect_knob_independent("ring group", draw_group);
  expect_knob_independent("distorted ring stack", draw_stack);
}

/** @brief Scalar-function rings forward the phase origin, debug and pole-fill
 *         options. */
inline void test_scalar_ring_draw_options() {
  constexpr int W = 96, H = 48;
  const auto render = [](const Scan::RingDrawOptions &options,
                         float origin = 0.0f) {
    return render_stub_frame<W, H>([&](auto &pipeline, Canvas &canvas) {
      const auto basis = math::make_basis(math::Quaternion(), math::X_AXIS);
      const auto shift = [](float t) {
        return .08f * sinf(2 * math::TWO_PI_F * t);
      };
      Scan::DistortedRing::draw<W, H>(
          pipeline, canvas,
          Render::DistortedRing(Render::Ring(basis, 1.0f, origin), shift), .02f,
          .08f,
          [](const math::Vector &, Fragment &fragment) {
            fragment.color = Color4(Pixel(25000, 15000, 5000), 1.0f);
          },
          options);
    });
  };
  const auto default_value = render({});
  const size_t lit = count_lit(default_value);
  HS_EXPECT_GT(lit, size_t{0});
  HS_EXPECT_FALSE(compare_buffers(default_value, render({}, .7f)).exact());
  HS_EXPECT_FALSE(
      compare_buffers(default_value, render({.debug_bb = true})).exact());
  const auto suppressed = render({.suppress_pole_fill = true});
  const size_t suppressed_lit = count_lit(suppressed);
  if (fabsf(math::TrigLUT<W, H>::sin_phi[0]) < 1e-8f) {
    HS_EXPECT_LT(suppressed_lit, lit);
    for (int x = 0; x < W; ++x) {
      HS_EXPECT_FALSE(is_black(default_value[x]));
      HS_EXPECT_TRUE(is_black(suppressed[x]));
    }
  } else
    HS_EXPECT_EQ(suppressed_lit, lit);
}

} // namespace hs_test::scan_tests
