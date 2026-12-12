/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once
/** @file
 * @brief Stroke sampling, arc registers and transformed raster coverage.
 */

#include "tests/plot_scan/fixture.h"
#include "tests/plot_scan/raster_fixture.h"
#include "tests/plot_scan/sampling_fixture.h"

namespace hs_test {
namespace plot_scan_tests {

// ============================================================================
// Plot::rasterize — control-flow coverage through a capturing pipeline
// ============================================================================

/**
 * @brief A sub-base_step open segment takes the fast path and plots BOTH
 *        endpoints (start, then the final vertex since the loop is open).
 */
inline void test_rasterize_subpixel_open_segment_plots_both_endpoints() {
  constexpr int W = 128, H = 64;
  hs_test::StubEffect fx(W, H);
  ScratchScope sc(plot_arena());
  Fragments points;

  // ~0.02 rad apart, well under base_step (2*pi/W = ~0.049 rad).
  const math::Vector ends[] = {math::Vector(1, 0, 0),
                               math::Vector(1.0f, 0.02f, 0.0f).normalized()};
  bind_trail(points, ends);

  CapturePipeline pipe;
  {
    Canvas c(fx);
    Plot::rasterize<W, H>(pipe, c, points, noop_shader);
  }
  fx.advance_display();

  HS_EXPECT_SIZE_OR_RETURN(pipe.plotted, (size_t)2);
  // Chord, not angle_between: near |dot| = 1 the acos angle quantizes coarser
  // than this tolerance.
  HS_EXPECT_NEAR((pipe.plotted.front() - ends[0]).length(), 0.0f, 1e-4f);
  HS_EXPECT_NEAR((pipe.plotted.back() - ends[1]).length(), 0.0f, 1e-4f);
  for (const math::Vector &p : pipe.plotted)
    HS_EXPECT_NEAR(p.length(), 1.0f, 1e-3f);
}

/// @brief Empty edge flag spans preserve geodesic and planar sampling.
inline void test_rasterize_empty_edge_flags() {
  constexpr int W = 128, H = 64;
  hs_test::StubEffect fx(W, H);
  ScratchScope scope(plot_arena());
  Fragments points;
  const math::Vector ends[] = {math::X_AXIS, math::Y_AXIS};
  bind_trail(points, ends);
  const auto basis = math::make_basis(math::Quaternion(), math::Z_AXIS);
  uint8_t storage = 0;
  const std::span<const uint8_t> empty_flags(&storage, 0);

  for (bool planar : {false, true}) {
    auto draw = [&](std::span<const uint8_t> flags) {
      CapturePipeline pipe;
      {
        Canvas canvas(fx);
        Plot::rasterize<W, H>(
            pipe, canvas, points, noop_shader,
            {.projection = planar ? Plot::RasterProjection::planar(basis, flags)
                                  : Plot::RasterProjection::geodesic(flags)});
      }
      fx.advance_display();
      return pipe.plotted;
    };
    const auto expected = draw({});
    HS_EXPECT_GT(expected.size(), size_t{0});
    HS_EXPECT_TRUE(draw(empty_flags) == expected);
  }
}

/**
 * @brief A normal-length open segment is sampled densely enough to be gap-free
 *        (no inter-sample gap exceeds 1.5 pixel columns) and lands on both
 *        endpoints.
 */
inline void test_rasterize_open_segment_gap_free() {
  constexpr int W = 128, H = 64;
  hs_test::StubEffect fx(W, H);
  ScratchScope sc(plot_arena());
  Fragments points;

  const math::Vector ends[] = {math::Vector(1, 0, 0), math::Vector(0, 1, 0)};
  bind_trail(points, ends);

  CapturePipeline pipe;
  {
    Canvas c(fx);
    Plot::rasterize<W, H>(pipe, c, points, noop_shader);
  }
  fx.advance_display();

  HS_EXPECT_GT(pipe.plotted.size(), (size_t)10);
  // Adaptive sub-stepping caps each advance at ~base_step (slack for quantization).
  HS_EXPECT_LE(max_consecutive_gap(pipe.plotted, /*wrap=*/false),
               1.5f * math::RADIANS_PER_COLUMN<W>);
  HS_EXPECT_TRUE(!pipe.plotted.empty());
  if (pipe.plotted.empty())
    return;
  HS_EXPECT_NEAR(math::angle_between(pipe.plotted.front(), ends[0]), 0.0f,
                 1e-3f);
  HS_EXPECT_NEAR(math::angle_between(pipe.plotted.back(), ends[1]), 0.0f,
                 1e-3f);
  for (const math::Vector &p : pipe.plotted)
    HS_EXPECT_NEAR(p.length(), 1.0f, 1e-3f);
}

/**
 * @brief A closed loop omits each segment's terminal vertex, so the plotted
 *        sequence wraps continuously (gap-free across the seam) with no shared
 *        vertex plotted twice.
 */
inline void test_rasterize_closed_loop_gap_free_no_dup() {
  constexpr int W = 128, H = 64;
  hs_test::StubEffect fx(W, H);
  ScratchScope sc(plot_arena());
  Fragments points;

  // A spherical triangle with well-separated vertices.
  const math::Vector corners[] = {math::Vector(1, 0, 0), math::Vector(0, 1, 0),
                                  math::Vector(0, 0, 1)};
  bind_trail(points, corners);

  CapturePipeline pipe;
  {
    Canvas c(fx);
    Plot::rasterize<W, H>(pipe, c, points, noop_shader,
                          {.loop = Plot::RasterLoop::closed()});
  }
  fx.advance_display();

  HS_EXPECT_GT(pipe.plotted.size(), (size_t)20);
  // Continuity all the way around, including the last->first seam.
  HS_EXPECT_LE(max_consecutive_gap(pipe.plotted, /*wrap=*/true),
               1.5f * math::RADIANS_PER_COLUMN<W>);
  // No vertex plotted twice: consecutive samples stay distinct.
  for (size_t i = 0; i < pipe.plotted.size(); ++i) {
    const math::Vector delta =
        pipe.plotted[i] - pipe.plotted[(i + 1) % pipe.plotted.size()];
    HS_EXPECT_GT(math::dot(delta, delta), 1e-10f);
  }
}

/**
 * @brief A planar segment whose endpoint sits at the basis antipode falls back
 *        to the geodesic strategy: rasterizing with that planar_basis must
 *        produce exactly the same samples as rasterizing geodesically.
 */
inline void test_rasterize_antipodal_seam_planar_falls_back_geodesic() {
  constexpr int W = 128, H = 64;
  hs_test::StubEffect fx(W, H);
  ScratchScope sc(plot_arena());
  Fragments points;

  // planar basis centered on +Z; the second endpoint sits within the antipodal
  // margin of -Z, tripping the seam guard.
  math::Basis basis =
      math::make_basis(math::Quaternion(), math::Vector(0, 0, 1));
  const math::Vector ends[] = {math::Vector(1, 0, 0),
                               math::Vector(0.02f, 0.0f, -1.0f).normalized()};
  HS_EXPECT_TRUE(Plot::at_planar_antipode(ends[1], basis));
  bind_trail(points, ends);

  CapturePipeline planar_pipe, geo_pipe;
  {
    Canvas c(fx);
    Plot::rasterize<W, H>(
        planar_pipe, c, points, noop_shader,
        {.projection = Plot::RasterProjection::planar(basis)});
  }
  fx.advance_display();
  {
    Canvas c(fx);
    Plot::rasterize<W, H>(geo_pipe, c, points, noop_shader);
  }
  fx.advance_display();

  HS_EXPECT_GT(geo_pipe.plotted.size(), size_t{0});
  HS_EXPECT_SIZE_OR_RETURN(planar_pipe.plotted, geo_pipe.plotted.size());
  for (size_t i = 0; i < planar_pipe.plotted.size(); ++i)
    HS_EXPECT_NEAR((planar_pipe.plotted[i] - geo_pipe.plotted[i]).length(),
                   0.0f, 1e-5f);
}

/**
 * @brief A non-seam planar segment renders gap-free in ARC length: every
 *        plotted step stays near one pixel column and lands on both endpoints.
 */
inline void test_rasterize_planar_segment_gap_free_arclength() {
  constexpr int W = 128, H = 64;
  hs_test::StubEffect fx(W, H);
  ScratchScope sc(plot_arena());
  Fragments points;

  // Endpoints span differing azimuthal stretch (r / sin r).
  math::Basis basis =
      math::make_basis(math::Quaternion(), math::Vector(0, 1, 0));
  const math::Vector ends[] = {disk_point(basis, 0.3f, 0.0f),
                               disk_point(basis, 1.3f, 1.0f)};
  // Stays out of the antipodal-seam fallback so the planar strategy is used.
  HS_EXPECT_FALSE(Plot::at_planar_antipode(ends[0], basis));
  HS_EXPECT_FALSE(Plot::at_planar_antipode(ends[1], basis));
  bind_trail(points, ends);

  CapturePipeline pipe;
  {
    Canvas c(fx);
    Plot::rasterize<W, H>(
        pipe, c, points, noop_shader,
        {.projection = Plot::RasterProjection::planar(basis)});
  }
  fx.advance_display();

  HS_EXPECT_GT(pipe.plotted.size(), (size_t)10);
  if (pipe.plotted.empty())
    return;
  HS_EXPECT_LE(max_consecutive_gap(pipe.plotted, /*wrap=*/false),
               1.5f * math::RADIANS_PER_COLUMN<W>);
  // Endpoints land within PlanarEdgeSampler's project/unproject round-trip error.
  HS_EXPECT_NEAR(math::angle_between(pipe.plotted.front(), ends[0]), 0.0f,
                 1e-2f);
  HS_EXPECT_NEAR(math::angle_between(pipe.plotted.back(), ends[1]), 0.0f,
                 1e-2f);
  for (const math::Vector &p : pipe.plotted)
    HS_EXPECT_NEAR(p.length(), 1.0f, 1e-3f);
}

/**
 * @brief A planar segment's v0/v1 registers measure the RENDERED azimuthal arc,
 *        not the geodesic chord: v1 rises monotonically to the planar arc length
 *        (strictly longer than the endpoints' great-circle distance) and v0 spans
 *        0..1 over that same arc.
 */
inline void test_rasterize_planar_arc_registers_track_drawn_arc() {
  constexpr int W = 128, H = 64;
  hs_test::StubEffect fx(W, H);
  ScratchScope sc(plot_arena());
  Fragments points;

  // Non-seam planar disk edge: colatitude 0.3 -> 1.3 across azimuths, so the
  // rendered edge bows well clear of its chord.
  math::Basis basis =
      math::make_basis(math::Quaternion(), math::Vector(0, 1, 0));
  const math::Vector ends[] = {disk_point(basis, 0.3f, 0.0f),
                               disk_point(basis, 1.3f, 1.0f)};
  HS_EXPECT_FALSE(Plot::at_planar_antipode(ends[0], basis));
  HS_EXPECT_FALSE(Plot::at_planar_antipode(ends[1], basis));
  // Bare control points default v0/v1 to 0.
  bind_trail(points, ends);

  CapturePipeline pipe;
  std::vector<float> v0s, v1s;
  auto capture = [&](const math::Vector &, Fragment &f) {
    v0s.push_back(f.v0);
    v1s.push_back(f.v1);
  };
  {
    Canvas c(fx);
    Plot::rasterize<W, H>(
        pipe, c, points, capture,
        {.projection = Plot::RasterProjection::planar(basis)});
  }
  fx.advance_display();

  HS_EXPECT_GT(v1s.size(), (size_t)10);

  for (size_t i = 1; i < v1s.size(); ++i) {
    HS_EXPECT_GE(v1s[i], v1s[i - 1] - 1e-6f);
    HS_EXPECT_GE(v0s[i], v0s[i - 1] - 1e-6f);
  }

  const float planar = Plot::planar_arc_length(ends[0], ends[1], basis);
  const Plot::PlanarEdgeSampler sampler =
      Plot::make_planar_edge_sampler(ends[0], ends[1], basis);
  float rendered = 0.0f;
  double independent_rendered = 0.0;
  math::Vector previous = sampler.unproject(0.0f);
  const math::Vector mapped_start = previous;
  for (int i = 1; i <= 32; ++i) {
    const math::Vector current =
        sampler.unproject(static_cast<float>(i) / 32.0f);
    rendered += math::angle_between(previous, current);
    independent_rendered += hs_test::chord_angle_between(previous, current);
    previous = current;
  }
  const double bow = independent_rendered -
                     hs_test::chord_angle_between(mapped_start, previous);
  HS_EXPECT_GT(bow, 1e-3);
  HS_EXPECT_LT(bow, 5e-3);
  HS_EXPECT_NEAR(planar, rendered, 2e-3f);
  HS_EXPECT_TRUE(!v1s.empty() && !v0s.empty());
  if (v1s.empty() || v0s.empty())
    return;
  HS_EXPECT_NEAR(v1s.front(), 0.0f, 1e-3f);
  HS_EXPECT_NEAR(v1s.back(), planar, 1e-3f);
  HS_EXPECT_GT(v1s.back(), planar - bow * 0.5);

  // v0 is v1 normalized by the single-segment total arc: 0 at the start, ~1 end.
  HS_EXPECT_NEAR(v0s.front(), 0.0f, 1e-3f);
  HS_EXPECT_NEAR(v0s.back(), 1.0f, 2e-2f);
}

/**
 * @brief Cull-sample reuse rebuilds the same planar sampler as a fresh build.
 * @details Both overloads evaluate identical expressions on identical inputs;
 * -ffast-math reassociates each in its own inlining context, so PARITY_TOL is
 * the asserted contract.
 */
inline void test_planar_sampler_from_cull_parity() {
  constexpr int W = 128;
  constexpr float PARITY_TOL = 1e-4f;
  hs::random().seed(0xC0115A9u);
  for (int trial = 0; trial < 400; ++trial) {
    math::Vector normal = rand_cube_vector();
    if (normal.length() < 0.01f)
      normal = math::Y_AXIS;
    const math::Basis basis =
        math::make_basis(math::Quaternion(), normal.normalized());
    auto point = [&](float radius, float angle) {
      return disk_point(basis, radius, angle);
    };
    const float a_radius = hs::rand_f(0.01f, 2.8f);
    const float a_angle = hs::rand_f(-math::PI_F, math::PI_F);
    const math::Vector a = point(a_radius, a_angle);
    const float b_radius = hs::rand_f(0.01f, 2.8f);
    const float b_angle = hs::rand_f(-math::PI_F, math::PI_F);
    const math::Vector b = point(b_radius, b_angle);
    const Plot::PlanarEdgeSpan span = Plot::make_planar_edge_span(a, b, basis);
    int col_s, col_len;
    math::Vector end;
    Plot::planar_col_span<W>(a, basis, span, col_s, col_len, &end);
    const Plot::PlanarEdgeSampler rebuilt =
        Plot::make_planar_edge_sampler(a, b, basis);
    const Plot::PlanarEdgeSampler reused =
        Plot::make_planar_edge_sampler(span, end, basis);

    auto expect_parity = [](float lhs, float rhs) {
      HS_EXPECT_NEAR(lhs, rhs, PARITY_TOL);
    };
    expect_parity(rebuilt.proj1.x, reused.proj1.x);
    expect_parity(rebuilt.proj1.y, reused.proj1.y);
    expect_parity(rebuilt.dx, reused.dx);
    expect_parity(rebuilt.dy, reused.dy);
    expect_parity(rebuilt.chart_tangent.x, reused.chart_tangent.x);
    expect_parity(rebuilt.chart_tangent.y, reused.chart_tangent.y);
    expect_parity(rebuilt.chart_tangent.z, reused.chart_tangent.z);
    for (size_t i = 0; i < rebuilt.arc_cumul.size(); ++i)
      expect_parity(rebuilt.arc_cumul[i], reused.arc_cumul[i]);
    expect_parity(rebuilt.dist, reused.dist);
    int interval = 0;
    int position_interval = 0;
    for (float t : {0.0f, 0.17f, 0.51f, 0.88f}) {
      const Plot::SamplePT original = rebuilt.one_pass(t);
      const Plot::SamplePT optimized = reused.one_pass_monotonic(t, interval);
      const math::Vector position =
          reused.position_monotonic(t, position_interval);
      expect_parity(original.pos.x, optimized.pos.x);
      expect_parity(original.pos.y, optimized.pos.y);
      expect_parity(original.pos.z, optimized.pos.z);
      expect_parity(optimized.pos.x, position.x);
      expect_parity(optimized.pos.y, position.y);
      expect_parity(optimized.pos.z, position.z);
      expect_parity(original.tan.x, optimized.tan.x);
      expect_parity(original.tan.y, optimized.tan.y);
      expect_parity(original.tan.z, optimized.tan.z);
    }
  }
}

/**
 * @brief Planar compile-time policies preserve positions and default registers.
 * @details Register policies never change how a position is computed;
 * -ffast-math reassociates each instantiation in its own inlining context, so
 * POLICY_TOL is the asserted contract.
 */
inline void test_rasterize_planar_policy_parity() {
  constexpr int W = 128, H = 64;
  constexpr float POLICY_TOL = 1e-4f;
  ScratchScope sc(plot_arena());
  Fragments points;
  points.bind(plot_arena(), 16);
  const math::Basis shape_basis = math::make_basis(
      math::Quaternion(0.93f, -0.11f, 0.24f, 0.25f).normalized(), math::X_AXIS);
  constexpr float RADIUS = 0.74f;
  Plot::Star<Plot::PlanarProjection>::sample(
      points, Render::Star(shape_basis, RADIUS, 7, 1.37f));
  const math::Basis planar_basis =
      Plot::planar_chart_basis(math::get_antipode(shape_basis, RADIUS).first.v);

  struct Stream {
    std::vector<math::Vector> positions;
    std::vector<std::array<uint32_t, 3>> registers;
  };
  auto capture = [&]<bool DerivePlanarArcRegisters, bool InterpolateRegisters>(
                     bool rebuild_sampler = false) {
    hs_test::StubEffect fx(W, H);
    fx.set_clip(0, H, 0, W / 2);
    DirectCapturePipeline pipeline;
    Stream stream;
    auto shader = [&](const math::Vector &, Fragment &f) {
      stream.registers.push_back({std::bit_cast<uint32_t>(f.v0),
                                  std::bit_cast<uint32_t>(f.v1),
                                  std::bit_cast<uint32_t>(f.v2)});
    };
    {
      Canvas canvas(fx);
      Plot::rasterize<W, H,
                      Plot::RasterConfig{.single_pass = true,
                                         .derive_planar_arc_registers =
                                             DerivePlanarArcRegisters,
                                         .interpolate_registers =
                                             InterpolateRegisters}>(
          pipeline, canvas, points, shader,
          {.projection = Plot::RasterProjection::planar(planar_basis),
           .omit_end = true,
           .rebuild_planar_sampler = rebuild_sampler});
    }
    fx.advance_display();
    stream.positions = std::move(pipeline.plotted);
    return stream;
  };

  const Stream derived = capture.template operator()<true, true>();
  const Stream source_registers = capture.template operator()<false, true>();
  const Stream positions_only = capture.template operator()<false, false>();
  const Stream rebuilt_positions_only =
      capture.template operator()<false, false>(true);
  HS_EXPECT_SIZE_OR_RETURN(derived.positions,
                           source_registers.positions.size());
  HS_EXPECT_SIZE_OR_RETURN(derived.positions, positions_only.positions.size());
  HS_EXPECT_SIZE_OR_RETURN(positions_only.positions,
                           rebuilt_positions_only.positions.size());
  HS_EXPECT_SIZE_OR_RETURN(derived.registers, derived.positions.size());
  HS_EXPECT_SIZE_OR_RETURN(derived.registers,
                           source_registers.registers.size());
  HS_EXPECT_SIZE_OR_RETURN(derived.registers, positions_only.registers.size());
  HS_EXPECT_SIZE_OR_RETURN(positions_only.registers,
                           rebuilt_positions_only.registers.size());
  size_t derived_differences = 0;
  size_t source_differences = 0;
  for (size_t i = 0; i < derived.positions.size(); ++i) {
    for (const Stream *stream : {&source_registers, &positions_only}) {
      HS_EXPECT_VEC(derived.positions[i], stream->positions[i], POLICY_TOL);
    }
    HS_EXPECT_VEC(positions_only.positions[i],
                  rebuilt_positions_only.positions[i], POLICY_TOL);
    derived_differences +=
        derived.registers[i][0] != source_registers.registers[i][0] ||
        derived.registers[i][1] != source_registers.registers[i][1];
    HS_EXPECT_EQ(derived.registers[i][2], source_registers.registers[i][2]);
    source_differences += source_registers.registers[i][0] != 0 ||
                          source_registers.registers[i][1] != 0 ||
                          source_registers.registers[i][2] != 0;
    HS_EXPECT_EQ(positions_only.registers[i][0], 0u);
    HS_EXPECT_EQ(positions_only.registers[i][1], 0u);
    HS_EXPECT_EQ(positions_only.registers[i][2], 0u);
  }
  HS_EXPECT_GT(derived_differences, (size_t)0);
  HS_EXPECT_GT(source_differences, (size_t)0);
}

/** @brief Captures the rendered positions after world-stage transforms. */
struct WorldSampleCapture : Filter::Is3D {
  static constexpr bool world_transform_is_identity = true;
  std::vector<math::Vector> &points;
  explicit WorldSampleCapture(std::vector<math::Vector> &points)
      : points(points) {}
  template <typename Pass>
  void plot(const math::Vector &p, const Pixel &, float, float, Pass &&) {
    points.push_back(p);
  }
};

/**
 * @brief Raster samples copy source registers only when interpolate_registers
 *        is on, and otherwise start from Fragment defaults.
 */
inline void test_rasterize_register_copy_follows_interpolate_registers() {
  constexpr int W = 128, H = 64;
  Fragment proto;
  proto.v0 = 0.75f;
  proto.v1 = 0.625f;
  proto.v2 = 0.25f;
  proto.v3 = 0.5f;
  proto.age = 3.0f;
  proto.size = 2.0f;
  const Fragment defaults;

  struct AgePipeline {
    std::vector<float> ages;
    void plot(Canvas &, const math::Vector &, const Pixel &, float age, float) {
      ages.push_back(age);
    }
    void plot(Canvas &, float, float, const Pixel &, float age, float) {
      ages.push_back(age);
    }
  };

  const math::Basis basis =
      math::make_basis(math::Quaternion(), math::Vector(0, 1, 0));
  const math::Vector far_a = disk_point(basis, 0.3f, 0.0f);
  const math::Vector far_b = disk_point(basis, 1.3f, 1.0f);
  const math::Vector near_a = disk_point(basis, 0.9f, 0.0f);
  const math::Vector near_b = disk_point(basis, 0.9f, 0.01f);
  struct Case {
    math::Vector a, b;
    bool planar;
    size_t min_plots;
    size_t max_plots;
  };
  const Case cases[] = {
      {far_a, far_a, true, 1, 1},      {far_a, far_a, false, 1, 1},
      {near_a, near_b, false, 2, 2},   {near_a, near_b, true, 2, 2},
      {far_a, far_b, false, 10, 1000}, {far_a, far_b, true, 10, 1000},
  };

  auto run = [&]<Plot::RasterConfig Cfg>() {
    const Fragment &expect = Cfg.interpolate_registers ? proto : defaults;
    for (const Case &c : cases) {
      hs_test::StubEffect fx(W, H);
      ScratchScope sc(plot_arena());
      Fragments points;
      points.bind(plot_arena(), 2);
      Fragment a = proto, b = proto;
      a.pos = c.a;
      b.pos = c.b;
      points.push_back(a);
      points.push_back(b);
      AgePipeline pipe;
      size_t shaded = 0;
      auto shader = [&](const math::Vector &pos, Fragment &f) {
        ++shaded;
        HS_EXPECT_EQ(f.v0, expect.v0);
        HS_EXPECT_EQ(f.v1, expect.v1);
        HS_EXPECT_EQ(f.v2, expect.v2);
        HS_EXPECT_EQ(f.v3, expect.v3);
        HS_EXPECT_EQ(f.age, expect.age);
        HS_EXPECT_EQ(f.size, expect.size);
        HS_EXPECT_EQ(f.color.alpha, 0.0f);
        HS_EXPECT_VEC(f.pos, pos, 0.0f);
        f.color = Color4(Pixel(255, 255, 255), 0.5f);
      };
      {
        Canvas canvas(fx);
        Plot::RasterOptions opts;
        if (c.planar)
          opts.projection = Plot::RasterProjection::planar(basis);
        Plot::rasterize<W, H, Cfg>(pipe, canvas, points, shader, opts);
      }
      fx.advance_display();
      HS_EXPECT_EQ(pipe.ages.size(), shaded);
      HS_EXPECT_GE(shaded, c.min_plots);
      HS_EXPECT_LE(shaded, c.max_plots);
      for (float age : pipe.ages)
        HS_EXPECT_EQ(age, expect.age);
    }
  };

  constexpr Plot::RasterConfig REPLAY_ON{.derive_planar_arc_registers = false};
  constexpr Plot::RasterConfig REPLAY_OFF{.derive_planar_arc_registers = false,
                                          .interpolate_registers = false};
  constexpr Plot::RasterConfig SINGLE_ON{.single_pass = true,
                                         .derive_planar_arc_registers = false};
  constexpr Plot::RasterConfig SINGLE_OFF{.single_pass = true,
                                          .derive_planar_arc_registers = false,
                                          .interpolate_registers = false};
  constexpr Plot::RasterConfig BALANCED_ON{
      .single_pass = true,
      .derive_planar_arc_registers = false,
      .sampling_policy = Plot::RasterSamplingPolicy::BALANCED};
  constexpr Plot::RasterConfig BALANCED_OFF{
      .single_pass = true,
      .derive_planar_arc_registers = false,
      .interpolate_registers = false,
      .sampling_policy = Plot::RasterSamplingPolicy::BALANCED};
  run.template operator()<REPLAY_ON>();
  run.template operator()<REPLAY_OFF>();
  run.template operator()<SINGLE_ON>();
  run.template operator()<SINGLE_OFF>();
  run.template operator()<BALANCED_ON>();
  run.template operator()<BALANCED_OFF>();
}

/**
 * @brief rasterize_scratch_a_bytes bounds the scratch_arena_a peak of a
 *        geodesic draw under each step-cache configuration.
 */
inline void test_rasterize_scratch_bound_covers_step_caches() {
  constexpr int W = 128, H = 64;
  const math::Vector ends[] = {math::Vector(1, 0, 0),
                               math::Vector(0.0f, 0.6f, 0.8f)};
  auto peak = [&]<Plot::RasterConfig Cfg>(size_t offset, bool planar = false) {
    hs_test::StubEffect fx(W, H);
    ScratchScope sc(plot_arena());
    Fragments points;
    bind_trail(points, ends);
    CapturePipeline pipe;
    ScratchScope cache_scope(scratch_arena_a);
    if (offset)
      scratch_arena_a.allocate_n<uint8_t>(offset);
    const size_t base = scratch_arena_a.get_offset();
    scratch_arena_a.reset_high_water_mark();
    {
      Canvas c(fx);
      const auto basis = Plot::planar_chart_basis(math::X_AXIS);
      Plot::rasterize<W, H, Cfg>(
          pipe, c, points, noop_shader,
          {.projection = planar ? Plot::RasterProjection::planar(basis)
                                : Plot::RasterProjection{}});
    }
    fx.advance_display();
    HS_EXPECT_GT(pipe.plotted.size(), (size_t)10);
    return scratch_arena_a.get_high_water_mark() - base;
  };
  constexpr Plot::RasterConfig REPLAY{};
  constexpr Plot::RasterConfig BALANCED_REPLAY{
      .sampling_policy = Plot::RasterSamplingPolicy::BALANCED};
  constexpr Plot::RasterConfig BALANCED_SINGLE{
      .single_pass = true,
      .sampling_policy = Plot::RasterSamplingPolicy::BALANCED};
  static_assert(Plot::rasterize_scratch_a_bytes<W, BALANCED_SINGLE>() == 0);
  for (size_t offset = 0; offset < alignof(float); ++offset) {
    HS_CONTEXT("offset", offset);
    const size_t replay = peak.template operator()<REPLAY>(offset);
    const size_t balanced = peak.template operator()<BALANCED_REPLAY>(offset);
    const size_t single = peak.template operator()<BALANCED_SINGLE>(offset);
    HS_EXPECT_LE(replay, (Plot::rasterize_scratch_a_bytes<W, REPLAY>()));
    HS_EXPECT_LE(balanced,
                 (Plot::rasterize_scratch_a_bytes<W, BALANCED_REPLAY>()));
    HS_EXPECT_LE(single,
                 (Plot::rasterize_scratch_a_bytes<W, BALANCED_SINGLE>()));
    HS_EXPECT_GT(balanced, (Plot::rasterize_scratch_a_bytes<W>()));
    const size_t planar =
        peak.template operator()<BALANCED_SINGLE>(offset, true);
    HS_EXPECT_GT(planar, size_t{0});
    HS_EXPECT_LE(planar,
                 (Plot::rasterize_scratch_a_bytes<W, BALANCED_SINGLE>(1)));
  }
  HS_EXPECT_EQ(Plot::rasterize_scratch_a_bytes<W>(),
               (Plot::rasterize_scratch_a_bytes<W, REPLAY>()));
}

/**
 * @brief Planar arc registers keep the unclipped rendered arc when culled
 *        segments precede the drawn ones.
 */
inline void test_rasterize_planar_arc_registers_skip_culled_segments() {
  constexpr int W = 128, H = 64;
  ScratchScope sc(plot_arena());
  Fragments points;
  points.bind(plot_arena(), 16);
  const math::Basis shape_basis = math::make_basis(
      math::Quaternion(0.93f, -0.11f, 0.24f, 0.25f).normalized(), math::X_AXIS);
  Plot::Star<Plot::PlanarProjection>::sample(
      points, Render::Star(shape_basis, 0.74f, 7, 1.37f));
  const math::Basis planar_basis =
      Plot::planar_chart_basis(math::get_antipode(shape_basis, 0.74f).first.v);

  struct Sample {
    std::array<uint32_t, 3> pos;
    float v0, v1;
  };
  auto capture = [&](bool clipped) {
    hs_test::StubEffect fx(W, H);
    if (clipped)
      fx.set_clip(0, H, W / 2, W / 2 + W / 8);
    DirectCapturePipeline pipeline;
    std::vector<Sample> out;
    auto shader = [&](const math::Vector &p, Fragment &f) {
      out.push_back(
          {{std::bit_cast<uint32_t>(p.x), std::bit_cast<uint32_t>(p.y),
            std::bit_cast<uint32_t>(p.z)},
           f.v0,
           f.v1});
    };
    {
      Canvas canvas(fx);
      Plot::rasterize<W, H>(
          pipeline, canvas, points, shader,
          {.loop = Plot::RasterLoop::closed(),
           .projection = Plot::RasterProjection::planar(planar_basis)});
    }
    fx.advance_display();
    return out;
  };

  const std::vector<Sample> full = capture(false);
  const std::vector<Sample> clipped = capture(true);
  HS_EXPECT_GT(clipped.size(), (size_t)0);
  HS_EXPECT_LT(clipped.size(), full.size());
  if (clipped.empty())
    return;
  HS_EXPECT_GT(clipped.front().v1, 0.0f);
  size_t matched = 0;
  for (const Sample &c : clipped) {
    const auto it =
        std::find_if(full.begin(), full.end(),
                     [&](const Sample &f) { return f.pos == c.pos; });
    if (it == full.end())
      continue;
    ++matched;
    HS_EXPECT_EQ(c.v0, it->v0);
    HS_EXPECT_EQ(c.v1, it->v1);
  }
  HS_EXPECT_EQ(matched, clipped.size());
}

/** @brief Sampling follows rendered latitude, including cached one-dot flags. */
inline void test_rasterize_sampling_follows_world_transforms() {
  constexpr int W = 288, H = 144, N = 64;
  const math::Quaternion turn =
      math::make_rotation(math::X_AXIS, -math::PI_F / 2);
  hs_test::StubEffect fx(W, H);
  Canvas canvas(fx);
  ScratchScope scope(plot_arena());
  Fragments points;
  points.bind(plot_arena(), N);
  for (int i = 0; i < N; ++i) {
    const float angle = 2 * math::PI_F * i / N;
    Fragment f;
    f.pos = {sinf(math::PI_F / 18) * cosf(angle),
             sinf(math::PI_F / 18) * sinf(angle), cosf(math::PI_F / 18)};
    points.push_back(f);
  }
  std::array<uint8_t, N> flags;
  flags.fill(Plot::RasterOptions::EDGE_VISIBLE |
             Plot::RasterOptions::EDGE_CLASSIFIED |
             Plot::RasterOptions::EDGE_ONE_DOT);
  auto draw = [&](auto &pipeline, bool classified = false) {
    int samples = 0;
    auto shade = [&](const math::Vector &, Fragment &f) {
      ++samples;
      f.color = Color4(Pixel(65535, 65535, 65535), 1.0f);
    };
    Plot::rasterize<W, H>(pipeline, canvas, points, shade,
                          {.loop = Plot::RasterLoop::closed(),
                           .projection = Plot::RasterProjection::geodesic(
                               classified ? std::span<const uint8_t>(flags)
                                          : std::span<const uint8_t>{})});
    return samples;
  };
  ScratchScope storage(persistent_arena);
  std::vector<math::Vector> rendered;
  Pipeline<W, H, WorldSampleCapture> direct{WorldSampleCapture(rendered)};
  const int equator = draw(direct);
  math::Orientation<> orientation(turn);
  Pipeline<W, H, Filter::World::Orient, WorldSampleCapture> rotated{
      Filter::World::Orient(orientation), WorldSampleCapture(rendered)};
  rotated.init_storage(persistent_arena);
  rendered.clear();
  const int rotated_value = draw(rotated);
  // Round the pole the ring spans every column within the column gap.
  constexpr float MAX_COLUMN_GAP = 1.1f;
  HS_EXPECT_GT(rotated_value, W / MAX_COLUMN_GAP);
  HS_EXPECT_GT(rotated_value, 3 * equator);
  HS_EXPECT_GT(static_cast<float>(rendered.size()), W / MAX_COLUMN_GAP);
  float max_gap = 0;
  for (size_t i = 0; i < rendered.size(); ++i) {
    const float a = math::vector_to_pixel<W, H>(rendered[i]).x;
    const float b =
        math::vector_to_pixel<W, H>(rendered[(i + 1) % rendered.size()]).x;
    float gap = fabsf(a - b);
    max_gap = fold_worst(max_gap, std::min(gap, W - gap));
  }
  HS_EXPECT_LT(max_gap, MAX_COLUMN_GAP);
  HS_EXPECT_EQ(draw(rotated, true), rotated_value);
  for (auto &point : points)
    point.pos = math::rotate(point.pos, turn);
  const int pole = draw(direct);
  HS_EXPECT_NEAR(rotated_value, pole, 4);
  orientation.set(turn.conjugate());
  const int unrotated = draw(rotated);
  HS_EXPECT_LT(unrotated, pole / 2);
  HS_EXPECT_NEAR(unrotated, equator, 4);
  orientation.set(math::Quaternion());
  orientation.push(math::Quaternion());
  orientation.push(turn.conjugate());
  HS_EXPECT_GE(draw(rotated), pole - 4);
  for (auto &point : points)
    point.pos = math::rotate(point.pos, turn.conjugate());
  math::Orientation<> half(math::make_rotation(math::X_AXIS, -math::PI_F / 4));
  Pipeline<W, H, Filter::World::Orient, Filter::World::Orient,
           WorldSampleCapture>
      composed{Filter::World::Orient(half), Filter::World::Orient(half),
               WorldSampleCapture(rendered)};
  composed.init_storage(persistent_arena);
  HS_EXPECT_NEAR(draw(composed), pole, 4);
  math::MobiusParams params;
  Render::MobiusPlacement placement(params);
  placement.advance();
  Pipeline<W, H, Filter::World::Mobius, WorldSampleCapture> nonrigid{
      Filter::World::Mobius(placement), WorldSampleCapture(rendered)};
  HS_EXPECT_GE(draw(nonrigid), pole);
  HS_EXPECT_EQ(draw(nonrigid, true), draw(nonrigid));
}

/** @brief Stationary pipeline sampling keeps the base screen step. */
inline void test_pipeline_screen_step_stationary_returns_base_step() {
  constexpr int W = 288, H = 144;
  Pipeline<W, H, Filter::World::Replicate<W>> replicated{
      Filter::World::Replicate<W>(2)};
  PipelineRef erased(replicated);
  const Plot::SamplePT STATIONARY{math::Y_AXIS, math::Vector(0, 0, 0)};
  HS_EXPECT_EQ((Plot::pipeline_screen_step<W, H>(erased, STATIONARY, false)),
               math::RADIANS_PER_COLUMN<W>);
}

/**
 * @brief The segment cull follows a filter-chain orientation: an edge the
 *        World::Orient stage rotates into a clip band is drawn, not culled.
 * @details 90° about X maps the equatorial arc onto a polar meridian that
 *          reaches a band the source arc never touches.
 */
inline void test_rasterize_cull_follows_filter_orientation() {
  constexpr int W = 128, H = 64;
  constexpr int BAND = H / 4; // bottom band [H-BAND, H) the rotated arc enters

  math::Orientation<> orientation(
      math::make_rotation(math::X_AXIS, math::PI_F / 2.0f));
  auto shade = white_shader(1.0f);

  auto band_lit = [&](int cy0, int cy1) -> int {
    hs_test::StubEffect fx(W, H);
    fx.set_clip(cy0, cy1, 0, W);
    ScratchScope storage(persistent_arena);
    Pipeline<W, H, Filter::World::Orient> filters{
        Filter::World::Orient(orientation)};
    filters.init_storage(persistent_arena);
    {
      ScratchScope sc(plot_arena());
      Fragments pts;
      // Equator +X, and equator +Z, which 90° about X sends to the -Y pole.
      const math::Vector ends[] = {math::Vector(1, 0, 0),
                                   math::Vector(0, 0, 1)};
      bind_trail(pts, ends);
      Canvas c(fx);
      Plot::rasterize<W, H>(filters, c, pts, shade);
    }
    fx.advance_display();
    int lit = 0;
    for (int y = H - BAND; y < H; ++y)
      for (int x = 0; x < W; ++x) {
        if (!is_black(fx.get_pixel(x, y)))
          ++lit;
      }
    return lit;
  };

  int full = band_lit(0, H); // full canvas: rotated arc reaches the band
  int banded = band_lit(H - BAND, H); // worker clipped to that band
  HS_EXPECT_GT(full, 0);
  HS_EXPECT_EQ(banded,
               full); // routed cull keeps the edge; identical in the band
}

} // namespace plot_scan_tests
} // namespace hs_test
