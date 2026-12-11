/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once
/** @file
 * @brief Plot::PointRoute column-time points against a per-column oracle.
 */

#include "tests/plot_scan/fixture.h"
#include "tests/plot_scan/temporal_crossings.h"

namespace hs_test {
namespace plot_scan_tests {

// ---------------------------------------------------------------------------
// Plot::PointRoute: closed-form column-time points against a per-column oracle.
// ---------------------------------------------------------------------------

/** @brief Shared arm period and seam radius include boundary columns. */
inline void test_sampling_surface_arm_seam_geometry() {
  auto check = []<int W>() {
    using Surface = Spacetime::SamplingSurface<W>;
    constexpr float PERIOD = Surface::ARM_PERIOD;
    constexpr float RADIUS = Surface::ARM_SEAM_RADIUS;
    const auto distance = [](float x) {
      return fabsf(math::centered_remainder(x, PERIOD));
    };
    HS_EXPECT_EQ(PERIOD, W / 2.0f);
    HS_EXPECT_EQ(RADIUS, 1.0f);
    for (int period = -2; period <= 2; ++period) {
      const float seam = period * PERIOD;
      HS_EXPECT_EQ(distance(seam), 0.0f);
      HS_EXPECT_TRUE(Surface::near_arm_seam(seam));
      for (float direction : {-1.0f, 1.0f}) {
        const float edge = seam + direction * RADIUS;
        const float inside = std::nextafter(edge, seam);
        const float outside = std::nextafter(edge, edge + direction);
        HS_EXPECT_EQ(distance(edge), RADIUS);
        HS_EXPECT_TRUE(Surface::near_arm_seam(edge));
        HS_EXPECT_LT(distance(inside), RADIUS);
        HS_EXPECT_TRUE(Surface::near_arm_seam(inside));
        HS_EXPECT_GT(distance(outside), RADIUS);
        HS_EXPECT_FALSE(Surface::near_arm_seam(outside));
      }
      const float middle = seam + W / 4.0f;
      HS_EXPECT_EQ(distance(middle), W / 4.0f);
      HS_EXPECT_FALSE(Surface::near_arm_seam(middle));
    }
  };
  check.operator()<16>();
  check.operator()<96>();
  check.operator()<288>();
}

/** @brief Projected chord curvature bounds physical departure. */
inline void test_point_route_physical_curvature_bound() {
  constexpr int W = 288, H = 144;
  for (float colatitude : {0.001f, 0.01f, 0.1f, 0.7f, 1.4f}) {
    for (float turn : {0.001f, 0.01f, 0.08f}) {
      for (float heading : {0.0f, 0.7f, 1.57f}) {
        const math::Vector a(sinf(colatitude), cosf(colatitude), 0.0f);
        const math::Vector axis(cosf(heading), 0.0f, sinf(heading));
        const math::Vector b = math::rotate(a, math::make_rotation(axis, turn));
        const float bound =
            Plot::PointRoute<W, H>::projected_acceleration(a, b);
        const math::PixelCoords pa = math::vector_to_pixel<W, H>(a);
        math::PixelCoords pb = math::vector_to_pixel<W, H>(b);
        pb.x = pa.x + math::centered_remainder(pb.x - pa.x, float(W));
        for (int k = 1; k < 16; ++k) {
          const float t = float(k) / 16.0f;
          const math::Vector q = (a + (b - a) * t).normalized();
          const math::PixelCoords p = math::vector_to_pixel<W, H>(q);
          const float dx = math::centered_remainder(
              p.x - pa.x - (pb.x - pa.x) * t, float(W));
          const float dy = p.y - pa.y - (pb.y - pa.y) * t;
          const float rho = sqrtf(q.x * q.x + q.z * q.z);
          const float physical_x = fabsf(dx) * rho *
                                   math::RADIANS_PER_COLUMN<W> *
                                   math::ROWS_PER_RADIAN<H>;
          HS_EXPECT_LE(fmaxf(physical_x, fabsf(dy)), bound / 8.0f + 0.003f);
        }
      }
    }
  }
  const math::Vector EQUATOR(1.0f, 0.0f, 0.0f);
  HS_EXPECT_EQ(
      (Plot::PointRoute<W, H>::projected_acceleration(EQUATOR, EQUATOR)), 0.0f);
}

/** @brief A point stepped along a great circle under a slerped rotation, the
 *         motion of a particle drawn through an orientation. */
struct PointRoutePath {
  math::Vector from;         ///< Object-space position at t = 0.
  math::Vector axis;         ///< Unit axis of the object-space step.
  float angle;               ///< Object-space step angle, radians.
  math::Quaternion previous; ///< Orientation at t = 0.
  math::Quaternion current;  ///< Orientation at t = 1.

  /** @brief World position at a frame fraction.
   * @param t Frame fraction in [0, 1].
   * @return Unit world position. */
  math::Vector at(float t) const {
    const math::Vector p =
        math::rotate(from, math::make_rotation(axis, angle * t));
    return math::rotate(p, math::slerp(previous, current, t));
  }
};

/** @brief Builds a path ending at a pixel.
 * @param x,y Pixel the path reaches at t = 1.
 * @param heading Direction of the object-space step, radians from east toward north.
 * @param angle Object-space step angle, radians.
 * @param spin Orientation turn over the frame, radians.
 * @param spin_axis Unit axis of the orientation turn.
 * @return The path. */
inline PointRoutePath point_route_path(float x, float y, float heading,
                                       float angle, float spin,
                                       const math::Vector &spin_axis) {
  constexpr int W = 288, H = 144;
  PointRoutePath path;
  path.previous = math::make_rotation(spin_axis, 0.3f);
  path.current = math::make_rotation(spin_axis, 0.3f + spin);
  const math::Vector world = math::pixel_to_vector<W, H>(x, y);
  // Increasing column and decreasing row at the world position.
  const math::Vector east = math::Vector(-world.z, 0.0f, world.x).normalized();
  const math::Vector north = math::cross(east, world);
  const math::Vector direction = math::rotate(
      east * cosf(heading) + north * sinf(heading), path.current.conjugate());
  const math::Vector end = math::rotate(world, path.current.conjugate());
  path.axis = math::cross(end, direction).normalized();
  path.angle = angle;
  path.from = math::rotate(end, math::make_rotation(path.axis, -angle));
  return path;
}

/** @brief Per-column oracle: each column splats the point frozen at the
 *         fraction that column is lit.
 * @tparam Position Callable evaluating the unit world position at a frame fraction.
 * @param position Point motion.
 * @param alpha Point opacity.
 * @return Weight per pixel, row-major. */
template <typename Position>
inline std::vector<float> point_route_oracle(const Position &position,
                                             float alpha) {
  constexpr int W = 288, H = 144;
  std::vector<float> weights(W * H, 0.0f);
  for (int column = 0; column < W; ++column) {
    const math::PixelCoords p = math::vector_to_pixel<W, H>(
        position(Spacetime::SamplingSurface<W>::time(column)));
    const Filter::Screen::SplatTaps t =
        Filter::Screen::splat_taps<W, H>(p.x, p.y);
    const bool left = t.x0 == column;
    if (!left && t.x1 != column)
      continue;
    if (t.y0_physical)
      weights[t.y0 * W + column] += alpha * (left ? t.v00 : t.v10);
    if (t.y1_physical)
      weights[t.y1 * W + column] += alpha * (left ? t.v01 : t.v11);
  }
  return weights;
}

/** @brief Arm passes of a path, by exhaustive search of its true column.
 * @tparam Position Callable evaluating a unit world position.
 * @param position Point motion.
 * @return Integer arm crossings of `column / (W / 2) - t` over the frame. */
template <typename Position>
inline std::vector<TruePass> point_route_true_passes(const Position &position) {
  constexpr int W = 288;
  const auto column =
      sampled_column_track<W>(position, 0.0, 1.0, 4000,
                              math::vector_to_pixel<W, 144>(position(0.0f)).x);
  return brute_force_passes<W>(column, 0.0, 1.0);
}

/** @brief Plots one path through the route.
 * @param canvas Destination canvas; cleared first.
 * @param path Point motion.
 * @param alpha Point opacity.
 * @param motion Motion bound handed to the route.
 * @param curved Whether the route receives the path's midpoint departure.
 * @return Frame pixels. */
inline std::vector<Pixel> point_route_render(Canvas &canvas,
                                             const PointRoutePath &path,
                                             float alpha, float motion,
                                             bool curved) {
  constexpr int W = 288, H = 144;
  std::fill_n(canvas.data(), W * H, Pixel{});
  Filter::Screen::DirectAntiAliasSink<W, H> sink;
  sink.prepare(canvas);
  Plot::PointRoute<W, H> route;
  route.prepare(canvas, motion);
  const math::Vector start = path.at(0.0f);
  const math::Vector end = path.at(1.0f);
  const auto shade = [&] { return Color4(Pixel(65535, 65535, 65535), alpha); };
  if (curved)
    route.plot(
        sink, canvas, end, [&] { return start; }, shade,
        path.at(0.5f) - (start + end) * 0.5f);
  else
    route.plot(sink, canvas, end, [&] { return start; }, shade);
  return std::vector<Pixel>(canvas.data(), canvas.data() + W * H);
}

/** @brief Near-antipodal point motion terminates with bounded subdivision. */
inline void test_point_route_near_antipodal_terminates() {
  reset_globals();
  constexpr int W = 64, H = 32;
  const ScopedTemporalSampling sampling(true);
  StubEffect effect(W, H);
  Canvas canvas(effect);
  Filter::Screen::DirectAntiAliasSink<W, H> sink;
  sink.prepare(canvas);
  Plot::PointRoute<W, H> route;
  route.prepare(canvas, 2.0f);
  const math::Vector end = math::Vector(-1.0f, 0.0f, 0.0001f).normalized();
  HS_EXPECT_FALSE(std::isfinite(
      Plot::PointRoute<W, H>::projected_acceleration(math::X_AXIS, end)));
  int shades = 0;
  route.plot(
      sink, canvas, end, [] { return math::X_AXIS; },
      [&](float) {
        ++shades;
        return Color4(Pixel(65535, 65535, 65535), 1.0f);
      });
  HS_EXPECT_GT(shades, 0);
  HS_EXPECT_LE(shades, 4 * W);
}

/** @brief Discrepancy between a route render and the oracle. */
struct PointRouteError {
  float weight = 0.0f; ///< Largest per-pixel weight difference.
  float arc = 0.0f;    ///< Largest centroid separation per arm, in columns.
  float mass = 0.0f;   ///< Largest total-weight difference per arm.
};

/** @brief Compares a route render with the oracle, pixel by pixel and, per
 *         arm, by total weight and by the arc between weighted centroids.
 * @param got Route output, white on black.
 * @param want Oracle weights.
 * @return The discrepancy. */
inline PointRouteError point_route_error(const std::vector<Pixel> &got,
                                         const std::vector<float> &want) {
  constexpr int W = 288, H = 144;
  PointRouteError error;
  std::array<math::Vector, 4> centroid{};
  std::array<float, 4> mass{};
  for (int y = 0; y < H; ++y)
    for (int x = 0; x < W; ++x) {
      const size_t i = size_t(y) * W + x;
      const float g = got[i].r / 65535.0f;
      error.weight = fmaxf(error.weight, fabsf(g - want[i]));
      const math::Vector v = math::pixel_to_vector<W, H>(x, y);
      const int arm = x < W / 2 ? 0 : 2;
      centroid[arm] = centroid[arm] + v * g;
      mass[arm] += g;
      centroid[arm + 1] = centroid[arm + 1] + v * want[i];
      mass[arm + 1] += want[i];
    }
  for (int arm : {0, 2}) {
    error.mass = fmaxf(error.mass, fabsf(mass[arm] - mass[arm + 1]));
    if (mass[arm] > 0.05f && mass[arm + 1] > 0.05f)
      error.arc =
          fmaxf(error.arc, math::angle_between(centroid[arm].normalized(),
                                               centroid[arm + 1].normalized()) /
                               math::RADIANS_PER_COLUMN<W>);
  }
  return error;
}

/** @brief Counts passes missing within one column of their oracle support.
 * @param passes Continuous crossings of the reference motion.
 * @param got Route output, white on black.
 * @param want Independent per-column oracle weights.
 * @return Number of missing passes and number with measurable support. */
inline std::pair<size_t, size_t>
point_route_missing_passes(const std::vector<TruePass> &passes,
                           const std::vector<Pixel> &got,
                           const std::vector<float> &want) {
  constexpr int W = 288, H = 144;
  std::array<float, W> oracle_mass{};
  for (int y = 0; y < H; ++y)
    for (int x = 0; x < W; ++x)
      oracle_mass[x] += want[y * W + x];

  std::vector<float> expected(passes.size());
  std::vector<bool> lit(passes.size());
  for (int x = 0; x < W; ++x) {
    const float time = Spacetime::SamplingSurface<W>::time(x);
    size_t nearest = passes.size();
    double distance = std::numeric_limits<double>::infinity();
    for (size_t i = 0; i < passes.size(); ++i) {
      if (math::wrap(passes[i].arm, 2) != x / (W / 2))
        continue;
      const double delta = std::abs(passes[i].time - time);
      if (delta < distance) {
        distance = delta;
        nearest = i;
      }
    }
    if (nearest == passes.size())
      continue;
    expected[nearest] += oracle_mass[x];
    const int first = x / (W / 2) * (W / 2);
    const int last = first + W / 2 - 1;
    const float nearby = oracle_mass[x] + oracle_mass[std::max(x - 1, first)] +
                         oracle_mass[std::min(x + 1, last)];
    if (nearby > 0.0f)
      for (int y = 0; y < H && !lit[nearest]; ++y)
        lit[nearest] = got[y * W + x].r != 0;
  }
  size_t missing = 0;
  size_t measurable = 0;
  for (size_t i = 0; i < passes.size(); ++i) {
    if (expected[i] > 0.01f) {
      ++measurable;
      missing += !lit[i];
    }
  }
  return {missing, measurable};
}

/** @brief The polar pass check rejects an omitted same-arm pass. */
inline void test_point_route_oracle_rejects_missing_pass() {
  constexpr int W = 288, H = 144;
  const float heading = 0.4f * math::PI_F;
  const auto closest = math::pixel_to_vector<W, H>(0.0f, 2.0f);
  const float chord_height = closest.y / std::hypot(closest.x, closest.z);
  const auto position = [&](float t) {
    const float offset = 10.0f * (t - 0.5f);
    return math::Vector{cosf(heading) - sinf(heading) * offset, chord_height,
                        sinf(heading) + cosf(heading) * offset}
        .normalized();
  };
  const auto passes = point_route_true_passes(position);
  HS_EXPECT_EQ(passes.size(), size_t{2});
  if (passes.size() != 2)
    return;
  HS_EXPECT_EQ(passes[0].arm, passes[1].arm);
  const auto want = point_route_oracle(position, 1.0f);
  std::vector<Pixel> got(want.size());
  for (size_t i = 0; i < got.size(); ++i)
    got[i].r = static_cast<uint16_t>(lroundf(want[i] * 65535.0f));
  const auto [complete_missing, complete_measurable] =
      point_route_missing_passes(passes, got, want);
  HS_EXPECT_EQ(complete_measurable, size_t{2});
  HS_EXPECT_EQ(complete_missing, size_t{0});
  const double split = 0.5 * (passes[0].time + passes[1].time);
  for (size_t i = 0; i < got.size(); ++i) {
    const int x = static_cast<int>(i % W);
    if (Spacetime::SamplingSurface<W>::time(x) > split)
      got[i] = {};
  }
  const auto [missing, measurable] =
      point_route_missing_passes(passes, got, want);
  HS_EXPECT_EQ(measurable, size_t{2});
  HS_EXPECT_EQ(missing, size_t{1});
}

/** @brief Straight and midpoint-captured points match their per-column motion
 *         oracles across the frame, arm cut and poles.
 * @details Away from the poles, per-pixel weight differences are bounded.
 * Near a pole, columns are a small fraction of a pixel of arc, so the
 * comparison checks occupied pass support, each arm's weighted centroid
 * in arc, and total weight;
 * a point moving with or against the sweep at a speed comparable to the arm's
 * is lit by more or fewer than two columns of the oracle there. */
inline void test_point_route_matches_column_oracle() {
  Spacetime::geometry_counters = {};
  constexpr int W = 288;
  hs_test::StubEffect effect(W, 144);
  Canvas canvas(effect);
  const math::Vector tilted = math::Vector(0.3f, 1.0f, -0.2f).normalized();
  std::array<int, 3> passes{};
  PointRouteError interior, rapid, cut, polar;
  float polar_min_mass = 65535.0f;
  int polar_passes = 0;
  size_t polar_measurable = 0;
  auto check = [&](const PointRoutePath &path, PointRouteError &worst,
                   bool measure_mass = false) {
    const math::Vector start = path.at(0.0f), end = path.at(1.0f);
    const math::Vector offset = path.at(0.5f) - (start + end) * 0.5f;
    for (bool curved : {false, true}) {
      const auto position = [&](float t) {
        return (start + (end - start) * t +
                (curved ? offset * (4.0f * t * (1.0f - t)) : math::Vector{}))
            .normalized();
      };
      const auto want = point_route_oracle(position, 1.0f);
      const auto got = point_route_render(canvas, path, 1.0f,
                                          (end - start).magnitude(), curved);
      const PointRouteError e = point_route_error(got, want);
      worst.weight = fmaxf(worst.weight, e.weight);
      worst.arc = fmaxf(worst.arc, e.arc);
      worst.mass = fmaxf(worst.mass, e.mass);
      if (curved) {
        const auto rotational =
            point_route_oracle([&](float t) { return path.at(t); }, 1.0f);
        const PointRouteError rotation_error =
            point_route_error(got, rotational);
        worst.weight = fmaxf(worst.weight, rotation_error.weight);
        worst.arc = fmaxf(worst.arc, rotation_error.arc);
        worst.mass = fmaxf(worst.mass, rotation_error.mass);
      }
      if (measure_mass) {
        const auto truth = point_route_true_passes(position);
        if (truth.empty())
          continue;
        const auto [missing, measurable] =
            point_route_missing_passes(truth, got, want);
        polar_measurable += measurable;
        HS_EXPECT_EQ(missing, size_t{0});
        float mass = 0.0f;
        for (const Pixel &pixel : got)
          mass += pixel.r / 65535.0f;
        ++polar_passes;
        polar_min_mass = fminf(polar_min_mass, mass);
        HS_EXPECT_GT(mass, 0.01f);
      }
    }
  };
  hs::Pcg32 state(17u);
  for (int i = 0; i < 400; ++i) {
    const float x = rand_uniform(state, 0.0f, float(W));
    const float y = rand_uniform(state, 16.0f, 128.0f);
    const float heading = rand_uniform(state, 0.0f, math::TWO_PI_F);
    for (float spin : {0.0f, 0.02f}) {
      for (float angle : {0.0134f, 0.04f})
        check(point_route_path(x, y, heading, angle, spin, tilted), interior);
      check(point_route_path(x, y, heading, 0.18f, spin, tilted), rapid);
    }
  }
  // Motion along the azimuth across both arm cuts, with and against the
  // sweep: zero, one and two passes.
  for (float base : {143.0f, 287.0f})
    for (float offset = -2.5f; offset <= 2.5f; offset += 0.125f)
      for (float columns : {-2.5f, -1.0f, -0.3f, 0.3f, 1.0f, 2.5f}) {
        const float x = std::fmod(base + offset + float(W), float(W));
        const PointRoutePath path = point_route_path(
            x, 71.7f, 0.0f, columns * math::RADIANS_PER_COLUMN<W>, 0.0f,
            tilted);
        ++passes[std::min(
            point_route_true_passes([&](float t) { return path.at(t); }).size(),
            size_t{2})];
        check(path, cut);
      }
  for (int i = 0; i < 400; ++i) {
    const float x = rand_uniform(state, 0.0f, float(W));
    const float row = rand_uniform(state, 0.5f, 8.0f);
    const float y = (i & 1) ? row : 143.0f - row;
    const float heading = rand_uniform(state, 0.0f, math::TWO_PI_F);
    for (float angle : {0.0134f, 0.04f}) {
      const auto path = point_route_path(x, y, heading, angle, 0.01f, tilted);
      check(path, polar, true);
    }
  }
  std::printf("  polar point passes=%d minimum route mass=%.9f\n", polar_passes,
              polar_min_mass);
  HS_EXPECT_GT(polar_passes, 0);
  HS_EXPECT_GT(polar_measurable, size_t{0});
  std::printf("  point route oracle (weight/arc/mass): interior %.4f/%.4f/%.4f "
              "rapid %.4f/%.4f/%.4f cut %.4f/%.4f/%.4f polar %.4f/%.4f/%.4f "
              "cut passes 0/1/2=%d/%d/%d\n",
              interior.weight, interior.arc, interior.mass, rapid.weight,
              rapid.arc, rapid.mass, cut.weight, cut.arc, cut.mass,
              polar.weight, polar.arc, polar.mass, passes[0], passes[1],
              passes[2]);
  HS_EXPECT_GT(passes[0], 0);
  HS_EXPECT_GT(passes[1], 0);
  HS_EXPECT_GT(passes[2], 0);
  HS_EXPECT_LE(interior.weight, 0.1f);
  HS_EXPECT_LE(interior.arc, 0.06f);
  HS_EXPECT_LE(interior.mass, 0.08f);
  HS_EXPECT_GT(Spacetime::geometry_counters.point_small_chords, 0u);
  HS_EXPECT_LE(rapid.weight, 0.2f);
  HS_EXPECT_LE(rapid.arc, 0.12f);
  HS_EXPECT_LE(rapid.mass, 0.08f);
  HS_EXPECT_LE(cut.weight, 0.04f);
  HS_EXPECT_LE(cut.mass, 0.04f);
  HS_EXPECT_LE(polar.arc, 0.2f);
  HS_EXPECT_LE(polar.mass, 1.0f);
}

/** @brief Captured polar curves retain their independently sampled support. */
inline void test_point_route_curved_poles_preserve_support() {
  constexpr int W = 288, H = 144;
  struct Case {
    float x, y, heading;
  };
  const Case CASES[] = {{177.752762f, 1.15020704f, 4.37689495f},
                        {153.5625f, 141.378403f, 1.76257789f}};
  const auto tilted = math::Vector(0.3f, 1.0f, -0.2f).normalized();
  hs_test::StubEffect effect(W, H);
  Canvas canvas(effect);
  for (const auto &entry : CASES) {
    const auto path =
        point_route_path(entry.x, entry.y, entry.heading, 0.04f, 0.01f, tilted);
    const auto start = path.at(0.0f), end = path.at(1.0f);
    const auto offset = path.at(0.5f) - (start + end) * 0.5f;
    const auto position = [&](float t) {
      return (start + (end - start) * t + offset * (4.0f * t * (1.0f - t)))
          .normalized();
    };
    const auto want = point_route_oracle(position, 1.0f);
    const auto got =
        point_route_render(canvas, path, 1.0f, (end - start).magnitude(), true);
    float expected_mass = 0.0f, actual_mass = 0.0f;
    for (size_t i = 0; i < want.size(); ++i) {
      expected_mass += want[i];
      actual_mass += got[i].r / 65535.0f;
    }
    HS_EXPECT_GT(expected_mass, 0.01f);
    HS_EXPECT_GT(actual_mass, 0.01f);
    const auto error = point_route_error(got, want);
    HS_EXPECT_LE(error.arc, 0.2f);
    HS_EXPECT_LE(error.mass, 1.0f);
  }
}

/** @brief The clip gate drops only points that write no visible tap: a
 *         clipped render equals the unclipped one inside the clip, timed and
 *         still, and the still route equals a plain projected splat. */
inline void test_point_route_gate_keeps_visible_taps() {
  constexpr int W = 288, H = 144;
  const math::Vector tilted = math::Vector(0.3f, 1.0f, -0.2f).normalized();
  hs::Pcg32 state(5u);
  std::vector<PointRoutePath> paths;
  for (int i = 0; i < 3000; ++i) {
    const float x = rand_uniform(state, 0.0f, float(W));
    const float y = rand_uniform(state, 0.0f, float(H - 1));
    const float theta = rand_uniform(state, 0.0f, math::TWO_PI_F);
    const float extent = rand_uniform(state, 0.0f, 0.06f);
    const float bend = rand_uniform(state, 0.0f, 0.03f);
    paths.push_back(point_route_path(x, y, theta, extent, bend, tilted));
  }
  // Every path into one frame through the route, or through a plain
  // projected splat at t = 1.
  std::vector<uint8_t> visible(size_t(W) * H);
  auto render = [&](const std::array<int, 4> *clip, bool plain) {
    hs_test::StubEffect effect(W, H);
    if (clip)
      effect.set_clip((*clip)[0], (*clip)[1], (*clip)[2], (*clip)[3]);
    const ClipRegion &region = effect.clip();
    for (int y = 0; y < H; ++y)
      for (int x = 0; x < W; ++x)
        visible[size_t(y) * W + x] =
            region.contains_y(y) && !region.x_clip().clipped(x);
    std::vector<Pixel> frame;
    {
      Canvas canvas(effect);
      std::fill_n(canvas.data(), W * H, Pixel{});
      Filter::Screen::DirectAntiAliasSink<W, H> sink;
      sink.prepare(canvas);
      Plot::PointRoute<W, H> route;
      for (const PointRoutePath &path : paths) {
        const math::Vector end = path.at(1.0f);
        const Pixel WHITE(65535, 65535, 65535);
        if (plain) {
          sink.plot(canvas, end, WHITE, 0.0f, 0.7f);
          continue;
        }
        route.prepare(canvas, (end - path.at(0.0f)).magnitude());
        route.plot(
            sink, canvas, end, [&] { return path.at(0.0f); },
            [&] { return Color4(WHITE, 0.7f); });
      }
      frame.assign(canvas.data(), canvas.data() + W * H);
    }
    return frame;
  };
  const std::array<std::array<int, 4>, 6> CLIPS = {{{36, 72, 0, 144},
                                                    {72, 108, 144, 288},
                                                    {0, 36, 144, 288},
                                                    {108, 144, 0, 144},
                                                    {50, 51, 100, 101},
                                                    {0, 144, 30, 250}}};
  int drawn = 0;
  for (bool timed : {true, false}) {
    const ScopedTemporalSampling sampling(timed);
    const std::vector<Pixel> full = render(nullptr, false);
    for (const auto &clip : CLIPS) {
      const std::vector<Pixel> got = render(&clip, false);
      for (size_t i = 0; i < got.size(); ++i) {
        drawn += visible[i] && full[i].r > 0;
        HS_EXPECT_EQ(got[i], visible[i] ? full[i] : Pixel{});
      }
      if (!timed) {
        const std::vector<Pixel> plain = render(&clip, true);
        for (size_t i = 0; i < got.size(); ++i)
          HS_EXPECT_EQ(got[i], plain[i]);
      }
    }
  }
  HS_EXPECT_GT(drawn, 1000);
}

/** @brief A point whose color changes over the frame is shaded at each
 *         pass's own time, the time its column is lit. */
inline void test_point_route_shades_at_pass_time() {
  constexpr int W = 288, H = 144;
  const math::Vector tilted = math::Vector(0.3f, 1.0f, -0.2f).normalized();
  hs_test::StubEffect effect(W, H);
  Canvas canvas(effect);
  Filter::Screen::DirectAntiAliasSink<W, H> sink;
  sink.prepare(canvas);
  Plot::PointRoute<W, H> route;
  const auto stationary =
      math::pixel_to_vector<W, H>(W / 2 - 0.5f, static_cast<float>(H / 2));
  route.prepare(canvas, 0.0f);
  route.plot(
      sink, canvas, stationary, [&] { return stationary; },
      [](float t) { return Color4(Pixel(t > 0.5f ? 65535 : 0, 0, 0), 1.0f); });
  HS_EXPECT_GT(canvas(W / 2 - 1, H / 2).r, 0);
  HS_EXPECT_EQ(canvas(W / 2, H / 2).r, 0);
  hs::Pcg32 state(11u);
  int passes = 0;
  for (int i = 0; i < 500; ++i) {
    const float x = rand_uniform(state, 0.0f, float(W));
    const float y = rand_uniform(state, 24.0f, 120.0f);
    const float theta = rand_uniform(state, 0.0f, math::TWO_PI_F);
    const PointRoutePath path =
        point_route_path(x, y, theta, 0.02f, 0.01f, tilted);
    const math::Vector end = path.at(1.0f);
    route.prepare(canvas, (end - path.at(0.0f)).magnitude());
    route.plot(
        sink, canvas, end, [&] { return path.at(0.0f); },
        [&](float t) {
          ++passes;
          const float lit = Spacetime::SamplingSurface<W>::time(
              math::vector_to_pixel<W, H>(path.at(t)).x);
          // Passes reaching into the frame from an arm cut take its ends.
          const float gap = fabsf(lit - t);
          HS_EXPECT_LE(fminf(gap, 1.0f - gap), 0.02f);
          return Color4(Pixel(65535, 65535, 65535), 0.5f);
        });
  }
  HS_EXPECT_GT(passes, 400);
}

/** @brief A chained edge keeping a short lattice over the frame plots its
 *         lattice points before its end vertex; a longer one is left to the
 *         column walk. */
inline void test_steady_edge_plots_lattice_points() {
  constexpr int W = 288, H = 144;
  hs_test::StubEffect effect(W, H);
  Canvas canvas(effect);
  Filter::Screen::DirectAntiAliasSink<W, H> sink;
  sink.prepare(canvas);
  Plot::PointRoute<W, H> route;
  route.prepare(canvas, 0.02f);
  const auto turn = math::make_rotation(math::Y_AXIS, 0.01f);
  for (const float columns : {0.6f, 2.0f, 3.1f, 12.0f}) {
    HS_CONTEXT("columns x10", static_cast<int>(columns * 10.0f));
    const math::Vector ends[2] = {
        math::pixel_to_vector<W, H>(100.0f, 70.0f),
        math::pixel_to_vector<W, H>(100.0f + columns, 70.0f)};
    const math::Vector starts[2] = {math::rotate(ends[0], turn),
                                    math::rotate(ends[1], turn)};
    std::vector<float> fractions;
    const bool plotted = Plot::Mesh::plot_steady_edge<W, H>(
        route, sink, canvas, starts, ends, 4, [&](float s, float) {
          if (fractions.empty() || fractions.back() != s)
            fractions.push_back(s);
          return Color4(Pixel(65535, 65535, 65535), 0.5f);
        });
    Plot::GeodesicEdgeSampler arcs[2];
    const int lattice =
        Plot::EdgeWorldsheet::steady_lattice<W, H>(starts, ends, 4, arcs);
    HS_EXPECT_EQ(plotted, lattice != 0);
    HS_EXPECT_EQ(fractions.size(), static_cast<size_t>(lattice));
    for (size_t k = 0; k < fractions.size(); ++k)
      HS_EXPECT_NEAR(fractions[k], float(k) / float(lattice), 1e-6f);
    if (columns > 10.0f)
      HS_EXPECT_FALSE(plotted);
    if (columns < 1.0f)
      HS_EXPECT_TRUE(plotted);
  }
}

/** @brief Untimed steady shading reuses identical colors across passes;
 *         a dual-signature shader retains the timed overload. */
inline void test_steady_edge_untimed_shading_reuses_color() {
  constexpr int W = 288, H = 144;
  const ScopedTemporalSampling sampling(true);
  int once_calls = 0, timed_calls = 0, dual_once = 0, dual_timed = 0, lit = 0;
  /** @brief Tracks which shading signature the steady route selects. */
  struct DualShade {
    int &once;  ///< Untimed calls.
    int &timed; ///< Timed calls.
    /** @brief Counts an untimed sample. */
    Color4 operator()(float) const {
      ++once;
      return Color4(Pixel(65535, 32768, 16384), 0.3f);
    }
    /** @brief Counts a timed sample. */
    Color4 operator()(float, float) const {
      ++timed;
      return Color4(Pixel(65535, 32768, 16384), 0.3f);
    }
  };
  for (float column : {0.4f, 143.4f}) {
    const math::Vector ends[2] = {
        math::pixel_to_vector<W, H>(column, 45.3f),
        math::pixel_to_vector<W, H>(column + 2.1f, 46.2f)};
    const auto rotation =
        math::make_rotation(math::Vector(0.3f, 1.0f, 0.2f).normalized(), 0.02f);
    const math::Vector starts[2] = {math::rotate(ends[0], rotation),
                                    math::rotate(ends[1], rotation)};
    auto render = [&](auto shade) {
      hs_test::StubEffect effect(W, H);
      Canvas canvas(effect);
      std::fill_n(canvas.data(), W * H, Pixel{});
      Filter::Screen::DirectAntiAliasSink<W, H> sink;
      sink.prepare(canvas);
      Plot::PointRoute<W, H> route;
      route.prepare(canvas, 0.02f);
      HS_EXPECT_TRUE((Plot::Mesh::plot_steady_edge<W, H>(
          route, sink, canvas, starts, ends, 16, shade)));
      return std::vector<Pixel>(canvas.data(), canvas.data() + W * H);
    };
    const auto once = render([&](float) {
      ++once_calls;
      return Color4(Pixel(65535, 32768, 16384), 0.3f);
    });
    const auto timed = render([&](float, float) {
      ++timed_calls;
      return Color4(Pixel(65535, 32768, 16384), 0.3f);
    });
    const auto dual = render(DualShade{dual_once, dual_timed});
    for (size_t i = 0; i < once.size(); ++i) {
      HS_EXPECT_EQ(once[i], timed[i]);
      HS_EXPECT_EQ(dual[i], timed[i]);
      lit += once[i].r != 0 || once[i].g != 0 || once[i].b != 0;
    }
  }
  HS_EXPECT_GT(lit, 0);
  HS_EXPECT_GT(once_calls, 0);
  HS_EXPECT_LT(once_calls, timed_calls);
  HS_EXPECT_EQ(dual_once, 0);
  HS_EXPECT_GT(dual_timed, 0);
}

/** @brief A curved point entering the render rows survives polar rejection. */
inline void test_point_route_curved_cap_enters_clip() {
  constexpr int W = 288, H = 144;
  const ScopedTemporalSampling sampling(true);
  for (bool south : {false, true}) {
    hs_test::StubEffect effect(W, H);
    effect.set_clip(36, 108, 0, W);
    Canvas canvas(effect);
    std::fill_n(canvas.data(), W * H, Pixel{});
    Filter::Screen::DirectAntiAliasSink<W, H> sink;
    sink.prepare(canvas);
    Plot::PointRoute<W, H> route;
    const math::Vector end =
        math::pixel_to_vector<W, H>(72.0f, south ? 115.0f : 28.0f);
    const math::Vector middle =
        math::pixel_to_vector<W, H>(72.0f, south ? 93.0f : 50.0f);
    route.prepare(canvas, (middle - end).magnitude());
    route.plot(
        sink, canvas, end, [&] { return end; },
        [] { return Color4(Pixel(65535, 65535, 65535), 1.0f); }, middle - end);
    uint64_t energy = 0;
    for (int y = 36; y < 108; ++y)
      for (int x = 0; x < W; ++x)
        energy += canvas.data()[y * W + x].r;
    HS_EXPECT_GT(energy, 1000u);
  }
}

/** @brief A polar sample approaching the arm retains its complete AA support. */
inline void test_point_route_polar_sweep_support() {
  constexpr int W = 288, H = 144;
  if (!math::TrigLUT<W, H>::initialized)
    math::TrigLUT<W, H>::init();
  const ScopedTemporalSampling sampling(true);
  for (float velocity : {72.0f, 120.0f}) {
    std::vector<Pixel> actual;
    for (bool reference : {false, true}) {
      hs_test::StubEffect effect(W, H);
      Canvas canvas(effect);
      std::fill_n(canvas.data(), W * H, Pixel{});
      Filter::Screen::DirectAntiAliasSink<W, H> sink;
      sink.prepare(canvas);
      const Color4 color(Pixel(65535, 65535, 65535), 0.7f);
      if (reference) {
        for (int column = 0; column < W; ++column) {
          const float time = Spacetime::SamplingSurface<W>::time(column);
          sink.plot_column_at(canvas, {72.0f + velocity * (time - 0.5f), 0.0f},
                              column, color.color, 0.0f, color.alpha, time);
        }
        uint64_t energy = 0;
        for (int i = 0; i < W * H; ++i)
          energy += canvas.data()[i].r;
        HS_EXPECT_GT(energy, uint64_t{0});
        for (int i = 0; i < W * H; ++i)
          HS_EXPECT_LE(abs(int(actual[i].r) - int(canvas.data()[i].r)), 257);
      } else {
        Plot::PointRoute<W, H>::emit(sink, canvas, {{72.0f, 0.0f}, 0.5f}, color,
                                     velocity, 0.0f);
        actual.assign(canvas.data(), canvas.data() + W * H);
      }
    }
  }
}

/** @brief Positional geometry descriptors keep the source-position contract. */
inline void test_geometry_callback_aggregate_contract() {
  auto at = [](size_t, float) { return math::X_AXIS; };
  const Plot::GeometryCallback geometry{at, {}, false};
  HS_EXPECT_FALSE(geometry.source_positions);
  HS_EXPECT_FALSE(geometry.rigid_lattice);
  HS_EXPECT_EQ(geometry.capture_error, Plot::GeometryCallback{}.capture_error);
}

/** @brief Short-chord certificates imply the complete physical curvature bound. */
inline void test_point_route_small_chord_certificate() {
  constexpr int W = 288, H = 144;
  int accepted = 0, rejected = 0;
  for (float row :
       {0.1f, 0.5f, 2.0f, 5.0f, 20.0f, 50.0f, 70.0f, 100.0f, 130.0f, 143.9f})
    for (float heading : {0.0f, 0.5f, 1.57f})
      for (float angle :
           {0.0001f, 0.001f, 0.003f, 0.02f, 0.04f, 0.06f, 0.08f, 0.1f, 0.4f}) {
        const auto path =
            point_route_path(140.0f, row, heading, angle, 0.0f, math::Y_AXIS);
        const auto a = path.at(0.0f), b = path.at(1.0f);
        if (Plot::PointRoute<W, H>::small_chord(a, b)) {
          ++accepted;
          HS_EXPECT_LE((Plot::PointRoute<W, H>::projected_acceleration(a, b)),
                       0.16f);
        } else
          ++rejected;
      }
  const math::Vector equator(1.0f, 0.0f, 0.0f);
  const math::Vector turned(cosf(0.08f), 0.0f, sinf(0.08f));
  HS_EXPECT_TRUE((Plot::PointRoute<W, H>::small_chord(equator, turned)));
  HS_EXPECT_GT(accepted, 30);
  HS_EXPECT_GT(rejected, 30);
}

/** @brief Equator-cell speed bounds include the sine maximum between LUT rows. */
inline void test_point_route_physical_speed_covers_equator_cell() {
  const auto check = []<int W, int H>() {
    math::TrigLUT<W, H>::init();
    const float EQUATOR =
        math::DisplayGeometry<H>::phi_to_row(math::PI_F * 0.5f);
    const float expected =
        0.25f + math::TWO_PI_F * math::DisplayGeometry<H>::ROWS_PER_RADIAN / W;
    HS_EXPECT_NEAR((Plot::PointRoute<W, H>::physical_speed(
                       -1.0f, 0.25f, EQUATOR - 0.1f, EQUATOR + 0.1f)),
                   expected, 1e-6f);
    HS_EXPECT_NEAR((Plot::PointRoute<W, H>::physical_speed(
                       -1.0f, 0.25f, EQUATOR - 0.1f, EQUATOR - 0.05f)),
                   expected, 1e-6f);
  };
  check.template operator()<96, 20>();
  check.template operator()<288, 144>();
}

/** @brief Low-error interior pieces share one splat; arm cuts retain owned taps. */
inline void test_point_route_piece_tap_policy() {
  /** @brief Counts spatial splats and integer column taps. */
  struct Sink {
    int splats = 0; ///< Shared spatial samples.
    int taps = 0;   ///< Owned integer taps.
    /** @brief Counts a spatial sample. */
    void plot(Canvas &, float, float, const Pixel &, float, float) { ++splats; }
    /** @brief Counts an owned column tap. */
    void plot(Canvas &, int, int, const Pixel &, float, float) { ++taps; }
  };
  hs_test::StubEffect effect(288, 144);
  Canvas canvas(effect);
  math::TrigLUT<288, 144>::init();
  Sink sink;
  const Color4 color(Pixel(65535, 65535, 65535), 0.5f);
  Plot::PointRoute<288, 144>::emit(sink, canvas,
                                   {{100.5f, 70.0f}, 100.5f / 144}, color, 0.3f,
                                   0.1f, 0.25f, 0.9f);
  HS_EXPECT_EQ(sink.splats, 1);
  HS_EXPECT_EQ(sink.taps, 0);
  Plot::PointRoute<288, 144>::emit(sink, canvas, {{0.5f, 70.0f}, 0.5f / 144},
                                   color, 0.3f, 0.1f);
  HS_EXPECT_EQ(sink.splats, 1);
  HS_EXPECT_GT(sink.taps, 0);
}

/** @brief Hidden trajectories are rejected after capture and before solving. */
inline void test_point_route_culls_hidden_paths() {
  constexpr int W = 288, H = 144;
  const ScopedTemporalSampling sampling(true);
  for (const auto band :
       {std::array<int, 3>{0, 144, 154}, std::array<int, 3>{220, 260, 210},
        std::array<int, 3>{20, 260, 274}}) {
    hs_test::StubEffect effect(W, H);
    effect.set_clip(0, H, band[0], band[1]);
    Canvas canvas(effect);
    Filter::Screen::DirectAntiAliasSink<W, H> sink;
    sink.prepare(canvas);
    Plot::PointRoute<W, H> route;
    route.prepare(canvas, 0.5f);
    const auto a = math::pixel_to_vector<W, H>(float(band[2]), 70.0f);
    const auto b = math::pixel_to_vector<W, H>(float(band[2] + 1), 70.0f);
    unsigned captures = 0, shades = 0;
    Spacetime::geometry_counters = {};
    route.plot(
        sink, canvas, b,
        [&] {
          ++captures;
          return a;
        },
        [&] {
          ++shades;
          return Color4(Pixel(65535, 65535, 65535), 1.0f);
        });
    HS_EXPECT_EQ(captures, 1u);
    HS_EXPECT_EQ(shades, 0u);
    HS_EXPECT_EQ(Spacetime::geometry_counters.point_capture_solves, 0u);
  }
}

} // namespace plot_scan_tests
} // namespace hs_test
