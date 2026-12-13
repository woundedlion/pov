/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once
/** @file
 * @brief Temporal crossing captures against their analytic surface.
 */

#include "tests/plot_scan/fixture.h"
#include <numbers>
#include <utility>

namespace hs_test {
namespace plot_scan_tests {

/** @brief Quadratic captures meet their analytic column-time surface. */
inline void test_quadratic_screen_capture_meets_surface() {
  constexpr int W = 288;
  for (float arm : {0.0f, W / 2.0f})
    for (float velocity : {-30.0f, 0.0f, 30.0f, 120.0f})
      for (float curve : {-12.0f, 0.0f, 12.0f})
        for (float time : {0.1f, 0.33f, 0.6f, 0.9f}) {
          HS_CONTEXT("arm, velocity", std::llround(arm),
                     std::llround(velocity));
          HS_CONTEXT("curve, time x100", std::llround(curve),
                     std::llround(time * 100.0f));
          const float origin =
              arm + (W / 2.0f - velocity) * time - curve * time * (time - 1.0f);
          const float capture =
              Spacetime::quadratic_screen_time<W>(origin, velocity, curve, arm);
          HS_EXPECT_NEAR(capture, time, 1e-6f);
          const float position =
              origin + velocity * capture + curve * capture * (capture - 1.0f);
          HS_EXPECT_NEAR(position, arm + (W / 2.0f) * capture, 1e-4f);
        }
}

/** @brief An arm pass found by brute force. */
struct TruePass {
  double time; ///< Frame fraction.
  int arm;     ///< Branch whose column `(arm + time) W / 2` meets the track.
};

/**
 * @brief Arm passes of a column track by dense sampling and bisection.
 * @tparam W Canvas width.
 * @tparam Column Callable `double(double t)` giving the unwrapped column.
 * @param column The track.
 * @param t0,t1 Span to search.
 * @return Every root of `column(t) - (n + t) W / 2` over the span.
 */
template <int W, typename Column>
inline std::vector<TruePass> brute_force_passes(Column &&column, double t0,
                                                double t1) {
  constexpr double HALF = W / 2.0;
  constexpr int STEPS = 4096;
  std::vector<TruePass> passes;
  const auto relative = [&](double t) { return column(t) / HALF - t; };
  double lo_t = t0, lo = relative(t0);
  for (int i = 1; i <= STEPS; ++i) {
    const double hi_t = t0 + (t1 - t0) * i / STEPS;
    const double hi = relative(hi_t);
    for (int n = static_cast<int>(std::floor(std::min(lo, hi)));
         n <= static_cast<int>(std::floor(std::max(lo, hi))); ++n) {
      if (!((lo - n) * (hi - n) <= 0.0) || hi == n)
        continue;
      double a = lo_t, b = hi_t;
      for (int k = 0; k < 60; ++k) {
        const double mid = 0.5 * (a + b);
        if ((relative(a) - n) * (relative(mid) - n) <= 0.0)
          b = mid;
        else
          a = mid;
      }
      passes.push_back({0.5 * (a + b), n});
    }
    lo_t = hi_t;
    lo = hi;
  }
  return passes;
}

/**
 * @brief Collects a solver's passes.
 */
struct PassList {
  std::vector<Spacetime::Crossing> passes; ///< Emitted passes.
  /** @brief Records a pass.
   * @param pass The pass. */
  void operator()(const Spacetime::Crossing &pass) { passes.push_back(pass); }
};

/**
 * @brief Checks closed-form passes of a linear track against brute force.
 * @param x0,x1 Unwrapped columns at @p t0 and @p t1.
 * @param t0,t1 Span.
 * @param expected Number of passes.
 */
inline void check_linear_passes(float x0, float x1, float t0, float t1,
                                int expected) {
  constexpr int W = 288;
  HS_CONTEXT("track columns x100", std::llround(x0 * 100.0f),
             std::llround(x1 * 100.0f));
  HS_CONTEXT("span x100", std::llround(t0 * 100.0f), std::llround(t1 * 100.0f));
  PassList solved;
  Spacetime::crossings<W>(x0, x1, t0, t1, Spacetime::FrameEnds::NEITHER,
                          solved);
  const auto truth = brute_force_passes<W>(
      [&](double t) {
        return x0 + (static_cast<double>(x1) - x0) * (t - t0) / (t1 - t0);
      },
      t0, t1);
  HS_EXPECT_EQ(static_cast<int>(solved.passes.size()), expected);
  HS_EXPECT_EQ(static_cast<int>(truth.size()), expected);
  for (const TruePass &want : truth) {
    bool found = false;
    for (const Spacetime::Crossing &got : solved.passes)
      found =
          found || (got.arm == want.arm && fabs(got.time - want.time) < 2e-6 &&
                    fabs(t0 + (t1 - t0) * got.along - got.time) < 1e-6);
    HS_EXPECT_TRUE(found);
  }
}

/** @brief Linear tracks: zero, one and two passes, both arm cuts and partial
 *         spans match brute force. */
inline void test_arm_passes_match_brute_force() {
  check_linear_passes(40.0f, 42.0f, 0.0f, 1.0f, 1);
  check_linear_passes(200.0f, 190.0f, 0.0f, 1.0f, 1);
  // Moving with the sweep across the 143|144 cut: no arm passes it.
  check_linear_passes(143.5f, 145.5f, 0.0f, 1.0f, 0);
  // Against the sweep across 143|144: each arm passes it once.
  check_linear_passes(144.3f, 142.3f, 0.0f, 1.0f, 2);
  // The same across the 287|0 cut, unwrapped past the width.
  check_linear_passes(287.6f, 289.6f, 0.0f, 1.0f, 0);
  check_linear_passes(288.4f, 286.4f, 0.0f, 1.0f, 2);
  // Partial spans of x(t) = 100 + 4 t.
  check_linear_passes(101.0f, 103.0f, 0.25f, 0.75f, 1);
  check_linear_passes(100.0f, 102.0f, 0.0f, 0.5f, 0);
  check_linear_passes(102.0f, 104.0f, 0.5f, 1.0f, 1);
}

/** @brief Splat extensions emit a pass at the frame's start or end only when
 *         its column lies within a column of the frame. */
inline void test_arm_passes_extend_to_frame_ends() {
  constexpr int W = 288;
  PassList outruns;
  Spacetime::crossings<W>(10.0f, 100.0f, 0.0f, 0.5f, Spacetime::FrameEnds::BOTH,
                          outruns);
  HS_EXPECT_EQ(outruns.passes.size(), size_t{0});
  PassList without, with;
  Spacetime::crossings<W>(-0.5f, -0.3f, 0.0f, 1.0f, Spacetime::FrameEnds::END,
                          without);
  Spacetime::crossings<W>(-0.5f, -0.3f, 0.0f, 1.0f, Spacetime::FrameEnds::BOTH,
                          with);
  HS_EXPECT_EQ(static_cast<int>(without.passes.size()), 1);
  HS_EXPECT_EQ(static_cast<int>(with.passes.size()), 2);
  bool extended = false;
  for (const auto &pass : with.passes)
    extended = extended || (pass.arm == 0 && pass.time == 0.0f);
  HS_EXPECT_TRUE(extended);
  PassList far;
  Spacetime::crossings<W>(-1.5f, -1.3f, 0.0f, 1.0f, Spacetime::FrameEnds::BOTH,
                          far);
  for (const auto &pass : far.passes)
    HS_EXPECT_NE(pass.arm, 0);
  PassList no_end, with_end, past_end;
  Spacetime::crossings<W>(144.0f, 144.2f, 0.0f, 1.0f,
                          Spacetime::FrameEnds::START, no_end);
  Spacetime::crossings<W>(144.0f, 144.2f, 0.0f, 1.0f,
                          Spacetime::FrameEnds::BOTH, with_end);
  HS_EXPECT_SIZE_OR_RETURN(no_end.passes, 1);
  HS_EXPECT_EQ(no_end.passes[0].arm, 1);
  HS_EXPECT_EQ(no_end.passes[0].time, 0.0f);
  HS_EXPECT_EQ(with_end.passes.size(), size_t{2});
  bool end_extended = false;
  for (const auto &pass : with_end.passes)
    end_extended |= pass.arm == 0 && pass.time == 1.0f;
  HS_EXPECT_TRUE(end_extended);
  Spacetime::crossings<W>(144.0f, 145.5f, 0.0f, 1.0f,
                          Spacetime::FrameEnds::BOTH, past_end);
  for (const auto &pass : past_end.passes)
    HS_EXPECT_NE(pass.arm, 0);
}

/** @brief Reports an end pass at the lower branch's exact reach. */
inline void test_crossings_end_reach_boundary() {
  for (float reach : {0.0f, 1.0f}) {
    int count = 0;
    Spacetime::crossings<288>(
        200.0f, 144.0f + reach, 0.0f, 1.0f, Spacetime::FrameEnds::END,
        [&](const Spacetime::Crossing &pass) {
          if (pass.arm != 0)
            return;
          HS_EXPECT_EQ(pass.time, 1.0f);
          ++count;
        },
        reach);
    HS_EXPECT_EQ(count, 1);
  }
}

/** @brief Piecewise tracks emit each pass once, inner knots included. */
inline void test_piecewise_arm_passes_match_brute_force() {
  constexpr int W = 288;
  const float KNOTS[] = {10.0f, 12.0f, 9.0f};
  PassList solved;
  Spacetime::piecewise_crossings<W>(KNOTS, 3, Spacetime::FrameEnds::NEITHER,
                                    solved);
  const auto truth = brute_force_passes<W>(
      [&](double t) {
        return t < 0.5 ? 10.0 + 4.0 * t : 12.0 - 6.0 * (t - 0.5);
      },
      0.0, 1.0);
  HS_EXPECT_EQ(solved.passes.size(), truth.size());
  for (size_t i = 0; i < truth.size() && i < solved.passes.size(); ++i)
    HS_EXPECT_NEAR(solved.passes[i].time, static_cast<float>(truth[i].time),
                   2e-6f);
  // A pass exactly at the inner knot: x = 72 at t = 1/2 meets arm 0.
  const float THROUGH[] = {70.0f, 72.0f, 74.0f};
  PassList knot;
  Spacetime::piecewise_crossings<W>(THROUGH, 3, Spacetime::FrameEnds::NEITHER,
                                    knot);
  HS_EXPECT_EQ(static_cast<int>(knot.passes.size()), 1);
  PassList frame_end;
  Spacetime::piecewise_crossings<W>(THROUGH, 3, Spacetime::FrameEnds::END,
                                    frame_end);
  HS_EXPECT_SIZE_OR_RETURN(frame_end.passes, 1);
  const float STARTING[] = {71.0f, 71.5f, 72.0f};
  PassList frame_start;
  Spacetime::piecewise_crossings<W>(STARTING, 3, Spacetime::FrameEnds::START,
                                    frame_start);
  HS_EXPECT_SIZE_OR_RETURN(frame_start.passes, 1);
  const float LATER_KNOTS[] = {100.0f, 110.0f, 130.0f};
  PassList later;
  Spacetime::piecewise_crossings<W>(LATER_KNOTS, 3,
                                    Spacetime::FrameEnds::NEITHER, later);
  const auto later_truth = brute_force_passes<W>(
      [](double t) {
        return t < 0.5 ? 100.0 + 20.0 * t : 110.0 + 40.0 * (t - 0.5);
      },
      0.0, 1.0);
  HS_EXPECT_SIZE_OR_RETURN(later.passes, 1);
  HS_EXPECT_SIZE_OR_RETURN(later_truth, 1);
  HS_EXPECT_NEAR(later.passes[0].time, float(later_truth[0].time), 2e-6f);
  HS_EXPECT_NEAR(later.passes[0].along,
                 static_cast<float>((later_truth[0].time - 0.5) / 0.5), 2e-6f);
  HS_EXPECT_EQ(later.passes[0].arm, 0);
}

/** @brief An arm passing exactly through an inner knot is emitted once,
 *         whatever the knot column's rounding. */
inline void test_piecewise_inner_knot_pass_emitted_once() {
  constexpr int W = 288;
  constexpr float HALF = W / 2.0f;
  constexpr float SPEEDS[] = {-97.3f, -41.9f, -3.7f,  0.0f,
                              13.1f,  58.6f,  101.9f, 131.7f};
  float columns[8];
  for (int knots = 3; knots <= 8; ++knots) {
    const int pieces = knots - 1;
    for (int k = 1; k < pieces; ++k) {
      const float tk = static_cast<float>(k) / static_cast<float>(pieces);
      for (int arm = -3; arm <= 3; ++arm) {
        const float knot = (static_cast<float>(arm) + tk) * HALF;
        for (float before : SPEEDS)
          for (float after : SPEEDS) {
            for (int j = 0; j < knots; ++j) {
              const float t =
                  static_cast<float>(j) / static_cast<float>(pieces);
              columns[j] =
                  j == k ? knot : knot + (j < k ? before : after) * (t - tk);
            }
            int emitted = 0;
            Spacetime::piecewise_crossings<W>(
                columns, knots, Spacetime::FrameEnds::NEITHER,
                [&](const Spacetime::Crossing &pass) {
                  emitted += pass.arm == arm;
                });
            HS_EXPECT_EQ(emitted, 1);
          }
      }
    }
  }
}

/**
 * @brief Samples a unit-sphere path into a piecewise-linear unwrapped column.
 * @tparam W Canvas width.
 * @tparam Position Unit-sphere path callable.
 * @param position Path being sampled.
 * @param t0,t1 Time interval.
 * @param segments Number of straight pieces.
 * @param origin Nearest column at t0, selecting the initial wrap.
 * @return Callable returning the interpolated column at a time in the span.
 */
template <int W, typename Position>
inline auto sampled_column_track(const Position &position, double t0, double t1,
                                 int segments, double origin) {
  std::vector<double> samples;
  samples.reserve(segments + 1);
  double previous = origin;
  for (int i = 0; i <= segments; ++i) {
    const math::Vector p = position(t0 + (t1 - t0) * i / segments);
    double column =
        std::atan2(static_cast<double>(p.z), static_cast<double>(p.x)) *
        (W / (2.0 * std::numbers::pi));
    column += W * std::round((previous - column) / W);
    samples.push_back(column);
    previous = column;
  }
  return [samples = std::move(samples), t0, t1, segments](double t) {
    const double sample = (t - t0) / (t1 - t0) * segments;
    const int i = std::min(static_cast<int>(sample), segments - 1);
    return samples[i] + (samples[i + 1] - samples[i]) * (sample - i);
  };
}

/**
 * @brief Checks a modelled sphere track's passes against brute force.
 * @param exact Unit path over the span.
 * @param t0,t1 Span.
 * @param deviation Bound on the path's distance from its chord.
 * @param track Receives the model.
 * @return Whether the model holds.
 */
inline bool check_track_passes(const std::function<math::Vector(double)> &exact,
                               double t0, double t1, float deviation,
                               Spacetime::LongitudeTrack &track) {
  constexpr int W = 288;
  constexpr double HALF = W / 2.0;
  const math::Vector from = exact(t0), to = exact(t1);
  if (!Spacetime::model_track<W>(from, to, deviation,
                                 static_cast<float>(t1 - t0), track))
    return false;
  const auto track_column =
      sampled_column_track<W>(exact, t0, t1, 8192, track.origin);
  const auto truth = brute_force_passes<W>(track_column, t0, t1);
  PassList solved;
  Spacetime::track_crossings<W>(track, static_cast<float>(t0),
                                static_cast<float>(t1),
                                Spacetime::FrameEnds::BOTH, solved);
  const double window = track.guard / HALF;
  for (const TruePass &want : truth) {
    bool found = false;
    for (const auto &got : solved.passes)
      found = found ||
              (got.arm == want.arm && fabs(got.time - want.time) <= window);
    HS_CONTEXT("true pass arm, time x1e6", want.arm,
               std::llround(want.time * 1e6));
    HS_EXPECT_TRUE(found);
  }
  for (const auto &got : solved.passes) {
    bool found = false;
    for (const TruePass &want : truth)
      found = found ||
              (got.arm == want.arm && fabs(got.time - want.time) <= window);
    // A pass with no true counterpart is a splat extension at a span end.
    found = found || got.time - t0 <= window || t1 - got.time <= window;
    HS_CONTEXT("solved pass arm, time x1e6", got.arm,
               std::llround(got.time * 1e6));
    HS_EXPECT_TRUE(found);
  }
  return true;
}

/** @brief The linear longitude model's guard bounds every true pass of
 *         rotating points, across arm cuts and partial spans. */
inline void test_model_track_guard_bounds_true_passes() {
  const auto receding = [](double t) {
    const double u = t / 0.1;
    const double offset = 13.3 * std::min(u / 0.05, (1.0 - u) / 0.95);
    const float angle = static_cast<float>(276.0 - 6.0 * u + offset) *
                        math::RADIANS_PER_COLUMN<288>;
    return math::Vector(cosf(angle), 0, sinf(angle));
  };
  Spacetime::LongitudeTrack partial;
  HS_EXPECT_TRUE(check_track_passes(receding, 0.0, 0.1, 0.30f, partial));
  for (const float start_column : {0.3f, 40.0f, 143.6f, 144.4f, 287.7f}) {
    for (const float height : {-0.6f, 0.0f, 0.4f, 0.85f}) {
      for (const float angle : {-0.06f, -0.01f, 0.004f, 0.03f, 0.08f}) {
        for (const float tilt : {0.0f, 0.7f}) {
          const float theta = start_column * math::TWO_PI_F / 288.0f;
          const float r = sqrtf(1.0f - height * height);
          const math::Vector p0(r * cosf(theta), height, r * sinf(theta));
          const math::Vector axis =
              math::Vector(sinf(tilt), cosf(tilt), 0.0f).normalized();
          const std::function<math::Vector(double)> exact = [&](double t) {
            return math::rotate(
                p0, math::make_rotation(axis, angle * static_cast<float>(t)));
          };
          for (const auto &span :
               {std::pair{0.0, 1.0}, std::pair{0.25, 0.75}}) {
            HS_CONTEXT("start column x10, height x100",
                       std::llround(start_column * 10.0f),
                       std::llround(height * 100.0f));
            HS_CONTEXT("angle x1000, tilt x10", std::llround(angle * 1000.0f),
                       std::llround(tilt * 10.0f));
            HS_CONTEXT("span x100", std::llround(span.first * 100.0),
                       std::llround(span.second * 100.0));
            const float deviation =
                Spacetime::PathBound::rotation(
                    angle * static_cast<float>(span.second - span.first))
                    .chord_error();
            Spacetime::LongitudeTrack track;
            HS_EXPECT_TRUE(check_track_passes(exact, span.first, span.second,
                                              deviation, track));
          }
        }
      }
    }
  }
}

/** @brief Near a pole the model refuses a track it cannot bound, and a fast
 *         high-latitude track it refuses whole holds in two closed-form
 *         pieces. */
inline void test_model_track_splits_or_refuses_near_poles() {
  constexpr int W = 288;
  const math::Vector near_pole =
      math::Vector(0.02f, 0.999f, 0.03f).normalized();
  const float OVER = 0.08f;
  const math::Vector over_end =
      math::rotate(near_pole, math::make_rotation(math::X_AXIS, OVER));
  Spacetime::LongitudeTrack track;
  HS_EXPECT_FALSE(Spacetime::model_track<W>(
      near_pole, over_end, Spacetime::PathBound::rotation(OVER).chord_error(),
      1.0f, track));
  // A fast spin at high latitude: refused whole, modelled in halves.
  const float HEIGHT = 0.97f, ANGLE = 1.3f;
  const float r = sqrtf(1.0f - HEIGHT * HEIGHT);
  const math::Vector p0(r, HEIGHT, 0.0f);
  const std::function<math::Vector(double)> spin = [&](double t) {
    return math::rotate(
        p0, math::make_rotation(math::Y_AXIS, ANGLE * static_cast<float>(t)));
  };
  HS_EXPECT_FALSE(Spacetime::model_track<W>(
      spin(0.0), spin(1.0),
      Spacetime::PathBound::rotation(ANGLE, r).chord_error(), 1.0f, track));
  const float half_deviation =
      Spacetime::PathBound::rotation(0.5f * ANGLE, r).chord_error();
  HS_EXPECT_TRUE(check_track_passes(spin, 0.0, 0.5, half_deviation, track));
  HS_EXPECT_TRUE(check_track_passes(spin, 0.5, 1.0, half_deviation, track));
}

} // namespace plot_scan_tests
} // namespace hs_test
