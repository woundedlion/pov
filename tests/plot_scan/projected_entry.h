/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once
/** @file
 * @brief Timed projected entries bypass world stages and retain tap timing.
 */

#include "tests/plot_scan/fixture.h"

namespace hs_test {
namespace plot_scan_tests {

/** @brief Work counts from a diagnostic temporal world stage. */
struct RigidWorkCounts {
  int world = 0; /**< World evaluations. */
};

/** @brief Instrumented rigid temporal stage. */
struct CountedTemporalWorld : Filter::Is3D {
  static constexpr bool rigid_world_transform =
      true; /**< Control-safe transform. */
  static constexpr bool has_temporal_motion =
      true;                /**< Varies during the frame. */
  RigidWorkCounts *counts; /**< Borrowed operation counters. */
  /** @brief Binds operation counters.
   * @param counts World transform counters. */
  explicit CountedTemporalWorld(RigidWorkCounts &counts) : counts(&counts) {}
  /** @brief Bounds the frame's angular motion.
   * @return Rotation angle in radians. */
  float sweep_arc() const { return 0.01f; }
  /** @brief Evaluates the world transform at a frame fraction.
   * @param p Source position.
   * @param t Frame fraction.
   * @return Position rotated about the Y axis. */
  math::Vector at_time(const Canvas &, const math::Vector &p, float t) const {
    ++counts->world;
    return math::rotate(p, math::make_rotation(math::Y_AXIS, 0.01f * t));
  }
  /** @brief Emits the endpoint transform.
   * @tparam Pass Downstream callback type.
   * @param p Source position.
   * @param color Sample color.
   * @param age Sample age.
   * @param alpha Sample opacity.
   * @param pass Receives the transformed sample. */
  template <typename Pass>
  void plot(const math::Vector &p, const Pixel &color, float age, float alpha,
            Pass &&pass) const {
    ++counts->world;
    pass(math::rotate(p, math::make_rotation(math::Y_AXIS, 0.01f)), color, age,
         alpha);
  }
  /** @brief Emits a transform at the supplied time.
   * @tparam Pass Downstream callback type.
   * @param cv Target canvas.
   * @param p Source position.
   * @param color Sample color.
   * @param age Sample age.
   * @param alpha Sample opacity.
   * @param t Frame fraction.
   * @param pass Receives the transformed sample. */
  template <typename Pass>
  void plot_at(Canvas &cv, const math::Vector &p, const Pixel &color, float age,
               float alpha, float t, Pass &&pass) const {
    pass(at_time(cv, p, t), color, age, alpha);
  }
  /** @brief Forwards a source-edge visibility test.
   * @tparam Forward Edge predicate type.
   * @param a,b Source edge endpoints.
   * @param basis Optional edge basis.
   * @param forward Downstream predicate.
   * @return The predicate's result. */
  template <typename Forward>
  bool cull_edge(const math::Vector &a, const math::Vector &b,
                 const math::Basis *basis, Forward &&forward) const {
    return forward(a, b, basis);
  }
};

/** @brief One post-AA sample retained by the projected-entry fixture. */
struct ProjectedTap {
  float x,     ///< Screen column.
      y;       ///< Screen row.
  Pixel color; ///< Sample color.
  float age,   ///< Sample age.
      alpha;   ///< Sample opacity.
};

/** @brief Records samples after screen filtering. */
struct ProjectedTapRecorder : Filter::Is2D {
  std::vector<ProjectedTap> *taps; /**< Borrowed output. */
  /** @brief Binds the destination sample list.
   * @param taps Output sample list. */
  explicit ProjectedTapRecorder(std::vector<ProjectedTap> &taps)
      : taps(&taps) {}
  /** @brief Records a filtered screen sample.
   * @tparam Pass Downstream callback type.
   * @param x,y Screen coordinates.
   * @param color Sample color.
   * @param age Sample age.
   * @param alpha Sample opacity. */
  template <typename Pass>
  void plot(float x, float y, const Pixel &color, float age, float alpha,
            Pass &&) {
    taps->push_back({x, y, color, age, alpha});
  }
};

/** @brief Projected typed and erased entries bypass world stages and retain tap timing. */
inline void test_timed_projected_entry_bypasses_world() {
  constexpr int W = 288, H = 144;
  size_t expected_taps = 0;
  for (bool erased : {false, true})
    for (float column : {40.3f, 143.6f, 287.6f})
      for (float time : {0.0f, 1.0f}) {
        HS_CONTEXT("erased, column x10", static_cast<int>(erased),
                   std::llround(column * 10.0f));
        HS_CONTEXT("time", std::llround(time));
        StubEffect effect(W, H);
        Canvas canvas(effect);
        RigidWorkCounts counts;
        std::vector<ProjectedTap> actual, expected;
        Pipeline<W, H, CountedTemporalWorld, Filter::Screen::AntiAlias<W, H>,
                 ProjectedTapRecorder>
            pipeline(CountedTemporalWorld(counts),
                     Filter::Screen::AntiAlias<W, H>{},
                     ProjectedTapRecorder(actual));
        PipelineRef ref(pipeline, Spacetime::Timed{});
        const Pixel COLOR(111, 222, 333);
        Filter::Screen::AntiAlias<W, H> aa;
        aa.plot_at(
            column, 45.1f, COLOR, 9.0f, 0.7f, time,
            [&](float x, float y, const Pixel &c, float age, float alpha) {
              expected.push_back({x, y, c, age, alpha});
            });
        expected_taps += expected.size();
        counts.world = 0;
        const math::PixelCoords point{column, 45.1f};
        const float landed =
            erased
                ? ref.plot_projected_at(canvas, point, COLOR, 9.0f, 0.7f, time)
                : pipeline.plot_projected_at(canvas, point, COLOR, 9.0f, 0.7f,
                                             time);
        HS_EXPECT_NEAR(landed, column, 0.0f);
        HS_EXPECT_EQ(counts.world, 0);
        HS_EXPECT_EQ(actual.size(), expected.size());
        for (size_t i = 0; i < std::min(actual.size(), expected.size()); ++i) {
          HS_EXPECT_NEAR(actual[i].x, expected[i].x, 0.0f);
          HS_EXPECT_NEAR(actual[i].y, expected[i].y, 0.0f);
          HS_EXPECT_EQ(actual[i].color.r, expected[i].color.r);
          HS_EXPECT_EQ(actual[i].color.g, expected[i].color.g);
          HS_EXPECT_EQ(actual[i].color.b, expected[i].color.b);
          HS_EXPECT_NEAR(actual[i].age, expected[i].age, 0.0f);
          HS_EXPECT_NEAR(actual[i].alpha, expected[i].alpha, 0.000002f);
        }
      }
  HS_EXPECT_GT(expected_taps, size_t{0});
}

} // namespace plot_scan_tests
} // namespace hs_test
