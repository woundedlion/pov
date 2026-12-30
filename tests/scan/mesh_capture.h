/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file mesh_capture.h
 * @brief Mesh deformation capture and column-window replay tests. */

#include "core/render/spacetime/crossing.h"
#include "tests/scan/context.h"
#include "tests/scan/column_basis.h"

namespace hs_test::scan_tests {

/**
 * @brief Renders a mesh draw under a held column basis into a fresh stub
 *        frame, optionally clipped to a column band.
 * @tparam W Canvas width.
 * @tparam H Canvas height.
 * @param clip_begin First column the clip admits.
 * @param clip_end One past the last column the clip admits.
 * @param draw Callable `(Pipeline<W, H> &, Canvas &)`.
 * @return Displayed frame.
 */
template <int W, int H, typename DrawFn>
inline std::vector<Pixel> render_window_frame(int clip_begin, int clip_end,
                                              DrawFn &&draw) {
  return render_column_basis<W, H>(
      BasisMotion{},
      [&](Pipeline<W, H> &pipeline, Canvas &canvas, const auto &) {
        draw(pipeline, canvas);
      },
      BasisClip{clip_begin, clip_end}, true);
}

/** @brief Capture fractions keep the branch nearest each window centre, across
 *  the arm boundary too. */
inline void test_mesh_capture_unwrap() {
  HS_EXPECT_NEAR(Scan::unwrap_capture(0.51f, 0.25f), 0.51f, 1e-6f);
  HS_EXPECT_NEAR(Scan::unwrap_capture(0.49f, 0.75f), 0.49f, 1e-6f);
  HS_EXPECT_NEAR(Scan::unwrap_capture(0.99f, 0.25f), -0.01f, 1e-6f);
  HS_EXPECT_NEAR(Scan::unwrap_capture(0.01f, 0.75f), 1.01f, 1e-6f);
}

/** @brief Window interval rejection and run clipping match column membership. */
inline void test_capture_window_runs() {
  constexpr int W = 16;
  for (int begin = 0; begin < W / 2; ++begin)
    for (int end = begin + 1; end <= W / 2; ++end) {
      const Spacetime::TimeWindow window{begin, end, true};
      for (int a = -W; a < 2 * W; ++a)
        for (int length = 0; length <= W; ++length) {
          const std::array<SDF::Interval, 1> intervals{
              SDF::Interval{float(a), float(a + length)}};
          bool expected = false;
          for (int k = 0; k < std::max(length, 1); ++k) {
            const int x = ((a + k) % W + W) % W;
            expected |= x % (W / 2) >= begin && x % (W / 2) < end;
          }
          HS_EXPECT_EQ(Scan::intervals_meet_window<W>(intervals, window),
                       expected);
        }
      for (int a = 0; a < W; ++a)
        for (int b = a + 1; b <= W; ++b) {
          Scan::ColumnRun runs[3];
          runs[0] = {a, b};
          const size_t count = Scan::window_runs<W, 3>(runs, 1, window);
          for (int x = 0; x < W; ++x) {
            int visits = 0;
            for (size_t i = 0; i < count; ++i)
              visits += x >= runs[i].first && x < runs[i].second;
            HS_EXPECT_EQ(visits, int(x >= a && x < b && x % (W / 2) >= begin &&
                                     x % (W / 2) < end));
          }
        }
    }

  for (int shift : {0, -W / 2, W / 2})
    for (int begin = 0; begin <= W / 2; ++begin)
      for (int end = begin; end <= W / 2; ++end) {
        const Spacetime::TimeWindow window{begin + shift, end + shift, true};
        constexpr std::array<Scan::ColumnRun, 4> INPUT{
            {{0, 1}, {2, 8}, {8, 10}, {12, 16}}};
        const auto check = [&]<bool ARM_SPLIT>() {
          auto runs = INPUT;
          const size_t count = Scan::window_runs<W, INPUT.size(), ARM_SPLIT>(
              runs.data(), runs.size(), window);
          for (int x = 0; x < W; ++x) {
            bool source = false;
            for (const auto &run : INPUT)
              source |= x >= run.first && x < run.second;
            bool admitted = false;
            for (const int arm : {0, W / 2})
              admitted |= x >= begin + shift + arm && x < end + shift + arm;
            int visits = 0;
            for (size_t i = 0; i < count; ++i)
              visits += x >= runs[i].first && x < runs[i].second;
            HS_EXPECT_EQ(visits, int(source && admitted));
          }
        };
        check.template operator()<false>();
        check.template operator()<true>();
      }
}

/** @brief Whole-face window rejection retains both arms and inactive windows. */
inline void test_capture_window_faces() {
  constexpr int W = 96, H = 48;
  const ClipRegion CLIP{0, H, 0, W, 0, W, H};
  const uint16_t INDICES[] = {0, 1, 2};
  ScratchScope guard(scratch_arena_a);
  auto *storage = Scan::new_face_storage(scratch_arena_a);
  for (float arm : {0.0f, math::PI_F}) {
    math::Vector vertices[3];
    for (int i = 0; i < 3; ++i) {
      const float theta = arm + 2.2f + 0.1f * i;
      const float phi = i == 1 ? 1.3f : 1.0f;
      vertices[i] = math::Vector::from_spherical(theta, phi);
    }
    const SDF::Face face(vertices, INDICES, *storage, math::LatitudeGeometry(H),
                         H, &CLIP, nullptr, math::TWO_PI_F / W);
    const auto &shape = face.prepared();
    HS_EXPECT_LE(PreparedFaceTestAccess::y_min(shape),
                 PreparedFaceTestAccess::y_max(shape));
    HS_EXPECT_FALSE(Scan::face_meets_window(
        shape, Spacetime::TimeWindow{0, W / 4, true}, CLIP));
    HS_EXPECT_TRUE(Scan::face_meets_window(
        shape, Spacetime::TimeWindow{W / 4, W / 2, true}, CLIP));
    HS_EXPECT_TRUE(Scan::face_meets_window(
        shape, Spacetime::TimeWindow{0, W / 4, false}, CLIP));
  }
}

/**
 * @brief Vertex arc bounds cover an independent angular reference, and a
 *        vertex that only rescales measures as held.
 */
inline void test_vertex_arc_bounds_and_held_rescale() {
  const double U = std::numeric_limits<float>::epsilon() / 2.0;
  // Dot/norm roundoff and one Newton-refined reciprocal square root.
  const double COSINE_ROUNDING = 16 * U / (1 - 16 * U);
  const double rounding_arc = std::acos(1 - COSINE_ROUNDING);
  const double pixels_per_radian = 288 / (2 * std::acos(-1.0));
  HS_EXPECT_LT(rounding_arc * pixels_per_radian, Scan::HELD_VERTEX_PIXELS);
  for (const float scale : {1.0f, 1.5f, 0.65f, 0.35f}) {
    for (const float angle :
         {0.0f, 0.01f, 0.3f, 0.9f, 1.0f, 1.2f, 2.0f, 3.0f}) {
      HS_CONTEXT("angle milliradians", static_cast<int>(angle * 1000.0f));
      const math::Vector a(2 * scale, 0, 0),
          b(scale * cosf(angle), scale * sinf(angle), 0);
      const double angle_value = hs_test::chord_angle_between(a, b);
      const float arc = Scan::vertex_arc(a, b);
      HS_EXPECT_GE(arc, angle_value - 1e-6);
      const double upper = angle_value == 0 ? rounding_arc * 1.015 + 1e-6
                                            : angle_value * 1.015 + 1e-6;
      HS_EXPECT_LE(arc, upper);
    }
  }
  const math::Vector STILL_PREVIOUS[] = {
      {2, 0, 0}, {3, 0, 0}, {1.3f, 0, 0}, {0.7f, 0, 0}};
  math::Vector still_current[4];
  for (int i = 0; i < 4; ++i) {
    still_current[i] = STILL_PREVIOUS[i] * 0.5f;
    HS_EXPECT_EQ(
        hs_test::chord_angle_between(STILL_PREVIOUS[i], still_current[i]), 0.0);
    HS_EXPECT_LT(Scan::vertex_arc(STILL_PREVIOUS[i], still_current[i]) *
                     pixels_per_radian,
                 Scan::HELD_VERTEX_PIXELS);
  }
}

/** @brief Reach levels conservatively quantize motion, and a still vertex
 *  holds. */
inline void test_vertex_reach_levels_and_held_vertices() {
  // A reach level stands for at least the reach, and at most a third of an
  // octave more.
  for (const float reach : {1e-6f, 1e-3f, 0.003f, 0.02f, 0.4f, 1.0f}) {
    HS_CONTEXT("reach microradians", static_cast<int>(reach * 1000000.0f));
    const uint8_t flags = Scan::vertex_flags(reach);
    HS_EXPECT_EQ(flags & Scan::VERTEX_MOVES, Scan::VERTEX_MOVES);
    HS_EXPECT_GE(Scan::vertex_reach(flags), reach);
    HS_EXPECT_LE(Scan::vertex_reach(flags),
                 fmaxf(1.26f * reach, Scan::VERTEX_REACH_UNIT));
  }
  HS_EXPECT_EQ(Scan::vertex_reach(0), 0.0f);
  // A reach past the levels stands as unbounded.
  HS_EXPECT_GE(Scan::vertex_reach(Scan::vertex_flags(2.0f)), 1e30f);
  const math::Vector placed = math::Vector(0.1f, 1.0f, 0.0f).normalized();
  const math::Vector current[2] = {placed, placed};
  const math::Vector previous[2] = {
      math::rotate(placed, math::make_rotation(math::Vector(0, 0, 1), 0.2f)),
      placed};
  ScratchScope guard(scratch_arena_a);
  uint8_t moving[2] = {255, 255};
  uint16_t motion[2] = {UINT16_MAX, UINT16_MAX};
  Scan::flag_moving<288>({current, previous}, 2, 0.2f, moving, motion,
                         scratch_arena_a, nullptr, Scan::NoRipples{});
  HS_EXPECT_EQ(moving[0], 1);
  HS_EXPECT_GE(motion[0] * Scan::MOTION_UNIT, 0.2f * 0.999f);
  HS_EXPECT_LE(motion[0] * Scan::MOTION_UNIT, 0.2f * 1.01f);
  HS_EXPECT_EQ(moving[1], 0);
  HS_EXPECT_LT(motion[1] * Scan::MOTION_UNIT, Scan::HELD_VERTEX_ARC<288>);
}

/** @brief Face capture includes a pole reached by vertex or basis motion. */
inline void test_face_capture_interval_polar_reach() {
  // A face reaches the pole by its fastest vertex from its nearest one.
  const auto at = [](float horizontal, float azimuth) {
    return math::Vector(horizontal * cosf(azimuth),
                        sqrtf(1.0f - horizontal * horizontal),
                        horizontal * sinf(azimuth));
  };
  const math::Vector vertices[3] = {at(0.01f, 0.3f), at(0.3f, 0.6f),
                                    at(0.3f, 0.9f)};
  const float ANGLES[3] = {0.3f / math::PI_F, 0.6f / math::PI_F,
                           0.9f / math::PI_F};
  uint8_t flags[3] = {Scan::vertex_flags(0.001f), Scan::vertex_flags(0.05f),
                      Scan::vertex_flags(0.05f)};
  const auto interval = [&](float sweep) {
    float reach = 0.0f, nearest = 1.0f;
    for (int k = 0; k < 3; ++k) {
      reach = fmaxf(reach, Scan::vertex_reach(flags[k]));
      nearest = fminf(nearest, sqrtf(vertices[k].x * vertices[k].x +
                                     vertices[k].z * vertices[k].z));
    }
    return Scan::face_capture_interval(ANGLES, 3, reach, nearest, sweep);
  };
  HS_EXPECT_LT(interval(0.0f).lo, 0.0f);
  flags[1] = flags[2] = Scan::vertex_flags(0.001f);
  HS_EXPECT_GE(interval(0.0f).lo, 0.0f);
  // The basis's own sweep counts toward the reach.
  HS_EXPECT_LT(interval(0.01f).lo, 0.0f);
}

/** @brief Captures wrap at the arm seam and follow the equator. */
inline void test_mesh_capture_vertex() {
  constexpr int W = 288, H = 144;
  auto basis = std::make_unique<Scan::ColumnBasisTable<W, H>>();
  const auto time =
      basis->prepare(math::Quaternion(), math::Quaternion(), true);
  HS_EXPECT_EQ(
      Scan::capture_fraction(math::Vector(1, 0, -1e-9f), time, 0.0f, W), 0.0f);
  const float START = 0.4f * math::PI_F, STEP = 0.04f;
  int calls = 0;
  const auto vertex = [&](float u) {
    ++calls;
    return math::Vector(cosf(START + STEP * u), 0, sinf(START + STEP * u));
  };
  const uint16_t end = Scan::vertex_column(vertex(1.0f), time, 1.0f, W),
                 begin = Scan::vertex_column(vertex(0.0f), time, 0.0f, W);
  calls = 0;
  const auto captured = Scan::capture_vertex(begin, end, 0.25f, W, vertex);
  HS_EXPECT_EQ(calls, 1);
  const float SOLVED = START / (math::PI_F - STEP);
  const auto expected = vertex(SOLVED);
  HS_EXPECT_LT(math::distance_squared(captured, expected), 1e-8f);
  HS_EXPECT_NEAR(math::dot(captured, captured), 1.0f, 1e-6f);
  // A fast vertex turning at a steady rate is captured where its column
  // meets the column's time.
  const float FAST = 0.4f;
  const auto swing = [&](float u) {
    return math::Vector(cosf(START + FAST * u), 0, sinf(START + FAST * u));
  };
  const auto fast_capture = Scan::capture_vertex(
      Scan::vertex_column(swing(0.0f), time, 0.0f, W),
      Scan::vertex_column(swing(1.0f), time, 1.0f, W), 0.25f, W, swing);
  HS_EXPECT_LT(
      math::distance_squared(fast_capture, swing(START / (math::PI_F - FAST))),
      1e-7f);
}

/** @brief The single-arm solve matches the general track across wrap and span ends. */
inline void test_mesh_capture_branch_zero() {
#if defined(HS_TEST_FAST_MATH)
  // Reciprocal multiplication can round the crossing fraction differently.
  // Allow one float epsilon scaled by the three-frame span, only for passes.
  constexpr float TIME_ERROR = 3 * std::numeric_limits<float>::epsilon();
#else
  constexpr float TIME_ERROR = 0.0f;
#endif
  constexpr uint16_t CODES[] = {0,     1,     16383, 16384, 16385, 32767, 32768,
                                32769, 49151, 49152, 49153, 65534, 65535};
  for (int width : {96, 288})
    for (float centre : {-0.25f, 0.25f, 0.75f, 1.25f})
      for (uint16_t start : CODES)
        for (uint16_t end : CODES) {
          const float first = Scan::unwrap_capture(start / 65536.0f, centre);
          const float travel =
              Scan::unwrap_capture(end / 65536.0f, first) - first;
          const float half = width / 2.0f;
          float expected = first;
          float tolerance = 0.0f;
          Spacetime::crossings(width, (first - travel) * half,
                               (first + 2.0f * travel) * half, -1.0f, 2.0f,
                               Spacetime::FrameEnds::NEITHER,
                               [&](const Spacetime::Crossing &pass) {
                                 if (pass.arm != 0)
                                   return;
                                 expected = pass.time;
                                 tolerance = TIME_ERROR;
                               });
          const auto actual =
              Scan::capture_vertex(start, end, centre, width, [](float u) {
                return math::Vector(u, 0.0f, 0.0f);
              });
          HS_EXPECT_LE(std::abs(actual.x - expected), tolerance);
        }
}

/**
 * @brief Capture-branch centre of a vertex in a scan of one arm.
 * @param end The vertex at the current endpoint.
 * @param arm The arm scanned, 0 or 1, or -1 for the pass over both.
 * @return Arm fraction within half a frame of the capture's branch. This is
 *         the vertex's own time on its arm or in the pass over both, else its
 *         time continued across the nearer arm boundary.
 */
inline float capture_centre(const math::Vector &end, int arm) {
  const float turns = atan2f(end.z, end.x) / math::PI_F;
  const bool early = turns - floorf(turns) < 0.5f;
  if (arm >= 0 && (turns < 0.0f) != (arm == 1))
    return early ? 1.25f : -0.25f;
  return early ? 0.25f : 0.75f;
}

/** @brief A one-wave pool for motion planning. */
struct SingleRipplePool {
  Animation::RippleParams wave; ///< Active ripple and its previous state.

  /** @brief Counts active waves.
   * @return One. */
  int active_count() const { return 1; }

  /** @brief Accesses the active wave.
   * @return Ripple parameters for any index. */
  const Animation::RippleParams &active_params(int) const { return wave; }
};

/** @brief Builds a ripple crossing the test latitude window.
 * @param amplitude Ripple displacement.
 * @param thickness Ripple band width.
 * @return Pool with the wave synchronized. */
inline SingleRipplePool make_ripple_pool(float amplitude, float thickness) {
  SingleRipplePool pool;
  pool.wave.center = math::Y_AXIS;
  pool.wave.previous_phase = 0.895f;
  pool.wave.phase = 1.105f;
  pool.wave.previous_amplitude = pool.wave.amplitude = amplitude;
  pool.wave.thickness = thickness;
  pool.wave.decay = 0.0f;
  pool.wave.sync();
  return pool;
}

/** @brief Builds a triangle straddling the ripple's polar angle.
 * @param spread Polar offset of the last two vertices.
 * @return The triangle's vertices. */
inline std::array<math::Vector, 3> ripple_face_source(float spread) {
  return {math::Vector::from_spherical(0.6f, 1.0f),
          math::Vector::from_spherical(0.65f, 1.0f + spread),
          math::Vector::from_spherical(0.7f, 1.0f - spread)};
}

/** @brief Checks a ripple motion plan while its scratch storage is live.
 * @tparam W,H Canvas dimensions.
 * @param source Triangle vertices before displacement.
 * @param placed Current position by vertex index.
 * @param pool Active ripples.
 * @param check Inspects the plan, mesh, model path and motion bound. */
template <int W, int H>
inline void with_ripple_plan(const std::array<math::Vector, 3> &source,
                             auto placed, const auto &pool, auto check) {
  ScratchScope scope_a(scratch_arena_a), scope_b(scratch_arena_b);
  MeshState mesh;
  build_single_face(mesh, source.size(), placed);
  const Scan::ModelPath path{source.data()};
  const float bound = Scan::motion_bound(path, source.size(), pool);
  render_window_frame<W, H>(0, W, [&](Pipeline<W, H> &, Canvas &canvas) {
    const auto plan = Scan::plan_motion<W>(canvas, mesh, path, bound, pool,
                                           Scan::EndpointCamera::none(),
                                           scratch_arena_b, scratch_arena_a);
    check(plan, mesh, path, bound);
  });
}

/** @brief A ripple crossing between disjoint endpoint bands stays moving. */
inline void test_ripple_interior_motion_plan() {
  constexpr int W = 288, H = 144;
  const auto pool = make_ripple_pool(0.014f, 0.1f);
  const auto source = ripple_face_source(0.02f);
  with_ripple_plan<W, H>(
      source, [&](size_t i) { return source[i]; }, pool,
      [&](const Scan::MotionPlan &plan, const MeshState &,
          const Scan::ModelPath &path, float bound) {
        HS_EXPECT_TRUE(Scan::mesh_motion_active<W>(bound));
        const auto expected_middle =
            ripple_params_transform(source[0], pool.wave.during_step(0.5f));
        HS_EXPECT_GT(hs_test::chord_angle_between(expected_middle, source[0]),
                     Scan::HELD_VERTEX_ARC<W>);
        const auto camera = Scan::EndpointCamera::none();
        HS_EXPECT_TRUE(plan.active);
        HS_EXPECT_TRUE(plan.moving && (plan.moving[0] & Scan::VERTEX_MOVES));
        HS_EXPECT_TRUE(plan.during != nullptr);
        if (!plan.active || !plan.during)
          return;
        const auto begin =
            Scan::capture_position(plan, path, pool, camera, 0, 0.0f);
        const auto end =
            Scan::capture_position(plan, path, pool, camera, 0, 1.0f);
        const auto middle =
            Scan::capture_position(plan, path, pool, camera, 0, 0.5f);
        HS_EXPECT_TRUE(begin == source[0]);
        HS_EXPECT_TRUE(end == source[0]);
        HS_EXPECT_LE(hs_test::chord_angle_between(middle, expected_middle),
                     1e-6);
      });
}

/** @brief Separated crests can exceed the jump bound in sum while each vertex moves smoothly. */
inline void test_ripple_separated_motion_plan() {
  constexpr int W = 288, H = 144;
  struct Pool {
    std::array<Animation::RippleParams, 3> waves;
    int active_count() const { return static_cast<int>(waves.size()); }
    const Animation::RippleParams &active_params(int i) const {
      return waves[i];
    }
  } pool;
  const auto source = ripple_face_source(0.4f);
  for (size_t i = 0; i < source.size(); ++i) {
    auto &wave = pool.waves[i];
    wave.center = math::Y_AXIS;
    wave.phase = wave.previous_phase = acosf(source[i].y);
    wave.previous_amplitude = 0.0f;
    wave.amplitude = 0.07f;
    wave.thickness = 0.1f;
    wave.decay = 0.0f;
    wave.sync();
  }
  with_ripple_plan<W, H>(
      source,
      [&](size_t i) {
        auto v = source[i];
        for (const auto &wave : pool.waves)
          v = ripple_params_transform(v, wave);
        return v;
      },
      pool,
      [&](const Scan::MotionPlan &plan, const MeshState &mesh,
          const Scan::ModelPath &, float bound) {
        HS_EXPECT_GT(bound * W / math::TWO_PI_F,
                     Scan::MAX_VERTEX_MOTION_PIXELS);
        HS_EXPECT_TRUE(Scan::mesh_motion_active<W>(Scan::max_vertex_arc(
            source.data(), mesh.vertices.data(), source.size())));
        HS_EXPECT_TRUE(plan.active);
      });
}

/** @brief A displaced crest retains the reach of its narrow source band. */
inline void test_ripple_displaced_motion_plan() {
  constexpr int W = 288, H = 144;
  auto pool = make_ripple_pool(0.06f, 0.02f);
  pool.wave.previous_amplitude = 0.0f;
  pool.wave.previous_phase = pool.wave.phase = 1.0f;
  pool.wave.sync();
  const auto source = ripple_face_source(0.05f);
  with_ripple_plan<W, H>(
      source,
      [&](size_t i) { return ripple_params_transform(source[i], pool.wave); },
      pool,
      [&](const Scan::MotionPlan &plan, const MeshState &mesh,
          const Scan::ModelPath &, float) {
        const auto arc =
            hs_test::chord_angle_between(mesh.vertices[0], source[0]);
        HS_EXPECT_GT(arc, pool.wave.thickness);
        HS_EXPECT_TRUE(plan.active);
        if (plan.active)
          HS_EXPECT_GE(Scan::vertex_reach(plan.moving[0]), arc);
      });
}

/** @brief Equal endpoint captures can hide a crest inside overlapping bands. */
inline void test_ripple_overlapping_motion_plan() {
  constexpr int W = 288, H = 144;
  const auto pool = make_ripple_pool(0.024f, 0.35f);
  const auto source = ripple_face_source(0.001f);
  with_ripple_plan<W, H>(
      source,
      [&](size_t i) { return ripple_params_transform(source[i], pool.wave); },
      pool,
      [&](const Scan::MotionPlan &plan, const MeshState &mesh,
          const Scan::ModelPath &, float bound) {
        const auto before = pool.wave.during_step(0.0f);
        for (size_t i = 0; i < 3; ++i)
          HS_EXPECT_LT(
              hs_test::chord_angle_between(
                  mesh.vertices[i], ripple_params_transform(source[i], before)),
              Scan::HELD_VERTEX_ARC<W>);
        const auto middle =
            ripple_params_transform(source[0], pool.wave.during_step(0.5f));
        const auto excursion =
            hs_test::chord_angle_between(mesh.vertices[0], middle);
        HS_EXPECT_GT(excursion, Scan::HELD_VERTEX_ARC<W>);
        HS_EXPECT_TRUE(Scan::mesh_motion_active<W>(bound));
        HS_EXPECT_TRUE(plan.active);
        HS_EXPECT_TRUE(plan.moving && (plan.moving[0] & Scan::VERTEX_MOVES));
        if (plan.moving)
          HS_EXPECT_GE(Scan::vertex_reach(plan.moving[0]), excursion);
      });
}

/** @brief A face with moving endpoints stays visible at the ripple crest. */
inline void test_ripple_moving_face_columns() {
  constexpr int W = 288, H = 144;
  constexpr float HALF_PI = math::PI_F / 2;
  constexpr float DISTANCE = 1.006f;
  constexpr float AMPLITUDE = 0.12f;
  constexpr float THETA = HALF_PI - AMPLITUDE;
  auto pool = make_ripple_pool(AMPLITUDE, 0.35f);
  pool.wave.center = math::Vector::from_spherical(THETA - DISTANCE, HALF_PI);
  const std::array source{
      math::Vector::from_spherical(THETA, HALF_PI),
      math::Vector::from_spherical(THETA + 0.002f, HALF_PI - 0.002f),
      math::Vector::from_spherical(THETA + 0.002f, HALF_PI + 0.002f)};
  with_ripple_plan<W, H>(
      source,
      [&](size_t i) { return ripple_params_transform(source[i], pool.wave); },
      pool,
      [&](const Scan::MotionPlan &plan, const MeshState &mesh,
          const Scan::ModelPath &, float) {
        const auto before = pool.wave.during_step(0.0f);
        for (size_t i = 0; i < source.size(); ++i)
          HS_EXPECT_GT(
              hs_test::chord_angle_between(
                  mesh.vertices[i], ripple_params_transform(source[i], before)),
              Scan::HELD_VERTEX_ARC<W>);
        const auto middle =
            ripple_params_transform(source[0], pool.wave.during_step(0.5f));
        HS_EXPECT_NEAR(atan2f(middle.z, middle.x), HALF_PI, math::PI_F / W);
        HS_EXPECT_TRUE(plan.active);
        if (plan.active)
          HS_EXPECT_LE(math::wrap(W / 4 - plan.columns[0], W), plan.columns[1]);
      });
}

/** @brief Every clip of a frame takes the same jump decision, whichever
 *  vertices it sees. */
inline void test_motion_plan_jump_ignores_clip() {
  constexpr int W = 288, H = 144;
  constexpr float PIXEL = math::TWO_PI_F / W;
  constexpr float JUMP = Scan::MAX_VERTEX_MOTION_PIXELS;
  struct Case {
    const char *label;
    float fast;            ///< Right triangle's model motion, in pixels.
    float amplitude;       ///< Ripple displacement.
    float previous, phase; ///< Ripple front at the frame's endpoints.
    bool active;
  };
  constexpr Case CASES[] = {
      {"model jump", 1.5f * JUMP, 0.0f, 1.0f, 1.0f, false},
      {"model jump under a ripple", 1.5f * JUMP, 0.01f, 0.95f, 1.05f, false},
      {"ripple jump between endpoints", 0.0f, 0.24f, 0.85f, 1.15f, false},
      {"motions under the limit", 0.75f * JUMP, 0.014f, 0.895f, 1.105f, true}};
  for (const Case &c : CASES) {
    HS_CONTEXT(c.label);
    SingleRipplePool pool;
    pool.wave.center =
        math::Vector::from_spherical(1.5f * math::PI_F, 0.5f * math::PI_F - 1);
    pool.wave.previous_phase = c.previous;
    pool.wave.phase = c.phase;
    pool.wave.previous_amplitude = pool.wave.amplitude = c.amplitude;
    pool.wave.thickness = 0.1f;
    pool.wave.decay = 0.0f;
    pool.wave.sync();
    // A triangle on each half of the canvas, the left one moving half the
    // limit.
    std::array<math::Vector, 6> previous, current;
    for (int i = 0; i < 6; ++i) {
      const bool right = i >= 3;
      const float theta = (right ? 1.5f : 0.5f) * math::PI_F;
      const float moved = (right ? c.fast : 0.5f * JUMP) * PIXEL;
      const float phi = 0.5f * math::PI_F + (i % 3 == 0 ? -0.01f : 0.01f);
      const float side = i % 3 == 2 ? 0.01f : -0.01f;
      previous[i] = math::Vector::from_spherical(theta + side, phi);
      current[i] = math::Vector::from_spherical(theta + side + moved, phi);
    }
    const auto active = [&](int clip_begin, int clip_end) {
      ScratchScope scope_a(scratch_arena_a), scope_b(scratch_arena_b);
      std::array<math::Vector, 6> placed;
      for (size_t i = 0; i < placed.size(); ++i)
        placed[i] = ripple_params_transform(current[i], pool.wave);
      const uint8_t COUNTS[] = {3, 3};
      const uint16_t INDICES[] = {0, 1, 2, 3, 4, 5};
      MeshState mesh;
      build_meshstate(mesh, scratch_arena_a, placed, COUNTS, INDICES);
      const Scan::ModelPath path{current.data(), previous.data()};
      const float bound = Scan::motion_bound(path, placed.size(), pool);
      HS_EXPECT_GT(bound, JUMP * PIXEL);
      bool result = false;
      render_window_frame<W, H>(
          clip_begin, clip_end, [&](Pipeline<W, H> &, Canvas &canvas) {
            result = Scan::plan_motion<W>(canvas, mesh, path, bound, pool,
                                          Scan::EndpointCamera::none(),
                                          scratch_arena_b, scratch_arena_a)
                         .active;
          });
      return result;
    };
    HS_EXPECT_EQ(active(0, W), c.active);
    HS_EXPECT_EQ(active(0, W / 2), c.active);
    HS_EXPECT_EQ(active(W / 2, W), c.active);
  }
}

/** @brief A recorded endpoint, turned to the next frame's camera, is that
 *  frame's start; any change of owner, mesh, frame or ripple refuses it. */
inline void test_endpoint_history_start() {
  auto pool = make_ripple_pool(0.024f, 0.35f);
  const auto source = ripple_face_source(0.001f);
  ScratchScope scope_a(scratch_arena_a), scope_b(scratch_arena_b);
  Scan::EndpointHistory history;
  const size_t limit = scratch_arena_a.get_capacity();
  auto camera = Scan::EndpointCamera::none();
  camera.turns = true;
  camera.q =
      math::make_rotation(math::Vector(0.3f, 0.5f, -0.8f).normalized(), 0.7f);
  const int owner = 0, other = 0;
  math::Vector endpoint[3];
  const auto place = [&] {
    for (size_t i = 0; i < 3; ++i)
      endpoint[i] = Scan::EndpointStart::orient(
          ripple_params_transform(source[i], pool.wave), camera.q);
  };
  const uint8_t placed = 0b101;
  place();
  history.record(&owner, 7, endpoint, &placed, pool, camera, scratch_arena_a,
                 limit);

  // The next frame: the ripple steps on and the camera turns.
  const auto stepped = [&] {
    pool.wave.previous_phase = pool.wave.phase;
    pool.wave.previous_amplitude = pool.wave.amplitude;
    pool.wave.phase += 0.04f;
    pool.wave.amplitude *= 0.97f;
    pool.wave.sync();
    camera.q = math::make_rotation(math::Y_AXIS, 0.05f) * camera.q;
  };
  stepped();
  Scan::EndpointStart start;
  HS_EXPECT_TRUE(
      history.start_of(&owner, 3, 8, pool, camera, scratch_arena_a, start));
  HS_EXPECT_EQ(start.stored, size_t{2});
  const auto before = pool.wave.during_step(0.0f);
  for (size_t i = 0; i < 3; ++i) {
    math::Snorm3 packed;
    HS_EXPECT_EQ(start.at(i, packed), i != 1);
    if (i != 1) {
      const auto replay = start.replay(source[i]);
      HS_EXPECT_EQ(packed.x, replay.x);
      HS_EXPECT_EQ(packed.y, replay.y);
      HS_EXPECT_EQ(packed.z, replay.z);
      const auto vertex =
          math::rotate(packed.decode().normalized(), start.turn);
      HS_EXPECT_LT(
          hs_test::chord_angle_between(
              vertex, camera(ripple_params_transform(source[i], before))),
          1e-4);
    }
  }

  HS_EXPECT_FALSE(
      history.start_of(&other, 3, 8, pool, camera, scratch_arena_a, start));
  HS_EXPECT_FALSE(
      history.start_of(&owner, 2, 8, pool, camera, scratch_arena_a, start));
  HS_EXPECT_FALSE(
      history.start_of(&owner, 3, 9, pool, camera, scratch_arena_a, start));
  HS_EXPECT_FALSE(
      history.start_of(&owner, 3, 7, pool, camera, scratch_arena_a, start));
  HS_EXPECT_FALSE(history.start_of(&owner, 3, 8, Scan::NoRipples(), camera,
                                   scratch_arena_a, start));
  for (float *field :
       {&pool.wave.previous_phase, &pool.wave.previous_amplitude,
        &pool.wave.thickness, &pool.wave.decay, &pool.wave.center.x}) {
    const float kept = *field;
    *field += 0.01f;
    HS_EXPECT_FALSE(
        history.start_of(&owner, 3, 8, pool, camera, scratch_arena_a, start));
    *field = kept;
  }
  HS_EXPECT_TRUE(
      history.start_of(&owner, 3, 8, pool, camera, scratch_arena_a, start));

  // Another draw takes the record only once its owner stops drawing.
  place();
  history.record(&other, 8, endpoint, nullptr, pool, camera, scratch_arena_a,
                 limit);
  HS_EXPECT_TRUE(
      history.start_of(&owner, 3, 8, pool, camera, scratch_arena_a, start));
  history.record(&other, 9, endpoint, nullptr, pool, camera, scratch_arena_a,
                 limit);
  HS_EXPECT_FALSE(
      history.start_of(&owner, 3, 8, pool, camera, scratch_arena_a, start));
  stepped();
  HS_EXPECT_TRUE(
      history.start_of(&other, 3, 10, pool, camera, scratch_arena_a, start));
  HS_EXPECT_EQ(start.stored, size_t{3});

  // A released record starts none until the next one.
  history.release();
  HS_EXPECT_FALSE(
      history.start_of(&other, 3, 10, pool, camera, scratch_arena_a, start));

  // A block the free bytes cut short holds the first placed vertices; none
  // free leaves the arena alone.
  Scan::EndpointHistory tight;
  const size_t offset = scratch_arena_a.get_offset();
  tight.record(&owner, 20, endpoint, nullptr, pool, camera, scratch_arena_a,
               offset);
  HS_EXPECT_EQ(scratch_arena_a.get_offset(), offset);
  HS_EXPECT_FALSE(
      tight.start_of(&owner, 3, 21, pool, camera, scratch_arena_a, start));
  tight.record(&owner, 20, endpoint, nullptr, pool, camera, scratch_arena_a,
               offset + 2 * sizeof(uint16_t) + 2 * sizeof(math::Snorm3) + 4);
  HS_EXPECT_LE(scratch_arena_a.get_offset(),
               offset + 2 * sizeof(uint16_t) + 2 * sizeof(math::Snorm3) + 4);
  stepped();
  HS_EXPECT_TRUE(
      tight.start_of(&owner, 3, 21, pool, camera, scratch_arena_a, start));
  HS_EXPECT_EQ(start.stored, size_t{2});
  math::Snorm3 cut;
  HS_EXPECT_TRUE(start.at(1, cut));
  HS_EXPECT_FALSE(start.at(2, cut));
}

/** @brief `Scan::plan_motion` plans the same from a recorded start. */
inline void test_plan_motion_recorded_start() {
  constexpr int W = 288, H = 144;
  const auto source = ripple_face_source(0.001f);
  ScratchScope scope_a(scratch_arena_a), scope_b(scratch_arena_b);
  const auto pool = make_ripple_pool(0.024f, 0.35f);
  MeshState mesh;
  build_single_face(mesh, 3, [&](size_t i) {
    return ripple_params_transform(source[i], pool.wave);
  });
  math::Snorm3 known_vertices[3];
  for (size_t i = 0; i < 3; ++i)
    known_vertices[i] = math::Snorm3::encode(
        ripple_params_transform(source[i], pool.wave.during_step(0.0f)));
  const uint8_t all = 0xff;
  const uint16_t rank = 0;
  const Scan::EndpointStart known{known_vertices, &all, &rank, 3,
                                  math::Quaternion()};
  const Scan::ModelPath path{source.data()};
  const float bound = Scan::motion_bound(path, 3, pool);
  render_window_frame<W, H>(0, W, [&](Pipeline<W, H> &, Canvas &canvas) {
    const auto none = Scan::EndpointCamera::none();
    uint8_t moving[3];
    uint16_t columns[3];
    {
      ScratchScope a(scratch_arena_a), b(scratch_arena_b);
      const auto plan =
          Scan::plan_motion<W>(canvas, mesh, path, bound, pool, none,
                               scratch_arena_b, scratch_arena_a);
      HS_EXPECT_TRUE(plan.active);
      if (!plan.active)
        return;
      std::copy_n(plan.moving, 3, moving);
      std::copy_n(plan.start, 3, columns);
    }
    const auto plan =
        Scan::plan_motion<W>(canvas, mesh, path, bound, pool, none,
                             scratch_arena_b, scratch_arena_a, &known);
    HS_EXPECT_TRUE(plan.active);
    if (!plan.active)
      return;
    for (size_t i = 0; i < 3; ++i) {
      HS_EXPECT_EQ(plan.moving[i], moving[i]);
      // The packed start lands within a column unit of the evaluated one.
      HS_EXPECT_LE(std::abs(int(plan.start[i]) - int(columns[i])), 1);
    }
  });
}

/** @brief Faces clear of the arm boundaries scan once, unwindowed, each
 *  vertex captured once on its own side and shared by the faces around it. */
inline void test_mesh_capture_reuse() {
  constexpr int W = 288, H = 144;
  for (float fraction : {0.1f, 0.5f, 0.9f}) {
    ScratchScope guard(scratch_arena_a);
    MeshState mesh;
    const auto position = [&](size_t i, float u) {
      const float angle =
          (fraction + 0.03f * (float(i) - 1.5f)) * math::PI_F + 0.02f * (u - 1);
      return math::Vector(cosf(angle), i % 2 ? -0.1f : 0.1f, sinf(angle))
          .normalized();
    };
    std::array<math::Vector, 4> vertices;
    for (size_t i = 0; i < vertices.size(); ++i)
      vertices[i] = position(i, 1);
    const uint8_t COUNTS[] = {3, 3};
    const uint16_t INDICES[] = {0, 1, 2, 2, 1, 3};
    build_meshstate(mesh, scratch_arena_a, vertices, COUNTS, INDICES);
    const uint8_t MOVING[4] = {1, 1, 1, 1};
    const uint16_t start = static_cast<uint16_t>((fraction - 0.06f) * (W / 2));
    const uint16_t columns[4] = {start, 20, start, 20};
    uint16_t starts[4]{};
    int calls = 0, scans = 0;
    render_window_frame<W, H>(0, W, [&](Pipeline<W, H> &, Canvas &canvas) {
      for (size_t i = 0; i < 4; ++i)
        starts[i] = Scan::vertex_column(position(i, 0), *canvas.column_basis(),
                                        0.0f, W);
      Scan::deform_mesh<W, H>(
          canvas, mesh,
          Scan::VertexCapture{.active = true,
                              .columns = columns,
                              .moving = MOVING,
                              .start = starts,
                              .reach = 0.02f},
          scratch_arena_b,
          [&](size_t i, float u) {
            ++calls;
            return position(i, u);
          },
          [&] {
            ++scans;
            HS_EXPECT_FALSE(canvas.time_window().active);
            for (size_t i = 0; i < 4; ++i) {
              const math::Vector end = position(i, 1);
              const auto &time = *canvas.column_basis();
              const auto expected = Scan::capture_vertex(
                  starts[i], Scan::vertex_column(end, time, 1.0f, W),
                  capture_centre(end, 0), W,
                  [&](float u) { return position(i, u); });
              HS_EXPECT_TRUE(mesh.vertices[i] == expected);
            }
          });
    });
    HS_EXPECT_EQ(scans, 1);
    HS_EXPECT_EQ(calls, 4);
  }
}

/**
 * @brief A face across an arm boundary scans once per arm, clipped to that
 *        arm, each vertex captured at that arm's time; a segment clip
 *        holding one arm scans that arm alone.
 */
inline void test_mesh_seam_face_copies() {
  constexpr int W = 288, H = 144;
  constexpr float FRACTIONS[] = {0.96f, 1.005f, 1.04f};
  constexpr float HEIGHTS[] = {0.1f, -0.1f, 0.1f};
  const auto position = [&](size_t i, float u) {
    const float angle = FRACTIONS[i] * math::PI_F + 0.02f * (u - 1);
    return math::Vector(cosf(angle), HEIGHTS[i], sinf(angle)).normalized();
  };
  // One column of render margin reaches past the clip's end.
  for (const int clip_end : {W, W / 2 - 1}) {
    HS_CONTEXT("clip end", clip_end);
    ScratchScope guard(scratch_arena_a);
    MeshState mesh;
    build_single_face(mesh, 3, [&](size_t i) { return position(i, 1); });
    uint8_t moving[3] = {1, 1, 1};
    uint16_t starts[3]{};
    uint16_t columns[2]{};
    int calls = 0;
    std::vector<int> sides;
    render_window_frame<W, H>(
        0, clip_end, [&](Pipeline<W, H> &, Canvas &canvas) {
          for (size_t i = 0; i < 3; ++i)
            starts[i] = Scan::vertex_column(position(i, 0),
                                            *canvas.column_basis(), 0.0f, W);
          HS_EXPECT_EQ(
              Scan::pick_moving_faces<W>(canvas, mesh, moving, 0.03f, columns),
              size_t(1));
          Scan::deform_mesh<W, H>(
              canvas, mesh,
              Scan::VertexCapture{.active = true,
                                  .columns = columns,
                                  .moving = moving,
                                  .start = starts,
                                  .reach = 0.02f},
              scratch_arena_b,
              [&](size_t i, float u) {
                ++calls;
                return position(i, u);
              },
              [&] {
                const auto &window = canvas.time_window();
                HS_EXPECT_TRUE(window.active);
                HS_EXPECT_EQ(window.end - window.begin, W / 2);
                const int side = window.arm(W);
                sides.push_back(side);
                for (size_t i = 0; i < 3; ++i) {
                  const math::Vector end = position(i, 1);
                  const auto &time = *canvas.column_basis();
                  const auto expected = Scan::capture_vertex(
                      starts[i], Scan::vertex_column(end, time, 1.0f, W),
                      capture_centre(end, side), W,
                      [&](float u) { return position(i, u); });
                  HS_EXPECT_TRUE(mesh.vertices[i] == expected);
                }
              });
        });
    if (clip_end == W) {
      HS_EXPECT_TRUE(sides == std::vector<int>({0, 1}));
      HS_EXPECT_EQ(calls, 6);
    } else {
      HS_EXPECT_TRUE(sides == std::vector<int>({0}));
      HS_EXPECT_EQ(calls, 3);
    }
  }
}

/** @brief Checks the unwrapped capture times on both copies of a wide face.
 * @param fractions Endpoint azimuths in half turns.
 * @param shift Arm one's time shift relative to the endpoint azimuths. */
inline void check_mesh_wide_face_copies(const std::array<float, 8> &fractions,
                                        int shift) {
  constexpr int W = 288, H = 144;
  constexpr float STEP = 0.01f;
  ScratchScope guard(scratch_arena_a);
  MeshState mesh;
  const auto position = [&](size_t i, float u) {
    const float angle = fractions[i] * math::PI_F + STEP * (u - 1.0f);
    return math::Vector(cosf(angle), i < 4 ? 0.2f : -0.2f, sinf(angle))
        .normalized();
  };
  build_single_face(mesh, 8, [&](size_t i) { return position(i, 1); });
  const uint8_t MOVING[8] = {1, 1, 1, 1, 1, 1, 1, 1};
  uint16_t starts[8]{};
  const uint16_t COLUMNS[2] = {0, W - 1};
  std::array<int, W> owners{};
  int copies = 0;
  render_window_frame<W, H>(0, W, [&](Pipeline<W, H> &, Canvas &canvas) {
    for (size_t i = 0; i < 8; ++i)
      starts[i] =
          Scan::vertex_column(position(i, 0), *canvas.column_basis(), 0.0f, W);
    Scan::deform_mesh<W, H>(
        canvas, mesh,
        Scan::VertexCapture{.active = true,
                            .columns = COLUMNS,
                            .moving = MOVING,
                            .start = starts,
                            .reach = STEP},
        scratch_arena_b, position, [&] {
          const auto &window = canvas.time_window();
          const auto *copy = canvas.column_basis()->mesh.face_copy;
          HS_EXPECT_TRUE(copy != nullptr);
          if (!copy)
            return;
          for (int x = window.begin; x < window.end; ++x)
            for (const int column : {x, x + W / 2})
              if (column >= 0 && column < W)
                ++owners[column];
          ++copies;
          const int offset = window.arm(W) == 1 ? shift : 0;
          HS_EXPECT_EQ(copy->count, size_t(8));
          for (size_t m = 0; m < copy->count; ++m) {
            const size_t i = copy->sources[m];
            const float u = (fractions[i] + offset - STEP / math::PI_F) /
                            (1.0f - STEP / math::PI_F);
            HS_EXPECT_LT(
                math::distance_squared(copy->vertices[m], position(i, u)),
                1e-8f);
          }
        });
  });
  HS_EXPECT_EQ(copies, 2);
  for (int x = 0; x < W; ++x) {
    HS_CONTEXT("column", x);
    HS_EXPECT_EQ(owners[x], 1);
  }
}

/** @brief Wide faces keep their capture branch at both arm boundaries. */
inline void test_mesh_wide_face_copies() {
  check_mesh_wide_face_copies(
      {0.40f, 0.45f, 0.85f, 1.30f, 1.30f, 0.85f, 0.45f, 0.40f}, -1);
  // The negative endpoint immediately below zero packs to azimuth zero.
  check_mesh_wide_face_copies(
      {-0.60f, -0.15f, -2e-8f, 0.30f, 0.30f, 0.0f, -0.15f, -0.60f}, 1);
}

/** @brief Builds adjacent triangular faces at the requested longitude.
 * @param mesh Destination mesh, backed by scratch arena A.
 * @param rotation Longitude rotation in radians. */
inline void build_shared_edge_mesh(MeshState &mesh, float rotation) {
  std::array vertices = {math::Vector(1, .3f, -.2f),
                         math::Vector(1, -.2f, -.1f), math::Vector(1, .2f, .1f),
                         math::Vector(1, -.3f, .2f), math::Vector(1, .5f, .3f)};
  for (auto &vertex : vertices)
    vertex = math::rotate(vertex.normalized(),
                          math::make_rotation(math::Vector(0, 1, 0), rotation));
  const uint8_t COUNTS[] = {3, 3, 3};
  const uint16_t INDICES[] = {0, 1, 2, 2, 1, 3, 0, 2, 4};
  build_meshstate(mesh, scratch_arena_a, vertices, COUNTS, INDICES);
}

/**
 * @brief Adjacent moving and held faces use coincident shared-edge endpoints.
 * @param rotation Longitude rotating the fixture across the arm boundaries.
 * @details A face scanned alone is read from its copy.
 */
inline void check_deformed_shared_edges(float rotation) {
  constexpr int W = 288, H = 144;
  ScratchScope guard(scratch_arena_a);
  MeshState mesh;
  build_shared_edge_mesh(mesh, rotation);
  const std::vector<math::Vector> current(mesh.vertices.begin(),
                                          mesh.vertices.end());
  const uint8_t MOVING[5] = {1, 0, 0, 0, 1};
  std::vector<uint8_t> picked(MOVING, MOVING + 5);
  uint16_t columns[6]{};
  const auto vertex = [&](size_t i, float u) {
    return math::rotate(
        current[i], math::make_rotation(math::Vector(0, 1, 0),
                                        (u - 1) * (MOVING[i] ? .12f : .001f)));
  };
  uint16_t starts[5]{};
  int scans = 0, held = 0, shared = 0, captured = 0;
  render_window_frame<W, H>(0, W, [&](Pipeline<W, H> &, Canvas &canvas) {
    for (size_t i = 0; i < 5; ++i)
      starts[i] =
          Scan::vertex_column(vertex(i, 0), *canvas.column_basis(), 0.0f, W);
    HS_EXPECT_EQ(
        Scan::pick_moving_faces<W>(canvas, mesh, picked.data(), .13f, columns),
        size_t(2));
    Scan::deform_mesh<W, H>(
        canvas, mesh,
        Scan::VertexCapture{.active = true,
                            .columns = columns,
                            .moving = MOVING,
                            .start = starts,
                            .reach = .12f},
        scratch_arena_b, vertex, [&] {
          ++scans;
          const auto &window = canvas.time_window();
          const auto *selected = canvas.column_basis()->mesh.selected_faces;
          const uint8_t drawn = window.active ? Scan::detail::FacePass::WINDOWED
                                              : Scan::detail::FacePass::SHARED;
          const int arm = window.active ? window.arm(W) : -1;
          const auto *copy = canvas.column_basis()->mesh.face_copy;
          const auto at = [&](size_t i) {
            if (copy)
              for (size_t m = 0; m < copy->count; ++m)
                if (copy->sources[m] == i)
                  return copy->vertices[m];
            return mesh.vertices[i];
          };
          for (size_t f = 0; f < 3; ++f) {
            if (selected[f] != drawn)
              continue;
            held += f == 1;
            for (uint16_t i : {1, 2}) {
              HS_EXPECT_TRUE(at(i) == current[i]);
              ++shared;
            }
          }
          for (size_t f : {size_t(0), size_t(2)}) {
            if (selected[f] != drawn)
              continue;
            const size_t i = f == 0 ? 0 : 4;
            const auto &time = *canvas.column_basis();
            const auto expected = Scan::capture_vertex(
                starts[i], Scan::vertex_column(current[i], time, 1.0f, W),
                capture_centre(current[i], arm), W,
                [&](float u) { return vertex(i, u); });
            // Each branch's capture solves from the stored endpoint, not
            // from the pool's other capture.
            HS_EXPECT_TRUE(at(i) == expected);
            ++captured;
          }
        });
  });
  HS_EXPECT_EQ(held, 1);
  HS_EXPECT_GE(scans, 1);
  HS_EXPECT_GE(shared, 6);
  HS_EXPECT_GE(captured, 2);
}

/** @brief Shared edges coincide across ordinary and arm-boundary faces. */
inline void test_mesh_deformation_shared_edges() {
  for (float rotation :
       {0.0f, .5f * math::PI_F, math::PI_F, 1.5f * math::PI_F, .3f})
    check_deformed_shared_edges(rotation);
}

/** @brief Columns from recorded cap radii match columns measured afresh. */
inline void test_recorded_face_caps_match_measured_columns() {
  constexpr int W = 288, H = 144;
  ScratchScope guard(scratch_arena_a);
  MeshState mesh;
  build_shared_edge_mesh(mesh, 0.0f);
  render_window_frame<W, H>(0, W, [&](Pipeline<W, H> &, Canvas &canvas) {
    uint8_t moving[5] = {1, 1, 1, 1, 1};
    uint16_t recorded[6]{}, measured[6]{}, picked[6]{};
    float radii[3]{};
    HS_EXPECT_EQ(
        Scan::pick_moving_faces<W>(canvas, mesh, moving, .13f, picked, radii),
        size_t(3));
    std::copy_n(picked, 6, recorded);
    std::copy_n(picked, 6, measured);
    Scan::moving_face_columns<W>(canvas, mesh, .02f, recorded, radii);
    Scan::moving_face_columns<W>(canvas, mesh, .02f, measured);
    for (int k = 0; k < 6; ++k)
      HS_EXPECT_EQ(recorded[k], measured[k]);
    for (int f = 0; f < 3; ++f) {
      HS_EXPECT_LT(measured[2 * f + 1], picked[2 * f + 1]);
      HS_EXPECT_GT(radii[f], 0.0f);
    }
  });
}

/** @brief Moving faces that no placement brings into the clip's rows hold. */
inline void test_moving_faces_outside_clip_rows_hold() {
  constexpr int W = 288, H = 144;
  ScratchScope guard(scratch_arena_a);
  MeshState mesh;
  std::array<math::Vector, 9> vertices;
  size_t index = 0;
  // North of the clip's last row, just south of it, and far south.
  for (const float y : {.8f, -.02f, -.8f})
    for (const auto &v :
         {math::Vector(1, y, -.1f), math::Vector(1, y - .05f, 0),
          math::Vector(1, y, .1f)})
      vertices[index++] = v.normalized();
  const uint8_t COUNTS[] = {3, 3, 3};
  const uint16_t INDICES[] = {0, 1, 2, 3, 4, 5, 6, 7, 8};
  build_meshstate(mesh, scratch_arena_a, vertices, COUNTS, INDICES);
  auto pick = [&](int rows, uint8_t *moving, uint16_t *columns) {
    hs_test::StubEffect fx(W, H);
    fx.set_clip(0, rows, 0, W);
    Canvas canvas(fx);
    auto basis = std::make_unique<Scan::ColumnBasisTable<W, H>>();
    const Scan::ColumnBasis time =
        basis->prepare(math::Quaternion(), math::Quaternion(), true);
    Scan::ColumnBasisScope column_scope(canvas, time);
    const size_t picked =
        Scan::pick_moving_faces<W>(canvas, mesh, moving, .02f, columns);
    Scan::moving_face_columns<W>(canvas, mesh, .02f, columns);
    return picked;
  };
  uint8_t moving[9];
  uint16_t columns[6];
  std::fill_n(moving, 9, uint8_t(1));
  HS_EXPECT_EQ(pick(H, moving, columns), size_t(3));
  std::fill_n(moving, 9, uint8_t(1));
  HS_EXPECT_EQ(pick(H / 2, moving, columns), size_t(2));
  HS_EXPECT_NE(columns[0], Scan::HELD_FACE_COLUMN);
  HS_EXPECT_NE(columns[2], Scan::HELD_FACE_COLUMN);
  HS_EXPECT_EQ(columns[4], Scan::HELD_FACE_COLUMN);
  for (int i = 6; i < 9; ++i)
    HS_EXPECT_EQ(moving[i], 0);
}

/** @brief Temporal sampling deforms ordinary motion and holds tiny steps and jumps. */
inline void test_mesh_motion_activation() {
  constexpr int W = 288;
  constexpr float PIXEL = math::TWO_PI_F / W;
  HS_EXPECT_FALSE(Scan::mesh_motion_active<W>(0.0f));
  constexpr float EPSILON = 0.01f;
  constexpr float HELD = Scan::HELD_VERTEX_PIXELS;
  constexpr float JUMP = Scan::MAX_VERTEX_MOTION_PIXELS;
  HS_EXPECT_FALSE(Scan::mesh_motion_active<W>((HELD - EPSILON) * PIXEL));
  HS_EXPECT_TRUE(Scan::mesh_motion_active<W>((HELD + EPSILON) * PIXEL));
  HS_EXPECT_TRUE(Scan::mesh_motion_active<W>((JUMP - EPSILON) * PIXEL));
  HS_EXPECT_FALSE(Scan::mesh_motion_active<W>((JUMP + EPSILON) * PIXEL));
  {
    const ScopedTemporalSampling sampling(false);
    HS_EXPECT_FALSE(Scan::mesh_motion_active<W>(3.4f * PIXEL));
  }
}

/// Largest channel difference between a swept pole face and its per-column
/// oracle: under a tenth of an antialiased edge pixel, from the oracle's
/// faces projecting about their own centroids and the sweep's quadratic
/// vertex paths.
inline constexpr int POLAR_SWEEP_BOUND = 6144;

/** @brief Moving polar-face draws and independent column-time references.
 * @tparam Position Vertex position as a function of index and frame fraction. */
template <typename Position> struct PolarFaceCase {
  /// Canvas width in pixels.
  static constexpr int W = 288, H = 144; ///< Canvas height in pixels.
  /// Lifetime of the face storage.
  ScratchScope guard{scratch_arena_a};
  /// Single face at the sampled vertex positions.
  MeshState mesh;
  size_t count; ///< Number of vertices on the face.
  float reach;  ///< VertexCapture reach bound in radians.
  /// Frame orientations.
  BasisMotion motion;
  /// Vertex trajectory.
  Position position;
  /// Optional world rotation for both swept and frozen draws.
  Pipeline<W, H, Filter::World::Orient> *oriented = nullptr;
  /// Per-vertex VertexCapture moving flags, set after face selection.
  std::vector<uint8_t> moving;
  /// Per-vertex frame-start columns for VertexCapture start.
  std::vector<uint16_t> starts;
  /// VertexCapture columns holding the face's pair of seeing columns.
  std::array<uint16_t, 2> columns{};

  /** @brief Builds the face at its frame-end positions.
   * @param count Vertex count.
   * @param reach Vertex motion bound in radians.
   * @param to Final orientation.
   * @param position Vertex trajectory. */
  PolarFaceCase(size_t count, float reach, const math::Quaternion &to,
                Position position)
      : count(count), reach(reach), motion{{}, to}, position(position),
        moving(count, 1), starts(count) {
    build_single_face(mesh, count, [&](size_t i) { return position(i, 1); });
  }

  /** @brief Renders a moving face with the column-time basis.
   * @tparam Draw Draw callable.
   * @param draw Receives the pipeline and canvas.
   * @return Rendered frame. */
  template <typename Draw> std::vector<Pixel> render(Draw draw) {
    return render_column_basis<W, H>(
        motion,
        [&](Pipeline<W, H> &pipeline, Canvas &canvas, const auto &) {
          draw(pipeline, canvas);
        },
        {}, true);
  }

  /**
   * @brief Scans the current mesh with a depth-dependent color.
   * @param pipeline Column-time render pipeline.
   * @param canvas Scan output.
   */
  void scan(Pipeline<W, H> &pipeline, Canvas &canvas) {
    float scale = 0.0f;
    const auto setup = [&](size_t, float size) { scale = 1.0f / size; };
    const auto shader = [&](const math::Vector &, Fragment &f) {
      const float depth = hs::clamp(-f.v1 * scale, 0.0f, 1.0f);
      f.color = Color4(
          Pixel(static_cast<uint16_t>(2000 + 60000 * depth), 20000, 30000), 1);
    };
    if (oriented)
      Scan::Mesh::draw_specialized<W, H>(*oriented, canvas, mesh, shader,
                                         scratch_arena_a, nullptr, setup);
    else
      Scan::Mesh::draw_specialized<W, H>(pipeline, canvas, mesh, shader,
                                         scratch_arena_b, nullptr, setup);
  }

  /**
   * @brief Captures the moving face and scans its deformed mesh.
   * @tparam Hook Callable receiving the canvas.
   * @param before_scan Callback after capture and before scanning.
   * @return Rendered frame.
   */
  template <typename Hook> std::vector<Pixel> draw(Hook before_scan) {
    Scan::mesh_capture_counters = {};
    return render([&](Pipeline<W, H> &pipeline, Canvas &canvas) {
      for (size_t i = 0; i < count; ++i)
        starts[i] = Scan::vertex_column(position(i, 0), *canvas.column_basis(),
                                        0.0f, W);
      Scan::pick_moving_faces<W>(canvas, mesh, moving.data(), reach,
                                 columns.data());
      for (size_t i = 0; i < count; ++i)
        if (moving[i])
          moving[i] = Scan::vertex_flags(reach);
      Scan::deform_mesh<W, H>(canvas, mesh,
                              Scan::VertexCapture{.active = true,
                                                  .columns = columns.data(),
                                                  .moving = moving.data(),
                                                  .start = starts.data(),
                                                  .reach = reach},
                              scratch_arena_b, position, [&] {
                                before_scan(canvas);
                                scan(pipeline, canvas);
                              });
    });
  }

  /**
   * @brief Scans the face held at one point in its motion.
   * @param fraction Frame fraction for the vertex positions.
   * @return Rendered frame.
   */
  std::vector<Pixel> frozen(float fraction) {
    for (size_t i = 0; i < count; ++i)
      mesh.vertices[i] = position(i, fraction);
    return render([&](Pipeline<W, H> &pipeline, Canvas &canvas) {
      scan(pipeline, canvas);
    });
  }

  /**
   * @brief Builds the reference from frozen draws at each column-pair time.
   * @return Rendered reference frame.
   */
  std::vector<Pixel> reference() {
    return column_time_oracle<W, H>([&](float u) { return frozen(u); });
  }
};

/** @brief Spinning star with alternating polar displacements. */
struct PolarStarMotion {
  size_t count; ///< Vertex count.
  float notch;  ///< Notch angle from the pole in radians.
  float tip;    ///< Tip angle from the pole in radians.
  float spin;   ///< Azimuth change over the frame in radians.
  float wobble; ///< Polar displacement amplitude in radians.
  bool north;   ///< True for the northern hemisphere.

  /** @brief Samples the star's spin.
   * @param i Vertex index.
   * @param u Frame fraction.
   * @return Azimuth in radians. */
  float azimuth(size_t i, float u) const {
    return math::TWO_PI_F * static_cast<float>(i) / count + spin * (u - 1.0f);
  }

  /** @brief Samples the star's wobble.
   * @param i Vertex index.
   * @param u Frame fraction.
   * @return Angle from the pole in radians. */
  float polar(size_t i, float u) const {
    return (i % 2 ? notch : tip) +
           wobble * (u - 1.0f) * (i % 4 < 2 ? 1.0f : -1.0f);
  }

  /** @brief Places a vertex around the selected pole.
   * @param angle Azimuth in radians.
   * @param radius Angle from the pole in radians.
   * @return Unit direction. */
  math::Vector place(float angle, float radius) const {
    const float y = cosf(radius);
    return math::Vector(sinf(radius) * cosf(angle), north ? y : -y,
                        sinf(radius) * sinf(angle));
  }

  /** @brief Samples a moving star vertex.
   * @param i Vertex index.
   * @param u Frame fraction.
   * @return Unit direction. */
  math::Vector operator()(size_t i, float u) const {
    return place(azimuth(i, u), polar(i, u));
  }
};

/**
 * @brief A face around a pole draws each column pair as the face stood at
 *        the pair's sweep time.
 * @param points Star points; the face alternates tip and notch vertices.
 * @param notch The notch vertices' polar angle; the tips' is 0.4 radians.
 * @param north Whether the face winds around the north pole.
 * @param turn Camera turn over the frame (radians).
 * @param grow Whether the face grows from a point over the frame, so that it
 *        is collapsed, and draws nothing, at the first column pair.
 * @param tilt Arc the face tips off the pole by, about the z axis; a tilted
 *        face reaches the pole (Scan::face_capture_interval()) without
 *        winding around it, so that only the column pairs near it scan.
 * @details Compares the deformed scan with frames of the face held at each
 * column pair's time, every column pair taken from its own time's frame.
 */
inline void check_polar_face_sweep(size_t points, float notch, bool north,
                                   float turn, bool grow = false,
                                   float tilt = 0.0f) {
  HS_CONTEXT("turn, tilt milliradians", static_cast<int>(turn * 1000.0f),
             static_cast<int>(tilt * 1000.0f));
  constexpr int W = 288;
  constexpr float SPIN = 0.2f, TIP = 0.4f, WOBBLE = 3.0f * math::PI_F / 180.0f;
  HS_CONTEXT("star points", static_cast<long long>(points));
  HS_CONTEXT("north", north ? 1 : 0);
  const size_t count = 2 * points;
  const PolarStarMotion star{count, notch, TIP, SPIN, WOBBLE, north};
  const auto position = [&](size_t i, float u) {
    const float polar = grow ? star.polar(i, 1.0f) * u : star.polar(i, u);
    return math::rotate(star.place(star.azimuth(i, u), polar),
                        math::make_rotation(math::Vector(0, 0, 1), tilt));
  };
  const math::Quaternion to =
      math::make_rotation(math::Vector(0.3f, 0.2f, 0.9f).normalized(), turn);
  const float reach = grow ? TIP + SPIN * sinf(TIP) : SPIN * sinf(TIP) + WOBBLE;
  PolarFaceCase test(count, reach, to, position);
  const std::vector<Pixel> drawn = test.draw([](Canvas &canvas) {
    HS_EXPECT_TRUE(canvas.column_basis()->mesh.face_sweep != nullptr);
  });
  const Scan::MeshCaptureCounters work = Scan::mesh_capture_counters;
  HS_EXPECT_EQ(work.polar_faces, size_t(1));
  HS_EXPECT_EQ(work.swept_faces, size_t(1));
  if (tilt != 0.0f) {
    HS_EXPECT_LT(work.sweep_columns, size_t(W / 2));
    HS_EXPECT_GT(work.sweep_columns, size_t(0));
  } else {
    // A face grown from a point culls at the first column.
    HS_EXPECT_EQ(work.sweep_columns, size_t(grow ? W / 2 - 1 : W / 2));
  }
  // Classification measures each moving vertex's motion at the frame's start
  // and middle, and the sweep's paths evaluate it there again.
  HS_EXPECT_EQ(work.evaluations, 4 * count);
  const std::vector<Pixel> expected = test.reference();
  using Geometry = math::DisplayGeometry<decltype(test)::H>;
  const bool has_pole_row =
      north ? Geometry::HAS_NORTH_POLE : Geometry::HAS_SOUTH_POLE;
  const int minimum_lit = tilt != 0.0f ? W : W * (has_pole_row ? 4 : 3);
  HS_EXPECT_GT(
      expect_frames_within("polar sweep", drawn, expected, POLAR_SWEEP_BOUND),
      minimum_lit);
}

/** @brief A deformed face covers its interior after a moving rigid pullback. */
inline void test_deformed_face_pads_follow_pullback() {
  constexpr int W = 288, H = 144;
  reset_globals();
  const ScopedTemporalSampling sampling(true);
  StubEffect effect(W, H);
  Canvas canvas(effect);
  math::Orientation<> orientation;
  const auto axis = math::Vector(0.3f, 0.8f, 0.5f).normalized();
  orientation.set(math::make_rotation(axis, 0.78f));
  orientation.push(math::make_rotation(axis, 0.9f));
  Pipeline<W, H, Filter::World::Orient> pipeline{orientation};
  pipeline.init_storage(persistent_arena);

  const std::array previous{
      math::Vector(1.0f, -0.13f, 0.7f).normalized(),
      math::Vector(1.0f, 0.18f, 0.7f).normalized(),
      math::Vector(1.0f, 0.02f, 1.0f).normalized(),
  };
  auto current = previous;
  for (size_t i = 0; i < current.size(); ++i) {
    current[i].y += i == 0 ? -0.025f : 0.025f;
    current[i] = current[i].normalized();
  }
  constexpr std::array<uint8_t, 1> COUNTS{3};
  constexpr std::array<uint16_t, 3> INDICES{0, 1, 2};
  MeshState mesh;
  build_meshstate(mesh, persistent_arena, current, COUNTS, INDICES);

  Scan::ColumnBasisTable<W, H> table;
  const math::Quaternion identity;
  const auto time = table.prepare(identity, identity, true);
  Scan::ColumnBasisScope installed(canvas, time);
  const uint16_t columns[2] = {0, W - 1};
  uint16_t start[3];
  uint8_t moving[3];
  for (size_t i = 0; i < previous.size(); ++i) {
    start[i] = Scan::vertex_column(previous[i], time, 0, W);
    moving[i] = Scan::vertex_flags(0.04f);
  }
  const Scan::VertexCapture capture{true, columns, moving, start, 0.04f};
  const auto vertex = [&](size_t i, float u) {
    return (previous[i] * (1.0f - u) + current[i] * u).normalized();
  };
  std::vector<bool> interior(W * H);
  Scan::deform_mesh<W, H>(canvas, mesh, capture, scratch_arena_a, vertex, [&] {
    Scan::Mesh::draw<W, H>(pipeline, canvas, mesh, shade_near_white,
                           scratch_arena_a);
    Scan::for_each_pulled_copy<W, H>(
        pipeline, canvas, [&](Scan::ScanRef &, auto &) {
          const auto &folded = *canvas.column_basis();
          HS_EXPECT_TRUE(!folded.mesh.face_copy && !folded.mesh.face_sweep);
          const auto pass = canvas.time_window().active
                                ? Scan::detail::FacePass::WINDOWED
                                : Scan::detail::FacePass::SHARED;
          if (folded.mesh.selected_faces &&
              folded.mesh.selected_faces[0] != pass)
            return;
          SDF::FaceStorage storage;
          const SDF::Face face({mesh.vertices.data(), current.size()}, INDICES,
                               storage, math::LatitudeGeometry(H), H, nullptr,
                               nullptr, 0.0f);
          const auto pieces = Scan::window_pieces<W>(canvas.clip().x_clip(),
                                                     canvas.time_window());
          for (int piece = 0; piece < pieces.count; ++piece)
            for (int x = pieces.lo[piece]; x < pieces.hi[piece]; ++x) {
              const int c = x % (W / 2);
              for (int y = 0; y < H; ++y) {
                const float sin_phi = (x < W / 2 ? 1.0f : -1.0f) *
                                      math::TrigLUT<W, H>::sin_phi[y];
                const auto local = Scan::basis_direction(
                    folded.azimuth[c], folded.up[c], sin_phi,
                    math::TrigLUT<W, H>::cos_phi[y]);
                SDF::DistanceResult distance;
                face.prepared().distance<false>(local, distance);
                if (distance.dist < 0.0f)
                  interior[y * W + x] = true;
              }
            }
        });
  });

  int covered = 0;
  int missed = 0;
  for (int y = 0; y < H; ++y)
    for (int x = 0; x < W; ++x)
      if (interior[y * W + x]) {
        ++covered;
        missed += canvas.data()[y * W + x].r <= 1000;
      }
  HS_EXPECT_GT(covered, 40);
  HS_EXPECT_EQ(missed, 0);
}

/** @brief Swept row bounds include the near-pole fringe of almost-meridian edges. */
inline void test_swept_face_rows_cover_near_pole_fringe() {
  constexpr int W = 288, H = 144;
  math::init_geometry_luts<W, H>();
  Scan::ColumnBasisTable<W, H> table;
  const auto time = table.prepare(math::Quaternion(), math::Quaternion(), true);
  for (bool north : {true, false})
    for (float turn : {0.0f, 0.11f, 0.57f}) {
      std::array<math::Vector, 3> vertices{
          math::Vector::from_spherical(0.01f + turn, math::PI_F / 180.0f),
          math::Vector::from_spherical(0.2f + turn, 0.5f),
          math::Vector::from_spherical(-0.2f + turn, 0.4f)};
      if (!north)
        for (auto &vertex : vertices)
          vertex.y = -vertex.y;
      std::array<Spacetime::Worldline, 3> paths;
      for (size_t k = 0; k < paths.size(); ++k)
        paths[k] = Spacetime::Worldline::chord(vertices[k], vertices[k]);
      std::array<uint8_t, 1024> storage;
      Arena arena(storage.data(), storage.size());
      const Scan::PoleFaceSweep sweep{0, paths.data(), paths.size(), north};
      Scan::SweptFace<W, H> face(sweep, arena);
      SDF::FaceScratchBuffer scratch;
      const std::array<uint16_t, 3> INDICES{0, 1, 2};
      SDF::PreparedFace reference(vertices, INDICES, scratch,
                                  math::LatitudeGeometry(H), H, nullptr,
                                  nullptr, math::TWO_PI_F / W);
      size_t lit = 0, missing = 0, bounded = 0;
      for (int x = 0; x < W / 2; ++x) {
        SDF::Bounds rows[2];
        face.column(time, x, 3, rows);
        for (int arm = 0; arm < 2; ++arm) {
          if (rows[arm].y_min <= rows[arm].y_max)
            bounded += rows[arm].y_max - rows[arm].y_min + 1;
          for (int y = 0; y < H; ++y) {
            const float sp =
                (arm ? -1.0f : 1.0f) * math::TrigLUT<W, H>::sin_phi[y];
            const auto p = time.azimuth[x] * sp +
                           time.up[x] * math::TrigLUT<W, H>::cos_phi[y];
            SDF::DistanceResult result;
            reference.distance<false>(p, result);
            if (Scan::solid_coverage(result.dist, math::TWO_PI_F / W) <=
                Scan::MIN_ALPHA)
              continue;
            ++lit;
            missing += y < rows[arm].y_min || y > rows[arm].y_max;
          }
        }
      }
      HS_EXPECT_GT(lit, size_t{W});
      HS_EXPECT_EQ(missing, size_t{0});
      HS_EXPECT_LT(bounded, size_t{W * H / 4});
    }
}

/** @brief Convex and starred polar faces match the per-column time reference. */
inline void test_mesh_polar_face_sweep() {
  check_polar_face_sweep(4, 0.36f, true, 0.02f);
  check_polar_face_sweep(6, 0.12f, true, 0.0f);
  check_polar_face_sweep(6, 0.12f, false, 0.02f);
  check_polar_face_sweep(3, 0.05f, true, 0.02f);
  check_polar_face_sweep(4, 0.2f, false, 0.0f);
  check_polar_face_sweep(3, 0.12f, true, 0.0f);
  check_polar_face_sweep(4, 0.2f, true, 0.02f, true);
  check_polar_face_sweep(6, 0.12f, true, 0.02f, false, 0.485f);

  constexpr float TIP = 0.4f, SPIN = 0.2f;
  using Case = PolarFaceCase<PolarStarMotion>;
  const math::Orientation<> flip(math::make_rotation(math::X_AXIS, math::PI_F));
  Pipeline<Case::W, Case::H, Filter::World::Orient> pipeline{flip};
  ScratchScope scope(persistent_arena);
  pipeline.init_storage(persistent_arena);
  for (float notch : {TIP, 0.12f}) {
    HS_CONTEXT("flipped notch milliradians", static_cast<int>(notch * 1000));
    const PolarStarMotion star{8, notch, TIP, SPIN, 0.0f, true};
    Case test(star.count, SPIN * sinf(TIP), {}, star);
    test.oriented = &pipeline;
    const auto drawn = test.draw([](Canvas &canvas) {
      HS_EXPECT_TRUE(canvas.column_basis()->mesh.face_sweep != nullptr);
    });
    HS_EXPECT_EQ(Scan::mesh_capture_counters.swept_faces, size_t(1));
    HS_EXPECT_GT(expect_frames_within("flipped polar sweep", drawn,
                                      test.reference(), POLAR_SWEEP_BOUND),
                 Case::W);
  }
}

/**
 * @brief A face reaching a pole, too slow for its single placement to
 *        stray a pixel, draws in each half-arm window's scan, its vertices
 *        captured near the window's time.
 * @param points Star points; the face alternates tip and notch vertices.
 * @param notch The notch vertices' polar angle; the tips' is 0.2 radians.
 * @param north Whether the face winds around the north pole.
 * @param turn Camera turn over the frame (radians).
 * @details Compares the deformed scan and the face held at the endpoint with
 * frames of the face at each column pair's time.
 */
inline void check_polar_face_windows(size_t points, float notch, bool north,
                                     float turn) {
  constexpr float SPIN = 0.05f, TIP = 0.2f, WOBBLE = 0.5f * math::PI_F / 180.0f;
  HS_CONTEXT("star points", static_cast<long long>(points));
  HS_CONTEXT("north", north ? 1 : 0);
  const size_t count = 2 * points;
  const PolarStarMotion position{count, notch, TIP, SPIN, WOBBLE, north};
  const math::Quaternion to =
      math::make_rotation(math::Vector(0.3f, 0.2f, 0.9f).normalized(), turn);
  const float reach = SPIN * sinf(TIP) + WOBBLE;
  PolarFaceCase test(count, reach, to, position);
  const std::vector<Pixel> drawn = test.draw([](Canvas &) {});
  const Scan::MeshCaptureCounters work = Scan::mesh_capture_counters;
  HS_EXPECT_EQ(work.polar_faces, size_t(1));
  HS_EXPECT_EQ(work.swept_faces, size_t(0));
  HS_EXPECT_EQ(work.face_copies, size_t(0));
  HS_EXPECT_GE(work.scans, size_t(1));
  HS_EXPECT_LE(work.scans, size_t(2));
  // Classification measures each moving vertex's motion at the frame's start
  // and middle.
  HS_EXPECT_EQ(work.evaluations, work.captures + 2 * count);
  HS_EXPECT_LE(work.captures, work.scans * count);
  const std::vector<Pixel> held = test.frozen(1.0f);
  const std::vector<Pixel> expected = test.reference();
  const auto errors = [&](const std::vector<Pixel> &frame) {
    constexpr size_t W = decltype(test)::W;
    std::array<double, 2> sum{};
    for (size_t i = 0; i < expected.size(); ++i) {
      const size_t half = (i % (W / 2)) / (W / 4);
      sum[half] += channel_gap_sum(frame[i], expected[i]);
    }
    return sum;
  };
  const auto drawn_errors = errors(drawn), held_errors = errors(held);
  HS_EXPECT_GT(held_errors[0] + held_errors[1], 0.0);
  for (size_t half = 0; half < held_errors.size(); ++half) {
    HS_CONTEXT("half-arm window", half);
    if (held_errors[half] != 0.0)
      HS_EXPECT_LT(drawn_errors[half], held_errors[half]);
  }
}

/** @brief Half-arm windows improve column timing for faces around either pole. */
inline void test_mesh_polar_face_windows() {
  check_polar_face_windows(6, 0.12f, true, 0.0f);
  check_polar_face_windows(6, 0.12f, false, 0.02f);
  check_polar_face_windows(3, 0.12f, true, 0.02f);
  check_polar_face_windows(4, 0.2f, false, 0.0f);
}

} // namespace hs_test::scan_tests
