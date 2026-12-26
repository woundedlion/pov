/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file
 * @brief Scan pull-back fixtures and cases. */

#include <algorithm>
#include <complex>
#include "core/render/placement_binding.h"
#include "core/render/shading.h"
#include "tests/scan/column_basis.h"

namespace hs_test::scan_tests {

// ============================================================================
// Scans pulled back through world stages that move points
// ============================================================================

static_assert(Scan::pulls_back_world<Pipeline<96, 48, Filter::World::Orient>>);
static_assert(
    Scan::pulls_back_world<
        Pipeline<96, 48, Filter::World::Replicate<96>, Filter::World::Orient,
                 Filter::Screen::AntiAlias<96, 48>>>);
static_assert(Scan::pulls_back_world<
              Pipeline<96, 48, Filter::World::VertexReplicate<3>>>);
static_assert(
    Scan::pulls_back_world<Pipeline<96, 48, Filter::World::OrientSlice>>);
static_assert(!Scan::pulls_back_world<Pipeline<96, 48>>);
static_assert(!Scan::pulls_back_world<Pipeline<96, 48, Filter::World::Hole>>);
static_assert(Scan::pulls_back_world<Pipeline<96, 48, Filter::World::Mobius>>);
static_assert(Scan::pulls_back_per_pixel<
              Pipeline<96, 48, Filter::World::Orient, Filter::World::Mobius>>);
static_assert(Scan::pulls_back_world<
              Pipeline<96, 48, Filter::World::Hole, Filter::World::Orient,
                       Filter::World::OrientSlice>>);
static_assert(Scan::pullback_stage_count<
                  Pipeline<96, 48, Filter::World::Orient, Filter::World::Hole,
                           Filter::Screen::AntiAlias<96, 48>>> == 1);

/** @brief Unit normal of the pulled-back test shapes at the identity pose. */
inline const math::Vector PULLED_NORMAL =
    math::Vector(0.8f, 0.2f, -0.56f).normalized();

/** @brief Unit normal of the slice fixture's southern star. */
inline const math::Vector PULLED_SOUTH =
    math::Vector(0.5f, -0.7f, 0.5f).normalized();
/** @brief Unit normal of the slice fixture's northern star. */
inline const math::Vector PULLED_NORTH =
    math::Vector(-0.4f, 0.7f, 0.6f).normalized();
/** @brief Slice fixture star radius, in hemisphere units. */
inline constexpr float SLICE_STAR_RADIUS = 0.15f;

/** @brief Start transform for moving Mobius probes. */
inline const math::MobiusParams MOBIUS_START{1.0f, 0.0f, 0.1f, 0.0f,
                                             0.0f, 0.1f, 1.0f, 0.0f};
/** @brief End transform for moving Mobius probes. */
inline const math::MobiusParams MOBIUS_END{1.2f, 0.3f,  0.2f, -0.2f,
                                           0.1f, 0.25f, 0.9f, 0.1f};
/** @brief Non-isometric transform for the stretching probes. */
inline const math::MobiusParams MOBIUS_STRETCH{1.3f,  0.2f, 0.25f, -0.1f,
                                               0.15f, 0.3f, 0.9f,  0.0f};
/** @brief Unitary rotation for the isometric probes. */
inline const math::MobiusParams MOBIUS_SPIN = [] {
  constexpr float HALF_ANGLE = 0.45f;
  const float cosine = cosf(HALF_ANGLE), sine = sinf(HALF_ANGLE);
  return math::MobiusParams(cosine, sine, 0, 0, 0, 0, cosine, -sine);
}();

/** @brief Solid and stroke draws at a pose, through any pipeline. */
template <int W, int H> struct PulledDraws {
  /** @brief Solid star drawn at @p q.
   * @param pipeline Destination pipeline.
   * @param canvas Destination canvas.
   * @param q Pose turning the star from its identity placement. */
  template <typename P>
  static void solid(P &pipeline, Canvas &canvas, const math::Quaternion &q) {
    Scan::Star::draw_solid<W, H>(
        pipeline, canvas,
        Render::Star(math::make_basis(q, PULLED_NORMAL), 0.3f, 5),
        Color4(Pixel(52000, 21000, 9000), 0.9f));
  }
  /** @brief Ring stroke drawn at @p q.
   * @param pipeline Destination pipeline.
   * @param canvas Destination canvas.
   * @param q Pose turning the ring from its identity placement. */
  template <typename P>
  static void stroke(P &pipeline, Canvas &canvas, const math::Quaternion &q) {
    const SDF::Ring ring(Render::Ring(math::make_basis(q, PULLED_NORMAL), 0.5f),
                         0.05f);
    Scan::rasterize<W, H, false>(pipeline, canvas, ring, basis_flat_shader);
  }
};

/** @brief The folded sweep bounds static turns near zero and a half turn. */
inline void test_scan_pulled_copy_sweep_bound() {
  constexpr int W = 4, H = 4;
  hs_test::StubEffect fx(W, H);
  Canvas canvas(fx);
  for (const float angle : {2e-4f, math::PI_F - 0.006f, math::PI_F - 2e-4f}) {
    math::Orientation<> orientation(math::make_rotation(math::Y_AXIS, angle));
    Pipeline<W, H, Filter::World::Orient> oriented(orientation);
    float arc = 0.0f;
    Scan::for_each_pulled_copy<W, H>(oriented, canvas,
                                     [&](Scan::ScanRef &, auto &) {
                                       arc = canvas.column_basis()->sweep_arc;
                                     });
    HS_EXPECT_GE(arc, angle);
    HS_EXPECT_LT(arc, angle + 2e-4f);
  }
}

/**
 * @brief Scans through World::Orient match the shapes turned by its pose, at
 *        frame time and at each column's sweep time.
 */
inline void test_scan_pulls_back_through_orient() {
  constexpr int W = 96, H = 48;
  using Draws = PulledDraws<W, H>;
  const ScopedPoleLod lod(0.0f);
  const BasisMotion motion = tilted_motion();
  math::Orientation<> orientation(motion.previous);
  orientation.push(motion.current);
  Pipeline<W, H, Filter::World::Orient> oriented(orientation);
  for (const bool solid : {true, false}) {
    HS_CONTEXT(solid ? "solid" : "stroke");
    const auto draw = [&](auto &pipeline, Canvas &canvas,
                          const math::Quaternion &q) {
      if (solid)
        Draws::solid(pipeline, canvas, q);
      else
        Draws::stroke(pipeline, canvas, q);
    };
    const auto pulled = [&](auto &pipeline, Canvas &canvas) {
      draw(pipeline, canvas, math::Quaternion());
    };
    {
      const ScopedTemporalSampling frame_time(false);
      HS_EXPECT_GT(expect_factored_tolerance<W>(
                       "frame time", render_through<W, H>(oriented, pulled),
                       render_stub_frame<W, H>(
                           [&](Pipeline<W, H> &pipeline, Canvas &canvas) {
                             draw(pipeline, canvas, motion.current);
                           })),
                   40);
    }
    HS_EXPECT_GT(expect_factored_tolerance<W>(
                     "column time", render_through<W, H>(oriented, pulled),
                     render_column_oracle<W, H>(motion, draw)),
                 40);
  }
}

/**
 * @brief Scans through Replicate, VertexReplicate and Replicate before Orient
 *        match every copy of the shape turned by its poses.
 */
inline void test_scan_pulls_back_through_replicas() {
  constexpr int W = 96, H = 48;
  using Draws = PulledDraws<W, H>;
  const ScopedPoleLod lod(0.0f);
  constexpr int COPIES = 3;
  const auto turn = [](int k) {
    return math::make_rotation(math::Y_AXIS, 2.0f * math::PI_F * k / COPIES);
  };
  const auto pulled = [](auto &pipeline, Canvas &canvas) {
    Draws::stroke(pipeline, canvas, math::Quaternion());
    Draws::solid(pipeline, canvas, math::Quaternion());
  };
  const auto copies = [](Pipeline<W, H> &pipeline, Canvas &canvas,
                         const auto &pose) {
    for (int k = 0; k < COPIES; ++k)
      Draws::stroke(pipeline, canvas, pose(k));
    for (int k = 0; k < COPIES; ++k)
      Draws::solid(pipeline, canvas, pose(k));
  };

  Pipeline<W, H, Filter::World::Replicate<W>> replicated(COPIES);
  HS_EXPECT_GT(expect_factored_tolerance<W>(
                   "replicate", render_through<W, H>(replicated, pulled),
                   render_stub_frame<W, H>(
                       [&](Pipeline<W, H> &pipeline, Canvas &canvas) {
                         copies(pipeline, canvas, turn);
                       })),
               200);

  const math::Vector vertices[COPIES] = {math::Vector(0.0f, 1.0f, 0.0f),
                                         math::Vector(0.6f, -0.8f, 0.0f),
                                         math::Vector(-0.36f, -0.48f, 0.8f)};
  Pipeline<W, H, Filter::World::VertexReplicate<COPIES>> vertex(vertices);
  const auto vertex_pose = [&](int k) {
    return math::make_rotation(vertices[0], vertices[k]);
  };
  HS_EXPECT_GT(expect_factored_tolerance<W>(
                   "vertex replicate", render_through<W, H>(vertex, pulled),
                   render_stub_frame<W, H>(
                       [&](Pipeline<W, H> &pipeline, Canvas &canvas) {
                         copies(pipeline, canvas, vertex_pose);
                       })),
               200);

  const BasisMotion motion = tilted_motion();
  math::Orientation<> orientation(motion.previous);
  orientation.push(motion.current);
  Pipeline<W, H, Filter::World::Replicate<W>, Filter::World::Orient> spun(
      COPIES, orientation);
  HS_EXPECT_GT(
      expect_factored_tolerance<W>(
          "replicate then orient", render_through<W, H>(spun, pulled),
          render_state_oracle<W, H>([&](Pipeline<W, H> &pipeline,
                                        Canvas &canvas, float u) {
            const math::Quaternion q =
                math::slerp(motion.previous, motion.current, u).normalized();
            copies(pipeline, canvas, [&](int k) { return q * turn(k); });
          })),
      200);
}

/** @brief Finds the filled pole of a star.
 * @param star Shape to probe.
 * @param normal Candidate pole.
 * @return The normal or its antipode, whichever is inside the star. */
inline math::Vector star_interior(const SDF::Star &star,
                                  const math::Vector &normal) {
  return SDF::distance_of(star, normal).dist < 0.0f ? normal : -normal;
}

/**
 * @brief A scan through World::OrientSlice turns each part of a shape by the
 *        pose of the slice it lies in, at frame time and column time.
 */
inline void test_scan_pulls_back_through_orient_slice() {
  constexpr int W = 96, H = 48;
  const ScopedPoleLod lod(0.0f);
  const BasisMotion swing{math::make_rotation(math::Y_AXIS, 0.4f),
                          math::make_rotation(math::Y_AXIS, 0.7f)};
  const BasisMotion tilt = tilted_motion(0.2f);
  math::Orientation<> slices[2] = {math::Orientation<>(swing.previous),
                                   math::Orientation<>(tilt.previous)};
  slices[0].push(swing.current);
  slices[1].push(tilt.current);
  Pipeline<W, H, Filter::World::OrientSlice> sliced(Filter::World::OrientSlice(
      std::span<const math::Orientation<>>(slices), math::Y_AXIS));
  const math::Basis south_basis =
      math::make_basis(math::Quaternion(), PULLED_SOUTH);
  const math::Basis north_basis =
      math::make_basis(math::Quaternion(), PULLED_NORTH);
  const SDF::Star south_star(Render::Star(south_basis, SLICE_STAR_RADIUS, 5));
  const SDF::Star north_star(Render::Star(north_basis, SLICE_STAR_RADIUS, 5));
  const auto pulled = [&](auto &pipeline, Canvas &canvas) {
    const SDF::Union<SDF::Star, SDF::Star> both(south_star, north_star);
    Scan::rasterize<W, H, false>(pipeline, canvas, both, basis_flat_shader);
  };
  const Filter::World::OrientSlice selector(
      std::span<const math::Orientation<>>(slices), math::Y_AXIS);
  const auto slice_of = [&](const SDF::Star &star, const math::Vector &normal) {
    return selector.slice_of(star_interior(star, normal));
  };
  const size_t south_slice = slice_of(south_star, PULLED_SOUTH);
  HS_EXPECT_NE(south_slice, slice_of(north_star, PULLED_NORTH));
  const auto parts = [&](Pipeline<W, H> &pipeline, Canvas &canvas,
                         const math::Quaternion &q0,
                         const math::Quaternion &q1) {
    const math::Basis turned_south =
        math::make_basis(south_slice ? q1 : q0, PULLED_SOUTH);
    const math::Basis turned_north =
        math::make_basis(south_slice ? q0 : q1, PULLED_NORTH);
    const SDF::Star first(Render::Star(
        south_slice ? turned_north : turned_south, SLICE_STAR_RADIUS, 5));
    const SDF::Star second(Render::Star(
        south_slice ? turned_south : turned_north, SLICE_STAR_RADIUS, 5));
    Scan::rasterize<W, H, false>(pipeline, canvas, first, basis_flat_shader);
    Scan::rasterize<W, H, false>(pipeline, canvas, second, basis_flat_shader);
  };
  {
    const ScopedTemporalSampling frame_time(false);
    HS_EXPECT_GT(expect_factored_tolerance<W>(
                     "frame time", render_through<W, H>(sliced, pulled),
                     render_stub_frame<W, H>(
                         [&](Pipeline<W, H> &pipeline, Canvas &canvas) {
                           parts(pipeline, canvas, swing.current, tilt.current);
                         })),
                 20);
  }
  HS_EXPECT_GT(
      expect_factored_tolerance<W>(
          "column time", render_through<W, H>(sliced, pulled),
          render_state_oracle<W, H>([&](Pipeline<W, H> &pipeline,
                                        Canvas &canvas, float u) {
            parts(pipeline, canvas,
                  math::slerp(swing.previous, swing.current, u).normalized(),
                  math::slerp(tilt.previous, tilt.current, u).normalized());
          })),
      20);
}

/**
 * @brief A scan through World::Orient under a rotated canvas basis matches
 *        the shape moved to each column's sweep time, then turned by the pose.
 */
inline void test_scan_pulls_back_under_column_basis() {
  constexpr int W = 96, H = 48;
  using Draws = PulledDraws<W, H>;
  const ScopedPoleLod lod(0.0f);
  const BasisMotion motion = tilted_motion();
  const math::Quaternion pose =
      math::make_rotation(math::Vector(0.2f, 0.9f, 0.4f).normalized(), 1.1f);
  math::Orientation<> orientation(pose);
  Pipeline<W, H, Filter::World::Orient> oriented(orientation);
  auto table = std::make_unique<Scan::ColumnBasisTable<W, H>>();
  const Scan::ColumnBasis time =
      table->prepare(motion.previous, motion.current);
  HS_EXPECT_TRUE(time.azimuth != nullptr);
  HS_EXPECT_GT(expect_factored_tolerance<W>(
                   "orient under basis",
                   render_through<W, H>(
                       oriented,
                       [&](auto &pipeline, Canvas &canvas) {
                         Draws::solid(pipeline, canvas, motion.current);
                       },
                       &time),
                   render_column_oracle<W, H>(
                       motion,
                       [&](Pipeline<W, H> &pipeline, Canvas &canvas,
                           const math::Quaternion &q) {
                         Draws::solid(pipeline, canvas, pose * q);
                       })),
               40);
}

/**
 * @brief Slice selection follows each point before the canvas's rotation, the
 *        world point OrientSlice sees, at each column's sweep time.
 */
inline void test_scan_pulls_back_orient_slice_under_column_basis() {
  constexpr int W = 96, H = 48;
  const ScopedPoleLod lod(0.0f);
  const BasisMotion motion{
      math::Quaternion(),
      math::make_rotation(math::Vector(0.3f, 0.2f, 0.9f).normalized(), 0.3f)};
  math::Orientation<> slices[2] = {
      math::Orientation<>(math::make_rotation(math::Y_AXIS, 0.6f)),
      math::Orientation<>(math::make_rotation(
          math::Vector(1.0f, 0.3f, 0.0f).normalized(), 0.4f))};
  const Filter::World::OrientSlice selector(
      std::span<const math::Orientation<>>(slices), math::Y_AXIS);
  Pipeline<W, H, Filter::World::OrientSlice> sliced(Filter::World::OrientSlice(
      std::span<const math::Orientation<>>(slices), math::Y_AXIS));
  const auto slice_of = [&](const math::Vector &normal,
                            const math::Quaternion &q) {
    const math::Basis basis = math::make_basis(q, normal);
    const SDF::Star star(Render::Star(basis, SLICE_STAR_RADIUS, 5));
    return selector.slice_of(star_interior(star, basis.v));
  };
  HS_EXPECT_NE(slice_of(PULLED_SOUTH, motion.current),
               slice_of(PULLED_NORTH, motion.current));
  auto table = std::make_unique<Scan::ColumnBasisTable<W, H>>();
  const Scan::ColumnBasis time =
      table->prepare(motion.previous, motion.current);
  const auto pulled = [&](auto &pipeline, Canvas &canvas) {
    const math::Basis a = math::make_basis(motion.current, PULLED_SOUTH);
    const math::Basis b = math::make_basis(motion.current, PULLED_NORTH);
    const SDF::Star sa(Render::Star(a, SLICE_STAR_RADIUS, 5));
    const SDF::Star sb(Render::Star(b, SLICE_STAR_RADIUS, 5));
    const SDF::Union<SDF::Star, SDF::Star> both(sa, sb);
    Scan::rasterize<W, H, false>(pipeline, canvas, both, basis_flat_shader);
  };
  const auto expected = render_state_oracle<W, H>(
      [&](Pipeline<W, H> &pipeline, Canvas &canvas, float u) {
        const math::Quaternion q =
            math::slerp(motion.previous, motion.current, u).normalized();
        for (size_t slice : {0u, 1u})
          for (const math::Vector &normal : {PULLED_SOUTH, PULLED_NORTH})
            if (slice_of(normal, q) == slice) {
              const math::Basis basis =
                  math::make_basis(slices[slice].get() * q, normal);
              const SDF::Star star(Render::Star(basis, SLICE_STAR_RADIUS, 5));
              Scan::rasterize<W, H, false>(pipeline, canvas, star,
                                           basis_flat_shader);
            }
      });
  HS_EXPECT_GT(expect_factored_tolerance<W>(
                   "slice under basis",
                   render_through<W, H>(sliced, pulled, &time), expected),
               20);
}

/**
 * @brief OrientSlice after Orient selects by the oriented point, and a Hole
 *        ahead of Orient masks the point before it turns.
 */
inline void test_scan_pulls_back_through_later_and_identity_stages() {
  constexpr int W = 96, H = 48;
  using Draws = PulledDraws<W, H>;
  const ScopedPoleLod lod(0.0f);
  const BasisMotion motion = tilted_motion();
  math::Orientation<> orientation(motion.previous);
  orientation.push(motion.current);

  const math::Vector origin =
      math::rotate(PULLED_NORMAL, math::make_rotation(math::Y_AXIS, 0.2f));
  Pipeline<W, H, Filter::World::Hole, Filter::World::Orient> holed(
      Filter::World::Hole(origin, 0.25f), orientation);
  const auto pulled = [](auto &pipeline, Canvas &canvas) {
    Draws::solid(pipeline, canvas, math::Quaternion());
    Draws::stroke(pipeline, canvas, math::Quaternion());
  };
  const auto through_hole = [&](const math::Quaternion &q) {
    return [&, q](Pipeline<W, H> &, Canvas &canvas) {
      Pipeline<W, H, Filter::World::Hole> hole(
          Filter::World::Hole(math::rotate(origin, q), 0.25f));
      Draws::solid(hole, canvas, q);
      Draws::stroke(hole, canvas, q);
    };
  };
  {
    const ScopedTemporalSampling frame_time(false);
    HS_EXPECT_GT(expect_factored_tolerance<W>(
                     "hole frame time", render_through<W, H>(holed, pulled),
                     render_stub_frame<W, H>(through_hole(motion.current))),
                 40);
  }
  HS_EXPECT_GT(
      expect_factored_tolerance<W>(
          "hole column time", render_through<W, H>(holed, pulled),
          render_state_oracle<W, H>([&](Pipeline<W, H> &pipeline,
                                        Canvas &canvas, float u) {
            through_hole(
                math::slerp(motion.previous, motion.current, u).normalized())(
                pipeline, canvas);
          })),
      40);

  const ScopedTemporalSampling frame_time(false);
  for (bool flip : {false, true}) {
    const auto turn =
        flip ? math::make_rotation(math::X_AXIS, math::PI_F)
             : math::make_rotation(math::Vector(0.1f, 0.3f, 0.9f).normalized(),
                                   0.5f);
    math::Orientation<> turned(turn);
    math::Orientation<> slices[2] = {
        math::Orientation<>(math::make_rotation(math::Y_AXIS, 0.6f)),
        math::Orientation<>(math::make_rotation(math::X_AXIS, 0.4f))};
    const Filter::World::OrientSlice selector(
        std::span<const math::Orientation<>>(slices), math::Y_AXIS);
    Pipeline<W, H, Filter::World::Orient, Filter::World::OrientSlice> later(
        turned,
        Filter::World::OrientSlice(std::span<const math::Orientation<>>(slices),
                                   math::Y_AXIS));
    const math::Basis sb = math::make_basis(math::Quaternion(), PULLED_SOUTH);
    const math::Basis nb = math::make_basis(math::Quaternion(), PULLED_NORTH);
    const SDF::Star south_star(Render::Star(sb, SLICE_STAR_RADIUS, 5));
    const SDF::Star north_star(Render::Star(nb, SLICE_STAR_RADIUS, 5));
    const auto slice_of = [&](const SDF::Star &star, const math::Vector &n) {
      return selector.slice_of(math::rotate(star_interior(star, n), turn));
    };
    if (flip)
      for (const auto &normal : {PULLED_SOUTH, PULLED_NORTH})
        HS_EXPECT_NE(selector.slice_of(normal),
                     selector.slice_of(math::rotate(normal, turn)));
    HS_EXPECT_NE(slice_of(south_star, PULLED_SOUTH),
                 slice_of(north_star, PULLED_NORTH));
    HS_EXPECT_GT(
        expect_factored_tolerance<W>(
            "slice after orient",
            render_through<W, H>(later,
                                 [&](auto &pipeline, Canvas &canvas) {
                                   const SDF::Union<SDF::Star, SDF::Star> both(
                                       south_star, north_star);
                                   Scan::rasterize<W, H, false>(
                                       pipeline, canvas, both,
                                       basis_flat_shader);
                                 }),
            render_stub_frame<W, H>(
                [&](Pipeline<W, H> &pipeline, Canvas &canvas) {
                  for (size_t slice : {0u, 1u})
                    for (const math::Vector &normal :
                         {PULLED_SOUTH, PULLED_NORTH}) {
                      const SDF::Star &star =
                          normal.y < 0.0f ? south_star : north_star;
                      if (slice_of(star, normal) != slice)
                        continue;
                      const math::Basis basis =
                          math::make_basis(slices[slice].get() * turn, normal);
                      const SDF::Star moved(
                          Render::Star(basis, SLICE_STAR_RADIUS, 5));
                      Scan::rasterize<W, H, false>(pipeline, canvas, moved,
                                                   basis_flat_shader);
                    }
                })),
        20);
  }
}

/** @brief A solid spherical cap, for Mobius image checks. */
struct PulledCap {
  static constexpr bool is_solid = true; ///< Filled.
  math::Vector center;                   ///< Unit cap centre.
  float radius;                          ///< Angular radius (radians).

  /** @brief Every row.
   * @tparam H Canvas height.
   * @return Rows 0 to H - 1. */
  template <int H> SDF::Bounds get_vertical_bounds() const {
    return {0, H - 1};
  }

  /** @brief Requests whole rows.
   * @return false. */
  template <int W, int H, typename OutFn>
  bool get_horizontal_intervals(int, OutFn &&) const {
    return false;
  }

  /** @brief Angular distance to the cap's edge.
   * @param p Unit query direction.
   * @param res Receives the signed distance. */
  template <bool ComputeUVs>
  void distance(const math::Vector &p, SDF::DistanceResult &res) const {
    const float d =
        acosf(hs::clamp(math::dot(p, center), -1.0f, 1.0f)) - radius;
    res = SDF::DistanceResult(d, 0.0f, d, 0.0f, radius);
  }
};
/** @brief Cap before the Mobius image is applied. */
inline const PulledCap MOBIUS_CAP{math::Vector(0.4f, -0.2f, 0.9f).normalized(),
                                  0.35f};

/**
 * @brief The cap a Mobius map sends a cap to: the circle through three mapped
 *        boundary points, on the side of the mapped centre.
 * @param cap Source cap.
 * @param map Mobius coefficients.
 * @return The image cap.
 */
inline PulledCap mobius_image_cap(const PulledCap &cap,
                                  const math::MobiusParams &map) {
  const math::Basis basis = math::make_basis(math::Quaternion(), cap.center);
  math::Vector edge[3];
  for (int k = 0; k < 3; ++k) {
    const float a = 2.0f * math::PI_F * k / 3.0f;
    const math::Vector tangent = basis.u * cosf(a) + basis.w * sinf(a);
    edge[k] = math::mobius_transform(
        cap.center * cosf(cap.radius) + tangent * sinf(cap.radius), map);
  }
  math::Vector normal =
      math::cross(edge[1] - edge[0], edge[2] - edge[0]).normalized();
  const math::Vector inside = math::mobius_transform(cap.center, map);
  if (math::dot(inside - edge[0], normal) < 0.0f)
    normal = -normal;
  const float offset = math::dot(edge[0], normal);
  return {normal, acosf(hs::clamp(offset, -1.0f, 1.0f))};
}

/** @brief Constant-colour shader of the Mobius checks.
 * @param f Output fragment. */
inline void mobius_cap_shader(const math::Vector &, Fragment &f) {
  f.color = Color4(Pixel(60000, 30000, 10000), 1.0f);
}

/**
 * @brief Compares a pulled-back Mobius render with its analytic image: the
 *        anti-aliased edge stays one pixel wide, so each pixel and the total
 *        coverage agree within the edge's first-order error.
 * @param label Context.
 * @param actual Pulled-back render.
 * @param expected Image-cap render.
 */
inline void expect_mobius_image(const char *label,
                                const std::vector<Pixel> &actual,
                                const std::vector<Pixel> &expected) {
  HS_CONTEXT(label);
  double sum_actual = 0.0, sum_expected = 0.0;
  int worst = 0;
  for (size_t i = 0; i < expected.size(); ++i) {
    sum_actual += actual[i].r;
    sum_expected += expected[i].r;
    worst = std::max(worst, std::abs(int(actual[i].r) - expected[i].r));
  }
  HS_EXPECT_GT(sum_expected, 60000.0 * 30);
  HS_EXPECT_LE(worst, 60000 / 8);
  HS_EXPECT_LT(std::fabs(sum_actual - sum_expected), 0.02 * sum_expected);
}

/**
 * @brief Scans through World::Mobius match the map's image: a unitary map is
 *        the rotation it applies, a stretching one the image cap, and
 *        Orient before a stretching map the image of the turned cap.
 */
inline void test_scan_pulls_back_through_mobius() {
  constexpr int W = 96, H = 48;
  const ScopedPoleLod lod(0.0f);
  const PulledCap &cap = MOBIUS_CAP;
  const auto draw_cap = [](const PulledCap &shape) {
    return [shape](auto &pipeline, Canvas &canvas) {
      Scan::rasterize<W, H, false>(pipeline, canvas, shape, mobius_cap_shader);
    };
  };
  const ScopedTemporalSampling frame_time(false);

  math::MobiusParams spin = MOBIUS_SPIN;
  Render::MobiusPlacement spin_placement(spin);
  spin_placement.reset();
  Pipeline<W, H, Filter::World::Mobius> spun(spin_placement);
  const PulledCap spun_cap{math::mobius_transform(cap.center, spin),
                           cap.radius};
  HS_EXPECT_GT(expect_factored_tolerance<W>(
                   "unitary", render_through<W, H>(spun, draw_cap(cap)),
                   render_stub_frame<W, H>(draw_cap(spun_cap))),
               30);

  math::MobiusParams stretch = MOBIUS_STRETCH;
  Render::MobiusPlacement stretch_placement(stretch);
  stretch_placement.reset();
  Pipeline<W, H, Filter::World::Mobius> mapped(stretch_placement);
  expect_mobius_image(
      "stretching", render_through<W, H>(mapped, draw_cap(cap)),
      render_stub_frame<W, H>(draw_cap(mobius_image_cap(cap, stretch))));

  const math::Quaternion turn =
      math::make_rotation(math::Vector(0.2f, 1.0f, 0.1f).normalized(), 0.7f);
  math::Orientation<> fixed(turn);
  Pipeline<W, H, Filter::World::Orient, Filter::World::Mobius> chained(
      fixed, stretch_placement);
  const PulledCap turned{math::rotate(cap.center, turn), cap.radius};
  expect_mobius_image(
      "orient then mobius", render_through<W, H>(chained, draw_cap(cap)),
      render_stub_frame<W, H>(draw_cap(mobius_image_cap(turned, stretch))));
}

/**
 * @brief Renders two frames through World::Mobius, its parameters moving
 *        from one map to another between them.
 * @tparam W,H Canvas dimensions.
 * @tparam DrawFn Callable `(Pipeline<W, H, Filter::World::Mobius> &, Canvas &)`.
 * @param start The map of the first frame.
 * @param end The map of the second frame.
 * @param draw Draw of each frame.
 * @return The second frame, each column lit along the geodesic between the
 *         maps at its sweep time.
 */
template <int W, int H, typename DrawFn>
inline std::vector<Pixel> render_mobius_frames(const math::MobiusParams &start,
                                               const math::MobiusParams &end,
                                               DrawFn &&draw) {
  math::MobiusParams live = start;
  Render::MobiusPlacement placement(live);
  Pipeline<W, H, Filter::World::Mobius> mapped(placement);
  std::vector<Pixel> out;
  hs_test::StubEffect fx(W, H);
  for (int frame = 0; frame < 2; ++frame) {
    live = frame ? end : start;
    placement.advance();
    {
      Canvas canvas(fx);
      draw(mapped, canvas);
    }
    fx.advance_display();
  }
  capture_frame<W, H>(fx, out);
  return out;
}

/** @brief Checks four-stroke shading and counts coverage changes independently.
 * @param render Returns the pulled-back and reference frames for a material. */
inline void check_four_stroke_pullback(const auto &render) {
  constexpr int MAX_TAP_FLIPS = HS_DISPLAY_PROFILE == 0 ? 1 : 2;
  constexpr int RED = 50000;
  const auto base = [](const math::Vector &, Fragment &f) {
    f.color = Color4(Pixel(RED, 20000, 9000), 1.0f);
  };
  // At a contour corner several taps can switch normals without changing
  // membership. Keep the contour sampler active and pass the base color
  // through unchanged to measure coverage in units of one tap.
  const auto passthrough = [](const math::Vector &, Fragment &) {};
  for (bool coverage : {false, true}) {
    HS_CONTEXT(coverage ? "four stroke coverage" : "four stroke shading");
    Scan::FourStrokeMaterial material{{.heading = 37.f}, base};
    if (coverage)
      material.boundary = FragmentShaderRef(passthrough);
    const auto [actual, expected] = render(material);
    int worst = 0, flipped = 0, lit = 0;
    for (size_t i = 0; i < expected.size(); ++i) {
      const int error = std::abs(int(actual[i].r) - expected[i].r);
      worst = std::max(worst, error);
      flipped += error > 16;
      lit += !is_black(expected[i]);
    }
    HS_EXPECT_GT(lit, 20);
    HS_EXPECT_LT(flipped, lit / 10);
    if (coverage)
      HS_EXPECT_LE(worst, MAX_TAP_FLIPS * RED / FourStroke::TAPS + 16);
  }
}

/** @brief A flat four-stroke scan covers the star at the endpoint pose. */
inline void test_flat_four_stroke_uses_endpoint_pose() {
  constexpr int W = 96, H = 48;
  const ScopedPoleLod lod(0.0f);
  const ScopedTemporalSampling frame_time(false);
  const auto turn = math::make_rotation(math::Y_AXIS, 1.1f);
  math::Orientation<> orientation{math::Quaternion()};
  orientation.push(turn);
  Pipeline<W, H, Filter::World::Orient> oriented(orientation);
  const auto base = [](const math::Vector &, Fragment &f) {
    f.color = Color4(Pixel(50000, 20000, 9000), 1.0f);
  };
  const Scan::FourStrokeMaterial material{{.heading = 37.0f}, base};
  const auto actual =
      render_through<W, H>(oriented, [&](auto &pipeline, Canvas &canvas) {
        const auto basis = math::make_basis(math::Quaternion(), PULLED_NORMAL);
        Scan::Star::draw<W, H>(pipeline, canvas, Render::Star(basis, 0.3f, 5),
                               material);
      });
  const auto expected =
      render_stub_frame<W, H>([&](auto &pipeline, Canvas &canvas) {
        const auto basis = math::make_basis(turn, PULLED_NORMAL);
        const SDF::Star star(Render::Star(basis, 0.3f, 5));
        Scan::rasterize<W, H>(pipeline, canvas, star, material);
      });
  int lit = 0;
  uint64_t reference_red = 0, actual_red = 0, missing_red = 0, stray_red = 0;
  for (size_t i = 0; i < expected.size(); ++i) {
    lit += !is_black(expected[i]);
    reference_red += expected[i].r;
    actual_red += actual[i].r;
    missing_red += is_black(actual[i]) ? expected[i].r : 0;
    stray_red += is_black(expected[i]) ? actual[i].r : 0;
  }
  HS_EXPECT_GT(lit, 20);
  HS_EXPECT_LT(missing_red * 10, reference_red);
  HS_EXPECT_LT(stray_red * 10, actual_red);
}

/**
 * @brief A Mobius map that moves between frames is pulled back at each
 *        column's point on the geodesic between them.
 */
inline void test_scan_pulls_back_through_moving_mobius() {
  constexpr int W = 96, H = 48;
  const ScopedPoleLod lod(0.0f);
  const PulledCap &cap = MOBIUS_CAP;
  const auto actual = render_mobius_frames<W, H>(
      MOBIUS_START, MOBIUS_END, [&](auto &pipeline, Canvas &canvas) {
        Scan::rasterize<W, H, false>(pipeline, canvas, cap, mobius_cap_shader);
      });
  const math::MobiusArc arc(MOBIUS_START, MOBIUS_END);
  const auto expected = render_state_oracle<W, H>(
      [&](Pipeline<W, H> &pipeline, Canvas &canvas, float u) {
        Scan::rasterize<W, H, false>(pipeline, canvas,
                                     mobius_image_cap(cap, arc.sample(u)),
                                     mobius_cap_shader);
      });
  expect_mobius_image("moving mobius", actual, expected);
}

/** @brief Replacing terminal that forwards every tap, for the begin_frame
 *         handshake. */
struct ForwardingReplacer : Filter::Is2D {
  static constexpr bool is_terminal = true;       ///< Ends the chain.
  static constexpr bool terminal_replaces = true; ///< Replaces the frame.
  /** @brief Starts the frame. */
  void flush(Canvas &, float) {}
  /** @brief Forwards a tap.
   * @param x,y Pixel coordinates.
   * @param c,age,alpha Registers.
   * @param pass Downstream continuation. */
  template <typename PassFnT>
  void plot(float x, float y, const Pixel &c, float age, float alpha,
            PassFnT &&pass) {
    pass(x, y, c, age, alpha);
  }
};

/**
 * @brief A replacing pipeline's prepared frame scans through its world stages
 *        as the pipeline would without the terminal.
 */
inline void test_scan_pulls_back_through_prepared_frame() {
  constexpr int W = 96, H = 48;
  using Draws = PulledDraws<W, H>;
  const ScopedPoleLod lod(0.0f);
  const BasisMotion motion = tilted_motion();
  math::Orientation<> orientation(motion.previous);
  orientation.push(motion.current);
  Pipeline<W, H, Filter::World::Orient, ForwardingReplacer> replacing(
      orientation);
  const auto draw = [](auto &pipeline, Canvas &canvas,
                       const math::Quaternion &q) {
    Draws::solid(pipeline, canvas, q);
    Scan::Ring::draw<W, H>(
        pipeline, canvas,
        Render::Ring(math::make_basis(q, PULLED_NORMAL), 0.3f), 0.04f,
        basis_flat_shader);
  };
  HS_EXPECT_GT(
      expect_factored_tolerance<W>(
          "prepared frame",
          render_through<W, H>(replacing,
                               [&](auto &pipeline, Canvas &canvas) {
                                 auto &frame =
                                     pipeline.begin_frame(canvas, 1.0f);
                                 draw(frame, canvas, math::Quaternion());
                               }),
          render_column_oracle<W, H>(motion, draw)),
      40);
}

/** @brief A mixed-solidity star and ring union, its bases mapped by @p map.
 * @tparam W,H Canvas dimensions.
 * @param pipeline Destination pipeline.
 * @param canvas Destination canvas.
 * @param map Callable turning a unit direction. */
template <int W, int H, typename P, typename Map>
inline void draw_mixed_union(P &pipeline, Canvas &canvas, const Map &map) {
  const auto mapped = [&](const math::Basis &b) {
    return math::Basis{map(b.u), map(b.v), map(b.w)};
  };
  const math::Basis star_basis =
      mapped(math::make_basis(math::Quaternion(), PULLED_NORMAL));
  const math::Basis ring_basis = mapped(math::make_basis(
      math::Quaternion(), math::Vector(-0.3f, 0.5f, 0.8f).normalized()));
  const SDF::Star star(Render::Star(star_basis, 0.2f, 5));
  const SDF::Ring ring(Render::Ring(ring_basis, 0.3f), 0.05f);
  const SDF::Union<SDF::Star, SDF::Ring> both(star, ring);
  static_assert(SDF::mixed_solidity<SDF::Union<SDF::Star, SDF::Ring>>);
  Scan::rasterize<W, H, false>(pipeline, canvas, both, basis_flat_shader);
}

/**
 * @brief A mixed-solidity union scans through World::Orient and a unitary
 *        World::Mobius as the union with its bases turned by their maps.
 */
inline void test_scan_pulls_back_mixed_solidity() {
  constexpr int W = 96, H = 48;
  const ScopedPoleLod lod(0.0f);
  const ScopedTemporalSampling frame_time(false);
  const math::Quaternion turn =
      math::make_rotation(math::Vector(0.4f, 0.8f, -0.2f).normalized(), 0.8f);
  math::Orientation<> fixed(turn);
  Pipeline<W, H, Filter::World::Orient> oriented(fixed);
  const auto identity = [](const math::Vector &v) { return v; };
  const auto rotated = [&](const math::Vector &v) {
    return math::rotate(v, turn);
  };
  HS_EXPECT_GT(expect_factored_tolerance<W>(
                   "mixed through orient",
                   render_through<W, H>(oriented,
                                        [&](auto &pipeline, Canvas &canvas) {
                                          draw_mixed_union<W, H>(
                                              pipeline, canvas, identity);
                                        }),
                   render_stub_frame<W, H>(
                       [&](Pipeline<W, H> &pipeline, Canvas &canvas) {
                         draw_mixed_union<W, H>(pipeline, canvas, rotated);
                       })),
               40);

  math::MobiusParams spin = MOBIUS_SPIN;
  Render::MobiusPlacement spin_placement(spin);
  spin_placement.reset();
  Pipeline<W, H, Filter::World::Mobius> spun(spin_placement);
  const auto spun_map = [&](const math::Vector &v) {
    return math::mobius_transform(v, spin);
  };
  HS_EXPECT_GT(expect_factored_tolerance<W>(
                   "mixed through mobius",
                   render_through<W, H>(spun,
                                        [&](auto &pipeline, Canvas &canvas) {
                                          draw_mixed_union<W, H>(
                                              pipeline, canvas, identity);
                                        }),
                   render_stub_frame<W, H>(
                       [&](Pipeline<W, H> &pipeline, Canvas &canvas) {
                         draw_mixed_union<W, H>(pipeline, canvas, spun_map);
                       })),
               40);
}

/** @brief CSG shapes scan through World::Orient as the same shapes turned by
 *         its pose. */
inline void test_scan_pulls_back_csg_through_orient() {
  constexpr int W = 96, H = 48;
  const ScopedPoleLod lod(0.0f);
  const ScopedTemporalSampling frame_time(false);
  const math::Quaternion yaw = math::make_rotation(math::Y_AXIS, 0.8f);
  const math::Quaternion tilt =
      math::make_rotation(math::Vector(0.4f, 0.8f, -0.2f).normalized(), 0.8f);
  const auto star = [](const math::Quaternion &q, const math::Vector &normal,
                       float radius) {
    return SDF::Star(Render::Star(math::make_basis(q, normal), radius, 5));
  };
  const auto scan = [](auto &pipeline, Canvas &canvas, const auto &shape) {
    Scan::rasterize<W, H, false>(pipeline, canvas, shape, basis_flat_shader);
  };
  const auto check = [&](const char *label, const auto &draw) {
    // A yaw scans exactly the source band's rows; a tilt widens them.
    for (const bool tilted : {false, true}) {
      HS_CONTEXT(tilted ? "tilt" : "yaw");
      const math::Quaternion &turn = tilted ? tilt : yaw;
      math::Orientation<> fixed(turn);
      Pipeline<W, H, Filter::World::Orient> oriented(fixed);
      HS_EXPECT_GT(
          expect_factored_tolerance<W>(
              label,
              render_through<W, H>(oriented,
                                   [&](auto &pipeline, Canvas &canvas) {
                                     draw(pipeline, canvas, math::Quaternion());
                                   }),
              render_stub_frame<W, H>(
                  [&](Pipeline<W, H> &pipeline, Canvas &canvas) {
                    draw(pipeline, canvas, turn);
                  })),
          40);
    }
  };
  const math::Vector north = math::Vector(0.6f, 0.6f, -0.5f).normalized();

  check("smooth union", [&](auto &pipeline, Canvas &canvas,
                            const math::Quaternion &q) {
    // Coincident outlines weld outward by a sixth of the smoothness, past the
    // solid pad.
    constexpr float SMOOTHNESS = 1.8f;
    static_assert(SMOOTHNESS / 6.0f > 4.0f * math::TWO_PI_F / W);
    const Render::Polygon outline(math::make_basis(q, PULLED_NORMAL), 0.3f, 12);
    const SDF::PlanarPolygon a(outline), b(outline);
    scan(pipeline, canvas,
         SDF::SmoothUnion<SDF::PlanarPolygon, SDF::PlanarPolygon>(a, b,
                                                                  SMOOTHNESS));
  });
  check("intersection",
        [&](auto &pipeline, Canvas &canvas, const math::Quaternion &q) {
          const SDF::Star a = star(q, PULLED_NORMAL, 0.5f);
          const SDF::Star b = star(q, north, 0.5f);
          scan(pipeline, canvas, SDF::Intersection<SDF::Star, SDF::Star>(a, b));
        });
  check("subtract",
        [&](auto &pipeline, Canvas &canvas, const math::Quaternion &q) {
          const SDF::Star a = star(q, PULLED_NORMAL, 0.5f);
          const SDF::Star b = star(q, north, 0.2f);
          scan(pipeline, canvas, SDF::Subtract<SDF::Star, SDF::Star>(a, b));
        });

  constexpr int COPIES = 3;
  const auto check_repeat = [&](const char *label, const math::Vector &axis,
                                const math::Vector &normal) {
    check(label,
          [&](auto &pipeline, Canvas &canvas, const math::Quaternion &q) {
            const SDF::Star child = star(q, normal, 0.2f);
            SDF::AngularRepeat<SDF::Star> repeat(child, COPIES, axis);
            repeat.axis = math::rotate(repeat.axis, q);
            repeat.u = math::rotate(repeat.u, q);
            repeat.w = math::rotate(repeat.w, q);
            scan(pipeline, canvas, repeat);
          });
  };
  check_repeat("repeat about Y", math::Y_AXIS, math::Vector(0.8f, 0.6f, 0.0f));
  check_repeat("repeat about a tilted axis", math::Vector(0.6f, 0.8f, 0.0f),
               math::Vector(-0.58f, 0.81f, 0.0f).normalized());
}

/**
 * @brief Checks scans through moving world stages against shapes rotated at
 *        each column's sweep time, using a rotated-basis scan for four-stroke.
 * @tparam W,H Canvas dimensions.
 * @tparam RenderFn Callable rendering `draw(pipeline, canvas)` through the
 *         stages under test, returning the displayed frame.
 * @param motion The rotation the stages apply, from the previous endpoint to
 *        the current one.
 * @param render The render under test.
 */
template <int W, int H, typename RenderFn>
inline void check_walkers_follow_motion(const BasisMotion &motion,
                                        RenderFn &&render) {
  const auto check = [&](const char *label, auto draw, int lit) {
    HS_EXPECT_GT(expect_factored_tolerance<W>(
                     label, render([&](auto &pipeline, Canvas &canvas) {
                       draw(pipeline, canvas, math::Quaternion());
                     }),
                     render_column_oracle<W, H>(motion, draw)),
                 lit);
  };
  with_basis_shapes<W, H>(check);

  check_four_stroke_pullback([&](const Scan::FourStrokeMaterial &material) {
    const auto four_stroke = [&](auto &pipeline, Canvas &canvas,
                                 const math::Quaternion &q) {
      Scan::Star::draw<W, H>(
          pipeline, canvas,
          Render::Star(math::make_basis(q, math::Vector(1, 0, 0)), 0.3f, 5),
          material);
    };
    // The rotated-basis scan shares contour-tile star coverage with this path.
    auto actual = render([&](auto &pipeline, Canvas &canvas) {
      four_stroke(pipeline, canvas, math::Quaternion());
    });
    return std::pair{std::move(actual),
                     render_column_basis<W, H>(motion, four_stroke)};
  });

  const SDF::Torus torus{0.25f, 0.08f};
  const math::Vector anchor = math::Vector(0.3f, 0.4f, 0.85f).normalized();
  const math::Quaternion spin =
      math::make_rotation(math::Vector(1.0f, 0.2f, 0.1f).normalized(), 0.6f);
  const auto shade = [](const math::Vector &, Fragment &f) {
    f.color = Color4(Pixel(41000, 23000, 7000), 1.0f);
  };
  auto columns = held_volume_columns<W>(anchor, spin);
  HS_EXPECT_GT(
      expect_factored_tolerance<W>(
          "volume", render([&](auto &pipeline, Canvas &canvas) {
            Scan::TransformedVolume volume(torus, anchor, spin);
            Scan::Volume::draw<W, H>(pipeline, canvas, anchor, 0.36f, volume,
                                     shade, 24, 0.02f, *columns);
          }),
          render_column_oracle<W, H>(
              motion,
              [&](auto &pipeline, Canvas &canvas, const math::Quaternion &q) {
                const math::Vector at = math::rotate(anchor, q);
                Scan::TransformedVolume volume(torus, at, q * spin);
                Scan::Volume::draw<W, H>(pipeline, canvas, at, 0.36f, volume,
                                         shade, 24, 0.02f);
              })),
      30);
}

/**
 * @brief World::Orient scans match shapes rotated at each column's sweep
 *        time, with four-stroke compared to the rotated-basis scan.
 */
inline void test_scan_walkers_pull_back_through_orient() {
  constexpr int W = 96, H = 48;
  const ScopedPoleLod lod(0.0f);
  const BasisMotion motion = tilted_motion();
  math::Orientation<> orientation(motion.previous);
  orientation.push(motion.current);
  Pipeline<W, H, Filter::World::Orient> oriented(orientation);
  check_walkers_follow_motion<W, H>(
      motion, [&](auto draw) { return render_through<W, H>(oriented, draw); });
}

/**
 * @brief The unitary Mobius map that turns the sphere as a rotation does.
 * @param q Unit rotation.
 * @return Coefficients whose map sends `v` to `rotate(v, q)`.
 */
inline math::MobiusParams mobius_rotation(const math::Quaternion &q) {
  const float w = q.r, x = q.v.x, y = q.v.y, z = q.v.z;
  return math::MobiusParams(w, -y, z, -x, -z, -x, w, y);
}

/** @brief Flat mesh fades through world transforms use the opaque endpoint. */
inline void test_flat_mesh_world_fade() {
  constexpr int W = 96, H = 48;
  const ScopedTemporalSampling frame_time(false);
  ScratchScope scope(scratch_arena_a);
  MeshState mesh;
  build_basis_octahedron(mesh, scratch_arena_a);
  const auto check = [&](auto &pipeline) {
    int samples = 0, endpoints = 0;
    auto shade = [&](const math::Vector &, Fragment &f, float u = 1.0f) {
      ++samples;
      endpoints += u == 1.0f;
      f.color = Color4(Pixel(41000, 23000, 7000), u);
    };
    auto setup = [](size_t, float) {};
    render_through<W, H>(pipeline, [&](auto &sink, Canvas &canvas) {
      Scan::Mesh::draw_specialized<W, H>(sink, canvas, mesh, shade,
                                         scratch_arena_b, nullptr, setup);
    });
    HS_EXPECT_GT(samples, 0);
    HS_EXPECT_EQ(endpoints, samples);
  };
  math::Orientation<> orientation(tilted_motion().current);
  Pipeline<W, H, Filter::World::Orient> oriented(orientation);
  check(oriented);
  math::MobiusParams map = MOBIUS_STRETCH;
  Render::MobiusPlacement placement(map);
  placement.reset();
  Pipeline<W, H, Filter::World::Mobius> mapped(placement);
  check(mapped);
}

/** @brief A minified tip contributes coverage beyond the native face margin. */
inline void test_mapped_mesh_tip_coverage() {
  constexpr int W = 96, H = 48, Y = H / 2;
  const ScopedTemporalSampling frame_time(false);
  ScratchScope scope(scratch_arena_a);
  const auto offset = math::make_rotation(math::Z_AXIS, atanf(0.14f));
  const auto point = [&](float x, float z) {
    return math::rotate(math::Vector(x, 1, z).normalized(), offset);
  };
  const math::Vector vertices[] = {point(0.02f, 0), point(-0.01f, -0.0173205f),
                                   point(-0.01f, 0.0173205f)};
  const uint8_t counts[] = {3};
  const uint16_t indices[] = {0, 1, 2};
  MeshState mesh;
  build_meshstate(mesh, scratch_arena_a, vertices, counts, indices);
  math::MobiusParams scale(4, 0, 0, 0, 0, 0, 1, 0);
  Render::MobiusPlacement placement(scale);
  placement.reset();
  const float phi = math::LatitudeGeometry(H).row_to_phi(Y);
  math::Orientation<> orientation(math::make_rotation(math::Z_AXIS, -phi));
  Pipeline<W, H, Filter::World::Mobius, Filter::World::Orient> mapped(
      placement, orientation);
  const auto actual =
      render_through<W, H>(mapped, [&](auto &pipeline, Canvas &canvas) {
        Scan::Mesh::draw<W, H>(pipeline, canvas, mesh, basis_flat_shader,
                               scratch_arena_b);
      });
  const float coverage =
      Scan::solid_coverage((0.14f - 0.02f) * 0.25f, math::TWO_PI_F / W);
  const auto expected =
      render_stub_frame<W, H>([&](auto &pipeline, Canvas &canvas) {
        pipeline.plot(canvas, 0, Y, Pixel(52000, 21000, 9000), 0.0f, coverage);
      });
  HS_EXPECT_GT(expected[Y * W].r, 0);
  HS_EXPECT_LE(std::abs(int(actual[Y * W].r) - expected[Y * W].r), 16);
}

/** @brief A polar source triangle can rotate into the visible rows. */
inline void test_mapped_mesh_polar_source() {
  constexpr int W = 96, H = 48;
  const ScopedPoleLod lod(0.0f);
  const ScopedTemporalSampling frame_time(false);
  ScratchScope scope(scratch_arena_a);
  const math::Vector vertices[] = {
      math::Vector(0.05f, 1, 0).normalized(),
      math::Vector(-0.025f, 1, -0.0433f).normalized(),
      math::Vector(-0.025f, 1, 0.0433f).normalized()};
  const uint8_t counts[] = {3};
  const uint16_t indices[] = {0, 1, 2};
  MeshState mesh;
  build_meshstate(mesh, scratch_arena_a, vertices, counts, indices);
  const auto turn = math::make_rotation(math::Z_AXIS, -0.5f * math::PI_F);
  math::Orientation<> orientation(turn);
  math::MobiusParams identity;
  Render::MobiusPlacement placement(identity);
  placement.reset();
  Pipeline<W, H, Filter::World::Orient, Filter::World::Mobius> mapped(
      orientation, placement);
  const auto draw = [&](auto &pipeline, Canvas &canvas) {
    Scan::Mesh::draw<W, H>(pipeline, canvas, mesh, basis_face_shader,
                           scratch_arena_b);
  };
  const auto actual = render_through<W, H>(mapped, draw);
  for (auto &v : mesh.vertices)
    v = math::rotate(v, turn);
  HS_EXPECT_GT(expect_factored_tolerance<W>("polar source", actual,
                                            render_stub_frame<W, H>(draw)),
               0);
}

/** @brief A mapped mesh takes the installed basis's rotation without its birth
 *  or drift. */
inline void test_mapped_mesh_ignores_birth_and_drift() {
  constexpr int W = 96, H = 48;
  const ScopedPoleLod lod(0.0f);
  ScratchScope scope(scratch_arena_a);
  const math::Vector vertices[] = {
      math::Vector(1.0f, 0.4f, 0.2f).normalized(),
      math::Vector(-0.6f, 0.3f, 1.0f).normalized(),
      math::Vector(0.4f, -0.7f, 1.0f).normalized()};
  const uint8_t counts[] = {3};
  const uint16_t indices[] = {0, 1, 2};
  MeshState mesh;
  build_meshstate(mesh, scratch_arena_a, vertices, counts, indices);
  math::MobiusParams identity;
  Render::MobiusPlacement placement(identity);
  placement.reset();
  Pipeline<W, H, Filter::World::Mobius> mapped(placement);
  const BasisMotion motion = tilted_motion();
  auto table = std::make_unique<Scan::ColumnBasisTable<W, H>>();
  Scan::ColumnBasis time = table->prepare(motion.previous, motion.current);
  const auto render = [&] {
    return render_through<W, H>(
        mapped,
        [&](auto &pipeline, Canvas &canvas) {
          Scan::Mesh::draw<W, H>(pipeline, canvas, mesh, basis_face_shader,
                                 scratch_arena_b);
        },
        &time);
  };
  const auto expected = render();
  HS_EXPECT_GT(W * H -
                   std::count_if(expected.begin(), expected.end(),
                                 [](const Pixel &p) { return is_black(p); }),
               100);
  time.birth = 0.5f;
  HS_EXPECT_TRUE(render() == expected);
  time.birth = 0.0f;
  time.drift = math::Vector(0.0f, 0.4f, 0.1f);
  HS_EXPECT_TRUE(render() == expected);
}

/**
 * @brief Moving unitary World::Mobius scans match the corresponding
 *        rotations at each column's sweep time, with four-stroke compared
 *        to the rotated-basis scan.
 */
inline void test_scan_walkers_pull_back_through_unitary_mobius() {
  constexpr int W = 96, H = 48;
  const ScopedPoleLod lod(0.0f);
  const BasisMotion motion = tilted_motion();
  const math::Vector probe = math::Vector(0.2f, -0.6f, 0.77f).normalized();
  HS_EXPECT_LT((math::mobius_transform(probe, mobius_rotation(motion.current)) -
                math::rotate(probe, motion.current))
                   .length(),
               1e-5f);
  check_walkers_follow_motion<W, H>(motion, [&](auto draw) {
    return render_mobius_frames<W, H>(mobius_rotation(motion.previous),
                                      mobius_rotation(motion.current), draw);
  });
}

/**
 * @brief Unitary World::Mobius matches World::Orient for distorted rings,
 *        planar and spherical polygons, flowers, lines, circles and points.
 */
inline void test_scan_shape_helpers_pull_back_through_unitary_mobius() {
  constexpr int W = 96, H = 48;
  const ScopedPoleLod lod(0.0f);
  const ScopedTemporalSampling frame_time(false);
  const math::Quaternion turn =
      math::make_rotation(math::Vector(0.4f, 0.8f, -0.2f).normalized(), 0.8f);
  math::Orientation<> fixed(turn);
  Pipeline<W, H, Filter::World::Orient> oriented(fixed);
  math::MobiusParams spin = mobius_rotation(turn);
  Render::MobiusPlacement spin_placement(spin);
  spin_placement.reset();
  Pipeline<W, H, Filter::World::Mobius> spun(spin_placement);
  const auto check = [&](const char *label, auto draw, int lit) {
    HS_EXPECT_GT(
        expect_factored_tolerance<W>(label, render_through<W, H>(spun, draw),
                                     render_through<W, H>(oriented, draw)),
        lit);
  };
  const math::Basis basis = math::make_basis(math::Quaternion(), PULLED_NORMAL);
  const math::Vector a = math::Vector(0.2f, 0.3f, 0.93f).normalized();
  const math::Vector b = math::Vector(0.7f, -0.2f, 0.68f).normalized();
  const auto shift = [](float t) { return 0.05f * sinf(6.0f * t); };
  check(
      "distorted ring",
      [&](auto &pipeline, Canvas &canvas) {
        Scan::DistortedRing::draw_flat<W, H>(pipeline, canvas,
                                             Render::Ring(basis, 0.4f), 0.04f,
                                             basis_flat_shader);
        Scan::DistortedRing::draw<W, H, false>(
            pipeline, canvas,
            Render::DistortedRing(Render::Ring(basis, 0.7f), shift), 0.03f,
            0.05f, basis_flat_shader);
      },
      40);
  check(
      "polygons",
      [&](auto &pipeline, Canvas &canvas) {
        Scan::PlanarPolygon::draw<W, H>(pipeline, canvas,
                                        Render::Polygon(basis, 0.25f, 6),
                                        basis_flat_shader);
        Scan::SphericalPolygon::draw<W, H>(
            pipeline, canvas,
            Render::Polygon(math::make_basis(math::Quaternion(), a), 0.2f, 5),
            basis_flat_shader);
        Scan::Flower::draw<W, H>(
            pipeline, canvas,
            Render::Flower(math::make_basis(math::Quaternion(), b), 0.2f, 7),
            basis_flat_shader);
      },
      40);
  check(
      "line, circle and point",
      [&](auto &pipeline, Canvas &canvas) {
        Scan::Line::draw<W, H>(pipeline, canvas, a, b, 0.04f,
                               basis_flat_shader);
        Scan::Circle::draw<W, H>(pipeline, canvas, -PULLED_NORMAL, 0.15f,
                                 basis_flat_shader);
        Scan::Point::draw<W, H>(pipeline, canvas, -a, 0.08f, basis_flat_shader);
      },
      40);
}

/**
 * @brief A shape seen through a map: evaluated at each screen direction's
 *        preimage, its distances scaled to screen arcs by the map's stretch
 *        there, measured by a central difference of the preimage.
 * @tparam Shape Shape evaluated in the map's input space.
 * @tparam Pull Callable sending a screen direction to its preimage.
 * @tparam SCALED Whether distances are scaled to screen arcs.
 */
template <typename Shape, typename Pull, bool SCALED = true> struct Preimage {
  static constexpr bool is_solid = Shape::is_solid; ///< Solidity of Shape.
  const Shape &shape;                               ///< Shape before the map.
  Pull pull;                                        ///< The map's inverse.

  /** @brief Every row.
   * @tparam H Canvas height.
   * @return Rows 0 to H - 1. */
  template <int H> SDF::Bounds get_vertical_bounds() const {
    return {0, H - 1};
  }

  /** @brief Requests whole rows.
   * @return false. */
  template <int W, int H, typename OutFn>
  bool get_horizontal_intervals(int, OutFn &&) const {
    return false;
  }

  /** @brief The shape's distance at a screen direction's preimage, in screen
   *         arcs.
   * @tparam ComputeUVs Whether to compute shader registers.
   * @param q Unit screen direction.
   * @param res Receives the scaled distance. */
  template <bool ComputeUVs>
  void distance(const math::Vector &q, SDF::DistanceResult &res) const {
    shape.template distance<ComputeUVs>(pull(q), res);
    if constexpr (!SCALED)
      return;
    const math::Vector t =
        math::cross(q, math::least_parallel_axis(q)).normalized();
    // Inverse of the preimage's arc ratio over a chord of half-width `step`.
    const auto ratio = [&](float step) {
      const math::Vector ahead = pull((q + t * step).normalized());
      const math::Vector behind = pull((q - t * step).normalized());
      const double chord = (ahead - behind).length();
      return 2.0 * atan(double(step)) / (2.0 * asin(0.5 * chord));
    };
    // Richardson extrapolation cancels the central difference's leading error.
    const float stretch =
        static_cast<float>((4.0 * ratio(5e-3f) - ratio(1e-2f)) / 3.0);
    if (res.dist < SDF::FAR_SENTINEL)
      res.dist *= stretch;
    if constexpr (!is_solid)
      res.size *= stretch;
  }
};

/** @brief Builds a Preimage, deducing the map's type.
 * @tparam SCALED Whether distances are scaled to screen arcs.
 * @param shape Shape before the map; must outlive the result.
 * @param pull The map's inverse.
 * @return The preimage. */
template <bool SCALED = true, typename Shape, typename Pull>
inline Preimage<Shape, Pull, SCALED> preimage(const Shape &shape, Pull pull) {
  return {shape, pull};
}

/**
 * @brief Rasterizes each ring at its preimage with slot-specific shading.
 * @param pipeline Reference pipeline.
 * @param canvas Scan output.
 * @param group Ordered set of rings.
 * @param pull Inverse map.
 */
template <int W, int H, size_t N, typename Pull>
inline void rasterize_ring_preimages(Pipeline<W, H> &pipeline, Canvas &canvas,
                                     const SDF::Ring (&group)[N], Pull pull) {
  for (size_t s = 0; s < N; ++s) {
    const auto slot = [s](const math::Vector &p, Fragment &f) {
      basis_group_shader(static_cast<int>(s), p, f);
    };
    Scan::rasterize<W, H>(pipeline, canvas, preimage(group[s], pull), slot);
  }
}

/** @brief The inverse of a Mobius map, as a preimage callable evaluated in
 *         double precision.
 * @param map Nondegenerate coefficients.
 * @return Callable sending a point to the point @p map sends there. */
inline auto mobius_pull(const math::MobiusParams &map) {
  using C = std::complex<double>;
  const C a(map.a.re, map.a.im), b(map.b.re, map.b.im), c(map.c.re, map.c.im),
      d(map.d.re, map.d.im);
  return [a, b, c, d](const math::Vector &q) {
    // (n : m) = inverse * (p : s), p = x + iz over s = |q| - y, which keeps
    // its relative precision near the projection pole.
    const double x = q.x, y = q.y, z = q.z;
    const double r = sqrt(x * x + y * y + z * z);
    const bool pole = x == 0.0 && z == 0.0 && y > 0.0;
    const C p = pole ? C(1.0) : C(x, z);
    const double s = pole ? 0.0 : y > 0.0 ? (x * x + z * z) / (r + y) : r - y;
    const C n = d * p - b * s, m = a * s - c * p;
    const double n2 = std::norm(n), m2 = std::norm(m), den = n2 + m2;
    const C cross = n * std::conj(m);
    return math::Vector(static_cast<float>(2.0 * cross.real() / den),
                        static_cast<float>((n2 - m2) / den),
                        static_cast<float>(2.0 * cross.imag() / den));
  };
}

/**
 * @brief Ring, star, mesh, ring-group, ring-stack and four-stroke scans
 *        through a stretching World::Mobius moving between two frames match
 *        the shapes evaluated at each pixel's preimage under the map at its
 *        column's sweep time.
 */
inline void test_scan_walkers_pull_back_through_stretching_mobius() {
  constexpr int W = 96, H = 48;
  const ScopedPoleLod lod(0.0f);
  const math::MobiusArc arc(MOBIUS_START, MOBIUS_END);
  const auto check = [&](const char *label, auto actual, auto reference,
                         int lit) {
    HS_EXPECT_GT(
        expect_factored_tolerance<W>(
            label, render_mobius_frames<W, H>(MOBIUS_START, MOBIUS_END, actual),
            render_state_oracle<W, H>(
                [&](Pipeline<W, H> &pipeline, Canvas &canvas, float u) {
                  reference(pipeline, canvas, mobius_pull(arc.sample(u)));
                })),
        lit);
  };

  const math::Basis ring_basis =
      math::make_basis(math::Quaternion(), math::Vector(0, 0, 1));
  check(
      "ring",
      [&](auto &pipeline, Canvas &canvas) {
        Scan::Ring::draw<W, H, false>(pipeline, canvas,
                                      Render::Ring(ring_basis, 0.6f), 0.04f,
                                      basis_flat_shader);
      },
      [&](auto &pipeline, Canvas &canvas, auto pull) {
        const SDF::Ring ring(Render::Ring(ring_basis, 0.6f), 0.04f);
        Scan::rasterize<W, H, false>(pipeline, canvas, preimage(ring, pull),
                                     basis_flat_shader);
      },
      40);

  const math::Basis star_basis =
      math::make_basis(math::Quaternion(), math::Vector(1, 0, 0));
  const SDF::Star star(Render::Star(star_basis, 0.2f, 5));
  check(
      "star",
      [&](auto &pipeline, Canvas &canvas) {
        Scan::Star::draw<W, H>(pipeline, canvas,
                               Render::Star(star_basis, 0.2f, 5),
                               basis_flat_shader);
      },
      [&](auto &pipeline, Canvas &canvas, auto pull) {
        Scan::rasterize<W, H>(pipeline, canvas, preimage(star, pull),
                              basis_flat_shader);
      },
      10);

  ScratchScope scope(scratch_arena_a);
  MeshState mesh;
  build_basis_octahedron(mesh, scratch_arena_a);
  const auto shade_face_depth = [](const math::Vector &p, Fragment &f) {
    basis_face_shader(p, f);
    f.color.color.g = static_cast<uint16_t>(
        60000.0f * hs::clamp(fragment_edge_dist(f), 0.0f, 1.0f));
  };
  check(
      "mesh face depth",
      [&](auto &pipeline, Canvas &canvas) {
        Scan::Mesh::draw<W, H>(pipeline, canvas, mesh, shade_face_depth,
                               scratch_arena_b);
      },
      [&](auto &pipeline, Canvas &canvas, auto pull) {
        ScratchScope faces(scratch_arena_b);
        SDF::FaceStorage &storage = *Scan::new_face_storage(scratch_arena_b);
        const uint8_t *counts = mesh.get_face_counts_data();
        const uint16_t *indices = mesh.get_faces_data();
        const uint16_t *offsets = mesh.get_face_offsets_data();
        for (size_t i = 0; i < mesh.get_face_counts_size(); ++i) {
          const SDF::Face face({mesh.vertices.data(), mesh.vertices.size()},
                               {indices + offsets[i], counts[i]}, storage,
                               math::LatitudeGeometry(H), H, nullptr, nullptr,
                               2.0f * math::PI_F / W);
          const auto shader = [i, &shade_face_depth](const math::Vector &p,
                                                     Fragment &f) {
            f.v2 = static_cast<float>(i);
            shade_face_depth(p, f);
          };
          Scan::rasterize<W, H>(pipeline, canvas, preimage(face, pull), shader);
        }
      },
      1000);

  constexpr int N = 3;
  SDF::Ring group[N];
  fill_basis_ring_group(group);
  check(
      "ring group",
      [&](auto &pipeline, Canvas &canvas) {
        Scan::RingGroup::draw<W, H>(pipeline, canvas, group, N,
                                    basis_group_shader);
      },
      [&](auto &pipeline, Canvas &canvas, auto pull) {
        rasterize_ring_preimages(pipeline, canvas, group, pull);
      },
      40);

  constexpr int RINGS = 3, LUT_N = 32;
  static float knots[RINGS][LUT_N + 1];
  build_ring_knots<RINGS, LUT_N>(knots);
  const math::Basis stack_basis =
      math::make_basis(math::Quaternion(), math::Vector(0, 0, 1));
  DistortedRingArray<RINGS> rings;
  int8_t slots[RINGS];
  fill_basis_stack<RINGS, LUT_N>(rings, slots, stack_basis, knots, 0.2f, 0.1f);
  check(
      "ring stack",
      [&](auto &pipeline, Canvas &canvas) {
        static Scan::DistortedRingStack::CandidateTable<W, H> table;
        Scan::DistortedRingStack::draw<W, H>(pipeline, canvas, RINGS,
                                             rings.data(), slots, RINGS, table,
                                             basis_stack_shader);
      },
      [&](auto &pipeline, Canvas &canvas, auto pull) {
        for (int s = 0; s < RINGS; ++s) {
          const auto slot = [s](const math::Vector &p, Fragment &f) {
            basis_stack_shader(s, p, f);
          };
          Scan::rasterize<W, H>(pipeline, canvas,
                                preimage(rings.data()[s], pull), slot);
        }
      },
      100);

  check_four_stroke_pullback([&](const Scan::FourStrokeMaterial &material) {
    // A footprint's contour lies where its taps' field changes sign, which
    // stretch does not move; thresholded taps may flip on rounding-level
    // field differences.
    const math::Basis basis =
        math::make_basis(math::Quaternion(), math::Vector(1, 0, 0));
    auto actual = render_mobius_frames<W, H>(
        MOBIUS_START, MOBIUS_END, [&](auto &pipeline, Canvas &canvas) {
          Scan::Star::draw<W, H>(pipeline, canvas, Render::Star(basis, 0.3f, 5),
                                 material);
        });
    const SDF::Star star(Render::Star(basis, 0.3f, 5));
    auto expected = render_state_oracle<W, H>([&](Pipeline<W, H> &pipeline,
                                                  Canvas &canvas, float u) {
      Scan::rasterize<W, H>(pipeline, canvas,
                            preimage<false>(star, mobius_pull(arc.sample(u))),
                            material);
    });
    return std::pair{std::move(actual), std::move(expected)};
  });
}

/**
 * @brief A volume through a stretching World::Mobius moving between two frames
 *        covers each pixel whose preimage under the map at its column's sweep
 *        time lies inside the unmapped volume, and leaves dark each pixel
 *        whose preimage lies clear of it.
 */
inline void test_volume_pulls_back_through_stretching_mobius() {
  constexpr int W = 96, H = 48;
  const ScopedPoleLod lod(0.0f);
  const math::MobiusParams end(1.15f, 0.2f, 0.15f, -0.1f, 0.05f, 0.15f, 0.95f,
                               0.05f);
  const math::MobiusArc arc(MOBIUS_START, end);
  const SDF::Torus torus{0.35f, 0.16f};
  const math::Vector anchor = math::Vector(0.3f, 0.4f, 0.85f).normalized();
  const math::Quaternion spin =
      math::make_rotation(math::Vector(1.0f, 0.2f, 0.1f).normalized(), 0.6f);
  const auto shade = [](const math::Vector &, Fragment &f) {
    f.color = Color4(Pixel(41000, 23000, 7000), 1.0f);
  };
  auto columns = held_volume_columns<W>(anchor, spin);
  const auto draw = [&](auto &pipeline, Canvas &canvas) {
    Scan::TransformedVolume volume(torus, anchor, spin);
    Scan::Volume::draw<W, H>(pipeline, canvas, anchor, 0.55f, volume, shade, 32,
                             0.02f, *columns);
  };
  const std::vector<Pixel> actual =
      render_mobius_frames<W, H>(MOBIUS_START, end, draw);
  const std::vector<Pixel> unmapped =
      render_stub_frame<W, H>([&](Pipeline<W, H> &pipeline, Canvas &canvas) {
        draw(pipeline, canvas);
      });
  const auto at = [&](const std::vector<Pixel> &frame, int x, int y) {
    return frame[size_t(hs::clamp(y, 0, H - 1)) * W + math::wrap(x, W)];
  };
  int inside = 0, outside = 0, inside_dark = 0, outside_lit = 0;
  for (int y = 0; y < H; ++y)
    for (int x = 0; x < W; ++x) {
      const float u = float(x % (W / 2)) / float(W / 2);
      const math::Vector p =
          mobius_pull(arc.sample(u))(math::pixel_to_vector<W, H>(x, y));
      const math::PixelCoords source = math::vector_to_pixel<W, H>(p);
      const int sx = static_cast<int>(lroundf(source.x));
      const int sy = static_cast<int>(lroundf(source.y));
      bool full = true, dark = true;
      for (int dy = -2; dy <= 2; ++dy)
        for (int dx = -2; dx <= 2; ++dx) {
          const Pixel &n = at(unmapped, sx + dx, sy + dy);
          if (std::abs(dx) <= 1 && std::abs(dy) <= 1)
            full &= n.r >= 40000;
          dark &= is_black(n);
        }
      const Pixel &mapped = at(actual, x, y);
      if (full) {
        ++inside;
        inside_dark += mapped.r < 40000;
      } else if (dark) {
        ++outside;
        outside_lit += !is_black(mapped);
      }
    }
  HS_EXPECT_GT(inside, 20);
  HS_EXPECT_GT(outside, 1000);
  HS_EXPECT_EQ(inside_dark, 0);
  HS_EXPECT_EQ(outside_lit, 0);
}

/** @brief Minified volume coverage extends beyond its unwarped AA bounds. */
inline void test_volume_mobius_reaches_widened_halo() {
  constexpr int W = 96, H = 144;
  constexpr float AA = 0.05f;
  const ScopedPoleLod lod(0.0f);
  const math::MobiusParams shrink(3, 0, 0, 0, 0, 0, 1, 0);
  const auto pull = mobius_pull(shrink);
  const SDF::Torus torus{0.35f, 0.16f};
  const Scan::TransformedVolume volume(torus, math::Y_AXIS, math::Quaternion());
  const auto columns = held_volume_columns<W>(math::Y_AXIS, math::Quaternion());
  const auto shade = [](const math::Vector &, Fragment &f) {
    f.color = Color4(Pixel(41000, 23000, 7000), 1.0f);
  };
  const auto frame = render_mobius_frames<W, H>(
      shrink, shrink, [&](auto &pipeline, Canvas &canvas) {
        Scan::Volume::draw<W, H>(pipeline, canvas, math::Y_AXIS,
                                 torus.R + torus.r + AA, volume, shade, 32, AA,
                                 *columns);
      });
  constexpr int X = W / 4;
  int halo_pixels = 0;
  for (int y = 0; y < H / 2; ++y) {
    const auto p = pull(math::pixel_to_vector<W, H>(X, y));
    const float clearance = sqrtf(p.x * p.x + p.z * p.z) - torus.R - torus.r;
    const float stretch = 6.0f / (10.0f + 8.0f * p.y);
    if (clearance <= AA + 0.005f || clearance >= 0.75f * AA / stretch)
      continue;
    ++halo_pixels;
    const Pixel &pixel = frame[size_t(y) * W + X];
    HS_EXPECT_GT(pixel.r, 0);
    HS_EXPECT_LT(pixel.r, 41000);
  }
  HS_EXPECT_GT(halo_pixels, 0);
}

/** @brief A full moving ring group fits alongside a column-time Mobius chain. */
inline void test_moving_ring_group_fits_through_orient_and_mobius() {
  constexpr int W = 288, H = 144, N = Scan::RingGroup::MAX_RINGS;
  const ScopedTemporalSampling column_time(true);
  const ScopedArenaSplit split(GLOBAL_ARENA_SIZE - DEFAULT_SCRATCH_A_SIZE -
                                   DEFAULT_SCRATCH_B_SIZE,
                               DEFAULT_SCRATCH_A_SIZE, DEFAULT_SCRATCH_B_SIZE);
  const BasisMotion motion = tilted_motion();
  math::Orientation<> orientation(motion.previous);
  orientation.push(motion.current);
  Render::MobiusPlacement placement(MOBIUS_STRETCH);
  placement.reset();
  Pipeline<W, H, Filter::World::Orient, Filter::World::Mobius> pipeline(
      orientation, placement);
  SDF::Ring group[N];
  math::Vector before[N];
  for (int s = 0; s < N; ++s) {
    const auto turn = math::make_rotation(math::X_AXIS, 0.3f * s);
    group[s] = SDF::Ring(
        Render::Ring(math::make_basis(turn, math::Z_AXIS), 0.35f), 0.05f);
    before[s] = math::rotate(
        math::Z_AXIS, math::make_rotation(math::X_AXIS, 0.3f * s - 0.9f));
  }
  bool shaded[N]{};
  const auto draw = [&](const math::Vector *previous_normals) {
    return render_through<W, H>(pipeline, [&](auto &pipe, Canvas &canvas) {
      const auto shade = [&](int s, const math::Vector &p, Fragment &f) {
        shaded[s] = true;
        basis_group_shader(s, p, f);
      };
      Scan::RingGroup::draw<W, H>(pipe, canvas, group, N, shade, false,
                                  previous_normals);
    });
  };
  const auto moving = draw(before);
  HS_EXPECT_TRUE(std::ranges::all_of(shaded, [](bool slot) { return slot; }));
  const auto still = draw(nullptr);
  HS_EXPECT_TRUE(moving != still);
}

/**
 * @brief Moving ring group slots under world stages match each ring rebuilt on
 *        its axis's great circle and pulled back at each column's sweep time.
 */
inline void test_moving_ring_group_pulls_back_at_column_times() {
  constexpr int W = 96, H = 48, N = 3;
  const ScopedPoleLod lod(0.0f);
  const BasisMotion motion = tilted_motion();
  math::Orientation<> orientation(motion.previous);
  orientation.push(motion.current);
  Render::MobiusPlacement placement(MOBIUS_STRETCH);
  placement.reset();
  const auto mobius = mobius_pull(MOBIUS_STRETCH);
  constexpr float ANGLES[N] = {0.5f, 0.8f, 1.2f};
  math::Vector previous[N];
  math::Quaternion turns[N];
  const auto rings = [&](float u, SDF::Ring(&shapes)[N]) {
    for (int s = 0; s < N; ++s)
      shapes[s] = SDF::Ring(
          Render::Ring(
              math::make_basis(
                  math::Quaternion(),
                  math::rotate(previous[s],
                               math::slerp(math::Quaternion(), turns[s], u))),
              0.35f),
          0.05f);
  };
  for (int s = 0; s < N; ++s) {
    previous[s] = turned_axis(s, ANGLES[s]).previous;
    // Perpendicular to the axis, so the axis sweeps a great circle.
    turns[s] = math::make_rotation(
        math::cross(previous[s], math::least_parallel_axis(previous[s]))
            .normalized(),
        ANGLES[s]);
    HS_EXPECT_TRUE(Spacetime::choose_turn_interpolant(
                       ANGLES[s], Scan::RingGroup::MAX_AXIS_ERROR_PX *
                                      math::RADIANS_PER_COLUMN<W>) ==
                   Spacetime::Interpolant::ARC);
  }
  const auto draw = [&](auto &pipeline, Canvas &canvas) {
    SDF::Ring group[N];
    rings(1.0f, group);
    Scan::RingGroup::draw<W, H>(pipeline, canvas, group, N, basis_group_shader,
                                false, previous);
  };
  const auto expected = [&](auto pull) {
    return render_state_oracle<W, H>(
        [&](Pipeline<W, H> &pipeline, Canvas &canvas, float u) {
          const math::Quaternion inverse =
              math::slerp(motion.previous, motion.current, u)
                  .normalized()
                  .conjugate();
          SDF::Ring group[N];
          rings(u, group);
          rasterize_ring_preimages(pipeline, canvas, group,
                                   [&](const math::Vector &q) {
                                     return math::rotate(pull(q), inverse);
                                   });
        });
  };
  Pipeline<W, H, Filter::World::Orient> rigid(orientation);
  HS_EXPECT_GT(expect_factored_tolerance<W>(
                   "orient", render_through<W, H>(rigid, draw),
                   expected([](const math::Vector &q) { return q; })),
               100);
  Pipeline<W, H, Filter::World::Orient, Filter::World::Mobius> mapped(
      orientation, placement);
  HS_EXPECT_GT(expect_factored_tolerance<W>("orient then mobius",
                                            render_through<W, H>(mapped, draw),
                                            expected(mobius)),
               60);
}

/**
 * @brief Scans through World::Orient or World::Replicate before a stretching
 *        World::Mobius pull each pixel back through the Mobius inverse, then
 *        each copy's rotation.
 */
inline void test_scan_walkers_compose_mobius_with_rigid_stages() {
  constexpr int W = 96, H = 48;
  const ScopedPoleLod lod(0.0f);
  const ScopedTemporalSampling frame_time(false);
  math::MobiusParams stretch = MOBIUS_STRETCH;
  Render::MobiusPlacement stretch_placement(stretch);
  stretch_placement.reset();
  const auto mobius = mobius_pull(stretch);
  constexpr int N = 2;
  SDF::Ring group[N];
  for (int s = 0; s < N; ++s)
    group[s] = SDF::Ring(
        Render::Ring(
            math::make_basis(math::make_rotation(math::X_AXIS, 0.2f * s),
                             math::Vector(0.77f, 0.3f, -0.6f).normalized()),
            0.3f),
        0.05f);
  const math::Basis star_basis = math::make_basis(
      math::Quaternion(), math::Vector(-0.3f, 0.5f, 0.8f).normalized());
  const SDF::Star star(Render::Star(star_basis, 0.2f, 5));
  const auto draw = [&](auto &pipeline, Canvas &canvas) {
    Scan::RingGroup::draw<W, H>(pipeline, canvas, group, N, basis_group_shader);
    Scan::Star::draw<W, H>(pipeline, canvas, Render::Star(star_basis, 0.2f, 5),
                           basis_flat_shader);
  };
  const auto star_reference = [&](Pipeline<W, H> &pipeline, Canvas &canvas,
                                  auto pull) {
    Scan::rasterize<W, H>(pipeline, canvas, preimage(star, pull),
                          basis_flat_shader);
  };

  const math::Quaternion turn =
      math::make_rotation(math::Vector(0.2f, 1.0f, 0.1f).normalized(), 0.7f);
  math::Orientation<> fixed(turn);
  Pipeline<W, H, Filter::World::Orient, Filter::World::Mobius> chained(
      fixed, stretch_placement);
  HS_EXPECT_GT(expect_factored_tolerance<W>(
                   "orient then mobius", render_through<W, H>(chained, draw),
                   render_stub_frame<W, H>([&](Pipeline<W, H> &pipeline,
                                               Canvas &canvas) {
                     const auto pull = [&](const math::Vector &q) {
                       return math::rotate(mobius(q), turn.conjugate());
                     };
                     rasterize_ring_preimages(pipeline, canvas, group, pull);
                     star_reference(pipeline, canvas, pull);
                   })),
               100);

  constexpr int COPIES = 3;
  Pipeline<W, H, Filter::World::Replicate<W>, Filter::World::Mobius> replicated(
      COPIES, stretch_placement);
  HS_EXPECT_GT(
      expect_factored_tolerance<W>(
          "replicate then mobius", render_through<W, H>(replicated, draw),
          render_stub_frame<W, H>(
              [&](Pipeline<W, H> &pipeline, Canvas &canvas) {
                const auto pull = [&](int k) {
                  const math::Quaternion copy = math::make_rotation(
                      math::Y_AXIS, 2.0f * math::PI_F * k / COPIES);
                  return [&mobius, copy](const math::Vector &q) {
                    return math::rotate(mobius(q), copy.conjugate());
                  };
                };
                for (int k = 0; k < COPIES; ++k)
                  rasterize_ring_preimages(pipeline, canvas, group, pull(k));
                for (int k = 0; k < COPIES; ++k)
                  star_reference(pipeline, canvas, pull(k));
              })),
      200);
}

/**
 * @brief A ring scanned through a moving rotation and a moving Mobius
 *        interval, in either order, matches the ring evaluated at each
 *        pixel's local direction under the pipeline's leading placement at
 *        its column's sweep time.
 */
inline void test_scan_matches_leading_placement_inverse() {
  constexpr int W = 96, H = 48;
  const ScopedPoleLod lod(0.0f);
  const BasisMotion motion = tilted_motion();
  math::Orientation<> orientation(motion.previous);
  orientation.push(motion.current);
  const math::MobiusGenerator flow{{0.1f, 0.2f}, {0.2f, -0.1f}, {-0.1f, 0.15f}};
  math::MobiusParams controls = math::mobius_exp(flow, 0.1f);
  Render::MobiusPlacement mobius(controls);
  mobius.advance();
  controls = math::mobius_exp(flow, 0.5f);
  mobius.advance();
  const SDF::Ring ring(
      Render::Ring(math::make_basis(math::Quaternion(), PULLED_NORMAL), 0.5f),
      0.05f);
  const auto draw = [&](auto &pipeline, Canvas &canvas) {
    Scan::rasterize<W, H, false>(pipeline, canvas, ring, basis_flat_shader);
  };
  const auto check = [&](const char *label, auto &pipeline) {
    static_assert(Render::leading_placement_count<
                      std::remove_cvref_t<decltype(pipeline)>> == 2);
    const auto placement = Render::leading_placement(pipeline);
    HS_EXPECT_GT(expect_factored_tolerance<W>(
                     label, render_through<W, H>(pipeline, draw),
                     render_state_oracle<W, H>(
                         [&](Pipeline<W, H> &plain, Canvas &canvas, float u) {
                           const auto at = placement.at(u);
                           Scan::rasterize<W, H, false>(
                               plain, canvas,
                               preimage(ring,
                                        [&](const math::Vector &q) {
                                          return at.to_local(q);
                                        }),
                               basis_flat_shader);
                         })),
                 40);
  };
  Pipeline<W, H, Filter::World::Orient, Filter::World::Mobius> rotation_first(
      orientation, mobius);
  check("rotation then mobius", rotation_first);
  Pipeline<W, H, Filter::World::Mobius, Filter::World::Orient> mobius_first(
      mobius, orientation);
  check("mobius then rotation", mobius_first);
}

/** @brief A ring stroke that counts its distance queries. */
struct CountedRing : SDF::Ring {
  int *queries; ///< Incremented per distance() call.

  /** @brief Wraps a ring.
   * @param ring Ring stroke.
   * @param counter Query counter. */
  CountedRing(const SDF::Ring &ring, int &counter)
      : SDF::Ring(ring), queries(&counter) {}

  /** @brief Counts and forwards a query.
   * @tparam ComputeUVs Whether to compute shader registers.
   * @param p Unit query direction.
   * @param res Receives the ring's report. */
  template <bool ComputeUVs = true>
  void distance(const math::Vector &p, SDF::DistanceResult &res) const {
    ++*queries;
    SDF::Ring::distance<ComputeUVs>(p, res);
  }
};

/** @brief Sweep times a time-aware shader received, in call order. */
struct ShadedTimes {
  std::vector<float> calls; ///< Time of each call.

  /** @brief Calls whose time differs from the previous call's.
   * @return The count, as a material re-prepared on each change counts. */
  int changes() const {
    int count = 0;
    for (size_t i = 0; i < calls.size(); ++i)
      count += i == 0 || calls[i] != calls[i - 1];
    return count;
  }

  /** @brief Distinct times received.
   * @return The count. */
  int distinct() const {
    std::vector<float> sorted = calls;
    std::sort(sorted.begin(), sorted.end());
    return static_cast<int>(std::unique(sorted.begin(), sorted.end()) -
                            sorted.begin());
  }
};

/**
 * @brief Scans a shape through a per-pixel pullback row by row over every
 *        clip pixel.
 * @tparam W,H Canvas dimensions.
 * @param pipeline Pipeline whose leading stages include a Scan::MapStage.
 * @param canvas Destination canvas.
 * @param shape Shape in the first stage's input space.
 * @param shader Time-aware fragment shader.
 */
template <int W, int H, typename P, typename ShapeT>
inline void scan_mapped_rows(P &pipeline, Canvas &canvas, const ShapeT &shape,
                             TimedShaderRef shader) {
  const Scan::ColumnBasis *time =
      Scan::column_basis(Scan::unmoved_tail(pipeline), canvas);
  Scan::for_each_mapped_copy<W, H>(
      pipeline, canvas, time, [&](auto &pixels, auto &tail) {
        Scan::StretchedShape<ShapeT> stretched{shape, 1.0f};
        auto emit = pixels.sink(tail);
        SDF::DistanceResult result;
        Fragment fragment;
        Scan::scan_mapped<W, H>(pixels, canvas,
                                Scan::window_pieces<W>(canvas.clip().x_clip(),
                                                       Spacetime::TimeWindow{}),
                                [&](int x, int y, const math::Vector &p) {
                                  stretched.stretch = pixels.stretch();
                                  Scan::process_pixel<W, H, true>(
                                      x, y, p, emit, canvas, stretched,
                                      Scan::ColumnShader(shader), false, result,
                                      fragment);
                                });
      });
}

/**
 * @brief A mapped stroke visits each sweep time in one run and only the rows
 *        its band can reach, and lights the pixels the row-by-row walk over
 *        every clip pixel lights; past the stretch limit it scans whole
 *        columns.
 */
inline void test_mapped_stroke_scans_by_column_time_within_its_band() {
  constexpr int W = 96, H = 48;
  const ScopedPoleLod lod(0.0f);
  const ScopedTemporalSampling sampling(true);
  const BasisMotion motion = tilted_motion();
  math::Orientation<> orientation(motion.previous);
  orientation.push(motion.current);
  const math::MobiusGenerator flow{
      {0.55f, 0.15f}, {0.18f, -0.06f}, {-0.12f, 0.1f}};
  math::MobiusParams controls = math::mobius_exp(flow, 0.2f);
  Render::MobiusPlacement mobius(controls);
  mobius.reset();
  controls = math::mobius_exp(flow, 0.9f);
  mobius.advance();
  const auto shader = [](ShadedTimes &log) {
    return [&log](const math::Vector &p, Fragment &f, float t) {
      log.calls.push_back(t);
      f.color = Color4(Pixel(static_cast<uint16_t>(30000.0f + 29000.0f * p.x),
                             static_cast<uint16_t>(1000.0f + 60000.0f * t),
                             static_cast<uint16_t>(30000.0f + 29000.0f * p.z)),
                       0.4f + 0.5f * f.v0);
    };
  };
  struct Run {
    std::vector<Pixel> pixels;
    ShadedTimes times;
    int queries = 0;
  };
  const auto check = [&](const char *label, auto &pipeline,
                         const Render::Ring &centre, bool partial, bool bounded,
                         bool both_arms) {
    HS_CONTEXT(label);
    const auto setup = [&](StubEffect &fx) {
      if (partial) {
        fx.set_clip(5, 40, 2, 60);
        fx.set_margin(6);
      }
    };
    const auto run = [&](bool grouped) {
      Run out;
      const CountedRing ring(SDF::Ring(centre, 0.06f), out.queries);
      const auto shade = shader(out.times);
      out.pixels = render_through<W, H>(
          pipeline,
          [&](auto &p, Canvas &canvas) {
            if (grouped)
              Scan::rasterize<W, H>(p, canvas, ring, TimedShaderRef(shade));
            else
              scan_mapped_rows<W, H>(p, canvas, ring, TimedShaderRef(shade));
          },
          nullptr, setup);
      return out;
    };
    const Run grouped = run(true);
    const Run rows = run(false);
    int lit = 0, near = 0, far = 0, seam = 0, differ = 0;
    for (int y = 0; y < H; ++y)
      for (int x = 0; x < W; ++x) {
        const size_t i = static_cast<size_t>(y) * W + x;
        differ += !(grouped.pixels[i] == rows.pixels[i]);
        if (is_black(grouped.pixels[i]))
          continue;
        ++lit;
        (x < W / 2 ? near : far) += 1;
        seam += x < 2 || x >= W - 2;
      }
    HS_EXPECT_EQ(differ, 0);
    HS_EXPECT_EQ(grouped.times.calls.size(), rows.times.calls.size());
    HS_EXPECT_GT(lit, 60);
    HS_EXPECT_EQ(grouped.times.changes(), grouped.times.distinct());
    HS_EXPECT_GT(rows.times.changes(), 2 * grouped.times.changes());
    if (both_arms) {
      HS_EXPECT_GT(near, 20);
      HS_EXPECT_GT(far, 20);
    }
    if (bounded)
      HS_EXPECT_LT(2 * grouped.queries, rows.queries);
    else
      HS_EXPECT_EQ(grouped.queries, rows.queries);
    return seam;
  };
  const Render::Ring great(
      math::make_basis(math::Quaternion(),
                       math::Vector(0.2f, 0.3f, 0.93f).normalized()),
      1.0f, 0.4f);
  const Render::Ring small(math::make_basis(math::Quaternion(), PULLED_NORMAL),
                           0.45f);
  Pipeline<W, H, Filter::World::Orient, Filter::World::Mobius> rotation_first(
      orientation, mobius);
  HS_EXPECT_GT(check("great ring", rotation_first, great, false, true, true),
               0);
  check("small ring", rotation_first, small, false, true, false);
  HS_EXPECT_GT(check("wrapping clip", rotation_first, great, true, true, false),
               0);
  Pipeline<W, H, Filter::World::Mobius, Filter::World::Orient> mobius_first(
      mobius, orientation);
  check("mobius then rotation", mobius_first, great, false, true, true);

  for (const float scale : {2.5f, 3.0f}) {
    math::MobiusParams zoom(scale, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 1.0f / scale,
                            0.0f);
    Render::MobiusPlacement still(zoom);
    still.reset();
    HS_EXPECT_EQ(Render::PlacedMobius(zoom).stretch_bound() <=
                     Scan::MAPPED_CAP_STRETCH_LIMIT,
                 scale < 2.8f);
    Pipeline<W, H, Filter::World::Orient, Filter::World::Mobius> zoomed(
        orientation, still);
    check(scale < 2.8f ? "near the stretch limit" : "past the stretch limit",
          zoomed, great, false, scale < 2.8f, true);
  }
}

} // namespace hs_test::scan_tests
