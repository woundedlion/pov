/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file
 * @brief Column basis test cases and fixtures. */

#include <complex>
#include "tests/scan/context.h"

namespace hs_test::scan_tests {

// ============================================================================
// Column-time rotated basis: scans against shapes rebuilt at column time
// ============================================================================

template <typename P, typename Shader>
concept VolumeColumnPipeline =
    requires(P &pipeline, Canvas &canvas, const math::Vector &center,
             const Scan::TransformedVolume<SDF::Torus> &shape, Shader shader,
             const Scan::VolumeColumns<96> &columns) {
      Scan::Volume::draw<96, 48>(pipeline, canvas, center, 1.0f, shape, shader,
                                 15, 0.01f, columns);
    };

using MovingVolumePipeline = Pipeline<96, 48, Filter::World::Replicate<96>>;
static_assert(VolumeColumnPipeline<Pipeline<96, 48>, FragmentShaderRef>);
static_assert(VolumeColumnPipeline<Pipeline<96, 48>, TimedShaderRef>);
static_assert(VolumeColumnPipeline<MovingVolumePipeline, FragmentShaderRef>);
static_assert(VolumeColumnPipeline<MovingVolumePipeline, TimedShaderRef>);
static_assert(requires(MovingVolumePipeline &pipeline, Canvas &canvas,
                       const math::Vector &center,
                       const Scan::TransformedVolume<SDF::Torus> &shape,
                       FragmentShaderRef shader) {
  Scan::Volume::draw<96, 48>(pipeline, canvas, center, 1.0f, shape, shader);
});

/** @brief Orientation endpoints of one oracle frame. */
struct BasisMotion {
  math::Quaternion previous; /**< Orientation at the previous endpoint. */
  math::Quaternion current;  /**< Orientation at the current endpoint. */
};

/** @brief Display clip of one oracle render. */
struct BasisClip {
  int x0 = 0;      /**< First display column. */
  int x1 = 0;      /**< One past the last display column; 0 = full width. */
  int margin = -1; /**< Render margin, or -1 to keep the default. */
};

/**
 * @brief Renders a draw at the current endpoint through the rotated basis.
 * @tparam W Canvas width.
 * @tparam H Canvas height.
 * @param motion Frame endpoints.
 * @param draw Callable `(Pipeline<W, H> &, Canvas &, const Quaternion &)`
 *        drawing the shapes at an orientation.
 * @param clip Display clip.
 * @param state_moves Whether geometry changes over the frame.
 * @return Displayed frame.
 */
template <int W, int H, typename DrawFn>
inline std::vector<Pixel>
render_column_basis(const BasisMotion &motion, DrawFn &&draw,
                    const BasisClip &clip = {}, bool state_moves = false) {
  auto basis = std::make_unique<Scan::ColumnBasisTable<W, H>>();
  const Scan::ColumnBasis time =
      basis->prepare(motion.previous, motion.current, state_moves);
  HS_EXPECT_TRUE(time.azimuth != nullptr);
  return render_stub_frame<W, H>(
      [&](hs_test::StubEffect &fx) {
        if (clip.x1 > 0)
          fx.set_clip(0, H, clip.x0, clip.x1);
        if (clip.margin >= 0)
          fx.set_margin(clip.margin);
      },
      [&](Pipeline<W, H> &pipeline, Canvas &canvas) {
        Scan::ColumnBasisScope scope(canvas, time);
        draw(pipeline, canvas, motion.current);
      });
}

/**
 * @brief Renders each column pair from a fixed-meridian draw of the state at
 *        the pair's sweep time.
 * @tparam W Canvas width.
 * @tparam H Canvas height.
 * @param draw Callable `(Pipeline<W, H> &, Canvas &, float u)`.
 * @return Frame whose columns x and x + W / 2 come from @p draw at
 *         `u = (x % (W / 2)) / (W / 2)`.
 */
template <int W, int H, typename DrawFn>
inline std::vector<Pixel> render_state_oracle(DrawFn &&draw) {
  return column_time_oracle<W, H>([&](float u) {
    return render_stub_frame<W, H>(
        [&](Pipeline<W, H> &pipeline, Canvas &canvas) {
          draw(pipeline, canvas, u);
        });
  });
}

/**
 * @brief Renders each column from the shapes rebuilt at its sweep time.
 * @tparam W Canvas width.
 * @tparam H Canvas height.
 * @param motion Frame endpoints, slerped independently per column.
 * @param draw Callable drawing the shapes at an orientation.
 * @return Frame whose columns x and x + W / 2 come from the fixed-meridian
 *         scan at `slerp(previous, current, (x % (W / 2)) / (W / 2))`.
 */
template <int W, int H, typename DrawFn>
inline std::vector<Pixel> render_column_oracle(const BasisMotion &motion,
                                               DrawFn &&draw) {
  return render_state_oracle<W, H>(
      [&](auto &pipeline, Canvas &canvas, float u) {
        draw(pipeline, canvas,
             math::slerp(motion.previous, motion.current, u).normalized());
      });
}

/** @brief Channel ceiling of a faint fringe pixel. */
inline constexpr int BASIS_FRINGE_CHANNEL = 1024;

/**
 * @brief Checks two frames within the composed factored-column tolerance.
 * @param label Shape named in failure context.
 * @param actual Rendered frame.
 * @param expected Oracle frame.
 * @return Number of lit oracle pixels, so a vacuous comparison is visible.
 * @details A faint pixel adjoining lit oracle output may come from antialiasing.
 */
template <int W>
inline int expect_factored_tolerance(const char *label,
                                     const std::vector<Pixel> &actual,
                                     const std::vector<Pixel> &expected) {
  HS_CONTEXT(label);
  int maximum_error = 0;
  uint64_t error_sum = 0;
  uint64_t channels = 0;
  int lit = 0;
  for (size_t i = 0; i < expected.size(); ++i) {
    lit += !is_black(expected[i]);
    const Pixel &a = actual[i];
    const Pixel &b = expected[i];
    const auto borders_lit_pixel = [&] {
      const int x = static_cast<int>(i % W);
      const int y = static_cast<int>(i / W);
      const int height = static_cast<int>(expected.size() / W);
      for (int row = std::max(0, y - 1); row <= std::min(height - 1, y + 1);
           ++row)
        for (int dx = -1; dx <= 1; ++dx)
          if (!is_black(expected[size_t(row) * W + (x + dx + W) % W]))
            return true;
      return false;
    };
    const bool fringe = is_black(b) && !is_black(a) &&
                        a.r <= BASIS_FRINGE_CHANNEL &&
                        a.g <= BASIS_FRINGE_CHANNEL &&
                        a.b <= BASIS_FRINGE_CHANNEL && borders_lit_pixel();
    if (fringe)
      continue;
    for (int error : {std::abs(int(a.r) - b.r), std::abs(int(a.g) - b.g),
                      std::abs(int(a.b) - b.b)}) {
      maximum_error = std::max(maximum_error, error);
      error_sum += error;
      ++channels;
    }
  }
  HS_EXPECT_LE(maximum_error, 16);
  HS_EXPECT_LT(static_cast<double>(error_sum) / channels, 0.05);
  return lit;
}

/** @brief A frame rotating @p angle about a tilted axis.
 * @param angle Rotation angle in radians. */
inline BasisMotion tilted_motion(float angle = 0.35f) {
  const math::Quaternion previous =
      math::make_rotation(math::Vector(0.3f, 0.8f, -0.5f).normalized(), 0.7f);
  return {previous, math::make_rotation(
                        math::Vector(0.6f, -0.2f, 0.77f).normalized(), angle) *
                        previous};
}

/** @brief Constant-colour shader shared by the oracle shapes. */
inline void basis_flat_shader(const math::Vector &, Fragment &f) {
  f.color = Color4(Pixel(52000, 21000, 9000), 1.0f);
}

/** @brief Colors mesh faces by their stable face register. */
inline void basis_face_shader(const math::Vector &, Fragment &f) {
  const auto face = static_cast<uint16_t>(f.v2);
  f.color = Color4(
      Pixel(static_cast<uint16_t>(6000 + 7000 * face), 30000, 12000), 1.0f);
}

/** @brief Colors grouped rings by their ring index. */
inline void basis_group_shader(int s, const math::Vector &, Fragment &f) {
  f.color = Color4(Pixel(static_cast<uint16_t>(20000 + 15000 * s), 9000, 40000),
                   0.8f);
}

/** @brief Colors stacked rings by index and arc coordinate. */
inline void basis_stack_shader(int s, const math::Vector &, Fragment &f) {
  f.color = Color4(Pixel(static_cast<uint16_t>(15000 * (s + 1)),
                         static_cast<uint16_t>(f.v0 * 8000.0f), 7000),
                   f.v2);
}

/** @brief Builds a distorted-ring stack with evenly spaced radii. */
template <size_t N, int LUT_N>
inline void fill_basis_stack(DistortedRingArray<N> &rings, int8_t (&slots)[N],
                             const math::Basis &basis,
                             float (&knots)[N][LUT_N + 1], float first,
                             float step) {
  for (size_t i = 0; i < N; ++i) {
    rings.emplace(i, basis, first + step * i, 0.06f, knots[i], LUT_N, 0.0f,
                  nullptr);
    slots[i] = static_cast<int8_t>(i);
  }
}

/**
 * @brief Builds a scannable octahedron, face offsets included.
 * @param mesh Destination mesh.
 * @param arena Arena backing its arrays.
 */
inline void build_basis_octahedron(MeshState &mesh, Arena &arena) {
  build_meshstate_solid<Solids::Octahedron>(mesh, arena);
}

/**
 * @brief Rings, stars, meshes and fused ring scans through the rotated basis
 *        match the shapes rebuilt at each column's sweep time.
 */
inline void test_column_basis_matches_rotated_shapes() {
  constexpr int W = 96, H = 48;
  const ScopedPoleLod lod(0.0f);
  const BasisMotion motion = tilted_motion();

  const auto ring = [](Pipeline<W, H> &pipeline, Canvas &canvas,
                       const math::Quaternion &q) {
    Scan::Ring::draw<W, H, false>(pipeline, canvas,
                                  math::make_basis(q, math::Vector(0, 0, 1)),
                                  0.6f, 0.04f, basis_flat_shader);
  };
  HS_EXPECT_GT(expect_factored_tolerance<W>(
                   "ring", render_column_basis<W, H>(motion, ring),
                   render_column_oracle<W, H>(motion, ring)),
               40);

  const auto star = [](Pipeline<W, H> &pipeline, Canvas &canvas,
                       const math::Quaternion &q) {
    Scan::Star::draw<W, H, false>(pipeline, canvas,
                                  math::make_basis(q, math::Vector(1, 0, 0)),
                                  0.2f, 5, basis_flat_shader);
  };
  HS_EXPECT_GT(expect_factored_tolerance<W>(
                   "star", render_column_basis<W, H>(motion, star),
                   render_column_oracle<W, H>(motion, star)),
               10);

  ScratchScope scope(scratch_arena_a);
  MeshState mesh;
  build_basis_octahedron(mesh, scratch_arena_a);
  std::vector<math::Vector> base(mesh.vertices.begin(), mesh.vertices.end());
  const auto solid = [&](Pipeline<W, H> &pipeline, Canvas &canvas,
                         const math::Quaternion &q) {
    for (size_t i = 0; i < base.size(); ++i)
      mesh.vertices[i] = math::rotate(base[i], q);
    Scan::Mesh::draw<W, H>(pipeline, canvas, mesh, basis_face_shader,
                           scratch_arena_b);
  };
  HS_EXPECT_GT(expect_factored_tolerance<W>(
                   "mesh", render_column_basis<W, H>(motion, solid),
                   render_column_oracle<W, H>(motion, solid)),
               1000);

  constexpr int N = 3;
  const auto group = [](Pipeline<W, H> &pipeline, Canvas &canvas,
                        const math::Quaternion &q) {
    SDF::Ring shapes[N];
    for (int s = 0; s < N; ++s)
      shapes[s] = SDF::Ring(
          math::make_basis(q * math::make_rotation(math::X_AXIS, 0.15f * s),
                           math::Vector(0.77f, 0.0f, -0.6f).normalized()),
          0.35f, 0.05f);
    Scan::RingGroup::draw<W, H>(pipeline, canvas, shapes, N,
                                basis_group_shader);
  };
  HS_EXPECT_GT(expect_factored_tolerance<W>(
                   "ring group", render_column_basis<W, H>(motion, group),
                   render_column_oracle<W, H>(motion, group)),
               100);

  constexpr int RINGS = 3, LUT_N = 32;
  static float knots[RINGS][LUT_N + 1];
  build_ring_knots<RINGS, LUT_N>(knots);
  const auto stack = [&](Pipeline<W, H> &pipeline, Canvas &canvas,
                         const math::Quaternion &q) {
    const math::Basis basis = math::make_basis(q, math::Vector(0, 0, 1));
    DistortedRingArray<RINGS> rings;
    auto *shapes = rings.data();
    int8_t slots[RINGS];
    fill_basis_stack<RINGS, LUT_N>(rings, slots, basis, knots, 0.2f, 0.1f);
    static Scan::DistortedRingStack::CandidateTable<W, H> table;
    Scan::DistortedRingStack::draw<W, H>(pipeline, canvas, RINGS, shapes, slots,
                                         RINGS, table, basis_stack_shader);
  };
  const BasisMotion swing{math::Quaternion(),
                          math::make_rotation(math::X_AXIS, 0.8f)};
  for (const BasisMotion &frame :
       {swing, BasisMotion{swing.current, swing.previous}})
    HS_EXPECT_GT(expect_factored_tolerance<W>(
                     "ring stack", render_column_basis<W, H>(frame, stack),
                     render_column_oracle<W, H>(frame, stack)),
                 100);
}

/** @brief Constant-colour solid scans through the rotated basis match the
 *         shapes rebuilt at each column's sweep time. */
inline void test_column_basis_matches_rotated_solids() {
  constexpr int W = 96, H = 48;
  const ScopedPoleLod lod(0.0f);
  const BasisMotion motion = tilted_motion();
  const Color4 color(Pixel(52000, 21000, 9000), 0.9f);
  const auto basis_at = [](const math::Quaternion &q) {
    return math::make_basis(q, math::Vector(0.8f, 0.2f, -0.56f).normalized());
  };
  const auto polygon = [&](Pipeline<W, H> &pipeline, Canvas &canvas,
                           const math::Quaternion &q) {
    Scan::PlanarPolygon::draw_solid<W, H>(pipeline, canvas, basis_at(q), 0.25f,
                                          5, color);
  };
  const auto star = [&](Pipeline<W, H> &pipeline, Canvas &canvas,
                        const math::Quaternion &q) {
    Scan::Star::draw_solid<W, H>(pipeline, canvas, basis_at(q), 0.3f, 5, color);
  };
  const auto flower = [&](Pipeline<W, H> &pipeline, Canvas &canvas,
                          const math::Quaternion &q) {
    Scan::Flower::draw_solid<W, H>(pipeline, canvas, basis_at(q), 0.3f, 6,
                                   color);
  };
  const auto spherical = [&](Pipeline<W, H> &pipeline, Canvas &canvas,
                             const math::Quaternion &q) {
    Scan::SphericalPolygon::draw_solid<W, H>(pipeline, canvas, basis_at(q),
                                             0.3f, 4, color);
  };
  HS_EXPECT_GT(expect_factored_tolerance<W>(
                   "polygon", render_column_basis<W, H>(motion, polygon),
                   render_column_oracle<W, H>(motion, polygon)),
               40);
  HS_EXPECT_GT(expect_factored_tolerance<W>(
                   "star", render_column_basis<W, H>(motion, star),
                   render_column_oracle<W, H>(motion, star)),
               20);
  HS_EXPECT_GT(expect_factored_tolerance<W>(
                   "flower", render_column_basis<W, H>(motion, flower),
                   render_column_oracle<W, H>(motion, flower)),
               40);
  HS_EXPECT_GT(expect_factored_tolerance<W>(
                   "spherical polygon",
                   render_column_basis<W, H>(motion, spherical),
                   render_column_oracle<W, H>(motion, spherical)),
               40);
}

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

/**
 * @brief Renders a draw through a pipeline into a fresh stub frame.
 * @tparam W Canvas width.
 * @tparam H Canvas height.
 * @param pipeline Destination pipeline.
 * @param draw Callable `(PipelineT &, Canvas &)`.
 * @param time Column-time state installed for the draw, or null.
 * @return Displayed frame.
 */
template <int W, int H, typename PipelineT, typename DrawFn>
inline std::vector<Pixel>
render_through(PipelineT &pipeline, DrawFn &&draw,
               const Scan::ColumnBasis *time = nullptr) {
  hs_test::StubEffect fx(W, H);
  {
    Canvas canvas(fx);
    std::optional<Scan::ColumnBasisScope> scope;
    if (time)
      scope.emplace(canvas, *time);
    draw(pipeline, canvas);
  }
  fx.advance_display();
  std::vector<Pixel> out;
  capture_frame<W, H>(fx, out);
  return out;
}

/** @brief Unit normal of the pulled-back test shapes at the identity pose. */
inline const math::Vector PULLED_NORMAL =
    math::Vector(0.8f, 0.2f, -0.56f).normalized();

/** @brief Solid and stroke draws at a pose, through any pipeline. */
template <int W, int H> struct PulledDraws {
  /** @brief Solid star drawn at @p q.
   * @param pipeline Destination pipeline.
   * @param canvas Destination canvas.
   * @param q Pose turning the star from its identity placement. */
  template <typename P>
  static void solid(P &pipeline, Canvas &canvas, const math::Quaternion &q) {
    Scan::Star::draw_solid<W, H>(pipeline, canvas,
                                 math::make_basis(q, PULLED_NORMAL), 0.3f, 5,
                                 Color4(Pixel(52000, 21000, 9000), 0.9f));
  }
  /** @brief Ring stroke drawn at @p q.
   * @param pipeline Destination pipeline.
   * @param canvas Destination canvas.
   * @param q Pose turning the ring from its identity placement. */
  template <typename P>
  static void stroke(P &pipeline, Canvas &canvas, const math::Quaternion &q) {
    const SDF::Ring ring(math::make_basis(q, PULLED_NORMAL), 0.5f, 0.05f);
    Scan::rasterize<W, H, false>(pipeline, canvas, ring, basis_flat_shader);
  }
};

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

/**
 * @brief A scan through World::OrientSlice turns each part of a shape by the
 *        pose of the slice it lies in, at frame time and column time.
 */
inline void test_scan_pulls_back_through_orient_slice() {
  constexpr int W = 96, H = 48;
  const ScopedPoleLod lod(0.0f);
  const math::Vector south = math::Vector(0.5f, -0.7f, 0.5f).normalized();
  const math::Vector north = math::Vector(-0.4f, 0.7f, 0.6f).normalized();
  const BasisMotion swing{math::make_rotation(math::Y_AXIS, 0.4f),
                          math::make_rotation(math::Y_AXIS, 0.7f)};
  const BasisMotion tilt = tilted_motion(0.2f);
  math::Orientation<> slices[2] = {math::Orientation<>(swing.previous),
                                   math::Orientation<>(tilt.previous)};
  slices[0].push(swing.current);
  slices[1].push(tilt.current);
  Pipeline<W, H, Filter::World::OrientSlice> sliced(Filter::World::OrientSlice(
      std::span<const math::Orientation<>>(slices), math::Y_AXIS));
  const math::Basis south_basis = math::make_basis(math::Quaternion(), south);
  const math::Basis north_basis = math::make_basis(math::Quaternion(), north);
  const SDF::Star south_star(south_basis, 0.15f, 5, 0.0f);
  const SDF::Star north_star(north_basis, 0.15f, 5, 0.0f);
  const auto pulled = [&](auto &pipeline, Canvas &canvas) {
    const SDF::Union<SDF::Star, SDF::Star> both(south_star, north_star);
    Scan::rasterize<W, H, false>(pipeline, canvas, both, basis_flat_shader);
  };
  const Filter::World::OrientSlice selector(
      std::span<const math::Orientation<>>(slices), math::Y_AXIS);
  const auto slice_of = [&](const SDF::Star &star, const math::Vector &normal) {
    const bool at_normal = SDF::distance_of(star, normal).dist < 0.0f;
    return selector.slice_of(at_normal ? normal : -normal);
  };
  const size_t south_slice = slice_of(south_star, south);
  HS_EXPECT_NE(south_slice, slice_of(north_star, north));
  const auto parts = [&](Pipeline<W, H> &pipeline, Canvas &canvas,
                         const math::Quaternion &q0,
                         const math::Quaternion &q1) {
    const math::Basis turned_south =
        math::make_basis(south_slice ? q1 : q0, south);
    const math::Basis turned_north =
        math::make_basis(south_slice ? q0 : q1, north);
    const SDF::Star first(south_slice ? turned_north : turned_south, 0.15f, 5,
                          0.0f);
    const SDF::Star second(south_slice ? turned_south : turned_north, 0.15f, 5,
                           0.0f);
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
  const math::Vector south = math::Vector(0.5f, -0.7f, 0.5f).normalized();
  const math::Vector north = math::Vector(-0.4f, 0.7f, 0.6f).normalized();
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
    const SDF::Star star(basis, 0.15f, 5, 0.0f);
    const bool at_normal = SDF::distance_of(star, basis.v).dist < 0.0f;
    return selector.slice_of(at_normal ? basis.v : -basis.v);
  };
  HS_EXPECT_NE(slice_of(south, motion.current),
               slice_of(north, motion.current));
  auto table = std::make_unique<Scan::ColumnBasisTable<W, H>>();
  const Scan::ColumnBasis time =
      table->prepare(motion.previous, motion.current);
  const auto pulled = [&](auto &pipeline, Canvas &canvas) {
    const math::Basis a = math::make_basis(motion.current, south);
    const math::Basis b = math::make_basis(motion.current, north);
    const SDF::Star sa(a, 0.15f, 5, 0.0f);
    const SDF::Star sb(b, 0.15f, 5, 0.0f);
    const SDF::Union<SDF::Star, SDF::Star> both(sa, sb);
    Scan::rasterize<W, H, false>(pipeline, canvas, both, basis_flat_shader);
  };
  const auto expected = render_state_oracle<W, H>(
      [&](Pipeline<W, H> &pipeline, Canvas &canvas, float u) {
        const math::Quaternion q =
            math::slerp(motion.previous, motion.current, u).normalized();
        for (size_t slice : {0u, 1u})
          for (const math::Vector &normal : {south, north})
            if (slice_of(normal, q) == slice) {
              const math::Basis basis =
                  math::make_basis(slices[slice].get() * q, normal);
              const SDF::Star star(basis, 0.15f, 5, 0.0f);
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
  const math::Quaternion turn =
      math::make_rotation(math::Vector(0.1f, 0.3f, 0.9f).normalized(), 0.5f);
  math::Orientation<> turned(turn);
  math::Orientation<> slices[2] = {
      math::Orientation<>(math::make_rotation(math::Y_AXIS, 0.6f)),
      math::Orientation<>(math::make_rotation(math::X_AXIS, 0.4f))};
  const Filter::World::OrientSlice selector(
      std::span<const math::Orientation<>>(slices), math::Y_AXIS);
  Pipeline<W, H, Filter::World::Orient, Filter::World::OrientSlice> later(
      turned, Filter::World::OrientSlice(
                  std::span<const math::Orientation<>>(slices), math::Y_AXIS));
  const math::Vector south = math::Vector(0.5f, -0.7f, 0.5f).normalized();
  const math::Vector north = math::Vector(-0.4f, 0.7f, 0.6f).normalized();
  const math::Basis sb = math::make_basis(math::Quaternion(), south);
  const math::Basis nb = math::make_basis(math::Quaternion(), north);
  const SDF::Star south_star(sb, 0.15f, 5, 0.0f);
  const SDF::Star north_star(nb, 0.15f, 5, 0.0f);
  const auto slice_of = [&](const SDF::Star &star, const math::Vector &n) {
    const bool at_normal = SDF::distance_of(star, n).dist < 0.0f;
    return selector.slice_of(math::rotate(at_normal ? n : -n, turn));
  };
  HS_EXPECT_NE(slice_of(south_star, south), slice_of(north_star, north));
  HS_EXPECT_GT(
      expect_factored_tolerance<W>(
          "slice after orient",
          render_through<W, H>(later,
                               [&](auto &pipeline, Canvas &canvas) {
                                 const SDF::Union<SDF::Star, SDF::Star> both(
                                     south_star, north_star);
                                 Scan::rasterize<W, H, false>(
                                     pipeline, canvas, both, basis_flat_shader);
                               }),
          render_stub_frame<W, H>(
              [&](Pipeline<W, H> &pipeline, Canvas &canvas) {
                for (size_t slice : {0u, 1u})
                  for (const math::Vector &normal : {south, north}) {
                    const SDF::Star &star =
                        normal.y < 0.0f ? south_star : north_star;
                    if (slice_of(star, normal) != slice)
                      continue;
                    const math::Basis basis =
                        math::make_basis(slices[slice].get() * turn, normal);
                    const SDF::Star moved(basis, 0.15f, 5, 0.0f);
                    Scan::rasterize<W, H, false>(pipeline, canvas, moved,
                                                 basis_flat_shader);
                  }
              })),
      20);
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

/** @brief Constant-colour shader of the Mobius checks. */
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
 *        the rotation it applies, a stretching one the image cap, and a
 *        moving one the image at each column's sweep time.
 */
inline void test_scan_pulls_back_through_mobius() {
  constexpr int W = 96, H = 48;
  const ScopedPoleLod lod(0.0f);
  const PulledCap cap{math::Vector(0.4f, -0.2f, 0.9f).normalized(), 0.35f};
  const auto draw_cap = [](const PulledCap &shape) {
    return [shape](auto &pipeline, Canvas &canvas) {
      Scan::rasterize<W, H, false>(pipeline, canvas, shape, mobius_cap_shader);
    };
  };
  const ScopedTemporalSampling frame_time(false);

  const float half = 0.45f;
  math::MobiusParams spin(cosf(half), sinf(half), 0, 0, 0, 0, cosf(half),
                          -sinf(half));
  Pipeline<W, H, Filter::World::Mobius> spun(spin);
  const PulledCap spun_cap{math::mobius_transform(cap.center, spin),
                           cap.radius};
  HS_EXPECT_GT(expect_factored_tolerance<W>(
                   "unitary", render_through<W, H>(spun, draw_cap(cap)),
                   render_stub_frame<W, H>(draw_cap(spun_cap))),
               30);

  math::MobiusParams stretch(1.3f, 0.2f, 0.25f, -0.1f, 0.15f, 0.3f, 0.9f, 0.0f);
  Pipeline<W, H, Filter::World::Mobius> mapped(stretch);
  expect_mobius_image(
      "stretching", render_through<W, H>(mapped, draw_cap(cap)),
      render_stub_frame<W, H>(draw_cap(mobius_image_cap(cap, stretch))));

  const math::Quaternion turn =
      math::make_rotation(math::Vector(0.2f, 1.0f, 0.1f).normalized(), 0.7f);
  math::Orientation<> fixed(turn);
  Pipeline<W, H, Filter::World::Orient, Filter::World::Mobius> chained(fixed,
                                                                       stretch);
  const PulledCap turned{math::rotate(cap.center, turn), cap.radius};
  expect_mobius_image(
      "orient then mobius", render_through<W, H>(chained, draw_cap(cap)),
      render_stub_frame<W, H>(draw_cap(mobius_image_cap(turned, stretch))));
}

/**
 * @brief A Mobius map that moves between frames is pulled back at each
 *        column's point on the geodesic between them.
 */
inline void test_scan_pulls_back_through_moving_mobius() {
  constexpr int W = 96, H = 48;
  const ScopedPoleLod lod(0.0f);
  const PulledCap cap{math::Vector(0.4f, -0.2f, 0.9f).normalized(), 0.35f};
  const math::MobiusParams start(1.0f, 0.0f, 0.1f, 0.0f, 0.0f, 0.1f, 1.0f,
                                 0.0f);
  const math::MobiusParams end(1.2f, 0.3f, 0.2f, -0.2f, 0.1f, 0.25f, 0.9f,
                               0.1f);
  math::MobiusParams live = start;
  Pipeline<W, H, Filter::World::Mobius> mapped(live);
  std::vector<Pixel> actual;
  {
    hs_test::StubEffect fx(W, H);
    for (int frame = 0; frame < 2; ++frame) {
      live = frame ? end : start;
      {
        Canvas canvas(fx);
        Scan::rasterize<W, H, false>(mapped, canvas, cap, mobius_cap_shader);
      }
      fx.advance_display();
    }
    capture_frame<W, H>(fx, actual);
  }
  const math::MobiusArc arc(start, end);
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
    Scan::Ring::draw<W, H>(pipeline, canvas, math::make_basis(q, PULLED_NORMAL),
                           0.3f, 0.04f, basis_flat_shader);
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
  const SDF::Star star(star_basis, 0.2f, 5, 0.0f);
  const SDF::Ring ring(ring_basis, 0.3f, 0.05f);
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

  const float half = 0.45f;
  math::MobiusParams spin(cosf(half), sinf(half), 0, 0, 0, 0, cosf(half),
                          -sinf(half));
  Pipeline<W, H, Filter::World::Mobius> spun(spin);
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

/**
 * @brief Checks ring, star, mesh, ring-group, ring-stack, four-stroke and
 *        volume scans through moving world stages against the shapes turned
 *        at each column's sweep time.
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
  check(
      "ring",
      [](auto &pipeline, Canvas &canvas, const math::Quaternion &q) {
        Scan::Ring::draw<W, H, false>(
            pipeline, canvas, math::make_basis(q, math::Vector(0, 0, 1)), 0.6f,
            0.04f, basis_flat_shader);
      },
      40);
  check(
      "star",
      [](auto &pipeline, Canvas &canvas, const math::Quaternion &q) {
        Scan::Star::draw<W, H>(pipeline, canvas,
                               math::make_basis(q, math::Vector(1, 0, 0)), 0.2f,
                               5, basis_flat_shader);
      },
      10);

  ScratchScope scope(scratch_arena_a);
  MeshState mesh;
  build_basis_octahedron(mesh, scratch_arena_a);
  std::vector<math::Vector> base(mesh.vertices.begin(), mesh.vertices.end());
  check(
      "mesh",
      [&](auto &pipeline, Canvas &canvas, const math::Quaternion &q) {
        for (size_t i = 0; i < base.size(); ++i)
          mesh.vertices[i] = math::rotate(base[i], q);
        Scan::Mesh::draw<W, H>(pipeline, canvas, mesh, basis_face_shader,
                               scratch_arena_b);
      },
      1000);

  check(
      "ring group",
      [](auto &pipeline, Canvas &canvas, const math::Quaternion &q) {
        constexpr int N = 3;
        SDF::Ring shapes[N];
        for (int s = 0; s < N; ++s)
          shapes[s] = SDF::Ring(
              math::make_basis(q * math::make_rotation(math::X_AXIS, 0.15f * s),
                               math::Vector(0.77f, 0.0f, -0.6f).normalized()),
              0.35f, 0.05f);
        Scan::RingGroup::draw<W, H>(pipeline, canvas, shapes, N,
                                    basis_group_shader);
      },
      100);

  constexpr int RINGS = 3, LUT_N = 32;
  static float knots[RINGS][LUT_N + 1];
  build_ring_knots<RINGS, LUT_N>(knots);
  check(
      "ring stack",
      [&](auto &pipeline, Canvas &canvas, const math::Quaternion &q) {
        const math::Basis basis = math::make_basis(q, math::Vector(0, 0, 1));
        DistortedRingArray<RINGS> rings;
        int8_t slots[RINGS];
        fill_basis_stack<RINGS, LUT_N>(rings, slots, basis, knots, 0.2f, 0.1f);
        static Scan::DistortedRingStack::CandidateTable<W, H> table;
        Scan::DistortedRingStack::draw<W, H>(pipeline, canvas, RINGS,
                                             rings.data(), slots, RINGS, table,
                                             basis_stack_shader);
      },
      100);

  const auto four_stroke = [](auto &pipeline, Canvas &canvas,
                              const math::Quaternion &q) {
    const auto base = [](const math::Vector &, Fragment &f) {
      f.color = Color4(Pixel(50000, 20000, 9000), 1.0f);
    };
    Scan::Star::draw<W, H>(pipeline, canvas,
                           math::make_basis(q, math::Vector(1, 0, 0)), 0.3f, 5,
                           Scan::FourStrokeMaterial{{.heading = 37.f}, base});
  };
  {
    // Thresholded subpixel taps may flip on rounding-level field differences;
    // one flip moves a pixel by one tap's share of the material.
    HS_CONTEXT("four stroke");
    const std::vector<Pixel> actual =
        render([&](auto &pipeline, Canvas &canvas) {
          four_stroke(pipeline, canvas, math::Quaternion());
        });
    const std::vector<Pixel> expected =
        render_column_basis<W, H>(motion, four_stroke);
    int worst = 0, flipped = 0, lit = 0;
    for (size_t i = 0; i < expected.size(); ++i) {
      const int error = std::abs(int(actual[i].r) - expected[i].r);
      worst = std::max(worst, error);
      flipped += error > 16;
      lit += !is_black(expected[i]);
    }
    HS_EXPECT_GT(lit, 20);
    HS_EXPECT_LE(worst, 50000 / FourStroke::TAPS + 16);
    HS_EXPECT_LT(flipped, lit / 10);
  }

  const SDF::Torus torus{0.25f, 0.08f};
  const math::Vector anchor = math::Vector(0.3f, 0.4f, 0.85f).normalized();
  const math::Quaternion spin =
      math::make_rotation(math::Vector(1.0f, 0.2f, 0.1f).normalized(), 0.6f);
  const auto shade = [](const math::Vector &, Fragment &f) {
    f.color = Color4(Pixel(41000, 23000, 7000), 1.0f);
  };
  auto columns = std::make_unique<Scan::VolumeColumns<W>>();
  for (int c = 0; c < W / 2; ++c)
    columns->set(c, anchor, spin);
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
 * @brief Ring, star, mesh, ring-group, ring-stack, four-stroke and volume
 *        scans through World::Orient match the shapes turned by its poses at
 *        each column's sweep time.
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

/**
 * @brief Renders two frames through World::Mobius, its parameters moving
 *        from one map to another between them.
 * @tparam W,H Canvas dimensions.
 * @tparam DrawFn Callable `(PipelineT &, Canvas &)`.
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
  Pipeline<W, H, Filter::World::Mobius> mapped(live);
  std::vector<Pixel> out;
  hs_test::StubEffect fx(W, H);
  for (int frame = 0; frame < 2; ++frame) {
    live = frame ? end : start;
    {
      Canvas canvas(fx);
      draw(mapped, canvas);
    }
    fx.advance_display();
  }
  capture_frame<W, H>(fx, out);
  return out;
}

/**
 * @brief Ring, star, mesh, ring-group, ring-stack, four-stroke and volume
 *        scans through a unitary World::Mobius moving between two frames match
 *        the shapes turned by the rotations it equals at each column's sweep
 *        time.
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
 * @brief Every ScanRef shape helper draws through a unitary World::Mobius as
 *        it draws through World::Orient by the rotation the map equals.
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
  Pipeline<W, H, Filter::World::Mobius> spun(spin);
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
        Scan::DistortedRing::draw_flat<W, H>(pipeline, canvas, basis, 0.4f,
                                             0.04f, basis_flat_shader);
        Scan::DistortedRing::draw<W, H, false>(pipeline, canvas, basis, 0.7f,
                                               0.03f, shift, 0.05f,
                                               basis_flat_shader);
      },
      40);
  check(
      "polygons",
      [&](auto &pipeline, Canvas &canvas) {
        Scan::PlanarPolygon::draw<W, H>(pipeline, canvas, basis, 0.25f, 6,
                                        basis_flat_shader);
        Scan::SphericalPolygon::draw<W, H>(
            pipeline, canvas, math::make_basis(math::Quaternion(), a), 0.2f, 5,
            basis_flat_shader);
        Scan::Flower::draw<W, H>(pipeline, canvas,
                                 math::make_basis(math::Quaternion(), b), 0.2f,
                                 7, basis_flat_shader);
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
  const math::MobiusParams start(1.0f, 0.0f, 0.1f, 0.0f, 0.0f, 0.1f, 1.0f,
                                 0.0f);
  const math::MobiusParams end(1.2f, 0.3f, 0.2f, -0.2f, 0.1f, 0.25f, 0.9f,
                               0.1f);
  const math::MobiusArc arc(start, end);
  const auto check = [&](const char *label, auto actual, auto reference,
                         int lit) {
    HS_EXPECT_GT(expect_factored_tolerance<W>(
                     label, render_mobius_frames<W, H>(start, end, actual),
                     render_state_oracle<W, H>([&](Pipeline<W, H> &pipeline,
                                                   Canvas &canvas, float u) {
                       reference(pipeline, canvas, mobius_pull(arc.sample(u)));
                     })),
                 lit);
  };

  const math::Basis ring_basis =
      math::make_basis(math::Quaternion(), math::Vector(0, 0, 1));
  check(
      "ring",
      [&](auto &pipeline, Canvas &canvas) {
        Scan::Ring::draw<W, H, false>(pipeline, canvas, ring_basis, 0.6f, 0.04f,
                                      basis_flat_shader);
      },
      [&](auto &pipeline, Canvas &canvas, auto pull) {
        const SDF::Ring ring(ring_basis, 0.6f, 0.04f);
        Scan::rasterize<W, H, false>(pipeline, canvas, preimage(ring, pull),
                                     basis_flat_shader);
      },
      40);

  const math::Basis star_basis =
      math::make_basis(math::Quaternion(), math::Vector(1, 0, 0));
  const auto star_frame = math::get_antipode(star_basis, 0.2f);
  const SDF::Star star(star_frame.first, star_frame.second, 5, 0.0f, false);
  check(
      "star",
      [&](auto &pipeline, Canvas &canvas) {
        Scan::Star::draw<W, H>(pipeline, canvas, star_basis, 0.2f, 5,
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
  check(
      "mesh",
      [&](auto &pipeline, Canvas &canvas) {
        Scan::Mesh::draw<W, H>(pipeline, canvas, mesh, basis_face_shader,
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
          const auto shader = [i](const math::Vector &p, Fragment &f) {
            f.v2 = static_cast<float>(i);
            basis_face_shader(p, f);
          };
          Scan::rasterize<W, H>(pipeline, canvas, preimage(face, pull), shader);
        }
      },
      1000);

  constexpr int N = 3;
  SDF::Ring group[N];
  for (int s = 0; s < N; ++s)
    group[s] = SDF::Ring(
        math::make_basis(math::make_rotation(math::X_AXIS, 0.15f * s),
                         math::Vector(0.77f, 0.0f, -0.6f).normalized()),
        0.35f, 0.05f);
  check(
      "ring group",
      [&](auto &pipeline, Canvas &canvas) {
        Scan::RingGroup::draw<W, H>(pipeline, canvas, group, N,
                                    basis_group_shader);
      },
      [&](auto &pipeline, Canvas &canvas, auto pull) {
        for (int s = 0; s < N; ++s) {
          const auto slot = [s](const math::Vector &p, Fragment &f) {
            basis_group_shader(s, p, f);
          };
          Scan::rasterize<W, H>(pipeline, canvas, preimage(group[s], pull),
                                slot);
        }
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

  {
    // A footprint's contour lies where its taps' field changes sign, which
    // stretch does not move; thresholded taps may flip on rounding-level
    // field differences.
    HS_CONTEXT("four stroke");
    const auto base = [](const math::Vector &, Fragment &f) {
      f.color = Color4(Pixel(50000, 20000, 9000), 1.0f);
    };
    const Scan::FourStrokeMaterial material{{.heading = 37.f}, base};
    const math::Basis basis =
        math::make_basis(math::Quaternion(), math::Vector(1, 0, 0));
    const std::vector<Pixel> actual = render_mobius_frames<W, H>(
        start, end, [&](auto &pipeline, Canvas &canvas) {
          Scan::Star::draw<W, H>(pipeline, canvas, basis, 0.3f, 5, material);
        });
    const auto res = math::get_antipode(basis, 0.3f);
    const SDF::Star star(res.first, res.second, 5, 0.0f, false);
    const std::vector<Pixel> expected = render_state_oracle<W, H>(
        [&](Pipeline<W, H> &pipeline, Canvas &canvas, float u) {
          Scan::rasterize<W, H>(
              pipeline, canvas,
              preimage<false>(star, mobius_pull(arc.sample(u))), material);
        });
    int worst = 0, flipped = 0, lit = 0;
    for (size_t i = 0; i < expected.size(); ++i) {
      const int error = std::abs(int(actual[i].r) - expected[i].r);
      worst = std::max(worst, error);
      flipped += error > 16;
      lit += !is_black(expected[i]);
    }
    HS_EXPECT_GT(lit, 20);
    HS_EXPECT_LE(worst, 50000 / FourStroke::TAPS + 16);
    HS_EXPECT_LT(flipped, lit / 10);
  }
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
  const math::MobiusParams start(1.0f, 0.0f, 0.1f, 0.0f, 0.0f, 0.1f, 1.0f,
                                 0.0f);
  const math::MobiusParams end(1.15f, 0.2f, 0.15f, -0.1f, 0.05f, 0.15f, 0.95f,
                               0.05f);
  const math::MobiusArc arc(start, end);
  const SDF::Torus torus{0.35f, 0.16f};
  const math::Vector anchor = math::Vector(0.3f, 0.4f, 0.85f).normalized();
  const math::Quaternion spin =
      math::make_rotation(math::Vector(1.0f, 0.2f, 0.1f).normalized(), 0.6f);
  const auto shade = [](const math::Vector &, Fragment &f) {
    f.color = Color4(Pixel(41000, 23000, 7000), 1.0f);
  };
  auto columns = std::make_unique<Scan::VolumeColumns<W>>();
  for (int c = 0; c < W / 2; ++c)
    columns->set(c, anchor, spin);
  const auto draw = [&](auto &pipeline, Canvas &canvas) {
    Scan::TransformedVolume volume(torus, anchor, spin);
    Scan::Volume::draw<W, H>(pipeline, canvas, anchor, 0.55f, volume, shade, 32,
                             0.02f, *columns);
  };
  const std::vector<Pixel> actual =
      render_mobius_frames<W, H>(start, end, draw);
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

/**
 * @brief Scans through World::Orient or World::Replicate before a stretching
 *        World::Mobius pull each pixel back through the Mobius inverse, then
 *        each copy's rotation.
 */
inline void test_scan_walkers_compose_mobius_with_rigid_stages() {
  constexpr int W = 96, H = 48;
  const ScopedPoleLod lod(0.0f);
  const ScopedTemporalSampling frame_time(false);
  math::MobiusParams stretch(1.3f, 0.2f, 0.25f, -0.1f, 0.15f, 0.3f, 0.9f, 0.0f);
  const auto mobius = mobius_pull(stretch);
  constexpr int N = 2;
  SDF::Ring group[N];
  for (int s = 0; s < N; ++s)
    group[s] = SDF::Ring(
        math::make_basis(math::make_rotation(math::X_AXIS, 0.2f * s),
                         math::Vector(0.77f, 0.3f, -0.6f).normalized()),
        0.3f, 0.05f);
  const math::Basis star_basis = math::make_basis(
      math::Quaternion(), math::Vector(-0.3f, 0.5f, 0.8f).normalized());
  const auto res = math::get_antipode(star_basis, 0.2f);
  const SDF::Star star(res.first, res.second, 5, 0.0f, false);
  const auto draw = [&](auto &pipeline, Canvas &canvas) {
    Scan::RingGroup::draw<W, H>(pipeline, canvas, group, N, basis_group_shader);
    Scan::Star::draw<W, H>(pipeline, canvas, star_basis, 0.2f, 5,
                           basis_flat_shader);
  };
  const auto group_reference = [&](Pipeline<W, H> &pipeline, Canvas &canvas,
                                   auto pull) {
    for (int s = 0; s < N; ++s) {
      const auto slot = [s](const math::Vector &p, Fragment &f) {
        basis_group_shader(s, p, f);
      };
      Scan::rasterize<W, H>(pipeline, canvas, preimage(group[s], pull), slot);
    }
  };
  const auto star_reference = [&](Pipeline<W, H> &pipeline, Canvas &canvas,
                                  auto pull) {
    Scan::rasterize<W, H>(pipeline, canvas, preimage(star, pull),
                          basis_flat_shader);
  };

  const math::Quaternion turn =
      math::make_rotation(math::Vector(0.2f, 1.0f, 0.1f).normalized(), 0.7f);
  math::Orientation<> fixed(turn);
  Pipeline<W, H, Filter::World::Orient, Filter::World::Mobius> chained(fixed,
                                                                       stretch);
  HS_EXPECT_GT(expect_factored_tolerance<W>(
                   "orient then mobius", render_through<W, H>(chained, draw),
                   render_stub_frame<W, H>(
                       [&](Pipeline<W, H> &pipeline, Canvas &canvas) {
                         const auto pull = [&](const math::Vector &q) {
                           return math::rotate(mobius(q), turn.conjugate());
                         };
                         group_reference(pipeline, canvas, pull);
                         star_reference(pipeline, canvas, pull);
                       })),
               100);

  constexpr int COPIES = 3;
  Pipeline<W, H, Filter::World::Replicate<W>, Filter::World::Mobius> replicated(
      COPIES, stretch);
  HS_EXPECT_GT(expect_factored_tolerance<W>(
                   "replicate then mobius",
                   render_through<W, H>(replicated, draw),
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
                           group_reference(pipeline, canvas, pull(k));
                         for (int k = 0; k < COPIES; ++k)
                           star_reference(pipeline, canvas, pull(k));
                       })),
               200);
}

/**
 * @brief Clipped segments of a rotated-basis scan reproduce the single-engine
 *        frame, across both arm boundaries, and motionless and fidelity-off
 *        frames keep the fixed meridian.
 */
inline void test_column_basis_segments_and_endpoints() {
  constexpr int W = 96, H = 48;
  const ScopedPoleLod lod(0.0f);
  const BasisMotion motion = tilted_motion();
  const auto ring = [](Pipeline<W, H> &pipeline, Canvas &canvas,
                       const math::Quaternion &q) {
    Scan::Ring::draw<W, H, false>(
        pipeline, canvas, math::make_basis(q, math::Vector(0.2f, 0.1f, 1)),
        0.9f, 0.05f, basis_flat_shader);
  };
  const std::vector<Pixel> whole = render_column_basis<W, H>(motion, ring);
  int compared = 0;
  for (const BasisClip clip : {BasisClip{0, 20, 4}, BasisClip{20, 52, 4},
                               BasisClip{52, 96, 4}, BasisClip{40, 56, 0}}) {
    const std::vector<Pixel> part =
        render_column_basis<W, H>(motion, ring, clip);
    for (int y = 0; y < H; ++y)
      for (int x = clip.x0; x < clip.x1; ++x) {
        const size_t i = static_cast<size_t>(y) * W + x;
        HS_EXPECT_EQ(part[i], whole[i]);
        compared += !is_black(whole[i]);
      }
  }
  HS_EXPECT_GT(compared, 100);

  const auto fixed = [&](const math::Quaternion &q) {
    return render_stub_frame<W, H>(
        [&](Pipeline<W, H> &pipeline, Canvas &canvas) {
          ring(pipeline, canvas, q);
        });
  };
  auto basis = std::make_unique<Scan::ColumnBasisTable<W, H>>();
  const Scan::ColumnBasis off = [&] {
    const ScopedTemporalSampling sampling(false);
    return basis->prepare(motion.previous, motion.current);
  }();
  HS_EXPECT_TRUE(off.azimuth == nullptr);
  HS_EXPECT_TRUE(basis->prepare(motion.current, motion.current).azimuth ==
                 nullptr);
  const std::vector<Pixel> drawn =
      render_stub_frame<W, H>([&](auto &pipeline, Canvas &canvas) {
        Scan::ColumnBasisScope scope(canvas, off);
        ring(pipeline, canvas, motion.current);
      });
  HS_EXPECT_TRUE(drawn == fixed(motion.current));
  HS_EXPECT_TRUE(whole != fixed(motion.current));
}

/**
 * @brief Builds a fan of small triangles around a centre direction.
 * @param mesh Destination mesh.
 * @param arena Arena backing its arrays.
 * @param centre Fan centre, unit length.
 * @param radius Angular radius of the rim (radians).
 */
inline void build_basis_fan(MeshState &mesh, Arena &arena,
                            const math::Vector &centre, float radius) {
  constexpr int RIM = 6;
  const math::Basis frame = math::make_basis(math::Quaternion(), centre);
  std::array<math::Vector, RIM + 1> vertices;
  vertices[0] = centre;
  std::array<uint8_t, RIM> counts;
  std::array<uint16_t, 3 * RIM> indices;
  for (int i = 0; i < RIM; ++i) {
    const float azimuth = math::TWO_PI_F * i / RIM;
    vertices[i + 1] =
        (centre * cosf(radius) +
         (frame.u * cosf(azimuth) + frame.w * sinf(azimuth)) * sinf(radius))
            .normalized();
    counts[i] = 3;
    indices[3 * i] = 0;
    indices[3 * i + 1] = static_cast<uint16_t>(1 + i);
    indices[3 * i + 2] = static_cast<uint16_t>(1 + (i + 1) % RIM);
  }
  build_meshstate(mesh, arena, vertices, counts, indices);
}

/**
 * @brief Pole-LOD blocks under a rotated basis settle only across rotations
 *        their slack covers.
 * @tparam W Canvas width.
 * @tparam H Canvas height.
 */
template <int W, int H> inline void check_column_basis_blocks() {
  HS_CONTEXT("width", static_cast<long long>(W));
  const ScopedPoleLod lod(0.4f);
  const math::Quaternion previous = math::make_rotation(math::X_AXIS, -0.3f);
  const BasisMotion motion{previous, math::Quaternion()};
  ScratchScope scope(scratch_arena_a);
  MeshState mesh;
  const math::Vector centre = math::Vector(0.05f, 1.0f, 0.08f).normalized();
  build_basis_fan(mesh, scratch_arena_a, centre, 0.12f);
  std::vector<math::Vector> base(mesh.vertices.begin(), mesh.vertices.end());
  const auto fan = [&](Pipeline<W, H> &pipeline, Canvas &canvas,
                       const math::Quaternion &q) {
    for (size_t i = 0; i < base.size(); ++i)
      mesh.vertices[i] = math::rotate(base[i], q);
    Scan::Mesh::draw<W, H>(pipeline, canvas, mesh, basis_face_shader,
                           scratch_arena_b);
  };
  const std::vector<Pixel> decimated = render_column_basis<W, H>(motion, fan);
  std::vector<Pixel> exact;
  {
    const ScopedPoleLod off(0.0f);
    exact = render_column_oracle<W, H>(motion, fan);
  }
  HS_EXPECT_GT(expect_factored_tolerance<W>("pole-LOD mesh", decimated, exact),
               100);

  const math::Vector dot = math::Vector(-0.2f, 1.0f, 0.1f).normalized();
  const auto polar = [&](Pipeline<W, H> &pipeline, Canvas &canvas,
                         const math::Quaternion &q) {
    Scan::Star::draw<W, H, false>(pipeline, canvas, math::make_basis(q, centre),
                                  0.1f, 5, basis_flat_shader);
    Scan::Point::draw<W, H>(pipeline, canvas, math::rotate(dot, q), 0.05f,
                            basis_flat_shader);
  };
  const std::vector<Pixel> decimated_shapes =
      render_column_basis<W, H>(motion, polar);
  std::vector<Pixel> exact_shapes;
  {
    const ScopedPoleLod off(0.0f);
    exact_shapes = render_column_oracle<W, H>(motion, polar);
  }
  HS_EXPECT_GT(expect_factored_tolerance<W>("pole-LOD shapes", decimated_shapes,
                                            exact_shapes),
               100);
}

/**
 * @brief Pole-LOD blocks under a rotated basis settle only across rotations
 *        their slack covers, at both test widths.
 */
inline void test_column_basis_blocks_cover_their_rotation() {
  check_column_basis_blocks<96, 48>();
  check_column_basis_blocks<288, 144>();
}

/** @brief Time-aware shader that can overwrite its input registers. */
struct ClobberingColumnShader {
  bool clobber = false;          ///< Overwrite the registers after shading.
  int *repeats = nullptr;        ///< Counts one direction shaded at two times.
  math::Vector last{2.0f, 0, 0}; ///< Direction of the previous call.
  float last_time = -1.0f;       ///< Sweep fraction of the previous call.

  /**
   * @brief Shades from the edge register and the sweep fraction.
   * @param p Shaded direction.
   * @param f Fragment whose `v1` is read and whose colour is written.
   * @param u Sweep fraction of the shaded column.
   */
  void operator()(const math::Vector &p, Fragment &f, float u) {
    const float edge = hs::clamp(f.v1 * 4.0f, -1.0f, 1.0f);
    f.color = Color4(Pixel(static_cast<uint16_t>(30000 + 25000 * edge),
                           static_cast<uint16_t>(60000 * u), 12000),
                     1.0f);
    *repeats +=
        p.x == last.x && p.y == last.y && p.z == last.z && u != last_time;
    last = p;
    last_time = u;
    if (clobber) {
      f.v0 = f.v1 = f.v3 = f.size = 1.0f;
      f.age = 3.0f;
    }
  }

  /**
   * @brief Shades at the current endpoint.
   * @param p Shaded direction.
   * @param f Fragment whose `v1` is read and whose colour is written.
   */
  void operator()(const math::Vector &p, Fragment &f) { (*this)(p, f, 1.0f); }
};

/**
 * @brief A time-aware solid shader's writes to its input registers never
 *        reach another column of a pole-LOD block shaded per column.
 */
inline void test_column_shader_inputs_reload_per_column() {
  constexpr int W = 288, H = 144;
  const ScopedPoleLod lod(1.0f);
  const BasisMotion motion{math::make_rotation(math::X_AXIS, -0.05f),
                           math::Quaternion()};
  const math::Vector centre(sinf(0.5f), cosf(0.5f), 0.0f);
  ScratchScope scope(scratch_arena_a);
  MeshState mesh;
  build_basis_fan(mesh, scratch_arena_a, centre, 0.35f);
  std::vector<math::Vector> base(mesh.vertices.begin(), mesh.vertices.end());
  const auto frame = [&](bool on_mesh, bool clobber, int &repeats) {
    return render_column_basis<W, H>(motion, [&](Pipeline<W, H> &pipeline,
                                                 Canvas &canvas,
                                                 const math::Quaternion &q) {
      ClobberingColumnShader shader{clobber, &repeats};
      if (on_mesh) {
        for (size_t i = 0; i < base.size(); ++i)
          mesh.vertices[i] = math::rotate(base[i], q);
        auto setup = [](size_t, float) {};
        Scan::Mesh::draw_specialized<W, H>(pipeline, canvas, mesh, shader,
                                           scratch_arena_b, nullptr, setup);
      } else {
        const auto antipode =
            math::get_antipode(math::make_basis(q, centre), 0.35f);
        const SDF::Star star(antipode.first, antipode.second, 5, 0.0f, false);
        Scan::rasterize<W, H>(pipeline, canvas, star, TimedShaderRef(shader));
      }
    });
  };
  for (const bool on_mesh : {true, false}) {
    const char *label = on_mesh ? "mesh" : "star";
    HS_CONTEXT(label);
    int repeats = 0;
    const std::vector<Pixel> kept = frame(on_mesh, false, repeats);
    HS_EXPECT_GT(repeats, 0);
    int clobbered_repeats = 0;
    const std::vector<Pixel> clobbered =
        frame(on_mesh, true, clobbered_repeats);
    HS_EXPECT_GT(expect_frames_within(label, clobbered, kept, 0), 1000);
  }
}

/** @brief Shape bounded by its swept proxy.
 * @tparam Shape Shape providing a swept proxy. */
template <typename Shape> struct SweptOnly : Shape {
  /** @brief Wraps a shape.
   * @param shape Shape to wrap. */
  explicit SweptOnly(const Shape &shape) : Shape(shape) {}

  /** @brief Wraps the shape's swept proxy.
   * @param arc Sweep arc in radians.
   * @return Swept proxy with the same shape interface. */
  SweptOnly swept(float arc) const { return SweptOnly(Shape::swept(arc)); }

  void moved() const = delete;
};

/** @brief Fibonacci-distributed bases for lit-cap fixtures.
 * @param count Number of bases.
 * @return Distributed shape bases. */
inline std::vector<math::Basis> lit_cap_bases(int count) {
  std::vector<math::Basis> bases;
  for (int i = 0; i < count; ++i)
    bases.push_back(
        math::make_basis(math::Quaternion(), math::fib_spiral(count, 0.5f, i)));
  return bases;
}

/** @brief Draws the lit-cap star and disc fixture.
 * @param pipeline Raster pipeline.
 * @param canvas Target canvas.
 * @param bases Shape bases.
 * @param placement Fixture rotation.
 * @param lit Selects lit caps or swept bounds. */
template <int W, int H>
inline void draw_lit_cap_shapes(Pipeline<W, H> &pipeline, Canvas &canvas,
                                const std::vector<math::Basis> &bases,
                                const math::Quaternion &placement, bool lit) {
  const auto place = [&](const math::Basis &b) {
    return math::rotate(b, placement);
  };
  for (size_t i = 0; i < bases.size(); ++i) {
    const auto star_basis = math::get_antipode(place(bases[i]), 0.04f);
    const SDF::Star star(star_basis.first, star_basis.second, 5, 0.0f);
    const SDF::Ring disc(place(bases[(i * 7) % bases.size()]), 0.0f, 0.03f);
    if (lit) {
      Scan::rasterize<W, H, false>(pipeline, canvas, star, basis_flat_shader);
      Scan::rasterize<W, H, false>(pipeline, canvas, disc, basis_flat_shader);
    } else {
      Scan::rasterize<W, H, false>(pipeline, canvas, SweptOnly(star),
                                   basis_flat_shader);
      Scan::rasterize<W, H, false>(pipeline, canvas, SweptOnly(disc),
                                   basis_flat_shader);
    }
  }
}

/**
 * @brief Small stars and discs bounded by caps re-centred at their columns'
 *        sweep time draw the frame their whole-frame swept bounds draw.
 * @tparam W Canvas width.
 * @tparam H Canvas height.
 * @param angle Frame rotation (radians); every cap re-centres within half of
 *        it, and below 0.1 two in three within a quarter.
 */
template <int W, int H> inline void check_lit_caps(float angle) {
  HS_CONTEXT(W == 96 ? "lit caps 96" : "lit caps 288");
  HS_CONTEXT("angle milliradians", static_cast<int>(angle * 1000.0f));
  const ScopedPoleLod lod(0.0f);
  const BasisMotion motion = tilted_motion(angle);
  constexpr int SHAPES = 160;
  const auto bases = lit_cap_bases(SHAPES);
  const auto draw = [&](bool moved) {
    return render_column_basis<W, H>(motion, [&](Pipeline<W, H> &pipeline,
                                                 Canvas &canvas,
                                                 const math::Quaternion &) {
      draw_lit_cap_shapes<W, H>(pipeline, canvas, bases, math::Quaternion(),
                                moved);
    });
  };
  const std::vector<Pixel> lit = draw(true);
  const std::vector<Pixel> swept = draw(false);
  HS_EXPECT_GT(expect_frames_within("lit caps", lit, swept, 0), 4 * SHAPES);

  auto basis = std::make_unique<Scan::ColumnBasisTable<W, H>>();
  const Scan::ColumnBasis time =
      basis->prepare(motion.previous, motion.current);
  int tight = 0;
  for (const math::Basis &b : bases) {
    Scan::LitCap cap;
    HS_EXPECT_TRUE((Scan::lit_cap<W, H>(b.v, 0.03f, time, cap)));
    HS_EXPECT_LE(cap.arc, 0.5f * time.sweep_arc + 0.01f);
    tight += cap.arc < 0.25f * time.sweep_arc;
  }
  if (angle < 0.1f)
    HS_EXPECT_GT(tight, SHAPES * 2 / 3);
}

/**
 * @brief Re-centred caps keep every pixel the swept bounds draw, at both test
 *        widths.
 */
inline void test_lit_caps_keep_swept_frames() {
  for (const float angle : {0.35f, 0.05f}) {
    check_lit_caps<96, 48>(angle);
    check_lit_caps<288, 144>(angle);
  }
}

/**
 * @brief A column-time scan over a shape's swept() proxy visits every pixel
 *        the shape lights at its column's rotation, and fewer than whole rows.
 * @tparam W Canvas width.
 * @tparam H Canvas height.
 * @tparam ShapeT SDF::SweptBounded shape.
 * @param label Shape named in failure context.
 * @param shape Shape at the current endpoint.
 * @param time Column-time state with a rotated basis.
 */
template <int W, int H, typename ShapeT>
inline void check_swept_proxy_covers(const char *label, const ShapeT &shape,
                                     const Scan::ColumnBasis &time) {
  HS_CONTEXT(label);
  const ScopedPoleLod lod(0.0f);
  const auto proxy = shape.swept(time.sweep_arc);
  std::vector<uint8_t> visited(static_cast<size_t>(W) * H, 0);
  const SDF::Bounds rows = proxy.template get_vertical_bounds<H>();
  Scan::scan_region_column_time<W, H>(
      std::max(0, rows.y_min), std::min(H - 1, rows.y_max),
      [&](int y, auto &&out) {
        return proxy.template get_horizontal_intervals<W, H>(y, out);
      },
      [&](int x, int y, const math::Vector &, int) {
        visited[static_cast<size_t>(y) * W + x] = 1;
        return 1;
      },
      {}, time);
  constexpr float THRESHOLD = ShapeT::is_solid ? 2.0f * math::PI_F / W : 0.0f;
  int lit = 0, missed = 0, scanned = 0;
  for (int y = 0; y < H; ++y)
    for (int x = 0; x < W; ++x) {
      const bool seen = visited[static_cast<size_t>(y) * W + x] != 0;
      scanned += seen;
      const math::Vector p = Scan::rotated_direction<W>(
          time.azimuth, time.up, x, math::TrigLUT<W, H>::sin_phi[y],
          math::TrigLUT<W, H>::cos_phi[y]);
      SDF::DistanceResult result;
      shape.template distance<false>(p, result);
      if (result.dist < THRESHOLD) {
        ++lit;
        missed += !seen;
      }
    }
  const SDF::Bounds whole = Scan::swept_rows<H>(
      shape.template get_vertical_bounds<H>(), time.sweep_arc);
  HS_EXPECT_EQ(missed, 0);
  HS_EXPECT_GT(lit, 20);
  HS_EXPECT_LT(scanned, (whole.y_max - whole.y_min + 1) * W);
}

/**
 * @brief Distorted rings, lines and CSG compositions bound their column-time
 *        scans by swept proxies that keep every lit pixel.
 * @tparam W Canvas width.
 * @tparam H Canvas height.
 * @param motion Frame endpoints, turning at least 0.25 rad.
 */
template <int W, int H>
inline void check_swept_proxies(const BasisMotion &motion) {
  HS_CONTEXT(W == 96 ? "swept proxies 96" : "swept proxies 288");
  if (!math::TrigLUT<W, H>::initialized)
    math::TrigLUT<W, H>::init();
  auto basis = std::make_unique<Scan::ColumnBasisTable<W, H>>();
  const Scan::ColumnBasis time =
      basis->prepare(motion.previous, motion.current);
  HS_EXPECT_GT(time.sweep_arc, 0.25f);

  const math::Basis tilted = math::make_basis(
      math::Quaternion(), math::Vector(0.4f, 0.5f, 0.75f).normalized());
  const ScalarFn wave = [](float t) {
    return 0.08f * sinf(3.0f * math::TWO_PI_F * t);
  };
  const SDF::DistortedRing wavy(tilted, 0.5f, 0.03f, wave, 0.08f, 0.0f);
  check_swept_proxy_covers<W, H>("distorted ring", wavy, time);

  float knots[24];
  for (int k = 0; k < 24; ++k)
    knots[k] = 0.06f * sinf(2.0f * math::TWO_PI_F * k / 24.0f) - 0.02f;
  SDF::KnotPrefilter prefilter;
  const SDF::DistortedRing knotted(tilted, 0.7f, 0.025f, knots, 24, 0.0f,
                                   prefilter);
  check_swept_proxy_covers<W, H>("knot ring", knotted, time);

  const SDF::FlatDistortedRing flat(tilted, 0.3f, 0.03f);
  check_swept_proxy_covers<W, H>("flat ring", flat, time);

  const SDF::Line line(math::Vector(0.8f, 0.3f, 0.2f).normalized(),
                       math::Vector(0.1f, 0.4f, 0.9f).normalized(), 0.05f);
  check_swept_proxy_covers<W, H>("line", line, time);

  const SDF::Ring ring(tilted, 0.4f, 0.03f);
  const math::Basis star_basis = math::make_basis(
      math::Quaternion(), math::Vector(0.9f, 0.25f, 0.3f).normalized());
  const SDF::Star star(star_basis, 0.25f, 5, 0.0f);
  const SDF::Star small(star_basis, 0.12f, 4, 0.0f);
  const SDF::PlanarPolygon square(star_basis, 0.2f, 4, 0.0f);
  const SDF::PlanarPolygon apart(tilted, 0.15f, 4, 0.0f);
  check_swept_proxy_covers<W, H>("union", SDF::Union(ring, line), time);
  check_swept_proxy_covers<W, H>("smooth union",
                                 SDF::SmoothUnion(star, apart, 0.05f), time);
  check_swept_proxy_covers<W, H>("intersection",
                                 SDF::Intersection(small, square), time);
  check_swept_proxy_covers<W, H>("subtract", SDF::Subtract(star, small), time);
  const SDF::Union<SDF::Ring, SDF::Line> inner(ring, line);
  check_swept_proxy_covers<W, H>("nested union", SDF::Union(inner, flat), time);
  const math::Basis petal = math::make_basis(
      math::Quaternion(), math::Vector(0.9f, 0.35f, 0.0f).normalized());
  const SDF::Star seed(petal, 0.1f, 5, 0.0f);
  check_swept_proxy_covers<W, H>("repeat", SDF::AngularRepeat(seed, 6), time);
}

/**
 * @brief Swept proxies keep every lit pixel of distorted rings, lines and CSG
 *        compositions, at both test widths.
 */
inline void test_swept_proxies_keep_lit_pixels() {
  const BasisMotion tilt{math::Quaternion(),
                         math::make_rotation(math::X_AXIS, 0.3f)};
  int index = 0;
  for (const BasisMotion &motion : {tilted_motion(0.3f), tilt}) {
    HS_CONTEXT("motion", index++);
    check_swept_proxies<96, 48>(motion);
    check_swept_proxies<288, 144>(motion);
  }
}

/**
 * @brief Spacetime::rotate_by() turns a direction as the exact rotation does,
 *        short or long, and a drifting shape's column entries follow it.
 */
inline void test_rotate_by_matches_exact_rotation() {
  const math::Vector axis = math::Vector(0.3f, -0.7f, 0.5f).normalized();
  const math::Vector p = math::Vector(0.8f, 0.1f, -0.6f).normalized();
  for (const float angle : {0.0f, 0.1f, 0.25f, 0.26f, 0.9f, 2.0f, 3.1f}) {
    HS_CONTEXT("angle milliradians", static_cast<int>(angle * 1000.0f));
    HS_EXPECT_VEC(Spacetime::rotate_by(p, axis * angle),
                  math::rotate(p, math::make_rotation(axis, angle)), 2e-6f);
  }
  constexpr int W = 96, H = 48;
  auto basis = std::make_unique<Scan::ColumnBasisTable<W, H>>();
  const BasisMotion motion = tilted_motion(0.2f);
  Scan::ColumnBasis time = basis->prepare(motion.previous, motion.current);
  time.drift = axis * 1.4f;
  ScratchScope scope(scratch_arena_a);
  Scan::DriftColumns<W> drifted(scratch_arena_a, time);
  for (int c = 0; c < W / 2; c += 7) {
    drifted.reach(c);
    const math::Quaternion rest = math::make_rotation(
        axis, 1.4f * (1.0f - Spacetime::SamplingSurface<W>::time(c)));
    HS_EXPECT_VEC(drifted.view.azimuth[c], math::rotate(time.azimuth[c], rest),
                  2e-6f);
    HS_EXPECT_VEC(drifted.view.up[c], math::rotate(time.up[c], rest), 2e-6f);
  }
}

/**
 * @brief A cap ruled out by the swept clip test lights no pixel of that clip
 * under the frame's rotation.
 * @tparam W Canvas width.
 * @tparam H Canvas height.
 */
template <int W, int H> inline void check_swept_cap_clip() {
  HS_CONTEXT("cap clip", W, H);
  const ScopedPoleLod lod(0.0f);
  const BasisMotion motion = tilted_motion(0.2f);
  auto basis = std::make_unique<Scan::ColumnBasisTable<W, H>>();
  const Scan::ColumnBasis time =
      basis->prepare(motion.previous, motion.current);
  struct Band {
    int y0, y1, x0, x1;
  };
  const Band BANDS[] = {{0, H / 2, 0, W / 2},
                        {0, H / 2, W / 2, W},
                        {H / 2, H, 0, W / 2},
                        {H / 2, H, W / 2, W},
                        {H / 3, H / 3 + 2, W / 3, W / 3 + 3}};
  constexpr int SHAPES = 48;
  int ruled_out = 0;
  for (int i = 0; i < SHAPES; ++i) {
    HS_CONTEXT("shape", i);
    const math::Basis b =
        math::make_basis(math::Quaternion(), math::fib_spiral(SHAPES, 0.5f, i));
    const auto star_basis = math::get_antipode(b, 0.06f);
    const SDF::Star star(star_basis.first, star_basis.second, 5, 0.0f);
    const SDF::Ring disc(b, 0.0f, 0.05f);
    const auto check = [&](const auto &shape) {
      math::Vector axis;
      float radius = 0.0f;
      HS_EXPECT_TRUE(shape.bounding_cap(axis, radius));
      const std::vector<Pixel> lit = render_column_basis<W, H>(
          motion, [&](Pipeline<W, H> &pipeline, Canvas &canvas,
                      const math::Quaternion &) {
            Scan::rasterize<W, H, false>(pipeline, canvas, shape,
                                         basis_flat_shader);
          });
      for (const Band &band : BANDS) {
        hs_test::StubEffect fx(W, H);
        fx.set_clip(band.y0, band.y1, band.x0, band.x1);
        const ClipRegion &cr = fx.clip();
        const auto xc = cr.x_clip();
        bool reaches = false;
        for (int y = cr.render_y_start(); y < cr.render_y_end(); ++y)
          for (int x = 0; x < W; ++x)
            reaches |= !xc.clipped(x) &&
                       !is_black(lit[static_cast<size_t>(y) * W + x]);
        const bool meets = Plot::swept_cap_may_touch_clip<W, H>(
            cr, axis, radius, time.sweep_arc);
        const auto cap =
            Plot::make_swept_cap_clip<W, H>(cr, radius, time.sweep_arc);
        HS_EXPECT_EQ(meets, Plot::cap_may_touch_clip<H>(cap, axis));
        const auto center = Plot::make_cap_center(cr, axis);
        HS_EXPECT_EQ(meets, (Plot::swept_cap_may_touch_clip<W, H>(
                                cr, center, radius, time.sweep_arc)));
        if (reaches)
          HS_EXPECT_TRUE(meets);
        ruled_out += !meets;
      }
    };
    check(star);
    check(disc);
  }
  HS_EXPECT_GT(ruled_out, SHAPES);
}

/** @brief Moved shape intervals cover their current center azimuth. */
inline void test_moved_proxy_intervals_follow_centre() {
  constexpr int W = 288, H = 144;
  const auto check = [](const auto &shape) {
    const auto proxy =
        shape.moved(math::Vector(0.0f, cosf(0.5f), sinf(0.5f)), 0.0f);
    bool covered = false;
    for (int y = 0; y < H; ++y)
      proxy.template get_horizontal_intervals<W, H>(y, [&](float lo, float hi) {
        covered |= lo <= W / 4.0f && hi >= W / 4.0f;
      });
    HS_EXPECT_TRUE(covered);
  };
  const auto basis = math::make_basis(math::Quaternion(), math::Y_AXIS);
  check(SDF::Ring(basis, 0.2f, 0.03f));
  const auto star_basis = math::get_antipode(basis, 0.2f);
  check(SDF::Star(star_basis.first, star_basis.second, 5, 0.0f));
}

/** @brief Swept cap culling keeps every clip a swept star or disc lights. */
inline void test_swept_cap_clip_keeps_lit_clips() {
  check_swept_cap_clip<96, 20>();
  check_swept_cap_clip<96, 48>();
  check_swept_cap_clip<288, 144>();
}

/**
 * @brief A disc with a birth fraction lights only the columns swept at or
 *        after it, on both arms.
 */
inline void test_point_birth_skips_earlier_columns() {
  constexpr int W = 96, H = 48;
  const math::Vector centre = math::Vector(0.0f, 0.2f, 1.0f).normalized();
  const auto draw = [&](const Scan::ColumnBasis *time) {
    return render_stub_frame<W, H>([&](auto &pipeline, Canvas &canvas) {
      if (time)
        canvas.set_column_basis(time);
      Scan::Point::draw<W, H>(pipeline, canvas, centre, 0.5f,
                              basis_flat_shader);
      Scan::Point::draw<W, H>(pipeline, canvas, -centre, 0.5f,
                              basis_flat_shader);
    });
  };
  const std::vector<Pixel> whole = draw(nullptr);
  Scan::ColumnBasis born;
  born.birth = 0.4f;
  const std::vector<Pixel> cut = draw(&born);
  int before = 0, after = 0;
  for (int y = 0; y < H; ++y)
    for (int x = 0; x < W; ++x) {
      const size_t i = static_cast<size_t>(y) * W + x;
      if (Spacetime::SamplingSurface<W>::time(x) < born.birth) {
        before += !is_black(whole[i]);
        HS_EXPECT_TRUE(is_black(cut[i]));
      } else {
        after += !is_black(whole[i]);
        HS_EXPECT_EQ(cut[i], whole[i]);
      }
    }
  HS_EXPECT_GT(before, 20);
  HS_EXPECT_GT(after, 20);
  HS_EXPECT_EQ(Spacetime::SamplingSurface<W>::first_column_at(0.4f), 20);
  HS_EXPECT_EQ(Spacetime::SamplingSurface<W>::first_column_at(0.0f), 0);
  HS_EXPECT_EQ(Spacetime::SamplingSurface<W>::first_column_at(1.0f), W / 2);
}

/**
 * @brief A volume marched through per-column placements matches the volume
 *        placed at each column's sweep time.
 */
inline void test_volume_columns_match_rotated_placements() {
  constexpr int W = 96, H = 48;
  const SDF::Torus TORUS{0.25f, 0.08f};
  const math::Vector anchor = math::Vector(0.3f, 0.4f, 0.85f).normalized();
  for (float swing : {0.6f, 2.8f}) {
    const BasisMotion camera{math::Quaternion(),
                             math::make_rotation(math::Y_AXIS, swing)};
    const auto spin = [](float u) {
      return math::make_rotation(math::Vector(1.0f, 0.2f, 0.1f).normalized(),
                                 1.2f * u);
    };
    constexpr float BOUNDS = 0.36f;
    const auto shade = [](const math::Vector &, Fragment &f) {
      f.color = Color4(Pixel(41000, 23000, 7000), 1.0f);
    };
    const auto place = [&](float u) {
      const math::Quaternion q =
          math::slerp(camera.previous, camera.current, u).normalized();
      return std::pair{math::rotate(anchor, q), q * spin(u)};
    };

    auto columns = std::make_unique<Scan::VolumeColumns<W>>();
    for (int c = 0; c < W / 2; ++c) {
      const auto [centre, q] = place(Spacetime::SamplingSurface<W>::time(c));
      columns->set(c, centre, q);
    }
    const auto [centre, q] = place(1.0f);
    const std::vector<Pixel> swept =
        render_stub_frame<W, H>([&](auto &pipeline, Canvas &canvas) {
          Scan::TransformedVolume volume(TORUS, centre, q);
          Scan::Volume::draw<W, H>(pipeline, canvas, centre, BOUNDS, volume,
                                   shade, 24, 0.02f, *columns);
        });

    const auto expected =
        render_state_oracle<W, H>([&](auto &pipeline, Canvas &canvas, float u) {
          const auto [at, rotation] = place(u);
          Scan::TransformedVolume volume(TORUS, at, rotation);
          Scan::Volume::draw<W, H>(pipeline, canvas, at, BOUNDS, volume, shade,
                                   24, 0.02f);
        });
    HS_EXPECT_GT(expect_factored_tolerance<W>("volume", swept, expected), 30);
  }
}

/**
 * @brief A ring group with previous axes matches its rings rebuilt about the
 *        axes at each column's sweep time, by the interpolant each slot's turn
 *        bound picks: the normalized chord, or the great-circle arc.
 * @tparam W Canvas width.
 * @tparam H Canvas height.
 * @param turns Per-slot angle between the previous and current axes, slow
 *        slots taking the chord and fast ones the arc.
 * @param diverging Two near-half-turn slots turn to opposite sides.
 */
template <int W, int H>
inline void check_ring_group_previous_axes(std::initializer_list<float> turns,
                                           bool diverging = false) {
  constexpr int N = 3;
  HS_CONTEXT(W == 96 ? "previous axes 96" : "previous axes 288");
  const ScopedPoleLod lod(0.0f);
  math::Vector previous[N], current[N];
  int s = 0;
  for (const float turn : turns) {
    current[s] = math::rotate(math::Vector(0.77f, 0.0f, -0.6f).normalized(),
                              math::make_rotation(math::X_AXIS, 0.3f * s));
    previous[s] = math::rotate(
        current[s], math::make_rotation(
                        math::Vector(0.6f, -0.2f, 0.77f).normalized(), turn));
    if (turn == math::PI_F) {
      previous[s] = math::Y_AXIS;
      current[s] = -math::Y_AXIS;
    }
    ++s;
  }
  if (diverging) {
    for (int index = 0; index < N; ++index) {
      previous[index] = math::X_AXIS;
      current[index] =
          math::Vector(-1.0f, index == 0 ? -0.001f : 0.001f, 0.0f).normalized();
    }
    previous[2] = current[2];
  }
  const auto draw = [&](const math::Vector *axes, const math::Vector *before) {
    return render_stub_frame<W, H>([&](auto &pipeline, Canvas &canvas) {
      SDF::Ring shapes[N];
      for (int s = 0; s < N; ++s)
        shapes[s] = SDF::Ring(math::make_basis(math::Quaternion(), axes[s]),
                              0.4f, 0.05f);
      Scan::RingGroup::draw<W, H>(pipeline, canvas, shapes, N,
                                  basis_group_shader, false, before);
    });
  };
  const std::vector<Pixel> swept = draw(current, previous);
  int arcs = 0;
  const auto expected = column_time_oracle<W, H>([&](float u) {
    math::Vector axes[N];
    for (int s = 0; s < N; ++s) {
      const math::Vector normal = math::cross(previous[s], current[s]);
      const float angle = atan2f(sqrtf(math::dot(normal, normal)),
                                 math::dot(previous[s], current[s]));
      const bool arc = Spacetime::choose_turn_interpolant(
                           angle, Scan::RingGroup::MAX_AXIS_ERROR_PX *
                                      math::RADIANS_PER_COLUMN<W>) ==
                       Spacetime::Interpolant::ARC;
      arcs += arc && u == 0.0f;
      if (math::dot(normal, normal) == 0.0f && arc) {
        const auto half_turn = math::make_rotation(previous[s], current[s]);
        axes[s] = math::rotate(
            previous[s],
            math::make_rotation(half_turn.v.normalized(), u * angle));
        continue;
      }
      axes[s] =
          arc ? math::rotate(previous[s], math::make_rotation(
                                              normal.normalized(), u * angle))
              : (previous[s] + (current[s] - previous[s]) * u).normalized();
    }
    return draw(axes, nullptr);
  });
  HS_EXPECT_GT(expect_factored_tolerance<W>("previous axes", swept, expected),
               100);
  HS_EXPECT_GT(arcs, 0);
  HS_EXPECT_LT(arcs, N);
}

/**
 * @brief The normalized chord of a constant-rate turn stays within
 *        PathBound::normalized_chord_error() of the turn up to a quarter turn.
 */
inline void test_normalized_chord_error_bounds_the_turn() {
  for (int i = 1; i <= 64; ++i) {
    const float angle = 0.5f * math::PI_F * static_cast<float>(i) / 64.0f;
    const double bound =
        Spacetime::PathBound::rotation(angle).normalized_chord_error();
    double worst = 0.0;
    for (int k = 0; k <= 256; ++k) {
      const double u = k / 256.0;
      const double lead =
          std::atan2(u * std::sin(angle), 1.0 - u + u * std::cos(angle));
      worst = std::max(worst, std::fabs(lead - u * angle));
    }
    HS_CONTEXT("angle milliradians", static_cast<int>(angle * 1000.0f));
    HS_EXPECT_LE(worst, bound);
    HS_EXPECT_GE(worst, 0.8 * bound);
  }
}

/**
 * @brief Ring group slots follow their axes' great circles at slow and fast
 *        turns.
 */
inline void test_ring_group_previous_axes_match_column_rings() {
  check_ring_group_previous_axes<96, 48>({0.25f, 0.35f, 0.45f});
  check_ring_group_previous_axes<96, 48>({0.02f, 0.35f, math::PI_F});
  check_ring_group_previous_axes<288, 144>({0.02f, 0.2f, 1.2f});
  check_ring_group_previous_axes<96, 48>({}, true);
}

/** @brief Column row spans contain every sample inside the cosine band. */
inline void test_ring_group_column_rows_cover_band() {
  constexpr int W = 288, H = 144;
  math::TrigLUT<W, H>::init();
  hs::Pcg32 rng(8291u);
  for (int i = 0; i < 2000; ++i) {
    const float a = i == 0 ? 0.0f : hs_test::rand_uniform(rng, -1.0f, 1.0f);
    const float b = i == 0 ? 0.0f : hs_test::rand_uniform(rng, -1.0f, 1.0f);
    const float low = hs_test::rand_uniform(rng, -1.1f, 0.9f);
    const float high = low + hs_test::rand_uniform(rng, 0.001f, 1.0f);
    const auto band = Scan::RingGroup::column_band(a, b, low, high);
    const bool far_arm = (i & 1) != 0;
    const float signed_a = far_arm ? -a : a;
    const auto rows =
        Scan::RingGroup::column_rows<W, H>(a, b, low, high, band, far_arm);
    HS_EXPECT_LE(rows.count, 2);
    for (int span = 0; span < rows.count; ++span) {
      HS_EXPECT_GE(rows.lo[span], 0);
      HS_EXPECT_LT(rows.hi[span], H);
      HS_EXPECT_LE(rows.lo[span], rows.hi[span]);
      for (int y : {rows.lo[span], rows.hi[span]}) {
        const float d = signed_a * math::TrigLUT<W, H>::sin_phi[y] +
                        b * math::TrigLUT<W, H>::cos_phi[y];
        HS_EXPECT_GE(d, low);
        HS_EXPECT_LE(d, high);
      }
      if (span)
        HS_EXPECT_GT(rows.lo[span], rows.hi[span - 1] + 1);
    }
    for (int y = 0; y < H; ++y) {
      const float d = signed_a * math::TrigLUT<W, H>::sin_phi[y] +
                      b * math::TrigLUT<W, H>::cos_phi[y];
      if (d < low || d > high)
        continue;
      bool covered = false;
      for (int span = 0; span < rows.count; ++span)
        covered |= y >= rows.lo[span] && y <= rows.hi[span];
      HS_EXPECT_TRUE(covered);
    }
  }
}

/** @brief Windowed column row spans cover the window as the full spans do. */
inline void test_ring_group_column_rows_window_matches_full() {
  constexpr int W = 288, H = 144;
  math::TrigLUT<W, H>::init();
  hs::Pcg32 rng(5113u);
  int dropped = 0;
  for (int i = 0; i < 2000; ++i) {
    const float a = hs_test::rand_uniform(rng, -1.0f, 1.0f);
    const float b = hs_test::rand_uniform(rng, -1.0f, 1.0f);
    const float low = hs_test::rand_uniform(rng, -1.1f, 0.9f);
    const float high = low + hs_test::rand_uniform(rng, 0.001f, 0.2f);
    const auto band = Scan::RingGroup::column_band(a, b, low, high);
    const bool far_arm = (i & 1) != 0;
    const int y_lo = static_cast<int>(rng() % H);
    const int y_hi =
        y_lo + static_cast<int>(rng() % static_cast<uint32_t>(H - y_lo));
    const auto full =
        Scan::RingGroup::column_rows<W, H>(a, b, low, high, band, far_arm);
    const auto window = Scan::RingGroup::column_rows<W, H>(
        a, b, low, high, band, far_arm, y_lo, y_hi);
    HS_EXPECT_LE(window.count, full.count);
    dropped += full.count - window.count;
    const auto covers = [](const Scan::RingGroup::ColumnRows &rows, int y) {
      bool covered = false;
      for (int span = 0; span < rows.count; ++span)
        covered |= y >= rows.lo[span] && y <= rows.hi[span];
      return covered;
    };
    for (int y = y_lo; y <= y_hi; ++y)
      HS_EXPECT_EQ(covers(window, y), covers(full, y));
  }
  HS_EXPECT_GT(dropped, 0);
}

/**
 * @brief A column basis prepared from an orientation follows its sub-frame
 *        history: each column's entries turn the fixed meridian by the
 *        current pose times the inverse of the history's pose at the
 *        column's sweep time, within the sweep bound.
 */
inline void test_column_basis_follows_history_path() {
  constexpr int W = 288, H = 144, HALF = W / 2;
  math::Orientation<> orientation(math::make_rotation(math::X_AXIS, 0.3f));
  orientation.push(math::make_rotation(math::Y_AXIS, 0.15f) *
                   orientation.get());
  orientation.push(math::make_rotation(math::Z_AXIS, 0.15f) *
                   orientation.get());
  orientation.push(math::make_rotation(math::X_AXIS, -0.15f) *
                   orientation.get());
  ScratchScope scope(scratch_arena_a);
  const Scan::ColumnBasis time =
      Scan::prepare_column_basis<W, H>(scratch_arena_a, orientation);
  HS_EXPECT_TRUE(time.azimuth != nullptr);
  if (!time.azimuth)
    return;
  if (!math::TrigLUT<W, H>::initialized)
    math::TrigLUT<W, H>::init();
  float worst = 0.0f, endpoint = 0.0f, farthest = 0.0f;
  for (int c = 0; c < HALF; ++c) {
    const float u = Spacetime::SamplingSurface<W>::time(c);
    const math::Vector meridian(math::TrigLUT<W, H>::cos_theta(c), 0.0f,
                                math::TrigLUT<W, H>::sin_theta[c]);
    const math::Quaternion delta =
        orientation.get() * orientation.sample(u).conjugate();
    const math::Vector up = math::rotate(math::Y_AXIS, delta);
    worst = fold_worst(worst, (time.up[c] - up).magnitude());
    worst = fold_worst(
        worst, (time.azimuth[c] - math::rotate(meridian, delta)).magnitude());
    const math::Quaternion slerped =
        orientation.get() *
        math::slerp(orientation.get(0), orientation.get(), u).conjugate();
    endpoint =
        fmaxf(endpoint, (math::rotate(math::Y_AXIS, slerped) - up).magnitude());
    farthest =
        fmaxf(farthest,
              2.0f * asinf(fminf(sqrtf(math::dot(delta.v, delta.v)), 1.0f)));
  }
  HS_EXPECT_LT(worst, 2e-6f);
  HS_EXPECT_GT(endpoint, 100.0f * 2e-6f);
  HS_EXPECT_LE(farthest, time.sweep_arc);
}

/**
 * @brief An object-frame walk hands each pixel its center and sub-samples
 *        rotated into the object frame at its column's sweep time, on both
 *        arms, and visits only the columns the render-x window admits.
 */
inline void test_object_column_basis_matches_rotated_meridian() {
  constexpr int W = 32, H = 12, HALF = W / 2;
  const BasisMotion motion = tilted_motion();
  auto basis = std::make_unique<Scan::ObjectBasisTable<W, H>>();
  basis->prepare(motion.previous, motion.current);
  if (!math::TrigLUT<W, H>::initialized)
    math::TrigLUT<W, H>::init();
  for (const Spacetime::TimeWindow window :
       {Spacetime::TimeWindow{}, Spacetime::TimeWindow{3, 9, true}}) {
    HS_CONTEXT("window", window.begin, window.end);
    hs_test::StubEffect fx(W, H);
    std::vector<int> visits(static_cast<size_t>(W) * H, 0);
    float worst = 0.0f;
    {
      Canvas canvas(fx);
      std::optional<TimeWindowScope> scope;
      if (window.active)
        scope.emplace(canvas, window.begin, window.end);
      int y = -1, last = W;
      Scan::Shader::walk_object_grid<W, H>(
          canvas, *basis,
          [&](const math::Vector &center, const Scan::ObjectColumn &column,
              const auto &grid, int x) {
            y += x <= last;
            last = x;
            ++visits[static_cast<size_t>(y) * W + x];
            const math::Quaternion inverse =
                math::slerp(motion.previous, motion.current,
                            Spacetime::SamplingSurface<W>::time(x))
                    .normalized()
                    .conjugate();
            const float sp = math::TrigLUT<W, H>::sin_phi[y];
            const float cp = math::TrigLUT<W, H>::cos_phi[y];
            const math::Vector meridian(sp * math::TrigLUT<W, H>::cos_theta(x),
                                        cp,
                                        sp * math::TrigLUT<W, H>::sin_theta[x]);
            const auto compare = [&](const math::Vector &a,
                                     const math::Vector &b) {
              worst = fold_worst(worst, std::fabs(a.x - b.x));
              worst = fold_worst(worst, std::fabs(a.y - b.y));
              worst = fold_worst(worst, std::fabs(a.z - b.z));
            };
            compare(center, math::rotate(meridian, inverse));
            for (int i = 0; i < 4; ++i)
              compare(grid.at(column, i), math::rotate(grid.at(x, i), inverse));
            return Pixel(0, 0, 0);
          });
    }
    HS_EXPECT_LT(worst, 2e-6f);
    for (int y = 0; y < H; ++y)
      for (int x = 0; x < W; ++x) {
        HS_CONTEXT("px", x, y);
        const bool admitted = !window.active || (x % HALF >= window.begin &&
                                                 x % HALF < window.end);
        HS_EXPECT_EQ(visits[static_cast<size_t>(y) * W + x], admitted ? 1 : 0);
      }
  }
}

/**
 * @brief A fused ring stack scanned under a render-x window draws exactly the
 *        whole frame's pixels in the window's columns on both arms and none
 *        elsewhere, at the fixed meridian and through the rotated basis.
 */
inline void test_ring_stack_honours_render_window() {
  constexpr int W = 96, H = 48, HALF = W / 2;
  constexpr int RINGS = 3, LUT_N = 32;
  static float knots[RINGS][LUT_N + 1];
  build_ring_knots<RINGS, LUT_N>(knots);
  const BasisMotion motion = tilted_motion();
  auto basis = std::make_unique<Scan::ColumnBasisTable<W, H>>();
  const Scan::ColumnBasis swept =
      basis->prepare(motion.previous, motion.current);
  const auto render = [&](bool rotated, const Spacetime::TimeWindow &window) {
    return render_stub_frame<W, H>([&](auto &pipeline, Canvas &canvas) {
      const Scan::ColumnBasis fixed;
      Scan::ColumnBasisScope time(canvas, rotated ? swept : fixed);
      std::optional<TimeWindowScope> scope;
      if (window.active)
        scope.emplace(canvas, window.begin, window.end);
      const math::Basis frame =
          math::make_basis(motion.current, math::Vector(0.3f, 0.2f, 1.0f));
      DistortedRingArray<RINGS> rings;
      auto *shapes = rings.data();
      int8_t slots[RINGS];
      fill_basis_stack<RINGS, LUT_N>(rings, slots, frame, knots, 0.4f, 0.3f);
      static Scan::DistortedRingStack::CandidateTable<W, H> table;
      Scan::DistortedRingStack::draw<W, H>(pipeline, canvas, RINGS, shapes,
                                           slots, RINGS, table,
                                           basis_stack_shader);
    });
  };
  for (const bool rotated : {false, true}) {
    HS_CONTEXT("rotated", rotated);
    const std::vector<Pixel> whole = render(rotated, Spacetime::TimeWindow{});
    for (const Spacetime::TimeWindow window :
         {Spacetime::TimeWindow{0, HALF / 2, true},
          Spacetime::TimeWindow{HALF / 2, HALF, true},
          Spacetime::TimeWindow{5, 17, true}}) {
      HS_CONTEXT("window", window.begin, window.end);
      const std::vector<Pixel> part = render(rotated, window);
      int lit = 0;
      for (int y = 0; y < H; ++y)
        for (int x = 0; x < W; ++x) {
          const size_t i = static_cast<size_t>(y) * W + x;
          const bool admitted =
              x % HALF >= window.begin && x % HALF < window.end;
          HS_EXPECT_EQ(part[i], (admitted ? whole[i] : Pixel(0, 0, 0)));
          lit += admitted && !is_black(whole[i]);
        }
      HS_EXPECT_GT(lit, 0);
    }
  }
}

/**
 * @brief Plot::cap_may_touch_window() admits every cap holding a pixel of the
 *        window's columns on either arm, and rejects some that hold none.
 */
inline void test_cap_may_touch_window_covers_window_pixels() {
  constexpr int W = 96, H = 48, HALF = W / 2;
  if (!math::TrigLUT<W, H>::initialized)
    math::TrigLUT<W, H>::init();
  int rejected = 0;
  for (const Spacetime::TimeWindow window :
       {Spacetime::TimeWindow{0, HALF / 2, true},
        Spacetime::TimeWindow{HALF / 2, HALF, true},
        Spacetime::TimeWindow{7, 9, true}}) {
    HS_CONTEXT("window", window.begin, window.end);
    for (int trial = 0; trial < 13 * 17 * 3; ++trial) {
      const float colatitude = math::PI_F * (trial % 13 + 0.5f) / 13.0f;
      const float longitude = math::TWO_PI_F * (trial / 13 % 17 + 0.3f) / 17.0f;
      const math::Vector dir(sinf(colatitude) * cosf(longitude),
                             cosf(colatitude),
                             sinf(colatitude) * sinf(longitude));
      const float reach = 0.05f + 0.2f * (trial / (13 * 17));
      bool holds = false;
      for (int y = 0; y < H && !holds; ++y)
        for (int x = 0; x < W && !holds; ++x) {
          if (x % HALF < window.begin || x % HALF >= window.end)
            continue;
          const float sp = math::TrigLUT<W, H>::sin_phi[y];
          const math::Vector pixel(sp * math::TrigLUT<W, H>::cos_theta(x),
                                   math::TrigLUT<W, H>::cos_phi[y],
                                   sp * math::TrigLUT<W, H>::sin_theta[x]);
          holds = math::dot(pixel, dir) > cosf(reach);
        }
      const bool admitted =
          Plot::cap_may_touch_window<W>(window, dir, reach, sinf(reach));
      HS_CONTEXT("trial", trial);
      if (holds)
        HS_EXPECT_TRUE(admitted);
      rejected += !admitted;
    }
  }
  HS_EXPECT_GT(rejected, 100);
}

/** @brief Read-column bounds contain every placement consumed during a volume swing. */
template <int W, int H> inline void test_volume_read_columns_cover_hits() {
  HS_CONTEXT("grid", W, H);
  const SDF::Torus TORUS{0.25f, 0.08f};
  const math::Vector anchor = math::Vector(0.3f, 0.4f, 0.85f).normalized();
  const auto rotation = math::make_rotation(math::Y_AXIS, 0.6f);
  constexpr float BOUNDS = 0.36f;
  auto columns = std::make_unique<Scan::VolumeColumns<W>>();
  for (int c = 0; c < W / 2; ++c) {
    const auto q = math::slerp(math::Quaternion(), rotation,
                               Spacetime::SamplingSurface<W>::time(c))
                       .normalized();
    columns->set(c, math::rotate(anchor, q), q);
  }
  const auto centre = math::rotate(anchor, rotation);
  const auto [first, last] = columns->read_columns(centre, BOUNDS);
  int hits = 0;
  render_stub_frame<W, H>([&](auto &pipeline, Canvas &canvas) {
    Scan::TransformedVolume volume(TORUS, centre, rotation);
    Scan::Volume::draw<W, H>(
        pipeline, canvas, centre, BOUNDS, volume,
        [&](const math::Vector &, Fragment &f, float time) {
          const int column = Spacetime::SamplingSurface<W>::index(
              Spacetime::SamplingSurface<W>::first_column_at(time));
          HS_EXPECT_GE(column, first);
          HS_EXPECT_LE(column, last);
          ++hits;
          f.color = Color4(Pixel(41000, 23000, 7000), 1.0f);
        },
        24, 0.02f, *columns);
  });
  HS_EXPECT_GT(hits, 0);
}

} // namespace hs_test::scan_tests
