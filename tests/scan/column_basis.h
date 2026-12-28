/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file
 * @brief Column basis test cases and fixtures. */

#include <span>

#include "tests/scan/context.h"

namespace hs_test::scan_tests {

// ============================================================================
// Column-time rotated basis: scans against shapes rebuilt at column time
// ============================================================================

/** @brief Pipeline and shader supporting column-time volume draws.
 * @tparam P Render pipeline.
 * @tparam Shader Volume shader. */
template <typename P, typename Shader>
concept VolumeColumnPipeline =
    requires(P &pipeline, Canvas &canvas, const math::Vector &center,
             const Scan::TransformedVolume<SDF::Torus> &shape, Shader shader,
             const Scan::VolumeColumns<96> &columns) {
      Scan::Volume::draw<96, 48>(pipeline, canvas, center, 1.0f, shape, shader,
                                 15, 0.01f, columns);
    };

/** @brief Volume pipeline with world-space replication. */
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

  /** @brief Interpolates the reference pose.
   * @param u Frame fraction.
   * @return Normalized spherical interpolation of the endpoints. */
  math::Quaternion at(float u) const {
    return math::slerp(previous, current, u).normalized();
  }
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
        draw(pipeline, canvas, motion.current);
      },
      &time);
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
        draw(pipeline, canvas, motion.at(u));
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
 * @param angle Rotation angle in radians.
 * @return Frame orientations before and after the rotation. */
inline BasisMotion tilted_motion(float angle = 0.35f) {
  const math::Quaternion previous =
      math::make_rotation(math::Vector(0.3f, 0.8f, -0.5f).normalized(), 0.7f);
  return {previous, math::make_rotation(
                        math::Vector(0.6f, -0.2f, 0.77f).normalized(), angle) *
                        previous};
}

/** @brief Constant-colour shader shared by the oracle shapes.
 * @param[out] f Fragment to shade. */
inline void basis_flat_shader(const math::Vector &, Fragment &f) {
  f.color = Color4(Pixel(52000, 21000, 9000), 1.0f);
}

/** @brief Constant-colour shader for volume samples.
 * @param[out] f Fragment to shade. */
inline void volume_flat_shader(const math::Vector &, Fragment &f) {
  f.color = Color4(Pixel(41000, 23000, 7000), 1.0f);
}

/** @brief Colors mesh faces by their stable face register.
 * @param[in,out] f Fragment carrying the face index. */
inline void basis_face_shader(const math::Vector &, Fragment &f) {
  const auto face = static_cast<uint16_t>(f.v2);
  f.color = Color4(
      Pixel(static_cast<uint16_t>(6000 + 7000 * face), 30000, 12000), 1.0f);
}

/** @brief Colors grouped rings by their ring index.
 * @param s Ring index.
 * @param[out] f Fragment to shade. */
inline void basis_group_shader(int s, const math::Vector &, Fragment &f) {
  f.color = Color4(Pixel(static_cast<uint16_t>(20000 + 15000 * s), 9000, 40000),
                   0.8f);
}

/** @brief Colors stacked rings by index and arc coordinate.
 * @param s Ring index.
 * @param[in,out] f Fragment carrying the arc coordinate and opacity. */
inline void basis_stack_shader(int s, const math::Vector &, Fragment &f) {
  f.color = Color4(Pixel(static_cast<uint16_t>(15000 * (s + 1)),
                         static_cast<uint16_t>(f.v0 * 8000.0f), 7000),
                   f.v2);
}

/** @brief Builds a distorted-ring stack with evenly spaced radii.
 * @tparam N Ring count.
 * @tparam LUT_N Intervals per distortion table.
 * @param[out] rings Destination stack.
 * @param[out] slots Ring indices in stack order.
 * @param basis Common ring orientation.
 * @param knots Distortion samples for each ring.
 * @param first Initial radius in hemisphere units.
 * @param step Radius increment in hemisphere units. */
template <size_t N, int LUT_N>
inline void fill_basis_stack(DistortedRingArray<N> &rings, int8_t (&slots)[N],
                             const math::Basis &basis,
                             float (&knots)[N][LUT_N + 1], float first,
                             float step) {
  for (size_t i = 0; i < N; ++i) {
    rings.emplace(i, Render::Ring(basis, first + step * i), 0.06f, knots[i],
                  LUT_N, nullptr);
    slots[i] = static_cast<int8_t>(i);
  }
}

/** @brief Fills the three-ring group, stepped about X.
 * @param shapes Destination rings.
 * @param q Pose applied to the group. */
template <size_t N>
inline void
fill_basis_ring_group(SDF::Ring (&shapes)[N],
                      const math::Quaternion &q = math::Quaternion()) {
  for (size_t s = 0; s < N; ++s)
    shapes[s] = SDF::Ring(
        Render::Ring(
            math::make_basis(q * math::make_rotation(math::X_AXIS, 0.15f * s),
                             math::Vector(0.77f, 0.0f, -0.6f).normalized()),
            0.35f),
        0.05f);
}

/**
 * @brief Builds a scannable octahedron, face offsets included.
 * @param mesh Destination mesh.
 * @param arena Arena backing its arrays.
 */
inline void build_basis_octahedron(MeshState &mesh, Arena &arena) {
  build_meshstate_solid<Solids::Octahedron>(mesh, arena);
}

/** @brief Rotates mesh vertices from a fixed reference pose.
 * @param mesh Destination mesh.
 * @param base Reference positions in vertex order.
 * @param q Rotation from the reference pose. */
inline void pose_mesh(MeshState &mesh, std::span<const math::Vector> base,
                      const math::Quaternion &q) {
  for (size_t i = 0; i < base.size(); ++i)
    mesh.vertices[i] = math::rotate(base[i], q);
}

/** @brief Builds a distorted ring stack draw for a column pose.
 * @tparam W,H Canvas dimensions.
 * @return Pose-dependent draw callable. */
template <int W, int H> inline auto basis_stack_draw() {
  constexpr int RINGS = 3, LUT_N = 32;
  static float knots[RINGS][LUT_N + 1];
  build_ring_knots<RINGS, LUT_N>(knots);
  return [](auto &pipeline, Canvas &canvas, const math::Quaternion &q) {
    const math::Basis basis = math::make_basis(q, math::Vector(0, 0, 1));
    DistortedRingArray<RINGS> rings;
    auto *shapes = rings.data();
    int8_t slots[RINGS];
    fill_basis_stack<RINGS, LUT_N>(rings, slots, basis, knots, 0.2f, 0.1f);
    static Scan::DistortedRingStack::CandidateTable<W, H> table;
    Scan::DistortedRingStack::draw<W, H>(pipeline, canvas, RINGS, shapes, slots,
                                         RINGS, table, basis_stack_shader);
  };
}

/** @brief Visits the shapes shared by the column-basis and pullback oracles.
 * @tparam W,H Canvas dimensions.
 * @param check Callable receiving a label, draw operation, and lit-pixel floor. */
template <int W, int H> inline void with_basis_shapes(auto check) {
  const auto ring = [](auto &pipeline, Canvas &canvas,
                       const math::Quaternion &q) {
    Scan::Ring::draw<W, H, false>(
        pipeline, canvas,
        Render::Ring(math::make_basis(q, math::Vector(0, 0, 1)), 0.6f), 0.04f,
        basis_flat_shader);
  };
  check("ring", ring, 40);

  const auto star = [](auto &pipeline, Canvas &canvas,
                       const math::Quaternion &q) {
    Scan::Star::draw<W, H, false>(
        pipeline, canvas,
        Render::Star(math::make_basis(q, math::Vector(1, 0, 0)), 0.2f, 5),
        basis_flat_shader);
  };
  check("star", star, 10);

  ScratchScope scope(scratch_arena_a);
  MeshState mesh;
  build_basis_octahedron(mesh, scratch_arena_a);
  std::vector<math::Vector> base(mesh.vertices.begin(), mesh.vertices.end());
  const auto solid = [&](auto &pipeline, Canvas &canvas,
                         const math::Quaternion &q) {
    pose_mesh(mesh, base, q);
    Scan::Mesh::draw<W, H>(pipeline, canvas, mesh, basis_face_shader,
                           scratch_arena_b);
  };
  check("mesh", solid, 1000);

  constexpr int N = 3;
  const auto group = [](auto &pipeline, Canvas &canvas,
                        const math::Quaternion &q) {
    SDF::Ring shapes[N];
    fill_basis_ring_group(shapes, q);
    Scan::RingGroup::draw<W, H>(pipeline, canvas, shapes, N,
                                basis_group_shader);
  };
  check("ring group", group, 100);

  check("ring stack", basis_stack_draw<W, H>(), 100);
}

/**
 * @brief Rings, stars, meshes and fused ring scans through the rotated basis
 *        match the shapes rebuilt at each column's sweep time.
 */
inline void test_column_basis_matches_rotated_shapes() {
  constexpr int W = 96, H = 48;
  const ScopedPoleLod lod(0.0f);
  const BasisMotion motion = tilted_motion();

  const auto compare = [](const BasisMotion &frame, const char *label,
                          auto draw, int lit) {
    HS_EXPECT_GT(expect_factored_tolerance<W>(
                     label, render_column_basis<W, H>(frame, draw),
                     render_column_oracle<W, H>(frame, draw)),
                 lit);
  };
  with_basis_shapes<W, H>([&](const char *label, auto draw, int lit) {
    compare(motion, label, draw, lit);
  });
  const BasisMotion swing{math::Quaternion(),
                          math::make_rotation(math::X_AXIS, 0.8f)};
  const auto stack = basis_stack_draw<W, H>();
  compare(swing, "ring stack", stack, 100);
  compare({swing.current, swing.previous}, "ring stack", stack, 100);
}

/** @brief A ring stack suppresses pole pixels using each column's pose. */
inline void test_column_basis_ring_stack_matches_pole_rows() {
  constexpr int W = 96, H = 48, RINGS = 2, LUT_N = 8, SAMPLES = 8;
  const ScopedPoleLod lod(0.0f);
  float knots[RINGS][LUT_N + 1] = {};
  const auto draw = [&](auto &pipeline, Canvas &canvas,
                        const math::Quaternion &pose) {
    DistortedRingArray<RINGS> rings;
    int8_t slots[RINGS];
    fill_basis_stack<RINGS, LUT_N>(rings, slots,
                                   math::make_basis(pose, math::Y_AXIS), knots,
                                   0.02f, 1.96f);
    Scan::DistortedRingStack::CandidateTable<W, H> table;
    Scan::DistortedRingStack::draw<W, H>(
        pipeline, canvas, RINGS, rings.data(), slots, RINGS, table,
        [](int, const math::Vector &, Fragment &f) {
          f.color = Color4(Pixel(52000, 21000, 9000), 1.0f);
        });
  };

  const math::Quaternion axial;
  const math::Quaternion tilted = math::make_rotation(math::X_AXIS, 0.03f);
  for (const BasisMotion &motion :
       {BasisMotion{axial, tilted}, BasisMotion{tilted, axial}}) {
    const auto actual = render_column_basis<W, H>(motion, draw);
    const auto expected = render_column_oracle<W, H>(motion, draw);
    for (int y : {0, H - 1}) {
      int lit = 0;
      for (int x = 0; x < W; x += W / SAMPLES) {
        const bool expected_dark = is_black(expected[y * W + x]);
        HS_EXPECT_EQ(is_black(actual[y * W + x]), expected_dark);
        lit += !expected_dark;
      }
      HS_EXPECT_GT(lit, 0);
      HS_EXPECT_LT(lit, SAMPLES);
    }
  }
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
    Scan::PlanarPolygon::draw_solid<W, H>(
        pipeline, canvas, Render::Polygon(basis_at(q), 0.25f, 5), color);
  };
  const auto star = [&](Pipeline<W, H> &pipeline, Canvas &canvas,
                        const math::Quaternion &q) {
    Scan::Star::draw_solid<W, H>(pipeline, canvas,
                                 Render::Star(basis_at(q), 0.3f, 5), color);
  };
  const auto flower = [&](Pipeline<W, H> &pipeline, Canvas &canvas,
                          const math::Quaternion &q) {
    Scan::Flower::draw_solid<W, H>(pipeline, canvas,
                                   Render::Flower(basis_at(q), 0.3f, 6), color);
  };
  const auto spherical = [&](Pipeline<W, H> &pipeline, Canvas &canvas,
                             const math::Quaternion &q) {
    Scan::SphericalPolygon::draw_solid<W, H>(
        pipeline, canvas, Render::Polygon(basis_at(q), 0.3f, 4), color);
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
        pipeline, canvas,
        Render::Ring(math::make_basis(q, math::Vector(0.2f, 0.1f, 1)), 0.9f),
        0.05f, basis_flat_shader);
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
    pose_mesh(mesh, base, q);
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
    Scan::Star::draw<W, H, false>(
        pipeline, canvas, Render::Star(math::make_basis(q, centre), 0.1f, 5),
        basis_flat_shader);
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

/** @brief Flat-volume shaders use the endpoint time only when temporal
 * sampling is off. */
inline void test_flat_volume_shades_at_endpoint() {
  constexpr int W = 96, H = 48;
  const ScopedPoleLod lod(0.0f);
  const math::Vector anchor = math::Vector(0.3f, 0.4f, 0.85f).normalized();
  const math::Quaternion spin;
  const SDF::Torus torus{0.35f, 0.16f};
  const Scan::TransformedVolume volume(torus, anchor, spin);
  auto columns = held_volume_columns<W>(anchor, spin);

  for (const bool temporal : {false, true}) {
    const ScopedTemporalSampling frame_time(temporal);
    int samples = 0;
    int endpoints = 0;
    auto shade = [&](const math::Vector &, Fragment &f, float u) {
      ++samples;
      endpoints += u == 1.0f;
      f.color = Color4(Pixel(41000, 23000, 7000), 1.0f);
    };
    render_stub_frame<W, H>([&](auto &pipeline, Canvas &canvas) {
      Scan::Volume::draw<W, H>(pipeline, canvas, anchor, 0.55f, volume,
                               TimedShaderRef(shade), 32, 0.02f, *columns);
    });
    HS_EXPECT_GT(samples, 0);
    HS_EXPECT_EQ(endpoints, temporal ? 0 : samples);
  }
}

/** @brief Time-aware shader that can overwrite its input registers. */
struct ClobberingColumnShader {
  bool clobber = false;      ///< Overwrite the registers after shading.
  int *repeats = nullptr;    ///< Counts one direction shaded at two times.
  int *mismatches = nullptr; ///< Repeated star samples with changed inputs.
  std::array<float, 6> previous{}; ///< Registers before the last star shade.
  math::Vector last{2.0f, 0, 0};   ///< Direction of the previous call.
  float last_time = -1.0f;         ///< Sweep fraction of the previous call.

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
    const bool repeated =
        p.x == last.x && p.y == last.y && p.z == last.z && u != last_time;
    *repeats += repeated;
    if (mismatches) {
      const std::array inputs{f.v0, f.v1, f.v2, f.v3, f.size, f.age};
      *mismatches += repeated && inputs != previous;
      previous = inputs;
    }
    last = p;
    last_time = u;
    if (clobber)
      f.v0 = f.v1 = f.v2 = f.v3 = f.size = f.age = 17.0f;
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
  const auto frame = [&](bool on_mesh, bool clobber, int &repeats,
                         bool typed = false) {
    return render_column_basis<W, H>(motion, [&](Pipeline<W, H> &pipeline,
                                                 Canvas &canvas,
                                                 const math::Quaternion &q) {
      int mismatches = 0;
      ClobberingColumnShader shader{clobber, &repeats,
                                    on_mesh ? nullptr : &mismatches};
      if (on_mesh) {
        pose_mesh(mesh, base, q);
        auto setup = [](size_t, float) {};
        Scan::Mesh::draw_specialized<W, H>(pipeline, canvas, mesh, shader,
                                           scratch_arena_b, nullptr, setup);
      } else {
        const SDF::Star star(
            Render::Star(math::make_basis(q, centre), 0.35f, 5));
        if (typed) {
          const auto timed = [&](const math::Vector &p, Fragment &f, float u) {
            shader(p, f, u);
          };
          Scan::rasterize_column_time_flash<W, H, true>(
              pipeline, canvas, star, timed, false, *canvas.column_basis());
        } else {
          Scan::rasterize<W, H>(pipeline, canvas, star, TimedShaderRef(shader));
        }
        HS_EXPECT_EQ(mismatches, 0);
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
    HS_EXPECT_EQ(clobbered_repeats, repeats);
    HS_EXPECT_GT(expect_frames_within(label, clobbered, kept, 0), 1000);
    if (!on_mesh) {
      int typed_repeats = 0;
      HS_EXPECT_GT(expect_frames_within("typed star",
                                        frame(false, true, typed_repeats, true),
                                        kept, 0),
                   1000);
      HS_EXPECT_EQ(typed_repeats, clobbered_repeats);
    }
  }
}

/** @brief Typed solid and stroke shaders take the same time as erased shaders. */
inline void test_typed_column_shader_time() {
  constexpr int W = 96, H = 48;
  const BasisMotion motion{math::make_rotation(math::X_AXIS, -0.05f),
                           math::Quaternion()};
  const auto basis = math::make_basis(math::Quaternion(), math::Y_AXIS);
  const SDF::Star star(Render::Star(basis, 0.45f, 5));
  const SDF::Ring ring(Render::Ring(basis, 0.55f), 0.06f);
  const auto check = [&](const auto &shape) {
    for (bool temporal : {false, true}) {
      const auto frame = [&](bool typed) {
        return render_column_basis<W, H>(motion, [&](auto &pipeline,
                                                     Canvas &canvas,
                                                     const math::Quaternion &) {
          const ScopedTemporalSampling sampling(temporal);
          auto shader = [](const math::Vector &, Fragment &f, float u = 1.0f) {
            f.color = Color4(Pixel(60000, 45000, 12000), u);
          };
          if (typed)
            Scan::rasterize_column_time_flash<W, H, true>(
                pipeline, canvas, shape, shader, false, *canvas.column_basis());
          else
            Scan::rasterize_column_time_flash<W, H, true>(
                pipeline, canvas, shape,
                Scan::ColumnShader(TimedShaderRef(shader)), false,
                *canvas.column_basis());
        });
      };
      HS_EXPECT_GT(
          expect_frames_within("typed time", frame(true), frame(false), 0), 0);
    }
  };
  check(star);
  check(ring);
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

  /** @brief Hides the shape's moved bounds. */
  void moved() const = delete;
};

static_assert(Scan::has_moved_bounds<SDF::Ring>);
static_assert(Scan::has_moved_bounds<SDF::Star>);
static_assert(Scan::has_moved_bounds<SDF::Polyline<16>>);
static_assert(!Scan::has_moved_bounds<SweptOnly<SDF::Ring>>);
static_assert(!Scan::has_moved_bounds<SweptOnly<SDF::Star>>);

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
    const SDF::Star star(Render::Star(place(bases[i]), 0.04f, 5));
    const SDF::Ring disc(
        Render::Ring(place(bases[(i * 7) % bases.size()]), 0.0f), 0.03f);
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
  math::TrigLUT<W, H>::ensure();
  auto basis = std::make_unique<Scan::ColumnBasisTable<W, H>>();
  const Scan::ColumnBasis time =
      basis->prepare(motion.previous, motion.current);
  HS_EXPECT_GT(time.sweep_arc, 0.25f);

  const math::Basis tilted = math::make_basis(
      math::Quaternion(), math::Vector(0.4f, 0.5f, 0.75f).normalized());
  const ScalarFn wave = [](float t) {
    return 0.08f * sinf(3.0f * math::TWO_PI_F * t);
  };
  const SDF::DistortedRing wavy(
      Render::DistortedRing(Render::Ring(tilted, 0.5f), wave), 0.03f, 0.08f);
  check_swept_proxy_covers<W, H>("distorted ring", wavy, time);

  float knots[24];
  for (int k = 0; k < 24; ++k)
    knots[k] = 0.06f * sinf(2.0f * math::TWO_PI_F * k / 24.0f) - 0.02f;
  SDF::KnotPrefilter prefilter;
  const SDF::DistortedRing knotted(Render::Ring(tilted, 0.7f), 0.025f, knots,
                                   24, prefilter);
  check_swept_proxy_covers<W, H>("knot ring", knotted, time);

  const SDF::FlatDistortedRing flat(Render::Ring(tilted, 0.3f), 0.03f);
  check_swept_proxy_covers<W, H>("flat ring", flat, time);

  const SDF::Line line(math::Vector(0.8f, 0.3f, 0.2f).normalized(),
                       math::Vector(0.1f, 0.4f, 0.9f).normalized(), 0.05f);
  check_swept_proxy_covers<W, H>("line", line, time);

  const SDF::PolylineMember members[] = {
      {line},
      {SDF::Line(math::Vector(0.35f, 0.82f, 0.1f).normalized(),
                 math::Vector(-0.35f, 0.82f, 0.1f).normalized(), 0.07f)},
      {SDF::Line(math::X_AXIS, math::Z_AXIS, 0.1f), 0.0f},
  };
  SDF::Polyline<16> polyline;
  polyline.finalize(members, std::size(members));
  check_swept_proxy_covers<W, H>("polyline", polyline, time);

  const SDF::Ring ring(Render::Ring(tilted, 0.4f), 0.03f);
  const math::Basis star_basis = math::make_basis(
      math::Quaternion(), math::Vector(0.9f, 0.25f, 0.3f).normalized());
  const SDF::Star star(Render::Star(star_basis, 0.25f, 5));
  const SDF::Star small(Render::Star(star_basis, 0.12f, 4));
  const SDF::PlanarPolygon square(Render::Polygon(star_basis, 0.2f, 4));
  const SDF::PlanarPolygon apart(Render::Polygon(tilted, 0.15f, 4));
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
  const SDF::Star seed(Render::Star(petal, 0.1f, 5));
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
    const SDF::Star star(Render::Star(b, 0.06f, 5));
    const SDF::Ring disc(Render::Ring(b, 0.0f), 0.05f);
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
  check(SDF::Ring(Render::Ring(basis, 0.2f), 0.03f));
  check(SDF::Star(Render::Star(basis, 0.2f, 5)));
  const SDF::PolylineMember member{
      SDF::Line(math::Vector(0.06f, 1.0f, 0.02f).normalized(),
                math::Vector(-0.06f, 1.0f, 0.02f).normalized(), 0.03f)};
  SDF::Polyline<16> polyline;
  polyline.finalize(&member, 1u);
  math::Vector axis;
  float radius;
  HS_EXPECT_TRUE(polyline.bounding_cap(axis, radius));
  check(polyline);
}

/** @brief Swept cap culling keeps every clip a swept star or disc lights. */
inline void test_swept_cap_clip_keeps_lit_clips() {
  check_swept_cap_clip<96, 20>();
  check_swept_cap_clip<96, 48>();
  check_swept_cap_clip<288, 144>();
}

/**
 * @brief Checks that birth blanks earlier columns and preserves later ones.
 * @tparam W Canvas width.
 * @tparam H Canvas height.
 * @param whole Frame rendered for the entire sweep.
 * @param born Frame clipped at birth.
 * @param birth First active sweep fraction.
 */
template <int W, int H>
inline void expect_birth_cut(const std::vector<Pixel> &whole,
                             const std::vector<Pixel> &born, float birth) {
  int before = 0, after = 0;
  for (int y = 0; y < H; ++y)
    for (int x = 0; x < W; ++x) {
      const size_t i = static_cast<size_t>(y) * W + x;
      if (Spacetime::SamplingSurface<W>::time(x) < birth) {
        before += !is_black(whole[i]);
        HS_EXPECT_TRUE(is_black(born[i]));
      } else {
        after += !is_black(whole[i]);
        HS_EXPECT_EQ(born[i], whole[i]);
      }
    }
  HS_EXPECT_GT(before, 20);
  HS_EXPECT_GT(after, 20);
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
  expect_birth_cut<W, H>(whole, cut, born.birth);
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
    const auto place = [&](float u) {
      const math::Quaternion q = camera.at(u);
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
                                   volume_flat_shader, 24, 0.02f, *columns);
        });

    const auto expected =
        render_state_oracle<W, H>([&](auto &pipeline, Canvas &canvas, float u) {
          const auto [at, rotation] = place(u);
          Scan::TransformedVolume volume(TORUS, at, rotation);
          Scan::Volume::draw<W, H>(pipeline, canvas, at, BOUNDS, volume,
                                   volume_flat_shader, 24, 0.02f);
        });
    HS_EXPECT_GT(expect_factored_tolerance<W>("volume", swept, expected), 30);
  }
}

/** @brief Ring axes at the endpoints of a frame. */
struct AxisPair {
  math::Vector previous; ///< Start axis.
  math::Vector current;  ///< End axis.
};

/** @brief Rotates one ring axis around an oblique direction.
 * @param slot Ring index.
 * @param angle Rotation in radians.
 * @return Frame endpoint axes. */
inline AxisPair turned_axis(int slot, float angle) {
  const auto current =
      math::rotate(math::Vector(0.77f, 0.0f, -0.6f).normalized(),
                   math::make_rotation(math::X_AXIS, 0.3f * slot));
  return {
      math::rotate(current,
                   math::make_rotation(
                       math::Vector(0.6f, -0.2f, 0.77f).normalized(), angle)),
      current};
}

/**
 * @brief A swept ring group matches rings rebuilt at each column time.
 * @tparam W Canvas width.
 * @tparam H Canvas height.
 * @param pairs Per-slot frame axes.
 */
template <int W, int H>
inline void
check_ring_group_previous_axes(const std::array<AxisPair, 3> &pairs) {
  constexpr int N = 3;
  HS_CONTEXT(W == 96 ? "previous axes 96" : "previous axes 288");
  const ScopedPoleLod lod(0.0f);
  math::Vector previous[N], current[N];
  for (int s = 0; s < N; ++s) {
    previous[s] = pairs[s].previous;
    current[s] = pairs[s].current;
  }
  const auto draw = [&](const math::Vector *axes, const math::Vector *before) {
    return render_stub_frame<W, H>([&](auto &pipeline, Canvas &canvas) {
      SDF::Ring shapes[N];
      for (int s = 0; s < N; ++s)
        shapes[s] = SDF::Ring(
            Render::Ring(math::make_basis(math::Quaternion(), axes[s]), 0.4f),
            0.05f);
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
  check_ring_group_previous_axes<96, 48>(
      {turned_axis(0, 0.25f), turned_axis(1, 0.35f), turned_axis(2, 0.45f)});
  check_ring_group_previous_axes<96, 48>(
      {turned_axis(0, 0.02f), turned_axis(1, 0.35f),
       AxisPair{math::Y_AXIS, -math::Y_AXIS}});
  check_ring_group_previous_axes<288, 144>(
      {turned_axis(0, 0.02f), turned_axis(1, 0.2f), turned_axis(2, 1.2f)});
  const auto left = math::Vector(-1.0f, -0.001f, 0.0f).normalized();
  const auto right = math::Vector(-1.0f, 0.001f, 0.0f).normalized();
  check_ring_group_previous_axes<96, 48>({AxisPair{math::X_AXIS, left},
                                          AxisPair{math::X_AXIS, right},
                                          AxisPair{right, right}});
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
  math::TrigLUT<W, H>::ensure();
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
    farthest = fmaxf(farthest, Spacetime::rotation_angle(delta));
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
  math::TrigLUT<W, H>::ensure();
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
                motion.at(Spacetime::SamplingSurface<W>::time(x)).conjugate();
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
  math::TrigLUT<W, H>::ensure();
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
  const auto rotation = math::make_rotation(math::Y_AXIS, 0.2f);
  constexpr float BOUNDS = 0.36f;
  auto columns = std::make_unique<Scan::VolumeColumns<W>>();
  for (const auto &anchor : {math::Z_AXIS, -math::Z_AXIS}) {
    HS_CONTEXT("anchor z", static_cast<int>(anchor.z));
    for (int c = 0; c < W / 2; ++c) {
      const auto q = math::slerp(math::Quaternion(), rotation,
                                 Spacetime::SamplingSurface<W>::time(c))
                         .normalized();
      columns->set(c, math::rotate(anchor, q), q);
    }
    const auto centre = math::rotate(anchor, rotation);
    const auto [first, last] = columns->read_columns(centre, BOUNDS);
    HS_EXPECT_LT(last - first + 1, W / 2);
    int hits = 0;
    render_stub_frame<W, H>([&](auto &pipeline, Canvas &canvas) {
      Scan::TransformedVolume volume(TORUS, centre, rotation);
      Scan::Volume::draw<W, H>(
          pipeline, canvas, centre, BOUNDS, volume,
          [&](const math::Vector &, Fragment &f, float time) {
            const int column = Spacetime::SamplingSurface<W>::column_at(time);
            HS_EXPECT_GE(column, first);
            HS_EXPECT_LE(column, last);
            ++hits;
            f.color = Color4(Pixel(41000, 23000, 7000), 1.0f);
          },
          24, 0.02f, *columns);
    });
    HS_EXPECT_GT(hits, 0);
  }
}

} // namespace hs_test::scan_tests
