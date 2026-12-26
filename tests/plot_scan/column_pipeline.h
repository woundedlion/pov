/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once
/** @file
 * @brief Column walks through pipelines without an anti-aliasing first stage
 * and through rigid world stages.
 */

#include <optional>
#include <utility>

#include "tests/plot_scan/sampling_fixture.h"

namespace hs_test {
namespace plot_scan_tests {

/** @brief Moving ring wireframe and ring-walk geometry for pipeline tests. */
template <int W, int H> struct ColumnPipelineScene {
  static constexpr int N = 24;           ///< Wireframe vertices.
  static constexpr float MOTION = 0.05f; ///< Source rotation over the frame.
  static constexpr int STRIDE = 4;       ///< Ring-walk material stride.
  std::array<math::Vector, N> vertices;  ///< Frame-end wireframe vertices.
  math::Basis basis;                     ///< Ring-walk basis.

  /** @brief Places the wireframe on a ring about the scene basis. */
  ColumnPipelineScene()
      : basis(math::make_basis(math::Quaternion(),
                               math::pixel_to_vector<W, H>(100.0f, 60.0f))) {
    for (int i = 0; i < N; ++i)
      vertices[i] = Plot::ring_vertex<N>(basis, 0.3f, size_t(i));
  }

  /** @brief A source point rotated back to its frame fraction.
   * @param v Frame-end point.
   * @param t Frame fraction.
   * @return Point at @p t. */
  static math::Vector moved(const math::Vector &v, float t) {
    return math::rotate(v,
                        math::make_rotation(math::Y_AXIS, MOTION * (1.0f - t)));
  }

  /** @brief Draws the wireframe through Mesh::draw_timed.
   * @tparam PipelineT Plotting pipeline.
   * @param pipeline Destination pipeline.
   * @param canvas Destination canvas. */
  template <typename PipelineT>
  void draw_mesh(PipelineT &pipeline, Canvas &canvas) const {
    const auto edges = cycle_edges(scratch_arena_b, N);
    auto at = [&](size_t i, float t) { return moved(vertices[i], t); };
    const auto geometry = geometry_at(at);
    Plot::Mesh::draw_timed<W, H>(pipeline, canvas, *this, edges, shader(),
                                 geometry, MOTION);
  }

  /** @brief Draws the wireframe's edges with prepared poses.
   * @tparam PipelineT Plotting pipeline.
   * @param pipeline Destination pipeline.
   * @param canvas Destination canvas.
   * @param poses Per-column poses, or null.
   * @param sweep Bound on the rotation of @p poses over the frame, radians. */
  template <typename PipelineT>
  void draw_mesh_edges(PipelineT &pipeline, Canvas &canvas,
                       const Spacetime::PoseTable *poses, float sweep) const {
    const auto edges = cycle_edges(scratch_arena_b, N);
    auto at = [&](size_t i, float t) { return moved(vertices[i], t); };
    const auto geometry = geometry_at(at);
    Plot::Mesh::draw_column_edges<W, H>(pipeline, canvas, *this, edges,
                                        shader(), geometry, MOTION, poses,
                                        sweep);
  }

  /** @brief Draws the ring through the ring column walk.
   * @tparam PipelineT Plotting pipeline.
   * @param pipeline Destination pipeline.
   * @param canvas Destination canvas.
   * @param poses Per-column poses, or null.
   * @param spin Bound on the rotation of @p poses over the frame, radians. */
  template <typename PipelineT>
  void draw_ring(PipelineT &pipeline, Canvas &canvas,
                 const Spacetime::PoseTable *poses = nullptr,
                 float spin = 0.0f) const {
    auto at = [&](size_t i, float t) {
      return moved(Plot::ring_vertex<W>(basis, 0.3f, i), t);
    };
    const auto geometry = geometry_at(at);
    Plot::draw_ring_columns<W, H>(pipeline, canvas, geometry, shader(), poses,
                                  spin, STRIDE);
  }

  /** @brief Constant time-aware shader.
   * @return The shader. */
  static auto shader() {
    return [](const math::Vector &, Fragment &f, float) {
      f.color = Color4(Pixel(65535, 32768, 16384), 0.6f);
    };
  }

private:
  static Plot::GeometryCallback geometry_at(const auto &at) {
    Plot::GeometryCallback geometry;
    geometry.evaluate = at;
    geometry.path = Spacetime::PathBound::rotation(MOTION);
    return geometry;
  }
};

/** @brief Displayed pixels of one frame's draws.
 * @param draw Callable `(Canvas &)`.
 * @param clip Optional `{x0, x1}` display columns.
 * @return Row-major pixels. */
template <int W, int H, typename Draw>
std::vector<Pixel>
column_pipeline_frame(Draw &&draw,
                      std::optional<std::pair<int, int>> clip = {}) {
  hs_test::StubEffect effect(W, H);
  if (clip)
    effect.set_clip(0, H, clip->first, clip->second);
  {
    Canvas canvas(effect);
    ScratchScope a(scratch_arena_a), b(scratch_arena_b);
    draw(canvas);
  }
  effect.advance_display();
  std::vector<Pixel> pixels;
  hs_test::capture_frame<W, H>(effect, pixels);
  return pixels;
}

/** @brief Mesh and ring column walks into a pipeline without an
 *  anti-aliasing first stage equal the walks with AntiAlias ahead of it. */
inline void test_column_walks_splat_without_anti_aliasing_stage() {
  constexpr int W = 288, H = 144;
  using AA = Filter::Screen::AntiAlias<W, H>;
  using Blur = Filter::Screen::Blur<W, H>;
  const ScopedTemporalSampling sampling(true);
  const ColumnPipelineScene<W, H> scene;
  for (const bool ring : {false, true}) {
    HS_CONTEXT("ring", ring);
    auto frame = [&](auto &pipeline) {
      return column_pipeline_frame<W, H>([&](Canvas &canvas) {
        if (ring)
          scene.draw_ring(pipeline, canvas);
        else
          scene.draw_mesh(pipeline, canvas);
      });
    };
    Pipeline<W, H> bare;
    Pipeline<W, H, AA> splatted;
    const auto bare_frame = frame(bare);
    HS_EXPECT_GT(count_lit(bare_frame), size_t{50});
    HS_EXPECT_TRUE(bare_frame == frame(splatted));
    Pipeline<W, H, Blur> blurred;
    Pipeline<W, H, AA, Blur> splatted_blurred;
    const auto blurred_frame = frame(blurred);
    HS_EXPECT_GT(count_lit(blurred_frame), count_lit(bare_frame));
    HS_EXPECT_TRUE(blurred_frame == frame(splatted_blurred));
  }
}

/** @brief Builds the pose table of a rotation applied after another table.
 * @param out Table bound to the canvas width.
 * @param after Rotation applied last.
 * @param before Poses applied first. */
inline void compose_test_poses(Spacetime::PoseTable &out,
                               const math::Quaternion &after,
                               const Spacetime::PoseTable &before) {
  out.build_from([&](int index, float) {
    const math::RotationMatrix last(after);
    const math::RotationMatrix first = before.at(index);
    math::RotationMatrix pose;
    const math::Vector x = last.apply(first.apply(math::X_AXIS));
    const math::Vector y = last.apply(first.apply(math::Y_AXIS));
    const math::Vector z = last.apply(first.apply(math::Z_AXIS));
    pose.r0 = {x.x, y.x, z.x};
    pose.r1 = {x.y, y.y, z.y};
    pose.r2 = {x.z, y.z, z.z};
    return pose;
  });
}

/** @return Orientation history for the rigid column walks. */
inline math::Orientation<> column_walk_orientation() {
  math::Orientation<> orientation(math::make_rotation(math::X_AXIS, 0.2f));
  orientation.push(
      math::make_rotation(math::Vector(0.3f, 1.0f, 0.2f).normalized(), 0.12f) *
      orientation.get());
  return orientation;
}

/** @brief Draws each copy under its composed column poses.
 * @tparam Draw Per-copy draw callback.
 * @param copies Number of equally spaced rotations about the Y axis.
 * @param base Poses before replication.
 * @param draw Receives the copy's pose table for this call. */
template <typename Draw>
void for_each_copy_pose(int copies, const Spacetime::PoseTable &base,
                        Draw &&draw) {
  for (int copy = 0; copy < copies; ++copy) {
    ScratchScope table(plot_arena());
    Spacetime::PoseTable poses;
    poses.bind(plot_arena(), 2 * base.times());
    const float angle = math::TWO_PI_F * copy / copies;
    compose_test_poses(poses, math::make_rotation(math::Y_AXIS, angle), base);
    draw(poses);
  }
}

/** @brief A ring walk through Orient equals the ring under Orient's poses at
 *  each column, and through Orient and Replicate the union of its copies. */
inline void test_ring_column_walk_through_rigid_world_stages() {
  constexpr int W = 288, H = 144;
  using AA = Filter::Screen::AntiAlias<W, H>;
  using Orient = Filter::World::Orient;
  using Replicate = Filter::World::Replicate<W>;
  const ScopedTemporalSampling sampling(true);
  ScratchScope storage(plot_arena());
  const ColumnPipelineScene<W, H> scene;
  const auto orientation = column_walk_orientation();
  Pipeline<W, H, Orient, AA> oriented{Orient(orientation), AA()};
  oriented.init_storage(plot_arena());
  Pipeline<W, H, AA> screen;
  const auto through_orient = column_pipeline_frame<W, H>(
      [&](Canvas &canvas) { scene.draw_ring(oriented, canvas); });
  const auto under_poses = column_pipeline_frame<W, H>([&](Canvas &canvas) {
    scene.draw_ring(screen, canvas, oriented.pose_table(canvas),
                    oriented.sweep_arc());
  });
  HS_EXPECT_GT(count_lit(through_orient), size_t{50});
  HS_EXPECT_TRUE(through_orient == under_poses);

  constexpr int COPIES = 2;
  Pipeline<W, H, Orient, Replicate, AA> replicated{Orient(orientation),
                                                   Replicate(COPIES), AA()};
  replicated.init_storage(plot_arena());
  const auto copies = column_pipeline_frame<W, H>(
      [&](Canvas &canvas) { scene.draw_ring(replicated, canvas); });
  const auto union_of_copies = column_pipeline_frame<W, H>([&](Canvas &canvas) {
    const Spacetime::PoseTable &base = *oriented.pose_table(canvas);
    for_each_copy_pose(COPIES, base, [&](const auto &poses) {
      scene.draw_ring(screen, canvas, &poses, oriented.sweep_arc());
    });
  });
  HS_EXPECT_GT(count_lit(copies), count_lit(through_orient));
  HS_EXPECT_LE(compare_buffers(copies, union_of_copies).max_absolute_error,
               64u);
}

/** @brief A mesh column walk through Orient and Replicate equals the union of
 *  its individually posed copies. */
inline void test_mesh_column_walk_draws_every_copy() {
  constexpr int W = 288, H = 144;
  using AA = Filter::Screen::AntiAlias<W, H>;
  using Orient = Filter::World::Orient;
  using Replicate = Filter::World::Replicate<W>;
  const ScopedTemporalSampling sampling(true);
  ScratchScope storage(plot_arena());
  const ColumnPipelineScene<W, H> scene;
  const auto orientation = column_walk_orientation();
  Pipeline<W, H, Orient, AA> oriented{Orient(orientation), AA()};
  oriented.init_storage(plot_arena());
  Pipeline<W, H, AA> screen;
  constexpr int COPIES = 3;
  for (const bool rotating : {false, true}) {
    HS_CONTEXT("rotating", rotating);
    std::vector<Pixel> copies;
    if (rotating) {
      Pipeline<W, H, Orient, Replicate, AA> replicated{Orient(orientation),
                                                       Replicate(COPIES), AA()};
      replicated.init_storage(plot_arena());
      copies = column_pipeline_frame<W, H>(
          [&](Canvas &canvas) { scene.draw_mesh(replicated, canvas); });
    } else {
      Pipeline<W, H, Replicate, AA> replicated{Replicate(COPIES), AA()};
      copies = column_pipeline_frame<W, H>(
          [&](Canvas &canvas) { scene.draw_mesh(replicated, canvas); });
    }
    const auto union_of_copies =
        column_pipeline_frame<W, H>([&](Canvas &canvas) {
          Spacetime::PoseTable still;
          if (!rotating) {
            const math::Quaternion identity[] = {math::Quaternion()};
            still.bind(plot_arena(), W);
            still.build(identity, 1);
          }
          const Spacetime::PoseTable &base =
              rotating ? *oriented.pose_table(canvas) : still;
          for_each_copy_pose(COPIES, base, [&](const auto &poses) {
            scene.draw_mesh_edges(screen, canvas, &poses,
                                  rotating ? oriented.sweep_arc() : 0.0f);
          });
        });
    size_t single = 0;
    {
      const auto one = column_pipeline_frame<W, H>([&](Canvas &canvas) {
        scene.draw_mesh_edges(screen, canvas, nullptr, 0.0f);
      });
      single = count_lit(one);
    }
    HS_EXPECT_GT(count_lit(copies), 2u * single);
    HS_EXPECT_LE(compare_buffers(copies, union_of_copies).max_absolute_error,
                 64u);
  }
}

} // namespace plot_scan_tests
} // namespace hs_test
