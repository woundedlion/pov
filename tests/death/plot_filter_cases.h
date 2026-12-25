/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file
 * @brief Death cases for plot and filter guards. */

#include "tests/death/context.h"
#include "tests/death/fixtures.h"
#include "core/render/placement_binding.h"
#include "core/render/plot/column_chain.h"
#include "core/render/plot/contour_layout.h"
#include "core/render/plot/mesh.h"
#include "core/render/plot/polyline.h"
#include "core/render/plot/raster.h"

namespace hs_test::death_tests {

/** @brief Death case: planar-star lookup requires a matching preparation. */
inline void case_contour_star_step_count_mismatch() {
  Plot::ContourLayout<1> layout;
  layout.prepare_star_sides(5);
  (void)layout.star_step_trig(opaque(5));
  death_admitted();
  (void)layout.star_step_trig(opaque(6));
}

/** @brief Death case: a woven edge whose start vertex is absent must trap. */
inline void case_plot_woven_owner_vertex_oob() {
  static uint8_t arena_buf[64];
  Arena arena(arena_buf, sizeof(arena_buf));
  ArenaVector<Plot::Mesh::Edge> edges;
  edges.bind(arena, 1);
  edges.push_back({opaque<uint16_t>(1), 0});
  uint16_t owners[1];
  Plot::Mesh::assign_woven_start_owners(edges, owners, 1);
}

/** @brief Death case: a woven-edge ownership query past the list must trap. */
inline void case_plot_woven_owner_edge_oob() {
  static uint8_t arena_buf[64];
  Arena arena(arena_buf, sizeof(arena_buf));
  ArenaVector<Plot::Mesh::Edge> edges;
  edges.bind(arena, 1);
  edges.push_back({0, 0});
  const uint16_t owners[]{0};
  (void)Plot::Mesh::owns_woven_start_sample(edges, owners, opaque<size_t>(1));
}

/// A column chain requires composed poses for multiple world transforms.
inline void case_column_chain_missing_composed_poses() {
  constexpr int W = 32, H = 16;
  DeathEffect effect(W, H);
  Canvas canvas(effect);
  uint8_t storage[1024];
  Arena arena(storage, sizeof(storage));
  math::Orientation<> orientation;
  using Filter::World::Orient;
  Pipeline<W, H, Orient, Orient> pipeline{Orient(orientation),
                                          Orient(orientation)};
  Plot::ColumnChainDraw<W, H, 2, decltype(pipeline)> draw(arena, pipeline,
                                                          canvas, 0.0f);
}

/// A column chain rejects a pipeline that records world history.
inline void case_column_chain_world_history() {
  constexpr int W = 32, H = 16;
  DeathEffect effect(W, H);
  Canvas canvas(effect);
  uint8_t storage[1024];
  Arena arena(storage, sizeof(storage));
  using Trails = Filter::World::Trails<8>;
  Pipeline<W, H, Trails> pipeline{Trails(4)};
  Plot::ColumnChainDraw<W, H, 2, decltype(pipeline)> draw(arena, pipeline,
                                                          canvas, 0.0f);
}

/** @brief Topology shading rejects a face outside its declared table.
 * @param face_index Invalid face index within the fixture's backing storage. */
inline void mesh_topology_range_fixture(int face_index) {
  const uint16_t BACKING[] = {0, 3, 1, 2, 0, 0, 0};
  const uint16_t *topology = BACKING + 1;
  Fragment fragment;
  fragment.v2 = 0;
  const int first = mesh_topology_slot<4>(fragment, topology, 3);
  fragment.v2 = 2;
  const int last = mesh_topology_slot<4>(fragment, topology, 3);
  if (first == 3 && last == 2)
    death_admitted();
  fragment.v2 = opaque<float>(static_cast<float>(face_index));
  volatile int slot = mesh_topology_slot<4>(fragment, topology, 3);
  (void)slot;
}

/** @brief Topology shading rejects a negative face index. */
inline void case_mesh_topology_negative_face() {
  mesh_topology_range_fixture(-1);
}

/** @brief Topology shading rejects the table's exclusive end. */
inline void case_mesh_topology_end_face() { mesh_topology_range_fixture(3); }

/** @brief Topology shading rejects a face beyond the table. */
inline void case_mesh_topology_over_face() { mesh_topology_range_fixture(4); }

/** @brief Draws valid timed edges before rejecting an out-of-range endpoint.
 * @param bad_start Whether the start endpoint is out of range.
 * @param forward Use the forward column walk. */
inline void plot_column_edge_index_fixture(bool bad_start,
                                           bool forward = false) {
  constexpr int W = 32, H = 16;
  DeathEffect fx(W, H);
  Canvas canvas(fx);
  Filter::Screen::DirectAntiAliasSink<W, H> sink;
  sink.prepare(canvas);
  const math::Vector vertices[] = {math::X_AXIS,
                                   math::Vector(1, 0.2f, 0.1f).normalized()};
  const Plot::Mesh::VertexSpan mesh{{vertices, std::size(vertices)}};
  ScratchScope guard(scratch_arena_a);
  ArenaVector<Plot::Mesh::Edge> edges(scratch_arena_a, 1);
  const auto shader = [](const math::Vector &, Fragment &fragment) {
    fragment.color = Color4(Pixel(1, 0, 0), 1.0f);
  };
  const auto draw = [&] {
    if (forward) {
      Pipeline<W, H, Filter::Screen::AntiAlias<W, H>> pipeline;
      Plot::Mesh::draw_forward_columns<W, H>(pipeline, canvas, mesh, edges,
                                             shader, {});
    } else
      Plot::Mesh::draw_column_edges<W, H>(sink, canvas, mesh, edges, shader, {},
                                          0.0f);
  };
  draw();
  edges.push_back({0, 1});
  draw();
  edges[0] = bad_start ? Plot::Mesh::Edge{opaque<uint16_t>(2), 1}
                       : Plot::Mesh::Edge{0, opaque<uint16_t>(2)};
  death_admitted();
  draw();
}

/**
 * @brief Single-vertex mesh with a 2-gon face whose second index defaults
 *        to 130, beyond the TriangularBitset<128> capacity.
 * @details Index 1 is the first out-of-range vertex.
 */
struct OverCapacityMockMesh {
  /**
   * @brief One-vertex store.
   */
  struct Verts {
    /**
     * @brief Returns a fixed vertex for any index.
     * @return A constant Vector{0,1,0}.
     */
    math::Vector operator[](size_t) const {
      return math::Vector{0.0f, 1.0f, 0.0f};
    }
    /**
     * @brief Reports the vertex count.
     * @return Always 1.
     */
    size_t size() const { return 1; }
  } vertices;     ///< Fixed vertex view.
  uint8_t fc[1];  /**< Face-counts data: a single 2-gon face. */
  uint16_t fi[2]; /**< Face-index data; second entry is over-capacity. */
  /**
   * @brief Builds the mock mesh with one over-capacity 2-gon face.
   * @details Stores the over-capacity index at runtime so the optimizer can't
   *          prove the trap at compile time and reshape the case (see opaque).
   */
  OverCapacityMockMesh() : fc{2}, fi{0, opaque<uint16_t>(130)} {}
  /**
   * @brief Returns the face-counts array.
   * @return Pointer to the face-counts data.
   */
  const uint8_t *get_face_counts_data() const { return fc; }
  /**
   * @brief Returns the number of faces.
   * @return Always 1.
   */
  size_t get_face_counts_size() const { return 1; }
  /**
   * @brief Returns the flat face-index array.
   * @return Pointer to the face-index data.
   */
  const uint16_t *get_faces_data() const { return fi; }
  /**
   * @brief Returns the flat face-index array length.
   * @return Always 2.
   */
  size_t get_faces_size() const { return 2; }
};
/** @brief Traps when a pose table is built without storage. */
inline void case_pose_table_build_without_storage() {
  Spacetime::PoseTable table;
  const math::Quaternion history[] = {math::Quaternion{}};
  table.build(history, 1);
}

/** @brief Traps when a pose table is filled without storage. */
inline void case_pose_table_build_from_without_storage() {
  Spacetime::PoseTable table;
  table.build_from([](int, float) { return math::RotationMatrix(); });
}

/** @brief Admits a built pose table, then reads its unbuilt rebound storage.
 * @param rotate Selects the interpolated rotation read. */
inline void pose_table_unbuilt_fixture(bool rotate) {
  Spacetime::PoseTable table;
  const math::Quaternion history[] = {math::Quaternion{}};
  table.bind(scratch_arena_a, 32);
  table.build(history, 1);
  const auto read = [&] {
    if (rotate)
      (void)table.rotate(math::X_AXIS, 0.5f);
    else
      (void)table.at(0);
  };
  read();
  table.bind(scratch_arena_a, 32);
  death_admitted();
  read();
}

/** @brief Pose-table lookup rejects unbuilt rebound storage. */
inline void case_pose_table_at_before_build() {
  pose_table_unbuilt_fixture(false);
}

/** @brief Pose-table rotation rejects unbuilt rebound storage. */
inline void case_pose_table_rotate_before_build() {
  pose_table_unbuilt_fixture(true);
}

/**
 * @brief Death case: a face vertex index past the edge-dedup bitset must trap.
 * @details The face-walk draw() overload traps on a vertex index beyond the
 *          TriangularBitset<128> capacity.
 */
inline void case_plot_mesh_vertex_over_capacity() {
  constexpr int W = 32, H = 16;
  OverCapacityMockMesh mesh;
  DeathEffect fx;
  Canvas c(fx);
  Pipeline<W, H> pipe;
  Plot::Mesh::draw<W, H>(pipe, c, mesh, [](const math::Vector &, Fragment &) {
  }); // index 130 -> trap
}

/** @brief A face cannot claim more indices than the mesh stores. */
inline void case_plot_mesh_face_span_overflow() {
  OverCapacityMockMesh mesh;
  mesh.fc[0] = opaque<uint8_t>(3);
  mesh.fi[1] = 1;
  TriangularBitset<Plot::Mesh::DEDUP_CAPACITY> visited;
  Plot::Mesh::for_each_unique_edge(mesh, visited, [](int, int) {});
}

/** @brief Timed mesh edges reject a start index outside the vertex pool. */
inline void case_plot_column_edge_start_out_of_range() {
  plot_column_edge_index_fixture(true);
}

/** @brief Timed mesh edges reject an end index outside the vertex pool. */
inline void case_plot_column_edge_end_out_of_range() {
  plot_column_edge_index_fixture(false);
}

/** @brief Forward mesh edges reject an invalid start index. */
inline void case_plot_forward_edge_start_out_of_range() {
  plot_column_edge_index_fixture(true, true);
}

/** @brief Forward mesh edges reject an invalid end index. */
inline void case_plot_forward_edge_end_out_of_range() {
  plot_column_edge_index_fixture(false, true);
}

/** @brief An open face dual cannot supply a complete wireframe. */
inline void case_plot_four_regular_open_mesh() {
  configure_arenas_default();
  MeshState mesh;
  build_meshstate_solid<Solids::Octahedron>(mesh, persistent_arena,
                                            opaque(true));
  ArenaVector<Plot::Mesh::Edge> edges(persistent_arena, mesh.faces.size());
  Plot::Mesh::extract_four_regular_edges(mesh, edges, scratch_arena_a);
}

/** @brief A tetrahedron's dual has odd cycles and cannot be two-colored. */
inline void case_plot_four_regular_non_bipartite() {
  configure_arenas_default();
  MeshState mesh;
  build_meshstate_solid<Solids::Tetrahedron>(mesh, persistent_arena);
  ArenaVector<Plot::Mesh::Edge> edges(persistent_arena, mesh.faces.size());
  Plot::Mesh::extract_four_regular_edges(mesh, edges, scratch_arena_a);
}

/** @brief Face-edge lookup rejects an absent pair. */
inline void case_plot_find_missing_edge() {
  configure_arenas_default();
  ArenaVector<Plot::Mesh::Edge> edges(persistent_arena, 1);
  edges.push_back({opaque<uint16_t>(0), opaque<uint16_t>(1)});
  const auto index = Plot::Mesh::find_edge_index(edges, opaque<uint16_t>(1),
                                                 opaque<uint16_t>(2));
  (void)index;
}

/** @brief Death case: extract_edges with an over-capacity vertex index must trap. */
inline void case_plot_extract_edges_vertex_over_capacity() {
  OverCapacityMockMesh mesh;
  ArenaVector<Plot::Mesh::Edge> edges;
  edges.bind(scratch_arena_a, 8);
  Plot::Mesh::extract_edges(mesh, edges); // index 130 -> trap
}

/**
 * @brief Rasterizes points on a 32-wide canvas with an empty shader.
 * @param points Polyline to draw.
 * @param options Raster options under test.
 * @param height Canvas height.
 */
inline void rasterize_points(const Fragments &points,
                             const Plot::RasterOptions &options = {},
                             int height = 16) {
  DeathEffect fx(32, height);
  Canvas canvas(fx);
  Pipeline<32, 16> pipeline;
  Plot::rasterize<32, 16>(
      pipeline, canvas, points, [](const math::Vector &, Fragment &) {},
      options);
}

/**
 * @brief Death case: a plot rejects a canvas that is not its <W, H>.
 * @details The sink strides the framebuffer by its own W, so a canvas of a
 *          different size writes past the row it means to.
 */
inline void case_plot_canvas_dim_mismatch() {
  constexpr int H = 16;
  ArenaVector<Fragment> points;
  points.bind(scratch_arena_a, 2);
  Fragment f;
  f.pos = math::Vector(1, 0, 0);
  points.push_back(f);
  f.pos = math::Vector(0, 1, 0);
  points.push_back(f);

  rasterize_points(points, {}, opaque(H + 1));
}

/** @brief Rasterization rejects a direct sink not prepared for its canvas. */
inline void case_plot_raster_sink_unprepared() {
  ArenaVector<Fragment> points;
  points.bind(scratch_arena_a, 2);
  Fragment f;
  f.pos = math::Vector(1, 0, 0);
  points.push_back(f);
  f.pos = math::Vector(0, 1, 0);
  points.push_back(f);
  DeathEffect fx(32, 16);
  Canvas canvas(fx);
  const auto shader = [](const math::Vector &, Fragment &) {};
  Filter::Screen::DirectAntiAliasSink<32, 16> prepared, unprepared;
  prepared.prepare(canvas);
  Plot::rasterize<32, 16>(prepared, canvas, points, shader);
  death_admitted();
  Plot::rasterize<32, 16>(unprepared, canvas, points, shader);
}

/** @brief Default raster sampling rejects a balanced-sampling request. */
inline void case_raster_default_policy_balanced_sampling() {
  ArenaVector<Fragment> points;
  points.bind(scratch_arena_a, 1);
  rasterize_points(points, {.balanced_sampling = opaque(true)});
}

/** @brief Rasterization requires a shader even for an empty path. */
inline void case_raster_empty_path_null_shader() {
  ArenaVector<Fragment> points;
  points.bind(scratch_arena_a, 1);
  DeathEffect fx;
  Canvas canvas(fx);
  Pipeline<32, 16> pipe;
  Plot::rasterize<32, 16>(pipe, canvas, points, FragmentShaderRef{});
}

/** @brief Rasterization rejects a one-point path with a NaN coordinate. */
inline void case_raster_single_nonfinite_point() {
  ArenaVector<Fragment> points;
  points.bind(scratch_arena_a, 1);
  Fragment point;
  point.pos.x = opaque(std::numeric_limits<float>::quiet_NaN());
  points.push_back(point);
  rasterize_points(points);
}

/**
 * @brief Death case: a plot window over a multi-segment polyline must trap.
 * @details The window narrows one segment's arc fraction.
 */
inline void case_plot_window_multi_segment() {
  ArenaVector<Fragment> points;
  points.bind(scratch_arena_a, 4);
  Fragment f;
  f.pos = math::Vector(1, 0, 0);
  points.push_back(f);
  f.pos = math::Vector(0, 1, 0);
  points.push_back(f);
  f.pos = math::Vector(0, 0, 1);
  points.push_back(f); // 2 segments under a window -> HS_CHECK

  rasterize_points(
      points, {.plot_t_start = opaque(0.25f), .plot_t_end = opaque(0.75f)});
}

/** @brief Scratch sizing rejects zero downsample before dividing. */
inline void case_feedback_scratch_zero() {
  (void)Filter::Pixel::Feedback<32, 16>::uncached_scratch_bytes(opaque(0));
}

/**
 * @brief Death case: a feedback downsample that doesn't divide the resolution must trap.
 * @details The trap fires before any scratch allocation, so no buffers are
 *          needed.
 */
inline void case_feedback_downsample_indivisible() {
  constexpr int W = 32, H = 16;
  DeathEffect fx;
  Canvas c(fx);
  ::Feedback::Style style = ::Feedback::Style::Smoke();
  style.downsample = opaque(5); // 32 % 5 != 0 -> HS_CHECK
  Pipeline<W, H, Filter::Pixel::Feedback<W, H>> pipe{
      Filter::Pixel::Feedback<W, H>(style)};
  pipe.begin_frame(c, 1.0f);
}

/** @brief Begins a 32x16 feedback frame with invalid input.
 * @param style Frame settings.
 * @param width Actual canvas width.
 * @param height Actual canvas height. */
inline void run_invalid_feedback(::Feedback::Style &style, int width,
                                 int height) {
  DeathEffect fx(width, height);
  Canvas canvas(fx);
  using Terminal = Filter::Pixel::Feedback<32, 16>;
  Pipeline<32, 16, Terminal> pipe{Terminal(style)};
  pipe.begin_frame(canvas, 1.0f);
}

/** @brief Feedback rejects a mismatched canvas width. */
inline void case_feedback_canvas_width() {
  ::Feedback::Style style{};
  run_invalid_feedback(style, opaque(16), 16);
}

/** @brief Feedback rejects a mismatched canvas height. */
inline void case_feedback_canvas_height() {
  ::Feedback::Style style{};
  run_invalid_feedback(style, 32, opaque(8));
}

/** @brief Changes one noise setting after synchronization.
 * @param scalar Style member to change. */
inline void run_stale_feedback_noise(auto scalar) {
  Animation::NoiseParams noise{};
  ::Feedback::Style style{};
  style.noise = &noise;
  style.sync_noise();
  style.*scalar += opaque(0.25f);
  run_invalid_feedback(style, 32, 16);
}

/** @brief Feedback rejects a stale noise amplitude. */
inline void case_feedback_stale_amplitude() {
  run_stale_feedback_noise(&::Feedback::Style::amplitude);
}

/** @brief Feedback rejects a stale noise frequency. */
inline void case_feedback_stale_frequency() {
  run_stale_feedback_noise(&::Feedback::Style::frequency);
}

/** @brief Feedback rejects a stale noise speed. */
inline void case_feedback_stale_speed() {
  run_stale_feedback_noise(&::Feedback::Style::speed);
}

/** @brief Feedback rejects a stale noise scale. */
inline void case_feedback_stale_scale() {
  run_stale_feedback_noise(&::Feedback::Style::scale);
}

/** @brief Uncached feedback rejects a scratch arena smaller than its working set. */
inline void case_feedback_uncached_scratch_budget() {
  DeathEffect fx;
  {
    Canvas first(fx);
    first(0, 0) = Pixel(65535, 65535, 65535);
  }
  fx.advance_display();
  Canvas canvas(fx);
  static uint8_t storage[16];
  scratch_arena_a.rebind(storage, sizeof(storage));
  ::Feedback::Style style{};
  Pipeline<32, 16, Filter::Pixel::Feedback<32, 16>> pipe{
      Filter::Pixel::Feedback<32, 16>(style)};
  pipe.begin_frame(canvas, 1.0f);
}

/** @brief Space transform reading each direction's source a column west.
 *  @param v Target direction.
 *  @return Source direction. */
inline math::Vector death_feedback_turn(const math::Vector &v,
                                        const ::Feedback::Style &) {
  return math::rotate(
      v, math::make_rotation(math::Y_AXIS, -2.0f * math::PI_F / 32.0f));
}

/** @brief A lit 32x16 feedback pipeline whose frames split at column time. */
struct DeathSplitFeedback {
  /// Feedback terminal.
  using Terminal = Filter::Pixel::Feedback<32, 16>;
  /// Feedback frame pipeline.
  using Frames = Pipeline<32, 16, Terminal>;
  /// Space warp applied to feedback history.
  ::Feedback::Style style = [] {
    ::Feedback::Style s{};
    s.space_fn = &death_feedback_turn;
    return s;
  }();
  /// Framebuffer owner.
  DeathEffect fx{32, 16, pipeline_config<Frames>()};
  /// Prepared feedback pipeline.
  Frames pipe{Terminal(style)};

  /** @brief Turns on column time and lights two frames of history. */
  DeathSplitFeedback() {
    Spacetime::set_flat_surface(false);
    for (int frame = 0; frame < 2; ++frame) {
      {
        Canvas c(fx);
        for (int y = 0; y < 16; ++y)
          for (int x = 0; x < 32; ++x)
            c(x, y) = Pixel(30000, 30000, 30000);
      }
      fx.advance_display();
    }
  }
};

/** @brief A split frame cannot finish after its scratch bytes are reissued. */
inline void case_feedback_split_frame_reissued() {
  DeathSplitFeedback split;
  Canvas canvas(split.fx);
  const size_t mark = scratch_arena_a.get_offset();
  scratch_arena_a.allocate_n<uint8_t>(16);
  (void)split.pipe.begin_split_frame(canvas, 1.0f);
  const size_t bytes = scratch_arena_a.get_offset() - mark;
  scratch_arena_a.set_offset(mark);
  scratch_arena_a.allocate_n<uint8_t>(bytes);
  split.pipe.finish_frame(canvas);
}

/** @brief Death case: a frame flushed while a split frame awaits its finish
 *  must trap. */
inline void case_feedback_split_frame_unfinished() {
  DeathSplitFeedback split;
  {
    Canvas c(split.fx);
    (void)split.pipe.begin_split_frame(c, 1.0f);
  }
  split.fx.advance_display();
  Canvas c(split.fx);
  (void)split.pipe.begin_frame(c, 1.0f);
}

/**
 * @brief Death case: retuning a screen trail to a non-positive lifetime must trap.
 * @details flush()'s fade progress divides by the lifetime.
 */
inline void case_screen_trails_set_lifetime_nonpositive() {
  Filter::Screen::Trails<8> trails(4);
  trails.set_lifetime(opaque(0));
}

/** @brief A screen trail must age on each frame. */
inline void case_screen_trails_lifetime_over_max() {
  Filter::Screen::Trails<8> trails(opaque(16777217));
  (void)trails;
}

/** @brief Retuning a screen trail must preserve frame-by-frame aging. */
inline void case_screen_trails_set_lifetime_over_max() {
  Filter::Screen::Trails<8> trails(1 << 24);
  trails.set_lifetime(opaque(16777217));
}

/**
 * @brief Death case: a world trail lifetime past the ttl byte must trap.
 * @details World::Trails packs the remaining lifetime into a uint8_t ttl.
 */
inline void case_world_trails_lifetime_over_max() {
  Filter::World::Trails<8> trails(opaque(256)); // lifetime > 255 -> HS_CHECK
  (void)trails;
}

/** @brief Death case: seeding a screen trail before init_storage() must trap. */
inline void case_screen_trails_plot_without_storage() {
  Filter::Screen::Trails<8> trails(4); // no init_storage() -> HS_CHECK
  trails.plot(1.0f, 1.0f, Pixel(1, 1, 1), 0.0f, 1.0f,
              [](float, float, const Pixel &, float, float) {});
}

/** @brief A screen trail flush requires initialized storage. */
inline void case_screen_trails_flush_without_storage() {
  DeathEffect fx;
  Canvas canvas(fx);
  Filter::Screen::Trails<8> trails(4);
  const auto shader = [](float, float, float) { return Color4{}; };
  trails.flush(canvas, ScreenTrailRef(shader), 1.0f,
               [](float, float, const Pixel &, float, float) {});
}

/** @brief Death case: seeding a world trail before init_storage() must trap. */
inline void case_world_trails_plot_without_storage() {
  Filter::World::Trails<8> trails(4); // no init_storage() -> HS_CHECK
  trails.plot(math::Vector(0, 1, 0), Pixel(1, 1, 1), 0.0f, 1.0f,
              [](const math::Vector &, const Pixel &, float, float) {});
}

/** @brief An open path cannot supply a loop seam fragment. */
inline void case_plot_open_loop_seam() {
  constexpr int W = 32, H = 16;
  Fragment seam;
  DeathEffect fx(W, H);
  Canvas canvas(fx);
  Pipeline<W, H> pipeline;
  Plot::draw_fragments<W, H>(
      pipeline, canvas, nullptr, [](const math::Vector &, Fragment &) {},
      {.capacity = 2, .loop_seam = &seam}, [](Fragments &) {});
}

/** @brief Paired point projections require equal row and column counts. */
inline void case_raster_point_projection_pair_mismatch() {
  float rows[3] = {};
  float cols[3] = {};
  (void)Plot::PointProjections::paired({rows, opaque<size_t>(3)},
                                       {cols, opaque<size_t>(2)});
}

/** @brief Rasterization rejects a NaN endpoint in a segment. */
inline void case_raster_nonfinite_point() {
  configure_arenas_default();
  ScratchScope scope(scratch_arena_a);
  Fragments points;
  points.bind(scratch_arena_a, 2);
  Fragment point;
  point.pos = math::Vector(1, 0, 0);
  points.push_back(point);
  point.pos.x = opaque(std::numeric_limits<float>::quiet_NaN());
  points.push_back(point);
  rasterize_points(points);
}

/** @brief A closed loop requires a finite seam position. */
inline void case_raster_nonfinite_seam() {
  configure_arenas_default();
  ScratchScope scope(scratch_arena_a);
  Fragments points;
  points.bind(scratch_arena_a, 2);
  Fragment point;
  point.pos = math::X_AXIS;
  points.push_back(point);
  point.pos = math::Z_AXIS;
  points.push_back(point);
  Fragment seam = points[0];
  seam.pos.x = opaque(std::numeric_limits<float>::quiet_NaN());
  rasterize_points(points, {.loop = Plot::RasterLoop::closed(&seam)});
}

/** @brief Rasterization requires a flag for each segment when edge flags are supplied. */
inline void case_raster_edge_flags_short() {
  configure_arenas_default();
  ScratchScope scope(scratch_arena_a);
  Fragments points;
  points.bind(scratch_arena_a, 3);
  for (int i = 0; i < 3; ++i) {
    Fragment f;
    f.pos = math::Vector(1, 0, 0);
    points.push_back(f);
  }
  uint8_t flags[1] = {Plot::RasterOptions::EDGE_VISIBLE};
  rasterize_points(points,
                   {.projection = Plot::RasterProjection::geodesic(flags)});
}

/**
 * @brief Death case: hoisted point projections shorter than the polyline must
 *        trap.
 * @details rasterize indexes point_rows/point_cols by point index, not edge
 *          index.
 */
inline void case_raster_point_projections_short() {
  configure_arenas_default();
  ScratchScope sc(scratch_arena_a);
  Fragments points;
  points.bind(scratch_arena_a, 3);
  for (int i = 0; i < 3; ++i) {
    Fragment f;
    f.pos = math::Vector(1, 0, 0);
    points.push_back(f);
  }
  float rows[3] = {0.0f, 0.0f, 0.0f};
  float cols[3] = {0.0f, 0.0f, 0.0f};
  rasterize_points(points,
                   {.point_projections = Plot::PointProjections::paired(
                        {rows, opaque<size_t>(2)}, {cols, opaque<size_t>(2)})});
}

/**
 * @brief Death case: a negative feedback fade must trap in sync_hue.
 * @details logf of a negative fade yields NaN, which whitens every feedback
 *          pixel. The guard also catches a NaN fade.
 */
inline void case_feedback_negative_fade() {
  ::Feedback::Style style = ::Feedback::Style::Smoke();
  style.fade = opaque(-0.25f); // logf(negative) -> HS_CHECK
  style.sync_hue();
}

/**
 * @brief Death case: an infinite feedback fade must trap in sync_hue.
 * @details -logf(+INFINITY) is -inf, whose cos/sin reduction is NaN.
 */
inline void case_feedback_infinite_fade() {
  ::Feedback::Style style = ::Feedback::Style::Smoke();
  style.fade = opaque(std::numeric_limits<float>::infinity());
  style.sync_hue();
}

/** @brief Death case: planar chord storage for no vertices traps. */
inline void case_planar_chords_empty_storage() {
  static uint8_t arena_buf[256];
  Arena arena(arena_buf, sizeof(arena_buf));
  Plot::PlanarChords<16, 8> chords;
  chords.init_storage(arena, opaque(0));
}

/** @brief Planar chord draw with selectable preparation state. */
struct PlanarChordGuardFixture {
  /// Preparation applied before drawing.
  enum class Preparation {
    CURRENT,   ///< Canvas clip and sink are prepared.
    NO_SINK,   ///< Sink preparation is omitted.
    NO_CHORDS, ///< Chord preparation is omitted.
    STALE_CLIP ///< Chords are prepared for a different clip.
  };

  /// Backing bytes for chord and point storage.
  uint8_t storage[1024];
  /// Chord and point allocator.
  Arena arena{storage, sizeof(storage)};
  /// Chord rasterizer.
  Plot::PlanarChords<16, 8> chords;
  /// Effect backing the canvas.
  hs_test::StubEffect effect{16, 8};
  /// Target canvas.
  Canvas canvas{effect};
  /// Direct antialiasing sink.
  Filter::Screen::DirectAntiAliasSink<16, 8> sink;
  /// Submitted outline vertices.
  Fragments points;

  /** @brief Constructs a chord draw fixture.
   * @param prep Preparation to apply. */
  explicit PlanarChordGuardFixture(Preparation prep = Preparation::CURRENT) {
    chords.init_storage(arena, 2);
    if (prep != Preparation::NO_SINK)
      sink.prepare(canvas);
    if (prep != Preparation::NO_CHORDS) {
      ClipRegion clip = canvas.clip();
      if (prep == Preparation::STALE_CLIP)
        clip.y_start = opaque(1);
      chords.prepare(clip);
    }
  }

  /** @brief Stores two outline vertices.
   * @param capacity Number of reserved vertex slots. */
  void add_two_points(int capacity) {
    points.bind(arena, capacity);
    points.push_back(Fragment{math::Y_AXIS});
    points.push_back(Fragment{math::Y_AXIS});
  }

  /** @brief Submits the outline to the rasterizer.
   * @param vertices Declared vertex count excluding the closing vertex. */
  void draw(int vertices) {
    chords.draw_closed(sink, canvas, points, vertices, math::Basis{}, Color4{},
                       [](const math::Vector &, Fragment &) {});
  }
};

/** @brief A polyline past the bound chord storage traps. */
inline void case_planar_chords_over_capacity() {
  PlanarChordGuardFixture f;
  f.draw(opaque(3));
}

/** @brief Draws a timed star with optional motion preparation.
 * @param prepare_motion_first Prepare motion before preparing the clip.
 */
inline void draw_timed_planar_chords(bool prepare_motion_first) {
  constexpr int W = 32, H = 16, VERTICES = 6;
  static uint8_t bytes[Plot::PlanarChords<W, H>::storage_bytes(VERTICES) +
                       sizeof(Fragment) * (VERTICES + 1) + 64];
  Arena arena(bytes, sizeof(bytes));
  Plot::PlanarChords<W, H> chords;
  chords.init_storage(arena, VERTICES);
  Fragments points;
  points.bind(arena, VERTICES + 1);
  const auto basis = math::make_basis(math::Quaternion(), math::X_AXIS);
  math::Basis projection_basis;
  const Render::Star star(basis, 0.2f, 3);
  const auto &plane =
      *Plot::PlanarProjection::edge_basis(star, projection_basis);
  using Star = Plot::Star<Plot::PlanarProjection>;
  Star::sample_chart_positions(points, chords.chart_x(), chords.chart_y(), star,
                               Star::radius_trig(0.2f), Star::step_trig(3),
                               plane);
  hs_test::StubEffect effect(W, H);
  Canvas canvas(effect);
  Filter::Screen::DirectAntiAliasSink<W, H> sink;
  sink.prepare(canvas);
  if (prepare_motion_first)
    chords.prepare(canvas, 0.0f);
  chords.prepare(canvas.clip());
  chords.draw_closed(sink, canvas, points, VERTICES, plane,
                     Color4(Pixel(65535, 65535, 65535), 0.5f),
                     {.start = math::RotationMatrix{},
                      .middle = math::RotationMatrix{},
                      .max_intervals = 2,
                      .alternating_radii = true,
                      .reference_chords = false,
                      .contour_speed = 0.0f});
}

/** @brief A timed chord draw rejects clip-only preparation. */
inline void case_planar_chords_motion_unprepared() {
  draw_timed_planar_chords(false);
}

/** @brief Clip preparation retires earlier motion preparation. */
inline void case_planar_chords_motion_reset() {
  draw_timed_planar_chords(true);
}

/** @brief A chord draw rejects a missing closing vertex. */
inline void case_planar_chords_missing_closing_vertex() {
  PlanarChordGuardFixture f;
  f.add_two_points(2);
  f.draw(2);
}

/** @brief A chord draw rejects an unprepared direct sink. */
inline void case_planar_chords_sink_unprepared() {
  PlanarChordGuardFixture f(PlanarChordGuardFixture::Preparation::NO_SINK);
  f.add_two_points(3);
  for (int i = 0; i < 2; ++i) {
    f.chords.chart_x()[i] = 0.0f;
    f.chords.chart_y()[i] = 0.0f;
  }
  f.draw(2);
}

/** @brief A chord draw before prepare traps. */
inline void case_planar_chords_unprepared() {
  PlanarChordGuardFixture f(PlanarChordGuardFixture::Preparation::NO_CHORDS);
  f.draw(2);
}

/** @brief A chord draw rejects a stale clip. */
inline void case_planar_chords_stale_clip() {
  PlanarChordGuardFixture f(PlanarChordGuardFixture::Preparation::STALE_CLIP);
  f.draw(2);
}

/** @brief Death case: band-split storage for under two points traps. */
inline void case_planar_band_split_empty_storage() {
  static uint8_t arena_buf[64];
  Arena arena(arena_buf, sizeof(arena_buf));
  Plot::PlanarBandSplit<16, 8> band_split;
  band_split.init_storage(arena, opaque(1));
}

/** @brief Death case: a band split cannot append to a populated destination. */
inline void case_planar_band_split_nonempty_output() {
  static uint8_t arena_buf[256];
  Arena arena(arena_buf, sizeof(arena_buf));
  Plot::PlanarBandSplit<16, 8> band_split;
  band_split.init_storage(arena, 5);
  Fragments out;
  out.bind(arena, 5);
  out.push_back(Fragment{});
  Fragments ring;
  band_split.split(out, ring, opaque(1), 1, math::Basis{},
                   Plot::ClipBand<16, 8>{});
}

/** @brief Death case: a band split past its bound storage traps. */
inline void case_planar_band_split_over_capacity() {
  static uint8_t arena_buf[1024];
  Arena arena(arena_buf, sizeof(arena_buf));
  Plot::PlanarBandSplit<16, 8> band_split;
  band_split.init_storage(arena, 5);
  Fragments out;
  Fragments ring;
  ring.bind(arena, 3);
  for (int i = 0; i < 3; ++i)
    ring.push_back(Fragment{});
  band_split.split(out, ring, opaque(2), 4, math::Basis{},
                   Plot::ClipBand<16, 8>{});
}

/** @brief A band split rejects a point product beyond the signed-int range. */
inline void case_planar_band_split_large_product() {
  static uint8_t arena_buf[1024];
  Arena arena(arena_buf, sizeof(arena_buf));
  Plot::PlanarBandSplit<16, 8> band_split;
  band_split.init_storage(arena, 5);
  Fragments out, ring;
  ring.bind(arena, 2);
  ring.push_back(Fragment{});
  ring.push_back(Fragment{});
  band_split.split(out, ring, 1, opaque(INT_MAX), math::Basis{},
                   Plot::ClipBand<16, 8>{});
}

/** @brief Death case: a band split with no pieces per edge traps. */
inline void case_planar_band_split_zero_pieces() {
  static uint8_t arena_buf[8192];
  Arena arena(arena_buf, sizeof(arena_buf));
  Plot::PlanarBandSplit<16, 8> band_split;
  band_split.init_storage(arena, 5);
  Fragments out;
  out.bind(arena, 5);
  Fragments ring;
  ring.bind(arena, 9);
  for (int i = 0; i < 9; ++i)
    ring.push_back(Fragment{});
  band_split.split(out, ring, 8, opaque(0), math::Basis{},
                   Plot::ClipBand<16, 8>{});
}

/** @brief Death case: a band split over a ring shorter than edges + 1 traps. */
inline void case_planar_band_split_short_ring() {
  static uint8_t arena_buf[8192];
  Arena arena(arena_buf, sizeof(arena_buf));
  Plot::PlanarBandSplit<16, 8> band_split;
  band_split.init_storage(arena, 5);
  Fragments out;
  out.bind(arena, 5);
  Fragments ring;
  ring.bind(arena, 2);
  ring.push_back(Fragment{});
  ring.push_back(Fragment{});
  band_split.split(out, ring, opaque(2), 1, math::Basis{},
                   Plot::ClipBand<16, 8>{});
}

/**
 * @brief Death case: a face palette shader crossfade without a palette.
 */
inline void case_face_palette_shader_blend_without_palette() {
  static BakedPalette to;
  FacePaletteShader shader;
  shader.set_blend(opaque<const BakedPalette *>(nullptr), &to, 0.5f, 0.25f);
}

/** @brief A face palette shader rejects a null palette. */
inline void case_face_palette_shader_null_palette() {
  static BakedPalette palette;
  FacePaletteShader shader;
  shader.set_palette(&palette);
  death_admitted();
  shader.set_palette(opaque<const BakedPalette *>(nullptr));
}

/**
 * @brief Death case: erasing a direct-raster sink prepared for no canvas.
 * @details PipelineRef drops prepared_for(), so a draw taking the erased handle
 *          cannot check the cached base; the erasure checks it instead.
 */
inline void case_pipeline_ref_erase_not_prepared() {
  constexpr int W = 32, H = 16;
  DeathEffect fx(W, H);
  Canvas c(fx);
  static Filter::Screen::DirectAntiAliasSink<W, H> sink;
  PipelineRef erased(sink, c);
  (void)erased;
}

/** @brief Samples a valid shape before probing invalid input.
 * @tparam Fn Shape sampling function.
 * @param sample Receives fragment storage and a valid (5) or invalid (0) input. */
template <typename Fn> inline void reject_plot_sample_input(Fn sample) {
  reset_globals();
  Fragments points;
  points.bind(scratch_arena_a, 12);
  sample(points, opaque(5));
  if (!points.empty())
    death_admitted();
  points.clear();
  sample(points, opaque(0));
}

/** @brief Draws a valid shape before probing a zero side count.
 * @tparam Fn Shape draw function.
 * @param draw Receives the pipeline, canvas, side count and shader. */
template <typename Fn> inline void reject_plot_draw_input(Fn draw) {
  reset_globals();
  DeathEffect effect;
  Canvas canvas(effect);
  Pipeline<32, 16> pipeline;
  bool shaded = false;
  const auto shader = [&](const math::Vector &, Fragment &fragment) {
    fragment.color = Color4(Pixel(255, 0, 0), 1.0f);
    shaded = true;
  };
  draw(pipeline, canvas, opaque(5), shader);
  if (shaded)
    death_admitted();
  draw(pipeline, canvas, opaque(0), shader);
}

/** @brief Line sampling requires positive density. */
inline void case_plot_line_density() {
  const Fragment a{.pos = math::X_AXIS}, b{.pos = math::Y_AXIS};
  reject_plot_sample_input([&](Fragments &points, int density) {
    Plot::Line::sample(points, a, b, density);
  });
}

/** @brief Ring sampling requires a positive sample count. */
inline void case_plot_ring_samples() {
  reject_plot_sample_input([](Fragments &points, int samples) {
    Plot::Ring::sample(points, Render::Ring(DEATH_IDENTITY_BASIS, 0.5f),
                       samples);
  });
}

/** @brief A ring stride must be positive and divide the half-turn.
 * @param stride Rejected material-grid stride. */
inline void reject_ring_stride(int stride) {
  reset_globals();
  DeathEffect effect;
  Canvas canvas(effect);
  Pipeline<32, 16> pipeline;
  const auto vertex = [](size_t i, float) {
    return math::pixel_to_vector<32, 16>(float(i), 5.0f);
  };
  bool shaded = false;
  const auto shade = [&](const math::Vector &, Fragment &) { shaded = true; };
  const auto draw = [&](int step) {
    Plot::draw_ring_columns<32, 16>(pipeline, canvas, {vertex}, shade, nullptr,
                                    0.0f, step);
  };
  draw(opaque(4));
  if (shaded)
    death_admitted();
  draw(opaque(stride));
}

/** @brief Rejects a zero ring stride. */
inline void case_plot_ring_zero_stride() { reject_ring_stride(0); }

/** @brief Rejects a ring stride that leaves a partial edge. */
inline void case_plot_ring_partial_stride() { reject_ring_stride(5); }

/** @brief A closed ring requires a vertex to repeat. */
inline void case_plot_closed_ring_vertices() {
  reject_plot_sample_input([](Fragments &points, int vertices) {
    Plot::sample_closed_ring(points, vertices,
                             [](int) { return math::X_AXIS; });
  });
}

/** @brief Polygon sampling rejects empty sides. */
inline void case_plot_polygon_sample_sides() {
  reject_plot_sample_input([](Fragments &points, int sides) {
    Plot::Polygon<Plot::GeodesicProjection>::sample(
        points, Render::Polygon(DEATH_IDENTITY_BASIS, 0.5f, sides));
  });
}

/** @brief Polygon drawing rejects empty sides. */
inline void case_plot_polygon_draw_sides() {
  reject_plot_draw_input(
      [](auto &pipeline, Canvas &canvas, int sides, auto shader) {
        Plot::Polygon<Plot::GeodesicProjection>::draw<32, 16>(
            pipeline, canvas,
            Render::Polygon(DEATH_IDENTITY_BASIS, 0.5f, sides), shader);
      });
}

/** @brief Star sampling rejects empty sides. */
inline void case_plot_star_sample_sides() {
  reject_plot_sample_input([](Fragments &points, int sides) {
    Plot::Star<Plot::GeodesicProjection>::sample(
        points, Render::Star(DEATH_IDENTITY_BASIS, 0.5f, sides));
  });
}

/** @brief Continuous Star sampling rejects empty sides. */
inline void case_plot_star_continuous_sides() {
  reject_plot_sample_input([](Fragments &points, int sides) {
    Plot::Star<Plot::GeodesicProjection>::sample_continuous(
        points, Render::Star(DEATH_IDENTITY_BASIS, 0.5f, sides));
  });
}

/** @brief Cached Star position sampling rejects empty sides. */
inline void case_plot_star_positions_sides() {
  reject_plot_sample_input([](Fragments &points, int sides) {
    using Star = Plot::Star<Plot::GeodesicProjection>;
    Star::sample_positions(points,
                           Render::Star(DEATH_IDENTITY_BASIS, 0.5f, sides),
                           Star::radius_trig(0.5f), Star::step_trig(5));
  });
}

/** @brief Star drawing rejects empty sides. */
inline void case_plot_star_draw_sides() {
  reject_plot_draw_input(
      [](auto &pipeline, Canvas &canvas, int sides, auto shader) {
        Plot::Star<Plot::GeodesicProjection>::draw<32, 16>(
            pipeline, canvas, Render::Star(DEATH_IDENTITY_BASIS, 0.5f, sides),
            shader);
      });
}

/** @brief Continuous Star drawing rejects empty sides. */
inline void case_plot_star_draw_continuous_sides() {
  reject_plot_draw_input(
      [](auto &pipeline, Canvas &canvas, int sides, auto shader) {
        Plot::Star<Plot::GeodesicProjection>::draw_continuous<32, 16>(
            pipeline, canvas, Render::Star(DEATH_IDENTITY_BASIS, 0.5f, sides),
            shader);
      });
}

/** @brief Flower sampling rejects empty sides. */
inline void case_plot_flower_sample_sides() {
  reject_plot_sample_input([](Fragments &points, int sides) {
    Plot::Flower::sample(points,
                         Render::Flower(DEATH_IDENTITY_BASIS, 0.5f, sides));
  });
}

/** @brief Flower drawing rejects empty sides. */
inline void case_plot_flower_draw_sides() {
  reject_plot_draw_input(
      [](auto &pipeline, Canvas &canvas, int sides, auto shader) {
        Plot::Flower::draw<32, 16>(
            pipeline, canvas, Render::Flower(DEATH_IDENTITY_BASIS, 0.5f, sides),
            shader);
      });
}

/** @brief Plotting a star rejects a chart basis with a different normal. */
inline void case_star_mismatched_chart() {
  using Star = Plot::Star<Plot::PlanarProjection>;
  Fragments points;
  float x[10], y[10];
  const auto basis = math::make_basis(math::Quaternion(), math::X_AXIS);
  const auto wrong = math::make_basis(math::Quaternion(), math::Y_AXIS);
  Star::sample_chart_positions(points, x, y, Render::Star(basis, 0.5f, 5),
                               Star::radius_trig(0.5f), Star::step_trig(5),
                               wrong);
}

/** @brief Plotting a star rejects cached trigonometry for a different radius. */
inline void case_star_mismatched_radius_cache() {
  using Star = Plot::Star<Plot::PlanarProjection>;
  Fragments points;
  const auto basis = math::make_basis(math::Quaternion(), math::X_AXIS);
  Star::sample_positions(points, Render::Star(basis, 0.5f, 5),
                         Star::radius_trig(0.75f), Star::step_trig(5));
}

/** @brief Plotting a star rejects cached trigonometry for a different point count. */
inline void case_star_mismatched_step_cache() {
  using Star = Plot::Star<Plot::PlanarProjection>;
  Fragments points;
  const auto basis = math::make_basis(math::Quaternion(), math::X_AXIS);
  Star::sample_positions(points, Render::Star(basis, 0.5f, 5),
                         Star::radius_trig(0.5f), Star::step_trig(6));
}

/** @brief Screen trails reject a second storage initialization. */
inline void case_screen_storage_twice() {
  static uint8_t storage[8192];
  Arena arena(storage, sizeof(storage));
  Filter::Screen::Trails<4> stage(10);
  stage.init_storage(arena);
  stage.init_storage(arena);
}

/** @brief World trails reject a second storage initialization. */
inline void case_world_storage_twice() {
  static uint8_t storage[8192];
  Arena arena(storage, sizeof(storage));
  Filter::World::Trails<4> stage(10);
  stage.init_storage(arena);
  stage.init_storage(arena);
}

/** @brief Pixel feedback rejects a second storage initialization. */
inline void case_feedback_storage_twice() {
  static uint8_t storage[8192];
  Arena arena(storage, sizeof(storage));
  ::Feedback::Style style{};
  Filter::Pixel::Feedback<16, 8> stage(style);
  stage.init_storage(arena);
  stage.init_storage(arena);
}

/** @brief Direct anti-aliasing requires a canvas matching the sink dimensions. */
inline void case_direct_sink_wrong_dimensions() {
  hs_test::StubEffect effect(16, 8);
  Canvas canvas(effect);
  Filter::Screen::DirectAntiAliasSink<32, 8> sink;
  sink.prepare(canvas);
}

/** @brief Floating-point plotting requires a prepared direct sink. */
inline void case_direct_sink_unprepared_plot() {
  hs_test::StubEffect effect(16, 8);
  Canvas canvas(effect);
  Filter::Screen::DirectAntiAliasSink<16, 8> sink;
  sink.plot(canvas, 2.0f, 2.0f, Pixel(65535, 0, 0), 0, 1);
}

/** @brief Integer plotting requires a prepared direct sink. */
inline void case_direct_sink_unprepared_integer_plot() {
  hs_test::StubEffect effect(16, 8);
  Canvas canvas(effect);
  Filter::Screen::DirectAntiAliasSink<16, 8> sink;
  sink.plot(canvas, 2, 2, Pixel(65535, 0, 0), 0, 1);
}

/** @brief Composed spatial copies must fit the walk index. */
inline void case_spatial_copy_count_overflow() {
  using Stage = Filter::World::Replicate<288>;
  const Stage stage(opaque(256));
  Pipeline<288, 144, Stage, Stage, Stage, Stage> pipe(stage, stage, stage,
                                                      stage);
  (void)pipe.copy_count();
}

/** @brief Vertex replication requires vertices for every output copy. */
inline void case_vertex_replicate_short_input() {
  std::array<math::Vector, 2> vertices{};
  Filter::World::VertexReplicate<3> replicate(vertices);
}

/** @brief Worldline frames reject counts exceeding bound storage. */
inline void case_worldline_frame_capacity() {
  uint8_t bytes[1024];
  Arena arena(bytes, sizeof(bytes));
  Spacetime::Worldlines<> lines;
  lines.bind(arena, 1);
  lines.begin_frame(1, false);
  death_admitted();
  lines.begin_frame(opaque<size_t>(2), false);
}

/** @brief Point routing rejects a plot before preparation. */
inline void case_point_route_without_prepare() {
  constexpr int W = 32, H = 16;
  DeathEffect fx(W, H);
  Canvas canvas(fx);
  Pipeline<W, H> pipe;
  Plot::PointRoute<W, H> valid;
  valid.prepare(canvas, 0.0f);
  const math::Vector POINT(1, 0, 0);
  const auto start = [&] { return POINT; };
  const auto shade = [] { return Color4(Pixel(1, 0, 0), 1.0f); };
  valid.plot(pipe, canvas, POINT, start, shade);
  death_admitted();
  Plot::PointRoute<W, H> unprepared;
  unprepared.plot(pipe, canvas, POINT, start, shade);
}

/** @brief Timed pipeline erasure rejects an unprepared direct sink. */
inline void case_pipeline_ref_timed_erase_not_prepared() {
  constexpr int W = 32, H = 16;
  DeathEffect fx(W, H);
  Canvas canvas(fx);
  Filter::Screen::DirectAntiAliasSink<W, H> ready;
  ready.prepare(canvas);
  PipelineRef valid(ready, canvas, Spacetime::Timed{});
  (void)valid;
  death_admitted();
  Filter::Screen::DirectAntiAliasSink<W, H> unprepared;
  PipelineRef invalid(unprepared, canvas, Spacetime::Timed{});
  (void)invalid;
}

/** @brief A Mobius placement rejects a singular endpoint. */
inline void case_mobius_placement_singular_endpoint() {
  math::MobiusParams controls;
  Render::MobiusPlacement placement(controls);
  placement.advance();
  controls =
      math::MobiusParams(1.3f, 0.2f, 0.25f, -0.1f, 0.15f, 0.3f, 0.9f, 0.0f);
  placement.advance();
  if (placement.active())
    death_admitted();
  controls = math::MobiusParams(opaque(1.0f), 0, 1, 0, 1, 0, 1, 0);
  placement.advance();
}

/** @brief A Mobius placement rejects a nonfinite endpoint on reset(). */
inline void case_mobius_placement_nonfinite_endpoint() {
  math::MobiusParams controls;
  Render::MobiusPlacement placement(controls);
  placement.reset();
  death_admitted();
  controls.b.re = opaque(std::numeric_limits<float>::infinity());
  placement.reset();
}

/** @brief Polyline column chains require composed poses when transform is not identity. */
inline void case_polyline_column_chains_missing_poses() {
  constexpr int W = 32, H = 16;
  DeathEffect effect(W, H);
  Canvas canvas(effect);
  const math::MobiusParams identity;
  Render::MobiusPlacement placement(identity);
  placement.advance();
  Pipeline<W, H, Filter::World::Mobius> pipeline{
      Filter::World::Mobius(placement)};
  auto dummy = [](const auto &, float, const math::RotationMatrix &,
                  const math::RotationMatrix &, const math::RotationMatrix &,
                  auto &) {};
  Plot::Polyline::run_column_chains<W, H, 2>(pipeline, canvas, nullptr, 0.0f,
                                             dummy);
}

/** @brief open_geodesic rasterize rejects omit_end unless allow_omit_end is set. */
inline void case_open_geodesic_rejects_omit_end() {
  constexpr int W = 32, H = 16;
  DeathEffect effect(W, H);
  Canvas canvas(effect);
  Pipeline<W, H> pipeline;
  uint8_t storage[512];
  Arena arena(storage, sizeof(storage));
  Fragments pts(arena, 2);
  pts.push_back(Fragment{math::Vector(1, 0, 0)});
  pts.push_back(Fragment{math::Vector(0, 1, 0)});
  auto shader = [](const math::Vector &, Fragment &f) {
    f.color = Color4(Pixel(1, 0, 0), 1.0f);
  };
  constexpr Plot::RasterConfig CFG{.open_geodesic = true,
                                   .allow_omit_end = false};
  Plot::RasterOptions opts{};
  Plot::rasterize<W, H, CFG>(pipeline, canvas, pts, shader, opts);
  death_admitted();
  opts.omit_end = opaque(true);
  Plot::rasterize<W, H, CFG>(pipeline, canvas, pts, shader, opts);
}

/** @brief A world trail lifetime must fit its TTL byte. */
inline void case_world_trails_set_lifetime_over_max() {
  Filter::World::Trails<8> trails(4);
  trails.set_lifetime(opaque(256));
}

/** @brief A world trail flush requires initialized storage. */
inline void case_world_trails_flush_without_storage() {
  Filter::World::Trails<8> trails(4);
  const auto shader = [](const math::Vector &, float) { return Color4{}; };
  trails.flush(WorldTrailRef(shader), 1.0f,
               [](const math::Vector &, const Pixel &, float, float) {});
}

/** @brief A face edge index must name a vertex in the mesh. */
inline void case_plot_mesh_face_vertex_out_of_range() {
  constexpr int W = 32, H = 16;
  OverCapacityMockMesh mesh;
  mesh.fi[1] = opaque<uint16_t>(1);
  DeathEffect effect(W, H);
  Canvas canvas(effect);
  Pipeline<W, H> pipeline;
  Plot::Mesh::draw<W, H>(pipeline, canvas, mesh,
                         [](const math::Vector &, Fragment &) {});
}

/** @brief An explicit edge index must name a vertex in the mesh. */
inline void case_plot_mesh_edge_vertex_out_of_range() {
  constexpr int W = 32, H = 16;
  DeathEffect effect(W, H);
  Canvas canvas(effect);
  Pipeline<W, H> pipeline;
  const math::Vector vertices[] = {math::X_AXIS};
  const Plot::Mesh::VertexSpan mesh{vertices};
  ArenaVector<Plot::Mesh::Edge> edges(scratch_arena_a, 1);
  edges.push_back({0, opaque<uint16_t>(1)});
  Plot::Mesh::draw<W, H>(pipeline, canvas, mesh, edges,
                         [](const math::Vector &, Fragment &) {});
}

/** @brief Trail-edge gating requires at least two points. */
inline void case_plot_gate_single_trail_point() {
  constexpr int W = 32, H = 16;
  DeathEffect effect(W, H);
  Canvas canvas(effect);
  Pipeline<W, H> pipeline;
  Fragments trail(scratch_arena_a, 1);
  trail.push_back(Fragment{});
  uint8_t flags = 0;
  Plot::gate_trail_edges<W, H>(pipeline, canvas.clip(), canvas.clip().x_clip(),
                               trail, &flags);
}

} // namespace hs_test::death_tests
