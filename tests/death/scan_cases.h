/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file
 * @brief Death cases for scan and radial-surface guards. */

#include "tests/death/context.h"
#include "tests/death/fixtures.h"
#include "core/render/scan/polar_rows.h"

namespace hs_test::death_tests {

/**
 * @brief Draws a triangle mesh with either missing face offsets or an
 *        out-of-range face index.
 * @param omit_offsets Selects the missing-offset guard before index validation.
 */
inline void scan_mesh_invalid_fixture(bool omit_offsets) {
  constexpr int W = 32, H = 16;
  static uint8_t geom_buf[1024];
  static uint8_t scratch_buf[64 * 1024];
  Arena geom(geom_buf, sizeof(geom_buf));
  Arena scratch(scratch_buf, sizeof(scratch_buf));

  MeshState mesh;
  build_death_triangle(mesh, geom);
  if (omit_offsets)
    mesh.face_offsets.clear();
  else
    mesh.faces[2] = opaque<uint16_t>(3);

  DeathEffect fx(W, H);
  Canvas c(fx);
  Pipeline<W, H> pipe;
  Scan::Mesh::draw<W, H>(
      pipe, c, mesh, [](const math::Vector &, Fragment &) {}, scratch);
}

/** @brief Controls the scan selector and malformed face data. */
struct ScanSelectorIndexOptions {
  bool visibility = false; ///< Selects visibility instead of moving faces.
  uint16_t bad_index = 0;  ///< Invalid face vertex index.
  bool omit_offsets =
      false; ///< Removes face offsets instead of corrupting an index.
  uint16_t bad_offset = 0; ///< Invalid start offset of the first face.
};

/** @brief Selects a valid mesh before rejecting malformed face data.
 * @param options Selector and malformed face data controls. */
inline void
scan_selector_index_fixture(const ScanSelectorIndexOptions &options) {
  const auto &[visibility, bad_index, omit_offsets, bad_offset] = options;
  constexpr int W = 32, H = 16;
  uint8_t geometry_storage[1024], frame_storage[4096];
  Arena geometry(geometry_storage, sizeof(geometry_storage));
  Arena frame(frame_storage, sizeof(frame_storage));
  MeshState mesh;
  build_death_triangle(mesh, geometry);
  DeathEffect fx(W, H);
  Canvas canvas(fx);
  Scan::ColumnBasis basis;
  uint8_t moving[3] = {1, 1, 1};
  uint16_t columns[2] = {};
  const auto select = [&] {
    if (visibility)
      Scan::select_mesh_visibility<W, H>(
          canvas.clip(), mesh, [](const math::Vector &p) { return p; }, 0.0f,
          frame, basis);
    else
      Scan::pick_moving_faces<W>(canvas, mesh, moving, 0.0f, columns);
  };
  select();
  death_admitted();
  if (omit_offsets)
    mesh.face_offsets.clear();
  else if (bad_offset)
    mesh.face_offsets[0] = opaque<uint16_t>(bad_offset);
  else
    mesh.faces[2] = opaque<uint16_t>(bad_index);
  select();
}

/** @brief Radial surface family shared by the radial surface death cases. */
using DeathRadialSurface = Scan::RadialSurface<4, 8>;

/**
 * @brief Draws the ring stack used by the admission death cases.
 * @param shapes Array of rings indexed by slot.
 * @param n_rings Number of rings passed to draw.
 * @param slot_by_ring State slot mapping.
 * @param n_slots Number of slots passed to draw.
 */
inline void draw_death_ring_stack(const SDF::DistortedRing *shapes, int n_rings,
                                  const int8_t *slot_by_ring, int n_slots) {
  constexpr int W = 32, H = 16;
  hs_test::StubEffect fx(W, H);
  Pipeline<W, H> pipeline;
  Canvas canvas(fx);
  static Scan::DistortedRingStack::CandidateTable<W, H> table;
  Scan::DistortedRingStack::draw<W, H>(
      pipeline, canvas, n_rings, shapes, slot_by_ring, n_slots, table,
      [](int, const math::Vector &, Fragment &) {});
}

/** @brief Distortion samples for the ring stack admission cases. */
inline constexpr float DEATH_RING_STACK_KNOTS[] = {0.0f, 0.01f, 0.0f, -0.01f};

/** @brief Builds a ring that a distorted ring stack admits.
 * @return Knot-distorted great-circle ring. */
inline SDF::DistortedRing death_stack_ring() {
  return SDF::DistortedRing(Render::Ring(DEATH_IDENTITY_BASIS, 1.0f), 0.05f,
                            DEATH_RING_STACK_KNOTS, 4, nullptr);
}

/** @brief A ring stack cannot expose more slots than its signed index can address. */
inline void case_scan_ring_stack_too_many_slots() {
  const SDF::DistortedRing ring = death_stack_ring();
  const int8_t SLOT_BY_RING[1] = {0};
  draw_death_ring_stack(&ring, 1, SLOT_BY_RING, opaque(INT8_MAX + 1));
}

/** @brief A ring stack cannot exceed the candidate table's ring index range. */
inline void case_scan_ring_stack_too_many_rings() {
  const SDF::DistortedRing ring = death_stack_ring();
  int8_t slot_by_ring[256];
  for (int8_t &s : slot_by_ring)
    s = -1;
  slot_by_ring[0] = 0;
  draw_death_ring_stack(&ring, opaque(256), slot_by_ring, 1);
}

/** @brief Death case: the scan ring stack rejects a ring with a phase origin. */
inline void case_scan_ring_stack_phased_ring() {
  const SDF::DistortedRing ring(
      Render::Ring(DEATH_IDENTITY_BASIS, 1.0f, opaque(0.5f)), 0.05f,
      DEATH_RING_STACK_KNOTS, 4, nullptr);
  const int8_t SLOT_BY_RING[1] = {0};
  draw_death_ring_stack(&ring, 1, SLOT_BY_RING, 1);
}

/** @brief A ring stack requires baked distortion knots in place of a callback. */
inline void case_scan_ring_stack_callback_ring() {
  const SDF::DistortedRing ring(
      Render::DistortedRing(Render::Ring(DEATH_IDENTITY_BASIS, 1.0f),
                            [](float) { return 0.0f; }),
      0.05f, opaque(0.01f));
  const int8_t SLOT_BY_RING[1] = {0};
  draw_death_ring_stack(&ring, 1, SLOT_BY_RING, 1);
}

/**
 * @brief Death case: the shader rejects a clip beyond its LUT width.
 * @details Direct construction exercises the downstream guard independently
 *          of the Effect setters.
 */
inline void case_scan_clip_out_of_bounds() {
  constexpr int W = 32, H = 16;
  ClipRegion cr;
  cr.x_end = opaque(W + 1);
  cr.y_end = H;
  cr.margin = 0;
  cr.w = W;
  cr.h = H;
  Scan::Shader::check_lut_domain<W, H>(cr);
}

/**
 * @brief Death case: the shader rejects a render band past the canvas rows.
 */
inline void case_scan_clip_rows_out_of_bounds() {
  constexpr int W = 32, H = 16;
  ClipRegion cr;
  cr.x_end = W;
  cr.y_end = opaque(H + 1);
  cr.margin = 0;
  cr.w = W;
  cr.h = opaque(H + 1);
  Scan::Shader::check_lut_domain<W, H>(cr);
}

/** @brief The incoming north strip cannot store the first render rows. */
inline void case_scan_frozen_grains_seed_incoming_north() {
  using Strip = Scan::FrozenGrains;
  DeathEffect fx(Strip::CANVAS_WIDTH, Strip::CANVAS_HEIGHT,
                 {.replaces_frame = true});
  fx.set_margin(Strip::MARGIN);
  fx.set_clip(0, Strip::BAND, 0, Strip::ARM_WIDTH);
  fx.fix_display_band();
  Canvas canvas(fx);
  Scan::FrozenGrainKeys keys;
  keys.acquire(canvas, 1, true).seed(canvas);
}

/**
 * @brief Death case: a scan rejects a canvas that is not its <W, H>.
 */
inline void case_scan_canvas_dim_mismatch() {
  constexpr int W = 32, H = 16;
  DeathEffect fx(W, opaque(H + 1));
  Canvas c(fx);
  Scan::check_canvas_dims<W, H>(c);
}

/**
 * @brief Death case: a flat-surface scan rejects an empty time-aware shader.
 */
inline void case_scan_timed_shader_empty() {
  constexpr int W = 32, H = 16;
  DeathEffect effect(W, H);
  Canvas canvas(effect);
  Pipeline<W, H> pipeline;
  Spacetime::set_flat_surface(true);
  const SDF::Line line(math::X_AXIS, math::Z_AXIS, 0.1f);
  Scan::rasterize<W, H>(pipeline, canvas, line, TimedShaderRef(nullptr));
}

/**
 * @brief Death case: a scan rejects a direct-raster sink prepared for no
 *        canvas.
 */
inline void case_scan_pipeline_not_prepared() {
  constexpr int W = 32, H = 16;
  DeathEffect fx(W, H);
  Canvas c(fx);
  static Filter::Screen::DirectAntiAliasSink<W, H> sink;
  Scan::check_pipeline_prepared(sink, c);
}

/** @brief Admits a four-stroke draw below its reach limit, then probes beyond it.
 * @param strip Whether the width controls a translated strip. */
inline void reject_four_stroke_reach(bool strip) {
  constexpr int W = 32, H = 16;
  DeathEffect fx(W, H);
  Canvas canvas(fx);
  Pipeline<W, H> pipeline;
  const SDF::Line shape(math::X_AXIS, math::Z_AXIS, 0.1f);
  const auto base = [](const math::Vector &, Fragment &f) {
    f.color = Color4(255, 255, 255, 1.0f);
  };
  Scan::FourStrokeMaterial material{{.width = 2.0f}, base};
  if (strip)
    material.strip_direction = FourStroke::Direction{1, 0};
  Scan::rasterize<W, H>(pipeline, canvas, shape, material);
  death_admitted();
  material.controls.width = opaque(strip ? 2.625f : 2.5f);
  Scan::rasterize<W, H>(pipeline, canvas, shape, material);
}

/** @brief Rejects a contrast band extending beyond the sampled tile. */
inline void case_scan_four_stroke_contrast_reach() {
  reject_four_stroke_reach(false);
}

/** @brief Rejects a translated strip extending beyond the sampled tile. */
inline void case_scan_four_stroke_strip_reach() {
  reject_four_stroke_reach(true);
}

/**
 * @brief Death case: vertex deformation without the frame's column-time
 *        state.
 */
inline void case_scan_deformation_without_column_time() {
  constexpr int W = 32, H = 16;
  DeathEffect fx(W, H);
  Canvas c(fx);
  MeshState mesh;
  const uint16_t COLUMNS[2] = {0, 0};
  Scan::deform_mesh<W, H>(
      c, mesh,
      Scan::VertexCapture{.active = true,
                          .columns = COLUMNS,
                          .moving = nullptr,
                          .start = nullptr,
                          .reach = 0.1f},
      scratch_arena_a, [](size_t, float) { return math::Vector(1, 0, 0); },
      [] {});
}

/** @brief Death case: absent face offsets must trap. */
inline void case_scan_mesh_missing_offsets() {
  scan_mesh_invalid_fixture(true);
}

/** @brief Visibility selection rejects a mesh without face offsets. */
inline void case_scan_visibility_missing_offsets() {
  scan_selector_index_fixture({.visibility = true, .omit_offsets = true});
}

/** @brief Moving-face selection rejects a mesh without face offsets. */
inline void case_scan_moving_missing_offsets() {
  scan_selector_index_fixture({.visibility = false, .omit_offsets = true});
}

/** @brief Visibility selection rejects a face span outside the index array. */
inline void case_scan_visibility_face_span_out_of_range() {
  scan_selector_index_fixture({.visibility = true, .bad_offset = 1});
}

/** @brief Moving-face selection rejects a face span outside the index array. */
inline void case_scan_moving_face_span_out_of_range() {
  scan_selector_index_fixture({.visibility = false, .bad_offset = 1});
}

/** @brief Death case: a face index past the vertex pool must trap. */
inline void case_scan_mesh_face_index_out_of_range() {
  scan_mesh_invalid_fixture(false);
}

/** @brief Visibility selection rejects an index just past the vertex pool. */
inline void case_scan_visibility_face_index_out_of_range() {
  scan_selector_index_fixture({.visibility = true, .bad_index = 3});
}

/** @brief Visibility selection rejects the largest face index. */
inline void case_scan_visibility_face_index_max() {
  scan_selector_index_fixture({.visibility = true, .bad_index = UINT16_MAX});
}

/** @brief Moving-face selection rejects an index just past the vertex pool. */
inline void case_scan_moving_face_index_out_of_range() {
  scan_selector_index_fixture({.visibility = false, .bad_index = 3});
}

/** @brief Moving-face selection rejects the largest face index. */
inline void case_scan_moving_face_index_max() {
  scan_selector_index_fixture({.visibility = false, .bad_index = UINT16_MAX});
}

/**
 * @brief Death case: a class bake naming a class the class table does not hold.
 */
inline void case_scan_mesh_class_id_out_of_range() {
  constexpr int W = 32, H = 16;
  static uint8_t geom_buf[4096];
  static uint8_t scratch_buf[64 * 1024];
  Arena geom(geom_buf, sizeof(geom_buf));
  Arena scratch(scratch_buf, sizeof(scratch_buf));

  MeshState mesh;
  build_death_triangle(mesh, geom);

  MeshOps::MeshClassBake bake;
  bake.classes.bind(geom, 1);
  bake.face_recs.bind(geom, 1);
  bake.face_recs.push_back({opaque<uint8_t>(0), 0, 0}); // no class founded

  DeathEffect fx(W, H);
  Canvas c(fx);
  Pipeline<W, H> pipe;
  Scan::Mesh::draw<W, H>(
      pipe, c, mesh, [](const math::Vector &, Fragment &) {}, scratch, &bake);
}

/** @brief Traps when visibility bits belong to a differently sized mesh. */
inline void case_scan_mesh_visibility_dimensions() {
  constexpr int W = 32, H = 16;
  uint8_t storage[32768], starts[4096];
  Arena frame(storage, sizeof(storage)), start(starts, sizeof(starts));
  DeathEffect fx(W, H);
  Canvas canvas(fx);
  MeshState mesh;
  build_death_triangle(mesh, frame);
  mesh.vertices.bind(frame, 9);
  math::Vector previous[9];
  const auto rotation = math::make_rotation(math::Z_AXIS, 0.2f);
  for (int i = 0; i < 9; ++i) {
    const auto v = i == 1 ? math::Y_AXIS : i == 2 ? math::Z_AXIS : math::X_AXIS;
    previous[i] = math::rotate(v, rotation);
    if (i < 8)
      mesh.vertices.push_back(v);
  }
  const Scan::ModelPath path{mesh.vertices.data(), previous};
  math::Orientation<> orientation;
  auto basis = Scan::prepare_column_basis<W, H>(frame, orientation, true);
  uint8_t bits = 255;
  basis.mesh.visible_faces = &bits;
  basis.mesh.visible_vertices = &bits;
  basis.mesh.visibility_face_count = 1;
  basis.mesh.visibility_vertex_count = 8;
  Scan::ColumnBasisScope scope(canvas, basis);
  const auto plan = [&] {
    ScratchScope frame_scope(frame), start_scope(start);
    return Scan::plan_motion<W>(canvas, mesh, path, 0.2f, Scan::NoRipples{},
                                Scan::EndpointCamera::none(), frame, start)
        .active;
  };
  if (plan())
    death_admitted();
  mesh.vertices.push_back(math::X_AXIS);
  plan();
}

/** @brief Traps when a pole-LOD block probe lands past the face's report
 *         radius. */
inline void case_scan_face_block_probe_past_report_radius() {
  constexpr int W = 96, H = 64, HV = H + hs::H_OFFSET;
  Render::pole_lod_aggressiveness = 1.0f;
  math::Vector verts[6];
  uint16_t idx[6];
  death_cap_ring(verts, 6);
  for (int i = 0; i < 6; ++i)
    idx[i] = static_cast<uint16_t>(i);
  static hs_test::StubEffect fx(W, H);
  static Pipeline<W, H> pipeline;
  static SDF::FaceScratchBuffer scratch;
  Canvas canvas(fx);
  SDF::PreparedFace face(std::span<const math::Vector>(verts, 6),
                         std::span<const uint16_t>(idx, 6), scratch, HV, H,
                         &canvas.clip(), nullptr, SDF::BOUNDS_MARGIN);
  auto shader = [](const math::Vector &, Fragment &f) {
    f.color = Color4(Pixel(60000, 45000, 30000), 1.0f);
  };
  Scan::rasterize_face<W, H, Pipeline<W, H>>(pipeline, canvas, face, shader);
  death_admitted();
  PreparedFaceTestAccess::report_reach_sq(face) = 0.0f;
  Scan::rasterize_face<W, H, Pipeline<W, H>>(pipeline, canvas, face, shader);
}

/** @brief Visibility bits cannot describe a mesh with an extra face. */
inline void case_scan_mesh_visibility_face_count() {
  uint8_t visible = 1;
  Scan::detail::MeshPass pass;
  pass.visible_faces = &visible;
  pass.visibility_face_count = 1;
  pass.visibility_vertex_count = 3;
  Scan::check_mesh_pass(pass, 1, 3);
  death_admitted();
  Scan::check_mesh_pass(pass, 2, 3);
}

/** @brief Checks a triangle selection against a differently sized mesh.
 * @param faces Consumer face count.
 * @param vertices Consumer vertex count. */
inline void mesh_selection_mismatch(size_t faces, size_t vertices) {
  uint8_t selected = 0;
  Scan::detail::MeshPass pass;
  pass.selected_faces = &selected;
  pass.selection_face_count = 1;
  pass.selection_vertex_count = 3;
  Scan::check_mesh_pass(pass, 1, 3);
  death_admitted();
  Scan::check_mesh_pass(pass, faces, vertices);
}

/** @brief A deformation pass rejects an extra vertex. */
inline void case_scan_mesh_selection_dimensions() {
  mesh_selection_mismatch(1, 4);
}

/** @brief A deformation pass rejects an extra face. */
inline void case_scan_mesh_selection_face_count() {
  mesh_selection_mismatch(2, 3);
}

/** @brief Active deformation rejects an absent azimuth table. */
inline void case_scan_deformation_without_azimuth() {
  constexpr int W = 32, H = 16;
  DeathEffect fx(W, H);
  Canvas canvas(fx);
  MeshState mesh;
  const uint16_t COLUMNS[2] = {};
  Scan::ColumnBasis basis;
  Scan::ColumnBasisScope scope(canvas, basis);
  const auto vertex = [](size_t, float) { return math::Vector(1, 0, 0); };
  Scan::deform_mesh<W, H>(canvas, mesh,
                          Scan::VertexCapture{.active = false,
                                              .columns = COLUMNS,
                                              .moving = nullptr,
                                              .start = nullptr,
                                              .reach = 0.1f},
                          scratch_arena_a, vertex, [] {});
  death_admitted();
  Scan::deform_mesh<W, H>(canvas, mesh,
                          Scan::VertexCapture{.active = true,
                                              .columns = COLUMNS,
                                              .moving = nullptr,
                                              .start = nullptr,
                                              .reach = 0.1f},
                          scratch_arena_a, vertex, [] {});
}

/** @brief Triangle and scratch storage for moving mesh plans. */
struct MovingTriangle {
  static constexpr int W = 32;         ///< Canvas width.
  static constexpr int H = 16;         ///< Canvas height.
  static constexpr float ANGLE = 0.2f; ///< Motion in radians.

  uint8_t geometry_storage[1024]; ///< Mesh storage.
  uint8_t frame_storage[32768];   ///< Frame scratch.
  uint8_t start_storage[4096];    ///< Start-pose scratch.
  Arena geometry{geometry_storage, sizeof(geometry_storage)}; ///< Mesh arena.
  Arena frame{frame_storage, sizeof(frame_storage)};          ///< Frame arena.
  Arena start{start_storage, sizeof(start_storage)}; ///< Start-pose arena.
  MeshState mesh;                                    ///< Current triangle.
  math::Vector previous[3];                          ///< Previous triangle.
  DeathEffect fx{W, H};                              ///< Canvas owner.
  Canvas canvas{fx};                                 ///< Motion target.

  /** @brief Builds the two endpoint triangles. */
  MovingTriangle() {
    build_death_triangle(mesh, geometry);
    const auto rotation = math::make_rotation(math::Z_AXIS, ANGLE);
    for (size_t index = 0; index < 3; ++index)
      previous[index] = math::rotate(mesh.vertices[index], rotation);
  }
  MovingTriangle(const MovingTriangle &) = delete;
  MovingTriangle &operator=(const MovingTriangle &) = delete;

  /** @brief Borrows the endpoint vertices.
   * @return Model path for the triangle. */
  Scan::ModelPath path() const { return {mesh.vertices.data(), previous}; }
};

/** @brief Active deformation rejects an open render-x window. */
inline void case_scan_deformation_in_window() {
  MovingTriangle triangle;
  math::Orientation<> orientation;
  auto basis = Scan::prepare_column_basis<MovingTriangle::W, MovingTriangle::H>(
      triangle.frame, orientation, true);
  Scan::ColumnBasisScope scope(triangle.canvas, basis);
  const uint16_t COLUMNS[2] = {Scan::HELD_FACE_COLUMN, 0};
  const uint8_t MOVING[3] = {};
  const auto deform = [&](bool active) {
    Scan::deform_mesh<MovingTriangle::W, MovingTriangle::H>(
        triangle.canvas, triangle.mesh,
        Scan::VertexCapture{active, COLUMNS, MOVING, nullptr, 0.0f},
        triangle.frame,
        [&](size_t i, float) { return triangle.mesh.vertices[i]; }, [] {});
  };
  deform(true);
  TimeWindowScope window(triangle.canvas, 0, MovingTriangle::W / 4);
  deform(false);
  death_admitted();
  deform(true);
}

/** @brief Moving mesh planning rejects an absent column azimuth table. */
inline void case_scan_motion_without_azimuth() {
  MovingTriangle triangle;
  math::Orientation<> orientation;
  auto basis = Scan::prepare_column_basis<MovingTriangle::W, MovingTriangle::H>(
      triangle.frame, orientation, true);
  Scan::ColumnBasisScope scope(triangle.canvas, basis);
  const Scan::NoRipples ripples;
  const auto camera = Scan::EndpointCamera::none();
  {
    ScratchScope frame_scope(triangle.frame), start_scope(triangle.start);
    const auto plan = Scan::plan_motion<MovingTriangle::W>(
        triangle.canvas, triangle.mesh, triangle.path(), MovingTriangle::ANGLE,
        ripples, camera, triangle.frame, triangle.start);
    if (plan.active)
      death_admitted();
  }
  basis.azimuth = nullptr;
  Scan::plan_motion<MovingTriangle::W>(
      triangle.canvas, triangle.mesh, triangle.path(), MovingTriangle::ANGLE,
      ripples, camera, triangle.frame, triangle.start);
}

/** @brief Motion planning rejects a recorded start for a moving model. */
inline void case_scan_motion_known_start_moving_path() {
  MovingTriangle triangle;
  const math::Snorm3 VERTICES[3] = {};
  const uint8_t PLACED = 0x7;
  const uint16_t RANK = 0;
  const Scan::EndpointStart known{VERTICES, &PLACED, &RANK, 3,
                                  math::Quaternion()};
  Scan::plan_motion<MovingTriangle::W>(
      triangle.canvas, triangle.mesh, triangle.path(), MovingTriangle::ANGLE,
      Scan::NoRipples{}, Scan::EndpointCamera::none(), triangle.frame,
      triangle.start, &known);
}

/** @brief Traps on a radial surface with more sides than its capacity. */
inline void case_radial_surface_side_capacity() {
  ScratchScope scope(scratch_arena_a);
  DeathRadialSurface surface;
  surface.bind(scratch_arena_a, opaque(9), 0.1f, 1);
}

/** @brief Traps on a radial surface with no sweep intervals. */
inline void case_radial_surface_interval_capacity() {
  ScratchScope scope(scratch_arena_a);
  DeathRadialSurface surface;
  surface.bind(scratch_arena_a, 4, 0.1f, opaque(0));
}

/** @brief Traps on an inner ratio past the convex limit cos(pi/sides). */
inline void case_radial_surface_inner_ratio() {
  ScratchScope scope(scratch_arena_a);
  DeathRadialSurface surface;
  surface.bind(scratch_arena_a, 4, opaque(0.9f), 1);
}

/** @brief Traps on a replacement sweep whose knot count mismatches. */
inline void case_radial_surface_knot_count() {
  ScratchScope scope(scratch_arena_a);
  DeathRadialSurface surface;
  surface.bind(scratch_arena_a, 4, 0.1f, 1);
  const DeathRadialSurface::Knot KNOTS[3] = {{1, 0, 0}, {1, 0, 0}, {1, 0, 0}};
  surface.set_knots({KNOTS, size_t(opaque(3))});
}

/** @brief Traps on a zero multiplier after the first knot. */
inline void case_radial_surface_noninitial_zero_multiplier() {
  ScratchScope scope(scratch_arena_a);
  DeathRadialSurface surface;
  const DeathRadialSurface::Knot knots[2] = {{1, 0, 0}, {opaque(0.0f), 0, 0}};
  surface.prepare(scratch_arena_a, 4, 0.1f, knots);
}

/** @brief Traps on adjacent knot phases a full edge sector apart. */
inline void case_radial_surface_interval_crosses_sectors() {
  ScratchScope scope(scratch_arena_a);
  DeathRadialSurface surface;
  const float phase = opaque(math::PI_F / 4);
  const DeathRadialSurface::Knot knots[2] = {{1, 0, 0},
                                             {cosf(phase), sinf(phase), phase}};
  surface.prepare(scratch_arena_a, 4, 0.1f, knots);
}

/** @brief Prepares a radial surface mask with the supplied bounds.
 * @param bind Whether to bind the mask to scratch storage.
 * @param footprint Footprint radius.
 * @param motion Complex motion bound. */
inline void prepare_death_mask(bool bind, float footprint,
                               float motion = 0.0f) {
  ScratchScope scope(scratch_arena_a);
  DeathRadialSurface surface;
  const DeathRadialSurface::Knot KNOTS[2] = {{1, 0, 0}, {1, 0, 0}};
  surface.prepare(scratch_arena_a, 4, 0.1f, KNOTS);
  Scan::RadialSurfaceCandidateMask<> mask;
  if (bind)
    mask.bind(scratch_arena_a);
  (void)mask.prepare(surface, footprint, motion);
}

/** @brief Traps when an unbound candidate mask is prepared. */
inline void case_radial_surface_mask_unbound() {
  prepare_death_mask(false, 0.0f);
}

/** @brief Traps on a candidate mask with a negative footprint radius. */
inline void case_radial_surface_mask_negative_footprint() {
  prepare_death_mask(true, opaque(-0.01f));
}

/** @brief Traps on a candidate mask with a negative complex motion bound. */
inline void case_radial_surface_mask_negative_motion() {
  prepare_death_mask(true, 0.0f, opaque(-0.01f));
}

/** @brief Constructs one flat knot ring in a pool.
 * @tparam Pool Ring pool type.
 * @param pool Pool receiving the ring.
 * @param ring Ring index.
 * @param lut_n Number of lookup columns.
 * @param shift_row Knot shifts including the closing entry. */
template <typename Pool>
inline void commit_stack_ring(Pool &pool, int ring, int lut_n,
                              const float *shift_row) {
  const auto basis = math::make_basis(math::Quaternion(), math::Y_AXIS);
  pool.commit(ring, 1.0f, lut_n, Render::Ring(basis, 0.5f), 0.03f, shift_row,
              16, nullptr);
}

/** @brief Initialized ring pool holding one committed ring.
 * @tparam Pool Ring pool type. */
template <typename Pool> struct RingPoolFixture {
  alignas(std::max_align_t) uint8_t buf[Pool::BYTES]; ///< Pool storage.
  Arena arena{buf, sizeof(buf)};                      ///< Pool arena.
  Pool pool;                                          ///< Pool under test.

  /** @brief Starts a frame and commits the ring. */
  RingPoolFixture() {
    pool.init_storage(arena);
    pool.begin_frame();
    auto row = pool.next();
    for (int k = 0; k <= 16; ++k)
      row.shift_row[k] = 0.0f;
    commit_stack_ring(pool, 0, 16, row.shift_row);
  }
};

/** @brief A ring pool cannot begin over live rings. */
inline void case_scan_ring_pool_live_begin() {
  using Pool = Scan::RingStackPool<1, 33>;
  RingPoolFixture<Pool> fixture;
  Pool &pool = fixture.pool;
  pool.begin_frame();
}
/** @brief A full ring pool has no pending slot. */
inline void case_scan_ring_pool_full() {
  using Pool = Scan::RingStackPool<1, 33>;
  RingPoolFixture<Pool> fixture;
  Pool &pool = fixture.pool;
  static_cast<void>(pool.next());
}

/** @brief Invalid ring pool commits. */
enum class CommitFailure { NEGATIVE, PAST_END, FULL };

/** @brief Ring commits reject invalid indices and full pools.
 * @tparam Failure Negative index, one-past-end index, or full pool. */
template <CommitFailure Failure> inline void ring_pool_commit_bounds() {
  using Pool = Scan::RingStackPool<1, 33>;
  RingPoolFixture<Pool> fixture;
  Pool &pool = fixture.pool;
  death_admitted();
  if constexpr (Failure != CommitFailure::FULL) {
    pool.release();
    pool.begin_frame();
  }
  constexpr int INDEX = Failure == CommitFailure::NEGATIVE   ? -1
                        : Failure == CommitFailure::PAST_END ? 1
                                                             : 0;
  commit_stack_ring(pool, opaque(INDEX), 16, pool.shift_row(0));
}

/** @brief Rejects a negative ring index. */
inline void case_scan_ring_pool_commit_negative() {
  ring_pool_commit_bounds<CommitFailure::NEGATIVE>();
}

/** @brief Rejects a ring index past the pool map. */
inline void case_scan_ring_pool_commit_index() {
  ring_pool_commit_bounds<CommitFailure::PAST_END>();
}

/** @brief Rejects a commit into a full ring pool. */
inline void case_scan_ring_pool_commit_full() {
  ring_pool_commit_bounds<CommitFailure::FULL>();
}

/** @brief Exercises frame admission before an invalid two-window scan.
 * @param bind Bind alternates and exceed capacity, or omit alternates. */
inline void swept_ring_pool_guard(bool bind) {
  constexpr int W = 32, H = 16;
  using Pool = Scan::RingStackPool<1, W + 1>;
  alignas(std::max_align_t) uint8_t buf[Pool::BYTES + 4096];
  Arena arena(buf, sizeof(buf));
  Pool pool;
  pool.init_storage(arena);
  typename Pool::Alternates alternates;
  alternates.allocate(arena, arena, 1, W);
  pool.begin_frame(&alternates);
  DeathEffect effect(W, H);
  Canvas canvas(effect);
  Pipeline<W, H> pipeline;
  Scan::DistortedRingStack::CandidateTable<W, H> table;
  Scan::HueRowShader<Pool> shader{&pool};
  struct Reshade {
    void begin(int, int) {}
    void operator()(int, float) {}
    void finish() {}
  };
  Scan::SweptRingStack::scan_two_windows<W, H>(pipeline, canvas, 1, pool, table,
                                               shader, Reshade{});
  pool.begin_frame(bind ? &alternates : nullptr);
  death_admitted();
  Scan::SweptRingStack::scan_two_windows<W, H>(
      pipeline, canvas, opaque(bind ? 2 : 1), pool, table, shader, Reshade{});
}

/** @brief Swept ring counts cannot exceed the pool's map capacity. */
inline void case_scan_swept_ring_pool_capacity() {
  swept_ring_pool_guard(true);
}

/** @brief Two-window scans require alternates bound to the ring pool. */
inline void case_scan_swept_ring_pool_unbound() {
  swept_ring_pool_guard(false);
}

/** @brief Alternate storage must fit a complete knot row. */
inline void case_scan_alternates_small_capacity() {
  alignas(std::max_align_t) uint8_t buf[4096];
  Arena arena(buf, sizeof(buf));
  Scan::KnotAlternates<32> alternates;
  alternates.allocate(arena, arena, 2, 32);
  death_admitted();
  alternates.allocate(arena, arena, 2, opaque(31));
}
/** @brief Bound alternates must cover every pool slot. */
inline void case_scan_ring_pool_few_alternate_slots() {
  using Pool = Scan::RingStackPool<2, 33>;
  alignas(std::max_align_t) uint8_t buf[Pool::BYTES + 4096];
  Arena arena(buf, sizeof(buf));
  typename Pool::Alternates alternates;
  alternates.allocate(arena, arena, 2, 32);
  Pool pool;
  pool.init_storage(arena);
  pool.begin_frame(&alternates);
  death_admitted();
  alternates.allocate(arena, arena, opaque(1), 32);
  pool.begin_frame(&alternates);
}

/** @brief Packed offsets must fit the prefix representation. */
inline void case_scan_alternates_prefix_overflow() {
  alignas(std::max_align_t) uint8_t buf[1024];
  Arena arena(buf, sizeof(buf));
  Scan::KnotAlternates<32> alternates;
  alternates.allocate(arena, arena, 1, 32);
  alternates.allocate(arena, arena, 1, opaque(65536));
}

/** @brief Committed ring rows reserve space for their closing entry. */
inline void case_scan_ring_pool_row_exceeds_capacity() {
  using Pool = Scan::RingStackPool<1, 17>;
  RingPoolFixture<Pool> fixture;
  Pool &pool = fixture.pool;
  if (pool.lut_columns(0) == 16)
    death_admitted();
  pool.release();
  pool.begin_frame();
  commit_stack_ring(pool, 0, opaque(17), pool.next().shift_row);
}

/** @brief A reserved alternate row must not exceed KNOTS. */
inline void case_scan_alternates_row_exceeds_knots() {
  alignas(std::max_align_t) uint8_t buf[1024];
  Arena arena(buf, sizeof(buf));
  Scan::KnotAlternates<32> alternates;
  alternates.allocate(arena, arena, 1, 64);
  alternates.begin_ring(0);
  alternates.reserve_ring(32);
  death_admitted();
  alternates.reserve_ring(opaque(33));
}

/** @brief Retained alternates must stay inside the reserved ring. */
inline void case_scan_alternates_retain_past_reserve() {
  alignas(std::max_align_t) uint8_t buf[1024];
  Arena arena(buf, sizeof(buf));
  Scan::KnotAlternates<32> alternates;
  alternates.allocate(arena, arena, 1, 64);
  float row[33] = {};
  alternates.begin_ring(0);
  alternates.reserve_ring(1);
  alternates.retain(0, 0.0f, 1.0f, 0.25f, row);
  death_admitted();
  alternates.retain(opaque(1), 0.0f, 1.0f, 0.25f, row);
}

/** @brief Covered crossings admit their capacity and reject one more insertion. */
inline void case_covered_crossings_overflow() {
  std::array<float, 2> distances{}, coverages{};
  Raycast::CoveredCrossings<2> crossings(distances, coverages);
  crossings.insert(2.0f, 1.0f);
  crossings.insert(1.0f, 0.5f);
  death_admitted();
  crossings.insert(opaque(3.0f), 1.0f);
}

/** @brief A class bake must have one record per mesh face. */
inline void case_scan_mesh_bake_face_count() {
  constexpr int W = 32, H = 16;
  MeshState mesh;
  build_death_triangle(mesh, persistent_arena);
  MeshOps::MeshClassBake bake;
  bake.face_recs.bind(persistent_arena, 2);
  bake.face_recs.push_back({});
  bake.face_recs.push_back({});
  DeathEffect effect(W, H);
  Canvas canvas(effect);
  Pipeline<W, H> pipeline;
  Scan::Mesh::draw<W, H>(
      pipeline, canvas, mesh, [](const math::Vector &, Fragment &) {},
      scratch_arena_a, &bake);
}

/** @brief Specialized mesh shading requires a face-setup callback. */
inline void case_scan_mesh_null_face_setup() {
  constexpr int W = 32, H = 16;
  MeshState mesh;
  build_death_triangle(mesh, persistent_arena);
  DeathEffect effect(W, H);
  Canvas canvas(effect);
  Pipeline<W, H> pipeline;
  const auto shader = [](const math::Vector &, Fragment &) {};
  auto setup = opaque<void (*)(size_t, float)>(nullptr);
  Scan::Mesh::draw_specialized<W, H>(pipeline, canvas, mesh, shader,
                                     scratch_arena_a, nullptr, setup);
}

/** @brief Submits the requested count to ring-group admission.
 * @param count Number of rings requested. */
inline void draw_death_ring_group(int count) {
  constexpr int W = 32, H = 16;
  const SDF::Ring ring(Render::Ring(DEATH_IDENTITY_BASIS, 1.0f), 0.05f);
  DeathEffect effect(W, H);
  Canvas canvas(effect);
  Pipeline<W, H> pipeline;
  Scan::RingGroup::draw<W, H>(pipeline, canvas, &ring, opaque(count),
                              [](int, const math::Vector &, Fragment &) {});
}

/** @brief A ring group must contain a ring. */
inline void case_scan_ring_group_empty() { draw_death_ring_group(0); }

/** @brief A ring group must fit the per-slot arrays. */
inline void case_scan_ring_group_over_capacity() {
  draw_death_ring_group(Scan::RingGroup::MAX_RINGS + 1);
}

/** @brief A distorted ring stack must contain a slot. */
inline void case_scan_ring_stack_empty() {
  const SDF::DistortedRing ring = death_stack_ring();
  const int8_t SLOT = 0;
  draw_death_ring_stack(&ring, 1, &SLOT, opaque(0));
}

/** @brief A distorted ring stack can't name a slot past its end. */
inline void case_scan_ring_stack_bad_slot() {
  const SDF::DistortedRing ring = death_stack_ring();
  const int8_t slot = opaque<int8_t>(1);
  draw_death_ring_stack(&ring, 1, &slot, 1);
}

/** @brief Submits two knot rings with one mismatched basis axis.
 * @tparam Axis Selects the normal, u, or w axis. */
template <int Axis> inline void draw_death_ring_stack_basis() {
  SDF::DistortedRing rings[] = {death_stack_ring(), death_stack_ring()};
  const float sign = opaque(-1.0f);
  if constexpr (Axis == 0)
    rings[1].normal = sign * rings[1].normal;
  else if constexpr (Axis == 1)
    rings[1].u = sign * rings[1].u;
  else
    rings[1].w = sign * rings[1].w;
  const int8_t SLOTS[] = {0, 1};
  draw_death_ring_stack(rings, 2, SLOTS, 2);
}

/** @brief Stacked rings must share a normal. */
inline void case_scan_ring_stack_normal_mismatch() {
  draw_death_ring_stack_basis<0>();
}

/** @brief Stacked rings must share their u axis. */
inline void case_scan_ring_stack_u_mismatch() {
  draw_death_ring_stack_basis<1>();
}

/** @brief Stacked rings must share their w axis. */
inline void case_scan_ring_stack_w_mismatch() {
  draw_death_ring_stack_basis<2>();
}

/** @brief Split scan shading requires a vertex shader. */
inline void case_scan_shader_null_vertex() {
  DeathEffect effect;
  Canvas canvas(effect);
  Scan::Shader::draw<32, 16>(
      canvas, [](const math::Vector &, Fragment &) {}, VertexShaderRef{});
}

/** @brief Split scan shading requires a fragment shader. */
inline void case_scan_shader_null_fragment() {
  DeathEffect effect;
  Canvas canvas(effect);
  Scan::Shader::draw<32, 16>(canvas, FragmentShaderRef{}, [](Fragment &) {});
}

/** @brief Scan rasterization requires a fragment shader. */
inline void case_scan_null_fragment_shader() {
  DeathEffect effect;
  Canvas canvas(effect);
  Pipeline<32, 16> pipeline;
  const SDF::Ring ring(Render::Ring(DEATH_IDENTITY_BASIS, 1.0f), 0.05f);
  Scan::rasterize<32, 16>(pipeline, canvas, ring, FragmentShaderRef{});
}

/** @brief Sphere fixture with configurable world-to-local ray output. */
struct DeathTraceSphere {
  float ray_scale = 1.0f;      ///< Multiplier on the local ray direction.
  math::Vector local_center{}; ///< Transformed bounding center.
  /** @brief Maps a ray to the fixture's configured center and scale.
   * @param ray World-space ray direction.
   * @return Local origin and direction. */
  auto ray_to_local(const math::Vector &, const math::Vector &ray) const {
    return std::pair{local_center, ray_scale * ray};
  }
  /** @brief Places the local origin one unit along the negative x axis.
   * @param origin World-space origin.
   * @return Local origin. */
  math::Vector origin_to_local(const math::Vector &origin) const {
    return origin - math::X_AXIS;
  }
  /** @brief Evaluates the fixture's centered sphere.
   * @param point Local query position.
   * @return Signed distance to the surface. */
  float distance(const math::Vector &point) const {
    return point.length() - 0.25f;
  }
};

/** @brief Submits a sphere to scan-volume argument validation.
 * @param center World-space bounds center.
 * @param aa Antialias width.
 * @param sphere Shape and local ray mapping. */
inline void draw_death_volume(const math::Vector &center, float aa,
                              const DeathTraceSphere &sphere = {}) {
  DeathEffect effect;
  Canvas canvas(effect);
  Pipeline<32, 16> pipeline;
  Scan::Volume::draw<32, 16>(
      pipeline, canvas, center, 0.25f, sphere,
      [](const math::Vector &, Fragment &) {}, 15, aa);
}

/** @brief Volume admission requires a unit bounds center. */
inline void case_scan_volume_nonunit_center() {
  draw_death_volume(math::X_AXIS * opaque(0.5f), 0.01f);
}

/** @brief Volume admission requires a positive antialias width. */
inline void case_scan_volume_nonpositive_aa() {
  draw_death_volume(math::X_AXIS, opaque(0.0f));
}

/** @brief Volume tracing requires a unit local ray. */
inline void case_scan_volume_nonunit_local_ray() {
  draw_death_volume(math::X_AXIS, 0.01f, {.ray_scale = opaque(2.0f)});
}

/** @brief Volume tracing requires origin-centered local bounds. */
inline void case_scan_volume_wrong_local_origin() {
  draw_death_volume(math::X_AXIS, 0.01f,
                    {.local_center = math::X_AXIS * opaque(0.1f)});
}

} // namespace hs_test::death_tests
