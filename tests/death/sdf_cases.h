/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file
 * @brief Death cases for signed-distance geometry guards. */

#include "core/render/sdf/face_class_bake.h"
#include "tests/death/context.h"
#include "tests/death/fixtures.h"
#include <algorithm>
#include <array>

namespace hs_test::death_tests {

/** @brief Admits a valid shape, then probes one rejected constructor input.
 * @tparam Shape SDF leaf type.
 * @tparam Definition Render definition the leaf prepares.
 * @param radius Probe radius.
 * @param sides Probe side count. */
template <typename Shape, typename Definition>
inline void reject_sdf_shape(float radius, int sides) {
  (void)Shape(Definition(DEATH_IDENTITY_BASIS, opaque(0.5f), opaque(5)));
  death_admitted();
  (void)Shape(Definition(DEATH_IDENTITY_BASIS, opaque(radius), opaque(sides)));
}

/** @brief Death case: a polygon with fewer than three sides must trap. */
inline void case_sdf_planar_polygon_side_count() {
  reject_sdf_shape<SDF::PlanarPolygon, Render::Polygon>(0.5f, 2);
}

/** @brief Pins the PlanarPolygon guard: radius must be positive. */
inline void case_sdf_planar_polygon_zero_radius() {
  reject_sdf_shape<SDF::PlanarPolygon, Render::Polygon>(0.0f, 5);
}

/** @brief Pins the SphericalPolygon guard: sides must be at least 3. */
inline void case_sdf_spherical_polygon_side_count() {
  reject_sdf_shape<SDF::SphericalPolygon, Render::Polygon>(0.5f, 2);
}

/** @brief Pins the SphericalPolygon guard: radius must be positive. */
inline void case_sdf_spherical_polygon_zero_radius() {
  reject_sdf_shape<SDF::SphericalPolygon, Render::Polygon>(0.0f, 5);
}

/** @brief Pins the Star guard: sides must be at least 3. */
inline void case_sdf_star_side_count() {
  reject_sdf_shape<SDF::Star, Render::Star>(0.5f, 2);
}

/** @brief Pins the Star guard: radius must be positive. */
inline void case_sdf_star_zero_radius() {
  reject_sdf_shape<SDF::Star, Render::Star>(0.0f, 5);
}

/** @brief Pins the Star guard against a shape collapsed onto the antipode. */
inline void case_sdf_star_antipode_radius() {
  reject_sdf_shape<SDF::Star, Render::Star>(2.0f, 5);
}

/** @brief Pins the Flower guard: sides must be at least 3. */
inline void case_sdf_flower_side_count() {
  reject_sdf_shape<SDF::Flower, Render::Flower>(0.5f, 2);
}

/** @brief Pins the regular-shape guard: radius below 0. */
inline void case_render_shape_negative_radius() {
  (void)Render::Star(DEATH_IDENTITY_BASIS, opaque(0.5f), 5);
  death_admitted();
  (void)Render::Star(DEATH_IDENTITY_BASIS, opaque(-0.5f), 5);
}

/** @brief Pins the regular-shape guard: radius past the antipode. */
inline void case_render_shape_excess_radius() {
  (void)Render::Polygon(DEATH_IDENTITY_BASIS, opaque(2.0f), 5);
  death_admitted();
  (void)Render::Polygon(DEATH_IDENTITY_BASIS, opaque(2.5f), 5);
}

/**
 * @brief Death case: an angular repeat around a non-unit axis must trap.
 */
inline void case_sdf_angular_repeat_nonunit_axis() {
  SDF::Ring ring(Render::Ring(DEATH_IDENTITY_BASIS, opaque(1.0f)),
                 opaque(0.1f));
  math::Vector axis{opaque(0.0f), opaque(2.0f), opaque(0.0f)};
  SDF::AngularRepeat<SDF::Ring> rep(ring, opaque(4), axis); // non-unit
  (void)rep;
}

/** @brief Constructs a distorted ring from a rejected number of knots.
 * @param count Knot count, at most two. */
inline void reject_distorted_ring_knots(int count) {
  const float KNOTS[2] = {};
  SDF::KnotPrefilter pf;
  SDF::DistortedRing ring(Render::Ring(DEATH_IDENTITY_BASIS, opaque(0.5f)),
                          opaque(0.05f), KNOTS, opaque(count), pf);
  (void)ring;
}

/**
 * @brief Death case: a knot ring with no cells must trap.
 */
inline void case_sdf_distorted_ring_zero_knots() {
  reject_distorted_ring_knots(0);
}

/** @brief Distorted ring knot storage requires at least three knots, rejecting one. */
inline void case_sdf_distorted_ring_one_knots() {
  reject_distorted_ring_knots(1);
}

/** @brief Distorted ring knot storage requires at least three knots, rejecting two. */
inline void case_sdf_distorted_ring_two_knots() {
  reject_distorted_ring_knots(2);
}

/**
 * @brief Death case: a twist warp around a zero-radius torus must trap.
 */
inline void case_sdf_twist_zero_major_radius() {
  SDF::Warp::Twist tw(opaque(2), opaque(0.1f), opaque(0.0f)); // R = 0
  (void)tw;
}

/** @brief Pins the Twist guard: twist must be nonnegative. */
inline void case_sdf_twist_negative_count() {
  (void)SDF::Warp::Twist(opaque(2), opaque(0.1f), 1.0f);
  death_admitted();
  (void)SDF::Warp::Twist(opaque(-1), 0.1f, 1.0f);
}

/** @brief Pins the Twist guard: amplitude must be nonnegative. */
inline void case_sdf_twist_negative_amplitude() {
  (void)SDF::Warp::Twist(opaque(2), opaque(0.1f), 1.0f);
  death_admitted();
  (void)SDF::Warp::Twist(2, opaque(-0.1f), 1.0f);
}

/** @brief Twisted torus tracing requires a minor radius at most half the major radius. */
inline void case_transformed_torus_invalid_minor_radius() {
  SDF::WarpedVolume<SDF::Torus, SDF::Warp::Twist> torus{
      {opaque(1.0f), opaque(0.6f)}, {2, 0.1f, 1.0f}};
  Scan::TransformedVolume volume(torus, math::Vector(), math::Quaternion());
  volume.check_trace_preconditions();
}

/** @brief Torus and Twist must agree on the major radius. */
inline void case_twisted_torus_mismatched_major_radius() {
  const SDF::Torus base{1.0f, 0.3f};
  SDF::WarpedVolume<SDF::Torus, SDF::Warp::Twist> shape{base,
                                                        {1, 0.1f, base.R}};
  shape.check_trace_preconditions();
  death_admitted();
  shape.warp = SDF::Warp::Twist(1, 0.1f, opaque(1.5f));
  shape.check_trace_preconditions();
}

/** @brief A single-twist cap must match the base torus's inner radius. */
inline void case_twisted_torus_mismatched_minor_radius() {
  const SDF::Torus base{1.0f, 0.3f};
  SDF::WarpedVolume<SDF::Torus, SDF::Warp::TorusTwist> shape{base,
                                                             {1, 0.1f, base}};
  shape.check_trace_preconditions();
  death_admitted();
  shape.warp = SDF::Warp::TorusTwist(1, 0.1f, SDF::Torus{1.0f, opaque(0.2f)});
  shape.check_trace_preconditions();
}

/**
 * @brief Death case: a zero-radius flower must trap.
 */
inline void case_sdf_flower_zero_radius() {
  reject_sdf_shape<SDF::Flower, Render::Flower>(0.0f, 5);
}

/**
 * @brief Death case: baking a class LUT for a degenerate polygon must trap.
 */
inline void case_sdf_class_lut_too_few_vertices() {
  static const float POLY_XY[4] = {-0.5f, -0.5f, 0.5f, -0.5f};
  static int16_t grid[16];
  SDF::ClassLut lut;
  SDF::build_canonical_distance_lut(POLY_XY, opaque(2), opaque(4), grid, lut);
  (void)lut;
}

/**
 * @brief Death case: baking a class LUT with one sample per axis must trap.
 */
inline void case_sdf_class_lut_grid_too_small() {
  static const float POLY_XY[6] = {-0.5f, -0.5f, 0.5f, -0.5f, 0.0f, 0.5f};
  static int16_t grid[16];
  SDF::ClassLut lut;
  SDF::build_canonical_distance_lut(POLY_XY, opaque(3), opaque(1), grid, lut);
  (void)lut;
}

/**
 * @brief Death case: binding a class LUT at a vertex offset outside the face
 *        must trap.
 */
inline void case_sdf_bind_class_lut_offset_out_of_range() {
  constexpr int H = 16, HV = H + hs::H_OFFSET;
  math::Vector verts[3];
  uint16_t idx[3];
  death_cap_ring(verts, 3);
  for (int i = 0; i < 3; ++i)
    idx[i] = static_cast<uint16_t>(i);
  static SDF::FaceScratchBuffer scratch;
  SDF::PreparedFace face(std::span<const math::Vector>(verts, 3),
                         std::span<const uint16_t>(idx, 3), scratch, HV, H,
                         nullptr, nullptr, SDF::BOUNDS_MARGIN);
  static const float CANON_XY[6] = {-0.5f, -0.5f, 0.5f, -0.5f, 0.0f, 0.5f};
  SDF::ClassLut lut;
  (void)PreparedFaceTestAccess::bind_class_lut(face, &lut, CANON_XY, opaque(3),
                                               false);
}

/**
 * @brief Death case: a ring wider than the antipode must trap.
 */
inline void case_sdf_ring_radius_past_antipode() {
  SDF::Ring ring(Render::Ring(DEATH_IDENTITY_BASIS, opaque(2.5f)),
                 opaque(0.05f));
  (void)ring;
}

/**
 * @brief Death case: a ring with a negative stroke half-width must trap.
 */
inline void case_sdf_ring_negative_thickness() {
  SDF::Ring ring(Render::Ring(DEATH_IDENTITY_BASIS, opaque(1.0f)),
                 opaque(-0.05f));
  (void)ring;
}

/**
 * @brief Death case: a distorted ring with a negative half-width must trap.
 */
inline void case_sdf_distorted_ring_negative_thickness() {
  SDF::FlatDistortedRing ring(Render::Ring(DEATH_IDENTITY_BASIS, opaque(0.5f)),
                              opaque(-0.05f));
  (void)ring;
}

/**
 * @brief Death case: a line with a negative stroke half-width must trap.
 */
inline void case_sdf_line_negative_thickness() {
  SDF::Line line(math::Vector(1, 0, 0), math::Vector(0, 0, 1), opaque(-0.05f));
  (void)line;
}

/**
 * @brief Death case: from_scan_stored rejects a negative stroke half-width.
 */
inline void case_sdf_line_from_scan_stored_negative_thickness() {
  const math::Vector a(1, 0, 0), b = math::Vector(1, 0, 0.1f).normalized();
  SDF::Line line = SDF::Line::from_scan_stored(
      a, b, opaque(-0.05f), 1.0f, 0.0f, 0.0f, 0.0f, 1e-4f, 0.05f, 0.1f, false);
  (void)line;
}

/**
 * @brief Death case: from_scan_rotated rejects a negative stroke half-width.
 */
inline void case_sdf_line_from_scan_rotated_negative_thickness() {
  const math::Vector a(1, 0, 0), b = math::Vector(1, 0, 0.1f).normalized();
  SDF::Line line =
      SDF::Line::from_scan_rotated(a, b, opaque(-0.05f), 1.0f, 0.0f, 0.1f);
  (void)line;
}

/**
 * @brief Death case: Polyline::finalize rejects member count past MAX_LINES.
 */
inline void case_sdf_polyline_too_many_members() {
  SDF::PolylineMember mem{};
  SDF::Polyline<4> poly;
  poly.finalize(&mem, opaque(5));
}

/** @brief Polyline member counts must fit the stored byte. */
inline void case_sdf_polyline_count_wrap() {
  SDF::PolylineMember mem{};
  SDF::Polyline<4> poly;
  poly.finalize(&mem, opaque(256));
}

/** @brief A distorted ring rejects a null shift callback. */
inline void case_sdf_distorted_ring_null_shift() {
  ScalarFn shift; // default-constructed -> empty
  SDF::DistortedRing ring(
      Render::DistortedRing(Render::Ring(DEATH_IDENTITY_BASIS, opaque(0.5f)),
                            shift),
      opaque(0.05f), opaque(0.1f));
  (void)ring;
}

/** @brief Distorted rings reject negative maximum distortion. */
inline void case_sdf_distorted_ring_negative_distortion() {
  ScalarFn shift = [](float) { return 0.0f; };
  SDF::DistortedRing ring(
      Render::DistortedRing(Render::Ring(DEATH_IDENTITY_BASIS, opaque(0.5f)),
                            shift),
      opaque(0.05f), opaque(-0.1f));
  (void)ring;
}

/** @brief Rejects a non-positive smooth-union blend width. */
inline void case_sdf_smooth_union_zero_radius() {
  const SDF::PlanarPolygon polygon(
      Render::Polygon(DEATH_IDENTITY_BASIS, .5f, 3));
  SDF::SmoothUnion<SDF::PlanarPolygon, SDF::PlanarPolygon> shape(
      polygon, polygon, opaque(0.f));
  (void)shape;
}

/** @brief Rejects an infinite smooth-union blend width. */
inline void case_sdf_smooth_union_infinite_radius() {
  const SDF::PlanarPolygon polygon(
      Render::Polygon(DEATH_IDENTITY_BASIS, .5f, 3));
  const SDF::SmoothUnion shape(polygon, polygon,
                               opaque(std::numeric_limits<float>::infinity()));
  (void)shape;
}

/** @brief Rejects an angular repeat with no copies. */
inline void case_sdf_angular_repeat_zero_copies() {
  const SDF::Ring ring(Render::Ring(DEATH_IDENTITY_BASIS, 1.f), .1f);
  SDF::AngularRepeat<SDF::Ring> shape(ring, opaque(0), math::Y_AXIS);
  (void)shape;
}

/** @brief Triangular framework events require a positive cell size. */
inline void case_framework_invalid_geometry() {
  SDF::TriangularFramework geometry;
  geometry.cell_size = opaque(0.0f);
  SDF::TriangularEvents events(geometry, {{0, 0, 0}, {1, 0, 0}, {0, 1}});
  (void)events.active(0);
}

/** @brief Triangular framework events reject a zero-length ray direction. */
inline void case_framework_invalid_ray() {
  SDF::TriangularEvents events({}, {{0, 0, 0}, {opaque(0.0f), 0, 0}, {0, 1}});
  (void)events.active(0);
}

/** @brief Octet events require a positive cell size. */
inline void case_octet_invalid_geometry() {
  SDF::OctetFramework geometry;
  geometry.cell_size = opaque(0.0f);
  SDF::OctetEvents events(geometry, {{0, 0, 0}, {1, 0, 0}, {0, 1}});
  (void)events.active(0);
}

/** @brief Octet events reject a zero-length ray direction. */
inline void case_octet_invalid_ray() {
  SDF::OctetEvents events(SDF::OctetFramework{},
                          {{0, 0, 0}, {opaque(0.0f), 0, 0}, {0, 1}});
  (void)events.active(0);
}

/** @brief Four-dimensional octet events require a positive wire radius. */
inline void case_octet4_invalid_geometry() {
  SDF::OctetFramework4 geometry;
  geometry.wire_radius = opaque(0.0f);
  SDF::OctetEvents4 events(geometry, {}, {{1, 0, 0, 0}}, {0, 1});
  (void)events.active(0);
}

/** @brief Four-dimensional octet events reject a reversed ray interval. */
inline void case_octet4_invalid_interval() {
  SDF::OctetEvents4 events({}, {}, {{1, 0, 0, 0}}, {opaque(2.0f), 1});
  (void)events.active(0);
}

/** @brief Four-dimensional octet events reject an infinite ray origin. */
inline void case_octet4_nonfinite_ray() {
  SDF::OctetEvents4 events(
      {}, {{opaque(std::numeric_limits<float>::infinity()), 0, 0, 0}},
      {{1, 0, 0, 0}}, {0, 1});
  (void)events.active(0);
}

/** @brief Four-dimensional octet events require a unit ray direction. */
inline void case_octet4_nonunit_direction() {
  SDF::OctetEvents4 events({}, {}, {{opaque(2.0f), 0, 0, 0}}, {0, 1});
  (void)events.active(0);
}

/** @brief Early latitude rejection invalidates old prepared face handles. */
inline void case_face_handle_retargeted_by_early_cull() {
  constexpr int W = 96, H = 20;
  const math::Vector verts[] = {math::pixel_to_vector<W, H>(20.0f, 2.0f),
                                math::pixel_to_vector<W, H>(25.0f, 3.0f),
                                math::pixel_to_vector<W, H>(18.0f, 4.0f)};
  const uint16_t INDICES[] = {0, 1, 2};
  static SDF::FaceStorage storage;
  SDF::Face first(verts, INDICES, storage, math::LatitudeGeometry(H), H,
                  nullptr, nullptr, SDF::BOUNDS_MARGIN);
  const SDF::Face copy = first;
  const uint32_t table_claim = storage.tables.claim_seq;
  ClipRegion clip{.y_start = H - 3,
                  .y_end = H,
                  .x_start = 0,
                  .x_end = W,
                  .margin = 0,
                  .w = W,
                  .h = H};
  SDF::Face culled(verts, INDICES, storage, math::LatitudeGeometry(H), H, &clip,
                   nullptr, SDF::BOUNDS_MARGIN);
  const auto bounds = culled.get_vertical_bounds<H>();
  if (!(bounds.y_min > bounds.y_max) || storage.tables.claim_seq != table_claim)
    death_fixture_failed(
        "latitude cull did not reject before claiming face tables");
  (void)copy.get_vertical_bounds<H>();
}

/** @brief Class-LUT binding rejects a retargeted face handle. */
inline void case_face_handle_lut_bind_retargeted() {
  constexpr int H = 20;
  static SDF::FaceStorage storage;
  SDF::Face first(DEATH_TRIANGLE_VERTICES, DEATH_TRIANGLE_INDICES, storage,
                  math::LatitudeGeometry(H), H, nullptr, nullptr,
                  SDF::BOUNDS_MARGIN);
  SDF::Face second(DEATH_TRIANGLE_VERTICES, DEATH_TRIANGLE_INDICES, storage,
                   math::LatitudeGeometry(H), H, nullptr, nullptr,
                   SDF::BOUNDS_MARGIN);
  (void)second;
  (void)first.bind_class_lut(nullptr, nullptr, 0, false);
}

/** @brief Reads a prepared face after another face reuses its scratch buffer.
 * @param verts Shared vertex pool.
 * @param second Indices of the second face.
 * @param clip Optional clip that must cull the second face. */
inline void scan_retargeted_face(std::span<const math::Vector> verts,
                                 std::span<const uint16_t> second,
                                 const ClipRegion *clip = nullptr) {
  constexpr int H = 16;
  const math::LatitudeGeometry geometry(H);
  static SDF::FaceScratchBuffer scratch;
  SDF::PreparedFace first(verts, DEATH_TRIANGLE_INDICES, scratch, geometry, H,
                          nullptr, nullptr, SDF::BOUNDS_MARGIN);
  SDF::PreparedFace next(verts, second, scratch, geometry, H, clip, nullptr,
                         SDF::BOUNDS_MARGIN);
  if (clip && !next.culled())
    death_fixture_failed("second face escaped the clip");
  (void)first.get_vertical_bounds<H>();
}

/**
 * @brief Scanning a PreparedFace after another has claimed its scratch buffer.
 * @details The second build retargets the first face's spans, so the first no
 *          longer describes its own geometry.
 */
inline void case_face_scratch_retargeted() {
  math::Vector verts[6];
  death_cap_ring(verts, 6);
  constexpr uint16_t SECOND[] = {3, 4, 5};
  scan_retargeted_face(verts, SECOND);
}

/** @brief A virtual-height PreparedFace must use the active display grid. */
inline void case_face_virtual_height_mismatched_geometry() {
  constexpr int H = 16;
  static SDF::FaceScratchBuffer scratch;
  SDF::PreparedFace face(DEATH_TRIANGLE_VERTICES, DEATH_TRIANGLE_INDICES,
                         scratch, opaque(H + hs::H_OFFSET + 1), H, nullptr,
                         nullptr, SDF::BOUNDS_MARGIN);
  (void)face;
}

/** @brief A seeing-time face bounds pose requires a render clip. */
inline void case_face_bounds_pose_without_clip() {
  constexpr int H = 16;
  static SDF::FaceScratchBuffer scratch;
  const SDF::FaceBoundsPose POSE{};
  SDF::PreparedFace face(DEATH_TRIANGLE_VERTICES, DEATH_TRIANGLE_INDICES,
                         scratch, math::LatitudeGeometry(H), H, nullptr,
                         nullptr, SDF::BOUNDS_MARGIN, &POSE);
  (void)face;
}

/**
 * @brief Scanning a PreparedFace after a culled one claimed its scratch.
 * @details The second build fills the scratch buffer and only then culls on
 *          collapsed area, so the first face's spans are retargeted even though
 *          nothing will be drawn for the second.
 */
inline void case_face_scratch_retargeted_by_culled_face() {
  math::Vector verts[4];
  death_cap_ring(verts, 3);
  verts[3] = math::Y_AXIS;
  constexpr uint16_t SECOND[] = {3, 3, 3};
  scan_retargeted_face(verts, SECOND);
}

/** @brief Scans a stale face after clipping a triangle opposite the render columns.
 * @param triangle Second face on the positive X hemisphere. */
inline void scan_after_clip_cull(const std::array<math::Vector, 3> &triangle) {
  math::Vector verts[6];
  death_cap_ring(verts, 3);
  std::copy(triangle.begin(), triangle.end(), verts + 3);
  constexpr uint16_t SECOND[] = {3, 4, 5};
  constexpr ClipRegion CLIP{.y_start = 1,
                            .y_end = 15,
                            .x_start = 44,
                            .x_end = 52,
                            .margin = 0,
                            .w = 96,
                            .h = 16};
  scan_retargeted_face(verts, SECOND, &CLIP);
}

/** @brief The azimuth cull retires the previous scratch claim. */
inline void case_face_scratch_retargeted_by_azimuth_cull() {
  scan_after_clip_cull({math::Vector(1, 0, -0.2f).normalized(),
                        math::Vector(1, 0, 0.2f).normalized(),
                        math::Vector(1, 0.3f, 0).normalized()});
}

/** @brief The whole-face cull retires the previous scratch claim. */
inline void case_face_scratch_retargeted_by_whole_face_cull() {
  // The pole lies inside the circumcircle but outside the polygon.
  scan_after_clip_cull({math::Vector(0.2f, 1, -0.6f).normalized(),
                        math::Vector(0.2f, 1, 0.6f).normalized(),
                        math::Vector(0.45f, 1, 0).normalized()});
}

/** @brief Lattice preparation rejects the value past `ShellCount::THREE`. */
inline void case_lattice_shells_oob() {
  SDF::Lattice::Settings settings;
  settings.shells =
      static_cast<SDF::Lattice::ShellCount>(opaque(SDF::Lattice::MAX_SHELLS));
  (void)SDF::Lattice::prepare(settings, {}, math::Mat4::identity(), 4.0f,
                              0.01f);
}

/** @brief Death case: zero lattice softness would divide by zero in shading. */
inline void case_lattice_zero_softness() {
  SDF::Lattice::Settings settings;
  settings.softness = opaque(0.0f);
  (void)SDF::Lattice::prepare(settings, {}, math::Mat4::identity(), 4.0f,
                              0.01f);
}

/** @brief Death case: zero lattice cell size has no inverse transform. */
inline void case_lattice_zero_cell_size() {
  SDF::Lattice::Settings settings;
  settings.cell_size = opaque(0.0f);
  (void)SDF::Lattice::prepare(settings, {}, math::Mat4::identity(), 4.0f,
                              0.01f);
}

/** @brief Death case: a negative AA strength gives invalid crossing widths. */
inline void case_lattice_negative_aa() {
  SDF::Lattice::Settings settings;
  settings.aa_strength = opaque(-1.0f);
  (void)SDF::Lattice::prepare(settings, {}, math::Mat4::identity(), 4.0f,
                              0.01f);
}

/** @brief A mesh bake requires separate scratch and persistent storage. */
inline void case_sdf_mesh_bake_aliased_arena() {
  MeshState mesh;
  MeshOps::MeshClassBake bake;
  MeshOps::build_mesh_class_bake(mesh, scratch_arena_a, scratch_arena_a, 0.05f,
                                 bake);
}

/** @brief Submits one face with independently set offset and last index.
 * @param with_offset Whether to supply a face offset.
 * @param offset First face index's offset.
 * @param vertex Last face vertex index. */
inline void build_death_mesh_bake(bool with_offset, uint16_t offset,
                                  uint16_t vertex) {
  MeshState mesh;
  build_death_triangle(mesh, persistent_arena);
  if (with_offset)
    mesh.face_offsets[0] = opaque(offset);
  else
    mesh.face_offsets.clear();
  mesh.faces[2] = opaque(vertex);
  MeshOps::MeshClassBake bake;
  MeshOps::build_mesh_class_bake(mesh, scratch_arena_a, persistent_arena, 0.05f,
                                 bake);
}

/** @brief A mesh bake requires an offset for each face. */
inline void case_sdf_mesh_bake_missing_offsets() {
  build_death_mesh_bake(false, 0, 2);
}

/** @brief A mesh bake face span must fit inside the index array. */
inline void case_sdf_mesh_bake_bad_span() { build_death_mesh_bake(true, 1, 2); }

/** @brief A mesh bake face index must name an existing vertex. */
inline void case_sdf_mesh_bake_bad_vertex() {
  build_death_mesh_bake(true, 0, 3);
}

/** @brief Scanline span insertion requires a free slot. */
inline void case_sdf_interval_overflow() {
  StaticCircularBuffer<SDF::Interval, 1> intervals;
  SDF::push_interval(intervals, 0.0f, 1.0f);
  SDF::push_interval(intervals, 2.0f, 3.0f);
}

/** @brief Scanline normalization rejects a reversed span. */
inline void case_sdf_interval_reversed() {
  StaticCircularBuffer<SDF::Interval, 1> source;
  StaticCircularBuffer<SDF::Interval, 2> destination;
  SDF::push_interval(source, opaque(2.0f), 1.0f);
  SDF::normalize_intervals_to_range<32>(source, destination);
}

/** @brief Scanline sorting requires a linear buffer. */
inline void case_sdf_sort_rolled_intervals() {
  StaticCircularBuffer<SDF::Interval, 3> intervals;
  SDF::push_interval(intervals, 0.0f, 1.0f);
  SDF::push_interval(intervals, 1.0f, 2.0f);
  SDF::push_interval(intervals, 2.0f, 3.0f);
  intervals.pop_front();
  SDF::sort_intervals_by_start(intervals);
}

/** @brief A merge still requires a linear buffer when sorting skips a singleton. */
inline void case_sdf_merge_rolled_interval() {
  StaticCircularBuffer<SDF::Interval, 2> intervals;
  SDF::push_interval(intervals, 0.0f, 1.0f);
  SDF::push_interval(intervals, 1.0f, 2.0f);
  intervals.pop_front();
  SDF::merge_intervals(intervals, [](float, float) {});
}

/** @brief Scans a prepared face using a mismatched build dimension.
 * @tparam CheckWidth Whether to mismatch width, or height otherwise. */
template <bool CheckWidth> inline void scan_death_face_dimensions() {
  constexpr int W = 32, H = 16;
  const ClipRegion clip{0, H, 0, W, 0, W, H};
  static SDF::FaceScratchBuffer scratch;
  SDF::PreparedFace face(DEATH_TRIANGLE_VERTICES, DEATH_TRIANGLE_INDICES,
                         scratch, math::LatitudeGeometry(H), H, &clip, nullptr,
                         SDF::BOUNDS_MARGIN);
  if constexpr (CheckWidth) {
    const auto bounds = face.get_vertical_bounds<H>();
    (void)face.get_horizontal_intervals<W * 2, H>(opaque(bounds.y_min),
                                                  [](float, float) {});
  } else {
    (void)face.get_vertical_bounds<H * 2>();
  }
}

/** @brief The vertical scan's height must match construction. */
inline void case_sdf_face_scan_wrong_height() {
  scan_death_face_dimensions<false>();
}

/** @brief The horizontal scan's width must match construction. */
inline void case_sdf_face_scan_wrong_width() {
  scan_death_face_dimensions<true>();
}

/** @brief A prepared face must fit the scratch vertex capacity. */
inline void case_sdf_face_over_capacity() {
  constexpr int H = 16;
  const uint16_t INDICES[SDF::FaceScratchBuffer::MAX_VERTS + 1] = {0, 1, 2};
  static SDF::FaceScratchBuffer scratch;
  (void)SDF::PreparedFace(DEATH_TRIANGLE_VERTICES, INDICES, scratch,
                          H + hs::H_OFFSET, H, nullptr, nullptr,
                          SDF::BOUNDS_MARGIN);
}

/** @brief A prepared face requires vertices. */
inline void case_sdf_face_empty() {
  constexpr int H = 16;
  static SDF::FaceScratchBuffer scratch;
  (void)SDF::PreparedFace({}, {}, scratch, H + hs::H_OFFSET, H, nullptr,
                          nullptr, SDF::BOUNDS_MARGIN);
}

} // namespace hs_test::death_tests
