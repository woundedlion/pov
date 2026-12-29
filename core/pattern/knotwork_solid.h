/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file knotwork_solid.h
 * @brief Polygon face frames, connectivity and face lookup of the knotwork
 * solids. */

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>

#include "core/math/cube_projection.h"
#include "core/math/math_constants.h"
#include "core/math/spherical.h"
#include "core/memory.h"
#include "core/mesh/mesh.h"
#include "core/mesh/solids.h"
#include "core/pattern/solid_face_geometry.h"

namespace Pattern {

/// Base meshes in serialized knotwork order.
using KnotworkSolid = Solids::BaseMesh;

/** @brief Catalog ids in KnotworkSolid order. */
inline constexpr const char *KNOTWORK_SOLID_IDS[] = {
    "tetrahedron",
    "cube",
    "octahedron",
    "dodecahedron",
    "icosahedron",
    "truncated-tetrahedron",
    "cuboctahedron",
    "truncated-cube",
    "truncated-octahedron",
    "rhombicuboctahedron",
    "truncated-cuboctahedron",
    "snub-cube",
    "icosidodecahedron",
    "truncated-dodecahedron",
    "truncated-icosahedron",
    "rhombicosidodecahedron",
    "truncated-icosidodecahedron",
    "snub-dodecahedron",
    "triakis-tetrahedron",
    "rhombic-dodecahedron",
    "triakis-octahedron",
    "tetrakis-hexahedron",
    "deltoidal-icositetrahedron",
    "disdyakis-dodecahedron",
    "pentagonal-icositetrahedron",
    "rhombic-triacontahedron",
    "triakis-icosahedron",
    "pentakis-dodecahedron",
    "deltoidal-hexecontahedron",
    "disdyakis-triacontahedron",
    "pentagonal-hexecontahedron"};
static_assert(std::size(KNOTWORK_SOLID_IDS) == Solids::BASE_MESH_COUNT);
static_assert(
    []() consteval {
      for (size_t i = 0; i < Solids::BASE_MESH_COUNT; ++i)
        if (!Solids::id_matches_label(KNOTWORK_SOLID_IDS[i],
                                      static_cast<KnotworkSolid>(i)))
          return false;
      return true;
    }(),
    "KNOTWORK_SOLID_IDS must match BASE_MESH_OPTIONS in order");

/** @brief Face plane selector and unit-edge tangent basis for one K-gon. */
struct PolygonFaceFrame {
  math::Vector selector{}; ///< Plane selector or Catalan centroid ray.
  math::Vector ex{};       ///< X tangent / edge length, zero on Catalan solids.
  math::Vector ey{};       ///< Y tangent / edge length, zero on Catalan solids.
  uint8_t sides = 3;       ///< Polygon side count K in [3, 10].
  uint8_t polar_q = 0;     ///< Quantized |normal.y| in [0, 255].
};

/** @brief Adjacent face and local edge paired with a polygon half-edge. */
struct PolygonEdgeTwin {
  uint8_t face = 0; ///< Neighbor face index.
  uint8_t edge = 0; ///< Neighbor local edge index.
};

namespace knotwork_detail {

/** @brief 2D point in edge-normalized face coordinates. */
struct FacePoint2D {
  float x; ///< Horizontal coordinate.
  float y; ///< Vertical coordinate.
};

/** @param p Canonical edge point.
 * @param rot Edge rotation cosine and sine.
 * @return Face-local point. */
HS_HOT_INLINE inline FacePoint2D rotate_edge(FacePoint2D p, FacePoint2D rot) {
  return {p.x * rot.x - p.y * rot.y, p.x * rot.y + p.y * rot.x};
}

/** @param p Canonical edge vector.
 * @param rot Edge rotation cosine and sine.
 * @return Face-local vector. */
HS_HOT_INLINE inline math::Vector rotate_edge(math::Vector p, FacePoint2D rot) {
  const auto xy = rotate_edge(FacePoint2D{p.x, p.y}, rot);
  return {xy.x, xy.y, p.z};
}

/** @param p Face-local point.
 * @param rot Edge rotation cosine and sine.
 * @return Canonical edge point. */
HS_HOT_INLINE inline FacePoint2D unrotate_edge(FacePoint2D p, FacePoint2D rot) {
  return {p.x * rot.x + p.y * rot.y, p.y * rot.x - p.x * rot.y};
}

/** @param p Face-local vector.
 * @param rot Edge rotation cosine and sine.
 * @return Canonical edge vector. */
HS_HOT_INLINE inline math::Vector unrotate_edge(math::Vector p,
                                                FacePoint2D rot) {
  const auto xy = unrotate_edge(FacePoint2D{p.x, p.y}, rot);
  return {xy.x, xy.y, p.z};
}

inline constexpr int MIN_POLYGON_SIDES = 3;  ///< Smallest regular face.
inline constexpr int MAX_POLYGON_SIDES = 10; ///< Largest regular face.
/// Number of distinct regular face side counts.
inline constexpr size_t SIDE_BUCKETS =
    MAX_POLYGON_SIDES - MIN_POLYGON_SIDES + 1;

/** @brief Geometry shared by regular faces with the same side count. */
struct PolygonGeometry {
  std::array<FacePoint2D, MAX_POLYGON_SIDES + 1>
      vertices{}; ///< Closed perimeter.
  std::array<FacePoint2D, MAX_POLYGON_SIDES>
      normals{}; ///< Inward edge normals.
  std::array<FacePoint2D, MAX_POLYGON_SIDES>
      rotations{};       ///< Cosine and sine of each edge's rotation.
  float inradius = 0.5f; ///< Apothem in edge-length units.
};

/// Regular face geometry indexed by side count.
using PolygonGeometries = std::array<PolygonGeometry, SIDE_BUCKETS>;

/** @brief Populates regular polygon geometry indexed by `sides - MIN_POLYGON_SIDES`.
 * @param geometries Destination array filled in place. */
inline HS_FLASH_MEMBER void
build_polygon_geometries(PolygonGeometries &geometries) {
  for (int sides = MIN_POLYGON_SIDES; sides <= MAX_POLYGON_SIDES; ++sides) {
    auto &polygon = geometries[sides - MIN_POLYGON_SIDES];
    const float step = math::TWO_PI_F / static_cast<float>(sides);
    const float half_step = math::PI_F / static_cast<float>(sides);
    const float radius = 0.5f / sinf(half_step);
    polygon.inradius = radius * cosf(half_step);
    for (int edge = 0; edge <= sides; ++edge) {
      const float angle = step * static_cast<float>(edge);
      const FacePoint2D rotation{cosf(angle), sinf(angle)};
      polygon.vertices[edge] = {rotation.x * radius, rotation.y * radius};
      if (edge < sides) {
        polygon.rotations[edge] = rotation;
        const float mid_angle = angle + 0.5f * step;
        polygon.normals[edge] = {-cosf(mid_angle), -sinf(mid_angle)};
      }
    }
  }
}

/** @return Geometry indexed by side count minus `MIN_POLYGON_SIDES`. */
inline HS_FLASH_MEMBER const PolygonGeometries &polygon_geometries() {
  static PolygonGeometries geometries{};
  static bool initialized = false;
  if (!initialized) {
    build_polygon_geometries(geometries);
    initialized = true;
  }
  return geometries;
}

} // namespace knotwork_detail

/** @brief Cached face frames and connectivity for one base mesh. */
struct PolygonSolidTable {
  static constexpr size_t MAX_VERTICES =
      Solids::MAX_SOLID_VERTICES; ///< Vertex capacity.
  static constexpr size_t MAX_FACES =
      Solids::MAX_SOLID_FACES; ///< Face capacity.
  static constexpr size_t MAX_PAIRS =
      MAX_FACES / 2; ///< Antipodal pair capacity.
  static constexpr size_t MAX_HALF_EDGES =
      Solids::MAX_SOLID_FACE_SLOTS; ///< Directed edge capacity.

  static constexpr size_t SIDE_BUCKETS =
      knotwork_detail::SIDE_BUCKETS; ///< Polygon side-count buckets.

  /** @brief Candidate selectors for a square on the unit cube. */
  struct FaceCell {
    static constexpr int SIDE = 8; ///< Cells per cube edge.
    uint8_t count = 0;             ///< Zero selects the exhaustive search.
    std::array<std::array<uint8_t, 2>, 6>
        candidates{}; ///< Face and optional antipode.
  };
  FaceCell cells[6][FaceCell::SIDE][FaceCell::SIDE]{}; ///< Dense face search.
  std::array<math::Vector, MAX_VERTICES> vertices{};   ///< Catalan corner rays.
  std::array<PolygonFaceFrame, MAX_FACES> faces{};     ///< Face frames.
  std::array<std::array<uint8_t, 2>, MAX_PAIRS> antipodes{}; ///< Pairs.
  std::array<uint16_t, MAX_FACES + 1> face_he_offset{}; ///< Half-edge offsets.
  std::array<PolygonEdgeTwin, MAX_HALF_EDGES> twins{};  ///< Paired half-edges.
  std::array<uint8_t, MAX_HALF_EDGES>
      corner{}; ///< Vertex of the outgoing half-edge.
  std::array<PolygonEdgeTwin, MAX_VERTICES>
      incident{};           ///< Canonical face corner per vertex.
  uint8_t vertex_count = 0; ///< Number of active vertex frames.
  KnotworkSolid solid{};    ///< Registry identity.
  const knotwork_detail::PolygonGeometries *polygons =
      nullptr;                                     ///< Regular face geometry.
  std::array<float, SIDE_BUCKETS> side_height{};   ///< Face height per sides.
  std::array<float, SIDE_BUCKETS> side_edge_len{}; ///< Edge length per sides.
  std::array<float, SIDE_BUCKETS> side_h_over_edge{};  ///< Height / edge ratio.
  std::array<float, SIDE_BUCKETS> side_sin_inradius{}; ///< Sin of inradius.
  std::array<float, SIDE_BUCKETS> side_cos_inradius{}; ///< Cos of inradius.
  float edge_arc = 1.0f;        ///< Arc of the first edge, or the mean edge arc
                                ///< on a Catalan solid, in radians.
  uint16_t half_edge_count = 0; ///< Total directed half-edges.
  uint8_t face_count = 0;       ///< Active face count.
  uint8_t pair_count = 0; ///< Active antipodal pairs (0 if non-symmetric).
  uint8_t min_sides = 3;  ///< Smallest face side count on this solid.
  uint8_t max_sides = 3;  ///< Largest face side count on this solid.
  bool misaligned_mixed_edges =
      false;          ///< Unlike faces disagree at their shared corners.
  bool ready = false; ///< Whether this table has been built.

  /** @brief Maps an edge-normalized face-local vector to the world.
   * @pre The solid must be non-Catalan.
   * @param face Frame of a face of this solid.
   * @param v Local vector with z along the face normal.
   * @return World vector at the solid's scale. */
  HS_SIZE_FLASH_MEMBER math::Vector to_world(const PolygonFaceFrame &face,
                                             math::Vector v) const {
    const int k = face.sides - knotwork_detail::MIN_POLYGON_SIDES;
    return (face.ex * v.x + face.ey * v.y) * side_edge_len[k] +
           face.selector * (v.z * side_height[k]);
  }

  /** @return Whether to index the selectors by cube cell. */
  bool uses_face_cells() const { return face_count >= 20; }

  /** @brief Finds the face reached by a ray, preserving selector order on ties.
   * @param dir Unit query direction.
   * @return Winning face and its projection. */
  HS_HOT_FLASH_MEMBER solid_face_detail::NearestFace
  select_face(const math::Vector &dir) const {
    if (uses_face_cells()) {
      const auto p = math::project_cube_face(dir);
      const float scale = (0.5f * FaceCell::SIDE) / p.major;
      const auto index = [&](float v) {
        return hs::clamp(static_cast<int>(v * scale + 0.5f * FaceCell::SIDE), 0,
                         FaceCell::SIDE - 1);
      };
      const auto &cell = cells[p.face][index(p.v)][index(p.u)];
      if (cell.count == 1) {
        const auto pair = cell.candidates[0];
        const float d = math::dot(dir, faces[pair[0]].selector);
        return {pair[d < 0.0f], pair_count ? fabsf(d) : d};
      }
      if (cell.count && pair_count)
        return solid_face_detail::nearest_face(
            dir,
            [&](uint8_t f) -> const math::Vector & {
              return faces[f].selector;
            },
            cell.candidates, cell.count, 0);
      if (cell.count) {
        const auto hit = solid_face_detail::nearest_face(
            dir,
            [&](uint8_t i) -> const math::Vector & {
              return faces[cell.candidates[i][0]].selector;
            },
            antipodes, 0, cell.count);
        return {cell.candidates[hit.index][0], hit.projection};
      }
    }
    return solid_face_detail::nearest_face(
        dir,
        [&](uint8_t f) -> const math::Vector & { return faces[f].selector; },
        antipodes, pair_count, face_count);
  }

  /** @return Whether the faces use a triangular fan around the centroid. */
  bool catalan() const { return solid >= KnotworkSolid::TRIAKIS_TETRAHEDRON; }

  /** @brief Resets face tables and metadata, leaving `cells` and `vertices`
   * for the builder. */
  HS_FLASH_MEMBER void reset() {
    faces.fill({});
    antipodes.fill({});
    face_he_offset.fill(0);
    twins.fill({});
    corner.fill(0);
    incident.fill({});
    vertex_count = 0;
    solid = {};
    polygons = nullptr;
    side_height.fill(0.0f);
    side_edge_len.fill(1.0f);
    side_h_over_edge.fill(0.0f);
    side_sin_inradius.fill(0.0f);
    side_cos_inradius.fill(0.0f);
    edge_arc = 1.0f;
    half_edge_count = 0;
    face_count = 0;
    pair_count = 0;
    min_sides = 3;
    max_sides = 3;
    ready = false;
    misaligned_mixed_edges = false;
  }
};

namespace knotwork_detail {

/** @brief One triangle of a Catalan face and its regular polygon counterpart. */
struct FaceSector {
  math::Vector center; ///< Unit centroid ray.
  math::Vector a;      ///< First mesh corner.
  math::Vector b;      ///< Second mesh corner.
  FacePoint2D p;       ///< Regular polygon corner corresponding to a.
  FacePoint2D q;       ///< Regular polygon corner corresponding to b.

  /** @param table Catalan solid.
   * @param f Face index.
   * @param edge Local edge index. */
  FaceSector(const PolygonSolidTable &table, int f, int edge) {
    const auto &face = table.faces[f];
    const int base = table.face_he_offset[f];
    center = face.selector;
    a = table.vertices[table.corner[base + edge]];
    b = table.vertices[table.corner[base + (edge + 1) % face.sides]];
    const auto &corners =
        (*table.polygons)[face.sides - MIN_POLYGON_SIDES].vertices;
    p = corners[edge];
    q = corners[edge + 1];
  }

  /** @param point Regular face coordinate.
   * @return Ray through the corresponding point in the mesh triangle. */
  math::Vector lift(FacePoint2D point) const {
    const float inv = 1.0f / (p.x * q.y - p.y * q.x);
    const float u = (point.x * q.y - point.y * q.x) * inv;
    const float v = (point.y * p.x - point.x * p.y) * inv;
    return center + (a - center) * u + (b - center) * v;
  }

  /** @param dir Unit query direction.
   * @param point Projected regular polygon coordinate.
   * @return Minimum barycentric weight, negative outside the triangle. */
  float project(const math::Vector &dir, FacePoint2D &point) const {
    const auto x = a - center;
    const auto y = b - center;
    const auto normal = math::cross(x, y);
    const float det = math::dot(normal, dir);
    if (det * math::dot(normal, center) <= 0.0f)
      return -1.0f;
    const auto tangent = math::cross(center, dir);
    const float u = math::dot(tangent, y) / det;
    const float v = -math::dot(tangent, x) / det;
    point = {u * p.x + v * q.x, u * p.y + v * q.y};
    return fminf(fminf(u, v), 1.0f - u - v);
  }
};

/** @brief Locates a ray in the mesh fan, starting at the nearest centroid.
 * @param table Catalan solid.
 * @param dir Unit query direction.
 * @param face Initial face, updated to the containing face.
 * @return Regular polygon coordinate. */
inline HS_HOT_FLASH_MEMBER FacePoint2D project_catalan(
    const PolygonSolidTable &table, const math::Vector &dir, uint8_t &face) {
  FacePoint2D point{};
  // Normalized dual vertices need not be coplanar. Test the mesh edges
  // before accepting the nearest centroid.
  for (int pass = -2; pass < table.face_count; ++pass) {
    if (pass >= 0)
      face = static_cast<uint8_t>(pass);
    const auto &frame = table.faces[face];
    if (math::dot(frame.selector, dir) <= 0.0f)
      continue;
    int closest = 0;
    float best = -1.0f;
    for (int edge = 0; edge < frame.sides; ++edge) {
      const float weight = FaceSector(table, face, edge).project(dir, point);
      if (weight >= -2e-6f)
        return point;
      if (weight > best) {
        best = weight;
        closest = edge;
      }
    }
    if (pass < 0)
      face = table.twins[table.face_he_offset[face] + closest].face;
  }
  // no death case: the closed mesh covers the sphere.
  HS_CHECK(false, "sphere knotwork: ray outside Catalan mesh");
  return {};
}

/** @brief Bounds the winning face over each cube cell.
 * @param table Complete selector table. */
inline HS_FLASH_MEMBER void build_face_cells(PolygonSolidTable &table) {
  constexpr int SIDE = PolygonSolidTable::FaceCell::SIDE;
  const int count = table.pair_count ? table.pair_count : table.face_count;
  const auto selector = [&](int i) {
    return table.faces[table.pair_count ? table.antipodes[i][0] : i].selector;
  };
  for (int face = 0; face < 6; ++face) {
    for (int y = 0; y < SIDE; ++y) {
      for (int x = 0; x < SIDE; ++x) {
        auto &cell = table.cells[face][y][x];
        cell.count = 0;
        const auto center =
            math::cube_face_point(face, (2 * x + 1) * (1.0f / SIDE) - 1.0f,
                                  (2 * y + 1) * (1.0f / SIDE) - 1.0f);
        math::Vector best{};
        float peak = -1.0f;
        for (int i = 0; i < count; ++i) {
          const auto v = selector(i);
          const float d = math::dot(center, v);
          const float score = table.pair_count ? fabsf(d) : d;
          if (score > peak) {
            best = d < 0.0f && table.pair_count ? -v : v;
            peak = score;
          }
        }
        // Projection is linear on the cube. Bound the gain at any corner,
        // including roundoff in the cell index and both dot products.
        const auto possible = [&](math::Vector v) HS_FLASH_INLINE {
          const auto delta = v - best;
          // The major axis is fixed on the entire cube face.
          const float dx = fabsf(delta.x), dy = fabsf(delta.y),
                      dz = fabsf(delta.z);
          const float reach = (face < 2   ? dy + dz
                               : face < 4 ? dx + dz
                                          : dx + dy) *
                              (1.0f / SIDE);
          return math::dot(delta, center) + reach >= -1.0e-5f;
        };
        for (uint8_t f = 0; f < count; ++f) {
          const auto v = selector(f);
          if (!possible(v) && !(table.pair_count && possible(-v)))
            continue;
          if (cell.count == cell.candidates.size()) {
            cell.count = 0;
            break;
          }
          cell.candidates[cell.count++] = table.pair_count
                                              ? table.antipodes[f]
                                              : std::array<uint8_t, 2>{f, f};
        }
      }
    }
  }
}

/** @brief Populates a PolygonSolidTable from the Solids registry.
 * @param solid Selected base mesh.
 * @param table Default-constructed or reset() table, populated in place.
 * @param polygons Shared regular-polygon geometry table. */
inline HS_FLASH_MEMBER void
build_polygon_solid_table(KnotworkSolid solid, PolygonSolidTable &table,
                          const PolygonGeometries &polygons) {
  ScratchScope keep_a(scratch_arena_a);
  ScratchScope keep_b(scratch_arena_b);
  const PolyMesh mesh = Solids::get_entry(static_cast<size_t>(solid))
                            .generate(scratch_arena_a, scratch_arena_b);
  const size_t num_faces = mesh.num_faces();
  const size_t num_half_edges = mesh.get_faces_size();
  // no death case: the base mesh roster fits the face table.
  HS_CHECK(num_faces <= PolygonSolidTable::MAX_FACES,
           "sphere knotwork: solid exceeds face budget");
  // no death case: the base mesh roster fits the edge table.
  HS_CHECK(num_half_edges <= PolygonSolidTable::MAX_HALF_EDGES,
           "sphere knotwork: solid exceeds half-edge budget");

  table.polygons = &polygons;
  table.solid = solid;
  table.vertex_count = 0;
  table.face_count = static_cast<uint8_t>(num_faces);
  table.half_edge_count = static_cast<uint16_t>(num_half_edges);
  table.min_sides = MAX_POLYGON_SIDES;
  table.max_sides = MIN_POLYGON_SIDES;

  auto *records =
      scratch_arena_b.allocate_n<HalfEdgePairRecord>(num_half_edges);
  auto *he_owner = scratch_arena_a.allocate_n<PolygonEdgeTwin>(num_half_edges);

  const auto set_scale = [&](int sides, float height, float edge_len,
                             float inv_edge) {
    const size_t side_k = static_cast<size_t>(sides - MIN_POLYGON_SIDES);
    if (table.side_h_over_edge[side_k] == 0.0f) {
      const float h_over_edge = height * inv_edge;
      table.side_height[side_k] = height;
      table.side_edge_len[side_k] = edge_len;
      table.side_h_over_edge[side_k] = h_over_edge;
      const float inr = polygons[side_k].inradius;
      const float inv_inr = 1.0f / sqrtf(inr * inr + h_over_edge * h_over_edge);
      table.side_sin_inradius[side_k] = inr * inv_inr;
      table.side_cos_inradius[side_k] = h_over_edge * inv_inr;
    }
  };
  float arc_sum = 0;
  size_t face_start = 0;
  for (size_t f = 0; f < num_faces; ++f) {
    const uint8_t sides = mesh.face_counts[f];
    table.face_he_offset[f] = static_cast<uint16_t>(face_start);
    if (sides < table.min_sides)
      table.min_sides = sides;
    if (sides > table.max_sides)
      table.max_sides = sides;

    const auto [center, normal, height, selector] =
        solid_face_detail::face_plane(mesh, face_start, sides);
    const uint8_t polar_q = static_cast<uint8_t>(
        hs::clamp(static_cast<int>(lroundf(fabsf(normal.y) * 255.0f)), 0, 255));
    if (table.catalan()) {
      table.faces[f] = {center.normalized(), {}, {}, sides, polar_q};
    } else {
      const auto on_plane = [&](const math::Vector &v) {
        return v + normal * (height - math::dot(normal, v));
      };
      const math::Vector pc = on_plane(center);
      const math::Vector v0 = on_plane(mesh.vertices[mesh.faces[face_start]]);
      const math::Vector v1 =
          on_plane(mesh.vertices[mesh.faces[face_start + 1]]);
      const float edge_len = (v1 - v0).length();
      // no death case: the registry solids have no degenerate faces.
      HS_CHECK(edge_len > 1.0e-6f, "sphere knotwork: degenerate face edge");
      const float inv_edge = 1.0f / edge_len;
      if (f == 0) {
        const math::Vector u0 =
            mesh.vertices[mesh.faces[face_start]].normalized();
        const math::Vector u1 =
            mesh.vertices[mesh.faces[face_start + 1]].normalized();
        table.edge_arc = math::geodesic_angle(u0, u1);
      }
      set_scale(sides, height, edge_len, inv_edge);
      const math::Vector e1 = (v0 - pc).normalized();
      math::Vector e2 = math::cross(normal, e1).normalized();
      if (math::dot(v1 - pc, e2) < 0.0f)
        e2 = e2 * -1.0f;

      const math::Vector ex = (e1 - selector * math::dot(pc, e1)) * inv_edge;
      const math::Vector ey = (e2 - selector * math::dot(pc, e2)) * inv_edge;
      table.faces[f] = {selector, ex, ey, sides, polar_q};
    }

    for (uint8_t k = 0; k < sides; ++k) {
      const size_t he = face_start + k;
      const uint16_t u = mesh.faces[he];
      const uint16_t v =
          mesh.faces[face_start + ((k + 1 == sides) ? 0 : k + 1)];
      fill_edge_record(records[he], u, v, static_cast<uint16_t>(he));
      he_owner[he] = {static_cast<uint8_t>(f), k};
      if (table.catalan()) {
        table.vertices[u] = mesh.vertices[u];
        arc_sum += math::geodesic_angle(mesh.vertices[u], mesh.vertices[v]);
      }
      table.corner[he] = static_cast<uint8_t>(u);
      table.incident[u] = he_owner[he];
      table.vertex_count =
          std::max(table.vertex_count, static_cast<uint8_t>(u + 1));
    }
    face_start += sides;
  }
  if (table.catalan()) {
    table.edge_arc = arc_sum / static_cast<float>(num_half_edges);
    const float edge = 2.0f * sinf(0.5f * table.edge_arc);
    const float radius =
        polygons[table.max_sides - MIN_POLYGON_SIDES].vertices[0].x * edge;
    set_scale(table.max_sides, sqrtf(1.0f - radius * radius), edge,
              1.0f / edge);
  }
  table.face_he_offset[num_faces] = static_cast<uint16_t>(face_start);

  pair_half_edges(records, num_half_edges, [&](uint16_t a, uint16_t b) {
    table.twins[a] = he_owner[b];
    table.twins[b] = he_owner[a];
  });

  if (!table.catalan() && table.min_sides != table.max_sides) {
    const auto corner_ray = [&](const PolygonFaceFrame &face,
                                int corner) HS_SIZE_FLASH_MEMBER {
      const int k = face.sides - MIN_POLYGON_SIDES;
      const auto pt = polygons[k].vertices[corner];
      return table.to_world(
          face, math::gnomonic_lift(pt.x, pt.y, table.side_h_over_edge[k]));
    };
    for (size_t f = 0; f < num_faces && !table.misaligned_mixed_edges; ++f) {
      const auto &face = table.faces[f];
      for (int edge = 0; edge < face.sides; ++edge) {
        const auto twin = table.twins[table.face_he_offset[f] + edge];
        const auto &other = table.faces[twin.face];
        if (face.sides != other.sides &&
            (corner_ray(face, edge) - corner_ray(other, twin.edge + 1))
                    .length() > 1.0e-6f) {
          table.misaligned_mixed_edges = true;
          break;
        }
      }
    }
  }

  table.pair_count = solid_face_detail::pair_antipodal_selectors(
      [&](size_t face) -> const math::Vector & {
        return table.faces[face].selector;
      },
      num_faces, table.antipodes);
  if (table.uses_face_cells())
    build_face_cells(table);
  table.ready = true;
}

/** @brief Instance-local LRU cache of active polyhedron face tables.
 * @tparam Endpoints Number of concurrently prepared recipes. */
template <size_t Endpoints> struct PolygonSolidSlots {
  static_assert(Endpoints == 1 || Endpoints == 2);
  static constexpr size_t SLOTS = Endpoints; ///< One solid per recipe.

  PolygonGeometries polygons{};                  ///< Regular polygon table.
  std::array<PolygonSolidTable, SLOTS> tables{}; ///< Built face tables.
  std::array<uint32_t, SLOTS> ticks{};           ///< LRU use timestamps.
  uint32_t clock = 0;                            ///< Monotonic access clock.
  bool polygons_ready = false;                   ///< Polygon table built flag.

  /** @param solid Selected base mesh.
   * @param keep Face table reserved by another prepared recipe.
   * @return Immutable cached face table for @p solid. */
  HS_FLASH_MEMBER const PolygonSolidTable *
  get(KnotworkSolid solid, const PolygonSolidTable *keep = nullptr) {
    if (!polygons_ready) {
      build_polygon_geometries(polygons);
      polygons_ready = true;
    }
    size_t victim = SLOTS > 1 && keep == &tables.front() ? 1 : 0;
    for (size_t i = 0; i < SLOTS; ++i) {
      if (tables[i].ready && tables[i].solid == solid) {
        ticks[i] = ++clock;
        return &tables[i];
      }
      if (&tables[i] != keep && ticks[i] < ticks[victim])
        victim = i;
    }
    ticks[victim] = ++clock;
    tables[victim].reset();
    build_polygon_solid_table(solid, tables[victim], polygons);
    return &tables[victim];
  }
};

using PolygonSolidCache =
    PolygonSolidSlots<2>; ///< Retained and incoming solids.

} // namespace knotwork_detail

} // namespace Pattern
