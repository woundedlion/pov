/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file knotwork_weave.h
 * @brief Polygon knotwork face geometry and ribbon weaving. */

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>

#include "core/math/cube_projection.h"
#include "core/math/scalar_kernels.h"
#include "core/math/spherical.h"
#include "core/memory.h"
#include "core/mesh/mesh.h"
#include "core/mesh/solids.h"
#include "core/pattern/ribbon.h"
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
      for (size_t i = 0; i < Solids::BASE_MESH_COUNT; ++i) {
        const char *id = KNOTWORK_SOLID_IDS[i];
        for (const char *label = Solids::BASE_MESH_OPTIONS[i]; *label;
             ++label) {
          char c = *label;
          if (c >= 'A' && c <= 'Z')
            c = static_cast<char>(c - 'A' + 'a');
          if (*id++ != (c == ' ' ? '-' : c))
            return false;
        }
        if (*id)
          return false;
      }
      return true;
    }(),
    "KNOTWORK_SOLID_IDS must match BASE_MESH_OPTIONS in order");

/** @brief Ribbon curvature style of spherical polygon knotwork. */
enum class KnotworkCurve : uint8_t {
  CELTIC,
  ISLAMIC,
  BAROQUE,
  GIRIH,
  OGEE,
  GOTHIC,
  CLOVER,
  S_CURVE,
  SPIRAL,
  LOBED,
  TEARDROP,
  ROUNDOVER,
  SERPENTINE
};

/** @brief Band arrangement and center-ring motif of spherical knotwork. */
enum class KnotworkMotif : uint8_t {
  PARALLEL,
  FRAMED_ROSETTE,
  SCALLOPED_STAR,
  TWISTED_ROPE,
  RINGED_STAR,
  COUNTER_WEAVE,
  NESTED_ROSETTE,
  VERTEX_RINGS,
  HELIX_BRAID,
  GUILLOCHE,
  TRISKELE,
  LOTUS,
  SOLOMON,
  CHAINMAIL,
  MEANDER,
  VESICA,
  BASKETRY,
  TREE_OF_LIFE,
  OUROBOROS
};

/** @brief Center ornament on each polygon face. */
enum class KnotworkCenter : uint8_t {
  AUTO,
  NONE,
  RING,
  STAR,
  FLOWER,
  CONCENTRIC
};

/** @brief Face plane selector and unit-edge tangent basis for one K-gon. */
struct PolygonFaceFrame {
  math::Vector selector{}; ///< Plane selector or Catalan centroid ray.
  math::Vector ex{};       ///< Tangent x-axis scaled by 1 / edge_length.
  math::Vector ey{};       ///< Tangent y-axis scaled by 1 / edge_length.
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
using PolygonGeometries =
    std::array<PolygonGeometry, MAX_POLYGON_SIDES - MIN_POLYGON_SIDES + 1>;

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

  static constexpr size_t SIDE_BUCKETS = knotwork_detail::MAX_POLYGON_SIDES -
                                         knotwork_detail::MIN_POLYGON_SIDES +
                                         1; ///< Polygon side-count buckets.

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
  float edge_arc = 1.0f;        ///< Solid edge geodesic arc in radians.
  uint16_t half_edge_count = 0; ///< Total directed half-edges.
  uint8_t face_count = 0;       ///< Active face count.
  uint8_t pair_count = 0; ///< Active antipodal pairs (0 if non-symmetric).
  uint8_t min_sides = 3;  ///< Smallest face side count on this solid.
  uint8_t max_sides = 3;  ///< Largest face side count on this solid.
  bool misaligned_mixed_edges =
      false;          ///< Unlike faces disagree at their shared corners.
  bool ready = false; ///< Whether this table has been built.

  /** @brief Maps an edge-normalized face-local vector to the world.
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
 * @param table Destination table populated in place.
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

/** @brief Nearest distance to a polyline and position along it. */
struct SegDist {
  float dist; ///< Distance in the metric of the returning function.
  float t;    ///< Normalized position along the whole polyline in [0, 1].
};

/** @brief Computes squared point-to-segment distance.
 * @param q Query point.
 * @param a Segment start.
 * @param b Segment end.
 * @param t Clamped parameter in [0, 1] at the nearest point.
 * @return Squared distance. */
HS_HOT_INLINE inline float dist_segment_squared(FacePoint2D q, FacePoint2D a,
                                                FacePoint2D b, float &t) {
  const float pax = q.x - a.x;
  const float pay = q.y - a.y;
  const float bax = b.x - a.x;
  const float bay = b.y - a.y;
  const float denom = bax * bax + bay * bay;
  t = denom > 1.0e-7f ? hs::clamp((pax * bax + pay * bay) / denom, 0.0f, 1.0f)
                      : 0.0f;
  const float dx = pax - bax * t;
  const float dy = pay - bay * t;
  return dx * dx + dy * dy;
}

/** @param a Start point.
 * @param z End point.
 * @param t Interpolation fraction.
 * @return Point along the segment from a to z. */
HS_HOT_INLINE inline FacePoint2D lerp_point(FacePoint2D a, FacePoint2D z,
                                            float t) {
  return {a.x + (z.x - a.x) * t, a.y + (z.y - a.y) * t};
}

/** @param a Start point.
 * @param c Control point.
 * @param z End point.
 * @param t Interpolation fraction.
 * @return Point along the quadratic Bézier curve. */
HS_HOT_INLINE inline FacePoint2D quadratic_point(FacePoint2D a, FacePoint2D c,
                                                 FacePoint2D z, float t) {
  const float u = 1.0f - t;
  return {u * u * a.x + 2.0f * u * t * c.x + t * t * z.x,
          u * u * a.y + 2.0f * u * t * c.y + t * t * z.y};
}

/** @brief Interpolates the position of one port on a polygon edge.
 * @param polygon Cached regular face geometry.
 * @param edge Polygon edge index.
 * @param slot Port index on the edge.
 * @param ports Ports per edge.
 * @return Port position in edge-normalized coordinates. */
HS_HOT_INLINE inline FacePoint2D polygon_port(const PolygonGeometry &polygon,
                                              int edge, int slot, int ports) {
  const auto &a = polygon.vertices[edge];
  const auto &b = polygon.vertices[edge + 1];
  const float frac =
      static_cast<float>(slot + 1) / static_cast<float>(ports + 1);
  return lerp_point(a, b, frac);
}

inline constexpr int MAX_STRAND_SEGMENTS = 12; ///< Largest segment count.
inline constexpr int MAX_BANDS = 3;            ///< Largest number of bands.
inline constexpr int MAX_STRANDS = MAX_POLYGON_SIDES * MAX_BANDS; ///< Per face.
/// Port reach preserving the midpoint cusp and both adjacent chords.
inline constexpr int CUSP_REACH = MAX_STRAND_SEGMENTS / 2 - 2;
inline constexpr int RING_OTHER =
    MAX_STRANDS; ///< Crossing slot for center ring.
inline constexpr size_t MAX_GLOBAL_STRANDS =
    PolygonSolidTable::MAX_HALF_EDGES * MAX_BANDS; ///< Polyhedron edge strands.

/** @brief Tessellated ribbon centerline with cached axis-aligned bounds. */
struct RibbonPolyline {
  std::array<FacePoint2D, MAX_STRAND_SEGMENTS + 1>
      points{};         ///< Polyline vertices.
  uint8_t segments = 0; ///< Active segment count; zero marks an unused line.
  uint16_t corners = 0; ///< Protected interior turns, by vertex index.
  // Exact extrema, by point index.
  uint8_t min_x = 0; ///< Leftmost point.
  uint8_t max_x = 0; ///< Rightmost point.
  uint8_t min_y = 0; ///< Lowest point.
  uint8_t max_y = 0; ///< Highest point.

  /** @brief Clears active geometry without touching the stored vertices. */
  HS_HOT_INLINE void clear() {
    segments = 0;
    corners = 0;
    min_x = max_x = min_y = max_y = 0;
  }

  /** @param i Interior vertex index.
   * @param step Chords on each side of the vertex.
   * @return Cosine of the directional change, treating collapsed legs as straight. */
  HS_FLASH_MEMBER float turn_cosine(int i, int step) const {
    const auto a = points[i - step], p = points[i], b = points[i + step];
    const float x = p.x - a.x, y = p.y - a.y;
    const float u = b.x - p.x, v = b.y - p.y;
    const float square = (x * x + y * y) * (u * u + v * v);
    return square > 1.0e-16f ? (x * u + y * v) / sqrtf(square) : 1.0f;
  }

  /** @brief Mark reversals before redistributing the samples along a strand.
   * @param flowing Only preserve turns that double back on themselves. */
  HS_FLASH_MEMBER void mark_corners(bool flowing) {
    static_assert(MAX_STRAND_SEGMENTS < 16);
    for (int i = 3; i <= segments - 3; ++i) {
      const float turn = turn_cosine(i, 1);
      // A hairpin reverses at both scales. An isolated angle on a
      // faceted strand stands out against its two neighboring tangents.
      if ((turn < 0.0f && turn_cosine(i, 2) < -0.8f) ||
          (!flowing && turn < 0.8f && turn < turn_cosine(i - 1, 1) &&
           turn < turn_cosine(i + 1, 1)))
        corners |= 1u << i;
    }
  }

  /** @brief Recomputes axis-aligned bounds from active vertices. */
  HS_HOT_INLINE void compute_bounds() {
    min_x = max_x = min_y = max_y = 0;
    for (uint8_t i = 1; i <= segments; ++i) {
      if (points[i].x < points[min_x].x)
        min_x = i;
      if (points[i].x > points[max_x].x)
        max_x = i;
      if (points[i].y < points[min_y].y)
        min_y = i;
      if (points[i].y > points[max_y].y)
        max_y = i;
    }
  }

  /** @param q Query point.
   * @param margin Maximum relevant distance.
   * @return Whether the query misses the expanded polyline bounds. */
  HS_HOT_INLINE bool outside(FacePoint2D q, float margin) const {
    return q.x < points[min_x].x - margin || q.x > points[max_x].x + margin ||
           q.y < points[min_y].y - margin || q.y > points[max_y].y + margin;
  }
};

/** @brief Polygon strand construction for one weave order. */
struct RibbonShape {
  float pull_factor;   ///< Ordinary inward control-point pull.
  float corner_pull;   ///< Inward control-point pull at corners.
  uint8_t sides;       ///< Polygon side count.
  uint8_t bands;       ///< Strands starting on each edge.
  uint8_t base_skip;   ///< Edge stride of ordinary strands.
  KnotworkCurve curve; ///< Ribbon curvature style.
  KnotworkMotif motif; ///< Ribbon arrangement.
  KnotworkCenter center = KnotworkCenter::AUTO; ///< Face ornament.
  float depth = 1;                              ///< Height in edge lengths.

  /** @return Resolved face ornament. */
  constexpr KnotworkCenter ornament() const {
    if (center != KnotworkCenter::AUTO)
      return center;
    return motif == KnotworkMotif::RINGED_STAR ? KnotworkCenter::RING
                                               : KnotworkCenter::NONE;
  }

  HS_FLASH_INLINE constexpr bool
  operator==(const RibbonShape &) const = default;

  /** @return Whether the curve or motif adds a chord-space deformation. */
  constexpr bool deformed() const {
    return motif >= KnotworkMotif::GUILLOCHE || curve >= KnotworkCurve::S_CURVE;
  }

  /** @return Whether the strand uses full-curve cubic-spline fairing. */
  constexpr bool faired_interior() const {
    if (motif == KnotworkMotif::MEANDER || motif == KnotworkMotif::GUILLOCHE ||
        motif == KnotworkMotif::LOTUS || motif == KnotworkMotif::SOLOMON ||
        motif == KnotworkMotif::BASKETRY)
      return false;
    return curve == KnotworkCurve::OGEE || curve == KnotworkCurve::S_CURVE ||
           curve == KnotworkCurve::SPIRAL || curve == KnotworkCurve::SERPENTINE;
  }

  /** @return Whether a flowing strand rotates about the face center. */
  constexpr bool faired_rotation() const {
    return faired_interior() && (curve == KnotworkCurve::SPIRAL ||
                                 motif == KnotworkMotif::TRISKELE ||
                                 motif == KnotworkMotif::TREE_OF_LIFE ||
                                 motif == KnotworkMotif::OUROBOROS);
  }

  /** @return Movable vertices per end before the first protected corner. */
  constexpr int port_reach() const {
    if (faired_interior())
      return MAX_STRAND_SEGMENTS / 2;
    if (motif == KnotworkMotif::MEANDER)
      return 2;
    if (curve == KnotworkCurve::GIRIH || motif == KnotworkMotif::GUILLOCHE)
      return 3;
    return CUSP_REACH;
  }

  /** @return Whether multi-band strands twist across edges. */
  HS_HOT_INLINE bool is_twisted() const {
    return bands > 1 && (motif == KnotworkMotif::TWISTED_ROPE ||
                         motif == KnotworkMotif::HELIX_BRAID ||
                         motif == KnotworkMotif::BASKETRY);
  }

  /** @param b Local band.
   * @return Partner band across the edge. */
  HS_HOT_INLINE int mate_band(int b) const {
    return is_twisted() ? bands - 1 - b : b;
  }

  /** @param b Starting band.
   * @return Edge stride for that band. */
  HS_HOT_INLINE int skip_for(int b) const {
    if (motif == KnotworkMotif::CHAINMAIL && b == 0)
      return 0;
    if (motif == KnotworkMotif::OUROBOROS && b == 0)
      return 1;
    if (bands > 1) {
      if (motif == KnotworkMotif::LOTUS && b == 0)
        return 0;
      if (motif == KnotworkMotif::SOLOMON && b == 0)
        return sides / 2;
      if (motif == KnotworkMotif::VESICA && b == 0)
        return sides - 1;
      if (motif == KnotworkMotif::TREE_OF_LIFE && b == 0)
        return (sides - base_skip) % sides;
      if (motif == KnotworkMotif::FRAMED_ROSETTE && b == 0)
        return sides - 1;
      if (motif == KnotworkMotif::SCALLOPED_STAR && b == 0)
        return 0;
      if (motif == KnotworkMotif::COUNTER_WEAVE && (b & 1) == 1) {
        const int alt = sides - 1 - base_skip;
        return alt != base_skip ? alt : (base_skip + 1) % sides;
      }
      if (motif == KnotworkMotif::NESTED_ROSETTE) {
        if (b == 0)
          return sides - 1;
        if (b < bands - 1)
          return base_skip == 1 ? 0 : 1;
      }
      if (motif == KnotworkMotif::VERTEX_RINGS) {
        if (b == 0)
          return sides - 1;
        if (b == 1)
          return 1;
      }
    }
    return base_skip;
  }

  /** @param a First ribbon index.
   * @param b Second ribbon index.
   * @return Whether two nested returns may touch without crossing. */
  HS_FLASH_MEMBER bool nested_returns(int a, int b) const {
    if (a / bands != b / bands || is_twisted() || deformed())
      return false;
    return skip_for(a % bands) == 0 && skip_for(b % bands) == 0;
  }

  /** @brief Deforms the ribbon in chord coordinates, preserving both ports.
   * @param line Tessellated strand on edge zero.
   * @param polygon Regular face containing the strand.
   * @param b Band index.
   * @param rotating Limit rotation on flowing strands without hairpins. */
  HS_FLASH_MEMBER void deform(RibbonPolyline &line,
                              const PolygonGeometry &polygon, int b,
                              bool rotating) const {
    const auto a = line.points[0];
    const auto z = line.points[line.segments];
    const float dx = z.x - a.x;
    const float dy = z.y - a.y;
    const float chord = sqrtf(dx * dx + dy * dy);
    const float inward = a.x * dy - a.y * dx < 0.0f ? -1.0f : 1.0f;
    const float span = fminf(chord, polygon.inradius * 1.6f);
    const float hand = (b & 1) ? -1.0f : 1.0f;
    const bool returns = skip_for(b) == 0;
    const float bend_depth = returns ? 0.34f : 0.18f;
    float previous = 0.0f;
    for (int i = 1; i < line.segments; ++i) {
      const float t = static_cast<float>(i) / static_cast<float>(line.segments);
      const float u = 2.0f * t - 1.0f;
      const float arch = 1.0f - u * u;
      const float angle = math::TWO_PI_F * t;
      float bend = 0.0f;
      float shift = 0.0f;
      float rotate = 0.0f;
      switch (curve) {
      case KnotworkCurve::S_CURVE:
        bend = 0.18f * arch * sinf(angle);
        break;
      case KnotworkCurve::SPIRAL:
        rotate = 0.82f * arch;
        bend = 0.14f * arch;
        break;
      case KnotworkCurve::LOBED:
        bend = 0.13f * arch * (0.45f - cosf(2.0f * angle));
        break;
      case KnotworkCurve::TEARDROP:
        shift = -0.18f * arch;
        bend = 0.28f * arch * (1.0f - u);
        break;
      case KnotworkCurve::ROUNDOVER:
        shift = 0.5f * (-cosf(math::PI_F * t) - u);
        bend = bend_depth * sinf(math::PI_F * t);
        break;
      case KnotworkCurve::SERPENTINE:
        bend = 0.14f * arch * sinf(2.0f * angle);
        break;
      default:
        break;
      }
      switch (motif) {
      case KnotworkMotif::GUILLOCHE:
        bend += 0.11f * hand * arch * cosf(3.0f * angle);
        break;
      case KnotworkMotif::TRISKELE:
        rotate += 0.58f * arch * (1.0f + u);
        bend += bend_depth * arch * (1.0f - u);
        break;
      case KnotworkMotif::LOTUS:
        bend += 1.25f * bend_depth * (1.0f - fabsf(u));
        shift += 0.20f * u * arch;
        break;
      case KnotworkMotif::SOLOMON:
        bend += bend_depth * hand * (1.0f - u * u * u * u);
        shift += 0.22f * u * arch;
        break;
      case KnotworkMotif::CHAINMAIL:
        shift += 0.5f * (sinf(2.1f * u) / sinf(2.1f) - u);
        bend += bend_depth * (cosf(2.1f * u) - cosf(2.1f));
        break;
      case KnotworkMotif::MEANDER: {
        const int step = std::min(i, line.segments - i);
        bend += bend_depth * (step == 1 ? 0.5f : (step <= 3 ? 1.0f : 0.18f));
        shift += (step <= 2   ? -0.75f * step
                  : step <= 4 ? 3.5f - step
                              : 0.0f) *
                 (u < 0.0f ? 1.0f : -1.0f) / line.segments;
        break;
      }
      case KnotworkMotif::VESICA:
        bend += 0.24f * arch * hand;
        break;
      case KnotworkMotif::BASKETRY:
        bend += 0.12f * hand * hs::clamp(3.0f * sinf(angle), -1.0f, 1.0f);
        break;
      case KnotworkMotif::TREE_OF_LIFE:
        bend += 0.24f * hand * arch * (0.4f + cosf(angle));
        rotate += 0.26f * arch;
        break;
      case KnotworkMotif::OUROBOROS:
        rotate += 0.21f * hand * arch;
        bend += (b == 0 ? -0.11f : 0.26f) * arch;
        break;
      default:
        break;
      }
      auto &p = line.points[i];
      if (returns && bands > 1 && !is_twisted()) {
        // Nested returns share a midpoint, so scale the curl by each chord.
        bend *= 0.5f;
        shift *= 0.5f;
        rotate *= 0.5f * span;
      }
      const float normal = inward * bend * span / chord;
      p.x += shift * dx - normal * dy;
      p.y += shift * dy + normal * dx;
      if (rotate != 0.0f) {
        const float c = cosf(rotate);
        const float s = sinf(rotate);
        p = {c * p.x - s * p.y, s * p.x + c * p.y};
      }
      // Strict chord order excludes self-crossings, which have no crossing bit.
      const float progress =
          ((p.x - a.x) * dx + (p.y - a.y) * dy) / (chord * chord);
      const float along =
          rotating
              ? t
              : hs::clamp(progress, previous + 0.01f,
                          fminf(t + 0.18f, 1.0f - 0.01f * (line.segments - i)));
      previous = along;
      const FacePoint2D base{a.x + along * dx, a.y + along * dy};
      float ox = p.x - a.x - progress * dx;
      float oy = p.y - a.y - progress * dy;
      if (returns) {
        const auto &n = polygon.normals[0];
        const float lift =
            fmaxf(0.0f, 0.07f * arch * span - n.x * ox - n.y * oy);
        ox += lift * n.x;
        oy += lift * n.y;
      }
      // Face-centered rotation can displace a short chord by several chord lengths.
      float scale =
          rotating ? chord / sqrtf(chord * chord + 4.0f * (ox * ox + oy * oy))
                   : 1.0f;
      for (int edge = 0; edge < sides; ++edge) {
        const auto &n = polygon.normals[edge];
        const float outward = -n.x * ox - n.y * oy;
        const float room = polygon.inradius + n.x * base.x + n.y * base.y;
        if (outward > 1.0e-6f && outward * scale > room)
          scale = fmaxf(0.0f, 0.96f * room / outward);
      }
      p = {base.x + scale * ox, base.y + scale * oy};
    }
  }

  /** @param polygon Polygon geometry.
   * @param b Starting band.
   * @return Tessellated centerline from the selected band on edge zero. */
  HS_HOT_INLINE RibbonPolyline polyline(const PolygonGeometry &polygon,
                                        int b) const {
    const int skip = skip_for(b);
    const bool twisted = is_twisted();
    const bool helix = bands > 1 && motif == KnotworkMotif::HELIX_BRAID;
    const int ports = bands * 2;
    const int target_slot = twisted ? (bands + b) : (ports - 1 - b);
    const FacePoint2D a = polygon_port(polygon, 0, b, ports);
    const FacePoint2D z = polygon_port(polygon, skip, target_slot, ports);
    const auto &n_a = polygon.normals[0];
    const auto &n_z = polygon.normals[skip];
    const float dx = z.x - a.x;
    const float dy = z.y - a.y;
    const float chord = sqrtf(dx * dx + dy * dy);
    float factor = skip == sides - 1 ? corner_pull : pull_factor;
    if (sides == 3 && bands > 1 && skip == 1 && b > 0)
      factor *= 0.45f;
    const float pull =
        (skip == 0 && (bands == 1 || twisted) ? fmaxf(chord, 0.45f) : chord) *
        factor;

    float bow = 0.0f;
    if (twisted && chord > 1.0e-4f) {
      const float mid_x = 0.5f * (a.x + z.x);
      const float mid_y = 0.5f * (a.y + z.y);
      const float out_sign = (mid_x * -dy + mid_y * dx) < 0.0f ? -1.0f : 1.0f;
      if (helix) {
        const float alt_sign = (b & 1) == 0 ? 1.0f : -1.0f;
        const float amp = 0.22f + 0.06f * static_cast<float>(b >> 1);
        bow = amp * alt_sign * out_sign;
      } else {
        const float band_spread =
            static_cast<float>(b) - 0.5f * static_cast<float>(bands - 1);
        bow = (0.16f + 0.14f * band_spread) * out_sign;
      }
    }

    RibbonPolyline line{};
    line.segments = MAX_STRAND_SEGMENTS;
    if (curve == KnotworkCurve::GIRIH) {
      const float miter = pull * 0.85f;
      const FacePoint2D p1{a.x + n_a.x * miter - dy * bow * 0.6f,
                           a.y + n_a.y * miter + dx * bow * 0.6f};
      const FacePoint2D p2{z.x + n_z.x * miter - dy * bow * 0.6f,
                           z.y + n_z.y * miter + dx * bow * 0.6f};
      line.points[0] = a;
      const std::array<FacePoint2D, 4> corners{a, p1, p2, z};
      for (int i = 1; i < MAX_STRAND_SEGMENTS; ++i) {
        const int leg = (i - 1) / 4;
        const float t = static_cast<float>(i - 4 * leg) * 0.25f;
        line.points[i] = lerp_point(corners[leg], corners[leg + 1], t);
      }
      line.points[MAX_STRAND_SEGMENTS] = z;
    } else if (curve == KnotworkCurve::OGEE) {
      const FacePoint2D p1{a.x + n_a.x * pull - dy * bow,
                           a.y + n_a.y * pull + dx * bow};
      const FacePoint2D p2{z.x + n_z.x * pull - dy * bow,
                           z.y + n_z.y * pull + dx * bow};
      line.points[0] = a;
      for (int i = 1; i < MAX_STRAND_SEGMENTS; ++i) {
        const float t = static_cast<float>(i) *
                        (1.0f / static_cast<float>(MAX_STRAND_SEGMENTS));
        const float u = 1.0f - t;
        const float u2 = u * u;
        const float t2 = t * t;
        const float w0 = u2 * u;
        const float w1 = 3.0f * u2 * t;
        const float w2 = 3.0f * u * t2;
        const float w3 = t2 * t;
        line.points[i] = {w0 * a.x + w1 * p1.x + w2 * p2.x + w3 * z.x,
                          w0 * a.y + w1 * p1.y + w2 * p2.y + w3 * z.y};
      }
      line.points[MAX_STRAND_SEGMENTS] = z;
    } else if (curve == KnotworkCurve::GOTHIC) {
      FacePoint2D cusp{
          0.5f * (a.x + n_a.x * pull + z.x + n_z.x * pull) - dy * bow,
          0.5f * (a.y + n_a.y * pull + z.y + n_z.y * pull) + dx * bow};
      if (skip != 0) {
        cusp.x *= 0.68f;
        cusp.y *= 0.68f;
      }
      const float mid_x = 0.5f * (a.x + z.x);
      const float mid_y = 0.5f * (a.y + z.y);
      const float out_sign = (mid_x * -dy + mid_y * dx) < 0.0f ? -1.0f : 1.0f;
      const float bulge = 0.16f * out_sign;
      const FacePoint2D m0{0.5f * (a.x + cusp.x) - dy * bulge,
                           0.5f * (a.y + cusp.y) + dx * bulge};
      const FacePoint2D m1{0.5f * (z.x + cusp.x) - dy * bulge,
                           0.5f * (z.y + cusp.y) + dx * bulge};
      line.points[0] = a;
      for (int i = 1; i <= 5; ++i) {
        const float t = static_cast<float>(i) * (1.0f / 6.0f);
        line.points[i] = quadratic_point(a, m0, cusp, t);
      }
      line.points[6] = cusp;
      for (int i = 1; i <= 5; ++i) {
        const float t = static_cast<float>(i) * (1.0f / 6.0f);
        line.points[6 + i] = quadratic_point(cusp, m1, z, t);
      }
      line.points[MAX_STRAND_SEGMENTS] = z;
    } else {
      FacePoint2D pc{
          0.5f * (a.x + n_a.x * pull + z.x + n_z.x * pull) - dy * bow,
          0.5f * (a.y + n_a.y * pull + z.y + n_z.y * pull) + dx * bow};
      if (curve == KnotworkCurve::CLOVER) {
        if (skip == 0) {
          const float clover_span =
              (bands == 1 || twisted) ? fmaxf(chord, 0.5f) : chord;
          pc.x = 0.5f * (a.x + z.x) + n_a.x * clover_span * 0.62f;
          pc.y = 0.5f * (a.y + z.y) + n_a.y * clover_span * 0.62f;
        } else {
          pc.x *= 0.18f;
          pc.y *= 0.18f;
        }
      }
      line.points[0] = a;
      for (int i = 1; i < MAX_STRAND_SEGMENTS; ++i) {
        const float t = static_cast<float>(i) *
                        (1.0f / static_cast<float>(MAX_STRAND_SEGMENTS));
        line.points[i] = quadratic_point(a, pc, z, t);
      }
      line.points[MAX_STRAND_SEGMENTS] = z;
    }
    if (faired_rotation()) {
      // Detect folds on the original path, before limiting its displacement.
      auto original = line;
      deform(original, polygon, b, false);
      original.mark_corners(true);
      if (original.corners)
        line = original;
      else
        deform(line, polygon, b, true);
    } else {
      if (deformed())
        deform(line, polygon, b, false);
      line.mark_corners(faired_interior());
    }
    line.compute_bounds();
    return line;
  }
};

/** @brief Nearest point on a planar ribbon centerline. */
struct PolylineHit {
  float squared;    ///< Squared distance from the query.
  FacePoint2D foot; ///< Nearest point in face coordinates.
  float t;          ///< Curve parameter in [0, 1].
};

/** @brief Planar distance to the tessellated centerline.
 * @param q Query point.
 * @param line Tessellated strand centerline.
 * @param inv_segments Reciprocal of the active segment count.
 * @return Nearest hit, favoring the first segment on ties. */
HS_HOT_INLINE inline PolylineHit nearest_on_polyline(FacePoint2D q,
                                                     const RibbonPolyline &line,
                                                     float inv_segments) {
  PolylineHit best{1.0e18f, q, 0.0f};
  for (int i = 0; i < line.segments; ++i) {
    const auto a = line.points[i];
    const auto b = line.points[i + 1];
    float h;
    const float squared = dist_segment_squared(q, a, b, h);
    if (squared < best.squared)
      best = {squared, lerp_point(a, b, h),
              (static_cast<float>(i) + h) * inv_segments};
  }
  return best;
}

/** @brief A clipped great-circle hit. An end cap is the next vertex. */
struct ArcHit {
  int segment;   ///< Index of the starting vertex.
  float radians; ///< Angular offset along the segment.

  /** @param i Segment index.
   * @param q Query direction.
   * @param arc Oriented segment frame.
   * @return Closest position along the minor arc. */
  HS_HOT_INLINE static ArcHit project(int i, const math::Vector &q,
                                      const math::SphericalArc &arc) {
    const float along = math::dot(q, arc.caps.start);
    const float end = math::dot(q, arc.caps.end);
    if (std::min(along, end) <= 0.0f)
      return {along <= end ? i : i + 1, 0.0f};
    return {i,
            math::spherical_arc_offset(q, arc.normal, arc.caps.start, along)};
  }
};

/** @brief Quantized signed half-turn tangents. Both ports and
 * protected corners use the one-sided chord directions. */
struct RibbonBends {
  static constexpr float SLOPE_SCALE = 254.0f; ///< Encoded units per tangent.
  /// Maximum bow per chord length and encoded slope unit.
  static constexpr float BOW_SCALE = 0.25f / SLOPE_SCALE;
  std::array<int8_t, MAX_STRAND_SEGMENTS - 1> slopes{}; ///< Interior slopes.

  /** @param i Vertex index.
   * @return Quantized slope, with implicit zeros at both ports. */
  HS_HOT_INLINE int8_t slope(int i) const {
    return i == 0 || i == MAX_STRAND_SEGMENTS ? 0 : slopes[i - 1];
  }

  /** @param i Span index.
   * @param chord Span chord length.
   * @return Maximum bow in spherical sine distance. */
  HS_HOT_INLINE float span_pad(int i, float chord) const {
    const float magnitude = static_cast<float>(
        std::max(std::abs(slope(i)), std::abs(slope(i + 1))));
    return chord * magnitude * BOW_SCALE;
  }

  /** @param line Final relaxed strand.
   * @param depth Face height in edge units.
   * @return Conservative maximum displacement in spherical sine distance. */
  HS_FLASH_MEMBER float prepare(const RibbonPolyline &line, float depth) {
    slopes.fill(0);
    const auto lift = [&](int i) HS_FLASH_INLINE {
      const auto p = line.points[i];
      return math::gnomonic_lift(p.x, p.y, depth);
    };
    auto a = lift(0), b = lift(1);
    auto incoming = math::make_spherical_arc(a, b).normal;
    float margin = 0.0f;
    for (int i = 1; i < line.segments; ++i) {
      const auto c = lift(i + 1);
      const auto outgoing = math::make_spherical_arc(b, c).normal;
      const float cosine = math::dot(incoming, outgoing);
      if (!(line.corners & (1u << i)) && cosine >= 0.6f) {
        const float sine = math::dot(math::cross(incoming, outgoing), b);
        const float slope = sine / (1.0f + cosine);
        slopes[i - 1] = static_cast<int8_t>(lroundf(SLOPE_SCALE * slope));
        // ta*tb/(ta+tb) <= (ta+tb)/4 <= chord length / 4.
        const float chord = fmaxf((b - a).length(), (c - b).length());
        margin =
            fmaxf(margin,
                  chord * fabsf(static_cast<float>(slopes[i - 1])) * BOW_SCALE);
      }
      incoming = outgoing;
      a = b;
      b = c;
    }
    return margin;
  }

  /** @brief Evaluate a projected cubic in the great-circle frame.
   * Its center is normalize(lerp(a,b,t) - cross(a,b)*t*(1-t)*lerp(m0,m1,t)).
   * The cap projections recover t directly. The normal residual estimates
   * sine distance without a closest-point search. Beyond either cap the
   * adjacent span owns the bend.
   * @param i Span index.
   * @param dn Signed distance to the reference plane.
   * @param ta Start cap projection.
   * @param tb End cap projection.
   * @param t Receives the chord coordinate, clamped to the caps.
   * @return Squared distance estimate. */
  HS_HOT_INLINE float distance_sq(int i, float dn, float ta, float tb,
                                  float &t) const {
    if (ta <= 0.0f || tb <= 0.0f) {
      const float cap = fminf(ta, tb);
      t = ta <= tb ? 0.0f : 1.0f;
      return dn * dn + cap * cap;
    }
    t = ta / (ta + tb);
    // The port spans ease in with zero curvature so neighboring faces
    // with different motifs meet along their shared tangent.
    const float u = 1.0f - t;
    const float m = i == 0 ? t * t * slopes.front()
                    : i == MAX_STRAND_SEGMENTS - 1
                        ? u * u * slopes.back()
                        : u * slopes[i - 1] + t * slopes[i];
    const float d = dn + t * tb * (m * (1.0f / SLOPE_SCALE));
    return d * d;
  }

  /** @param q Unit query in face-local coordinates.
   * @param arc Span frame.
   * @param i Span index.
   * @param t Clamped chord coordinate.
   * @return Squared distance to this span. */
  HS_HOT_INLINE float project(const math::Vector &q,
                              const math::SphericalArc &arc, int i,
                              float &t) const {
    const float ta = math::dot(q, arc.caps.start);
    const float tb = math::dot(q, arc.caps.end);
    return distance_sq(i, math::dot(q, arc.normal), ta, tb, t);
  }
};

/** @brief Spherical sine distance and curve parameter to a tessellated polyline.
 * @param q Unit query direction in face-local coordinates.
 * @param line Tessellated strand centerline in 2D face coordinates.
 * @param h_over_edge Face plane height divided by edge length.
 * @param hit Optional spherical position for strand shading.
 * @param bends Optional projected cubic slopes.
 * @param first First segment of the search interval.
 * @param end Exclusive end segment, or zero for the rest of the strand.
 * @param arcs Optional cached spherical arcs indexed by segment.
 * @return Minimum sine-of-angle distance and curve parameter in [0, 1]. */
HS_HOT_INLINE inline SegDist
dist_polyline_sphere(const math::Vector &q, const RibbonPolyline &line,
                     float h_over_edge, ArcHit *hit = nullptr,
                     const RibbonBends *bends = nullptr, int first = 0,
                     int end = 0, const math::SphericalArc *arcs = nullptr) {
  float best_squared = 1.0e18f;
  float best_seg = 0.0f;
  int best_index = 0;
  math::SphericalArc best_arc{};
  math::Vector prev{};
  if (!arcs)
    prev = math::gnomonic_lift(line.points[first].x, line.points[first].y,
                               h_over_edge);
  const int limit = end ? end : line.segments;
  for (int i = first; i < limit; ++i) {
    math::SphericalArc arc;
    if (arcs) {
      arc = arcs[i];
    } else {
      const math::Vector next = math::gnomonic_lift(
          line.points[i + 1].x, line.points[i + 1].y, h_over_edge);
      arc = math::make_spherical_arc(prev, next);
      prev = next;
    }
    float h = 0.0f;
    const float squared = bends ? bends->project(q, arc, i, h)
                                : math::spherical_arc_sin_dist_sq(q, arc, h);
    if (squared < best_squared) {
      best_squared = squared;
      best_seg = static_cast<float>(i) + h;
      best_index = i;
      best_arc = arc;
    }
  }
  if (hit)
    *hit = ArcHit::project(best_index, q, best_arc);
  return {sqrtf(best_squared), best_seg / static_cast<float>(line.segments)};
}

/** @brief Closed polyline segment intersection with vertex tolerance.
 * @param a First segment start.
 * @param b First segment end.
 * @param c Second segment start.
 * @param d Second segment end.
 * @return Parameter on the first segment in [0, 1], or -1 for no crossing. */
HS_FLASH_MEMBER inline float crossing_parameter(FacePoint2D a, FacePoint2D b,
                                                FacePoint2D c, FacePoint2D d) {
  const double u_x = static_cast<double>(b.x) - a.x;
  const double u_y = static_cast<double>(b.y) - a.y;
  const double v_x = static_cast<double>(d.x) - c.x;
  const double v_y = static_cast<double>(d.y) - c.y;
  const double w_x = static_cast<double>(c.x) - a.x;
  const double w_y = static_cast<double>(c.y) - a.y;
  const double det = u_x * v_y - u_y * v_x;
  const double limit = fabs(det);
  if (limit <= 1.0e-12)
    return -1.0f;
  const double sign = det < 0.0 ? -1.0 : 1.0;
  const double t = (w_x * v_y - w_y * v_x) * sign;
  const double s = (w_x * u_y - w_y * u_x) * sign;
  const double eps = 1.0e-6 * limit;
  if (t >= -eps && t <= limit + eps && s >= -eps && s <= limit + eps)
    return hs::clamp(static_cast<float>(t / limit), 0.0f, 1.0f);
  return -1.0f;
}

/** @brief Cumulative spherical arc length along a canonical ribbon. */
struct SegmentLengths {
  std::array<float, knotwork_detail::MAX_STRAND_SEGMENTS + 1>
      prefix{};         ///< Ribbon fractions at segment boundaries.
  float inv_length = 0; ///< Reciprocal of the canonical ribbon length.
  float arc_scale = 0;  ///< Squared ribbon length over six.

  /** @brief Position along the spherical centerline at a chord coordinate.
   * @param t Curve parameter in [0, 1], uniform per segment.
   * @param segments Ribbon segment count.
   * @return Fraction of the ribbon length. */
  HS_HOT_INLINE float at(float t, int segments) const {
    const float u = t * static_cast<float>(segments);
    const int i = std::min(static_cast<int>(u), segments - 1);
    const float h = u - static_cast<float>(i);
    const float span = prefix[i + 1] - prefix[i];
    // Third-order expansion of the arc angle in the chord coordinate.
    const float ease = h * (1.0f - h) * (1.0f - 2.0f * h);
    return prefix[i] + span * (h - arc_scale * span * span * ease);
  }

  /** @param a Face-plane start.
   * @param b Face-plane end.
   * @param depth Face height in edge units.
   * @return Angle subtended at the sphere center. */
  static HS_HOT_INLINE float arc(knotwork_detail::FacePoint2D a,
                                 knotwork_detail::FacePoint2D b, float depth) {
    const float dx = b.x - a.x, dy = b.y - a.y;
    const float cross = a.x * dy - a.y * dx;
    const float h2 = depth * depth;
    return atan2f(sqrtf(h2 * (dx * dx + dy * dy) + cross * cross),
                  h2 + a.x * b.x + a.y * b.y);
  }
};

/** @brief Closed radial centerline in a gnomonic tangent frame. */
struct Ornament {
  float radius = 0;    ///< Mean planar radius.
  float depth = 1;     ///< Tangent plane height.
  int lobes = 0;       ///< Zero for a circle.
  float amplitude = 0; ///< Lobe displacement.
  int steps = 0;       ///< Segments per lobe.

  /** @param i Index of the vertex within one lobe.
   * @return Planar coordinates. */
  HS_HOT_INLINE FacePoint2D point(int i) const {
    const float phase = math::TWO_PI_F * static_cast<float>(i) / steps;
    const float r = radius + amplitude * cosf(phase);
    const float angle = phase / lobes;
    return {r * cosf(angle), r * sinf(angle)};
  }

  using HalfLobe = std::array<
      float, 5>; ///< Spherical prefix lengths up to the lobe's reflection axis.

  /** @param prefix Segment starts on half of one lobe.
   * @return Length in source radians. */
  HS_FLASH_MEMBER float measure(HalfLobe &prefix) const {
    if (lobes == 0)
      return math::TWO_PI_F * radius / sqrtf(depth * depth + radius * radius);
    auto a = point(0);
    for (int i = 1; i <= steps / 2; ++i) {
      const auto b = point(i);
      prefix[i] = prefix[i - 1] + SegmentLengths::arc(a, b, depth);
      a = b;
    }
    return 2.0f * prefix[steps / 2] * lobes;
  }

  /** @brief Closest point on a closed ornament. */
  struct Hit {
    float dist;  ///< Sine of spherical centerline distance.
    float t;     ///< Angular position about the origin.
    float arc;   ///< Normalized arc when metrics are bound.
    bool inside; ///< Query lies in the closed contour.
  };

  /** @param q Query in the tangent frame.
   * @param prefix Optional segment starts in radians.
   * @return Nearest centerline position and containment. */
  HS_HOT_FLASH_MEMBER Hit nearest(FacePoint2D q,
                                  const HalfLobe *prefix = nullptr) const {
    const float angle = atan2f(q.y, q.x);
    if (lobes == 0) {
      const float t = 0.5f + angle * (0.5f / math::PI_F);
      const float r = sqrtf(q.x * q.x + q.y * q.y);
      const float dr =
          (r - radius) * depth /
          sqrtf((depth * depth + r * r) * (depth * depth + radius * radius));
      return {fabsf(dr), t, t, dr < 0};
    }
    const float sector =
        roundf(angle * (static_cast<float>(lobes) / math::TWO_PI_F));
    const float offset = math::TWO_PI_F * sector / lobes;
    FacePoint2D local = unrotate_edge(q, {cosf(offset), sinf(offset)});
    const float side = local.y;
    local.y = fabsf(side);
    const auto ray = math::gnomonic_lift(local.x, local.y, depth);
    float best = 1e18f;
    int segment = 0;
    FacePoint2D foot{};
    bool inside = false;
    auto a = point(0);
    for (int i = 1; i <= steps / 2; ++i) {
      const auto b = point(i);
      float fraction;
      const auto start = math::gnomonic_lift(a.x, a.y, depth);
      const auto end = math::gnomonic_lift(b.x, b.y, depth);
      const float d2 = math::spherical_arc_sin_dist_sq(
          ray, math::make_spherical_arc(start, end), fraction);
      if (d2 < best) {
        fraction =
            fraction * end.z / ((1 - fraction) * start.z + fraction * end.z);
        best = d2;
        segment = i - 1;
        foot = lerp_point(a, b, fraction);
      }
      if (a.x * local.y >= a.y * local.x &&
          (i == steps / 2 || b.x * local.y <= b.y * local.x))
        inside = (b.x - a.x) * (local.y - a.y) > (b.y - a.y) * (local.x - a.x);
      a = b;
    }
    float arc = 0;
    if (prefix) {
      const float distance =
          (*prefix)[segment] + SegmentLengths::arc(point(segment), foot, depth);
      arc = 0.5f + (sector +
                    copysignf(distance / (2.0f * (*prefix)[steps / 2]), side)) /
                       lobes;
      arc -= floorf(arc);
    }
    const float t = 0.5f + (offset + copysignf(atan2f(foot.y, foot.x), side)) /
                               math::TWO_PI_F;
    return {sqrtf(best), t - floorf(t), arc, inside};
  }

  /** @brief Visits transverse intersections on one segment.
   * @tparam Visit Intersection callback.
   * @param a Start of segment.
   * @param b End of segment.
   * @param visit Receives segment fraction.
   * @return Whether contacts are transverse and clear of endpoints. */
  template <class Visit>
  HS_FLASH_MEMBER bool intersect(FacePoint2D a, FacePoint2D b,
                                 Visit visit) const {
    bool valid = true;
    if (lobes != 0) {
      for (int l = 0; l < lobes; ++l) {
        const float angle = math::TWO_PI_F * l / lobes;
        const FacePoint2D rot{cosf(angle), sinf(angle)};
        auto u = rotate_edge(point(0), rot);
        for (int i = 1; i <= steps; ++i) {
          auto v = rotate_edge(point(i), rot);
          const float t = crossing_parameter(a, b, u, v);
          if (t >= 0) {
            const float other = crossing_parameter(u, v, a, b);
            if (t < 1e-5f || t > 1 - 1e-5f || other < 1e-5f ||
                other > 1 - 1e-5f)
              valid = false;
            visit(t);
          }
          u = v;
        }
      }
      return valid;
    }
    const double dx = static_cast<double>(b.x) - a.x,
                 dy = static_cast<double>(b.y) - a.y;
    const double qa = dx * dx + dy * dy;
    const double qb = a.x * dx + a.y * dy;
    const double qc = static_cast<double>(a.x) * a.x +
                      static_cast<double>(a.y) * a.y -
                      static_cast<double>(radius) * radius;
    const double disc = qb * qb - qa * qc;
    if (qa <= 1e-12)
      return fabs(qc) > 1e-10;
    if (fabs(disc) < 1e-10 * qa && -qb >= 0 && -qb <= qa)
      valid = false;
    if (disc <= 0)
      return valid;
    const double root = sqrt(disc);
    for (double t : {(-qb - root) / qa, (-qb + root) / qa})
      if (t >= -1e-6 && t <= 1.0 + 1e-6) {
        if (t < 1e-5 || t > 1.0 - 1e-5)
          valid = false;
        visit(hs::clamp(static_cast<float>(t), 0.0f, 1.0f));
      }
    return valid;
  }
};

/** @brief Stable insertion sort for crossing records.
 * @tparam T Record type.
 * @tparam Less Strict ordering predicate.
 * @param items Records to sort in place.
 * @param count Number of records.
 * @param less Returns true if the first record precedes the second. */
template <class T, class Less>
inline HS_FLASH_INLINE void insertion_sort(T *items, size_t count, Less less) {
  for (size_t i = 1; i < count; ++i) {
    const T key = items[i];
    size_t j = i;
    while (j > 0 && less(key, items[j - 1])) {
      items[j] = items[j - 1];
      --j;
    }
    items[j] = key;
  }
}

inline constexpr int Z_LUT_SAMPLES =
    64; ///< Height samples per canonical ribbon.
inline constexpr int RING_Z_SAMPLES =
    16; ///< Ring height samples per polygon sector.

/** @brief 3D warped centerlines and elevation LUTs for one polygon weave. */
struct FaceWeave {
  using Lines =
      std::array<RibbonPolyline, MAX_STRANDS>; ///< Polygon centerlines.

  RibbonShape shape{};       ///< Centerline construction.
  float relax_radius = 0.0f; ///< Line half-width used for physical warp.
  float center_scale = 1.0f; ///< Center scale in edge units.
  std::array<RibbonPolyline, MAX_BANDS>
      canonical{}; ///< Warped centerlines for edge zero.
  std::array<RibbonBends, MAX_BANDS> bends{}; ///< Projected cubic slopes.
  uint16_t bend_extent = 0; ///< Sine displacement rounded outward in Q16.
  static constexpr int MAX_LEGS = 8; ///< Largest number of legs per ribbon.
  /// Vertices starting a new leg, where the inside of a turn joins two heights.
  std::array<uint16_t, MAX_BANDS> legs{};

  /** @param band Canonical band.
   * @return Vertices where a flowing ribbon folds back over itself. */
  uint16_t folds(int band) const {
    return shape.faired_interior() ? canonical[band].corners : 0;
  }

  /** @return Conservative extra reach for the strand search. */
  HS_HOT_INLINE float bend_margin() const {
    return static_cast<float>(bend_extent) * (1.0f / 65536.0f);
  }
  std::array<std::array<int8_t, Z_LUT_SAMPLES>, MAX_BANDS>
      z_lut{}; ///< Quantized ribbon height in [-127, 127].
  std::array<std::array<int8_t, RING_Z_SAMPLES>, 2>
      ring_z_lut{}; ///< Quantized center ring height per sector in [-127, 127].
  std::array<uint32_t, MAX_BANDS>
      crosses{}; ///< Bitmask of relative crossing strands and RING_OTHER.

  /** @return Number of independent center loops. */
  HS_HOT_INLINE int center_count() const {
    if (center_scale == 0.0f)
      return 0;
    return shape.ornament() == KnotworkCenter::CONCENTRIC
               ? 2
               : shape.ornament() != KnotworkCenter::NONE;
  }

  /** @param index Center curve ordinal.
   * @return Centerline in local face coordinates. */
  HS_HOT_INLINE Ornament center_curve(int index) const {
    const float r = center_scale;
    switch (shape.ornament()) {
    case KnotworkCenter::STAR:
      return {0.585f * r, shape.depth, shape.sides, 0.215f * r, 2};
    case KnotworkCenter::FLOWER:
      return {0.55f * r, shape.depth, shape.sides, 0.165f * r, 8};
    case KnotworkCenter::CONCENTRIC:
      return {(index == 0 ? 0.32f : 0.73f) * r, shape.depth};
    default:
      return {0.55f * r, shape.depth};
    }
  }

  /** @brief Clears active strands, heights and crossing masks, leaving
   * `bends` and `center_scale` for the builder. */
  HS_FLASH_MEMBER void reset() {
    shape = {};
    relax_radius = 0.0f;
    bend_extent = 0;
    legs.fill(0);
    for (auto &line : canonical)
      line.clear();
    for (auto &row : z_lut)
      row.fill(0);
    ring_z_lut = {};
    crosses.fill(0);
  }

  /** @param band Starting band on edge zero.
   * @param t Position along the ribbon in [0, 1].
   * @return Smooth 3D height in [-1, 1] at @p t. */
  HS_HOT_INLINE float sample_z(int band, float t) const {
    const float u =
        hs::clamp(t, 0.0f, 1.0f) * static_cast<float>(Z_LUT_SAMPLES - 1);
    const int i = static_cast<int>(u);
    const int i1 = i < (Z_LUT_SAMPLES - 1) ? i + 1 : i;
    const float f = u - static_cast<float>(i);
    const float z0 = static_cast<float>(z_lut[band][i]);
    const float z1 = static_cast<float>(z_lut[band][i1]);
    return (z0 + (z1 - z0) * f) * (1.0f / 127.0f);
  }

  /** @param q Point in polygon face coordinates.
   * @param sides Number of polygon sides.
   * @return Angular fraction within one center-ring sector. */
  HS_HOT_INLINE static float ring_sector_fraction(FacePoint2D q, int sides) {
    float ang = atan2f(q.y, q.x);
    if (ang < 0.0f)
      ang += math::TWO_PI_F;
    const float frac =
        ang * (static_cast<float>(sides) * (1.0f / math::TWO_PI_F));
    return frac - floorf(frac);
  }

  /** @param q Point in polygon face coordinates.
   * @param index Center curve.
   * @return Smooth 3D height of the center ring in [-1, 1]. */
  HS_HOT_INLINE float sample_ring_z(FacePoint2D q, int index = 0) const {
    return sample_center_z(ring_sector_fraction(q, shape.sides), index);
  }

  /** @param u Angular position within the sector.
   * @param index Center curve.
   * @return Interpolated center elevation. */
  HS_HOT_INLINE float sample_center_z(float u, int index) const {
    const float pos = u * static_cast<float>(RING_Z_SAMPLES);
    const int i0 = static_cast<int>(pos) & (RING_Z_SAMPLES - 1);
    const int i1 = (i0 + 1) & (RING_Z_SAMPLES - 1);
    const float f = pos - floorf(pos);
    const float z0 = static_cast<float>(ring_z_lut[index][i0]);
    const float z1 = static_cast<float>(ring_z_lut[index][i1]);
    return (z0 + (z1 - z0) * f) * (1.0f / 127.0f);
  }

  /** @brief Splits a ribbon at the turns that change its order over a crossing.
   * @details Inside a turn, points on the bisector are equally far from both
   * sides, which can lie at different heights.
   * @param band Canonical band.
   * @param lines Final centerlines of the face.
   * @return Vertices starting a new leg. */
  HS_FLASH_MEMBER uint16_t split_legs(int band, const Lines &lines) const {
    if (shape.faired_interior())
      return folds(band);
    constexpr float MIN_STEP = 0.25f; // of the crossing shadow strength
    constexpr int PROBES = 4;
    const auto &line = canonical[band];
    const float scale = 1.0f / static_cast<float>(line.segments);
    const float reach = relax_radius;
    const int total = shape.sides * shape.bands;
    float step[MAX_STRAND_SEGMENTS]{};
    unsigned split = 0;
    for (int i = 1; i < line.segments; ++i) {
      const auto p = line.points[i];
      const auto toward = [&](int side, float &length) HS_FLASH_INLINE {
        const auto q = line.points[i + side];
        const float x = q.x - p.x, y = q.y - p.y;
        length = fmaxf(sqrtf(x * x + y * y), 1.0e-6f);
        return FacePoint2D{x / length, y / length};
      };
      float in, out;
      const auto a = toward(-1, in), b = toward(1, out);
      const float cosine = a.x * b.x + a.y * b.y;
      if (cosine < -0.9999f)
        continue;
      // Distance from both sides per unit distance of their feet.
      const float rise = sqrtf(fmaxf(0.0f, 1.0f - cosine) / (1.0f + cosine));
      const float foot =
          fminf(reach / fmaxf(rise, 1.0e-3f), 2.0f * fminf(in, out));
      for (int k = 1; k <= PROBES; ++k) {
        const float along = foot * static_cast<float>(k) / PROBES;
        const float stretch = along / (1.0f + cosine);
        const FacePoint2D q{p.x + stretch * (a.x + b.x),
                            p.y + stretch * (a.y + b.y)};
        const float z0 =
            sample_z(band, (static_cast<float>(i) - along / in) * scale);
        const float z1 =
            sample_z(band, (static_cast<float>(i) + along / out) * scale);
        const auto cross = [&](float z) HS_FLASH_INLINE {
          step[i] = fmaxf(step[i], fabsf(ribbon::crossing_order(z0 - z) -
                                         ribbon::crossing_order(z1 - z)));
        };
        for (int other = 0; other < total; ++other) {
          if (other == band || lines[other].outside(q, reach))
            continue;
          const auto hit = nearest_on_polyline(q, lines[other], scale);
          if (hit.squared < reach * reach)
            cross(sample_z(other % shape.bands, hit.t));
        }
        for (int c = 0; c < center_count(); ++c)
          if (center_curve(c).nearest(q).dist * shape.depth < reach)
            cross(sample_ring_z(q, c));
      }
      if (step[i] > MIN_STEP)
        split |= 1u << i;
    }
    while (std::popcount(split) >= MAX_LEGS) {
      int least = std::countr_zero(split);
      for (int i = least + 1; i < line.segments; ++i)
        if ((split & (1u << i)) && step[i] < step[least])
          least = i;
      split &= ~(1u << least);
    }
    return static_cast<uint16_t>(split);
  }

  /** @param polygon Polygon geometry.
   * @param lines Output buffer populated with tessellated centerlines in strand
   * order. */
  HS_FLASH_MEMBER void fill_centerlines(const PolygonGeometry &polygon,
                                        Lines &lines) const {
    for (auto &line : lines)
      line.clear();
    for (int b = 0; b < shape.bands; ++b) {
      const auto &src = canonical[b];
      for (int s = 0; s < shape.sides; ++s) {
        const auto rot = polygon.rotations[s];
        auto &line = lines[s * shape.bands + b];
        line.segments = src.segments;
        line.corners = src.corners;
        for (int i = 0; i <= src.segments; ++i)
          line.points[i] = rotate_edge(src.points[i], rot);
        line.compute_bounds();
      }
    }
  }

  /** @param lines Tessellated centerlines.
   * @param band Starting band of a ribbon on edge zero.
   * @param visit Receives the crossings in strand order.
   * @return Whether the ornament intersections are transverse. */
  template <typename Visit>
  HS_FLASH_MEMBER bool visit_crossings(const Lines &lines, int band,
                                       Visit visit) const {
    struct Hit {
      float t;
      float x;
      float y;
      int other;
    };
    ScratchScope keep_a(scratch_arena_a);
    constexpr size_t MAX_HITS =
        static_cast<size_t>(MAX_STRANDS) * MAX_STRAND_SEGMENTS * 2 + 24;
    Hit *hits = scratch_arena_a.allocate_n<Hit>(MAX_HITS);
    size_t count = 0;
    const auto &a = lines[band];
    const float inv_segs = 1.0f / static_cast<float>(a.segments);
    bool valid = true;
    const auto push_hit = [&](float ta, FacePoint2D p,
                              int other) HS_FLASH_INLINE {
      if (ta <= 1.0e-5f || ta >= 1.0f - 1.0e-5f)
        return;
      // no death case: supported strand layouts fit the crossing table.
      HS_CHECK(count < MAX_HITS, "sphere knotwork: crossing overflow");
      hits[count++] = {ta, p.x, p.y, other};
    };
    for (int m = 0; m < a.segments; ++m) {
      const auto a0 = a.points[m];
      const auto a1 = a.points[m + 1];
      const float x_min = std::min(a0.x, a1.x) - 1.0e-5f;
      const float x_max = std::max(a0.x, a1.x) + 1.0e-5f;
      const float y_min = std::min(a0.y, a1.y) - 1.0e-5f;
      const float y_max = std::max(a0.y, a1.y) + 1.0e-5f;
      for (int other = 0; other < shape.sides * shape.bands; ++other) {
        if (other == band || shape.nested_returns(band, other))
          continue;
        const auto &b = lines[other];
        for (int n = 0; n < b.segments; ++n) {
          const auto b0 = b.points[n];
          const auto b1 = b.points[n + 1];
          if ((b0.x < x_min && b1.x < x_min) ||
              (b0.x > x_max && b1.x > x_max) ||
              (b0.y < y_min && b1.y < y_min) || (b0.y > y_max && b1.y > y_max))
            continue;
          const float local_t = crossing_parameter(a0, a1, b0, b1);
          if (local_t >= 0.0f) {
            push_hit((static_cast<float>(m) + local_t) * inv_segs,
                     lerp_point(a0, a1, local_t), other);
          }
        }
      }
      for (int c = 0; c < center_count(); ++c)
        valid &= center_curve(c).intersect(a0, a1, [&](float t) {
          push_hit((static_cast<float>(m) + t) * inv_segs,
                   lerp_point(a0, a1, t), RING_OTHER + c);
        });
    }

    // Deduplicate vertex intersections across adjacent segments per other.
    insertion_sort(hits, count, [](const Hit &a, const Hit &b) HS_FLASH_INLINE {
      return a.other < b.other || (a.other == b.other && a.t < b.t);
    });
    size_t unique = 0;
    for (size_t i = 0; i < count; ++i) {
      if (unique > 0 && hits[i].other == hits[unique - 1].other &&
          fabsf(hits[i].t - hits[unique - 1].t) < 1.0e-4f)
        continue;
      hits[unique++] = hits[i];
    }

    insertion_sort(hits, unique,
                   [](const Hit &a, const Hit &b) HS_FLASH_INLINE {
                     return a.t < b.t || (a.t == b.t && a.other < b.other);
                   });

    // Adjacent boundary ports enter opposite checkerboard regions.
    bool over = (band & 1) == 0;
    for (size_t k = 0; k < unique; ++k) {
      if (k &&
          (hits[k].other >= RING_OTHER || hits[k - 1].other >= RING_OTHER) &&
          hits[k].t - hits[k - 1].t < 1e-5f)
        valid = false;
      visit(hits[k].t, hits[k].x, hits[k].y, hits[k].other, over);
      over = !over;
    }
    return valid;
  }

  /** @param lines Rotated centerlines for all polygon edges and bands.
   * @return Whether all center visits are resolved and alternate. */
  HS_FLASH_MEMBER bool bake_z_from_lines(const Lines &lines) {
    struct KnotZ {
      float t;
      float z;
    };
    struct RingHit {
      float u;
      float t;
      int8_t z;
      uint8_t band;
    };
    crosses.fill(0);
    for (auto &row : z_lut)
      row.fill(0);
    ring_z_lut = {};

    bool valid = true;
    const bool has_ring = center_count() > 0;
    ScratchScope keep_b(scratch_arena_b);
    constexpr size_t MAX_KNOTS =
        static_cast<size_t>(MAX_STRANDS) * MAX_STRAND_SEGMENTS * 2 + 28;
    KnotZ *knots = scratch_arena_b.allocate_n<KnotZ>(MAX_KNOTS);
    RingHit *ring_hits =
        has_ring ? scratch_arena_b.allocate_n<RingHit>(MAX_KNOTS) : nullptr;
    size_t counts[2]{};
    const size_t capacity = has_ring ? MAX_KNOTS / center_count() : 0;
    const int sides = shape.sides;

    for (int band = 0; band < shape.bands; ++band) {
      size_t kcount = 0;
      knots[kcount++] = {0.0f, 0.0f};
      const auto add_knot = [&](float t, float cx, float cy, int other,
                                bool over) HS_FLASH_INLINE {
        crosses[band] |= (uint32_t{1} << other);
        const float tz = over ? 1.0f : -1.0f;
        // no death case: two endpoints and all strand hits fit.
        HS_CHECK(kcount + 1 < MAX_KNOTS, "sphere knotwork: knot overflow");
        knots[kcount++] = {t, tz};
        if (has_ring && other >= RING_OTHER) {
          const float u = ring_sector_fraction({cx, cy}, sides);
          const int c = other - RING_OTHER;
          // no death case: supported ring layouts fit each crossing partition.
          HS_CHECK(counts[c] < capacity, "sphere knotwork: ring hit overflow");
          ring_hits[c * capacity + counts[c]++] = {
              u, t, static_cast<int8_t>(-tz), static_cast<uint8_t>(band)};
        }
      };
      valid &= visit_crossings(lines, band, add_knot);
      knots[kcount++] = {1.0f, 0.0f};

      size_t seg = 0;
      for (int idx = 0; idx < Z_LUT_SAMPLES; ++idx) {
        const float t =
            static_cast<float>(idx) / static_cast<float>(Z_LUT_SAMPLES - 1);
        while (seg + 2 < kcount && t >= knots[seg + 1].t)
          ++seg;
        const float t0 = knots[seg].t;
        const float t1 = knots[seg + 1].t;
        const float span = t1 - t0;
        const float h =
            span > 1.0e-6f ? math::cubic_kernel((t - t0) / span) : 0.0f;
        const float z = knots[seg].z + (knots[seg + 1].z - knots[seg].z) * h;
        z_lut[band][idx] =
            static_cast<int8_t>(lroundf(hs::clamp(z, -1.0f, 1.0f) * 127.0f));
      }
    }

    for (int c = 0; c < center_count(); ++c) {
      size_t ring_count = counts[c];
      if (ring_count == 0)
        continue;
      if (c > 0)
        ring_hits += capacity;
      insertion_sort(ring_hits, ring_count,
                     [](const RingHit &a, const RingHit &b)
                         HS_FLASH_INLINE { return a.u < b.u; });
      for (size_t i = 0; i < ring_count; ++i) {
        const auto &a = ring_hits[i], &b = ring_hits[(i + 1) % ring_count];
        const float gap = b.u - a.u + (i + 1 == ring_count ? 1.0f : 0.0f);
        if (a.z == b.z || gap < 1e-4f)
          valid = false;
      }
      size_t unique_ring = 0;
      for (size_t i = 0; i < ring_count; ++i) {
        if (unique_ring > 0 &&
            fabsf(ring_hits[i].u - ring_hits[unique_ring - 1].u) < 1.0e-4f)
          continue;
        ring_hits[unique_ring++] = ring_hits[i];
      }
      for (int idx = 0; idx < RING_Z_SAMPLES; ++idx) {
        const float u =
            static_cast<float>(idx) / static_cast<float>(RING_Z_SAMPLES);
        float z = ring_hits[0].z;
        if (unique_ring >= 2) {
          float u0 = 0.0f;
          float z0 = 0.0f;
          float u1 = 0.0f;
          float z1 = 0.0f;
          if (u < ring_hits[0].u) {
            u0 = ring_hits[unique_ring - 1].u - 1.0f;
            z0 = ring_hits[unique_ring - 1].z;
            u1 = ring_hits[0].u;
            z1 = ring_hits[0].z;
          } else {
            size_t lo = 0;
            while (lo + 1 < unique_ring && ring_hits[lo + 1].u <= u)
              ++lo;
            u0 = ring_hits[lo].u;
            z0 = ring_hits[lo].z;
            if (lo + 1 < unique_ring) {
              u1 = ring_hits[lo + 1].u;
              z1 = ring_hits[lo + 1].z;
            } else {
              u1 = ring_hits[0].u + 1.0f;
              z1 = ring_hits[0].z;
            }
          }
          const float span = u1 - u0;
          const float h =
              span > 1.0e-6f ? math::cubic_kernel((u - u0) / span) : 0.0f;
          z = z0 + (z1 - z0) * h;
        }
        ring_z_lut[c][idx] =
            static_cast<int8_t>(lroundf(hs::clamp(z, -1.0f, 1.0f) * 127.0f));
      }
      for (size_t i = 0; i < unique_ring; ++i) {
        const auto &hit = ring_hits[i];
        const float dz = sample_center_z(hit.u, c) - sample_z(hit.band, hit.t);
        if (dz * hit.z < 1e-3f)
          valid = false;
      }
    }
    return valid;
  }

  /// Horizontal and vertical right-hand sides for strand fairing.
  using SplineCoordinates =
      std::array<std::array<float, MAX_STRAND_SEGMENTS>, 2>;

  /** @brief Solves an SPD pentadiagonal system in place via banded LDL^T.
   * @param count System dimension (at most MAX_STRAND_SEGMENTS).
   * @param d0 Main diagonal overwritten with the diagonal factor.
   * @param d1 First superdiagonal overwritten with the first LDL subdiagonal.
   * @param d2 Second superdiagonal overwritten with the second LDL subdiagonal.
   * @param coords Right-hand sides overwritten with the solutions. */
  static HS_FLASH_MEMBER void solve_pentadiagonal(int count, float *d0,
                                                  float *d1, float *d2,
                                                  SplineCoordinates &coords) {
    for (int i = 0; i < count; ++i) {
      float v = d0[i];
      if (i >= 1)
        v -= d1[i - 1] * d1[i - 1] * d0[i - 1];
      if (i >= 2)
        v -= d2[i - 2] * d2[i - 2] * d0[i - 2];
      d0[i] = v;
      if (i + 1 < count) {
        float u = d1[i];
        if (i >= 1)
          u -= d1[i - 1] * d2[i - 1] * d0[i - 1];
        d1[i] = u / d0[i];
      }
      if (i + 2 < count)
        d2[i] = d2[i] / d0[i];
      for (auto &rhs : coords) {
        if (i >= 1)
          rhs[i] -= d1[i - 1] * rhs[i - 1];
        if (i >= 2)
          rhs[i] -= d2[i - 2] * rhs[i - 2];
      }
    }
    for (int i = count - 1; i >= 0; --i) {
      for (auto &rhs : coords) {
        rhs[i] /= d0[i];
        if (i + 1 < count)
          rhs[i] -= d1[i] * rhs[i + 1];
        if (i + 2 < count)
          rhs[i] -= d2[i] * rhs[i + 2];
      }
    }
  }

  /** @brief Fairs interior vertices toward a minimum-bending cubic spline.
   * @param line Polyline whose endpoints and adjacent port chords are fixed.
   * @param guide Target vertex positions preserving the macro curve shape.
   * @param lam_port Curvature weight at the port-adjacent vertices.
   * @param lam_int Curvature weight across interior vertices.
   * @param reach Movable vertices per end. CUSP_REACH includes the
   *              cusp-approach stencil. */
  static HS_FLASH_MEMBER void fair_interior_spline(RibbonPolyline &line,
                                                   const RibbonPolyline &guide,
                                                   float lam_port,
                                                   float lam_int, int reach) {
    const int nseg = line.segments;
    const int count = nseg - 3;
    std::array<float, MAX_STRAND_SEGMENTS> d0{};
    std::array<float, MAX_STRAND_SEGMENTS> d1{};
    std::array<float, MAX_STRAND_SEGMENTS> d2{};
    SplineCoordinates coords{};
    auto &[rx, ry] = coords;
    for (int k = 0; k < count; ++k) {
      d0[k] = 1.0f;
      rx[k] = guide.points[k + 2].x;
      ry[k] = guide.points[k + 2].y;
    }
    const auto corners = line.corners;
    const auto fixed = [=](int k) HS_FLASH_INLINE {
      return k < 0 || k >= count || (corners & (1u << (k + 2))) ||
             (k >= reach - 1 && k <= count - reach);
    };
    constexpr float STENCIL[3] = {1.0f, -2.0f, 1.0f};
    for (int j = 1; j < nseg; ++j) {
      const int dist_end = std::min(j, nseg - j);
      // Pin the tip and omit the only stencil coupling its two tangents.
      if (corners & (1u << j))
        continue;
      // Include the approach to a cusp, stopping short of the cusp itself.
      if (dist_end > reach && reach != CUSP_REACH)
        continue;
      const float lam = dist_end > reach ? 1.0f
                        : dist_end == 1  ? lam_port
                        : dist_end == 2  ? 0.5f * (lam_port + lam_int)
                                         : lam_int;
      for (int a = 0; a < 3; ++a) {
        const int ka = (j - 1 + a) - 2;
        if (fixed(ka))
          continue;
        for (int b = 0; b < 3; ++b) {
          const int kb = (j - 1 + b) - 2;
          const float coeff = lam * STENCIL[a] * STENCIL[b];
          if (fixed(kb)) {
            rx[ka] -= coeff * line.points[j - 1 + b].x;
            ry[ka] -= coeff * line.points[j - 1 + b].y;
          } else if (kb == ka) {
            d0[ka] += coeff;
          } else if (kb == ka + 1) {
            d1[ka] += coeff;
          } else if (kb == ka + 2) {
            d2[ka] += coeff;
          }
        }
      }
    }
    solve_pentadiagonal(count, d0.data(), d1.data(), d2.data(), coords);
    for (int k = 0; k < count; ++k)
      line.points[k + 2] = {rx[k], ry[k]};
  }

private:
  /** @brief Ribbon margins in edge units. */
  struct EdgeClearance {
    float returning; ///< Clearance for strands returning to the same edge.
    float through;   ///< Clearance for strands joining distinct edges.
  };

  /** @param band Canonical band.
   * @param polygon Face geometry.
   * @param clearance Ribbon margins.
   * @return Minimum projection onto an inward edge normal. */
  HS_FLASH_INLINE float edge_limit_for(int band, const PolygonGeometry &polygon,
                                       EdgeClearance clearance) const {
    return (shape.skip_for(band) == 0 ? clearance.returning
                                      : clearance.through) -
           polygon.inradius;
  }

  HS_FLASH_INLINE FacePoint2D clamp_inside(const PolygonGeometry &polygon,
                                           FacePoint2D p, float limit) const {
    for (int e = 0; e < shape.sides; ++e) {
      const auto &n = polygon.normals[e];
      const float d = p.x * n.x + p.y * n.y;
      if (d < limit) {
        const float corr = limit - d;
        p.x += corr * n.x;
        p.y += corr * n.y;
      }
    }
    return p;
  }

  /** @brief Joins routed ports with a common tangent and smooths curvature.
   * @param polygon Regular face containing the centerlines.
   * @param clearance Room for a ribbon along unrelated edges.
   * @param lam_port Curvature weight near polygon ports.
   * @param lam_int Curvature weight across the face interior.
   * @param resample Whether to equalize segment arc lengths first. */
  HS_FLASH_MEMBER void smooth_ports(const PolygonGeometry &polygon,
                                    EdgeClearance clearance, float lam_port,
                                    float lam_int, bool resample) {
    ScratchScope keep_a(scratch_arena_a);
    const int nseg = canonical[0].segments;
    const auto local = [](FacePoint2D a, FacePoint2D b,
                          FacePoint2D n) HS_FLASH_INLINE {
      const float x = b.x - a.x, y = b.y - a.y;
      return FacePoint2D{x * n.x + y * n.y, x * n.y - y * n.x};
    };
    const auto to_world = [](FacePoint2D p0, FacePoint2D loc,
                             FacePoint2D n) HS_FLASH_INLINE {
      return FacePoint2D{p0.x + loc.x * n.x + loc.y * n.y,
                         p0.y + loc.x * n.y - loc.y * n.x};
    };
    const auto clamp_port = [&](int b, int incoming,
                                FacePoint2D loc) HS_FLASH_INLINE {
      if (shape.skip_for(incoming) != 0) {
        const float room =
            static_cast<float>(b + 1) / static_cast<float>(2 * shape.bands + 1);
        const float limit = fmaxf(0.0f, room - clearance.through);
        loc.x = fmaxf(clearance.through, loc.x);
        loc.y = hs::clamp(loc.y, -limit, limit);
      }
      return loc;
    };

    auto *guide = scratch_arena_a.allocate_n<RibbonPolyline>(MAX_BANDS);
    if (resample) {
      for (int b = 0; b < shape.bands; ++b) {
        const auto &src = canonical[b];
        guide[b] = src;
        if (src.corners)
          continue;
        std::array<float, MAX_STRAND_SEGMENTS + 1> cum{};
        for (int i = 0; i < nseg; ++i) {
          const float dx = src.points[i + 1].x - src.points[i].x;
          const float dy = src.points[i + 1].y - src.points[i].y;
          cum[i + 1] = cum[i] + sqrtf(dx * dx + dy * dy);
        }
        const float total = cum[nseg];
        if (total < 1.0e-5f)
          continue;
        int seg = 0;
        for (int i = 1; i < nseg; ++i) {
          const float target =
              total * static_cast<float>(i) / static_cast<float>(nseg);
          while (seg + 1 < nseg && cum[seg + 1] < target)
            ++seg;
          const float seg_len = cum[seg + 1] - cum[seg];
          const float u =
              seg_len > 1.0e-6f ? (target - cum[seg]) / seg_len : 0.0f;
          guide[b].points[i] =
              lerp_point(src.points[seg], src.points[seg + 1], u);
        }
      }
      for (int b = 0; b < shape.bands; ++b)
        canonical[b] = guide[b];
    } else {
      for (int b = 0; b < shape.bands; ++b)
        guide[b] = canonical[b];
    }

    const float lam2 = 0.5f * (lam_port + lam_int);
    const float denom = 2.0f + 8.0f * lam_port + 2.0f * lam2;
    const float c2 = 2.0f * (lam_port + lam2);
    for (int sweep = 0; sweep < 5; ++sweep) {
      for (int b = 0; b < shape.bands; ++b) {
        const int incoming = shape.mate_band(b);
        const auto *a = canonical[b].points.data();
        const auto *z = canonical[incoming].points.data() + nseg;
        const auto *ga = guide[b].points.data();
        const auto *gz = guide[incoming].points.data() + nseg;
        const auto n = polygon.normals[0];
        const auto m = polygon.normals[shape.skip_for(incoming)];
        const auto gu1 = local(ga[0], ga[1], n);
        const auto gv1 = local(gz[0], gz[-1], m);
        const auto u2 = local(a[0], a[2], n);
        const auto u3 = local(a[0], a[3], n);
        const auto v2 = local(z[0], z[-2], m);
        const auto v3 = local(z[0], z[-3], m);
        FacePoint2D loc{
            ((gu1.x + gv1.x) + c2 * (u2.x + v2.x) - lam2 * (u3.x + v3.x)) /
                denom,
            ((gu1.y + gv1.y) + c2 * (u2.y + v2.y) - lam2 * (u3.y + v3.y)) /
                denom};
        loc = clamp_port(b, incoming, loc);
        // Radial projection shears the two port chords in opposite directions.
        const float r = polygon.inradius;
        const float offset = 0.5f - static_cast<float>(b + 1) /
                                        static_cast<float>(2 * shape.bands + 1);
        const float shift =
            loc.x * r * offset / (r * r + shape.depth * shape.depth);
        canonical[b].points[1] = to_world(a[0], {loc.x, loc.y + shift}, n);
        canonical[incoming].points[nseg - 1] =
            to_world(z[0], {loc.x, loc.y - shift}, m);
      }
      for (int b = 0; b < shape.bands; ++b) {
        int reach = shape.port_reach();
        if (!shape.faired_interior()) {
          for (int i = 3; i <= reach; ++i)
            if (canonical[b].corners & ((1u << i) | (1u << (nseg - i))))
              reach = i - 1;
        }
        fair_interior_spline(canonical[b], guide[b], lam_port, lam_int, reach);
        const float edge_limit = edge_limit_for(b, polygon, clearance);
        for (int i = 2; i < nseg - 1; ++i)
          if (std::min(i, nseg - i) <= reach &&
              !(canonical[b].corners & (1u << i)))
            canonical[b].points[i] =
                clamp_inside(polygon, canonical[b].points[i], edge_limit);
      }
    }
    for (int b = 0; b < shape.bands; ++b)
      canonical[b].compute_bounds();
  }

public:
  /** @param polygon Polygon geometry.
   * @param outer Line half-width driving lateral 3D rope clearance. */
  HS_FLASH_MEMBER void prepare(const PolygonGeometry &polygon,
                               float outer = 0.0f) {
    ScratchScope keep_a(scratch_arena_a);
    relax_radius = outer;
    center_scale =
        shape.ornament() == KnotworkCenter::RING ? polygon.inradius : 0.0f;
    const float eff_r = outer * 0.85f;
    const float margin = eff_r * 0.6f;
    const EdgeClearance clearance{
        margin, (shape.deformed() || shape.curve == KnotworkCurve::OGEE)
                    ? fminf(1.22f * outer, 0.35f * polygon.inradius)
                    : margin};
    auto *orig = scratch_arena_a.allocate_n<RibbonPolyline>(MAX_BANDS);
    for (int b = 0; b < shape.bands; ++b)
      canonical[b] = shape.polyline(polygon, b);
    if (shape.faired_interior())
      smooth_ports(polygon, clearance, 2.5f, 0.25f, true);
    for (int b = 0; b < shape.bands; ++b)
      orig[b] = canonical[b];

    auto *lines = scratch_arena_a.allocate_n<Lines>(1);
    fill_centerlines(polygon, *lines);
    const auto finish_centers = [&] {
      float bend_margin = 0.0f;
      for (int b = 0; b < shape.bands; ++b)
        bend_margin =
            fmaxf(bend_margin, bends[b].prepare(canonical[b], shape.depth));
      bend_extent = static_cast<uint16_t>(ceilf(bend_margin * 65536.0f));
      center_scale = polygon.inradius;
      while (!bake_z_from_lines(*lines)) {
        center_scale *= 0.961f;
        if (center_scale < 1e-4f) {
          center_scale = polygon.inradius;
          bake_z_from_lines(*lines);
          break;
        }
      }
      for (int b = 0; b < shape.bands; ++b)
        legs[b] = split_legs(b, *lines);
    };
    if (outer <= 1.0e-5f) {
      finish_centers();
      return;
    }
    bake_z_from_lines(*lines);

    auto *next_canon = scratch_arena_a.allocate_n<RibbonPolyline>(MAX_BANDS);
    const float min_sep = eff_r * 2.05f;
    const float min_sep_sq = min_sep * min_sep;
    const float z_scale = eff_r * 1.15f;
    const float max_disp = fmaxf(0.06f, outer * 1.8f);
    const float max_disp_sq = max_disp * max_disp;
    const int nseg = canonical[0].segments;
    const int total_strands = shape.sides * shape.bands;
    const float inv_nseg = 1.0f / static_cast<float>(nseg);
    const bool has_ring = shape.ornament() == KnotworkCenter::RING;
    const float ring_r = has_ring ? center_curve(0).radius : 0.0f;
    std::array<bool, MAX_BANDS> ring_push_out{};
    if (has_ring) {
      const float graze_depth = fminf(min_sep * 0.65f, ring_r * 0.45f);
      const float push_limit = ring_r - graze_depth;
      for (int b = 0; b < shape.bands; ++b) {
        float min_r_sq = 1.0e18f;
        for (int i = 1; i < nseg; ++i) {
          const FacePoint2D q = orig[b].points[i];
          const float rq = q.x * q.x + q.y * q.y;
          if (rq < min_r_sq)
            min_r_sq = rq;
        }
        ring_push_out[b] = sqrtf(min_r_sq) > push_limit;
      }
    }

    constexpr int iterations = 24;
    for (int iter = 0; iter < iterations; ++iter) {
      for (int b = 0; b < shape.bands; ++b)
        next_canon[b] = canonical[b];
      for (int b = 0; b < shape.bands; ++b) {
        const float edge_limit = edge_limit_for(b, polygon, clearance);
        for (int i = 1; i < nseg; ++i) {
          const FacePoint2D p = canonical[b].points[i];
          const float zi = sample_z(b, static_cast<float>(i) * inv_nseg);
          float fx = 0.0f;
          float fy = 0.0f;

          for (int other = 0; other < total_strands; ++other) {
            if (other == b)
              continue;
            const auto &oline = (*lines)[other];
            if (oline.outside(p, min_sep))
              continue;
            const auto hit = nearest_on_polyline(p, oline, inv_nseg);
            if (hit.squared >= min_sep_sq || hit.squared <= 1.0e-10f)
              continue;
            const float z_other = sample_z(other % shape.bands, hit.t);
            const float dz = (zi - z_other) * z_scale;
            const float d3_sq = hit.squared + dz * dz;
            if (d3_sq < min_sep_sq) {
              const float dxy = sqrtf(hit.squared);
              const float d3 = sqrtf(d3_sq);
              const float push = (min_sep - d3) / dxy;
              fx += (p.x - hit.foot.x) * push;
              fy += (p.y - hit.foot.y) * push;
            }
          }

          if (has_ring) {
            const float r_sq = p.x * p.x + p.y * p.y;
            if (r_sq > 1.0e-10f) {
              const float rp = sqrtf(r_sq);
              const float dr = rp - ring_r;
              if (ring_push_out[b]) {
                if (dr < min_sep) {
                  const float push = (min_sep - dr) / rp;
                  fx += p.x * push;
                  fy += p.y * push;
                }
              } else if (fabsf(dr) < min_sep && fabsf(dr) > 1.0e-5f) {
                const float dz = (zi - sample_ring_z(p)) * z_scale;
                const float d3_sq = dr * dr + dz * dz;
                if (d3_sq < min_sep_sq) {
                  const float d3 = sqrtf(d3_sq);
                  const float sgn = dr >= 0.0f ? 1.0f : -1.0f;
                  const float push = ((min_sep - d3) * sgn) / rp;
                  fx += p.x * push;
                  fy += p.y * push;
                }
              }
            }
          }

          const float ux0 =
              canonical[b].points[i - 1].x - orig[b].points[i - 1].x;
          const float uy0 =
              canonical[b].points[i - 1].y - orig[b].points[i - 1].y;
          const float uxc = p.x - orig[b].points[i].x;
          const float uyc = p.y - orig[b].points[i].y;
          const float ux1 =
              canonical[b].points[i + 1].x - orig[b].points[i + 1].x;
          const float uy1 =
              canonical[b].points[i + 1].y - orig[b].points[i + 1].y;
          const float lap_x = 0.5f * (ux0 + ux1) - uxc;
          const float lap_y = 0.5f * (uy0 + uy1) - uyc;

          float nx = p.x + 0.35f * fx + 0.45f * lap_x - 0.16f * uxc;
          float ny = p.y + 0.35f * fy + 0.45f * lap_y - 0.16f * uyc;

          const float ox = nx - orig[b].points[i].x;
          const float oy = ny - orig[b].points[i].y;
          const float disp_sq = ox * ox + oy * oy;
          if (disp_sq > max_disp_sq) {
            const float inv = max_disp / sqrtf(disp_sq);
            nx = orig[b].points[i].x + ox * inv;
            ny = orig[b].points[i].y + oy * inv;
          }
          next_canon[b].points[i] = clamp_inside(polygon, {nx, ny}, edge_limit);
        }
        next_canon[b].compute_bounds();
      }
      for (int b = 0; b < shape.bands; ++b)
        canonical[b] = next_canon[b];
      if (iter + 1 < iterations) {
        fill_centerlines(polygon, *lines);
        bake_z_from_lines(*lines);
      }
    }
    if (shape.faired_rotation())
      smooth_ports(polygon, clearance, 6.0f, 4.0f, true);
    else if (shape.faired_interior())
      smooth_ports(polygon, clearance, 2.5f, 0.9f, false);
    else
      smooth_ports(polygon, clearance, 12.0f, 3.0f, false);
    fill_centerlines(polygon, *lines);
    finish_centers();
  }
};

} // namespace knotwork_detail

} // namespace Pattern
