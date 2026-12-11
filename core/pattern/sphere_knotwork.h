/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file sphere_knotwork.h
 * @brief Seam-free polygon knotwork with 2, 4 or 6 ports per edge over Platonic
 *        and Archimedean solids. */

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>

#include "core/math/scalar_kernels.h"
#include "core/math/scalar_noise.h"
#include "core/memory.h"
#include "core/mesh/mesh.h"
#include "core/mesh/solids.h"
#include "core/pattern/field.h"
#include "core/pattern/solid_face_geometry.h"

namespace Pattern {

/** @brief Platonic and Archimedean solids equipped with equal-edge regular
 *        faces for polygon knotwork. */
enum class KnotworkSolid : uint8_t {
  TETRAHEDRON,
  CUBE,
  OCTAHEDRON,
  DODECAHEDRON,
  ICOSAHEDRON,
  TRUNCATED_TETRAHEDRON,
  CUBOCTAHEDRON,
  TRUNCATED_CUBE,
  TRUNCATED_OCTAHEDRON,
  RHOMBICUBOCTAHEDRON,
  TRUNCATED_CUBOCTAHEDRON,
  SNUB_CUBE,
  ICOSIDODECAHEDRON,
  TRUNCATED_DODECAHEDRON,
  TRUNCATED_ICOSAHEDRON,
  RHOMBICOSIDODECAHEDRON,
  TRUNCATED_ICOSIDODECAHEDRON,
  SNUB_DODECAHEDRON
};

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
    "snub-dodecahedron"};
static_assert(std::size(KNOTWORK_SOLID_IDS) ==
              static_cast<size_t>(KnotworkSolid::SNUB_DODECAHEDRON) + 1);

/** @brief Even port counts per polygon edge (keeps total ports even on every
 *        K-gon so every port pairs cleanly without dangling ends). */
enum class KnotworkPorts : uint8_t { TWO, FOUR, SIX };

/** @brief Per-face symmetry mode of spherical polygon knotwork. */
enum class KnotworkSymmetry : uint8_t { SYMMETRIC, RANDOM, DUAL_FACE, ZONAL };

/** @brief Ribbon curvature style of spherical polygon knotwork. */
enum class KnotworkCurve : uint8_t {
  CELTIC,
  ISLAMIC,
  BAROQUE,
  GIRIH,
  OGEE,
  GOTHIC,
  CLOVER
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
  HELIX_BRAID
};

/** @brief Ribbon cross-section and stroke profile of spherical knotwork. */
enum class KnotworkProfile : uint8_t {
  SOLID,
  HOLLOW,
  CARVED,
  CALLIGRAPHIC,
  BEADED
};

/** @brief Scalar output of spherical polygon knotwork. */
enum class KnotworkOutput : uint8_t {
  RIBBONS,
  PHASE,
  STRAND_ID,
  TOPOLOGY_ID,
  CELL_GLOW
};

/** @brief Passive spherical polygon knotwork controls. */
struct SphereKnotworkParams {
  constexpr bool operator==(const SphereKnotworkParams &) const = default;

  float weave = 1.0f; ///< Star weave order / crossing density in [0, 1].
  float seed = 0.0f;  ///< Rounded seed for random face selection.
  float line_thickness = 0.11f; ///< Ribbon half-width in edge-length units.
  float line_softness = 0.05f;  ///< Inward alpha fade width in edge units.
  uint8_t solid =
      static_cast<uint8_t>(KnotworkSolid::DODECAHEDRON); ///< Registry solid.
  uint8_t ports =
      static_cast<uint8_t>(KnotworkPorts::TWO); ///< Ports per polygon edge.
  uint8_t symmetry = static_cast<uint8_t>(
      KnotworkSymmetry::SYMMETRIC); ///< Face symmetry mode.
  uint8_t curve =
      static_cast<uint8_t>(KnotworkCurve::CELTIC); ///< Ribbon curvature style.
  uint8_t motif =
      static_cast<uint8_t>(KnotworkMotif::PARALLEL); ///< Band motif.
  uint8_t profile =
      static_cast<uint8_t>(KnotworkProfile::SOLID); ///< Ribbon profile style.
  uint8_t output =
      static_cast<uint8_t>(KnotworkOutput::RIBBONS); ///< Scalar output.
};

/** @brief Face plane selector and unit-edge tangent basis for one K-gon. */
struct PolygonFaceFrame {
  math::Vector selector{}; ///< Outward normal divided by plane height.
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

/** @return Geometry indexed by side count minus `MIN_POLYGON_SIDES`. */
inline HS_FLASH_MEMBER const PolygonGeometries &polygon_geometries() {
  static const PolygonGeometries geometries = [] {
    PolygonGeometries result{};
    for (int sides = MIN_POLYGON_SIDES; sides <= MAX_POLYGON_SIDES; ++sides) {
      auto &polygon = result[sides - MIN_POLYGON_SIDES];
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
    return result;
  }();
  return geometries;
}

} // namespace knotwork_detail

/** @brief Cached regular-face table for one Platonic or Archimedean solid. */
struct PolygonSolidTable {
  static constexpr size_t MAX_FACES = 92; ///< Snub dodecahedron faces.
  static constexpr size_t MAX_PAIRS = 46; ///< Max antipodal face pairs.
  static constexpr size_t MAX_HALF_EDGES =
      360; ///< Truncated icosidodecahedron.

  std::array<PolygonFaceFrame, MAX_FACES> faces{};           ///< Face frames.
  std::array<std::array<uint8_t, 2>, MAX_PAIRS> antipodes{}; ///< Pairs.
  std::array<uint16_t, MAX_FACES + 1> face_he_offset{}; ///< Half-edge offsets.
  std::array<PolygonEdgeTwin, MAX_HALF_EDGES> twins{};  ///< Paired half-edges.
  const knotwork_detail::PolygonGeometries *polygons =
      nullptr;                  ///< Regular face geometry.
  uint16_t half_edge_count = 0; ///< Total directed half-edges.
  uint8_t face_count = 0;       ///< Active face count.
  uint8_t pair_count = 0; ///< Active antipodal pairs (0 if non-symmetric).
  uint8_t min_sides = 3;  ///< Smallest face side count on this solid.
  uint8_t max_sides = 3;  ///< Largest face side count on this solid.
  bool ready = false;     ///< Whether this table has been built.
};

namespace knotwork_detail {

/// Registry identities in serialized KnotworkSolid order.
inline constexpr Solids::BaseMesh BASE_MESHES[] = {
    Solids::BaseMesh::TETRAHEDRON,
    Solids::BaseMesh::CUBE,
    Solids::BaseMesh::OCTAHEDRON,
    Solids::BaseMesh::DODECAHEDRON,
    Solids::BaseMesh::ICOSAHEDRON,
    Solids::BaseMesh::TRUNCATED_TETRAHEDRON,
    Solids::BaseMesh::CUBOCTAHEDRON,
    Solids::BaseMesh::TRUNCATED_CUBE,
    Solids::BaseMesh::TRUNCATED_OCTAHEDRON,
    Solids::BaseMesh::RHOMBICUBOCTAHEDRON,
    Solids::BaseMesh::TRUNCATED_CUBOCTAHEDRON,
    Solids::BaseMesh::SNUB_CUBE,
    Solids::BaseMesh::ICOSIDODECAHEDRON,
    Solids::BaseMesh::TRUNCATED_DODECAHEDRON,
    Solids::BaseMesh::TRUNCATED_ICOSAHEDRON,
    Solids::BaseMesh::RHOMBICOSIDODECAHEDRON,
    Solids::BaseMesh::TRUNCATED_ICOSIDODECAHEDRON,
    Solids::BaseMesh::SNUB_DODECAHEDRON};
static_assert(std::size(BASE_MESHES) == std::size(KNOTWORK_SOLID_IDS));

/** @brief Populates a PolygonSolidTable from the Solids registry.
 * @param solid Selected Platonic or Archimedean solid.
 * @param table Destination table populated in place. */
inline HS_FLASH_MEMBER void
build_polygon_solid_table(KnotworkSolid solid, PolygonSolidTable &table) {
  ScratchScope keep_a(scratch_arena_a);
  ScratchScope keep_b(scratch_arena_b);
  const auto mesh_id = BASE_MESHES[static_cast<size_t>(solid)];
  const PolyMesh mesh = Solids::get_entry(static_cast<size_t>(mesh_id))
                            .generate(scratch_arena_a, scratch_arena_b);
  const size_t num_faces = mesh.num_faces();
  const size_t num_half_edges = mesh.get_faces_size();
  // no death case: the Platonic and Archimedean roster fits the face table.
  HS_CHECK(num_faces <= PolygonSolidTable::MAX_FACES,
           "sphere knotwork: solid exceeds face budget");
  // no death case: the Platonic and Archimedean roster fits the edge table.
  HS_CHECK(num_half_edges <= PolygonSolidTable::MAX_HALF_EDGES,
           "sphere knotwork: solid exceeds half-edge budget");

  table.polygons = &polygon_geometries();
  table.face_count = static_cast<uint8_t>(num_faces);
  table.half_edge_count = static_cast<uint16_t>(num_half_edges);
  table.min_sides = MAX_POLYGON_SIDES;
  table.max_sides = MIN_POLYGON_SIDES;

  auto *records =
      scratch_arena_b.allocate_n<HalfEdgePairRecord>(num_half_edges);
  auto *he_owner = scratch_arena_a.allocate_n<PolygonEdgeTwin>(num_half_edges);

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
    const auto on_plane = [&](const math::Vector &v) {
      return v + normal * (height - math::dot(normal, v));
    };
    const math::Vector pc = on_plane(center);
    const math::Vector v0 = on_plane(mesh.vertices[mesh.faces[face_start]]);
    const math::Vector v1 = on_plane(mesh.vertices[mesh.faces[face_start + 1]]);
    const float edge_len = (v1 - v0).length();
    const float inv_edge = edge_len > 1.0e-6f ? 1.0f / edge_len : 1.0f;

    const math::Vector e1 = (v0 - pc).normalized();
    math::Vector e2 = math::cross(normal, e1).normalized();
    if (math::dot(v1 - pc, e2) < 0.0f)
      e2 = e2 * -1.0f;

    const math::Vector ex = (e1 - selector * math::dot(pc, e1)) * inv_edge;
    const math::Vector ey = (e2 - selector * math::dot(pc, e2)) * inv_edge;
    const uint8_t polar_q = static_cast<uint8_t>(
        hs::clamp(static_cast<int>(lroundf(fabsf(normal.y) * 255.0f)), 0, 255));
    table.faces[f] = {selector, ex, ey, sides, polar_q};

    for (uint8_t k = 0; k < sides; ++k) {
      const size_t he = face_start + k;
      const uint16_t u = mesh.faces[he];
      const uint16_t v =
          mesh.faces[face_start + ((k + 1 == sides) ? 0 : k + 1)];
      fill_edge_record(records[he], u, v, static_cast<uint16_t>(he));
      he_owner[he] = {static_cast<uint8_t>(f), k};
    }
    face_start += sides;
  }
  table.face_he_offset[num_faces] = static_cast<uint16_t>(face_start);

  pair_half_edges(records, num_half_edges, [&](uint16_t a, uint16_t b) {
    table.twins[a] = he_owner[b];
    table.twins[b] = he_owner[a];
  });

  table.pair_count = solid_face_detail::pair_antipodal_selectors(
      [&](size_t face) -> const math::Vector & {
        return table.faces[face].selector;
      },
      num_faces, table.antipodes);
  table.ready = true;
}

/** @brief Lazily builds and returns the cached table for a solid.
 * @tparam Solid Selected Platonic or Archimedean solid.
 * @return Immutable cached polygon table. */
template <KnotworkSolid Solid>
inline const PolygonSolidTable &cached_polygon_table() {
  static PolygonSolidTable table{};
  if (!table.ready)
    build_polygon_solid_table(Solid, table);
  return table;
}

/** @brief Distance and segment parameter from point q to segment ab. */
struct SegDist {
  float dist; ///< Euclidean distance to segment.
  float t;    ///< Parameter along segment in [0, 1].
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
  return {a.x + (b.x - a.x) * frac, a.y + (b.y - a.y) * frac};
}

inline constexpr int MAX_STRAND_SEGMENTS = 6; ///< Largest segment count.
inline constexpr int MAX_BANDS = 3;           ///< Largest number of bands.
inline constexpr int MAX_STRANDS = MAX_POLYGON_SIDES * MAX_BANDS; ///< Per face.
inline constexpr int RING_OTHER =
    MAX_STRANDS; ///< Crossing slot for center ring.
inline constexpr size_t MAX_GLOBAL_STRANDS =
    PolygonSolidTable::MAX_HALF_EDGES * MAX_BANDS; ///< Polyhedron edge strands.

/** @brief Tessellated ribbon centerline with cached axis-aligned bounds. */
struct RibbonPolyline {
  std::array<FacePoint2D, MAX_STRAND_SEGMENTS + 1>
      points{};         ///< Polyline vertices.
  uint8_t segments = 5; ///< Active segment count in [3, MAX_STRAND_SEGMENTS].
  float min_x = 0.0f;   ///< Minimum vertex x.
  float max_x = 0.0f;   ///< Maximum vertex x.
  float min_y = 0.0f;   ///< Minimum vertex y.
  float max_y = 0.0f;   ///< Maximum vertex y.

  /** @brief Recomputes axis-aligned bounds from active vertices. */
  HS_HOT_INLINE void compute_bounds() {
    min_x = max_x = points[0].x;
    min_y = max_y = points[0].y;
    for (int i = 1; i <= segments; ++i) {
      if (points[i].x < min_x)
        min_x = points[i].x;
      if (points[i].x > max_x)
        max_x = points[i].x;
      if (points[i].y < min_y)
        min_y = points[i].y;
      if (points[i].y > max_y)
        max_y = points[i].y;
    }
  }

  /** @param q Query point.
   * @param margin Maximum relevant distance.
   * @return Whether the query misses the expanded polyline bounds. */
  HS_HOT_INLINE bool outside(FacePoint2D q, float margin) const {
    return q.x < min_x - margin || q.x > max_x + margin ||
           q.y < min_y - margin || q.y > max_y + margin;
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

  constexpr bool operator==(const RibbonShape &) const = default;

  /** @return Whether multi-band strands twist across edges. */
  HS_HOT_INLINE bool is_twisted() const {
    return bands > 1 && (motif == KnotworkMotif::TWISTED_ROPE ||
                         motif == KnotworkMotif::HELIX_BRAID);
  }

  /** @param b Starting band.
   * @return Edge stride for that band. */
  HS_HOT_INLINE int skip_for(int b) const {
    if (bands > 1) {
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
  bool nested_returns(int a, int b) const {
    if (a / bands != b / bands || is_twisted())
      return false;
    return skip_for(a % bands) == 0 && skip_for(b % bands) == 0;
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
    const float pull = (skip == 0 ? fmaxf(chord, 0.45f) : chord) * factor;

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
    if (curve == KnotworkCurve::GIRIH) {
      const float miter = pull * 0.85f;
      line.segments = 3;
      line.points[0] = a;
      line.points[1] = {a.x + n_a.x * miter - dy * bow * 0.6f,
                        a.y + n_a.y * miter + dx * bow * 0.6f};
      line.points[2] = {z.x + n_z.x * miter - dy * bow * 0.6f,
                        z.y + n_z.y * miter + dx * bow * 0.6f};
      line.points[3] = z;
    } else if (curve == KnotworkCurve::OGEE) {
      const FacePoint2D p1{a.x + n_a.x * pull - dy * bow,
                           a.y + n_a.y * pull + dx * bow};
      const FacePoint2D p2{z.x + n_z.x * pull - dy * bow,
                           z.y + n_z.y * pull + dx * bow};
      line.segments = 5;
      line.points[0] = a;
      for (int i = 1; i < 5; ++i) {
        const float t = static_cast<float>(i) * 0.2f;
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
      line.points[5] = z;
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
      line.segments = 6;
      line.points[0] = a;
      for (int i = 1; i <= 2; ++i) {
        const float t = static_cast<float>(i) * (1.0f / 3.0f);
        const float u = 1.0f - t;
        line.points[i] = {u * u * a.x + 2.0f * u * t * m0.x + t * t * cusp.x,
                          u * u * a.y + 2.0f * u * t * m0.y + t * t * cusp.y};
      }
      line.points[3] = cusp;
      for (int i = 1; i <= 2; ++i) {
        const float t = static_cast<float>(i) * (1.0f / 3.0f);
        const float u = 1.0f - t;
        line.points[3 + i] = {
            u * u * cusp.x + 2.0f * u * t * m1.x + t * t * z.x,
            u * u * cusp.y + 2.0f * u * t * m1.y + t * t * z.y};
      }
      line.points[6] = z;
    } else {
      FacePoint2D pc{
          0.5f * (a.x + n_a.x * pull + z.x + n_z.x * pull) - dy * bow,
          0.5f * (a.y + n_a.y * pull + z.y + n_z.y * pull) + dx * bow};
      if (curve == KnotworkCurve::CLOVER) {
        if (skip == 0) {
          pc.x = 0.5f * (a.x + z.x) + n_a.x * fmaxf(chord, 0.5f) * 0.62f;
          pc.y = 0.5f * (a.y + z.y) + n_a.y * fmaxf(chord, 0.5f) * 0.62f;
        } else {
          pc.x *= 0.18f;
          pc.y *= 0.18f;
        }
      }
      line.segments = 5;
      line.points[0] = a;
      for (int i = 1; i < 5; ++i) {
        const float t = static_cast<float>(i) * 0.2f;
        const float u = 1.0f - t;
        line.points[i] = {u * u * a.x + 2.0f * u * t * pc.x + t * t * z.x,
                          u * u * a.y + 2.0f * u * t * pc.y + t * t * z.y};
      }
      line.points[5] = z;
    }
    line.compute_bounds();
    return line;
  }
};

/** @brief Distance to the rendered polyline.
 * @param q Query point.
 * @param line Tessellated strand centerline.
 * @return Minimum distance and curve parameter in [0, 1]. */
HS_HOT_INLINE inline SegDist dist_polyline(FacePoint2D q,
                                           const RibbonPolyline &line) {
  float best_squared = 1.0e18f;
  float best_seg = 0.0f;
  for (int i = 0; i < line.segments; ++i) {
    float t;
    const float squared =
        dist_segment_squared(q, line.points[i], line.points[i + 1], t);
    if (squared < best_squared) {
      best_squared = squared;
      best_seg = static_cast<float>(i) + t;
    }
  }
  return {sqrtf(best_squared), best_seg / static_cast<float>(line.segments)};
}

/** @brief Half-open polyline segment intersection.
 * @param a First segment start.
 * @param b First segment end.
 * @param c Second segment start.
 * @param d Second segment end.
 * @return Parameter on the first segment, or -1 for no crossing. */
inline float crossing_parameter(FacePoint2D a, FacePoint2D b, FacePoint2D c,
                                FacePoint2D d) {
  const double u_x = static_cast<double>(b.x) - a.x;
  const double u_y = static_cast<double>(b.y) - a.y;
  const double v_x = static_cast<double>(d.x) - c.x;
  const double v_y = static_cast<double>(d.y) - c.y;
  const double w_x = static_cast<double>(c.x) - a.x;
  const double w_y = static_cast<double>(c.y) - a.y;
  const double det = u_x * v_y - u_y * v_x;
  const double sign = det < 0.0 ? -1.0 : 1.0;
  const double limit = fabs(det);
  const double t = (w_x * v_y - w_y * v_x) * sign;
  const double s = (w_x * u_y - w_y * u_x) * sign;
  return t >= 0.0 && t < limit && s >= 0.0 && s < limit
             ? static_cast<float>(t / limit)
             : -1.0f;
}

/** @brief Prepared crossing order for a pair of ribbons. */
struct CrossingOrder {
  static constexpr uint8_t NONE = 0;   ///< No crossing.
  static constexpr uint8_t OVER = 1;   ///< First ribbon always over.
  static constexpr uint8_t UNDER = 2;  ///< First ribbon always under.
  static constexpr uint8_t SEARCH = 3; ///< Resolve by crossing positions.
  static constexpr uint8_t START_OVER = 0x80; ///< First crossing is over.
  static constexpr uint8_t FIRST_SPLIT = 4;   ///< First split-point code.

  uint8_t code = NONE; ///< State or tagged split index.

  /** @param t Position along the first ribbon.
   * @param splits Prepared split points.
   * @return Whether the first ribbon is over. */
  bool over(float t, const float *splits) const {
    if (code <= UNDER)
      return code == OVER;
    return (t < splits[(code & ~START_OVER) - FIRST_SPLIT]) ==
           ((code & START_OVER) != 0u);
  }
};

/** @brief Crossing order for the rotated copies of each starting band. */
struct FaceWeave {
  using Lines =
      std::array<RibbonPolyline, MAX_STRANDS>; ///< Polygon centerlines.

  RibbonShape shape{}; ///< Centerline construction.
  std::array<std::array<CrossingOrder, MAX_STRANDS + 1>, MAX_BANDS>
      order{}; ///< Rows indexed by starting band and relative strand or ring.
  std::array<float, 6>
      splits{}; ///< Positions between successive pair crossings.

  /** @param polygon Polygon geometry.
   * @return Tessellated centerlines in strand order. */
  HS_FLASH_MEMBER Lines centerlines(const PolygonGeometry &polygon) const {
    Lines lines{};
    for (int b = 0; b < shape.bands; ++b) {
      const auto canonical = shape.polyline(polygon, b);
      for (int s = 0; s < shape.sides; ++s) {
        const auto rot = polygon.rotations[s];
        auto &line = lines[s * shape.bands + b];
        line.segments = canonical.segments;
        for (int i = 0; i <= canonical.segments; ++i) {
          const auto p = canonical.points[i];
          line.points[i] = {p.x * rot.x - p.y * rot.y,
                            p.x * rot.y + p.y * rot.x};
        }
        line.compute_bounds();
      }
    }
    return lines;
  }

  /** @param lines Tessellated centerlines.
   * @param polygon Regular polygon geometry.
   * @param band Starting band of a ribbon on edge zero.
   * @param visit Receives the crossings in strand order. */
  template <typename Visit>
  HS_FLASH_MEMBER void visit_crossings(const Lines &lines,
                                       const PolygonGeometry &polygon, int band,
                                       Visit visit) const {
    struct Hit {
      float t;
      int other;
    };
    std::array<Hit, (MAX_STRANDS - 1) * MAX_STRAND_SEGMENTS + 2> hits;
    const auto &a = lines[band];
    const float inv_segs = 1.0f / static_cast<float>(a.segments);
    const bool has_ring = shape.motif == KnotworkMotif::RINGED_STAR;
    const double ring_r2 = static_cast<double>(0.55f * polygon.inradius) *
                           static_cast<double>(0.55f * polygon.inradius);
    bool over = (band & 1) == 0;
    for (int m = 0; m < a.segments; ++m) {
      size_t count = 0;
      const auto a0 = a.points[m];
      const auto a1 = a.points[m + 1];
      const float x_min = std::min(a0.x, a1.x);
      const float x_max = std::max(a0.x, a1.x);
      const float y_min = std::min(a0.y, a1.y);
      const float y_max = std::max(a0.y, a1.y);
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
          const float t = crossing_parameter(a0, a1, b0, b1);
          if (t >= 0.0f)
            hits[count++] = {t, other};
        }
      }
      if (has_ring) {
        const double dx = static_cast<double>(a1.x) - a0.x;
        const double dy = static_cast<double>(a1.y) - a0.y;
        const double qa = dx * dx + dy * dy;
        const double qb = 2.0 * (a0.x * dx + a0.y * dy);
        const double qc = static_cast<double>(a0.x) * a0.x +
                          static_cast<double>(a0.y) * a0.y - ring_r2;
        const double disc = qb * qb - 4.0 * qa * qc;
        if (qa > 1.0e-12 && disc >= 0.0) {
          const double root = sqrt(disc);
          const double inv_2a = 0.5 / qa;
          const double t0 = (-qb - root) * inv_2a;
          const double t1 = (-qb + root) * inv_2a;
          if (t0 >= 0.0 && t0 < 1.0)
            hits[count++] = {static_cast<float>(t0), RING_OTHER};
          if (t1 >= 0.0 && t1 < 1.0 && fabs(t1 - t0) > 1.0e-6)
            hits[count++] = {static_cast<float>(t1), RING_OTHER};
        }
      }
      std::sort(hits.begin(), hits.begin() + count, [](Hit lhs, Hit rhs) {
        return lhs.t < rhs.t || (lhs.t == rhs.t && lhs.other < rhs.other);
      });
      // Adjacent boundary ports enter opposite checkerboard regions.
      for (size_t k = 0; k < count; ++k) {
        visit((static_cast<float>(m) + hits[k].t) * inv_segs, hits[k].other,
              over);
        over = !over;
      }
    }
  }

  /** @param polygon Polygon geometry. */
  HS_FLASH_MEMBER void prepare(const PolygonGeometry &polygon) {
    const auto lines = centerlines(polygon);
    uint8_t next_split = 0;
    for (int band = 0; band < shape.bands; ++band) {
      std::array<float, MAX_STRANDS + 1> first_t;
      std::array<uint8_t, MAX_STRANDS + 1> count{};
      visit_crossings(lines, polygon, band, [&](float t, int other, bool over) {
        CrossingOrder &pair = order[band][other];
        const uint8_t index = count[other]++;
        if (index == 0) {
          first_t[other] = t;
          pair.code = over ? CrossingOrder::OVER : CrossingOrder::UNDER;
        } else if (index > 1) {
          pair.code = CrossingOrder::SEARCH;
        } else if (over != (pair.code == CrossingOrder::OVER)) {
          if (next_split < splits.size() && first_t[other] < t) {
            const float midpoint = first_t[other] + (t - first_t[other]) * 0.5f;
            splits[next_split] = midpoint > first_t[other] ? midpoint : t;
            const uint8_t tag = over ? 0 : CrossingOrder::START_OVER;
            pair.code = static_cast<uint8_t>(
                (CrossingOrder::FIRST_SPLIT + next_split++) | tag);
          } else {
            pair.code = CrossingOrder::SEARCH;
          }
        }
      });
    }
  }

  /** @param polygon Polygon geometry.
   * @param band Starting band of a ribbon on edge zero.
   * @param relative Other ribbon's index relative to edge zero, or RING_OTHER.
   * @param t Position along the first ribbon.
   * @return State at the nearest crossing with the other ribbon. */
  HS_FLASH_MEMBER bool nearest_over(const PolygonGeometry &polygon, int band,
                                    int relative, float t) const {
    float distance = 2.0f;
    bool over = false;
    visit_crossings(centerlines(polygon), polygon, band,
                    [&](float at, int other, bool is_over) {
                      const float delta = fabsf(at - t);
                      if (other == relative && delta < distance) {
                        distance = delta;
                        over = is_over;
                      }
                    });
    return over;
  }
};

inline constexpr size_t MAX_WEAVES = 20; ///< Sum of distinct face sizes.

/** @brief Instance-local cache of weave orders for both frame endpoints. */
struct FaceWeaveCache {
  std::array<FaceWeave, 2 * MAX_WEAVES> weaves{}; ///< Complete cached orders.
  size_t next = 0;                                ///< Eviction position.

  /** @param shape Strand geometry.
   * @param polygon Regular polygon for the shape's side count.
   * @return Cached crossing order for this shape. */
  HS_FLASH_MEMBER const FaceWeave &get(const RibbonShape &shape,
                                       const PolygonGeometry &polygon) {
    for (const auto &weave : weaves) {
      if (weave.shape == shape)
        return weave;
    }
    FaceWeave &weave = weaves[next];
    next = (next + 1) % weaves.size();
    weave = {};
    weave.shape = shape;
    weave.prepare(polygon);
    return weave;
  }
};

/** @brief Mixes a 32-bit topology token into a well-distributed hash.
 * @param x Input word.
 * @return Mixed 32-bit hash. */
inline HS_FLASH_MEMBER uint32_t mix_topology_hash(uint32_t x) {
  x ^= x >> 16;
  x *= 0x85EBCA6Bu;
  x ^= x >> 13;
  x *= 0xC2B2AE35u;
  x ^= x >> 16;
  return x;
}

/** @brief Exact topology key for cached global strand/class id tables. */
struct StrandIdKey {
  const PolygonSolidTable *table = nullptr; ///< Solid connectivity table.
  uint8_t bands = 0;                        ///< Strands per edge.
  KnotworkSymmetry symmetry = KnotworkSymmetry::SYMMETRIC; ///< Symmetry mode.
  KnotworkMotif motif = KnotworkMotif::PARALLEL;           ///< Band motif.
  KnotworkOutput output = KnotworkOutput::STRAND_ID;       ///< Id mode.
  std::array<uint8_t, PolygonSolidTable::MAX_FACES>
      face_base_skip{}; ///< Per-face resolved base skip.

  constexpr bool operator==(const StrandIdKey &) const = default;
};

/** @brief Cached global strand-loop or topology-class ids for one weave. */
struct StrandIdTable {
  StrandIdKey key{}; ///< Parameter and per-face skip key.
  std::array<uint16_t, MAX_GLOBAL_STRANDS>
      strand_ids{}; ///< Id per (face_he_offset + s) * bands + b.
  std::array<uint16_t, PolygonSolidTable::MAX_FACES>
      ring_ids{};         ///< Id per face center ring (RINGED_STAR).
  float inv_denom = 0.0f; ///< 1 / (id_count - 1), or 0 when single id.
  uint16_t id_count = 0;  ///< Distinct ids in this table.
  bool ready = false;     ///< Whether this slot is populated.
};

/** @brief Traces global closed loops and assigns STRAND_ID or TOPOLOGY_ID.
 * @param key Exact topology key.
 * @param weaves Prepared per-weave shapes.
 * @param face_weave Face-to-weave map.
 * @param out Destination id table populated in place. */
inline HS_FLASH_MEMBER void build_strand_id_table(
    const StrandIdKey &key, const std::array<FaceWeave, MAX_WEAVES> &weaves,
    const std::array<uint8_t, PolygonSolidTable::MAX_FACES> &face_weave,
    StrandIdTable &out) {
  const PolygonSolidTable &table = *key.table;
  const int bands = static_cast<int>(key.bands);
  const bool twisted = bands > 1 && (key.motif == KnotworkMotif::TWISTED_ROPE ||
                                     key.motif == KnotworkMotif::HELIX_BRAID);
  const bool has_rings = key.motif == KnotworkMotif::RINGED_STAR;
  const bool zonal = key.symmetry == KnotworkSymmetry::ZONAL;
  const size_t total_strands =
      static_cast<size_t>(table.half_edge_count) * static_cast<size_t>(bands);
  const size_t max_loops =
      total_strands + (has_rings ? static_cast<size_t>(table.face_count) : 0u);

  ScratchScope keep_a(scratch_arena_a);
  ScratchScope keep_b(scratch_arena_b);

  constexpr uint16_t UNVISITED = 0xFFFFu;
  uint16_t *loop_of = scratch_arena_a.allocate_n<uint16_t>(total_strands);
  std::fill_n(loop_of, total_strands, UNVISITED);
  uint16_t *ring_loop =
      has_rings ? scratch_arena_a.allocate_n<uint16_t>(table.face_count)
                : nullptr;
  uint8_t *he_face = scratch_arena_a.allocate_n<uint8_t>(table.half_edge_count);
  uint8_t *he_edge = scratch_arena_a.allocate_n<uint8_t>(table.half_edge_count);

  uint32_t *base_hash = scratch_arena_b.allocate_n<uint32_t>(max_loops);
  uint32_t *final_hash = scratch_arena_b.allocate_n<uint32_t>(max_loops);
  uint32_t *neighbor_acc = scratch_arena_b.allocate_n<uint32_t>(max_loops);

  for (uint8_t f = 0; f < table.face_count; ++f) {
    const uint16_t base = table.face_he_offset[f];
    const uint8_t sides = table.faces[f].sides;
    for (uint8_t s = 0; s < sides; ++s) {
      he_face[base + s] = f;
      he_edge[base + s] = s;
    }
  }

  uint16_t num_loops = 0;
  for (size_t start = 0; start < total_strands; ++start) {
    if (loop_of[start] != UNVISITED)
      continue;
    size_t cur = start;
    uint32_t length = 0;
    uint32_t step_acc = 0;
    do {
      loop_of[cur] = num_loops;
      const size_t he = cur / static_cast<size_t>(bands);
      const int b = static_cast<int>(cur % static_cast<size_t>(bands));
      const uint8_t f = he_face[he];
      const int s = static_cast<int>(he_edge[he]);
      const RibbonShape &shape = weaves[face_weave[f]].shape;
      const int sides = shape.sides;
      const int skip = shape.skip_for(b);
      const int sym_band = twisted ? std::min(b, bands - 1 - b) : b;
      const uint32_t polar_tag =
          zonal ? static_cast<uint32_t>(table.faces[f].polar_q) : 0u;
      const uint32_t token =
          static_cast<uint32_t>(sides) | (static_cast<uint32_t>(skip) << 5) |
          (static_cast<uint32_t>(sym_band) << 10) | (polar_tag << 14);
      step_acc += mix_topology_hash(token);
      ++length;

      const int out_edge = (s + skip) % sides;
      const PolygonEdgeTwin twin =
          table.twins[table.face_he_offset[f] + out_edge];
      const int next_b = twisted ? (bands - 1 - b) : b;
      const size_t next_he =
          static_cast<size_t>(table.face_he_offset[twin.face]) + twin.edge;
      cur = next_he * static_cast<size_t>(bands) + static_cast<size_t>(next_b);
    } while (cur != start);

    base_hash[num_loops] =
        mix_topology_hash((length << 1) ^ (step_acc * 0x9E3779B1u));
    ++num_loops;
  }

  if (has_rings) {
    for (uint8_t f = 0; f < table.face_count; ++f) {
      ring_loop[f] = num_loops;
      const RibbonShape &shape = weaves[face_weave[f]].shape;
      const uint32_t polar_tag =
          zonal ? static_cast<uint32_t>(table.faces[f].polar_q) : 0u;
      const uint32_t token = 1u | (static_cast<uint32_t>(shape.sides) << 1) |
                             (static_cast<uint32_t>(shape.base_skip) << 6) |
                             (polar_tag << 12);
      base_hash[num_loops] = mix_topology_hash(token ^ 0xA5A50001u);
      ++num_loops;
    }
  }

  // 1-hop neighbor fold over shared faces (analogue of fold_neighbor_hashes).
  std::fill_n(neighbor_acc, num_loops, 0u);
  for (uint8_t f = 0; f < table.face_count; ++f) {
    const uint16_t base = table.face_he_offset[f];
    const uint8_t sides = table.faces[f].sides;
    uint32_t face_acc = 0;
    for (uint8_t s = 0; s < sides; ++s) {
      for (int b = 0; b < bands; ++b) {
        const uint16_t loop = loop_of[(static_cast<size_t>(base) + s) *
                                          static_cast<size_t>(bands) +
                                      static_cast<size_t>(b)];
        face_acc += mix_topology_hash(base_hash[loop]);
      }
    }
    if (has_rings)
      face_acc += mix_topology_hash(base_hash[ring_loop[f]]);

    for (uint8_t s = 0; s < sides; ++s) {
      for (int b = 0; b < bands; ++b) {
        const uint16_t loop = loop_of[(static_cast<size_t>(base) + s) *
                                          static_cast<size_t>(bands) +
                                      static_cast<size_t>(b)];
        neighbor_acc[loop] += face_acc - mix_topology_hash(base_hash[loop]);
      }
    }
    if (has_rings) {
      const uint16_t loop = ring_loop[f];
      neighbor_acc[loop] += face_acc - mix_topology_hash(base_hash[loop]);
    }
  }

  for (uint16_t loop = 0; loop < num_loops; ++loop) {
    final_hash[loop] =
        mix_topology_hash(base_hash[loop] ^ (neighbor_acc[loop] * 0x85EBCA6Bu));
  }

  uint16_t *order = scratch_arena_a.allocate_n<uint16_t>(num_loops);
  uint16_t *loop_value = scratch_arena_a.allocate_n<uint16_t>(num_loops);
  for (uint16_t loop = 0; loop < num_loops; ++loop)
    order[loop] = loop;
  std::sort(order, order + num_loops, [&](uint16_t a, uint16_t b) {
    return final_hash[a] > final_hash[b] ||
           (final_hash[a] == final_hash[b] && a < b);
  });
  uint16_t id_count = 0;
  if (key.output == KnotworkOutput::TOPOLOGY_ID) {
    if (num_loops > 0) {
      uint16_t current_class = 0;
      loop_value[order[0]] = 0;
      for (uint16_t i = 1; i < num_loops; ++i) {
        if (final_hash[order[i]] != final_hash[order[i - 1]])
          ++current_class;
        loop_value[order[i]] = current_class;
      }
      id_count = static_cast<uint16_t>(current_class + 1);
    }
  } else {
    for (uint16_t i = 0; i < num_loops; ++i)
      loop_value[order[i]] = i;
    id_count = num_loops;
  }

  out.key = key;
  for (size_t i = 0; i < total_strands; ++i)
    out.strand_ids[i] = loop_value[loop_of[i]];
  if (has_rings) {
    for (uint8_t f = 0; f < table.face_count; ++f)
      out.ring_ids[f] = loop_value[ring_loop[f]];
  }
  out.id_count = id_count;
  out.inv_denom = id_count > 1 ? 1.0f / static_cast<float>(id_count - 1) : 0.0f;
  out.ready = true;
}

/** @brief Static 4-slot cache of global strand/topology id tables. */
struct StrandIdCache {
  static constexpr size_t SLOTS = 4; ///< Concurrent prepared endpoints.

  std::array<StrandIdTable, SLOTS> entries{}; ///< Cached id tables.
  size_t next = 0;                            ///< Eviction position.

  /** @param key Exact topology key.
   * @param weaves Prepared per-weave shapes.
   * @param face_weave Face-to-weave map.
   * @return Pointer to an immutable cached id table. */
  HS_FLASH_MEMBER const StrandIdTable *
  get(const StrandIdKey &key, const std::array<FaceWeave, MAX_WEAVES> &weaves,
      const std::array<uint8_t, PolygonSolidTable::MAX_FACES> &face_weave) {
    for (const auto &entry : entries) {
      if (entry.ready && entry.key == key)
        return &entry;
    }
    StrandIdTable &slot = entries[next];
    next = (next + 1) % SLOTS;
    build_strand_id_table(key, weaves, face_weave, slot);
    return &slot;
  }
};

/** @return Shared static cache of strand/topology id tables. */
inline HS_FLASH_MEMBER StrandIdCache &shared_strand_id_cache() {
  static StrandIdCache cache{};
  return cache;
}

} // namespace knotwork_detail

/** @brief Resolves the cached PolygonSolidTable for a Platonic/Archimedean solid.
 * @param solid Selected knotwork solid.
 * @return Pointer to the immutable cached table. */
inline const PolygonSolidTable *polygon_solid_table(KnotworkSolid solid) {
  switch (solid) {
  case KnotworkSolid::TETRAHEDRON:
    return &knotwork_detail::cached_polygon_table<KnotworkSolid::TETRAHEDRON>();
  case KnotworkSolid::CUBE:
    return &knotwork_detail::cached_polygon_table<KnotworkSolid::CUBE>();
  case KnotworkSolid::OCTAHEDRON:
    return &knotwork_detail::cached_polygon_table<KnotworkSolid::OCTAHEDRON>();
  case KnotworkSolid::DODECAHEDRON:
    return &knotwork_detail::cached_polygon_table<
        KnotworkSolid::DODECAHEDRON>();
  case KnotworkSolid::ICOSAHEDRON:
    return &knotwork_detail::cached_polygon_table<KnotworkSolid::ICOSAHEDRON>();
  case KnotworkSolid::TRUNCATED_TETRAHEDRON:
    return &knotwork_detail::cached_polygon_table<
        KnotworkSolid::TRUNCATED_TETRAHEDRON>();
  case KnotworkSolid::CUBOCTAHEDRON:
    return &knotwork_detail::cached_polygon_table<
        KnotworkSolid::CUBOCTAHEDRON>();
  case KnotworkSolid::TRUNCATED_CUBE:
    return &knotwork_detail::cached_polygon_table<
        KnotworkSolid::TRUNCATED_CUBE>();
  case KnotworkSolid::TRUNCATED_OCTAHEDRON:
    return &knotwork_detail::cached_polygon_table<
        KnotworkSolid::TRUNCATED_OCTAHEDRON>();
  case KnotworkSolid::RHOMBICUBOCTAHEDRON:
    return &knotwork_detail::cached_polygon_table<
        KnotworkSolid::RHOMBICUBOCTAHEDRON>();
  case KnotworkSolid::TRUNCATED_CUBOCTAHEDRON:
    return &knotwork_detail::cached_polygon_table<
        KnotworkSolid::TRUNCATED_CUBOCTAHEDRON>();
  case KnotworkSolid::SNUB_CUBE:
    return &knotwork_detail::cached_polygon_table<KnotworkSolid::SNUB_CUBE>();
  case KnotworkSolid::ICOSIDODECAHEDRON:
    return &knotwork_detail::cached_polygon_table<
        KnotworkSolid::ICOSIDODECAHEDRON>();
  case KnotworkSolid::TRUNCATED_DODECAHEDRON:
    return &knotwork_detail::cached_polygon_table<
        KnotworkSolid::TRUNCATED_DODECAHEDRON>();
  case KnotworkSolid::TRUNCATED_ICOSAHEDRON:
    return &knotwork_detail::cached_polygon_table<
        KnotworkSolid::TRUNCATED_ICOSAHEDRON>();
  case KnotworkSolid::RHOMBICOSIDODECAHEDRON:
    return &knotwork_detail::cached_polygon_table<
        KnotworkSolid::RHOMBICOSIDODECAHEDRON>();
  case KnotworkSolid::TRUNCATED_ICOSIDODECAHEDRON:
    return &knotwork_detail::cached_polygon_table<
        KnotworkSolid::TRUNCATED_ICOSIDODECAHEDRON>();
  case KnotworkSolid::SNUB_DODECAHEDRON:
    return &knotwork_detail::cached_polygon_table<
        KnotworkSolid::SNUB_DODECAHEDRON>();
  }
  return &knotwork_detail::cached_polygon_table<KnotworkSolid::DODECAHEDRON>();
}

/** @brief Analytic polygon knotwork with 2, 4 or 6 ports per edge on
 *        Platonic and Archimedean solids. */
struct SphereKnotwork {
  using Coordinate = SphereDirection;  ///< Admitted unit direction.
  using Params = SphereKnotworkParams; ///< Solid, motif and stroke controls.

  /** @brief Field value and alpha coverage sampled from a polygon face. */
  struct Sample {
    float value;    ///< Field value in [0, 1].
    float coverage; ///< Alpha coverage in [0, 1].
  };

  /** @brief Immutable prepared knotwork controls. */
  struct Prepared {
    const PolygonSolidTable *table = nullptr; ///< Cached solid face frames.
    const knotwork_detail::StrandIdTable *strand_ids =
        nullptr;         ///< Cached global strand/topology ids when needed.
    float inner = 0.06f; ///< Inward fade start.
    float outer = 0.11f; ///< Ribbon half-width.
    KnotworkProfile profile = KnotworkProfile::SOLID; ///< Ribbon profile style.
    KnotworkOutput output = KnotworkOutput::RIBBONS;  ///< Scalar output.
    /// Shapes indexed by face weave.
    std::array<knotwork_detail::FaceWeave, knotwork_detail::MAX_WEAVES>
        weaves{};
    /// Index of each face's weave.
    std::array<uint8_t, PolygonSolidTable::MAX_FACES> face_weave{};

    /** @brief Constructs default prepared controls. */
    Prepared() = default;
    /** @brief Validates and prepares knotwork controls.
     * @param params Passive knotwork controls.
     * @param cache Optional instance-local crossing cache. */
    HS_FLASH_MEMBER explicit Prepared(
        const Params &params,
        knotwork_detail::FaceWeaveCache *cache = nullptr) {
      using namespace knotwork_detail;
      HS_CHECK(valid(params), "sphere knotwork: invalid parameters");
      table = polygon_solid_table(static_cast<KnotworkSolid>(params.solid));
      const uint32_t seed = static_cast<uint32_t>(lroundf(params.seed));
      const int bands = static_cast<int>(params.ports) + 1;
      const int ports = bands * 2;
      const float width_scale = 3.0f / static_cast<float>(ports + 1);
      outer = params.line_thickness * width_scale;
      inner = fmaxf(0.0f, outer - params.line_softness * width_scale);
      profile = static_cast<KnotworkProfile>(params.profile);
      output = static_cast<KnotworkOutput>(params.output);

      const auto symmetry = static_cast<KnotworkSymmetry>(params.symmetry);
      const auto curve = static_cast<KnotworkCurve>(params.curve);
      const auto motif = static_cast<KnotworkMotif>(params.motif);
      float base_pull = 0.36f;
      if (curve == KnotworkCurve::ISLAMIC)
        base_pull = 0.16f;
      else if (curve == KnotworkCurve::BAROQUE)
        base_pull = 0.56f;
      else if (curve == KnotworkCurve::GIRIH)
        base_pull = 0.24f;
      else if (curve == KnotworkCurve::OGEE)
        base_pull = 0.52f;
      else if (curve == KnotworkCurve::GOTHIC)
        base_pull = 0.34f;
      else if (curve == KnotworkCurve::CLOVER)
        base_pull = 0.44f;
      const float corner_pull = hs::clamp(base_pull + 0.08f, 0.16f, 0.62f);

      std::array<std::array<uint8_t, MAX_POLYGON_SIDES>,
                 MAX_POLYGON_SIDES - MIN_POLYGON_SIDES + 1>
          shape_ids{};
      StrandIdKey id_key{};
      id_key.table = table;
      id_key.bands = static_cast<uint8_t>(bands);
      id_key.symmetry = symmetry;
      id_key.motif = motif;
      id_key.output = output;

      uint8_t next = 0;
      for (uint8_t f = 0; f < table->face_count; ++f) {
        const int sides = table->faces[f].sides;
        const int max_idx = sides - 1;
        const float scaled = params.weave * static_cast<float>(max_idx);
        int idx = 0;
        float order_frac = 0.0f;
        if (symmetry == KnotworkSymmetry::SYMMETRIC) {
          idx = hs::clamp(static_cast<int>(lroundf(scaled)), 0, max_idx);
          order_frac = scaled - static_cast<float>(idx);
        } else if (symmetry == KnotworkSymmetry::RANDOM) {
          const int limit = std::min(static_cast<int>(ceilf(scaled)), max_idx);
          idx = std::min(static_cast<int>(math::hash01(f, seed) *
                                          static_cast<float>(limit + 1)),
                         limit);
        } else if (symmetry == KnotworkSymmetry::DUAL_FACE) {
          const int primary =
              hs::clamp(static_cast<int>(lroundf(scaled)), 0, max_idx);
          if (table->max_sides > table->min_sides) {
            if (sides == static_cast<int>(table->max_sides))
              idx = primary;
            else if (sides == static_cast<int>(table->min_sides))
              idx = max_idx - primary;
            else
              idx = (primary + (max_idx >> 1)) % (max_idx + 1);
          } else {
            idx = (f & 1u) != 0u ? (max_idx - primary) : primary;
          }
        } else {
          const float eq = 1.0f - static_cast<float>(table->faces[f].polar_q) *
                                      (1.0f / 255.0f);
          idx = hs::clamp(static_cast<int>(lroundf(scaled * eq)), 0, max_idx);
        }

        uint8_t &id = shape_ids[sides - MIN_POLYGON_SIDES][idx];
        if (id == 0) {
          // no death case: the solid registry fits the face weave budget.
          HS_CHECK(next < weaves.size(), "sphere knotwork: weave budget");
          const int half = sides / 2;
          const int raw = idx - 1;
          int skip = raw >= half ? raw + 1 : raw;
          if (idx == 0)
            skip = sides - 1;
          else if (idx == 1)
            skip = 0;
          else if (idx == max_idx)
            skip = half;
          const RibbonShape shape = {
              hs::clamp(base_pull - 0.04f * order_frac, 0.12f, 0.62f),
              corner_pull,
              static_cast<uint8_t>(sides),
              static_cast<uint8_t>(bands),
              static_cast<uint8_t>(skip),
              curve,
              motif};
          const auto &polygon = (*table->polygons)[sides - MIN_POLYGON_SIDES];
          auto &weave = weaves[next];
          if (cache) {
            weave = cache->get(shape, polygon);
          } else {
            weave.shape = shape;
            weave.prepare(polygon);
          }
          id = ++next;
        }
        face_weave[f] = id - 1;
        id_key.face_base_skip[f] = weaves[face_weave[f]].shape.base_skip;
      }

      if (output == KnotworkOutput::STRAND_ID ||
          output == KnotworkOutput::TOPOLOGY_ID) {
        strand_ids = shared_strand_id_cache().get(id_key, weaves, face_weave);
      }
    }
  };

  /** @brief Checks the finite bounded knotwork recipe.
   * @param params Knotwork controls.
   * @return Whether preparation admits the recipe. */
  static bool valid(const Params &params) {
    return parameter_in_range(params.weave, SPHERE_TRUCHET_WEAVE) &&
           parameter_in_range(params.seed, SPHERE_CELL_SEED) &&
           parameter_in_range(params.line_thickness,
                              SPHERE_KNOTWORK_LINE_THICKNESS) &&
           parameter_in_range(params.line_softness,
                              SPHERE_KNOTWORK_LINE_SOFTNESS) &&
           params.solid <=
               static_cast<uint8_t>(KnotworkSolid::SNUB_DODECAHEDRON) &&
           params.ports <= static_cast<uint8_t>(KnotworkPorts::SIX) &&
           params.symmetry <= static_cast<uint8_t>(KnotworkSymmetry::ZONAL) &&
           params.curve <= static_cast<uint8_t>(KnotworkCurve::CLOVER) &&
           params.motif <= static_cast<uint8_t>(KnotworkMotif::HELIX_BRAID) &&
           params.profile <= static_cast<uint8_t>(KnotworkProfile::BEADED) &&
           params.output <= static_cast<uint8_t>(KnotworkOutput::CELL_GLOW);
  }

  /** @brief Resolves immutable knotwork controls.
   * @param params Knotwork controls.
   * @return Prepared knotwork pattern. */
  static Prepared prepare(const Params &params) { return Prepared(params); }

  /** @brief Samples braided strands and alpha coverage on the sphere.
   * @param coordinate Admitted unit direction.
   * @param prepared Immutable knotwork controls.
   * @return Field value and alpha coverage, each in [0, 1]. */
  HS_HOT_INLINE static Sample sample(const Coordinate &coordinate,
                                     const Prepared &prepared) {
    using namespace knotwork_detail;
    const PolygonSolidTable &table = *prepared.table;
    const math::Vector &dir = coordinate.value();

    uint8_t face_idx = 0;
    float nearest;
    if (table.pair_count != 0) {
      const float first =
          math::dot(dir, table.faces[table.antipodes[0][0]].selector);
      nearest = fabsf(first);
      face_idx = table.antipodes[0][first < 0.0f];
      for (uint8_t pair = 1; pair < table.pair_count; ++pair) {
        const float d =
            math::dot(dir, table.faces[table.antipodes[pair][0]].selector);
        const float ad = fabsf(d);
        if (ad > nearest) {
          nearest = ad;
          face_idx = table.antipodes[pair][d < 0.0f];
        }
      }
    } else {
      nearest = math::dot(dir, table.faces[0].selector);
      for (uint8_t f = 1; f < table.face_count; ++f) {
        const float d = math::dot(dir, table.faces[f].selector);
        if (d > nearest) {
          nearest = d;
          face_idx = f;
        }
      }
    }

    const PolygonFaceFrame &face = table.faces[face_idx];
    const float inv_dot = 1.0f / fmaxf(1.0e-5f, nearest);
    const FacePoint2D q{math::dot(dir, face.ex) * inv_dot,
                        math::dot(dir, face.ey) * inv_dot};

    const FaceWeave &weave = prepared.weaves[prepared.face_weave[face_idx]];
    const RibbonShape &shape = weave.shape;
    const int bands = shape.bands;
    const PolygonGeometry &polygon =
        (*table.polygons)[face.sides - MIN_POLYGON_SIDES];

    const float inner = prepared.inner;
    const float outer = prepared.outer;
    const float max_outer =
        (prepared.profile == KnotworkProfile::CALLIGRAPHIC ||
         prepared.profile == KnotworkProfile::BEADED)
            ? outer * 1.12f
            : outer;
    const float span = fmaxf(0.01f, max_outer * 0.65f);
    const float shadow_limit = max_outer * 0.85f + span;
    const bool cell_glow = prepared.output == KnotworkOutput::CELL_GLOW;

    constexpr int RING_STRAND = -1;
    struct NearStrand {
      float dist;
      float t;
      int strand;
      int band;
    };
    constexpr int MAX_NEAR = 12;
    NearStrand near[MAX_NEAR];
    int near_count = 0;
    float min_strand_dist = 1.0e9f;

    const auto push_near = [&](const NearStrand &entry) {
      if (near_count < MAX_NEAR) {
        near[near_count++] = entry;
      } else {
        int far_idx = 0;
        for (int k = 1; k < MAX_NEAR; ++k) {
          if (near[k].dist > near[far_idx].dist)
            far_idx = k;
        }
        if (entry.dist < near[far_idx].dist)
          near[far_idx] = entry;
      }
    };

    std::array<RibbonPolyline, MAX_BANDS> lines;
    for (int b = 0; b < bands; ++b)
      lines[b] = shape.polyline(polygon, b);

    for (int s = 0; s < shape.sides; ++s) {
      const auto rot = polygon.rotations[s];
      const FacePoint2D local{q.x * rot.x + q.y * rot.y,
                              q.y * rot.x - q.x * rot.y};
      for (int b = 0; b < bands; ++b) {
        if (!cell_glow && lines[b].outside(local, shadow_limit))
          continue;
        const SegDist seg = dist_polyline(local, lines[b]);
        if (seg.dist < min_strand_dist)
          min_strand_dist = seg.dist;
        if (seg.dist >= shadow_limit)
          continue;
        push_near({seg.dist, seg.t, s * bands + b, b});
      }
    }

    if (shape.motif == KnotworkMotif::RINGED_STAR) {
      const float r_ring = 0.55f * polygon.inradius;
      const float r = sqrtf(q.x * q.x + q.y * q.y);
      const float ring_dist = fabsf(r - r_ring);
      if (ring_dist < min_strand_dist)
        min_strand_dist = ring_dist;
      if (ring_dist < shadow_limit && r > 1.0e-5f) {
        const float ring_t = 0.5f + atan2f(q.y, q.x) * (0.5f / math::PI_F);
        push_near({ring_dist, ring_t, RING_STRAND, 0});
      }
    }

    if (near_count == 0) {
      if (cell_glow) {
        const float cell = hs::clamp((min_strand_dist - outer) /
                                         fmaxf(0.05f, 0.45f * polygon.inradius),
                                     0.0f, 1.0f);
        return {cell, 1.0f};
      }
      return {0.0f, 0.0f};
    }

    const auto profile_scale = [&](int idx_s) -> float {
      if (prepared.profile == KnotworkProfile::CALLIGRAPHIC)
        return 0.55f + 0.55f * sinf(math::PI_F * near[idx_s].t);
      if (prepared.profile == KnotworkProfile::BEADED) {
        const float bead =
            0.5f + 0.5f * cosf(math::TWO_PI_F * 4.0f * near[idx_s].t);
        return 0.45f + 0.60f * bead;
      }
      return 1.0f;
    };

    uint16_t body_mask = 0u;
    uint16_t under[MAX_NEAR]{};
    for (int i = 0; i < near_count; ++i) {
      if (near[i].dist < outer * profile_scale(i))
        body_mask = static_cast<uint16_t>(body_mask | (1u << i));
      for (int j = i + 1; j < near_count; ++j) {
        const bool i_ring = near[i].strand == RING_STRAND;
        const bool j_ring = near[j].strand == RING_STRAND;
        bool i_over = false;
        if (i_ring || j_ring) {
          const int ribbon_idx = i_ring ? j : i;
          const auto &a = near[ribbon_idx];
          const CrossingOrder &order = weave.order[a.band][RING_OTHER];
          if (order.code == CrossingOrder::NONE)
            continue;
          const bool ribbon_over =
              order.code == CrossingOrder::SEARCH
                  ? weave.nearest_over(polygon, a.band, RING_OTHER, a.t)
                  : order.over(a.t, weave.splits.data());
          i_over = i_ring ? !ribbon_over : ribbon_over;
        } else {
          const bool i_first = near[i].strand < near[j].strand;
          const auto &a = near[i_first ? i : j];
          const auto &b = near[i_first ? j : i];
          const int relative = b.strand - a.strand + a.band;
          const CrossingOrder &order = weave.order[a.band][relative];
          if (order.code == CrossingOrder::NONE)
            continue;
          const bool first_over =
              order.code == CrossingOrder::SEARCH
                  ? weave.nearest_over(polygon, a.band, relative, a.t)
                  : order.over(a.t, weave.splits.data());
          i_over = i_first == first_over;
        }
        const int top = i_over ? i : j;
        const int bottom = i_over ? j : i;
        under[bottom] = static_cast<uint16_t>(under[bottom] | (1u << top));
      }
    }

    // A covered ribbon casts no underpass shadow.
    uint16_t occluded_mask = 0u;
    for (int i = 0; i < near_count; ++i) {
      if ((under[i] & body_mask) != 0u)
        occluded_mask = static_cast<uint16_t>(occluded_mask | (1u << i));
    }

    float coverage = 0.0f;
    float phase = 0.0f;
    float active_core = 0.0f;
    int active_strand = 0;
    for (int i = 0; i < near_count; ++i) {
      const float scale_i = profile_scale(i);
      const float outer_i = outer * scale_i;
      const float inner_i = inner * scale_i;
      const float outer_edge =
          1.0f - math::smooth_ramp(inner_i, outer_i, near[i].dist);
      if (outer_edge <= 0.0f)
        continue;
      float a_i = outer_edge;
      const float inv_outer_i = outer_i > 1.0e-4f ? 1.0f / outer_i : 0.0f;
      const float norm_d = hs::clamp(near[i].dist * inv_outer_i, 0.0f, 1.0f);
      float core_i = 1.0f - 0.25f * norm_d;
      if (prepared.profile == KnotworkProfile::HOLLOW) {
        const float hole =
            math::smooth_ramp(outer_i * 0.28f, outer_i * 0.48f, near[i].dist);
        a_i = outer_edge * hole;
        if (a_i <= 0.0f)
          continue;
        core_i = 0.75f + 0.25f * hole;
      } else if (prepared.profile == KnotworkProfile::CARVED) {
        core_i = 1.0f - 0.85f * norm_d;
      } else if (prepared.profile == KnotworkProfile::BEADED) {
        const float bead =
            0.5f + 0.5f * cosf(math::TWO_PI_F * 4.0f * near[i].t);
        core_i = 0.65f + 0.35f * bead;
      }

      float vis = a_i;
      for (int j = 0; j < near_count; ++j) {
        if ((under[i] & ~occluded_mask & (1u << j)) == 0u)
          continue;
        const float outer_j = outer * profile_scale(j);
        const float under_progress =
            1.0f -
            hs::clamp((near[j].dist - outer_j * 0.85f) / span, 0.0f, 1.0f);
        vis *= math::underpass_alpha(under_progress, 0.35f);
      }
      if (vis > coverage) {
        coverage = vis;
        phase = near[i].t;
        active_core = core_i;
        active_strand = near[i].strand;
      }
    }

    if (cell_glow) {
      const float cell = hs::clamp((min_strand_dist - outer) /
                                       fmaxf(0.05f, 0.45f * polygon.inradius),
                                   0.0f, 1.0f);
      return {cell, 1.0f - coverage};
    }
    if (prepared.output == KnotworkOutput::PHASE)
      return {hs::clamp(phase, 0.0f, 1.0f), coverage};
    if (prepared.output == KnotworkOutput::STRAND_ID ||
        prepared.output == KnotworkOutput::TOPOLOGY_ID) {
      const auto &ids = *prepared.strand_ids;
      const uint16_t raw =
          active_strand == RING_STRAND
              ? ids.ring_ids[face_idx]
              : ids.strand_ids[static_cast<size_t>(
                                   table.face_he_offset[face_idx]) *
                                   static_cast<size_t>(bands) +
                               static_cast<size_t>(active_strand)];
      return {hs::clamp(static_cast<float>(raw) * ids.inv_denom, 0.0f, 1.0f),
              coverage};
    }
    return {active_core, coverage};
  }
};

} // namespace Pattern
