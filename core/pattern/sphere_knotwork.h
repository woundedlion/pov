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
#include <cstring>
#include <span>
#include <type_traits>

#include "core/math/scalar_kernels.h"
#include "core/math/scalar_noise.h"
#include "core/math/spherical.h"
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

/** @brief Ornament surrounding each shared vertex. */
enum class KnotworkVertex : uint8_t { NONE, LOOP, TREFOIL, MEDALLION };

/** @brief Surface treatment of knotwork ribbons. */
enum class KnotworkMaterial : uint8_t {
  PLAIN,
  ILLUMINATED,
  DAMASCENE,
  SILK,
  CLOISONNE,
  TWISTED_CORD,
  EMBOSSED,
  JEWELED,
  STITCHED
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
  HS_FLASH_INLINE constexpr bool
  operator==(const SphereKnotworkParams &) const = default;

  float weave = 1.0f; ///< Star weave order / crossing density in [0, 1].
  float seed = 0.0f;  ///< Rounded seed for random face selection.
  float line_thickness = 0.11f; ///< Ribbon half-width in edge-length units.
  float line_softness = 0.05f;  ///< Inward alpha fade width in edge units.
  float border =
      0.0f; ///< Contrasting edge width as a fraction of ribbon half-width.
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
  uint8_t small_motif = 0; ///< Smallest faces, zero inherits or motif plus one.
  uint8_t small_curve = 0; ///< Smallest faces, zero inherits or curve plus one.
  uint8_t middle_motif =
      0; ///< Intermediate faces, zero inherits or motif plus one.
  uint8_t middle_curve =
      0; ///< Intermediate faces, zero inherits or curve plus one.
  uint8_t center =
      static_cast<uint8_t>(KnotworkCenter::AUTO); ///< Face ornament.
  uint8_t vertex =
      static_cast<uint8_t>(KnotworkVertex::NONE); ///< Vertex ornament.
  uint8_t material =
      static_cast<uint8_t>(KnotworkMaterial::PLAIN); ///< Ribbon finish.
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

/** @brief Cached regular-face table for one Platonic or Archimedean solid. */
struct PolygonSolidTable {
  static constexpr size_t MAX_VERTICES =
      120; ///< Truncated icosidodecahedron vertices.
  static constexpr size_t MAX_FACES = 92; ///< Snub dodecahedron faces.
  static constexpr size_t MAX_PAIRS = 46; ///< Max antipodal face pairs.
  static constexpr size_t MAX_HALF_EDGES =
      360; ///< Truncated icosidodecahedron.

  static constexpr size_t SIDE_BUCKETS = knotwork_detail::MAX_POLYGON_SIDES -
                                         knotwork_detail::MIN_POLYGON_SIDES +
                                         1; ///< Polygon side-count buckets.

  std::array<PolygonFaceFrame, MAX_FACES> faces{};           ///< Face frames.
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
  std::array<float, SIDE_BUCKETS> side_ring_cos{};     ///< Center-ring cos.
  std::array<float, SIDE_BUCKETS> side_ring_sin{};     ///< Center-ring sin.
  float edge_arc = 1.0f;        ///< Solid edge geodesic arc in radians.
  uint16_t half_edge_count = 0; ///< Total directed half-edges.
  uint8_t face_count = 0;       ///< Active face count.
  uint8_t pair_count = 0; ///< Active antipodal pairs (0 if non-symmetric).
  uint8_t min_sides = 3;  ///< Smallest face side count on this solid.
  uint8_t max_sides = 3;  ///< Largest face side count on this solid.
  bool ready = false;     ///< Whether this table has been built.

  /** @brief Resets all cached face tables and metadata to empty defaults. */
  HS_FLASH_MEMBER void reset() {
    faces.fill({});
    antipodes.fill({});
    face_he_offset.fill(0);
    twins.fill({});
    polygons = nullptr;
    side_height.fill(0.0f);
    side_edge_len.fill(1.0f);
    side_h_over_edge.fill(0.0f);
    side_sin_inradius.fill(0.0f);
    side_cos_inradius.fill(0.0f);
    side_ring_cos.fill(0.0f);
    side_ring_sin.fill(0.0f);
    edge_arc = 1.0f;
    half_edge_count = 0;
    face_count = 0;
    pair_count = 0;
    min_sides = 3;
    max_sides = 3;
    ready = false;
  }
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
 * @param table Destination table populated in place.
 * @param polygons Shared regular-polygon geometry table. */
inline HS_FLASH_MEMBER void
build_polygon_solid_table(KnotworkSolid solid, PolygonSolidTable &table,
                          const PolygonGeometries &polygons) {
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
    if (f == 0) {
      const math::Vector u0 =
          mesh.vertices[mesh.faces[face_start]].normalized();
      const math::Vector u1 =
          mesh.vertices[mesh.faces[face_start + 1]].normalized();
      table.edge_arc = math::geodesic_angle(u0, u1);
    }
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
      const float r_ring = 0.55f * inr;
      const float inv_ring =
          1.0f / sqrtf(r_ring * r_ring + h_over_edge * h_over_edge);
      table.side_ring_cos[side_k] = h_over_edge * inv_ring;
      table.side_ring_sin[side_k] = r_ring * inv_ring;
    }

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
      table.corner[he] = static_cast<uint8_t>(u);
      table.incident[u] = he_owner[he];
      table.vertex_count =
          std::max(table.vertex_count, static_cast<uint8_t>(u + 1));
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

/** @brief Instance-local LRU cache of active polyhedron face tables. */
struct PolygonSolidCache {
  static constexpr size_t SLOTS = 2; ///< Both endpoints across a transition.

  PolygonGeometries polygons{};                  ///< Regular polygon table.
  std::array<KnotworkSolid, SLOTS> solids{};     ///< Cached solid ids.
  std::array<PolygonSolidTable, SLOTS> tables{}; ///< Built face tables.
  std::array<uint32_t, SLOTS> ticks{};           ///< LRU use timestamps.
  uint32_t clock = 0;                            ///< Monotonic access clock.
  bool polygons_ready = false;                   ///< Polygon table built flag.

  /** @param solid Selected Platonic or Archimedean solid.
   * @param keep Face table reserved by another prepared recipe.
   * @return Immutable cached face table for @p solid. */
  HS_FLASH_MEMBER const PolygonSolidTable *
  get(KnotworkSolid solid, const PolygonSolidTable *keep = nullptr) {
    if (!polygons_ready) {
      build_polygon_geometries(polygons);
      polygons_ready = true;
    }
    size_t victim = keep == &tables.front() ? 1 : 0;
    for (size_t i = 0; i < SLOTS; ++i) {
      if (tables[i].ready && solids[i] == solid) {
        ticks[i] = ++clock;
        return &tables[i];
      }
      if (&tables[i] != keep && ticks[i] < ticks[victim])
        victim = i;
    }
    solids[victim] = solid;
    ticks[victim] = ++clock;
    tables[victim].reset();
    build_polygon_solid_table(solid, tables[victim], polygons);
    return &tables[victim];
  }
};

/** @brief Lazily builds and returns the cached table for a solid.
 * @tparam Solid Selected Platonic or Archimedean solid.
 * @return Immutable cached polygon table. */
template <KnotworkSolid Solid>
inline const PolygonSolidTable &cached_polygon_table() {
  static PolygonSolidTable table{};
  if (!table.ready)
    build_polygon_solid_table(Solid, table, polygon_geometries());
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

inline constexpr int MAX_STRAND_SEGMENTS = 12; ///< Largest segment count.
inline constexpr int MAX_BANDS = 3;            ///< Largest number of bands.
inline constexpr int MAX_STRANDS = MAX_POLYGON_SIDES * MAX_BANDS; ///< Per face.
inline constexpr int RING_OTHER =
    MAX_STRANDS; ///< Crossing slot for center ring.
inline constexpr size_t MAX_GLOBAL_STRANDS =
    PolygonSolidTable::MAX_HALF_EDGES * MAX_BANDS; ///< Polyhedron edge strands.

/** @brief Tessellated ribbon centerline with cached axis-aligned bounds. */
struct RibbonPolyline {
  std::array<FacePoint2D, MAX_STRAND_SEGMENTS + 1>
      points{};         ///< Polyline vertices.
  uint8_t segments = 0; ///< Active segment count; zero marks an unused line.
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

  /** @return Whether multi-band strands twist across edges. */
  HS_HOT_INLINE bool is_twisted() const {
    return bands > 1 && (motif == KnotworkMotif::TWISTED_ROPE ||
                         motif == KnotworkMotif::HELIX_BRAID ||
                         motif == KnotworkMotif::BASKETRY);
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

  /** @brief Shapes the ribbon in chord coordinates, preserving both ports.
   * @param line Tessellated strand on edge zero.
   * @param polygon Regular face containing the strand.
   * @param b Band index. */
  HS_FLASH_MEMBER void ornament(RibbonPolyline &line,
                                const PolygonGeometry &polygon, int b) const {
    const auto a = line.points[0];
    const auto z = line.points[line.segments];
    const float dx = z.x - a.x;
    const float dy = z.y - a.y;
    const float chord = sqrtf(dx * dx + dy * dy);
    const float inward = a.x * dy - a.y * dx < 0.0f ? -1.0f : 1.0f;
    const float span = fminf(chord, polygon.inradius * 1.6f);
    const float hand = (b & 1) ? -1.0f : 1.0f;
    const bool returns = skip_for(b) == 0;
    const float depth = returns ? 0.34f : 0.18f;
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
        bend = depth * sinf(math::PI_F * t);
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
        bend += depth * arch * (1.0f - u);
        break;
      case KnotworkMotif::LOTUS:
        bend += 1.25f * depth * (1.0f - fabsf(u));
        shift += 0.20f * u * arch;
        break;
      case KnotworkMotif::SOLOMON:
        bend += depth * hand * (1.0f - u * u * u * u);
        shift += 0.22f * u * arch;
        break;
      case KnotworkMotif::CHAINMAIL:
        shift += 0.5f * (sinf(2.1f * u) / sinf(2.1f) - u);
        bend += depth * (cosf(2.1f * u) - cosf(2.1f));
        break;
      case KnotworkMotif::MEANDER: {
        const int step = std::min(i, line.segments - i);
        bend += depth * (step == 1 ? 0.5f : (step <= 3 ? 1.0f : 0.18f));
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
          hs::clamp(progress, previous + 0.01f,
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
      float scale = 1.0f;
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
      for (int i = 1; i <= 4; ++i) {
        const float u = static_cast<float>(i) * 0.25f;
        line.points[i] = {a.x + (p1.x - a.x) * u, a.y + (p1.y - a.y) * u};
      }
      for (int i = 1; i <= 4; ++i) {
        const float u = static_cast<float>(i) * 0.25f;
        line.points[4 + i] = {p1.x + (p2.x - p1.x) * u,
                              p1.y + (p2.y - p1.y) * u};
      }
      for (int i = 1; i < 4; ++i) {
        const float u = static_cast<float>(i) * 0.25f;
        line.points[8 + i] = {p2.x + (z.x - p2.x) * u, p2.y + (z.y - p2.y) * u};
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
        const float u = 1.0f - t;
        line.points[i] = {u * u * a.x + 2.0f * u * t * m0.x + t * t * cusp.x,
                          u * u * a.y + 2.0f * u * t * m0.y + t * t * cusp.y};
      }
      line.points[6] = cusp;
      for (int i = 1; i <= 5; ++i) {
        const float t = static_cast<float>(i) * (1.0f / 6.0f);
        const float u = 1.0f - t;
        line.points[6 + i] = {
            u * u * cusp.x + 2.0f * u * t * m1.x + t * t * z.x,
            u * u * cusp.y + 2.0f * u * t * m1.y + t * t * z.y};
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
        const float u = 1.0f - t;
        line.points[i] = {u * u * a.x + 2.0f * u * t * pc.x + t * t * z.x,
                          u * u * a.y + 2.0f * u * t * pc.y + t * t * z.y};
      }
      line.points[MAX_STRAND_SEGMENTS] = z;
    }
    if (deformed())
      ornament(line, polygon, b);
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

/** @brief Spherical sine distance and curve parameter to a tessellated polyline.
 * @param q Unit query direction in face-local coordinates.
 * @param line Tessellated strand centerline in 2D face coordinates.
 * @param h_over_edge Face plane height divided by edge length.
 * @param hit Optional spherical position for strand shading.
 * @return Minimum sine-of-angle distance and curve parameter in [0, 1]. */
HS_HOT_INLINE inline SegDist dist_polyline_sphere(const math::Vector &q,
                                                  const RibbonPolyline &line,
                                                  float h_over_edge,
                                                  ArcHit *hit = nullptr) {
  float best_squared = 1.0e18f;
  float best_seg = 0.0f;
  int best_index = 0;
  math::SphericalArc best_arc{};
  math::Vector prev =
      math::gnomonic_lift(line.points[0].x, line.points[0].y, h_over_edge);
  for (int i = 0; i < line.segments; ++i) {
    const math::Vector next = math::gnomonic_lift(
        line.points[i + 1].x, line.points[i + 1].y, h_over_edge);
    const math::SphericalArc arc = math::make_spherical_arc(prev, next);
    float h = 0.0f;
    const float squared = math::spherical_arc_sin_dist_sq(q, arc, h);
    if (squared < best_squared) {
      best_squared = squared;
      best_seg = static_cast<float>(i) + h;
      best_index = i;
      best_arc = arc;
    }
    prev = next;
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
    const float c = cosf(offset), s = sinf(offset);
    const float side = q.y * c - q.x * s;
    const FacePoint2D local{q.x * c + q.y * s, fabsf(side)};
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
        foot = {a.x + fraction * (b.x - a.x), a.y + fraction * (b.y - a.y)};
      }
      if (a.x * local.y >= a.y * local.x && b.x * local.y <= b.y * local.x)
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
        const float c = cosf(angle), s = sinf(angle);
        const auto rotate = [&](FacePoint2D p) {
          return FacePoint2D{p.x * c - p.y * s, p.y * c + p.x * s};
        };
        auto u = rotate(point(0));
        for (int i = 1; i <= steps; ++i) {
          auto v = rotate(point(i));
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

  /** @brief Resets all cached weave geometry, height LUTs, and crossing masks. */
  HS_FLASH_MEMBER void reset() {
    shape = {};
    relax_radius = 0.0f;
    for (auto &line : canonical) {
      line.segments = 0;
      line.min_x = line.max_x = line.min_y = line.max_y = 0.0f;
    }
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
   * @param index Center curve.
   * @return Smooth 3D height of the center ring in [-1, 1]. */
  HS_HOT_INLINE float sample_ring_z(FacePoint2D q, int sides,
                                    int index = 0) const {
    float ang = atan2f(q.y, q.x);
    if (ang < 0.0f)
      ang += math::TWO_PI_F;
    const float frac =
        ang * (static_cast<float>(sides) * (1.0f / math::TWO_PI_F));
    return sample_center_z(frac - floorf(frac), index);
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

  /** @param polygon Polygon geometry.
   * @param lines Output buffer populated with tessellated centerlines in strand
   * order. */
  HS_FLASH_MEMBER void fill_centerlines(const PolygonGeometry &polygon,
                                        Lines &lines) const {
    for (auto &line : lines) {
      line.segments = 0;
      line.min_x = line.max_x = line.min_y = line.max_y = 0.0f;
    }
    for (int b = 0; b < shape.bands; ++b) {
      const auto &src = canonical[b];
      for (int s = 0; s < shape.sides; ++s) {
        const auto rot = polygon.rotations[s];
        auto &line = lines[s * shape.bands + b];
        line.segments = src.segments;
        for (int i = 0; i <= src.segments; ++i) {
          const auto p = src.points[i];
          line.points[i] = {p.x * rot.x - p.y * rot.y,
                            p.x * rot.y + p.y * rot.x};
        }
        line.compute_bounds();
      }
    }
  }

  /** @param lines Tessellated centerlines.
   * @param polygon Regular polygon geometry.
   * @param band Starting band of a ribbon on edge zero.
   * @param visit Receives the crossings in strand order.
   * @return Whether the ornament intersections are transverse. */
  template <typename Visit>
  HS_FLASH_MEMBER bool visit_crossings(const Lines &lines,
                                       const PolygonGeometry &polygon, int band,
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
    (void)polygon;
    bool valid = true;
    const auto push_hit = [&](float ta, float x, float y,
                              int other) HS_FLASH_INLINE {
      if (ta <= 1.0e-5f || ta >= 1.0f - 1.0e-5f || count >= MAX_HITS)
        return;
      hits[count++] = {ta, x, y, other};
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
                     a0.x + (a1.x - a0.x) * local_t,
                     a0.y + (a1.y - a0.y) * local_t, other);
          }
        }
      }
      for (int c = 0; c < center_count(); ++c)
        valid &= center_curve(c).intersect(a0, a1, [&](float t) {
          push_hit((static_cast<float>(m) + t) * inv_segs,
                   a0.x + (a1.x - a0.x) * t, a0.y + (a1.y - a0.y) * t,
                   RING_OTHER + c);
        });
    }

    // Deduplicate vertex intersections across adjacent segments per other.
    for (size_t i = 1; i < count; ++i) {
      const Hit key = hits[i];
      size_t j = i;
      while (j > 0 &&
             (key.other < hits[j - 1].other ||
              (key.other == hits[j - 1].other && key.t < hits[j - 1].t))) {
        hits[j] = hits[j - 1];
        --j;
      }
      hits[j] = key;
    }
    size_t unique = 0;
    for (size_t i = 0; i < count; ++i) {
      if (unique > 0 && hits[i].other == hits[unique - 1].other &&
          fabsf(hits[i].t - hits[unique - 1].t) < 1.0e-4f)
        continue;
      hits[unique++] = hits[i];
    }

    for (size_t i = 1; i < unique; ++i) {
      const Hit key = hits[i];
      size_t j = i;
      while (j > 0 &&
             (key.t < hits[j - 1].t ||
              (key.t == hits[j - 1].t && key.other < hits[j - 1].other))) {
        hits[j] = hits[j - 1];
        --j;
      }
      hits[j] = key;
    }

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
   * @param polygon Regular polygon geometry.
   * @return Whether all center visits are resolved and alternate. */
  HS_FLASH_MEMBER bool bake_z_from_lines(const Lines &lines,
                                         const PolygonGeometry &polygon) {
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
    const float sector_scale =
        static_cast<float>(shape.sides) * (1.0f / math::TWO_PI_F);

    for (int band = 0; band < shape.bands; ++band) {
      size_t kcount = 0;
      knots[kcount++] = {0.0f, 0.0f};
      valid &= visit_crossings(lines, polygon, band,
                               [&](float t, float cx, float cy, int other,
                                   bool over) HS_FLASH_INLINE {
                                 crosses[band] |= (uint32_t{1} << other);
                                 const float tz = over ? 1.0f : -1.0f;
                                 if (kcount + 1 < MAX_KNOTS)
                                   knots[kcount++] = {t, tz};
                                 if (has_ring && other >= RING_OTHER &&
                                     counts[other - RING_OTHER] < capacity) {
                                   float ang = atan2f(cy, cx);
                                   if (ang < 0.0f)
                                     ang += math::TWO_PI_F;
                                   const float frac = ang * sector_scale;
                                   const float u = frac - floorf(frac);
                                   const int c = other - RING_OTHER;
                                   ring_hits[c * capacity + counts[c]++] = {
                                       u, t, static_cast<int8_t>(-tz),
                                       static_cast<uint8_t>(band)};
                                 }
                               });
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
        const float u =
            span > 1.0e-6f ? hs::clamp((t - t0) / span, 0.0f, 1.0f) : 0.0f;
        const float h = u * u * (3.0f - 2.0f * u);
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
      for (size_t i = 1; i < ring_count; ++i) {
        const RingHit key = ring_hits[i];
        size_t j = i;
        while (j > 0 && key.u < ring_hits[j - 1].u) {
          ring_hits[j] = ring_hits[j - 1];
          --j;
        }
        ring_hits[j] = key;
      }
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
          const float frac =
              span > 1.0e-6f ? hs::clamp((u - u0) / span, 0.0f, 1.0f) : 0.0f;
          const float h = frac * frac * (3.0f - 2.0f * frac);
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

  /** @brief Join each pair of routed ports with a common tangent.
   * @param polygon Regular face containing the relaxed centerlines.
   * @param clearance Room for a ribbon along unrelated edges. */
  HS_FLASH_MEMBER void smooth_ports(const PolygonGeometry &polygon,
                                    float clearance) {
    // Subdivide the cubic Bezier at 2/3. Retain its first handle and
    // split point so the three available segments reproduce the port tangent.
    const auto round_end = [](FacePoint2D *p, int step, FacePoint2D tangent) {
      const auto a = p[0], c = p[2 * step], d = p[3 * step];
      const FacePoint2D b{a.x + tangent.x, a.y + tangent.y};
      p[step] = {a.x + (2.0f / 3.0f) * tangent.x,
                 a.y + (2.0f / 3.0f) * tangent.y};
      p[2 * step] = {(a.x + 6.0f * b.x + 12.0f * c.x + 8.0f * d.x) / 27.0f,
                     (a.y + 6.0f * b.y + 12.0f * c.y + 8.0f * d.y) / 27.0f};
    };
    const auto local = [](FacePoint2D a, FacePoint2D b, FacePoint2D n) {
      const float x = b.x - a.x, y = b.y - a.y;
      return FacePoint2D{x * n.x + y * n.y, x * n.y - y * n.x};
    };
    for (int b = 0; b < shape.bands; ++b) {
      const int incoming = shape.is_twisted() ? shape.bands - 1 - b : b;
      auto *a = canonical[b].points.data();
      auto *z =
          canonical[incoming].points.data() + canonical[incoming].segments;
      const auto n = polygon.normals[0],
                 m = polygon.normals[shape.skip_for(incoming)];
      const auto u = local(a[0], a[1], n), v = local(z[0], z[-1], m);
      // Unfold the other face at the port. Its edge direction and inward
      // normal both reverse, so the two inward chords have the same sign.
      float depth = 0.5f * (u.x + v.x);
      float along = 0.5f * (u.y + v.y);
      // Keep through strands clear of the next corner. Same-edge returns
      // need their original spacing to nest inside one another.
      if (shape.skip_for(incoming) != 0) {
        const float room =
            static_cast<float>(b + 1) / static_cast<float>(2 * shape.bands + 1);
        const float limit = fmaxf(0.0f, room - clearance);
        depth = fmaxf(1.5f * clearance, depth);
        along = hs::clamp(along, -limit, limit);
      }
      round_end(a, 1, {depth * n.x + along * n.y, depth * n.y - along * n.x});
      round_end(z, -1, {depth * m.x + along * m.y, depth * m.y - along * m.x});
    }
    for (int b = 0; b < shape.bands; ++b)
      canonical[b].compute_bounds();
  }

  /** @param polygon Polygon geometry.
   * @param outer Line half-width driving lateral 3D rope clearance. */
  HS_FLASH_MEMBER void prepare(const PolygonGeometry &polygon,
                               float outer = 0.0f) {
    ScratchScope keep_a(scratch_arena_a);
    relax_radius = outer;
    center_scale =
        shape.ornament() == KnotworkCenter::RING ? polygon.inradius : 0.0f;
    auto *orig = scratch_arena_a.allocate_n<RibbonPolyline>(MAX_BANDS);
    for (int b = 0; b < shape.bands; ++b) {
      orig[b] = shape.polyline(polygon, b);
      canonical[b] = orig[b];
    }

    auto *lines = scratch_arena_a.allocate_n<Lines>(1);
    fill_centerlines(polygon, *lines);
    const auto finish_centers = [&] {
      center_scale = polygon.inradius;
      while (!bake_z_from_lines(*lines, polygon)) {
        center_scale *= 0.961f;
        if (center_scale < 1e-4f) {
          center_scale = polygon.inradius;
          bake_z_from_lines(*lines, polygon);
          break;
        }
      }
    };
    if (outer <= 1.0e-5f) {
      finish_centers();
      return;
    }
    bake_z_from_lines(*lines, polygon);

    auto *next_canon = scratch_arena_a.allocate_n<RibbonPolyline>(MAX_BANDS);
    const float eff_r = outer * 0.85f;
    const float min_sep = eff_r * 2.05f;
    const float min_sep_sq = min_sep * min_sep;
    const float z_scale = eff_r * 1.15f;
    const float max_disp = fmaxf(0.06f, outer * 1.8f);
    const float max_disp_sq = max_disp * max_disp;
    const float clearance = shape.deformed()
                                ? fminf(1.12f * outer, 0.35f * polygon.inradius)
                                : eff_r * 0.6f;
    const int nseg = canonical[0].segments;
    const int total_strands = shape.sides * shape.bands;
    const float inv_nseg = 1.0f / static_cast<float>(nseg);
    const float ring_r = 0.55f * polygon.inradius;
    const bool has_ring = shape.ornament() == KnotworkCenter::RING;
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
        const float edge_limit =
            (shape.skip_for(b) == 0 ? eff_r * 0.6f : clearance) -
            polygon.inradius;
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
            float best_d2 = 1.0e18f;
            float best_cx = p.x;
            float best_cy = p.y;
            float best_t = 0.0f;
            for (int k = 0; k < oline.segments; ++k) {
              const FacePoint2D s0 = oline.points[k];
              const FacePoint2D s1 = oline.points[k + 1];
              const float abx = s1.x - s0.x;
              const float aby = s1.y - s0.y;
              const float l2 = abx * abx + aby * aby;
              float h =
                  l2 > 1.0e-12f
                      ? hs::clamp(((p.x - s0.x) * abx + (p.y - s0.y) * aby) /
                                      l2,
                                  0.0f, 1.0f)
                      : 0.0f;
              const float cx = s0.x + abx * h;
              const float cy = s0.y + aby * h;
              const float dx = p.x - cx;
              const float dy = p.y - cy;
              const float d2 = dx * dx + dy * dy;
              if (d2 < best_d2) {
                best_d2 = d2;
                best_cx = cx;
                best_cy = cy;
                best_t = (static_cast<float>(k) + h) * inv_nseg;
              }
            }
            if (best_d2 >= min_sep_sq || best_d2 <= 1.0e-10f)
              continue;
            const float z_other = sample_z(other % shape.bands, best_t);
            const float dz = (zi - z_other) * z_scale;
            const float d3_sq = best_d2 + dz * dz;
            if (d3_sq < min_sep_sq) {
              const float dxy = sqrtf(best_d2);
              const float d3 = sqrtf(d3_sq);
              const float push = (min_sep - d3) / dxy;
              fx += (p.x - best_cx) * push;
              fy += (p.y - best_cy) * push;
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
                const float dz = (zi - sample_ring_z(p, shape.sides)) * z_scale;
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
          for (int e = 0; e < shape.sides; ++e) {
            const auto &n = polygon.normals[e];
            const float d = nx * n.x + ny * n.y;
            if (d < edge_limit) {
              const float corr = edge_limit - d;
              nx += corr * n.x;
              ny += corr * n.y;
            }
          }
          next_canon[b].points[i] = {nx, ny};
        }
        next_canon[b].compute_bounds();
      }
      for (int b = 0; b < shape.bands; ++b)
        canonical[b] = next_canon[b];
      if (iter + 1 == iterations && shape.deformed())
        smooth_ports(polygon, clearance);
      fill_centerlines(polygon, *lines);
      if (iter + 1 == iterations)
        finish_centers();
      else
        bake_z_from_lines(*lines, polygon);
    }
  }
};

/** @brief Gnomonic frame common to all incident faces. */
struct VertexFrame {
  math::Vector axis; ///< Outward vertex direction.
  math::Vector x;    ///< Initial tangent.
  math::Vector y;    ///< Positive angular direction.
  float depth;       ///< Circumradius in edge units.

  /** @param table Solid geometry.
   * @param vertex Mesh vertex index. */
  HS_HOT_FLASH_MEMBER VertexFrame(const PolygonSolidTable &table, int vertex) {
    const auto owner = table.incident[vertex];
    const auto &face = table.faces[owner.face];
    const auto v =
        (*table.polygons)[face.sides - MIN_POLYGON_SIDES].vertices[owner.edge];
    axis = math::cross(face.ex, face.ey) +
           math::cross(face.ey, face.selector) * v.x +
           math::cross(face.selector, face.ex) * v.y;
    if (math::dot(axis, face.selector) < 0)
      axis = axis * -1.0f;
    axis = axis.normalized();
    const math::Vector pole =
        fabsf(axis.y) < 0.95f ? math::Vector{0, 1, 0} : math::Vector{1, 0, 0};
    x = math::cross(axis, pole).normalized();
    y = math::cross(axis, x);
    depth = face.ex.length();
  }

  /** @param dir Direction to project.
   * @return Tangent position in edge units. */
  HS_HOT_INLINE FacePoint2D project(math::Vector dir) const {
    const float k = depth / fmaxf(1e-6f, math::dot(dir, axis));
    return {math::dot(dir, x) * k, math::dot(dir, y) * k};
  }
};

/** @brief Ordered, alternating visits around a closed vertex ornament. */
struct VertexCrossings {
  /** @brief One visit by an oriented ribbon. */
  struct Visit {
    uint16_t t;      ///< Angular position in Q0.16 turns.
    uint16_t ribbon; ///< Global entry with vertex-over in bit 15.
  };
  std::array<Visit, 8> visits{}; ///< Cyclic crossings.
  uint16_t count = 0;            ///< Number of visits.

  /** @param t Normalized position.
   * @param ribbon Crossing strand.
   * @param over Whether the vertex loop passes over the ribbon.
   * @return False for unresolved contacts. */
  HS_FLASH_MEMBER bool insert(float t, int ribbon, bool over) {
    if (count == static_cast<int>(visits.size()))
      return false;
    const auto phase =
        static_cast<uint16_t>(static_cast<unsigned>(t * 65536.0f));
    int i = count;
    while (i > 0 && visits[i - 1].t > phase) {
      visits[i] = visits[i - 1];
      --i;
    }
    visits[i] = {phase, static_cast<uint16_t>(ribbon | (over ? 0x8000 : 0))};
    ++count;
    return true;
  }

  /** @param t Normalized position.
   * @param crossing Nearest crossing ribbon.
   * @return Smooth signed elevation. */
  HS_HOT_INLINE float sample(float t, int &crossing) const {
    if (!count)
      return 0;
    const float u = t * 65536.0f;
    int next = 0;
    while (next < count && visits[next].t < u)
      ++next;
    const auto &a = visits[next == 0 ? count - 1 : next - 1];
    const auto &b = visits[next == count ? 0 : next];
    const float lo = a.t - (next == 0 ? 65536.0f : 0.0f);
    const float hi = b.t + (next == count ? 65536.0f : 0.0f);
    crossing = (u - lo < hi - u ? a.ribbon : b.ribbon) & 0x7fff;
    const float v = (u - lo) / (hi - lo);
    return ((a.ribbon & 0x8000) ? 1.0f : -1.0f) *
           (1.0f - 2.0f * v * v * (3.0f - 2.0f * v));
  }
};

/** @brief Shared vertex centerlines and per-vertex crossing order. */
struct VertexWeave {
  std::array<VertexCrossings, PolygonSolidTable::MAX_VERTICES>
      crossings{};                  ///< Ordered knots.
  std::array<Ornament, 2> curves{}; ///< Loop and optional inner circle.
};

inline constexpr size_t MAX_WEAVES = 20; ///< Sum of distinct face sizes.

/** @brief Instance-local weave orders for concurrently prepared recipes. */
template <size_t Endpoints> struct FaceWeaveSlots {
  std::array<VertexWeave, Endpoints> vertices{}; ///< Endpoint vertex weaves.
  std::array<FaceWeave, Endpoints * MAX_WEAVES>
      weaves{}; ///< Complete cached orders.
  std::array<uint32_t, Endpoints * MAX_WEAVES> ticks{}; ///< LRU use timestamps.
  uint32_t clock = 0; ///< Monotonic access clock.

  /** @param shape Strand geometry.
   * @param polygon Regular polygon for the shape's side count.
   * @param outer Line half-width driving lateral 3D rope clearance.
   * @param keep Weaves reserved by another prepared recipe.
   * @return Cached 3D weave for this shape and radius. */
  HS_FLASH_MEMBER const FaceWeave &
  get(const RibbonShape &shape, const PolygonGeometry &polygon,
      float outer = 0.0f, std::span<const FaceWeave *const> keep = {}) {
    size_t victim = weaves.size();
    for (size_t i = 0; i < weaves.size(); ++i) {
      if (weaves[i].shape.sides != 0 && weaves[i].shape == shape &&
          weaves[i].relax_radius == outer) {
        ticks[i] = ++clock;
        return weaves[i];
      }
      if ((victim == weaves.size() || ticks[i] < ticks[victim]) &&
          std::find(keep.begin(), keep.end(), &weaves[i]) == keep.end())
        victim = i;
    }
    // no death case: each recipe can use at most MAX_WEAVES.
    HS_CHECK(victim != weaves.size(), "sphere knotwork: no free face weave");
    FaceWeave &weave = weaves[victim];
    ticks[victim] = ++clock;
    weave.reset();
    weave.shape = shape;
    weave.prepare(polygon, outer);
    return weave;
  }
};

using FaceWeaveCache = FaceWeaveSlots<2>; ///< Retained and incoming recipes.

/** @brief Exact topology key for cached global strand/class id tables. */
struct StrandIdKey {
  KnotworkSolid solid = KnotworkSolid::TETRAHEDRON; ///< Solid geometry.
  uint8_t bands = 0;                                ///< Strands per edge.
  KnotworkSymmetry symmetry = KnotworkSymmetry::SYMMETRIC; ///< Symmetry mode.
  KnotworkMotif motif = KnotworkMotif::PARALLEL;           ///< Band motif.
  uint8_t small_motif = 0;  ///< Override on smallest faces.
  uint8_t middle_motif = 0; ///< Override on intermediate faces.
  KnotworkCenter center = KnotworkCenter::AUTO;      ///< Center loop selection.
  KnotworkOutput output = KnotworkOutput::STRAND_ID; ///< Id mode.
  uint8_t vertex_curves = 0; ///< Independent curves per vertex.
  std::array<uint8_t, PolygonSolidTable::MAX_FACES>
      face_base_skip{}; ///< Per-face resolved base skip.

  constexpr bool operator==(const StrandIdKey &) const = default;
};

/** @brief Cached global strand-loop or topology-class ids for one weave. */
struct StrandIdTable {
  StrandIdKey key{};  ///< Parameter and per-face skip key.
  bool ready = false; ///< Whether this slot is populated.
  std::array<uint16_t, MAX_GLOBAL_STRANDS>
      strand_ids{}; ///< Id per (face_he_offset + s) * bands + b.
  std::array<uint16_t, PolygonSolidTable::MAX_FACES>
      ring_ids{};         ///< Id of each face's first center curve.
  uint16_t id_count = 0;  ///< Distinct ids in this table.
  float inv_denom = 0.0f; ///< 1 / (id_count - 1), or 0 when single id.

  /** @param table Solid connectivity.
   * @param face Source face.
   * @param shape Local routing.
   * @param side Starting edge.
   * @param band Starting band.
   * @return Global index after crossing the exit edge. */
  static HS_FLASH_MEMBER int successor(const PolygonSolidTable &table, int face,
                                       const RibbonShape &shape, int side,
                                       int band) {
    const int edge = (side + shape.skip_for(band)) % shape.sides;
    const auto twin = table.twins[table.face_he_offset[face] + edge];
    const int next_band = shape.is_twisted() ? shape.bands - 1 - band : band;
    return (table.face_he_offset[twin.face] + twin.edge) * shape.bands +
           next_band;
  }
};

/** @brief Traces global closed loops and assigns STRAND_ID or TOPOLOGY_ID.
 * @param key Exact topology key.
 * @param table Solid connectivity table.
 * @param weaves Prepared per-weave crossing tables.
 * @param face_weave Face-to-weave map.
 * @param out Destination id table populated in place. */
inline HS_FLASH_MEMBER void build_strand_id_table(
    const StrandIdKey &key, const PolygonSolidTable &table,
    const std::array<const FaceWeave *, MAX_WEAVES> &weaves,
    const std::array<uint8_t, PolygonSolidTable::MAX_FACES> &face_weave,
    StrandIdTable &out) {
  const int bands = static_cast<int>(key.bands);
  const auto has_center = [&](int f) HS_FLASH_INLINE {
    return weaves[face_weave[f]]->shape.ornament() != KnotworkCenter::NONE;
  };
  bool has_rings = false;
  for (uint8_t f = 0; f < table.face_count; ++f)
    has_rings |= has_center(f);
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
      const RibbonShape &shape = weaves[face_weave[f]]->shape;
      const int sides = shape.sides;
      const int skip = shape.skip_for(b);
      const int sym_band = shape.is_twisted() ? std::min(b, bands - 1 - b) : b;
      const uint32_t polar_tag =
          zonal ? static_cast<uint32_t>(table.faces[f].polar_q) : 0u;
      const uint32_t token =
          static_cast<uint32_t>(sides) | (static_cast<uint32_t>(skip) << 5) |
          (static_cast<uint32_t>(sym_band) << 10) | (polar_tag << 14);
      step_acc += MeshOps::fmix32(token);
      ++length;

      cur = StrandIdTable::successor(table, f, shape, s, b);
    } while (cur != start);

    base_hash[num_loops] =
        MeshOps::fmix32((length << 1) ^ (step_acc * 0x9E3779B1u));
    ++num_loops;
  }

  if (has_rings) {
    for (uint8_t f = 0; f < table.face_count; ++f) {
      if (!has_center(f))
        continue;
      ring_loop[f] = num_loops;
      const RibbonShape &shape = weaves[face_weave[f]]->shape;
      const uint32_t polar_tag =
          zonal ? static_cast<uint32_t>(table.faces[f].polar_q) : 0u;
      const uint32_t token = 1u | (static_cast<uint32_t>(shape.sides) << 1) |
                             (static_cast<uint32_t>(shape.base_skip) << 6) |
                             (polar_tag << 12);
      base_hash[num_loops] = MeshOps::fmix32(token ^ 0xA5A50001u);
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
        face_acc += MeshOps::fmix32(base_hash[loop]);
      }
    }
    if (has_center(f))
      face_acc += MeshOps::fmix32(base_hash[ring_loop[f]]);

    for (uint8_t s = 0; s < sides; ++s) {
      for (int b = 0; b < bands; ++b) {
        const uint16_t loop = loop_of[(static_cast<size_t>(base) + s) *
                                          static_cast<size_t>(bands) +
                                      static_cast<size_t>(b)];
        neighbor_acc[loop] += face_acc - MeshOps::fmix32(base_hash[loop]);
      }
    }
    if (has_center(f)) {
      const uint16_t loop = ring_loop[f];
      neighbor_acc[loop] += face_acc - MeshOps::fmix32(base_hash[loop]);
    }
  }

  for (uint16_t loop = 0; loop < num_loops; ++loop) {
    final_hash[loop] =
        MeshOps::fmix32(base_hash[loop] ^ (neighbor_acc[loop] * 0x85EBCA6Bu));
  }

  uint16_t *order = scratch_arena_a.allocate_n<uint16_t>(num_loops);
  uint16_t *loop_value = scratch_arena_a.allocate_n<uint16_t>(num_loops);
  for (uint16_t loop = 0; loop < num_loops; ++loop)
    order[loop] = loop;
  constexpr uint16_t GAPS[] = {701, 301, 132, 57, 23, 10, 4, 1};
  for (uint16_t gap : GAPS) {
    for (uint16_t i = gap; i < num_loops; ++i) {
      const uint16_t key_loop = order[i];
      const uint32_t key_hash = final_hash[key_loop];
      uint16_t j = i;
      while (j >= gap) {
        const uint16_t prev = order[j - gap];
        const uint32_t prev_hash = final_hash[prev];
        if (prev_hash > key_hash || (prev_hash == key_hash && prev < key_loop))
          break;
        order[j] = prev;
        j = static_cast<uint16_t>(j - gap);
      }
      order[j] = key_loop;
    }
  }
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
    id_count =
        num_loops +
        (key.center == KnotworkCenter::CONCENTRIC ? table.face_count : 0) +
        table.vertex_count * key.vertex_curves;
  }

  out.key = key;
  for (size_t i = 0; i < total_strands; ++i)
    out.strand_ids[i] = loop_value[loop_of[i]];
  if (has_rings) {
    for (uint8_t f = 0; f < table.face_count; ++f)
      if (has_center(f))
        out.ring_ids[f] = loop_value[ring_loop[f]];
  }
  out.id_count = id_count;
  out.inv_denom = id_count > 1 ? 1.0f / static_cast<float>(id_count - 1) : 0.0f;
  out.ready = true;
}

/** @brief Instance-local LRU cache of global strand/topology id tables. */
struct StrandIdCache {
  static constexpr size_t SLOTS = 2; ///< Concurrent prepared endpoints.

  std::array<StrandIdTable, SLOTS> entries{}; ///< Cached id tables.
  std::array<uint32_t, SLOTS> ticks{};        ///< LRU use timestamps.
  uint32_t clock = 0;                         ///< Monotonic access clock.

  /** @param key Exact topology key.
   * @param table Solid connectivity table.
   * @param weaves Prepared per-weave crossing tables.
   * @param face_weave Face-to-weave map.
   * @param keep Id table reserved by another prepared recipe.
   * @return Pointer to an immutable cached id table. */
  HS_FLASH_MEMBER const StrandIdTable *
  get(const StrandIdKey &key, const PolygonSolidTable &table,
      const std::array<const FaceWeave *, MAX_WEAVES> &weaves,
      const std::array<uint8_t, PolygonSolidTable::MAX_FACES> &face_weave,
      const StrandIdTable *keep = nullptr) {
    size_t victim = keep == &entries.front() ? 1 : 0;
    for (size_t i = 0; i < SLOTS; ++i) {
      if (entries[i].ready && entries[i].key == key) {
        ticks[i] = ++clock;
        return &entries[i];
      }
      if (&entries[i] != keep && ticks[i] < ticks[victim])
        victim = i;
    }
    StrandIdTable &slot = entries[victim];
    ticks[victim] = ++clock;
    build_strand_id_table(key, table, weaves, face_weave, slot);
    return &slot;
  }
};
inline constexpr size_t MAX_SECTOR_SEGS =
    180; ///< Sector-0 segment budget before full-scan fallback.
#if defined(ARDUINO)
inline constexpr size_t MAX_CELL_REFS = 1280; ///< Shipping grid capacity.
#else
inline constexpr size_t MAX_CELL_REFS = 1600; ///< Workbench grid capacity.
#endif

/** @brief Hot normal and strand metadata for a Sector-0 great-circle arc. */
struct SectorSegHot {
  math::Vector normal; ///< Great-circle unit normal.
  uint8_t strand;      ///< Local strand index (s * bands + b) for grouping.
  uint8_t s_local;     ///< Local side index in [0, sides).
  uint8_t band;        ///< Band index in [0, bands).
  uint8_t seg_idx;     ///< Segment index along the strand.
};

/** @brief Precomputed 8x8 Sector-0 per-segment CSR grid for one weave shape. */
struct PrecomputedGrid {
  SectorSegHot hot[MAX_SECTOR_SEGS]{}; ///< Hot arc normals and strand metadata.
  math::SphericalArcCaps caps[MAX_SECTOR_SEGS]{}; ///< Endpoint cap tangents.
  uint16_t cell_offsets[65]{};        ///< CSR offsets for 8x8 cells.
  uint8_t cell_refs[MAX_CELL_REFS]{}; ///< Segment indices grouped by strand.
  float grid_min_x = 0.0f;            ///< Sector-0 grid origin x.
  float grid_min_y = 0.0f;            ///< Sector-0 grid origin y.
  float grid_inv_dx = 1.0f;           ///< 8 / Sector-0 grid width.
  float grid_inv_dy = 1.0f;           ///< 8 / Sector-0 grid height.
  float t_step = 0.2f;                ///< 1 / seg_count.
  bool grid_valid = false;            ///< Whether the segment grid fits.
};

/**
 * @brief Builds the conservative 8x8 Sector-0 per-segment CSR grid.
 * @param grid Output sector grid to populate.
 * @param weave Prepared 3D face weave holding relaxed canonical centerlines.
 * @param polygon Canonical face polygon geometry.
 * @param shadow_angle Maximum spherical distance in radians with nonzero weight.
 * @param h_over_edge Face plane height divided by edge length.
 */
inline HS_FLASH_MEMBER void build_sector_grid(PrecomputedGrid &grid,
                                              const FaceWeave &weave,
                                              const PolygonGeometry &polygon,
                                              float shadow_angle,
                                              float h_over_edge) {
  grid.grid_valid = false;
  const RibbonShape &shape = weave.shape;
  const int sides = shape.sides;
  const int bands = shape.bands;
  const auto &canonical = weave.canonical;
  const int nseg = canonical[0].segments;
  grid.t_step = 1.0f / static_cast<float>(nseg);

  const FacePoint2D v0 = polygon.vertices[0];
  const FacePoint2D v1 = polygon.vertices[1];
  const float min_x = fminf(0.0f, v1.x) - 1.0e-3f;
  const float max_x = v0.x + 1.0e-3f;
  const float min_y = -1.0e-3f;
  const float max_y = v1.y + 1.0e-3f;
  const float cell_dx = (max_x - min_x) * 0.125f;
  const float cell_dy = (max_y - min_y) * 0.125f;
  grid.grid_min_x = min_x;
  grid.grid_min_y = min_y;
  grid.grid_inv_dx = 1.0f / cell_dx;
  grid.grid_inv_dy = 1.0f / cell_dy;

  // Sampling folds every query into the triangle (origin, v0, v1).
  uint64_t sector_cells = 0;
  math::Vector cell_u[64]{};
  float cell_reach_sq[64]{};
  const auto normal = polygon.normals[0];
  for (int cy = 0; cy < 8; ++cy) {
    const float y = min_y + static_cast<float>(cy) * cell_dy;
    const float y_hi = y + cell_dy;
    const float qy = y + 0.5f * cell_dy;
    for (int cx = 0; cx < 8; ++cx) {
      const float x = min_x + static_cast<float>(cx) * cell_dx;
      const float upper = polygon.inradius + normal.x * x + normal.y * y;
      const float left = v1.y * (x + cell_dx) - v1.x * (v1.x < 0.0f ? y_hi : y);
      if (upper >= -1.0e-4f && left >= -1.0e-4f) {
        const int cell = (cy << 3) | cx;
        sector_cells |= uint64_t{1} << cell;
        const float x_hi = x + cell_dx;
        const float qx = x + 0.5f * cell_dx;
        const math::Vector center = math::gnomonic_lift(qx, qy, h_over_edge);
        cell_u[cell] = center;
        const FacePoint2D corners[4] = {
            {x, y}, {x_hi, y}, {x, y_hi}, {x_hi, y_hi}};
        float cos_min = 1.0f;
        for (int c = 0; c < 4; ++c) {
          const math::Vector corner =
              math::gnomonic_lift(corners[c].x, corners[c].y, h_over_edge);
          const float dot_val = math::dot(center, corner);
          if (dot_val < cos_min)
            cos_min = dot_val;
        }
        const float cell_angle = acosf(hs::clamp(cos_min, -1.0f, 1.0f));
        const float total = cell_angle + shadow_angle;
        if (total >= 0.5f * math::PI_F) {
          cell_reach_sq[cell] = 1.01f;
        } else {
          const float s = sinf(total);
          cell_reach_sq[cell] = s * s;
        }
      }
    }
  }

  size_t seg_total = 0;
  uint8_t cell_counts[64]{};
  ScratchScope keep_a(scratch_arena_a);
  uint64_t *seg_cell_mask =
      scratch_arena_a.allocate_n<uint64_t>(MAX_SECTOR_SEGS);
  std::fill_n(seg_cell_mask, MAX_SECTOR_SEGS, uint64_t{0});

  for (int s = 0; s < sides; ++s) {
    const auto rot = polygon.rotations[s];
    for (int b = 0; b < bands; ++b) {
      math::Vector su[MAX_STRAND_SEGMENTS + 1];
      for (int k = 0; k <= nseg; ++k) {
        const FacePoint2D p = canonical[b].points[k];
        su[k] = math::gnomonic_lift(p.x * rot.x - p.y * rot.y,
                                    p.x * rot.y + p.y * rot.x, h_over_edge);
      }
      for (int k = 0; k < nseg; ++k) {
        const math::SphericalArc arc =
            math::make_spherical_arc(su[k], su[k + 1]);
        uint64_t cmask = 0ull;
        uint64_t tmp = sector_cells;
        while (tmp != 0ull) {
          const int cell = __builtin_ctzll(tmp);
          tmp &= tmp - 1ull;
          float h_tmp = 0.0f;
          if (math::spherical_arc_sin_dist_sq(cell_u[cell], arc, h_tmp) <=
              cell_reach_sq[cell])
            cmask |= (1ull << cell);
        }
        if (cmask == 0ull)
          continue;
        if (seg_total >= MAX_SECTOR_SEGS)
          return;
        grid.hot[seg_total] = {arc.normal, static_cast<uint8_t>(s * bands + b),
                               static_cast<uint8_t>(s), static_cast<uint8_t>(b),
                               static_cast<uint8_t>(k)};
        grid.caps[seg_total] = arc.caps;
        seg_cell_mask[seg_total] = cmask;
        tmp = cmask;
        while (tmp != 0ull) {
          const int cell = __builtin_ctzll(tmp);
          tmp &= tmp - 1ull;
          ++cell_counts[cell];
        }
        ++seg_total;
      }
    }
  }

  uint16_t total_refs = 0;
  for (int c = 0; c < 64; ++c) {
    grid.cell_offsets[c] = total_refs;
    total_refs = static_cast<uint16_t>(total_refs + cell_counts[c]);
  }
  grid.cell_offsets[64] = total_refs;
  if (total_refs > MAX_CELL_REFS)
    return;

  uint16_t write_pos[64];
  for (int c = 0; c < 64; ++c)
    write_pos[c] = grid.cell_offsets[c];
  for (size_t i = 0; i < seg_total; ++i) {
    uint64_t tmp = seg_cell_mask[i];
    while (tmp != 0ull) {
      const int cell = __builtin_ctzll(tmp);
      tmp &= tmp - 1ull;
      grid.cell_refs[write_pos[cell]++] = static_cast<uint8_t>(i);
    }
  }
  grid.grid_valid = true;
}

/** @brief Instance-local LRU cache of Sector-0 segment grids. */
struct SectorGridCache {
  static constexpr size_t SLOTS = 4; ///< Active face-weave grid slots.

  /** @brief Key identifying one Sector-0 grid build. */
  struct Key {
    RibbonShape shape{};       ///< Strand geometry.
    float relax_radius = 0.0f; ///< Physical warp half-width.
    float shadow_limit = 0.0f; ///< Padded strand query distance.
    float h_over_edge = 0.0f;  ///< Face height divided by edge length.
    bool valid = false;        ///< Whether this slot is populated.
    constexpr bool operator==(const Key &) const = default;
  };

  /** @brief One cached Sector-0 grid entry and LRU timestamp. */
  struct Slot {
    Key key{};              ///< Geometry key.
    uint32_t tick = 0;      ///< Last-use clock tick.
    PrecomputedGrid grid{}; ///< Precomputed Sector-0 segment CSR grid.
  };

  std::array<Slot, SLOTS> slots{}; ///< Cached Sector-0 segment grids.
  uint32_t clock = 0;              ///< Monotonic access clock.

  /** @param weave Prepared 3D face weave holding relaxed canonical centerlines.
   * @param polygon Regular polygon for the shape's side count.
   * @param shadow_limit Maximum relevant spherical sine distance.
   * @param shadow_angle Maximum spherical distance in radians.
   * @param h_over_edge Face plane height divided by edge length.
   * @param keep Grids reserved by another prepared recipe.
   * @param acquired Grids acquired for the recipe under construction.
   * @return Cached grid or nullptr if all slots are reserved. */
  HS_FLASH_MEMBER const PrecomputedGrid *
  get(const FaceWeave &weave, const PolygonGeometry &polygon,
      float shadow_limit, float shadow_angle, float h_over_edge,
      std::span<const PrecomputedGrid *const> keep,
      std::span<const PrecomputedGrid *const> acquired) {
    const Key key{weave.shape, weave.relax_radius, shadow_limit, h_over_edge,
                  true};
    size_t victim = SLOTS;
    for (size_t i = 0; i < SLOTS; ++i) {
      if (slots[i].key == key) {
        slots[i].tick = ++clock;
        return &slots[i].grid;
      }
      if ((victim == SLOTS || slots[i].tick < slots[victim].tick) &&
          std::find(keep.begin(), keep.end(), &slots[i].grid) == keep.end() &&
          std::find(acquired.begin(), acquired.end(), &slots[i].grid) ==
              acquired.end())
        victim = i;
    }
    if (victim == SLOTS)
      return nullptr;
    Slot &dst = slots[victim];
    dst.key = key;
    dst.tick = ++clock;
    build_sector_grid(dst.grid, weave, polygon, shadow_angle, h_over_edge);
    return &dst.grid;
  }
};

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
    float value;                 ///< Foreground field value in [0, 1].
    float coverage;              ///< Foreground alpha coverage in [0, 1].
    float under_value = 0.0f;    ///< Underlay field value in [0, 1].
    float under_coverage = 0.0f; ///< Underlay alpha coverage in [0, 1].
  };

  /** @brief Immutable prepared knotwork controls. */
  struct Prepared {
    const PolygonSolidTable *table = nullptr; ///< Cached solid face frames.
    const knotwork_detail::StrandIdTable *strand_ids =
        nullptr;                       ///< Global strand/topology ids.
    float inner = 0.06f;               ///< Inward alpha fade start.
    float outer = 0.11f;               ///< Ribbon half-width.
    float inv_outer = 9.09f;           ///< Reciprocal ribbon half-width.
    float span = 0.0715f;              ///< Underpass shadow ramp width.
    float inv_span = 13.986f;          ///< Reciprocal shadow ramp width.
    float shadow_limit = 0.165f;       ///< Max relevant strand distance.
    float shadow_limit_sq = 0.027225f; ///< Squared shadow limit.
    float shadow_angle = 0.166f;       ///< Max spherical distance in radians.
    float vertex_max_outer = 0.061f;   ///< Vertex ornament half-width cap.
    float vertex_cull_cos = 0.0f;      ///< Cosine threshold for vertex cull.
    KnotworkProfile profile = KnotworkProfile::SOLID; ///< Ribbon profile style.
    KnotworkOutput output = KnotworkOutput::RIBBONS;  ///< Scalar output.
    KnotworkMaterial material = KnotworkMaterial::PLAIN; ///< Palette finish.
    KnotworkVertex vertex = KnotworkVertex::NONE;        ///< Vertex ornament.
    bool has_deformed = false; ///< Whether any weave has deformed chords.
    const knotwork_detail::VertexWeave *vertex_weave =
        nullptr;         ///< Shared vertex curves.
    float border = 0.0f; ///< Fraction of the ribbon width reserved for edging.
    /// Crossing tables indexed by face weave (borrowed from FaceWeaveCache).
    std::array<const knotwork_detail::FaceWeave *, knotwork_detail::MAX_WEAVES>
        weaves{};
    /// Cached Sector-0 grids indexed by weave, null for full-scan weaves.
    std::array<const knotwork_detail::PrecomputedGrid *,
               knotwork_detail::MAX_WEAVES>
        grids{};
    /// Index of each face's weave.
    std::array<uint8_t, PolygonSolidTable::MAX_FACES> face_weave{};

    /** @return Curves per vertex. */
    HS_HOT_INLINE int vertex_count() const {
      return vertex == KnotworkVertex::MEDALLION
                 ? 2
                 : vertex != KnotworkVertex::NONE;
    }

    /** @param dst Destination for vertex crossing lists.
     * @param scale Curve radius adjustment.
     * @return Whether every contact is resolved. */
    HS_FLASH_MEMBER bool build_vertices(knotwork_detail::VertexWeave &dst,
                                        float scale) const {
      using namespace knotwork_detail;
      ScratchScope scope(scratch_arena_a);
      auto *lines = scratch_arena_a.allocate_n<FaceWeave::Lines>(1);
      const float depth = table->faces.front().ex.length();
      const auto radius = [&](float f) HS_FLASH_INLINE {
        return depth * tanf(f * table->edge_arc) * scale;
      };
      dst.curves[0] =
          vertex == KnotworkVertex::TREFOIL
              ? Ornament{radius(0.18f), depth, 3, radius(0.061f), 8}
              : Ornament{
                    radius(vertex == KnotworkVertex::MEDALLION ? 0.24f : 0.20f),
                    depth};
      dst.curves[1] = {radius(0.043f), depth};
      const auto &curve = dst.curves[0];
      const float bound = curve.radius + curve.amplitude;
      for (int v = 0; v < table->vertex_count; ++v) {
        const VertexFrame frame(*table, v);
        auto &crossings = dst.crossings[v];
        crossings.count = 0;
        auto corner = table->incident[v];
        do {
          const auto &face = table->faces[corner.face];
          const auto &weave = *weaves[face_weave[corner.face]];
          const auto &polygon =
              (*table->polygons)[face.sides - MIN_POLYGON_SIDES];
          const auto vertex_point = polygon.vertices[corner.edge];
          const auto a = math::cross(face.ex, face.ey);
          const auto b = math::cross(face.ey, face.selector);
          const auto c = math::cross(face.selector, face.ex);
          const float sign = math::dot(a, face.selector) > 0 ? 1.0f : -1.0f;
          const auto ray = [&](FacePoint2D p) HS_FLASH_INLINE {
            return (a + b * p.x + c * p.y) * sign;
          };
          for (int side = 0; side < face.sides; ++side) {
            const auto rot = polygon.rotations[side];
            const FacePoint2D local{
                vertex_point.x * rot.x + vertex_point.y * rot.y,
                vertex_point.y * rot.x - vertex_point.x * rot.y};
            for (int band = 0; band < weave.shape.bands; ++band) {
              const auto &line = weave.canonical[band];
              if (line.outside(local, 2 * bound))
                continue;
              const int index = (table->face_he_offset[corner.face] + side) *
                                    weave.shape.bands +
                                band;
              const auto lift = [&](FacePoint2D p) HS_FLASH_INLINE {
                return ray(
                    {p.x * rot.x - p.y * rot.y, p.x * rot.y + p.y * rot.x});
              };
              auto previous = lift(line.points[0]);
              auto p = frame.project(previous);
              for (int i = 1; i <= line.segments; ++i) {
                const auto current = lift(line.points[i]);
                const auto q = frame.project(current);
                float t;
                const float d = dist_segment_squared({}, p, q, t);
                if (vertex == KnotworkVertex::MEDALLION &&
                    d <= dst.curves[1].radius * dst.curves[1].radius)
                  return false;
                if (d <= bound * bound) {
                  bool valid = true;
                  const auto record = [&](float h) HS_FLASH_MEMBER {
                    const auto along = [&](float t) {
                      return FacePoint2D{p.x + (q.x - p.x) * t,
                                         p.y + (q.y - p.y) * t};
                    };
                    const auto hit = curve.nearest(along(h));
                    if (h < 1e-5f || h > 1.0f - 1e-5f) {
                      valid = false;
                      return;
                    }
                    // A new closed contour reverses the checkerboard inside it.
                    const bool inside = curve.nearest(along(h - 1e-5f)).inside;
                    bool ribbon_over = ((band & 1) == 0) != inside;
                    const float x = h * math::dot(previous, frame.axis);
                    const float y = (1 - h) * math::dot(current, frame.axis);
                    const float position =
                        (i - 1 + x / (x + y)) / line.segments;
                    weave.fill_centerlines(polygon, *lines);
                    weave.visit_crossings(
                        *lines, polygon, band,
                        [&](float t, float, float, int, bool) {
                          if (fabsf(t - position) < 1e-5f)
                            valid = false;
                          if (t < position)
                            ribbon_over = !ribbon_over;
                        });
                    if (!crossings.insert(hit.t, index, !ribbon_over))
                      valid = false;
                  };
                  if (!curve.intersect(p, q, record) || !valid)
                    return false;
                }
                p = q;
                previous = current;
              }
            }
          }
          const auto twin =
              table->twins[table->face_he_offset[corner.face] + corner.edge];
          corner = {twin.face,
                    static_cast<uint8_t>((twin.edge + 1) %
                                         table->faces[twin.face].sides)};
        } while (corner.face != table->incident[v].face);
        if (crossings.count % 2)
          return false;
        for (int i = 0; i < crossings.count; ++i) {
          const auto &a = crossings.visits[i];
          const auto &b = crossings.visits[(i + 1) % crossings.count];
          if (static_cast<uint16_t>(b.t - a.t) < 8 ||
              ((a.ribbon ^ b.ribbon) & 0x8000) == 0)
            return false;
        }
      }
      return true;
    }

    /** @brief Constructs default prepared controls. */
    Prepared() = default;
    /** @brief Validates and prepares knotwork controls backed by caller caches.
     * @param params Passive knotwork controls.
     * @param crossings Instance-owned crossing cache.
     * @param solids Instance-owned polyhedron table cache.
     * @param grid_cache Optional instance-owned Sector-0 segment grid cache.
     * @param id_cache Optional instance-owned global strand/topology id cache. */
    template <size_t Endpoints>
    HS_FLASH_MEMBER
    Prepared(const Params &params,
             knotwork_detail::FaceWeaveSlots<Endpoints> &crossings,
             knotwork_detail::PolygonSolidCache &solids,
             knotwork_detail::SectorGridCache *grid_cache = nullptr,
             knotwork_detail::StrandIdCache *id_cache = nullptr) {
      reset(params, crossings, solids, grid_cache, id_cache);
    }

    /** @brief Resets and prepares knotwork controls in place.
     * @param params Passive knotwork controls.
     * @param crossings Instance-owned crossing cache.
     * @param solids Instance-owned polyhedron table cache.
     * @param grid_cache Optional instance-owned Sector-0 segment grid cache.
     * @param id_cache Optional instance-owned global strand/topology id cache.
     * @param keep Another prepared recipe borrowing from the same caches. */
    template <size_t Endpoints>
    HS_FLASH_MEMBER void
    reset(const Params &params,
          knotwork_detail::FaceWeaveSlots<Endpoints> &crossings,
          knotwork_detail::PolygonSolidCache &solids,
          knotwork_detail::SectorGridCache *grid_cache = nullptr,
          knotwork_detail::StrandIdCache *id_cache = nullptr,
          const Prepared *keep = nullptr) {
      using namespace knotwork_detail;
      HS_CHECK(valid(params), "sphere knotwork: invalid parameters");
      weaves = {};
      grids = {};
      face_weave = {};
      strand_ids = nullptr;
      const auto solid = static_cast<KnotworkSolid>(params.solid);
      table = solids.get(solid, keep ? keep->table : nullptr);
      const uint32_t seed = static_cast<uint32_t>(lroundf(params.seed));
      const int bands = static_cast<int>(params.ports) + 1;
      const int ports = bands * 2;
      const float width_scale = 3.0f / static_cast<float>(ports + 1);
      const float relax_outer = params.line_thickness * width_scale;
      const float outer_rad =
          fminf(relax_outer * table->edge_arc, 0.45f * math::PI_F);
      const float inner_rad =
          fmaxf(0.0f, (params.line_thickness - params.line_softness) *
                          width_scale * table->edge_arc);
      outer = sinf(outer_rad);
      inner = sinf(fminf(inner_rad, outer_rad));
      inv_outer = outer > 1.0e-4f ? 1.0f / outer : 0.0f;
      material = static_cast<KnotworkMaterial>(params.material);
      vertex = static_cast<KnotworkVertex>(params.vertex);
      border = params.border;
      profile = static_cast<KnotworkProfile>(params.profile);
      output = static_cast<KnotworkOutput>(params.output);
      const float max_outer = (profile == KnotworkProfile::CALLIGRAPHIC ||
                               profile == KnotworkProfile::BEADED)
                                  ? outer * 1.12f
                                  : outer;
      span = fmaxf(0.01f * table->edge_arc, max_outer * 0.65f);
      inv_span = 1.0f / span;
      shadow_limit = fminf(max_outer * 0.85f + span, 0.99f);
      shadow_limit_sq = shadow_limit * shadow_limit;
      shadow_angle = asinf(shadow_limit);
      vertex_max_outer =
          sinf(fminf(0.061f * table->edge_arc, 0.45f * math::PI_F));
      vertex_cull_cos =
          cosf(fminf(0.32f * table->edge_arc + shadow_angle, math::PI_F));
      has_deformed = false;

      const auto symmetry = static_cast<KnotworkSymmetry>(params.symmetry);
      std::array<std::array<uint8_t, MAX_POLYGON_SIDES>,
                 MAX_POLYGON_SIDES - MIN_POLYGON_SIDES + 1>
          shape_ids{};
      StrandIdKey id_key{};
      id_key.solid = solid;
      id_key.bands = static_cast<uint8_t>(bands);
      id_key.symmetry = symmetry;
      id_key.motif = static_cast<KnotworkMotif>(params.motif);
      id_key.small_motif = params.small_motif;
      id_key.middle_motif = params.middle_motif;
      id_key.center = static_cast<KnotworkCenter>(params.center);
      id_key.output = output;
      if (output == KnotworkOutput::STRAND_ID)
        id_key.vertex_curves = static_cast<uint8_t>(vertex_count());

      const auto keep_weaves =
          keep ? std::span<const FaceWeave *const>{keep->weaves}
               : std::span<const FaceWeave *const>{};
      if (crossings.clock > UINT32_MAX - MAX_WEAVES) {
        const auto ticks = crossings.ticks;
        crossings.clock = 0;
        for (size_t i = 0; i < ticks.size(); ++i) {
          if (ticks[i] == 0)
            continue;
          uint32_t rank = 1;
          for (uint32_t tick : ticks)
            rank += tick != 0 && tick < ticks[i];
          crossings.ticks[i] = rank;
          ++crossings.clock;
        }
      }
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
          const auto resolve = [&](uint8_t base, uint8_t small,
                                   uint8_t middle) HS_FLASH_INLINE {
            if (sides == table->max_sides)
              return base;
            const uint8_t choice = sides == table->min_sides ? small : middle;
            return choice ? static_cast<uint8_t>(choice - 1) : base;
          };
          const auto motif = static_cast<KnotworkMotif>(
              resolve(params.motif, params.small_motif, params.middle_motif));
          const auto curve = static_cast<KnotworkCurve>(
              resolve(params.curve, params.small_curve, params.middle_curve));
          float base_pull = 0.36f;
          if (curve == KnotworkCurve::ISLAMIC)
            base_pull = 0.16f;
          else if (curve == KnotworkCurve::BAROQUE)
            base_pull = 0.56f;
          else if (curve == KnotworkCurve::GIRIH)
            base_pull = 0.24f;
          else if (curve == KnotworkCurve::OGEE)
            base_pull = 0.36f;
          else if (curve == KnotworkCurve::GOTHIC)
            base_pull = 0.34f;
          else if (curve == KnotworkCurve::CLOVER)
            base_pull = 0.44f;
          const float corner_pull = hs::clamp(base_pull + 0.08f, 0.16f, 0.62f);

          const RibbonShape shape = {
              hs::clamp(base_pull - 0.04f * order_frac, 0.12f, 0.62f),
              corner_pull,
              static_cast<uint8_t>(sides),
              static_cast<uint8_t>(bands),
              static_cast<uint8_t>(skip),
              curve,
              motif,
              id_key.center,
              table->faces[f].ex.length() / table->faces[f].selector.length()};
          const auto &polygon = (*table->polygons)[sides - MIN_POLYGON_SIDES];
          weaves[next] =
              &crossings.get(shape, polygon, relax_outer, keep_weaves);
          has_deformed |= weaves[next]->shape.deformed();
          id = ++next;
        }
        face_weave[f] = id - 1;
        id_key.face_base_skip[f] = weaves[face_weave[f]]->shape.base_skip;
      }

      vertex_weave = nullptr;
      if (vertex_count() > 0) {
        auto &dst =
            crossings
                .vertices[Endpoints > 1 && keep &&
                          keep->vertex_weave == &crossings.vertices.front()];
        float scale = 1.0f;
        while (!build_vertices(dst, scale)) {
          scale *= 0.92f;
          // no death case: the centerlines leave an open neighborhood of each vertex.
          HS_CHECK(scale > 1e-5f,
                   "sphere knotwork: unresolved vertex crossings");
        }
        vertex_weave = &dst;
      }
      if (output == KnotworkOutput::STRAND_ID ||
          output == KnotworkOutput::TOPOLOGY_ID) {
        HS_CHECK(id_cache != nullptr,
                 "sphere knotwork: missing strand id cache");
        strand_ids = id_cache->get(id_key, *table, weaves, face_weave,
                                   keep ? keep->strand_ids : nullptr);
      }
      if (grid_cache != nullptr && next <= SectorGridCache::SLOTS) {
        using GridPointers = std::span<const PrecomputedGrid *const>;
        const auto keep_grids =
            keep ? GridPointers{keep->grids}.first(SectorGridCache::SLOTS)
                 : GridPointers{};
        for (uint8_t w = 0; w < next; ++w) {
          const int side_k = weaves[w]->shape.sides - MIN_POLYGON_SIDES;
          const auto &polygon = (*table->polygons)[side_k];
          grids[w] =
              grid_cache->get(*weaves[w], polygon, shadow_limit, shadow_angle,
                              table->side_h_over_edge[side_k], keep_grids,
                              GridPointers{grids}.first(w));
        }
      }
    }
  };

  using SegmentLengths = knotwork_detail::SegmentLengths; ///< Canonical metric.
  /** @brief Strand registers for a hit on the oriented centerline. */
  struct Strand {
    float progress; ///< Whole-loop fraction.
    float distance; ///< Source radians.
    float piece;    ///< Table entry.
    float loop;     ///< Stable loop key.
  };

  /** @brief Measured circumference of a nonempty loop. */
  struct Loop {
    float length = 0; ///< Source radians.

    /** @param radians Measured circumference. */
    HS_FLASH_MEMBER void set(float radians) {
      // no death case: every admitted curve has at least two distinct points.
      HS_CHECK(std::isfinite(radians) && radians > 0,
               "sphere knotwork: invalid loop length");
      length = radians;
    }
  };

  /** @brief Oriented distances shared by the prepared face weaves. */
  struct Metrics {
    static constexpr size_t MAX_ENTRIES =
        knotwork_detail::MAX_GLOBAL_STRANDS +
        PolygonSolidTable::MAX_HALF_EDGES +
        4; ///< Euler bound on ribbons and pairs of ornament curves.
    static constexpr size_t MAX_LOOPS =
        knotwork_detail::MAX_GLOBAL_STRANDS /
        2; ///< Ribbon loops visit at least two faces.
    /** @brief Loop and Q0.16 endpoint progress for one oriented ribbon. */
    struct Ribbon {
      uint16_t loop;  ///< Index into the loop length table.
      uint16_t begin; ///< Entry fraction in Q0.16.
      uint16_t end;   ///< Exit fraction in Q0.16, with zero denoting one turn.
    };
    /// Oriented loop intervals indexed by entry half-edge and band.
    std::array<Ribbon, knotwork_detail::MAX_GLOBAL_STRANDS> intervals{};
    std::array<Loop, MAX_LOOPS> loops{}; ///< Ribbon loop lengths.
    std::array<std::array<Loop, 2>, knotwork_detail::MAX_WEAVES>
        center_lengths{}; ///< Congruent center loops.
    std::array<knotwork_detail::Ornament::HalfLobe, knotwork_detail::MAX_WEAVES>
        center_arcs{};                                ///< Center lobe prefixes.
    knotwork_detail::Ornament::HalfLobe vertex_arc{}; ///< Vertex lobe prefixes.
    std::array<Loop, 2> vertex_lengths{}; ///< Congruent vertex loops.
    std::array<uint16_t, PolygonSolidTable::MAX_FACES>
        centers{}; ///< First loop on each face.
    std::array<std::array<SegmentLengths, knotwork_detail::MAX_BANDS>,
               knotwork_detail::MAX_WEAVES>
        segments{}; ///< Rotationally shared metrics.
    std::array<knotwork_detail::RibbonShape, knotwork_detail::MAX_WEAVES>
        shapes{}; ///< Canonical geometry key.
    std::array<uint8_t, PolygonSolidTable::MAX_FACES>
        face_weave{};          ///< Per-face routing.
    uint16_t ribbon_loops = 0; ///< First face loop index.
    uint16_t vertices = 0;     ///< First vertex loop index.
    uint16_t count = 0;        ///< Total loops.
    uint16_t ribbons = 0;      ///< Total ribbon entries.
    KnotworkSolid solid{};     ///< Polyhedron.
    KnotworkVertex vertex{};   ///< Vertex geometry.
    float outer = 0;           ///< Relaxation radius.

    /** @param p Prepared geometry.
     * @return Whether this table describes the final centerlines. */
    HS_FLASH_INLINE bool matches(const Prepared &p) const {
      if (!count || solid != p.table->solid || vertex != p.vertex ||
          outer != p.outer || face_weave != p.face_weave)
        return false;
      for (size_t i = 0; i < p.weaves.size() && p.weaves[i]; ++i)
        if (shapes[i] != p.weaves[i]->shape)
          return false;
      return true;
    }

    /** @param p Prepared geometry. */
    HS_FLASH_MEMBER void build(const Prepared &p) {
      using namespace knotwork_detail;
      const auto &table = *p.table;
      solid = table.solid;
      vertex = p.vertex;
      outer = p.outer;
      face_weave = p.face_weave;
      const int bands = p.weaves[0]->shape.bands;
      ribbons = static_cast<uint16_t>(table.half_edge_count * bands);
      count = 0;
      ScratchScope keep(scratch_arena_a);
      auto *owner = scratch_arena_a.allocate_n<uint8_t>(table.half_edge_count);
      auto *distance_at = scratch_arena_a.allocate_n<float>(ribbons);
      std::array<bool, knotwork_detail::MAX_WEAVES> measured{};
      for (int f = 0; f < table.face_count; ++f) {
        const auto &face = table.faces[f];
        std::fill_n(owner + table.face_he_offset[f], face.sides, f);
        const auto w = face_weave[f];
        if (measured[w])
          continue;
        measured[w] = true;
        const auto &weave = *p.weaves[w];
        shapes[w] = weave.shape;
        for (int c = 0; c < weave.center_count(); ++c)
          center_lengths[w][c].set(
              weave.center_curve(c).measure(center_arcs[w]));
        for (int b = 0; b < bands; ++b) {
          const auto &line = weave.canonical[b];
          auto &lengths = segments[w][b].prefix;
          for (int i = 0; i < line.segments; ++i)
            lengths[i + 1] =
                lengths[i] + SegmentLengths::arc(line.points[i],
                                                 line.points[i + 1],
                                                 weave.shape.depth);
          segments[w][b].inv_length = 1.0f / lengths[line.segments];
        }
      }

      constexpr uint16_t UNVISITED = 0xffff;
      std::fill_n(intervals.begin(), ribbons, Ribbon{UNVISITED, 0, 0});
      for (int start = 0; start < ribbons; ++start) {
        if (intervals[start].loop != UNVISITED)
          continue;
        int current = start;
        double distance = 0;
        do {
          const int he = current / bands, b = current % bands;
          const int f = owner[he], w = face_weave[f];
          auto &entry = intervals[current];
          entry.loop = count;
          distance_at[current] = static_cast<float>(distance);
          distance += segments[w][b].prefix[p.weaves[w]->canonical[b].segments];
          current = StrandIdTable::successor(table, f, shapes[w],
                                             he - table.face_he_offset[f], b);
          entry.end = static_cast<uint16_t>(current);
        } while (current != start);
        loops[count++].set(static_cast<float>(distance));
      }
      for (int i = 0; i < ribbons; ++i) {
        auto &entry = intervals[i];
        entry.begin = static_cast<uint16_t>(
            fminf(65535.0f,
                  distance_at[i] / loops[entry.loop].length * 65536.0f + 0.5f));
      }
      // The exit port borrows its successor's quantized entry, including the seam.
      for (int i = 0; i < ribbons; ++i)
        intervals[i].end = intervals[intervals[i].end].begin;
      // Convert vertex distances to fractions once the loop walk is complete.
      for (size_t w = 0; w < measured.size(); ++w) {
        if (!measured[w])
          continue;
        for (int b = 0; b < bands; ++b) {
          auto &curve = segments[w][b];
          const int n = p.weaves[w]->canonical[b].segments;
          for (int j = 1; j < n; ++j)
            curve.prefix[j] *= curve.inv_length;
          curve.prefix[n] = 1.0f;
        }
      }
      ribbon_loops = count;
      for (int f = 0; f < table.face_count; ++f) {
        centers[f] = count;
        count += p.weaves[face_weave[f]]->center_count();
      }
      vertices = count;
      for (int c = 0; c < p.vertex_count(); ++c)
        vertex_lengths[c].set(p.vertex_weave->curves[c].measure(vertex_arc));
      count += table.vertex_count * p.vertex_count();
    }

    /** @param p Prepared geometry.
     * @param face Source face.
     * @param side Entry edge.
     * @param band Entry band.
     * @param hit Position along the spherical centerline.
     * @return Strand attributes at the closest point. */
    HS_HOT_FLASH_MEMBER Strand ribbon(const Prepared &p, int face, int side,
                                      int band,
                                      knotwork_detail::ArcHit hit) const {
      const int w = face_weave[face];
      const int index =
          (p.table->face_he_offset[face] + side) * shapes[w].bands + band;
      const auto &entry = intervals[index];
      const float start = entry.begin * (1.0f / 65536.0f);
      const float end = entry.end ? entry.end * (1.0f / 65536.0f) : 1.0f;
      const auto &curve = segments[w][band];
      const float fraction =
          curve.prefix[hit.segment] + hit.radians * curve.inv_length;
      const float progress = start + fraction * (end - start);
      const float t_loop = progress >= 1.0f ? 0.0f : progress;
      return {t_loop, t_loop * loops[entry.loop].length,
              static_cast<float>(index), static_cast<float>(entry.loop)};
    }

    /** @param id Stable loop key.
     * @param curve Shared loop length.
     * @param progress Normalized distance on a closed single-piece curve.
     * @return Ornament strand attributes. */
    HS_HOT_INLINE Strand closed(int id, const Loop &curve,
                                float progress) const {
      if (progress >= 1.0f)
        progress = 0;
      return {progress, progress * curve.length,
              static_cast<float>(ribbons + id - ribbon_loops),
              static_cast<float>(id)};
    }
  };

  /** @brief Instance-local arc tables for retained endpoints.
   * @tparam Slots Number of independent live recipes. */
  template <size_t Slots> struct MetricSlots {
    static_assert(Slots == 1 || Slots == 2);
    mutable std::array<Metrics, Slots> entries{}; ///< Endpoint tables.
    mutable unsigned recent = 0;                  ///< Last accessed slot.
    mutable unsigned builds = 0;                  ///< Cache misses.

    /** @param p Prepared recipe.
     * @param keep Another live endpoint.
     * @return Borrowed distances for this recipe. */
    HS_LATE_FLASH_MEMBER const Metrics &
    prepare(const Prepared &p, const Metrics *keep = nullptr) const {
      if (entries[recent].matches(p))
        return entries[recent];
      if constexpr (Slots > 1) {
        recent = 1 - recent;
        if (entries[recent].matches(p))
          return entries[recent];
        if (&entries[recent] == keep)
          recent = 1 - recent;
      }
      entries[recent].build(p);
      ++builds;
      return entries[recent];
    }
  };

  using MetricCache = MetricSlots<2>; ///< Retained endpoint distances.

  /** @brief Applies edge trim and palette-relative material shading.
   * @param prepared Active style.
   * @param d Transverse distance in ribbon radii.
   * @param t Position on the local curve.
   * @param z Weave elevation.
   * @param alpha Stroke coverage.
   * @param value Palette coordinate. */
  static HS_FLASH_MEMBER void finish(const Prepared &prepared, float d, float t,
                                     float z, float &alpha, float &value) {
    const float base = value;
    const float accent = base < 0.5f ? 0.96f : 0.04f;
    float trim = prepared.border;
    switch (prepared.material) {
    case KnotworkMaterial::PLAIN:
      break;
    case KnotworkMaterial::ILLUMINATED:
      trim = fmaxf(trim, 0.25f);
      alpha *= 1.0f - 0.84f * math::smooth_ramp(0.40f, 0.57f, d) *
                          (1.0f - math::smooth_ramp(0.57f, 0.69f, d));
      break;
    case KnotworkMaterial::DAMASCENE: {
      const float inlay =
          1.0f -
          math::smooth_ramp(
              0.08f, 0.22f,
              fabsf(d - 0.28f - 0.14f * cosf(math::TWO_PI_F * 3.0f * t)));
      value = base + (accent - base) * inlay;
      alpha *= 0.34f + 0.66f * inlay;
      break;
    }
    case KnotworkMaterial::SILK: {
      const float sheen = 1.0f - math::smooth_ramp(0.0f, 0.45f, d);
      value = base + (accent - base) * 0.38f * sheen;
      alpha *= (0.58f + 0.42f * sheen) * (0.72f + 0.28f * sinf(math::PI_F * t));
      break;
    }
    case KnotworkMaterial::CLOISONNE:
      trim = fmaxf(trim, 0.30f);
      alpha *= 0.25f + 0.75f * math::smooth_ramp(0.42f, 0.68f, d);
      break;
    case KnotworkMaterial::TWISTED_CORD: {
      const float twist =
          0.5f + 0.5f * cosf(math::TWO_PI_F * (4.0f * t - 0.52f * d));
      value = base + (accent - base) * 0.5f * twist;
      alpha *= 0.36f + 0.64f * twist;
      break;
    }
    case KnotworkMaterial::EMBOSSED:
      alpha *= (0.80f + 0.20f * hs::clamp(z, -1.0f, 1.0f)) *
               (1.0f - 0.65f * math::smooth_ramp(0.33f, 0.86f, d));
      value = 0.72f * base + 0.28f * (1.0f - d * d);
      break;
    case KnotworkMaterial::JEWELED: {
      const float gem = math::smooth_ramp(0.36f, 0.84f, z) *
                        (1.0f - math::smooth_ramp(0.24f, 0.70f, d));
      alpha *= 0.54f + 0.46f * gem;
      value = base + (accent - base) * gem;
      break;
    }
    case KnotworkMaterial::STITCHED: {
      const float stitch =
          math::smooth_ramp(-0.3f, 0.25f, cosf(6.0f * math::TWO_PI_F * t)) *
          (1.0f - math::smooth_ramp(0.06f, 0.20f, fabsf(d - 0.49f)));
      value = base + (accent - base) * stitch;
      alpha *= 0.64f + 0.36f * stitch;
      break;
    }
    }
    if (trim > 0.0f) {
      const float edge = 0.89f - 0.72f * trim;
      const float mix = math::smooth_ramp(edge - 0.07f, edge + 0.07f, d);
      value += (accent - value) * mix;
    }
  }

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
           params.curve <= static_cast<uint8_t>(KnotworkCurve::SERPENTINE) &&
           params.motif <= static_cast<uint8_t>(KnotworkMotif::OUROBOROS) &&
           params.small_motif <=
               static_cast<uint8_t>(KnotworkMotif::OUROBOROS) + 1 &&
           params.middle_motif <=
               static_cast<uint8_t>(KnotworkMotif::OUROBOROS) + 1 &&
           params.small_curve <=
               static_cast<uint8_t>(KnotworkCurve::SERPENTINE) + 1 &&
           params.middle_curve <=
               static_cast<uint8_t>(KnotworkCurve::SERPENTINE) + 1 &&
           params.center <= static_cast<uint8_t>(KnotworkCenter::CONCENTRIC) &&
           params.vertex <= static_cast<uint8_t>(KnotworkVertex::MEDALLION) &&
           params.material <=
               static_cast<uint8_t>(KnotworkMaterial::STITCHED) &&
           parameter_in_range(params.border, {0.0f, 1.0f}) &&
           params.profile <= static_cast<uint8_t>(KnotworkProfile::BEADED) &&
           params.output <= static_cast<uint8_t>(KnotworkOutput::CELL_GLOW);
  }

  /** @brief Resolves immutable knotwork controls using caller-owned caches.
   * @param params Knotwork controls.
   * @param crossings Instance-owned crossing cache.
   * @param solids Instance-owned polyhedron table cache.
   * @param grid_cache Optional Sector-0 segment grid cache.
   * @param id_cache Optional global strand/topology id cache.
   * @return Prepared knotwork pattern. */
  static Prepared
  prepare(const Params &params, knotwork_detail::FaceWeaveCache &crossings,
          knotwork_detail::PolygonSolidCache &solids,
          knotwork_detail::SectorGridCache *grid_cache = nullptr,
          knotwork_detail::StrandIdCache *id_cache = nullptr) {
    return Prepared(params, crossings, solids, grid_cache, id_cache);
  }

  /** @brief Standalone helper for direct kernel callers without a store.
   * @param params Knotwork controls.
   * @return Prepared knotwork pattern backed by process-local test caches. */
  static Prepared prepare(const Params &params) {
    static knotwork_detail::FaceWeaveCache standalone_crossings{};
    static knotwork_detail::PolygonSolidCache standalone_solids{};
    static knotwork_detail::StrandIdCache standalone_ids{};
    return Prepared(params, standalone_crossings, standalone_solids, nullptr,
                    &standalone_ids);
  }

  /// Synthetic strand index for center ornaments.
  static constexpr int RING_STRAND = -1;
  /// Synthetic strand index for vertex ornaments.
  static constexpr int VERTEX_STRAND = -2;
  /// Maximum nearby candidate strands tracked per sphere pixel.
  static constexpr int MAX_NEAR = 12;

  /** @brief Nearest candidate strand record collected for pixel shading. */
  struct NearStrand {
    float dist;    ///< Spherical sine distance to the strand centerline.
    float t;       ///< Normalized curve parameter along the strand in [0, 1].
    float z;       ///< Smooth 3D weave elevation at the nearest point.
    int8_t strand; ///< Strand slot or negative ornament sentinel.
    uint8_t side;  ///< Local polygon edge or ornament curve index.
    uint8_t band;  ///< Band index in [0, bands).
    uint8_t grid_ref; ///< Segment to project, or NO_GRID for a resolved hit.
  };
  /// Candidate whose strand attributes are already resolved.
  static constexpr uint8_t NO_GRID = 255;
  static_assert(knotwork_detail::MAX_SECTOR_SEGS <= NO_GRID);

  /** @brief Inserts a candidate strand into the bounded closest-strand list.
   * @param near Fixed-capacity array of candidate strands.
   * @param near_count Active count in @p near, updated in place.
   * @param entry Candidate strand.
   * @return Assigned slot, or -1 when discarded. */
  HS_HOT_INLINE static int push_near(NearStrand *near, int &near_count,
                                     const NearStrand &entry) {
    int slot = near_count;
    if (near_count < MAX_NEAR)
      ++near_count;
    else {
      slot = 0;
      for (int k = 1; k < MAX_NEAR; ++k)
        if (near[k].dist > near[slot].dist)
          slot = k;
      if (entry.dist >= near[slot].dist)
        return -1;
    }
    near[slot] = entry;
    return slot;
  }

  /** @brief Full-scan fallback evaluating all face polylines on the unit sphere.
   * @param q 2D gnomonic face coordinates.
   * @param u_x Face-local unit ray x-component.
   * @param u_y Face-local unit ray y-component.
   * @param u_z Face-local unit ray outward normal component.
   * @param h_over_edge Face plane height divided by edge length.
   * @param polygon Regular polygon geometry for the face side count.
   * @param weave Prepared face weave centerlines and height LUTs.
   * @param prepared Immutable knotwork controls.
   * @param cell_glow Whether CELL_GLOW minimum strand distance is required.
   * @param near Fixed-capacity closest-strand buffer.
   * @param near_count Active strand count in @p near.
   * @param min_strand_dist Running minimum spherical sine distance across strands.
   * @param face_idx Containing face.
   * @param attributes Resolved attributes indexed by the candidate slot.
   * @param metrics Bound strand metrics when shading a fragment. */
  HS_FLASH_MEMBER static void sample_full_scan(
      knotwork_detail::FacePoint2D q, float u_x, float u_y, float u_z,
      float h_over_edge, const knotwork_detail::PolygonGeometry &polygon,
      const knotwork_detail::FaceWeave &weave, const Prepared &prepared,
      bool cell_glow, NearStrand *near, int &near_count, float &min_strand_dist,
      int face_idx, Strand *attributes, const Metrics *metrics) {
    using namespace knotwork_detail;
    const int sides = weave.shape.sides;
    const int bands = weave.shape.bands;
    const float shadow_limit = prepared.shadow_limit;
    const float r_poly = polygon.vertices[0].x;
    const float theta_max = atan2f(r_poly, h_over_edge);
    const float total_angle = theta_max + prepared.shadow_angle;
    const float cull_margin_2d =
        total_angle < 1.50f ? h_over_edge * tanf(total_angle) - r_poly : 1.0e6f;
    for (int s = 0; s < sides; ++s) {
      const auto rot = polygon.rotations[s];
      const FacePoint2D local{q.x * rot.x + q.y * rot.y,
                              q.y * rot.x - q.x * rot.y};
      const math::Vector local_u{u_x * rot.x + u_y * rot.y,
                                 u_y * rot.x - u_x * rot.y, u_z};
      for (int b = 0; b < bands; ++b) {
        const auto &line = weave.canonical[b];
        if (!cell_glow && line.outside(local, cull_margin_2d))
          continue;
        ArcHit hit;
        const SegDist seg = dist_polyline_sphere(local_u, line, h_over_edge,
                                                 metrics ? &hit : nullptr);
        if (cell_glow && seg.dist < min_strand_dist)
          min_strand_dist = seg.dist;
        if (seg.dist >= shadow_limit)
          continue;
        const int slot = push_near(near, near_count,
                                   {seg.dist, seg.t, weave.sample_z(b, seg.t),
                                    static_cast<int8_t>(s * bands + b),
                                    static_cast<uint8_t>(s),
                                    static_cast<uint8_t>(b), NO_GRID});
        if (metrics && slot >= 0)
          attributes[slot] = metrics->ribbon(prepared, face_idx, s, b, hit);
      }
    }
  }

  /** @brief Evaluates slanted neighbor end segments across a shared polygon edge.
   * @param dir Admitted unit sphere direction.
   * @param face_idx Index of the containing solid face.
   * @param sector Containing C_K sector index.
   * @param u_x Face-local unit ray x-component.
   * @param u_y Face-local unit ray y-component.
   * @param u_z Face-local unit ray outward normal component.
   * @param side_k Polygon side-count bucket index.
   * @param table Solid topology and face geometry table.
   * @param polygon Regular polygon geometry for the current face.
   * @param weave Prepared face weave for the current face.
   * @param prepared Immutable knotwork controls.
   * @param near Fixed-capacity closest-strand buffer.
   * @param near_count Active strand count in @p near.
   * @param min_strand_dist Running minimum spherical sine distance across strands.
   * @param attributes Resolved attributes indexed by the candidate slot.
   * @param metrics Bound strand metrics when shading a fragment. */
  HS_FLASH_MEMBER static void sample_cross_edge_join(
      const math::Vector &dir, uint8_t face_idx, int sector, float u_x,
      float u_y, float u_z, uint8_t side_k, const PolygonSolidTable &table,
      const knotwork_detail::PolygonGeometry &polygon,
      const knotwork_detail::FaceWeave &weave, const Prepared &prepared,
      NearStrand *near, int &near_count, float &min_strand_dist,
      Strand *attributes, const Metrics *metrics) {
    using namespace knotwork_detail;
    const auto &edge_normal = polygon.normals[sector];
    const float edge_sin = (u_x * edge_normal.x + u_y * edge_normal.y) *
                               table.side_cos_inradius[side_k] +
                           u_z * table.side_sin_inradius[side_k];
    if (edge_sin >= prepared.shadow_limit)
      return;
    const auto twin = table.twins[table.face_he_offset[face_idx] + sector];
    const auto &other = *prepared.weaves[prepared.face_weave[twin.face]];
    if (!weave.shape.deformed() && !other.shape.deformed())
      return;
    const int sides = weave.shape.sides;
    const int bands = weave.shape.bands;
    const int n_sides = other.shape.sides;
    const uint8_t n_side_k = static_cast<uint8_t>(n_sides - MIN_POLYGON_SIDES);
    const auto &neighbor = (*table.polygons)[n_side_k];
    const PolygonFaceFrame &nface = table.faces[twin.face];
    const float n_h = table.side_h_over_edge[n_side_k];
    const float nu_x = math::dot(dir, nface.ex) * table.side_edge_len[n_side_k];
    const float nu_y = math::dot(dir, nface.ey) * table.side_edge_len[n_side_k];
    const float nu_z =
        math::dot(dir, nface.selector) * table.side_height[n_side_k];
    const float shadow_limit_sq = prepared.shadow_limit_sq;
    const auto join = [&](int side, int band, int adjacent_band,
                          bool start) HS_FLASH_INLINE {
      const auto &line = other.canonical[adjacent_band];
      const int segment = start ? line.segments - 1 : 0;
      const int s_n =
          start ? (twin.edge + n_sides - other.shape.skip_for(adjacent_band)) %
                      n_sides
                : twin.edge;
      const auto rot_n = neighbor.rotations[s_n];
      const math::Vector local_nu{nu_x * rot_n.x + nu_y * rot_n.y,
                                  nu_y * rot_n.x - nu_x * rot_n.y, nu_z};
      const math::SphericalArc arc = math::make_spherical_arc(
          math::gnomonic_lift(line.points[segment].x, line.points[segment].y,
                              n_h),
          math::gnomonic_lift(line.points[segment + 1].x,
                              line.points[segment + 1].y, n_h));
      float t = 0.0f;
      const float d2 = math::spherical_arc_sin_dist_sq(local_nu, arc, t);
      if (t == (start ? 1.0f : 0.0f) || d2 >= shadow_limit_sq)
        return;
      const float dist = sqrtf(d2);
      min_strand_dist = fminf(min_strand_dist, dist);
      const int8_t strand = static_cast<int8_t>(side * bands + band);
      const float u = start ? 0.0f : 1.0f;
      NearStrand candidate{dist,
                           u,
                           weave.sample_z(band, u),
                           strand,
                           static_cast<uint8_t>(side),
                           static_cast<uint8_t>(band),
                           NO_GRID};
      // Both pieces belong to the same ribbon. Avoid a false crossing.
      int slot = -1;
      for (int i = 0; i < near_count; ++i) {
        if (near[i].strand == strand) {
          if (dist >= near[i].dist)
            return;
          near[i] = candidate;
          slot = i;
          break;
        }
      }
      if (slot < 0)
        slot = push_near(near, near_count, candidate);
      if (metrics && slot >= 0) {
        attributes[slot] =
            metrics->ribbon(prepared, twin.face, s_n, adjacent_band,
                            ArcHit::project(segment, local_nu, arc));
      }
    };
    for (int b = 0; b < bands; ++b) {
      join(sector, b, other.shape.is_twisted() ? bands - 1 - b : b, true);
      const int exit_band = weave.shape.is_twisted() ? bands - 1 - b : b;
      const int side =
          (sector + sides - weave.shape.skip_for(exit_band)) % sides;
      join(side, exit_band, b, false);
    }
  }

  /** @brief Samples braided strands and alpha coverage on the sphere.
   * @param coordinate Admitted unit direction.
   * @param prepared Immutable knotwork controls.
   * @return Field value and alpha coverage, each in [0, 1]. */
  static Sample sample(const Coordinate &coordinate, const Prepared &prepared) {
    return sample_impl(coordinate, prepared, nullptr, nullptr);
  }

  /** @brief Samples the original field when the material has no active binding.
   * @param coordinate Admitted unit direction.
   * @param prepared Immutable knotwork controls.
   * @param metrics Prepared distances, or null to bypass the transfer.
   * @param material Per-hit transfer.
   * @return Layered material value and coverage. */
  template <typename Material>
  static Sample sample(const Coordinate &coordinate, const Prepared &prepared,
                       const Metrics *metrics, const Material &material) {
    if constexpr (std::is_same_v<Material, std::nullptr_t>)
      return sample(coordinate, prepared);
    else
      return sample_impl(coordinate, prepared, metrics, material);
  }

  /** @brief Shades each hit before compositing.
   * @tparam Material Read-only field transfer.
   * @param coordinate Admitted unit direction.
   * @param prepared Immutable knotwork controls.
   * @param metrics Prepared distances.
   * @param material Callable accepting the original field and curve registers.
   * @return Layered material value and coverage. */
  template <typename Material>
  static Sample sample(const Coordinate &coordinate, const Prepared &prepared,
                       const Metrics &metrics, const Material &material) {
    return sample(coordinate, prepared, &metrics, material);
  }

private:
  template <typename Material>
  HS_HOT_FLASH_MEMBER static Sample
  sample_impl(const Coordinate &coordinate, const Prepared &prepared,
              const Metrics *metrics, const Material &material) {
    using namespace knotwork_detail;
    constexpr bool SHADE = !std::is_same_v<Material, std::nullptr_t>;
    const PolygonSolidTable &table = *prepared.table;
    const math::Vector &dir = coordinate.value();

    const auto [face_idx, nearest] = solid_face_detail::nearest_face(
        dir,
        [&](uint8_t f) -> const math::Vector & {
          return table.faces[f].selector;
        },
        table.antipodes, table.pair_count, table.face_count);

    const PolygonFaceFrame &face = table.faces[face_idx];
    const float dx_dot = math::dot(dir, face.ex);
    const float dy_dot = math::dot(dir, face.ey);
    const float inv_dot = 1.0f / fmaxf(1.0e-5f, nearest);
    const FacePoint2D q{dx_dot * inv_dot, dy_dot * inv_dot};

    const uint8_t weave_idx = prepared.face_weave[face_idx];
    const FaceWeave &weave = *prepared.weaves[weave_idx];
    const RibbonShape &shape = weave.shape;
    const int sides = shape.sides;
    const int bands = shape.bands;
    const uint8_t side_k = static_cast<uint8_t>(sides - MIN_POLYGON_SIDES);
    const PolygonGeometry &polygon = (*table.polygons)[side_k];
    const float h_over_edge = table.side_h_over_edge[side_k];
    const float u_x = dx_dot * table.side_edge_len[side_k];
    const float u_y = dy_dot * table.side_edge_len[side_k];
    const float u_z = nearest * table.side_height[side_k];
    const float cell_denom =
        fmaxf(0.05f * table.edge_arc, 0.45f * table.side_sin_inradius[side_k]);

    const float inner = prepared.inner;
    const float outer = prepared.outer;
    const float inv_span = prepared.inv_span;
    const float shadow_limit_sq = prepared.shadow_limit_sq;
    const bool cell_glow = prepared.output == KnotworkOutput::CELL_GLOW;

    float vertex_id = 0.0f;
    int vertex_ribbon = -1;
    NearStrand near[MAX_NEAR];
    Strand attributes[SHADE ? MAX_NEAR : 1];
    int near_count = 0;
    float min_strand_dist = 1.0e9f;

    const int sector = math::angular_sector(q.x, q.y, sides);
    math::Vector u_eval{};
    const PrecomputedGrid *grid = prepared.grids[weave_idx];
    if (__builtin_expect(!cell_glow && grid != nullptr && grid->grid_valid,
                         1)) {
      const auto rot_m = polygon.rotations[sector];
      const FacePoint2D q_eval{q.x * rot_m.x + q.y * rot_m.y,
                               q.y * rot_m.x - q.x * rot_m.y};
      u_eval = math::Vector{u_x * rot_m.x + u_y * rot_m.y,
                            u_y * rot_m.x - u_x * rot_m.y, u_z};
      const int cx = hs::clamp(
          static_cast<int>((q_eval.x - grid->grid_min_x) * grid->grid_inv_dx),
          0, 7);
      const int cy = hs::clamp(
          static_cast<int>((q_eval.y - grid->grid_min_y) * grid->grid_inv_dy),
          0, 7);
      const int cell = (cy << 3) | cx;
      const uint16_t start = grid->cell_offsets[cell];
      const uint16_t end = grid->cell_offsets[cell + 1];
      if (start < end) {
        const float t_step = grid->t_step;
        uint8_t best_ref = grid->cell_refs[start];
        uint8_t cur_strand = grid->hot[best_ref].strand;
        float best_d2 = shadow_limit_sq;
        float best_ta = 0.0f, best_tb = 0.0f;

        const auto flush_strand = [&]() HS_HOT_INLINE {
          if (best_d2 < shadow_limit_sq) {
            const auto &seg = grid->hot[best_ref];
            const float best_h =
                math::spherical_arc_chord_param(best_ta, best_tb);
            const float dist = sqrtf(best_d2);
            const float t = (static_cast<float>(seg.seg_idx) + best_h) * t_step;
            int s_orig = static_cast<int>(seg.s_local) + sector;
            if (s_orig >= sides)
              s_orig -= sides;
            push_near(near, near_count,
                      {dist, t, weave.sample_z(seg.band, t),
                       static_cast<int8_t>(s_orig * bands +
                                           static_cast<int>(seg.band)),
                       static_cast<uint8_t>(s_orig), seg.band, best_ref});
          }
        };

        for (uint16_t r = start; r < end; ++r) {
          const uint8_t ref = grid->cell_refs[r];
          const auto &seg = grid->hot[ref];
          if (seg.strand != cur_strand) {
            flush_strand();
            cur_strand = seg.strand;
            best_d2 = shadow_limit_sq;
          }
          const float dn = math::dot(u_eval, seg.normal);
          float d2 = dn * dn;
          if (d2 < best_d2) {
            const auto &cap = grid->caps[ref];
            const float ta = math::dot(u_eval, cap.start);
            // The other cap can only increase a start-cap penalty.
            const float start_penalty = fminf(0.0f, ta);
            d2 += start_penalty * start_penalty;
            if (d2 >= best_d2)
              continue;
            const float tb = math::dot(u_eval, cap.end);
            if (tb < start_penalty)
              d2 = dn * dn + tb * tb;
            if (d2 < best_d2) {
              best_ta = ta;
              best_tb = tb;
              best_d2 = d2;
              best_ref = ref;
            }
          }
        }
        flush_strand();
      }
    } else {
      sample_full_scan(q, u_x, u_y, u_z, h_over_edge, polygon, weave, prepared,
                       cell_glow, near, near_count, min_strand_dist, face_idx,
                       SHADE ? attributes : nullptr, metrics);
    }

    if (__builtin_expect(prepared.has_deformed, 0)) {
      sample_cross_edge_join(dir, face_idx, sector, u_x, u_y, u_z, side_k,
                             table, polygon, weave, prepared, near, near_count,
                             min_strand_dist, SHADE ? attributes : nullptr,
                             metrics);
    }

    if (__builtin_expect(prepared.vertex_weave ||
                             shape.ornament() != KnotworkCenter::NONE,
                         0)) {
      const auto visit_ornaments = [&]() HS_HOT_FLASH_MEMBER {
        const float shadow_limit = prepared.shadow_limit;
        if (prepared.vertex_weave) {
          const auto a = polygon.vertices[sector],
                     b = polygon.vertices[sector + 1];
          const int corner = q.x * (a.x - b.x) + q.y * (a.y - b.y) >= 0
                                 ? sector
                                 : (sector + 1) % sides;
          const auto u =
              math::gnomonic_lift(polygon.vertices[corner].x,
                                  polygon.vertices[corner].y, h_over_edge);
          if (cell_glow ||
              u.x * u_x + u.y * u_y + u.z * u_z > prepared.vertex_cull_cos) {
            const auto v =
                table.corner[table.face_he_offset[face_idx] + corner];
            const VertexFrame basis(table, v);
            const auto local = basis.project(dir);
            if (prepared.output == KnotworkOutput::STRAND_ID) {
              const auto &ids = *prepared.strand_ids;
              vertex_id =
                  static_cast<float>(ids.id_count - (table.vertex_count - v) *
                                                        ids.key.vertex_curves);
            } else {
              vertex_id = 0.5f + 0.5f * basis.axis.y;
            }
            for (int c = 0; c < prepared.vertex_count(); ++c) {
              const auto &curve = prepared.vertex_weave->curves[c];
              const auto result = curve.nearest(
                  local, metrics ? &metrics->vertex_arc : nullptr);
              min_strand_dist = fminf(min_strand_dist, result.dist);
              if (result.inside && c == 0) {
                for (int i = 0; i < near_count; ++i)
                  near[i].z = -near[i].z;
              }
              if (result.dist >= shadow_limit)
                continue;
              float z = 0;
              if (c == 0) {
                const auto &crossings = prepared.vertex_weave->crossings[v];
                z = crossings.sample(result.t, vertex_ribbon);
                vertex_ribbon -= table.face_he_offset[face_idx] * bands;
                float room = shadow_limit;
                int partner = -1;
                for (int i = 0; i < near_count; ++i) {
                  if (near[i].strand == vertex_ribbon)
                    partner = i;
                  else
                    room = fminf(room, near[i].dist);
                }
                if (partner >= 0) {
                  const float blend =
                      1.0f -
                      math::smooth_ramp(0.0f, fmaxf(room, 1e-6f), result.dist);
                  auto &elevation = near[partner].z;
                  elevation += (-z - elevation) * blend;
                }
              }
              NearStrand entry{result.dist,
                               result.t,
                               z,
                               VERTEX_STRAND,
                               static_cast<uint8_t>(c),
                               0,
                               NO_GRID};
              const int slot = push_near(near, near_count, entry);
              if (metrics && slot >= 0)
                attributes[slot] = metrics->closed(
                    metrics->vertices + v * prepared.vertex_count() + c,
                    metrics->vertex_lengths[c], result.arc);
            }
          }
        }

        for (int c = 0; c < weave.center_count(); ++c) {
          const auto curve = weave.center_curve(c);
          const auto hit = curve.nearest(
              q, metrics ? &metrics->center_arcs[weave_idx] : nullptr);
          min_strand_dist = fminf(min_strand_dist, hit.dist);
          if (hit.dist >= shadow_limit || (q.x * q.x + q.y * q.y) < 1e-10f)
            continue;
          NearStrand entry{hit.dist,
                           hit.t,
                           weave.sample_ring_z(q, sides, c),
                           RING_STRAND,
                           static_cast<uint8_t>(c),
                           0,
                           NO_GRID};
          const int slot = push_near(near, near_count, entry);
          if (metrics && slot >= 0)
            attributes[slot] =
                metrics->closed(metrics->centers[face_idx] + c,
                                metrics->center_lengths[weave_idx][c], hit.arc);
        }
      };
      visit_ornaments();
    }

    if (near_count == 0) {
      if (cell_glow) {
        const float cell =
            hs::clamp((min_strand_dist - outer) / cell_denom, 0.0f, 1.0f);
        return {cell, 1.0f};
      }
      return {0.0f, 0.0f};
    }

    struct StrandProfile {
      float scale;
      float bead;
    };
    const auto strand_profile = [&](int i) HS_HOT_INLINE -> StrandProfile {
      if (near[i].strand == VERTEX_STRAND)
        return {fminf(0.72f, prepared.vertex_max_outer * prepared.inv_outer),
                0.0f};
      if (near[i].strand == RING_STRAND &&
          shape.ornament() != KnotworkCenter::RING)
        return {fminf(0.8f, 0.14f * table.side_sin_inradius[side_k] *
                                prepared.inv_outer),
                0.0f};
      if (prepared.profile == KnotworkProfile::SOLID ||
          prepared.profile == KnotworkProfile::HOLLOW ||
          prepared.profile == KnotworkProfile::CARVED)
        return {1.0f, 0.0f};
      if (prepared.profile == KnotworkProfile::CALLIGRAPHIC)
        return {0.55f + 0.55f * sinf(math::PI_F * near[i].t), 0.0f};
      const float bead = 0.5f + 0.5f * cosf(math::TWO_PI_F * 4.0f * near[i].t);
      return {0.45f + 0.60f * bead, bead};
    };

    // The single, paired and layered paths share this shader on the device.
    const auto strand_alpha_val =
        [&](int i, StrandProfile profile, float &out_a, float &out_val)
            HS_HOT_FLASH_MEMBER -> bool {
      const float scale_i = profile.scale;
      const float outer_i = outer * scale_i;
      const float inner_i = inner * scale_i;
      const float outer_edge =
          1.0f - math::smooth_ramp(inner_i, outer_i, near[i].dist);
      if (outer_edge <= 0.0f)
        return false;
      float a_i = outer_edge;
      float hole = 1.0f;
      if (prepared.profile == KnotworkProfile::HOLLOW) {
        hole =
            math::smooth_ramp(outer_i * 0.28f, outer_i * 0.48f, near[i].dist);
        a_i = outer_edge * hole;
        if (a_i <= 0.0f)
          return false;
      }
      out_a = a_i;
      if (prepared.output == KnotworkOutput::PHASE) {
        out_val = hs::clamp(near[i].t, 0.0f, 1.0f);
      } else if (prepared.output == KnotworkOutput::STRAND_ID ||
                 prepared.output == KnotworkOutput::TOPOLOGY_ID) {
        const auto &ids = *prepared.strand_ids;
        const auto &hit = near[i];
        if (hit.strand == VERTEX_STRAND) {
          out_val = prepared.output == KnotworkOutput::STRAND_ID
                        ? (vertex_id + hit.side) * ids.inv_denom
                        : vertex_id;
        } else {
          const uint16_t raw =
              hit.strand == RING_STRAND
                  ? (hit.side && prepared.output == KnotworkOutput::STRAND_ID
                         ? ids.id_count -
                               table.vertex_count * ids.key.vertex_curves -
                               table.face_count + face_idx
                         : ids.ring_ids[face_idx])
                  : ids.strand_ids[static_cast<size_t>(
                                       table.face_he_offset[face_idx]) *
                                       static_cast<size_t>(bands) +
                                   static_cast<size_t>(hit.strand)];
          out_val =
              hs::clamp(static_cast<float>(raw) * ids.inv_denom, 0.0f, 1.0f);
        }
      } else if (prepared.output == KnotworkOutput::RIBBONS) {
        const float inv_outer_i =
            scale_i == 1.0f ? prepared.inv_outer
                            : (outer_i > 1.0e-4f ? 1.0f / outer_i : 0.0f);
        const float norm_d = hs::clamp(near[i].dist * inv_outer_i, 0.0f, 1.0f);
        if (prepared.profile == KnotworkProfile::HOLLOW)
          out_val = 0.75f + 0.25f * hole;
        else if (prepared.profile == KnotworkProfile::CARVED)
          out_val = 1.0f - 0.85f * norm_d;
        else if (prepared.profile == KnotworkProfile::BEADED)
          out_val = 0.65f + 0.35f * profile.bead;
        else
          out_val = 1.0f - 0.25f * norm_d;
      } else {
        out_val = 0.0f;
      }
      if (prepared.material != KnotworkMaterial::PLAIN ||
          prepared.border > 0.0f)
        finish(prepared, near[i].dist / outer_i, near[i].t, near[i].z, out_a,
               out_val);
      if constexpr (SHADE) {
        if (!metrics)
          return true;
        const auto &candidate = near[i];
        Strand hit;
        if (candidate.grid_ref == NO_GRID) {
          hit = attributes[i];
        } else {
          const auto ref = candidate.grid_ref;
          const auto &seg = grid->hot[ref];
          const auto position = ArcHit::project(seg.seg_idx, u_eval,
                                                {seg.normal, grid->caps[ref]});
          hit = metrics->ribbon(prepared, face_idx, candidate.side,
                                candidate.band, position);
        }
        out_val =
            material(out_val, hit.progress, hit.distance, hit.piece, hit.loop);
      }
      return true;
    };

    // Fast path: single nearby strand (most lit pixels) has no crossings.
    if (near_count == 1) {
      float a0 = 0.0f;
      float v0 = 0.0f;
      const bool lit = strand_alpha_val(0, strand_profile(0), a0, v0);
      if (cell_glow) {
        const float cell =
            hs::clamp((min_strand_dist - outer) / cell_denom, 0.0f, 1.0f);
        return {cell, 1.0f - (lit ? a0 : 0.0f)};
      }
      return lit ? Sample{v0, a0} : Sample{0.0f, 0.0f};
    }

    const auto pairs_cross = [&](int i, int j) HS_HOT_INLINE -> bool {
      if (near[i].strand == VERTEX_STRAND || near[j].strand == VERTEX_STRAND) {
        const auto &loop = near[near[i].strand == VERTEX_STRAND ? i : j];
        const auto &ribbon = near[near[i].strand == VERTEX_STRAND ? j : i];
        return loop.side == 0 && ribbon.strand >= 0 &&
               ribbon.strand == vertex_ribbon;
      }
      const bool i_ring = near[i].strand == RING_STRAND;
      const bool j_ring = near[j].strand == RING_STRAND;
      if (i_ring || j_ring) {
        const auto &ribbon = near[i_ring ? j : i];
        const auto &center = near[i_ring ? i : j];
        return ribbon.strand >= 0 &&
               (weave.crosses[ribbon.band] &
                (uint32_t{1} << (RING_OTHER + center.side))) != 0u;
      }
      const bool i_first = near[i].strand < near[j].strand;
      const auto &a = near[i_first ? i : j];
      const auto &b = near[i_first ? j : i];
      const int relative = b.strand - a.strand + a.band;
      return (weave.crosses[a.band] & (uint32_t{1} << relative)) != 0u;
    };

    // Fast path: two nearby strands ordered by 3D rope elevation z.
    if (near_count == 2 && !cell_glow) {
      float a0 = 0.0f, v0 = 0.0f;
      float a1 = 0.0f, v1 = 0.0f;
      const auto profile0 = strand_profile(0);
      const auto profile1 = strand_profile(1);
      const bool lit0 = strand_alpha_val(0, profile0, a0, v0);
      const bool lit1 = strand_alpha_val(1, profile1, a1, v1);
      if (!lit0 && !lit1)
        return {0.0f, 0.0f};
      const float dz = near[0].z - near[1].z;
      const bool first_top =
          fabsf(dz) > 1.0e-4f ? (dz > 0.0f) : (near[0].dist < near[1].dist);
      const int top_i = first_top ? 0 : 1;
      const float top_a = first_top ? a0 : a1;
      const float top_val = first_top ? v0 : v1;
      float bot_a = first_top ? a1 : a0;
      const float bot_val = first_top ? v1 : v0;
      // Shadow only attenuates the lower layer. At full separation an
      // opaque upper layer hides it even before the shadow is applied.
      if (bot_a <= 0.0f || (top_a >= 1.0f && fabsf(dz) >= 0.25f))
        return {top_val, top_a};
      if (pairs_cross(0, 1)) {
        const int bot_i = 1 - top_i;
        const float z_fac =
            hs::clamp((near[top_i].z - near[bot_i].z) * 1.25f, 0.0f, 1.0f);
        if (z_fac > 0.0f) {
          const float scale_top = first_top ? profile0.scale : profile1.scale;
          const float outer_top = outer * scale_top;
          const float core_top = inner * scale_top * 0.20f + outer_top * 0.65f;
          const float p =
              1.0f -
              hs::clamp((near[top_i].dist - core_top) * inv_span, 0.0f, 1.0f);
          bot_a *= 1.0f - z_fac * (1.0f - math::underpass_alpha(p, 0.35f));
        }
      }
      if (top_a <= 0.0f)
        return bot_a > 0.0f ? Sample{bot_val, bot_a} : Sample{0.0f, 0.0f};
      if (bot_a <= 0.0f)
        return {top_val, top_a};
      if (fabsf(top_val - bot_val) <= 1.0e-4f)
        return {top_val, top_a + bot_a * (1.0f - top_a)};
      const float z_blend = math::smooth_ramp(0.0f, 0.25f, fabsf(dz));
      if (z_blend < 1.0f) {
        const float w_top = top_a * (1.0f - 0.5f * (1.0f - z_blend) * bot_a);
        const float w_bot = bot_a * (1.0f - 0.5f * (1.0f + z_blend) * top_a);
        const float eff_top = hs::clamp(w_top, 0.0f, 1.0f);
        if (eff_top >= 1.0f - 1.0e-5f)
          return {top_val, 1.0f};
        const float eff_bot = hs::clamp(w_bot / (1.0f - eff_top), 0.0f, 1.0f);
        return eff_bot > 0.0f ? Sample{top_val, eff_top, bot_val, eff_bot}
                              : Sample{top_val, eff_top};
      }
      return {top_val, top_a, bot_val, bot_a};
    }

    float scale[MAX_NEAR];
    float raw_alpha[MAX_NEAR];
    float raw_val[MAX_NEAR];
    int order_idx[MAX_NEAR];
    uint16_t lit_mask = 0u;
    int order_len = 0;
    for (int i = 0; i < near_count; ++i) {
      const auto profile = strand_profile(i);
      scale[i] = profile.scale;
      float a_i = 0.0f;
      float val_i = 0.0f;
      if (!strand_alpha_val(i, profile, a_i, val_i)) {
        raw_alpha[i] = 0.0f;
        raw_val[i] = 0.0f;
      } else {
        raw_alpha[i] = a_i;
        raw_val[i] = val_i;
        lit_mask = static_cast<uint16_t>(lit_mask | (1u << i));
        order_idx[order_len++] = i;
      }
    }

    // Sort lit strands descending by 3D rope elevation z (total order).
    for (int pos = 1; pos < order_len; ++pos) {
      const int key = order_idx[pos];
      const float kz = near[key].z;
      const float kd = near[key].dist;
      int p = pos;
      while (p > 0) {
        const int prev = order_idx[p - 1];
        if (kz > near[prev].z + 1.0e-4f ||
            (fabsf(kz - near[prev].z) <= 1.0e-4f && kd < near[prev].dist)) {
          order_idx[p] = prev;
          --p;
        } else {
          break;
        }
      }
      order_idx[p] = key;
    }

    // Compute shadowed alpha for each lit strand in front-to-back order.
    float eff_alpha[MAX_NEAR];
    for (int pos = 0; pos < order_len; ++pos) {
      const int i = order_idx[pos];
      if (raw_alpha[i] <= 0.0f) {
        eff_alpha[pos] = 0.0f;
        continue;
      }
      float shadow = 1.0f;
      const auto apply_shadow = [&](int j) HS_HOT_INLINE {
        if (!pairs_cross(i, j))
          return;
        const float z_fac =
            hs::clamp((near[j].z - near[i].z) * 1.25f, 0.0f, 1.0f);
        if (z_fac <= 0.0f)
          return;
        const float outer_j = outer * scale[j];
        const float core_j = inner * scale[j] * 0.20f + outer_j * 0.65f;
        const float under_progress =
            1.0f - hs::clamp((near[j].dist - core_j) * inv_span, 0.0f, 1.0f);
        shadow *= 1.0f -
                  z_fac * (1.0f - math::underpass_alpha(under_progress, 0.35f));
      };
      for (int prev = 0; prev < pos; ++prev)
        apply_shadow(order_idx[prev]);
      for (int j = 0; j < near_count; ++j) {
        if ((lit_mask & (1u << j)) == 0u && near[j].z > near[i].z)
          apply_shadow(j);
      }
      eff_alpha[pos] = raw_alpha[i] * shadow;
    }

    // Front-to-back compositing across all lit strands into two visual layers.
    float coverage = 0.0f;
    float transmittance = 1.0f;
    float val0 = 0.0f;
    float w0 = 0.0f;
    float val1 = 0.0f;
    float w1 = 0.0f;
    const auto accum_layer = [&](float v_i, float vis) HS_HOT_INLINE {
      if (cell_glow) {
        if (vis > coverage)
          coverage = vis;
        return;
      }
      if (w0 <= 0.0f || fabsf(v_i - val0) <= 1.0e-4f) {
        if (w0 <= 0.0f)
          val0 = v_i;
        w0 += vis;
      } else if (w1 <= 0.0f || fabsf(v_i - val1) <= 1.0e-4f) {
        if (w1 <= 0.0f)
          val1 = v_i;
        w1 += vis;
      } else if (vis > w1 || vis > w0) {
        if (w0 <= w1) {
          val0 = val1;
          w0 = w1;
        }
        val1 = v_i;
        w1 = vis;
      }
    };
    for (int pos = 0; pos < order_len && transmittance > 1.0e-4f; ++pos) {
      const float a_i = eff_alpha[pos];
      if (a_i <= 0.0f)
        continue;
      const int i = order_idx[pos];
      if (!cell_glow && pos + 1 < order_len) {
        int next = pos + 1;
        while (next < order_len && eff_alpha[next] <= 0.0f)
          ++next;
        if (next < order_len) {
          const int j = order_idx[next];
          const float dz = near[i].z - near[j].z;
          if (dz < 0.25f) {
            const float a_j = eff_alpha[next];
            const float z_blend = math::smooth_ramp(0.0f, 0.25f, dz);
            const float vis_i =
                transmittance * a_i * (1.0f - 0.5f * (1.0f - z_blend) * a_j);
            const float vis_j =
                transmittance * a_j * (1.0f - 0.5f * (1.0f + z_blend) * a_i);
            transmittance *= (1.0f - a_i) * (1.0f - a_j);
            accum_layer(raw_val[i], vis_i);
            accum_layer(raw_val[j], vis_j);
            pos = next;
            continue;
          }
        }
      }
      const float vis = a_i * transmittance;
      transmittance *= (1.0f - a_i);
      accum_layer(raw_val[i], vis);
    }

    if (cell_glow) {
      const float cell =
          hs::clamp((min_strand_dist - outer) / cell_denom, 0.0f, 1.0f);
      return {cell, 1.0f - coverage};
    }
    const float total_cov = hs::clamp(1.0f - transmittance, 0.0f, 1.0f);
    const float w_sum = w0 + w1;
    if (w_sum <= 0.0f)
      return {0.0f, 0.0f};
    if (w1 <= 0.0f)
      return {val0, total_cov};
    if (w_sum < total_cov) {
      const float scale_w = total_cov / w_sum;
      w0 *= scale_w;
      w1 *= scale_w;
    }
    const float top_a = hs::clamp(w0, 0.0f, 1.0f);
    if (top_a >= 1.0f - 1.0e-5f)
      return {val0, 1.0f};
    const float under_a = hs::clamp(w1 / (1.0f - top_a), 0.0f, 1.0f);
    return under_a > 0.0f ? Sample{val0, top_a, val1, under_a}
                          : Sample{val0, top_a};
  }
};

} // namespace Pattern
