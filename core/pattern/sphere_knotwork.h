/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file sphere_knotwork.h
 * @brief Seam-free polygon knotwork with 2, 4 or 6 ports per edge over Platonic and
 *        Archimedean solids. */

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>

#include "core/math/scalar_kernels.h"
#include "core/math/scalar_noise.h"
#include "core/memory.h"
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
enum class KnotworkSymmetry : uint8_t { SYMMETRIC, RANDOM };

/** @brief Ribbon curvature style of spherical polygon knotwork. */
enum class KnotworkCurve : uint8_t { CELTIC, ISLAMIC, BAROQUE };

/** @brief Multi-band ribbon arrangement when ports is four or six. */
enum class KnotworkMotif : uint8_t {
  PARALLEL,
  FRAMED_ROSETTE,
  SCALLOPED_STAR,
  TWISTED_ROPE
};

/** @brief Scalar output of spherical polygon knotwork. */
enum class KnotworkOutput : uint8_t { RIBBONS, PHASE };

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
      static_cast<uint8_t>(KnotworkMotif::PARALLEL); ///< Multi-band motif.
  uint8_t output =
      static_cast<uint8_t>(KnotworkOutput::RIBBONS); ///< Scalar output.
};

/** @brief Face plane selector and unit-edge tangent basis for one K-gon. */
struct PolygonFaceFrame {
  math::Vector selector{}; ///< Outward normal divided by plane height.
  math::Vector ex{};       ///< Tangent x-axis scaled by 1 / edge_length.
  math::Vector ey{};       ///< Tangent y-axis scaled by 1 / edge_length.
  uint8_t sides = 3;       ///< Polygon side count K in [3, 10].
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
      rotations{}; ///< Cosine and sine of each edge's rotation.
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
      const float radius = 0.5f / sinf(math::PI_F / static_cast<float>(sides));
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
  static constexpr size_t MAX_FACES = 92; ///< Snub dodecahedron face count.
  static constexpr size_t MAX_PAIRS = 46; ///< Max antipodal face pairs.

  std::array<PolygonFaceFrame, MAX_FACES> faces{};           ///< Face frames.
  std::array<std::array<uint8_t, 2>, MAX_PAIRS> antipodes{}; ///< Pairs.
  const knotwork_detail::PolygonGeometries *polygons =
      nullptr;            ///< Regular face geometry.
  uint8_t face_count = 0; ///< Active face count.
  uint8_t pair_count = 0; ///< Active antipodal pairs (0 if non-symmetric).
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
  // no death case: the Platonic and Archimedean roster fits the face table.
  HS_CHECK(num_faces <= PolygonSolidTable::MAX_FACES,
           "sphere knotwork: solid exceeds face budget");

  table.polygons = &polygon_geometries();
  table.face_count = static_cast<uint8_t>(num_faces);
  size_t face_start = 0;
  for (size_t f = 0; f < num_faces; ++f) {
    const uint8_t sides = mesh.face_counts[f];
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
    table.faces[f] = {selector, ex, ey, sides};
    face_start += sides;
  }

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

inline constexpr int STRAND_SEGMENTS = 5; ///< Line segments per strand.
inline constexpr float STRAND_STEP =
    1.0f / STRAND_SEGMENTS;         ///< Parameter step.
inline constexpr int MAX_BANDS = 3; ///< Largest number of bands.
inline constexpr int MAX_STRANDS = MAX_POLYGON_SIDES * MAX_BANDS; ///< Per face.

/// Vertices on the tessellated ribbon centerline.
using RibbonPolyline = std::array<FacePoint2D, STRAND_SEGMENTS + 1>;

/** @brief Quadratic strand in edge-normalized coordinates. */
struct Ribbon {
  FacePoint2D start;   ///< Starting port.
  FacePoint2D control; ///< Control point.
  FacePoint2D end;     ///< Ending port.

  /** @param i Vertex index along the tessellated ribbon.
   * @return Vertex position. */
  HS_HOT_INLINE FacePoint2D vertex(int i) const {
    const float t = static_cast<float>(i) * STRAND_STEP;
    const float u = 1.0f - t;
    return {u * u * start.x + 2.0f * u * t * control.x + t * t * end.x,
            u * u * start.y + 2.0f * u * t * control.y + t * t * end.y};
  }

  /** @return Tessellated ribbon centerline. */
  HS_HOT_INLINE RibbonPolyline polyline() const {
    RibbonPolyline line;
    for (int i = 0; i <= STRAND_SEGMENTS; ++i)
      line[i] = vertex(i);
    return line;
  }

  /** @param q Query point.
   * @param margin Maximum relevant distance.
   * @return Whether the query misses the expanded control-point bounds. */
  HS_HOT_INLINE bool outside(FacePoint2D q, float margin) const {
    return q.x < std::min({start.x, control.x, end.x}) - margin ||
           q.x > std::max({start.x, control.x, end.x}) + margin ||
           q.y < std::min({start.y, control.y, end.y}) - margin ||
           q.y > std::max({start.y, control.y, end.y}) + margin;
  }
};

/** @brief Polygon strand construction for one weave order. */
struct RibbonShape {
  float pull_factor;   ///< Ordinary inward control-point pull.
  float corner_pull;   ///< Inward control-point pull at corners.
  uint8_t sides;       ///< Polygon side count.
  uint8_t bands;       ///< Strands starting on each edge.
  uint8_t base_skip;   ///< Edge stride of ordinary strands.
  KnotworkMotif motif; ///< Ribbon arrangement.

  constexpr bool operator==(const RibbonShape &) const = default;

  /** @param b Starting band.
   * @return Edge stride for that band. */
  HS_HOT_INLINE int skip_for(int b) const {
    if (bands > 1 && b == 0) {
      if (motif == KnotworkMotif::FRAMED_ROSETTE)
        return sides - 1;
      if (motif == KnotworkMotif::SCALLOPED_STAR)
        return 0;
    }
    return base_skip;
  }

  /** @param a First ribbon index.
   * @param b Second ribbon index.
   * @return Whether two nested returns may touch without crossing. */
  bool nested_returns(int a, int b) const {
    if (a / bands != b / bands || motif == KnotworkMotif::TWISTED_ROPE)
      return false;
    return skip_for(a % bands) == 0 && skip_for(b % bands) == 0;
  }

  /** @param polygon Polygon geometry.
   * @param b Starting band.
   * @return Strand from the selected band on edge zero. */
  HS_HOT_INLINE Ribbon ribbon(const PolygonGeometry &polygon, int b) const {
    const int skip = skip_for(b);
    const bool twisted = bands > 1 && motif == KnotworkMotif::TWISTED_ROPE;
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
    FacePoint2D p{0.5f * (a.x + n_a.x * pull + z.x + n_z.x * pull),
                  0.5f * (a.y + n_a.y * pull + z.y + n_z.y * pull)};
    if (twisted && chord > 1.0e-4f) {
      const float mid_x = 0.5f * (a.x + z.x);
      const float mid_y = 0.5f * (a.y + z.y);
      const float out_sign = (mid_x * -dy + mid_y * dx) < 0.0f ? -1.0f : 1.0f;
      const float band_spread =
          static_cast<float>(b) - 0.5f * static_cast<float>(bands - 1);
      const float bow = (0.16f + 0.14f * band_spread) * out_sign;
      p.x -= dy * bow;
      p.y += dx * bow;
    }
    return {a, p, z};
  }
};

/** @brief Distance to the rendered polyline.
 * @param q Query point.
 * @param line Tessellated strand centerline.
 * @return Minimum distance and curve parameter in [0, 1]. */
HS_HOT_INLINE inline SegDist dist_bezier(FacePoint2D q,
                                         const RibbonPolyline &line) {
  float best_squared = 1.0e18f;
  float best_t = 0.0f;
  for (int i = 0; i < STRAND_SEGMENTS; ++i) {
    float t;
    const float squared = dist_segment_squared(q, line[i], line[i + 1], t);
    if (squared < best_squared) {
      best_squared = squared;
      best_t = (static_cast<float>(i) + t) * STRAND_STEP;
    }
  }
  return {sqrtf(best_squared), best_t};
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
  std::array<std::array<CrossingOrder, MAX_STRANDS>, MAX_BANDS>
      order{}; ///< Rows indexed by starting band and relative strand.
  std::array<float, 6>
      splits{}; ///< Positions between successive pair crossings.

  /** @param polygon Polygon geometry.
   * @return Tessellated centerlines in strand order. */
  HS_FLASH_MEMBER Lines centerlines(const PolygonGeometry &polygon) const {
    Lines lines{};
    for (int b = 0; b < shape.bands; ++b) {
      const auto canonical = shape.ribbon(polygon, b).polyline();
      for (int s = 0; s < shape.sides; ++s) {
        const auto rot = polygon.rotations[s];
        auto &line = lines[s * shape.bands + b];
        for (int i = 0; i <= STRAND_SEGMENTS; ++i) {
          const auto p = canonical[i];
          line[i] = {p.x * rot.x - p.y * rot.y, p.x * rot.y + p.y * rot.x};
        }
      }
    }
    return lines;
  }

  /** @param lines Tessellated centerlines.
   * @param band Starting band of a ribbon on edge zero.
   * @param visit Receives the crossings in strand order. */
  template <typename Visit>
  HS_FLASH_MEMBER void visit_crossings(const Lines &lines, int band,
                                       Visit visit) const {
    struct Hit {
      float t;
      int other;
    };
    std::array<Hit, (MAX_STRANDS - 1) * STRAND_SEGMENTS> hits;
    const auto &a = lines[band];
    bool over = (band & 1) == 0;
    for (int m = 0; m < STRAND_SEGMENTS; ++m) {
      size_t count = 0;
      const auto a0 = a[m];
      const auto a1 = a[m + 1];
      const float x_min = std::min(a0.x, a1.x);
      const float x_max = std::max(a0.x, a1.x);
      const float y_min = std::min(a0.y, a1.y);
      const float y_max = std::max(a0.y, a1.y);
      for (int other = 0; other < shape.sides * shape.bands; ++other) {
        if (other == band || shape.nested_returns(band, other))
          continue;
        const auto &b = lines[other];
        for (int n = 0; n < STRAND_SEGMENTS; ++n) {
          const auto b0 = b[n];
          const auto b1 = b[n + 1];
          if ((b0.x < x_min && b1.x < x_min) ||
              (b0.x > x_max && b1.x > x_max) ||
              (b0.y < y_min && b1.y < y_min) || (b0.y > y_max && b1.y > y_max))
            continue;
          const float t = crossing_parameter(a0, a1, b0, b1);
          if (t >= 0.0f)
            hits[count++] = {t, other};
        }
      }
      std::sort(hits.begin(), hits.begin() + count, [](Hit a, Hit b) {
        return a.t < b.t || (a.t == b.t && a.other < b.other);
      });
      // Adjacent boundary ports enter opposite checkerboard regions.
      for (size_t k = 0; k < count; ++k) {
        visit((static_cast<float>(m) + hits[k].t) * STRAND_STEP, hits[k].other,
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
      std::array<float, MAX_STRANDS> first_t;
      std::array<uint8_t, MAX_STRANDS> count{};
      visit_crossings(lines, band, [&](float t, int other, bool over) {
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
   * @param relative Other ribbon's index relative to edge zero.
   * @param t Position along the first ribbon.
   * @return State at the nearest crossing with the other ribbon. */
  HS_FLASH_MEMBER bool nearest_over(const PolygonGeometry &polygon, int band,
                                    int relative, float t) const {
    float distance = 2.0f;
    bool over = false;
    visit_crossings(centerlines(polygon), band,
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
    float inner = 0.06f;                      ///< Inward alpha fade start.
    float outer = 0.11f;                      ///< Ribbon half-width.
    KnotworkOutput output = KnotworkOutput::RIBBONS; ///< Scalar output.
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
      output = static_cast<KnotworkOutput>(params.output);

      const auto symmetry = static_cast<KnotworkSymmetry>(params.symmetry);
      const auto curve = static_cast<KnotworkCurve>(params.curve);
      const auto motif = static_cast<KnotworkMotif>(params.motif);
      const float base_pull =
          curve == KnotworkCurve::ISLAMIC
              ? 0.16f
              : (curve == KnotworkCurve::BAROQUE ? 0.56f : 0.36f);
      const float corner_pull = hs::clamp(base_pull + 0.08f, 0.16f, 0.62f);
      std::array<std::array<uint8_t, MAX_POLYGON_SIDES>,
                 MAX_POLYGON_SIDES - MIN_POLYGON_SIDES + 1>
          shape_ids{};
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
        } else {
          const int limit = std::min(static_cast<int>(ceilf(scaled)), max_idx);
          idx = std::min(static_cast<int>(math::hash01(f, seed) *
                                          static_cast<float>(limit + 1)),
                         limit);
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
          else if (idx == max_idx)
            skip = half;
          const RibbonShape shape = {
              hs::clamp(base_pull - 0.04f * order_frac, 0.12f, 0.62f),
              corner_pull,
              static_cast<uint8_t>(sides),
              static_cast<uint8_t>(bands),
              static_cast<uint8_t>(skip),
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
           params.symmetry <= static_cast<uint8_t>(KnotworkSymmetry::RANDOM) &&
           params.curve <= static_cast<uint8_t>(KnotworkCurve::BAROQUE) &&
           params.motif <= static_cast<uint8_t>(KnotworkMotif::TWISTED_ROPE) &&
           params.output <= static_cast<uint8_t>(KnotworkOutput::PHASE);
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
    const float span = fmaxf(0.01f, outer * 0.65f);
    const float shadow_limit = outer * 0.85f + span;

    struct NearStrand {
      float dist;
      float t;
      int strand;
      int band;
    };
    constexpr int MAX_NEAR = 12;
    NearStrand near[MAX_NEAR];
    int near_count = 0;
    std::array<Ribbon, MAX_BANDS> ribbons;
    std::array<RibbonPolyline, MAX_BANDS> lines;
    for (int b = 0; b < bands; ++b) {
      ribbons[b] = shape.ribbon(polygon, b);
      lines[b] = ribbons[b].polyline();
    }

    for (int s = 0; s < shape.sides; ++s) {
      const auto rot = polygon.rotations[s];
      const FacePoint2D local{q.x * rot.x + q.y * rot.y,
                              q.y * rot.x - q.x * rot.y};
      for (int b = 0; b < bands; ++b) {
        if (ribbons[b].outside(local, shadow_limit))
          continue;
        const SegDist seg = dist_bezier(local, lines[b]);
        if (seg.dist >= shadow_limit)
          continue;
        const NearStrand entry{seg.dist, seg.t, s * bands + b, b};
        if (near_count < MAX_NEAR) {
          near[near_count++] = entry;
        } else {
          int far_idx = 0;
          for (int k = 1; k < MAX_NEAR; ++k) {
            if (near[k].dist > near[far_idx].dist)
              far_idx = k;
          }
          if (seg.dist < near[far_idx].dist)
            near[far_idx] = entry;
        }
      }
    }

    if (near_count == 0)
      return {0.0f, 0.0f};

    uint16_t body_mask = 0u;
    uint16_t under[MAX_NEAR]{};
    for (int i = 0; i < near_count; ++i) {
      if (near[i].dist < outer)
        body_mask = static_cast<uint16_t>(body_mask | (1u << i));
      for (int j = i + 1; j < near_count; ++j) {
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
        const bool i_over = i_first == first_over;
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
    float d_active = outer;
    for (int i = 0; i < near_count; ++i) {
      const float a_i = 1.0f - math::smooth_ramp(inner, outer, near[i].dist);
      if (a_i <= 0.0f)
        continue;
      float vis = a_i;
      for (int j = 0; j < near_count; ++j) {
        if ((under[i] & ~occluded_mask & (1u << j)) == 0u)
          continue;
        const float under_progress =
            1.0f - hs::clamp((near[j].dist - outer * 0.85f) / span, 0.0f, 1.0f);
        vis *= math::underpass_alpha(under_progress, 0.35f);
      }
      if (vis > coverage) {
        coverage = vis;
        phase = near[i].t;
        d_active = near[i].dist;
      }
    }

    if (prepared.output == KnotworkOutput::PHASE)
      return {hs::clamp(phase, 0.0f, 1.0f), coverage};
    const float inv_outer = outer > 1.0e-4f ? 1.0f / outer : 0.0f;
    const float core =
        1.0f - 0.25f * hs::clamp(d_active * inv_outer, 0.0f, 1.0f);
    return {core, coverage};
  }
};

} // namespace Pattern
