/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file sphere_knotwork.h
 * @brief Seam-free polygon knotwork with 2, 4 or 6 ports per edge over Platonic and
 *        Archimedean solids. */

#include <array>
#include <cmath>
#include <cstdint>

#include "core/math/scalar_kernels.h"
#include "core/math/scalar_noise.h"
#include "core/memory.h"
#include "core/mesh/solids.h"
#include "core/pattern/field.h"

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
        polygon.vertices[edge] = {cosf(angle) * radius, sinf(angle) * radius};
        if (edge < sides) {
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
    math::Vector center(0.0f, 0.0f, 0.0f);
    for (uint8_t k = 0; k < sides; ++k)
      center = center + mesh.vertices[mesh.faces[face_start + k]];
    center = center * (1.0f / static_cast<float>(sides));

    math::Vector normal(0.0f, 0.0f, 0.0f);
    for (uint8_t k = 0; k < sides; ++k) {
      const math::Vector &a = mesh.vertices[mesh.faces[face_start + k]];
      const math::Vector &b =
          mesh.vertices[mesh.faces[face_start + ((k + 1) % sides)]];
      normal = normal + math::cross(a - center, b - center);
    }
    if (math::dot(normal, center) < 0.0f)
      normal = normal * -1.0f;
    normal = normal.normalized();

    const float height = math::dot(normal, center);
    const math::Vector selector = normal * (1.0f / height);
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

  // Detect true antipodal face pairs (opposite normal and equal plane height)
  // to halve selector dot products.
  table.pair_count = 0;
  bool all_paired = (num_faces & 1u) == 0u;
  for (size_t f = 0; f < num_faces && all_paired; ++f) {
    bool found = false;
    const math::Vector &sf = table.faces[f].selector;
    const float tol_sq = 1.0e-6f * math::dot(sf, sf);
    for (size_t g = 0; g < num_faces; ++g) {
      const math::Vector sum = sf + table.faces[g].selector;
      if (math::dot(sum, sum) < tol_sq) {
        found = true;
        if (f < g)
          table.antipodes[table.pair_count++] = {static_cast<uint8_t>(f),
                                                 static_cast<uint8_t>(g)};
        break;
      }
    }
    if (!found)
      all_paired = false;
  }
  if (!all_paired || table.pair_count * 2u != num_faces)
    table.pair_count = 0;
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

/** @brief Computes point-to-segment distance and parameter.
 * @param q Query point.
 * @param a Segment start.
 * @param b Segment end.
 * @return Distance and clamped parameter in [0, 1]. */
HS_HOT_INLINE inline SegDist dist_segment(FacePoint2D q, FacePoint2D a,
                                          FacePoint2D b) {
  const float pax = q.x - a.x;
  const float pay = q.y - a.y;
  const float bax = b.x - a.x;
  const float bay = b.y - a.y;
  const float denom = bax * bax + bay * bay;
  const float h = denom > 1.0e-7f
                      ? hs::clamp((pax * bax + pay * bay) / denom, 0.0f, 1.0f)
                      : 0.0f;
  const float dx = pax - bax * h;
  const float dy = pay - bay * h;
  return {sqrtf(dx * dx + dy * dy), h};
}

/** @brief Evaluates quadratic Bezier distance via a 5-segment polyline.
 * @param q Query point.
 * @param p0 Start port.
 * @param pc Control point.
 * @param p2 End port.
 * @return Minimum distance and curve parameter in [0, 1]. */
HS_HOT_INLINE inline SegDist dist_bezier(FacePoint2D q, FacePoint2D p0,
                                         FacePoint2D pc, FacePoint2D p2) {
  float best_d = 1.0e9f;
  float best_t = 0.0f;
  FacePoint2D prev = p0;
  for (int i = 1; i <= 5; ++i) {
    const float t1 = static_cast<float>(i) * 0.2f;
    const float u = 1.0f - t1;
    const FacePoint2D cur{u * u * p0.x + 2.0f * u * t1 * pc.x + t1 * t1 * p2.x,
                          u * u * p0.y + 2.0f * u * t1 * pc.y + t1 * t1 * p2.y};
    const SegDist seg = dist_segment(q, prev, cur);
    if (seg.dist < best_d) {
      best_d = seg.dist;
      best_t = (static_cast<float>(i - 1) + seg.t) * 0.2f;
    }
    prev = cur;
  }
  return {best_d, best_t};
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
    float weave = 1.0f;                       ///< Interlaced star fraction.
    uint32_t seed = 0;                        ///< Face hash stream.
    float inner = 0.06f;                      ///< Inward alpha fade start.
    float outer = 0.11f;                      ///< Ribbon half-width.
    uint8_t ports = 2;                        ///< Ports per edge (2, 4, or 6).
    KnotworkSymmetry symmetry =
        KnotworkSymmetry::SYMMETRIC;               ///< Face symmetry mode.
    KnotworkCurve curve = KnotworkCurve::CELTIC;   ///< Ribbon curvature style.
    KnotworkMotif motif = KnotworkMotif::PARALLEL; ///< Multi-band motif.
    KnotworkOutput output = KnotworkOutput::RIBBONS; ///< Scalar output.

    /** @brief Constructs default prepared controls. */
    Prepared() = default;
    /** @brief Validates and prepares knotwork controls.
     * @param params Passive knotwork controls. */
    explicit Prepared(const Params &params) {
      HS_CHECK(valid(params), "sphere knotwork: invalid parameters");
      table = polygon_solid_table(static_cast<KnotworkSolid>(params.solid));
      weave = params.weave;
      seed = static_cast<uint32_t>(lroundf(params.seed));
      ports = static_cast<uint8_t>((static_cast<int>(params.ports) + 1) * 2);
      const float width_scale = 3.0f / static_cast<float>(ports + 1);
      outer = params.line_thickness * width_scale;
      inner = fmaxf(0.0f, outer - params.line_softness * width_scale);
      symmetry = static_cast<KnotworkSymmetry>(params.symmetry);
      curve = static_cast<KnotworkCurve>(params.curve);
      motif = static_cast<KnotworkMotif>(params.motif);
      output = static_cast<KnotworkOutput>(params.output);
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

    const int sides = static_cast<int>(face.sides);
    const int ports = static_cast<int>(prepared.ports);
    const int bands = ports >> 1;
    const PolygonGeometry &polygon =
        (*table.polygons)[sides - MIN_POLYGON_SIDES];

    const int max_idx = sides - 1;
    const float scaled = prepared.weave * static_cast<float>(max_idx);
    int idx = 0;
    float order_frac = 0.0f;
    if (prepared.symmetry == KnotworkSymmetry::SYMMETRIC) {
      idx = hs::clamp(static_cast<int>(lroundf(scaled)), 0, max_idx);
      order_frac = scaled - static_cast<float>(idx);
    } else {
      const int cap = static_cast<int>(ceilf(scaled));
      if (cap > 0) {
        const int limit = cap < max_idx ? cap : max_idx;
        idx = static_cast<int>(
            math::hash01(static_cast<uint32_t>(face_idx), prepared.seed) *
            static_cast<float>(limit + 1));
        if (idx > limit)
          idx = limit;
      }
    }

    const int half = sides / 2;
    int base_skip;
    if (idx == 0) {
      base_skip = sides - 1;
    } else if (idx == 1) {
      base_skip = 0;
    } else if (idx == sides - 1) {
      base_skip = half;
    } else {
      const int raw = idx - 1;
      base_skip = raw >= half ? raw + 1 : raw;
    }

    const float base_pull =
        prepared.curve == KnotworkCurve::ISLAMIC
            ? 0.16f
            : (prepared.curve == KnotworkCurve::BAROQUE ? 0.56f : 0.36f);
    const bool twisted =
        bands > 1 && prepared.motif == KnotworkMotif::TWISTED_ROPE;

    const float inner = prepared.inner;
    const float outer = prepared.outer;
    const float span = fmaxf(0.01f, outer * 0.65f);
    const float shadow_limit = outer * 0.85f + span;

    struct NearStrand {
      float dist;
      float t;
      float tx;
      float ty;
    };
    constexpr int MAX_NEAR = 12;
    NearStrand near[MAX_NEAR];
    int near_count = 0;

    for (int s = 0; s < sides; ++s) {
      for (int b = 0; b < bands; ++b) {
        int skip = base_skip;
        if (bands > 1 && b == 0) {
          if (prepared.motif == KnotworkMotif::FRAMED_ROSETTE)
            skip = sides - 1;
          else if (prepared.motif == KnotworkMotif::SCALLOPED_STAR)
            skip = 0;
        }
        const int target_slot = twisted ? (bands + b) : (ports - 1 - b);
        const int target_edge = (s + skip) % sides;
        const FacePoint2D pos_a = polygon_port(polygon, s, b, ports);
        const FacePoint2D pos_b =
            polygon_port(polygon, target_edge, target_slot, ports);
        const auto &n_a = polygon.normals[s];
        const auto &n_b = polygon.normals[target_edge];

        const float dx = pos_b.x - pos_a.x;
        const float dy = pos_b.y - pos_a.y;
        const float chord = sqrtf(dx * dx + dy * dy);
        float pull_factor =
            skip == sides - 1
                ? hs::clamp(base_pull + 0.08f, 0.16f, 0.62f)
                : hs::clamp(base_pull - 0.04f * order_frac, 0.12f, 0.62f);
        if (sides == 3 && bands > 1 && skip == 1 && b > 0)
          pull_factor *= 0.45f;
        const float pull =
            (skip == 0 ? fmaxf(chord, 0.45f) : chord) * pull_factor;
        FacePoint2D pc{0.5f * (pos_a.x + n_a.x * pull + pos_b.x + n_b.x * pull),
                       0.5f *
                           (pos_a.y + n_a.y * pull + pos_b.y + n_b.y * pull)};
        if (twisted && chord > 1.0e-4f) {
          // Bow twisted bands outward along the chord normal away from (0,0) so
          // every skip order stays open around the face center.
          const float mid_x = 0.5f * (pos_a.x + pos_b.x);
          const float mid_y = 0.5f * (pos_a.y + pos_b.y);
          const float out_sign =
              (mid_x * -dy + mid_y * dx) < 0.0f ? -1.0f : 1.0f;
          const float band_spread =
              static_cast<float>(b) - 0.5f * static_cast<float>(bands - 1);
          const float bow = (0.16f + 0.14f * band_spread) * out_sign;
          pc.x -= dy * bow;
          pc.y += dx * bow;
        }

        const SegDist seg = dist_bezier(q, pos_a, pc, pos_b);
        if (seg.dist >= shadow_limit)
          continue;
        // Unit Bezier tangent oriented from the even port to the odd port so
        // 2D cross(t_j, t_i) > 0 strictly alternates over/under everywhere.
        const float u = 1.0f - seg.t;
        const float rx = u * (pc.x - pos_a.x) + seg.t * (pos_b.x - pc.x);
        const float ry = u * (pc.y - pos_a.y) + seg.t * (pos_b.y - pc.y);
        const float t_len = sqrtf(rx * rx + ry * ry);
        const float inv_t =
            t_len > 1.0e-5f ? ((b & 1) == 0 ? 1.0f : -1.0f) / t_len : 0.0f;
        const NearStrand entry{seg.dist, seg.t, rx * inv_t, ry * inv_t};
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

    const auto strand_over = [&](int j, int i) -> bool {
      return (near[j].tx * near[i].ty - near[j].ty * near[i].tx) > 0.05f;
    };

    // A strand only casts an underpass shadow if it is not itself covered at
    // this pixel by a strand passing over it (prevents cyclic black blotches
    // when thick ribbons overlap while preserving all basketweave gaps).
    uint16_t occluded_mask = 0u;
    for (int j = 0; j < near_count; ++j) {
      for (int k = 0; k < near_count; ++k) {
        if (k != j && near[k].dist < outer && strand_over(k, j)) {
          occluded_mask = static_cast<uint16_t>(occluded_mask | (1u << j));
          break;
        }
      }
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
        if (j == i || (occluded_mask & (1u << j)) != 0u || !strand_over(j, i))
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
