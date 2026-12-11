/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file polyhedron_quad_grid.h
 * @brief Seam-free quad-face and ortho-kite spherical grids over registry
 *        solids. */

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>

#include "core/math/cube_projection.h"
#include "core/memory.h"
#include "core/mesh/solids.h"

namespace Pattern {

/** @brief Registry solids equipped with a distinct seam-free quad/kite grid. */
enum class QuadGridSolid : uint8_t {
  CUBE,
  TETRAHEDRON,
  RHOMBIC_DODECAHEDRON,
  DELTOIDAL_ICOSITETRAHEDRON,
  RHOMBIC_TRIACONTAHEDRON,
  DELTOIDAL_HEXECONTAHEDRON
};

/** @brief Catalog ids in QuadGridSolid order. */
inline constexpr const char *QUAD_GRID_SOLID_IDS[] = {
    "cube",
    "tetrahedron",
    "rhombic-dodecahedron",
    "deltoidal-icositetrahedron",
    "rhombic-triacontahedron",
    "deltoidal-hexecontahedron"};
static_assert(std::size(QUAD_GRID_SOLID_IDS) ==
              static_cast<size_t>(QuadGridSolid::DELTOIDAL_HEXECONTAHEDRON) +
                  1);

/** @brief Face-local unit-square coordinates and weave parity. */
struct QuadFaceSample {
  uint8_t face;          ///< Quad or kite face index.
  float u;               ///< Horizontal unit-square coordinate in [0, 1].
  float v;               ///< Vertical unit-square coordinate in [0, 1].
  float major;           ///< Dominant projection magnitude.
  uint8_t parity;        ///< Face parity bit for global over/under alternation.
  uint8_t region_parity; ///< Face checkerboard offset for odd densities.
};

/** @brief Subdivided quad-grid cell and local coordinates. */
struct QuadGridSample {
  uint8_t face;          ///< Quad or kite face index.
  uint16_t cell_x;       ///< Cell column in [0, cells_per_face).
  uint16_t cell_y;       ///< Cell row in [0, cells_per_face).
  float fx;              ///< Local horizontal cell coordinate in [0, 1].
  float fy;              ///< Local vertical cell coordinate in [0, 1].
  uint8_t parity;        ///< Face parity bit for global over/under alternation.
  uint8_t region_parity; ///< Face checkerboard offset for odd densities.
};

/** @brief Projective map from a unit sphere direction to one quad's [0, 1]^2. */
struct QuadFaceHomography {
  math::Vector hu{};         ///< Numerator row for u.
  math::Vector hv{};         ///< Numerator row for v.
  math::Vector hw{};         ///< Shared projective denominator row.
  uint8_t parity = 0;        ///< Global weave parity bit.
  uint8_t region_parity = 0; ///< Face checkerboard offset for odd densities.
};

/** @brief Cached parent-face selectors and quad homographies for one solid. */
struct QuadSolidTable {
  static constexpr size_t MAX_PARENTS = 60; ///< Max convex parent faces.
  static constexpr size_t MAX_QUADS = 60;   ///< Max quad or ortho-kite faces.
  static constexpr size_t MAX_PAIRS = 30;   ///< Max antipodal parent pairs.

  std::array<math::Vector, MAX_PARENTS> selectors{}; ///< Normal / plane height.
  std::array<std::array<uint8_t, 2>, MAX_PAIRS>
      antipodes{};                                 ///< Antipodal pairs.
  std::array<uint8_t, MAX_PARENTS> quad_offsets{}; ///< First quad per parent.
  std::array<uint8_t, MAX_PARENTS>
      quad_counts{}; ///< Quads per parent (1 or K).
  std::array<QuadFaceHomography, MAX_QUADS> quads{}; ///< Projective quad maps.
  uint8_t parent_count = 0;                          ///< Active parent faces.
  uint8_t pair_count = 0; ///< Active antipodal pairs (0 if non-symmetric).
  uint8_t quad_count = 0; ///< Active quad/kite faces.
  bool ready = false;     ///< Whether this table has been built.
};

namespace quad_grid_detail {

/** @brief Builds a projective homography sending (v0,v1,v2,v3) to [0,1]^2.
 * @param v0 Corner mapped to (0, 0).
 * @param v1 Corner mapped to (1, 0).
 * @param v2 Corner mapped to (1, 1).
 * @param v3 Corner mapped to (0, 1).
 * @param selector Face plane selector satisfying `dot(v_i, selector) == 1`.
 * @return Projective rows mapping a sphere direction directly to (u, v). */
inline QuadFaceHomography make_quad_homography(const math::Vector &v0,
                                               const math::Vector &v1,
                                               const math::Vector &v2,
                                               const math::Vector &v3,
                                               const math::Vector &selector) {
  const math::Vector normal = selector.normalized();
  const math::Vector e1 = (v1 - v0).normalized();
  const math::Vector e2 = math::cross(normal, e1).normalized();

  const auto to_2d = [&](const math::Vector &v) {
    const math::Vector d = v - v0;
    return math::UnitSquarePoint{math::dot(d, e1), math::dot(d, e2)};
  };
  const auto p1 = to_2d(v1);
  const auto p2 = to_2d(v2);
  const auto p3 = to_2d(v3);

  const float d1x = p1.u - p2.u;
  const float d1y = p1.v - p2.v;
  const float d2x = p3.u - p2.u;
  const float d2y = p3.v - p2.v;
  const float sx = p2.u - p1.u - p3.u;
  const float sy = p2.v - p1.v - p3.v;
  const float det = d1x * d2y - d1y * d2x;
  const float inv_det = fabsf(det) > 1.0e-7f ? 1.0f / det : 0.0f;
  const float g = (sx * d2y - sy * d2x) * inv_det;
  const float h = (d1x * sy - d1y * sx) * inv_det;

  const float a = (1.0f + g) * p1.u;
  const float c = (1.0f + g) * p1.v;
  const float b = (1.0f + h) * p3.u;
  const float d = (1.0f + h) * p3.v;

  const math::Vector ex = e1 - selector * math::dot(v0, e1);
  const math::Vector ey = e2 - selector * math::dot(v0, e2);

  const math::Vector hu = ex * d - ey * b;
  const math::Vector hv = ey * a - ex * c;
  const math::Vector hw =
      ex * (c * h - d * g) + ey * (b * g - a * h) + selector * (a * d - b * c);
  return {hu, hv, hw};
}

/** @brief Maps a QuadGridSolid to its generator in the Solids registry.
 * @param solid Selected quad-grid solid (must not be CUBE).
 * @return Registry entry building the base PolyMesh. */
inline const Solids::Entry &registry_entry(QuadGridSolid solid) {
  switch (solid) {
  case QuadGridSolid::TETRAHEDRON:
    return Solids::get_entry(
        static_cast<size_t>(Solids::BaseMesh::TETRAHEDRON));
  case QuadGridSolid::RHOMBIC_DODECAHEDRON:
    return Solids::get_entry(
        static_cast<size_t>(Solids::BaseMesh::RHOMBIC_DODECAHEDRON));
  case QuadGridSolid::DELTOIDAL_ICOSITETRAHEDRON:
    return Solids::get_entry(
        static_cast<size_t>(Solids::BaseMesh::DELTOIDAL_ICOSITETRAHEDRON));
  case QuadGridSolid::RHOMBIC_TRIACONTAHEDRON:
    return Solids::get_entry(
        static_cast<size_t>(Solids::BaseMesh::RHOMBIC_TRIACONTAHEDRON));
  case QuadGridSolid::DELTOIDAL_HEXECONTAHEDRON:
    return Solids::get_entry(
        static_cast<size_t>(Solids::BaseMesh::DELTOIDAL_HEXECONTAHEDRON));
  case QuadGridSolid::CUBE:
    break;
  }
  return Solids::get_entry(static_cast<size_t>(Solids::BaseMesh::CUBE));
}

/** @brief Populates a QuadSolidTable from a registry solid's PolyMesh.
 * @param solid Selected quad-grid solid (must not be CUBE).
 * @param table Destination table populated in place. */
inline HS_FLASH_MEMBER void build_quad_solid_table(QuadGridSolid solid,
                                                   QuadSolidTable &table) {
  ScratchScope keep_a(scratch_arena_a);
  ScratchScope keep_b(scratch_arena_b);
  const PolyMesh mesh =
      registry_entry(solid).generate(scratch_arena_a, scratch_arena_b);
  const size_t num_faces = mesh.num_faces();
  const size_t num_verts = mesh.num_vertices();
  // no death case: the quad-grid registry solids fit the parent table.
  HS_CHECK(num_faces <= QuadSolidTable::MAX_PARENTS,
           "quad grid: solid exceeds parent face budget");

  // Vertex degrees canonically anchor quad corner v0 on kites and rhombi.
  auto *degrees = scratch_arena_b.allocate_n<uint8_t>(num_verts);
  std::fill_n(degrees, num_verts, uint8_t{0});
  for (size_t i = 0; i < mesh.get_faces_size(); ++i)
    ++degrees[mesh.faces[i]];

  table.parent_count = static_cast<uint8_t>(num_faces);
  table.quad_count = 0;

  // Store 4 corner vertex keys per quad for BFS weave-parity assignment.
  struct QuadEdgeInfo {
    std::array<math::Vector, 4> corners{};
  };
  auto *quad_corners =
      scratch_arena_b.allocate_n<QuadEdgeInfo>(QuadSolidTable::MAX_QUADS);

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
    table.selectors[f] = selector;
    table.quad_offsets[f] = table.quad_count;

    const auto on_plane = [&](const math::Vector &v) {
      return v * (1.0f / math::dot(v, selector));
    };

    if (sides == 4) {
      std::array<uint16_t, 4> idx{};
      std::array<math::Vector, 4> verts{};
      for (uint8_t k = 0; k < 4; ++k) {
        idx[k] = mesh.faces[face_start + k];
        verts[k] = on_plane(mesh.vertices[idx[k]]);
      }
      // Ensure CCW winding around outward normal.
      if (math::dot(math::cross(verts[1] - verts[0], verts[2] - verts[0]),
                    normal) < 0.0f) {
        std::swap(idx[1], idx[3]);
        std::swap(verts[1], verts[3]);
      }
      // Canonical anchor v0: lowest vertex degree, tie-broken by shortest edges.
      uint8_t best = 0;
      float best_len = 1.0e9f;
      uint8_t best_deg = 255;
      for (uint8_t k = 0; k < 4; ++k) {
        const uint8_t deg = degrees[idx[k]];
        const math::Vector &prev = verts[(k + 3) & 3];
        const math::Vector &curr = verts[k];
        const math::Vector &next = verts[(k + 1) & 3];
        const float len = (curr - prev).length() + (next - curr).length();
        if (deg < best_deg || (deg == best_deg && len + 1.0e-4f < best_len)) {
          best_deg = deg;
          best_len = len;
          best = k;
        }
      }
      const math::Vector &v0 = verts[best];
      const math::Vector &v1 = verts[(best + 1) & 3];
      const math::Vector &v2 = verts[(best + 2) & 3];
      const math::Vector &v3 = verts[(best + 3) & 3];
      const uint8_t q = table.quad_count++;
      table.quads[q] = make_quad_homography(v0, v1, v2, v3, selector);
      quad_corners[q].corners = {v0.normalized(), v1.normalized(),
                                 v2.normalized(), v3.normalized()};
      table.quad_counts[f] = 1;
    } else {
      // Ortho barycentric kite split: K congruent kites per K-gon face.
      std::array<math::Vector, 5> verts{};
      for (uint8_t k = 0; k < sides; ++k)
        verts[k] = on_plane(mesh.vertices[mesh.faces[face_start + k]]);
      if (math::dot(math::cross(verts[1] - verts[0], verts[2] - verts[0]),
                    normal) < 0.0f) {
        for (uint8_t k = 0; k < sides / 2; ++k)
          std::swap(verts[k], verts[sides - 1 - k]);
      }
      const math::Vector plane_center = on_plane(center);
      table.quad_counts[f] = sides;
      for (uint8_t k = 0; k < sides; ++k) {
        const math::Vector &prev = verts[(k + sides - 1) % sides];
        const math::Vector &curr = verts[k];
        const math::Vector &next = verts[(k + 1) % sides];
        const math::Vector m_prev = (prev + curr) * 0.5f;
        const math::Vector m_next = (curr + next) * 0.5f;
        const uint8_t q = table.quad_count++;
        table.quads[q] =
            make_quad_homography(plane_center, m_prev, curr, m_next, selector);
        quad_corners[q].corners = {plane_center.normalized(),
                                   m_prev.normalized(), curr.normalized(),
                                   m_next.normalized()};
      }
    }
    face_start += sides;
  }

  // Detect true antipodal parent face pairs (opposite normal and equal plane
  // height) to halve selector dot products.
  table.pair_count = 0;
  bool all_paired = (num_faces & 1u) == 0u;
  for (size_t f = 0; f < num_faces && all_paired; ++f) {
    bool found = false;
    const math::Vector &sf = table.selectors[f];
    const float tol_sq = 1.0e-6f * math::dot(sf, sf);
    for (size_t g = 0; g < num_faces; ++g) {
      const math::Vector sum = sf + table.selectors[g];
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

  // Propagate weave and corner checkerboard parity across shared edges.
  std::array<bool, QuadSolidTable::MAX_QUADS> visited{};
  std::array<uint8_t, QuadSolidTable::MAX_QUADS> queue{};
  size_t head = 0;
  size_t tail = 0;
  visited[0] = true;
  table.quads[0].parity = 0;
  queue[tail++] = 0;

  const auto near_pt = [](const math::Vector &a, const math::Vector &b) {
    const math::Vector d = a - b;
    return math::dot(d, d) < 1.0e-5f;
  };
  while (head < tail) {
    const uint8_t qa = queue[head++];
    for (uint8_t ea = 0; ea < 4; ++ea) {
      const math::Vector &a0 = quad_corners[qa].corners[ea];
      const math::Vector &a1 = quad_corners[qa].corners[(ea + 1) & 3];
      for (uint8_t qb = 0; qb < table.quad_count; ++qb) {
        if (qb == qa || visited[qb])
          continue;
        for (uint8_t eb = 0; eb < 4; ++eb) {
          const math::Vector &b0 = quad_corners[qb].corners[eb];
          const math::Vector &b1 = quad_corners[qb].corners[(eb + 1) & 3];
          const bool same_dir = near_pt(a0, b0) && near_pt(a1, b1);
          const bool rev_dir = near_pt(a0, b1) && near_pt(a1, b0);
          if (!same_dir && !rev_dir)
            continue;
          // Edges 0,2 are constant-v (u runs along edge); 1,3 are constant-u.
          // Edges 2,3 traverse their running coordinate from 1 down to 0.
          const bool swap_axes = ((ea ^ eb) & 1u) != 0u;
          const bool coord_rev = rev_dir ^ (ea >= 2) ^ (eb >= 2);
          // Bit 0 stores even-N parity; bit 1 stores odd-N parity.
          const bool a_high = ea == 1 || ea == 2;
          const bool b_high = eb == 1 || eb == 2;
          const bool flip_even = (a_high == b_high) ^ coord_rev ^ swap_axes;
          const bool flip_odd = !swap_axes;
          const uint8_t pa = table.quads[qa].parity;
          const uint8_t pb_even =
              static_cast<uint8_t>((pa & 1u) ^ (flip_even ? 1u : 0u));
          const uint8_t pb_odd =
              static_cast<uint8_t>(((pa >> 1u) & 1u) ^ (flip_odd ? 1u : 0u));
          table.quads[qb].parity =
              static_cast<uint8_t>(pb_even | (pb_odd << 1u));
          // Match the local checkerboard colours at the shared edge's first corner.
          table.quads[qb].region_parity = static_cast<uint8_t>(
              table.quads[qa].region_parity ^ ((ea ^ eb ^ rev_dir) & 1u));
          visited[qb] = true;
          queue[tail++] = qb;
          break;
        }
      }
    }
  }
  table.ready = true;
}

/** @brief Lazily builds and returns the cached table for a non-cube solid.
 * @tparam Solid Selected quad-grid solid.
 * @return Immutable cached quad table. */
template <QuadGridSolid Solid>
inline const QuadSolidTable &cached_quad_table() {
  static QuadSolidTable table{};
  if (!table.ready)
    build_quad_solid_table(Solid, table);
  return table;
}

} // namespace quad_grid_detail

/** @brief Resolves the cached QuadSolidTable for a solid, or null for CUBE.
 * @param solid Selected quad-grid solid.
 * @return Pointer to the solid's cached table, or nullptr for CUBE. */
inline const QuadSolidTable *quad_solid_table(QuadGridSolid solid) {
  switch (solid) {
  case QuadGridSolid::CUBE:
    return nullptr;
  case QuadGridSolid::TETRAHEDRON:
    return &quad_grid_detail::cached_quad_table<QuadGridSolid::TETRAHEDRON>();
  case QuadGridSolid::RHOMBIC_DODECAHEDRON:
    return &quad_grid_detail::cached_quad_table<
        QuadGridSolid::RHOMBIC_DODECAHEDRON>();
  case QuadGridSolid::DELTOIDAL_ICOSITETRAHEDRON:
    return &quad_grid_detail::cached_quad_table<
        QuadGridSolid::DELTOIDAL_ICOSITETRAHEDRON>();
  case QuadGridSolid::RHOMBIC_TRIACONTAHEDRON:
    return &quad_grid_detail::cached_quad_table<
        QuadGridSolid::RHOMBIC_TRIACONTAHEDRON>();
  case QuadGridSolid::DELTOIDAL_HEXECONTAHEDRON:
    return &quad_grid_detail::cached_quad_table<
        QuadGridSolid::DELTOIDAL_HEXECONTAHEDRON>();
  }
  return nullptr;
}

/** @brief Projects a direction onto a solid's quad or ortho-kite [0, 1]^2 face.
 * @param direction Unit sphere direction.
 * @param table Cached quad table from quad_solid_table(), or null for CUBE.
 * @return Face index, unit-square coordinates, major magnitude and parity. */
HS_HOT_INLINE inline QuadFaceSample
project_quad_solid_face(const math::Vector &direction,
                        const QuadSolidTable *table) {
  if (!table) {
    static constexpr uint8_t CUBE_PARITY[6] = {0, 0, 0, 0, 1, 1};
    const math::EquiangularCubeFace f =
        math::project_equiangular_cube_face(direction);
    return {f.face, f.u, f.v, f.major, CUBE_PARITY[f.face], 0};
  }
  uint8_t parent = 0;
  float nearest;
  if (table->pair_count != 0) {
    const float first =
        math::dot(direction, table->selectors[table->antipodes[0][0]]);
    nearest = fabsf(first);
    parent = table->antipodes[0][first < 0.0f];
    for (uint8_t pair = 1; pair < table->pair_count; ++pair) {
      const float d =
          math::dot(direction, table->selectors[table->antipodes[pair][0]]);
      const float ad = fabsf(d);
      if (ad > nearest) {
        nearest = ad;
        parent = table->antipodes[pair][d < 0.0f];
      }
    }
  } else {
    nearest = math::dot(direction, table->selectors[0]);
    for (uint8_t f = 1; f < table->parent_count; ++f) {
      const float d = math::dot(direction, table->selectors[f]);
      if (d > nearest) {
        nearest = d;
        parent = f;
      }
    }
  }

  const uint8_t offset = table->quad_offsets[parent];
  const uint8_t count = table->quad_counts[parent];
  uint8_t best_q = offset;
  float best_u = 0.5f;
  float best_v = 0.5f;
  if (count == 1) {
    const auto &q = table->quads[offset];
    const float inv_w = 1.0f / math::dot(direction, q.hw);
    best_u = hs::clamp(math::dot(direction, q.hu) * inv_w, 0.0f, 1.0f);
    best_v = hs::clamp(math::dot(direction, q.hv) * inv_w, 0.0f, 1.0f);
  } else {
    float best_margin = -1.0e9f;
    for (uint8_t k = 0; k < count; ++k) {
      const auto &q = table->quads[offset + k];
      const float w = math::dot(direction, q.hw);
      if (fabsf(w) < 1.0e-7f)
        continue;
      const float inv_w = 1.0f / w;
      const float u = math::dot(direction, q.hu) * inv_w;
      const float v = math::dot(direction, q.hv) * inv_w;
      const float margin = fminf(fminf(u, 1.0f - u), fminf(v, 1.0f - v));
      if (margin > best_margin) {
        best_margin = margin;
        best_q = static_cast<uint8_t>(offset + k);
        best_u = u;
        best_v = v;
      }
    }
    best_u = hs::clamp(best_u, 0.0f, 1.0f);
    best_v = hs::clamp(best_v, 0.0f, 1.0f);
  }
  return {best_q,
          best_u,
          best_v,
          nearest,
          table->quads[best_q].parity,
          table->quads[best_q].region_parity};
}

/** @brief Samples an integer-subdivided quad-solid grid on the unit sphere.
 * @param direction Unit sphere direction.
 * @param table Cached quad table, or null for CUBE.
 * @param cells_per_face Positive cell count along each quad edge.
 * @return Face index, integer cell indices, local cell coordinates and parity. */
HS_HOT_INLINE inline QuadGridSample
project_quad_solid_grid(const math::Vector &direction,
                        const QuadSolidTable *table, int cells_per_face) {
  const QuadFaceSample face = project_quad_solid_face(direction, table);
  const float n = static_cast<float>(cells_per_face);
  const float gx = face.u * n;
  const float gy = face.v * n;
  int ix = static_cast<int>(gx);
  int iy = static_cast<int>(gy);
  if (ix >= cells_per_face)
    ix = cells_per_face - 1;
  if (ix < 0)
    ix = 0;
  if (iy >= cells_per_face)
    iy = cells_per_face - 1;
  if (iy < 0)
    iy = 0;
  const uint8_t parity =
      table ? static_cast<uint8_t>((face.parity >> (cells_per_face & 1)) & 1u)
            : face.parity;
  return {face.face,
          static_cast<uint16_t>(ix),
          static_cast<uint16_t>(iy),
          gx - static_cast<float>(ix),
          gy - static_cast<float>(iy),
          parity,
          face.region_parity};
}

} // namespace Pattern
