/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 *
 * Shared mesh fixtures, vertex checks, morph recipes, probes, and sliver gates.
 */
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <map>
#include <span>
#include <vector>
#include "core/mesh/mesh.h"
#include "core/mesh/solids.h"
#include "core/memory.h"
#include "tests/test_harness.h"
#include "tests/vec_test_util.h"

namespace hs_test {

/** @brief Two disjoint arenas backed by equal halves of one buffer. */
struct HalvedArena {
  Arena first;  ///< Arena at the start of the buffer.
  Arena second; ///< Arena at the midpoint of the buffer.

  /** @brief Splits the backing buffer.
   * @tparam N Buffer length in bytes.
   * @param buffer Backing storage for both arenas. */
  template <size_t N>
  explicit HalvedArena(uint8_t (&buffer)[N])
      : first(buffer, N / 2), second(buffer + N / 2, N / 2) {}
};

/** @brief Closest point in a set. */
struct NearestPoint {
  size_t index;   ///< First minimizing index.
  float distance; ///< Euclidean distance to the query.
};

/** @brief Finds the nearest point by exhaustive search.
 * @param query Reference position.
 * @param points Candidate positions.
 * @return First closest point, or the span size and infinity if none is finite. */
inline NearestPoint nearest_point(const math::Vector &query,
                                  std::span<const math::Vector> points) {
  size_t index = points.size();
  float best_sq = std::numeric_limits<float>::infinity();
  for (size_t i = 0; i < points.size(); ++i) {
    const float d = math::distance_squared(query, points[i]);
    if (d < best_sq) {
      best_sq = d;
      index = i;
    }
  }
  return {index, std::sqrt(best_sq)};
}

/** The identity truncate depth the smooth path sweeps to (the "uniform" Conway
 * depth). */
inline constexpr float RECONCILE_TRUNCATE_T = 1.0f / 3.0f;

/**
 * @brief Unsigned angle at corner `k` of a face, in degrees.
 * @param m Mesh owning the vertices.
 * @param idx Start of the face's index run.
 * @param count Sides in the face.
 * @param k Corner to measure.
 * @return The classifier's corner angle.
 */
inline float classifier_angle_deg(const PolyMesh &m, const uint16_t *idx,
                                  int count, int k) {
  const int prev_k = k == 0 ? count - 1 : k - 1;
  const int next_k = k + 1 == count ? 0 : k + 1;
  return MeshOps::face_corner_angle_deg(
      m.vertices[idx[prev_k]], m.vertices[idx[k]], m.vertices[idx[next_k]]);
}

/**
 * @brief Builds a PolyMesh from a Solids::* descriptor into the given arena.
 * @tparam Solid Solids::* descriptor type providing vertices,
 *               face_counts, and faces.
 * @param mesh Destination mesh; its vertex/face arrays are bound and filled.
 * @param arena Arena from which the mesh arrays are allocated.
 */
template <typename Solid>
inline void build_solid(PolyMesh &mesh, Arena &arena) {
  mesh = Solids::to_polymesh<Solid>(arena);
}

/**
 * @brief Compiles a solid into a mesh backed by the geometry arena.
 * @tparam Solid Solids descriptor type.
 * @param dst Destination mesh.
 * @param geometry Arena backing the output arrays.
 * @param scratch Scratch arena for mesh compilation.
 */
template <typename Solid>
inline void compile_solid(MeshState &dst, Arena &geometry, Arena &scratch) {
  static uint8_t storage[1 << 14];
  Arena seed(storage, sizeof(storage));
  PolyMesh poly;
  build_solid<Solid>(poly, seed);
  MeshOps::compile(poly, dst, geometry, scratch);
}

/** Step table for the ambo/relax/hk54/needle test-fixture recipe. */
inline constexpr Solids::OpStep
    TRUNCATED_ICOSAHEDRON_AMBO_RELAX_HK54_NEEDLE_STEPS[] = {
        {Solids::Op::AMBO},
        {.op = Solids::Op::RELAX,
         .bake = &Solids::RelaxBakes::truncated_icosahedron_ambo_converged},
        {Solids::Op::HANKIN, 54.0f * Solids::IslamicStarPatterns::D2R},
        {Solids::Op::NEEDLE}};
inline constexpr Solids::Recipe
    TRUNCATED_ICOSAHEDRON_AMBO_RELAX_HK54_NEEDLE_RECIPE =
        Solids::make_recipe(Solids::BaseMesh::TRUNCATED_ICOSAHEDRON,
                            TRUNCATED_ICOSAHEDRON_AMBO_RELAX_HK54_NEEDLE_STEPS);

/**
 * @brief Adapts the plain dodecahedron to the seed function-pointer signature
 *        the mesh probe site tables hold.
 * @param a Output arena for the built mesh.
 * @param b Scratch arena for the intermediate meshes.
 * @return The dodecahedron, allocated in @p a.
 */
inline PolyMesh probe_dodecahedron(Arena &a, Arena &b) {
  return Solids::Platonic::dodecahedron(a, b);
}

/**
 * @brief Builds the needle partition-probe seed: the ambo /
 *        relax(100) / hankin(54 deg) prefix of
 *        TRUNCATED_ICOSAHEDRON_AMBO_RELAX_HK54_NEEDLE_STEPS.
 * @param a Output arena for the built mesh.
 * @param b Scratch arena for the intermediate meshes.
 * @return The hankin(54 deg) arrival, allocated in @p a.
 * @details The relax runs live at 100 iterations, not from the fixture step's
 *          baked payload.
 */
inline PolyMesh build_ticosa_ambo_relax100_hk54(Arena &a, Arena &b) {
  using Solids::IslamicStarPatterns::D2R;
  return Solids::SolidBuilder(Solids::Archimedean::truncated_icosahedron(a, b),
                              a, b)
      .ambo()
      .relax(100)
      .hankin(54.0f * D2R)
      .build();
}

/**
 * @brief Verifies the mesh has vertices and that every one lies on the unit
 *        sphere to within tol.
 * @param m Mesh whose vertices are checked.
 * @param tol Absolute tolerance on the deviation of each vertex length from 1.0.
 * @details Reports the worst deviation across all vertices.
 */
inline void check_all_unit_vertices(const PolyMesh &m, float tol) {
  HS_EXPECT_TRUE(m.vertices.size() > 0);
  float worst = 0.0f;
  for (size_t i = 0; i < m.vertices.size(); ++i)
    worst = fold_worst(worst, std::fabs(m.vertices[i].length() - 1.0f));
  HS_EXPECT_LE(worst, tol);
}

/**
 * @brief Verifies the sum of face_counts equals the flat face-index array length.
 * @param m Mesh whose face_counts and faces arrays are checked.
 * @return Whether the nonempty face runs cover the index array.
 */
inline bool check_face_counts_consistent(const PolyMesh &m) {
  HS_EXPECT_TRUE(m.face_counts.size() > 0);
  size_t total = 0;
  for (size_t i = 0; i < m.face_counts.size(); ++i)
    total += m.face_counts[i];
  HS_EXPECT_EQ(total, m.faces.size());
  return m.face_counts.size() > 0 && total == m.faces.size();
}

/**
 * @brief Verifies every face index references a valid vertex.
 * @param m Mesh whose face indices are checked against the vertex count.
 * @return Whether the nonempty array contains only valid indices.
 * @details The index array must be non-empty. Reports the largest index found
 *          rather than asserting per entry.
 */
inline bool check_indices_in_range(const PolyMesh &m) {
  HS_EXPECT_TRUE(m.faces.size() > 0);
  size_t v = m.vertices.size();
  size_t max_index = 0;
  for (size_t i = 0; i < m.faces.size(); ++i)
    max_index = std::max<size_t>(max_index, m.faces[i]);
  HS_EXPECT_LT(max_index, v);
  return m.faces.size() > 0 && max_index < v;
}

/**
 * @brief Visits each directed edge in packed face-loop order.
 * @param m Mesh supplying the face loops.
 * @param visit Callback receiving the start and end vertex indices.
 */
template <typename Fn>
inline void for_each_face_edge_index(const PolyMesh &m, Fn visit) {
  size_t offset = 0;
  for (const int count : m.face_counts) {
    for (int index = 0; index < count; ++index)
      visit(m.faces[offset + index], m.faces[offset + (index + 1) % count]);
    offset += count;
  }
}

/**
 * @brief Visits each directed edge in packed face-loop order.
 * @param m Mesh supplying the face loops.
 * @param visit Callback receiving the edge's endpoint vertices.
 */
template <typename Fn>
inline void for_each_face_edge(const PolyMesh &m, Fn visit) {
  for_each_face_edge_index(
      m, [&](uint16_t u, uint16_t v) { visit(m.vertices[u], m.vertices[v]); });
}

/**
 * @brief Averages chord lengths across the mesh's face loops.
 * @param m Mesh with nonempty face loops.
 * @return Mean chord length including one occurrence per incident face.
 */
inline float edge_length_mean(const PolyMesh &m) {
  double total = 0.0;
  for_each_face_edge(m, [&](const math::Vector &a, const math::Vector &b) {
    total += math::distance_between(a, b);
  });
  return static_cast<float>(total / m.faces.size());
}

/** Longest geodesic edge a healthy solid reaches, as a multiple of its median
 * edge. */
inline constexpr float MAX_SLIVER_EDGE_RATIO = 6.0f;

/**
 * @brief Verifies the longest geodesic edge is within MAX_SLIVER_EDGE_RATIO
 *        times the median edge.
 * @param m Mesh whose face edges are measured as arcs on the unit sphere.
 */
inline void check_no_sliver_edges(const PolyMesh &m) {
  size_t nonfinite = 0;
  for (const auto &vertex : m.vertices)
    nonfinite += !math::finite(vertex);
  HS_EXPECT_EQ(nonfinite, size_t{0});
  if (nonfinite != 0)
    return;
  std::vector<float> edges;
  for_each_face_edge(m, [&](const math::Vector &a, const math::Vector &b) {
    const math::Vector u = a.normalized();
    const math::Vector v = b.normalized();
    edges.push_back(
        std::acos(std::max(-1.0f, std::min(1.0f, math::dot(u, v)))));
  });
  HS_EXPECT_TRUE(!edges.empty());
  if (edges.empty())
    return;
  std::sort(edges.begin(), edges.end());
  const float median = edges[edges.size() / 2];
  HS_EXPECT_LE(edges.back(), MAX_SLIVER_EDGE_RATIO * median);
}

/** @brief Newell vector of a polygon supplied in cyclic vertex order. */
template <typename VertexAt>
inline math::Vector newell_normal(int count, VertexAt vertex_at) {
  math::Vector n(0, 0, 0);
  for (int k = 0; k < count; ++k) {
    const math::Vector curr = vertex_at(k);
    const math::Vector next = vertex_at((k + 1) % count);
    n.x += (curr.y - next.y) * (curr.z + next.z);
    n.y += (curr.z - next.z) * (curr.x + next.x);
    n.z += (curr.x - next.x) * (curr.y + next.y);
  }
  return n;
}

/** @brief Index-run offset of a PolyMesh face. */
inline size_t poly_face_offset(const PolyMesh &mesh, size_t face) {
  size_t offset = 0;
  for (size_t i = 0; i < face; ++i)
    offset += mesh.face_counts[i];
  return offset;
}

/** @brief Finds a directed graph edge, or -1 if it is absent. */
template <typename Edges, typename Node>
inline int find_directed_edge(const Edges &edges, Node from, Node to) {
  for (size_t e = 0; e < std::size(edges); ++e)
    if (edges[e].from_node == from && edges[e].to_node == to)
      return static_cast<int>(e);
  return -1;
}

/**
 * @brief Computes a face normal via Newell's method.
 * @param m Mesh owning the vertices and face-index array.
 * @param face_idx_offset Offset into m.faces where this face's indices begin.
 * @param count Number of vertices (sides) in the face.
 * @return Unnormalised normal vector for the face; its magnitude is twice the
 *         planar face area.
 */
inline math::Vector face_newell_normal(const PolyMesh &m,
                                       size_t face_idx_offset, int count) {
  return newell_normal(
      count, [&](int k) { return m.vertices[m.faces[face_idx_offset + k]]; });
}

/**
 * @brief Computes a face's Newell area vector.
 * @param m Mesh owning the vertices and face-index array.
 * @param face_idx_offset Offset into m.faces where this face's indices begin.
 * @param count Number of vertices (sides) in the face.
 * @return Face normal scaled to the planar face area — half
 *         face_newell_normal(), which carries twice the area.
 */
inline math::Vector face_area_vector(const PolyMesh &m, size_t face_idx_offset,
                                     int count) {
  return face_newell_normal(m, face_idx_offset, count) * 0.5f;
}

/** @brief Sums the positions at a face's vertex indices.
 * @param vertices Mesh vertex positions.
 * @param indices Face's vertex indices.
 * @param count Number of indices.
 * @return Sum in face-index order. */
inline math::Vector face_vertex_sum(const ArenaVector<math::Vector> &vertices,
                                    const uint16_t *indices, int count) {
  math::Vector sum(0, 0, 0);
  for (int k = 0; k < count; ++k)
    sum = sum + vertices[indices[k]];
  return sum;
}

/**
 * @brief Sums a face's vertex positions.
 * @param m Mesh owning the vertices and face-index array.
 * @param face_idx_offset Offset into m.faces where this face's indices begin.
 * @param count Number of vertices (sides) in the face.
 * @return Sum in face-index order.
 */
inline math::Vector face_vertex_sum(const PolyMesh &m, size_t face_idx_offset,
                                    int count) {
  return face_vertex_sum(m.vertices, m.faces.data() + face_idx_offset, count);
}

/** @brief Computes the unweighted centroid of a face's vertex positions.
 * @param m Mesh owning the vertices and face-index array.
 * @param face_idx_offset Offset of the face's first index.
 * @param count Number of face vertices.
 * @return Arithmetic mean of the vertex positions. */
inline math::Vector face_centroid_pos(const PolyMesh &m, size_t face_idx_offset,
                                      int count) {
  return face_vertex_sum(m, face_idx_offset, count) *
         (1.0f / static_cast<float>(count));
}

/**
 * @brief Projects a face's vertex-average centroid onto the unit sphere.
 * @param m Mesh owning the vertices and face-index array.
 * @param face_idx_offset Offset into m.faces where this face's indices begin.
 * @param count Number of vertices (sides) in the face.
 * @return Normalised centroid direction.
 */
inline math::Vector face_centroid_unit(const PolyMesh &m,
                                       size_t face_idx_offset, int count) {
  return face_vertex_sum(m, face_idx_offset, count).normalized();
}

/** @brief Projects a compiled face's centroid onto the unit sphere.
 * @param m Compiled mesh.
 * @param face Face index.
 * @return Normalized centroid direction. */
inline math::Vector face_centroid_unit(const MeshState &m, size_t face) {
  const auto offset = m.get_face_offsets_data()[face];
  const auto count = m.get_face_counts_data()[face];
  return face_vertex_sum(m.vertices, m.get_faces_data() + offset, count)
      .normalized();
}

/** @brief Copies face-indexed geometry into renderer storage.
 * @param mesh Destination mesh.
 * @param arena Arena backing its arrays.
 * @param vertices Vertex positions.
 * @param face_counts Vertex count of each face.
 * @param faces Concatenated face vertex indices. */
inline void build_meshstate(MeshState &mesh, Arena &arena,
                            std::span<const math::Vector> vertices,
                            std::span<const uint8_t> face_counts,
                            std::span<const uint16_t> faces) {
  mesh.vertices.bind(arena, vertices.size());
  mesh.face_counts.bind(arena, face_counts.size());
  mesh.face_offsets.bind(arena, face_counts.size());
  mesh.faces.bind(arena, faces.size());
  for (const auto &vertex : vertices)
    mesh.vertices.push_back(vertex);
  size_t offset = 0;
  for (const uint8_t count : face_counts) {
    mesh.face_counts.push_back(count);
    mesh.face_offsets.push_back(static_cast<uint16_t>(offset));
    offset += count;
  }
  HS_EXPECT_EQ(offset, faces.size());
  for (const uint16_t index : faces)
    mesh.faces.push_back(index);
}

/** @brief Builds an icosahedron into caller-owned arenas. */
inline void build_icosahedron_meshstate(Arena &seed_a, Arena &seed_b,
                                        Arena &geometry, MeshState &mesh) {
  const PolyMesh base = Solids::Platonic::icosahedron(seed_a, seed_b);
  build_meshstate(mesh, geometry, {base.vertices.data(), base.vertices.size()},
                  {base.face_counts.data(), base.face_counts.size()},
                  {base.faces.data(), base.faces.size()});
}

/** @brief Copies a fixed solid into mutable renderer storage, optionally omitting its last face. */
template <typename Solid>
inline void build_meshstate_solid(MeshState &mesh, Arena &arena,
                                  bool open = false) {
  const size_t face_count = Solid::face_counts.size() - (open ? 1 : 0);
  size_t index_count = 0;
  for (size_t face = 0; face < face_count; ++face)
    index_count += Solid::face_counts[face];
  std::vector<uint16_t> indices(index_count);
  for (size_t index = 0; index < index_count; ++index)
    indices[index] = static_cast<uint16_t>(Solid::faces[index]);
  build_meshstate(
      mesh, arena, Solid::vertices,
      std::span<const uint8_t>(Solid::face_counts).first(face_count), indices);
}

/**
 * @brief Asserts two meshes have equal vertex, face_counts and faces sizes.
 * @param a First mesh.
 * @param b Second mesh.
 * @return True when all three sizes match.
 */
inline bool expect_same_mesh_sizes(const PolyMesh &a, const PolyMesh &b) {
  HS_EXPECT_EQ(a.vertices.size(), b.vertices.size());
  HS_EXPECT_EQ(a.face_counts.size(), b.face_counts.size());
  HS_EXPECT_EQ(a.faces.size(), b.faces.size());
  return a.vertices.size() == b.vertices.size() &&
         a.face_counts.size() == b.face_counts.size() &&
         a.faces.size() == b.faces.size();
}

/**
 * @brief Asserts two meshes have equal sizes and identical face_counts and
 *        faces.
 * @param a First mesh.
 * @param b Second mesh.
 * @return True when all three sizes match.
 */
inline bool expect_same_connectivity(const PolyMesh &a, const PolyMesh &b) {
  if (!expect_same_mesh_sizes(a, b))
    return false;
  HS_EXPECT_EQ(std::memcmp(a.face_counts.data(), b.face_counts.data(),
                           a.face_counts.size() * sizeof(uint8_t)),
               0);
  HS_EXPECT_EQ(std::memcmp(a.faces.data(), b.faces.data(),
                           a.faces.size() * sizeof(uint16_t)),
               0);
  return true;
}

/**
 * @brief Asserts two meshes are bitwise identical: same counts and same bytes
 *        for vertices, face_counts, and faces.
 * @param m1,m2 Meshes to compare.
 */
inline void check_bitwise_equal_meshes(const PolyMesh &m1, const PolyMesh &m2) {
  if (!expect_same_connectivity(m1, m2))
    return;
  HS_EXPECT_EQ(std::memcmp(m1.vertices.data(), m2.vertices.data(),
                           m1.vertices.size() * sizeof(math::Vector)),
               0);
}

/**
 * @brief Asserts exact element equality (IEEE ==) between two meshes.
 * @param a First mesh.
 * @param b Second mesh.
 * @details Unlike check_bitwise_equal_meshes, float comparison accepts signed
 *          zero differences and rejects NaNs.
 */
inline void check_meshes_identical(const PolyMesh &a, const PolyMesh &b) {
  if (!expect_same_connectivity(a, b))
    return;
  for (size_t i = 0; i < a.vertices.size(); ++i) {
    HS_EXPECT_EQ(a.vertices[i].x, b.vertices[i].x);
    HS_EXPECT_EQ(a.vertices[i].y, b.vertices[i].y);
    HS_EXPECT_EQ(a.vertices[i].z, b.vertices[i].z);
  }
}

/**
 * @brief Newell-sum area of face fi.
 */
inline float poly_face_area(const PolyMesh &m, size_t fi) {
  return face_area_vector(m, poly_face_offset(m, fi), m.face_counts[fi])
      .length();
}

/**
 * @brief Asserts the mesh has vertices, face counts, and face indices.
 * @param m Mesh to validate.
 */
inline void check_nonempty(const PolyMesh &m) {
  HS_EXPECT_TRUE(m.vertices.size() > 0);
  HS_EXPECT_TRUE(m.face_counts.size() > 0);
  HS_EXPECT_TRUE(m.faces.size() > 0);
}

namespace conway_tests {
/**
 * @brief Counts faces whose winding produces an inward-pointing normal.
 * @param m Mesh to inspect; normals are taken relative to the mesh origin.
 * @return Number of faces whose normal disagrees with the centroid direction.
 * @details On a unit-sphere mesh, correct CCW-from-outside winding gives a
 *          normal that agrees in direction with the face centroid; a face
 *          failing this is wound backwards. Finite degenerate normals are
 *          ignored; non-finite normal lengths count as bad.
 */
inline int count_inward_winding(const PolyMesh &m) {
  int bad = 0;
  size_t offset = 0;
  for (size_t fi = 0; fi < m.face_counts.size(); ++fi) {
    int count = m.face_counts[fi];
    if (count >= 3) {
      math::Vector n = face_newell_normal(m, offset, count);
      math::Vector c = face_centroid_pos(m, offset, count);
      const float length = n.length();
      if (!std::isfinite(length) || (length > 1e-6f && math::dot(n, c) <= 0.0f))
        ++bad;
    }
    offset += count;
  }
  return bad;
}

/**
 * @brief Counts directed edges reused in the same direction by two faces.
 * @param m Mesh to inspect.
 * @return Number of duplicate same-direction directed edges.
 * @details In a manifold mesh with consistent winding, each undirected edge
 *          appears in two faces with OPPOSITE orientations. Same-direction
 *          reuse means at least one of the two faces is wound backwards.
 */
inline int count_same_direction_edge_violations(const PolyMesh &m) {
  /** @brief A single directed edge from source vertex u to destination v. */
  struct DirEdge {
    uint16_t u, v;
  };
  std::vector<DirEdge> edges;
  edges.reserve(m.faces.size());
  for_each_face_edge_index(
      m, [&](uint16_t u, uint16_t v) { edges.push_back({u, v}); });

  std::sort(edges.begin(), edges.end(), [](const DirEdge &a, const DirEdge &b) {
    return a.u != b.u ? a.u < b.u : a.v < b.v;
  });

  int dup = 0;
  for (size_t i = 1; i < edges.size(); ++i) {
    if (edges[i].u == edges[i - 1].u && edges[i].v == edges[i - 1].v)
      ++dup;
  }
  return dup;
}

/**
 * @brief Asserts the mesh is wound consistently.
 * @param m Mesh to validate.
 * @details Requires every face to point outward and no directed edge to be
 *          reused in the same direction; reports counts before each assertion.
 */
inline void check_consistent_winding(const PolyMesh &m) {
  int inward = count_inward_winding(m);
  if (inward != 0)
    std::printf("    [winding] %d / %zu faces have inward-facing normals\n",
                inward, m.face_counts.size());
  HS_EXPECT_EQ(inward, 0);

  int dups = count_same_direction_edge_violations(m);
  if (dups != 0)
    std::printf("    [winding] %d directed edges reused in same direction\n",
                dups);
  HS_EXPECT_EQ(dups, 0);
}

/** @brief Checks the shared Conway mesh invariants.
 * @param m Mesh to validate.
 * @details Checks nonempty arrays, consistent face counts, in-range indices,
 * unit vertices, and consistent winding. */
inline void check_basic_invariants(const PolyMesh &m) {
  check_nonempty(m);
  const bool counts_valid = check_face_counts_consistent(m);
  const bool indices_valid = check_indices_in_range(m);
  check_all_unit_vertices(m, 1e-3f);
  if (counts_valid && indices_valid)
    check_consistent_winding(m);
}

/**
 * @brief Checks two-face edge incidence and Euler characteristic V - E + F == 2.
 * @param m Mesh to validate.
 * @details Every undirected edge must be shared by exactly two faces; the scan
 *          reports the extreme fan-out across all edges. Vertex-fan
 *          connectivity and connectedness are not checked.
 */
inline void check_euler_characteristic_two(const PolyMesh &m) {
  std::vector<std::pair<uint16_t, uint16_t>> edges;
  edges.reserve(m.faces.size());
  for_each_face_edge_index(
      m, [&](uint16_t u, uint16_t v) { edges.push_back(std::minmax(u, v)); });
  std::sort(edges.begin(), edges.end());

  int e = 0;
  int min_fanout = edges.empty() ? 2 : (int)edges.size();
  int max_fanout = edges.empty() ? 2 : 0;
  for (size_t i = 0; i < edges.size();) {
    size_t j = i;
    while (j < edges.size() && edges[j] == edges[i])
      ++j;
    min_fanout = std::min(min_fanout, (int)(j - i));
    max_fanout = std::max(max_fanout, (int)(j - i));
    ++e;
    i = j;
  }
  // Each undirected edge must bound exactly two faces.
  HS_EXPECT_EQ(min_fanout, 2);
  HS_EXPECT_EQ(max_fanout, 2);

  int num_vertices = (int)m.vertices.size();
  int f = (int)m.face_counts.size();
  HS_EXPECT_EQ(num_vertices - e + f, 2);
}

/**
 * @brief Histogram of vertex degree (incident faces) → number of such vertices.
 * @param m Mesh to inspect.
 * @details In a closed manifold a vertex's incident-face count equals its edge
 *          degree. An unreferenced (degree-0) vertex shows up as a {0, n}
 *          bucket. Out-of-range face indices occupy the {-1, n} bucket.
 */
inline std::map<int, int> vertex_degree_histogram(const PolyMesh &m) {
  std::vector<int> degree(m.vertices.size(), 0);
  std::map<int, int> hist;
  for (uint16_t idx : m.faces) {
    if (idx < degree.size())
      ++degree[idx];
    else
      ++hist[-1];
  }
  for (int d : degree)
    ++hist[d];
  return hist;
}

/**
 * @brief Histogram of face side-count (triangle, quad, ...) → number of faces.
 * @param m Mesh to inspect.
 */
inline std::map<int, int> face_type_histogram(const PolyMesh &m) {
  std::map<int, int> hist;
  for (uint8_t c : m.face_counts)
    ++hist[(int)c];
  return hist;
}

} // namespace conway_tests

} // namespace hs_test
