/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once
/** @file
 * @brief Module arena, mesh and libm reference samplers.
 */

#include "tests/plot_scan/fixture.h"

namespace hs_test {
namespace plot_scan_tests {

/** @brief Off-axis frame shared by the supplied-basis ring tests.
 * @return A basis whose axes are all oblique to the canvas axes. */
inline math::Basis oblique_ring_basis() {
  return math::make_basis(
      math::make_rotation(math::Vector(0.3f, -0.5f, 0.8f).normalized(), 0.9f),
      math::Vector(0.4f, 0.7f, -0.6f).normalized());
}

/** @brief Samples an unnormalized great-circle arc using libm.
 * @param start Arc origin.
 * @param tangent Unit tangent at the origin.
 * @param angle Angular distance in radians.
 * @return Analytic arc sample. */
inline math::Vector sample_reference_arc(const math::Vector &start,
                                         const math::Vector &tangent,
                                         float angle) {
  return start * cosf(angle) + tangent * sinf(angle);
}

// ---------------------------------------------------------------------------
// Local arena for sampling.
// ---------------------------------------------------------------------------

/** @brief Backing storage for the module-local sampling arena. */
inline uint8_t plot_scan_arena_buf[256 * 1024];

/**
 * @brief Returns the module-local arena used to bind Fragments for sampling.
 * @return Reference to a function-static Arena over plot_scan_arena_buf.
 * @details The arena is not reset between tests: every caller must wrap its
 *          allocations in a ScratchScope.
 */
inline Arena &plot_arena() {
  static Arena a(plot_scan_arena_buf, sizeof(plot_scan_arena_buf));
  return a;
}

/** @brief Seed-A backing storage for IcosahedronEdges. */
alignas(32) inline uint8_t icosahedron_seed_a_buf[24 * 1024];
/** @brief Seed-B backing storage for IcosahedronEdges. */
alignas(32) inline uint8_t icosahedron_seed_b_buf[24 * 1024];
/** @brief Geometry backing storage for IcosahedronEdges. */
alignas(32) inline uint8_t icosahedron_geom_buf[16 * 1024];

/**
 * @brief Icosahedron MeshState with its extracted unique edges.
 * @details Arenas wrap module-static buffers, so only one instance may be live
 *          at a time.
 */
struct IcosahedronEdges {
  Arena seed_a{icosahedron_seed_a_buf,
               sizeof(icosahedron_seed_a_buf)}; /**< Seed scratch A. */
  Arena seed_b{icosahedron_seed_b_buf,
               sizeof(icosahedron_seed_b_buf)}; /**< Seed scratch B. */
  Arena geom{icosahedron_geom_buf,
             sizeof(icosahedron_geom_buf)}; /**< Mesh and edge storage. */
  MeshState mesh;                           /**< Icosahedron geometry. */
  ArenaVector<Plot::Mesh::Edge> edges;      /**< Unique edges of mesh. */

  /** @brief Builds the icosahedron and extracts its edges. */
  IcosahedronEdges() {
    build_icosahedron_meshstate(seed_a, seed_b, geom, mesh);
    edges.bind(geom, mesh.faces.size());
    Plot::Mesh::extract_edges(mesh, edges);
  }
};

/** @brief Builds a closed cycle over consecutive vertex indices.
 * @param arena Edge storage.
 * @param n Number of vertices and edges.
 * @return Edges from each index to its successor. */
inline ArenaVector<Plot::Mesh::Edge> cycle_edges(Arena &arena, int n) {
  ArenaVector<Plot::Mesh::Edge> edges(arena, n);
  for (int i = 0; i < n; ++i)
    edges.push_back(
        {static_cast<uint16_t>(i), static_cast<uint16_t>((i + 1) % n)});
  return edges;
}

/** @brief Unit-sphere point on a basis-centered angular disk. */
inline math::Vector disk_point(const math::Basis &basis, float colat,
                               float az) {
  const math::Vector dir = basis.u * cosf(az) + basis.w * sinf(az);
  return (basis.v * cosf(colat) + dir * sinf(colat)).normalized();
}

/**
 * @brief Steps a random walk along a random great circle through @p from.
 * @param from Current unit position.
 * @param lo Smallest hop angle (radians).
 * @param hi Largest hop angle (radians).
 * @return The hopped unit position, or @p from when the drawn direction is
 *         near-parallel to it (no hop angle is drawn then).
 */
inline math::Vector random_hop(const math::Vector &from, float lo, float hi) {
  const math::Vector step = math::cross(from, rand_unit());
  if (step.length() < 0.05f)
    return from;
  const float hop = hs::rand_f(lo, hi);
  return (from * cosf(hop) + step.normalized() * sinf(hop)).normalized();
}

/** @brief Random planar disk edge with the cull sweep's angular limits. */
inline void random_disk_edge(const math::Basis &basis, math::Vector &a,
                             math::Vector &b) {
  const float radius = hs::rand_f(0.2f, 1.4f);
  const float az = hs::rand_f(0, 2 * math::PI_F);
  a = disk_point(basis, radius, az);
  b = disk_point(basis, radius, az + hs::rand_f(0.3f, 2.3f));
}

/**
 * @brief Reconstructs a ring's W control vertices with libm cos/sin, bypassing
 *        the TrigLUT angle-addition identity Plot::Ring builds them from.
 * @param b Ring basis, used as supplied at every radius.
 * @param radius Ring radius in [0,2], in hemisphere units.
 * @param phase Angular offset added to every step.
 * @param W Number of control vertices (the close vertex is not emitted).
 * @return The W expected unit positions, in sample order.
 */
inline std::vector<math::Vector>
ring_vertices_direct(const math::Basis &b, float radius, float phase, int W) {
  const float theta_eq = radius * (math::PI_F / 2.0f);
  const float r_val = sinf(theta_eq);
  const float d_val = cosf(theta_eq);
  const float step = 2.0f * math::PI_F / W;

  std::vector<math::Vector> expected;
  expected.reserve(static_cast<size_t>(W));
  for (int i = 0; i < W; ++i) {
    const float t = i * step + phase;
    const math::Vector u_temp = (b.u * cosf(t)) + (b.w * sinf(t));
    expected.push_back(((b.v * d_val) + (u_temp * r_val)).normalized());
  }
  return expected;
}

} // namespace plot_scan_tests
} // namespace hs_test
