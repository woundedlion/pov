/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 *
 * Unit tests for core/mesh/hankin.h.
 */
#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>
#include "core/mesh/hankin.h"
#include "core/mesh/solids.h"
#include "tests/mesh_test_util.h"
#include "tests/vec_test_util.h"
#include "tests/test_fixture.h"
#include "tests/test_harness.h"

namespace hs_test {
namespace hankin_tests {

/// Arena storage for compiled Hankin geometry.
inline uint8_t hankin_target_buf[256 * 1024];
/// Scratch storage for Hankin construction.
inline uint8_t hankin_temp_buf[256 * 1024];

// ---------------------------------------------------------------------------
// compile_hankin
// ---------------------------------------------------------------------------

/**
 * @brief Compiles a seed solid and asserts every CompiledHankin array holds the
 *        expected size and self-consistent contents.
 * @tparam Solid Seed solid descriptor to compile.
 * @param edges Unique edges in the seed: one static vertex and two half-edges
 *        each.
 * @details Base vertices are copied through unchanged, static vertices are edge
 *          midpoints on the unit sphere, star and rosette faces each contribute
 *          two entries per half-edge, and every face and instruction index
 *          stays inside the array it addresses.
 */
template <typename Solid>
inline void check_compile_hankin_invariants(size_t edges) {
  HS_CONTEXT("edges", static_cast<long long>(edges));
  Arena target(hankin_target_buf, sizeof(hankin_target_buf));
  Arena temp(hankin_temp_buf, sizeof(hankin_temp_buf));

  PolyMesh base;
  build_solid<Solid>(base, temp);

  CompiledHankin compiled;
  MeshOps::compile_hankin(base, compiled, target, temp);

  HS_EXPECT_SIZE_OR_RETURN(compiled.base_vertices, base.vertices.size());
  for (size_t i = 0; i < base.vertices.size(); ++i) {
    HS_EXPECT_VEC(compiled.base_vertices[i], base.vertices[i], 1e-6f);
  }

  HS_EXPECT_EQ(compiled.static_vertices.size(), edges);
  for (size_t i = 0; i < compiled.static_vertices.size(); ++i)
    HS_EXPECT_NEAR(compiled.static_vertices[i].length(), 1.0f, 1e-3f);

  HS_EXPECT_EQ(compiled.dynamic_instructions.size(), 2 * edges);

  HS_EXPECT_EQ((size_t)compiled.static_offset, compiled.static_vertices.size());

  size_t total = 0;
  for (size_t i = 0; i < compiled.face_counts.size(); ++i)
    total += compiled.face_counts[i];
  HS_EXPECT_EQ(total, compiled.faces.size());

  HS_EXPECT_EQ(compiled.faces.size(), 4 * compiled.dynamic_instructions.size());

  const size_t max_v =
      compiled.static_vertices.size() + compiled.dynamic_instructions.size();
  for (size_t i = 0; i < compiled.faces.size(); ++i)
    HS_EXPECT_TRUE(compiled.faces[i] < max_v);

  const size_t v = base.vertices.size();
  const size_t s = compiled.static_vertices.size();
  for (size_t i = 0; i < compiled.dynamic_instructions.size(); ++i) {
    const auto &ins = compiled.dynamic_instructions[i];
    HS_EXPECT_TRUE(ins.v_corner < v);
    HS_EXPECT_TRUE(ins.v_prev < v);
    HS_EXPECT_TRUE(ins.v_next < v);
    HS_EXPECT_TRUE(ins.idx_m1 < s);
    HS_EXPECT_TRUE(ins.idx_m2 < s);
  }
}

/**
 * @brief Verifies compile_hankin's array invariants on the cube's quadrilateral
 *        faces and 3-valent vertices, and on the icosahedron's triangular faces
 *        and 5-valent vertices.
 */
inline void test_compile_hankin_populates_arrays() {
  check_compile_hankin_invariants<Solids::Cube>(12);
  check_compile_hankin_invariants<Solids::Icosahedron>(30);
}

/**
 * @brief Keeps the antipodal-edge midpoint fallback on the unit sphere.
 */
inline void test_compile_hankin_normalizes_antipodal_fallback() {
  Arena target(hankin_target_buf, sizeof(hankin_target_buf));
  Arena temp(hankin_temp_buf, sizeof(hankin_temp_buf));

  PolyMesh tetra;
  build_solid<Solids::Tetrahedron>(tetra, temp);
  tetra.vertices[0] = math::Vector(2.0f, 0.0f, 0.0f);
  tetra.vertices[1] = math::Vector(-2.0f, 0.0f, 0.0f);

  CompiledHankin compiled;
  MeshOps::compile_hankin(tetra, compiled, target, temp);

  for (const math::Vector &mid : compiled.static_vertices)
    HS_EXPECT_NEAR(mid.length(), 1.0f, 1e-5f);
}

/**
 * @brief Verifies each static vertex is the normalised midpoint of the input
 *        edge it represents, not merely some unit-length point.
 * @details Every dynamic instruction names a corner and its two flanking
 *          edges (idx_m1 = edge v_prev–v_corner, idx_m2 = edge
 *          v_corner–v_next); each referenced static vertex must match the
 *          normalised midpoint recomputed from base_vertices.
 */
inline void test_compile_hankin_static_vertices_are_edge_midpoints() {
  Arena target(hankin_target_buf, sizeof(hankin_target_buf));
  Arena temp(hankin_temp_buf, sizeof(hankin_temp_buf));

  PolyMesh cube;
  build_solid<Solids::Cube>(cube, temp);

  CompiledHankin compiled;
  MeshOps::compile_hankin(cube, compiled, target, temp);

  HS_EXPECT_TRUE(compiled.dynamic_instructions.size() > 0);
  for (size_t i = 0; i < compiled.dynamic_instructions.size(); ++i) {
    const auto &ins = compiled.dynamic_instructions[i];

    const math::Vector p_corner = compiled.base_vertices[ins.v_corner];
    const math::Vector p_prev = compiled.base_vertices[ins.v_prev];
    const math::Vector p_next = compiled.base_vertices[ins.v_next];

    const math::Vector exp_m1 = ((p_prev + p_corner) * 0.5f).normalized();
    const math::Vector exp_m2 = ((p_corner + p_next) * 0.5f).normalized();

    const math::Vector got_m1 = compiled.static_vertices[ins.idx_m1];
    const math::Vector got_m2 = compiled.static_vertices[ins.idx_m2];

    HS_EXPECT_VEC(got_m1, exp_m1, 1e-5f);
    HS_EXPECT_VEC(got_m2, exp_m2, 1e-5f);
  }
}

/**
 * @brief Verifies compile_hankin's emission-order contract: exactly one star
 *        face per base face, emitted first, in base-face order, before any
 *        rosette faces.
 * @tparam Solid Seed solid descriptor to compile.
 * @details Star face fi is pinned to base face fi structurally: it
 *          has 2x the base face's sides, alternates midpoint (< static_offset)
 *          and star-point (>= static_offset) entries starting with a midpoint,
 *          and its star points' instruction corners are exactly base face fi's
 *          corner set. The remaining faces are rosettes (one per base vertex),
 *          distinguished by their leading star-point entry.
 */
template <typename Solid>
inline void check_star_faces_first_in_base_face_order() {
  Arena target(hankin_target_buf, sizeof(hankin_target_buf));
  Arena temp(hankin_temp_buf, sizeof(hankin_temp_buf));

  PolyMesh base;
  build_solid<Solid>(base, temp);

  CompiledHankin compiled;
  MeshOps::compile_hankin(base, compiled, target, temp);

  const size_t f = base.face_counts.size();
  const size_t v = base.vertices.size();
  const auto static_offset = static_cast<uint16_t>(compiled.static_offset);
  HS_EXPECT_SIZE_OR_RETURN(compiled.face_counts, f + v);

  size_t off = 0;
  size_t base_off = 0;
  for (size_t fi = 0; fi < f; ++fi) {
    const int bc = base.face_counts[fi];
    const int oc = compiled.face_counts[fi];
    HS_EXPECT_EQ(oc, 2 * bc);
    const bool face_in_range = size_t(oc) <= compiled.faces.size() - off &&
                               size_t(bc) <= base.faces.size() - base_off;
    HS_EXPECT_TRUE(face_in_range);
    if (!face_in_range)
      return;

    std::vector<uint16_t> corners;
    for (int k = 0; k < oc; ++k) {
      const uint16_t idx = compiled.faces[off + k];
      if (k % 2 == 0) {
        HS_EXPECT_TRUE(idx < static_offset);
      } else {
        const bool in_range =
            idx >= static_offset &&
            size_t(idx - static_offset) < compiled.dynamic_instructions.size();
        HS_EXPECT_TRUE(in_range);
        if (!in_range)
          return;
        corners.push_back(
            compiled.dynamic_instructions[idx - static_offset].v_corner);
      }
    }

    std::vector<uint16_t> expected;
    for (int k = 0; k < bc; ++k)
      expected.push_back(base.faces[base_off + k]);
    std::sort(corners.begin(), corners.end());
    std::sort(expected.begin(), expected.end());
    HS_EXPECT_EQ(corners.size(), expected.size());
    for (size_t k = 0; k < corners.size() && k < expected.size(); ++k)
      HS_EXPECT_EQ(corners[k], expected[k]);

    off += oc;
    base_off += bc;
  }

  // Everything after the f star faces is a rosette: reversed emission puts a
  // star-point entry first, never a midpoint.
  for (size_t fi = f; fi < compiled.face_counts.size(); ++fi) {
    const size_t count = compiled.face_counts[fi];
    const bool face_in_range =
        count > 0 && count <= compiled.faces.size() - off;
    HS_EXPECT_TRUE(face_in_range);
    if (!face_in_range)
      return;
    HS_EXPECT_TRUE(compiled.faces[off] >= static_offset);
    off += count;
  }
}

/**
 * @brief Pins the star-first, base-face-order emission on a quad seed (cube)
 *        and a triangle seed (icosahedron).
 */
inline void test_compile_hankin_star_faces_first_in_base_face_order() {
  check_star_faces_first_in_base_face_order<Solids::Cube>();
  check_star_faces_first_in_base_face_order<Solids::Icosahedron>();
}

// ---------------------------------------------------------------------------
// update_hankin
// ---------------------------------------------------------------------------

/**
 * @brief Verifies that at angle 0 each dynamic vertex lands on the normalised
 *        corner position.
 */
inline void test_update_hankin_flat_collapses_to_corners() {
  Arena target(hankin_target_buf, sizeof(hankin_target_buf));
  Arena temp(hankin_temp_buf, sizeof(hankin_temp_buf));

  PolyMesh cube;
  build_solid<Solids::Cube>(cube, temp);

  CompiledHankin compiled;
  MeshOps::compile_hankin(cube, compiled, target, temp);

  PolyMesh out;
  MeshOps::update_hankin(compiled, out, target, /*angle*/ 0.0f);

  HS_EXPECT_SIZE_OR_RETURN(out.vertices,
                           compiled.static_offset +
                               compiled.dynamic_instructions.size());
  for (size_t i = 0; i < compiled.dynamic_instructions.size(); ++i) {
    const auto &ins = compiled.dynamic_instructions[i];
    math::Vector expected = compiled.base_vertices[ins.v_corner].normalized();
    const math::Vector got = out.vertices[compiled.static_offset + i];
    HS_EXPECT_VEC(got, expected, 1e-4f);
  }
}

/**
 * @brief Verifies update_hankin's EPS_CROSS_SQ degenerate-edge guard.
 * @details A zero-length corner edge at a nonzero angle collapses the dynamic
 *          vertex onto the normalized corner, remaining finite and unit-length. A cube
 *          instruction's previous corner is made coincident with its corner to exercise
 *          the zero-cross-product path.
 */
inline void test_update_hankin_degenerate_edge_collapses_to_corner() {
  Arena target(hankin_target_buf, sizeof(hankin_target_buf));
  Arena temp(hankin_temp_buf, sizeof(hankin_temp_buf));

  PolyMesh cube;
  build_solid<Solids::Cube>(cube, temp);

  CompiledHankin compiled;
  MeshOps::compile_hankin(cube, compiled, target, temp);
  HS_EXPECT_MIN_SIZE_OR_RETURN(compiled.dynamic_instructions, 1);

  // Make instruction 0's previous corner coincide with its corner so
  // cross(p_prev, p_corner) == 0, forcing a zero-length edge.
  const size_t IDX = 0;
  const auto ins = compiled.dynamic_instructions[IDX];
  HS_EXPECT_TRUE(ins.v_prev != ins.v_corner);
  compiled.base_vertices[ins.v_prev] = compiled.base_vertices[ins.v_corner];

  // Non-zero angle to take the twisted path, not the flat short-circuit.
  PolyMesh out;
  MeshOps::update_hankin(compiled, out, target, /*angle*/ 0.5f);

  const math::Vector corner = compiled.base_vertices[ins.v_corner].normalized();
  const math::Vector got = out.vertices[compiled.static_offset + IDX];
  HS_EXPECT_VEC(got, corner, 1e-4f);

  // Stays finite and unit-length — never NaN from normalising a zero.
  HS_EXPECT_TRUE(math::finite(got));
  HS_EXPECT_NEAR(got.length(), 1.0f, 1e-4f);
}

/**
 * @brief Verifies update_hankin at a non-zero angle emits an output mesh whose
 *        vertex, face-count, and face arrays match the compiled sizes and stay
 *        consistent.
 */
inline void test_update_hankin_populates_output_mesh() {
  Arena target(hankin_target_buf, sizeof(hankin_target_buf));
  Arena temp(hankin_temp_buf, sizeof(hankin_temp_buf));

  PolyMesh cube;
  build_solid<Solids::Cube>(cube, temp);

  CompiledHankin compiled;
  MeshOps::compile_hankin(cube, compiled, target, temp);

  PolyMesh out;
  MeshOps::update_hankin(compiled, out, target, /*angle*/ 0.4f);

  HS_EXPECT_EQ(out.vertices.size(), compiled.static_vertices.size() +
                                        compiled.dynamic_instructions.size());
  HS_EXPECT_EQ(out.face_counts.size(), compiled.face_counts.size());
  HS_EXPECT_EQ(out.faces.size(), compiled.faces.size());

  check_face_counts_consistent(out);
  check_indices_in_range(out);
}

/**
 * @brief Verifies the documented steady state: re-solving into an already-sized
 *        output mesh against the same arena consumes no further arena bytes.
 */
inline void test_update_hankin_reuse_allocates_nothing() {
  Arena target(hankin_target_buf, sizeof(hankin_target_buf));
  Arena temp(hankin_temp_buf, sizeof(hankin_temp_buf));

  PolyMesh cube;
  build_solid<Solids::Cube>(cube, temp);

  CompiledHankin compiled;
  MeshOps::compile_hankin(cube, compiled, target, temp);

  PolyMesh out;
  MeshOps::update_hankin(compiled, out, target, /*angle*/ 0.4f);
  const size_t offset_after_first = target.get_offset();

  MeshOps::update_hankin(compiled, out, target, /*angle*/ 0.7f);
  HS_EXPECT_EQ(target.get_offset(), offset_after_first);

  // Flat takes the short-circuit branch but binds the same sizes.
  MeshOps::update_hankin(compiled, out, target, /*angle*/ 0.0f);
  HS_EXPECT_EQ(target.get_offset(), offset_after_first);

  HS_EXPECT_EQ(out.vertices.size(), compiled.static_vertices.size() +
                                        compiled.dynamic_instructions.size());
  check_face_counts_consistent(out);
  check_indices_in_range(out);
}

// ---------------------------------------------------------------------------
// hankin() one-shot wrapper
// ---------------------------------------------------------------------------

/**
 * @brief Verifies the one-shot hankin() wrapper returns a non-empty,
 *        self-consistent mesh whose vertices all lie on (or near) the unit
 *        sphere.
 */
inline void test_hankin_one_shot_produces_valid_mesh() {
  Arena target(hankin_target_buf, sizeof(hankin_target_buf));
  Arena temp(hankin_temp_buf, sizeof(hankin_temp_buf));

  PolyMesh cube;
  build_solid<Solids::Cube>(cube, temp);

  PolyMesh out = MeshOps::hankin(cube, target, temp, /*angle*/ 0.3f);

  check_nonempty(out);
  check_face_counts_consistent(out);
  check_indices_in_range(out);

  check_all_unit_vertices(out, 1e-5f);
}

/**
 * @brief Verifies flat (angle 0) and twisted (angle > 0) meshes share topology
 *        but differ geometrically in at least one vertex.
 */
inline void test_hankin_flat_and_twisted_differ() {
  auto [target_a, target_b] = HalvedArena(hankin_target_buf);
  Arena temp(hankin_temp_buf, sizeof(hankin_temp_buf));

  PolyMesh cube;
  build_solid<Solids::Cube>(cube, temp);

  // Indices [0, static_count) are angle-independent edge midpoints; the
  // remainder are angle-dependent star points.
  CompiledHankin compiled;
  MeshOps::compile_hankin(cube, compiled, target_a, temp);
  const size_t static_count = compiled.static_vertices.size();

  PolyMesh flat;
  MeshOps::update_hankin(compiled, flat, target_a, 0.0f);
  PolyMesh twisted;
  MeshOps::update_hankin(compiled, twisted, target_b, 0.6f);

  HS_EXPECT_SIZE_OR_RETURN(flat.vertices,
                           static_count + compiled.dynamic_instructions.size());
  HS_EXPECT_SIZE_OR_RETURN(twisted.vertices, flat.vertices.size());
  HS_EXPECT_EQ(flat.face_counts.size(), twisted.face_counts.size());

  // Edge midpoints are angle-independent, so identical across angles.
  for (size_t i = 0; i < static_count; ++i)
    HS_EXPECT_NEAR((flat.vertices[i] - twisted.vertices[i]).length(), 0.0f,
                   1e-6f);

  float max_dynamic_delta = 0.0f;
  for (size_t i = static_count; i < flat.vertices.size(); ++i) {
    const float d = (flat.vertices[i] - twisted.vertices[i]).length();
    max_dynamic_delta = hs_test::fold_worst(max_dynamic_delta, d);
  }
  HS_EXPECT_TRUE(max_dynamic_delta > 1e-2f);
}

// ---------------------------------------------------------------------------
// Topology of compiled Hankin output
// ---------------------------------------------------------------------------

/**
 * @brief Checks that the vertex graph and each vertex's incident fan are connected.
 * @param m Mesh to inspect.
 */
inline void check_manifold_connectivity(const PolyMesh &m) {
  using Link = std::pair<uint16_t, uint16_t>;
  std::vector<std::vector<Link>> links(m.vertices.size());
  size_t offset = 0;
  for (uint8_t count : m.face_counts) {
    for (int k = 0; k < count; ++k) {
      const uint16_t vertex = m.faces[offset + k];
      const uint16_t prev = m.faces[offset + (k + count - 1) % count];
      const uint16_t next = m.faces[offset + (k + 1) % count];
      links[vertex].push_back({prev, next});
    }
    offset += count;
  }

  for (const auto &fan : links) {
    HS_EXPECT_FALSE(fan.empty());
    if (fan.empty())
      continue;
    std::vector<bool> visited(m.vertices.size(), false);
    visited[fan.front().first] = true;
    bool changed = true;
    while (changed) {
      changed = false;
      for (const auto &[u, v] : fan) {
        if (visited[u] != visited[v]) {
          visited[u] = visited[v] = true;
          changed = true;
        }
      }
    }
    bool connected = true;
    for (const auto &[u, v] : fan)
      connected &= visited[u] && visited[v];
    HS_EXPECT_TRUE(connected);
  }

  HS_EXPECT_FALSE(links.empty());
  if (links.empty())
    return;
  std::vector<bool> visited(m.vertices.size(), false);
  std::vector<uint16_t> pending{0};
  visited[0] = true;
  for (size_t i = 0; i < pending.size(); ++i) {
    for (const auto &[u, v] : links[pending[i]]) {
      for (const uint16_t neighbor : {u, v}) {
        if (!visited[neighbor]) {
          visited[neighbor] = true;
          pending.push_back(neighbor);
        }
      }
    }
  }
  HS_EXPECT_EQ(pending.size(), m.vertices.size());
}

/**
 * @brief Verifies Hankin output is a connected genus-0 manifold with consistent
 *        winding, for both a quad seed (cube) and a triangle seed
 *        (icosahedron).
 * @details Every undirected edge bounds exactly two faces, V - E + F == 2,
 *          every face points outward, no directed edge repeats, and the vertex
 *          graph and each vertex fan are connected.
 */
inline void test_hankin_output_is_genus0_manifold() {
  const auto check_topology = [](const PolyMesh &out) {
    if (!check_face_counts_consistent(out) || !check_indices_in_range(out))
      return;
    conway_tests::check_euler_characteristic_two(out);
    conway_tests::check_consistent_winding(out);
    check_manifold_connectivity(out);
  };
  {
    Arena target(hankin_target_buf, sizeof(hankin_target_buf));
    Arena temp(hankin_temp_buf, sizeof(hankin_temp_buf));
    PolyMesh cube;
    build_solid<Solids::Cube>(cube, temp);
    PolyMesh out = MeshOps::hankin(cube, target, temp, /*angle*/ 0.4f);
    check_topology(out);
  }
  {
    Arena target(hankin_target_buf, sizeof(hankin_target_buf));
    Arena temp(hankin_temp_buf, sizeof(hankin_temp_buf));
    PolyMesh ico;
    build_solid<Solids::Icosahedron>(ico, temp);
    PolyMesh out = MeshOps::hankin(ico, target, temp, /*angle*/ 0.4f);
    check_topology(out);
  }
}

/**
 * @brief Verifies hankin compiles on a hankin output, whose star points are
 *        degree-2 vertices.
 * @details Every star point of hankin(tetrahedron) sits on exactly one star
 *          face and one rosette. The second compile lays down 3E vertices, F+V
 *          faces and 8E indices on that seed like any other, and its rosette
 *          side counts are twice the seed vertex degrees: a quad over every
 *          degree-2 star point, an octagon over every degree-4 midpoint.
 */
inline void test_compile_hankin_on_hankin_output() {
  Arena target(hankin_target_buf, sizeof(hankin_target_buf));
  Arena temp(hankin_temp_buf, sizeof(hankin_temp_buf));

  PolyMesh tetra;
  build_solid<Solids::Tetrahedron>(tetra, temp);
  PolyMesh seed = MeshOps::hankin(tetra, target, temp, /*angle*/ 0.4f);

  if (!check_face_counts_consistent(seed) || !check_indices_in_range(seed))
    return;
  auto histogram = conway_tests::vertex_degree_histogram(seed);
  const size_t degree2 = histogram[2];
  HS_EXPECT_EQ(degree2, tetra.faces.size());

  CompiledHankin compiled;
  MeshOps::compile_hankin(seed, compiled, target, temp);

  const size_t e = seed.faces.size() / 2;
  const size_t f = seed.face_counts.size();
  const size_t v = seed.vertices.size();
  HS_EXPECT_EQ(compiled.static_vertices.size() +
                   compiled.dynamic_instructions.size(),
               3 * e);
  HS_EXPECT_SIZE_OR_RETURN(compiled.face_counts, f + v);
  HS_EXPECT_EQ(compiled.faces.size(), 8 * e);

  std::vector<int> rosettes(compiled.face_counts.begin() + f,
                            compiled.face_counts.end());
  std::vector<int> expected;
  for (const auto &[degree, count] : histogram)
    expected.insert(expected.end(), count, 2 * degree);
  std::sort(rosettes.begin(), rosettes.end());
  HS_EXPECT_TRUE(rosettes == expected);
  HS_EXPECT_EQ(
      static_cast<size_t>(std::count(rosettes.begin(), rosettes.end(), 4)),
      degree2);

  PolyMesh out;
  MeshOps::update_hankin(compiled, out, target, 0.4f);
  if (!check_face_counts_consistent(out) || !check_indices_in_range(out))
    return;
  conway_tests::check_euler_characteristic_two(out);
  conway_tests::check_consistent_winding(out);
}

// ---------------------------------------------------------------------------
// Far-star-point guard
// ---------------------------------------------------------------------------

/// First work arena for the resonance sweep.
inline uint8_t hankin_reso_a[512 * 1024];
/// Second work arena for the resonance sweep.
inline uint8_t hankin_reso_b[512 * 1024];
/// Storage for the resonance sweep's seed mesh.
inline uint8_t hankin_reso_target[512 * 1024];

/**
 * @brief Verifies star points stay local at a resonance angle.
 * @details
 * The dodecahedron hk35/ambo/hk62/ambo/relax prefix at a 43-degree contact angle
 * puts one corner class's contact planes near-parallel, so their ray
 * intersections land far from the corner. The far-star guard keeps
 * every edge within MAX_SLIVER_EDGE_RATIO.
 */
inline void test_update_hankin_resonance_star_points_stay_local() {
  Arena target(hankin_reso_target, sizeof(hankin_reso_target));
  PolyMesh prefix;
  {
    Arena a(hankin_reso_a, sizeof(hankin_reso_a));
    Arena b(hankin_reso_b, sizeof(hankin_reso_b));
    prefix = Solids::finalize_solid(
        Solids::SolidBuilder(Solids::Platonic::dodecahedron(a, b), a, b)
            .hankin(35.0f * Solids::IslamicStarPatterns::D2R)
            .ambo()
            .hankin(62.0f * Solids::IslamicStarPatterns::D2R)
            .ambo()
            .relax(100)
            .build(),
        target);
  }
  Arena out_arena(hankin_reso_a, sizeof(hankin_reso_a));
  Arena temp(hankin_reso_b, sizeof(hankin_reso_b));
  PolyMesh out = MeshOps::hankin(prefix, out_arena, temp,
                                 43.0f * Solids::IslamicStarPatterns::D2R);
  check_no_sliver_edges(out);
}

/**
 * @brief Verifies near-parallel star intersections move continuously with the
 *        contact angle.
 * @details Sweeps the full HankinSolids angle range on the bevel(0.5)
 *          truncated-icosidodecahedron star prefix (baked at 100 relax
 *          iterations); a tighter 44-50 degree sub-bound covers its plane-normal
 *          resonance.
 */
inline void test_update_hankin_near_parallel_angle_is_continuous() {
  Arena prefix_arena(hankin_reso_target, sizeof(hankin_reso_target));
  PolyMesh prefix;
  {
    Arena a(hankin_reso_a, sizeof(hankin_reso_a));
    Arena b(hankin_reso_b, sizeof(hankin_reso_b));
    prefix = Solids::finalize_solid(
        Solids::SolidBuilder(
            Solids::Archimedean::truncated_icosidodecahedron(a, b), a, b)
            .bevel(0.5f)
            .relax_baked(Solids::RelaxBakes::
                             truncated_icosidodecahedron_bevel50_relax100)
            .build(),
        prefix_arena);
  }

  Arena compiled_arena(hankin_reso_a, sizeof(hankin_reso_a));
  Arena output_arena(hankin_reso_b, sizeof(hankin_reso_b));
  CompiledHankin compiled;
  MeshOps::compile_hankin(prefix, compiled, compiled_arena, output_arena);

  const size_t n_stars = compiled.dynamic_instructions.size();
  std::vector<math::Vector> previous(n_stars);
  float max_step = 0.0f;
  float resonance_max_step = 0.0f;
  constexpr float STEP_DEGREES = 0.01f;
  for (int step = 1; step <= 9000; ++step) {
    output_arena.reset();
    PolyMesh output;
    MeshOps::update_hankin(compiled, output, output_arena,
                           step * STEP_DEGREES *
                               Solids::IslamicStarPatterns::D2R);
    // Star points are written straight into the output after the static
    // midpoints, so they live at [static_offset, static_offset + n_stars).
    const math::Vector *stars = output.vertices.data() + compiled.static_offset;
    if (step > 1) {
      for (size_t i = 0; i < n_stars; ++i) {
        const float movement = math::distance_between(previous[i], stars[i]);
        max_step = hs_test::fold_worst(max_step, movement);
        if (step >= 4400 && step <= 5000)
          resonance_max_step =
              hs_test::fold_worst(resonance_max_step, movement);
      }
    }
    std::copy(stars, stars + n_stars, previous.begin());
  }

  HS_EXPECT_LE(max_step, 0.01f);
  HS_EXPECT_LE(resonance_max_step, 0.006f);
}

// ---------------------------------------------------------------------------
// solve_hankin_vertex conditioning
// ---------------------------------------------------------------------------

/// Arena storage for a single crafted corner.
inline uint8_t hankin_corner_buf[1024];

/** @brief One hand-compiled Hankin corner at +Z on the unit sphere. */
struct CraftedHankinCorner {
  Arena arena{hankin_corner_buf, sizeof(hankin_corner_buf)}; ///< Storage.
  CompiledHankin compiled;                ///< Corner and midpoint arrays.
  HankinInstruction instr{0, 1, 2, 0, 1}; ///< The corner's only vertex.

  /**
   * @brief Places the previous and next corners.
   * @param d_prev Arc distance from the corner to the previous corner.
   * @param d_next Arc distance from the corner to the next corner.
   * @param alpha Azimuth between the two neighbours, in radians.
   */
  CraftedHankinCorner(float d_prev, float d_next, float alpha) {
    const math::Vector corner(0.0f, 0.0f, 1.0f);
    const math::Vector prev(sinf(d_prev) * cosf(alpha * 0.5f),
                            sinf(d_prev) * sinf(alpha * 0.5f), cosf(d_prev));
    const math::Vector next(sinf(d_next) * cosf(alpha * 0.5f),
                            -sinf(d_next) * sinf(alpha * 0.5f), cosf(d_next));
    compiled.base_vertices.bind(arena, 3);
    compiled.base_vertices.push_back(corner);
    compiled.base_vertices.push_back(prev);
    compiled.base_vertices.push_back(next);
    compiled.static_vertices.bind(arena, 2);
    compiled.static_vertices.push_back((prev + corner).normalized());
    compiled.static_vertices.push_back((corner + next).normalized());
    compiled.corner_src = ArenaSpan<math::Vector>(compiled.base_vertices);
  }

  /**
   * @brief Solves the corner's star point.
   * @param angle Contact angle in radians.
   * @param flat Collapse to the corner.
   * @param bound_forward_rays Constrain the star point to the convex sector.
   * @return The solve.
   */
  MeshOps::HankinSolve solve(float angle, bool flat = false,
                             bool bound_forward_rays = true) const {
    return MeshOps::solve_hankin_vertex(compiled, instr, flat,
                                        cosf(angle * 0.5f), sinf(angle * 0.5f),
                                        bound_forward_rays);
  }

  /** @return The normalized edge-midpoint mean. */
  math::Vector fallback() const {
    return (compiled.static_vertices[0] + compiled.static_vertices[1])
        .normalized();
  }
};

/** @brief Crafted corners reach every solve branch with its geometry. */
inline void test_solve_hankin_vertex_branches() {
  constexpr float D2R = Solids::IslamicStarPatterns::D2R;
  const math::Vector corner(0.0f, 0.0f, 1.0f);
  {
    CraftedHankinCorner skewed(0.3f, 0.9f, 90.0f * D2R);
    const MeshOps::HankinSolve intersect = skewed.solve(5.0f * D2R);
    HS_EXPECT_EQ(int(intersect.branch), int(MeshOps::HankinBranch::INTERSECT));
    HS_EXPECT_LT(intersect.far_ratio_sq,
                 MeshOps::STAR_FAR_BLEND_START_RATIO_SQ);

    const MeshOps::HankinSolve blended = skewed.solve(41.0f * D2R);
    HS_EXPECT_EQ(int(blended.branch), int(MeshOps::HankinBranch::BLENDED));
    HS_EXPECT_GT(blended.far_ratio_sq, MeshOps::STAR_FAR_BLEND_START_RATIO_SQ);
    HS_EXPECT_GT(math::distance_between(blended.pos, skewed.fallback()), 1e-3f);

    const MeshOps::HankinSolve fallback = skewed.solve(46.0f * D2R);
    HS_EXPECT_EQ(int(fallback.branch), int(MeshOps::HankinBranch::FALLBACK));
    HS_EXPECT_GE(fallback.far_ratio_sq, MeshOps::STAR_FAR_RATIO_SQ);
    HS_EXPECT_VEC(fallback.pos, skewed.fallback(), 1e-6f);

    const MeshOps::HankinSolve flat = skewed.solve(20.0f * D2R, true);
    HS_EXPECT_EQ(int(flat.branch), int(MeshOps::HankinBranch::COLLAPSED));
    HS_EXPECT_VEC(flat.pos, corner, 1e-6f);
  }
  {
    CraftedHankinCorner degenerate(0.0f, 0.9f, 90.0f * D2R);
    const MeshOps::HankinSolve collapsed = degenerate.solve(20.0f * D2R);
    HS_EXPECT_EQ(int(collapsed.branch), int(MeshOps::HankinBranch::COLLAPSED));
    HS_EXPECT_VEC(collapsed.pos, corner, 1e-6f);
  }
}

/// Geometry of a spherical corner.
struct HankinCornerShape {
  /// Previous and next arc lengths in radians, then included angle in degrees.
  float d_prev, d_next, alpha_degrees;
};
/// Asymmetric corners for contact-angle sweeps.
inline constexpr HankinCornerShape CORNER_SHAPES[] = {{0.3f, 0.9f, 90.0f},
                                                      {0.45f, 0.5f, 108.0f},
                                                      {0.35f, 0.6f, 120.0f},
                                                      {0.2f, 1.0f, 60.0f},
                                                      {1.0f, 0.2f, 60.0f}};

/** @brief Inward contact rays keep the star point inside both corner edges. */
inline void test_solve_hankin_vertex_convex_sector() {
  constexpr float D2R = Solids::IslamicStarPatterns::D2R;
  constexpr float TOL = 1e-6f;
  bool crossed_prev = false, crossed_next = false;
  for (size_t i = 0; i < std::size(CORNER_SHAPES); ++i) {
    HS_CONTEXT("shape", static_cast<long long>(i));
    const auto &shape = CORNER_SHAPES[i];
    const CraftedHankinCorner corner(shape.d_prev, shape.d_next,
                                     shape.alpha_degrees * D2R);
    const auto &vertices = corner.compiled.base_vertices;
    const auto n_prev = math::cross(vertices[1], vertices[0]).normalized();
    const auto n_next = math::cross(vertices[0], vertices[2]).normalized();
    for (int degrees = 1; degrees <= 90; ++degrees) {
      HS_CONTEXT("degrees", degrees);
      const float angle = degrees * D2R;
      const auto pos = corner.solve(angle).pos;
      HS_EXPECT_GE(math::dot(pos, n_prev), -TOL);
      HS_EXPECT_GE(math::dot(pos, n_next), -TOL);
      const auto raw = corner.solve(angle, false, false).pos;
      crossed_prev |= math::dot(raw, n_prev) < -TOL;
      crossed_next |= math::dot(raw, n_next) < -TOL;
    }
  }
  HS_EXPECT_TRUE(crossed_prev);
  HS_EXPECT_TRUE(crossed_next);
}

/**
 * @brief Star points stay continuous in the contact angle across the
 *        conditioning ramps and antipodal choice: an 8x finer sweep shrinks
 *        the largest step at least 4x.
 */
inline void test_solve_hankin_vertex_ramps_are_continuous() {
  constexpr float D2R = Solids::IslamicStarPatterns::D2R;
  constexpr int COARSE = 1200;
  constexpr int REFINE = 8;
  const auto largest_step = [](const CraftedHankinCorner &shape, int steps) {
    constexpr float LO = 1.0f * D2R, HI = 89.0f * D2R;
    math::Vector previous = shape.solve(LO).pos;
    float largest = 0.0f;
    for (int i = 1; i <= steps; ++i) {
      const math::Vector pos = shape.solve(LO + (HI - LO) * i / steps).pos;
      largest =
          hs_test::fold_worst(largest, math::distance_between(previous, pos));
      previous = pos;
    }
    return largest;
  };
  for (size_t i = 0; i < std::size(CORNER_SHAPES); ++i) {
    HS_CONTEXT("shape", static_cast<long long>(i));
    const auto &shape = CORNER_SHAPES[i];
    CraftedHankinCorner corner(shape.d_prev, shape.d_next,
                               shape.alpha_degrees * D2R);
    const float coarse = largest_step(corner, COARSE);
    const float fine = largest_step(corner, COARSE * REFINE);
    HS_EXPECT_GT(coarse, 0.0f);
    HS_EXPECT_LE(fine * (REFINE / 2), coarse);
  }
}

// ---------------------------------------------------------------------------
// `CompiledHankin` lifetime
// ---------------------------------------------------------------------------

/**
 * @brief Verifies clone() produces a structurally equal copy with independent
 *        backing storage (distinct data pointers) and matching element values.
 */
inline void test_compiled_hankin_clone_deep_copies() {
  auto [src_arena, dst_arena] = HalvedArena(hankin_target_buf);
  Arena temp(hankin_temp_buf, sizeof(hankin_temp_buf));

  PolyMesh cube;
  build_solid<Solids::Cube>(cube, temp);

  CompiledHankin src;
  MeshOps::compile_hankin(cube, src, src_arena, temp);

  CompiledHankin dst;
  CompiledHankin::clone(src, dst, src_arena);
  const auto *old_vertices = dst.base_vertices.data();
  CompiledHankin::clone(src, dst, dst_arena);
  HS_EXPECT_TRUE(dst.base_vertices.data() != old_vertices);

  HS_EXPECT_SIZE_OR_RETURN(dst.base_vertices, src.base_vertices.size());
  HS_EXPECT_SIZE_OR_RETURN(dst.static_vertices, src.static_vertices.size());
  HS_EXPECT_SIZE_OR_RETURN(dst.dynamic_instructions,
                           src.dynamic_instructions.size());
  HS_EXPECT_SIZE_OR_RETURN(dst.face_counts, src.face_counts.size());
  HS_EXPECT_SIZE_OR_RETURN(dst.faces, src.faces.size());
  HS_EXPECT_EQ(dst.static_offset, src.static_offset);
  HS_EXPECT_EQ(dst.topology_key, src.topology_key);
  HS_EXPECT_TRUE(dst.corner_src.data() == dst.base_vertices.data());
  HS_EXPECT_TRUE(dst.dynamic_instructions.data() !=
                 src.dynamic_instructions.data());
  HS_EXPECT_TRUE(dst.face_counts.data() != src.face_counts.data());
  HS_EXPECT_TRUE(dst.faces.data() != src.faces.data());

  HS_EXPECT_TRUE(dst.base_vertices.data() != src.base_vertices.data());
  HS_EXPECT_TRUE(dst.static_vertices.data() != src.static_vertices.data());

  for (size_t i = 0; i < src.base_vertices.size(); ++i) {
    HS_EXPECT_VEC(dst.base_vertices[i], src.base_vertices[i], 1e-6f);
  }
  for (size_t i = 0; i < src.faces.size(); ++i) {
    HS_EXPECT_EQ(dst.faces[i], src.faces[i]);
  }
  PolyMesh expected;
  MeshOps::update_hankin(src, expected, temp, 0.4f);
  src_arena.reset();
  std::fill_n(hankin_target_buf, sizeof(hankin_target_buf) / 2, uint8_t{0xA5});
  PolyMesh actual;
  MeshOps::update_hankin(dst, actual, temp, 0.4f);
  HS_EXPECT_SIZE_OR_RETURN(actual.vertices, expected.vertices.size());
  for (size_t i = 0; i < expected.vertices.size(); ++i) {
    HS_EXPECT_VEC(actual.vertices[i], expected.vertices[i], 1e-6f);
  }
}

/** @brief Moves preserve the destination corner source. */
inline void test_compiled_hankin_move_rebinds_corners() {
  alignas(32) uint8_t storage[128]{};
  Arena arena(storage, sizeof(storage));
  CompiledHankin destination;
  {
    CompiledHankin original;
    original.base_vertices.bind(arena, 1);
    original.base_vertices.push_back(math::Z_AXIS);
    original.corner_src = ArenaSpan<math::Vector>(original.base_vertices);
    original.static_offset = 8;
    original.topology_key = 9;
    CompiledHankin moved(std::move(original));
    HS_EXPECT_TRUE(original.corner_src.data() == nullptr);
    HS_EXPECT_EQ(original.static_offset, 0);
    HS_EXPECT_EQ(original.topology_key, 0u);
    destination = std::move(moved);
  }
  HS_EXPECT_EQ(destination.static_offset, 8);
  HS_EXPECT_EQ(destination.topology_key, 9u);
  HS_EXPECT_VEC(destination.corner(0), math::Z_AXIS, 1e-6f);

  ArenaVector<math::Vector> vertices;
  vertices.bind(arena, 1);
  vertices.push_back(math::X_AXIS);
  CompiledHankin borrowed;
  borrowed.corner_src = ArenaSpan<math::Vector>(vertices);
  CompiledHankin moved(std::move(borrowed));
  HS_EXPECT_TRUE(borrowed.corner_src.data() == nullptr);
  HS_EXPECT_TRUE(moved.corner_src.data() == vertices.data());
  HS_EXPECT_SIZE_OR_RETURN(moved.corner_src, 1);
  HS_EXPECT_VEC(moved.corner(0), vertices[0], 1e-6f);
  destination = std::move(moved);
  HS_EXPECT_TRUE(moved.corner_src.data() == nullptr);
  HS_EXPECT_TRUE(destination.corner_src.data() == vertices.data());
  HS_EXPECT_SIZE_OR_RETURN(destination.corner_src, 1);
  HS_EXPECT_VEC(destination.corner(0), vertices[0], 1e-6f);
}

/**
 * @brief Verifies clear() drops compiled arrays, borrowed corners and topology identity.
 */
inline void test_compiled_hankin_clear() {
  Arena arena(hankin_target_buf, sizeof(hankin_target_buf));
  Arena temp(hankin_temp_buf, sizeof(hankin_temp_buf));

  PolyMesh cube;
  build_solid<Solids::Cube>(cube, temp);

  CompiledHankin compiled;
  MeshOps::compile_hankin(cube, compiled, arena, temp);
  HS_EXPECT_TRUE(compiled.base_vertices.size() > 0);
  HS_EXPECT_TRUE(compiled.static_offset > 0);
  HS_EXPECT_TRUE(compiled.corner_src.data() != nullptr);
  HS_EXPECT_NE(compiled.topology_key, 0u);

  compiled.clear();
  HS_EXPECT_EQ(compiled.base_vertices.size(), (size_t)0);
  HS_EXPECT_EQ(compiled.static_vertices.size(), (size_t)0);
  HS_EXPECT_EQ(compiled.dynamic_instructions.size(), (size_t)0);
  HS_EXPECT_EQ(compiled.static_offset, 0);
  HS_EXPECT_EQ(compiled.face_counts.size(), (size_t)0);
  HS_EXPECT_EQ(compiled.faces.size(), (size_t)0);
  HS_EXPECT_TRUE(compiled.corner_src.data() == nullptr);
  HS_EXPECT_EQ(compiled.topology_key, 0u);
}

/**
 * @brief Verifies a CompiledHankin can be recompiled after its target arena was
 *        reset, in both owned-corner and borrowed-corner modes.
 * @details Reset invalidates prior arena bindings. Debug builds trap on reuse.
 */
inline void test_compile_hankin_recompiles_after_arena_reset() {
  Arena target(hankin_target_buf, sizeof(hankin_target_buf));
  Arena temp(hankin_temp_buf, sizeof(hankin_temp_buf));

  PolyMesh cube;
  build_solid<Solids::Cube>(cube, temp);

  CompiledHankin compiled;
  MeshOps::compile_hankin(cube, compiled, target, temp);
  const size_t statics = compiled.static_vertices.size();
  const size_t dynamics = compiled.dynamic_instructions.size();
  const size_t face_count = compiled.face_counts.size();
  const size_t index_count = compiled.faces.size();

  target.reset();
  MeshOps::compile_hankin(cube, compiled, target, temp);
  HS_EXPECT_EQ(compiled.base_vertices.size(), cube.vertices.size());
  HS_EXPECT_EQ(compiled.static_vertices.size(), statics);
  HS_EXPECT_EQ(compiled.dynamic_instructions.size(), dynamics);
  HS_EXPECT_EQ(compiled.face_counts.size(), face_count);
  HS_EXPECT_EQ(compiled.faces.size(), index_count);
  HS_EXPECT_TRUE(compiled.corner_src.data() == compiled.base_vertices.data());

  target.reset();
  MeshOps::compile_hankin(cube, compiled, target, temp,
                          MeshOps::BaseVertices::BORROW);
  HS_EXPECT_EQ(compiled.base_vertices.size(), (size_t)0);
  HS_EXPECT_EQ(compiled.static_vertices.size(), statics);
  HS_EXPECT_EQ(compiled.dynamic_instructions.size(), dynamics);
  HS_EXPECT_EQ(compiled.face_counts.size(), face_count);
  HS_EXPECT_EQ(compiled.faces.size(), index_count);
  HS_EXPECT_TRUE(compiled.corner_src.data() == cube.vertices.data());

  PolyMesh out;
  MeshOps::update_hankin(compiled, out, temp, 0.4f);
  check_face_counts_consistent(out);
  check_indices_in_range(out);
}

// ---------------------------------------------------------------------------
// Topology keys and corner symmetry
// ---------------------------------------------------------------------------

/**
 * @brief Verifies dual seeds compile to distinct topology keys even though
 *        every census figure of their patterns agrees.
 * @details Cube- and octahedron-seeded patterns differ only in face order and
 *          connectivity, so the key is what tells update_hankin the two apart.
 */
inline void test_hankin_dual_seeds_share_census_not_key() {
  auto [target, target2] = HalvedArena(hankin_target_buf);
  Arena temp(hankin_temp_buf, sizeof(hankin_temp_buf));

  PolyMesh cube;
  build_solid<Solids::Cube>(cube, temp);
  CompiledHankin cube_pattern;
  MeshOps::compile_hankin(cube, cube_pattern, target, temp);
  PolyMesh cube_mesh;
  MeshOps::update_hankin(cube_pattern, cube_mesh, target, 0.4f);

  PolyMesh octa;
  build_solid<Solids::Octahedron>(octa, temp);
  CompiledHankin octa_pattern;
  MeshOps::compile_hankin(octa, octa_pattern, target2, temp);
  PolyMesh octa_mesh;
  MeshOps::update_hankin(octa_pattern, octa_mesh, target2, 0.4f);

  HS_EXPECT_EQ(octa_pattern.face_counts.size(),
               cube_pattern.face_counts.size());
  HS_EXPECT_EQ(octa_pattern.faces.size(), cube_pattern.faces.size());
  HS_EXPECT_EQ(octa_mesh.vertices.size(), cube_mesh.vertices.size());
  HS_EXPECT_TRUE(cube_pattern.topology_key != 0);
  HS_EXPECT_TRUE(cube_pattern.topology_key != octa_pattern.topology_key);

  // Classifying the pattern's own output keys the mesh to that pattern, so the
  // angle re-solve below keeps its classification instead of being rejected.
  MeshOps::classify_faces_by_topology(cube_mesh, temp, temp, target);
  HS_EXPECT_EQ(cube_mesh.topology_key, cube_pattern.topology_key);
  MeshOps::update_hankin(cube_pattern, cube_mesh, target, 0.9f);
  HS_EXPECT_EQ(cube_mesh.topology.size(), cube_pattern.face_counts.size());
}

/// The cube's congruent base faces share one topology class.
inline void test_hankin_cube_symmetric_corner_classes() {
  Arena target(hankin_target_buf, sizeof(hankin_target_buf));
  Arena temp(hankin_temp_buf, sizeof(hankin_temp_buf));
  const auto cube =
      Solids::finalize_solid(Solids::Platonic::cube(temp, target), target);
  constexpr float ANGLE = 0.1037112474f;
  auto mesh = MeshOps::hankin(cube, target, temp, ANGLE);
  MeshOps::classify_faces_by_topology(mesh, temp, temp, target);
  HS_EXPECT_EQ(cube.get_face_counts_size(), 6u);
  HS_EXPECT_MIN_SIZE_OR_RETURN(mesh.face_counts, cube.get_face_counts_size());
  HS_EXPECT_SIZE_OR_RETURN(mesh.topology, mesh.face_counts.size());
  for (size_t face = 1; face < cube.get_face_counts_size(); ++face)
    HS_EXPECT_EQ(mesh.topology[face], mesh.topology[0]);
}

/**
 * @brief Verifies a borrowed-mode re-solve against the matching pattern is
 *        accepted and leaves the output unclassified rather than keyed.
 * @details update_hankin drops the borrowed topology view on entry, so the
 *   output carries no topology key.
 */
inline void test_update_hankin_borrowed_reuse_drops_topology_key() {
  Arena target(hankin_target_buf, sizeof(hankin_target_buf));
  Arena temp(hankin_temp_buf, sizeof(hankin_temp_buf));

  PolyMesh cube;
  build_solid<Solids::Cube>(cube, temp);
  CompiledHankin compiled;
  MeshOps::compile_hankin(cube, compiled, target, temp);

  MeshState source;
  MeshOps::update_hankin(compiled, source, target, 0.4f);
  MeshOps::classify_faces_by_topology(source, temp, temp, target);
  HS_EXPECT_EQ(source.topology_key, compiled.topology_key);

  MeshState borrowed;
  borrowed.set_borrowed(
      ArenaSpan<uint8_t>(source.face_counts), ArenaSpan<uint16_t>(source.faces),
      ArenaSpan<uint16_t>(source.face_offsets),
      ArenaSpan<uint16_t>(source.topology), source.topology_key);
  HS_EXPECT_EQ(borrowed.get_topology_size(), source.topology.size());

  MeshOps::update_hankin(compiled, borrowed, target, 0.9f);

  HS_EXPECT_EQ(borrowed.get_topology_size(), static_cast<size_t>(0));
  HS_EXPECT_EQ(borrowed.topology_key, static_cast<uint32_t>(0));

  // The unclassified output is a legal set_borrowed source again.
  MeshState relayed;
  MeshOps::transform(borrowed, relayed, target);
  HS_EXPECT_EQ(relayed.num_faces(), borrowed.num_faces());
  HS_EXPECT_EQ(relayed.topology_key, static_cast<uint32_t>(0));
}

// ---------------------------------------------------------------------------
// Runner
// ---------------------------------------------------------------------------

/**
 * @brief Runs all hankin test cases under one module scope.
 * @return Number of test failures recorded by the module.
 */
inline int run_hankin_tests() {
  hs_test::ModuleFixture fixture("hankin");

  HS_RUN(test_compile_hankin_populates_arrays);
  HS_RUN(test_compile_hankin_normalizes_antipodal_fallback);
  HS_RUN(test_compile_hankin_static_vertices_are_edge_midpoints);
  HS_RUN(test_compile_hankin_star_faces_first_in_base_face_order);

  HS_RUN(test_update_hankin_flat_collapses_to_corners);
  HS_RUN(test_update_hankin_degenerate_edge_collapses_to_corner);
  HS_RUN(test_update_hankin_populates_output_mesh);
  HS_RUN(test_update_hankin_reuse_allocates_nothing);

  HS_RUN(test_hankin_one_shot_produces_valid_mesh);
  HS_RUN(test_hankin_flat_and_twisted_differ);

  HS_RUN(test_hankin_output_is_genus0_manifold);
  HS_RUN(test_compile_hankin_on_hankin_output);

  HS_RUN(test_update_hankin_resonance_star_points_stay_local);
  HS_RUN(test_update_hankin_near_parallel_angle_is_continuous);
  HS_RUN(test_solve_hankin_vertex_branches);
  HS_RUN(test_solve_hankin_vertex_convex_sector);
  HS_RUN(test_solve_hankin_vertex_ramps_are_continuous);

  HS_RUN(test_compiled_hankin_clone_deep_copies);
  HS_RUN(test_compiled_hankin_move_rebinds_corners);
  HS_RUN(test_compiled_hankin_clear);
  HS_RUN(test_compile_hankin_recompiles_after_arena_reset);
  HS_RUN(test_hankin_dual_seeds_share_census_not_key);
  HS_RUN(test_hankin_cube_symmetric_corner_classes);
  HS_RUN(test_update_hankin_borrowed_reuse_drops_topology_key);

  return fixture.result();
}

} // namespace hankin_tests
} // namespace hs_test
