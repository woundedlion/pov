/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
/** @file
 * @brief Topology constancy over open morph intervals.
 */
#pragma once

#include "tests/conway_morph/fixture.h"
#include "tests/mesh_test_util.h"

#include <vector>
#include <algorithm>

namespace hs_test::conway_morph_tests {

// ---------------------------------------------------------------------------
// Topology-constancy sweep: connectivity is fixed on the open interval,
// so classification and palette assignment can hoist to once per leg.
// ---------------------------------------------------------------------------

/** Samples per edge sweep. */
constexpr int SWEEP_SAMPLES = 16;

/** Collapsing-edge chord floor at ConwayGraph::T_JITTERBUG_OCTA_MIN, with margin. */
inline constexpr float JITTERBUG_MIN_EDGE_CHORD = 0.019f;

/**
 * @brief Tracks mesh and shading invariants for swept (non-gated) `OpLeg` draws.
 * @details Requires matching, constant face counts, valid ramp indices,
 * non-null bank and crossfade endpoints, and stable vertex count and order.
 */
struct LegDrawProbe {
  int ramp_count = 0;       /**< LUT array length for this leg. */
  size_t drawn = 0;         /**< Frames handed to the callback. */
  size_t faces = 0;         /**< Face count latched on the first frame. */
  float worst_step = 0.0f;  /**< Largest per-vertex motion between frames. */
  float last_weight = 0.0f; /**< Crossfade weight of the previous frame. */
  std::vector<math::Vector> prev_v; /**< Previous frame's vertices. */

  /**
   * @brief Folds one drawn frame in.
   * @param m Compiled mesh handed to the callback.
   * @param sh Shading handed alongside it.
   */
  void observe(const MeshState &m, const Animation::OpLeg::Shading &sh) {
    HS_EXPECT_EQ(m.face_counts.size(), sh.faces);
    if (drawn == 0)
      faces = sh.faces;
    else
      HS_EXPECT_EQ(sh.faces, faces);
    for (size_t f = 0; f < sh.faces; ++f)
      HS_EXPECT_LT(static_cast<int>(sh.face_ramp[f]), ramp_count);
    HS_EXPECT_TRUE(sh.bank != nullptr && sh.ramp_from != nullptr &&
                   sh.ramp_to != nullptr);
    const float previous = drawn == 0 ? sh.weight : last_weight;
    HS_EXPECT_EQ(sh.previous_weight, previous);
    last_weight = sh.weight;
    if (!prev_v.empty()) {
      HS_EXPECT_EQ(m.vertices.size(), prev_v.size());
      for (size_t i = 0; i < std::min(m.vertices.size(), prev_v.size()); ++i)
        worst_step = fold_worst(
            worst_step, math::distance_between(m.vertices[i], prev_v[i]));
    }
    prev_v.assign(m.vertices.begin(), m.vertices.end());
    ++drawn;
  }
};

/** Raw mesh counts a Conway operator is required to produce. */
struct OpCounts {
  size_t v; /**< Vertices. */
  size_t f; /**< Faces. */
  size_t i; /**< Flat face indices; on a closed mesh this is 2E. */
};

/**
 * @brief Counts a closed mesh's degree-2 vertices.
 * @param m Closed manifold mesh; each index is one face incidence.
 * @return Vertices with exactly two incident faces.
 * @details Truncate, expand and snub drop the 2-gon around each such vertex.
 *          Hankin outputs carry degree-2 star points. Simple-registry solids
 *          carry none.
 */
inline size_t degree_two_vertex_count(const PolyMesh &m) {
  return conway_tests::vertex_degree_histogram(m)[2];
}

/**
 * @brief Closed-form output counts of each Conway operator the graph sweeps.
 * @param op Operator applied.
 * @param seed Seed mesh.
 * @return The counts @p op must produce from @p seed, at every sweep parameter
 *         on the open interval.
 * @details Standard Conway arithmetic in the seed's (V, E, F): truncate
 *          (2E, F+V, 3E), expand (2E, F+V+E, 4E), snub (2E, F+V+2E, 5E),
 *          chamfer (V+2E, F+E, 4E) as (V', F', E'); the returned index count
 *          is 2E'. Truncate, expand and snub drop one face and one edge for
 *          each degree-2 vertex's 2-gon.
 */
inline OpCounts morph_op_counts(ConwayGraph::MorphOp op, const PolyMesh &seed) {
  const size_t v = seed.vertices.size();
  const size_t f = seed.face_counts.size();
  const size_t e = seed.faces.size() / 2;
  const size_t d2 = degree_two_vertex_count(seed);
  switch (op) {
  case ConwayGraph::MorphOp::TRUNCATE:
    return {2 * e, f + v - d2, 6 * e - 2 * d2};
  case ConwayGraph::MorphOp::EXPAND:
    return {2 * e, f + v + e - d2, 8 * e - 2 * d2};
  case ConwayGraph::MorphOp::SNUB:
    return {2 * e, f + v + 2 * e - d2, 10 * e - 2 * d2};
  case ConwayGraph::MorphOp::CHAMFER:
    return {v + 2 * e, f + e, 8 * e};
  }
  return {v, f, seed.faces.size()};
}

/**
 * @brief Closed-form output counts of MeshOps::hankin, at any contact angle.
 * @param seed Seed mesh.
 * @return {3E, F+V, 8E}.
 * @details One midpoint per edge and one star point per half-edge, one star
 *          face per seed face and one rosette per seed vertex. Degree-2
 *          vertices raise a quad rosette like any other.
 */
inline OpCounts hankin_op_counts(const PolyMesh &seed) {
  const size_t e = seed.faces.size() / 2;
  return {3 * e, seed.face_counts.size() + seed.vertices.size(), 8 * e};
}

/**
 * @brief Asserts a sweep sample's raw counts equal a derived expectation.
 * @param v Sample vertex count.
 * @param f Sample face count.
 * @param i Sample flat index count.
 * @param d Expected counts.
 */
inline void expect_op_counts(size_t v, size_t f, size_t i, const OpCounts &d) {
  HS_EXPECT_EQ(v, d.v);
  HS_EXPECT_EQ(f, d.f);
  HS_EXPECT_EQ(i, d.i);
}

/**
 * @brief Returns the production clamp of both edge sweep endpoints.
 * @param e Edge to clamp.
 * @param t_lo Out: clamped t_from.
 * @param t_hi Out: clamped t_to.
 */
inline void edge_sweep_interval(const ConwayGraph::EdgeSpec &e, float &t_lo,
                                float &t_hi) {
  t_lo = ConwayGraph::clamp_edge_endpoint(e, e.t_from);
  t_hi = ConwayGraph::clamp_edge_endpoint(e, e.t_to);
}

/// @brief Face connectivity captured at the start of a sweep.
struct SweepOpening {
  /// @brief Captures the opening face connectivity.
  /// @param mesh Opening sample.
  void record(const PolyMesh &mesh) {
    counts.assign(mesh.face_counts.begin(), mesh.face_counts.end());
    indices.assign(mesh.faces.begin(), mesh.faces.end());
  }

  /// @brief Checks the sample against the opening face connectivity.
  /// @param mesh Sample to compare.
  void expect_same(const PolyMesh &mesh) const {
    HS_EXPECT_TRUE(std::equal(counts.begin(), counts.end(),
                              mesh.face_counts.begin(),
                              mesh.face_counts.end()));
    HS_EXPECT_TRUE(std::equal(indices.begin(), indices.end(),
                              mesh.faces.begin(), mesh.faces.end()));
  }

private:
  std::vector<uint8_t> counts;
  std::vector<uint16_t> indices;
};

/**
 * @brief Verifies every edge holds constant topology across its sweep:
 *        fixed V/F/I, two-face edge incidence, Euler characteristic 2,
 *        all faces >= 3 sides, near-unit vertices, no traps.
 * @details Snub twist and clamped t interpolate with the same leg progress.
 */
inline void test_edge_sweeps_hold_topology() {
  for (int ei = 0; ei < ConwayGraph::NUM_EDGES; ++ei) {
    const ConwayGraph::EdgeSpec &e = ConwayGraph::EDGES[ei];
    const int failed_before = hs_test::stats().failed;

    auto [sa, sb] = HalvedArena(morph_aux_buf);
    PolyMesh seed = Solids::simple_registry[e.seed_solid].generate(sa, sb);

    float t_lo, t_hi;
    edge_sweep_interval(e, t_lo, t_hi);

    size_t v0 = 0;
    SweepOpening opening;
    for (int s = 0; s < SWEEP_SAMPLES; ++s) {
      const float u = static_cast<float>(s) / (SWEEP_SAMPLES - 1);
      const float t = t_lo + (t_hi - t_lo) * u;
      const float twist = e.twist_from + (e.twist_to - e.twist_from) * u;

      Arena target(morph_target_buf, sizeof(morph_target_buf));
      Arena temp(morph_temp_buf, sizeof(morph_temp_buf));
      PolyMesh out = run_edge_op(e, seed, target, temp, t, twist);

      if (s == 0) {
        v0 = out.vertices.size();
        opening.record(out);
        expect_op_counts(v0, out.face_counts.size(), out.faces.size(),
                         morph_op_counts(e.op, seed));
      } else {
        HS_EXPECT_EQ(out.vertices.size(), v0);
        opening.expect_same(out);
      }
      for (size_t fi = 0; fi < out.face_counts.size(); ++fi)
        HS_EXPECT_TRUE(out.face_counts[fi] >= 3);
      const bool counts_valid = check_face_counts_consistent(out);
      const bool indices_valid = check_indices_in_range(out);
      check_all_unit_vertices(out, 1e-3f);
      if (!counts_valid || !indices_valid)
        continue;
      conway_tests::check_euler_characteristic_two(out);
      HS_EXPECT_EQ(conway_tests::count_inward_winding(out), 0);
      if (ConwayGraph::is_jitterbug_edge(e)) {
        float min_edge = 1e9f;
        for_each_face_edge(
            out, [&](const math::Vector &a, const math::Vector &b) {
              min_edge = std::min(min_edge, math::distance_between(a, b));
            });
        HS_EXPECT_GE(min_edge, JITTERBUG_MIN_EDGE_CHORD);
      }
    }

    if (hs_test::stats().failed != failed_before)
      std::printf("    [sweep] edge %d: %s -> %s\n", ei,
                  Solids::simple_registry[e.from_node].name,
                  Solids::simple_registry[e.to_node].name);
  }
}

} // namespace hs_test::conway_morph_tests
