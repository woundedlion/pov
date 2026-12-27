/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
/** @file
 * @brief Vertex correspondence in smooth kis and needle transitions. */
#pragma once

#include "effects/IslamicStars.h"
#include "tests/conway_morph/fixture.h"
#include "tests/conway_morph/oracles.h"

#include <numeric>
#include <vector>

namespace hs_test::conway_morph_tests {

// ---------------------------------------------------------------------------
// Smooth kis/needle reconcile: the identity meshes (dt / dtd) and the authored
// kis/needle meshes are topology-exact (identical V/E/F/I); the residual gap is
// closed by a per-vertex great-circle slerp along the nearest-vertex bijection.
// ---------------------------------------------------------------------------

/** One smooth-kis/needle macro site: how X is reached, and which identity vs
 * authored meshes the reconcile leg spans. */
struct ReconcileSite {
  const char *name;             /**< Diagnostic label. */
  const Solids::Recipe *recipe; /**< Recipe containing the kis step. */
  bool dtd; /**< true = standalone kis (dtd); false = trailing dual,kis (dt). */
};

/// Recipe sites for smooth kis and needle reconciliation.
inline const ReconcileSite RECONCILE_SITES[] = {
    {"needle", &TRUNCATED_ICOSAHEDRON_AMBO_RELAX_HK54_NEEDLE_RECIPE, false},
    {"gyro_kis", &Solids::TRUNCATED_OCTAHEDRON_GYRO_KIS_HK17_RECIPE, false},
    {"truncatedCube_hk90_meta", &Solids::TRUNCATED_CUBE_HK90_META_RECIPE,
     false},
    {"icosahedron_kis_gyro", &Solids::ICOSAHEDRON_KIS_GYRO_RECIPE, true},
};

/**
 * @brief Verifies the Conway-identity reconcile is well-posed on every smooth
 *        kis/needle seed: the identity mesh (dt/dtd) and the authored kis/needle
 *        mesh share face cycles under the nearest-vertex bijection, and the
 *        residual chord the reconcile slerp closes is bounded.
 * @details The brute-force argmax-dot map here is an independent oracle;
 * MeshOps::reconcile_vertices (the shipping z-banded search) is run on the same
 * endpoints and must reproduce it vertex for vertex.
 */
inline void test_reconcile_bijection_wellposed() {
  // Bound the gap closed by the reconcile slerp.
  constexpr float MAX_RESIDUAL_CHORD = 0.10f;
  for (const ReconcileSite &site : RECONCILE_SITES) {
    HS_CONTEXT(site.name);
    const int failed_before = hs_test::stats().failed;
    Arena a(morph_target_buf, sizeof(morph_target_buf));
    Arena b(morph_temp_buf, sizeof(morph_temp_buf));
    Arena aux(morph_aux_buf, sizeof(morph_aux_buf));
    Arena keep(morph_persist_buf, sizeof(morph_persist_buf));

    constexpr size_t CAPACITY = IslamicStarsDetail::MAX_BUILD_OPS;
    const size_t lowered_count = Solids::lowered_step_count(*site.recipe);
    HS_EXPECT_LE(lowered_count, CAPACITY);
    if (lowered_count > CAPACITY)
      continue;
    Solids::OpStep lowered[CAPACITY];
    const size_t count =
        Solids::expand_to_primitives(*site.recipe, lowered, CAPACITY);
    // Locate the kis and its preceding dual (dt pair) or its standalone form.
    size_t kis = count;
    for (size_t k = 0; k < count; ++k)
      if (lowered[k].op == Solids::Op::KIS) {
        kis = k;
        break;
      }
    HS_EXPECT_LT(kis, count);
    HS_EXPECT_TRUE(site.dtd || kis > 0);
    if (kis >= count || (!site.dtd && kis == 0))
      continue;
    const bool dt_pair_or_dtd =
        site.dtd || lowered[kis - 1].op == Solids::Op::DUAL;
    HS_EXPECT_TRUE(dt_pair_or_dtd);
    if (!dt_pair_or_dtd)
      continue;
    const size_t x_prefix = site.dtd ? kis : kis - 1; // steps to reach X

    PolyMesh x =
        Solids::build_steps(site.recipe->seed, lowered, x_prefix, a, b);
    PolyMesh x_copy; // stable copy: identity/authored reuse a,b as ping-pong
    MeshOps::clone(x, x_copy, aux);

    // identity: dt = dual(truncate(x)); dtd = dual(truncate(dual(x))). Clone the
    // identity out of a/b before building authored, which reuses those arenas.
    PolyMesh identity;
    PolyMesh authored;
    if (site.dtd) {
      PolyMesh dual_x = MeshOps::dual(x_copy, a, b);
      PolyMesh dual_x_copy;
      MeshOps::clone(dual_x, dual_x_copy, aux);
      PolyMesh t = MeshOps::truncate(dual_x_copy, a, b, RECONCILE_TRUNCATE_T);
      MeshOps::clone(MeshOps::dual(t, b, a), identity, keep);
      authored = MeshOps::kis(x_copy, a, b); // kis(x)
    } else {
      PolyMesh t = MeshOps::truncate(x_copy, a, b, RECONCILE_TRUNCATE_T);
      MeshOps::clone(MeshOps::dual(t, b, a), identity, keep);
      authored = MeshOps::needle(x_copy, a, b); // kis(dual(x))
    }

    const size_t v = identity.vertices.size();
    if (!expect_same_mesh_sizes(identity, authored))
      continue;

    // Per-vertex nearest (argmax-dot) map identity -> authored;
    // must be injective.
    std::vector<bool> used(v, false);
    std::vector<int> match(v, -1);
    float worst_chord = 0.0f;
    bool injective = true;
    for (size_t i = 0; i < v; ++i) {
      int best = -1;
      float best_dot = -2.0f;
      for (size_t j = 0; j < v; ++j) {
        const float d = math::dot(identity.vertices[i], authored.vertices[j]);
        if (d > best_dot) {
          best_dot = d;
          best = static_cast<int>(j);
        }
      }
      if (best < 0 || used[best])
        injective = false;
      else
        used[best] = true;
      match[i] = best;
      if (best >= 0)
        worst_chord = fold_worst(
            worst_chord, math::distance_between(identity.vertices[i],
                                                authored.vertices[best]));
    }
    HS_EXPECT_TRUE(injective);
    HS_EXPECT_LE(worst_chord, MAX_RESIDUAL_CHORD);

    if (injective && worst_chord <= MAX_RESIDUAL_CHORD) {
      const std::vector<size_t> correspondence(match.begin(), match.end());
      std::vector<size_t> indices(v);
      std::iota(indices.begin(), indices.end(), size_t{0});
      const auto mapped = face_cycles(identity, correspondence);
      const auto expected = face_cycles(authored, indices);
      HS_EXPECT_TRUE(mapped && expected && mapped == expected);

      PolyMesh reconciled;
      MeshOps::reconcile_vertices(identity, authored, reconciled, b, aux);
      if (!expect_same_connectivity(reconciled, identity))
        continue;
      bool matches_oracle = true;
      for (size_t i = 0; i < v; ++i)
        matches_oracle &= reconciled.vertices[i] ==
                          authored.vertices[static_cast<size_t>(match[i])];
      HS_EXPECT_TRUE(matches_oracle);
    }

    if (hs_test::stats().failed != failed_before)
      std::printf("    [reconcile] %s FAILED (V=%zu inj=%d worst_chord=%.4f)\n",
                  site.name, v, injective ? 1 : 0, (double)worst_chord);
    else
      std::printf("  [reconcile] %s: V=%zu F=%zu bijective worst_chord=%.4f\n",
                  site.name, v, identity.face_counts.size(),
                  (double)worst_chord);
  }
}

} // namespace hs_test::conway_morph_tests
