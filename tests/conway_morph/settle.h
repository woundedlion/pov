/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
/** @file
 * @brief Settle correspondence of relaxed vertex order.
 */
#pragma once

#include "tests/conway_morph/fixture.h"
#include "tests/conway_morph/oracles.h"

#include <algorithm>
#include <vector>

namespace hs_test::conway_morph_tests {

// ---------------------------------------------------------------------------
// Settle correspondence: relax output vertex order is the identity over
// its input, so a relaxed endpoint is per-vertex slerpable.
// ---------------------------------------------------------------------------

/**
 * @brief Verifies relax(50) on a registry form (expand(dodecahedron), the
 *        rhombicosidodecahedron chain) preserves vertex order and topology.
 * @details Counts equal, face_counts/faces byte-identical, and each relaxed
 *          vertex stays strictly nearest to its own input vertex.
 */
inline void test_relax_is_vertex_order_identity() {
  Arena target(morph_target_buf, sizeof(morph_target_buf));
  Arena temp(morph_temp_buf, sizeof(morph_temp_buf));
  Arena aux(morph_aux_buf, sizeof(morph_aux_buf));

  PolyMesh dodeca;
  build_solid<Solids::Dodecahedron>(dodeca, temp);
  PolyMesh unrelaxed = MeshOps::expand(dodeca, target, temp);
  PolyMesh relaxed = MeshOps::relax(unrelaxed, aux, temp, 50);

  check_vertex_order_identity(relaxed, unrelaxed);
}

/** @brief Relax and reconcile retain per-face palettes throughout and at landing. */
inline void test_position_legs_preserve_face_palettes() {
  using Animation::OpLeg;
  Arena target(morph_target_buf, sizeof(morph_target_buf));
  Arena temp(morph_temp_buf, sizeof(morph_temp_buf));
  Arena aux(morph_aux_buf, sizeof(morph_aux_buf));
  Arena bank_arena(morph_bank_buf, sizeof(morph_bank_buf));
  MeshPaletteBank bank;
  bank.bake_all(bank_arena);

  PolyMesh dodeca;
  build_solid<Solids::Dodecahedron>(dodeca, temp);
  PolyMesh seed = MeshOps::expand(dodeca, target, temp);
  PolyMesh relaxed = MeshOps::relax(seed, aux, temp, 50);
  classify_in_scratch(relaxed, aux);
  const size_t faces = seed.face_counts.size();
  std::vector<uint8_t> palettes(faces);
  for (size_t f = 0; f < faces; ++f)
    palettes[f] = static_cast<uint8_t>(f % 2);

  constexpr int FRAMES = 24;
  int drawn = 0;
  auto draw = [&](Canvas &, const MeshState &, const OpLeg::Shading &sh) {
    ++drawn;
    HS_EXPECT_EQ(sh.faces, faces);
    for (size_t f = 0; f < std::min(sh.faces, faces); ++f)
      HS_EXPECT_TRUE(ramp_matches(sh.ramps[sh.face_ramp[f]],
                                  bank.bank.entries[palettes[f]].view()));
  };
  OpLeg::PaletteHandoff handoff{.bank = &bank.bank,
                                .prev_face_palette = palettes.data(),
                                .prev_faces = faces,
                                .preserve_without_births = true};
  auto run = [&](OpLeg &&leg) {
    drawn = 0;
    const auto &landing = leg.landing();
    HS_EXPECT_EQ(landing.faces, faces);
    if (landing.faces != faces)
      return;
    bool same_class_different_palette = false;
    for (size_t f = 0; f < faces; ++f) {
      HS_EXPECT_EQ(landing.from_palette[f], palettes[f]);
      HS_EXPECT_EQ(landing.landed_palette(f), palettes[f]);
      HS_EXPECT_EQ(landing.topology[f], relaxed.topology[f]);
      for (size_t other = 0; other < f; ++other)
        same_class_different_palette |=
            landing.topology[f] == landing.topology[other] &&
            palettes[f] != palettes[other];
    }
    HS_EXPECT_TRUE(same_class_different_palette);

    hs_test::StubEffect fx(288, 144);
    hs_test::drive_leg(leg, fx, FRAMES);
    HS_EXPECT_EQ(drawn, FRAMES);
  };
  run(OpLeg(seed, OpLeg::RelaxSpec{.iterations = 50, .sweep_frames = FRAMES},
            target, draw, handoff));
  OpLeg reconcile(seed,
                  OpLeg::ReconcileSpec{.to_positions = relaxed.vertices.data(),
                                       .to_count = relaxed.vertices.size(),
                                       .sweep_frames = FRAMES},
                  target, draw, handoff);
  const auto &landing = reconcile.landing();
  HS_EXPECT_TRUE(landing.arrival_topology != nullptr);
  HS_EXPECT_TRUE(landing.arrival_point != nullptr);
  HS_EXPECT_EQ(landing.arrival_points, relaxed.vertices.size());
  if (const auto *topology = landing.arrival_topology) {
    HS_EXPECT_TRUE(
        std::ranges::equal(topology->face_counts, relaxed.face_counts));
    HS_EXPECT_TRUE(std::ranges::equal(topology->faces, relaxed.faces));
  }
  if (landing.arrival_point &&
      landing.arrival_points == relaxed.vertices.size())
    for (size_t i = 0; i < landing.arrival_points; ++i)
      HS_EXPECT_EQ(landing.arrival_point[i].decode(),
                   math::Snorm3::encode(relaxed.vertices[i]).decode());
  run(std::move(reconcile));
}

} // namespace hs_test::conway_morph_tests
