/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
/** @file
 * @brief Conway recipe and morph test helpers.
 */
#pragma once

#include "core/mesh/recipe.h"
#include "core/memory.h"
#include "core/mesh/conway_graph.h"
#include "core/mesh/solids.h"
#include "effects/HankinSolids.h"
#include "tests/test_harness.h"
#include "tests/mesh_test_util.h"
#include "tests/test_fixture.h"

#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace hs_test {

/**
 * @brief Checks that the target palettes form a permutation of the bank.
 * @param landing Leg's palette assignment.
 */
inline void
expect_target_permutation(const Animation::OpLeg::Landing &landing) {
  using Animation::OpLeg;
  bool seen_to[OpLeg::PALETTES] = {};
  for (int i = 0; i < OpLeg::PALETTES; ++i) {
    HS_EXPECT_LE((int)landing.to_palette[i], OpLeg::PALETTES - 1);
    if (landing.to_palette[i] < OpLeg::PALETTES)
      seen_to[landing.to_palette[i]] = true;
  }
  for (bool s : seen_to)
    HS_EXPECT_TRUE(s);
}

/** @brief Assigns palettes cyclically in face order.
 * @param faces Number of faces.
 * @return One bank index per face. */
inline std::vector<uint8_t> cyclic_palettes(size_t faces) {
  std::vector<uint8_t> palettes(faces);
  for (size_t f = 0; f < faces; ++f)
    palettes[f] = static_cast<uint8_t>(f % Animation::OpLeg::PALETTES);
  return palettes;
}

/** @brief Steps a morph leg and advances its effect's display per frame.
 * @tparam Leg Morph animation.
 * @tparam Effect Effect owning the canvas.
 * @param leg Animation to step.
 * @param effect Canvas and display owner.
 * @param frames Number of frames. */
template <typename Leg, typename Effect>
void drive_leg(Leg &leg, Effect &effect, int frames) {
  for (int frame = 0; frame < frames; ++frame) {
    HS_CONTEXT("f", frame);
    {
      Canvas canvas(effect);
      leg.step(canvas);
    }
    effect.advance_display();
  }
}

/** @brief Topology fingerprint of one sweep sample. */
struct SweepFingerprint {
  size_t v = 0;        /**< Raw vertex count. */
  size_t f = 0;        /**< Raw face count. */
  size_t i = 0;        /**< Raw face-index count. */
  size_t compiled = 0; /**< Compiled face count. */
};

/**
 * @brief Fingerprints a swept mesh and runs the structural checks.
 * @param swept Sweep sample.
 * @param a Arena receiving the compiled mesh.
 * @param b Compile scratch arena.
 * @return The sample's fingerprint.
 */
inline SweepFingerprint check_sweep_sample(const PolyMesh &swept, Arena &a,
                                           Arena &b) {
  MeshState compiled;
  MeshOps::compile(swept, compiled, a, b);
  check_face_counts_consistent(swept);
  check_indices_in_range(swept);
  check_all_unit_vertices(swept, 1e-3f);
  conway_tests::check_euler_characteristic_two(swept);
  HS_EXPECT_TRUE(!swept.vertices.empty() && !swept.face_counts.empty() &&
                 !swept.faces.empty());
  return {swept.vertices.size(), swept.face_counts.size(), swept.faces.size(),
          compiled.face_counts.size()};
}

/**
 * @brief Asserts a sweep sample fingerprint matches the opening one.
 * @param s Sample fingerprint.
 * @param first Opening-sample fingerprint.
 * @return Whether all topology counts match.
 */
inline bool expect_same_fingerprint(const SweepFingerprint &s,
                                    const SweepFingerprint &first) {
  HS_EXPECT_EQ(s.v, first.v);
  HS_EXPECT_EQ(s.f, first.f);
  HS_EXPECT_EQ(s.i, first.i);
  HS_EXPECT_EQ(s.compiled, first.compiled);
  return s.v == first.v && s.f == first.f && s.i == first.i &&
         s.compiled == first.compiled;
}

/**
 * @brief Applies an effect arena budget after resetting the global fixture.
 * @param budget Persistent and scratch partition budget.
 * @return Guard restoring the previous arena split.
 */
[[nodiscard]] inline ScopedArenaSplit effect_split(const ArenaSplit &budget) {
  reset_globals();
  return {budget.persistent(GLOBAL_ARENA_SIZE), budget.scratch_a,
          budget.scratch_b};
}

/**
 * @brief Finalizes a site's seed while restoring both staging arenas.
 * @tparam Site Site providing a seed builder.
 * @param site Site whose seed is built.
 * @param persist Arena owning the returned seed.
 * @param a First seed staging arena.
 * @param b Second seed staging arena.
 * @return Seed mesh owned by persist.
 */
template <typename Site>
inline PolyMesh finalize_site_seed(const Site &site, Arena &persist, Arena &a,
                                   Arena &b) {
  ScratchScope ga(a);
  ScratchScope gb(b);
  return Solids::finalize_solid(site.seed(a, b), persist);
}

/** @brief Builds the lowered recipe prefix before zero-based OCCURRENCE of OP. */
template <const Solids::Recipe &RECIPE, Solids::Op OP, size_t OCCURRENCE = 0>
inline PolyMesh recipe_step_seed(Arena &a, Arena &b) {
  constexpr size_t CAPACITY = Solids::lowered_step_count(RECIPE);
  Solids::OpStep lowered[CAPACITY];
  const size_t count = Solids::expand_to_primitives(RECIPE, lowered, CAPACITY);
  size_t prefix = 0;
  size_t occurrence = 0;
  while (prefix < count) {
    if (lowered[prefix].op == OP && occurrence++ == OCCURRENCE)
      break;
    ++prefix;
  }
  HS_EXPECT_LT(prefix, count);
  return Solids::build_steps(RECIPE.seed, lowered, prefix, a, b);
}

namespace conway_morph_tests {
/**
 * @brief Runs an edge's operator on a seed at one parameter point.
 * @param e Edge whose op kind is dispatched.
 * @param seed Seed mesh the op runs on.
 * @param target Arena receiving the output mesh.
 * @param temp Arena for the op's transient scratch.
 * @param t Operator parameter.
 * @param twist Snub twist (snub edges only).
 * @return The swept PolyMesh in `target`.
 */
inline PolyMesh run_edge_op(const ConwayGraph::EdgeSpec &e,
                            const PolyMesh &seed, Arena &target, Arena &temp,
                            float t, float twist) {
  switch (e.op) {
  case ConwayGraph::MorphOp::TRUNCATE:
    return MeshOps::truncate(seed, target, temp, t);
  case ConwayGraph::MorphOp::EXPAND:
    return MeshOps::expand(seed, target, temp, t);
  case ConwayGraph::MorphOp::SNUB:
    return MeshOps::snub(seed, target, temp, t, twist);
  case ConwayGraph::MorphOp::CHAMFER:
    return MeshOps::chamfer(seed, target, temp, t);
  }
  return PolyMesh{};
}

} // namespace conway_morph_tests

/** Frame ceiling between walk arrivals given a Hankin cycle and a settling leg. */
constexpr int ARRIVAL_FRAMES = HankinSolids<96, 20>::HANKIN_SWEEP_FRAMES + 1 +
                               ConwayGraph::SWEEP_FRAMES +
                               ConwayGraph::SETTLE_FRAMES;

namespace conway_soak_tests {
/**
 * @brief White-box accessor for HankinSolids' graph-walk state.
 */
struct HankinWalkProbe {
  /// @param fx Walk to advance.
  /// @return Whether the node changed within `ARRIVAL_FRAMES`.
  template <int W, int H>
  static bool advance_to_arrival(HankinSolids<W, H> &fx) {
    const int before = node(fx);
    for (int frame = 0; frame < ARRIVAL_FRAMES && node(fx) == before; ++frame) {
      fx.draw_frame();
      fx.advance_display();
    }
    HS_EXPECT_NE(node(fx), before);
    return node(fx) != before;
  }

  /** @brief Builds a clean endpoint mesh from the held seed. */
  static PolyMesh node_mesh_at(const ConwayGraph::EdgeSpec &edge, bool to_end,
                               const PolyMesh &seed, Arena &a, Arena &b) {
    return HankinSolids<96, 20>::node_mesh_at(seed, edge, to_end, a, b);
  }

  /**
   * @brief Current graph node (simple-registry index).
   */
  template <int W, int H> static int node(const HankinSolids<W, H> &fx) {
    return fx.node;
  }
  /**
   * @brief Node the walk is routing to; equal to node() during a sweep.
   */
  template <int W, int H> static int dest(const HankinSolids<W, H> &fx) {
    return fx.dest;
  }
  /**
   * @brief Edge of the last (or in-flight) leg.
   */
  template <int W, int H> static int cur_edge(const HankinSolids<W, H> &fx) {
    return fx.cur_edge;
  }
  /**
   * @brief Platonic solid the held seed mesh represents.
   */
  template <int W, int H>
  static int seed_identity(const HankinSolids<W, H> &fx) {
    return fx.seed_identity;
  }
  /**
   * @brief In-flight leg's arrival data, or nullptr between legs.
   */
  template <int W, int H>
  static const Animation::OpLeg::Landing *
  pending_landing(const HankinSolids<W, H> &fx) {
    return fx.pending_landing;
  }
  /**
   * @brief Face count of the current node's base mesh.
   */
  template <int W, int H>
  static size_t node_faces(const HankinSolids<W, H> &fx) {
    return fx.node_faces;
  }
  /**
   * @brief Displayed palette per node base face (emission order).
   */
  template <int W, int H>
  static const uint8_t *node_face_palette(const HankinSolids<W, H> &fx) {
    return fx.node_face_palette;
  }
  /**
   * @brief Per star face, the palette of the rosettes closing over it — the
   * ramp it cross-fades onto as it closes at the sweep's midpoint.
   */
  template <int W, int H>
  static const uint8_t *star_rim_palette(const HankinSolids<W, H> &fx) {
    return fx.star_rim_palette;
  }
  /** @brief First dynamic star-point index in the hankin mesh's faces; the
   * indices before it are edge midpoints. */
  template <int W, int H>
  static size_t star_point_base(const HankinSolids<W, H> &fx) {
    return static_cast<size_t>(fx.compiled_hankin.static_offset);
  }
  /**
   * @brief Live class-slot -> palette assignment the hankin cycle draws with.
   */
  template <int W, int H>
  static const std::array<int, HankinSolids<W, H>::NUM_PALETTES> &
  palette_idx(const HankinSolids<W, H> &fx) {
    return fx.palette_idx;
  }
  /**
   * @brief Per-slot crossfade origin palette for the current hankin cycle.
   */
  template <int W, int H>
  static const std::array<int, HankinSolids<W, H>::NUM_PALETTES> &
  strap_from(const HankinSolids<W, H> &fx) {
    return fx.strap_from;
  }
  /**
   * @brief Bitmask of slots crossfading over the current opening window.
   */
  template <int W, int H>
  static uint8_t strap_blend_mask(const HankinSolids<W, H> &fx) {
    return fx.strap_blend_mask;
  }
  /**
   * @brief Sprite draws since the active hankin cycle's opening bookend.
   */
  template <int W, int H>
  static int hankin_cycle_frame(const HankinSolids<W, H> &fx) {
    return fx.hankin_cycle_frame;
  }
  /**
   * @brief Strap-crossfade window length, in sprite frames.
   */
  template <int W, int H>
  static int strap_blend_frames(const HankinSolids<W, H> &) {
    return HankinSolids<W, H>::STRAP_BLEND_FRAMES;
  }
  /** @brief Shape blend weights at a cycle frame. */
  template <int W, int H>
  static auto shape_weights(const HankinSolids<W, H> &fx, int cycle_frame) {
    return fx.shape_weights(cycle_frame);
  }
  /** @brief Interlace sweep angle at a cycle frame. */
  template <int W, int H>
  static float sweep_angle(const HankinSolids<W, H> &fx, int cycle_frame) {
    return fx.sweep_wave()(math::ease_linear(static_cast<float>(cycle_frame) /
                                             fx.HANKIN_SWEEP_FRAMES));
  }
  /** @brief Interlace-angle sweep length, in sprite frames. */
  template <int W, int H> static int sweep_frames(const HankinSolids<W, H> &) {
    return HankinSolids<W, H>::HANKIN_SWEEP_FRAMES;
  }
  /**
   * @brief The on-screen hankin mesh (topology carries the class slots).
   */
  template <int W, int H>
  static const MeshState &mesh(const HankinSolids<W, H> &fx) {
    return fx.hankin_mesh;
  }
  /**
   * @brief Baked palette bank the effect shades with.
   */
  template <int W, int H>
  static const MeshPaletteBank &palette_bank(const HankinSolids<W, H> &fx) {
    return fx.palette_bank;
  }
  /**
   * @brief Runs per-slot LUT resolution for fixed-frame shading.
   */
  template <int W, int H>
  static void resolve_slot_luts(
      HankinSolids<W, H> &fx, int cycle_frame,
      BakedPalette (&blended)[HankinSolids<W, H>::NUM_PALETTES],
      const BakedPalette *(&star_by_slot)[HankinSolids<W, H>::NUM_PALETTES],
      const BakedPalette *(&strap_by_slot)[HankinSolids<W, H>::NUM_PALETTES],
      Arena &scratch) {
    fx.resolve_hankin_slot_luts(cycle_frame, false, blended, star_by_slot,
                                strap_by_slot, scratch);
  }
  /**
   * @brief Rebuilds the hankin mesh at `angle` and renders it through the
   * production draw path at the current (unadvanced) orientation with the
   * given shape weights and cycle-frame palettes.
   * @details The timeline is not stepped, so the camera stays fixed across
   * calls.
   */
  template <int W, int H>
  static void render_at_angle(HankinSolids<W, H> &fx, Canvas &canvas,
                              float angle, int cycle_frame,
                              HankinSolidsDetail::ShapeWeights weights,
                              Arena &scratch) {
    MeshOps::update_hankin(fx.compiled_hankin, fx.hankin_mesh, persistent_arena,
                           angle);
    BakedPalette blended[HankinSolids<W, H>::NUM_PALETTES];
    const BakedPalette *star_by_slot[HankinSolids<W, H>::NUM_PALETTES];
    const BakedPalette *strap_by_slot[HankinSolids<W, H>::NUM_PALETTES];
    fx.resolve_hankin_slot_luts(cycle_frame, false, blended, star_by_slot,
                                strap_by_slot, scratch);
    fx.draw_mesh(canvas, fx.hankin_mesh, star_by_slot, strap_by_slot,
                 {weights, weights});
  }
};

} // namespace conway_soak_tests
} // namespace hs_test
