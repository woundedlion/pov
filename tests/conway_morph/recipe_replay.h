/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once
/** @file
 * @brief Leg-by-leg replay tests for solid recipes.
 */

#include "effects/IslamicStars.h"
#include "tests/conway_morph/fixture.h"

#include <vector>
#include <array>
#include <algorithm>
#include <span>

namespace hs_test::conway_morph_tests {

// ---------------------------------------------------------------------------
// Recipe chain build replay: chains are lowered and replayed leg by leg
// through individual OpLegs with a recording draw callback. DUAL/KIS run as
// gated swaps, so arena budgets are gated only for chains without them.
// ---------------------------------------------------------------------------

/** The arena split is canvas-independent; this instantiation names it. */
using IslamicFx = IslamicStars<288, 144>;

constexpr size_t ISLAMIC_SCRATCH_A_BUDGET =
    IslamicFx::RECIPE_BUDGET.scratch_a; /**< IslamicStars recipe scratch_a. */
constexpr size_t ISLAMIC_SCRATCH_B_BUDGET =
    IslamicFx::RECIPE_BUDGET.scratch_b; /**< IslamicStars recipe scratch_b. */
/** Device persistent budget of IslamicStars' arena split. */
constexpr size_t ISLAMIC_PERSISTENT_BUDGET =
    IslamicFx::RECIPE_BUDGET.device_persistent();
/** Scratch capacity the replay runs with, above every budget it gates. */
constexpr size_t REPLAY_SCRATCH_CAPACITY = 512 * 1024;

/**
 * @brief Arena high-waters and shape of one replayed chain.
 */
struct ChainPeaks {
  size_t persistent = 0;  /**< persistent_arena high-water, bytes. */
  size_t scratch_a = 0;   /**< scratch_arena_a high-water, bytes. */
  size_t scratch_b = 0;   /**< scratch_arena_b high-water, bytes. */
  size_t legs = 0;        /**< Lowered primitive step count. */
  size_t faces = 0;       /**< Face count of the finished solid. */
  int palettes = 0;       /**< Distinct palettes on the finished shape. */
  int final_classes = 0;  /**< Distinct newborn classes on the final leg. */
  int blend_pairs = 0;    /**< Max distinct (from, to) pairs on any leg. */
  bool supported = false; /**< Every lowered step has a replay leg kind. */
  bool production_schedule =
      true; /**< No approximated DUAL/KIS bridge scheduling. */
};

/** @brief Frames on each side of a gated replay swap. */
inline constexpr int REPLAY_GATE_HALF_FRAMES = 6;

/** @brief Builds one replay step's raw endpoint in its scratch arenas.
 * @param step Primitive operation to replay.
 * @param current Departure mesh.
 * @param a First scratch arena.
 * @param b Second scratch arena.
 * @return Unfinalized arrival mesh. */
inline PolyMesh replay_endpoint(const Solids::OpStep &step,
                                const PolyMesh &current, Arena &a, Arena &b) {
  switch (step.op) {
  case Solids::Op::KIS:
    return MeshOps::kis(current, a, b);
  case Solids::Op::DUAL:
    return MeshOps::dual(current, a, b);
  default:
    return RecipeLegLengths::clean_endpoint(step, current, a, b);
  }
}

/** @brief Constructs the production or gated approximation for a replay step.
 * @param step Primitive operation to replay.
 * @param cur Departure mesh.
 * @param frames Duration in frames for a non-gated leg.
 * @param arena Storage for the leg.
 * @param cb Draw callback for replay frames.
 * @param handoff Departure face palettes and palette bank.
 * @param bookend Arrival face classes.
 * @return A gated swap for kis or dual, otherwise a production build leg. */
inline Animation::OpLeg
make_replay_leg(const Solids::OpStep &step, const PolyMesh &cur, int frames,
                Arena &arena, Animation::OpLeg::MorphDrawFn cb,
                Animation::OpLeg::PaletteHandoff handoff,
                Animation::OpLeg::BookendClasses bookend) {
  using Animation::OpLeg;
  switch (step.op) {
  case Solids::Op::KIS:
    return OpLeg(cur,
                 OpLeg::GatedSwapSpec{.op = OpLeg::SwapOp::KIS,
                                      .gate_frames = REPLAY_GATE_HALF_FRAMES},
                 arena, cb, handoff, bookend);
  case Solids::Op::DUAL:
    return OpLeg(cur,
                 OpLeg::GatedSwapSpec{.op = OpLeg::SwapOp::DUAL,
                                      .gate_frames = REPLAY_GATE_HALF_FRAMES},
                 arena, cb, handoff, bookend);
  default:
    return RecipeLegLengths::make_build_leg(step, cur, frames, arena, cb,
                                            handoff, bookend);
  }
}

/**
 * @brief Counts the distinct bank palettes worn by a shape's faces.
 * @param face_palette Bank index of each face.
 * @return Number of distinct in-range palettes.
 */
inline int distinct_palette_count(std::span<const uint8_t> face_palette) {
  bool seen[Animation::OpLeg::PALETTES] = {};
  for (const uint8_t palette : face_palette)
    if (palette < Animation::OpLeg::PALETTES)
      seen[palette] = true;
  int palettes = 0;
  for (bool s : seen)
    palettes += s;
  return palettes;
}

/**
 * @brief Expects any two faces of one topology class to wear one palette.
 * @param full_topo Full-precision class of each face.
 * @param sprite_pal Bank index of each face.
 */
inline void expect_palette_follows_class(const std::vector<int> &full_topo,
                                         std::span<const uint8_t> sprite_pal) {
  const size_t faces = sprite_pal.size();
  HS_EXPECT_EQ(full_topo.size(), faces);
  int asymmetric = 0;
  if (full_topo.size() == faces) {
    for (size_t f = 0; f < faces; ++f)
      for (size_t g = f + 1; g < faces; ++g)
        if (full_topo[f] == full_topo[g] && sprite_pal[f] != sprite_pal[g])
          ++asymmetric;
  }
  HS_EXPECT_EQ(asymmetric, 0);
}

/**
 * @brief Classifies the Hankin endpoint before snorm16 packing.
 * @param cur Leg's seed mesh.
 * @param theta Contact angle in radians.
 * @return Full-precision topology class of each face.
 */
inline std::vector<int> hankin_endpoint_classes(const PolyMesh &cur,
                                                float theta) {
  Arena pa(morph_target_buf, sizeof(morph_target_buf));
  Arena pb(morph_temp_buf, sizeof(morph_temp_buf));
  Arena pc(morph_aux_buf, sizeof(morph_aux_buf));
  CompiledHankin hk;
  MeshOps::compile_hankin(cur, hk, pa, pb);
  PolyMesh full;
  MeshOps::update_hankin(hk, full, pa,
                         std::max(theta, Animation::OpLeg::THETA_EPS));
  MeshOps::classify_faces_by_topology(full, pb, pc, pa);
  return {full.topology.begin(), full.topology.end()};
}

/**
 * @brief Replays recipe legs and gates continuity and classification.
 * @details DUAL/KIS are gated-swap approximations of production bridges/macros;
 *          arena budgets are checked only for chains without those steps.
 * @param name Diagnostic label.
 * @param recipe Recipe replayed.
 * @return The chain's arena high-waters.
 */
inline ChainPeaks replay_build_chain(const char *name,
                                     const Solids::Recipe &recipe) {
  ChainPeaks peaks;
  using Animation::OpLeg;
  constexpr size_t MAX_FACES = IslamicStarsDetail::MAX_BUILD_FACES;
  constexpr size_t MAX_STEPS = IslamicStarsDetail::MAX_BUILD_OPS;

  const int failed_before = hs_test::stats().failed;

  static const size_t RESIDENT_BYTES = [] {
    reset_globals();
    IslamicFx effect;
    effect.init();
    return persistent_arena.get_reset_floor();
  }();

  reset_globals();
  // Host capacities, so an over-budget chain reports its high-water instead
  // of OOM-trapping.
  const ScopedArenaSplit split(GLOBAL_ARENA_SIZE - 2 * REPLAY_SCRATCH_CAPACITY,
                               REPLAY_SCRATCH_CAPACITY,
                               REPLAY_SCRATCH_CAPACITY);
  persistent_arena.allocate(RESIDENT_BYTES);
  persistent_arena.set_reset_floor();
  hs::random().seed(2026u);

  MeshPaletteBank bank;
  bank.bake_all(persistent_arena);

  // Persistent seed mesh and its compiled, classified state.
  PolyMesh cur;
  MeshState seed_slot;
  hs::generate(persistent_arena, [&](Arena &target, Arena &a, Arena &b) {
    cur = Solids::finalize_solid(
        Solids::simple_registry[recipe.seed].generate(a, b), target);
    MeshOps::compile(cur, seed_slot, target, a);
  });
  classify_in_scratch(seed_slot, persistent_arena);

  std::array<int, OpLeg::PALETTES> slots;
  MeshPaletteBank::shuffle_indices(slots);

  Solids::OpStep steps[MAX_STEPS];
  const size_t count = Solids::expand_to_primitives(recipe, steps, MAX_STEPS);
  HS_EXPECT_GT(count, (size_t)0);
  if (count == 0)
    return peaks;
  bool supported = true;
  int leg_frames[MAX_STEPS] = {};
  bool gated[MAX_STEPS] = {};
  for (size_t k = 0; k < count; ++k) {
    if (!Solids::is_morphable_step(steps[k]))
      supported = false;
    gated[k] =
        steps[k].op == Solids::Op::KIS || steps[k].op == Solids::Op::DUAL;
    peaks.production_schedule &= !gated[k];
    leg_frames[k] = gated[k] ? 2 * REPLAY_GATE_HALF_FRAMES + 1
                             : RecipeLegLengths::leg_frames(steps[k].op);
  }
  peaks.legs = count;
  peaks.supported = supported;
  HS_EXPECT_TRUE(supported);
  if (!supported) {
    std::printf("    [chain] %s: unsupported lowered op\n", name);
    return peaks;
  }

  hs_test::StubEffect fx(288, 144);
  uint8_t prev_pal_buf[MAX_FACES];
  uint8_t carried_to[MAX_FACES] = {};
  std::vector<int> full_topo;
  const OpLeg::Landing *prev_landing = nullptr;
  PolyMesh next;
  // Each Hankin endpoint occupies scratch space until the leg boundary.
  const size_t endpoint_mark = scratch_arena_a.get_offset();

  for (size_t k = 0; k < count; ++k) {
    const size_t prev_faces = cur.face_counts.size();
    HS_EXPECT_LE(prev_faces, MAX_FACES);
    // The replay threads state leg to leg, so an over-cap leg cannot be
    // skipped: abandon the chain instead of writing past the handoff arrays.
    if (prev_faces > MAX_FACES)
      return peaks;
    if (k == 0) {
      MeshPaletteBank::assign_by_class(seed_slot.topology.data(), prev_faces,
                                       slots, prev_pal_buf);
    } else {
      for (size_t f = 0; f < prev_faces; ++f)
        prev_pal_buf[f] = carried_to[f];
    }

    // Hankin builds its endpoint after the sweep. Other steps land on the
    // clean endpoint mesh.
    const bool hankin_step = steps[k].op == Solids::Op::HANKIN;
    OpLeg::BookendClasses bookend;
    if (!hankin_step) {
      hs::generate(persistent_arena, [&](Arena &target, Arena &a, Arena &b) {
        const PolyMesh nx = replay_endpoint(steps[k], cur, a, b);
        next = Solids::finalize_solid(nx, target);
      });
      classify_in_scratch(next, persistent_arena);
      const size_t bookend_faces = next.face_counts.size();
      HS_EXPECT_LE(bookend_faces, MAX_FACES);
      bookend = {.topology = next.topology.data(), .faces = bookend_faces};
    }

    size_t drawn = 0;
    size_t leg_faces = 0;
    int off_palette_frames = 0;
    const OpLeg::Landing *lp = nullptr;
    Arena blend_arena(morph_temp_buf, sizeof(morph_temp_buf));
    // Every frame must draw every face's (from, to) ramp bit-exact at the
    // frame's blend weight.
    auto cb = [&](Canvas &, const MeshState &m, const OpLeg::Shading &sh) {
      HS_EXPECT_EQ(m.face_counts.size(), sh.faces);
      const bool side_start =
          drawn == 0 ||
          (gated[k] && drawn == static_cast<size_t>(REPLAY_GATE_HALF_FRAMES));
      if (side_start)
        leg_faces = sh.faces;
      else
        HS_EXPECT_EQ(sh.faces, leg_faces);
      const bool seed_side =
          gated[k] && drawn < static_cast<size_t>(REPLAY_GATE_HALF_FRAMES);
      const int frame = static_cast<int>(drawn) + 1;
      const float w = gated[k] ? OpLeg::trailing_blend(frame, leg_frames[k])
                               : OpLeg::classic_blend(frame, leg_frames[k]);
      blend_arena.reset();
      BakedPalette expected[OpLeg::PALETTES][OpLeg::PALETTES];
      bool baked[OpLeg::PALETTES][OpLeg::PALETTES] = {};
      bool frame_ok = true;
      HS_EXPECT_LE(sh.faces, MAX_FACES);
      for (size_t f = 0; f < std::min(sh.faces, MAX_FACES) && lp; ++f) {
        const uint8_t from = seed_side ? prev_pal_buf[f] : lp->from_palette[f];
        const uint8_t to = seed_side ? from : lp->landed_palette(f);
        if (from >= OpLeg::PALETTES || to >= OpLeg::PALETTES) {
          HS_EXPECT_LT(from, OpLeg::PALETTES);
          HS_EXPECT_LT(to, OpLeg::PALETTES);
          frame_ok = false;
          continue;
        }
        const BakedPalette *want = &bank.bank.entries[to].view();
        if (from != to) {
          if (!baked[from][to]) {
            expected[from][to] = bake_palette_blend(
                blend_arena, bank.bank.entries[from], bank.bank.entries[to], w);
            baked[from][to] = true;
          }
          want = &expected[from][to];
        }
        if (!sh.ramps[sh.face_ramp[f]].same_entries(*want))
          frame_ok = false;
      }
      if (!frame_ok)
        ++off_palette_frames;
      ++drawn;
    };

    OpLeg leg = [&] {
      ScratchScope handoff_guard(scratch_arena_a);
      auto *prev_centroid =
          scratch_arena_a.allocate_n<math::Vector>(prev_faces);
      MeshOps::face_centroids_into(cur, prev_centroid);
      const OpLeg::PaletteHandoff handoff{.bank = &bank.bank,
                                          .prev_face_palette = prev_pal_buf,
                                          .prev_faces = prev_faces,
                                          .prev_face_centroid = prev_centroid,
                                          .preserve_without_births = true};
      return make_replay_leg(steps[k], cur, leg_frames[k], persistent_arena, cb,
                             handoff, bookend);
    }();
    const OpLeg::Landing &landing = leg.landing();
    lp = &landing;

    hs_test::drive_leg(leg, fx, leg_frames[k]);
    HS_EXPECT_EQ(drawn, (size_t)leg_frames[k]);
    HS_EXPECT_EQ(landing.faces, leg_faces);
    HS_EXPECT_TRUE(landing.from_palette != nullptr);
    if (!landing.from_palette)
      return peaks;
    // Every frame drew every face's (from, to) ramp bit-exact.
    HS_EXPECT_EQ(off_palette_frames, 0);

    // The landed carry: a surviving face departs the next leg from the
    // palette this leg landed it on. A partition op keeps no emission-order
    // correspondence to its seed, so its from-palettes are the leg's own
    // geometric provenance.
    HS_EXPECT_LE(landing.faces, MAX_FACES);
    if (landing.faces > MAX_FACES)
      return peaks;
    if (k > 0 && !gated[k]) {
      // Report the first offending face across the replay's full face sweep.
      int first_broken_carry = -1;
      for (size_t f = 0; f < prev_faces; ++f)
        if ((int)landing.from_palette[f] != (int)carried_to[f] &&
            first_broken_carry < 0)
          first_broken_carry = (int)f;
      HS_EXPECT_EQ(first_broken_carry, -1);
    }
    expect_target_permutation(landing);
    if (k + 1 == count) {
      const size_t births_from = gated[k] ? 0 : prev_faces;
      peaks.final_classes =
          distinct_class_count(landing.topology, births_from, landing.faces);
    }
    peaks.blend_pairs = std::max(peaks.blend_pairs, landing.blend_pairs);
    for (size_t f = 0; f < landing.faces; ++f) {
      carried_to[f] = landing.landed_palette(f);
      if (steps[k].op == Solids::Op::RELAX)
        HS_EXPECT_EQ(carried_to[f], prev_pal_buf[f]);
    }

    // Landing lives in the leg's arena-backed Transients; outlives `leg`.
    prev_landing = &landing;

    if (hankin_step) {
      next = PolyMesh();
      scratch_arena_a.set_offset(endpoint_mark);
      OpLeg::arrival_mesh(landing, next, scratch_arena_a);
    }

    if (k + 1 == count && hankin_step)
      full_topo = hankin_endpoint_classes(cur, steps[k].param);

    // Only the next seed survives a reset. The final swap uses the last landing.
    if (k + 1 < count) {
      Persist<PolyMesh> pn(next, scratch_arena_b, persistent_arena);
      cur = PolyMesh();
      seed_slot = MeshState();
      prev_landing = nullptr;
      persistent_arena.reset();
      bank.bake_all(persistent_arena);
    }
    cur = std::move(next);
  }

  // Final sprite handoff matches the compiled face count.
  const size_t landed_faces = cur.face_counts.size();
  HS_EXPECT_EQ(landed_faces, prev_landing->faces);
  HS_EXPECT_LE(landed_faces, MAX_FACES);
  if (landed_faces > prev_landing->faces || landed_faces > MAX_FACES)
    return peaks;
  uint8_t sprite_pal[MAX_FACES];
  for (size_t f = 0; f < landed_faces; ++f)
    sprite_pal[f] = prev_landing->landed_palette(f);
  prev_landing = nullptr;
  MeshState final_slot;
  {
    ScratchScope a_guard(scratch_arena_a);
    {
      ScratchScope seed_guard(scratch_arena_b);
      PolyMesh built;
      MeshOps::clone(cur, built, scratch_arena_b);
      cur = PolyMesh();
      seed_slot = MeshState();
      persistent_arena.reset();
      bank.bake_all(persistent_arena);
      MeshOps::compile(built, final_slot, persistent_arena, scratch_arena_a);
    }
    ScratchScope b_guard(scratch_arena_b);
    classify_in_scratch(final_slot, persistent_arena);
  }
  HS_EXPECT_EQ(landed_faces, final_slot.topology.size());
  if (full_topo.empty())
    full_topo.assign(final_slot.topology.begin(), final_slot.topology.end());

  const std::span<const uint8_t> worn(sprite_pal, landed_faces);
  peaks.palettes = distinct_palette_count(worn);
  expect_palette_follows_class(full_topo, worn);

  peaks.persistent = persistent_arena.get_high_water_mark();
  peaks.scratch_a = scratch_arena_a.get_high_water_mark();
  peaks.scratch_b = scratch_arena_b.get_high_water_mark();
  peaks.faces = final_slot.face_counts.size();
  std::printf("  [chain] %s: %zu legs, %d/%d palettes, final leg %d "
              "classes, %d/%d blend pairs, persistent=%zu B / %zu B, "
              "scratch a=%zu B / %zu B, b=%zu B / %zu B\n",
              name, count, peaks.palettes, OpLeg::PALETTES, peaks.final_classes,
              peaks.blend_pairs, OpLeg::MAX_BLEND_PAIRS, peaks.persistent,
              (size_t)ISLAMIC_PERSISTENT_BUDGET, peaks.scratch_a,
              (size_t)ISLAMIC_SCRATCH_A_BUDGET, peaks.scratch_b,
              (size_t)ISLAMIC_SCRATCH_B_BUDGET);
  if (peaks.production_schedule) {
    HS_EXPECT_LE(peaks.persistent, ISLAMIC_PERSISTENT_BUDGET);
    HS_EXPECT_LE(peaks.scratch_a, ISLAMIC_SCRATCH_A_BUDGET);
    HS_EXPECT_LE(peaks.scratch_b, ISLAMIC_SCRATCH_B_BUDGET);
  } else {
    std::printf(
        "    [chain] gated-swap approximation; production bridge budget excluded\n");
  }

  if (hs_test::stats().failed != failed_before)
    std::printf("    [chain] %s FAILED\n", name);
  return peaks;
}

/** Partition chains replayed as gated swaps, without production bridges/macros. */
inline constexpr Solids::OpStep CHAIN_KIS[] = {{Solids::Op::KIS}};
/** Consecutive gated swaps. */
inline constexpr Solids::OpStep CHAIN_KIS_DUAL[] = {{Solids::Op::KIS},
                                                    {Solids::Op::DUAL}};
/** Ambo sweep followed by a dual swap. */
inline constexpr Solids::OpStep CHAIN_AMBO_DUAL[] = {{Solids::Op::AMBO},
                                                     {Solids::Op::DUAL}};
/** Hankin sweep followed by a dual swap. */
inline constexpr Solids::OpStep CHAIN_HK62_DUAL[] = {
    {Solids::Op::HANKIN, 62.0f * Solids::IslamicStarPatterns::D2R},
    {Solids::Op::DUAL}};
/** Sweep-only chain: every leg is a production leg with a landed carry. */
inline constexpr Solids::OpStep CHAIN_AMBO_TRUNCATE[] = {
    {Solids::Op::AMBO}, {Solids::Op::TRUNCATE, 0.33f}};
/** Single-swap replay from a dodecahedron. */
inline constexpr Solids::Recipe DODECAHEDRON_KIS_RECIPE =
    Solids::make_recipe(Solids::BaseMesh::DODECAHEDRON, CHAIN_KIS);
/** Two-swap replay from a cube. */
inline constexpr Solids::Recipe CUBE_KIS_DUAL_RECIPE =
    Solids::make_recipe(Solids::BaseMesh::CUBE, CHAIN_KIS_DUAL);
/** Ambo-to-dual handoff from an icosahedron. */
inline constexpr Solids::Recipe ICOSAHEDRON_AMBO_DUAL_RECIPE =
    Solids::make_recipe(Solids::BaseMesh::ICOSAHEDRON, CHAIN_AMBO_DUAL);
/** Hankin-to-dual handoff from a dodecahedron. */
inline constexpr Solids::Recipe DODECAHEDRON_HK62_DUAL_RECIPE =
    Solids::make_recipe(Solids::BaseMesh::DODECAHEDRON, CHAIN_HK62_DUAL);
/** Sweep-only replay from an icosahedron. */
inline constexpr Solids::Recipe ICOSAHEDRON_AMBO_TRUNCATE_RECIPE =
    Solids::make_recipe(Solids::BaseMesh::ICOSAHEDRON, CHAIN_AMBO_TRUNCATE);

/** @brief Identity measurements for one generated relax source. */
struct RelaxSourceIdentity {
  uint32_t hash; /**< Hash of the quantized source vertices. */
  /** Smallest coordinate distance to a quantization boundary. */
  float quantization_margin;
};

/** @brief Measures the pre-relax source of a dodecahedron bevel recipe.
 * @param depth Bevel depth.
 * @return Source hash and distance to the nearest rounding boundary. */
inline RelaxSourceIdentity dodecahedron_bevel_source_identity(float depth) {
  Arena a(morph_target_buf, sizeof(morph_target_buf));
  Arena b(morph_temp_buf, sizeof(morph_temp_buf));
  PolyMesh source =
      Solids::SolidBuilder(Solids::Platonic::dodecahedron(a, b), a, b)
          .bevel(depth)
          .build();
  return {MeshOps::relax_source_hash(source),
          MeshOps::relax_source_quantization_margin(source)};
}

/** @brief Source identity separates the bakes whose topology hashes collide. */
inline void test_relax_source_hash_separates_bevel_inputs() {
  const RelaxSourceIdentity truncated =
      dodecahedron_bevel_source_identity(Solids::T_TRUNC_ICOS);
  const RelaxSourceIdentity bevel20 = dodecahedron_bevel_source_identity(0.2f);

  HS_EXPECT_EQ(
      truncated.hash,
      Solids::RelaxBakes::truncated_icosidodecahedron_converged.source_hash);
  HS_EXPECT_EQ(bevel20.hash,
               Solids::RelaxBakes::dodecahedron_bevel20_converged.source_hash);
  HS_EXPECT_TRUE(truncated.hash != bevel20.hash);
  HS_EXPECT_GE(truncated.quantization_margin, MeshOps::RELAX_SOURCE_MIN_MARGIN);
  HS_EXPECT_GE(bevel20.quantization_margin, MeshOps::RELAX_SOURCE_MIN_MARGIN);
}

/**
 * @brief Checks recipe continuity and classification, using the production
 * schedule for the ambo-truncate chain.
 */
inline void test_recipe_chain_build_replay() {
  replay_build_chain("dodecahedron_kis", DODECAHEDRON_KIS_RECIPE);
  replay_build_chain("cube_kis_dual", CUBE_KIS_DUAL_RECIPE);
  replay_build_chain("icosahedron_ambo_dual", ICOSAHEDRON_AMBO_DUAL_RECIPE);
  replay_build_chain("dodecahedron_hk62_dual", DODECAHEDRON_HK62_DUAL_RECIPE);
  const ChainPeaks sweep = replay_build_chain("icosahedron_ambo_truncate",
                                              ICOSAHEDRON_AMBO_TRUNCATE_RECIPE);
  HS_EXPECT_TRUE(sweep.supported);
  HS_EXPECT_TRUE(sweep.production_schedule);
  HS_EXPECT_EQ(sweep.legs, (size_t)2);
}

} // namespace hs_test::conway_morph_tests
