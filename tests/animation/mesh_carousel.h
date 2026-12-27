/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file
 * @brief Mesh carousel scheduling and segue contracts. */

#include "core/animation/animation.h"
#include "tests/test_fixture.h"
#include "tests/test_harness.h"
#include "tests/animation/canvas_fixture.h"
#include "tests/mesh_test_util.h"
#include <algorithm>
#include <array>
#include <vector>
#include <type_traits>

namespace hs_test::animation_tests {

/** @brief Face-phase policy with an invalid integer result. */
struct IntegerFacePhase : Segue::TerminatorSweep {
  /** @brief Declares an integer face phase.
   * @return Integer phase. */
  int face_phase(float, float, float) const;
};
/** @brief Face-offset policy with an invalid integer result. */
struct IntegerFaceOffset : Segue::TerminatorSweep {
  /** @brief Declares an integer face offset.
   * @return Integer offset. */
  int face_offset(const math::Vector &, int, int) const;
};
static_assert(!Segue::HasFacePhase<IntegerFacePhase>);
static_assert(!Segue::PerFace<IntegerFacePhase>);
static_assert(!Segue::HasFaceOffset<IntegerFaceOffset>);
static_assert(!Segue::PerFace<IntegerFaceOffset>);

// ============================================================================
// MeshCarousel segues
// ============================================================================

/**
 * @brief Verifies Segue::Crossfade schedules one fading sprite through the
 * carousel seam and returns a next-transition delay that overlaps consecutive
 * sprites by exactly the fade window.
 */
inline void test_crossfade_segue_schedules_overlapping_sprite() {
  Timeline tl;
  std::vector<float> ops;
  const int DUR = 10, WINDOW = 3;
  MeshCarousel<Segue::Crossfade> carousel;
  int next_delay = carousel.schedule_segue(
      tl, carousel.front_index(), [&](Canvas &, float o) { ops.push_back(o); },
      DUR, WINDOW);
  HS_EXPECT_EQ(next_delay, DUR - WINDOW);
  HS_EXPECT_EQ(tl.event_count(), 1);

  for (int i = 0; i < DUR; ++i)
    tl.step(fake_canvas()); // observed at t = 1..10

  HS_EXPECT_SIZE_OR_RETURN(ops, DUR);
  // Fade-in ramp, full-opacity plateau, transparent on the final frame.
  HS_EXPECT_LT(ops[WINDOW - 2], 1.0f);
  HS_EXPECT_NEAR(ops[WINDOW - 1], 1.0f, 1e-3f);
  HS_EXPECT_NEAR(ops[DUR - WINDOW - 1], 1.0f, 1e-3f);
  HS_EXPECT_LT(ops[DUR - WINDOW], 1.0f);
  HS_EXPECT_NEAR(ops[DUR - 1], 0.0f, 1e-3f);
  HS_EXPECT_EQ(tl.event_count(), 0);
}

/**
 * @brief Verifies Segue::Crossfade clamps the fade window to half the duration.
 */
inline void test_crossfade_segue_clamps_fade_to_half_duration() {
  Timeline tl;
  const int DUR = 10, WINDOW = 9; // > dur/2, clamps to 5
  MeshCarousel<Segue::Crossfade> carousel;
  int next_delay = carousel.schedule_segue(
      tl, carousel.front_index(), [](Canvas &, float) {}, DUR, WINDOW);
  HS_EXPECT_EQ(next_delay, DUR - DUR / 2);
}

/**
 * @brief Verifies Segue::Crossfade's overlap parameter: zero overlap returns
 * the full duration, an oversized overlap clamps to the fade window, and an
 * in-range overlap is honored exactly.
 */
inline void test_crossfade_segue_overlap_is_configurable() {
  Timeline tl;
  const int DUR = 10, WINDOW = 3;
  MeshCarousel<Segue::Crossfade> carousel;
  auto noop = [](Canvas &, float) {};
  carousel.segue().overlap = 0;
  HS_EXPECT_EQ(
      carousel.schedule_segue(tl, carousel.front_index(), noop, DUR, WINDOW),
      DUR);
  carousel.segue().overlap = 100;
  HS_EXPECT_EQ(
      carousel.schedule_segue(tl, carousel.front_index(), noop, DUR, WINDOW),
      DUR - WINDOW);
  carousel.segue().overlap = 2;
  HS_EXPECT_EQ(
      carousel.schedule_segue(tl, carousel.front_index(), noop, DUR, WINDOW),
      DUR - 2);
}

/**
 * @brief Verifies the default (Base) scheduling is sequential: the returned
 * delay equals the full duration.
 */
inline void test_sequential_segue_never_overlaps_sprites() {
  Timeline tl;
  std::vector<float> ops;
  const int DUR = 10, WINDOW = 3;
  MeshCarousel<Segue::SpinFlip> carousel;
  int next_delay = carousel.schedule_segue(
      tl, carousel.front_index(), [&](Canvas &, float p) { ops.push_back(p); },
      DUR, WINDOW);
  HS_EXPECT_EQ(next_delay, DUR);
  HS_EXPECT_EQ(tl.event_count(), 1);

  for (int i = 0; i < DUR; ++i)
    tl.step(fake_canvas()); // observed at t = 1..10

  HS_EXPECT_SIZE_OR_RETURN(ops, DUR);
  // Phase ramps up, plateaus at 1, and returns to 0 on the final frame.
  HS_EXPECT_LT(ops[WINDOW - 2], 1.0f);
  HS_EXPECT_NEAR(ops[WINDOW - 1], 1.0f, 1e-3f);
  HS_EXPECT_NEAR(ops[DUR - WINDOW - 1], 1.0f, 1e-3f);
  HS_EXPECT_LT(ops[DUR - WINDOW], 1.0f);
  HS_EXPECT_NEAR(ops[DUR - 1], 0.0f, 1e-3f);
}

/**
 * @brief Verifies Segue::Dissolve's complementary masks partition the key
 *        domain: every key is owned by exactly one of the two meshes, and the
 *        incoming share tracks the phase.
 */
inline void test_dissolve_segue_masks_partition_keys() {
  constexpr int KA = 64, KB = 32;
  Segue::Dissolve dissolve;
  constexpr float PHASES[] = {0.0f, 0.25f, 0.5f, 0.75f, 1.0f};
  for (int pi = 0; pi < 5; ++pi) {
    HS_CONTEXT("phase", pi);
    const float phase = PHASES[pi];
    auto masks = dissolve.mask_pair(phase, 7u);
    int owned_in = 0;
    for (int kb = 0; kb < KB; ++kb)
      for (int ka = 0; ka < KA; ++ka) {
        HS_CONTEXT("key", ka, kb);
        bool a = masks.incoming.owns(ka, kb), b = masks.outgoing.owns(ka, kb);
        HS_EXPECT_NE(a, b);
        owned_in += a ? 1 : 0;
      }
    if (phase == 0.0f)
      HS_EXPECT_EQ(owned_in, 0);
    else if (phase == 1.0f)
      HS_EXPECT_EQ(owned_in, KA * KB);
    else
      HS_EXPECT_NEAR(static_cast<float>(owned_in) / (KA * KB), phase, 0.05f);
  }
}

/**
 * @brief Verifies Segue::Dissolve re-rolls its pattern every frame and
 *        re-seeds per transition, so successive frames dither rather than
 *        freezing one stochastic partition on screen.
 */
inline void test_dissolve_segue_reseeds_per_frame_and_transition() {
  Segue::Dissolve dissolve;
  auto f0 = dissolve.mask_pair(0.5f, 0u);
  auto f1 = dissolve.mask_pair(0.5f, 1u);
  HS_EXPECT_NE(f0.incoming.salt, f1.incoming.salt);
  HS_EXPECT_EQ(f0.incoming.threshold, f1.incoming.threshold);
  // Both halves of a pair share the salt and threshold that make them partition.
  HS_EXPECT_EQ(f0.incoming.salt, f0.outgoing.salt);
  HS_EXPECT_EQ(f0.incoming.threshold, f0.outgoing.threshold);
  HS_EXPECT_TRUE(f0.incoming.invert != f0.outgoing.invert);

  uint32_t before = dissolve.mask_pair(0.5f, 0u).incoming.salt;
  dissolve.retarget(math::Vector(0, 1, 0));
  HS_EXPECT_NE(dissolve.mask_pair(0.5f, 0u).incoming.salt, before);
}

/**
 * @brief Verifies Segue::Dissolve schedules the two meshes co-resident for the
 *        whole fade window: its negative overlap selects the full window, so
 *        every frame of the transition has both halves of the mask pair
 *        drawing.
 */
inline void test_dissolve_segue_overlaps_the_full_fade_window() {
  Timeline tl;
  const int DUR = 10, WINDOW = 3; // fade = min(window, dur/2) = window
  MeshCarousel<Segue::Dissolve> carousel;
  bool drew_out = false, drew_in = false;
  int co_resident = 0;
  int outgoing_frames = 0;
  int next_delay = carousel.schedule_segue(
      tl, carousel.front_index(), [&](Canvas &, float) { drew_out = true; },
      DUR, WINDOW);
  HS_EXPECT_EQ(next_delay, DUR - WINDOW);

  for (int i = 0; i < next_delay; ++i) {
    drew_out = drew_in = false;
    tl.step(fake_canvas());
    outgoing_frames += drew_out;
  }
  HS_EXPECT_EQ(outgoing_frames, next_delay);

  carousel.schedule_segue(
      tl, carousel.front_index(), [&](Canvas &, float) { drew_in = true; }, DUR,
      WINDOW);
  for (int i = 0; i < DUR; ++i) {
    drew_out = drew_in = false;
    tl.step(fake_canvas());
    co_resident += drew_out && drew_in;
  }
  HS_EXPECT_EQ(co_resident, WINDOW);
}

/**
 * @brief Breakdown folds topology classes into palette slots, guards invalid
 * ranks and saturates face phases.
 */
inline void test_breakdown_guards_degenerate_class_inputs() {
  const hs_test::ScopedRng saved_rng;
  Segue::Breakdown bd; // default: one class, no reorder() yet
  const math::Vector ANY(0.0f, 1.0f, 0.0f);
  HS_EXPECT_EQ(bd.num_classes, 1);
  HS_EXPECT_NEAR(bd.face_offset(ANY, 0, 0), 0.0f, 1e-6f);
  HS_EXPECT_NEAR(bd.face_offset(ANY, 0, 5), 0.0f, 1e-6f);
  HS_EXPECT_NEAR(bd.face_phase(0.0f, 0.0f), 0.0f, 1e-6f);
  HS_EXPECT_EQ(bd.face_phase(1.0f, 0.0f), 1.0f);

  hs::random().seed(11u);
  const std::vector<uint8_t> face_classes{0, 1, 2};
  bd.reorder(face_classes);
  HS_EXPECT_EQ(bd.num_classes, 3);
  const float class0 = bd.face_offset(ANY, 0, 0);
  HS_EXPECT_NEAR(bd.face_offset(ANY, 0, -1), class0, 1e-6f);
  HS_EXPECT_NEAR(bd.face_offset(ANY, 0, bd.num_classes), class0, 1e-6f);
  for (int c = 0; c < bd.num_classes; ++c) {
    const float o = bd.face_offset(ANY, 0, c);
    HS_EXPECT_NEAR(bd.face_phase(0.0f, o), 0.0f, 1e-6f);
    HS_EXPECT_EQ(bd.face_phase(1.0f, o), 1.0f);
  }

  bd.reorder(std::vector<uint8_t>{0, MeshPaletteBank::N + 1});
  HS_EXPECT_EQ(bd.num_classes, 2);
  HS_EXPECT_EQ(bd.rank[0] + bd.rank[1], 1);
}

/**
 * @brief Verifies the Base shading hooks are identities: full opacity and
 * coverage, unmodified edge distance and color, never culled.
 */
inline void test_segue_base_hooks_are_identity() {
  Segue::Base base;
  HS_EXPECT_NEAR(base.opacity(0.3f), 1.0f, 1e-6f);
  float t = 0.42f;
  HS_EXPECT_NEAR(base.fill(t, 0.3f), 1.0f, 1e-6f);
  HS_EXPECT_NEAR(t, 0.42f, 1e-6f);
  Color4 c(Pixel(1000, 2000, 3000), 0.5f);
  Color4 g = base.grade(c, 0.3f);
  HS_EXPECT_EQ(g.color.r, c.color.r);
  HS_EXPECT_EQ(g.color.g, c.color.g);
  HS_EXPECT_EQ(g.color.b, c.color.b);
  HS_EXPECT_NEAR(g.alpha, c.alpha, 1e-6f);
  HS_EXPECT_TRUE(base.visible(0.5f));
  HS_EXPECT_TRUE(base.visible(0.0f));
}

/**
 * @brief Peak shading weight a policy can put on screen at one global phase.
 * @tparam S Segue policy type.
 * @param seg Policy to sample.
 * @param phase Global transition phase.
 * @return Largest sampled shading weight.
 * @details Per-face policies resolve opacity from their own face-local phase,
 * so they are sampled across the offset range; fragment policies are sampled
 * across the edge-distance range through fill.
 */
template <typename S>
inline float segue_peak_weight(const S &seg, float phase) {
  float peak = 0.0f;
  for (int i = 0; i <= 20; ++i) {
    if constexpr (Segue::PerFace<S>) {
      const float offset = static_cast<float>(i) / 20.0f;
      const float local = seg.face_phase(phase, offset, seg.face_fade_frac(i));
      peak = std::max(peak, seg.opacity(local));
    } else {
      float t = static_cast<float>(i) / 20.0f;
      peak = std::max(peak, seg.fill(t, phase) * seg.opacity(phase));
    }
  }
  return peak;
}

/**
 * @brief Verifies every segue policy's visible() gate agrees with what that
 * policy actually shades, in both directions.
 * @details visible() is a whole-draw cull: it must pass every phase the
 * policy shades and cull phases where it shades nothing.
 */
inline void test_segue_visible_gate_culls_only_dark_phases() {
  auto check = [](const auto &seg) {
    for (int i = 0; i <= 1000; ++i) {
      const float phase = static_cast<float>(i) / 1000.0f;
      if (seg.visible(phase))
        HS_EXPECT_GT(segue_peak_weight(seg, phase), 0.0f);
      else
        HS_EXPECT_LE(segue_peak_weight(seg, phase), 0.005f);
    }
  };
  Segue::AllPolicies::for_each(check);

  // The gate still culls for the policies that do fade to black.
  HS_EXPECT_FALSE(Segue::Crossfade().visible(0.0f));
  HS_EXPECT_TRUE(Segue::Crossfade().visible(0.5f));
  HS_EXPECT_FALSE(Segue::TerminatorSweep().visible(0.0f));
  HS_EXPECT_FALSE(Segue::Shockwave().visible(0.0f));
  HS_EXPECT_TRUE(Segue::Shockwave().visible(0.5f));
  // Breakdown holds its whole BLACK_DWELL slice at face phase 0.
  HS_EXPECT_FALSE(Segue::Breakdown().visible(Segue::Breakdown::BLACK_DWELL));
  HS_EXPECT_TRUE(Segue::Breakdown().visible(0.5f));
  // ...and never culls the policies that keep shading at phase 0.
  HS_EXPECT_TRUE(Segue::GoldConvergence().visible(0.0f));
  HS_EXPECT_TRUE(Segue::SpinFlip().visible(0.0f));
  HS_EXPECT_TRUE(Segue::IrisBloom().visible(0.0f));
  HS_EXPECT_TRUE(Segue::Lace().visible(0.0f));
  HS_EXPECT_TRUE(Segue::Dissolve().visible(0.0f));
}

/**
 * @brief Verifies IrisBloom's fill contracts faces toward their centers: at
 * full phase everything survives, at mid phase only fragments deeper than the
 * inset do, and the surviving core renormalizes to the full gradient.
 */
inline void test_iris_bloom_fill_contracts_to_face_centers() {
  Segue::IrisBloom iris;
  // Full phase: everything covered, t unchanged.
  float t = 0.3f;
  HS_EXPECT_NEAR(iris.fill(t, 1.0f), 1.0f, 1e-3f);
  HS_EXPECT_NEAR(t, 0.3f, 1e-3f);
  // Mid phase: shallow fragments culled...
  t = 0.3f;
  HS_EXPECT_NEAR(iris.fill(t, 0.5f), 0.0f, 1e-6f);
  // ...deep fragments survive with t renormalized over the shrunken core.
  t = 0.9f;
  HS_EXPECT_NEAR(iris.fill(t, 0.5f), 1.0f, 1e-3f);
  HS_EXPECT_NEAR(t, 0.8f, 1e-3f);
}

/**
 * @brief Verifies Lace's fill is the inverse mask: only fragments within the
 * phase-driven band of an edge survive, renormalized across the band.
 */
inline void test_lace_fill_keeps_edge_band() {
  Segue::Lace lace;
  // Full phase: everything covered.
  float t = 0.9f;
  HS_EXPECT_NEAR(lace.fill(t, 1.0f), 1.0f, 1e-3f);
  // Narrow band: deep fragments culled, near-edge fragments survive.
  t = 0.5f;
  HS_EXPECT_NEAR(lace.fill(t, 0.3f), 0.0f, 1e-6f);
  t = 0.15f;
  HS_EXPECT_NEAR(lace.fill(t, 0.3f), 1.0f, 1e-3f);
  HS_EXPECT_NEAR(t, 0.5f, 1e-3f);
}

/**
 * @brief Verifies the shared sweep front: full everywhere at phase 1, dark
 * everywhere at phase 0, monotone in phase, and higher offsets extinguish
 * earlier.
 */
inline void test_sweep_phase_front_ordering() {
  const float BAND = 0.25f;
  for (float o : {0.0f, 0.5f, 1.0f}) {
    HS_EXPECT_NEAR(Segue::sweep_phase(1.0f, o, BAND), 1.0f, 1e-3f);
    HS_EXPECT_NEAR(Segue::sweep_phase(0.0f, o, BAND), 0.0f, 1e-3f);
  }
  // Monotone in phase at fixed offset inside the front's ramp.
  HS_EXPECT_GT(Segue::sweep_phase(0.3f, 0.5f, BAND),
               Segue::sweep_phase(0.2f, 0.5f, BAND));
  // At a fixed phase, a higher offset is further extinguished.
  HS_EXPECT_GT(Segue::sweep_phase(0.5f, 0.2f, BAND),
               Segue::sweep_phase(0.5f, 0.8f, BAND));
}

/** @brief Counts the per-face hooks used to prepare a segue. */
struct CountedEndpointSegue : Segue::TerminatorSweep {
  mutable size_t offset_calls = 0; ///< Face ordering evaluations.
  mutable size_t fade_calls = 0;   ///< Fade length evaluations.
  mutable size_t phase_calls = 0;  ///< Face phase evaluations.
  /** @brief Counts and evaluates the face ordering.
   * @param center Face center.
   * @param face Face index.
   * @param cls Palette class.
   * @return Face ordering offset. */
  float face_offset(const math::Vector &center, int face, int cls) const {
    ++offset_calls;
    return Segue::TerminatorSweep::face_offset(center, face, cls);
  }
  /** @brief Counts and evaluates the fade length.
   * @param face Face index.
   * @return Face fade fraction. */
  float face_fade_frac(int face) const {
    ++fade_calls;
    return Segue::TerminatorSweep::face_fade_frac(face);
  }
  /** @brief Counts and evaluates the face phase.
   * @param phase Global transition phase.
   * @param offset Face ordering offset.
   * @param fade Face fade fraction.
   * @return Local face phase. */
  float face_phase(float phase, float offset, float fade) const {
    ++phase_calls;
    return Segue::TerminatorSweep::face_phase(phase, offset, fade);
  }
};

/** @brief Endpoint policy that retains per-face evaluation. */
struct PerFaceEndpointSegue : CountedEndpointSegue {
  static constexpr bool UNIFORM_FACE_ENDPOINTS =
      false; ///< No endpoint shortcut.
};

/** @brief Invalid endpoint trait type. */
struct DriftedEndpointSegue : CountedEndpointSegue {
  static constexpr int UNIFORM_FACE_ENDPOINTS = 1; ///< Mistyped trait.
};

/** @brief Compiles an octahedron into @p mesh with every face in class 0.
 * @param mesh Output mesh, backed by persistent_arena. */
inline void build_classified_octahedron(MeshState &mesh) {
  compile_solid<Solids::Octahedron>(mesh, persistent_arena, scratch_arena_a);
  mesh.topology.bind(persistent_arena, mesh.num_faces());
  for (size_t face = 0; face < mesh.num_faces(); ++face)
    mesh.topology.push_back(0);
}

/** @brief Uniform endpoint phases omit geometry and preserve the interior ramp. */
inline void test_meshcarousel_uniform_face_endpoints() {
  static_assert(Segue::DeclaresUniformFaceEndpoints<CountedEndpointSegue>);
  static_assert(Segue::UniformFaceEndpoints<CountedEndpointSegue>);
  static_assert(!Segue::DeclaresUniformFaceEndpoints<Segue::Base>);
  static_assert(!Segue::UniformFaceEndpoints<DriftedEndpointSegue>);
  static_assert(
      !Segue::PolicyList<DriftedEndpointSegue>::UNIFORM_FACE_ENDPOINTS_TYPED);
  static_assert(Segue::AllPolicies::UNIFORM_FACE_ENDPOINTS_TYPED);
  hs_test::reset_globals();
  MeshState mesh;
  build_classified_octahedron(mesh);
  ArenaVector<float> phases;
  phases.bind(persistent_arena, mesh.num_faces());
  MeshCarousel<CountedEndpointSegue> carousel;
  for (float phase : {0.0f, 1.0f}) {
    carousel.fill_face_phases(mesh, mesh, phase, phases);
    HS_EXPECT_EQ(phases.size(), mesh.num_faces());
    for (float value : phases)
      HS_EXPECT_EQ(value, phase);
  }
  const auto &policy = carousel.segue();
  HS_EXPECT_EQ(policy.offset_calls, 0u);
  HS_EXPECT_EQ(policy.fade_calls, 0u);
  HS_EXPECT_EQ(policy.phase_calls, 0u);
  carousel.fill_face_phases(mesh, mesh, 0.5f, phases);
  HS_EXPECT_EQ(policy.offset_calls, mesh.num_faces());
  HS_EXPECT_EQ(policy.fade_calls, mesh.num_faces());
  HS_EXPECT_EQ(policy.phase_calls, mesh.num_faces());
  MeshCarousel<PerFaceEndpointSegue> per_face;
  per_face.fill_face_phases(mesh, mesh, 1.0f, phases);
  HS_EXPECT_EQ(per_face.segue().offset_calls, mesh.num_faces());
  const Segue::TerminatorSweep endpoint;
  for (float fade : {0.01f, 0.2f, 0.33f, 0.9f}) {
    HS_EXPECT_EQ(endpoint.face_phase(1.0f, 1.0f, fade), 1.0f);
    HS_EXPECT_EQ(endpoint.face_phase(0.0f, 0.0f, fade), 0.0f);
  }
}

/** @brief Pins sweep coordinate selection and transformed topology slots. */
inline void test_meshcarousel_face_phases_use_sweep_frame_and_slots() {
  hs_test::reset_globals();
  MeshState base, transformed;
  compile_solid<Solids::Octahedron>(base, persistent_arena, scratch_arena_a);
  compile_solid<Solids::Octahedron>(transformed, persistent_arena,
                                    scratch_arena_a);
  for (auto &vertex : transformed.vertices) {
    vertex.y = -vertex.y;
    vertex.z = -vertex.z;
  }
  base.topology.bind(persistent_arena, base.num_faces());
  transformed.topology.bind(persistent_arena, transformed.num_faces());
  base.topology.clear();
  transformed.topology.clear();
  for (size_t face = 0; face < base.num_faces(); ++face) {
    base.topology.push_back(0);
    transformed.topology.push_back(
        static_cast<uint16_t>(MeshPaletteBank::N + 1));
  }
  ArenaVector<float> phases;
  phases.bind(persistent_arena, base.num_faces());
  auto check = [&]<typename Policy>(const MeshState &expected,
                                    const MeshState &other) {
    MeshCarousel<Policy> carousel;
    if constexpr (requires { carousel.segue().retarget(math::Y_AXIS); })
      carousel.segue().retarget(math::Y_AXIS);
    else {
      carousel.segue().num_classes = 2;
      for (int i = 0; i < Segue::Breakdown::MAX_CLASSES; ++i)
        carousel.segue().rank[i] = static_cast<uint8_t>(i);
    }
    carousel.fill_face_phases(base, transformed, 0.5f, phases);
    HS_EXPECT_EQ(phases.size(), expected.num_faces());
    bool distinguishes_frame = false;
    for (size_t face = 0; face < expected.num_faces(); ++face) {
      auto center = [&](const MeshState &mesh) {
        return math::normalized_or(
            MeshOps::face_vertex_sum(mesh.vertices.data(),
                                     mesh.get_faces_data(),
                                     mesh.get_face_offsets_data()[face],
                                     mesh.get_face_counts_data()[face]),
            math::UP);
      };
      const int cls = MeshPaletteBank::slot_of(transformed.topology[face]);
      const auto &policy = carousel.segue();
      const float want = policy.face_phase(
          0.5f, policy.face_offset(center(expected), face, cls),
          policy.face_fade_frac(face));
      const float other_value =
          policy.face_phase(0.5f, policy.face_offset(center(other), face, cls),
                            policy.face_fade_frac(face));
      HS_EXPECT_NEAR(phases[face], want, 1e-6f);
      distinguishes_frame |= fabsf(want - other_value) > 0.1f;
    }
    if constexpr (!std::is_same_v<Policy, Segue::Breakdown>)
      HS_EXPECT_TRUE(distinguishes_frame);
    else {
      const auto &policy = carousel.segue();
      HS_EXPECT_NEAR(phases[0],
                     policy.face_phase(0.5f, policy.face_offset(
                                                 math::UP, 0,
                                                 MeshPaletteBank::slot_of(
                                                     transformed.topology[0]))),
                     1e-6f);
      HS_EXPECT_TRUE(phases[0] != policy.face_phase(0.5f, policy.face_offset(
                                                              math::UP, 0, 0)));
    }
  };
  check.template operator()<Segue::TerminatorSweep>(base, transformed);
  check.template operator()<Segue::Shockwave>(transformed, base);
  check.template operator()<Segue::Breakdown>(transformed, base);
}

/** @brief TerminatorSweep whose successor starts at its fade-out, so two
 * per-face sweeps coexist. */
struct OverlappingSweep : Segue::TerminatorSweep {
  static constexpr bool OVERLAPS = true; ///< Consecutive sprites coexist.
  /**
   * @brief Schedules the sweep and records its fade window.
   * @param timeline Timeline receiving the sprite.
   * @param draw_fn Draws the mesh at the envelope phase.
   * @param duration Total frames the mesh is on screen.
   * @param window Requested fade length in frames.
   * @param paused Optional event-level pause gate.
   * @return duration minus the clamped fade window.
   */
  int schedule(Timeline &timeline, SpriteFn draw_fn, int duration, int window,
               const bool *paused = nullptr) {
    const int fade = hs::clamp(window, 0, std::max(duration / 2, 0));
    Segue::TerminatorSweep::schedule(timeline, std::move(draw_fn), duration,
                                     window, paused);
    return duration - fade;
  }
};

/** @brief SpinFlip whose successor starts at its fade-out. */
struct OverlappingSpin : Segue::SpinFlip {
  static constexpr bool OVERLAPS = true; ///< Consecutive sprites coexist.
  /**
   * @brief Schedules the spin overlapping its successor by the fade window.
   * @param timeline Timeline receiving the sprite.
   * @param draw_fn Draws the mesh at the envelope phase.
   * @param duration Total frames the mesh is on screen.
   * @param window Requested fade length in frames.
   * @param paused Optional event-level pause gate.
   * @return duration minus the clamped fade window.
   */
  int schedule(Timeline &timeline, SpriteFn draw_fn, int duration, int window,
               const bool *paused = nullptr) {
    return Segue::schedule_overlapped(timeline, std::move(draw_fn), duration,
                                      window, -1, paused);
  }
};

static_assert(Segue::check_policy<OverlappingSweep>());
static_assert(Segue::check_policy<OverlappingSpin>());
static_assert(Segue::PER_TRANSITION_STATE<OverlappingSweep>);
static_assert(Segue::PER_TRANSITION_STATE<OverlappingSpin>);
static_assert(!Segue::PER_TRANSITION_STATE<Segue::TerminatorSweep>);

/** @brief One sprite frame: its envelope phase and per-face phases. */
struct FacePhaseFrame {
  float phase = 0.0f;       ///< Sprite envelope phase.
  std::vector<float> faces; ///< Per-face segue phases.
};

/**
 * @brief Verifies two overlapping per-face segues each follow their own
 * schedule and anchor, frame for frame equal to each run alone, and hold the
 * phase-1 identity plateau.
 */
inline void test_meshcarousel_overlapping_per_face_segues_keep_own_state() {
  hs_test::reset_globals();
  MeshState mesh;
  build_classified_octahedron(mesh);
  ArenaVector<float> phases;
  phases.bind(persistent_arena, mesh.num_faces());

  OverlappingSweep cfg_a, cfg_b;
  cfg_a.retarget(math::Vector(1.0f, 0.3f, 0.2f));
  cfg_a.fade_seed = 0x1234u;
  cfg_a.fade_frames_min = 2.0f;
  cfg_a.fade_frames_max = 10.0f;
  cfg_b.retarget(math::Vector(-0.2f, 0.1f, 1.0f));
  cfg_b.fade_seed = 0xbeefu;
  cfg_b.fade_frames_min = 1.0f;
  cfg_b.fade_frames_max = 5.0f;
  const int DUR_A = 40, WIN_A = 16, DUR_B = 30, WIN_B = 8;

  using Carousel = MeshCarousel<OverlappingSweep>;
  struct Recorder {
    const Carousel *carousel;
    int slot;
    const MeshState *mesh;
    ArenaVector<float> *phases;
    std::vector<FacePhaseFrame> *frames;
  };
  auto record = [](const Recorder *r) {
    return [r](Canvas &, float phase) {
      r->carousel->fill_face_phases(r->slot, *r->mesh, *r->mesh, phase,
                                    *r->phases);
      r->frames->push_back(
          {phase, std::vector<float>(r->phases->begin(), r->phases->end())});
    };
  };
  auto run_alone = [&](const OverlappingSweep &cfg, int duration, int window) {
    std::vector<FacePhaseFrame> frames;
    Timeline tl;
    Carousel carousel;
    const Recorder recorder{&carousel, 0, &mesh, &phases, &frames};
    carousel.segue() = cfg;
    carousel.schedule_segue(tl, 0, record(&recorder), duration, window);
    for (int i = 0; i < duration; ++i)
      tl.step(fake_canvas());
    return frames;
  };
  const std::vector<FacePhaseFrame> alone_a = run_alone(cfg_a, DUR_A, WIN_A);
  const std::vector<FacePhaseFrame> alone_b = run_alone(cfg_b, DUR_B, WIN_B);

  std::vector<FacePhaseFrame> got_a, got_b;
  {
    Timeline tl;
    Carousel carousel;
    const Recorder recorder_a{&carousel, 0, &mesh, &phases, &got_a};
    const Recorder recorder_b{&carousel, 1, &mesh, &phases, &got_b};
    carousel.segue() = cfg_a;
    const int next =
        carousel.schedule_segue(tl, 0, record(&recorder_a), DUR_A, WIN_A);
    HS_EXPECT_EQ(next, DUR_A - WIN_A);
    for (int i = 0; i < next; ++i)
      tl.step(fake_canvas());
    carousel.set_front(1);
    carousel.segue() = cfg_b;
    carousel.schedule_segue(tl, 1, record(&recorder_b), DUR_B, WIN_B);
    for (int i = 0; i < DUR_B; ++i)
      tl.step(fake_canvas());

    std::vector<float> mid_a, mid_b;
    carousel.fill_face_phases(0, mesh, mesh, 0.5f, phases);
    mid_a.assign(phases.begin(), phases.end());
    carousel.fill_face_phases(1, mesh, mesh, 0.5f, phases);
    mid_b.assign(phases.begin(), phases.end());
    HS_EXPECT_TRUE(mid_a != mid_b);
  }

  auto expect_same = [](const std::vector<FacePhaseFrame> &got,
                        const std::vector<FacePhaseFrame> &want) {
    HS_EXPECT_SIZE_OR_RETURN(got, want.size());
    for (size_t i = 0; i < want.size(); ++i) {
      HS_EXPECT_EQ(got[i].phase, want[i].phase);
      HS_EXPECT_TRUE(got[i].faces == want[i].faces);
    }
  };
  expect_same(got_a, alone_a);
  expect_same(got_b, alone_b);

  size_t overlap = 0;
  for (size_t i = DUR_A - WIN_A; i < got_a.size(); ++i)
    overlap += got_a[i].phase < 1.0f;
  HS_EXPECT_GT(overlap, 0u);

  for (const auto *frames : {&got_a, &got_b}) {
    size_t plateau = 0;
    for (const FacePhaseFrame &frame : *frames) {
      if (frame.phase != 1.0f)
        continue;
      ++plateau;
      for (float face : frame.faces)
        HS_EXPECT_EQ(face, 1.0f);
    }
    HS_EXPECT_GT(plateau, 0u);
  }
  HS_EXPECT_EQ(cfg_a.opacity(1.0f), 1.0f);
}

/**
 * @brief Verifies a retarget during a live transition leaves that transition
 * continuous: its warp and face phases are unchanged at the retarget instant,
 * and only the next scheduled transition takes the new anchor.
 */
inline void test_meshcarousel_retarget_mid_transition_is_continuous() {
  hs_test::reset_globals();
  const math::Vector probe = math::Vector(0.3f, 0.8f, -0.5f).normalized();
  const math::Vector first_axis = math::X_AXIS, next_axis = math::Z_AXIS;
  auto same = [](const std::vector<math::Vector> &a,
                 const std::vector<math::Vector> &b) {
    bool equal = a.size() == b.size();
    for (size_t i = 0; equal && i < a.size(); ++i)
      equal = a[i].x == b[i].x && a[i].y == b[i].y && a[i].z == b[i].z;
    return equal;
  };
  {
    Timeline tl;
    MeshCarousel<OverlappingSpin> carousel;
    carousel.segue().retarget(first_axis);
    float drawn = -1.0f;
    const int next = carousel.schedule_segue(
        tl, 0, [&](Canvas &, float phase) { drawn = phase; }, 40, 16);
    auto warps = [&](int slot) {
      std::vector<math::Vector> out;
      for (int i = 0; i <= 20; ++i)
        out.push_back(
            carousel.segue(slot).warp(probe, static_cast<float>(i) / 20.0f));
      return out;
    };

    for (int i = 0; i < 5; ++i)
      tl.step(fake_canvas());
    HS_EXPECT_LT(drawn, 1.0f);
    const std::vector<math::Vector> fading_in = warps(0);
    carousel.segue().retarget(next_axis);
    HS_EXPECT_TRUE(same(warps(0), fading_in));

    for (int i = 5; i < next; ++i)
      tl.step(fake_canvas());
    const float last = drawn;
    const math::Vector before = carousel.segue(0).warp(probe, last);
    carousel.set_front(1);
    carousel.schedule_segue(tl, 1, [](Canvas &, float) {}, 40, 16);
    HS_EXPECT_TRUE(same(warps(0), fading_in));
    HS_EXPECT_NEAR(math::dot(carousel.segue(0).axis, first_axis), 1.0f, 1e-6f);
    HS_EXPECT_NEAR(math::dot(carousel.segue(1).axis, next_axis), 1.0f, 1e-6f);
    HS_EXPECT_FALSE(same(warps(1), fading_in));

    tl.step(fake_canvas());
    HS_EXPECT_LT(drawn, last);
    Segue::SpinFlip alone;
    alone.retarget(first_axis);
    HS_EXPECT_NEAR(
        (carousel.segue(0).warp(probe, drawn) - before).length(),
        (alone.warp(probe, drawn) - alone.warp(probe, last)).length(), 1e-6f);
    for (const math::Vector &w : warps(1))
      HS_EXPECT_NEAR(w.length(), 1.0f, 1e-4f);
  }

  MeshState mesh;
  build_classified_octahedron(mesh);
  ArenaVector<float> before, after;
  before.bind(persistent_arena, mesh.num_faces());
  after.bind(persistent_arena, mesh.num_faces());
  Timeline tl;
  MeshCarousel<OverlappingSweep> carousel;
  carousel.segue().retarget(first_axis);
  const int next =
      carousel.schedule_segue(tl, 0, [](Canvas &, float) {}, 40, 16);
  for (int i = 0; i < next; ++i)
    tl.step(fake_canvas());
  carousel.fill_face_phases(0, mesh, mesh, 0.5f, before);
  carousel.set_front(1);
  carousel.segue().retarget(next_axis);
  carousel.segue().fade_frames_min = 1.0f;
  carousel.schedule_segue(tl, 1, [](Canvas &, float) {}, 40, 4);
  carousel.fill_face_phases(0, mesh, mesh, 0.5f, after);
  HS_EXPECT_SIZE_OR_RETURN(after, before.size());
  for (size_t face = 0; face < before.size(); ++face)
    HS_EXPECT_EQ(after[face], before[face]);
}

/**
 * @brief Verifies TerminatorSweep orders faces along its axis: the axis pole
 * extinguishes first (offset 1), the antipode last (offset 0), and the
 * per-face fade alpha is the perceptual square of the face-local phase with
 * exact endpoints.
 */
inline void test_terminator_sweep_orders_by_axis() {
  Segue::TerminatorSweep term;
  math::Vector raw_axis(1.0f, 2.0f, -0.5f);
  math::Vector axis = raw_axis.normalized();
  term.retarget(raw_axis);
  HS_EXPECT_NEAR(term.axis.length(), 1.0f, 1e-6f);
  HS_EXPECT_NEAR(term.face_offset(axis, 0, 0), 1.0f, 1e-3f);
  HS_EXPECT_NEAR(term.face_offset(-axis, 0, 0), 0.0f, 1e-3f);
  HS_EXPECT_NEAR(
      term.face_offset(math::cross(axis, math::X_AXIS).normalized(), 0, 0),
      0.5f, 1e-2f);
  HS_EXPECT_NEAR(term.opacity(0.4f), 0.16f, 1e-6f);
  HS_EXPECT_NEAR(term.opacity(0.0f), 0.0f, 1e-6f);
  HS_EXPECT_NEAR(term.opacity(1.0f), 1.0f, 1e-6f);
}

/**
 * @brief Verifies TerminatorSweep's per-face fade is time-based: the fade
 * length divides the window schedule() recorded, so a face ramps over its fade
 * length once the front reaches it, with exact 0/1 window endpoints, and a
 * window shorter than the fade length degrades to one whole-sphere fade.
 */
inline void test_terminator_sweep_fades_faces_over_fixed_frames() {
  Timeline tl;
  const int DUR = 200, WINDOW = 32;
  MeshCarousel<Segue::TerminatorSweep> carousel;
  carousel.segue().fade_frames_min = 8.0f;
  carousel.segue().fade_frames_max = 8.0f;
  int next_delay = carousel.schedule_segue(
      tl, carousel.front_index(), [](Canvas &, float) {}, DUR, WINDOW);
  HS_EXPECT_EQ(next_delay, DUR); // sequential: one mesh at a time, no overlap
  const Segue::TerminatorSweep &term = carousel.segue();
  const float F = 8.0f / WINDOW;
  HS_EXPECT_NEAR(term.face_fade_frac(0), F, 1e-6f);
  HS_EXPECT_NEAR(term.face_fade_frac(97), F, 1e-6f);
  for (float o : {0.0f, 0.5f, 1.0f}) {
    float touch = o * (1.0f - F); // phase at which the front reaches the face
    HS_EXPECT_NEAR(term.face_phase(touch, o, F), 0.0f, 1e-5f);
    HS_EXPECT_NEAR(term.face_phase(touch + 0.5f * F, o, F), 0.5f, 1e-5f);
    HS_EXPECT_NEAR(term.face_phase(touch + F, o, F), 1.0f, 1e-5f);
    HS_EXPECT_NEAR(term.face_phase(1.0f, o, F), 1.0f, 1e-5f);
    HS_EXPECT_NEAR(term.face_phase(0.0f, o, F), 0.0f, 1e-5f);
    // Independent of the phase algebra: a clamped monotone ramp over the whole
    // transition, so no sampled phase can back up or leave [0, 1].
    float prev = 0.0f;
    for (int i = 0; i <= 40; ++i) {
      const float ph = term.face_phase(i / 40.0f, o, F);
      HS_EXPECT_GE(ph, prev - 1e-5f);
      HS_EXPECT_GE(ph, 0.0f);
      HS_EXPECT_LE(ph, 1.0f);
      prev = ph;
    }
  }
  carousel.schedule_segue(
      tl, carousel.front_index(), [](Canvas &, float) {}, 8, 2);
  HS_EXPECT_NEAR(carousel.segue().face_fade_frac(0), 1.0f, 1e-6f);
}

/**
 * @brief Verifies a mid-transition Face Fade slider move lands on the next
 * frame: face_fade_frac reads the frame bounds live.
 */
inline void test_terminator_sweep_fade_sliders_apply_without_reschedule() {
  Timeline tl;
  MeshCarousel<Segue::TerminatorSweep> carousel;
  carousel.segue().retarget(math::Y_AXIS);
  carousel.segue().fade_frames_min = 4.0f;
  carousel.segue().fade_frames_max = 4.0f;
  carousel.schedule_segue(
      tl, carousel.front_index(), [](Canvas &, float) {}, 400, 64);
  HS_EXPECT_NEAR(carousel.segue().face_fade_frac(11), 4.0f / 64.0f, 1e-6f);
  // Slider drag with no reschedule.
  carousel.segue().fade_frames_min = 16.0f;
  carousel.segue().fade_frames_max = 16.0f;
  HS_EXPECT_NEAR(carousel.segue().face_fade_frac(11), 16.0f / 64.0f, 1e-6f);
}

/** @brief Bounded face fades vary across faces and transitions. */
inline void test_terminator_sweep_per_face_fade_random_in_range() {
  const hs_test::ScopedRng saved_rng;
  hs::random().seed(1337);
  Timeline tl;
  const int DUR = 400, WINDOW = 64;
  MeshCarousel<Segue::TerminatorSweep> carousel;
  carousel.segue().retarget(math::Y_AXIS);
  carousel.segue().fade_frames_min = 4.0f;
  carousel.segue().fade_frames_max = 16.0f;
  carousel.schedule_segue(
      tl, carousel.front_index(), [](Canvas &, float) {}, DUR, WINDOW);
  const Segue::TerminatorSweep &term = carousel.segue();
  const float LO = 4.0f / WINDOW, HI = 16.0f / WINDOW;
  constexpr int FACES = 256;
  std::array<float, FACES> fractions;
  bool varied = false;
  for (int i = 0; i < FACES; ++i) {
    const float ff = term.face_fade_frac(i);
    fractions[i] = ff;
    HS_EXPECT_TRUE(ff >= LO - 1e-6f && ff <= HI + 1e-6f);
    HS_EXPECT_NEAR(term.face_phase(1.0f, 0.7f, ff), 1.0f, 1e-5f);
    HS_EXPECT_NEAR(term.face_phase(0.0f, 0.7f, ff), 0.0f, 1e-5f);
    if (std::fabs(ff - fractions[0]) > 1e-4f)
      varied = true;
  }
  HS_EXPECT_TRUE(varied);

  carousel.segue().retarget(math::Y_AXIS);
  bool rerolled = false;
  for (int i = 0; i < FACES; ++i) {
    const float ff = term.face_fade_frac(i);
    HS_EXPECT_TRUE(ff >= LO - 1e-6f && ff <= HI + 1e-6f);
    if (std::fabs(ff - fractions[i]) > 1e-4f)
      rerolled = true;
  }
  HS_EXPECT_TRUE(rerolled);
}

/**
 * @brief Verifies Shockwave orders faces by angular distance from its origin:
 * nearest faces extinguish first, the antipode last.
 */
inline void test_shockwave_orders_by_distance_from_origin() {
  Segue::Shockwave wave;
  math::Vector origin = math::Vector(0.3f, -1.0f, 0.7f).normalized();
  wave.retarget(origin);
  HS_EXPECT_NEAR(wave.face_offset(origin, 0, 0), 1.0f, 1e-2f);
  HS_EXPECT_NEAR(wave.face_offset(-origin, 0, 0), 0.0f, 1e-2f);
  // Equidistant ring sits mid-order.
  HS_EXPECT_NEAR(
      wave.face_offset(math::cross(origin, math::X_AXIS).normalized(), 0, 0),
      0.5f, 2e-2f);
}

/** @brief A policy whose face_phase takes two arguments: the authoring slip
 * MeshCarousel's per-face contract assert rejects. */
struct TwoArgFacePhaseSegue : Segue::Base {
  /** @brief Supplies a constant face offset.
   * @return Zero offset. */
  float face_offset(const math::Vector &, int, int) const { return 0.0f; }
  /** @brief Returns the phase with an incomplete hook signature.
   * @param phase Transition phase.
   * @return Unchanged phase. */
  float face_phase(float phase, float) const { return phase; }
};

/** @brief A policy whose face_offset drops the palette-class argument: the
 * per-face draw path's call site no longer resolves. */
struct DriftedFaceOffsetSegue : Segue::Base {
  /** @brief Supplies an offset without a palette-class argument.
   * @return Zero offset. */
  float face_offset(const math::Vector &, int) const { return 0.0f; }
  /** @brief Supplies an unchanged face phase.
   * @param phase Transition phase.
   * @return Unchanged phase. */
  float face_phase(float phase, float, float) const { return phase; }
};

/** @brief Warp policy with an extra argument. */
struct DriftedWarpSegue : Segue::Base {
  /** @brief Accepts an extra warp argument.
   * @param v Input direction.
   * @return Unchanged direction. */
  math::Vector warp(const math::Vector &v, float, int) const { return v; }
};
/** @brief Retarget policy with an integer result. */
struct DriftedRetargetSegue : Segue::Base {
  /** @brief Returns an integer from the retarget hook.
   * @return Zero. */
  int retarget(const math::Vector &) { return 0; }
};
/** @brief Reorder policy with an extra argument. */
struct DriftedReorderSegue : Segue::Base {
  /** @brief Accepts an extra reorder argument.
   * @tparam Classes Palette-class container. */
  template <typename Classes> void reorder(const Classes &, int) {}
};
/** @brief Mask-pair policy with an integer result. */
struct DriftedMaskPairSegue : Segue::Base {
  /** @brief Returns an integer mask.
   * @return Zero. */
  int mask_pair(float, uint32_t) const { return 0; }
};
/** @brief Local-sweep policy with an integer flag. */
struct DriftedLocalSweepSegue : Segue::Base {
  static constexpr int LOCAL_SWEEP = 1; ///< Integer local-sweep flag.
};

/** @brief A final policy: no name carrier can be merged into it, so every
 * Declares* probe answers false, its drifted warp included. */
struct FinalSegue final : Segue::Base {
  /** @brief Supplies a malformed warp on a final policy.
   * @param v Input direction.
   * @return Unchanged direction. */
  math::Vector warp(const math::Vector &v, float, int) const { return v; }
};

/** @brief A policy shadowing Base's visible() with a float: nonzero phases
 * convert to true. */
struct DriftedVisibleSegue : Segue::Base {
  /** @brief Returns visibility as a float.
   * @param phase Transition phase.
   * @return Unchanged phase. */
  float visible(float phase) const { return phase; }
};

/** @brief Visibility policy with an integer phase argument. */
struct IntegerPhaseSegue : Segue::Base {
  /** @brief Tests an integer transition phase.
   * @param phase Integer transition phase.
   * @return True for positive phases. */
  bool visible(int phase) const { return phase > 0; }
};

static_assert(!Segue::HasPhaseHooks<IntegerPhaseSegue>);

/** @brief Convertible arguments that change policy inputs. */
struct ConvertibleHooks : Segue::Base {
  using MaskPair = int; ///< Placeholder mask pair type for signature checks.
  /** @brief Takes a Boolean pause flag by value.
   * @return Scheduled transition duration in frames. */
  int schedule(Timeline &, SpriteFn, int, int, bool);
  /** @brief Takes the face index as a Boolean.
   * @return Per-face transition offset. */
  float face_offset(const math::Vector &, bool, int) const;
  /** @brief Takes the transition phase as an integer.
   * @return Face-local phase. */
  float face_phase(int, float, float) const;
  /** @brief Takes the mask phase as an integer.
   * @return Placeholder mask pair. */
  MaskPair mask_pair(int, uint32_t) const;
  /** @brief Takes the warp phase as an integer.
   * @return Warped direction. */
  math::Vector warp(const math::Vector &, int) const;
  /** @brief Takes the new direction by value. */
  void retarget(math::Vector);
};

static_assert(!Segue::Schedulable<ConvertibleHooks>);
static_assert(!Segue::HasFaceOffset<ConvertibleHooks>);
static_assert(!Segue::HasFacePhase<ConvertibleHooks>);
static_assert(!Segue::Masked<ConvertibleHooks>);
static_assert(!Segue::HasWarp<ConvertibleHooks>);
static_assert(!Segue::HasRetarget<ConvertibleHooks>);

/** @brief A policy taking fill()'s edge distance by value instead of a mutable
 * reference. */
struct DriftedFillSegue : Segue::Base {
  /** @brief Takes the edge distance by value.
   * @param t Fragment edge distance.
   * @return @p t unchanged. */
  float fill(float t, float) const { return t; }
};

/** @brief A policy taking grade()'s Color4 by reference instead of by value. */
struct DriftedGradeSegue : Segue::Base {
  /** @brief Takes the graded color by mutable reference.
   * @param c Input color.
   * @return Unchanged color. */
  Color4 grade(Color4 &c, float) const { return c; }
};

/** @brief Segue::PerFace and fragment hooks satisfy MeshCarousel's draw contract. */
inline void test_per_face_segues_satisfy_draw_contract() {
  static_assert(Segue::PerFace<Segue::TerminatorSweep>);
  static_assert(Segue::PerFace<Segue::Shockwave>);
  static_assert(Segue::PerFace<Segue::Breakdown>);
  static_assert(!Segue::SHADOWS_FRAGMENT_HOOKS<Segue::TerminatorSweep>);
  static_assert(!Segue::SHADOWS_FRAGMENT_HOOKS<Segue::Shockwave>);
  static_assert(!Segue::SHADOWS_FRAGMENT_HOOKS<Segue::Breakdown>);
  static_assert(Segue::SHADOWS_FRAGMENT_HOOKS<Segue::IrisBloom>);
  static_assert(Segue::SHADOWS_FRAGMENT_HOOKS<Segue::GoldConvergence>);
  static_assert(!Segue::PerFace<Segue::IrisBloom>);
  static_assert(!Segue::PerFace<Segue::GoldConvergence>);
  static_assert(!Segue::HasFaceOffset<Segue::IrisBloom>);
  static_assert(Segue::HasFaceOffset<TwoArgFacePhaseSegue>);
  static_assert(!Segue::PerFace<TwoArgFacePhaseSegue>);
  static_assert(Segue::NeedsClasses<Segue::Breakdown>);
  static_assert(!Segue::NeedsClasses<Segue::TerminatorSweep>);
  static_assert(Segue::Masked<Segue::Dissolve>);
  static_assert(!Segue::Masked<Segue::Crossfade>);
  static_assert(Segue::HasWarp<Segue::SpinFlip>);
  static_assert(!Segue::HasWarp<Segue::Crossfade>);
  static_assert(Segue::HasRetarget<Segue::SpinFlip>);
  static_assert(Segue::HasRetarget<Segue::Dissolve>);
  static_assert(!Segue::HasRetarget<Segue::Crossfade>);
  static_assert(Segue::DeclaresWarp<Segue::SpinFlip>);
  static_assert(!Segue::DeclaresWarp<Segue::Crossfade>);
  static_assert(Segue::DeclaresRetarget<Segue::TerminatorSweep>);
  static_assert(!Segue::DeclaresRetarget<Segue::Crossfade>);
  static_assert(Segue::DeclaresReorder<Segue::Breakdown>);
  static_assert(!Segue::DeclaresReorder<Segue::TerminatorSweep>);
  static_assert(Segue::DeclaresMaskPair<Segue::Dissolve>);
  static_assert(!Segue::DeclaresMaskPair<Segue::Crossfade>);
  static_assert(Segue::DeclaresFaceOffset<Segue::TerminatorSweep>);
  static_assert(!Segue::DeclaresFaceOffset<Segue::Crossfade>);
  static_assert(Segue::DeclaresFacePhase<Segue::Shockwave>);
  static_assert(!Segue::DeclaresFacePhase<Segue::Crossfade>);
  static_assert(Segue::DeclaresLocalSweep<Segue::TerminatorSweep> &&
                Segue::LocalSweeps<Segue::TerminatorSweep>);
  static_assert(!Segue::DeclaresLocalSweep<Segue::Crossfade>);
  // A drifted hook is seen by name and rejected by signature.
  static_assert(Segue::DeclaresWarp<DriftedWarpSegue> &&
                !Segue::HasWarp<DriftedWarpSegue>);
  static_assert(Segue::DeclaresRetarget<DriftedRetargetSegue> &&
                !Segue::HasRetarget<DriftedRetargetSegue>);
  static_assert(Segue::DeclaresReorder<DriftedReorderSegue> &&
                !Segue::NeedsClasses<DriftedReorderSegue>);
  static_assert(Segue::DeclaresMaskPair<DriftedMaskPairSegue> &&
                !Segue::Masked<DriftedMaskPairSegue>);
  static_assert(Segue::DeclaresFaceOffset<DriftedFaceOffsetSegue> &&
                !Segue::HasFaceOffset<DriftedFaceOffsetSegue>);
  static_assert(Segue::DeclaresFacePhase<TwoArgFacePhaseSegue> &&
                !Segue::HasFacePhase<TwoArgFacePhaseSegue>);
  static_assert(Segue::DeclaresLocalSweep<DriftedLocalSweepSegue> &&
                !Segue::LocalSweeps<DriftedLocalSweepSegue>);
  static_assert(!Segue::PolicyList<DriftedLocalSweepSegue>::LOCAL_SWEEPS_TYPED);
  static_assert(!Segue::DeclaresWarp<FinalSegue> &&
                !Segue::PolicyList<FinalSegue>::MERGEABLE);
  static_assert(Segue::AllPolicies::MERGEABLE);
  static_assert(Segue::AllPolicies::CONFORMING);
  static_assert(Segue::AllPolicies::LOCAL_SWEEPS_TYPED);
  static_assert(!Segue::HasPhaseHooks<DriftedVisibleSegue>);
  static_assert(!Segue::HasPhaseHooks<DriftedFillSegue>);
  static_assert(!Segue::HasPhaseHooks<DriftedGradeSegue>);

  HS_EXPECT_NEAR(Segue::Base().face_fade_frac(3), 1.0f, 1e-6f);
}

/**
 * @brief Verifies every segue policy hands schedule()'s pause gate to the
 * sprite it schedules.
 * @details A gated sprite holds its envelope: the phase reaching the draw
 * callback must not move while the flag is set and must climb again once it
 * clears.
 */
inline void test_segue_policies_forward_pause_gate() {
  struct Probe {
    float phase = -1.0f;
    int draws = 0;
  };
  auto holds_under_pause = [](auto policy) {
    Timeline tl;
    Probe probe;
    bool paused = false;
    policy.schedule(
        tl,
        [&probe](Canvas &, float phase) {
          probe.phase = phase;
          probe.draws++;
        },
        /*duration=*/60, /*window=*/20, &paused);
    tl.step(fake_canvas());
    tl.step(fake_canvas());
    const int drawn = probe.draws;
    const float held = probe.phase;
    HS_EXPECT_GT(drawn, 0);
    HS_EXPECT_LT(held, 1.0f); // mid fade-in phase

    paused = true;
    for (int i = 0; i < 5; ++i)
      tl.step(fake_canvas());
    HS_EXPECT_EQ(probe.draws, drawn + 5); // held frames still draw
    HS_EXPECT_NEAR(probe.phase, held, 1e-6f);

    paused = false;
    tl.step(fake_canvas());
    HS_EXPECT_GT(probe.phase, held);
  };
  Segue::AllPolicies::for_each(holds_under_pause);
}

/** @brief Breakdown varies the class order across transitions. */
inline void test_breakdown_reshuffles_class_ranks() {
  const hs_test::ScopedRng saved_rng;
  hs::random().seed(7u);
  Segue::Breakdown bd;
  constexpr std::array<uint8_t, 5> CLASSES{0, 1, 2, 3, 4};
  bd.reorder(CLASSES);
  const auto initial = bd;
  bool varied = false;
  for (int i = 0; i < 16; ++i) {
    bd.reorder(CLASSES);
    if (!std::equal(bd.rank, bd.rank + CLASSES.size(), initial.rank))
      varied = true;
  }
  HS_EXPECT_TRUE(varied);
}

/**
 * @brief Verifies Breakdown fades classes sequentially: reorder() yields a
 * permutation of the class ranks, offsets follow the ranks, and each class's
 * fade window is an abutting 1/n slice of [BLACK_DWELL, 1].
 */
inline void test_breakdown_fades_classes_sequentially() {
  const hs_test::ScopedRng saved_rng;
  hs::random().seed(7u);
  Segue::Breakdown bd;
  constexpr int N = 5;
  // Per-face classes (dense [0, n), out of order with repeats); reorder derives
  // num_classes = max + 1 = n from them rather than taking a declared count.
  const std::vector<uint8_t> face_classes{2, 0, 4, 1, 3, 4, 0};
  bd.reorder(face_classes);
  HS_EXPECT_EQ(bd.num_classes, N);
  bool seen[N] = {};
  for (int c = 0; c < N; ++c) {
    HS_EXPECT_LT(static_cast<int>(bd.rank[c]), N);
    if (bd.rank[c] < N)
      seen[bd.rank[c]] = true;
  }
  for (int r = 0; r < N; ++r)
    HS_EXPECT_TRUE(seen[r]); // a permutation: every rank assigned once

  math::Vector any(0.0f, 1.0f, 0.0f);
  for (int c = 0; c < N; ++c) {
    float o = bd.face_offset(any, 0, c);
    int r = bd.rank[c];
    HS_EXPECT_NEAR(o, static_cast<float>(N - 1 - r) / (N - 1), 1e-6f);
    // Class rank r fades linearly over one band of [BLACK_DWELL, 1].
    float band = (1.0f - Segue::Breakdown::BLACK_DWELL) / N;
    float floor_p = Segue::Breakdown::BLACK_DWELL + (N - 1 - r) * band;
    HS_EXPECT_NEAR(bd.face_phase(floor_p, o), 0.0f, 1e-5f);
    HS_EXPECT_NEAR(bd.face_phase(floor_p + band, o), 1.0f, 1e-5f);
    HS_EXPECT_NEAR(bd.face_phase(Segue::Breakdown::BLACK_DWELL, o), 0.0f,
                   1e-5f);
    HS_EXPECT_NEAR(bd.face_phase(0.0f, o), 0.0f, 1e-6f);
  }

  // Independent of the band algebra: every class is a clamped monotone ramp,
  // and at any phase a later-ranked class is never behind an earlier one.
  float previous_by_class[N] = {};
  for (int step = 0; step <= 40; ++step) {
    const float t = step / 40.0f;
    // Rank N-1 starts first. Lower ranks never lead higher ranks.
    float prev_phase = 1.0f;
    for (int r = N - 1; r >= 0; --r) {
      int cls = -1;
      for (int c = 0; c < N; ++c)
        if (bd.rank[c] == r)
          cls = c;
      HS_EXPECT_GE(cls, 0);
      if (cls < 0)
        continue;
      const float ph = bd.face_phase(t, bd.face_offset(any, 0, cls));
      HS_EXPECT_GE(ph, 0.0f);
      HS_EXPECT_LE(ph, 1.0f);
      HS_EXPECT_GE(ph, previous_by_class[cls] - 1e-5f);
      previous_by_class[cls] = ph;
      HS_EXPECT_LE(ph, prev_phase + 1e-5f);
      prev_phase = ph;
    }
  }
}

/**
 * @brief Verifies SpinFlip's warp is rigid: pairwise angles are preserved at
 * every phase, the mid-phase warp really spins about the axis, and the plateau
 * is the identity.
 */
inline void test_spin_flip_warp_is_rigid() {
  Segue::SpinFlip spin;
  spin.retarget(math::Vector(0.5f, 0.5f, -0.7f));
  HS_EXPECT_NEAR(spin.axis.length(), 1.0f, 1e-6f);
  math::Vector a = math::Vector(1.0f, 0.2f, 0.1f).normalized();
  math::Vector b = math::Vector(-0.3f, 0.9f, 0.4f).normalized();
  for (int i = 0; i <= 10; ++i) {
    const float phase = static_cast<float>(i) / 10.0f;
    math::Vector wa = spin.warp(a, phase), wb = spin.warp(b, phase);
    HS_EXPECT_NEAR(math::dot(wa, wb), math::dot(a, b), 1e-3f);
    HS_EXPECT_NEAR(wa.length(), 1.0f, 1e-3f);
    HS_EXPECT_NEAR(wb.length(), 1.0f, 1e-3f);
  }

  // Winding is (1 - phase)^2 * REVS revolutions; this phase makes it a quarter
  // turn, so an axis-perpendicular input lands perpendicular to where it began.
  float quarter = 1.0f - std::sqrt(0.25f / Segue::SpinFlip::REVS);
  math::Vector perp = math::cross(spin.axis, a).normalized();
  math::Vector wperp = spin.warp(perp, quarter);
  HS_EXPECT_NEAR(math::dot(wperp, perp), 0.0f, 1e-3f);
  HS_EXPECT_NEAR(math::dot(wperp, spin.axis), 0.0f, 1e-3f);
  HS_EXPECT_NEAR(math::dot(wperp, math::cross(spin.axis, perp)), 1.0f, 1e-3f);

  HS_EXPECT_NEAR((spin.warp(a, 1.0f) - a).length(), 0.0f, 1e-3f);
  HS_EXPECT_NEAR(spin.opacity(0.0f), 1.0f,
                 1e-6f); // never fades: blur hides the swap
}

/**
 * @brief Verifies GoldConvergence grades toward its gold at the swap and is
 * the identity on the plateau, with a partial opacity dip that recovers
 * monotonically.
 */
inline void test_gold_convergence_grades_to_gold() {
  Segue::GoldConvergence gc;
  Color4 c(Pixel(1000, 2000, 3000), 0.8f);
  Color4 plateau = gc.grade(c, 1.0f);
  HS_EXPECT_EQ(plateau.color.r, c.color.r);
  HS_EXPECT_EQ(plateau.color.g, c.color.g);
  HS_EXPECT_EQ(plateau.color.b, c.color.b);
  HS_EXPECT_NEAR(plateau.alpha, c.alpha, 1e-6f);
  Color4 swap = gc.grade(c, 0.0f);
  HS_EXPECT_EQ(swap.color.r, gc.gold.r);
  HS_EXPECT_EQ(swap.color.g, gc.gold.g);
  HS_EXPECT_EQ(swap.color.b, gc.gold.b);
  HS_EXPECT_GT(gc.opacity(0.0f), 0.0f);
  HS_EXPECT_LT(gc.opacity(0.0f), 1.0f);
  for (int i = 1; i <= 16; ++i)
    HS_EXPECT_GE(gc.opacity(i / 16.0f), gc.opacity((i - 1) / 16.0f));
  HS_EXPECT_NEAR(gc.opacity(1.0f), 1.0f, 1e-6f);
}

} // namespace hs_test::animation_tests
