/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file
 * @brief Death cases for animation lifecycle guards. */

#include "tests/death/context.h"
#include "tests/death/fixtures.h"
#include "tests/mesh_test_util.h"

namespace hs_test::death_tests {

/** @brief Draw callback for OpLeg death cases. */
inline void death_opleg_draw(Canvas &, MeshState &,
                             const Animation::OpLeg::Shading &) {}

/**
 * @brief Constructs an OpLeg over an empty seed for death probes.
 * @tparam CAPACITY Leg arena capacity in bytes.
 * @param spec Constructor specification.
 * @param handoff Palette handoff supplied to the constructor.
 */
template <size_t CAPACITY = 1024, typename Spec>
inline void
death_construct_opleg(const Spec &spec,
                      Animation::OpLeg::PaletteHandoff handoff = {}) {
  static uint8_t buffer[CAPACITY];
  Arena arena(buffer, sizeof(buffer));
  PolyMesh seed;
  Animation::OpLeg leg(seed, spec, arena, death_opleg_draw, handoff);
  (void)leg.landing();
}

/**
 * @brief A palette handoff complete enough to clear the OpLeg handoff guard.
 * @return A handoff naming a default bank and a one-face departed palette.
 * @details Lets a case reach a guard that sits behind the handoff check.
 */
inline Animation::OpLeg::PaletteHandoff death_opleg_handoff() {
  static const BakedPaletteBank bank;
  static const uint8_t FACE_PALETTE[1] = {0};
  return {.bank = &bank,
          .prev_face_palette = FACE_PALETTE,
          .prev_faces = 1,
          .prev_face_centroid = nullptr,
          .correspondence = Animation::OpLeg::FaceCorrespondence::GEOMETRIC};
}

/** @brief A well-formed non-settling graph edge for the OpLeg death cases. */
inline constexpr ConwayGraph::EdgeSpec DEATH_OPLEG_EDGE{
    .from_node = 0,
    .to_node = 0,
    .seed_solid = 0,
    .op = ConwayGraph::MorphOp::TRUNCATE,
    .t_from = 0.0f,
    .t_to = 0.4f,
    .twist_from = 0.0f,
    .twist_to = 0.0f,
    .settle = false,
    .reseed = ConwayGraph::Reseed::NONE,
    .bridge = false};

/** @brief Adds an event from a clear hook, violating the hook contract.
 * @param ctx Timeline receiving the event. */
inline void add_event_from_clear_hook(void *ctx) {
  static float value = 0.0f;
  static_cast<Timeline *>(ctx)->add(
      0, Animation::Transition(value, 1.0f, 1, math::ease_linear));
}

/** @brief Lens clocks reject nonfinite multipliers. */
inline void case_lens_phase_nonfinite_scale() {
  float angle = 0.0f, magnitude = 1.0f;
  Animation::LensPhase phase(angle, magnitude, opaque(NAN), 16);
}

/**
 * @brief Death case: relocating a retained (pinned) add_get() handle must trap.
 * @details TimelineEvent::move_into traps when the event
 *          was handed out via add_get(Pin::PINNED).
 */
inline void case_timeline_pinned_relocation() {
  TimelineEvent src;
  src.pinned = opaque(true); // as if handed out by add_get(Pin::PINNED)
  TimelineEvent dst;
  src.move_into(dst); // HS_CHECK(!pinned)
}

/**
 * @brief Death case: relocating into a slot that still owns an animation must
 *        trap.
 * @details The move_into call overwrites dst.manager/dst.iface, so a
 *          live destination would lose its animation's destructor.
 */
inline void case_timeline_move_into_live_destination() {
  Timeline tl;
  float v = 0.0f;
  tl.add(0, Animation::Transition(v, 1.0f, 10, math::ease_linear));
  tl.add(0, Animation::Transition(v, 1.0f, 10, math::ease_linear));
  global_timeline_events[opaque(0)].move_into(global_timeline_events[1]);
}

/**
 * @brief Death case: a negative timeline delay must trap.
 */
inline void case_timeline_negative_delay() {
  Timeline tl;
  float value = 0.0f;
  tl.add(opaque(-1), Animation::Transition(value, 1.0f, 1, math::ease_linear));
}

/**
 * @brief Death case: a pinned animation that COMPLETES must trap.
 * @details A pinned animation must be infinite or repeating. `step()` traps
 *          natural completion but allows cancellation via `cancel()`.
 */
inline void case_timeline_pinned_completion() {
  static hs_test::StubEffect fx(8, 8);
  static Canvas canvas(fx);
  Timeline tl;
  float v = 0.0f;
  // add_get(Pin::PINNED) rejects a finite non-repeating animation, so the event
  // is marked pinned directly. A 1-frame Transition as the sole event goes
  // through completion/destroy.
  tl.add(0, Animation::Transition(v, 1.0f, 1, math::ease_linear));
  global_timeline_events[0].pinned = opaque(true);
  tl.step(canvas); // t=1: completes uncanceled while pinned
}

/**
 * @brief Death case: pinning a finite, non-repeating animation must trap.
 * @details Pinning with add_get(Pin::PINNED) promises a pointer valid across
 *          frames, so the animation must stay live until canceled.
 */
inline void case_timeline_pinned_finite_animation() {
  Timeline tl;
  float v = 0.0f;
  tl.add_get(0, Animation::Transition(v, 1.0f, opaque(1), math::ease_linear),
             Timeline::Pin::PINNED);
}

/** @brief Pinning from a callback rejects a destroyed predecessor. */
inline void case_timeline_pinned_after_destroyed_predecessor() {
  static hs_test::StubEffect fx(8, 8);
  static Canvas canvas(fx);
  Timeline tl;
  float a = 0.0f, b = 0.0f;
  tl.add(0, Animation::Transition(a, 1.0f, 1, math::ease_linear));
  tl.add(0, Animation::Transition(b, 1.0f, 1, math::ease_linear).then([&]() {
    tl.add_get(0,
               Animation::PeriodicTimer(1, [](Canvas &) {}, {.repeat = true}),
               Timeline::Pin::PINNED);
  }));
  tl.step(canvas);
}

/** @brief The timeline rejects a pinned timer behind a canceled perpetual timer. */
inline void case_timeline_pinned_after_cancelled_perpetual() {
  Timeline tl;
  auto *predecessor = tl.add_get(
      0, Animation::PeriodicTimer(1, [](Canvas &) {}, {.repeat = true}),
      Timeline::Pin::UNPINNED);
  tl.add_get(0, Animation::PeriodicTimer(1, [](Canvas &) {}, {.repeat = true}),
             Timeline::Pin::PINNED);
  death_admitted();
  predecessor->cancel();
  tl.add_get(0, Animation::PeriodicTimer(1, [](Canvas &) {}, {.repeat = true}),
             Timeline::Pin::PINNED);
}

/**
 * @brief Death case: dropping a pinned add on a full timeline must trap.
 * @details A full timeline returns nullptr for an unpinned add and traps a
 *          pinned one.
 */
inline void case_timeline_pinned_add_on_full_timeline() {
  Timeline tl;
  death_fill_timeline(tl);
  tl.add_get(0, Animation::PeriodicTimer(1, [](Canvas &) {}, {.repeat = true}),
             opaque(Timeline::Pin::PINNED));
}

/**
 * @brief Death case: a pinned one-shot timer must trap when it fires.
 * @details A one-shot timer ends itself via finish(), not
 *          cancel(), so a pinned one hits step()'s completion guard.
 */
inline void case_timeline_pinned_one_shot_timer() {
  static hs_test::StubEffect fx(8, 8);
  static Canvas canvas(fx);
  Timeline tl;
  tl.add(0, Animation::PeriodicTimer(1, [](Canvas &) {}, {.repeat = false}));
  global_timeline_events[0].pinned = opaque(true);
  tl.step(canvas); // t=1: fires, finish() -> done() && !canceled
}

/**
 * @brief Death case: reading an orientation frame past the history must trap.
 * @details The motion-blur history is a fixed array whose
 *          live prefix is num_frames long, so an index past it would read a
 *          stale or never-written quaternion instead of failing.
 */
inline void case_orientation_frame_index_oob() {
  math::Orientation<> orientation; // constructed with one frame
  const math::Quaternion &q = orientation.get(opaque(3));
  (void)q;
}

/** @brief `Orientation::get` rejects a negative frame index. */
inline void case_orientation_frame_negative_index() {
  math::Orientation<> orientation;
  (void)orientation.get(opaque(-1));
}

/** @brief `Orientation::upsample` rejects a count below one. */
inline void case_orientation_upsample_count_below_one() {
  math::Orientation<> orientation;
  orientation.upsample(opaque(0));
}

/** @brief `Orientation::orient` rejects a frame index past the history. */
inline void case_orientation_orient_index_oob() {
  math::Orientation<> orientation;
  (void)orientation.orient(math::X_AXIS, opaque(3));
}

/** @brief `Orientation::orient` rejects a negative frame index. */
inline void case_orientation_orient_negative_index() {
  math::Orientation<> orientation;
  (void)orientation.orient(math::X_AXIS, opaque(-1));
}

/** @brief `Orientation::unorient` rejects a frame index past the history. */
inline void case_orientation_unorient_index_oob() {
  math::Orientation<> orientation;
  (void)orientation.unorient(math::X_AXIS, opaque(3));
}

/** @brief `Orientation::unorient` rejects a negative frame index. */
inline void case_orientation_unorient_negative_index() {
  math::Orientation<> orientation;
  (void)orientation.unorient(math::X_AXIS, opaque(-1));
}

/** @brief `Orientation::set` rejects a non-unit quaternion. */
inline void case_orientation_set_nonunit() {
  math::Orientation<> orientation;
  orientation.set(math::Quaternion(opaque(2.0f), 0, 0, 0));
}

/** @brief `Orientation::push` rejects a non-unit quaternion. */
inline void case_orientation_push_nonunit() {
  math::Orientation<> orientation;
  orientation.push(math::Quaternion(opaque(2.0f), 0, 0, 0));
}

/** @brief `Orientation::push` rejects a full history. */
inline void case_orientation_history_full() {
  math::Orientation<> orientation;
  orientation.upsample(4);
  orientation.push(math::Quaternion());
}

/** @brief `Orientation::set_at` rejects a frame index past the history. */
inline void case_orientation_set_at_index_oob() {
  math::Orientation<> orientation;
  orientation.set_at(opaque(3), math::Quaternion());
}

/** @brief `Orientation::set_at` rejects a negative frame index. */
inline void case_orientation_set_at_negative_index() {
  math::Orientation<> orientation;
  orientation.set_at(opaque(-1), math::Quaternion());
}

/** @brief `Orientation::set_at` rejects a non-unit quaternion. */
inline void case_orientation_set_at_nonunit() {
  math::Orientation<> orientation;
  orientation.set_at(0, math::Quaternion(opaque(2.0f), 0, 0, 0));
}

/** @brief `Orientation::set_at_normalized` rejects a frame index past the history. */
inline void case_orientation_set_at_normalized_index_oob() {
  math::Orientation<> orientation;
  orientation.set_at_normalized(opaque(3), math::Quaternion());
}

/** @brief `Orientation::set_at_normalized` rejects a negative frame index. */
inline void case_orientation_set_at_normalized_negative_index() {
  math::Orientation<> orientation;
  orientation.set_at_normalized(opaque(-1), math::Quaternion());
}

/** @brief Reclaiming a live phase block traps before its next write. */
inline void case_mobiuswarp_evolving_rewind() {
  static hs_test::StubEffect fx(8, 8);
  static Canvas canvas(fx);
  math::MobiusParams params;
  const size_t start = persistent_arena.get_offset();
  Animation::MobiusWarpEvolving warp(params);
  warp.step(canvas);
  persistent_arena.set_offset(start);
  warp.step(canvas);
}

/** @brief A moved phase block retains its reclaim stamp after refill. */
inline void case_mobiuswarp_evolving_move_rewind_refill() {
  static hs_test::StubEffect fx(8, 8);
  static Canvas canvas(fx);
  math::MobiusParams params;
  const size_t start = persistent_arena.get_offset();
  Animation::MobiusWarpEvolving source(params);
  Animation::MobiusWarpEvolving moved(std::move(source));
  Animation::MobiusWarpEvolving assigned(params);
  assigned = std::move(moved);
  assigned.step(canvas);
  const size_t end = persistent_arena.get_offset();
  persistent_arena.set_offset(start);
  persistent_arena.allocate(end - start);
  assigned.step(canvas);
}

/** @brief A copied phase block retains its reclaim stamp after refill. */
inline void case_mobiuswarp_evolving_copy_rewind_refill() {
  static hs_test::StubEffect fx(8, 8);
  static Canvas canvas(fx);
  math::MobiusParams params;
  Animation::MobiusWarpEvolving source(params);
  const size_t start = persistent_arena.get_offset();
  Animation::MobiusWarpEvolving copied(source);
  Animation::MobiusWarpEvolving assigned(params);
  assigned = copied;
  assigned.step(canvas);
  const size_t end = persistent_arena.get_offset();
  persistent_arena.set_offset(start);
  persistent_arena.allocate(end - start);
  assigned.step(canvas);
}

/** @brief Cube seed and independent leg storage. */
struct OpLegCubeFixture {
  uint8_t seed_storage[64 * 1024];                      ///< Seed storage.
  uint8_t leg_storage[128 * 1024];                      ///< Leg storage.
  Arena seed_arena{seed_storage, sizeof(seed_storage)}; ///< Seed mesh arena.
  Arena leg_arena{leg_storage, sizeof(leg_storage)};    ///< Leg arena.
  PolyMesh seed;                                        ///< Departing cube.

  /** @brief Builds the cube in the seed arena. */
  OpLegCubeFixture() { build_solid<Solids::Cube>(seed, seed_arena); }

  /** @return A gated KIS swap backed by the leg arena. */
  Animation::OpLeg gated_swap() {
    using Animation::OpLeg;
    static const BakedPaletteBank bank;
    static const uint8_t PALETTES[6]{};
    const OpLeg::PaletteHandoff handoff{
        .bank = &bank, .prev_face_palette = PALETTES, .prev_faces = 6};
    return OpLeg(
        seed, OpLeg::GatedSwapSpec{.op = OpLeg::SwapOp::KIS, .gate_frames = 1},
        leg_arena, death_opleg_draw, handoff);
  }
};

/** @brief Landing rejects a rewind into the final leg allocation. */
inline void case_opleg_rewind() {
  static OpLegCubeFixture fixture;
  auto leg = fixture.gated_swap();
  fixture.leg_arena.set_offset(fixture.leg_arena.get_offset() - 1);
  (void)leg.landing();
}

/** @brief Landing rejects leg storage reclaimed and refilled in the arena. */
inline void case_opleg_rewind_refill() {
  static OpLegCubeFixture fixture;
  auto leg = fixture.gated_swap();
  const size_t bytes = fixture.leg_arena.get_offset();
  fixture.leg_arena.set_offset(0);
  fixture.leg_arena.allocate(bytes);
  (void)leg.landing();
}

/**
 * @brief Death case: routing from a node outside the graph must trap.
 */
inline void case_next_edge_toward_unknown_node() {
  const int e = ConwayGraph::next_edge_toward(
      opaque<int>(ConwayGraph::NUM_NODES), ConwayGraph::TETRAHEDRON, 0u);
  (void)e;
}

/**
 * @brief Death case: an edge-sweep leg without a graph edge must trap.
 */
inline void case_opleg_edge_sweep_no_edge() {
  death_construct_opleg(Animation::OpLeg::EdgeSweepSpec{});
}

/**
 * @brief Death case: a leg with a non-positive sweep length must trap.
 */
inline void case_opleg_zero_sweep_frames() {
  death_construct_opleg(Animation::OpLeg::ParamSweepSpec{
      .op = ConwayGraph::MorphOp::TRUNCATE, .sweep_frames = opaque(0)});
}

/** @brief Sweep and settle must fit a single duration. */
inline void case_opleg_sweep_overflow() {
  death_construct_opleg(Animation::OpLeg::EdgeSweepSpec{
      .sweep_frames = opaque(INT32_MAX), .settle_frames = 1});
}

/** @brief Both gates and the swap frame must fit a single duration. */
inline void case_opleg_gate_overflow() {
  death_construct_opleg(Animation::OpLeg::GatedSwapSpec{
      .op = Animation::OpLeg::SwapOp::KIS, .gate_frames = opaque(INT32_MAX)});
}

/** @brief Death case: a parameter sweep with a NaN endpoint must trap. */
inline void case_opleg_nonfinite_sweep_endpoint() {
  death_construct_opleg(
      Animation::OpLeg::ParamSweepSpec{.op = ConwayGraph::MorphOp::TRUNCATE,
                                       .t_start = 0.3f,
                                       .t_end = opaque(NAN),
                                       .sweep_frames = 1});
}

/**
 * @brief Death case: a leg built without a palette handoff must trap.
 * @details The departed node's per-face palette keys every
 *          blend ramp the leg bakes, so an absent bank leaves the whole
 *          crossfade unresolvable rather than merely uncolored.
 */
inline void case_opleg_incomplete_palette_handoff() {
  death_construct_opleg(Animation::OpLeg::ParamSweepSpec{
      .op = ConwayGraph::MorphOp::TRUNCATE, .sweep_frames = opaque(1)});
}

/** @brief Prepared bridge data requires the opening geometric handoff. */
inline void case_opleg_incompatible_prepared_bridge() {
  using Animation::OpLeg;
  static OpLegCubeFixture fixture;
  OpLeg::BridgePreparation prepared;
  const uint8_t PALETTES[6]{};
  auto handoff = death_opleg_handoff();
  handoff.prev_face_palette = PALETTES;
  handoff.prev_faces = std::size(PALETTES);
  OpLeg leg(OpLeg::SweepSeed::borrow(fixture.seed),
            OpLeg::ParamSweepSpec{.t_end = 0.5f,
                                  .sweep_frames = 1,
                                  .bridge_provenance = true,
                                  .prepared = &prepared},
            fixture.leg_arena, death_opleg_draw, handoff);
  (void)leg.landing();
}

/** @brief Prepared bridge hosts must name faces in the departed mesh. */
inline void case_opleg_invalid_prepared_bridge_host() {
  using Animation::OpLeg;
  static OpLegCubeFixture fixture;
  OpLeg::BridgePreparation prepared;
  const uint16_t CLASSES[7]{};
  prepared.topology.bind(fixture.seed_arena, std::size(CLASSES));
  prepared.topology.append_bulk(CLASSES, std::size(CLASSES));
  prepared.hosts.fill(UINT16_MAX);

  const uint8_t PALETTES[6]{};
  const math::Vector CENTROIDS[6]{};
  auto handoff = death_opleg_handoff();
  handoff.prev_face_palette = PALETTES;
  handoff.prev_faces = std::size(PALETTES);
  handoff.prev_face_centroid = CENTROIDS;
  OpLeg leg(OpLeg::SweepSeed::borrow(fixture.seed),
            OpLeg::ParamSweepSpec{.t_end = 0.5f,
                                  .sweep_frames = 1,
                                  .bridge_provenance = true,
                                  .prepared = &prepared},
            fixture.leg_arena, death_opleg_draw, handoff);
  (void)leg.landing();
}

/**
 * @brief Death case: settle frames that contradict the edge must trap.
 * @details The edge's settle flag decides whether the leg
 *          computes a relaxed endpoint at all, so a settle window on a
 *          non-settling edge would slerp toward vertices nothing produced.
 */
inline void case_opleg_edge_settle_mismatch() {
  death_construct_opleg(
      Animation::OpLeg::EdgeSweepSpec{.edge = &DEATH_OPLEG_EDGE,
                                      .reverse = false,
                                      .sweep_frames = opaque(1),
                                      .settle_frames = opaque(1)});
}

/**
 * @brief Death case: an edge-sweep leg without a palette handoff must trap.
 * @details Pins the edge-sweep constructor routing through the shared
 * init_transients palette-handoff guard.
 */
inline void case_opleg_edge_sweep_incomplete_handoff() {
  death_construct_opleg(
      Animation::OpLeg::EdgeSweepSpec{.edge = &DEATH_OPLEG_EDGE,
                                      .reverse = false,
                                      .sweep_frames = opaque(1),
                                      .settle_frames = opaque(0)});
}

/**
 * @brief Death case: a hankin leg without a palette handoff must trap.
 * @details Pins the hankin constructor routing through the shared
 * init_transients palette-handoff guard.
 */
inline void case_opleg_hankin_incomplete_handoff() {
  death_construct_opleg(
      Animation::OpLeg::HankinSweepSpec{.theta_start = opaque(0.1f),
                                        .theta_end = opaque(0.5f),
                                        .sweep_frames = opaque(1)});
}

/** @brief Death case: a hankin leg ending at an infinite angle must trap. */
inline void case_opleg_hankin_nonfinite_theta() {
  death_construct_opleg<8192>(
      Animation::OpLeg::HankinSweepSpec{
          .theta_start = opaque(0.1f),
          .theta_end = opaque(std::numeric_limits<float>::infinity()),
          .sweep_frames = opaque(1)},
      death_opleg_handoff());
}

/**
 * @brief Death case: a hankin leg sweeping to a smaller angle must trap.
 * @details The leg sweeps the slerp fraction outward from the
 *          collapsed corner, which is monotone only while the arrival angle is
 *          the larger of the two.
 */
inline void case_opleg_hankin_backward_theta() {
  death_construct_opleg<8192>(
      Animation::OpLeg::HankinSweepSpec{.theta_start = opaque(0.9f),
                                        .theta_end = opaque(0.3f),
                                        .sweep_frames = opaque(1)},
      death_opleg_handoff());
}

/**
 * @brief Death case: a relax leg with neither a bake nor iterations must trap.
 * @details The leg needs a relaxed endpoint to slerp to, which
 *          is either the shipped bake or the result of live iterations; with
 *          neither it would slerp the seed onto itself for its whole duration.
 */
inline void case_opleg_relax_no_iterations() {
  death_construct_opleg(Animation::OpLeg::RelaxSpec{
      .iterations = opaque(0), .bake = nullptr, .sweep_frames = opaque(1)});
}

/**
 * @brief Death case: a relax leg without a palette handoff must trap.
 * @details Pins the relax constructor routing through the shared
 * init_transients palette-handoff guard.
 */
inline void case_opleg_relax_incomplete_handoff() {
  death_construct_opleg(Animation::OpLeg::RelaxSpec{
      .iterations = opaque(1), .bake = nullptr, .sweep_frames = opaque(1)});
}

/**
 * @brief Death case: a medial leg without a palette handoff must trap.
 * @details Pins the medial constructor routing through the shared
 * init_transients palette-handoff guard.
 */
inline void case_opleg_medial_incomplete_handoff() {
  death_construct_opleg(
      Animation::OpLeg::MedialSpec{.sweep_frames = opaque(1)});
}

/**
 * @brief Death case: a reconcile leg without endpoints must trap.
 * @details The leg slerps every seed vertex to an authored
 *          position, so an absent endpoint array is the whole leg's target.
 */
inline void case_opleg_reconcile_no_endpoints() {
  death_construct_opleg(Animation::OpLeg::ReconcileSpec{
      .to_positions = nullptr, .sweep_frames = opaque(1)});
}

/** @brief Death case: reconcile endpoint and seed counts must agree. */
inline void case_opleg_reconcile_endpoint_count() {
  const math::Vector ENDPOINT{};
  death_construct_opleg(
      Animation::OpLeg::ReconcileSpec{.to_positions = &ENDPOINT,
                                      .to_count = opaque<size_t>(1),
                                      .sweep_frames = opaque(1)});
}

/**
 * @brief Death case: a reconcile leg without a palette handoff must trap.
 * @details Pins the reconcile constructor routing through the shared
 * init_transients palette-handoff guard.
 */
inline void case_opleg_reconcile_incomplete_handoff() {
  static const math::Vector ENDPOINTS[1] = {math::Vector(0, 0, 1)};
  death_construct_opleg(Animation::OpLeg::ReconcileSpec{
      .to_positions = ENDPOINTS, .sweep_frames = opaque(1)});
}

/** @brief A face dropped during compilation invalidates the ramp table. */
inline void case_opleg_compiled_face_count() {
  using Animation::OpLeg;
  static uint8_t storage[64 * 1024];
  Arena arena(storage, sizeof(storage));
  PolyMesh seed;
  seed.vertices.bind(arena, 2);
  seed.vertices.push_back(math::X_AXIS);
  seed.vertices.push_back(math::Y_AXIS);
  seed.face_counts.bind(arena, 1);
  seed.face_counts.push_back(2);
  seed.faces.bind(arena, 2);
  seed.faces.push_back(0);
  seed.faces.push_back(1);
  const uint16_t topology[] = {0};
  OpLeg leg(seed,
            OpLeg::ReconcileSpec{.to_positions = seed.vertices.data(),
                                 .to_count = seed.vertices.size(),
                                 .sweep_frames = 1},
            arena, death_opleg_draw, death_opleg_handoff(),
            {.topology = topology, .faces = 1});
  static hs_test::StubEffect fx(8, 8);
  Canvas canvas(fx);
  leg.step(canvas);
}

/**
 * @brief Death case: a gated-swap leg with no gate window must trap.
 * @details The leg runs 2*gate_frames + 1 frames around the
 *          swap, so a zero gate leaves the swap frame with no approach or
 *          departure to blend across.
 */
inline void case_opleg_gated_swap_zero_gate_frames() {
  death_construct_opleg(Animation::OpLeg::GatedSwapSpec{
      .op = Animation::OpLeg::SwapOp::KIS, .gate_frames = opaque(0)});
}

/**
 * @brief Death case: a gated-swap leg without a palette handoff must trap.
 * @details Pins the gated-swap constructor routing through the shared
 * init_transients palette-handoff guard.
 */
inline void case_opleg_gated_swap_incomplete_handoff() {
  death_construct_opleg(Animation::OpLeg::GatedSwapSpec{
      .op = Animation::OpLeg::SwapOp::KIS, .gate_frames = opaque(1)});
}

/** @brief Landing rejects a palette lookup past the last face. */
inline void case_opleg_landed_palette_out_of_range() {
  const uint16_t TOPOLOGY[] = {0};
  const Animation::OpLeg::Landing landing{.topology = TOPOLOGY, .faces = 1};
  (void)landing.landed_palette(opaque<size_t>(1));
}

/**
 * @brief Death case: a crossfade lookup past the leg's face table must trap.
 */
inline void case_opleg_shading_blend_face_out_of_range() {
  static BakedPalette ramps[1];
  static const uint8_t FACE_RAMP[1] = {0};
  const Animation::OpLeg::Shading shading{
      .ramps = ramps, .face_ramp = FACE_RAMP, .faces = opaque<size_t>(1)};
  FacePaletteShader shader;
  shading.blend_face(shader, opaque<size_t>(3));
}

/**
 * @brief Death case: a shading lookup past the leg's face table must trap.
 */
inline void case_opleg_shading_face_out_of_range() {
  static BakedPalette ramps[1];
  static const uint8_t FACE_RAMP[1] = {0};
  const Animation::OpLeg::Shading shading{
      .ramps = ramps, .face_ramp = FACE_RAMP, .faces = opaque<size_t>(1)};
  (void)&shading.ramp_for(opaque<size_t>(3));
}

/**
 * @brief Death case: a Motion over an empty path must trap on the first step.
 * @details An unfilled Path samples the origin. Motion rejects its zero vectors
 *          before computing an angle or updating Orientation.
 */
inline void case_motion_empty_path_origin_sample() {
  constexpr int W = 32, H = 16;
  DeathEffect fx(W, H);
  Canvas c(fx);
  math::Orientation<4> orientation;
  static Path<32> path; // never appended -> get_point returns the origin
  Animation::Motion<W, 4> motion(orientation, path, opaque(10));
  motion.step(c);
}

/** @brief A fixed Driver rejects nonfinite speed. */
inline void case_driver_nonfinite_speed() {
  float mutant = 0.0f;
  Animation::Driver driver(mutant, opaque(NAN));
}

/** @brief A live Driver rejects a nonfinite scale. */
inline void case_driver_nonfinite_scale() {
  float mutant = 0.0f;
  const float SPEED = 1.0f;
  Animation::Driver driver(mutant, &SPEED, opaque(NAN));
}

/** @brief A live speed source excludes manual speed changes. */
inline void case_driver_set_speed_live_source() {
  float mutant = 0.0f;
  const float SPEED = 1.0f;
  Animation::Driver driver(mutant, &SPEED, 1.0f);
  death_admitted();
  driver.set_speed(opaque(0.5f));
}

/** @brief MobiusWarp rejects a nonfinite scale. */
inline void case_mobiuswarp_nonfinite_scale() {
  math::MobiusParams params;
  Animation::MobiusWarp warp(params, opaque(NAN), 16);
}

/** @brief MobiusWarpEvolving rejects nonfinite speed. */
inline void case_mobiuswarp_evolving_nonfinite_speed() {
  math::MobiusParams params;
  Animation::MobiusWarpEvolving warp(params, 0.5f, opaque(NAN));
}

/** @brief Ripple rejects nonfinite speed. */
inline void case_ripple_nonfinite_speed() {
  Animation::RippleParams params;
  Animation::Ripple ripple(params, math::Y_AXIS, opaque(NAN), 4);
}

/**
 * @brief Death case: a live-source Driver built with a null speed pointer must trap.
 * @details The guard traps before the constructor body reads *speed_src.
 */
inline void case_driver_null_speed_src() {
  static float mutant = 0.0f;
  Animation::Driver d(mutant, opaque<const float *>(nullptr), 1.0f);
  (void)d;
}

/**
 * @brief Death case: Path::append_segment with zero samples must trap.
 * @details A zero sample count divides by zero in the
 *          t / samples term (easing(0/0) = NaN).
 */
inline void case_path_append_zero_samples() {
  Path<32> path;
  path.append_segment([](float s) { return math::Vector(s, 0.0f, 0.0f); }, 1.0f,
                      opaque(0), [](float t) { return t; }); // samples < 1
}

/** @brief Death case: a segment one sample past a Path's capacity must trap. */
inline void case_path_append_over_capacity() {
  Path<4> path;
  path.append_segment([](float s) { return math::Vector(s, 0.0f, 0.0f); }, 1.0f,
                      opaque(4), [](float t) { return t; });
}

/**
 * @brief Death case: a RandomTimer with min > max must trap.
 * @details The constructor traps an inverted or negative range.
 */
inline void case_random_timer_inverted_range() {
  Animation::RandomTimer timer({.min = opaque(5), .max = opaque(2)},
                               [](Canvas &) {}); // min > max
  (void)timer;
}

/**
 * @brief Death case: clear()ing a pinned event must trap.
 * @details A call to clear() would otherwise free an event whose
 *          animation pointer the caller still holds.
 */
inline void case_timeline_clear_pinned() {
  Timeline tl;
  float v = 0.0f;
  tl.add(0, Animation::Transition(v, 1.0f, 1, math::ease_linear));
  global_timeline_events[0].pinned = opaque(true);
  tl.clear(); // pinned and not canceled
}

/**
 * @brief Death case: clear()ing from a completion callback must trap.
 * @details A clear() inside the callback would free the executing callable.
 */
inline void case_timeline_clear_during_step() {
  static hs_test::StubEffect fx(8, 8);
  static Canvas canvas(fx);
  Timeline tl;
  float v = 0.0f;
  tl.add(0, Animation::Transition(v, 1.0f, 1, math::ease_linear).then([&tl]() {
    tl.clear();
  }));
  tl.step(canvas); // t=1: completes -> callback -> clear() while stepping
}

/** @brief A clear hook cannot step a due repeating timer. */
inline void case_timeline_step_during_clear() {
  Timeline timeline;
  timeline.add(0,
               Animation::PeriodicTimer(1, [](Canvas &) {}, {.repeat = true}));
  timeline.add_clear_hook(&timeline, [](void *ctx) {
    hs_test::StubEffect effect(8, 8);
    Canvas canvas(effect);
    static_cast<Timeline *>(ctx)->step(canvas);
  });
  timeline.clear();
}

/** @brief Rejects recursive stepping from a completion callback. */
inline void case_timeline_recursive_step() {
  hs_test::StubEffect effect(8, 8);
  Canvas canvas(effect);
  Timeline timeline;
  float value = 0.0f;
  timeline.step(canvas);
  timeline.add(
      0, Animation::Transition(value, 1.0f, 1, math::ease_linear).then([&] {
        death_admitted();
        timeline.step(canvas);
      }));
  timeline.step(canvas);
}

/** @brief Rejects owner cancellation from a completion callback. */
inline void case_timeline_cancel_owner_during_step() {
  static hs_test::StubEffect fx(8, 8);
  static Canvas canvas(fx);
  Timeline timeline;
  float value = 0.0f;
  timeline.add(
      0, Animation::Transition(value, 1.0f, 1, math::ease_linear)
             .then([&timeline, &value]() { timeline.cancel_owner(&value); }));
  timeline.step(canvas);
}

/** @brief Death case: finite parameter animations reject the -1 sentinel. */
inline void case_finite_param_perpetual_duration() {
  float value = 0.0f;
  Animation::Transition transition(value, 1.0f, opaque(-1), math::ease_linear);
  (void)transition.done();
}

/** @brief Death case: a Transition target must be finite. */
inline void case_transition_nonfinite_target() {
  float value = 0.0f;
  Animation::Transition transition(
      value, opaque(std::numeric_limits<float>::quiet_NaN()), 1,
      math::ease_linear);
  (void)transition.done();
}

/** @brief An animation rejects a second completion callback. */
inline void case_animation_double_then() {
  float value = 0.0f;
  Animation::Transition transition(value, 1.0f, 1, math::ease_linear);
  transition.then([] {}).then([] {});
}

/** @brief Pausable events require a pause flag. */
inline void case_timeline_null_pause_flag() {
  Timeline tl;
  float value = 0.0f;
  tl.add_pausable(0, Animation::Transition(value, 1.0f, 1, math::ease_linear),
                  opaque<const bool *>(nullptr));
}

/** @brief The first clear hook past capacity is rejected. */
inline void case_timeline_clear_hook_overflow() {
  Timeline tl;
  auto hook = [](void *) {};
  for (int i = 0; i < Timeline::MAX_CLEAR_HOOKS; ++i)
    tl.add_clear_hook(&tl, hook);
  death_admitted();
  tl.add_clear_hook(&tl, hook);
}

/** @brief Death case: clear hooks must not mutate timeline event storage. */
inline void case_timeline_clear_hook_adds_event() {
  Timeline tl;
  tl.add_clear_hook(&tl, add_event_from_clear_hook);
  tl.clear();
}

/**
 * @brief Death case: scheduling a segue sprite with no free timeline slot must
 *        trap.
 * @details A dropped sprite add would leave the sphere
 *          dark for a whole transition.
 */
inline void case_segue_sprite_no_slot() {
  Timeline tl;
  death_fill_timeline(tl);
  Segue::schedule_faded_sprite(tl, [](Canvas &, float) {}, 4, 1);
}

/** @brief Compaction requires the slot opposite the live front mesh. */
inline void case_mesh_carousel_compact_front_slot() {
  reset_globals();
  MeshCarousel<Segue::Crossfade> carousel;
  compile_solid<Solids::Octahedron>(carousel.current(), persistent_arena,
                                    scratch_arena_a);
  const auto after_reset = [](Arena &) {};
  carousel.compact_keep_front(1 - carousel.front_index(), after_reset);
  if (carousel.current().vertices.size() == Solids::Octahedron::NUM_VERTS)
    death_admitted();
  carousel.compact_keep_front(opaque(carousel.front_index()), after_reset);
}

/** @brief Death case: a segue must target the already-flipped front slot. */
inline void case_mesh_carousel_unflipped_slot() {
  Timeline tl;
  MeshCarousel<> carousel;
  carousel.schedule_segue(tl, 1, [](Canvas &, float) {}, 4, 1);
}

/** @brief Death case: a per-transition policy copy is read for a slot outside
 * the carousel's two. */
inline void case_mesh_carousel_live_segue_slot_out_of_range() {
  static_assert(Segue::PER_TRANSITION_STATE<Segue::Crossfade>);
  MeshCarousel<Segue::Crossfade> carousel;
  (void)carousel.segue(opaque(2)).opacity(0.5f);
}

/** @brief Death case: fill_face_phases on an unclassified mesh must trap. */
inline void case_mesh_carousel_unclassified_face_phases() {
  MeshState mesh;
  compile_solid<Solids::Octahedron>(mesh, persistent_arena, scratch_arena_a);
  ArenaVector<float> phases;
  phases.bind(persistent_arena, mesh.num_faces());
  MeshCarousel<Segue::Breakdown> carousel;
  carousel.fill_face_phases(mesh, mesh, opaque(0.5f), phases);
}

/**
 * @brief Death case: a second simultaneously-live Timeline must trap.
 * @details Every Timeline shares the single global event
 *          array, so a second live instance would stomp the first's events.
 */
inline void case_timeline_double_construct() {
  Timeline a;
  Timeline b; // second live ctor
}

/** @brief RandomWalk rejects a NaN drift. */
inline void case_random_walk_nonfinite_options() {
  math::Orientation<> orientation;
  FastNoiseLite noise;
  Animation::RandomWalkOptions options;
  options.drift = opaque(std::numeric_limits<float>::quiet_NaN());
  Animation::RandomWalk<32> walk(orientation, math::Vector(0, 0, 1), noise,
                                 options);
}

/** @brief A required event traps on a full timeline. */
inline void case_timeline_required_no_event_slot() {
  Timeline tl;
  death_fill_timeline(tl);
  float sink = 0.0f;
  tl.add_required(0, Animation::Transition(sink, 1.0f, 10, math::ease_linear));
}

/** @brief Ripple rejects a one-frame duration. */
inline void case_ripple_short_duration() {
  Animation::RippleParams params;
  Animation::Ripple ripple(params, math::Y_AXIS, 0.2f, opaque(1));
}

/** @brief BallDrop rejects a one-frame duration. */
inline void case_ball_drop_short_duration() {
  Animation::BumpParams params;
  params.radius = 0.5f;
  math::Orientation<4> orientation;
  Animation::BallDrop drop(params, orientation, math::Y_AXIS, 0.0f, opaque(1));
}

/** @brief Traps on a nonfinite captured ripple peak. */
inline void case_ripple_nonfinite_peak() {
  Animation::RippleParams params;
  params.amplitude = opaque(std::numeric_limits<float>::quiet_NaN());
  Animation::Ripple ripple(params, math::Y_AXIS, 0.2f, 4);
}

/** @brief Traps on an infinite ball-drop radius. */
inline void case_ball_drop_nonfinite_radius() {
  Animation::BumpParams params;
  params.radius = opaque(std::numeric_limits<float>::infinity());
  math::Orientation<4> orientation;
  Animation::BallDrop drop(params, orientation, math::Y_AXIS, 0.0f, 4);
}

/** @brief Rejects non-finite ball-drop azimuth. */
inline void case_ball_drop_nonfinite_azimuth() {
  Animation::BumpParams params;
  params.radius = 0.5f;
  math::Orientation<> orientation;
  Animation::BallDrop<> drop(params, orientation, math::Y_AXIS,
                             opaque(std::numeric_limits<float>::quiet_NaN()),
                             10);
}

/** @brief A cached bump offset must agree with the sample's cap distance. */
inline void case_bump_offset_outside_cap_distance() {
  Animation::BumpParams params;
  params.center = math::Y_AXIS;
  params.axis = math::Y_AXIS;
  params.radius = 0.5f;
  params.amplitude = 1.0f;
  params.envelope = 1.0f;
  params.sync();
  (void)bump_field_with_y(math::Y_AXIS, params, opaque(0.25f));
}

/** @brief The timeline rejects insertion into a slot that still contains an event. */
inline void case_timeline_add_into_live_slot() {
  Timeline timeline;
  float value = 0;
  timeline.add(0, Animation::Transition(value, 1.0f, 10, math::ease_linear));
  global_timeline_num_events = 0;
  timeline.add(0, Animation::Transition(value, 1.0f, 10, math::ease_linear));
}

/** @brief Rejects a random-timer maximum whose inclusive bound overflows. */
inline void case_random_timer_max_int() {
  Animation::RandomTimer timer(
      {.min = 0, .max = opaque(std::numeric_limits<int>::max())},
      [](Canvas &) {});
  (void)timer;
}

/** @brief Plateau boundaries reject a full timeline. */
inline void case_plateau_boundary_full_timeline() {
  Timeline timeline;
  Segue::PlateauHold hold;
  hold.arm_plateau_end(timeline, 1);
  death_admitted();
  death_fill_timeline(timeline);
  hold.arm_plateau_end(timeline, 1);
}

/** @brief Ripple rejects an infinite center. */
inline void case_ripple_nonfinite_center() {
  Animation::RippleParams params;
  Animation::Ripple ripple(params, {opaque(INFINITY), 0.0f, 0.0f}, 0.2f, 4);
}

/** @brief BallDrop rejects an infinite normal. */
inline void case_ball_drop_nonfinite_normal() {
  Animation::BumpParams params;
  params.radius = 0.5f;
  math::Orientation<> orientation;
  Animation::BallDrop<> drop(params, orientation,
                             {opaque(INFINITY), 0.0f, 0.0f}, 0.0f, 4);
}

/** @brief RandomWalk rejects an infinite start direction. */
inline void case_random_walk_nonfinite_start() {
  math::Orientation<> orientation;
  FastNoiseLite noise;
  Animation::RandomWalk<32> walk(orientation, {opaque(INFINITY), 0.0f, 0.0f},
                                 noise);
}

/** @brief Motion rejects a zero traversal duration. */
inline void case_motion_zero_duration() {
  math::Orientation<4> orientation;
  static Path<32> path;
  Animation::Motion<32, 4> motion(orientation, path, opaque(0));
}

/** @brief Rotation rejects a zero traversal duration. */
inline void case_rotation_zero_duration() {
  math::Orientation<> orientation;
  Animation::Rotation<32> rotation(orientation, math::Y_AXIS, 0.5f, opaque(0),
                                   math::ease_linear);
}

/** @brief Rotation rejects an infinite public axis. */
inline void case_rotation_nonfinite_axis() {
  math::Orientation<> orientation;
  Animation::Rotation<32> rotation(orientation, {opaque(INFINITY), 0.0f, 0.0f},
                                   0.5f, 4, math::ease_linear);
}

/** @brief Rotation rejects a nonfinite angle. */
inline void case_rotation_nonfinite_angle() {
  math::Orientation<> orientation;
  Animation::Rotation<32> rotation(orientation, math::Y_AXIS, opaque(NAN), 4,
                                   math::ease_linear);
}

} // namespace hs_test::death_tests
