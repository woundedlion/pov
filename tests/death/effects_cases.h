/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file
 * @brief Death cases and companion fixtures for effect guards. */

#include "tests/death/context.h"
#include "effects/GridSpace.h"

namespace hs_test::death_tests {

/** @brief Registration traits with optional surplus descriptor capacity.
 * @tparam Extra Whether one unused descriptor is budgeted. */
template <bool Extra>
struct DeathRegistrationTraits : Pullback::ComposedTraits<32, GridSpaceSpec> {
  /// Declared parameter capacity.
  static constexpr size_t PARAM_CAPACITY =
      Pullback::ComposedTraits<32, GridSpaceSpec>::PARAM_CAPACITY + Extra;
};

/** @brief Registration seam with an optional extra name allocation.
 * @tparam ExtraCapacity Whether the declared parameter count is too large. */
template <bool ExtraCapacity>
struct DeathRegistration
    : ParamHost,
      Pullback::ComposedRegistration<DeathRegistration<ExtraCapacity>,
                                     DeathRegistrationTraits<ExtraCapacity>> {
  /// Parameter capacity traits.
  using Traits = DeathRegistrationTraits<ExtraCapacity>;
  /// Composed registration implementation.
  using Registration =
      Pullback::ComposedRegistration<DeathRegistration, Traits>;
  using ParamHost::register_animated_param;
  using ParamHost::register_animated_enum8_param;
  using ParamHost::set_last_parameter_group;
  using Registration::register_parameters;
  /// Registered parameter values.
  typename Traits::Params params = GridSpace<32, 16>::initial_params();
  /// Descriptor backing storage.
  ParamDef descriptors[Traits::PARAM_CAPACITY]{};
  /// Qualified parameter name storage.
  typename Registration::Storage names;
  /// Whether to add an unpredicted name allocation.
  bool extra_name = false;

  /** @brief Binds the declared descriptor capacity. */
  DeathRegistration() {
    use_parameter_storage(descriptors, Traits::PARAM_CAPACITY);
  }
  /** @brief Stores one scalar descriptor.
   * @tparam Args Registration argument types.
   * @param args Scalar registration arguments. */
  template <typename... Args> void register_param(Args &&...args) {
    if (extra_name) {
      persistent_arena.allocate_n<char>(1);
      extra_name = false;
    }
    ParamHost::register_param(std::forward<Args>(args)...);
  }
  /** @brief Flexible modulation name storage.
   * @return The fixture's name table. */
  typename Registration::Storage *modulation_control_storage() {
    return &names;
  }
};

/** @brief Confirms an unmodified registration before a mismatch fixture. */
inline void admit_composed_registration() {
  reset_globals();
  DeathRegistration<false> valid;
  valid.register_parameters();
  if (valid.getParameters().size() ==
      DeathRegistrationTraits<false>::PARAM_CAPACITY)
    death_admitted();
  reset_globals();
}

/** @brief Name allocations must match the composed footprint prediction. */
inline void case_composed_registration_name_bytes() {
  admit_composed_registration();
  DeathRegistration<false> effect;
  effect.extra_name = opaque(true);
  effect.register_parameters();
}

/** @brief The declared descriptor capacity must equal the registered count. */
inline void case_composed_registration_parameter_count() {
  admit_composed_registration();
  DeathRegistration<true> effect;
  effect.register_parameters();
}

/** @brief Confirms the shader-chain colorize stage before refusal probes. */
inline void check_shader_chain_colorize_companion() {
  using WB = hs_test::shader_chain_tests::ShaderChainWhiteBox;
  reset_globals();
  WB::FX effect;
  effect.init();
  const int index = WB::colorize_index(effect);
  const auto ops = WB::program(effect).ops();
  HS_EXPECT_TRUE(index >= 0 && static_cast<size_t>(index) < ops.size());
  if (index >= 0 && static_cast<size_t>(index) < ops.size())
    HS_EXPECT_EQ(
        std::string_view(ops[index].op->operator_id),
        std::string_view(Pullback::Interp::Op::ColorizeGeneratedPaletteV4::ID));
  reset_globals();
}

/** @brief Death case: shader chain missing colorize. */
inline void case_shader_chain_missing_colorize() {
  using WB = hs_test::shader_chain_tests::ShaderChainWhiteBox;
  WB::FX effect;
  (void)WB::colorize_index(effect);
}

/** @brief PetalFlow traps when every ring slot is occupied. */
inline void case_petalflow_ring_pool_full() {
  using WB = hs_test::effects_tests::PetalFlowWhiteBox;
  WB::PF effect;
  effect.init();
  WB::fill_and_spawn(effect, true);
}

/** @brief Death case: a GS stencil must fit the delayed-write history. */
inline void case_gs_neighbor_exceeds_history() {
  using WB = hs_test::effects_tests::GSWhiteBox;
  ReactionGraph::NeighborRun run{};
  run.delta[0] = opaque<int16_t>(-(WB::PHYSICS_NEIGHBOR_REACH + 1));
  WB::validate_physics_neighbors(&run, 1);
}

/** @brief Death case: a GS stencil must fit the hot-bit guard words. */
inline void case_gs_neighbor_exceeds_hot_guard() {
  using WB = hs_test::effects_tests::GSWhiteBox;
  ReactionGraph::NeighborRun run{};
  run.delta[0] = opaque<int16_t>(WB::PHYSICS_NEIGHBOR_REACH + 1);
  WB::validate_physics_neighbors(&run, 1);
}

/** @brief Death case: GS rejects a zero color-noise scale. */
inline void case_gs_color_noise_zero_scale() {
  using WB = hs_test::effects_tests::GSWhiteBox;
  WB::GS gs;
  gs.init();
  WB::set_color_params(gs, 0.0f, opaque(0.0f), 0.2f, 0.4f);
  WB::advance_color_noise(gs);
}

/** @brief Death case: GS rejects a non-finite color-noise scale. */
inline void case_gs_color_noise_nan_scale() {
  using WB = hs_test::effects_tests::GSWhiteBox;
  WB::GS gs;
  gs.init();
  WB::set_color_params(
      gs, 0.0f, opaque(std::numeric_limits<float>::quiet_NaN()), 0.2f, 0.4f);
  WB::advance_color_noise(gs);
}

/** @brief Death case: a HyperLattice frame without crossing scratch traps. */
inline void case_hyperlattice_frame_without_crossings() {
  const HyperLatticeDetail::FrameState FRAME{};
  (void)HyperLatticeDetail::prepare_trace(FRAME);
}

/** @brief Death case: cubic-wire patterns have no lattice trace geometry. */
inline void case_hyperlattice_cubic_trace_geometry() {
  HyperLatticeDetail::FrameState frame{};
  frame.params.pattern = opaque(HyperLatticeDetail::Pattern::CUBIC_WIRE);
  (void)HyperLatticeDetail::trace_settings(frame, {});
}

/** @brief Creates an octet trace frame.
 * @param effect Initialized HyperLattice effect.
 * @return Frame with spatial octet defaults. */
inline HyperLatticeDetail::FrameState hyperlattice_octet_frame(
    const hs_test::hyper_lattice_tests::HyperLatticeWhiteBox::Effect &effect) {
  using WB = hs_test::hyper_lattice_tests::HyperLatticeWhiteBox;
  auto frame = WB::frame(effect);
  frame.params =
      WB::Effect::pattern_defaults(HyperLatticeDetail::Pattern::OCTET,
                                   HyperLatticeDetail::LatticeMode::SPATIAL_3D);
  return frame;
}

/** @brief Confirms octet trace preparation accepts a valid frame. */
inline void check_hyperlattice_trace_companion() {
  using WB = hs_test::hyper_lattice_tests::HyperLatticeWhiteBox;
  reset_globals();
  {
    WB::Effect effect;
    effect.init();
    HS_EXPECT_TRUE(
        WB::prepare_traced(effect, hyperlattice_octet_frame(effect)).valid);
  }
  reset_globals();
}

/** @brief Death case: hyperlattice invalid trace settings. */
inline void case_hyperlattice_invalid_trace_settings() {
  using WB = hs_test::hyper_lattice_tests::HyperLatticeWhiteBox;
  WB::Effect effect;
  effect.init();
  auto frame = hyperlattice_octet_frame(effect);
  frame.pixel_half_angle = opaque(-1.0f);
  (void)WB::prepare_traced(effect, frame);
}

/** @brief Death case: mindsplatter profile preset oob. */
inline void case_mindsplatter_profile_preset_oob() {
  MindSplatter<96, 20> effect;
  effect.profile_select_preset(opaque<size_t>(SIZE_MAX));
}

/** @brief Death case: mindsplatter profile preset uninitialized. */
inline void case_mindsplatter_profile_preset_uninitialized() {
  MindSplatter<96, 20> effect;
  effect.profile_select_preset(opaque<size_t>(0));
}

/** @brief Death case: contour preparation past its table capacity traps. */
inline void case_shapeshifter_count_over_capacity() {
  using namespace shapeshifter_oracle_tests;
  OracleEffect effect;
  ShapeShifterWhiteBox::prepare_count(effect,
                                      opaque(OracleEffect::MAX_SHAPES + 1));
}

/** @brief Death case: profiling rejects an out-of-range displacement preset. */
inline void case_displacement_field_profile_preset_oob() {
  DisplacementField<96, 20> effect;
  effect.profile_select_preset(opaque<size_t>(SIZE_MAX));
}

/** @brief Death case: profiling requires initialized displacement presets. */
inline void case_displacement_field_profile_preset_uninitialized() {
  DisplacementField<96, 20> effect;
  effect.profile_select_preset(opaque<size_t>(0));
}

/** @brief Death case: Balls departure must commit its Noise preset. */
inline void case_displacement_field_noise_advance_refused() {
  DisplacementField<96, 20> effect;
  effect.init();
  effects_tests::DisplacementFieldWhiteBox::deny_phase_advance(effect, false);
  effect.draw_frame();
}

/** @brief Death case: Noise departure must commit its Balls preset. */
inline void case_displacement_field_balls_advance_refused() {
  DisplacementField<96, 20> effect;
  effect.init();
  effects_tests::DisplacementFieldWhiteBox::deny_phase_advance(effect, true);
  effect.draw_frame();
}

/** @brief Death case: preview warming requires the active frame canvas. */
inline void case_displacement_field_preview_missing_canvas() {
  DisplacementField<96, 20> effect;
  effect.init();
  effects_tests::DisplacementFieldWhiteBox::spawn_preview_without_canvas(
      effect);
}

/** @brief Death case: a woven edge whose start vertex is absent must trap. */
inline void case_dreamballs_woven_owner_vertex_oob() {
  using WB = effects_tests::DreamBallsWhiteBox;
  static uint8_t arena_buf[64];
  Arena arena(arena_buf, sizeof(arena_buf));
  ArenaVector<Plot::Mesh::Edge> edges;
  edges.bind(arena, 1);
  edges.push_back({opaque<uint16_t>(1), 0});
  uint16_t owners[1];
  WB::assign_woven_start_owners(edges, owners, 1);
}

/** @brief Death case: a woven-edge ownership query past the list must trap. */
inline void case_dreamballs_woven_owner_edge_oob() {
  using WB = effects_tests::DreamBallsWhiteBox;
  static uint8_t arena_buf[64];
  Arena arena(arena_buf, sizeof(arena_buf));
  ArenaVector<Plot::Mesh::Edge> edges;
  edges.bind(arena, 1);
  edges.push_back({0, 0});
  const std::vector<uint16_t> owners{0};
  (void)WB::owns_woven_start(edges, owners, opaque<size_t>(1));
}

/** @brief Death case: a Raymarch placement-solid index past its table traps. */
inline void case_raymarch_placement_solid_oob() {
  using WB = effects_tests::RaymarchWhiteBox;
  hs_test::reset_globals();
  Raymarch<effects_tests::SMALL_W, effects_tests::SMALL_H> effect;
  WB::set_base_solid(effect, RaymarchPlacementSolid::COUNT);
  WB::build_points(effect);
}

/** @brief Death case: a harmonic morph cannot synchronize an invalid mode. */
inline void case_spherical_harmonics_invalid_morph_mode() {
  using WB = effects_tests::SphericalHarmonicsWhiteBox;
  hs_test::reset_globals();
  WB::SH effect;
  effect.init();
  WB::set_next_idx(effect, WB::max_mode_idx() + 1);
  Canvas canvas(effect);
  for (int frame = 0; frame < 64; ++frame)
    WB::step_timeline(effect, canvas);
}

/** @brief Death case: hankinsolids missing topology. */
inline void case_hankinsolids_missing_topology() {
  using WB = effects_tests::HankinSolidsWhiteBox;
  hs_test::reset_globals();
  WB::EffectT effect;
  effect.init();
  WB::draw_without_topology(effect);
}

/** @brief Death case: islamicstars build budget. */
inline void case_islamicstars_build_budget() {
  configure_arenas_default();
  persistent_arena.allocate_n<uint8_t>(1);
  effects_tests::IslamicBuildProbe::IS effect;
  effects_tests::IslamicBuildProbe::check_build_budget(effect, 0);
}

/** @brief Death case: islamicstars bridge continuation. */
inline void case_islamicstars_bridge_continuation() {
  effects_tests::IslamicBuildProbe::IS effect;
  effects_tests::IslamicBuildProbe::invalid_bridge_continuation(effect);
}

/** @brief A landing carries the departed face's palette into the next leg. */
inline void check_islamicstars_landing_handoff_companion() {
  using WB = effects_tests::IslamicBuildProbe;
  hs_test::reset_globals();
  WB::IS effect;
  const uint16_t topology[] = {0};
  const uint8_t palettes[] = {5};
  const Animation::OpLeg::Landing landing{.topology = topology,
                                          .faces = 1,
                                          .from_palette = palettes,
                                          .preserve_palette = true};
  uint8_t storage[64];
  Arena scratch(storage, sizeof(storage));
  const auto handoff = WB::landing_handoff(effect, landing, 1, scratch);
  HS_EXPECT_EQ(handoff.prev_faces, 1u);
  HS_EXPECT_EQ(handoff.prev_face_palette[0], 5);
}

/** @brief A landing must cover every face in the departed mesh. */
inline void case_islamicstars_landing_handoff_short() {
  using WB = effects_tests::IslamicBuildProbe;
  hs_test::reset_globals();
  WB::IS effect;
  const uint16_t topology[] = {0};
  const uint8_t palettes[] = {5};
  const Animation::OpLeg::Landing landing{.topology = topology,
                                          .faces = 1,
                                          .from_palette = palettes,
                                          .preserve_palette = true};
  uint8_t storage[64];
  Arena scratch(storage, sizeof(storage));
  (void)WB::landing_handoff(effect, landing, opaque(size_t{2}), scratch);
}

/** @brief Death case: a Hankin step has no eagerly generated endpoint. */
inline void case_islamicstars_hankin_eager_endpoint() {
  using WB = effects_tests::IslamicBuildProbe;
  hs_test::reset_globals();
  WB::IS effect;
  static uint8_t a_buf[64];
  static uint8_t b_buf[64];
  Arena a(a_buf, sizeof(a_buf));
  Arena b(b_buf, sizeof(b_buf));
  const Solids::OpStep STEP{Solids::Op::HANKIN};
  PolyMesh out = WB::clean_endpoint(effect, STEP, a, b);
  (void)out.vertices.size();
}

/** @brief Death case: an unsupported HyperLattice pattern ID must trap. */
inline void case_hyperlattice_pattern_defaults_invalid() {
  using Effect = HyperLattice<32, 16>;
  Effect::pattern_defaults(static_cast<Effect::Pattern>(opaque(uint8_t{2})),
                           Effect::LatticeMode::SPATIAL_3D);
}

/** @brief Reaction lattice exposing initialization seams. */
struct UninitializedReactionLattice
    : ReactionDiffusionBase<UninitializedReactionLattice, 32, 16> {
  /** Copies the lattice positions into the persistent arena. */
  static constexpr bool FLASH_NODES = false;
  /** @brief Leaves lattice storage uninitialized. */
  void init() override {}
  /** @brief Supplies the fixture render entry point. */
  void render(Canvas &) {}
  using ReactionDiffusionBase::orient_lattice;
  using ReactionDiffusionBase::init_lattice;
};

/** @brief Confirms a valid arena accepts reaction lattice initialization. */
inline void check_reaction_lattice_arena_companion() {
  reset_globals();
  {
    UninitializedReactionLattice effect;
    effect.init_lattice();
    HS_EXPECT_GT(persistent_arena.get_offset(), 0u);
  }
  reset_globals();
}

/** @brief Death case: reaction lattice arena missing. */
inline void case_reaction_lattice_arena_missing() {
  configure_arenas(0, 0, 0);
  UninitializedReactionLattice effect;
  effect.init_lattice();
}

/** @brief Death case: reaction lattice uninitialized. */
inline void case_reaction_lattice_uninitialized() {
  UninitializedReactionLattice effect;
  auto lattice = effect.orient_lattice();
  (void)lattice;
}

} // namespace hs_test::death_tests
