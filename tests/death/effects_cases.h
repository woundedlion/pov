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

/** @brief A shader chain requires a colorize stage. */
inline void case_shader_chain_missing_colorize() {
  using WB = hs_test::shader_chain_tests::ShaderChainWhiteBox;
  reset_globals();
  {
    WB::FX effect;
    effect.init();
    const int index = WB::colorize_index(effect);
    const auto ops = WB::program(effect).ops();
    if (index < 0 || static_cast<size_t>(index) >= ops.size() ||
        std::string_view(ops[index].op->operator_id) !=
            Pullback::Interp::Op::ColorizeGeneratedPaletteV4::ID)
      death_fixture_failed(
          "initialized shader chain lacks its colorize operator");
    death_admitted();
  }
  reset_globals();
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

/** @brief Rejects octet trace preparation with a negative pixel angle. */
inline void case_hyperlattice_invalid_trace_settings() {
  using WB = hs_test::hyper_lattice_tests::HyperLatticeWhiteBox;
  reset_globals();
  {
    WB::Effect effect;
    effect.init();
    if (!WB::prepare_traced(effect, hyperlattice_octet_frame(effect)).valid)
      death_fixture_failed("valid octet trace was refused");
    death_admitted();
  }
  reset_globals();
  WB::Effect effect;
  effect.init();
  auto frame = hyperlattice_octet_frame(effect);
  frame.pixel_half_angle = opaque(-1.0f);
  (void)WB::prepare_traced(effect, frame);
}

/** @brief MindSplatter profiling rejects an index outside the preset roster. */
inline void case_mindsplatter_profile_preset_oob() {
  MindSplatter<96, 20> effect;
  effect.profile_select_preset(opaque<size_t>(SIZE_MAX));
}

/** @brief MindSplatter profiling requires preset initialization. */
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

/** @brief Death case: planar-star lookup requires a matching preparation. */
inline void case_contour_star_step_count_mismatch() {
  Plot::ContourLayout<1> layout;
  layout.prepare_star_sides(5);
  (void)layout.star_step_trig(opaque(5));
  death_admitted();
  (void)layout.star_step_trig(opaque(6));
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
  static uint8_t arena_buf[64];
  Arena arena(arena_buf, sizeof(arena_buf));
  ArenaVector<Plot::Mesh::Edge> edges;
  edges.bind(arena, 1);
  edges.push_back({opaque<uint16_t>(1), 0});
  uint16_t owners[1];
  Plot::Mesh::assign_woven_start_owners(edges, owners, 1);
}

/** @brief Death case: a woven-edge ownership query past the list must trap. */
inline void case_dreamballs_woven_owner_edge_oob() {
  static uint8_t arena_buf[64];
  Arena arena(arena_buf, sizeof(arena_buf));
  ArenaVector<Plot::Mesh::Edge> edges;
  edges.bind(arena, 1);
  edges.push_back({0, 0});
  const uint16_t owners[]{0};
  (void)Plot::Mesh::owns_woven_start_sample(edges, owners, opaque<size_t>(1));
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

/** @brief HankinSolids requires a topology class for every face. */
inline void case_hankinsolids_missing_topology() {
  using WB = effects_tests::HankinSolidsWhiteBox;
  hs_test::reset_globals();
  WB::EffectT effect;
  effect.init();
  WB::draw_without_topology(effect);
}

/** @brief IslamicStars rejects a build that exceeds the device persistent budget. */
inline void case_islamicstars_build_budget() {
  configure_arenas_default();
  persistent_arena.allocate_n<uint8_t>(1);
  effects_tests::IslamicBuildProbe::IS effect;
  effects_tests::IslamicBuildProbe::check_build_budget(effect, 0);
}

/** @brief An IslamicStars dual bridge rejects an unsupported continuation. */
inline void case_islamicstars_bridge_continuation() {
  effects_tests::IslamicBuildProbe::IS effect;
  effects_tests::IslamicBuildProbe::invalid_bridge_continuation(effect);
}

/** @brief The closing dual bridge leg requires a medial landing. */
inline void case_islamicstars_dual_closing_missing_landing() {
  using WB = effects_tests::IslamicBuildProbe;
  WB::IS effect;
  WB::schedule_dual_untruncate(effect);
}

/** @brief A landing must cover every face in the departed mesh. */
inline void case_islamicstars_landing_handoff_short() {
  using WB = effects_tests::IslamicBuildProbe;
  const uint16_t topology[] = {0};
  const uint8_t palettes[] = {5};
  const Animation::OpLeg::Landing landing{.topology = topology,
                                          .faces = 1,
                                          .from_palette = palettes,
                                          .preserve_palette = true};
  reset_globals();
  {
    WB::IS effect;
    uint8_t storage[64];
    Arena scratch(storage, sizeof(storage));
    const auto handoff = WB::landing_handoff(effect, landing, 1, scratch);
    if (handoff.prev_faces != 1 || !handoff.prev_face_palette ||
        handoff.prev_face_palette[0] != palettes[0])
      death_fixture_failed("landing did not preserve the departed palette");
    death_admitted();
  }
  reset_globals();
  WB::IS effect;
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

/** @brief Reaction lattice initialization requires a persistent arena. */
inline void case_reaction_lattice_arena_missing() {
  reset_globals();
  {
    UninitializedReactionLattice effect;
    effect.init_lattice();
    if (persistent_arena.get_offset() == 0)
      death_fixture_failed("reaction lattice did not use the persistent arena");
    death_admitted();
  }
  reset_globals();
  configure_arenas(0, 0, 0);
  UninitializedReactionLattice effect;
  effect.init_lattice();
}

/** @brief Reaction lattice orientation requires initialized lattice storage. */
inline void case_reaction_lattice_uninitialized() {
  UninitializedReactionLattice effect;
  auto lattice = effect.orient_lattice();
  (void)lattice;
}

} // namespace hs_test::death_tests
