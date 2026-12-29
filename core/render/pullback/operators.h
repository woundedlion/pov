/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

#include "core/platform/build_features.h"

#if HS_ENABLE_CHAIN_INTERPRETER

#include "core/render/pullback/operators/model.h"
#include "core/render/pullback/operators/common.h"
#include "core/render/pullback/operators/field.h"
#include "core/render/pullback/operators/project.h"
#include "core/render/pullback/operators/planar.h"
#include "core/render/pullback/operators/sample.h"
#include "core/render/pullback/operators/sphere.h"
#include "core/render/pullback/operators/tangent.h"
#include "core/render/pullback/operators/warp.h"
#include "core/render/pullback/stage.h"

/**
 * @file operators.h
 * @brief Concrete chain-interpreter operator models: erased adapters over the
 *        shared carrier kernels, with param-block-backed policy math. This
 *        header collects the family models and defines camera rotation,
 *        colorize and modulation. The operator table includes the spherical
 *        Lissajous and tiling models separately.
 */

namespace Pullback {

namespace Interp {

namespace Op {

/** @brief Parameter family of sphere.rotate.v2. */
using RotateChainParams = SphereAnimation::RotationParams;

/** @brief SPHERE endomorphism: the wandering, spinning camera. */
struct Rotate : ValueStateModel<SpatialWalkState> {
  static constexpr const char *ID = RotateChainParams::OPERATOR_ID;
  static constexpr const char *NAME = "Rotate";
  using Input = SphereSample;
  using Output = SphereSample;
  using Params = RotateChainParams;
  /** @brief Per-frame camera rotation. */
  struct Prepared {
    math::Quaternion conjugate; ///< Inverse of the spin-times-wander rotation.
  };

  static void init(State &state, InstanceId id) {
    init_walk(state, static_cast<int32_t>(id.stable_hash));
  }
  static void advance(State &state, const Params &params) {
    advance_walk(state, params.wander, params.spin_speed);
  }
  static Prepared prepare(const FrameContext &, const Params &,
                          const State &state) {
    return {
        SphereAnimation::spin_wander_conjugate(state.spin_phase, state.wander)};
  }
  static SphereSample run(const SphereSample &input, const FrameContext &,
                          const Params &, const Prepared &prepared) {
    return Kernel::rotate_dir(input, prepared.conjugate);
  }
};

/// Which frame palette the colorize operator reads.
using PaletteMode = Color::PaletteMode;
/// Brightness envelope of the colorize operator.
using EnvelopeMode = Color::BrightnessEnvelope;

/// Wire ids of `PaletteMode`, by enumerator value.
inline constexpr auto &PALETTE_MODE_IDS = Color::PALETTE_MODE_IDS;
/// Wire ids of `Color::PaletteMapping`, by enumerator value.
inline constexpr const char *PALETTE_MAPPING_IDS[] = {"cup", "bell", "linear",
                                                      "reverse"};
static_assert(std::size(PALETTE_MAPPING_IDS) ==
              static_cast<size_t>(Color::PaletteMapping::REVERSE) + 1);
/// Wire ids of `EnvelopeMode`, by enumerator value.
inline constexpr auto &BRIGHTNESS_ENVELOPE_IDS = Color::BRIGHTNESS_ENVELOPE_IDS;

/// Authored palette source family.
using PaletteType = ::AuthoredPaletteType;
/// Wire ids of palette source families.
inline constexpr auto &PALETTE_TYPE_IDS = ::AUTHORED_PALETTE_TYPE_IDS;
/// Wire ids of perceptual harmony relationships.
inline constexpr auto &PALETTE_HARMONY_IDS = ::AUTHORED_PALETTE_HARMONY_IDS;
static_assert(std::size(PALETTE_HARMONY_IDS) ==
              static_cast<size_t>(PaletteHarmony::SQUARE) + 1);
/// Wire ids of lightness profiles supported by the palette controls.
inline constexpr auto &PALETTE_LIGHTNESS_CURVE_IDS =
    ::AUTHORED_PALETTE_LIGHTNESS_CURVE_IDS;
/// Wire ids of the named procedural palette roster.
inline constexpr auto &PALETTE_NAME_IDS = ::AUTHORED_PALETTE_NAME_IDS;
/// Authored palette source and parameters.
using PaletteSelection = ::AuthoredPaletteSelection;
/// Activation gate for cycling generated palette controls.
inline constexpr TopologyGate CYCLING_GENERATED_PALETTE_GATE{
    "palette-type", live_values(PaletteType::CYCLING_GENERATED)};
/// Activation gate for authored perceptual palette controls.
inline constexpr TopologyGate GENERATED_PALETTE_GATE{
    "palette-type", live_values(PaletteType::GENERATED)};
/// Activation gate for the primary named palette.
inline constexpr TopologyGate NAMED_PALETTE_GATE{
    "palette-type",
    live_values(PaletteType::PROCEDURAL, PaletteType::MUTATING)};
/// Activation gate for the second named palette and mutation strength.
inline constexpr TopologyGate MUTATING_PALETTE_GATE{
    "palette-type", live_values(PaletteType::MUTATING)};
/// Activation gate for RGB gradient stops.
inline constexpr TopologyGate GRADIENT_PALETTE_GATE{
    "palette-type", live_values(PaletteType::GRADIENT)};
/// Activation gate for Journey diversity and contrast.
inline constexpr TopologyGate JOURNEY_PALETTE_GATE{
    "palette-mode", live_values(PaletteMode::JOURNEY)};

using Color::PalettePhaseMotion;

/** @brief Palette-only controls of colorize.generated-palette.v4. */
struct GeneratedPaletteParams : Color::ColorControls, PaletteSelection {
  /// Catalog identifiers for mapping phase motion modes.
  static constexpr auto &PHASE_MOTION_IDS = Color::PHASE_MOTION_IDS;
  /// Catalog identifiers for mapping gap modes.
  static constexpr auto &GAP_MODE_IDS = Color::GAP_MODE_IDS;
  /// Catalog identifiers for mapping gap edge profiles.
  static constexpr auto &GAP_PROFILE_IDS = Color::GAP_PROFILE_IDS;

  uint8_t palette_mode =
      static_cast<uint8_t>(PaletteMode::TRIADIC); ///< Palette harmony.
  uint8_t mapping_mode =
      static_cast<uint8_t>(Color::PaletteMapping::LINEAR); ///< Mapping curve.
  uint8_t envelope_mode =
      static_cast<uint8_t>(EnvelopeMode::NONE); ///< Brightness shape.
  uint8_t phase_motion = static_cast<uint8_t>(PalettePhaseMotion::SINE);
  ///< Motion of the mapping phase.
  uint8_t mapping_gap_mode =
      static_cast<uint8_t>(Color::PaletteGapMode::FIT); ///< Fit vs mask mode.
  uint8_t mapping_gap_profile =
      static_cast<uint8_t>(Color::PaletteGapProfile::SYMMETRIC);
  ///< Edge fade profile inside each lit run.
  static constexpr auto FIELDS = []() consteval {
    auto selection = Color::palette_selection_fields<GeneratedPaletteParams>(
        GENERATED_PALETTE_GATE, MUTATING_PALETTE_GATE, GRADIENT_PALETTE_GATE,
        JOURNEY_PALETTE_GATE);
    for (auto &field : selection)
      field.name = nullptr;
    auto fields = concat_fields<GeneratedPaletteParams>(
        Color::ColorControls::FIELDS, selection);
    for (auto &field : fields) {
      if (field.member == &GeneratedPaletteParams::palette_cycle_speed)
        field.topology_gate = CYCLING_GENERATED_PALETTE_GATE;
      if (field.member == &GeneratedPaletteParams::phase_oscillation_depth)
        field.topology_gate = {"phase-motion",
                               live_values(PalettePhaseMotion::SINE,
                                           PalettePhaseMotion::TRIANGLE)};
    }
    return fields;
  }();

  static constexpr auto TOPOLOGY = std::array{
      TopologyField<GeneratedPaletteParams>{
          "palette-mode", &GeneratedPaletteParams::palette_mode,
          PALETTE_MODE_IDS, static_cast<uint8_t>(PaletteMode::TRIADIC)},
      TopologyField<GeneratedPaletteParams>{
          "palette-mapping", &GeneratedPaletteParams::mapping_mode,
          PALETTE_MAPPING_IDS,
          static_cast<uint8_t>(Color::PaletteMapping::LINEAR), true},
      TopologyField<GeneratedPaletteParams>{
          "brightness-envelope", &GeneratedPaletteParams::envelope_mode,
          BRIGHTNESS_ENVELOPE_IDS, static_cast<uint8_t>(EnvelopeMode::NONE)},
      TopologyField<GeneratedPaletteParams>{
          "palette-type", &GeneratedPaletteParams::palette_type,
          PALETTE_TYPE_IDS,
          static_cast<uint8_t>(PaletteType::CYCLING_GENERATED)},
      TopologyField<GeneratedPaletteParams>{
          "palette-harmony", &GeneratedPaletteParams::palette_harmony,
          PALETTE_HARMONY_IDS, static_cast<uint8_t>(PaletteHarmony::TRIADIC),
          false, GENERATED_PALETTE_GATE},
      TopologyField<GeneratedPaletteParams>{
          "palette-lightness-curve",
          &GeneratedPaletteParams::palette_lightness_curve,
          PALETTE_LIGHTNESS_CURVE_IDS,
          static_cast<uint8_t>(AxisCurve::CONSTANT), false,
          GENERATED_PALETTE_GATE},
      TopologyField<GeneratedPaletteParams>{
          "palette-name", &GeneratedPaletteParams::palette_name,
          PALETTE_NAME_IDS, 0, false, NAMED_PALETTE_GATE},
      TopologyField<GeneratedPaletteParams>{
          "palette-name-b", &GeneratedPaletteParams::palette_name_b,
          PALETTE_NAME_IDS, 19, false, MUTATING_PALETTE_GATE},
      TopologyField<GeneratedPaletteParams>{
          "phase-motion", &GeneratedPaletteParams::phase_motion,
          PHASE_MOTION_IDS, static_cast<uint8_t>(PalettePhaseMotion::SINE)},
      TopologyField<GeneratedPaletteParams>{
          "mapping-gap-mode", &GeneratedPaletteParams::mapping_gap_mode,
          GAP_MODE_IDS, static_cast<uint8_t>(Color::PaletteGapMode::FIT)},
      TopologyField<GeneratedPaletteParams>{
          "mapping-gap-profile", &GeneratedPaletteParams::mapping_gap_profile,
          GAP_PROFILE_IDS,
          static_cast<uint8_t>(Color::PaletteGapProfile::SYMMETRIC)},
  }; ///< Structural controls.

  PreviewEnumWeights<std::size(PALETTE_MAPPING_IDS)> mapping_blend;
  ///< Transient palette-mapping weights.

  /** @brief Overrides or clears the preview's palette-mapping blend.
   * @param blend Option blend, or empty for the authored mapping.
   * @return True if an override was present. */
  bool set_enum_blend(const std::optional<EnumBlend> &blend) {
    return mapping_blend.set(blend);
  }

  /** @brief Samples the mapping weights at a column time.
   * @param value Sampled column parameters.
   * @param from Outgoing frame parameters.
   * @param to Incoming frame parameters.
   * @param fraction Column frame fraction. */
  static void sample_extra(GeneratedPaletteParams &value,
                           const GeneratedPaletteParams &from,
                           const GeneratedPaletteParams &to, float fraction) {
    if (from.mapping_blend.active || to.mapping_blend.active)
      value.mapping_blend.sample(from.mapping_blend.get(from.mapping_mode),
                                 to.mapping_blend.get(to.mapping_mode),
                                 fraction);
    else
      value.mapping_blend = {};
  }
};
static_assert(field_ids_unique<GeneratedPaletteParams>());
static_assert(field_defaults_in_range<GeneratedPaletteParams>());

/** @brief Canonical controls of color.modulate.v1. */
using ModulationParams = Modulation::Controls;

/** @brief Per-frame color phase clocks. */
struct ColorClockState {
  float oscillation_phase = 0.0f; ///< Mapping clock phase in turns.
};

/** @brief Prepares the palette mapping clock.
 * @param from Previous state.
 * @param to Current state.
 * @return Prepared mapping clock interval. */
inline Spacetime::ClockInterval temporal_interval(const ColorClockState &from,
                                                  const ColorClockState &to) {
  return {from.oscillation_phase, to.oscillation_phase, 1.0f};
}

/**
 * @brief Samples the mapping clock at a frame fraction.
 * @tparam Params Operator param block; unused.
 * @param out Copy of the current state; receives the samples.
 * @param interval Prepared mapping clock.
 * @param fraction Frame fraction in [0, 1].
 */
template <typename Params>
inline void temporal_sample(ColorClockState &out,
                            const Spacetime::ClockInterval &interval,
                            const Params &, float fraction) {
  out.oscillation_phase = interval.sample(fraction);
}

/** @brief Prepares palette-only immutable state.
 * @param ctx Palette resources.
 * @param params Palette controls.
 * @param state Mapping clock.
 * @return Palette endpoint state. */
inline Color::GeneratedPaletteState
prepare_generated_palette(const FrameContext &ctx,
                          const GeneratedPaletteParams &params,
                          const ColorClockState &state) {
  HS_CHECK(params.palette_mode < ctx.palettes.size(), "invalid palette mode");
  HS_CHECK(params.mapping_mode <=
               static_cast<uint8_t>(Color::PaletteMapping::REVERSE),
           "invalid palette mapping");
  HS_CHECK(params.envelope_mode <=
               static_cast<uint8_t>(EnvelopeMode::DESCENDING),
           "invalid brightness envelope");
  HS_CHECK(ctx.palettes[params.palette_mode] != nullptr,
           "missing palette endpoint");
  const float offset = Color::oscillated_mapping_offset(
      params.mapping_phase, params.phase_oscillation_depth,
      state.oscillation_phase, params.phase_motion);
  return {params.mapping_blend.get(params.mapping_mode),
          params.mapping_frequency,
          offset,
          ctx.palettes[params.palette_mode],
          {ctx.hue_rotation_lut, ctx.hue_rotation_lut != nullptr, nullptr,
           ctx.hue_rotation_gamut},
          static_cast<EnvelopeMode>(params.envelope_mode),
          static_cast<Color::PaletteGapMode>(params.mapping_gap_mode),
          static_cast<Color::PaletteGapProfile>(params.mapping_gap_profile),
          params.brightness_bottom,
          params.brightness_top,
          params.opacity_low,
          params.opacity_high,
          params.mapping_gap};
}

/** @brief FIELD-to-COLOR generated-palette crossing. */
struct ColorizeGeneratedPaletteV4 : ValueStateModel<ColorClockState> {
  static constexpr const char *ID = "colorize.generated-palette.v4";
  static constexpr const char *NAME = "Generated Palette";
  using Input = LayeredFieldSample;
  using Output = ColorSample;
  using Params = GeneratedPaletteParams;
  using Prepared = Color::GeneratedPaletteState;
  static void advance(State &state, const Params &params) {
    state.oscillation_phase = Color::advance_palette_phase(
        state.oscillation_phase, params.phase_oscillation_speed,
        params.phase_motion);
  }
  /** @brief Allows preview changes in palette mapping to sample by column.
   * @param field Schema field index.
   * @param from Outgoing frame parameters.
   * @param to Incoming frame parameters.
   * @return True for an explicitly blended palette mapping. */
  static bool temporal_hold_field(uint16_t field, const Params &from,
                                  const Params &to) {
    return SCHEMA<ColorizeGeneratedPaletteV4>[field].blend &&
           (from.mapping_blend.active || to.mapping_blend.active);
  }
  static Prepared prepare(const FrameContext &ctx, const Params &params,
                          const State &state) {
    return prepare_generated_palette(ctx, params, state);
  }
  static ColorSample run(const LayeredFieldSample &input, const FrameContext &,
                         const Params &, const Prepared &prepared) {
    return Color::apply_generated_palette(input, prepared);
  }
};

/** @brief Clock and immutable resource key of one modulation node. */
struct ModulationClockState {
  std::string_view key;         ///< Exact instance label.
  Modulation::State modulation; ///< Source clock.
};

/** @brief COLOR-to-COLOR ordered modulation. */
struct ModulateColorV1 : ValueStateModel<ModulationClockState> {
  static constexpr const char *ID = "color.modulate.v1";
  static constexpr const char *NAME = "Modulation";
  using Input = ColorSample;
  using Output = ColorSample;
  using Params = ModulationParams;
  /// Frame-bound source and mechanic for one ordered modulation layer.
  struct Prepared {
    const Modulation::Prepared *current; ///< Spatial source for this endpoint.
    const ModulationMorph *morph;        ///< Authored source transition.
    Pattern::SourceKind source;          ///< Selected live source.
    ColorModulation::Params mechanic;    ///< Live color mechanic.
    bool enabled;                        ///< Enables the live layer.
  };
  static constexpr bool APPROXIMATE = true;
  static constexpr ApproximationOracleId ORACLE =
      ApproximationOracleId::HUE_ROTATION_AND_NOISE_LUTS;
  static constexpr auto METRICS = Color::MODULATION_LUT_METRICS;
  static void init(State &state, InstanceId id) { state.key = id.instance; }
  /** @brief Exact instance label of the modulation source.
   * @param state Instance state.
   * @return Source key. */
  static std::string_view modulation_key(const State &state) {
    return state.key;
  }
  /** @brief Copies the source clock and binds its destination instance.
   * @param dst Destination state.
   * @param src Source state.
   * @param id Destination instance identity.
   * @return Successful migration status. */
  static Status migrate(State &dst, const State &src, InstanceId id) {
    dst = src;
    dst.key = id.instance;
    return Status::OK;
  }
  static void advance(State &state, const Params &params) {
    Modulation::advance(state.modulation, params.modulation);
  }
  /** @brief Checks modulation configuration admission.
   * @param params Modulation controls.
   * @return Null when admitted, otherwise a diagnostic. */
  static const char *validate(const Params &params) {
    return Modulation::valid(params.modulation)
               ? nullptr
               : Modulation::INVALID_CONFIGURATION;
  }
  /// Admission rule for interpolation between source recipes.
  static constexpr const char *ADMISSIBILITY_CONVEXITY =
      "Source recipes hold endpoint topology; mechanic strength interpolates within matching topology.";
  /** @brief Tests whether a field change keeps one evaluation at the
   *        column-sampled parameters.
   * @param field Parameter field index.
   * @return True for every modulation field. */
  static constexpr bool temporal_hold_field(uint16_t field) {
    return Params::temporal_hold_field(field);
  }
  static Prepared prepare(const FrameContext &ctx, const Params &params,
                          const State &state) {
    const auto *source = Modulation::find_endpoint(ctx.modulations, state.key);
    HS_CHECK(source ||
                 params.modulation.source ==
                     Pattern::SourceKind::DISPLACEMENT ||
                 !params.modulation.enabled ||
                 params.modulation.mechanic.amount == 0.0f,
             "missing modulation source endpoint");
    return {source, ctx.modulation_morph(state.key), params.modulation.source,
            params.modulation.mechanic, params.modulation.enabled};
  }
  static ColorSample run(const ColorSample &input, const FrameContext &,
                         const Params &, const Prepared &prepared) {
    if (!prepared.morph)
      return Color::apply_modulation<false>(
          input, {prepared.current, prepared.current, prepared.source,
                  prepared.mechanic, prepared.enabled});
    const auto &morph = *prepared.morph;
    const auto &spatial = morph.from_spatial ? morph.from : morph.to;
    const auto &path = morph.from_spatial ? morph.to : morph.from;
    auto result = input;
    if (morph.mix == (morph.from_spatial ? 1.0f : 0.0f)) {
      Color::apply_mechanic_scalar(result, input.field.path_length, path);
      return result;
    }
    const float spatial_sample = Modulation::sample(
        *prepared.current, Pattern::SphereDirection::admit(input.field.sphere));
    if (morph.mix == (morph.from_spatial ? 0.0f : 1.0f)) {
      Color::apply_mechanic_scalar(result, spatial_sample, spatial);
      return result;
    }
    const Color::PathModulationMix mix{spatial.amount, path.amount, morph.mix,
                                       !morph.from_spatial};
    const float scalar =
        mix.sample(morph.from.kind, spatial_sample, input.field.path_length);
    Color::apply_mechanic_scalar(result, scalar, {morph.from.kind, 1.0f});
    return result;
  }
};

} // namespace Op
} // namespace Interp
} // namespace Pullback
#endif
