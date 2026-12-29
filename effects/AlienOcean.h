/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * LICENSE: ALL RIGHTS RESERVED. No redistribution or use without explicit
 * permission.
 */
#pragma once

/**
 * @file AlienOcean.h
 * @brief Composed pullback effect:
 *        a broad folded grid with slow mirrored drift.
 */

#include "core/platform/effect_identity.h"
#include <array>
#include <string_view>

#include "core/render/pullback/composed_effect.h"

/** @brief Pullback stage spec for `AlienOcean`. */
struct AlienOceanSpec : Pullback::Spec {
  /// Samples animation continuously across each two-arm half-turn.
  static constexpr auto TEMPORAL = Pullback::TemporalPolicy::phase();
  static constexpr PaletteHarmony HARMONY = PaletteHarmony::TRIADIC;
  static constexpr auto PROJECTION_MOTION = Pullback::ProjectionMotion::STATIC;
  /** @brief Folder title for a pipeline group.
   * @param group Stable group name.
   * @return Displayed title, or nullptr for the default title. */
  static constexpr const char *parameter_group_title(std::string_view group) {
    return group == "Planar Warp 1" ? "Mirror" : nullptr;
  }
  /**
   * @brief Stage chain: camera rotation, kaleidoscope lens, projection, mirror
   *  warp, affine warp, edge-valued grid source, generated palette,
   *  noise hue modulation.
   * @tparam B The effect's Binding.
   */
  template <typename B>
  using Pipeline = Pullback::Pipeline<
      B, Pullback::Stage::Rotate<Pullback::OuterCameraProvider<B>>,
      Pullback::Stage::Placed<
          Pullback::CodeEmission::INLINE_ONLY,
          Pullback::Stage::Lens<typename Pullback::LensPolicyFor<
              Pullback::FixedKaleidoscopeParams<
                  Pullback::KaleidoscopeSymmetry::AZIMUTHAL>,
              B>::Type>,
          Pullback::Stage::Project<typename Pullback::ProjectionPolicyFor<
              Pullback::ProjectionKind::GNOMONIC_FOLDED, B>::Type>>,
      Pullback::Stage::Warp<typename Pullback::WarpPolicyFor<
          Pullback::MirrorParams, B, "outer_warp", false>::Type>,
      Pullback::Stage::Warp<typename Pullback::WarpPolicyFor<
          Pullback::AffineParams, B, "affine", false,
          Pullback::AffineForm::TRANSLATES>::Type>,
      Pullback::Stage::Sample<typename Pullback::SourcePolicyFor<
                                  Pullback::GridSourceParams, B>::Type,
                              Pullback::Weight::Projection,
                              typename Pullback::CoveragePolicyFor<
                                  Pullback::ProjectionCoverageMode::EDGE_FADE,
                                  B, Pullback::EdgeValueParams>::Type>,
      Pullback::Stage::Colorize<
          Pullback::Color::GeneratedPalette<Pullback::ColorProvider<
              B, Pullback::Color::BrightnessEnvelope::NONE>>>,
      Pullback::Stage::Modulate<
          Pullback::Color::Modulate<Pullback::ModulationProvider<
              B, "modulation", Pattern::SourceKind::NOISE,
              Pattern::Evaluation::BAKED_CUBE>>>>;
};
/// Parameter block derived from `AlienOceanSpec`.
using AlienOceanParams = Pullback::ParamsFor<AlienOceanSpec>;

/**
 * @brief A broad folded grid with slow mirrored drift.
 * @tparam W Canvas width in pixels.
 * @tparam H Canvas height in pixels.
 */
template <int W, int H>
class AlienOcean
    : public Pullback::ComposedEffect<W, H, AlienOcean<W, H>, AlienOceanSpec> {

public:
  /// Parameter block derived from `AlienOceanSpec`.
  using Params = AlienOceanParams;
  // Generated identity: scripts/generate_composed_presets.mjs
  // clang-format off
  /// Machine/display identity and compatibility keys.
  static constexpr hs::EffectIdentity EFFECT_IDENTITY = hs::effect_identities::AlienOcean::VALUE;
  /// Canonical machine ID; equals the shader document's effect_id.
  static constexpr std::string_view EFFECT_ID = EFFECT_IDENTITY.machine_id;
  /// SHA-256 hex of the shader document's parameter descriptor.
  static constexpr std::string_view DESCRIPTOR_DIGEST = "0e01f9b4d45fbf098d55ee7911951558a7904e404120f4a853f475212fd6dac1";
  /// SHA-256 hex of the shader document's preset bank.
  static constexpr std::string_view PRESET_BANK_DIGEST = "2963e2915be148500b620efd42d6e7a1178af7a38bb7a52bba365f85ce66fb23";
  /// Preset identities, indexed by preset number.
  static constexpr std::array<std::string_view, 1> PRESET_IDS{
      "folded-grid"
  };
  /// Frames each preset holds before advancing.
  static constexpr uint16_t PRESET_DWELL_FRAMES = 600;
  // clang-format on
  // End generated identity.
  /// Snapshot schema version; changes with the `Params` layout.
  static constexpr uint32_t PARAMETER_SCHEMA_VERSION = 8;
  // Generated params: scripts/generate_composed_presets.mjs
  // clang-format off
  /**
   * @brief Parameters of the first preset; every preset varies from them.
   * @return The preset-0 `Params`.
   */
  static constexpr Params initial_params() {
    Params value;
    value.template get<"affine">().lattice_period = 1.0f;
    value.template get<"affine">().repeat_cells = 1.0f;
    value.template get<"affine">().rotation_rate = 0.0f;
    value.template get<"affine">().scale_x = 1.0f;
    value.template get<"affine">().scale_y = 1.0f;
    value.template get<"affine">().shear = 0.0f;
    value.template get<"affine">().speed = 0.018700706f;
    value.template get<"affine">().translation_x = -2.0f;
    value.template get<"affine">().translation_y = 2.0f;
    value.template get<"projection">().camera_wander = 1.0f;
    value.template get<"color">().mapping_frequency = 1.0f;
    value.template get<"color">().mapping_phase = 0.0f;
    value.template get<"color">().palette_chroma = 0.4f;
    value.template get<"color">().palette_mapping = Pullback::Color::PaletteMapping::LINEAR;
    value.template get<"color">().phase_oscillation_depth = 0.0f;
    value.template get<"color">().phase_oscillation_speed = 0.0f;
    value.template get<"color">().opacity_high = 1.0f;
    value.template get<"color">().opacity_low = 1.0f;
    value.template get<"modulation">().modulation.mechanic.amount = 0.424f;
    value.template get<"modulation">().modulation.enabled = true;
    value.template get<"modulation">().modulation.evaluation = Pattern::Evaluation::BAKED_CUBE;
    value.template get<"modulation">().modulation.mechanic.kind = ColorModulation::Mechanic::HUE_ROTATION;
    value.template get<"modulation">().modulation.source = Pattern::SourceKind::NOISE;
    value.template get<"modulation">().modulation.noise.scale = 2.2033439f;
    value.template get<"modulation">().modulation.noise.speed = 0.0f;
    value.template get<"projection">().singularity_fade = 1.4f;
    value.template get<"source">().complexity = 0.0f;
    value.template get<"value">().edge_width = 0.5f;
    value.template get<"source">().pattern_freq = 3.565f;
    value.template get<"source">().pattern_mix = 1.0f;
    value.template get<"source">().speed = 0.0f;
    value.template get<"outer_warp">().cell_x = 5.381125f;
    value.template get<"outer_warp">().cell_y = 1.0f;
    value.template get<"outer_warp">().offset_x = 1.344f;
    value.template get<"outer_warp">().offset_y = -1.456f;
    value.template get<"outer_warp">().rotation = 0.29530972f;
    value.template get<"outer_warp">().speed = 0.0f;
    return value;
  }
  // clang-format on
  // End generated params.

  /** @brief Explicit choreography customization bindings.
   * @return Type-only hook list. */
  static consteval auto choreography_hooks() {
    return Pullback::ComposedEffect<W, H, AlienOcean<W, H>,
                                    AlienOceanSpec>::choreography_hooks()
        .template extend<
            AlienOcean,
            Control::HookBinding<Control::ChoreographyHook::INITIAL_PARAMS,
                                 &AlienOcean::initial_params>>();
  }
};
