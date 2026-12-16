/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * LICENSE: ALL RIGHTS RESERVED. No redistribution or use without explicit
 * permission.
 */
#pragma once

/**
 * @file KaleidoscopeSmooth.h
 * @brief Composed pullback effect:
 *        mirrored grids folded through a dodecahedral lens.
 */

#include "core/platform/effect_identity.h"
#include <array>
#include <string_view>

#include "core/render/pullback/composed_effect.h"

namespace hs_test {
template <typename FX> struct ComposedWhiteBox;
} // namespace hs_test

/** @brief Stage spec for `KaleidoscopeSmooth`. */
struct KaleidoscopeSmoothSpec : Pullback::Spec {
  /// Samples animation continuously across each two-arm half-turn.
  static constexpr auto TEMPORAL = Pullback::TemporalPolicy::phase();
  /** @brief Folder title for a pipeline group.
   *  @param group Stable group name.
   *  @return Displayed title, or nullptr for the default title. */
  static constexpr const char *parameter_group_title(std::string_view group) {
    if (group == "Projection Frame")
      return "Spin + Wander";
    if (group == "Projection")
      return "Stereographic";
    if (group == "Planar Warp 2")
      return "Mirror + Affine";
    if (group == "Function")
      return "Grid";
    if (group == "Colorize")
      return "Generated Analogous";
    return nullptr;
  }

  static constexpr PaletteHarmony HARMONY = PaletteHarmony::ANALOGOUS;
  static constexpr auto PROJECTION_MOTION =
      Pullback::ProjectionMotion::ANIMATED;
  /**
   * @brief Stage chain: camera rotation, dodecahedral kaleidoscope lens, stereographic projection, mirror warp, affine warp, grid source, generated palette,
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
                  Pullback::KaleidoscopeSymmetry::DODECAHEDRAL>,
              B>::Type>,
          Pullback::Stage::Project<typename Pullback::ProjectionPolicyFor<
              Pullback::ProjectionKind::STEREOGRAPHIC, B>::Type>>,
      Pullback::Stage::Warp<typename Pullback::WarpPolicyFor<
          Pullback::MirrorParams, B, "inner_warp", false>::Type>,
      Pullback::Stage::Warp<typename Pullback::WarpPolicyFor<
          Pullback::AffineParams, B, "affine", false,
          Pullback::AffineForm::ROTATES>::Type>,
      Pullback::Stage::Sample<
          typename Pullback::SourcePolicyFor<Pullback::GridSourceParams,
                                             B>::Type,
          Pullback::Weight::Projection,
          typename Pullback::CoveragePolicyFor<
              Pullback::ProjectionCoverageMode::WEIGHT_SQUARED, B, void>::Type>,
      Pullback::Stage::Colorize<
          Pullback::Color::GeneratedPalette<Pullback::ColorProvider<
              B, Pullback::Color::BrightnessEnvelope::NONE>>>,
      Pullback::Stage::Modulate<
          Pullback::Color::Modulate<Pullback::ModulationProvider<
              B, "modulation", Pattern::SourceKind::NOISE,
              Pattern::Evaluation::BAKED_CUBE>>>>;
};
/// Parameter block derived from `KaleidoscopeSmoothSpec`.
using KaleidoscopeSmoothParams = Pullback::ParamsFor<KaleidoscopeSmoothSpec>;

/**
 * @brief Mirrored grids folded through a dodecahedral stereographic lens.
 * @details The dodecahedral fold is the Lens stage and the mirror tiling is
 * the inner planar warp.
 * @tparam W Canvas width in pixels.
 * @tparam H Canvas height in pixels.
 */
template <int W, int H>
class KaleidoscopeSmooth
    : public Pullback::ComposedEffect<W, H, KaleidoscopeSmooth<W, H>,
                                      KaleidoscopeSmoothSpec> {
  friend struct ::hs_test::ComposedWhiteBox<KaleidoscopeSmooth<W, H>>;

public:
  using Params = KaleidoscopeSmoothParams; ///< Live parameter struct.
  // Generated identity: scripts/generate_composed_presets.mjs
  // clang-format off
  /// Machine/display identity and compatibility keys.
  static constexpr hs::EffectIdentity EFFECT_IDENTITY = hs::effect_identities::KaleidoscopeSmooth::VALUE;
  /// Canonical machine ID; equals the shader document's effect_id.
  static constexpr std::string_view EFFECT_ID = EFFECT_IDENTITY.machine_id;
  /// SHA-256 hex of the shader document's parameter descriptor.
  static constexpr std::string_view DESCRIPTOR_DIGEST = "3463793d9ef53f150002749ab6c30c705914f024276e5640994d74521f3d168c";
  /// SHA-256 hex of the shader document's preset bank.
  static constexpr std::string_view PRESET_BANK_DIGEST = "7fca138d0d1a5179e61501c3b7418ac311156ffa07c9c357923a2c373b41ba74";
  /// Preset identities, indexed by preset number.
  static constexpr std::array<std::string_view, 4> PRESET_IDS{
      "coupled-grid",
      "direct-grid",
      "double-map",
      "stretched-grid"
  };
  /// Frames each preset holds before advancing.
  static constexpr uint16_t PRESET_DWELL_FRAMES = 600;
  // clang-format on
  // End generated identity.
  /// Params layout version; snapshots tagged with another are rejected.
  static constexpr uint32_t PARAMETER_SCHEMA_VERSION = 10;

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
    value.template get<"affine">().rotation_rate = 1.7279999f;
    value.template get<"affine">().scale_x = 1.0f;
    value.template get<"affine">().scale_y = 1.0f;
    value.template get<"affine">().shear = 0.0f;
    value.template get<"affine">().speed = 0.015625f;
    value.template get<"affine">().translation_x = 0.0f;
    value.template get<"affine">().translation_y = 0.0f;
    value.template get<"projection">().camera_wander = 1.0f;
    value.template get<"color">().mapping_frequency = 1.0f;
    value.template get<"color">().mapping_phase = 0.0f;
    value.template get<"color">().palette_chroma = 1.0f;
    value.template get<"color">().palette_mapping = Pullback::Color::PaletteMapping::CUP;
    value.template get<"color">().phase_oscillation_depth = 0.0f;
    value.template get<"color">().phase_oscillation_speed = 0.0f;
    value.template get<"color">().opacity_high = 1.0f;
    value.template get<"color">().opacity_low = 1.0f;
    value.template get<"modulation">().modulation.mechanic.amount = 0.366f;
    value.template get<"modulation">().modulation.enabled = true;
    value.template get<"modulation">().modulation.evaluation = Pattern::Evaluation::BAKED_CUBE;
    value.template get<"modulation">().modulation.mechanic.kind = ColorModulation::Mechanic::HUE_ROTATION;
    value.template get<"modulation">().modulation.source = Pattern::SourceKind::NOISE;
    value.template get<"modulation">().modulation.noise.scale = 1.4721563f;
    value.template get<"modulation">().modulation.noise.speed = 0.0f;
    value.template get<"projection">().spin_rate = 0.0f;
    value.template get<"projection">().wander = 1.0f;
    value.template get<"projection">().singularity_fade = 3.432f;
    value.template get<"source">().complexity = 0.513f;
    value.template get<"source">().pattern_freq = 2.8263f;
    value.template get<"source">().pattern_mix = 0.0f;
    value.template get<"source">().speed = 0.0f;
    value.template get<"inner_warp">().cell_x = 1.0f;
    value.template get<"inner_warp">().cell_y = 0.99770314f;
    value.template get<"inner_warp">().offset_x = 0.0f;
    value.template get<"inner_warp">().offset_y = 0.0f;
    value.template get<"inner_warp">().rotation = 0.0f;
    value.template get<"inner_warp">().speed = 0.00013f;
    return value;
  }

  /**
   * @brief The preset at index in PRESET_IDS and how it departs.
   * @param index Preset number; an index past the last yields preset 0.
   * @return The preset's parameters and departure segue.
   */
  HS_FLASH_MEMBER static constexpr PresetEntry<Params> preset(size_t index) {
    Params value = initial_params();
    if (index == 1) {
      value.template get<"source">().complexity = 3.0f;
      value.template get<"source">().pattern_mix = 1.0f;
    }
    if (index == 2) {
      value.template get<"color">().mapping_frequency = 2.0f;
      value.template get<"projection">().wander = 0.165f;
      value.template get<"source">().complexity = 3.0f;
      value.template get<"source">().pattern_freq = 3.9407f;
      value.template get<"source">().pattern_mix = 1.0f;
    }
    if (index == 3) {
      value.template get<"color">().mapping_frequency = 1.558f;
      value.template get<"projection">().wander = 0.165f;
      value.template get<"source">().complexity = 3.0f;
      value.template get<"source">().pattern_freq = 2.9059f;
      value.template get<"source">().pattern_mix = 1.0f;
      value.template get<"inner_warp">().cell_x = 0.22321875f;
      value.template get<"inner_warp">().cell_y = 5.085703f;
      value.template get<"inner_warp">().rotation = 3.455752f;
      value.template get<"inner_warp">().speed = 0.0027299998f;
    }
    return {value, Segue::Preset::Lerp{480, math::ease_in_out_sin}};
  }
  // clang-format on
  // End generated params.

  /** @brief Explicit choreography customization bindings.
   * @return Type-only hook list. */
  static consteval auto choreography_hooks() {
    return Pullback::ComposedEffect<
               W, H, KaleidoscopeSmooth<W, H>,
               KaleidoscopeSmoothSpec>::choreography_hooks()
        .template extend<
            KaleidoscopeSmooth,
            Control::HookBinding<Control::ChoreographyHook::INITIAL_PARAMS,
                                 &KaleidoscopeSmooth::initial_params>,
            Control::HookBinding<Control::ChoreographyHook::PRESET_ROW,
                                 &KaleidoscopeSmooth::preset>>();
  }
};
