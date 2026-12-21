/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * LICENSE: ALL RIGHTS RESERVED. No redistribution or use without explicit
 * permission.
 */
#pragma once

/**
 * @file MobiusGrid.h
 * @brief Composed pullback effect:
 *        an animated Mobius lens over a mirrored twin wave.
 */

#include "core/platform/effect_identity.h"
#include <array>
#include <string_view>

#include "core/render/pullback/composed_effect.h"

/** @brief Stage spec for `MobiusGrid`. */
struct MobiusGridSpec : Pullback::Spec {
  static constexpr PaletteHarmony HARMONY = PaletteHarmony::COMPLEMENTARY;
  static constexpr auto PROJECTION_MOTION =
      Pullback::ProjectionMotion::ANIMATED_TILTED;
  /// Samples animation continuously across each two-arm half-turn.
  static constexpr auto TEMPORAL =
      Pullback::TemporalPolicy::phase(Pullback::PaletteCache::LAB);
  /** @brief Folder title for a pipeline group.
   * @param group Stable group name.
   * @return Displayed title, or nullptr for the default title. */
  static constexpr const char *parameter_group_title(std::string_view group) {
    return group == "Planar Warp 2" ? "Mirror" : nullptr;
  }
  /**
   * @brief Stage chain: camera rotation, Mobius lens, stereographic
   * projection, mirror warp, twin-wave source, generated palette,
   * displacement hue modulation.
   * @tparam B The effect's Binding.
   */
  template <typename B>
  using Pipeline = Pullback::Pipeline<
      B, Pullback::Stage::Rotate<Pullback::OuterCameraProvider<B>>,
      Pullback::Stage::Placed<
          Pullback::CodeEmission::INLINE_ONLY,
          Pullback::Stage::Lens<typename Pullback::LensPolicyFor<
              Pullback::MobiusGeneratorParams, B>::Type>,
          Pullback::Stage::Project<typename Pullback::ProjectionPolicyFor<
              Pullback::ProjectionKind::STEREOGRAPHIC, B>::Type>>,
      Pullback::Stage::Warp<typename Pullback::WarpPolicyFor<
          Pullback::MirrorParams, B, "inner_warp", true>::Type>,
      Pullback::Stage::Sample<
          typename Pullback::SourcePolicyFor<Pullback::TwinWaveSourceParams,
                                             B>::Type,
          Pullback::Weight::Projection,
          typename Pullback::CoveragePolicyFor<
              Pullback::ProjectionCoverageMode::WEIGHT_SQUARED, B, void>::Type>,
      Pullback::Stage::Colorize<
          Pullback::Color::GeneratedPalette<Pullback::ColorProvider<
              B, Pullback::Color::BrightnessEnvelope::CUP>>>,
      Pullback::Stage::Modulate<
          Pullback::Color::Modulate<Pullback::ModulationProvider<
              B, "displacement", Pattern::SourceKind::DISPLACEMENT,
              Pattern::Evaluation::DIRECT>>>>;
};
/// Parameter block derived from `MobiusGridSpec`.
using MobiusGridParams = Pullback::ParamsFor<MobiusGridSpec>;

/**
 * @brief A continuously animated Mobius lens over a mirrored twin wave.
 * @tparam W Canvas width in pixels.
 * @tparam H Canvas height in pixels.
 */
template <int W, int H>
class MobiusGrid
    : public Pullback::ComposedEffect<W, H, MobiusGrid<W, H>, MobiusGridSpec> {

public:
  using Params = MobiusGridParams; ///< Live parameter struct.
  // Generated identity: scripts/generate_composed_presets.mjs
  // clang-format off
  /// Machine/display identity and compatibility keys.
  static constexpr hs::EffectIdentity EFFECT_IDENTITY = hs::effect_identities::MobiusGrid::VALUE;
  /// Canonical machine ID; equals the shader document's effect_id.
  static constexpr std::string_view EFFECT_ID = EFFECT_IDENTITY.machine_id;
  /// SHA-256 hex of the shader document's parameter descriptor.
  static constexpr std::string_view DESCRIPTOR_DIGEST = "9f696072be65f4d967c4438246e4336b7d849a968a2a1503fd045cc23f125f57";
  /// SHA-256 hex of the shader document's preset bank.
  static constexpr std::string_view PRESET_BANK_DIGEST = "b024e865861ac012a128c205d1f5a04fb7112967a251b2c688ad25d03bde8726";
  /// Preset identities, indexed by preset number.
  static constexpr std::array<std::string_view, 2> PRESET_IDS{
      "mobius-grid",
      "mobius-grid-2"
  };
  /// Frames each preset holds before advancing.
  static constexpr uint16_t PRESET_DWELL_FRAMES = 600;
  // clang-format on
  // End generated identity.
  /// Params layout version; snapshots tagged with another are rejected.
  static constexpr uint32_t PARAMETER_SCHEMA_VERSION = 8;
  /// Frames per circular lens warp cycle.
  static constexpr int LENS_PERIOD_FRAMES = 160;
  /// Horizontal phase generator multiplier for the lens.
  static constexpr float LENS_PHASE_SCALE = 1.0f / 0.416f;

  // Generated params: scripts/generate_composed_presets.mjs
  // clang-format off
  /**
   * @brief Parameters of the first preset; every preset varies from them.
   * @return The preset-0 `Params`.
   */
  static constexpr Params initial_params() {
    Params value;
    value.template get<"projection">().camera_wander = 1.0f;
    value.template get<"color">().brightness_bottom = 0.0f;
    value.template get<"color">().brightness_top = 1.0f;
    value.template get<"color">().mapping_frequency = 1.0f;
    value.template get<"color">().mapping_phase = 0.0f;
    value.template get<"color">().palette_chroma = 0.398f;
    value.template get<"color">().palette_mapping = Pullback::Color::PaletteMapping::LINEAR;
    value.template get<"color">().phase_oscillation_depth = 0.0f;
    value.template get<"color">().phase_oscillation_speed = 0.0f;
    value.template get<"color">().opacity_high = 1.0f;
    value.template get<"color">().opacity_low = 1.0f;
    value.template get<"displacement">().modulation.mechanic.amount = 0.312f;
    value.template get<"displacement">().modulation.enabled = true;
    value.template get<"displacement">().modulation.evaluation = Pattern::Evaluation::DIRECT;
    value.template get<"displacement">().modulation.mechanic.kind = ColorModulation::Mechanic::HUE_ROTATION;
    value.template get<"displacement">().modulation.source = Pattern::SourceKind::DISPLACEMENT;
    value.template get<"lens">().push_x = 0.007910899f;
    value.template get<"lens">().push_y = 0.45477402f;
    value.template get<"lens">().push_z = -0.6686195f;
    value.template get<"lens">().spin_x = 0.6686195f;
    value.template get<"lens">().spin_y = -2.8652654f;
    value.template get<"lens">().spin_z = 0.007910899f;
    value.template get<"projection">().spin_rate = 0.0f;
    value.template get<"projection">().wander = 1.0f;
    value.template get<"projection">().singularity_fade = 2.102f;
    value.template get<"source">().angle_rate = 0.027f;
    value.template get<"source">().secondary_rate = 0.8f;
    value.template get<"source">().pattern_freq = 10.158f;
    value.template get<"source">().speed = 0.245f;
    value.template get<"inner_warp">().cell_x = 1.0f;
    value.template get<"inner_warp">().cell_y = 1.0f;
    value.template get<"inner_warp">().offset_x = 0.0f;
    value.template get<"inner_warp">().offset_y = 0.0f;
    value.template get<"inner_warp">().rotation = 0.0f;
    value.template get<"inner_warp">().speed = 0.0f;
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
      value.template get<"inner_warp">().cell_x = 0.2791094f;
      value.template get<"inner_warp">().cell_y = 6.810328f;
      value.template get<"inner_warp">().speed = 0.005875f;
    }
    return {value, Segue::Preset::Lerp{480, math::ease_in_out_sin}};
  }
  // clang-format on
  // End generated params.

  /** @brief Starts the circular Mobius lens warp. */
  HS_FLASH_MEMBER void after_composed_init() {
    this->start_lens_phase(LENS_PHASE_SCALE, LENS_PERIOD_FRAMES);
  }

  /** @brief Explicit choreography customization bindings.
   * @return Type-only hook list. */
  static consteval auto choreography_hooks() {
    return Pullback::ComposedEffect<W, H, MobiusGrid<W, H>,
                                    MobiusGridSpec>::choreography_hooks()
        .template extend<
            MobiusGrid,
            Control::HookBinding<Control::ChoreographyHook::INITIAL_PARAMS,
                                 &MobiusGrid::initial_params>,
            Control::HookBinding<Control::ChoreographyHook::PRESET_ROW,
                                 &MobiusGrid::preset>,
            Control::HookBinding<Control::ChoreographyHook::AFTER_COMPOSED_INIT,
                                 &MobiusGrid::after_composed_init>>();
  }
};
