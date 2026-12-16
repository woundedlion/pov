/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * LICENSE: ALL RIGHTS RESERVED. No redistribution or use without explicit
 * permission.
 */
#pragma once

/** @file Knotwork.h
 * @brief Interwoven spherical knotwork ribbons across Platonic, Archimedean and Catalan solids.
 */

#include "core/platform/effect_identity.h"
#include "core/render/pullback/composed_effect.h"

#include <array>
#include <string_view>

/** @brief Authored stages for Knotwork. */
struct KnotworkSpec : Pullback::Spec {
  /// Uses the authored node identities.
  static constexpr bool AUTHORED_TOPOLOGY = true;
  /// Reads the gamut table from flash, leaving RAM for the knotwork stores.
  static constexpr bool CACHE_FULL_GAMUT_LUT = false;
  /// Factors the leading sphere rotation into column bases.
  static constexpr bool FACTORED_SPHERE_COLUMNS = true;
  static constexpr auto TEMPORAL =
      Pullback::TemporalPolicy::phase(Pullback::PaletteCache::NONE);

  /** @brief Rotates and samples interwoven spherical knotwork ribbons.
   * @tparam B Resource binding for the effect. */
  template <typename B>
  using Pipeline = Pullback::Pipeline<
      B, Pullback::Stage::Rotate<Pullback::RotationProvider<B, "rotate">>,
      Pullback::Stage::SampleSphere<typename Pullback::SourcePolicyFor<
          Pullback::Source::SphericalKnotworkSourceParams, B>::Type>,
      Pullback::Stage::Transfer<Pullback::Transfer::FragmentCoordinate<
          Pullback::FragmentCoordinateProvider<B, "coordinate">>>,
      Pullback::Stage::Colorize<
          Pullback::Color::GeneratedPalette<Pullback::AuthoredColorProvider<
              B, Pullback::Color::BrightnessEnvelope::NONE>>>>;
};

/// Authored controls for the Knotwork pipeline.
using KnotworkParams = Pullback::ParamsFor<KnotworkSpec>;

/** @brief Interwoven spherical knotwork ribbons across Platonic, Archimedean and Catalan solids.
 * @tparam W Canvas width.
 * @tparam H Canvas height.
 */
template <int W, int H>
class Knotwork
    : public Pullback::ComposedEffect<W, H, Knotwork<W, H>, KnotworkSpec> {
public:
  /// Parameter state stored by the effect.
  using Params = KnotworkParams;

  // Generated identity: scripts/generate_composed_presets.mjs
  // clang-format off
  /// Machine/display identity and compatibility keys.
  static constexpr hs::EffectIdentity EFFECT_IDENTITY = hs::effect_identities::Knotwork::VALUE;
  /// Canonical machine ID; equals the shader document's effect_id.
  static constexpr std::string_view EFFECT_ID = EFFECT_IDENTITY.machine_id;
  /// SHA-256 hex of the shader document's parameter descriptor.
  static constexpr std::string_view DESCRIPTOR_DIGEST = "74c67ff94f6e7f85f43e1f14cd9d19bcfe11d9763818144aa78d3e6121190890";
  /// SHA-256 hex of the shader document's preset bank.
  static constexpr std::string_view PRESET_BANK_DIGEST = "3ed0088d1469bf46284b54ec3a846b83c6e4e77eac4547483ee9f262c574af44";
  /// Preset identities, indexed by preset number.
  static constexpr std::array<std::string_view, 11> PRESET_IDS{
      "icosa-gothic",
      "trunctet-roundover",
      "dodeca-gothic",
      "truncoct-girih",
      "icosidodec-gothic",
      "dodeca-baroque",
      "woven-snub-gothic",
      "woven-trunccubo-lobed",
      "woven-icosa-lobed",
      "woven-icosa-triskele",
      "woven-trunccubo-triskele"
  };
  /// Hold durations in generated preset order.
  static constexpr std::array<uint16_t, 11> PRESET_DWELLS{
      320, 320, 320, 320, 320, 320, 600, 600, 600, 600, 600
  };
  /// Initial preset hold duration.
  static constexpr uint16_t PRESET_DWELL_FRAMES = PRESET_DWELLS[0];
  /** @brief Authored instance label of a native resource.
   * @param resource Native resource key.
   * @return Descriptor instance label. */
  static constexpr std::string_view authored_instance(std::string_view resource) {
    if (resource == "source") return "sample";
    if (resource == "color") return "colorize";
    return resource;
  }
  // clang-format on
  // End generated identity.
  /// Snapshot schema version for the current parameter layout.
  static constexpr uint32_t PARAMETER_SCHEMA_VERSION = 8;

  // Generated params: scripts/generate_composed_presets.mjs
  // clang-format off
  /**
   * @brief Parameters of the first preset; every preset varies from them.
   * @return The preset-0 `Params`.
   */
  static constexpr Params initial_params() {
    Params value;
    value.template get<"color">().brightness_bottom = 0.0f;
    value.template get<"color">().brightness_envelope = Pullback::Color::BrightnessEnvelope::NONE;
    value.template get<"color">().brightness_top = 1.0f;
    value.template get<"color">().gradient_end_b = 1.0f;
    value.template get<"color">().gradient_end_g = 0.2f;
    value.template get<"color">().gradient_end_r = 0.1f;
    value.template get<"color">().gradient_middle_b = 0.4f;
    value.template get<"color">().gradient_middle_g = 1.0f;
    value.template get<"color">().gradient_middle_r = 0.1f;
    value.template get<"color">().gradient_start_b = 0.0f;
    value.template get<"color">().gradient_start_g = 0.15f;
    value.template get<"color">().gradient_start_r = 1.0f;
    value.template get<"color">().mapping_frequency = 1.0f;
    value.template get<"color">().mapping_gap = 0.0f;
    value.template get<"color">().mapping_phase = 0.0f;
    value.template get<"color">().palette_chroma = 0.62f;
    value.template get<"color">().palette_contrast = 0.75f;
    value.template get<"color">().palette_cycle_speed = 1.0f;
    value.template get<"color">().palette_diversity = 1.0f;
    value.template get<"color">().palette_harmony = 5;
    value.template get<"color">().palette_hue = 0.0f;
    value.template get<"color">().palette_lightness = 0.62f;
    value.template get<"color">().palette_lightness_curve = 0;
    value.template get<"color">().palette_lightness_range = 0.0f;
    value.template get<"color">().palette_mapping = Pullback::Color::PaletteMapping::LINEAR;
    value.template get<"color">().palette_mode = 0;
    value.template get<"color">().palette_mutation = 0.0f;
    value.template get<"color">().palette_name = 2;
    value.template get<"color">().palette_name_b = 19;
    value.template get<"color">().palette_spread = 0.07f;
    value.template get<"color">().palette_type = 2;
    value.template get<"color">().phase_motion = 0;
    value.template get<"color">().phase_oscillation_depth = 0.0f;
    value.template get<"color">().phase_oscillation_speed = 0.0f;
    value.template get<"color">().opacity_high = 1.0f;
    value.template get<"color">().opacity_low = 1.0f;
    value.template get<"coordinate">().read = 0;
    value.template get<"coordinate">().repeats = 1.0f;
    value.template get<"coordinate">().spacing = 0;
    value.template get<"rotate">().spin_speed = 0.0f;
    value.template get<"rotate">().wander = 1.0f;
    value.template get<"source">().border = 0.0f;
    value.template get<"source">().center = 1;
    value.template get<"source">().curve = 5;
    value.template get<"source">().identity = 0;
    value.template get<"source">().line_softness = 1.0f;
    value.template get<"source">().line_thickness = 0.090614036f;
    value.template get<"source">().middle_curve = 0;
    value.template get<"source">().middle_motif = 0;
    value.template get<"source">().motif = 5;
    value.template get<"source">().output = 0;
    value.template get<"source">().ports = 1;
    value.template get<"source">().profile = 0;
    value.template get<"source">().seed = 0.0f;
    value.template get<"source">().small_curve = 0;
    value.template get<"source">().small_motif = 0;
    value.template get<"source">().solid = 4;
    value.template get<"source">().symmetry = 0;
    value.template get<"source">().vertex = 0;
    value.template get<"source">().weave = 0.50584793f;
    return value;
  }

  /**
   * @brief The preset at index in PRESET_IDS and how it departs.
   * @param index Preset number; an index past the last yields preset 0.
   * @return The preset's parameters and departure segue.
   */
  HS_FLASH_MEMBER static constexpr PresetEntry<Params> preset(size_t index) {
    Params value = initial_params();
    Segue::Preset::Departure segue = Segue::Preset::Collapse{48, math::ease_linear};
    if (index == 1) {
      value.template get<"color">().mapping_gap = 0.1f;
      value.template get<"color">().palette_chroma = 0.776f;
      value.template get<"color">().palette_contrast = 1.0f;
      value.template get<"color">().palette_cycle_speed = 10.544f;
      value.template get<"color">().palette_mode = 3;
      value.template get<"color">().palette_type = 0;
      value.template get<"color">().phase_motion = 2;
      value.template get<"color">().phase_oscillation_speed = -0.0078799995f;
      value.template get<"coordinate">().read = 2;
      value.template get<"source">().curve = 11;
      value.template get<"source">().line_thickness = 0.05611f;
      value.template get<"source">().solid = 5;
    }
    if (index == 2) {
      value.template get<"color">().mapping_phase = 0.29239765f;
      value.template get<"color">().palette_chroma = 0.622807f;
      value.template get<"color">().palette_contrast = 1.0f;
      value.template get<"color">().palette_cycle_speed = 16.0f;
      value.template get<"color">().palette_mapping = Pullback::Color::PaletteMapping::BELL;
      value.template get<"color">().palette_mode = 3;
      value.template get<"color">().palette_name = 0;
      value.template get<"color">().palette_type = 0;
      value.template get<"color">().phase_motion = 2;
      value.template get<"color">().phase_oscillation_speed = 0.006900585f;
      value.template get<"coordinate">().read = 2;
      value.template get<"source">().line_thickness = 0.11f;
      value.template get<"source">().solid = 3;
      value.template get<"source">().weave = 0.7222222f;
    }
    if (index == 3) {
      value.template get<"color">().palette_chroma = 0.7f;
      value.template get<"color">().palette_contrast = 1.0f;
      value.template get<"color">().palette_cycle_speed = 16.0f;
      value.template get<"color">().palette_mapping = Pullback::Color::PaletteMapping::REVERSE;
      value.template get<"color">().palette_mode = 3;
      value.template get<"color">().palette_type = 0;
      value.template get<"color">().phase_motion = 2;
      value.template get<"color">().phase_oscillation_speed = 0.0078799995f;
      value.template get<"coordinate">().read = 1;
      value.template get<"source">().curve = 3;
      value.template get<"source">().line_thickness = 0.08509f;
      value.template get<"source">().solid = 8;
      value.template get<"source">().weave = 0.2134503f;
    }
    if (index == 4) {
      value.template get<"color">().mapping_phase = -1.0f;
      value.template get<"color">().palette_mapping = Pullback::Color::PaletteMapping::BELL;
      value.template get<"color">().palette_mode = 1;
      value.template get<"color">().palette_name = 0;
      value.template get<"color">().palette_type = 0;
      value.template get<"color">().phase_oscillation_depth = 1.0f;
      value.template get<"color">().phase_oscillation_speed = 0.0044444446f;
      value.template get<"source">().line_thickness = 0.07850877f;
      value.template get<"source">().motif = 7;
      value.template get<"source">().solid = 12;
      value.template get<"source">().weave = 0.62865496f;
    }
    if (index == 5) {
      value.template get<"color">().mapping_frequency = 5.8908653f;
      value.template get<"color">().mapping_phase = 0.15204678f;
      value.template get<"color">().palette_name = 14;
      value.template get<"color">().phase_motion = 2;
      value.template get<"color">().phase_oscillation_speed = 0.0071345028f;
      value.template get<"coordinate">().read = 1;
      value.template get<"source">().curve = 2;
      value.template get<"source">().line_thickness = 0.06236842f;
      value.template get<"source">().motif = 14;
      value.template get<"source">().solid = 3;
      value.template get<"source">().weave = 0.76900584f;
    }
    if (index == 6) {
      value.template get<"color">().mapping_gap = 0.116959065f;
      value.template get<"color">().mapping_phase = 0.29239765f;
      value.template get<"color">().palette_chroma = 0.82163745f;
      value.template get<"color">().palette_contrast = 1.0f;
      value.template get<"color">().palette_cycle_speed = 16.0f;
      value.template get<"color">().palette_mapping = Pullback::Color::PaletteMapping::REVERSE;
      value.template get<"color">().palette_mode = 3;
      value.template get<"color">().palette_name = 0;
      value.template get<"color">().palette_type = 0;
      value.template get<"color">().phase_motion = 2;
      value.template get<"color">().phase_oscillation_speed = 0.006900585f;
      value.template get<"coordinate">().read = 2;
      value.template get<"source">().center = 0;
      value.template get<"source">().line_thickness = 0.07043859f;
      value.template get<"source">().ports = 0;
      value.template get<"source">().solid = 17;
      value.template get<"source">().weave = 0.9736842f;
      segue = Segue::Preset::Fade{480, math::ease_in_out_sin};
    }
    if (index == 7) {
      value.template get<"color">().mapping_phase = 0.29239765f;
      value.template get<"color">().palette_chroma = 0.622807f;
      value.template get<"color">().palette_contrast = 1.0f;
      value.template get<"color">().palette_cycle_speed = 16.0f;
      value.template get<"color">().palette_mapping = Pullback::Color::PaletteMapping::BELL;
      value.template get<"color">().palette_mode = 3;
      value.template get<"color">().palette_name = 0;
      value.template get<"color">().palette_type = 0;
      value.template get<"color">().phase_motion = 2;
      value.template get<"color">().phase_oscillation_speed = 0.006900585f;
      value.template get<"coordinate">().read = 2;
      value.template get<"source">().center = 0;
      value.template get<"source">().curve = 9;
      value.template get<"source">().line_thickness = 0.10406433f;
      value.template get<"source">().ports = 0;
      value.template get<"source">().solid = 10;
      value.template get<"source">().weave = 0.9736842f;
      segue = Segue::Preset::Fade{480, math::ease_in_out_sin};
    }
    if (index == 8) {
      value.template get<"color">().mapping_phase = 0.29239765f;
      value.template get<"color">().palette_chroma = 0.622807f;
      value.template get<"color">().palette_contrast = 1.0f;
      value.template get<"color">().palette_cycle_speed = 16.0f;
      value.template get<"color">().palette_mapping = Pullback::Color::PaletteMapping::BELL;
      value.template get<"color">().palette_mode = 3;
      value.template get<"color">().palette_name = 0;
      value.template get<"color">().palette_type = 0;
      value.template get<"color">().phase_motion = 2;
      value.template get<"color">().phase_oscillation_speed = 0.006900585f;
      value.template get<"coordinate">().read = 2;
      value.template get<"source">().center = 0;
      value.template get<"source">().curve = 9;
      value.template get<"source">().line_thickness = 0.07447369f;
      value.template get<"source">().ports = 0;
      value.template get<"source">().weave = 0.9736842f;
      segue = Segue::Preset::Fade{480, math::ease_in_out_sin};
    }
    if (index == 9) {
      value.template get<"color">().mapping_phase = 0.29239765f;
      value.template get<"color">().palette_chroma = 0.622807f;
      value.template get<"color">().palette_contrast = 1.0f;
      value.template get<"color">().palette_cycle_speed = 16.0f;
      value.template get<"color">().palette_mapping = Pullback::Color::PaletteMapping::BELL;
      value.template get<"color">().palette_mode = 3;
      value.template get<"color">().palette_name = 0;
      value.template get<"color">().palette_type = 0;
      value.template get<"color">().phase_motion = 2;
      value.template get<"color">().phase_oscillation_speed = 0.006900585f;
      value.template get<"coordinate">().read = 2;
      value.template get<"source">().center = 0;
      value.template get<"source">().curve = 8;
      value.template get<"source">().line_thickness = 0.058333334f;
      value.template get<"source">().motif = 10;
      value.template get<"source">().ports = 0;
      value.template get<"source">().weave = 1.0f;
      segue = Segue::Preset::Fade{480, math::ease_in_out_sin};
    }
    if (index == 10) {
      value.template get<"color">().mapping_frequency = 3.0f;
      value.template get<"color">().mapping_gap = 0.116959065f;
      value.template get<"color">().mapping_phase = 0.29239765f;
      value.template get<"color">().palette_chroma = 0.622807f;
      value.template get<"color">().palette_contrast = 1.0f;
      value.template get<"color">().palette_cycle_speed = 16.0f;
      value.template get<"color">().palette_mapping = Pullback::Color::PaletteMapping::REVERSE;
      value.template get<"color">().palette_mode = 3;
      value.template get<"color">().palette_name = 0;
      value.template get<"color">().palette_type = 0;
      value.template get<"color">().phase_motion = 2;
      value.template get<"color">().phase_oscillation_speed = 0.006900585f;
      value.template get<"coordinate">().read = 1;
      value.template get<"source">().curve = 8;
      value.template get<"source">().line_thickness = 0.10944445f;
      value.template get<"source">().motif = 10;
      value.template get<"source">().ports = 0;
      value.template get<"source">().solid = 10;
      value.template get<"source">().weave = 0.0f;
      segue = Segue::Preset::Fade{480, math::ease_in_out_sin};
    }
    return {value, segue};
  }
  // clang-format on
  // End generated params.

  /** @brief Binds the authored preset bank.
   * @return Type-only hook list for preset initialization and lookup. */
  static consteval auto choreography_hooks() {
    return Pullback::ComposedEffect<W, H, Knotwork<W, H>,
                                    KnotworkSpec>::choreography_hooks()
        .template extend<
            Knotwork,
            Control::HookBinding<Control::ChoreographyHook::INITIAL_PARAMS,
                                 &Knotwork::initial_params>,
            Control::HookBinding<Control::ChoreographyHook::PRESET_ROW,
                                 &Knotwork::preset>>();
  }
};
