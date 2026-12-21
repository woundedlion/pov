/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * LICENSE: ALL RIGHTS RESERVED. No redistribution or use without explicit
 * permission.
 */
#pragma once

/** @file ElementalCircle.h
 * @brief Layered spherical noise, waves and color modulation.
 */

#include "core/platform/effect_identity.h"
#include "core/render/pullback/composed_effect.h"

#include <array>
#include <string_view>

/** @brief Authored stages for Elemental Circle. */
struct ElementalCircleSpec : Pullback::Spec {
  /// Uses the authored node identities.
  static constexpr bool AUTHORED_TOPOLOGY = true;
  /// Reads the gamut table from flash.
  static constexpr bool CACHE_FULL_GAMUT_LUT = false;
  /// Factors the leading rotation into the column basis.
  static constexpr bool FACTORED_SPHERE_COLUMNS = true;
  /// Keeps the outgoing noise and palette live during the reveal.
  static constexpr bool CIRCLE_DEPARTURES = true;
  static constexpr auto TEMPORAL = Pullback::TemporalPolicy::phase();

  /** @brief Rotates and displaces the sphere before sampling noise and color.
   * @tparam B Resource binding for the effect. */
  template <typename B>
  using Pipeline = Pullback::Pipeline<
      B, Pullback::Stage::Rotate<Pullback::RotationProvider<B, "rotate">>,
      Pullback::Stage::Displace<typename Pullback::SurfacePolicyFor<
          Pullback::SphereAnimation::BurstRippleParams, B, false,
          "displace">::Type>,
      Pullback::Stage::Displace<typename Pullback::SurfacePolicyFor<
          Pullback::AuthoredDirectSurfaceParams, B, false, "displace1">::Type>,
      Pullback::Stage::Displace<typename Pullback::SurfacePolicyFor<
          Pullback::RossbyHaurwitzParams, B, false, "displace2">::Type>,
      Pullback::Stage::SampleSphere<typename Pullback::SourcePolicyFor<
          Pullback::Source::SphericalNoiseSourceParams, B>::Type>,
      Pullback::Stage::Colorize<
          Pullback::Color::GeneratedPalette<Pullback::AuthoredColorProvider<
              B, Pullback::Color::BrightnessEnvelope::NONE>>>,
      Pullback::Stage::Modulate<
          Pullback::Color::Modulate<Pullback::ModulationProvider<
              B, "modulate", Pattern::SourceKind::NOISE,
              Pattern::Evaluation::BAKED_CUBE, true>>>,
      Pullback::Stage::Modulate<
          Pullback::Color::Modulate<Pullback::ModulationProvider<
              B, "modulate1", Pattern::SourceKind::NOISE,
              Pattern::Evaluation::BAKED_CUBE, true>>>,
      Pullback::Stage::Modulate<
          Pullback::Color::Modulate<Pullback::ModulationProvider<
              B, "modulate2", Pattern::SourceKind::NOISE,
              Pattern::Evaluation::BAKED_CUBE, true>>>>;
};

/** @brief Four moving spherical noise and color presets.
 * @tparam W Canvas width.
 * @tparam H Canvas height.
 */
template <int W, int H>
class ElementalCircle
    : public Pullback::ComposedEffect<W, H, ElementalCircle<W, H>,
                                      ElementalCircleSpec> {
public:
  /// Authored controls for the pipeline.
  using Params = Pullback::ParamsFor<ElementalCircleSpec>;

  // Generated identity: scripts/generate_composed_presets.mjs
  // clang-format off
  /// Machine/display identity and compatibility keys.
  static constexpr hs::EffectIdentity EFFECT_IDENTITY = hs::effect_identities::ElementalCircle::VALUE;
  /// Canonical machine ID; equals the shader document's effect_id.
  static constexpr std::string_view EFFECT_ID = EFFECT_IDENTITY.machine_id;
  /// SHA-256 hex of the shader document's parameter descriptor.
  static constexpr std::string_view DESCRIPTOR_DIGEST = "5e9114750160830e67f05feca5b427b94a795bfd0c44beaa19a83c79c53a8b49";
  /// SHA-256 hex of the shader document's preset bank.
  static constexpr std::string_view PRESET_BANK_DIGEST = "45d29dd3753f1944bb6281b9dcdafef2a3f706b20994e217defb208de610d778";
  /// Preset identities, indexed by preset number.
  static constexpr std::array<std::string_view, 4> PRESET_IDS{
      "catalog-defaults",
      "catalog-defaults-copy",
      "catalog-defaults-copy-copy",
      "catalog-defaults-copy-copy-copy"
  };
  /// Frames each preset holds before advancing.
  static constexpr uint16_t PRESET_DWELL_FRAMES = 160;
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
  /// Snapshot schema version for the parameter layout.
  static constexpr uint32_t PARAMETER_SCHEMA_VERSION = 1;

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
    value.template get<"color">().mapping_gap_mode = 0;
    value.template get<"color">().mapping_gap_profile = 0;
    value.template get<"color">().mapping_phase = -0.4063927f;
    value.template get<"color">().palette_chroma = 1.0f;
    value.template get<"color">().palette_contrast = 0.75f;
    value.template get<"color">().palette_cycle_speed = 1.0f;
    value.template get<"color">().palette_diversity = 1.0f;
    value.template get<"color">().palette_harmony = 5;
    value.template get<"color">().palette_hue = 0.0f;
    value.template get<"color">().palette_lightness = 0.62f;
    value.template get<"color">().palette_lightness_curve = 0;
    value.template get<"color">().palette_lightness_range = 0.0f;
    value.template get<"color">().palette_mapping = Pullback::Color::PaletteMapping::CUP;
    value.template get<"color">().palette_mode = 3;
    value.template get<"color">().palette_mutation = 0.0f;
    value.template get<"color">().palette_name = 11;
    value.template get<"color">().palette_name_b = 19;
    value.template get<"color">().palette_spread = 0.07f;
    value.template get<"color">().palette_type = 2;
    value.template get<"color">().phase_motion = 2;
    value.template get<"color">().phase_oscillation_depth = 0.0f;
    value.template get<"color">().phase_oscillation_speed = 0.0f;
    value.template get<"color">().opacity_high = 1.0f;
    value.template get<"color">().opacity_low = 1.0f;
    value.template get<"displace">().burst_rate = 0.0078125f;
    value.template get<"displace">().burst_size = 3;
    value.template get<"displace">().center_azimuth = 0.0f;
    value.template get<"displace">().center_polar = 1.5707964f;
    value.template get<"displace">().decay = 0.1f;
    value.template get<"displace">().period = 80.0f;
    value.template get<"displace">().random_center = 1;
    value.template get<"displace">().strength = 0.0f;
    value.template get<"displace">().thickness = 0.7f;
    value.template get<"displace1">().basis = 0;
    value.template get<"displace1">().direction = 0.0f;
    value.template get<"displace1">().scale = 1.0f;
    value.template get<"displace1">().speed = 0.0f;
    value.template get<"displace1">().strength = 0.0f;
    value.template get<"displace2">().drift = 0.0f;
    value.template get<"displace2">().integrator = 0;
    value.template get<"displace2">().omega = 0.0f;
    value.template get<"displace2">().order = 3;
    value.template get<"displace2">().strength = 0.05f;
    value.template get<"displace2">().wave = 1.0f;
    value.template get<"modulate">().modulation.grid.axis_b.x = 1.0f;
    value.template get<"modulate">().modulation.grid.axis_b.y = 0.0f;
    value.template get<"modulate">().modulation.grid.axis_b.z = 0.0f;
    value.template get<"modulate">().modulation.grid.axis.x = 0.0f;
    value.template get<"modulate">().modulation.grid.axis.y = 1.0f;
    value.template get<"modulate">().modulation.grid.axis.z = 0.0f;
    value.template get<"modulate">().modulation.grid.frequency = 1.0f;
    value.template get<"modulate">().modulation.grid.frequency_b = 1.0f;
    value.template get<"modulate">().modulation.grid.offset = 0.0f;
    value.template get<"modulate">().modulation.grid.offset_b = 0.0f;
    value.template get<"modulate">().modulation.grid.speed = 0.0f;
    value.template get<"modulate">().modulation.interference.axis_b.x = 1.0f;
    value.template get<"modulate">().modulation.interference.axis_b.y = 0.0f;
    value.template get<"modulate">().modulation.interference.axis_b.z = 0.0f;
    value.template get<"modulate">().modulation.interference.axis.x = 0.0f;
    value.template get<"modulate">().modulation.interference.axis.y = 1.0f;
    value.template get<"modulate">().modulation.interference.axis.z = 0.0f;
    value.template get<"modulate">().modulation.interference.frequency = 1.0f;
    value.template get<"modulate">().modulation.interference.frequency_b = 1.0f;
    value.template get<"modulate">().modulation.interference.offset = 0.0f;
    value.template get<"modulate">().modulation.interference.offset_b = 0.0f;
    value.template get<"modulate">().modulation.interference.speed = 0.0f;
    value.template get<"modulate">().modulation.mechanic.amount = 0.0f;
    value.template get<"modulate">().modulation.enabled = true;
    value.template get<"modulate">().modulation.evaluation = Pattern::Evaluation::BAKED_CUBE;
    value.template get<"modulate">().modulation.mechanic.kind = ColorModulation::Mechanic::HUE_ROTATION;
    value.template get<"modulate">().modulation.source = Pattern::SourceKind::NOISE;
    value.template get<"modulate">().modulation.noise.contrast = 0.0f;
    value.template get<"modulate">().modulation.noise.basis = Pattern::NoiseBasis::SIMPLEX;
    value.template get<"modulate">().modulation.noise.variant = Pattern::NoiseVariant::CONFIGURED_SINGLE;
    value.template get<"modulate">().modulation.noise.scale = 1.0f;
    value.template get<"modulate">().modulation.noise.speed = 0.0f;
    value.template get<"modulate">().modulation.sine.axis.x = 0.0f;
    value.template get<"modulate">().modulation.sine.axis.y = 1.0f;
    value.template get<"modulate">().modulation.sine.axis.z = 0.0f;
    value.template get<"modulate">().modulation.sine.frequency = 1.0f;
    value.template get<"modulate">().modulation.sine.offset = 0.0f;
    value.template get<"modulate">().modulation.sine.speed = 0.0f;
    value.template get<"modulate1">().modulation.grid.axis_b.x = 1.0f;
    value.template get<"modulate1">().modulation.grid.axis_b.y = 0.0f;
    value.template get<"modulate1">().modulation.grid.axis_b.z = 0.0f;
    value.template get<"modulate1">().modulation.grid.axis.x = 0.0f;
    value.template get<"modulate1">().modulation.grid.axis.y = 1.0f;
    value.template get<"modulate1">().modulation.grid.axis.z = 0.0f;
    value.template get<"modulate1">().modulation.grid.frequency = 1.0f;
    value.template get<"modulate1">().modulation.grid.frequency_b = 1.0f;
    value.template get<"modulate1">().modulation.grid.offset = 0.0f;
    value.template get<"modulate1">().modulation.grid.offset_b = 0.0f;
    value.template get<"modulate1">().modulation.grid.speed = 0.0f;
    value.template get<"modulate1">().modulation.interference.axis_b.x = 1.0f;
    value.template get<"modulate1">().modulation.interference.axis_b.y = 0.0f;
    value.template get<"modulate1">().modulation.interference.axis_b.z = 0.0f;
    value.template get<"modulate1">().modulation.interference.axis.x = 0.0f;
    value.template get<"modulate1">().modulation.interference.axis.y = 1.0f;
    value.template get<"modulate1">().modulation.interference.axis.z = 0.0f;
    value.template get<"modulate1">().modulation.interference.frequency = 1.0f;
    value.template get<"modulate1">().modulation.interference.frequency_b = 1.0f;
    value.template get<"modulate1">().modulation.interference.offset = 0.0f;
    value.template get<"modulate1">().modulation.interference.offset_b = 0.0f;
    value.template get<"modulate1">().modulation.interference.speed = 0.0f;
    value.template get<"modulate1">().modulation.mechanic.amount = 0.0f;
    value.template get<"modulate1">().modulation.enabled = true;
    value.template get<"modulate1">().modulation.evaluation = Pattern::Evaluation::BAKED_CUBE;
    value.template get<"modulate1">().modulation.mechanic.kind = ColorModulation::Mechanic::HUE_ROTATION;
    value.template get<"modulate1">().modulation.source = Pattern::SourceKind::NOISE;
    value.template get<"modulate1">().modulation.noise.contrast = 0.0f;
    value.template get<"modulate1">().modulation.noise.basis = Pattern::NoiseBasis::SIMPLEX;
    value.template get<"modulate1">().modulation.noise.variant = Pattern::NoiseVariant::CONFIGURED_SINGLE;
    value.template get<"modulate1">().modulation.noise.scale = 1.0f;
    value.template get<"modulate1">().modulation.noise.speed = 0.0f;
    value.template get<"modulate1">().modulation.sine.axis.x = 0.0f;
    value.template get<"modulate1">().modulation.sine.axis.y = 1.0f;
    value.template get<"modulate1">().modulation.sine.axis.z = 0.0f;
    value.template get<"modulate1">().modulation.sine.frequency = 1.0f;
    value.template get<"modulate1">().modulation.sine.offset = 0.0f;
    value.template get<"modulate1">().modulation.sine.speed = 0.0f;
    value.template get<"modulate2">().modulation.grid.axis_b.x = 1.0f;
    value.template get<"modulate2">().modulation.grid.axis_b.y = 0.0f;
    value.template get<"modulate2">().modulation.grid.axis_b.z = 0.0f;
    value.template get<"modulate2">().modulation.grid.axis.x = 0.0f;
    value.template get<"modulate2">().modulation.grid.axis.y = 1.0f;
    value.template get<"modulate2">().modulation.grid.axis.z = 0.0f;
    value.template get<"modulate2">().modulation.grid.frequency = 1.0f;
    value.template get<"modulate2">().modulation.grid.frequency_b = 1.0f;
    value.template get<"modulate2">().modulation.grid.offset = 0.0f;
    value.template get<"modulate2">().modulation.grid.offset_b = 0.0f;
    value.template get<"modulate2">().modulation.grid.speed = 0.0f;
    value.template get<"modulate2">().modulation.interference.axis_b.x = 1.0f;
    value.template get<"modulate2">().modulation.interference.axis_b.y = 0.0f;
    value.template get<"modulate2">().modulation.interference.axis_b.z = 0.0f;
    value.template get<"modulate2">().modulation.interference.axis.x = 0.0f;
    value.template get<"modulate2">().modulation.interference.axis.y = 1.0f;
    value.template get<"modulate2">().modulation.interference.axis.z = 0.0f;
    value.template get<"modulate2">().modulation.interference.frequency = 1.0f;
    value.template get<"modulate2">().modulation.interference.frequency_b = 1.0f;
    value.template get<"modulate2">().modulation.interference.offset = 0.0f;
    value.template get<"modulate2">().modulation.interference.offset_b = 0.0f;
    value.template get<"modulate2">().modulation.interference.speed = 0.0f;
    value.template get<"modulate2">().modulation.mechanic.amount = 0.0f;
    value.template get<"modulate2">().modulation.enabled = true;
    value.template get<"modulate2">().modulation.evaluation = Pattern::Evaluation::BAKED_CUBE;
    value.template get<"modulate2">().modulation.mechanic.kind = ColorModulation::Mechanic::HUE_ROTATION;
    value.template get<"modulate2">().modulation.source = Pattern::SourceKind::NOISE;
    value.template get<"modulate2">().modulation.noise.contrast = 0.0f;
    value.template get<"modulate2">().modulation.noise.basis = Pattern::NoiseBasis::SIMPLEX;
    value.template get<"modulate2">().modulation.noise.variant = Pattern::NoiseVariant::CONFIGURED_SINGLE;
    value.template get<"modulate2">().modulation.noise.scale = 1.0f;
    value.template get<"modulate2">().modulation.noise.speed = 0.0f;
    value.template get<"modulate2">().modulation.sine.axis.x = 0.0f;
    value.template get<"modulate2">().modulation.sine.axis.y = 1.0f;
    value.template get<"modulate2">().modulation.sine.axis.z = 0.0f;
    value.template get<"modulate2">().modulation.sine.frequency = 1.0f;
    value.template get<"modulate2">().modulation.sine.offset = 0.0f;
    value.template get<"modulate2">().modulation.sine.speed = 0.0f;
    value.template get<"rotate">().spin_speed = 0.0f;
    value.template get<"rotate">().wander = 1.0f;
    value.template get<"source">().basis = 2;
    value.template get<"source">().noise_contrast = 1.5f;
    value.template get<"source">().noise_scale = 1.1421727f;
    value.template get<"source">().noise_time_rate = 0.0001f;
    return value;
  }

  /**
   * @brief The preset at index in PRESET_IDS and how it departs.
   * @param index Preset number; an index past the last yields preset 0.
   * @return The preset's parameters and departure segue.
   */
  HS_FLASH_MEMBER static constexpr PresetEntry<Params> preset(size_t index) {
    Params value = initial_params();
    Segue::Preset::Departure segue = Segue::Preset::Circle{42, math::ease_linear, 8.0f, false};
    if (index == 1) {
      value.template get<"color">().brightness_bottom = 0.15981735f;
      value.template get<"color">().brightness_envelope = Pullback::Color::BrightnessEnvelope::BELL;
      value.template get<"color">().brightness_top = 0.84474885f;
      value.template get<"color">().mapping_frequency = 1.3170044f;
      value.template get<"color">().palette_harmony = 1;
      value.template get<"color">().palette_hue = 0.70776254f;
      value.template get<"color">().palette_name = 13;
      value.template get<"color">().palette_spread = 0.028538812f;
      value.template get<"color">().palette_type = 1;
      value.template get<"displace">().decay = 0.0f;
      value.template get<"displace">().period = 80.05023f;
      value.template get<"displace">().strength = 0.11712329f;
      value.template get<"displace1">().scale = 4.8365307f;
      value.template get<"displace1">().speed = 0.0002140411f;
      value.template get<"displace1">().strength = 0.111872144f;
      value.template get<"modulate">().modulation.mechanic.amount = 0.5707763f;
      value.template get<"modulate">().modulation.mechanic.kind = ColorModulation::Mechanic::POSITIVE_LIGHTNESS_LIFT;
      value.template get<"modulate">().modulation.noise.contrast = 3.6164384f;
      value.template get<"modulate">().modulation.noise.variant = Pattern::NoiseVariant::OCTAVE_CONTOUR;
      value.template get<"modulate">().modulation.noise.scale = 8.0f;
      value.template get<"modulate">().modulation.noise.speed = 0.0003607306f;
      value.template get<"modulate1">().modulation.mechanic.amount = 1.0f;
      value.template get<"modulate1">().modulation.mechanic.kind = ColorModulation::Mechanic::OPACITY;
      value.template get<"modulate1">().modulation.noise.scale = 4.7908244f;
      value.template get<"modulate1">().modulation.noise.speed = 0.0003607306f;
      value.template get<"source">().basis = 0;
      value.template get<"source">().noise_contrast = 4.127854f;
      value.template get<"source">().noise_scale = 3.569239f;
      segue = Segue::Preset::Circle{128, math::ease_linear, 8.0f, false};
    }
    if (index == 2) {
      value.template get<"color">().brightness_bottom = 0.15981735f;
      value.template get<"color">().brightness_envelope = Pullback::Color::BrightnessEnvelope::BELL;
      value.template get<"color">().brightness_top = 0.84474885f;
      value.template get<"color">().mapping_frequency = 1.3170044f;
      value.template get<"color">().palette_harmony = 1;
      value.template get<"color">().palette_hue = 0.44292238f;
      value.template get<"color">().palette_name = 13;
      value.template get<"color">().palette_spread = 0.110730596f;
      value.template get<"color">().palette_type = 1;
      value.template get<"displace">().decay = 0.0f;
      value.template get<"displace">().period = 80.05023f;
      value.template get<"displace1">().scale = 7.6290684f;
      value.template get<"displace1">().strength = 0.16210045f;
      value.template get<"modulate">().modulation.mechanic.amount = 0.5707763f;
      value.template get<"modulate">().modulation.mechanic.kind = ColorModulation::Mechanic::POSITIVE_LIGHTNESS_LIFT;
      value.template get<"modulate">().modulation.noise.contrast = 3.6164384f;
      value.template get<"modulate">().modulation.noise.variant = Pattern::NoiseVariant::OCTAVE_CONTOUR;
      value.template get<"modulate">().modulation.noise.scale = 2.5600364f;
      value.template get<"modulate">().modulation.noise.speed = 0.00010502284f;
      value.template get<"modulate1">().modulation.mechanic.amount = 1.0f;
      value.template get<"modulate1">().modulation.mechanic.kind = ColorModulation::Mechanic::OPACITY;
      value.template get<"modulate1">().modulation.noise.scale = 4.7908244f;
      value.template get<"modulate1">().modulation.noise.speed = 0.0003607306f;
      value.template get<"modulate2">().modulation.mechanic.amount = -0.0913242f;
      value.template get<"source">().basis = 0;
      value.template get<"source">().noise_contrast = 4.127854f;
      value.template get<"source">().noise_scale = 0.3943461f;
      value.template get<"source">().noise_time_rate = 0.0f;
      segue = Segue::Preset::Circle{128, math::ease_linear, 8.0f, false};
    }
    if (index == 3) {
      value.template get<"color">().brightness_bottom = 0.15981735f;
      value.template get<"color">().brightness_envelope = Pullback::Color::BrightnessEnvelope::BELL;
      value.template get<"color">().brightness_top = 0.84474885f;
      value.template get<"color">().mapping_frequency = 1.3170044f;
      value.template get<"color">().palette_chroma = 0.369863f;
      value.template get<"color">().palette_harmony = 0;
      value.template get<"color">().palette_hue = 0.74429226f;
      value.template get<"color">().palette_name = 13;
      value.template get<"color">().palette_spread = 0.110730596f;
      value.template get<"color">().palette_type = 1;
      value.template get<"displace">().decay = 0.0f;
      value.template get<"displace">().period = 80.05023f;
      value.template get<"displace1">().scale = 7.6290684f;
      value.template get<"displace1">().strength = 0.16210045f;
      value.template get<"displace2">().drift = -0.0022831052f;
      value.template get<"displace2">().order = 1;
      value.template get<"displace2">().strength = 0.32993898f;
      value.template get<"modulate">().modulation.mechanic.amount = 0.5707763f;
      value.template get<"modulate">().modulation.mechanic.kind = ColorModulation::Mechanic::POSITIVE_LIGHTNESS_LIFT;
      value.template get<"modulate">().modulation.noise.contrast = 3.6164384f;
      value.template get<"modulate">().modulation.noise.variant = Pattern::NoiseVariant::OCTAVE_CONTOUR;
      value.template get<"modulate">().modulation.noise.scale = 2.5600364f;
      value.template get<"modulate">().modulation.noise.speed = 0.00028767125f;
      value.template get<"modulate1">().modulation.mechanic.amount = 0.66210043f;
      value.template get<"modulate1">().modulation.mechanic.kind = ColorModulation::Mechanic::OPACITY;
      value.template get<"modulate1">().modulation.noise.scale = 4.7908244f;
      value.template get<"modulate1">().modulation.noise.speed = 0.0003607306f;
      value.template get<"source">().basis = 0;
      value.template get<"source">().noise_contrast = 4.127854f;
      value.template get<"source">().noise_scale = 0.3943461f;
      value.template get<"source">().noise_time_rate = 0.0f;
      segue = Segue::Preset::Circle{128, math::ease_linear, 8.0f, false};
    }
    return {value, segue};
  }
  // clang-format on
  // End generated params.

  /** @brief Binds the authored preset bank.
   * @return Type-only hook list for preset initialization and lookup. */
  static consteval auto choreography_hooks() {
    return Pullback::ComposedEffect<W, H, ElementalCircle<W, H>,
                                    ElementalCircleSpec>::choreography_hooks()
        .template extend<
            ElementalCircle,
            Control::HookBinding<Control::ChoreographyHook::INITIAL_PARAMS,
                                 &ElementalCircle::initial_params>,
            Control::HookBinding<Control::ChoreographyHook::PRESET_ROW,
                                 &ElementalCircle::preset>>();
  }
};
