/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * LICENSE: ALL RIGHTS RESERVED. No redistribution or use without explicit
 * permission.
 */
#pragma once

/** @file Elemental.h
 * @brief Layered spherical noise, waves and color modulation.
 */

#include "core/platform/effect_identity.h"
#include "core/render/pullback/composed_effect.h"

#include <array>
#include <string_view>

/** @brief Authored stages for Elemental. */
struct ElementalSpec : Pullback::Spec {
  /// Uses the authored node identities.
  static constexpr bool AUTHORED_TOPOLOGY = true;
  /// Factors the leading rotation into the column basis.
  static constexpr bool FACTORED_SPHERE_COLUMNS = true;
  /// Keeps the outgoing noise and palette live during the reveal.
  static constexpr bool CIRCLE_DEPARTURES = true;
  /// Bakes moving modulation cubes at visible taps.
  static constexpr bool VISIBLE_CUBE = true;
  static constexpr auto TEMPORAL =
      Pullback::TemporalPolicy::phase(Pullback::PaletteCache::LAB);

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
class Elemental
    : public Pullback::ComposedEffect<W, H, Elemental<W, H>, ElementalSpec> {
#if HS_ENABLE_TEST_HOOKS
  friend struct hs_test::ComposedFrameWhiteBox;
#endif

public:
  /// Authored controls for the pipeline.
  using Params = Pullback::ParamsFor<ElementalSpec>;

  // Generated identity: scripts/generate_composed_presets.mjs
  // clang-format off
  /// Machine/display identity and compatibility keys.
  static constexpr hs::EffectIdentity EFFECT_IDENTITY = hs::effect_identities::Elemental::VALUE;
  /// Canonical machine ID; equals the shader document's effect_id.
  static constexpr std::string_view EFFECT_ID = EFFECT_IDENTITY.machine_id;
  /// SHA-256 hex of the shader document's parameter descriptor.
  static constexpr std::string_view DESCRIPTOR_DIGEST = "5e9114750160830e67f05feca5b427b94a795bfd0c44beaa19a83c79c53a8b49";
  /// SHA-256 hex of the shader document's preset bank.
  static constexpr std::string_view PRESET_BANK_DIGEST = "e0b97bac30e00a1c446ccc8f9b11dbad405777dfecbe120cd5bcb56d427a2aeb";
  /// Preset identities, indexed by preset number.
  static constexpr std::array<std::string_view, 4> PRESET_IDS{
      "elemental",
      "elemental-2",
      "elemental-3",
      "elemental-4"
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
    return Pullback::ComposedEffect<W, H, Elemental<W, H>,
                                    ElementalSpec>::choreography_hooks()
        .template extend<
            Elemental,
            Control::HookBinding<Control::ChoreographyHook::INITIAL_PARAMS,
                                 &Elemental::initial_params>,
            Control::HookBinding<Control::ChoreographyHook::PRESET_ROW,
                                 &Elemental::preset>>();
  }

  /** @brief Longitude sampling for the converging meridians near each pole. */
  struct ScreenRows : math::TrigLUT<W, H> {
    float limit; ///< Sine of the polar angle where interpolation ends.
    /** @param params Active surface controls.
     * @param outgoing Second live surface during a reveal, otherwise null. */
    explicit ScreenRows(const Params &params,
                        const Params *outgoing = nullptr) {
      const auto ripples = [](const Params &controls) {
        return controls.template get<"displace">().strength != 0.0f;
      };
      if (outgoing)
        limit = ripples(params) || ripples(*outgoing) ? 0.74f : 0.54f;
      else
        limit = ripples(params) ? 0.375f : 0.0f;
    }

    /** @param y Canvas row.
     * @return Power-of-two sample spacing within each arm. */
    HS_HOT_INLINE int column_stride(int y) const {
      if constexpr (W < 288 || H < 144)
        return 1;
      if (limit == 0.f)
        return 1;
      const float s = math::TrigLUT<W, H>::sin_phi[y];
      return s > limit ? 1 : s > limit * .5f ? 2 : s > limit * .25f ? 4 : 8;
    }
  };
  /// Composed effect runtime.
  using Base = Pullback::ComposedEffect<W, H, Elemental<W, H>, ElementalSpec>;
  using Pipe = typename Base::RenderPipeline; ///< Ordered render pipeline.
  using Frame = typename Base::Frame;         ///< Prepared column frame.

private:
  /// Prepared stage positions in the fused shader.
  enum StageIndex : size_t {
    ROTATE,
    RIPPLE,
    WARP,
    WAVE,
    SOURCE,
    PALETTE,
    LIFT,
    OPACITY,
    HUE,
    STAGE_COUNT
  };
  static_assert(Pipe::NODE_COUNT == STAGE_COUNT);

  using Mechanic = ColorModulation::Mechanic;
  using Layer = Pullback::Color::ModulationState;
  static bool baked(const Layer &layer, Mechanic kind) {
    const auto valid = [](const Pullback::Modulation::Prepared *p) {
      return p && p->cube.active && !p->cube.linear_data && p->cube.data &&
             (p->evaluate == Pullback::Modulation::sample_cube ||
              p->evaluate == Pullback::Modulation::sample_partial_noise);
    };
    return layer.mechanic.kind == kind && !layer.path_mix.active() &&
           valid(layer.current) && valid(layer.previous);
  }
  static bool admitted(const Frame &f) {
    const auto &p = f.prepared;
    const auto &warp = f.ctx.params.template get<"displace1">();
    const auto &wave = f.ctx.params.template get<"displace2">();
    const auto &a = std::get<LIFT>(p);
    const auto &b = std::get<OPACITY>(p);
    const auto &h = std::get<HUE>(p);
    using Pullback::Color::modulation_active;
    const auto &pal = std::get<PALETTE>(p);
    const auto &color = f.ctx.params.template get<"color">();
    using Pullback::Color::PalettePhaseMotion;
    const auto motion = static_cast<PalettePhaseMotion>(color.phase_motion);
    const bool moving_offset = motion == PalettePhaseMotion::CONTINUOUS
                                   ? color.phase_oscillation_speed != 0.f
                                   : color.phase_oscillation_depth != 0.f;
    if (!pal.previous.palette || moving_offset)
      return false;
    return pal.current.mapping.exact ==
               static_cast<uint8_t>(Pullback::Color::PaletteMapping::CUP) &&
           pal.current.mapping_gap == 0.f && pal.current.opacity_low == 1.f &&
           pal.current.opacity_high == 1.f &&
           pal.current.palette->constant_alpha() == 1.f &&
           pal.previous.palette->constant_alpha() == 1.f && warp.basis == 0 &&
           warp.direction == 0 && wave.integrator == 0 &&
           fabsf(wave.strength) * std::get<WAVE>(p).speed_bound() <= 0.5f &&
           ((!modulation_active(a) && !modulation_active(b) &&
             !modulation_active(h)) ||
            (modulation_active(a) && modulation_active(b) &&
             baked(a, Mechanic::POSITIVE_LIGHTNESS_LIFT) &&
             baked(b, Mechanic::OPACITY) &&
             (!modulation_active(h) ||
              (baked(h, Mechanic::HUE_ROTATION) && h.current == h.previous))));
  }

public:
  /** @brief Reuses stationary stage preparations within one sweep.
   * @tparam Interval Sampler for this draw.
   * @param cache Cleared at the beginning of the sweep.
   * @param interval Retained and current states.
   * @param fraction Emission time within the sweep.
   * @return Prepared frame valid until the next column time. */
  template <class Interval>
  HS_HOT_FLASH_MEMBER static const Frame &
  prepare_interval_column(std::optional<Frame> &cache, const Interval &interval,
                          float fraction) {
    if (!cache || !interval.constant_controls() || fraction <= 0.f ||
        fraction >= 1.f || !admitted(*cache) ||
        cache->ctx.temporal.fraction == 0.f)
      return cache.emplace(interval, fraction);
    auto &f = *cache;
    auto &p = f.prepared;
    const auto warp = f.ctx.resources.template get<"displace1">().phase;
    const auto wave = f.ctx.resources.template get<"displace2">().phase;
    interval.at_into(f.ctx, fraction);
    std::get<ROTATE>(p) = Pipe::template NodeAt<ROTATE>::prepare(f.ctx);
    if (f.ctx.params.template get<"displace">().strength != 0.f)
      std::get<RIPPLE>(p) = Pipe::template NodeAt<RIPPLE>::prepare(f.ctx);
    if (warp != f.ctx.resources.template get<"displace1">().phase)
      std::get<WARP>(p) = Pipe::template NodeAt<WARP>::prepare(f.ctx);
    if (wave != f.ctx.resources.template get<"displace2">().phase)
      std::get<WAVE>(p) = Pipe::template NodeAt<WAVE>::prepare(f.ctx);
    std::get<SOURCE>(p) = Pipe::template NodeAt<SOURCE>::prepare(f.ctx);
    std::get<PALETTE>(p).fraction = f.ctx.temporal.fraction;
    return f;
  }

  /** @brief Binds the fused shader or the ordered stack for edited controls.
   * @param f Prepared column state.
   * @param x Absolute longitude column.
   * @return Shader sampling one row. */
  static HS_HOT_INLINE auto prepare_column_shader(const Frame &f, int x) {
    using Stack = decltype(Pipe::template bind_modulation_stack<Elemental>(f));
    std::optional<Stack> stack;
    if (!admitted(f))
      stack.emplace(Pipe::template bind_modulation_stack<Elemental>(f));
    return [&f, b = Base::rotation_basis(f, x),
            stack = std::move(stack)](float s, float c) {
      if (stack)
        return Pipe::shade_rotated_column(s, c, f, b, *stack);
      return pixel(f, s * b.equator + c * b.up);
    };
  }

private:
  /** @brief Samples the unit-frequency noise source.
   * @param direction Admitted direction after displacement.
   * @param src Prepared source controls.
   * @return Signed noise after contrast mapping. */
  static HS_HOT_INLINE float
  sample_source(const Pattern::SphereDirection &direction,
                const Pattern::SphereNoise::Prepared &src) {
    const auto q =
        Pattern::SphereNoise::shift_coordinate(direction.value(), src);
    const auto raw =
        src.basis == math::NoiseBasis::SIMPLEX
            ? src.noise.get_noise_single_unit_default(q.x, q.y, q.z)
            : math::sample_noise_octaves(src.noise, src.basis, q);
    return Pattern::noise_contrast(raw, src.contrast);
  }

  HS_HOT_ITCM_MEMBER static Color4 pixel(const Frame &f, math::Vector v) {
    const auto &p = f.prepared;
    const auto &params = f.ctx.params;
    if (params.template get<"displace">().strength != 0)
      v = Pipe::template NodeAt<RIPPLE>::run(Pullback::SphereSample{v, 0},
                                             f.ctx, std::get<RIPPLE>(p))
              .dir;
    const auto &warp = params.template get<"displace1">();
    if (warp.strength != 0) {
      const auto q = math::noise_sphere_coordinate(
          v, warp.scale, std::get<WARP>(p).loop_offset);
      const auto tangent = math::sample_direct_simplex_tangent(
          *f.ctx.resources.template get<"displace1">().noise, q, v);
      v = math::sphere_exp_map_half_radian(v, warp.strength * tangent);
    }
    const float strength = params.template get<"displace2">().strength;
    v = math::sphere_exp_map_half_radian(v, strength *
                                                std::get<WAVE>(p).velocity(v));
    const auto direction = Pattern::SphereDirection::admit(v);
    const auto &src = std::get<SOURCE>(p);
#if defined(__clang__)
    // Clang fast-math rounds the unit-frequency shortcut differently.
    const float sample = Pattern::SphereNoise::sample(direction, src);
#else
    const float sample = sample_source(direction, src);
#endif
    const Pullback::FieldSample field{hs::clamp(0.5f * (1 + sample), 0.f, 1.f),
                                      1.f, v, 0.f};
    const auto &pal = std::get<PALETTE>(p);
    const auto &base = pal.current;
    const float t = pal.fraction;
    const Pullback::Color::PaletteSampleControls ctrl{
        Pullback::Color::palette_mapping_coordinate(
            field.value, Pullback::Color::PaletteMapping::CUP,
            base.mapping_frequency, base.mapping_offset),
        1.f, Pullback::Color::palette_gain(field, base)};
    Color4 color(base.palette->get_color(ctrl.value), 1.f);
    bool same_color = true;

    if (!f.ctx.temporal.same_palette && t < 1.f) {
      Color4 old(pal.previous.palette->get_color(ctrl.value), 1.f);
      same_color = old.color == color.color;
      color.color = old.color.lerp16(color.color, frac_to_q16(t));
    }
    float lift = 0, hue = 0;
    const auto &a = std::get<LIFT>(p);
    if (Pullback::Color::modulation_active(a)) {
      const auto tap = Pattern::prepare_sphere_lut_sample(direction);
      const auto read = [&](const auto *endpoint) HS_HOT_INLINE {
        return Pullback::Modulation::read_noise_tap(*endpoint, tap);
      };
      lift = hs::lerp(
          Pullback::Color::accumulate_lift(0.f, read(a.previous), a.mechanic),
          Pullback::Color::accumulate_lift(0.f, read(a.current), a.mechanic),
          t);
      const auto &b = std::get<OPACITY>(p);
      const auto mask = [&](const auto *ep) HS_HOT_INLINE {
        return ColorModulation::Opacity::apply(Color4(Pixel{}, 1.f), read(ep),
                                               {b.mechanic.amount})
            .alpha;
      };
      color.alpha = hs::lerp(mask(b.previous), mask(b.current), t);
      const auto &h = std::get<HUE>(p);
      if (Pullback::Color::modulation_active(h))
        hue = Pullback::Color::accumulate_hue(0.f, read(h.current), h.mechanic);
    }
    if (lift != 0 ||
        (hue != 0 &&
         ((t > 0.f && t < 1.f &&
           (!same_color ||
            !Pullback::Color::same_hue_table(pal.previous, base))) ||
          !Pullback::sample_guarded_hue_lut(
              Pullback::Color::active_hue_table(base),
              base.hue_rotation.gamut_mask, ctrl.value, hue, color.color))))
      color.color = Pullback::finish_hue_lift_pixel(color.color, nullptr, lift,
                                                    hue, ctrl.gain);
    else if (ctrl.gain != 1.f)
      color.color = color.color * ctrl.gain;
    return color;
  }
};
