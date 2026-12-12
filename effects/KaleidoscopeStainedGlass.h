/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * LICENSE: ALL RIGHTS RESERVED. No redistribution or use without explicit
 * permission.
 */
#pragma once

/**
 * @file KaleidoscopeStainedGlass.h
 * @brief Composed pullback effect:
 *        a vector-noise grid refracted across dodecahedral facets.
 */

#include "core/platform/effect_identity.h"
#include <array>
#include <string_view>

#include "core/render/pullback/composed_effect.h"

/** @brief Stage spec for `KaleidoscopeStainedGlass`. */
struct KaleidoscopeStainedGlassSpec : Pullback::Spec {
  /// Samples animation continuously across each two-arm half-turn.
  static constexpr auto TEMPORAL =
      Pullback::TemporalPolicy::phase(Pullback::PaletteCache::LAB);
  static constexpr PaletteHarmony HARMONY = PaletteHarmony::TRIADIC;
  static constexpr auto PROJECTION_MOTION = Pullback::ProjectionMotion::STATIC;
  static_assert(1.0f / Pullback::Projection::GNOMONIC_AXIS_EPS <=
                math::NOISE_PLANE_LIMIT);
  /**
   * @brief Stage chain: camera rotation, dodecahedral kaleidoscope lens,
   * folded gnomonic projection, vector-noise warp, mirror warp, affine warp,
   * grid source, generated palette, noise hue modulation.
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
              Pullback::ProjectionKind::GNOMONIC_FOLDED, B>::Type>>,
      Pullback::Stage::Warp<Pullback::Warp::VectorNoise<
          Pullback::WarpProvider<B, "outer_warp", Pullback::VectorNoiseParams>,
          math::NoiseBasis::SIMPLEX, Pullback::Warp::FlatEnvelope, true>>,
      Pullback::Stage::Warp<typename Pullback::WarpPolicyFor<
          Pullback::MirrorParams, B, "inner_warp", false>::Type>,
      Pullback::Stage::Warp<typename Pullback::WarpPolicyFor<
          Pullback::AffineParams, B, "affine", false,
          Pullback::AffineForm::ROTATES |
              Pullback::AffineForm::TRANSLATES>::Type>,
      Pullback::Stage::Sample<
          typename Pullback::SourcePolicyFor<Pullback::GridSourceParams,
                                             B>::Type,
          Pullback::Weight::Projection,
          typename Pullback::CoveragePolicyFor<
              Pullback::ProjectionCoverageMode::WEIGHT_SQUARED, B, void>::Type>,
      Pullback::Stage::Colorize<
          Pullback::Color::GeneratedPalette<Pullback::ColorProvider<
              B, Pullback::Color::BrightnessEnvelope::CUP>>>,
      Pullback::Stage::Modulate<
          Pullback::Color::Modulate<Pullback::ModulationProvider<
              B, "modulation", Pattern::SourceKind::NOISE,
              Pattern::Evaluation::BAKED_CUBE>>>>;
};
/// Parameter block derived from `KaleidoscopeStainedGlassSpec`.
using KaleidoscopeStainedGlassParams =
    Pullback::ParamsFor<KaleidoscopeStainedGlassSpec>;

/**
 * @brief A vector-noise grid refracted across dodecahedral facets.
 * @tparam W Canvas width in pixels.
 * @tparam H Canvas height in pixels.
 */
template <int W, int H>
class KaleidoscopeStainedGlass
    : public Pullback::ComposedEffect<W, H, KaleidoscopeStainedGlass<W, H>,
                                      KaleidoscopeStainedGlassSpec> {

public:
  using Params = KaleidoscopeStainedGlassParams; ///< Live parameter struct.
  // Generated identity: scripts/generate_composed_presets.mjs
  // clang-format off
  /// Machine/display identity and compatibility keys.
  static constexpr hs::EffectIdentity EFFECT_IDENTITY = hs::effect_identities::KaleidoscopeStainedGlass::VALUE;
  /// Canonical machine ID; equals the shader document's effect_id.
  static constexpr std::string_view EFFECT_ID = EFFECT_IDENTITY.machine_id;
  /// SHA-256 hex of the shader document's parameter descriptor.
  static constexpr std::string_view DESCRIPTOR_DIGEST = "b87c4365acd5bb3bf48d3f3be04288fbd1b70f405c9c4a46af28eafc4e539d6c";
  /// SHA-256 hex of the shader document's preset bank.
  static constexpr std::string_view PRESET_BANK_DIGEST = "d1828a21ad71ce7328f4ade7669274c950bd66ca43941933cc64633053cc0458";
  /// Preset identities, indexed by preset number.
  static constexpr std::array<std::string_view, 1> PRESET_IDS{
      "vector-mirror"
  };
  /// Frames each preset holds before advancing.
  static constexpr uint16_t PRESET_DWELL_FRAMES = 600;
  // clang-format on
  // End generated identity.
  /// Params layout version; snapshots tagged with another are rejected.
  static constexpr uint32_t PARAMETER_SCHEMA_VERSION = 5;

  /**
   * @brief Shades one pixel through the render pipeline.
   * @param view Unit view direction for the pixel.
   * @param frame Per-frame transforms, params and LUTs from the runtime.
   * @return The pixel colour.
   */
  static HS_HOT_FLASH_MEMBER Color4
  shade(const math::Vector &view,
        const typename KaleidoscopeStainedGlass::Frame &frame) {
    return KaleidoscopeStainedGlass::RenderPipeline::shade(view, frame);
  }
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
    value.template get<"affine">().rotation_rate = 21.205751f;
    value.template get<"affine">().scale_x = 1.0f;
    value.template get<"affine">().scale_y = 1.0f;
    value.template get<"affine">().shear = 0.0f;
    value.template get<"affine">().speed = 0.0012732395f;
    value.template get<"affine">().translation_x = -5.0f;
    value.template get<"affine">().translation_y = 4.0f;
    value.template get<"projection">().camera_wander = 1.0f;
    value.template get<"color">().brightness_bottom = 0.0f;
    value.template get<"color">().brightness_top = 1.0f;
    value.template get<"color">().mapping_frequency = 1.0f;
    value.template get<"color">().mapping_phase = 0.0f;
    value.template get<"color">().palette_chroma = 1.0f;
    value.template get<"color">().palette_mapping = Pullback::Color::PaletteMapping::CUP;
    value.template get<"color">().phase_oscillation_depth = 0.0f;
    value.template get<"color">().phase_oscillation_speed = 0.0f;
    value.template get<"color">().opacity_high = 1.0f;
    value.template get<"color">().opacity_low = 1.0f;
    value.template get<"modulation">().modulation.mechanic.amount = 0.9f;
    value.template get<"modulation">().modulation.enabled = true;
    value.template get<"modulation">().modulation.evaluation = Pattern::Evaluation::BAKED_CUBE;
    value.template get<"modulation">().modulation.mechanic.kind = ColorModulation::Mechanic::HUE_ROTATION;
    value.template get<"modulation">().modulation.source = Pattern::SourceKind::NOISE;
    value.template get<"modulation">().modulation.noise.scale = 4.0f;
    value.template get<"modulation">().modulation.noise.speed = 0.0f;
    value.template get<"projection">().singularity_fade = 2.311f;
    value.template get<"source">().complexity = 1.704f;
    value.template get<"source">().pattern_freq = 4.9755f;
    value.template get<"source">().pattern_mix = 0.0f;
    value.template get<"source">().speed = 0.072f;
    value.template get<"outer_warp">().scale = 1.0f;
    value.template get<"outer_warp">().speed = -0.00005f;
    value.template get<"outer_warp">().strength = 0.138f;
    value.template get<"outer_warp">().vector_angle = 0.0f;
    value.template get<"inner_warp">().cell_x = 1.0f;
    value.template get<"inner_warp">().cell_y = 1.0f;
    value.template get<"inner_warp">().offset_x = 0.0f;
    value.template get<"inner_warp">().offset_y = 0.0f;
    value.template get<"inner_warp">().rotation = 0.0f;
    value.template get<"inner_warp">().speed = 0.0032799998f;
    return value;
  }
  // clang-format on
  // End generated params.

  /** @brief Explicit choreography customization bindings.
   * @return Type-only hook list. */
  static consteval auto choreography_hooks() {
    return Pullback::ComposedEffect<
               W, H, KaleidoscopeStainedGlass<W, H>,
               KaleidoscopeStainedGlassSpec>::choreography_hooks()
        .template extend<
            KaleidoscopeStainedGlass,
            Control::HookBinding<Control::ChoreographyHook::INITIAL_PARAMS,
                                 &KaleidoscopeStainedGlass::initial_params>>();
  }
};
