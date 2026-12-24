/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * LICENSE: ALL RIGHTS RESERVED. No redistribution or use without explicit
 * permission.
 */
#pragma once

/**
 * @file AshCloud.h
 * @brief Composed pullback effect:
 *        a softly cut lattice curled across dodecahedral facets.
 */

#include "core/platform/effect_identity.h"
#include <array>
#include <string_view>

#include "core/render/pullback/composed_effect.h"

/** @brief Euler integration with an inline qualified gradient core. */
struct AshCloudInlineEuler : Pullback::Surface::Euler {
  static constexpr bool INLINE_UNIT_GRADIENT =
      true; ///< Inlines unit-frequency gradients.
};

/** @brief Pullback stage spec for `AshCloud`. */
struct AshCloudSpec : Pullback::Spec {
  /// Samples column times over one RGB midpoint row and cached chamber noise.
  static constexpr auto TEMPORAL =
      Pullback::TemporalPolicy::phase(Pullback::PaletteCache::LAB_RGB_MIDPOINT,
                                      Pullback::PhaseNoise::CHAMBER_CACHE);
  /// Copies the reflection matrices and cube classifiers into RAM.
  static constexpr Pullback::DodecahedralCache DODECAHEDRAL_CACHE = {
      .matrices = true, .faces = true};
  static constexpr bool RIPPLE_RADIAL_TABLE =
      true; ///< Cached ripple transfers.
  static constexpr PaletteHarmony HARMONY = PaletteHarmony::TRIADIC;
  static constexpr auto PROJECTION_MOTION =
      Pullback::ProjectionMotion::ANIMATED_TILTED;
  /**
   * @brief Stage chain: camera rotation, burst ripples, surface curl,
   * dodecahedral kaleidoscope lens, projection, square-cell source, value cutout,
   * generated palette, noise and displacement hue modulation.
   * @tparam B The effect's Binding.
   */
  template <typename B>
  using Pipeline = Pullback::Pipeline<
      B, Pullback::Stage::Rotate<Pullback::OuterCameraProvider<B>>,
      Pullback::Stage::Displace<typename Pullback::SurfacePolicyFor<
          Pullback::SphereAnimation::BurstRippleParams, B, true,
          "displace">::Type>,
      Pullback::Stage::Placed<
          Pullback::CodeEmission::INLINE_ONLY,
          Pullback::Stage::Displace<Pullback::Surface::CurlNoise<
              Pullback::SurfaceProvider<B, Pullback::SurfaceNoiseParams, true>,
              math::NoiseBasis::SIMPLEX, AshCloudInlineEuler,
              math::TangentLimit::SMOOTH>>,
          Pullback::Stage::Lens<typename Pullback::LensPolicyFor<
              Pullback::FixedKaleidoscopeParams<
                  Pullback::KaleidoscopeSymmetry::DODECAHEDRAL,
                  Pullback::KaleidoscopeFold::TABLE>,
              B>::Type>,
          Pullback::Stage::Project<typename Pullback::ProjectionPolicyFor<
              Pullback::ProjectionKind::STEREOGRAPHIC, B>::Type>>,
      Pullback::Stage::Sample<typename Pullback::SourcePolicyFor<
                                  Pullback::SquareCellsParams, B>::Type,
                              Pullback::Weight::Projection,
                              typename Pullback::CoveragePolicyFor<
                                  Pullback::ProjectionCoverageMode::WEIGHT, B,
                                  Pullback::CutoutValueParams>::Type>,
      Pullback::Stage::ApplyCoverage<Pullback::ValueCoverage::ValueCutout<
          Pullback::ValueProvider<B, Pullback::CutoutValueParams>>>,
      Pullback::Stage::Colorize<
          Pullback::Color::GeneratedPalette<Pullback::ColorProvider<
              B, Pullback::Color::BrightnessEnvelope::NONE>>>,
      Pullback::Stage::Modulate<
          Pullback::Color::Modulate<Pullback::ModulationProvider<
              B, "modulation", Pattern::SourceKind::NOISE,
              Pattern::Evaluation::DIRECT>>>,
      Pullback::Stage::Modulate<
          Pullback::Color::Modulate<Pullback::ModulationProvider<
              B, "modulate", Pattern::SourceKind::DISPLACEMENT,
              Pattern::Evaluation::DIRECT>>>>;
};
/// Parameter block derived from `AshCloudSpec`.
using AshCloudParams = Pullback::ParamsFor<AshCloudSpec>;

/**
 * @brief A softly cut lattice curled across dodecahedral facets.
 * @tparam W Canvas width in pixels.
 * @tparam H Canvas height in pixels.
 */
template <int W, int H>
class AshCloud
    : public Pullback::ComposedEffect<W, H, AshCloud<W, H>, AshCloudSpec> {

  using Base = Pullback::ComposedEffect<W, H, AshCloud<W, H>, AshCloudSpec>;

  /// Prepared stage positions in the pipeline.
  enum StageIndex : size_t {
    ROTATE,
    RIPPLE,
    SURFACE,
    SOURCE,
    CUTOUT,
    PALETTE,
    NOISE_HUE,
    PATH_HUE,
    STAGE_COUNT
  };
  static_assert(Base::RenderPipeline::NODE_COUNT == STAGE_COUNT);

public:
  /// Parameter block derived from `AshCloudSpec`.
  using Params = AshCloudParams;
  // Generated identity: scripts/generate_composed_presets.mjs
  // clang-format off
  /// Machine/display identity and compatibility keys.
  static constexpr hs::EffectIdentity EFFECT_IDENTITY = hs::effect_identities::AshCloud::VALUE;
  /// Canonical machine ID; equals the shader document's effect_id.
  static constexpr std::string_view EFFECT_ID = EFFECT_IDENTITY.machine_id;
  /// SHA-256 hex of the shader document's parameter descriptor.
  static constexpr std::string_view DESCRIPTOR_DIGEST = "4efdbb8413d32bc24c1b7b9bd2f893db7585ea289093d2b04703db041d1bbf1b";
  /// SHA-256 hex of the shader document's preset bank.
  static constexpr std::string_view PRESET_BANK_DIGEST = "22c6ce84ad3556f6aab924c79bebe7e27b6ac3e19b314bab4648e69152ac0330";
  /// Preset identities, indexed by preset number.
  static constexpr std::array<std::string_view, 1> PRESET_IDS{
      "ash-cloud"
  };
  /// Frames each preset holds before advancing.
  static constexpr uint16_t PRESET_DWELL_FRAMES = 600;
  /// Outer camera spin about +Y, in radians per frame.
  static constexpr float CAMERA_SPIN_RATE = 0.01975f;
  // clang-format on
  // End generated identity.
  /// Snapshot schema version; changes with the `Params` layout.
  static constexpr uint32_t PARAMETER_SCHEMA_VERSION = 9;

  // Generated params: scripts/generate_composed_presets.mjs
  // clang-format off
  /**
   * @brief Parameters of the first preset; every preset varies from them.
   * @return The preset-0 `Params`.
   */
  static constexpr Params initial_params() {
    Params value;
    value.template get<"projection">().camera_wander = 1.0f;
    value.template get<"color">().mapping_frequency = 3.666f;
    value.template get<"color">().mapping_phase = 0.598f;
    value.template get<"color">().palette_chroma = 0.314f;
    value.template get<"color">().palette_mapping = Pullback::Color::PaletteMapping::CUP;
    value.template get<"color">().phase_oscillation_depth = 0.856f;
    value.template get<"color">().phase_oscillation_speed = 0.00448f;
    value.template get<"color">().opacity_high = 1.0f;
    value.template get<"color">().opacity_low = 1.0f;
    value.template get<"value">().cutout_softness = 0.31635937f;
    value.template get<"value">().cutout_threshold = 0.365f;
    value.template get<"displace">().burst_rate = 0.015625f;
    value.template get<"displace">().burst_size = 3;
    value.template get<"displace">().center_azimuth = 0.0f;
    value.template get<"displace">().center_polar = 1.5707964f;
    value.template get<"displace">().decay = 0.1f;
    value.template get<"displace">().period = 80.0f;
    value.template get<"displace">().random_center = 1;
    value.template get<"displace">().strength = 0.15f;
    value.template get<"displace">().thickness = 0.7f;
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
    value.template get<"modulate">().modulation.mechanic.amount = -1.3882353f;
    value.template get<"modulate">().modulation.enabled = true;
    value.template get<"modulate">().modulation.evaluation = Pattern::Evaluation::DIRECT;
    value.template get<"modulate">().modulation.mechanic.kind = ColorModulation::Mechanic::HUE_ROTATION;
    value.template get<"modulate">().modulation.source = Pattern::SourceKind::DISPLACEMENT;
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
    value.template get<"modulation">().modulation.mechanic.amount = -3.0823529f;
    value.template get<"modulation">().modulation.enabled = true;
    value.template get<"modulation">().modulation.evaluation = Pattern::Evaluation::DIRECT;
    value.template get<"modulation">().modulation.mechanic.kind = ColorModulation::Mechanic::HUE_ROTATION;
    value.template get<"modulation">().modulation.source = Pattern::SourceKind::NOISE;
    value.template get<"modulation">().modulation.noise.scale = 2.4029531f;
    value.template get<"modulation">().modulation.noise.speed = 0.00015f;
    value.template get<"projection">().spin_rate = 0.00175f;
    value.template get<"projection">().wander = 0.009f;
    value.template get<"projection">().singularity_fade = 1.0f;
    value.template get<"source">().cell_radius = 0.37757313f;
    value.template get<"source">().cell_scale = 0.98971874f;
    value.template get<"source">().cell_shape = 0.0f;
    value.template get<"source">().cell_softness = 0.34563965f;
    value.template get<"surface">().scale = 5.7742186f;
    value.template get<"surface">().speed = 0.00040625f;
    value.template get<"surface">().strength = 0.043f;
    return value;
  }
  // clang-format on
  // End generated params.

  /** @brief Evaluates the canonical fallback for the custom column shader.
   * @param view Unit view direction.
   * @param frame Prepared column state.
   * @return Straight-alpha pixel color. */
  HS_HOT_FLASH_MEMBER static Color4 shade(const math::Vector &view,
                                          const typename Base::Frame &frame) {
    return Base::RenderPipeline::evaluate(view, frame.ctx, frame.prepared);
  }

  /** @brief Applies the enabled hue layers in authored order.
   * @param field Covered source sample.
   * @param frame Prepared column.
   * @return Combined hue in turns. */
  HS_HOT_FLASH_MEMBER static float
  shared_hue(const Pullback::FieldSample &field,
             const typename Base::Frame &frame) {
    using Pipeline = typename Base::RenderPipeline;
    float hue = 0.0f;
    const auto apply_hue = [&]<size_t Index>() HS_HOT_INLINE {
      const auto &prepared = std::get<Index>(frame.prepared);
      if (!Pullback::Color::modulation_active(prepared))
        return;
      using Stage = typename Pipeline::template NodeAt<Index>::Descriptor;
      const float scalar =
          Stage::ColorPolicy::sample_cached_phase_scalar(field, prepared);
      hue = Pullback::Color::accumulate_hue(hue, scalar, prepared.mechanic);
    };
    apply_hue.template operator()<NOISE_HUE>();
    apply_hue.template operator()<PATH_HUE>();
    return hue;
  }

  /** @brief Shades a view admitted to the shared cached color path.
   * @param view Unit view direction.
   * @param frame Prepared eligible column.
   * @param cached_noise_path Whether both active layers use chamber noise and displacement.
   * @return Straight-alpha pixel color. */
  HS_HOT_FLASH_MEMBER static Color4
  shade_shared(const math::Vector &view, const typename Base::Frame &frame,
               bool cached_noise_path = false) {
    using Pipeline = typename Base::RenderPipeline;
    const auto rotated = Pipeline::template NodeAt<ROTATE>::run(
        Pullback::SphereSample{view, 0.0f}, frame.ctx,
        std::get<ROTATE>(frame.prepared));
    const auto rippled = Pipeline::template NodeAt<RIPPLE>::run(
        rotated, frame.ctx, std::get<RIPPLE>(frame.prepared));
    const auto projected = Pipeline::template NodeAt<SURFACE>::run(
        rippled, frame.ctx, std::get<SURFACE>(frame.prepared));
    const auto sampled = Pipeline::template NodeAt<SOURCE>::run(
        projected, frame.ctx, std::get<SOURCE>(frame.prepared));
    const auto covered = Pipeline::template NodeAt<CUTOUT>::run(
        sampled, frame.ctx, std::get<CUTOUT>(frame.prepared));
    const auto &base = std::get<PALETTE>(frame.prepared);
    float hue;
    if (cached_noise_path) {
      const auto &noise = std::get<NOISE_HUE>(frame.prepared);
      const auto &path = std::get<PATH_HUE>(frame.prepared);
      float scalar;
      if (!Pullback::Modulation::sample_chamber_noise(
              covered.sphere, noise.noise_to_chamber, *noise.noise_previous,
              *noise.noise_current, noise.noise_fraction, scalar)) {
        using NoiseStage =
            typename Pipeline::template NodeAt<NOISE_HUE>::Descriptor;
        scalar = NoiseStage::ColorPolicy::sample_phase_fallback(covered, noise);
      }
      hue = math::wrap_t(noise.mechanic.amount * scalar);
      hue = Pullback::Color::accumulate_hue(hue, covered.path_length,
                                            path.mechanic);
    } else {
      hue = shared_hue(covered, frame);
    }
    return Pullback::Color::cached_phase_color(covered, base, hue);
  }

  /** @brief Column shader with canonical camera rotation. */
  struct ColumnShader {
    const typename Base::Frame *frame; ///< Borrowed prepared column.
    float cosine;                      ///< Column azimuth cosine.
    float sine;                        ///< Column azimuth sine.
    bool shared; ///< Whether the column admits the shared cache.
    bool
        cached_noise_path; ///< Both hue layers have their fixed active sources.

    /** @brief Shades one latitude with its selected color path.
     * @param row_sine Sine of the row polar angle.
     * @param row_cosine Cosine of the row polar angle.
     * @return Straight-alpha color. */
    Color4 operator()(float row_sine, float row_cosine) const {
      const math::Vector view(row_sine * cosine, row_cosine, row_sine * sine);
      if (!shared)
        return AshCloud::shade(view, *frame);
      return AshCloud::shade_shared(view, *frame, cached_noise_path);
    }
  };

  /** @brief Selects the shared or canonical color shader for one column.
   * @param frame Prepared column.
   * @param x Absolute column index.
   * @return Shader borrowing this column's frame. */
  static ColumnShader prepare_column_shader(const typename Base::Frame &frame,
                                            int x) {
    using Pipeline = typename Base::RenderPipeline;
    const auto &base = std::get<PALETTE>(frame.prepared);
    const auto &noise = std::get<NOISE_HUE>(frame.prepared);
    const auto &path = std::get<PATH_HUE>(frame.prepared);
    const bool shared =
        base.current.brightness_envelope ==
            Pullback::Color::BrightnessEnvelope::NONE &&
        Pullback::Color::hue_only(noise) && Pullback::Color::hue_only(path) &&
        Pullback::Color::cache_tier(base.lab) ==
            Pullback::Color::CacheTier::RGB &&
        base.fraction > 0.0f && base.fraction < 1.0f &&
        Pipeline::template NodeAt<NOISE_HUE>::phase_ready(noise) &&
        Pipeline::template NodeAt<PATH_HUE>::phase_ready(path);
    const bool cached_noise_path =
        shared && Pullback::Color::modulation_active(noise) &&
        noise.source == Pattern::SourceKind::NOISE && noise.noise_previous &&
        noise.noise_current && Pullback::Color::modulation_active(path) &&
        path.source == Pattern::SourceKind::DISPLACEMENT;
    return {&frame, math::TrigLUT<W, H>::cos_theta(x),
            math::TrigLUT<W, H>::sin_theta[x], shared, cached_noise_path};
  }

  /** @brief Explicit choreography customization bindings.
   * @return Type-only hook list. */
  static consteval auto choreography_hooks() {
    return Pullback::ComposedEffect<W, H, AshCloud<W, H>,
                                    AshCloudSpec>::choreography_hooks()
        .template extend<
            AshCloud,
            Control::HookBinding<Control::ChoreographyHook::INITIAL_PARAMS,
                                 &AshCloud::initial_params>>();
  }
};
