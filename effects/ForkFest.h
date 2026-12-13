/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * LICENSE: ALL RIGHTS RESERVED. No redistribution or use without explicit
 * permission.
 */
#pragma once

/**
 * @file ForkFest.h
 * @brief ForkFest: branching growth forest effect with procedural motif rules and
 *        curl steering from a time-looped 3D OpenSimplex2 field.
 */

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <iterator>
#include <string_view>
#include <tuple>

#include "core/animation/branch_growth.h"
#include "core/color/color_space.h"
#include "core/engine/engine.h"
#include "core/math/geometry.h"
#include "core/render/filter/screen_direct_aa_sink.h"
#include "core/render/plot/branch_forest.h"
#include "core/render/scan/branch_forest.h"

namespace ForkFestDetail {

/** @brief 4-stop sRGB ramp matching the daydream workbench palette bank. */
struct StopPaletteSource {
  std::array<std::array<float, 3>, 4> srgb_stops; ///< Evenly spaced sRGB stops.

  /** @brief Samples the four-stop ramp and decodes the result to linear RGB.
   * @param t Ramp position, clamped to [0, 1].
   * @return Opaque linear color. */
  HS_SIZE_FLASH_MEMBER Color4 get(float t) const {
    const float clamped = hs::clamp(t, 0.0f, 1.0f);
    const float scaled = clamped * 3.0f;
    const size_t i0 = std::min<size_t>(2u, static_cast<size_t>(scaled));
    const size_t i1 = i0 + 1u;
    const float u = scaled - static_cast<float>(i0);
    const auto &a = srgb_stops[i0];
    const auto &b = srgb_stops[i1];
    const float r = (a[0] + (b[0] - a[0]) * u);
    const float g = (a[1] + (b[1] - a[1]) * u);
    const float bl = (a[2] + (b[2] - a[2]) * u);
    return Color4(
        Pixel(round_linear_channel(srgb_to_linear_float(r) * 65535.0f),
              round_linear_channel(srgb_to_linear_float(g) * 65535.0f),
              round_linear_channel(srgb_to_linear_float(bl) * 65535.0f)),
        1.0f);
  }
};

/// Authored ramps indexed by branch palette.
inline constexpr std::array<StopPaletteSource, 6> PALETTE_SOURCES{{
    {{{{0.92f, 1.00f, 0.98f},
       {0.18f, 0.94f, 0.78f},
       {0.08f, 0.56f, 0.92f},
       {0.16f, 0.18f, 0.58f}}}},
    {{{{1.00f, 0.98f, 1.00f},
       {0.76f, 0.52f, 1.00f},
       {0.36f, 0.28f, 0.98f},
       {0.12f, 0.18f, 0.62f}}}},
    {{{{1.00f, 0.97f, 0.78f},
       {1.00f, 0.62f, 0.16f},
       {0.90f, 0.20f, 0.14f},
       {0.36f, 0.08f, 0.18f}}}},
    {{{{1.00f, 0.95f, 0.88f},
       {1.00f, 0.54f, 0.58f},
       {0.86f, 0.22f, 0.56f},
       {0.34f, 0.12f, 0.44f}}}},
    {{{{0.96f, 0.99f, 1.00f},
       {0.58f, 0.88f, 1.00f},
       {0.18f, 0.58f, 0.88f},
       {0.08f, 0.26f, 0.48f}}}},
    {{{{0.96f, 1.00f, 0.72f},
       {0.64f, 0.90f, 0.24f},
       {0.88f, 0.60f, 0.14f},
       {0.44f, 0.24f, 0.12f}}}},
}};

/// Radians per degree.
inline constexpr float DEG_TO_RAD_FACTOR = math::PI_F / 180.0f;

} // namespace ForkFestDetail

/**
 * @brief Animated spherical branching forest effect backed by
 *        Animation::BranchGrowth and Plot::BranchForest.
 * @tparam W Canvas width in pixels.
 * @tparam H Canvas height in pixels.
 */
template <int W, int H>
class ForkFest
    : public ChoreographedEffect<ForkFest<W, H>, Animation::BranchingParams> {
  using Choreography =
      ChoreographedEffect<ForkFest<W, H>, Animation::BranchingParams>;
  friend Choreography;

public:
  /// Simulator identity and compatibility keys.
  static constexpr hs::EffectIdentity EFFECT_IDENTITY =
      hs::effect_identities::ForkFest::VALUE;
  /// Canonical machine ID.
  static constexpr std::string_view EFFECT_ID = EFFECT_IDENTITY.machine_id;
  /// Version of the saved parameter layout.
  static constexpr uint32_t PARAMETER_SCHEMA_VERSION = 1u;
  /// Frames each preset holds before its departure.
  static constexpr uint16_t PRESET_DWELL_FRAMES = 480u;
  /// Simulation frames per second.
  static constexpr float SIM_FPS = 16.0f;

  /// Live branching controls.
  using Params = Animation::BranchingParams;

  /// Byte capacity of the packed branch pool.
  static constexpr int POOL_BYTES = 197632;
  /// Maximum number of block handles.
  static constexpr int BLOCK_CAP = 1536;
  /// Maximum number of tip slots.
  static constexpr int TIP_CAP = 512;
  /// Maximum number of pending growth events.
  static constexpr int EVENT_CAP = 768;
  /// Branch simulation configured for this effect's capacity.
  using Forest =
      Animation::BranchGrowth<W, POOL_BYTES, BLOCK_CAP, TIP_CAP, EVENT_CAP>;

  /// Bytes reserved for scratch arena A.
  static constexpr size_t SCRATCH_A_BYTES = DEFAULT_SCRATCH_A_SIZE;
  /// Bytes reserved for scratch arena B.
  static constexpr size_t SCRATCH_B_BYTES = DEFAULT_SCRATCH_B_SIZE;
  /// Persistent arena budget for the device.
  static constexpr size_t DEVICE_PERSISTENT_BYTES =
      ArenaSplit{SCRATCH_A_BYTES, SCRATCH_B_BYTES}.device_persistent();
  /// Persistent forest allocation bound, including alignment padding.
  static constexpr size_t FOREST_ALLOC_BYTES =
      sizeof(Forest) + alignof(Forest) + static_cast<size_t>(POOL_BYTES) +
      alignof(uint32_t) +
      static_cast<size_t>(BLOCK_CAP) * sizeof(Animation::BranchHandle) +
      alignof(Animation::BranchHandle) +
      static_cast<size_t>(TIP_CAP) * sizeof(Animation::BranchTip) +
      alignof(Animation::BranchTip) +
      static_cast<size_t>(EVENT_CAP) * sizeof(Animation::BranchEvent) +
      alignof(Animation::BranchEvent);

  /// Interpolation used when a preset departs.
  static constexpr Segue::Preset::Lerp DEPARTURE{192};

  /// Preset identities, indexed by preset number.
  static constexpr std::array<std::string_view, 9> PRESET_IDS{
      {"storm", "relay", "tendrils", "cesaro", "meander", "vicsek", "romanesco",
       "lichtenberg", "mycelium"}};

  /// Controls for the Storm preset.
  static constexpr Params STORM_PARAMS{
      .growth_mode = Animation::BranchGrowthMode::RELAY,
      .root_layout = Animation::BranchRootLayout::BIPOLAR,
      .seeds = 16u,
      .max_depth = 9u,
      .branches = 2u,
      .branch_angle_rad = 34.0f * ForkFestDetail::DEG_TO_RAD_FACTOR,
      .asymmetry = 0.08f,
      .spiral = 0.0f,
      .span_arc = 1.55f,
      .fork_scale = 0.62f,
      .speed_scale = 0.82f,
      .angle_jitter = 0.35f,
      .interval_jitter = 0.28f,
      .termination_chance = 0.1f,
      .midpoint_mode = Animation::BranchMidpointMode::LIGHTNING,
      .subdivisions = 5u,
      .fork_depth = 3u,
      .jaggedness = 0.28f,
      .roughness = 0.86f,
      .midpoint_fork = 0.58f,
      .midpoint_bias = 0.0f,
      .leader_bias = 0.72f,
      .tropism = 0.0f,
      .growth_speed = 2.6f,
      .spawn_rate = 3.4f,
      .max_active_tips = 512u,
      .fade_curve = Animation::BranchFadeCurve::AFTERGLOW,
      .fade_seconds = 1.9f,
      .fork_ttl = 0.56f,
      .noise_type = Animation::BranchNoiseType::RIDGED,
      .steering_mode = Animation::BranchSteeringMode::MODULATED,
      .animate_noise = true,
      .noise_drift = 0.3f,
      .noise_scale = 3.2f,
      .noise_strength = 1.35f,
      .noise_speed = 1.15f,
      .octaves = 3u,
      .lacunarity = 2.1f,
      .gain = 0.55f,
      .smoothing = 0.25f,
      .seed = 1337u,
      .color_mode = Animation::BranchColorMode::AGE,
      .palette = Animation::BranchPalette::PLASMA,
      .stroke = Animation::BranchStroke::PLOT,
      .line_width = 2.4f,
      .width_taper = 0.78f,
      .glow_intensity = 1.15f,
  };

  /// Controls for the Relay preset.
  static constexpr Params RELAY_PARAMS{
      .growth_mode = Animation::BranchGrowthMode::RELAY,
      .root_layout = Animation::BranchRootLayout::SINGLE,
      .seeds = 2u,
      .max_depth = 1u,
      .branches = 2u,
      .branch_angle_rad = 38.0f * ForkFestDetail::DEG_TO_RAD_FACTOR,
      .asymmetry = 0.06f,
      .spiral = 0.12f,
      .span_arc = 1.15f,
      .fork_scale = 0.66f,
      .speed_scale = 0.86f,
      .angle_jitter = 0.3f,
      .interval_jitter = 0.22f,
      .termination_chance = 0.08f,
      .midpoint_mode = Animation::BranchMidpointMode::LIGHTNING,
      .subdivisions = 5u,
      .fork_depth = 3u,
      .jaggedness = 0.3f,
      .roughness = 0.88f,
      .midpoint_fork = 0.62f,
      .midpoint_bias = 0.0f,
      .leader_bias = 0.76f,
      .tropism = 0.0f,
      .growth_speed = 2.2f,
      .spawn_rate = 2.5f,
      .max_active_tips = 384u,
      .fade_curve = Animation::BranchFadeCurve::AFTERGLOW,
      .fade_seconds = 3.4f,
      .fork_ttl = 0.62f,
      .noise_type = Animation::BranchNoiseType::SIMPLEX,
      .steering_mode = Animation::BranchSteeringMode::DEFLECT,
      .animate_noise = true,
      .noise_drift = 0.24f,
      .noise_scale = 2.8f,
      .noise_strength = 1.25f,
      .noise_speed = 0.95f,
      .octaves = 3u,
      .lacunarity = 2.0f,
      .gain = 0.52f,
      .smoothing = 0.35f,
      .seed = 1337u,
      .color_mode = Animation::BranchColorMode::AGE,
      .palette = Animation::BranchPalette::PLASMA,
      .stroke = Animation::BranchStroke::PLOT,
      .line_width = 2.3f,
      .width_taper = 0.76f,
      .glow_intensity = 1.1f,
  };

  /// Controls for the Tendrils preset.
  static constexpr Params TENDRILS_PARAMS{
      .growth_mode = Animation::BranchGrowthMode::RELAY,
      .root_layout = Animation::BranchRootLayout::EQUATOR,
      .seeds = 3u,
      .max_depth = 1u,
      .branches = 2u,
      .branch_angle_rad = 34.0f * ForkFestDetail::DEG_TO_RAD_FACTOR,
      .asymmetry = 0.0f,
      .spiral = 0.14f,
      .span_arc = 1.35f,
      .fork_scale = 0.68f,
      .speed_scale = 0.9f,
      .angle_jitter = 0.22f,
      .interval_jitter = 0.18f,
      .termination_chance = 0.06f,
      .midpoint_mode = Animation::BranchMidpointMode::LIGHTNING,
      .subdivisions = 0u,
      .fork_depth = 2u,
      .jaggedness = 0.24f,
      .roughness = 0.9f,
      .midpoint_fork = 0.56f,
      .midpoint_bias = 0.0f,
      .leader_bias = 0.65f,
      .tropism = 0.0f,
      .growth_speed = 1.2f,
      .spawn_rate = 2.0f,
      .max_active_tips = 320u,
      .fade_curve = Animation::BranchFadeCurve::SMOOTH,
      .fade_seconds = 5.2f,
      .fork_ttl = 0.74f,
      .noise_type = Animation::BranchNoiseType::CURL,
      .steering_mode = Animation::BranchSteeringMode::DEFLECT,
      .animate_noise = true,
      .noise_drift = 0.22f,
      .noise_scale = 2.3f,
      .noise_strength = 1.55f,
      .noise_speed = 0.65f,
      .octaves = 3u,
      .lacunarity = 2.0f,
      .gain = 0.5f,
      .smoothing = 0.72f,
      .seed = 1337u,
      .color_mode = Animation::BranchColorMode::AGE,
      .palette = Animation::BranchPalette::BIOLUMINESCENT,
      .stroke = Animation::BranchStroke::PLOT,
      .line_width = 2.3f,
      .width_taper = 0.72f,
      .glow_intensity = 0.85f,
  };

  /// Controls for the Cesaro preset.
  static constexpr Params CESARO_PARAMS{
      .growth_mode = Animation::BranchGrowthMode::BURST,
      .root_layout = Animation::BranchRootLayout::LOOP,
      .seeds = 4u,
      .max_depth = 1u,
      .branches = 2u,
      .branch_angle_rad = 82.0f * ForkFestDetail::DEG_TO_RAD_FACTOR,
      .asymmetry = 0.0f,
      .spiral = 0.0f,
      .span_arc = 1.57f,
      .fork_scale = 0.42f,
      .speed_scale = 0.88f,
      .angle_jitter = 0.0f,
      .interval_jitter = 0.0f,
      .termination_chance = 0.0f,
      .midpoint_mode = Animation::BranchMidpointMode::KOCH,
      .subdivisions = 4u,
      .fork_depth = 2u,
      .jaggedness = 0.44f,
      .roughness = 0.98f,
      .midpoint_fork = 0.14f,
      .midpoint_bias = -0.25f,
      .leader_bias = 0.9f,
      .tropism = 0.0f,
      .growth_speed = 1.35f,
      .spawn_rate = 1.2f,
      .max_active_tips = 384u,
      .fade_curve = Animation::BranchFadeCurve::CRISP,
      .fade_seconds = 5.5f,
      .fork_ttl = 0.78f,
      .noise_type = Animation::BranchNoiseType::RIDGED,
      .steering_mode = Animation::BranchSteeringMode::DEFLECT,
      .animate_noise = true,
      .noise_drift = 0.1f,
      .noise_scale = 2.4f,
      .noise_strength = 0.25f,
      .noise_speed = 0.4f,
      .octaves = 2u,
      .lacunarity = 2.0f,
      .gain = 0.5f,
      .smoothing = 0.92f,
      .seed = 1337u,
      .color_mode = Animation::BranchColorMode::AGE,
      .palette = Animation::BranchPalette::LICHEN,
      .stroke = Animation::BranchStroke::PLOT,
      .line_width = 2.0f,
      .width_taper = 0.65f,
      .glow_intensity = 0.9f,
  };

  /// Controls for the Meander preset.
  static constexpr Params MEANDER_PARAMS{
      .growth_mode = Animation::BranchGrowthMode::CONTINUOUS,
      .root_layout = Animation::BranchRootLayout::CAGE,
      .seeds = 8u,
      .max_depth = 1u,
      .branches = 2u,
      .branch_angle_rad = 60.0f * ForkFestDetail::DEG_TO_RAD_FACTOR,
      .asymmetry = 0.0f,
      .spiral = 0.0f,
      .span_arc = 1.57f,
      .fork_scale = 0.5f,
      .speed_scale = 0.86f,
      .angle_jitter = 0.08f,
      .interval_jitter = 0.06f,
      .termination_chance = 0.0f,
      .midpoint_mode = Animation::BranchMidpointMode::FLOWSNAKE,
      .subdivisions = 4u,
      .fork_depth = 2u,
      .jaggedness = 0.34f,
      .roughness = 0.96f,
      .midpoint_fork = 0.24f,
      .midpoint_bias = 0.0f,
      .leader_bias = 0.8f,
      .tropism = 0.0f,
      .growth_speed = 1.15f,
      .spawn_rate = 2.2f,
      .max_active_tips = 384u,
      .fade_curve = Animation::BranchFadeCurve::SMOOTH,
      .fade_seconds = 6.2f,
      .fork_ttl = 0.72f,
      .noise_type = Animation::BranchNoiseType::CURL,
      .steering_mode = Animation::BranchSteeringMode::ALIGN,
      .animate_noise = true,
      .noise_drift = 0.15f,
      .noise_scale = 2.2f,
      .noise_strength = 0.65f,
      .noise_speed = 0.48f,
      .octaves = 3u,
      .lacunarity = 2.0f,
      .gain = 0.5f,
      .smoothing = 0.85f,
      .seed = 1337u,
      .color_mode = Animation::BranchColorMode::AGE,
      .palette = Animation::BranchPalette::BIOLUMINESCENT,
      .stroke = Animation::BranchStroke::PLOT,
      .line_width = 2.1f,
      .width_taper = 0.6f,
      .glow_intensity = 0.8f,
  };

  /// Controls for the Vicsek preset.
  static constexpr Params VICSEK_PARAMS{
      .growth_mode = Animation::BranchGrowthMode::BURST,
      .root_layout = Animation::BranchRootLayout::SINGLE,
      .seeds = 6u,
      .max_depth = 4u,
      .branches = 3u,
      .branch_angle_rad = 60.0f * ForkFestDetail::DEG_TO_RAD_FACTOR,
      .asymmetry = 0.0f,
      .spiral = 0.0f,
      .span_arc = 0.34f,
      .fork_scale = 0.66f,
      .speed_scale = 0.86f,
      .angle_jitter = 0.02f,
      .interval_jitter = 0.02f,
      .termination_chance = 0.0f,
      .midpoint_mode = Animation::BranchMidpointMode::KOCH,
      .subdivisions = 2u,
      .fork_depth = 2u,
      .jaggedness = 0.2f,
      .roughness = 0.95f,
      .midpoint_fork = 0.28f,
      .midpoint_bias = 0.0f,
      .leader_bias = 0.82f,
      .tropism = 0.0f,
      .growth_speed = 0.85f,
      .spawn_rate = 1.5f,
      .max_active_tips = 512u,
      .fade_curve = Animation::BranchFadeCurve::CRISP,
      .fade_seconds = 6.8f,
      .fork_ttl = 0.8f,
      .noise_type = Animation::BranchNoiseType::RIDGED,
      .steering_mode = Animation::BranchSteeringMode::MODULATED,
      .animate_noise = true,
      .noise_drift = 0.06f,
      .noise_scale = 3.4f,
      .noise_strength = 0.45f,
      .noise_speed = 0.3f,
      .octaves = 2u,
      .lacunarity = 2.0f,
      .gain = 0.45f,
      .smoothing = 0.85f,
      .seed = 1337u,
      .color_mode = Animation::BranchColorMode::DEPTH,
      .palette = Animation::BranchPalette::GLACIER,
      .stroke = Animation::BranchStroke::PLOT,
      .line_width = 2.0f,
      .width_taper = 0.78f,
      .glow_intensity = 0.9f,
  };

  /// Controls for the Romanesco preset.
  static constexpr Params ROMANESCO_PARAMS{
      .growth_mode = Animation::BranchGrowthMode::CONTINUOUS,
      .root_layout = Animation::BranchRootLayout::SYMMETRIC,
      .seeds = 5u,
      .max_depth = 7u,
      .branches = 2u,
      .branch_angle_rad = 54.0f * ForkFestDetail::DEG_TO_RAD_FACTOR,
      .asymmetry = 0.58f,
      .spiral = 1.05f,
      .span_arc = 0.28f,
      .fork_scale = 0.78f,
      .speed_scale = 0.92f,
      .angle_jitter = 0.06f,
      .interval_jitter = 0.08f,
      .termination_chance = 0.04f,
      .midpoint_mode = Animation::BranchMidpointMode::LIGHTNING,
      .subdivisions = 0u,
      .fork_depth = 0u,
      .jaggedness = 0.24f,
      .roughness = 0.9f,
      .midpoint_fork = 0.0f,
      .midpoint_bias = 0.0f,
      .leader_bias = 0.88f,
      .tropism = 0.0f,
      .growth_speed = 1.05f,
      .spawn_rate = 2.0f,
      .max_active_tips = 320u,
      .fade_curve = Animation::BranchFadeCurve::SMOOTH,
      .fade_seconds = 6.4f,
      .fork_ttl = 0.68f,
      .noise_type = Animation::BranchNoiseType::CURL,
      .steering_mode = Animation::BranchSteeringMode::DEFLECT,
      .animate_noise = true,
      .noise_drift = 0.15f,
      .noise_scale = 1.9f,
      .noise_strength = 0.65f,
      .noise_speed = 0.45f,
      .octaves = 3u,
      .lacunarity = 2.0f,
      .gain = 0.5f,
      .smoothing = 0.8f,
      .seed = 1337u,
      .color_mode = Animation::BranchColorMode::AGE,
      .palette = Animation::BranchPalette::LICHEN,
      .stroke = Animation::BranchStroke::SCAN,
      .line_width = 2.4f,
      .width_taper = 0.78f,
      .glow_intensity = 0.75f,
  };

  /// Controls for the Lichtenberg preset.
  static constexpr Params LICHTENBERG_PARAMS{
      .growth_mode = Animation::BranchGrowthMode::CONTINUOUS,
      .root_layout = Animation::BranchRootLayout::SCATTER,
      .seeds = 3u,
      .max_depth = 4u,
      .branches = 2u,
      .branch_angle_rad = 40.0f * ForkFestDetail::DEG_TO_RAD_FACTOR,
      .asymmetry = 0.12f,
      .spiral = 0.0f,
      .span_arc = 0.42f,
      .fork_scale = 0.7f,
      .speed_scale = 0.88f,
      .angle_jitter = 0.32f,
      .interval_jitter = 0.28f,
      .termination_chance = 0.12f,
      .midpoint_mode = Animation::BranchMidpointMode::LIGHTNING,
      .subdivisions = 4u,
      .fork_depth = 4u,
      .jaggedness = 0.24f,
      .roughness = 0.9f,
      .midpoint_fork = 0.48f,
      .midpoint_bias = 0.08f,
      .leader_bias = 0.55f,
      .tropism = 0.0f,
      .growth_speed = 1.25f,
      .spawn_rate = 2.4f,
      .max_active_tips = 384u,
      .fade_curve = Animation::BranchFadeCurve::AFTERGLOW,
      .fade_seconds = 4.8f,
      .fork_ttl = 0.52f,
      .noise_type = Animation::BranchNoiseType::RIDGED,
      .steering_mode = Animation::BranchSteeringMode::MODULATED,
      .animate_noise = true,
      .noise_drift = 0.2f,
      .noise_scale = 3.6f,
      .noise_strength = 1.6f,
      .noise_speed = 0.7f,
      .octaves = 4u,
      .lacunarity = 2.15f,
      .gain = 0.55f,
      .smoothing = 0.3f,
      .seed = 1337u,
      .color_mode = Animation::BranchColorMode::AGE,
      .palette = Animation::BranchPalette::EMBER,
      .stroke = Animation::BranchStroke::SCAN,
      .line_width = 2.3f,
      .width_taper = 0.84f,
      .glow_intensity = 1.05f,
  };

  /// Controls for the Mycelium preset.
  static constexpr Params MYCELIUM_PARAMS{
      .growth_mode = Animation::BranchGrowthMode::CONTINUOUS,
      .root_layout = Animation::BranchRootLayout::SCATTER,
      .seeds = 4u,
      .max_depth = 6u,
      .branches = 2u,
      .branch_angle_rad = 32.0f * ForkFestDetail::DEG_TO_RAD_FACTOR,
      .asymmetry = 0.0f,
      .spiral = 0.0f,
      .span_arc = 0.24f,
      .fork_scale = 0.78f,
      .speed_scale = 0.9f,
      .angle_jitter = 0.22f,
      .interval_jitter = 0.24f,
      .termination_chance = 0.08f,
      .midpoint_mode = Animation::BranchMidpointMode::LIGHTNING,
      .subdivisions = 0u,
      .fork_depth = 1u,
      .jaggedness = 0.25f,
      .roughness = 0.88f,
      .midpoint_fork = 0.25f,
      .midpoint_bias = 0.0f,
      .leader_bias = 0.28f,
      .tropism = 0.0f,
      .growth_speed = 0.92f,
      .spawn_rate = 2.2f,
      .max_active_tips = 256u,
      .fade_curve = Animation::BranchFadeCurve::SMOOTH,
      .fade_seconds = 5.5f,
      .fork_ttl = 0.76f,
      .noise_type = Animation::BranchNoiseType::CURL,
      .steering_mode = Animation::BranchSteeringMode::DEFLECT,
      .animate_noise = true,
      .noise_drift = 0.22f,
      .noise_scale = 2.4f,
      .noise_strength = 1.45f,
      .noise_speed = 0.55f,
      .octaves = 3u,
      .lacunarity = 2.05f,
      .gain = 0.52f,
      .smoothing = 0.68f,
      .seed = 1337u,
      .color_mode = Animation::BranchColorMode::AGE,
      .palette = Animation::BranchPalette::BIOLUMINESCENT,
      .stroke = Animation::BranchStroke::SCAN,
      .line_width = 2.2f,
      .width_taper = 0.72f,
      .glow_intensity = 0.75f,
  };

  /// Authored parameter rows and their departures.
  static constexpr std::array<PresetEntry<Params>, 9> PRESETS{{
      {STORM_PARAMS, DEPARTURE},
      {RELAY_PARAMS, DEPARTURE},
      {TENDRILS_PARAMS, DEPARTURE},
      {CESARO_PARAMS, DEPARTURE},
      {MEANDER_PARAMS, DEPARTURE},
      {VICSEK_PARAMS, DEPARTURE},
      {ROMANESCO_PARAMS, DEPARTURE},
      {LICHTENBERG_PARAMS, DEPARTURE},
      {MYCELIUM_PARAMS, DEPARTURE},
  }};
  static_assert(PRESET_IDS.size() == PRESETS.size());

  /// Growth mode labels in enum order.
  static constexpr const char *GROWTH_MODE_OPTIONS[] = {"Continuous", "Relay",
                                                        "Burst"};
  /// Growth mode constants used by C++ export.
  static constexpr const char *GROWTH_MODE_EXPORTS[] = {
      "Animation::BranchGrowthMode::CONTINUOUS",
      "Animation::BranchGrowthMode::RELAY",
      "Animation::BranchGrowthMode::BURST"};
  /// Root layout labels in enum order.
  static constexpr const char *ROOT_LAYOUT_OPTIONS[] = {
      "Scatter", "Single", "Bipolar", "Equator", "Symmetric", "Loop", "Cage"};
  /// Root layout constants used by C++ export.
  static constexpr const char *ROOT_LAYOUT_EXPORTS[] = {
      "Animation::BranchRootLayout::SCATTER",
      "Animation::BranchRootLayout::SINGLE",
      "Animation::BranchRootLayout::BIPOLAR",
      "Animation::BranchRootLayout::EQUATOR",
      "Animation::BranchRootLayout::SYMMETRIC",
      "Animation::BranchRootLayout::LOOP",
      "Animation::BranchRootLayout::CAGE"};
  /// Midpoint mode labels in enum order.
  static constexpr const char *MIDPOINT_MODE_OPTIONS[] = {
      "Lightning", "Dragon", "Levy", "Koch", "Flowsnake"};
  /// Midpoint mode constants used by C++ export.
  static constexpr const char *MIDPOINT_MODE_EXPORTS[] = {
      "Animation::BranchMidpointMode::LIGHTNING",
      "Animation::BranchMidpointMode::DRAGON",
      "Animation::BranchMidpointMode::LEVY",
      "Animation::BranchMidpointMode::KOCH",
      "Animation::BranchMidpointMode::FLOWSNAKE"};
  /// Fade curve labels in enum order.
  static constexpr const char *FADE_CURVE_OPTIONS[] = {"Smooth", "Linear",
                                                       "Afterglow", "Crisp"};
  /// Fade curve constants used by C++ export.
  static constexpr const char *FADE_CURVE_EXPORTS[] = {
      "Animation::BranchFadeCurve::SMOOTH",
      "Animation::BranchFadeCurve::LINEAR",
      "Animation::BranchFadeCurve::AFTERGLOW",
      "Animation::BranchFadeCurve::CRISP"};
  /// Noise type labels in enum order.
  static constexpr const char *NOISE_TYPE_OPTIONS[] = {
      "None", "Simplex", "Curl", "Ridged", "Warped"};
  /// Noise type constants used by C++ export.
  static constexpr const char *NOISE_TYPE_EXPORTS[] = {
      "Animation::BranchNoiseType::NONE", "Animation::BranchNoiseType::SIMPLEX",
      "Animation::BranchNoiseType::CURL", "Animation::BranchNoiseType::RIDGED",
      "Animation::BranchNoiseType::WARPED"};
  /// Steering mode labels in enum order.
  static constexpr const char *STEERING_MODE_OPTIONS[] = {"Deflect", "Align",
                                                          "Modulated"};
  /// Steering mode constants used by C++ export.
  static constexpr const char *STEERING_MODE_EXPORTS[] = {
      "Animation::BranchSteeringMode::DEFLECT",
      "Animation::BranchSteeringMode::ALIGN",
      "Animation::BranchSteeringMode::MODULATED"};
  /// Color mode labels in enum order.
  static constexpr const char *COLOR_MODE_OPTIONS[] = {"Depth", "Age", "Noise",
                                                       "Lineage"};
  /// Color mode constants used by C++ export.
  static constexpr const char *COLOR_MODE_EXPORTS[] = {
      "Animation::BranchColorMode::DEPTH", "Animation::BranchColorMode::AGE",
      "Animation::BranchColorMode::NOISE",
      "Animation::BranchColorMode::LINEAGE"};
  /// Palette labels in enum order.
  static constexpr const char *PALETTE_OPTIONS[] = {
      "Bioluminescent", "Plasma", "Ember", "Coral", "Glacier", "Lichen"};
  /// Palette constants used by C++ export.
  static constexpr const char *PALETTE_EXPORTS[] = {
      "Animation::BranchPalette::BIOLUMINESCENT",
      "Animation::BranchPalette::PLASMA",
      "Animation::BranchPalette::EMBER",
      "Animation::BranchPalette::CORAL",
      "Animation::BranchPalette::GLACIER",
      "Animation::BranchPalette::LICHEN"};
  static_assert(ForkFestDetail::PALETTE_SOURCES.size() ==
                std::size(PALETTE_OPTIONS));
  /// Stroke labels in enum order.
  static constexpr const char *STROKE_OPTIONS[] = {"Plot", "Scan"};
  /// Stroke constants used by C++ export.
  static constexpr const char *STROKE_EXPORTS[] = {
      "Animation::BranchStroke::PLOT", "Animation::BranchStroke::SCAN"};

  /** @brief Parameter metadata for registration, validation, and transitions.
   * @return Field descriptors in registration order. */
  static constexpr auto parameter_fields() {
    auto make_enum_spec = []<typename EnumT, size_t N>(
                              const char *const(&labels)[N],
                              const char *const(&exports)[N]) {
      ParamSpec<EnumT> s =
          ParamSpec<EnumT>::enumerated(labels, static_cast<int>(N), exports);
      s.animated = true;
      return s;
    };

    return std::tuple{
        Control::Field<Params, Animation::BranchGrowthMode>{
            .id = "growth_mode",
            .member = &Params::growth_mode,
            .name = "Growth Mode",
            .spec =
                make_enum_spec.template operator()<Animation::BranchGrowthMode>(
                    GROWTH_MODE_OPTIONS, GROWTH_MODE_EXPORTS),
            .curve = Control::FieldCurve::SNAP},
        Control::Field<Params, Animation::BranchRootLayout>{
            .id = "root_layout",
            .member = &Params::root_layout,
            .name = "Root Layout",
            .spec =
                make_enum_spec.template operator()<Animation::BranchRootLayout>(
                    ROOT_LAYOUT_OPTIONS, ROOT_LAYOUT_EXPORTS),
            .curve = Control::FieldCurve::SNAP},
        Control::Field<Params, uint8_t>{
            .id = "seeds",
            .member = &Params::seeds,
            .name = "Seeds",
            .spec = {.min = 1, .max = 16, .animated = true},
            .curve = Control::FieldCurve::SNAP},
        Control::Field<Params, uint8_t>{
            .id = "max_depth",
            .member = &Params::max_depth,
            .name = "Depth",
            .spec = {.min = 1, .max = 9, .animated = true},
            .curve = Control::FieldCurve::SNAP},
        Control::Field<Params, uint8_t>{
            .id = "branches",
            .member = &Params::branches,
            .name = "Branches",
            .spec = {.min = 1, .max = 6, .animated = true},
            .curve = Control::FieldCurve::SNAP},
        Control::Field<Params, float>{
            .id = "branch_angle_rad",
            .member = &Params::branch_angle_rad,
            .name = "Angle",
            .spec = {.min = 5.0f * ForkFestDetail::DEG_TO_RAD_FACTOR,
                     .max = 160.0f * ForkFestDetail::DEG_TO_RAD_FACTOR,
                     .animated = true}},
        Control::Field<Params, float>{
            .id = "asymmetry",
            .member = &Params::asymmetry,
            .name = "Skew",
            .spec = {.min = -1.0f, .max = 1.0f, .animated = true}},
        Control::Field<Params, float>{
            .id = "spiral",
            .member = &Params::spiral,
            .name = "Spiral",
            .spec = {.min = -1.5f, .max = 1.5f, .animated = true}},
        Control::Field<Params, float>{
            .id = "span_arc",
            .member = &Params::span_arc,
            .name = "Span Arc",
            .spec = {.min = 0.05f, .max = 2.4f, .animated = true},
            .curve = Control::FieldCurve::SNAP},
        Control::Field<Params, float>{
            .id = "fork_scale",
            .member = &Params::fork_scale,
            .name = "Fork Scale",
            .spec = {.min = 0.35f, .max = 1.05f, .animated = true}},
        Control::Field<Params, float>{
            .id = "speed_scale",
            .member = &Params::speed_scale,
            .name = "Vel Scale",
            .spec = {.min = 0.4f, .max = 1.15f, .animated = true}},
        Control::Field<Params, float>{
            .id = "angle_jitter",
            .member = &Params::angle_jitter,
            .name = "Ang Jitter",
            .spec = {.min = 0.0f, .max = 1.0f, .animated = true}},
        Control::Field<Params, float>{
            .id = "interval_jitter",
            .member = &Params::interval_jitter,
            .name = "Span Jitter",
            .spec = {.min = 0.0f, .max = 1.0f, .animated = true}},
        Control::Field<Params, float>{
            .id = "termination_chance",
            .member = &Params::termination_chance,
            .name = "Prune",
            .spec = {.min = 0.0f, .max = 0.6f, .animated = true}},
        Control::Field<Params, Animation::BranchMidpointMode>{
            .id = "midpoint_mode",
            .member = &Params::midpoint_mode,
            .name = "Mid Mode",
            .spec = make_enum_spec
                        .template operator()<Animation::BranchMidpointMode>(
                            MIDPOINT_MODE_OPTIONS, MIDPOINT_MODE_EXPORTS),
            .curve = Control::FieldCurve::SNAP},
        Control::Field<Params, uint8_t>{
            .id = "subdivisions",
            .member = &Params::subdivisions,
            .name = "Mid Lvls",
            .spec = {.min = 0, .max = 8, .animated = true},
            .curve = Control::FieldCurve::SNAP},
        Control::Field<Params, uint8_t>{
            .id = "fork_depth",
            .member = &Params::fork_depth,
            .name = "Fork Depth",
            .spec = {.min = 0, .max = 5, .animated = true},
            .curve = Control::FieldCurve::SNAP},
        Control::Field<Params, float>{
            .id = "jaggedness",
            .member = &Params::jaggedness,
            .name = "Mid Disp",
            .spec = {.min = 0.0f, .max = 0.65f, .animated = true}},
        Control::Field<Params, float>{
            .id = "roughness",
            .member = &Params::roughness,
            .name = "Roughness",
            .spec = {.min = 0.35f, .max = 1.15f, .animated = true}},
        Control::Field<Params, float>{
            .id = "midpoint_fork",
            .member = &Params::midpoint_fork,
            .name = "Mid Fork",
            .spec = {.min = 0.0f, .max = 1.0f, .animated = true}},
        Control::Field<Params, float>{
            .id = "midpoint_bias",
            .member = &Params::midpoint_bias,
            .name = "Mid Bias",
            .spec = {.min = -0.35f, .max = 0.35f, .animated = true}},
        Control::Field<Params, float>{
            .id = "leader_bias",
            .member = &Params::leader_bias,
            .name = "Leader",
            .spec = {.min = 0.0f, .max = 1.0f, .animated = true}},
        Control::Field<Params, float>{
            .id = "tropism",
            .member = &Params::tropism,
            .name = "Tropism",
            .spec = {.min = -1.0f, .max = 1.0f, .animated = true}},
        Control::Field<Params, float>{
            .id = "growth_speed",
            .member = &Params::growth_speed,
            .name = "Speed",
            .spec = {.min = 0.1f, .max = 4.0f, .animated = true}},
        Control::Field<Params, float>{
            .id = "spawn_rate",
            .member = &Params::spawn_rate,
            .name = "Spawn Rate",
            .spec = {.min = 0.2f, .max = 16.0f, .animated = true}},
        Control::Field<Params, uint16_t>{
            .id = "max_active_tips",
            .member = &Params::max_active_tips,
            .name = "Max Tips",
            .spec = {.min = 16, .max = 512, .animated = true},
            .curve = Control::FieldCurve::SNAP,
            .validation_min = 1,
            .validation_max = 512},
        Control::Field<Params, Animation::BranchFadeCurve>{
            .id = "fade_curve",
            .member = &Params::fade_curve,
            .name = "Fade Curve",
            .spec =
                make_enum_spec.template operator()<Animation::BranchFadeCurve>(
                    FADE_CURVE_OPTIONS, FADE_CURVE_EXPORTS),
            .curve = Control::FieldCurve::SNAP},
        Control::Field<Params, float>{
            .id = "fade_seconds",
            .member = &Params::fade_seconds,
            .name = "Fade Dur",
            .spec = {.min = 0.4f, .max = 16.0f, .animated = true}},
        Control::Field<Params, float>{
            .id = "fork_ttl",
            .member = &Params::fork_ttl,
            .name = "Fork TTL",
            .spec = {.min = 0.25f, .max = 1.0f, .animated = true}},
        Control::Field<Params, Animation::BranchNoiseType>{
            .id = "noise_type",
            .member = &Params::noise_type,
            .name = "Noise Type",
            .spec =
                make_enum_spec.template operator()<Animation::BranchNoiseType>(
                    NOISE_TYPE_OPTIONS, NOISE_TYPE_EXPORTS),
            .curve = Control::FieldCurve::SNAP},
        Control::Field<Params, Animation::BranchSteeringMode>{
            .id = "steering_mode",
            .member = &Params::steering_mode,
            .name = "Steer Mode",
            .spec = make_enum_spec
                        .template operator()<Animation::BranchSteeringMode>(
                            STEERING_MODE_OPTIONS, STEERING_MODE_EXPORTS),
            .curve = Control::FieldCurve::SNAP},
        Control::Field<Params, bool>{
            .id = "animate_noise",
            .member = &Params::animate_noise,
            .name = "Anim Noise",
            .spec = {.min = 0, .max = 1, .animated = true},
            .curve = Control::FieldCurve::SNAP},
        Control::Field<Params, float>{
            .id = "noise_drift",
            .member = &Params::noise_drift,
            .name = "Flow Wind",
            .spec = {.min = 0.0f, .max = 2.0f, .animated = true}},
        Control::Field<Params, float>{
            .id = "noise_scale",
            .member = &Params::noise_scale,
            .name = "Noise Freq",
            .spec = {.min = 0.3f, .max = 10.0f, .animated = true}},
        Control::Field<Params, float>{
            .id = "noise_strength",
            .member = &Params::noise_strength,
            .name = "Warp",
            .spec = {.min = 0.0f, .max = 4.0f, .animated = true}},
        Control::Field<Params, float>{
            .id = "noise_speed",
            .member = &Params::noise_speed,
            .name = "Evolution",
            .spec = {.min = 0.0f, .max = 3.0f, .animated = true}},
        Control::Field<Params, uint8_t>{
            .id = "octaves",
            .member = &Params::octaves,
            .name = "Octaves",
            .spec = {.min = 1, .max = 5, .animated = true},
            .curve = Control::FieldCurve::SNAP},
        Control::Field<Params, float>{
            .id = "lacunarity",
            .member = &Params::lacunarity,
            .name = "Lacunar",
            .spec = {.min = 1.5f, .max = 3.0f, .animated = true}},
        Control::Field<Params, float>{
            .id = "gain",
            .member = &Params::gain,
            .name = "Gain",
            .spec = {.min = 0.2f, .max = 0.85f, .animated = true}},
        Control::Field<Params, float>{
            .id = "smoothing",
            .member = &Params::smoothing,
            .name = "Inertia",
            .spec = {.min = 0.0f, .max = 0.95f, .animated = true}},
        Control::Field<Params, uint32_t>{.id = "seed",
                                         .member = &Params::seed,
                                         .name = nullptr,
                                         .spec = {.min = 0, .max = 0xFFFFFFFFu},
                                         .curve = Control::FieldCurve::SNAP},
        Control::Field<Params, Animation::BranchColorMode>{
            .id = "color_mode",
            .member = &Params::color_mode,
            .name = "Color Mode",
            .spec =
                make_enum_spec.template operator()<Animation::BranchColorMode>(
                    COLOR_MODE_OPTIONS, COLOR_MODE_EXPORTS),
            .curve = Control::FieldCurve::SNAP},
        Control::Field<Params, Animation::BranchPalette>{
            .id = "palette",
            .member = &Params::palette,
            .name = "Palette",
            .spec =
                make_enum_spec.template operator()<Animation::BranchPalette>(
                    PALETTE_OPTIONS, PALETTE_EXPORTS),
            .curve = Control::FieldCurve::SNAP},
        Control::Field<Params, Animation::BranchStroke>{
            .id = "stroke",
            .member = &Params::stroke,
            .name = "Stroke",
            .spec = make_enum_spec.template operator()<Animation::BranchStroke>(
                STROKE_OPTIONS, STROKE_EXPORTS),
            .curve = Control::FieldCurve::SNAP},
        Control::Field<Params, float>{
            .id = "line_width",
            .member = &Params::line_width,
            .name = "Width",
            .spec = {.min = 0.5f, .max = 5.0f, .animated = true}},
        Control::Field<Params, float>{
            .id = "width_taper",
            .member = &Params::width_taper,
            .name = "Taper",
            .spec = {.min = 0.0f, .max = 1.0f, .animated = true}},
        Control::Field<Params, float>{
            .id = "glow_intensity",
            .member = &Params::glow_intensity,
            .name = "Glow",
            .spec = {.min = 0.0f, .max = 1.5f, .animated = true}},
    };
  }

  /** @brief Constructs ForkFest at resolution W x H with anti-aliased pipelines. */
  HS_FLASH_MEMBER ForkFest()
      : Choreography(
            W, H, pipeline_config<decltype(timed_pipeline)>({.strobe = true})) {
  }

  /// Number of registered parameter descriptors.
  static constexpr size_t PARAM_CAPACITY =
      std::tuple_size_v<decltype(parameter_fields())>;

  /** @brief Sizes arenas, bakes palettes, initializes BranchGrowth, and seeds motion. */
  HS_FLASH_MEMBER void init() override {
    ArenaSplit{SCRATCH_A_BYTES, SCRATCH_B_BYTES}.configure();
    begin_choreography();
    if constexpr (PARAM_CAPACITY > ParamList::FIXED_CAPACITY) {
      this->use_parameter_storage(
          persistent_arena,
          persistent_arena.allocate_n<ParamDef>(PARAM_CAPACITY),
          PARAM_CAPACITY);
    }
    this->register_described_params();
#if HS_ENABLE_PARAM_GUI_BRIDGE
    static constexpr ParameterGroup GENERAL{"general", "General", 0};
    static constexpr ParameterGroup SCAN{"scan", "Scan strokes", 1};
    this->set_parameter_group_from(0, &GENERAL);
    this->set_parameter_group_from(this->parameters.size() - 3, &SCAN);
    this->set_last_parameter_group(&GENERAL);
#endif

    for (size_t i = 0; i < palettes.size(); ++i)
      palettes[i].bake(persistent_arena, ForkFestDetail::PALETTE_SOURCES[i]);

    timed_pipeline.init_storage(persistent_arena);
    forest = persistent_arena.make<Forest>();
    forest->init(persistent_arena, SIM_FPS);

    this->timeline.add(0, Animation::RandomWalk<W>(
                              orientation, math::X_AXIS, noise,
                              Animation::RandomWalk<W>::Options::Languid()));

    applied_params = params;
    forest->regrow(params);
    forest_ready = true;
  }

#if HS_ENABLE_PARAM_GUI_BRIDGE
  /** @brief Applies a validated workbench record to the live forest.
   * @param target Full set of branching controls.
   * @param regrow Clear previous growth and restart the simulation clock.
   * @return Whether every field was in range. */
  bool apply_workbench_params(const Params &target, bool regrow) {
    static constexpr auto FIELDS = parameter_fields();
    if (!Control::valid_fields(target, FIELDS))
      return false;
    if (regrow) {
      params = applied_params = target;
      forest->regrow(target);
    } else {
      adopt_params(target);
    }
    return true;
  }

  /** @return Counters for the currently rendered forest. */
  const Animation::BranchGrowthStats &branching_stats() const {
    return forest->stats();
  }
#endif

  /** @brief Advances preset choreography, simulation, and renders the forest. */
  HS_HOT_FLASH_MEMBER void draw_frame() override {
    Canvas canvas(*this);
    flat_pipeline.prepare(canvas);
    {
      HS_PROFILE(ff_advance);
      this->timeline.step(canvas);
      step_choreography();
      sync_params_to_forest();
      forest->advance(1.0f);
    }

    const float frame_span =
        static_cast<float>(forest->frame_end_q8() - forest->frame_start_q8()) *
        (1.0f / static_cast<float>(Animation::BRANCH_TIME_SCALE));

    {
      HS_PROFILE(ff_render);
      bool has_scan = false;
      bool has_plot = false;
      for (const Animation::BranchBlockHeader *b = forest->first_block(); b;
           b = forest->next_block(b)) {
        if (!b->is_live())
          continue;
        if (b->is_scan())
          has_scan = true;
        else
          has_plot = true;
        if (has_scan && has_plot)
          break;
      }

      if (has_scan) {
        const Scan::BranchScanStyle style{params.line_width, params.width_taper,
                                          params.glow_intensity};
        const auto &palette = active_palette();
        const auto color_mode = params.color_mode;
        auto scan_color = [&](Animation::BranchFadeCurve, float age_norm,
                              float noise_unit, float depth_norm,
                              float root_hue, uint8_t generation,
                              float) HS_HOT_INLINE {
          return Color4(palette.get_color(
              palette_coordinate(color_mode, age_norm, noise_unit, depth_norm,
                                 root_hue, generation)));
        };
        Scan::BranchForest::draw<W, H>(*forest, flat_pipeline, canvas, style,
                                       scan_color, &orientation);
      }

      if (has_plot) {
        if (Spacetime::flat_surface()) {
          const math::RotationMatrix rot(orientation.get());
          auto to_world = [&](const math::Vector &p)
                              HS_HOT_INLINE { return rot.apply(p); };
          Plot::BranchChainMeta bound_meta{};
          auto bind_chain = [&](const Plot::BranchChainMeta &meta)
                                HS_HOT_INLINE { bound_meta = meta; };
          auto frag_shader = [&](const math::Vector &,
                                 Fragment &f) HS_HOT_INLINE {
            f.color = shade_sample(bound_meta, f.v1, f.v3, 1.0f);
          };
          Plot::BranchForest::draw_frame_time<W, H, PIECE_MAX_NODES, false>(
              *forest, flat_pipeline, canvas, bind_chain, frag_shader,
              std::nullopt, to_world);
        } else {
          auto col_shade = [&](const Plot::BranchChainAttr &attr,
                               float age_start_frames, float noise_unit,
                               float time) HS_HOT_INLINE {
            const Plot::BranchChainMeta meta = attr.meta(0u, 0u, frame_span);
            return shade_sample(meta, age_start_frames, noise_unit, time);
          };
          Plot::BranchForest::draw_column_time<W, H, COLUMN_CHUNK_VERTICES,
                                               PIECE_MAX_NODES, STEADY_POINTS,
                                               false>(
              *forest, timed_pipeline, flat_pipeline, canvas, col_shade);
        }
      }
    }
  }

private:
  static constexpr size_t PIECE_MAX_NODES = 64u;
  static constexpr size_t COLUMN_CHUNK_VERTICES = 256u;
  static constexpr int STEADY_POINTS = 4;

  static constexpr size_t FOOTPRINT_BYTES =
      Filter::World::Orient::storage_bytes(W) +
      (PARAM_CAPACITY > ParamList::FIXED_CAPACITY
           ? PARAM_CAPACITY * sizeof(ParamDef) + alignof(ParamDef)
           : 0) +
      ForkFestDetail::PALETTE_SOURCES.size() *
          BakedPalette::required_arena_bytes() +
      FOREST_ALLOC_BYTES;
  static_assert(
      FOOTPRINT_BYTES <= DEVICE_PERSISTENT_BYTES,
      "ForkFest persistent footprint exceeds device persistent budget");

  static consteval auto choreography_hooks() {
    return Control::HookSet<
        ForkFest,
        Control::HookBinding<Control::ChoreographyHook::PARAMETER_FIELDS,
                             &ForkFest::parameter_fields>,
        Control::HookBinding<Control::ChoreographyHook::ADOPT_PARAMS,
                             &ForkFest::adopt_params>>{};
  }

  static constexpr bool is_structural_change(const Params &a, const Params &b) {
    return a.growth_mode != b.growth_mode || a.root_layout != b.root_layout ||
           a.midpoint_mode != b.midpoint_mode || a.stroke != b.stroke ||
           a.seeds != b.seeds || a.max_depth != b.max_depth ||
           a.branches != b.branches || a.subdivisions != b.subdivisions ||
           a.fork_depth != b.fork_depth || a.seed != b.seed;
  }

  HS_FLASH_MEMBER void adopt_params(const Params &target) {
    params = target;
    sync_params_to_forest();
  }

  HS_FLASH_MEMBER void sync_params_to_forest() {
    if (!forest_ready || params == applied_params)
      return;
    if (is_structural_change(applied_params, params))
      forest->commit_structural(params);
    else
      forest->set_params(params);
    applied_params = params;
  }

  HS_HOT_INLINE static float
  palette_coordinate(Animation::BranchColorMode mode, float age_norm,
                     float noise_unit, float depth_norm, float root_hue,
                     uint8_t generation) {
    switch (mode) {
    case Animation::BranchColorMode::DEPTH:
      return depth_norm;
    case Animation::BranchColorMode::AGE:
      return age_norm;
    case Animation::BranchColorMode::NOISE:
      return noise_unit;
    case Animation::BranchColorMode::LINEAGE:
      return math::wrap_t(root_hue + static_cast<float>(generation) * 0.08f);
    }
    return 0.0f;
  }

  HS_HOT_INLINE const BakedPaletteStorage &active_palette() const {
    const size_t index = std::min<uint8_t>(
        static_cast<uint8_t>(params.palette),
        static_cast<uint8_t>(ForkFestDetail::PALETTE_SOURCES.size() - 1u));
    return palettes[index];
  }

  HS_HOT_INLINE Color4 shade_sample(const Plot::BranchChainMeta &meta,
                                    float age_start_frames, float noise_unit,
                                    float time) const {
    const float age_frames = age_start_frames + time * meta.frame_span_frames;
    const auto [age_norm, alpha] =
        Forest::sample_weight(meta.fade_curve, age_frames, meta.life_frames,
                              params.glow_intensity, meta.energy);
    if (alpha <= 0.0f)
      return Color4(Pixel(), 0.0f);

    const float pal_t =
        palette_coordinate(params.color_mode, age_norm, noise_unit,
                           meta.depth_norm, meta.root_hue, meta.generation);
    return Color4(active_palette().get_color(pal_t), alpha);
  }

  using Choreography::begin_choreography;
  using Choreography::params;
  using Choreography::step_choreography;

  math::Orientation<> orientation;
  FastNoiseLite noise;
  Pipeline<W, H, Filter::World::Orient, Filter::Screen::AntiAlias<W, H>>
      timed_pipeline{Filter::World::Orient(orientation),
                     Filter::Screen::AntiAlias<W, H>()};
  Filter::Screen::DirectAntiAliasSink<W, H> flat_pipeline;
  Forest *forest = nullptr;
  bool forest_ready = false;
  Params applied_params{};
  std::array<BakedPaletteStorage, ForkFestDetail::PALETTE_SOURCES.size()>
      palettes;
};
