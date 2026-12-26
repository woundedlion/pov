/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/**
 * @file feedback_style.h
 * @brief Feedback::Style: presets bundling the feedback filter's spatial and
 *        color transforms with their scalar parameters.
 */

#include "core/animation/transformer.h"
#include "core/color/color.h"
#include <type_traits>

/**
 * @brief Feedback presets that bundle spatial/color transforms with scalar
 * parameters, plus the transform functions that consume them.
 * @details Style is trivially copyable — safe to store in a PRESETS table
 * and lerp.
 * Typical usage:
 * @code
 *   Feedback::Style style = Feedback::Style::Smoke();
 *   style.noise = &my_noise_params;   // bind effect-owned state at init
 *   style.sync_noise();               // push scalars → NoiseParams each frame
 * @endcode
 */
namespace Feedback {

struct Style;

/**
 * @brief Pointer type for a space (spatial warp) transform.
 * @details Receives the sample vector and the full Style for state access,
 * returning the warped sample direction.
 */
using SpaceFn = math::Vector (*)(const math::Vector &, const Style &);
/**
 * @brief Pointer type for a color (fade) transform.
 * @details Receives the pixel, the Style's per-frame fade raised to the frames
 * between the source's and target's lit columns (exactly `Style::fade` with
 * column time off), and the Style, returning the faded/shifted pixel.
 * The feedback filter's near-black floor
 * applies only to hue_fade; a custom transform must reach exact black on its
 * own or its residue persists.
 */
using ColorFn = Pixel (*)(const Pixel &, float fade, const Style &);

/** @brief Scales a hue matrix into the faded Q16 cbrt-LMS domain.
 * @param k Source rotation matrix; may alias out.
 * @param fade Brightness multiplier.
 * @param out Receives the scaled matrix. */
HS_HOT_INLINE inline void scale_hue_matrix(const float k[9], float fade,
                                           float out[9]) {
  const float scale = math::fast_cbrt(fade * Q16_TO_UNIT);
  for (int i = 0; i < 9; ++i)
    out[i] = k[i] * scale;
}

// --- Transform implementations ------------------------------------------------

/**
 * @brief Noise-based spatial warping (default space transform).
 * @param v Sample direction on the unit sphere.
 * @param s Style supplying the bound NoiseParams.
 * @return Warped sample direction.
 */
inline math::Vector noise_warp(const math::Vector &v, const Style &s);

/**
 * @brief Downward melt space transform: slerps toward the north pole so the
 * image drips south, with added noise wobble.
 * @param v Sample direction on the unit sphere.
 * @param s Style supplying speed (drip rate) and the bound NoiseParams.
 * @return Warped sample direction.
 */
inline math::Vector melt_warp(const math::Vector &v, const Style &s);

/**
 * @brief Hue-rotating fade (default color transform).
 * @param p Source pixel color.
 * @param fade Scalar fade raised to elapsed source-read frames, in [0, 1].
 * @param s Style supplying the precomputed hue rotation.
 * @return Faded and hue-rotated pixel.
 * @details `Style::hue_k` holds one frame's rotation, applied whole whatever
 * time @p fade spans; a custom transform under column time must scale the
 * rotation itself. The feedback filter matches this function by address and
 * calls hue_fade_apply / hue_fade_apply2 directly.
 */
inline Pixel hue_fade(const Pixel &p, float fade, const Style &s);

// --- Style struct -------------------------------------------------------------

/**
 * @brief Named feedback preset: spatial/color transforms plus scalar params.
 * @details lerp() keeps the bound noise pointer and hue cache; copy or
 * assignment overwrites them, so a copy of an unbound named preset must be
 * rebound before noise_warp.
 */
struct Style {
  // --- Lerpable scalar params ---
  float fade = 0.95f; ///< Per-frame brightness multiplier in [0, 1].
  /** Hue rotation per e-fold decrease in feedback brightness, in turns. */
  float hue_shift = 0.0f;
  float amplitude = 0.5f;   ///< Warp noise amplitude.
  float frequency = 0.125f; ///< Warp noise spatial frequency.
  /// Warp noise temporal speed; also melt_warp's drip rate.
  float speed = 1.0f;
  float scale = 4.0f; ///< Warp noise spatial scale factor.

  // --- Function pointers (snap during lerp) ---
  SpaceFn space_fn = &noise_warp; ///< Spatial warp of each sample direction.
  ColorFn color_fn = &hue_fade;   ///< Per-frame fade of each pixel.

  // --- Filter tuning (snap during lerp) ---
  /**
   * Coarse-grid downsample factor for the warp field; higher is cheaper, lower
   * is more detailed. The filter traps unless the factor is a positive
   * divisor of the canvas width and at most half the canvas height.
   * Uncached full-resolution flushes exceed the default scratch split.
   * For unsplit flushes use uncached_scratch_bytes(downsample) plus
   * the fade table for temporal sampling. Split frames also need a held
   * context, coverage, held-lane spans and finish() workspace.
   */
  int downsample = 4;
  /**
   * Column-pair width, in row pitches, below which a row composites every
   * other column, sampling each pair at its midpoint; 0 composites every row at
   * full resolution. Applies only at full opacity (alpha >= 1).
   */
  float pole_half_res = 1.0f;

  // --- Bound state (set by effect at init, NOT part of presets) ---
  /// Effect-owned noise (non-owning); null makes noise_warp the identity.
  Animation::NoiseParams *noise = nullptr;

  // --- Per-frame derived cache (NOT a preset; refreshed by sync_hue) ---
  // cos/sin of the fade-scaled per-frame hue angle plus its cbrt-LMS rotation
  // matrix; identity until the first sync_hue().
  float hue_ca = 1.0f; ///< Cosine of the per-frame hue angle.
  float hue_sa = 0.0f; ///< Sine of the per-frame hue angle.
  /// Row-major 3x3 cbrt-LMS hue rotation matrix.
  float hue_k[9] = {1.0f, 0.0f, 0.0f, 0.0f, 1.0f, 0.0f, 0.0f, 0.0f, 1.0f};

  /**
   * @brief Interpolate this Style between two endpoints.
   * @param a Style at t = 0.
   * @param b Style at t = 1.
   * @param t Interpolation fraction in [0, 1].
   * @details Scalar params blend continuously; function pointers and discrete
   * tuning snap at t = 0.5. The bound noise pointer is left untouched and
   * receives the blended scalars.
   */
  void lerp(const Style &a, const Style &b, float t) {
    fade = hs::lerp(a.fade, b.fade, t);
    hue_shift = hs::lerp(a.hue_shift, b.hue_shift, t);
    amplitude = hs::lerp(a.amplitude, b.amplitude, t);
    frequency = hs::lerp(a.frequency, b.frequency, t);
    speed = hs::lerp(a.speed, b.speed, t);
    scale = hs::lerp(a.scale, b.scale, t);
    space_fn = t < 0.5f ? a.space_fn : b.space_fn;
    color_fn = t < 0.5f ? a.color_fn : b.color_fn;
    downsample = t < 0.5f ? a.downsample : b.downsample;
    pole_half_res = t < 0.5f ? a.pole_half_res : b.pole_half_res;
    sync_noise();
  }

  /** @return Hue shift in turns for one frame at the current fade. */
  HS_HOT_INLINE float frame_hue_shift() const {
    return fade == 0.0f ? 0.0f : hue_shift * -logf(fade);
  }

  /**
   * @brief Precompute the fade-scaled hue rotation into hue_ca/hue_sa and hue_k.
   * @details Each frame applies `hue_shift * -log(fade)` turns, so accumulated
   * hue depends only on remaining brightness; a zero fade is the identity.
   * Traps on a fade outside [0, 1].
   */
  void sync_hue() {
    HS_CHECK(fade >= 0.0f && fade <= 1.0f,
             "Feedback::Style::fade must be in [0, 1]");
    float frame_shift = frame_hue_shift();
    // Exact identity: a fast-math rsqrt would miss the plain-fade path.
    if (frame_shift == 0.0f) {
      hue_ca = 1.0f;
      hue_sa = 0.0f;
    } else {
      turn_to_unit_cos_sin(frame_shift, hue_ca, hue_sa);
    }
    hue_rotate_lms_matrix(hue_ca, hue_sa, hue_k);
  }

  /**
   * @brief Push this Style's scalar params into the bound NoiseParams.
   * @details No-op if no NoiseParams is bound. Call after any write to these
   * scalars: the feedback filter traps when a bound NoiseParams has drifted.
   */
  void sync_noise() {
    if (!noise)
      return;
    noise->amplitude = amplitude;
    noise->frequency = frequency;
    noise->speed = speed;
    noise->scale = scale;
    noise->sync();
  }

  // --- Named presets ---

  /**
   * @brief Branching, fast-moving distortion with pronounced hue rotation.
   * @return The ArcingLightning preset Style.
   */
  static constexpr Style ArcingLightning() {
    return {.fade = 0.5f,
            .hue_shift = 0.14426951f,
            .amplitude = 3.27f,
            .frequency = 0.09f,
            .speed = 1.5f,
            .scale = 50.0f,
            .space_fn = &noise_warp,
            .color_fn = &hue_fade};
  }

  /**
   * @brief Fine-grained, slowly evolving turbulence with gentle color drift.
   * @return The SlowFire preset Style.
   */
  static constexpr Style SlowFire() {
    return {.fade = 0.8732f,
            .hue_shift = 0.12316483f,
            .amplitude = 1.56f,
            .frequency = 0.5297f,
            .speed = 0.1f,
            .scale = 50.0f,
            .space_fn = &noise_warp,
            .color_fn = &hue_fade};
  }

  /**
   * @brief Fine-grained, quickly evolving turbulence with gentle color drift.
   * @return The EnergeticFire preset Style.
   */
  static constexpr Style EnergeticFire() {
    return {.fade = 0.8732f,
            .hue_shift = 0.12316483f,
            .amplitude = 1.56f,
            .frequency = 0.22087f,
            .speed = 0.9f,
            .scale = 50.0f,
            .space_fn = &noise_warp,
            .color_fn = &hue_fade};
  }

  /**
   * @brief Gentle drifting haze with slow noise.
   * @return The Smoke preset Style.
   */
  static constexpr Style Smoke() {
    return {.fade = 0.9f,
            .hue_shift = 0.09491219f,
            .amplitude = 0.51f,
            .frequency = 0.42f,
            .speed = 0.46f,
            .scale = 23.0f,
            .space_fn = &noise_warp,
            .color_fn = &hue_fade};
  }

  /**
   * @brief Broad, slowly drifting turbulence with gentle color rotation.
   * @return The SlowDust preset Style.
   */
  static constexpr Style SlowDust() {
    return {.fade = 0.83952f,
            .hue_shift = 0.09546948f,
            .amplitude = 1.56f,
            .frequency = 0.07237f,
            .speed = 0.6f,
            .scale = 50.0f,
            .space_fn = &noise_warp,
            .color_fn = &hue_fade};
  }

  /**
   * @brief Broad distortion with pronounced color trails.
   * @return The WavyTrails preset Style.
   */
  static constexpr Style WavyTrails() {
    return {.fade = 0.7257f,
            .hue_shift = 0.22518973f,
            .amplitude = 1.95f,
            .frequency = 0.01f,
            .speed = 5.0f,
            .scale = 50.0f,
            .space_fn = &noise_warp,
            .color_fn = &hue_fade};
  }

  /**
   * @brief Slow downward melt with strong noise wobble and pronounced hue
   * rotation.
   * @return The MeltingHi preset Style.
   */
  static constexpr Style MeltingHi() {
    return {.fade = 0.59004f,
            .hue_shift = 0.18955015f,
            .amplitude = 4.38f,
            .frequency = 0.06346f,
            .speed = 0.2f,
            .scale = 22.3554f,
            .space_fn = &melt_warp,
            .color_fn = &hue_fade};
  }

  /**
   * @brief Slow downward melt with gentle noise wobble and pronounced hue
   * rotation.
   * @return The MeltingLo preset Style.
   */
  static constexpr Style MeltingLo() {
    return {.fade = 0.59004f,
            .hue_shift = 0.18955015f,
            .amplitude = 1.95f,
            .frequency = 0.06346f,
            .speed = 0.2f,
            .scale = 22.3554f,
            .space_fn = &melt_warp,
            .color_fn = &hue_fade};
  }

  /**
   * @brief Drifting toxic haze: medium turbulence with slow drift and strong
   * per-frame hue cycling.
   * @return The Miasma preset Style.
   */
  static constexpr Style Miasma() {
    return {.fade = 0.80586f,
            .hue_shift = 0.234f,
            .amplitude = 2.61f,
            .frequency = 0.05059f,
            .speed = 0.725f,
            .scale = 26.297501f,
            .space_fn = &noise_warp,
            .color_fn = &hue_fade};
  }

  /**
   * @brief Static high-amplitude twist; a loose swirling tunnel with no
   * temporal drift.
   * @return The LooseWormhole preset Style.
   */
  static constexpr Style LooseWormhole() {
    return {.fade = 0.7257f,
            .hue_shift = 0.22519f,
            .amplitude = 11.25f,
            .frequency = 0.01f,
            .speed = 0.0f,
            .scale = 10.1798f,
            .space_fn = &noise_warp,
            .color_fn = &hue_fade};
  }

  /**
   * @brief Static high-amplitude twist; a tight swirling tunnel with no
   * temporal drift.
   * @return The TightWormhole preset Style.
   */
  static constexpr Style TightWormhole() {
    return {.fade = 0.7257f,
            .hue_shift = 0.22519f,
            .amplitude = 6.42f,
            .frequency = 0.01f,
            .speed = 0.0f,
            .scale = 7.8844f,
            .space_fn = &noise_warp,
            .color_fn = &hue_fade};
  }

  /**
   * @brief Static twist; a wide wormhole with wandering arms and no temporal
   * drift.
   * @return The WigglingWormhole preset Style.
   */
  static constexpr Style WigglingWormhole() {
    return {.fade = 0.7257f,
            .hue_shift = 0.22519f,
            .amplitude = 7.11f,
            .frequency = 0.01f,
            .speed = 0.0f,
            .scale = 29.1917f,
            .space_fn = &noise_warp,
            .color_fn = &hue_fade};
  }
};

static_assert(std::is_trivially_copyable_v<Style>,
              "Style must stay trivially copyable: PRESETS tables and lerp() "
              "copy it field-wise.");

// --- Deferred inline definitions (Style is now complete) ----------------------

inline math::Vector noise_warp(const math::Vector &v, const Style &s) {
  if (!s.noise)
    return v;
  return noise_transform(v, *s.noise);
}

inline math::Vector melt_warp(const math::Vector &v, const Style &s) {
  // Shift sample toward north pole → image appears to drip south. speed controls
  // drip rate; amplitude controls noise wobble.
  static constexpr math::Vector NORTH = {0.0f, 1.0f, 0.0f};
  // Slerp fraction toward the pole per frame at speed=1 (preset speeds scale it).
  static constexpr float MELT_STEP_PER_FRAME = 0.04f;
  float drip = s.speed * MELT_STEP_PER_FRAME;
  math::Vector drifted = math::slerp(v, NORTH, drip);
  return noise_warp(drifted, s);
}

/**
 * @brief Applies a cbrt-LMS rotation to linear-RGB channels.
 * @param k Rotation matrix already scaled by cbrt(fade/65535).
 * @param r Linear red channel (u16 magnitude, as float).
 * @param g Linear green channel.
 * @param b Linear blue channel.
 * @return The rotated, faded pixel.
 * @details Out-of-gamut results are chroma-scaled onto the tabulated gamut
 *          grid (lms_cbrt_transform_rgb_lut).
 */
HS_O3_FN inline Pixel hue_fade_apply(const float k[9], float r, float g,
                                     float b) {
  LMS lms = linear_rgb_to_lms(r, g, b);
  float cl, cm, cs;
  math::fast_cbrt3(lms.l, lms.m, lms.s, cl, cm, cs);
  float rr, gg, bb;
  lms_cbrt_transform_rgb_lut(k, cl, cm, cs, rr, gg, bb);
  return Pixel(float_to_pixel16(rr), float_to_pixel16(gg),
               float_to_pixel16(bb));
}

/**
 * @brief Two-pixel hue_fade_apply sharing one code path.
 * @param k Rotation matrix already scaled by cbrt(fade/65535).
 * @param r0 Linear red of the first pixel (u16 magnitude, as float).
 * @param g0 Linear green of the first pixel.
 * @param b0 Linear blue of the first pixel.
 * @param r1 Linear red of the second pixel.
 * @param g1 Linear green of the second pixel.
 * @param b1 Linear blue of the second pixel.
 * @param p0 Out: the rotated, faded first pixel.
 * @param p1 Out: the rotated, faded second pixel.
 * @details Both pixels' cube roots share one fast_cbrt6 call, whose shared
 * reciprocal can round differently from hue_fade_apply.
 */
HS_O3_FN __attribute__((always_inline)) inline void
hue_fade_apply2(const float k[9], float r0, float g0, float b0, float r1,
                float g1, float b1, Pixel &p0, Pixel &p1) {
  LMS lms0 = linear_rgb_to_lms(r0, g0, b0);
  LMS lms1 = linear_rgb_to_lms(r1, g1, b1);
  const float lms6[6] = {lms0.l, lms0.m, lms0.s, lms1.l, lms1.m, lms1.s};
  float c6[6];
  math::fast_cbrt6(lms6, c6);
  float rr0, gg0, bb0, rr1, gg1, bb1;
  lms_cbrt_transform_rgb2_lut(k, c6[0], c6[1], c6[2], c6[3], c6[4], c6[5], rr0,
                              gg0, bb0, rr1, gg1, bb1);
  p0 = Pixel(float_to_pixel16(rr0), float_to_pixel16(gg0),
             float_to_pixel16(bb0));
  p1 = Pixel(float_to_pixel16(rr1), float_to_pixel16(gg1),
             float_to_pixel16(bb1));
}

// The fade and the u16 normalization fold into the cbrt-LMS domain:
// cbrt(fade/65535 * LMS) = cbrt(fade/65535) * cbrt(LMS). Uses the rotation
// matrix precomputed once per frame by Style::sync_hue.
HS_FLASH_INLINE inline Pixel hue_fade(const Pixel &p, float fade,
                                      const Style &s) {
  float k[9];
  scale_hue_matrix(s.hue_k, fade, k);
  return hue_fade_apply(k, p.r, p.g, p.b);
}

} // namespace Feedback
