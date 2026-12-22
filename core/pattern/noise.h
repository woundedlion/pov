/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file noise.h
 * @brief Explicit generator and octave noise policies. */

#include "core/math/noise_field.h"
#include "core/pattern/field.h"

namespace Pattern {

/** @brief Sharpens a signed noise sample.
 * @param value Raw noise sample.
 * @param contrast Nonnegative sharpening strength.
 * @return Sharpened sample in [-1, 1]. */
HS_HOT_INLINE inline float noise_contrast(float value, float contrast) {
  const float sample = hs::clamp(value, -1.0f, 1.0f);
  return sample * (1.0f + contrast) / (1.0f + contrast * fabsf(sample));
}

/**
 * @brief Octave noise sample with contrast sharpening.
 * @param noise Noise generator.
 * @param basis Octave basis.
 * @param coordinate Noise-space sample point.
 * @param contrast Nonnegative sharpening; 0 leaves the sample unchanged.
 * @return Sharpened sample in [-1, 1].
 */
HS_O3_FN inline float noise_contour(const FastNoiseLite &noise,
                                    math::NoiseBasis basis,
                                    const math::Vector &coordinate,
                                    float contrast) {
  return noise_contrast(math::sample_noise_octaves(noise, basis, coordinate),
                        contrast);
}

/** @brief Projected octave contour with a bounded plane domain.
 * @param noise Configured generator.
 * @param basis Octave formula.
 * @param coords Projected plane coordinates.
 * @param scale Spatial scale.
 * @param loop_offset Prepared noise-loop point.
 * @param contrast Nonnegative sharpening.
 * @return Signed contour sample, or zero outside the plane domain. */
__attribute__((always_inline)) inline float
plane_noise_contour(const FastNoiseLite &noise, math::NoiseBasis basis,
                    const math::Complex &coords, float scale,
                    const math::Vector &loop_offset, float contrast) {
  if (!math::noise_plane_in_domain(coords))
    return 0.0f;
  return noise_contour(
      noise, basis,
      math::noise_projected_coordinate(coords, scale, loop_offset), contrast);
}

/** @brief Sphere noise with explicit formula selection and an owned generator. */
struct SphereNoise {
  using Coordinate = SphereDirection; ///< Admitted unit direction.
  using Params = NoiseParams;         ///< Noise recipe controls.
  using State = PhaseState;           ///< Noise loop phase in turns.
  /** @brief Immutable generator and prepared sample controls. */
  struct Prepared {
    FastNoiseLite noise;      ///< Owned configured generator.
    math::Vector loop_offset; ///< Prepared noise loop point.
    float scale;              ///< Noise-space coordinate scale.
    float contrast;           ///< Nonnegative contour sharpening.
    NoiseBasis basis;         ///< Octave formula.
    NoiseVariant variant;     ///< Sampling policy.
  };
  /** @brief Compares prepared noise controls independently of loop offset.
   * @param a First prepared sampler.
   * @param b Second prepared sampler.
   * @return Whether both samplers are configured identically. */
  HS_HOT_INLINE static bool same_sampler(const Prepared &a, const Prepared &b) {
    return a.scale == b.scale && a.contrast == b.contrast &&
           a.basis == b.basis && a.variant == b.variant &&
           a.noise.same_noise_single_3d(b.noise);
  }
  /** @brief Checks the recipe's finite, admitted controls.
   * @param params Source controls.
   * @return Whether preparation admits the recipe. */
  static bool valid(const Params &params) {
    return parameter_in_range(params.scale, MIN_NOISE_SCALE, MAX_NOISE_SCALE) &&
           finite(params.speed) &&
           parameter_in_range(params.contrast, 0.0f, MAX_NOISE_CONTRAST) &&
           params.basis <= NoiseBasis::RIDGED3 &&
           params.variant <= NoiseVariant::OCTAVE_CONTOUR &&
           (params.variant != NoiseVariant::CONFIGURED_SINGLE ||
            (params.basis == NoiseBasis::SIMPLEX && params.contrast == 0.0f));
  }
  /** @brief Initializes the loop clock.
   * @param params Source controls.
   * @return Zero loop phase. */
  static State init_state(const Params &params) {
    (void)params;
    return {};
  }
  /** @brief Advances one update in turns.
   * @param state Previous phase.
   * @param params Source controls.
   * @return Wrapped loop phase. */
  static State advance(const State &state, const Params &params) {
    HS_CHECK(valid(params) && finite(state.phase_turns),
             "pattern noise: invalid advance inputs");
    return {advance_turn_phase(state.phase_turns, params.speed)};
  }
  /** @brief Copies the configured generator and resolves the loop offset.
   * @param params Source controls.
   * @param state Explicit loop phase.
   * @param noise Configured generator, copied for endpoint retention.
   * @return Complete immutable sample inputs. */
  static Prepared prepare(const Params &params, const State &state,
                          const FastNoiseLite &noise) {
    HS_CHECK(valid(params) && finite(state.phase_turns),
             "pattern noise: invalid preparation inputs");
    return {noise,        math::noise_sphere_loop_offset(state.phase_turns),
            params.scale, params.contrast,
            params.basis, params.variant};
  }
  /** @brief Samples a non-default generator transform or octave contour.
   * @param q Noise-space point before the generator transform.
   * @param prepared Complete immutable generator and controls.
   * @return Signed scalar. */
  HS_HOT_FLASH_MEMBER static float sample_fallback(const math::Vector &q,
                                                   const Prepared &prepared) {
    if (prepared.variant == NoiseVariant::CONFIGURED_SINGLE)
      return prepared.noise.GetNoiseSingle(q.x, q.y, q.z);
    return noise_contour(prepared.noise, prepared.basis, q, prepared.contrast);
  }
  /** @brief Scales a signed unit direction and applies the loop offset.
   * @param direction Signed unit direction.
   * @param prepared Spatial scale and loop offset.
   * @return Coordinate in the noise lattice. */
  static math::Vector shift_coordinate(const math::Vector &direction,
                                       const Prepared &prepared) {
    return math::noise_sphere_coordinate(direction, prepared.scale,
                                         prepared.loop_offset);
  }

  /** @brief Whether the generator uses the unit-frequency gradient transform.
   * @param prepared Prepared generator and noise variant.
   * @return Whether the configured-single shortcut is available. */
  static bool configured_single(const Prepared &prepared) {
    return prepared.variant == NoiseVariant::CONFIGURED_SINGLE &&
           prepared.noise.has_default_gradient_transform();
  }

  /** @brief Evaluates a scaled, time-shifted lattice coordinate.
   * @param q Scaled and shifted lattice coordinate.
   * @param prepared Prepared generator and source controls.
   * @param single Whether the generator supports direct single-octave evaluation.
   * @return Scalar noise after contrast mapping. */
  static float sample_coordinate(const math::Vector &q,
                                 const Prepared &prepared, bool single) {
    if (!single)
      return sample_fallback(q, prepared);
    return prepared.noise.get_noise_single_unit_default(q.x, q.y, q.z);
  }

  /** @brief Samples the selected configured or octave formula.
   * @param coordinate Admitted unit direction.
   * @param prepared Complete immutable generator and controls.
   * @return Signed scalar. */
  static float sample(const Coordinate &coordinate, const Prepared &prepared) {
    const auto q = shift_coordinate(coordinate.value(), prepared);
    return sample_coordinate(q, prepared, configured_single(prepared));
  }
};

/** @brief Advances a noise loop by its declared turn rate.
 * @param phase Previous loop phase in turns.
 * @param params Noise source controls.
 * @return Wrapped next phase. */
inline float advance_noise_phase(float phase, const NoiseSourceParams &params) {
  return advance_turn_phase(phase, params.noise_time_rate);
}

/** @brief Pure projected-plane octave noise with a turn-valued loop clock. */
struct PlaneNoise {
  using Coordinate = PlanePosition; ///< Consumer-supplied plane coordinate.
  using Params = NoiseSourceParams; ///< Canonical contour controls.
  using State = PhaseState;         ///< Noise loop phase in turns.
  /** @brief Complete immutable generator, loop point and shaping inputs. */
  struct Prepared {
    FastNoiseLite noise;      ///< Owned configured generator.
    math::Vector loop_offset; ///< Prepared projected loop point.
    Params params;            ///< Spatial scale, contrast and loop rate.
    math::NoiseBasis basis;   ///< Explicit octave formula.
  };
  /** @brief Checks the contour controls.
   * @param params Source controls.
   * @return Whether the controls are admitted. */
  static bool valid(const Params &params) {
    return parameter_in_range(params.noise_scale, MIN_NOISE_SCALE,
                              MAX_NOISE_SCALE) &&
           parameter_in_range(params.noise_contrast, 0.0f,
                              MAX_NOISE_CONTRAST) &&
           finite(params.noise_time_rate) &&
           fabsf(params.noise_time_rate) <= MAX_NOISE_TIME_RATE;
  }
  /** @brief Initializes the noise-loop phase.
   * @param params Source controls.
   * @return Zero phase in turns. */
  static State init_state(const Params &params) {
    (void)params;
    return {};
  }
  /** @brief Advances the loop by the source's declared turn rate.
   * @param state Previous loop phase.
   * @param params Source controls.
   * @return Wrapped next phase. */
  static State advance(const State &state, const Params &params) {
    HS_CHECK(valid(params) && finite(state.phase_turns),
             "pattern plane noise: invalid advance inputs");
    return {advance_noise_phase(state.phase_turns, params)};
  }
  /** @brief Copies the generator and resolves projected loop construction.
   * @param params Source controls.
   * @param state Explicit noise phase.
   * @param generator Configured generator retained by value.
   * @param basis Explicit octave formula.
   * @return Complete immutable source inputs. */
  static Prepared prepare(const Params &params, const State &state,
                          const FastNoiseLite &generator,
                          math::NoiseBasis basis) {
    HS_CHECK(valid(params) && finite(state.phase_turns) &&
                 basis <= math::NoiseBasis::RIDGED3,
             "pattern plane noise: invalid preparation inputs");
    return {generator, math::noise_projected_loop_offset(state.phase_turns),
            params, basis};
  }
  /** @brief Evaluates the canonical octave contour.
   * @param coordinate Plane position.
   * @param prepared Immutable generator and controls.
   * @return Signed contour sample. */
  static float sample(const Coordinate &coordinate, const Prepared &prepared) {
    return plane_noise_contour(prepared.noise, prepared.basis, coordinate.value,
                               prepared.params.noise_scale,
                               prepared.loop_offset,
                               prepared.params.noise_contrast);
  }
};

} // namespace Pattern
