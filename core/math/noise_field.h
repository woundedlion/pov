/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/**
 * @file noise_field.h
 * @brief Sphere-domain noise field specs and sampling kernels.
 */

#include <array>

#include "core/math/geometry.h"
#include "core/math/math_constants.h"
#include "core/math/noise_basis.h"
#include "core/math/3dmath.h"
#include "core/vendor/FastNoiseLite.h"

namespace math {

/// Largest magnitude accepted on either axis of a plane noise input.
inline constexpr float NOISE_PLANE_LIMIT = 0x1p20f;

/**
 * @brief Whether both plane coordinates lie within the noise input domain.
 * @param coords Plane coordinates.
 * @return True when |re| and |im| are at most 2^20.
 */
__attribute__((always_inline)) inline bool
noise_plane_in_domain(const Complex &coords) {
  return fabsf(coords.re) <= NOISE_PLANE_LIMIT &&
         fabsf(coords.im) <= NOISE_PLANE_LIMIT;
}

/** @brief Which coordinate the caller hands the lattice. */
enum class NoiseDomain : uint8_t {
  /** A direction on the sphere. */
  SPHERE_3D,
  /** A point in a projection's plane. */
  PROJECTED_2D
};

/** @brief How a sample's channels are generated. */
enum class NoiseChannelLayout : uint8_t {
  /** One scalar channel. */
  SCALAR_V1,
  /** Three scalar channels read at NOISE_CHANNEL_OFFSETS. */
  DIRECT_V1,
  /** Gradient by finite difference on the tetrahedral stencil. */
  CURL_V1,
  /** Three channels from the generator's one vector-noise call. */
  DIRECT_VECTOR_V2,
  /** Gradient from the generator's one analytic-gradient call. */
  CURL_ANALYTIC_V2
};

/** @brief Everything one noise field is sampled with. */
struct NoiseFieldSpec {
  /** Coordinate the caller hands the lattice. */
  NoiseDomain domain = NoiseDomain::SPHERE_3D;
  /** Octave structure of a scalar sample. */
  NoiseBasis basis = NoiseBasis::SIMPLEX;
  /** Generator seed. */
  int32_t seed = 1337;
  /** Lattice units per unit of the caller's coordinate. */
  float scale = 1.0f;
  /** Turns of the time loop per unit time. */
  float rate = 0.0f;
  /** Position on the time loop, in turns. */
  float phase = 0.0f;
  /** How a sample's channels are generated. */
  NoiseChannelLayout channel_layout = NoiseChannelLayout::SCALAR_V1;
  /** Which octave stack the consumer walks. */
  uint8_t octave_layout = 1;
  /** Which time-loop construction the consumer applies. */
  uint8_t loop_layout = 1;
  /** Which gradient stencil the consumer walks; 0 when it takes none. */
  uint8_t stencil_layout = 1;

  constexpr bool operator==(const NoiseFieldSpec &) const = default;
};

/**
 * @brief Identity of a shared generator: a spec without its per-frame drive.
 * @details Only seed, noise_type and generator_frequency configure the
 * generator; the rest of the key separates consumers that walk it differently.
 */
struct NoiseFieldKey {
  /** Coordinate the caller hands the lattice. */
  NoiseDomain domain = NoiseDomain::SPHERE_3D;
  /** Octave structure of a scalar sample. */
  NoiseBasis basis = NoiseBasis::SIMPLEX;
  /** Generator seed. */
  int32_t seed = 1337;
  /** How a sample's channels are generated. */
  NoiseChannelLayout channel_layout = NoiseChannelLayout::SCALAR_V1;
  /** Which octave stack the consumer walks. */
  uint8_t octave_layout = 1;
  /** Which time-loop construction the consumer applies. */
  uint8_t loop_layout = 1;
  /** Which gradient stencil the consumer walks; 0 when it takes none. */
  uint8_t stencil_layout = 1;
  /** FastNoiseLite::NoiseType the generator is set to. */
  uint8_t noise_type = FastNoiseLite::NoiseType_OpenSimplex2;
  /** Frequency the generator is set to; the caller applies the spec's scale. */
  float generator_frequency = 1.0f;

  HS_FLASH_MEMBER constexpr bool
  operator==(const NoiseFieldKey &) const = default;
};

/**
 * @brief Projects a spec onto the generator identity it needs.
 * @param spec Field being sampled.
 * @return Cache key for the generator and the spec's sampling layout.
 */
constexpr NoiseFieldKey noise_field_key(const NoiseFieldSpec &spec) {
  return {spec.domain,
          spec.basis,
          spec.seed,
          spec.channel_layout,
          spec.octave_layout,
          spec.loop_layout,
          spec.stencil_layout,
          FastNoiseLite::NoiseType_OpenSimplex2,
          1.0f};
}

/** Lattice offsets that decorrelate the three channels of a DIRECT_V1 vector. */
inline constexpr std::array<math::Vector, 3> NOISE_CHANNEL_OFFSETS = {
    math::Vector(0.0f, 0.0f, 0.0f), math::Vector(17.0f, -29.0f, 43.0f),
    math::Vector(-47.0f, 11.0f, -23.0f)};
/** Offsets for the second ridged stack, whose sample is subtracted. */
inline constexpr std::array<math::Vector, 3> NOISE_RIDGED_OFFSETS = {
    math::Vector(-73.271f, 19.119f, 5.0f),
    math::Vector(61.731f, 89.417f, -7.0f),
    math::Vector(13.571f, -59.213f, 97.331f)};
/** Radius of the lattice circle phase traverses, in lattice units. */
inline constexpr float NOISE_LOOP_RADIUS = 32.0f;
/** Arm length of the tetrahedral gradient stencil, in lattice units. */
inline constexpr float NOISE_STENCIL_RADIUS = 1.0f / 64.0f;

/**
 * @brief This frame's point on the sphere domain's time loop.
 * @param phase Position on the time loop, in turns.
 * @return The lattice offset noise_sphere_coordinate() adds.
 * @details Time traverses a NOISE_LOOP_RADIUS circle in the lattice's xy
 * plane, so the field returns to itself after one turn of phase.
 */
HS_FLASH_INLINE inline math::Vector noise_sphere_loop_offset(float phase) {
  const float angle = math::TWO_PI_F * math::wrap_t(phase);
  return math::Vector(NOISE_LOOP_RADIUS * cosf(angle),
                      NOISE_LOOP_RADIUS * sinf(angle), 0.0f);
}

/**
 * @brief Lattice coordinate for a sphere direction at a point on the loop.
 * @param v Direction on the sphere.
 * @param scale Lattice units per unit direction.
 * @param phase Position on the time loop, in turns.
 * @return The sampling coordinate.
 */
inline math::Vector noise_sphere_coordinate(const math::Vector &v, float scale,
                                            float phase) {
  return scale * v + noise_sphere_loop_offset(phase);
}

/**
 * @brief noise_sphere_coordinate with the loop point precomputed.
 * @param v Direction on the sphere.
 * @param scale Lattice units per unit direction.
 * @param loop_offset Point on the loop, hoisted out of a per-pixel walk.
 * @return The sampling coordinate.
 */
HS_O3_FN inline math::Vector
noise_sphere_coordinate(const math::Vector &v, float scale,
                        const math::Vector &loop_offset) {
  return scale * v + loop_offset;
}

/**
 * @brief This frame's point on the plane domain's time loop.
 * @param phase Position on the time loop, in turns.
 * @return The lattice offset noise_projected_coordinate() adds; x and y both
 *         carry the plane diagonal, z the remaining lattice axis.
 * @details The loop circle spans z and the plane's x = y diagonal, so neither
 * plane axis carries the whole of it.
 */
HS_FLASH_INLINE inline math::Vector noise_projected_loop_offset(float phase) {
  const float angle = math::TWO_PI_F * math::wrap_t(phase);
  const float diagonal = NOISE_LOOP_RADIUS * sinf(angle) * math::INV_SQRT_2;
  return math::Vector(diagonal, diagonal, NOISE_LOOP_RADIUS * cosf(angle));
}

/**
 * @brief noise_projected_coordinate with the loop point precomputed.
 * @param p Point in a projection's plane.
 * @param scale Lattice units per plane unit.
 * @param loop_offset Point on the loop, hoisted out of a per-pixel walk.
 * @return The sampling coordinate.
 */
HS_O3_FN inline math::Vector
noise_projected_coordinate(const math::Complex &p, float scale,
                           const math::Vector &loop_offset) {
  return math::Vector(scale * p.re + loop_offset.x,
                      scale * p.im + loop_offset.y, loop_offset.z);
}

/**
 * @brief Lattice coordinate for a plane point at a point on the loop.
 * @param p Point in a projection's plane.
 * @param scale Lattice units per plane unit.
 * @param phase Position on the time loop, in turns.
 * @return The sampling coordinate.
 */
HS_O3_FN inline math::Vector
noise_projected_coordinate(const math::Complex &p, float scale, float phase) {
  return noise_projected_coordinate(p, scale,
                                    noise_projected_loop_offset(phase));
}

/**
 * @brief One scalar sample of the basis's octave stack.
 * @param noise Prepared generator.
 * @param basis Octave structure to apply.
 * @param q Lattice coordinate.
 * @return Noise value in [-1, 1].
 */
HS_O3_FN inline float sample_noise_octaves(const FastNoiseLite &noise,
                                           NoiseBasis basis,
                                           const math::Vector &q) {
  const float first = noise.GetNoiseSingle(q.x, q.y, q.z);
  if (basis == NoiseBasis::SIMPLEX)
    return first;
  const float second = noise.GetNoiseSingle(2.0f * q.x, 2.0f * q.y, 2.0f * q.z);
  const float third = noise.GetNoiseSingle(4.0f * q.x, 4.0f * q.y, 4.0f * q.z);
  if (basis == NoiseBasis::FBM3)
    return (first + 0.5f * second + 0.25f * third) / 1.75f;
  const float ridge = (1.0f - std::abs(first)) +
                      0.5f * (1.0f - std::abs(second)) +
                      0.25f * (1.0f - std::abs(third));
  return 2.0f * (ridge / 1.75f) - 1.0f;
}

/**
 * @brief One component of a DIRECT_V1 vector sample.
 * @param noise Prepared generator.
 * @param basis Octave structure to apply.
 * @param q Lattice coordinate.
 * @param channel Component index in [0, 3), selecting the lattice offset.
 * @return Noise value in [-1, 1].
 * @details RIDGED3 takes half the difference of two ridged stacks at
 * independent offsets.
 */
HS_O3_FN inline float sample_noise_vector_channel(const FastNoiseLite &noise,
                                                  NoiseBasis basis,
                                                  const math::Vector &q,
                                                  size_t channel) {
  if (basis != NoiseBasis::RIDGED3)
    return sample_noise_octaves(noise, basis,
                                q + NOISE_CHANNEL_OFFSETS[channel]);
  const float a =
      sample_noise_octaves(noise, basis, q + NOISE_CHANNEL_OFFSETS[channel]);
  const float b =
      sample_noise_octaves(noise, basis, q + NOISE_RIDGED_OFFSETS[channel]);
  return 0.5f * (a - b);
}

/**
 * @brief Three correlated noise components from one generator call.
 * @param noise Prepared generator.
 * @param q Lattice coordinate.
 * @return The displacement the generator applies to @p q.
 * @details The DIRECT_VECTOR_V2 path. Simplex only.
 */
__attribute__((always_inline)) inline math::Vector
sample_simplex_vector(const FastNoiseLite &noise, const math::Vector &q) {
  float x = q.x;
  float y = q.y;
  float z = q.z;
  noise.GetVectorNoiseSingle(x, y, z);
  return math::Vector(x - q.x, y - q.y, z - q.z);
}

/**
 * @brief Scales a tangent down to unit length in place, leaving shorter ones
 *   untouched so a quiet field keeps its own magnitude.
 * @param u Tangent to clamp.
 * @details fast_rsqrt is one-sided low, so a rescaled tangent lands at most 1
 * to within its final multiply.
 */
__attribute__((always_inline)) inline void
clamp_tangent_to_unit(math::Vector &u) {
  const float length_sq = math::dot(u, u);
  if (length_sq > 1.0f)
    u *= math::fast_rsqrt(length_sq);
}

/**
 * @brief Scales a tangent by 1/sqrt(1 + |u|^2), bounding it below unit length
 *   without clamp_tangent_to_unit()'s kink at |u| = 1.
 * @param u Tangent to saturate.
 */
__attribute__((always_inline)) inline void saturate_tangent(math::Vector &u) {
  u *= math::fast_rsqrt(1.0f + math::dot(u, u));
}

/** @brief Length limit applied to a curl tangent. */
enum class TangentLimit : uint8_t {
  SMOOTH, /**< saturate_tangent() */
  CLAMP   /**< clamp_tangent_to_unit() */
};

/**
 * @brief Samples a multi-octave displacement vector.
 * @param noise Prepared generator.
 * @param basis Octave structure to apply.
 * @param q Lattice coordinate.
 * @return Three sampled displacement components.
 */
HS_HOT_FLASH_MEMBER inline math::Vector
sample_octave_vector(const FastNoiseLite &noise, NoiseBasis basis,
                     const math::Vector &q) {
  return math::Vector(sample_noise_vector_channel(noise, basis, q, 0),
                      sample_noise_vector_channel(noise, basis, q, 1),
                      sample_noise_vector_channel(noise, basis, q, 2));
}

/**
 * @brief Tangent field from a 3D noise vector projected onto the sphere.
 * @param noise Prepared generator.
 * @param basis Octave structure to apply.
 * @param q Lattice coordinate.
 * @param v Unit point the tangent is taken at.
 * @param direction_cos Cosine of the in-plane rotation applied to the tangent.
 * @param direction_sin Sine of that rotation.
 * @return A tangent at @p v, clamped by clamp_tangent_to_unit().
 * @details Takes the DIRECT_VECTOR_V2 path for SIMPLEX and DIRECT_V1
 * otherwise.
 */
HS_HOT_ITCM_MEMBER inline math::Vector
sample_direct_tangent(const FastNoiseLite &noise, NoiseBasis basis,
                      const math::Vector &q, const math::Vector &v,
                      float direction_cos, float direction_sin) {
  math::Vector u;
  if (basis == NoiseBasis::SIMPLEX)
    u = sample_simplex_vector(noise, q);
  else
    u = sample_octave_vector(noise, basis, q);
  u -= math::dot(u, v) * v;
  clamp_tangent_to_unit(u);
  return direction_cos * u + direction_sin * math::cross(v, u);
}

/**
 * @brief sample_direct_tangent with the rotation given in turns.
 * @param noise Prepared generator.
 * @param basis Octave structure to apply.
 * @param q Lattice coordinate.
 * @param v Unit point the tangent is taken at.
 * @param direction In-plane rotation applied to the tangent, in turns.
 * @return A tangent at @p v, clamped by clamp_tangent_to_unit().
 */
HS_O3_FN inline math::Vector sample_direct_tangent(const FastNoiseLite &noise,
                                                   NoiseBasis basis,
                                                   const math::Vector &q,
                                                   const math::Vector &v,
                                                   float direction) {
  const float angle = math::TWO_PI_F * direction;
  return sample_direct_tangent(noise, basis, q, v, cosf(angle), sinf(angle));
}

/**
 * @brief sample_direct_tangent's SIMPLEX path with no in-plane rotation.
 * @param noise Prepared generator.
 * @param q Lattice coordinate.
 * @param v Unit point the tangent is taken at.
 * @return A tangent at @p v, clamped by clamp_tangent_to_unit().
 */
__attribute__((always_inline)) inline math::Vector
sample_direct_simplex_tangent(const FastNoiseLite &noise, const math::Vector &q,
                              const math::Vector &v) {
  const math::Vector u0 = sample_simplex_vector(noise, q);
  math::Vector u = u0 - math::dot(u0, v) * v;
  clamp_tangent_to_unit(u);
  return u;
}

/**
 * @brief Gradient of a scalar field from a four-probe tetrahedral stencil.
 * @tparam Sample Callable taking a Vector and returning the field value.
 * @param q Lattice coordinate the gradient is taken at.
 * @param sample The scalar field.
 * @return The estimated gradient.
 * @details Four probes on a regular tetrahedron of arm NOISE_STENCIL_RADIUS.
 * The arms are not antipodal pairs, so the estimate is first-order in the arm.
 */
template <typename Sample>
inline math::Vector tetrahedral_gradient(const math::Vector &q, Sample sample) {
  constexpr std::array<math::Vector, 4> DIRECTIONS = {
      math::Vector(INV_SQRT_3, INV_SQRT_3, INV_SQRT_3),
      math::Vector(INV_SQRT_3, -INV_SQRT_3, -INV_SQRT_3),
      math::Vector(-INV_SQRT_3, INV_SQRT_3, -INV_SQRT_3),
      math::Vector(-INV_SQRT_3, -INV_SQRT_3, INV_SQRT_3)};
  math::Vector gradient;
  for (const math::Vector &direction : DIRECTIONS)
    gradient += sample(q + NOISE_STENCIL_RADIUS * direction) * direction;
  return (3.0f / (4.0f * NOISE_STENCIL_RADIUS)) * gradient;
}

/**
 * @brief Curl-oriented tangent from a scalar field's gradient.
 * @param gradient Gradient of the scalar field at the lattice coordinate.
 * @param v Unit point the tangent is taken at.
 * @param limit Length limit applied to the tangent.
 * @return A tangent at @p v of length at most 1.
 * @details The length limit can introduce divergence.
 */
HS_O3_FN inline math::Vector curl_from_gradient(const math::Vector &gradient,
                                                const math::Vector &v,
                                                TangentLimit limit) {
  math::Vector u = math::cross(v, gradient);
  if (limit == TangentLimit::CLAMP)
    clamp_tangent_to_unit(u);
  else
    saturate_tangent(u);
  return u;
}

/**
 * @brief Curl-oriented tangent field from the generator's analytic gradient.
 * @param noise Prepared generator.
 * @param q Lattice coordinate.
 * @param v Unit point the tangent is taken at.
 * @param limit Length limit applied to the tangent.
 * @return A tangent at @p v of length at most 1.
 * @details The CURL_ANALYTIC_V2 path. Simplex only.
 */
HS_O3_FN inline math::Vector
sample_simplex_curl_tangent(const FastNoiseLite &noise, const math::Vector &q,
                            const math::Vector &v, TangentLimit limit) {
  const auto gradient = noise.get_noise_gradient_single(q.x, q.y, q.z);
  return curl_from_gradient({gradient.x, gradient.y, gradient.z}, v, limit);
}

/** @brief Curl tangent for a generator with its unit default transform.
 * @param noise Generator satisfying `has_default_gradient_transform`.
 * @param q Noise-space coordinate.
 * @param v Unit sphere direction.
 * @param limit Tangent-length policy.
 * @return The canonical curl tangent.
 * @tparam InlineCore Whether the gradient core is emitted at the caller. */
template <bool InlineCore = false>
HS_O3_FN HS_HOT_INLINE inline math::Vector
sample_unit_simplex_curl_tangent(const FastNoiseLite &noise,
                                 const math::Vector &q, const math::Vector &v,
                                 TangentLimit limit) {
  const auto gradient =
      noise.get_noise_gradient_unit_default<InlineCore>(q.x, q.y, q.z);
  return curl_from_gradient({gradient.x, gradient.y, gradient.z}, v, limit);
}

/**
 * @brief Curl-oriented tangent field, by whichever gradient the basis has.
 * @param noise Prepared generator.
 * @param basis Octave structure to apply.
 * @param q Lattice coordinate.
 * @param v Unit point the tangent is taken at.
 * @param limit Length limit applied to the tangent.
 * @return A tangent at @p v of length at most 1.
 * @details SIMPLEX uses its analytic gradient; the other bases use a
 * finite-difference stencil.
 */
HS_O3_FN inline math::Vector sample_curl_tangent(const FastNoiseLite &noise,
                                                 NoiseBasis basis,
                                                 const math::Vector &q,
                                                 const math::Vector &v,
                                                 TangentLimit limit) {
  if (basis == NoiseBasis::SIMPLEX)
    return sample_simplex_curl_tangent(noise, q, v, limit);
  const math::Vector gradient =
      tetrahedral_gradient(q, [&](const math::Vector &point) {
        return sample_noise_octaves(noise, basis, point);
      });
  return curl_from_gradient(gradient, v, limit);
}

/**
 * @brief Advances a unit point along the great circle its tangent selects.
 * @param v Unit point on the sphere.
 * @param tangent Tangent at @p v; its length is the arc travelled in radians.
 * @return The unit point reached after that arc.
 * @details Arcs up to π use math::poly_sincosf_0_pi; longer arcs use libm.
 */
inline math::Vector sphere_exp_map(const math::Vector &v,
                                   const math::Vector &tangent) {
  const float distance = tangent.length();
  if (distance == 0.0f)
    return v;
  float sine;
  float cosine;
  if (distance <= math::PI_F) {
    math::poly_sincosf_0_pi(distance, sine, cosine);
  } else {
    sine = sinf(distance);
    cosine = cosf(distance);
  }
  return cosine * v + (sine / distance) * tangent;
}

/**
 * @brief Squared-arc ceiling of sphere_exp_map_half_radian()'s Taylor domain.
 * @details (0.5 rad)^2, with rounding slack for a caller that reaches the bound
 *   exactly by scaling a normalized tangent.
 */
inline constexpr float EXP_MAP_HALF_RADIAN_ARC_SQ_LIMIT = 0.250001f;

/**
 * @brief sphere_exp_map for short arcs, with the transcendentals unrolled.
 * @param v Unit point on the sphere.
 * @param tangent Tangent at @p v; its length is the arc travelled in radians,
 *   and must not exceed half a radian (checked only in audit builds).
 * @return The unit point reached after that arc.
 * @details Uses the small_arc_cos_sinc() series, which nothing here clamps;
 *   callers must bound the arc.
 */
HS_O3_FN HS_HOT_INLINE inline math::Vector
sphere_exp_map_half_radian(const math::Vector &v, const math::Vector &tangent) {
  const float distance_sq = math::dot(tangent, tangent);
  HS_AUDIT_CHECK(distance_sq <= EXP_MAP_HALF_RADIAN_ARC_SQ_LIMIT,
                 "sphere_exp_map_half_radian arc past its half-radian domain");
  float cosine, sinc;
  small_arc_cos_sinc(distance_sq, cosine, sinc);
  return cosine * v + sinc * tangent;
}

} // namespace math
