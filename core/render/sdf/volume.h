/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

#include <cmath>
#include <concepts>
#include <type_traits>
#include <variant>
#include "core/math/3dmath.h"
#include "core/platform/platform.h"
#include "core/platform/attributes.h"

/**
 * @file volume.h
 * @brief 3D volumetric signed-distance shapes and the domain warps composed
 * with them.
 */

namespace SDF {

// ============================================================================
// 3D Volumetric SDF Shapes
// ============================================================================

HS_O3_BEGIN
/**
 * @brief 3D Torus signed distance field.
 *
 * The torus ring lies in the XZ plane with symmetry axis along Y.
 * Major radius R = ring centerline distance from origin.
 * Minor radius r = tube cross-section radius.
 * Returns plain float distances in Cartesian ray-space.
 */
struct Torus {
  float R; /**< Major radius (ring centerline). */
  float r; /**< Minor radius (tube cross-section). */

  /**
   * @brief Signed distance from a point to the torus surface.
   * @param p Query point in Cartesian ray-space.
   * @return Signed distance (negative inside, positive outside).
   */
  float distance(const math::Vector &p) const {
    float q = sqrtf(p.x * p.x + p.z * p.z) - R;
    return sqrtf(q * q + p.y * p.y) - r;
  }

  /**
   * @brief Outward normal direction at a point, from a precomputed XZ radius.
   * @param p Query point in Cartesian ray-space.
   * @param inv_xz_len 1 / sqrtf(p.x² + p.z²) for `p`, or 0 on the Y axis.
   * @return The outward normal direction, NOT unit length; the caller
   *         normalizes, or folds `p` through a linear map that it then
   *         normalizes.
   */
  math::Vector normal_raw(const math::Vector &p, float inv_xz_len) const {
    float scale = R * inv_xz_len;
    return p - math::Vector(p.x * scale, 0.0f, p.z * scale);
  }

  /**
   * @brief Surface normal at a point near the torus surface.
   * @param p Query point in Cartesian ray-space.
   * @return Unit outward normal.
   */
  math::Vector normal(const math::Vector &p) const {
    float xz_len = sqrtf(p.x * p.x + p.z * p.z);
    float inv_xz_len = (xz_len > 0.0f) ? 1.0f / xz_len : 0.0f;
    return normal_raw(p, inv_xz_len).normalized();
  }
};
HS_O3_END

/**
 * @brief Domain warp functions for composing with WarpedVolume.
 */
namespace Warp {

HS_O3_BEGIN
/**
 * @brief Oscillates the Y coordinate sinusoidally around the azimuthal
 * angle θ = atan2(z, x).
 *
 * Produces twisted/undulating geometry when composed with a torus.
 * Provides a Lipschitz correction for sphere tracing, established only for
 * amplitudes up to the major radius; see lipschitz() for its limit near the
 * polar axis.
 */
struct Twist {
  int twist;       /**< Number of oscillations around the ring. */
  float amplitude; /**< Vertical displacement magnitude. */
  float R;         /**< Major radius (needed for the Lipschitz bound). */
  /** Nonnegative twist * amplitude for gradient and Lipschitz bounds. */
  float twist_amp;
  float inv_s_cap; /**< Upper bound on the radial reciprocal factor. */

  /**
   * @brief Constructs a twist warp around a torus of major radius R.
   * @param oscillations Number of oscillations; must be >= 0 (HS_CHECK-enforced).
   * @param displacement Magnitude; must be >= 0 (HS_CHECK-enforced). Above
   *        @p major_radius a traced distance can exceed the true distance.
   * @param major_radius Major radius; must be > 0 (HS_CHECK-enforced).
   */
  Twist(int oscillations, float displacement, float major_radius)
      : twist(oscillations), amplitude(displacement), R(major_radius),
        twist_amp(static_cast<float>(oscillations) * displacement),
        inv_s_cap(2.0f / major_radius) {
    HS_CHECK(R > 0.0f, "SDF Volume: radius must be positive");
    HS_CHECK(twist >= 0, "SDF Volume: twist must be nonnegative");
    HS_CHECK(amplitude >= 0.0f, "SDF Volume: amplitude must be nonnegative");
  }

  /** @brief Precomputed context: s = sqrtf(x² + z²), shared across
   * apply/lipschitz. */
  using Ctx = float;

  /**
   * @brief Precomputes the shared per-point context s = sqrtf(x² + z²).
   * @param p Query point.
   * @return The radial distance s in the XZ plane.
   */
  Ctx make_ctx(const math::Vector &p) const {
    return sqrtf(p.x * p.x + p.z * p.z);
  }

  /**
   * @brief Warps the domain by displacing Y by amplitude * sin(twist * θ).
   * @param p Query point.
   * @param s Shared context from make_ctx(p).
   * @return The warped point.
   */
  math::Vector apply(const math::Vector &p, Ctx s) const {
    return math::Vector(p.x, p.y - amplitude * sin_ntheta(p, s), p.z);
  }

  /**
   * @brief sin(n*theta) at theta = atan2(z, x), without evaluating either.
   * @param p Query point.
   * @param s Precomputed context (radial distance in the XZ plane).
   * @return sin(twist * theta).
   * @details Chebyshev recurrence sin((k+1)t) = 2cos(t)sin(kt) - sin((k-1)t),
   * seeded from (cos t, sin t) = (x/s, z/s). Exact to float rounding.
   */
  float sin_ntheta(const math::Vector &p, Ctx s) const {
    return sin_ntheta_inv(p, s).sin_n;
  }

  /** @brief sin(twist*theta) with the Lipschitz argument that seeded it. */
  struct SinInv {
    float sin_n;         /**< sin(twist * theta). */
    float lipschitz_arg; /**< 1/s, capped on the axis or for zero twist.
                            Valid only for lipschitz() and lipschitz_inv().
                            correct_normal_inv() expects 0 on the axis. */
  };

  /**
   * @brief sin(n*theta) and the Lipschitz argument from one recurrence seed.
   * @param p Query point.
   * @param s Precomputed context (radial distance in the XZ plane).
   * @return sin(twist * theta) and the Lipschitz argument, 1/s.
   * @details On the axis or for zero twist, the argument is the reciprocal cap.
   */
  SinInv sin_ntheta_inv(const math::Vector &p, Ctx s) const {
    if (twist == 0 || s == 0.0f)
      return {0.0f, inv_s_cap};
    const float inv_s = 1.0f / s;
    const float two_cos = 2.0f * p.x * inv_s;
    float prev = 0.0f, cur = p.z * inv_s;
    if (twist == 2)
      return {two_cos * cur, inv_s};
    for (int k = 1; k < twist; ++k) {
      const float next = two_cos * cur - prev;
      prev = cur;
      cur = next;
    }
    return {cur, inv_s};
  }

  /**
   * @brief cos(n*theta) at theta = atan2(z, x), by the same recurrence.
   * @param p Query point.
   * @param s Precomputed context (radial distance in the XZ plane).
   * @return cos(twist * theta).
   */
  float cos_ntheta(const math::Vector &p, Ctx s) const {
    return sincos_ntheta(p, s).cos_n;
  }

  /** @brief Both harmonics of twist*theta from one recurrence pass. */
  struct SinCos {
    float sin_n; /**< sin(twist * theta). */
    float cos_n; /**< cos(twist * theta). */
  };

  /**
   * @brief sin(n*theta) and cos(n*theta) together, sharing one recurrence
   *        setup and loop.
   * @param p Query point.
   * @param s Precomputed context (radial distance in the XZ plane).
   * @return Both harmonics, matching sin_ntheta/cos_ntheta bit for bit.
   */
  SinCos sincos_ntheta(const math::Vector &p, Ctx s) const {
    return sincos_ntheta_inv(p, s > 0.0f ? 1.0f / s : 0.0f);
  }

  /**
   * @brief sin(n*theta) and cos(n*theta) from an already-computed 1/s.
   * @param p Query point.
   * @param inv_s Reciprocal of the XZ radius; 0 marks the degenerate axis.
   * @return Both harmonics, matching sincos_ntheta bit for bit.
   */
  SinCos sincos_ntheta_inv(const math::Vector &p, float inv_s) const {
    if (twist == 0 || inv_s == 0.0f)
      return {0.0f, 1.0f};
    const float two_cos = 2.0f * p.x * inv_s;
    float sin_prev = 0.0f, sin_cur = p.z * inv_s;
    float cos_prev = 1.0f, cos_cur = p.x * inv_s;
    if (twist == 2)
      return {two_cos * sin_cur, two_cos * cos_cur - 1.0f};
    for (int k = 1; k < twist; ++k) {
      const float sin_next = two_cos * sin_cur - sin_prev;
      sin_prev = sin_cur;
      sin_cur = sin_next;
      const float cos_next = two_cos * cos_cur - cos_prev;
      cos_prev = cos_cur;
      cos_cur = cos_next;
    }
    return {sin_cur, cos_cur};
  }

  /**
   * @brief Clamped angular-max bound on the warp Jacobian norm.
   * @param s Precomputed context (radial distance in the XZ plane).
   * @return Angular-max bound (>= 1), with the radial reciprocal capped.
   * @note The radial clamp can under-report the local norm near the axis.
   */
  float lipschitz(const math::Vector & /*p*/, Ctx s) const {
    return lipschitz(s > 0.0f ? 1.0f / s : inv_s_cap);
  }

  /**
   * @brief Clamped angular-max bound from an already-computed 1/s.
   * @param inv_s Reciprocal of the XZ radius, from sin_ntheta_inv().
   * @return Angular-max bound (>= 1), with the radial factor clamped.
   * @details The warp Jacobian is the shear I - e_y·gᵀ with e_y ⊥ g and
   * |g| = |twist·amplitude·cos(twist·theta)|/s. The bound replaces |g| with
   * γ = |twist·amplitude|·min(1/s, inv_s_cap) in γ/2 + √(1 + γ²/4),
   * dropping the cosine and applying the radial reciprocal cap.
   */
  float lipschitz(float inv_s) const {
    if (twist == 0)
      return 1.0f;
    const float gamma = twist_amp * fminf(inv_s, inv_s_cap);
    return 0.5f * gamma + sqrtf(1.0f + 0.25f * gamma * gamma);
  }

  /**
   * @brief Reciprocal of the Lipschitz constant, from an already-computed 1/s.
   * @param inv_s Reciprocal of the XZ radius, from sin_ntheta_inv().
   * @return Floating-point reciprocal estimate; large gradients can round it
   *         to zero or overflow.
   * @details In exact arithmetic, (√(1+γ²/4) - γ/2)(√(1+γ²/4) + γ/2) = 1.
   * The subtraction estimates the reciprocal without a divide.
   */
  float lipschitz_inv(float inv_s) const {
    if (twist == 0)
      return 1.0f;
    const float gamma = twist_amp * fminf(inv_s, inv_s_cap);
    return sqrtf(1.0f + 0.25f * gamma * gamma) - 0.5f * gamma;
  }

  /**
   * @brief Maximum possible inflation of the bounding volume.
   * @return The displacement amplitude in Cartesian length units.
   */
  float bounding_inflation() const { return amplitude; }

  /**
   * @brief Analytical normal correction via the chain rule (once per hit).
   * @param p Query point.
   * @param base_n Unwarped surface normal, unit length.
   * @param s Precomputed context (radial distance in the XZ plane).
   * @return The corrected unit normal accounting for the warp.
   */
  math::Vector correct_normal(const math::Vector &p, const math::Vector &base_n,
                              Ctx s) const {
    if (twist_amp == 0.0f)
      return base_n;
    return correct_normal(p, base_n, s, cos_ntheta(p, s));
  }

  /**
   * @brief Normal correction from an already-computed cos(twist*theta).
   * @param p Query point.
   * @param base_n Unwarped surface normal; need not be unit length.
   * @param s Precomputed context (radial distance in the XZ plane).
   * @param cos_n cos(twist * theta) at `p`.
   * @return The corrected unit normal.
   * @details The correction is a linear map of base_n, so scaling base_n scales
   * the result and the final normalize cancels it.
   */
  math::Vector correct_normal(const math::Vector &p, const math::Vector &base_n,
                              Ctx s, float cos_n) const {
    return correct_normal_inv(p, base_n, s > 0.0f ? 1.0f / s : 0.0f, cos_n);
  }

  /**
   * @brief Normal correction from an already-computed 1/s and cos(twist*theta).
   * @param p Query point.
   * @param base_n Unwarped surface normal; need not be unit length.
   * @param inv_s Reciprocal of the XZ radius; 0 marks the degenerate axis.
   * @param cos_n cos(twist * theta) at `p`.
   * @return The corrected unit normal.
   */
  math::Vector correct_normal_inv(const math::Vector &p,
                                  const math::Vector &base_n, float inv_s,
                                  float cos_n) const {
    float dh_dtheta = twist_amp * cos_n;
    float inv_s2 = inv_s * inv_s;

    float dh_dx = dh_dtheta * (-p.z) * inv_s2;
    float dh_dz = dh_dtheta * p.x * inv_s2;

    return math::Vector(base_n.x - base_n.y * dh_dx, base_n.y,
                        base_n.z - base_n.y * dh_dz)
        .normalized();
  }
};

/** @brief Twist around a torus with a calibrated single-twist trace cap. */
struct TorusTwist : Twist {
  float r; /**< Minor radius of the torus used to construct the warp. */

  /**
   * @brief Builds the warp and its radial reciprocal cap.
   * @param oscillations Number of oscillations around the torus.
   * @param displacement Vertical displacement amplitude.
   * @param torus Torus with minor radius at most half its major radius.
   */
  TorusTwist(int oscillations, float displacement, const Torus &torus)
      : Twist(oscillations, displacement, torus.R), r(torus.r) {
    if (oscillations == 1) {
      // At s < R/2, min(1/s, 2/I) bounds 2/(s+I), where I is the inner radius.
      inv_s_cap = 2.0f / (torus.R - torus.r);
    }
  }
};
HS_O3_END

} // namespace Warp

/**
 * @brief The domain-warp interface WarpedVolume's generic path calls.
 * @tparam T Candidate warp type.
 * @details correct_normal() is optional and detected separately; the generic
 * path returns the base normal unchanged when it is absent.
 */
template <typename T>
concept VolumeWarp =
    requires(const T &w, const math::Vector &p, typename T::Ctx ctx) {
      { w.make_ctx(p) } -> std::same_as<typename T::Ctx>;
      { w.apply(p, ctx) } -> std::same_as<math::Vector>;
      { w.lipschitz(p, ctx) } -> std::same_as<float>;
      { w.bounding_inflation() } -> std::same_as<float>;
    };

/**
 * @brief The volume-SDF interface WarpedVolume's generic path calls.
 * @tparam T Candidate base shape type.
 * @details Outside the shape, `distance()` must be 1-Lipschitz and must
 * not exceed the true distance to the surface.
 */
template <typename T>
concept VolumeShape = requires(const T &s, const math::Vector &p) {
  { s.distance(p) } -> std::same_as<float>;
  { s.normal(p) } -> std::same_as<math::Vector>;
};

/**
 * @brief Composable domain-warped volume SDF.
 *
 * Applies a Warp to the input domain of any 3D volume SDF, with:
 * - Bounding fast-path (skips warp trig when far from surface)
 * - Lipschitz correction for sphere tracing, subject to the warp's limits
 * - Normal correction via the warp's chain rule
 *
 * The base and warp satisfy VolumeShape and VolumeWarp. The TORUS_TWIST
 * specialization additionally calls the reciprocal-sharing members of the
 * concrete Torus/Twist pair it is keyed on, which neither concept describes.
 * Reconstruct the volume when its radii or warp parameters change.
 * @pre Tracing a Torus base under Twist or TorusTwist requires a minor radius
 * of at most half the major radius and the warp's major radius equal to the
 * base's. TorusTwist also requires equal minor radii.
 */
HS_O3_BEGIN
template <typename Shape, typename WarpT> struct WarpedVolume {
  static_assert(VolumeShape<Shape>);
  static_assert(VolumeWarp<WarpT>);

  Shape base; /**< The underlying volume SDF being warped. */
  WarpT warp; /**< The domain warp applied before the base SDF. */

  /**
   * @brief Distance up to which the caller needs an accurate value.
   * @details Above this threshold the fast path may return a coarse lower
   * bound. Zero selects the warp's maximum displacement. Set `precision` to
   * cover the hit or antialiasing band if it exceeds that displacement.
   */
  float precision = 0.0f;

  /** True when the base/warp pair admits the tight per-axis bound. */
  static constexpr bool TORUS_TWIST =
      std::is_same_v<Shape, ::SDF::Torus> &&
      (std::is_same_v<WarpT, ::SDF::Warp::Twist> ||
       std::is_same_v<WarpT, ::SDF::Warp::TorusTwist>);
  /** True when the warp lacks the torus's calibrated trace cap. */
  static constexpr bool CORRECT_AXIS =
      TORUS_TWIST && std::is_same_v<WarpT, ::SDF::Warp::Twist>;

  /** @brief Secant bound on the inverse shear norm in the axial region. */
  struct AxisCorrection {
    float limit = 0.0f;     ///< Radial limit of the tighter bound.
    float intercept = 0.0f; ///< Inverse shear norm at the axis.
    float slope = 0.0f; ///< Inverse shear norm change per unit radial distance.
  };

  /** @brief Builds a conservative linear bound for single-twist rays.
   * @return Correction parameters, inactive for other volume warps. */
  AxisCorrection make_axis_correction() const {
    if constexpr (CORRECT_AXIS) {
      const float inner = base.R - base.r;
      const float limit = fminf(warp.R - inner, 0.5f * warp.R);
      if (warp.twist == 1 && inner > 0.0f && limit > 0.0f) {
        // The normalized planar chord is bounded by chord / mean radius.
        // The resulting inverse shear norm is concave in the radius sum.
        const auto inv_norm = [&](float sum) {
          return sum / (sqrtf(sum * sum + warp.amplitude * warp.amplitude) +
                        warp.amplitude);
        };
        const float intercept = inv_norm(inner);
        return {limit, intercept,
                (inv_norm(inner + limit) - intercept) / limit};
      }
    }
    return {};
  }

  /// Single-twist axis correction for the volume's radii and warp amplitude.
  HS_NO_UNIQUE_ADDRESS
  std::conditional_t<CORRECT_AXIS, AxisCorrection, std::monostate>
      axis_correction = [&] {
        if constexpr (CORRECT_AXIS)
          return make_axis_correction();
        else
          return std::monostate{};
      }();

  /** @brief Checks the radii required by the Torus/Twist trace bound. */
  void check_trace_preconditions() const {
    if constexpr (TORUS_TWIST) {
      HS_CHECK(base.r <= base.R * 0.5f,
               "WarpedVolume Torus minor radius must not exceed half its "
               "major radius");
      HS_CHECK(warp.R == base.R,
               "WarpedVolume Torus major radius must match its warp");
      if constexpr (std::is_same_v<WarpT, ::SDF::Warp::TorusTwist>)
        HS_CHECK(warp.r == base.r,
                 "WarpedVolume Torus minor radius must match its warp");
    }
  }

  /**
   * @brief Squared distance to the twist-inflated torus centerline.
   * @param p Query point in Cartesian ray-space.
   * @param radial Distance of @p p from the torus axis.
   * @return Squared distance to the inflated centerline.
   */
  float torus_bound_squared(const math::Vector &p, float radial) const
    requires(TORUS_TWIST)
  {
    const float q = radial - base.R;
    const float dy = fmaxf(fabsf(p.y) - warp.bounding_inflation(), 0.0f);
    return q * q + dy * dy;
  }

  /**
   * @brief Cheap lower bound on the warped distance.
   * @param p Query point in Cartesian ray-space.
   * @return A lower bound on the distance to the warped surface.
   */
  float bounding_distance(const math::Vector &p) const {
    if constexpr (TORUS_TWIST) {
      // Twist moves only y, by at most bounding_inflation(), so the warped
      // surface lies inside the torus swept +-A along y; this is that solid's
      // exact distance, hence a lower bound.
      return sqrtf(torus_bound_squared(p, sqrtf(p.x * p.x + p.z * p.z))) -
             base.r;
    } else {
      return base.distance(p) - warp.bounding_inflation();
    }
  }

  /**
   * @brief Raw warped SDF distance with no Lipschitz correction.
   * @param p Query point in Cartesian ray-space.
   * @return The base SDF evaluated at the warped point (use for surface
   * projection).
   */
  float raw_distance(const math::Vector &p) const {
    auto ctx = warp.make_ctx(p);
    return base.distance(warp.apply(p, ctx));
  }

  /**
   * @brief Distance with bounding fast-path and Lipschitz correction.
   * @param p Query point in Cartesian ray-space.
   * @return Lipschitz-corrected exterior distance. Interior values are the
   * uncorrected warped base distance, not safe interior clearance.
   */
  float distance(const math::Vector &p) const {
    const float gate =
        (precision > 0.0f) ? precision : warp.bounding_inflation();
    if constexpr (TORUS_TWIST) {
      // gate + base.r > 0, so bounding_distance(p) > gate is exactly
      // qq > (gate + base.r)²; the sqrt is then only the fast path's result.
      const float s = sqrtf(p.x * p.x + p.z * p.z);
      const float qq = torus_bound_squared(p, s);
      const float t = gate + base.r;
      if (qq > t * t)
        return sqrtf(qq) - base.r;

      const auto h = warp.sin_ntheta_inv(p, s);
      const math::Vector warped(p.x, p.y - warp.amplitude * h.sin_n, p.z);
      float d = base.distance(warped);
      if (d > 0.0f) {
        if constexpr (CORRECT_AXIS)
          if (s < axis_correction.limit)
            return d * (axis_correction.intercept + s * axis_correction.slope);
        d *= warp.lipschitz_inv(h.lipschitz_arg);
      }
      return d;
    } else {
      const float bd = bounding_distance(p);
      if (bd > gate)
        return bd;

      auto ctx = warp.make_ctx(p);
      float d = base.distance(warp.apply(p, ctx));
      if (d > 0.0f) {
        float lip = warp.lipschitz(p, ctx);
        if (lip > 1.0f)
          d /= lip;
      }
      return d;
    }
  }

  /**
   * @brief Surface normal with the warp's chain-rule correction.
   * @param p Query point in Cartesian ray-space.
   * @return The corrected unit surface normal.
   */
  math::Vector normal(const math::Vector &p) const {
    auto ctx = warp.make_ctx(p);
    if constexpr (TORUS_TWIST) {
      // Prepare the twist gradient and unnormalized torus normal.
      const float inv_s = ctx > 0.0f ? 1.0f / ctx : 0.0f;
      if (warp.twist_amp == 0.0f)
        return base.normal_raw(p, inv_s).normalized();
      auto h = warp.sincos_ntheta_inv(p, inv_s);
      math::Vector warped(p.x, p.y - warp.amplitude * h.sin_n, p.z);
      return warp.correct_normal_inv(p, base.normal_raw(warped, inv_s), inv_s,
                                     h.cos_n);
    } else {
      math::Vector base_n = base.normal(warp.apply(p, ctx));
      if constexpr (requires { warp.correct_normal(p, base_n, ctx); }) {
        return warp.correct_normal(p, base_n, ctx);
      }
      return base_n;
    }
  }
};
HS_O3_END

} // namespace SDF
