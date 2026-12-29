/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file
 * @brief Tests sphere tracing of domain-warped volumes. */

#include "tests/sdf/common.h"
#include <limits>
#include <numbers>

namespace hs_test::sdf_tests {

// ============================================================================
// WarpedVolume + Warp::Twist (domain warp, Lipschitz bound, normal correction)
// ============================================================================

/** @brief Verifies Twist::apply displaces Y by amplitude·sin(twist·θ), θ=atan2(z,x). */
inline void test_twist_apply_displaces_y() {
  SDF::Warp::Twist tw{/*twist=*/1, /*amplitude=*/0.3f, /*R=*/1.0f};

  // θ = atan2(0, 1) = 0 → no displacement.
  math::Vector a(1.0f, 0.5f, 0.0f);
  math::Vector ra = tw.apply(a, tw.make_ctx(a));
  HS_EXPECT_VEC(ra, math::Vector(1.0f, 0.5f, 0.0f), 1e-3f);

  // θ = π/2 → sin(twist·π/2) = 1 → Y drops by amplitude.
  math::Vector b(0.0f, 0.5f, 1.0f);
  math::Vector rb = tw.apply(b, tw.make_ctx(b));
  HS_EXPECT_VEC(rb, math::Vector(0.0f, 0.5f - 0.3f, 1.0f), 5e-4f);
}

/** @brief Verifies Twist::lipschitz is 1 for twist 0 and matches the closed form otherwise. */
inline void test_twist_lipschitz_identity_and_closed_form() {
  SDF::Warp::Twist flat{0, 0.5f, 1.0f};
  HS_EXPECT_NEAR(flat.lipschitz(math::Vector(2, 0, 0),
                                flat.make_ctx(math::Vector(2, 0, 0))),
                 1.0f, 1e-6f);

  // twist=2, amplitude=0.5 at s=2: γ = 0.5, bound = γ/2 + √(1 + γ²/4).
  SDF::Warp::Twist tw{2, 0.5f, 1.0f};
  math::Vector p(2, 0, 0);
  float s = tw.make_ctx(p);
  HS_EXPECT_NEAR(s, 2.0f, 1e-6f);
  float gamma = 0.5f;
  float expected = 0.5f * gamma + std::sqrt(1.0f + 0.25f * gamma * gamma);
  HS_EXPECT_NEAR(tw.lipschitz(p, s), expected, 1e-5f);
}

/** @brief TorusTwist applies the radial cap to the bound and its reciprocal. */
inline void test_torus_twist_lipschitz_uses_calibrated_cap() {
  const SDF::Torus torus{1.0f, 0.5f};
  const SDF::Warp::TorusTwist twist{1, 0.3f, torus};
  for (const float radius : {0.0f, 0.125f, 0.375f, 1.0f}) {
    const math::Vector point(radius, 0.0f, 0.0f);
    const float context = twist.make_ctx(point);
    const auto sample = twist.sin_ntheta_inv(point, context);
    const float cap = 2.0f / (torus.R - torus.r);
    const float gamma =
        0.3f * (radius == 0.0f ? cap : std::min(1.0f / radius, cap));
    const float expected =
        0.5f * gamma + std::sqrt(1.0f + 0.25f * gamma * gamma);
    HS_EXPECT_NEAR(twist.lipschitz(point, context), expected, 1e-6f);
    HS_EXPECT_NEAR(twist.lipschitz_inv(sample.lipschitz_arg), 1.0f / expected,
                   1e-6f);
  }
}

/** @brief Verifies Twist::bounding_inflation returns the displacement amplitude. */
inline void test_twist_bounding_inflation() {
  SDF::Warp::Twist tw{3, 0.42f, 1.0f};
  HS_EXPECT_NEAR(tw.bounding_inflation(), 0.42f, 1e-6f);
}

/** @brief Estimates the raw warped field's unit gradient.
 * @param volume Warped volume to sample.
 * @param p Position in ray space.
 * @return Normalized central difference. */
inline math::Vector warped_gradient(const auto &volume, const math::Vector &p) {
  return central_difference(
             [&](const math::Vector &q) { return volume.raw_distance(q); }, p,
             1e-3f)
      .normalized();
}

/** @brief Generic warps bound exterior steps and transform surface normals. */
inline void test_warped_ball_distance_and_normal() {
  using math::Vector;
  struct Ball {
    float radius;
    float distance(const Vector &p) const { return p.length() - radius; }
    Vector normal(const Vector &p) const { return p.normalized(); }
  };
  const Ball ball{1.0f};
  const SDF::Warp::Twist twist{1, 0.25f, ball.radius};
  const SDF::WarpedVolume volume{ball, twist};
  const Vector distant(2.0f, 0.3f, 0.1f);
  HS_EXPECT_NEAR(volume.distance(distant),
                 distant.length() - ball.radius - twist.amplitude, 1e-6f);

  const Vector exterior(1.0f, 0.5f, 0.25f);
  const float lip = twist.lipschitz(exterior, twist.make_ctx(exterior));
  HS_EXPECT_GT(lip, 1.0f);
  HS_EXPECT_GT(volume.raw_distance(exterior), 0.0f);
  HS_EXPECT_NEAR(volume.distance(exterior), volume.raw_distance(exterior) / lip,
                 1e-6f);
  const Vector interior(0.5f, 0.1f, 0.2f);
  HS_EXPECT_LT(volume.raw_distance(interior), 0.0f);
  HS_EXPECT_NEAR(volume.distance(interior), volume.raw_distance(interior),
                 1e-6f);
  HS_EXPECT_VEC(volume.normal(exterior), warped_gradient(volume, exterior),
                5e-4f);

  struct Translate {
    using Ctx = float;
    Ctx make_ctx(const Vector &) const { return bounding_inflation(); }
    Vector apply(const Vector &p, Ctx dy) const {
      return p - math::Y_AXIS * dy;
    }
    float lipschitz(const Vector &, Ctx) const { return 1.0f; }
    float bounding_inflation() const { return 0.25f; }
  };
  const SDF::WarpedVolume translated{ball, Translate{}};
  HS_EXPECT_VEC(translated.normal(exterior),
                ball.normal(exterior - math::Y_AXIS * 0.25f), 1e-6f);
}

/** @brief A precision band wider than the twist amplitude retains corrected distances. */
inline void test_twisted_torus_precision_above_amplitude() {
  const SDF::Torus torus{0.45f, 0.14f};
  const SDF::Warp::Twist warp{2, 0.35f, torus.R};
  const SDF::WarpedVolume wide{torus, warp, 0.6f};
  const SDF::WarpedVolume coarse{torus, warp, 0.0f};
  for (float theta : {0.0f, 0.4f, 0.8f, 2.0f}) {
    const math::Vector p(1.05f * cosf(theta), 0.0f, 1.05f * sinf(theta));
    const float bound = wide.bounding_distance(p);
    HS_EXPECT_GT(bound, warp.amplitude);
    HS_EXPECT_LT(bound, wide.precision);
    const float lip = warp.lipschitz(p, warp.make_ctx(p));
    HS_EXPECT_NEAR(wide.distance(p), wide.raw_distance(p) / lip, 1e-6f);
    HS_EXPECT_NEAR(coarse.distance(p), bound, 1e-6f);
  }
}

/** @brief Compares twist kernels with the unspecialized harmonic recurrence:
 *  the interior distance, the normal and the precision-gated distance. */
inline void test_twisted_torus_matches_recurrence() {
  hs::Pcg32 rng(0x73145u);
  float worst_distance = 0.0f, worst_normal = 0.0f;
  int inside_samples = 0, near_exterior_samples = 0;
  for (int twist = 0; twist <= 8; ++twist) {
    for (float scale : {0.001f, 0.03f, 0.3f, 1.0f, 4.0f}) {
      for (float precision : {0.0f, 0.014f * scale, 0.14f * scale}) {
        const SDF::WarpedVolume<SDF::Torus, SDF::Warp::Twist> torus{
            {0.45f * scale, 0.14f * scale},
            {twist, 0.35f * scale, 0.45f * scale},
            precision};
        const auto &base = torus.base;
        const auto &warp = torus.warp;
        const float gate = precision > 0.0f ? precision : warp.amplitude;
        auto exact = torus;
        exact.precision = std::numeric_limits<float>::infinity();
        for (int i = 0; i < 512; ++i) {
          const float theta = rand_uniform(rng, -math::PI_F, math::PI_F);
          const float tube_angle = rand_uniform(rng, -math::PI_F, math::PI_F);
          float radius = base.R + rand_uniform(rng, -2.0f, 2.0f) * base.r;
          if (i < 4)
            radius = static_cast<float>(i) * 0.5f * math::TOLERANCE;
          const math::Vector p(radius * cosf(theta),
                               warp.amplitude * sinf(twist * theta) +
                                   base.r * sinf(tube_angle),
                               radius * sinf(theta));
          const float s = sqrtf(p.x * p.x + p.z * p.z);
          const float inv_s = s > 0.0f ? 1.0f / s : 0.0f;
          float sin_prev = 0.0f, sin_n = p.z * inv_s;
          float cos_prev = 1.0f, cos_n = p.x * inv_s;
          const float two_cos = 2.0f * p.x * inv_s;
          for (int k = 1; k < twist; ++k) {
            const float sin_next = two_cos * sin_n - sin_prev;
            sin_prev = sin_n;
            sin_n = sin_next;
            const float cos_next = two_cos * cos_n - cos_prev;
            cos_prev = cos_n;
            cos_n = cos_next;
          }
          if (twist == 0 || s == 0.0f) {
            sin_n = 0.0f;
            cos_n = 1.0f;
          }
          const math::Vector warped(p.x, p.y - warp.amplitude * sin_n, p.z);
          const float expected = base.distance(warped);
          const float distance = torus.distance(p);
          if (distance <= gate) {
            HS_EXPECT_EQ(distance, exact.distance(p));
            near_exterior_samples += distance > 0.0f;
          }
          if (expected <= 0.0f) {
            ++inside_samples;
            worst_distance =
                fold_worst(worst_distance, fabsf(distance - expected) / scale);
          }
          if (s > 0.0f) {
            const math::Vector expected_normal = warp.correct_normal_inv(
                p, base.normal_raw(warped, inv_s), inv_s, cos_n);
            const math::Vector difference = torus.normal(p) - expected_normal;
            worst_normal = fold_worst(worst_normal, difference.length());
          }
        }
      }
    }
  }
  HS_EXPECT_GT(inside_samples, 0);
  HS_EXPECT_GT(near_exterior_samples, 0);
  HS_EXPECT_LT(worst_distance, 2e-6f);
  HS_EXPECT_LT(worst_normal, 2e-6f);
}

/// The twist harmonics agree on and near the axis.
inline void test_twist_axis_siblings_agree() {
  for (int twist = 0; twist <= 8; ++twist) {
    const SDF::Warp::Twist warp{twist, 0.35f, 0.45f};
    for (float s : {0.0f, 0.5f * math::TOLERANCE, math::TOLERANCE}) {
      for (const math::Vector &p :
           {math::Vector(s, 0.1f, 0.0f), math::Vector(0.0f, 0.1f, s),
            math::Vector(-0.6f * s, -0.1f, 0.8f * s)}) {
        const auto both = warp.sincos_ntheta(p, s);
        const auto sin_inv = warp.sin_ntheta_inv(p, s);
        HS_EXPECT_EQ(warp.sin_ntheta(p, s), both.sin_n);
        HS_EXPECT_EQ(warp.cos_ntheta(p, s), both.cos_n);
        HS_EXPECT_EQ(sin_inv.sin_n, both.sin_n);
        if (twist > 0 && s > 0.0f)
          HS_EXPECT_EQ(sin_inv.lipschitz_arg, 1.0f / s);
        else
          HS_EXPECT_EQ(sin_inv.lipschitz_arg, warp.inv_s_cap);
      }
    }
  }
}

/// A step near a tiny twisted torus does not reach a known interior point.
inline void test_tiny_twisted_torus_conservative_step() {
  constexpr float MAJOR = 0.0002f, MINOR = 0.0001f, AMPLITUDE = 0.001f;
  const SDF::WarpedVolume volume{SDF::Torus{MAJOR, MINOR},
                                 SDF::Warp::Twist{1, AMPLITUDE, MAJOR}};
  const math::Vector EXTERIOR(0.0f, AMPLITUDE, 0.00009999f);
  const math::Vector INTERIOR(0.0f, AMPLITUDE, 0.00010001f);
  HS_EXPECT_LT(volume.distance(INTERIOR), 0.0f);
  const float step = volume.distance(EXTERIOR);
  HS_EXPECT_GT(step, 0.0f);
  HS_EXPECT_LE(step, (INTERIOR - EXTERIOR).length());
}

/**
 * @brief Minimizes the distance from a point to a twisted torus surface.
 * @param p Query point.
 * @param R Major radius.
 * @param r Minor radius.
 * @param n Twist count.
 * @param A Twist amplitude.
 * @param steps Number of theta samples around the surface.
 * @return Refined unsigned distance to the nearest tube circle.
 * @details The surface is the union over theta of tube circles of radius r
 * centered at (R cos t, A sin(n t), R sin t) in the plane spanned by the radial
 * direction at t and the y axis, so the tube angle is solved in closed form and
 * only theta needs a search. Refines the best sample with golden-section search.
 */
inline double twisted_torus_distance(const math::Vector &p, double R, double r,
                                     int n, double A, int steps) {
  const auto distance_sq = [&](double t) {
    const double ct = std::cos(t), st = std::sin(t);
    const double dx = p.x - R * ct, dy = p.y - A * std::sin(n * t),
                 dz = p.z - R * st;
    const double u = dx * ct + dz * st;
    const double w = -dx * st + dz * ct;
    const double rad = std::sqrt(u * u + dy * dy) - r;
    return rad * rad + w * w;
  };

  const double step = 2.0 * std::numbers::pi / steps;
  double best_angle = 0.0;
  double best = distance_sq(best_angle);
  for (int i = 1; i < steps; ++i) {
    const double angle = i * step;
    const double value = distance_sq(angle);
    if (value < best) {
      best_angle = angle;
      best = value;
    }
  }

  constexpr double RATIO = std::numbers::phi - 1.0;
  double lo = best_angle - step, hi = best_angle + step;
  double a = hi - RATIO * (hi - lo), b = lo + RATIO * (hi - lo);
  double da = distance_sq(a), db = distance_sq(b);
  for (int i = 0; i < 32; ++i) {
    if (da < db) {
      hi = b;
      b = a;
      db = da;
      a = hi - RATIO * (hi - lo);
      da = distance_sq(a);
    } else {
      lo = a;
      a = b;
      da = db;
      b = lo + RATIO * (hi - lo);
      db = distance_sq(b);
    }
  }
  return std::sqrt(std::min({best, da, db}));
}

/** @brief Twisted-torus dimensions and warp controls for the oracle cases. */
struct TwistedTorusCase {
  const char *label; ///< Context shown for a failing case.
  double R,          ///< Torus major radius.
      r,             ///< Torus tube radius.
      A;             ///< Vertical warp amplitude.
  int n;             ///< Warp cycles per revolution.
};

/** @brief Thin-tube fixture with a narrow minimum in the distance search. */
inline constexpr TwistedTorusCase THIN_TORUS_CASE{"thin tube", 2.0, 0.05, 0.9,
                                                  7};

/** @brief Shared nominal and boundary torus fixtures for distance checks. */
inline constexpr TwistedTorusCase TWISTED_TORUS_COMMON_CASES[] = {
    {"nominal", 1.0, 0.3, 0.2, 3},
    {"zero amplitude", 1.0, 0.3, 0.0, 3},
    {"zero twist", 1.0, 0.3, 0.2, 0},
    {"large amplitude", 1.0, 0.31, 2.5, 5},
    {"single twist", 0.45, 0.14, 0.35, 1},
    {"default twist", 0.45, 0.14, 0.35, 2},
    {"max twist", 0.45, 0.14, 0.35, 8},
    THIN_TORUS_CASE};

/** @brief Pins march distances against an independently sampled surface. */
inline void test_warped_volume_distance_is_sphere_trace_safe() {
  using CalibratedTorus = SDF::WarpedVolume<SDF::Torus, SDF::Warp::TorusTwist>;
  static_assert(!CalibratedTorus::CORRECT_AXIS);
  static_assert(sizeof(SDF::Warp::TorusTwist) ==
                sizeof(SDF::Warp::Twist) + sizeof(float));
  static_assert(sizeof(CalibratedTorus) == sizeof(SDF::Torus) +
                                               sizeof(SDF::Warp::TorusTwist) +
                                               sizeof(float));
  constexpr TwistedTorusCase EXTRA_CASES[] = {
      {"wide tube", 1.0, 0.5, 0.5, 2}, {"wide max twist", 1.0, 0.5, 0.8, 8}};
  hs::Pcg32 rng(0x51afeu);
  int correction_needed = 0;
  for (const auto cases :
       {std::span<const TwistedTorusCase>(TWISTED_TORUS_COMMON_CASES),
        std::span<const TwistedTorusCase>(EXTRA_CASES)})
    for (const TwistedTorusCase &c : cases) {
      HS_CONTEXT(c.label);
      SDF::WarpedVolume<SDF::Torus, SDF::Warp::Twist> volume{
          SDF::Torus{static_cast<float>(c.R), static_cast<float>(c.r)},
          SDF::Warp::Twist{c.n, static_cast<float>(c.A),
                           static_cast<float>(c.R)}};
      const CalibratedTorus calibrated{
          volume.base,
          SDF::Warp::TorusTwist{c.n, static_cast<float>(c.A), volume.base}};
      for (int kind = 0; kind < 2; ++kind)
        for (int i = 0; i < 96; ++i) {
          const double theta = rand_uniform(rng, 0.0f, 2.0f * math::PI_F);
          const double phi = rand_uniform(rng, 0.0f, 2.0f * math::PI_F);
          const double radius = c.r * rand_uniform(rng, 1.01f, 1.8f);
          const double radial =
              kind == 0
                  ? c.R + radius * std::cos(phi)
                  : rand_uniform(rng, 0.0f, static_cast<float>(0.6f * c.R));
          const double y =
              kind == 0 ? radius * std::sin(phi) + c.A * std::sin(c.n * theta)
                        : rand_uniform(rng, -(c.A + c.r), c.A + c.r);
          const math::Vector p(static_cast<float>(radial * std::cos(theta)),
                               static_cast<float>(y),
                               static_cast<float>(radial * std::sin(theta)));
          const double truth =
              twisted_torus_distance(p, c.R, c.r, c.n, c.A, 20000);
          const float distance = volume.distance(p);
          HS_EXPECT_TRUE(std::isfinite(distance));
          if (kind == 0)
            HS_EXPECT_GT(distance, 0.0f);
          if (kind == 0 || distance > 0.0f)
            HS_EXPECT_LE(distance, truth + 1e-4);
          const float calibrated_distance = calibrated.distance(p);
          if (c.n == 1)
            HS_EXPECT_LE(calibrated_distance, truth + 1e-4);
          else
            HS_EXPECT_EQ(calibrated_distance, distance);
          correction_needed += volume.raw_distance(p) > truth + 1e-4;
        }
    }
  HS_EXPECT_GT(correction_needed, 0);

  {
    HS_CONTEXT("single twist near axis");
    constexpr math::Vector POINT(0.0000541f, 0.532574f, -0.0013408f);
    const SDF::WarpedVolume volume{SDF::Torus{0.45f, 0.14f},
                                   SDF::Warp::Twist{1, 0.35f, 0.45f}, 0.42f};
    const double truth =
        twisted_torus_distance(POINT, 0.45, 0.14, 1, 0.35, 20000);
    HS_EXPECT_GT(volume.distance(POINT), 0.0f);
    HS_EXPECT_LE(volume.distance(POINT), truth + 1e-4);
    const CalibratedTorus calibrated{
        volume.base, SDF::Warp::TorusTwist{1, 0.35f, volume.base}, 0.42f};
    HS_EXPECT_GT(calibrated.distance(POINT), 0.0f);
    HS_EXPECT_LE(calibrated.distance(POINT), truth + 1e-4);
  }

  HS_CONTEXT("thin tube close approach");
  constexpr math::Vector POINT(1.2712f, 0.1505f, -1.5432f);
  constexpr auto C = THIN_TORUS_CASE;
  const double truth = twisted_torus_distance(POINT, C.R, C.r, C.n, C.A, 20000);
  HS_EXPECT_NEAR(truth, 0.0002538244, 1e-6);
  const SDF::WarpedVolume volume{
      SDF::Torus{static_cast<float>(C.R), static_cast<float>(C.r)},
      SDF::Warp::Twist{C.n, static_cast<float>(C.A), static_cast<float>(C.R)}};
  HS_EXPECT_GT(volume.distance(POINT), 0.0f);
  HS_EXPECT_LE(volume.distance(POINT), truth + 1e-4);
}

/**
 * @brief Verifies WarpedVolume::bounding_distance never over-estimates the
 *        distance to the warped surface, over randomized points and torus/twist
 *        parameter sets.
 */
inline void test_warped_volume_bounding_distance_never_over_estimates() {
  constexpr TwistedTorusCase EXTRA_CASES[] = {{"fat tube", 0.5, 0.45, 0.1, 1}};

  hs::Pcg32 rng(0x5eed1337u);
  const auto next = [&rng]() {
    return static_cast<double>(rand_uniform(rng, 0.0f, 1.0f));
  };

  for (const auto cases :
       {std::span<const TwistedTorusCase>(TWISTED_TORUS_COMMON_CASES),
        std::span<const TwistedTorusCase>(EXTRA_CASES)})
    for (const TwistedTorusCase &c : cases) {
      HS_CONTEXT(c.label);
      SDF::WarpedVolume<SDF::Torus, SDF::Warp::Twist> wv{
          SDF::Torus{static_cast<float>(c.R), static_cast<float>(c.r)},
          SDF::Warp::Twist{c.n, static_cast<float>(c.A),
                           static_cast<float>(c.R)}};
      const double reach = c.R + c.r + c.A + 1.0;

      for (int k = 0; k < 240; ++k) {
        math::Vector p;
        const int kind = k % 4;
        if (kind == 0) {
          p = math::Vector(0.0f, static_cast<float>((next() * 2 - 1) * reach),
                           0.0f);
        } else if (kind == 1 || kind == 2) {
          // On or inside the tube: radius scaled to at most the minor radius.
          const double t = next() * 2 * std::numbers::pi,
                       ph = next() * 2 * std::numbers::pi;
          const double rr = c.r * (kind == 1 ? next() * 0.9 : 1.0);
          const double x = c.R + rr * std::cos(ph);
          p = math::Vector(
              static_cast<float>(x * std::cos(t)),
              static_cast<float>(rr * std::sin(ph) + c.A * std::sin(c.n * t)),
              static_cast<float>(x * std::sin(t)));
        } else {
          const double px = (next() * 2 - 1) * reach;
          const double py = (next() * 2 - 1) * reach;
          const double pz = (next() * 2 - 1) * reach;
          p = math::Vector(static_cast<float>(px), static_cast<float>(py),
                           static_cast<float>(pz));
        }

        HS_CONTEXT("kind / k", kind, k);
        const double bd = wv.bounding_distance(p);
        const double truth =
            twisted_torus_distance(p, c.R, c.r, c.n, c.A, 20000);
        HS_EXPECT_TRUE(std::isfinite(bd));
        HS_EXPECT_LE(bd, truth + 1e-4);
        HS_EXPECT_LE(bd, static_cast<double>(wv.raw_distance(p)) + 1e-4);
      }
    }
}

/**
 * @brief Verifies the Lipschitz-corrected path returns raw/lipschitz on a
 *        near-surface outside point (not on the bounding fast-path).
 */
inline void test_warped_volume_distance_matches_lipschitz_correction() {
  SDF::Torus torus{1.0f, 0.3f};
  SDF::Warp::Twist tw{3, 0.2f, 1.0f};
  SDF::WarpedVolume<SDF::Torus, SDF::Warp::Twist> wv{torus, tw};

  // Just outside the outer rim at θ=0: small positive base distance lands off
  // the bounding fast-path and triggers the Lipschitz divide.
  math::Vector p(1.4f, 0.1f, 0.0f);
  float raw = wv.raw_distance(p);
  HS_EXPECT_TRUE(raw > 0.0f);
  auto ctx = tw.make_ctx(p);
  float lip = tw.lipschitz(p, ctx);
  HS_EXPECT_TRUE(lip > 1.0f);
  HS_EXPECT_NEAR(wv.distance(p), raw / lip, 1e-4f);
}

/**
 * @brief Verifies Twist::correct_normal returns a unit vector, is identity at
 *        twist 0, and reproduces the gradient of the warped field.
 */
inline void test_twist_correct_normal_matches_field_gradient() {
  {
    constexpr float R = 0x1p-12f, A = 0x1p-14f;
    const SDF::WarpedVolume tiny{SDF::Torus{R, A}, SDF::Warp::Twist{1, A, R}};
    HS_EXPECT_VEC(tiny.normal({0, 0, R}), -math::Y_AXIS, 1e-6f);
    const SDF::Torus inner{2 * A, A};
    HS_EXPECT_VEC(inner.normal({A, 0, 0}), -math::X_AXIS, 1e-6f);
    HS_EXPECT_VEC(tiny.warp.correct_normal({R, 0, 0}, math::Y_AXIS, R),
                  math::Vector(0, 1, -A / R).normalized(), 1e-6f);
  }

  math::Vector base_n = math::Vector(0.6f, 0.8f, 0.0f); // already unit

  SDF::Warp::Twist flat{0, 0.3f, 1.0f};
  math::Vector cf =
      flat.correct_normal(math::Vector(1, 0.2f, 0.5f), base_n,
                          flat.make_ctx(math::Vector(1, 0.2f, 0.5f)));
  HS_EXPECT_VEC(cf, base_n, 1e-6f);

  SDF::Warp::Twist tw{4, 0.25f, 1.0f};
  for (float x = -1.0f; x <= 1.0f; x += 0.5f)
    for (float z = -1.0f; z <= 1.0f; z += 0.5f) {
      math::Vector p(x, 0.3f, z);
      math::Vector c = tw.correct_normal(p, base_n, tw.make_ctx(p));
      HS_EXPECT_NEAR(c.length(), 1.0f, 1e-4f);
    }

  const float R = 2.0f, MINOR_RADIUS = 0.5f, A = 0.3f;
  SDF::WarpedVolume<SDF::Torus, SDF::Warp::Twist> wv{
      SDF::Torus{R, MINOR_RADIUS}, SDF::Warp::Twist{2, A, R}};
  for (int i = 0; i < 16; ++i) {
    const float theta = static_cast<float>(i) * 0.53f;
    const float phi = static_cast<float>(i) * 0.91f;
    const float s = R + MINOR_RADIUS * std::cos(phi);
    // A point on the warped surface: torus surface, displaced as apply() does.
    math::Vector p(s * std::cos(theta),
                   MINOR_RADIUS * std::sin(phi) + A * std::sin(2.0f * theta),
                   s * std::sin(theta));
    HS_EXPECT_VEC(wv.normal(p), warped_gradient(wv, p), 5e-3f);
  }
}

} // namespace hs_test::sdf_tests
