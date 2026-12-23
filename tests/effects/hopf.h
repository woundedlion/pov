/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
/** @file
 * @brief HopfFibration white-box cases. */
#pragma once

#include "effects/HopfFibration.h"
#include "tests/effects/fixture.h"

namespace hs_test::effects_tests {

/**
 * @brief White-box access to HopfFibration's projection, fiber state, trail
 *        trim and temporal-trail oracle.
 * @details Sets the private per-frame cache (tumble sines/cosines, fold/flow/
 *          tumble-y phases) and a fiber's base coordinates, then calls the real
 *          S3-lift + stereographic projection. Also renders the production
 *          trail against its frozen column reference.
 */
struct HopfWhiteBox {
  using HF = HopfFibration<DEFAULT_W, DEFAULT_H>;

  /** @brief Renders a full production trail with a retired tail, or its frozen
   * column reference.
   * @details The frozen pose uses equal column and row displacement.
   * @param timed Selects the production temporal draw.
   * @param fraction Frozen frame fraction.
   * @param displacement Diagonal reference displacement in pixels.
   * @param start_column Start of the retained trail.
   * @return Row-major normalized mean RGB channels. */
  static std::vector<float> render_temporal_trail(bool timed, float fraction,
                                                  float displacement,
                                                  float start_column) {
    reset_globals();
    HF fx;
    fx.init();
    for (size_t i = 0; i < HF::ACTUAL_FIBERS; ++i)
      fx.trails[i].clear();
    const auto source = [&](int index) {
      return math::pixel_to_vector<DEFAULT_W, DEFAULT_H>(
          start_column + index * 3.3f, 65.0f + 8.0f * sinf(index * 0.2f));
    };
    for (int i = 0; i < HF::TRAIL_LEN; ++i)
      fx.trails[0].record(source(i));
    fx.retired[0] = source(-1);
    fx.trail_was_full = true;
    fx.history_ready = true;
    const auto end_pose =
        math::make_rotation(math::Y_AXIS, 2 * math::PI_F / 600);
    if (timed) {
      fx.orientation.set(math::Quaternion());
      fx.orientation.push(end_pose);
    } else {
      constexpr float DIAGONAL = 0.70710678f;
      fx.orientation.set(
          displaced_reference_rotation<DEFAULT_W, DEFAULT_H>(
              fraction, displacement * DIAGONAL, displacement * DIAGONAL) *
          math::slerp(math::Quaternion(), end_pose, fraction));
    }
    {
      Canvas canvas(fx);
      fx.render_trails(canvas);
    }
    fx.advance_display();
    return capture_mean_channel<DEFAULT_W, DEFAULT_H>(fx);
  }

  static void check_trail_colors() {
    reset_globals();
    HF fx;
    fx.init();
    for (bool full : {false, true}) {
      fx.trail_was_full = full;
      const int length = full ? HF::TRAIL_LEN : 9;
      const auto check = [&](float index, float time, bool visible) {
        const float end = index / (length - 1);
        const float start = std::min(1.0f, full ? (index + 1.0f) / (length - 1)
                                                : index / (length - 2));
        const float t = std::max(0.0f, start * (1.0f - time) + end * time);
        const auto expected = fx.baked_sunset.get(1.0f - t);
        const auto actual = fx.trail_color(end, time, length);
        HS_EXPECT_EQ(actual.color, expected.color);
        HS_EXPECT_NEAR(actual.alpha,
                       visible ? expected.alpha * t * fx.params.alpha : 0.0f,
                       1e-6f);
      };
      for (float time : {0.25f, 0.75f}) {
        check(length - 1.5f, time, time >= 0.5f);
        check(full ? -0.5f : 3.5f, time, true);
      }
    }
  }
  static size_t fiber_count() { return HF::ACTUAL_FIBERS; }
  static math::Vector project(HF &fx, size_t i) { return fx.hopf_project(i); }
  static void set_fiber(HF &fx, size_t i, float azimuth, float polar) {
    fx.fibers[i] = math::Spherical(azimuth, polar);
  }
  static void set_cache(HF &fx, float cx, float sx, float cy, float sy,
                        float fold_base, float flow_rad, float ty_rad) {
    fx.cx = cx;
    fx.sx = sx;
    fx.cy = cy;
    fx.sy = sy;
    fx.fold_base = fold_base;
    fx.flow_rad = flow_rad;
    fx.ty_rad = ty_rad;
  }
  static const math::Spherical &fiber(const HF &fx, size_t i) {
    return fx.fibers[i];
  }
  static float phase_step() { return HF::PHASE_STEP; }
  static void set_folding(HF &fx, float v) { fx.params.folding = v; }
  static void set_twist(HF &fx, float v) { fx.params.twist = v; }
  static size_t trim_start(size_t len, float alpha) {
    return HF::trail_trim_start(len, alpha);
  }
};

/**
 * @brief Pins HopfFibration::hopf_project against closed forms under identity
 *        and active 4D tumble.
 * @details Identity tumble with zero folding and twist reduces fiber 0
 *          (beta == 0) to a plain S3 lift, whose stereographic image is the
 *          normalized (q0, q1, q2). Under active tumble, with and without
 *          fold and twist, every fiber off the S3 pole matches a
 *          double-precision reference.
 */
inline void test_hopf_projection_math() {
  reset_globals();
  using WB = HopfWhiteBox;

  HopfFibration<DEFAULT_W, DEFAULT_H> fx;
  fx.init();

  // Identity tumble + no folding/twist: fiber 0 has beta == 0, so q3 == 0 and the
  // projection collapses to the normalized (q0, q1, q2).
  WB::set_folding(fx, 0.0f);
  WB::set_twist(fx, 0.0f);
  WB::set_cache(fx, 1.0f, 0.0f, 1.0f, 0.0f, 0.0f, 0.0f, 0.0f);

  const float POLAR = 1.2f, AZIMUTH = 0.7f;
  WB::set_fiber(fx, 0, AZIMUTH, POLAR);
  const math::Vector v = WB::project(fx, 0);

  const float ETA = POLAR * 0.5f;
  const float ce = math::fast_cosf(ETA), se = math::fast_sinf(ETA);
  const math::Vector expected = math::Vector(ce * math::fast_cosf(AZIMUTH),
                                             ce * math::fast_sinf(AZIMUTH), se)
                                    .normalized();
  HS_EXPECT_VEC(v, expected, 1e-4f);
  HS_EXPECT_NEAR(v.magnitude(), 1.0f, 1e-4f);

  // Active tumble, then tumble with fold and twist, against a double-precision
  // fold -> twist -> S3 -> R_xw/R_yz -> stereographic reference.
  const double AX = 0.9, AY = 0.4, FLOW = 0.3;
  const double fold_base = std::sin(AX * 0.5) * 0.5;
  WB::set_cache(fx, static_cast<float>(std::cos(AX)),
                static_cast<float>(std::sin(AX)),
                static_cast<float>(std::cos(AY)),
                static_cast<float>(std::sin(AY)), static_cast<float>(fold_base),
                static_cast<float>(FLOW), static_cast<float>(AY));
  for (const auto [folding, twist] : {std::pair{0.0f, 0.0f}, {0.5f, 2.0f}}) {
    WB::set_folding(fx, folding);
    WB::set_twist(fx, twist);
    int checked = 0;
    for (size_t i = 0; i < WB::fiber_count(); ++i) {
      const math::Vector p = WB::project(fx, i);
      HS_EXPECT_TRUE(finite_vec(p));
      HS_EXPECT_NEAR(p.magnitude(), 1.0f, 1e-3f);

      const math::Spherical &sph = WB::fiber(fx, i);
      const double azimuth0 = sph.theta;
      const double eta =
          sph.phi / 2.0 +
          std::sin(azimuth0 * 2.0 + AY + fold_base) * 0.2 * folding;
      const double azimuth = azimuth0 + eta * twist;
      const double beta = FLOW + static_cast<double>(i) * WB::phase_step();
      const double q0 = std::cos(eta) * std::cos(azimuth + beta);
      const double q1 = std::cos(eta) * std::sin(azimuth + beta);
      const double q2 = std::sin(eta) * std::cos(beta);
      const double q3 = std::sin(eta) * std::sin(beta);
      const double r0 = q0 * std::cos(AX) - q3 * std::sin(AX);
      const double r1 = q1 * std::cos(AY) - q2 * std::sin(AY);
      const double r2 = q1 * std::sin(AY) + q2 * std::cos(AY);
      const double len = std::sqrt(r0 * r0 + r1 * r1 + r2 * r2);
      // Near the S3 pole the direction is ill-conditioned in q.
      if (len < 0.5)
        continue;
      ++checked;
      // Tolerance absorbs the fast_sinf/fast_cosf approximation.
      HS_EXPECT_VEC(p,
                    math::Vector(static_cast<float>(r0 / len),
                                 static_cast<float>(r1 / len),
                                 static_cast<float>(r2 / len)),
                    5e-3f);
    }
    HS_EXPECT_GT(checked, static_cast<int>(WB::fiber_count() / 2));
  }
}

/**
 * @brief Checks HopfFibration's trail trim across supported trail lengths and
 *        visible alphas.
 * @details For alpha >= MIN_VISIBLE_ALPHA, first stays at or below len - 2. The
 *          trim must match its per-sample cutoff and be monotone in alpha.
 */
inline void test_hopf_trail_trim_keeps_a_segment() {
  using WB = HopfWhiteBox;
  using HF = HopfFibration<DEFAULT_W, DEFAULT_H>;
  // Ascending, all at or above MIN_VISIBLE_ALPHA.
  const float ALPHAS[] = {MIN_VISIBLE_ALPHA, 0.005f, 0.01f, 0.05f, 0.4f, 1.0f};
  for (size_t len = 2; len <= static_cast<size_t>(HF::TRAIL_LEN); ++len) {
    size_t previous_first = len;
    for (float alpha : ALPHAS) {
      const size_t first = WB::trim_start(len, alpha);
      HS_EXPECT_LT(first + 1, len);
      HS_EXPECT_LE(first, previous_first);
      // The kept segment meets the cutoff; its predecessor falls below it.
      HS_EXPECT_GE(static_cast<float>(first + 1) / (len - 1) * alpha,
                   MIN_ENCODABLE_ALPHA);
      if (first > 0)
        HS_EXPECT_LT(static_cast<float>(first) / (len - 1) * alpha,
                     MIN_ENCODABLE_ALPHA);
      previous_first = first;
    }
  }
}

/** @brief Hopf orientation, births and retiring-tail shading match frozen columns. */
inline void test_hopf_temporal_trail_oracle() {
  const ScopedTemporalSampling temporal_sampling(true);
  HopfWhiteBox::check_trail_colors();
  for (float start : {-15.0f, 125.0f}) {
    HS_CONTEXT("start", static_cast<long long>(start));
    auto render = [start](bool timed, float fraction, float displacement) {
      return HopfWhiteBox::render_temporal_trail(timed, fraction, displacement,
                                                 start);
    };
    hs_test::seam_compare_render<DEFAULT_W, DEFAULT_H>(render, "Hopf trail");
  }
}

} // namespace hs_test::effects_tests
