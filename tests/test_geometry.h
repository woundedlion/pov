/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
/** @file
 * @brief Unit tests for core/math/geometry.h and Orientation.
 */
#pragma once

#include "core/math/scalar_kernels.h"
#include <array>

#include "core/animation/orientation.h"
#include "core/math/geometry.h"
#include "tests/vec_test_util.h"
#include "tests/test_fixture.h"
#include "tests/test_harness.h"
#include "tests/test_pole_wrap.h"

namespace hs_test {

static_assert(math::latitude_rows(88, 0.0f, math::PI_F).south_pole_row ==
              87.0f);
static_assert(math::latitude_rows(96, 0.0f, math::PI_F).south_pole_row ==
              95.0f);
static_assert(math::latitude_rows(144, 3271513 * 0x1p-22f, math::PI_F)
                  .south_pole_row == 143.0f);
namespace geometry_tests {

// ============================================================================
// Axis constants
// ============================================================================

/**
 * @brief Verifies X/Y/Z_AXIS are the canonical unit axes and UP aliases Y_AXIS.
 */
inline void test_axis_constants() {
  HS_EXPECT_VEC(math::X_AXIS, math::Vector(1, 0, 0), 0.0f);
  HS_EXPECT_VEC(math::Y_AXIS, math::Vector(0, 1, 0), 0.0f);
  HS_EXPECT_VEC(math::Z_AXIS, math::Vector(0, 0, 1), 0.0f);
  HS_EXPECT_VEC(math::UP, math::Y_AXIS, 0.0f);
}

// ============================================================================
// y_to_phi_virtual / phi_to_y_virtual
// ============================================================================

/**
 * @brief Verifies y_to_phi_virtual maps row 0→0, last row (h_virt-1, south pole)→PI, midpoint→PI/2.
 * @details The mapping is phi = y*PI/(h_virt-1).
 */
inline void test_y_to_phi_virtual() {
  HS_EXPECT_NEAR(math::y_to_phi_virtual(0.0f, 145), 0.0f, 1e-6f);
  HS_EXPECT_NEAR(math::y_to_phi_virtual(144.0f, 145), math::PI_F, 1e-5f);
  HS_EXPECT_NEAR(math::y_to_phi_virtual(72.0f, 145), math::PI_F * 0.5f, 1e-5f);
}

/**
 * @brief Verifies phi_to_y_virtual inverts y_to_phi_virtual: 0→0, PI→last
 *        row (h_virt-1, south pole), PI/2→midpoint.
 */
inline void test_phi_to_y_virtual() {
  HS_EXPECT_NEAR(math::phi_to_y_virtual(0.0f, 145), 0.0f, 1e-6f);
  HS_EXPECT_NEAR(math::phi_to_y_virtual(math::PI_F, 145), 144.0f, 1e-5f);
  HS_EXPECT_NEAR(math::phi_to_y_virtual(math::PI_F * 0.5f, 145), 72.0f, 1e-5f);
}

/**
 * @brief Pins the south-pole row-index contract: phi=PI can land a float hair
 *        *above* H_VIRT-1, but the floored row a caller indexes with must stay
 *        in [0, H_VIRT-1].
 * @details The raw float overshoots for some heights (e.g. h_virt=64), so
 *          the bound is asserted on static_cast<int>(y).
 */
inline void test_phi_to_y_south_pole_row_in_bounds() {
  for (int h_virt : {16, 64, 145, 23}) {
    int row = static_cast<int>(math::phi_to_y_virtual(math::PI_F, h_virt));
    HS_EXPECT_GE(row, 0);
    HS_EXPECT_LE(row, h_virt - 1);
  }

  constexpr int H = 32;
  constexpr int H_VIRT = H + hs::H_OFFSET;
  int row_t = static_cast<int>(math::phi_to_y<H>(math::PI_F));
  HS_EXPECT_GE(row_t, 0);
  HS_EXPECT_LE(row_t, H_VIRT - 1);

  math::PixelCoords p = math::vector_to_pixel<H, H>(math::Vector(0, -1, 0));
  int row_v = static_cast<int>(p.y);
  HS_EXPECT_GE(row_v, 0);
  HS_EXPECT_LE(row_v, H_VIRT - 1);
}

/**
 * @brief Verifies phi_to_y_virtual(y_to_phi_virtual(i)) recovers i for every
 *        row across several heights.
 */
inline void test_y_phi_roundtrip() {
  for (int h_virt : {16, 64, 145}) {
    for (int i = 0; i < h_virt; ++i) {
      float phi = math::y_to_phi_virtual(static_cast<float>(i), h_virt);
      float y = math::phi_to_y_virtual(phi, h_virt);
      HS_EXPECT_NEAR(y, static_cast<float>(i), 1e-4f);
    }
  }
}

/**
 * @brief Verifies the templated y_to_phi<H> fills and reads the PhiLUT, agrees
 *        with the offset-aware free function for every row, and that the float
 *        overload returns the row value exactly at an integer y.
 */
inline void test_y_to_phi_templated_LUT() {
  constexpr int H = 32;
  for (int y = 0; y < H; ++y) {
    float lut = math::y_to_phi<H>(y);
    float direct =
        math::y_to_phi_virtual(static_cast<float>(y), H + hs::H_OFFSET);
    HS_EXPECT_NEAR(lut, direct, 1e-5f);
  }

  HS_EXPECT_TRUE(math::PhiLUT<H>::initialized);

  HS_EXPECT_EQ(math::y_to_phi<H>(5.0f), math::y_to_phi<H>(5));
  // Sub-pixel rows resolve continuously; they are not snapped onto a row.
  HS_EXPECT_NEAR(math::y_to_phi<H>(5.5f),
                 0.5f * (math::y_to_phi<H>(5) + math::y_to_phi<H>(6)), 1e-6f);
  HS_EXPECT_GT(math::y_to_phi<H>(5.0f + 1e-5f), math::y_to_phi<H>(5));
}

// ============================================================================
// TrigLUT / pixel_to_vector / vector_to_pixel
// ============================================================================

/**
 * @brief Verifies pixel_to_vector returns unit vectors across the full virtual
 *        grid, and that using it lazily initialises the TrigLUT.
 */
inline void test_pixel_to_vector_unit_length() {
  constexpr int W = 32, H = 32;
  for (int y = 0; y < H + hs::H_OFFSET; ++y) {
    for (int x = 0; x < W; x += 4) {
      math::Vector v = math::pixel_to_vector<W, H>(x, y);
      HS_EXPECT_NEAR(v.length(), 1.0f, 1e-3f);
    }
  }
  HS_EXPECT_TRUE((math::TrigLUT<W, H>::initialized));
}

/**
 * @brief Verifies pixel_to_vector lands on the expected directions at the
 *        equator and north pole, the two anchors of the spherical mapping.
 */
inline void test_pixel_to_vector_known_samples() {
  constexpr int W = 32, H = 32;
  // The sampled row sits half a row south of the equator; the sign of v.y
  // pins the shift direction.
  math::Vector v = math::pixel_to_vector<W, H>(0, (H + hs::H_OFFSET) / 2);
  HS_EXPECT_VEC(v, math::Vector(1, 0, 0), 0.09f);
  HS_EXPECT_LT(v.y, 0.0f);

  // y=0 (north pole): phi=0 ⇒ Vector(0, 1, 0).
  math::Vector north = math::pixel_to_vector<W, H>(0, 0);
  HS_EXPECT_VEC(north, math::Vector(0, 1, 0), 1e-6f);
}

/**
 * @brief Pins pixel_to_vector's float overload, on fractional rows and on
 *        integer rows that snap to the LUT, to the analytic y_to_phi<H>(float).
 * @details At x=0, Vector(Spherical(0, phi)) = (sin phi, cos phi, 0), so the
 *          recovered phi is acos(v.y).
 */
inline void test_pixel_to_vector_float_rows_match_analytic_phi() {
  constexpr int W = 32, H = 32;
  for (float y : {0.5f, 5.0f, 5.25f, 12.75f, 16.0f, 20.5f}) {
    math::Vector v = math::pixel_to_vector<W, H>(0.0f, y);
    float recovered_phi = std::acos(std::clamp(v.y, -1.0f, 1.0f));
    HS_EXPECT_NEAR(recovered_phi, math::y_to_phi<H>(y), 1e-4f);
  }
}

/**
 * @brief Pins pixel_to_vector's float overload to the analytic branch for
 *        coordinates outside the LUT domain.
 * @details A near-integer x == W would index sin_theta[W + W/4], one past the
 *          W + W/4 entry table, if it snapped to the integer path. The analytic
 *          branch is exact there: theta = 2*pi*x/W is periodic, so column W is
 *          column 0.
 */
inline void test_pixel_to_vector_float_out_of_lut_domain() {
  constexpr int W = 32, H = 32;
  constexpr int H_VIRT = H + hs::H_OFFSET;
  for (int y : {0, 7, H_VIRT - 1}) {
    const math::Vector wrapped = math::pixel_to_vector<W, H>(
        static_cast<float>(W), static_cast<float>(y));
    const math::Vector origin = math::pixel_to_vector<W, H>(0, y);
    HS_EXPECT_VEC(wrapped, origin, 1e-4f);
    HS_EXPECT_NEAR(wrapped.length(), 1.0f, 1e-4f);
  }
}

/**
 * @brief Verifies vector_to_pixel inverts pixel_to_vector to within the
 *        angular-primitive error for non-degenerate samples.
 * @details Poles are excluded. The tolerances are the fast_atan2 and
 *          fast_acos errors carried into pixels at W = H = 64.
 */
inline void test_vector_to_pixel_roundtrip_via_pixel_to_vector() {
  constexpr int W = 64, H = 64;
  constexpr float TOL_X = 0.05f, TOL_Y = 0.005f;
  int xs[] = {3, 17, 31, 50};
  int ys[] = {8, 16, 24, 40};
  for (int x : xs) {
    for (int y : ys) {
      math::Vector v = math::pixel_to_vector<W, H>(x, y);
      math::PixelCoords p = math::vector_to_pixel<W, H>(v);
      HS_EXPECT_NEAR(p.x, static_cast<float>(x), TOL_X);
      HS_EXPECT_NEAR(p.y, static_cast<float>(y), TOL_Y);
    }
  }
}

// ============================================================================
// fib_spiral
// ============================================================================

/**
 * @brief Verifies every fib_spiral sample lies on the unit sphere.
 */
inline void test_fib_spiral_unit_length() {
  for (int i = 0; i < 32; ++i) {
    math::Vector v = math::fib_spiral(32, 0.5f, i);
    HS_EXPECT_NEAR(v.length(), 1.0f, 1e-3f);
  }
}

/** @brief Fibonacci samples preserve the epsilon latitude offset and zero phase. */
inline void test_fib_spiral_latitude_and_phase() {
  for (int n : {4, 17, 64, 127}) {
    for (float eps : {0.25f, 0.5f, 0.75f}) {
      for (int i = 0; i < n; ++i) {
        const math::Vector v = math::fib_spiral(n, eps, i);
        const double latitude = 1.0 - 2.0 * (double(i) + eps) / n;
        HS_EXPECT_NEAR(v.y, latitude, 1e-6);
      }
      const math::Vector first = math::fib_spiral(n, eps, 0);
      HS_EXPECT_EQ(first.z, 0.0f);
      HS_EXPECT_GT(first.x, 0.0f);
    }
  }
}

/**
 * @brief Verifies the first and last fib_spiral samples are unit-length and sit
 *        on opposite hemispheres for N>=4.
 * @details i=0 sits near one pole, i=N-1 near the other.
 */
inline void test_fib_spiral_endpoints() {
  math::Vector first = math::fib_spiral(16, 0.5f, 0);
  math::Vector last = math::fib_spiral(16, 0.5f, 15);
  HS_EXPECT_NEAR(first.length(), 1.0f, 1e-3f);
  HS_EXPECT_NEAR(last.length(), 1.0f, 1e-3f);
  HS_EXPECT_TRUE(first.y * last.y < 0.0f);
}

/**
 * @brief Verifies consecutive fib_spiral samples advance in azimuth by a
 *        constant golden-angle step.
 * @details Sample i's azimuth is 2*pi*i*INV_PHI, so consecutive samples differ
 *        by a fixed golden step (mod 2*pi). Mid-range indices are used because
 *        near the poles sin(phi) -> 0 makes the recovered azimuth noisy.
 */
inline void test_fib_spiral_golden_angle() {
  auto wrap_pi = [](float a) {
    while (a > math::PI_F)
      a -= 2.0f * math::PI_F;
    while (a <= -math::PI_F)
      a += 2.0f * math::PI_F;
    return a;
  };
  const float step = wrap_pi(2.0f * math::PI_F * math::INV_PHI);
  for (const int n : {64, 7680, 40000})
    for (int i = n / 4; i < 3 * n / 4; ++i) {
      math::Vector a = math::fib_spiral(n, 0.5f, i);
      math::Vector b = math::fib_spiral(n, 0.5f, i + 1);
      float delta = wrap_pi(atan2f(b.z, b.x) - atan2f(a.z, a.x));
      HS_EXPECT_NEAR(delta, step, 1e-3f);
    }
}

// ============================================================================
// lissajous
// ============================================================================

/**
 * @brief Verifies every lissajous sample lies on the unit sphere across a full
 *        period.
 */
inline void test_lissajous_unit_length() {
  for (float t = 0.0f; t < 6.28f; t += 0.3f) {
    math::Vector v = math::lissajous(3, 2, 0.5f, t);
    HS_EXPECT_NEAR(v.length(), 1.0f, 1e-3f);
  }
}

/**
 * @brief Verifies the lissajous phase a is in RADIANS: it computes
 *        cos(m1*t - a).
 * @details With m1=m2=1, a=1, t=1 the phase arg is 1-1=0, so the point is
 *          (sin1*cos0, cos1, sin1*sin0) = (sin1, cos1, 0).
 */
inline void test_lissajous_phase_is_radians() {
  math::Vector v = math::lissajous(1.0f, 1.0f, 1.0f, 1.0f);
  HS_EXPECT_NEAR(v.x, sinf(1.0f), 1e-5f);
  HS_EXPECT_NEAR(v.y, cosf(1.0f), 1e-5f);
  HS_EXPECT_NEAR(v.z, 0.0f, 1e-5f);
}

// ============================================================================
// random_vector (Marsaglia)
// ============================================================================

/**
 * @brief Verifies random_vector (Marsaglia) always returns a unit-length
 *        direction.
 */
inline void test_random_vector_unit_length() {
  const hs_test::ScopedRng saved;
  for (int i = 0; i < 32; ++i) {
    math::Vector v = math::random_vector();
    HS_EXPECT_NEAR(v.length(), 1.0f, 1e-3f);
  }
}

/**
 * @brief random_vector is a pure function of the shared RNG stream: reseeding
 *        the generator reproduces the exact same sequence bit-for-bit.
 * @details The global generator is saved and restored.
 */
inline void test_random_vector_deterministic() {
  const hs_test::ScopedRng saved;
  constexpr int N = 16;
  math::Vector first[N];
  hs::random().seed(1337);
  for (int i = 0; i < N; ++i)
    first[i] = math::random_vector();
  hs::random().seed(1337);
  for (int i = 0; i < N; ++i) {
    math::Vector v = math::random_vector();
    HS_EXPECT_VEC(v, first[i], 0.0f);
  }
}

/**
 * @brief random_vector is approximately uniform on the sphere — not biased
 *        toward an axis or hemisphere.
 * @details Per-axis means sit near zero, each axis splits evenly across its
 *          sign, and pooled absolute components occupy [0,1] uniformly.
 */
inline void test_random_vector_distribution() {
  const hs_test::ScopedRng saved;
  hs::random().seed(0xC0FFEEu);
  constexpr int N = 4000;
  constexpr int BIN_COUNT = 10;
  constexpr int MIN_BIN_SIZE = 3 * N * 3 / (4 * BIN_COUNT);
  constexpr int MAX_BIN_SIZE = 3 * N * 5 / (4 * BIN_COUNT);
  float sx = 0.0f, sy = 0.0f, sz = 0.0f;
  int posx = 0, posy = 0, posz = 0;
  int abs_bins[BIN_COUNT] = {};
  for (int i = 0; i < N; ++i) {
    math::Vector v = math::random_vector();
    HS_EXPECT_NEAR(v.length(), 1.0f, 1e-3f);
    const auto valid_component = [](float component) {
      return std::isfinite(component) && std::fabs(component) <= 1.001f;
    };
    const bool valid =
        valid_component(v.x) && valid_component(v.y) && valid_component(v.z);
    HS_EXPECT_TRUE(valid);
    if (!valid)
      continue;
    sx += v.x;
    sy += v.y;
    sz += v.z;
    if (v.x > 0.0f)
      ++posx;
    if (v.y > 0.0f)
      ++posy;
    if (v.z > 0.0f)
      ++posz;
    for (float component : {v.x, v.y, v.z}) {
      const int bin = std::min(static_cast<int>(fabsf(component) * BIN_COUNT),
                               BIN_COUNT - 1);
      ++abs_bins[bin];
    }
  }
  HS_EXPECT_NEAR(sx / N, 0.0f, 0.08f);
  HS_EXPECT_NEAR(sy / N, 0.0f, 0.08f);
  HS_EXPECT_NEAR(sz / N, 0.0f, 0.08f);
  HS_EXPECT_TRUE(posx > N * 4 / 10 && posx < N * 6 / 10);
  HS_EXPECT_TRUE(posy > N * 4 / 10 && posy < N * 6 / 10);
  HS_EXPECT_TRUE(posz > N * 4 / 10 && posz < N * 6 / 10);
  for (int count : abs_bins) {
    HS_EXPECT_GE(count, MIN_BIN_SIZE);
    HS_EXPECT_LE(count, MAX_BIN_SIZE);
  }
}

// ============================================================================
// Basis: make_basis / get_antipode
// ============================================================================

/**
 * @brief Verifies make_basis produces an orthonormal frame whose v axis is the
 *        given normal.
 */
inline void test_make_basis_orthonormal() {
  math::Quaternion id(1, 0, 0, 0);
  math::Basis b = math::make_basis(id, math::Vector(0, 1, 0));
  HS_EXPECT_VEC(b.v, math::Vector(0, 1, 0), 1e-4f);
  HS_EXPECT_NEAR(b.u.length(), 1.0f, 1e-4f);
  HS_EXPECT_NEAR(b.w.length(), 1.0f, 1e-4f);
  HS_EXPECT_NEAR(math::dot(b.u, b.v), 0.0f, 1e-4f);
  HS_EXPECT_NEAR(math::dot(b.v, b.w), 0.0f, 1e-4f);
  HS_EXPECT_NEAR(math::dot(b.u, b.w), 0.0f, 1e-4f);
  const math::Quaternion rotation =
      math::make_rotation(math::Z_AXIS, math::PI_F * 0.5f);
  const math::Basis rotated = math::make_basis(rotation, math::Y_AXIS);
  HS_EXPECT_VEC(rotated.v, -math::X_AXIS, 1e-5f);
  HS_EXPECT_VEC(rotated.u, -math::Z_AXIS, 1e-5f);
  HS_EXPECT_VEC(rotated.w, -math::Y_AXIS, 1e-5f);
  HS_EXPECT_VEC(math::cross(rotated.v, rotated.u), rotated.w, 1e-5f);
}

/**
 * @brief Verifies make_basis stays orthonormal and v-aligned for an off-axis
 *        tilted normal.
 */
inline void test_make_basis_alternate_normals() {
  math::Quaternion id(1, 0, 0, 0);
  math::Vector n = math::Vector(0.5f, 0.5f, 0.7071f).normalized();
  math::Basis b = math::make_basis(id, n);
  HS_EXPECT_VEC(b.v, n, 1e-3f);
  HS_EXPECT_NEAR(math::dot(b.u, b.v), 0.0f, 1e-3f);
  HS_EXPECT_NEAR(math::dot(b.u, b.w), 0.0f, 1e-3f);
  HS_EXPECT_NEAR(math::dot(b.v, b.w), 0.0f, 1e-3f);
  HS_EXPECT_NEAR(b.u.length(), 1.0f, 1e-3f);
  HS_EXPECT_NEAR(b.w.length(), 1.0f, 1e-3f);
}

/**
 * @brief Verifies get_antipode leaves the basis and radius untouched when
 *        radius <= 1.
 */
inline void test_get_antipode_short_arc_unchanged() {
  math::Basis b =
      math::make_basis(math::Quaternion(1, 0, 0, 0), math::Vector(0, 1, 0));
  auto [nb, nr] = math::get_antipode(b, 0.5f);
  HS_EXPECT_VEC(nb.u, b.u, 1e-6f);
  HS_EXPECT_VEC(nb.v, b.v, 1e-6f);
  HS_EXPECT_VEC(nb.w, b.w, 1e-6f);
  HS_EXPECT_NEAR(nr, 0.5f, 1e-6f);
}

/**
 * @brief Verifies that for radius > 1, get_antipode flips u and v, keeps w, and
 *        returns 2 - radius.
 */
inline void test_get_antipode_long_arc_flips() {
  math::Basis b =
      math::make_basis(math::Quaternion(1, 0, 0, 0), math::Vector(0, 1, 0));
  auto [nb, nr] = math::get_antipode(b, 1.4f);
  HS_EXPECT_VEC(nb.u, -b.u, 1e-6f);
  HS_EXPECT_VEC(nb.v, -b.v, 1e-6f);
  HS_EXPECT_VEC(nb.w, b.w, 1e-6f);
  HS_EXPECT_NEAR(nr, 2.0f - 1.4f, 1e-6f);
}

// ============================================================================
// Orientation<CAP>
// ============================================================================

/**
 * @brief Verifies a fresh Orientation holds a single identity rotation.
 */
inline void test_orientation_default_is_identity() {
  math::Orientation<8> o;
  HS_EXPECT_EQ(o.length(), 1);
  HS_EXPECT_QUAT(o.get(), math::Quaternion(1, 0, 0, 0), 1e-6f);
}

/**
 * @brief Verifies set() discards accumulated history, leaving only the new
 *        orientation.
 */
inline void test_orientation_set_clears_history() {
  math::Orientation<8> o;
  o.push(math::make_rotation(math::Vector(0, 1, 0), 0.5f));
  o.push(math::make_rotation(math::Vector(0, 1, 0), 1.0f));
  HS_EXPECT_EQ(o.length(), 3);

  math::Quaternion target = math::make_rotation(math::Vector(1, 0, 0), 0.7f);
  o.set(target);
  HS_EXPECT_EQ(o.length(), 1);
  HS_EXPECT_QUAT(o.get(), target, 1e-6f);
}

/**
 * @brief Verifies push() appends to the history; get(i) indexes it and get()
 *        returns the latest.
 */
inline void test_orientation_push_tracks_history() {
  math::Orientation<4> o;
  math::Quaternion q1 = math::make_rotation(math::Vector(0, 1, 0), 0.1f);
  math::Quaternion q2 = math::make_rotation(math::Vector(0, 1, 0), 0.2f);
  o.push(q1);
  o.push(q2);
  HS_EXPECT_EQ(o.length(), 3); // identity + 2 pushes
  HS_EXPECT_QUAT(o.get(1), q1, 1e-6f);
  HS_EXPECT_QUAT(o.get(2), q2, 1e-6f);
  HS_EXPECT_QUAT(o.get(), q2, 1e-6f);
}

/**
 * @brief Verifies unorient inverts orient, recovering the original vector.
 */
inline void test_orientation_orient_round_trips() {
  math::Orientation<4> o;
  math::Quaternion q =
      math::make_rotation(math::Vector(0, 1, 0), math::PI_F * 0.5f);
  o.set(q);
  o.push(math::make_rotation(math::X_AXIS, 0.7f));
  const auto v = math::Z_AXIS;
  HS_EXPECT_VEC(o.orient(v), math::rotate(v, o.get()), 1e-6f);
  HS_EXPECT_VEC(o.unorient(v), math::rotate(v, o.get().conjugate()), 1e-6f);
  math::Vector rotated = o.orient(v);
  math::Vector back = o.unorient(rotated);
  HS_EXPECT_VEC(back, v, 1e-3f);
}

/**
 * @brief Verifies collapse() reduces history to just the most recent
 *        orientation.
 */
inline void test_orientation_collapse_keeps_latest() {
  math::Orientation<8> o;
  math::Quaternion q1 = math::make_rotation(math::Vector(0, 1, 0), 0.1f);
  math::Quaternion q2 = math::make_rotation(math::Vector(0, 1, 0), 0.2f);
  o.push(q1);
  o.push(q2);
  HS_EXPECT_EQ(o.length(), 3);

  o.collapse();
  HS_EXPECT_EQ(o.length(), 1);
  HS_EXPECT_QUAT(o.get(), q2, 1e-6f);
}

/**
 * @brief Verifies upsample(n) slerp-interpolates to n entries while preserving
 *        both endpoints.
 */
inline void test_orientation_upsample_preserves_endpoints() {
  math::Orientation<16> o;
  math::Quaternion start = math::Quaternion(1, 0, 0, 0);
  math::Quaternion end =
      math::make_rotation(math::Vector(0, 1, 0), math::PI_F * 0.5f);
  o.set(start);
  o.push(end);
  HS_EXPECT_EQ(o.length(), 2);

  o.upsample(8);
  HS_EXPECT_EQ(o.length(), 8);
  // slerp may flip sign — same orientation.
  HS_EXPECT_NEAR(std::abs(math::dot(o.get(0), start)), 1.0f, 1e-3f);
  HS_EXPECT_NEAR(std::abs(math::dot(o.get(7), end)), 1.0f, 1e-3f);
  for (int i = 1; i < 7; ++i) {
    const auto expected = math::make_rotation(math::Vector(0, 1, 0),
                                              math::PI_F * 0.5f * i / 7.0f);
    HS_EXPECT_NEAR(std::abs(math::dot(o.get(i), expected)), 1.0f, 1e-5f);
  }
}

/**
 * @brief Verifies upsample is a no-op when the requested length is not greater
 *        than current.
 */
inline void test_orientation_upsample_noop_if_already_long() {
  math::Orientation<16> o;
  o.push(math::make_rotation(math::Vector(0, 1, 0), 0.1f));
  o.push(math::make_rotation(math::Vector(0, 1, 0), 0.2f));
  o.push(math::make_rotation(math::Vector(0, 1, 0), 0.3f));
  const int before = o.length();
  std::array<math::Quaternion, 16> snapshot{};
  for (int i = 0; i < before; ++i)
    snapshot[static_cast<size_t>(i)] = o.get(i);
  o.upsample(before - 1);
  HS_EXPECT_EQ(o.length(), before);
  for (int i = 0; i < before; ++i)
    HS_EXPECT_QUAT(o.get(i), snapshot[static_cast<size_t>(i)], 0.0f);
}

/**
 * @brief Verifies upsample clamps to CAPACITY when count exceeds it (the
 *        soft-degrade path) while keeping endpoints exact and writes in-bounds.
 */
inline void test_orientation_upsample_clamps_past_capacity() {
  math::Orientation<4> o;
  math::Quaternion start = math::Quaternion(1, 0, 0, 0);
  math::Quaternion end =
      math::make_rotation(math::Vector(0, 1, 0), math::PI_F * 0.5f);
  o.set(start);
  o.push(end);

  o.upsample(100);
  HS_EXPECT_EQ(o.length(), 4);
  // slerp may flip sign — same orientation.
  HS_EXPECT_NEAR(std::abs(math::dot(o.get(0), start)), 1.0f, 1e-3f);
  HS_EXPECT_NEAR(std::abs(math::dot(o.get(3), end)), 1.0f, 1e-3f);
}

/**
 * @brief Verifies the by-index accessors: orient(v,i)/unorient(v,i) match
 *        rotate(v, get(i)) and its conjugate, and set_at(i) updates the stored
 *        quaternion.
 */
inline void test_orientation_historical_index_accessors() {
  math::Orientation<8> o;
  math::Quaternion q0 = math::make_rotation(math::Vector(1, 0, 0), 0.3f);
  math::Quaternion q1 = math::make_rotation(math::Vector(0, 1, 0), 0.7f);
  math::Quaternion q2 = math::make_rotation(math::Vector(0, 0, 1), 1.1f);
  o.set(q0);
  o.push(q1);
  o.push(q2);
  HS_EXPECT_EQ(o.length(), 3);

  const math::Vector V(0.2f, 0.4f, 0.9f);
  for (int i = 0; i < 3; ++i) {
    HS_EXPECT_VEC(o.orient(V, i), math::rotate(V, o.get(i)), 1e-5f);
    HS_EXPECT_VEC(o.unorient(V, i), math::rotate(V, o.get(i).conjugate()),
                  1e-5f);
  }

  math::Quaternion q_new = math::make_rotation(math::Vector(0, 1, 0), 0.25f);
  o.set_at(1, q_new);
  HS_EXPECT_QUAT(o.get(1), q_new, 1e-6f);
  HS_EXPECT_VEC(o.orient(V, 1), math::rotate(V, q_new), 1e-5f);
}

/**
 * @brief Verifies set_at_normalized stores the unit form of a scaled
 *        quaternion — the input set_at rejects — and leaves its neighbours
 *        untouched.
 */
inline void test_orientation_set_at_normalized() {
  math::Orientation<8> o;
  math::Quaternion q0 = math::make_rotation(math::Vector(1, 0, 0), 0.3f);
  math::Quaternion q1 = math::make_rotation(math::Vector(0, 1, 0), 0.7f);
  math::Quaternion q2 = math::make_rotation(math::Vector(0, 0, 1), 1.1f);
  o.set(q0);
  o.push(q1);
  o.push(q2);

  math::Quaternion unit =
      math::make_rotation(math::Vector(0.6f, 0.0f, 0.8f), 0.9f);
  o.set_at_normalized(1, unit * 7.5f);
  HS_EXPECT_NEAR(o.get(1).squared_magnitude(), 1.0f, 1e-6f);
  HS_EXPECT_QUAT(o.get(1), unit, 1e-6f);
  HS_EXPECT_QUAT(o.get(0), q0, 1e-6f);
  HS_EXPECT_QUAT(o.get(2), q2, 1e-6f);

  // An already-unit argument survives the renormalize unchanged.
  o.set_at_normalized(2, q1);
  HS_EXPECT_QUAT(o.get(2), q1, 1e-6f);

  const math::Vector V(0.2f, 0.4f, 0.9f);
  HS_EXPECT_VEC(o.orient(V, 1), math::rotate(V, unit), 1e-5f);
  HS_EXPECT_VEC(o.unorient(V, 1), math::rotate(V, unit.conjugate()), 1e-5f);
}

// --- wrap(float, m) / wrap_t ------------------------------------------------

/**
 * @brief Verifies wrap(float, m) folds the sampled values into [0, m)
 *        for positive normal periods.
 * @details Checks in-range identity, negative fold-up, the fold of a rounded-up m
 *          back to 0, above-m fold-down, multiple periods, a non-unit base, and
 *          that results stay in [0, m) across signs.
 */
inline void test_wrap_float() {
  HS_EXPECT_NEAR(math::wrap(0.25f, 1.0f), 0.25f, 1e-6f);
  HS_EXPECT_NEAR(math::wrap(-0.25f, 1.0f), 0.75f, 1e-6f);
  HS_EXPECT_NEAR(math::wrap(1.25f, 1.0f), 0.25f, 1e-6f);
  HS_EXPECT_NEAR(math::wrap(-3.25f, 1.0f), 0.75f, 1e-6f);
  HS_EXPECT_NEAR(math::wrap(7.0f, 5.0f), 2.0f, 1e-6f);
  HS_EXPECT_NEAR(math::wrap(-1.0f, 5.0f), 4.0f, 1e-6f);
  // fmod(x, m) + m rounds up to exactly m for tiny negative x.
  HS_EXPECT_EQ(math::wrap(-1e-9f, 1.0f), 0.0f);
  HS_EXPECT_EQ(math::wrap(-1e-7f, 8.0f), 0.0f);

  for (int i = -30; i <= 30; ++i) {
    float w = math::wrap(i * 0.37f, 2.0f);
    HS_EXPECT_TRUE(w >= 0.0f && w < 2.0f);
  }
}

/**
 * @brief Verifies wrap_t folds any real into the unit interval [0, 1) (the m==1 case).
 */
inline void test_wrap_t() {
  HS_EXPECT_NEAR(math::wrap_t(0.0f), 0.0f, 1e-6f);
  HS_EXPECT_NEAR(math::wrap_t(0.4f), 0.4f, 1e-6f);
  HS_EXPECT_NEAR(math::wrap_t(1.4f), 0.4f, 1e-6f);
  HS_EXPECT_NEAR(math::wrap_t(-0.25f), 0.75f, 1e-6f);
  HS_EXPECT_NEAR(math::wrap_t(-2.1f), 0.9f, 1e-5f);
  // Tiny negative t: t - floorf(t) rounds up to exactly 1.0f, which the guard
  // must fold back to 0 to keep the half-open [0, 1) contract.
  float tiny = math::wrap_t(-1e-8f);
  HS_EXPECT_TRUE(tiny >= 0.0f && tiny < 1.0f);
  HS_EXPECT_NEAR(tiny, 0.0f, 1e-6f);
  for (int i = -50; i <= 50; ++i) {
    float w = math::wrap_t(i * 0.13f);
    HS_EXPECT_TRUE(w >= 0.0f && w < 1.0f);
  }
}

// --- wrap(int, int) ---------------------------------------------------------

/**
 * @brief Verifies wrap(int, int) folds an integer into [0, m) using the integer overload.
 * @details The exact (int, int) match selects the integer overload, so no float math runs.
 */
inline void test_wrap_int() {
  HS_EXPECT_EQ(math::wrap(3, 5), 3);
  HS_EXPECT_EQ(math::wrap(5, 5), 0);
  HS_EXPECT_EQ(math::wrap(7, 5), 2);
  HS_EXPECT_EQ(math::wrap(-1, 5), 4);
  HS_EXPECT_EQ(math::wrap(-6, 5), 4);
  for (int i = -17; i <= 17; ++i) {
    int w = math::wrap(i, 6);
    HS_EXPECT_TRUE(w >= 0 && w < 6);
  }
  // A non-positive modulus returns x rather than dividing: [0, m) is empty and
  // INT_MIN % -1 would overflow.
  HS_EXPECT_EQ(math::wrap(7, 0), 7);
  HS_EXPECT_EQ(math::wrap(7, -3), 7);
  HS_EXPECT_EQ(math::wrap(-7, -3), -7);
  HS_EXPECT_EQ(math::wrap(std::numeric_limits<int>::min(), -1),
               std::numeric_limits<int>::min());
}

// --- wrap(mixed int/float) --------------------------------------------------

/**
 * @brief Verifies a mixed (int, float) wrap call returns the common type (float).
 * @details The template yields std::common_type_t (float), so the fractional part
 *          survives; (float, int) also uses float math.
 */
inline void test_wrap_mixed_type() {
  static_assert(std::is_same_v<decltype(math::wrap(3, 2.5f)), float>,
                "wrap(int, float) returns the common type (float)");
  HS_EXPECT_NEAR(math::wrap(3, 2.5f), 0.5f, 1e-6f); // fmod(3, 2.5) == 0.5
  HS_EXPECT_NEAR(math::wrap(7, 2.5f), 2.0f, 1e-6f);
  HS_EXPECT_NEAR(math::wrap(-1, 2.5f), 1.5f, 1e-6f);
  HS_EXPECT_NEAR(math::wrap(7.5f, 5), 2.5f, 1e-6f);
}

// --- fast_wrap --------------------------------------------------------------

/**
 * @brief Verifies fast_wrap folds x with a single add or subtract.
 * @details fast_wrap is valid only for x in [-W, 2W).
 */
inline void test_fast_wrap() {
  constexpr int W = 8;
  for (int x = 0; x < W; ++x)
    HS_EXPECT_EQ(math::fast_wrap(x, W), x);
  HS_EXPECT_EQ(math::fast_wrap(W, W), 0);
  HS_EXPECT_EQ(math::fast_wrap(W + 3, W), 3);
  HS_EXPECT_EQ(math::fast_wrap(2 * W - 1, W), W - 1);
  HS_EXPECT_EQ(math::fast_wrap(-1, W), W - 1);
  HS_EXPECT_EQ(math::fast_wrap(-W, W), 0);
  constexpr int LARGE = std::numeric_limits<int>::max();
  HS_EXPECT_EQ(math::fast_wrap(0, LARGE), 0);
  HS_EXPECT_EQ(math::fast_wrap(LARGE, LARGE), 0);
  for (int x = -W; x < 2 * W; ++x) {
    int w = math::fast_wrap(x, W);
    HS_EXPECT_TRUE(w >= 0 && w < W);
  }
}

/**
 * @brief Verifies the float fast_wrap overload folds into the half-open [0, W).
 * @details A tiny negative x rounds `x + W` up to exactly W, which must fold
 *          to 0.
 */
inline void test_fast_wrap_float() {
  constexpr int W = 8;
  constexpr float PERIOD = static_cast<float>(W);
  HS_EXPECT_EQ(math::fast_wrap(3.5f, W), 3.5f);
  HS_EXPECT_EQ(math::fast_wrap(PERIOD, W), 0.0f);
  HS_EXPECT_EQ(math::fast_wrap(PERIOD + 2.25f, W), 2.25f);
  HS_EXPECT_EQ(math::fast_wrap(-1.5f, W), PERIOD - 1.5f);
  HS_EXPECT_EQ(math::fast_wrap(-PERIOD, W), 0.0f);
  // -1e-9f + 8.0f is exactly 8.0f in float; the fold must return 0.
  HS_EXPECT_EQ(math::fast_wrap(-1e-9f, W), 0.0f);
  for (int i = -79; i < 160; ++i) {
    float w = math::fast_wrap(i * 0.1f, W);
    HS_EXPECT_TRUE(w >= 0.0f && w < PERIOD);
  }
}

// --- shortest_distance ------------------------------------------------------

/**
 * @brief Verifies shortest_distance returns the smaller arc length on the circular domain.
 * @details The result is symmetric in its arguments, wraps across the seam when shorter,
 *          is exactly m/2 for antipodal points, and is always bounded by [0, m/2].
 */
inline void test_shortest_distance() {
  constexpr float CLOSE = 0x1p-26f;
  HS_EXPECT_EQ(math::shortest_distance(CLOSE, 0.0f, 1.0f), CLOSE);
  HS_EXPECT_EQ(math::shortest_distance(0.0f, CLOSE, 1.0f), CLOSE);
  for (float translation : {-0x1p24f, 0x1p24f}) {
    HS_EXPECT_EQ(math::shortest_distance(translation, 0.5f, 1.0f), 0.5f);
    HS_EXPECT_EQ(math::shortest_distance(-CLOSE, translation, 1.0f), CLOSE);
  }
  constexpr float MAX = std::numeric_limits<float>::max();
  HS_EXPECT_EQ(math::shortest_distance(MAX, -MAX, 1.0f), 0.0f);
  HS_EXPECT_NEAR(math::shortest_distance(0.0f, 1.0f, 10.0f), 1.0f, 1e-5f);
  HS_EXPECT_NEAR(math::shortest_distance(1.0f, 0.0f, 10.0f), 1.0f, 1e-5f);
  HS_EXPECT_NEAR(math::shortest_distance(1.0f, 9.0f, 10.0f), 2.0f, 1e-5f);
  HS_EXPECT_NEAR(math::shortest_distance(0.0f, 5.0f, 10.0f), 5.0f, 1e-5f);
  // Across the seam the wrap arc (2) must beat the direct arc (8).
  HS_EXPECT_TRUE(math::shortest_distance(1.0f, 9.0f, 10.0f) < 9.0f - 1.0f);
  for (int i = 0; i < 20; ++i) {
    float d = math::shortest_distance(i * 0.5f, 3.3f, 10.0f);
    HS_EXPECT_TRUE(d >= 0.0f && d <= 5.0f + 1e-5f);
  }
}

/**
 * @brief Cubic smoothing saturates outside its range and gives the pinned
 * interior ramp.
 */
inline void test_cubic_kernel_and_smooth_ramp() {
  HS_EXPECT_EQ(math::cubic_kernel(-1.0f), 0.0f);
  HS_EXPECT_EQ(math::cubic_kernel(0.0f), 0.0f);
  HS_EXPECT_EQ(math::cubic_kernel(0.25f), 0.15625f);
  HS_EXPECT_EQ(math::cubic_kernel(0.5f), 0.5f);
  HS_EXPECT_EQ(math::cubic_kernel(0.75f), 0.84375f);
  HS_EXPECT_EQ(math::cubic_kernel(1.0f), 1.0f);
  HS_EXPECT_EQ(math::cubic_kernel(2.0f), 1.0f);
  HS_EXPECT_EQ(math::smooth_ramp(2.0f, 6.0f, 3.0f), 0.15625f);
  HS_EXPECT_EQ(math::smooth_ramp(2.0f, 6.0f, -1.0f), 0.0f);
  HS_EXPECT_EQ(math::smooth_ramp(2.0f, 6.0f, 9.0f), 1.0f);
  HS_EXPECT_EQ(math::smooth_ramp(6.0f, 2.0f, 3.0f), 0.84375f);
}

// ============================================================================
// Spherical arcs, gnomonic lift, small circles, and angular sectors
// ============================================================================

/**
 * @brief Verifies gnomonic_lift unit normalization, origin, scale invariance,
 *        and chord-based geodesic_angle accuracy across scales.
 */
inline void test_gnomonic_lift_and_geodesic_angle() {
  const math::Vector center = math::gnomonic_lift(0.0f, 0.0f, 2.5f);
  HS_EXPECT_VEC(center, math::Vector(0.0f, 0.0f, 1.0f), 1e-6f);

  const math::Vector a = math::gnomonic_lift(1.2f, -0.7f, 1.8f);
  const math::Vector scaled = math::gnomonic_lift(2.4f, -1.4f, 3.6f);
  HS_EXPECT_NEAR(a.length(), 1.0f, 1e-6f);
  HS_EXPECT_VEC(a, scaled, 1e-6f);

  HS_EXPECT_NEAR(math::geodesic_angle(math::X_AXIS, math::X_AXIS), 0.0f, 1e-7f);
  HS_EXPECT_NEAR(math::geodesic_angle(math::X_AXIS, math::Y_AXIS),
                 0.5f * math::PI_F, 1e-6f);
  HS_EXPECT_NEAR(math::geodesic_angle(math::X_AXIS, -math::X_AXIS), math::PI_F,
                 1e-6f);

  constexpr float TINY = 1.0e-4f;
  const math::Vector tiny_pt =
      math::Vector(cosf(TINY), sinf(TINY), 0.0f).normalized();
  HS_EXPECT_NEAR(math::geodesic_angle(math::X_AXIS, tiny_pt), TINY, 1e-6f);
}

/**
 * @brief Verifies make_spherical_arc, spherical_arc_sin_dist_sq,
 *        spherical_arc_cap_sin_sq, spherical_arc_param, and coincident fallback.
 */
inline void test_spherical_arc_distance_and_caps() {
  const math::Vector a = math::X_AXIS;
  const math::Vector b = math::Y_AXIS;
  const math::SphericalArc arc = math::make_spherical_arc(a, b);

  const math::Vector mid = (a + b).normalized();
  float h = -1.0f;
  HS_EXPECT_NEAR(math::spherical_arc_sin_dist_sq(mid, arc, h), 0.0f, 1e-6f);
  HS_EXPECT_NEAR(h, 0.5f, 1e-5f);
  HS_EXPECT_NEAR(math::spherical_arc_param(mid, arc.caps), 0.5f, 1e-5f);
  HS_EXPECT_NEAR(math::spherical_arc_cap_sin_sq(mid, arc.caps), 0.0f, 1e-6f);

  constexpr float OFFSET = 0.23f;
  const math::Vector off =
      (mid * cosf(OFFSET) + math::Z_AXIS * sinf(OFFSET)).normalized();
  const float expect_sin_sq = sinf(OFFSET) * sinf(OFFSET);
  HS_EXPECT_NEAR(math::spherical_arc_sin_dist_sq(off, arc, h), expect_sin_sq,
                 1e-6f);
  HS_EXPECT_NEAR(h, 0.5f, 1e-5f);

  const math::Vector past_start =
      math::Vector(cosf(0.3f), -0.4f, 0.25f).normalized();
  const float d2_start = math::spherical_arc_sin_dist_sq(past_start, arc, h);
  HS_EXPECT_EQ(h, 0.0f);
  HS_EXPECT_EQ(math::spherical_arc_param(past_start, arc.caps), 0.0f);
  const float expect_start_sin = sinf(math::geodesic_angle(past_start, a));
  HS_EXPECT_NEAR(d2_start, expect_start_sin * expect_start_sin, 1e-5f);
  const float dn_s = math::dot(past_start, arc.normal);
  HS_EXPECT_NEAR(dn_s * dn_s +
                     math::spherical_arc_cap_sin_sq(past_start, arc.caps),
                 d2_start, 1e-6f);

  const auto reverse = math::make_spherical_arc(b, a);
  for (const math::Vector &q : {math::Vector(-0.8f, -0.6f, 0), -a}) {
    const float nearest = std::max(math::dot(q, a), math::dot(q, b));
    const float expected = 1.0f - nearest * nearest;
    HS_EXPECT_NEAR(math::spherical_arc_sin_dist_sq(q, arc, h), expected, 1e-6f);
    HS_EXPECT_EQ(h, 1.0f);
    HS_EXPECT_EQ(math::spherical_arc_param(q, arc.caps), h);
    HS_EXPECT_NEAR(math::spherical_arc_cap_sin_sq(q, arc.caps), expected,
                   1e-6f);
    HS_EXPECT_NEAR(math::spherical_arc_sin_dist_sq(q, reverse, h), expected,
                   1e-6f);
    HS_EXPECT_EQ(h, 0.0f);
    HS_EXPECT_EQ(math::spherical_arc_param(q, reverse.caps), h);
  }

  // Beyond end cap (b = +Y): query tilted past +Y -> h = 1.
  const math::Vector past_end =
      math::Vector(-0.35f, cosf(0.35f), 0.2f).normalized();
  const float d2_end = math::spherical_arc_sin_dist_sq(past_end, arc, h);
  HS_EXPECT_EQ(h, 1.0f);
  HS_EXPECT_EQ(math::spherical_arc_param(past_end, arc.caps), 1.0f);
  const float expect_end_sin = sinf(math::geodesic_angle(past_end, b));
  HS_EXPECT_NEAR(d2_end, expect_end_sin * expect_end_sin, 1e-5f);
  const float dn_e = math::dot(past_end, arc.normal);
  HS_EXPECT_NEAR(dn_e * dn_e +
                     math::spherical_arc_cap_sin_sq(past_end, arc.caps),
                 d2_end, 1e-6f);

  const auto half = math::make_spherical_arc(a, -a);
  for (const auto &point : {mid, b, (b - a).normalized()}) {
    HS_EXPECT_NEAR(math::spherical_arc_sin_dist_sq(point, half, h), 0.0f,
                   1e-6f);
    HS_EXPECT_EQ(h, 0.5f);
    HS_EXPECT_EQ(math::spherical_arc_param(point, half.caps), 0.5f);
    HS_EXPECT_EQ(math::spherical_arc_cap_sin_sq(point, half.caps), 0.0f);
  }
  HS_EXPECT_EQ(math::spherical_arc_sin_dist_sq(-b, half, h), 1.0f);
  HS_EXPECT_EQ(math::spherical_arc_param(-a, half.caps), 0.0f);

  // Coincident endpoints produce a valid unit normal and finite distance to a.
  const math::SphericalArc deg = math::make_spherical_arc(a, a);
  HS_EXPECT_NEAR(deg.normal.length(), 1.0f, 1e-6f);
  const float d2_deg = math::spherical_arc_sin_dist_sq(past_end, deg, h);
  const float expect_deg_sin = sinf(math::geodesic_angle(past_end, a));
  HS_EXPECT_NEAR(d2_deg, expect_deg_sin * expect_deg_sin, 1e-5f);
}

/**
 * @brief Verifies small_circle_sin_dist and small_circle_sin_dist_planar
 *        match |sin(theta - radius)| inside, on, and outside the circle.
 */
inline void test_small_circle_sin_dist() {
  constexpr float ALPHA = 0.42f;
  const float s_a = sinf(ALPHA);
  const float c_a = cosf(ALPHA);
  constexpr float HEIGHT = 2.0f;
  const float radius = HEIGHT * tanf(ALPHA);

  for (float theta : {0.1f, ALPHA, 0.85f}) {
    const float expected = fabsf(sinf(theta - ALPHA));
    HS_EXPECT_NEAR(
        math::small_circle_sin_dist(sinf(theta), cosf(theta), s_a, c_a),
        expected, 1e-6f);
    HS_EXPECT_NEAR(math::small_circle_sin_dist_planar(sinf(theta), cosf(theta),
                                                      radius, HEIGHT),
                   expected, 1e-6f);
  }
}

/**
 * @brief Verifies angular_sector matches floor(angle * K / (2*pi)) across all
 *        fast-path and fallback sector counts.
 */
inline void test_angular_sector() {
  for (int sectors : {3, 4, 5, 6, 7, 8, 10}) {
    for (float y : {-1e-9f, -1e-20f, -1e-30f})
      HS_EXPECT_EQ(math::angular_sector(1.0f, y, sectors), sectors - 1);
    const float step = math::TWO_PI_F / static_cast<float>(sectors);
    for (int s = 0; s < sectors; ++s) {
      for (float frac : {0.02f, 0.25f, 0.5f, 0.75f, 0.98f}) {
        const float angle = (static_cast<float>(s) + frac) * step;
        HS_EXPECT_EQ(math::angular_sector(cosf(angle), sinf(angle), sectors),
                     s);
      }
    }
  }
}

// ============================================================================
// Runner
// ============================================================================

/**
 * @brief Runs every geometry test case.
 * @return The module's failure count.
 */
inline int run_geometry_tests() {
  hs_test::ModuleFixture fixture("geometry");

  HS_RUN(test_axis_constants);
  HS_RUN(test_cubic_kernel_and_smooth_ramp);

  HS_RUN(test_y_to_phi_virtual);
  HS_RUN(test_phi_to_y_virtual);
  HS_RUN(test_phi_to_y_south_pole_row_in_bounds);
  HS_RUN(test_y_phi_roundtrip);
  HS_RUN(test_y_to_phi_templated_LUT);

  HS_RUN(test_pixel_to_vector_unit_length);
  HS_RUN(test_pixel_to_vector_known_samples);
  HS_RUN(test_pixel_to_vector_float_rows_match_analytic_phi);
  HS_RUN(test_pixel_to_vector_float_out_of_lut_domain);
  HS_RUN(test_vector_to_pixel_roundtrip_via_pixel_to_vector);

  HS_RUN(pole_wrap_tests::run_pole_wrap_cases);

  HS_RUN(test_fib_spiral_unit_length);
  HS_RUN(test_fib_spiral_latitude_and_phase);
  HS_RUN(test_fib_spiral_endpoints);
  HS_RUN(test_fib_spiral_golden_angle);

  HS_RUN(test_lissajous_unit_length);
  HS_RUN(test_lissajous_phase_is_radians);
  HS_RUN(test_random_vector_unit_length);
  HS_RUN(test_random_vector_deterministic);
  HS_RUN(test_random_vector_distribution);

  HS_RUN(test_make_basis_orthonormal);
  HS_RUN(test_make_basis_alternate_normals);
  HS_RUN(test_get_antipode_short_arc_unchanged);
  HS_RUN(test_get_antipode_long_arc_flips);

  HS_RUN(test_orientation_default_is_identity);
  HS_RUN(test_orientation_set_clears_history);
  HS_RUN(test_orientation_push_tracks_history);
  HS_RUN(test_orientation_orient_round_trips);
  HS_RUN(test_orientation_collapse_keeps_latest);
  HS_RUN(test_orientation_upsample_preserves_endpoints);
  HS_RUN(test_orientation_upsample_noop_if_already_long);
  HS_RUN(test_orientation_upsample_clamps_past_capacity);
  HS_RUN(test_orientation_historical_index_accessors);
  HS_RUN(test_orientation_set_at_normalized);

  HS_RUN(test_wrap_float);
  HS_RUN(test_wrap_t);
  HS_RUN(test_wrap_int);
  HS_RUN(test_wrap_mixed_type);
  HS_RUN(test_fast_wrap);
  HS_RUN(test_fast_wrap_float);
  HS_RUN(test_shortest_distance);
  HS_RUN(test_gnomonic_lift_and_geodesic_angle);
  HS_RUN(test_spherical_arc_distance_and_caps);
  HS_RUN(test_small_circle_sin_dist);
  HS_RUN(test_angular_sector);

  return fixture.result();
}

} // namespace geometry_tests
} // namespace hs_test
