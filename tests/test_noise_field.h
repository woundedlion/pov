/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 *
 * Noise field interpolation, derivatives, basis and seed contracts.
 */
#pragma once

#include <array>
#include <cstring>
#include <bit>
#include <limits>
#include <initializer_list>

#include "core/math/noise_field.h"
#include "core/render/pullback/surface.h"
#include "tests/test_fixture.h"
#include "tests/vec_test_util.h"
#include "tests/test_harness.h"

namespace hs_test {
namespace noise_field_tests {

inline FastNoiseLite make_noise(int32_t seed) {
  FastNoiseLite noise(seed);
  noise.SetNoiseType(FastNoiseLite::NoiseType_OpenSimplex2);
  noise.SetFrequency(1.0f);
  return noise;
}

/** @brief Field keys ignore animated coordinates and distinguish sampling layouts. */
inline void test_noise_field_key_identity() {
  math::NoiseFieldSpec a{math::NoiseDomain::SPHERE_3D,
                         math::NoiseBasis::FBM3,
                         41,
                         2.0f,
                         0.01f,
                         0.25f,
                         math::NoiseChannelLayout::DIRECT_V1};
  math::NoiseFieldSpec b = a;
  b.scale = 7.0f;
  b.rate = -0.01f;
  b.phase = 0.75f;
  HS_EXPECT_TRUE(math::noise_field_key(a) == math::noise_field_key(b));
  b.domain = math::NoiseDomain::PROJECTED_2D;
  HS_EXPECT_FALSE(math::noise_field_key(a) == math::noise_field_key(b));
  b = a;
  b.basis = math::NoiseBasis::RIDGED3;
  HS_EXPECT_FALSE(math::noise_field_key(a) == math::noise_field_key(b));
  b = a;
  b.seed = a.seed + 1;
  HS_EXPECT_FALSE(math::noise_field_key(a) == math::noise_field_key(b));
  b = a;
  b.channel_layout = math::NoiseChannelLayout::CURL_V1;
  HS_EXPECT_FALSE(math::noise_field_key(a) == math::noise_field_key(b));
  b = a;
  b.octave_layout = a.octave_layout + 1;
  HS_EXPECT_FALSE(math::noise_field_key(a) == math::noise_field_key(b));
  b = a;
  b.loop_layout = a.loop_layout + 1;
  HS_EXPECT_FALSE(math::noise_field_key(a) == math::noise_field_key(b));
  b = a;
  b.stencil_layout = a.stencil_layout + 1;
  HS_EXPECT_FALSE(math::noise_field_key(a) == math::noise_field_key(b));
}

/** @brief Sphere and projected coordinates repeat bitwise after one phase turn. */
inline void test_noise_field_periodic_coordinates() {
  const math::Vector v = math::Vector(0.25f, -0.5f, 0.8291562f).normalized();
  const math::Vector sphere0 = math::noise_sphere_coordinate(v, 3.0f, 0.0f);
  const math::Vector sphere1 = math::noise_sphere_coordinate(v, 3.0f, 1.0f);
  HS_EXPECT_EQ(std::memcmp(&sphere0, &sphere1, sizeof(math::Vector)), 0);
  const math::Complex P(1.25f, -0.75f);
  const math::Vector projected0 =
      math::noise_projected_coordinate(P, 0.5f, 0.0f);
  const math::Vector projected1 =
      math::noise_projected_coordinate(P, 0.5f, 1.0f);
  HS_EXPECT_EQ(std::memcmp(&projected0, &projected1, sizeof(math::Vector)), 0);
}

/**
 * @brief Verifies both time loops trace a NOISE_LOOP_RADIUS circle: the sphere
 *        loop in the lattice xy plane, the projected loop with x == y.
 */
inline void test_noise_field_loop_offset_geometry() {
  const math::Vector sphere0 = math::noise_sphere_loop_offset(0.0f);
  const math::Vector sphere_quarter = math::noise_sphere_loop_offset(0.25f);
  HS_EXPECT_NEAR((sphere_quarter - sphere0).length(),
                 math::NOISE_LOOP_RADIUS * 1.41421356f, 1e-3f);
  const math::Vector projected0 = math::noise_projected_loop_offset(0.0f);
  const math::Vector projected_quarter =
      math::noise_projected_loop_offset(0.25f);
  HS_EXPECT_NEAR((projected_quarter - projected0).length(),
                 math::NOISE_LOOP_RADIUS * 1.41421356f, 1e-3f);
  for (float phase : {0.0f, 0.125f, 0.25f, 0.4f, 0.9375f, -0.3f}) {
    const math::Vector sphere = math::noise_sphere_loop_offset(phase);
    HS_EXPECT_NEAR(sphere.length(), math::NOISE_LOOP_RADIUS, 1e-4f);
    HS_EXPECT_EQ(sphere.z, 0.0f);
    const math::Vector projected = math::noise_projected_loop_offset(phase);
    HS_EXPECT_NEAR(projected.length(), math::NOISE_LOOP_RADIUS, 1e-4f);
    HS_EXPECT_EQ(projected.x, projected.y);
  }
}

/**
 * @brief Verifies the hoisted-offset overloads reproduce the phase-taking ones
 *        bit for bit.
 */
inline void test_noise_field_hoisted_loop_offsets() {
  const math::Vector v = math::Vector(-0.6f, 0.3f, 0.7416198f).normalized();
  const math::Complex P(-2.5f, 0.875f);
  for (float phase : {0.0f, 0.125f, 0.4f, 0.9375f, 1.75f, -0.3f}) {
    const math::Vector sphere = math::noise_sphere_coordinate(v, 3.0f, phase);
    const math::Vector sphere_hoisted = math::noise_sphere_coordinate(
        v, 3.0f, math::noise_sphere_loop_offset(phase));
    HS_EXPECT_EQ(std::memcmp(&sphere, &sphere_hoisted, sizeof(math::Vector)),
                 0);
    const math::Vector projected =
        math::noise_projected_coordinate(P, 0.5f, phase);
    const math::Vector projected_hoisted = math::noise_projected_coordinate(
        P, 0.5f, math::noise_projected_loop_offset(phase));
    HS_EXPECT_EQ(
        std::memcmp(&projected, &projected_hoisted, sizeof(math::Vector)), 0);
  }
}

/** @brief Simplex, FBM and ridged octave samples match independent goldens. */
inline void test_noise_field_octave_formulas() {
  const FastNoiseLite noise = make_noise(-317);
  constexpr std::array<math::Vector, 4> POINTS = {
      math::Vector(0.0f, 0.0f, 0.0f), math::Vector(3.25f, -7.5f, 11.0f),
      math::Vector(-31.75f, 0.125f, 2.5f), math::Vector(64.0f, 32.0f, -16.0f)};
  constexpr std::array<std::array<float, 4>, 3> EXPECTED = {{
      {0.0f, 0.111684620f, 0.477153748f, -0.110211231f},
      {0.0f, -0.00533447927f, 0.00685898308f, -0.173915580f},
      {1.0f, 0.734051824f, -0.0769191384f, 0.208394766f},
  }};
  size_t basis_index = 0;
  for (math::NoiseBasis basis :
       {math::NoiseBasis::SIMPLEX, math::NoiseBasis::FBM3,
        math::NoiseBasis::RIDGED3}) {
    for (size_t point = 0; point < POINTS.size(); ++point)
      HS_EXPECT_NEAR(math::sample_noise_octaves(noise, basis, POINTS[point]),
                     EXPECTED[basis_index][point], 2e-6f);
    ++basis_index;
  }
}

/** @brief Vector noise channels match independent offset-sample goldens. */
inline void test_noise_field_ridged_channel_pairs() {
  const FastNoiseLite noise = make_noise(991);
  const math::Vector Q(-3.0f, 8.5f, 29.0f);
  constexpr std::array<math::Vector, 3> OFFSETS = {math::Vector(0, 0, 0),
                                                   math::Vector(17, -29, 43),
                                                   math::Vector(-47, 11, -23)};
  constexpr float TOLERANCE = 2e-6f;
  for (auto basis : {math::NoiseBasis::SIMPLEX, math::NoiseBasis::FBM3}) {
    bool separated = false;
    for (const auto &point :
         {Q, math::Vector(.25f, -.5f, 1.25f), math::Vector(-2, 3, 5)}) {
      std::array<float, 3> expected;
      for (size_t channel = 0; channel < 3; ++channel) {
        expected[channel] =
            math::sample_noise_octaves(noise, basis, point + OFFSETS[channel]);
        HS_EXPECT_NEAR(
            math::sample_noise_vector_channel(noise, basis, point, channel),
            expected[channel], TOLERANCE);
      }
      separated |= fabsf(expected[1] - expected[2]) > 2 * TOLERANCE;
    }
    HS_EXPECT_TRUE(separated);
  }
  constexpr std::array<float, 3> RIDGED = {0.216791987f, -0.152162731f,
                                           -0.0796125233f};
  constexpr std::array<float, 3> SIMPLEX = {0.00326943118f, 0.439077944f,
                                            0.439079434f};
#if defined(HS_TEST_FAST_MATH)
  // Fast-math reorders the lattice arithmetic; third-octave ridged
  // coordinates reach ~505, where one float ulp is 3e-5. The channels stay
  // more than 0.07 apart.
  constexpr float RIDGED_TOLERANCE = 1e-4f;
#else
  constexpr float RIDGED_TOLERANCE = 2e-6f;
#endif
  for (size_t channel = 0; channel < 3; ++channel) {
    HS_EXPECT_NEAR(math::sample_noise_vector_channel(
                       noise, math::NoiseBasis::RIDGED3, Q, channel),
                   RIDGED[channel], RIDGED_TOLERANCE);
    HS_EXPECT_NEAR(math::sample_noise_vector_channel(
                       noise, math::NoiseBasis::SIMPLEX, Q, channel),
                   SIMPLEX[channel], 2e-6f);
  }
}

/** @brief Direct tangents stay bounded and rotate periodically in the tangent plane. */
inline void test_noise_field_direct_tangent() {
  const FastNoiseLite noise = make_noise(1337);
  constexpr std::array<math::Vector, 6> DIRECTIONS = {
      math::Vector(1.0f, 0.0f, 0.0f), math::Vector(-1.0f, 0.0f, 0.0f),
      math::Vector(0.0f, 1.0f, 0.0f), math::Vector(0.0f, -1.0f, 0.0f),
      math::Vector(0.0f, 0.0f, 1.0f), math::Vector(0.0f, 0.0f, -1.0f)};
  for (const math::Vector &v : DIRECTIONS) {
    const math::Vector q = math::noise_sphere_coordinate(v, 1.0f, 0.375f);
    const math::Vector simplex = math::sample_direct_tangent(
        noise, math::NoiseBasis::SIMPLEX, q, v, 1.0f, 0.0f);
    auto warped = q;
    noise.GetVectorNoiseSingle(warped.x, warped.y, warped.z);
    const auto displacement = warped - q;
    HS_EXPECT_VEC(math::sample_simplex_vector(noise, q), displacement, 1e-6f);
    auto tangent = displacement - math::dot(displacement, v) * v;
    math::clamp_tangent_to_unit(tangent);
    HS_EXPECT_VEC(simplex, tangent, 1e-6f);
    const math::Vector specialized =
        math::sample_direct_simplex_tangent(noise, q, v);
    const math::Vector quarter_turn = math::sample_direct_tangent(
        noise, math::NoiseBasis::SIMPLEX, q, v, 0.0f, 1.0f);
    const math::Vector expected_turn = math::cross(v, simplex);
    HS_EXPECT_NEAR(quarter_turn.x, expected_turn.x, 1e-6f);
    HS_EXPECT_NEAR(quarter_turn.y, expected_turn.y, 1e-6f);
    HS_EXPECT_NEAR(quarter_turn.z, expected_turn.z, 1e-6f);
    const math::Vector quarter_turns = math::sample_direct_tangent(
        noise, math::NoiseBasis::SIMPLEX, q, v, 0.25f);
    HS_EXPECT_NEAR(quarter_turns.x, quarter_turn.x, 1e-5f);
    HS_EXPECT_NEAR(quarter_turns.y, quarter_turn.y, 1e-5f);
    HS_EXPECT_NEAR(quarter_turns.z, quarter_turn.z, 1e-5f);
    HS_EXPECT_EQ(std::memcmp(&simplex, &specialized, sizeof(math::Vector)), 0);
    for (math::NoiseBasis basis :
         {math::NoiseBasis::FBM3, math::NoiseBasis::RIDGED3}) {
      const math::Vector u0 =
          math::sample_direct_tangent(noise, basis, q, v, 0.0f);
      const math::Vector u1 =
          math::sample_direct_tangent(noise, basis, q, v, 1.0f);
      HS_EXPECT_NEAR(math::dot(u0, v), 0.0f, 1e-6f);
      HS_EXPECT_LE(u0.length(), 1.000001f);
      HS_EXPECT_GT(u0.length(), 0.001f);
      HS_EXPECT_NEAR(u0.x, u1.x, 1e-6f);
      HS_EXPECT_NEAR(u0.y, u1.y, 1e-6f);
      HS_EXPECT_NEAR(u0.z, u1.z, 1e-6f);
      const math::Vector u_quarter =
          math::sample_direct_tangent(noise, basis, q, v, 0.25f);
      const math::Vector u0_turned = math::cross(v, u0);
      HS_EXPECT_NEAR(u_quarter.x, u0_turned.x, 1e-5f);
      HS_EXPECT_NEAR(u_quarter.y, u0_turned.y, 1e-5f);
      HS_EXPECT_NEAR(u_quarter.z, u0_turned.z, 1e-5f);
    }
  }
}

/** @brief Tetrahedral differences recover a linear field gradient. */
inline void test_noise_field_tetrahedral_gradient() {
  auto linear = [](const math::Vector &p) {
    return 0.25f * p.x - 0.5f * p.y + p.z;
  };
  constexpr std::array<math::Vector, 3> POINTS = {
      math::Vector(0.0f, 0.0f, 0.0f), math::Vector(1.0f, -2.0f, 3.0f),
      math::Vector(-4.0f, 0.5f, -1.25f)};
  for (const math::Vector &q : POINTS) {
    const math::Vector EXPECTED(0.25f, -0.5f, 1.0f);
    const math::Vector actual = math::tetrahedral_gradient(q, linear);
    HS_EXPECT_NEAR(actual.x, EXPECTED.x, 2e-4f);
    HS_EXPECT_NEAR(actual.y, EXPECTED.y, 2e-4f);
    HS_EXPECT_NEAR(actual.z, EXPECTED.z, 2e-4f);
  }
}

template <typename Float> inline void check_noise_rounding() {
  const auto check = [](Float value) {
    if (!std::isfinite(value) || std::fabs(value) > Float(1000000000))
      return;
    const int expected = value >= 0 ? int(value + 0.5f) : int(value - 0.5f);
    HS_EXPECT_EQ(FastNoiseLite::FastRoundForTest(value), expected);
  };
  for (Float value :
       {Float(-0.0), Float(0.0), Float(-0.5), Float(0.5), Float(-1.5),
        Float(1.5), Float(-8388609), Float(8388609), Float(-16777215),
        Float(16777215), -std::numeric_limits<Float>::denorm_min(),
        std::numeric_limits<Float>::denorm_min()}) {
    check(value);
    check(std::nextafter(value, -std::numeric_limits<Float>::infinity()));
    check(std::nextafter(value, std::numeric_limits<Float>::infinity()));
  }
  using Bits = std::conditional_t<sizeof(Float) == 4, uint32_t, uint64_t>;
  uint64_t state = 0x723f1185bc83d229ull;
  for (int i = 0; i < 100000; ++i) {
    xorshift64(state);
    check(std::bit_cast<Float>(static_cast<Bits>(state)));
  }
}

/** @brief Noise rounding retains add-half truncation at ties and neighboring floats. */
inline void test_noise_rounding_contract() {
  check_noise_rounding<float>();
  check_noise_rounding<double>();
}

/** @brief Gradient residual signs retain rounded subtract-one truncation. */
inline void test_noise_gradient_residual_sign() {
  const auto check = [](float value) {
    if (!std::isfinite(value) || std::fabs(value) > 1.0f)
      return;
    HS_EXPECT_EQ(FastNoiseLite::GradientResidualSignForTest(value),
                 int(-1.0f - value) | 1);
  };
  const float BOUNDARY = -0x1p-25f;
  for (float value :
       {-1.0f, 1.0f, -0.0f, 0.0f, BOUNDARY, std::nextafter(BOUNDARY, -1.0f),
        std::nextafter(BOUNDARY, 0.0f)})
    check(value);
  uint32_t bits = 41;
  for (int i = 0; i < 100000; ++i) {
    xorshift32(bits);
    check(std::bit_cast<float>(bits));
  }
}

/** @brief Gradient APIs agree exactly in strict mode and within fast-math roundoff. */
inline void test_noise_field_gradient_value_return() {
  // Gradient roundoff scales with frequency; transform roundoff with coordinates.
  constexpr float GRADIENT_ROUNDOFF =
      64.0f * std::numeric_limits<float>::epsilon();
  constexpr float TRANSFORM_ROUNDOFF =
      128.0f * std::numeric_limits<float>::epsilon();
  const auto expect_gradient = [](const auto &actual, const auto &expected,
                                  [[maybe_unused]] float tolerance) {
#if defined(HS_TEST_FAST_MATH)
    HS_EXPECT_NEAR(actual.x, expected.x, tolerance);
    HS_EXPECT_NEAR(actual.y, expected.y, tolerance);
    HS_EXPECT_NEAR(actual.z, expected.z, tolerance);
#else
    HS_EXPECT_EQ(actual.x, expected.x);
    HS_EXPECT_EQ(actual.y, expected.y);
    HS_EXPECT_EQ(actual.z, expected.z);
#endif
  };
  uint32_t state = 0x4a31c587;
  const auto coordinate = [&]() {
    xorshift32(state);
    return float(state & 0xffffff) * (64.0f / 0xffffff) - 32.0f;
  };
  for (int seed : {-991, 1, 1337})
    for (float frequency : {0.0f, 0.0125f, 0.73f, 1.0f, 6.4f})
      for (FastNoiseLite::RotationType3D rotation :
           {FastNoiseLite::RotationType3D_None,
            FastNoiseLite::RotationType3D_ImproveXYPlanes,
            FastNoiseLite::RotationType3D_ImproveXZPlanes}) {
        FastNoiseLite noise = make_noise(seed);
        noise.SetFrequency(frequency);
        noise.SetRotationType3D(rotation);
        const bool eligible =
            frequency == 1.0f && rotation == FastNoiseLite::RotationType3D_None;
        HS_EXPECT_EQ(noise.has_default_gradient_transform(), eligible);
        for (int sample = 0; sample < 256; ++sample) {
          const float x = coordinate();
          const float y = coordinate();
          const float z = coordinate();
          const math::Vector point(x, y, z);
          math::Vector reference;
          noise.GetNoiseGradientSingle(point.x, point.y, point.z, reference.x,
                                       reference.y, reference.z);
          const auto value =
              noise.get_noise_gradient_single(point.x, point.y, point.z);
          expect_gradient(value, reference, GRADIENT_ROUNDOFF * frequency);
          if (eligible) {
            const auto default_value = noise.get_noise_gradient_unit_default(
                point.x, point.y, point.z);
            const float coordinate_scale = std::max(
                {1.0f, fabsf(point.x), fabsf(point.y), fabsf(point.z)});
            expect_gradient(default_value, reference,
                            TRANSFORM_ROUNDOFF * coordinate_scale);
            const auto inline_value =
                noise.get_noise_gradient_unit_default<true>(point.x, point.y,
                                                            point.z);
#if defined(HS_TEST_FAST_MATH)
            expect_gradient(inline_value, default_value, GRADIENT_ROUNDOFF);
#else
            HS_EXPECT_EQ(std::memcmp(&inline_value, &default_value,
                                     sizeof(default_value)),
                         0);
#endif
          }
        }
      }
}

/** @brief Analytic gradients match finite differences across coordinate rotations. */
inline void test_noise_field_analytic_gradient() {
  constexpr float STEP = 1.0f / 2048.0f;
  constexpr std::array<math::Vector, 5> POINTS = {
      math::Vector(0.0f, 0.0f, 0.0f), math::Vector(0.25f, -0.75f, 1.5f),
      math::Vector(-3.125f, 8.0f, 0.0625f), math::Vector(31.0f, -17.0f, 9.0f),
      math::Vector(-0.499f, 0.501f, -0.001f)};
  for (FastNoiseLite::RotationType3D rotation :
       {FastNoiseLite::RotationType3D_None,
        FastNoiseLite::RotationType3D_ImproveXYPlanes,
        FastNoiseLite::RotationType3D_ImproveXZPlanes}) {
    FastNoiseLite noise = make_noise(-991);
    noise.SetFrequency(0.73f);
    noise.SetRotationType3D(rotation);
    for (const math::Vector &point : POINTS) {
      math::Vector gradient;
      noise.GetNoiseGradientSingle(point.x, point.y, point.z, gradient.x,
                                   gradient.y, gradient.z);
      const auto derivative = [&](const math::Vector &axis) {
        const math::Vector low = point - STEP * axis;
        const math::Vector high = point + STEP * axis;
        return (noise.GetNoiseSingle(high.x, high.y, high.z) -
                noise.GetNoiseSingle(low.x, low.y, low.z)) /
               (2.0f * STEP);
      };
      HS_EXPECT_NEAR(gradient.x, derivative(math::X_AXIS), 8e-3f);
      HS_EXPECT_NEAR(gradient.y, derivative(math::Y_AXIS), 8e-3f);
      HS_EXPECT_NEAR(gradient.z, derivative(math::Z_AXIS), 8e-3f);
    }
  }
}

/** @brief Vector-noise rotation is independent of setter order and matches goldens. */
inline void test_vector_noise_rotation_setter_order() {
  struct Case {
    FastNoiseLite::RotationType3D rotation;
    math::Vector simplex;
    math::Vector untransformed;
  };
  const Case cases[] = {
      {FastNoiseLite::RotationType3D_None,
       {1.30739737f, -2.88196921f, 0.453307718f},
       {1.20877635f, -2.75325942f, 0.496854395f}},
      {FastNoiseLite::RotationType3D_ImproveXYPlanes,
       {1.25860775f, -2.76022482f, 0.495675534f},
       {1.25860775f, -2.76022482f, 0.495675534f}},
      {FastNoiseLite::RotationType3D_ImproveXZPlanes,
       {1.48228431f, -2.84245944f, 0.170210212f},
       {1.48228431f, -2.84245944f, 0.170210212f}},
  };
  for (const Case &test : cases) {
    HS_CONTEXT("rotation", static_cast<int>(test.rotation));
    // FASTNOISELITE_ONLY_OPENSIMPLEX2 leaves warp type selecting the 3D transform.
    for (const auto warp : {FastNoiseLite::DomainWarpType_OpenSimplex2,
                            FastNoiseLite::DomainWarpType_BasicGrid}) {
      HS_CONTEXT("warp", static_cast<int>(warp));
      FastNoiseLite first = make_noise(31), second = make_noise(31);
      first.SetDomainWarpType(warp);
      first.SetRotationType3D(test.rotation);
      second.SetRotationType3D(test.rotation);
      second.SetDomainWarpType(warp);
      math::Vector a(1.25f, -2.75f, 0.5f), b = a;
      first.GetVectorNoiseSingle(a.x, a.y, a.z);
      second.GetVectorNoiseSingle(b.x, b.y, b.z);
      HS_EXPECT_EQ(a.x, b.x);
      HS_EXPECT_EQ(a.y, b.y);
      HS_EXPECT_EQ(a.z, b.z);
      const math::Vector &expected =
          warp == FastNoiseLite::DomainWarpType_OpenSimplex2
              ? test.simplex
              : test.untransformed;
      HS_EXPECT_NEAR(a.x, expected.x, 2e-6f);
      HS_EXPECT_NEAR(a.y, expected.y, 2e-6f);
      HS_EXPECT_NEAR(a.z, expected.z, 2e-6f);
    }
  }
}

/**
 * @brief Visits an evenly spaced latitude and longitude grid for curl tests.
 * @tparam Sample Callback type.
 * @param longitudes Samples per latitude row.
 * @param sample Callback with sphere direction and noise coordinate.
 */
template <typename Sample>
inline void for_each_curl_sample(int longitudes, Sample sample) {
  for (int latitude = -8; latitude <= 8; ++latitude) {
    const float y = latitude / 8.0f;
    const float radius = sqrtf(1.0f - y * y);
    for (int longitude = 0; longitude < longitudes; ++longitude) {
      const float angle = math::TWO_PI_F * longitude / longitudes;
      const math::Vector v(radius * cosf(angle), y, radius * sinf(angle));
      sample(v, math::noise_sphere_coordinate(v, 2.0f, 0.125f));
    }
  }
}

/** @brief Analytic simplex curl stays within the finite-difference reference error bounds. */
inline void test_noise_field_simplex_curl_approximation() {
  const FastNoiseLite noise = make_noise(7127);
  float max_error = 0.0f;
  float total_error = 0.0f;
  int samples = 0;
  for_each_curl_sample(48, [&](const math::Vector &v, const math::Vector &q) {
    const math::Vector analytic = math::sample_simplex_curl_tangent(
        noise, q, v, math::TangentLimit::CLAMP);
    const math::Vector reference_gradient =
        math::tetrahedral_gradient(q, [&](const math::Vector &point) {
          return math::sample_noise_octaves(noise, math::NoiseBasis::SIMPLEX,
                                            point);
        });
    math::Vector reference = math::cross(v, reference_gradient);
    const float length = reference.length();
    if (length > 1.0f)
      reference /= length;
    const float error = (analytic - reference).length();
    max_error = hs_test::fold_worst(max_error, error);
    total_error += error;
    ++samples;
  });
  std::printf("  simplex curl error: max=%.9g mean=%.9g samples=%d\n",
              max_error, total_error / samples, samples);
  HS_EXPECT_LT(max_error, 0.18f);
  HS_EXPECT_LT(total_error / samples, 0.03f);
}

/** @brief Clamped curl tangents are finite, orthogonal, at most unit length and
 *  mostly saturated. */
inline void test_noise_field_curl_tangent() {
  const FastNoiseLite noise = make_noise(7127);
  for (math::NoiseBasis basis :
       {math::NoiseBasis::FBM3, math::NoiseBasis::RIDGED3}) {
    HS_CONTEXT("curl basis", static_cast<int>(basis));
    float magnitude_sum = 0.0f;
    int samples = 0;
    for_each_curl_sample(24, [&](const math::Vector &v, const math::Vector &q) {
      const math::Vector u = math::sample_curl_tangent(
          noise, basis, q, v, math::TangentLimit::CLAMP);
      magnitude_sum += u.length();
      ++samples;
      HS_EXPECT_TRUE(finite_vec(u));
      HS_EXPECT_NEAR(math::dot(u, v), 0.0f, 2e-5f);
      HS_EXPECT_LE(u.length(), 1.00001f);
    });
    HS_EXPECT_GT(magnitude_sum / samples, 0.5f);
  }
}

/** @brief The smooth limit scales the raw curl tangent by 1/sqrt(1 + |u|^2). */
inline void test_noise_field_smooth_curl_tangent() {
  const FastNoiseLite noise = make_noise(7127);
  int saturated = 0;
  for_each_curl_sample(24, [&](const math::Vector &v, const math::Vector &q) {
    math::Vector gradient;
    noise.GetNoiseGradientSingle(q.x, q.y, q.z, gradient.x, gradient.y,
                                 gradient.z);
    const math::Vector raw = math::cross(v, gradient);
    const math::Vector expected = raw / sqrtf(1.0f + math::dot(raw, raw));
    const math::Vector u = math::sample_curl_tangent(
        noise, math::NoiseBasis::SIMPLEX, q, v, math::TangentLimit::SMOOTH);
    HS_EXPECT_NEAR((u - expected).length(), 0.0f, 2e-3f);
    HS_EXPECT_LT(u.length(), 1.0f);
    saturated += raw.length() > 1.0f;
  });
  HS_EXPECT_GT(saturated, 0);
}

/** @brief Sphere displacement and tangent transport preserve geometric length constraints. */
inline void test_sphere_exp_map_and_transport() {
  const math::Vector V(0.0f, 1.0f, 0.0f);
  HS_EXPECT_EQ(math::sphere_exp_map(V, math::Vector()), V);
  for (const float arc : {0.3f, 1.0f, 2.5f, math::PI_F, 4.0f}) {
    const math::Vector step = arc * math::Vector(1.0f, 0.0f, 0.0f);
    const math::Vector reached = math::sphere_exp_map(V, step);
    HS_EXPECT_NEAR(reached.x, sinf(arc), 3e-7f);
    HS_EXPECT_NEAR(reached.y, cosf(arc), 3e-7f);
  }
  const math::Vector TANGENT(0.25f, 0.0f, -0.1f);
  const math::Vector moved = math::sphere_exp_map(V, TANGENT);
  HS_EXPECT_NEAR(moved.length(), 1.0f, 1e-6f);
  HS_EXPECT_NEAR(math::fast_acos(math::dot(V, moved)), TANGENT.length(),
                 math::FAST_ACOS_PEAK_ERROR);
  const math::Vector transported = math::parallel_transport(V, moved, TANGENT);
  HS_EXPECT_NEAR(math::dot(transported, moved), 0.0f, 1e-6f);
  HS_EXPECT_NEAR(transported.length(), TANGENT.length(), 1e-6f);
}

/** @brief The half-radian exponential-map approximation matches the exact map. */
inline void test_half_radian_exp_map_approximation() {
  float max_error = 0.0f;
  for (int latitude_step = -16; latitude_step <= 16; ++latitude_step) {
    const float latitude = latitude_step * (0.5f * math::PI_F / 16.0f);
    const float radius = cosf(latitude);
    for (int longitude_step = 0; longitude_step < 64; ++longitude_step) {
      const float longitude = longitude_step * (math::TWO_PI_F / 64.0f);
      const math::Vector v(radius * cosf(longitude), sinf(latitude),
                           radius * sinf(longitude));
      math::Vector tangent = math::cross(v, math::Z_AXIS);
      if (math::dot(tangent, tangent) < 1e-6f)
        tangent = math::cross(v, math::X_AXIS);
      tangent = tangent.normalized();
      for (int distance_step = 0; distance_step <= 64; ++distance_step) {
        const math::Vector displacement =
            (0.5f * distance_step / 64.0f) * tangent;
        const float distance = displacement.length();
        const math::Vector exact =
            distance == 0.0f ? v
                             : cosf(distance) * v +
                                   (sinf(distance) / distance) * displacement;
        const math::Vector approximate =
            math::sphere_exp_map_half_radian(v, displacement);
        max_error =
            hs_test::fold_worst(max_error, fabsf(exact.x - approximate.x));
        max_error =
            hs_test::fold_worst(max_error, fabsf(exact.y - approximate.y));
        max_error =
            hs_test::fold_worst(max_error, fabsf(exact.z - approximate.z));
      }
    }
  }
  HS_EXPECT_LT(max_error, 2e-7f);
}

struct CurlPolicyFrame {
  FastNoiseLite noise = make_noise(41);
  float scale = 1.0f;
  float strength = 0.0f;
  float phase = 0.0f;
  bool path_required = false;
};

struct CurlPolicyProvider {
  using FrameState = CurlPolicyFrame;
  struct Binding {
    using FrameState = CurlPolicyFrame;
  };
  static const FastNoiseLite &noise(const FrameState &frame) {
    return frame.noise;
  }
  static float scale(const FrameState &frame) { return frame.scale; }
  static float strength(const FrameState &frame) { return frame.strength; }
  static bool path_length_required(const FrameState &frame) {
    return frame.path_required;
  }
  static auto prepare(const FrameState &frame) {
    return Pullback::Surface::prepare(frame.phase);
  }
};

template <math::NoiseBasis Basis, math::TangentLimit Limit, typename Integrator>
inline void check_curl_policy_dispatch(std::initializer_list<float> scales) {
  using Policy = Pullback::Surface::CurlNoise<CurlPolicyProvider, Basis,
                                              Integrator, Limit>;
  static_assert(Policy::template PROVIDER_VALID<CurlPolicyProvider::Binding>);
  auto *volatile oracle = &Pullback::Surface::curl_noise;
  CurlPolicyFrame frame;
  float max_motion_sq = 0.0f;
  for (int seed : {41, 1, 1337, -7631}) {
    frame.noise.SetSeed(seed);
    for (bool path_required : {false, true})
      for (float scale : scales)
        for (float strength : {-0.5f, -0.0f, 0.0f, 0.15546875f})
          for (float phase : {-0.125f, 0.0f, 0.375f}) {
            frame.path_required = path_required;
            frame.scale = scale;
            frame.strength = strength;
            frame.phase = phase;
            const auto prepared = Policy::prepare(frame);
            const math::Vector AXES[] = {math::X_AXIS, math::Y_AXIS,
                                         math::Z_AXIS, -math::X_AXIS};
            for (int i = 0; i < 16; ++i) {
              const float y = -1.0f + (2.0f * i + 1.0f) / 12.0f;
              const float radius = sqrtf(fmaxf(0.0f, 1.0f - y * y));
              const math::Vector input =
                  i < 12 ? math::Vector(radius * cosf(i * 2.39996323f), y,
                                        radius * sinf(i * 2.39996323f))
                         : AXES[i - 12];
              const auto expected =
                  oracle(input, frame.noise, Basis, Integrator::VALUE, Limit,
                         scale, prepared.loop_offset, strength, path_required);
              const auto motion = expected.sphere - input;
              max_motion_sq =
                  std::max(max_motion_sq, math::dot(motion, motion));
              const auto result = Policy::apply(input, frame, prepared);
#if defined(HS_TEST_FAST_MATH)
              constexpr float SPHERE_TOLERANCE =
                  std::is_same_v<Integrator, Pullback::Surface::Euler> ? 1e-6f
                                                                       : 3e-5f;
              constexpr float PATH_TOLERANCE =
                  std::is_same_v<Integrator, Pullback::Surface::Euler> ? 1e-6f
                                                                       : 1e-5f;
              HS_EXPECT_VEC(result.sphere, expected.sphere, SPHERE_TOLERANCE);
              HS_EXPECT_NEAR(result.path_length, expected.path_length,
                             PATH_TOLERANCE);
#else
              HS_EXPECT_EQ(std::bit_cast<uint32_t>(result.sphere.x),
                           std::bit_cast<uint32_t>(expected.sphere.x));
              HS_EXPECT_EQ(std::bit_cast<uint32_t>(result.sphere.y),
                           std::bit_cast<uint32_t>(expected.sphere.y));
              HS_EXPECT_EQ(std::bit_cast<uint32_t>(result.sphere.z),
                           std::bit_cast<uint32_t>(expected.sphere.z));
              HS_EXPECT_EQ(std::bit_cast<uint32_t>(result.path_length),
                           std::bit_cast<uint32_t>(expected.path_length));
#endif
            }
          }
  }
  HS_EXPECT_GT(max_motion_sq, 1e-4f);
}

template <math::NoiseBasis Basis, math::TangentLimit Limit>
inline void check_curl_policy_integrators() {
  check_curl_policy_dispatch<Basis, Limit, Pullback::Surface::Euler>(
      {0.0f, 0.25f, 1.9651489f, 8.0f});
  // Zero scale fixes the gradient; its spherical curl still varies with input.
  check_curl_policy_dispatch<Basis, Limit, Pullback::Surface::Midpoint>({0.0f});
  check_curl_policy_dispatch<Basis, Limit, Pullback::Surface::Midpoint2>(
      {0.0f});
}

/** @brief Curl dispatch preserves strict result bits and fast-math precision. */
inline void test_curl_policy_static_integrator() {
  check_curl_policy_integrators<math::NoiseBasis::SIMPLEX,
                                math::TangentLimit::SMOOTH>();
  check_curl_policy_integrators<math::NoiseBasis::SIMPLEX,
                                math::TangentLimit::CLAMP>();
  check_curl_policy_integrators<math::NoiseBasis::FBM3,
                                math::TangentLimit::SMOOTH>();
  check_curl_policy_integrators<math::NoiseBasis::FBM3,
                                math::TangentLimit::CLAMP>();
  check_curl_policy_integrators<math::NoiseBasis::RIDGED3,
                                math::TangentLimit::SMOOTH>();
  check_curl_policy_integrators<math::NoiseBasis::RIDGED3,
                                math::TangentLimit::CLAMP>();
}

inline int run_noise_field_tests() {
  hs_test::ModuleFixture fixture("noise_field");
  HS_RUN(test_noise_field_key_identity);
  HS_RUN(test_noise_field_periodic_coordinates);
  HS_RUN(test_noise_field_loop_offset_geometry);
  HS_RUN(test_noise_field_hoisted_loop_offsets);
  HS_RUN(test_noise_field_octave_formulas);
  HS_RUN(test_noise_field_ridged_channel_pairs);
  HS_RUN(test_noise_field_direct_tangent);
  HS_RUN(test_noise_field_tetrahedral_gradient);
  HS_RUN(test_noise_field_gradient_value_return);
  HS_RUN(test_noise_rounding_contract);
  HS_RUN(test_noise_gradient_residual_sign);
  HS_RUN(test_noise_field_analytic_gradient);
  HS_RUN(test_vector_noise_rotation_setter_order);
  HS_RUN(test_noise_field_simplex_curl_approximation);
  HS_RUN(test_noise_field_curl_tangent);
  HS_RUN(test_noise_field_smooth_curl_tangent);
  HS_RUN(test_sphere_exp_map_and_transport);
  HS_RUN(test_half_radian_exp_map_approximation);
  HS_RUN(test_curl_policy_static_integrator);
  return fixture.result();
}

} // namespace noise_field_tests
} // namespace hs_test
