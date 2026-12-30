/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file
 * @brief Lens mappings and reflection groups. */

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iterator>
#include <vector>

#include "core/math/lenses.h"
#include "tests/test_fixture.h"
#include "tests/test_harness.h"
#include "tests/vec_test_util.h"

namespace hs_test::math3d_tests {

/**
 * @brief The twist lens preserves colatitude and maps longitude by the
 * selected warp.
 */
inline void test_twist_lens() {
  for (const float distribution :
       {0.0f, 1e-7f, 1e-4f, 0.25f, lenses::TWIST_DISTRIBUTION, 1.0f}) {
    for (const float total_angle :
         {-96.0f, -math::TWO_PI_F, 0.0f, math::TWO_PI_F, 96.0f}) {
      const auto profile =
          lenses::prepare_twist_profile(total_angle, distribution);
      for (const float height :
           {-1.0f, -0.99999f, -0.5f, 0.0f, 0.5f, 0.99999f, 1.0f}) {
        const double angle =
            twist_reference_angle(total_angle, distribution, height);
        HS_EXPECT_NEAR(lenses::twist_angle(height, profile), angle, 6e-4);
        const float radius = sqrtf(std::max(0.0f, 1.0f - height * height));
        const math::Vector input(radius * 0.6f, height, radius * 0.8f);
        const auto output =
            lenses::twist_lens(input, total_angle, distribution);
        HS_EXPECT_TRUE(std::isfinite(output.x));
        HS_EXPECT_TRUE(std::isfinite(output.y));
        HS_EXPECT_TRUE(std::isfinite(output.z));
        HS_EXPECT_NEAR(output.x, input.x * cos(angle) - input.z * sin(angle),
                       2.5e-3);
        HS_EXPECT_EQ(output.y, input.y);
        HS_EXPECT_NEAR(output.z, input.x * sin(angle) + input.z * cos(angle),
                       2.5e-3);
      }
      const float north = lenses::twist_angle(1.0f, profile);
      const float south = lenses::twist_angle(-1.0f, profile);
      HS_EXPECT_NEAR(north, 0.5 * total_angle, 8e-6);
      HS_EXPECT_NEAR(south, -0.5 * total_angle, 8e-6);
      HS_EXPECT_NEAR((north - south) / math::TWO_PI_F,
                     total_angle / math::TWO_PI_F, 3e-6);
      HS_EXPECT_EQ(lenses::twist_angle(0.0f, profile), 0.0f);
    }
  }
  const math::Vector INPUT(0.6f, 0.5f, 0.6244998f);
  const auto output = lenses::twist_lens(INPUT);
  const double angle = twist_reference_angle(
      lenses::TWIST_ANGLE, lenses::TWIST_DISTRIBUTION, INPUT.y);
  HS_EXPECT_NEAR(output.x, INPUT.x * cos(angle) - INPUT.z * sin(angle), 2e-3);
  HS_EXPECT_NEAR(output.z, INPUT.x * sin(angle) + INPUT.z * cos(angle), 2e-3);
  const auto linear = lenses::prepare_twist_profile(math::TWO_PI_F, 0.0f);
  const auto distributed = lenses::prepare_twist_profile(math::TWO_PI_F, 1.0f);
  HS_EXPECT_NEAR(lenses::twist_angle(0.5f, linear), 0.25 * math::TWO_PI_F,
                 1e-6);
  HS_EXPECT_LT(lenses::twist_angle(0.5f, distributed),
               0.5f * lenses::twist_angle(0.5f, linear));
  HS_EXPECT_NEAR(lenses::twist_angle(1.0f, lenses::prepare_twist_profile()),
                 0.5f * lenses::TWIST_ANGLE, 1e-6);
}

/** @brief Lookup twist angles preserve winding while redistributing interior spacing. */
inline void test_twist_lens_lookup_error() {
  // The volatile function pointer forces the constexpr builder to run here.
  auto *volatile build_mantissa = &lenses::TwistTable::make_log_mantissa;
  const auto mantissa = build_mantissa();
  for (size_t index = 0; index < mantissa.size(); ++index)
    HS_EXPECT_NEAR(mantissa[index], std::log(1.0 + index / 128.0), 4e-8);
  double max_error = 0.0;
  for (int distribution_step = 0; distribution_step <= 64;
       ++distribution_step) {
    const float distribution = distribution_step / 64.0f;
    const auto profile = lenses::prepare_twist_profile(96.0f, distribution);
    const auto reverse = lenses::prepare_twist_profile(-96.0f, distribution);
    float previous = 0.0f;
    for (int height_step = 0; height_step <= 4096; ++height_step) {
      const float height = height_step / 4096.0f;
      const double expected = twist_reference_angle(96.0, distribution, height);
      const float actual = lenses::twist_angle(height, profile);
      max_error = std::max(max_error, fabs(actual - expected));
      HS_EXPECT_TRUE(std::isfinite(actual));
      HS_EXPECT_GE(actual, previous);
      HS_EXPECT_EQ(lenses::twist_angle(-height, profile), -actual);
      HS_EXPECT_EQ(lenses::twist_angle(height, reverse), -actual);
      previous = actual;
    }
    HS_EXPECT_NEAR(lenses::twist_angle(1.0f, profile), 48.0f, 8e-6);
    HS_EXPECT_NEAR(lenses::twist_angle(-1.0f, profile), -48.0f, 8e-6);
  }
  HS_EXPECT_LE(max_error, 6e-4);
  for (int exponent = 0; exponent <= 10; ++exponent) {
    const double power = static_cast<double>(uint32_t{1} << exponent);
    const float boundary =
        exponent == 0 ? 0.25f
                      : static_cast<float>((power - 1.0) / (power + 1.0));
    for (const float offset : {-1e-6f, 0.0f, 1e-6f}) {
      const float x = boundary + offset;
      if (x > lenses::TWIST_PROFILE_MAX)
        continue;
      HS_EXPECT_NEAR(lenses::twist_atanh(x), atanh(static_cast<double>(x)),
                     5e-6);
    }
    HS_EXPECT_NEAR(lenses::twist_atanh(boundary - 1e-7f),
                   lenses::twist_atanh(boundary + 1e-7f), 2e-4);
  }
}

/**
 * @brief Invokes @p visit with each direction of a latitude-longitude grid
 *        covering the sphere, poles included.
 * @param visit Callable taking one unit Vector.
 */
template <typename Visit> inline void for_each_sphere_direction(Visit visit) {
  constexpr int LATITUDE_STEPS = 8;
  constexpr int LONGITUDE_STEPS = 29;
  for (int latitude_step = -LATITUDE_STEPS; latitude_step <= LATITUDE_STEPS;
       ++latitude_step) {
    const float latitude = latitude_step * (0.5f * math::PI_F /
                                            static_cast<float>(LATITUDE_STEPS));
    for (int longitude_step = 0; longitude_step < LONGITUDE_STEPS;
         ++longitude_step) {
      const float longitude =
          longitude_step *
          (math::TWO_PI_F / static_cast<float>(LONGITUDE_STEPS));
      visit(latitude_direction(latitude, longitude));
    }
  }
}

/** @brief The glitch lens doubles latitude and stays smooth at its equatorial fold. */
inline void test_glitch_lens_doubles_latitude_and_stays_smooth_at_fold() {
  for (float polar : {0.4f, 0.9f, 2.0f}) {
    for (float azimuth : {-2.1f, -0.4f, 0.7f, 1.8f}) {
      const math::Vector input(sinf(polar) * cosf(azimuth), cosf(polar),
                               sinf(polar) * sinf(azimuth));
      const math::Vector mapped = lenses::glitch_lens(input);
      HS_EXPECT_VEC(mapped,
                    math::Vector(sinf(2 * polar) * cosf(3 * azimuth),
                                 cosf(2 * polar),
                                 sinf(2 * polar) * sinf(3 * azimuth)),
                    2e-6f);
    }
  }
  const math::Vector dirs[] = {math::Vector(1, 0, 0),
                               math::Vector(0, 0, 1),
                               math::Vector(-1, 0, 0),
                               math::Vector(0, 0, -1),
                               math::Vector(1, 1, 1).normalized(),
                               math::Vector(-1, 2, -3).normalized(),
                               math::Vector(3, -1, 2).normalized(),
                               math::Vector(0.2f, -0.9f, 0.4f).normalized(),
                               math::Vector(-0.7f, 0.1f, 0.7f).normalized()};
  for (const math::Vector &v : dirs) {
    HS_EXPECT_NEAR(lenses::glitch_lens(v).length(), 1.0f, 1e-3f);
  }

  const math::Vector equator_x = lenses::glitch_lens(math::Vector(1, 0, 0));
  HS_EXPECT_VEC(equator_x, math::Vector(0, -1, 0), 1e-6f);

  const math::Vector north = lenses::glitch_lens(math::Vector(0, 1, 0));
  HS_EXPECT_NEAR(north.y, 1.0f, 1e-6f);
  const math::Vector south = lenses::glitch_lens(math::Vector(0, -1, 0));
  HS_EXPECT_NEAR(south.y, 1.0f, 1e-6f);

  constexpr float EPSILON = 1e-4f;
  const float radial = sqrtf(1.0f - EPSILON * EPSILON);
  const math::Vector center =
      lenses::glitch_lens(math::Vector(0.8f, 0.0f, 0.6f));
  const math::Vector above =
      lenses::glitch_lens(math::Vector(0.8f * radial, EPSILON, 0.6f * radial));
  const math::Vector below =
      lenses::glitch_lens(math::Vector(0.8f * radial, -EPSILON, 0.6f * radial));
  const math::Vector forward = above - center;
  const math::Vector backward = center - below;
  HS_EXPECT_VEC(forward, backward, 1e-6f);
}

/** @brief Azimuthal kaleidoscope sectors fold onto the same spherical wedge. */
inline void test_kaleidoscope_lens() {
  for_each_sphere_direction([](const math::Vector &input) {
    const math::Vector folded = lenses::kaleidoscope_lens(input);
    HS_EXPECT_GE(folded.z, -1e-6f);
    HS_EXPECT_GE(folded.x - 1.7320508075688772f * folded.z, -1e-6f);
    HS_EXPECT_NEAR(folded.y, input.y, 1e-6f);
    HS_EXPECT_NEAR(folded.magnitude(), input.magnitude(), 1e-5f);
    HS_EXPECT_VEC(lenses::kaleidoscope_lens(folded), folded, 1e-6f);
  });
}

/**
 * @brief Checks a chamber fold over a whole-sphere direction grid: the result
 *        satisfies every mirror half-space, the fold preserves length, and a
 *        direction already inside is a fixed point.
 * @param mirrors Inward unit normals bounding the chamber.
 * @param fold Chamber fold under test.
 * @details The half-space checks use the same mirror table as the fold; they
 * check conformance to that table rather than its intended chamber geometry.
 */
template <typename Fold>
inline void expect_chamber_fold(const std::array<math::Vector, 3> &mirrors,
                                Fold fold) {
  constexpr float WALL_TOLERANCE = 1e-5f;
  for (const math::Vector &normal : mirrors)
    HS_EXPECT_NEAR(normal.magnitude(), 1.0f, 1e-6f);
  for_each_sphere_direction([&](const math::Vector &input) {
    const math::Vector folded = fold(input);
    for (const math::Vector &normal : mirrors)
      HS_EXPECT_GE(math::dot(folded, normal), -WALL_TOLERANCE);
    HS_EXPECT_NEAR(folded.magnitude(), input.magnitude(), 1e-4f);
    HS_EXPECT_VEC(fold(folded), folded, 1e-6f);
  });
}

/**
 * @brief Sweeps the lens catalog's reflection-group tables through the generic
 *        fold, plus the dodecahedral specialization.
 */
inline void test_polyhedral_kaleidoscope_chambers() {
  constexpr int ORDERS[][3] = {{3, 3, 2}, {4, 3, 2}, {5, 3, 2}, {2, 3, 2},
                               {2, 4, 2}, {2, 5, 2}, {2, 6, 2}, {2, 8, 2}};
  static_assert(std::size(ORDERS) == MIRROR_SETS.size());
  for (size_t index = 0; index < MIRROR_SETS.size(); ++index) {
    HS_CONTEXT("chamber", index);
    const auto &mirrors = MIRROR_SETS[index];
    for (int pair = 0; pair < 3; ++pair) {
      constexpr int FIRST[] = {0, 1, 0};
      constexpr int SECOND[] = {1, 2, 2};
      HS_EXPECT_NEAR(math::dot(mirrors[FIRST[pair]], mirrors[SECOND[pair]]),
                     -std::cos(std::acos(-1.0) / ORDERS[index][pair]), 1e-6);
    }
    expect_chamber_fold(mirrors, [&mirrors](const math::Vector &v) {
      return lenses::polyhedral_kaleidoscope_lens(v, mirrors);
    });
  }
  expect_chamber_fold(lenses::DODECAHEDRAL_MIRRORS, [](const math::Vector &v) {
    return lenses::dodecahedral_kaleidoscope_lens(v);
  });
}

/** @brief Generated group transforms preserve lengths and mirror transitions. */
inline void test_dodecahedral_group_generation() {
  namespace table = lenses::DodecahedralTable;
  const auto GROUP =
      lenses::ReflectionGroup::make_group(lenses::DODECAHEDRAL_MIRRORS);
  HS_EXPECT_EQ(GROUP.count, 120);

  for (int index = 0; index < GROUP.count; ++index) {
    HS_CONTEXT("group", index);
    const auto &matrix = GROUP.values[index];
    const auto &transitions = table::TRANSITIONS[index];
    for (const math::Vector input :
         {math::Vector(1, 0, 0), math::Vector(0, 1, 0), math::Vector(0, 0, 1),
          math::Vector(.3f, -.7f, .2f)}) {
      const auto output = apply_matrix(matrix, input);
      HS_EXPECT_NEAR(output.magnitude(), input.magnitude(), 1e-5f);
      HS_EXPECT_VEC(apply_matrix(table::GROUP.values[index], input), output,
                    1e-6f);
      for (int mirror = 0; mirror < 3; ++mirror) {
        const auto normal = lenses::DODECAHEDRAL_MIRRORS[mirror];
        const auto expected =
            output - normal * (2.0f * math::dot(output, normal));
        HS_EXPECT_LT(transitions[mirror], GROUP.count);
        if (transitions[mirror] < GROUP.count)
          HS_EXPECT_VEC(apply_matrix(GROUP.values[transitions[mirror]], input),
                        expected, 1e-5f);
      }
    }
    for (int previous = 0; previous < index; ++previous)
      HS_EXPECT_FALSE(
          lenses::ReflectionGroup::same(matrix, GROUP.values[previous]));
  }
}

/** @brief Generated cube classifiers reproduce ordered reflection folds. */
inline void test_dodecahedral_classifier_generation() {
  namespace table = lenses::DodecahedralTable;
  constexpr int N = table::FACE_STEPS;
  std::array<uint8_t, 6 * N * N> unpacked;
  unpacked.fill(255);
  table::unpack_faces(unpacked);
  for (int face = 0; face < 6; ++face)
    for (int y = 0; y < N; ++y) {
      const auto row = table::make_row(face, y);
      for (int x = 0; x < N; ++x) {
        HS_CONTEXT("cube cell", face * N * N + y * N + x);
        const float u = (x + .5f) * (2.0f / N) - 1.0f;
        const float v = (y + .5f) * (2.0f / N) - 1.0f;
        const auto input = cube_face_reference(face, u, v);
        const auto expected = lenses::polyhedral_kaleidoscope_lens(
            input, lenses::DODECAHEDRAL_MIRRORS);
        HS_EXPECT_LT(row[x], table::GROUP.count);
        HS_EXPECT_EQ(row[x], table::FACES[face][y * N + x]);
        HS_EXPECT_EQ(unpacked[face * N * N + y * N + x], row[x]);
        HS_EXPECT_EQ(table::face_classifier(face, y * N + x), row[x]);
        if (row[x] < table::GROUP.count) {
          const auto &matrix = table::GROUP.values[row[x]];
          const math::Vector actual = apply_matrix(matrix, input);
          HS_EXPECT_VEC(actual, expected, 1e-5f);
        }
      }
    }
}

/** @brief Runtime cube-face maps and runs reproduce canonical classifiers. */
inline void test_dodecahedral_classifier_run_generation() {
  namespace table = lenses::DodecahedralTable;
  const auto verify = []<int Face>() {
    using Cells = decltype(table::make_face<Face>());
    using Runs = decltype(table::make_face_runs<Face>());
    Cells (*volatile make_cells)() = table::make_face<Face>;
    Runs (*volatile make_runs)() = table::make_face_runs<Face>;
    const auto cells = make_cells();
    const auto runs = make_runs();
    size_t offset = 0;
    uint8_t previous_value = 255, previous_count = 255;
    for (const auto run : runs) {
      HS_CONTEXT("cube face", Face);
      HS_CONTEXT("run offset", offset);
      HS_EXPECT_GT(run.count, 0);
      HS_EXPECT_LT(run.value, table::GROUP.count);
      if (run.value == previous_value)
        HS_EXPECT_EQ(previous_count, 255);
      HS_EXPECT_LE(offset + run.count,
                   size_t(table::FACE_STEPS * table::FACE_STEPS));
      for (int cell = 0; cell < run.count; ++cell, ++offset)
        if (offset < cells.size()) {
          HS_EXPECT_EQ(cells[offset], table::FACES[Face][offset]);
          HS_EXPECT_EQ(run.value, cells[offset]);
        }
      previous_value = run.value;
      previous_count = run.count;
    }
    HS_EXPECT_EQ(offset, size_t(table::FACE_STEPS * table::FACE_STEPS));
  };
  verify.template operator()<0>();
  verify.template operator()<1>();
  verify.template operator()<2>();
  verify.template operator()<3>();
  verify.template operator()<4>();
  verify.template operator()<5>();
}

/**
 * @brief The specialized dodecahedral fold agrees with generic mirror
 * folding.
 */
inline void test_dodecahedral_kaleidoscope_specialization() {
  for_each_sphere_direction([](const math::Vector &input) {
    const math::Vector generic = lenses::polyhedral_kaleidoscope_lens(
        input, lenses::DODECAHEDRAL_MIRRORS);
    const math::Vector specialized =
        lenses::dodecahedral_kaleidoscope_lens(input);
    HS_EXPECT_VEC(specialized, generic, 1e-5f);
  });
}

/** @brief The tetrahedral chamber shortcut matches the composed priority folds. */
inline void test_tetrahedral_after_dodecahedral() {
  for (int y = -4; y <= 32; ++y)
    for (const float X : {-1.0f, -0.5f, 0.0f, 0.5f, 1.0f, 4.0f, 16.0f})
      for (const float Z : {-1.0f, -0.5f, 0.0f, 0.5f, 1.0f, 4.0f, 16.0f}) {
        const math::Vector input =
            math::Vector(X, float(y), Z) * lenses::POLYHEDRAL_MIRROR_EPS;
        bool inside = true;
        for (const auto &normal : lenses::DODECAHEDRAL_MIRRORS)
          inside &= math::dot(input, normal) >= -lenses::POLYHEDRAL_MIRROR_EPS;
        if (!inside)
          continue;
        const math::Vector expected = lenses::polyhedral_kaleidoscope_lens(
            input, lenses::TETRAHEDRAL_MIRRORS);
        const math::Vector actual =
            lenses::tetrahedral_from_dodecahedral_chamber(input);
        HS_EXPECT_EQ(actual.x, expected.x);
        HS_EXPECT_EQ(actual.y, expected.y);
        HS_EXPECT_EQ(actual.z, expected.z);
      }
  hs::Pcg32 rng(20261030u);
  for (int group = 0; group < 2; ++group) {
    const auto &mirrors =
        group == 0 ? lenses::TETRAHEDRAL_MIRRORS : lenses::DODECAHEDRAL_MIRRORS;
    const auto verify = [&](math::Vector input) {
      input = input / input.magnitude();
      input = lenses::dodecahedral_kaleidoscope_lens(input);
      const math::Vector expected = lenses::polyhedral_kaleidoscope_lens(
          input, lenses::TETRAHEDRAL_MIRRORS);
      const math::Vector actual =
          lenses::tetrahedral_from_dodecahedral_chamber(input);
      HS_EXPECT_EQ(actual.x, expected.x);
      HS_EXPECT_EQ(actual.y, expected.y);
      HS_EXPECT_EQ(actual.z, expected.z);
      HS_EXPECT_NEAR(actual.magnitude(), input.magnitude(), 1e-4f);
      for (const math::Vector &normal : lenses::TETRAHEDRAL_MIRRORS)
        HS_EXPECT_GE(math::dot(actual, normal), -1e-5f);
    };
    for (int sample = 0; sample < 8192; ++sample) {
      const math::Vector input = rand_cube_vector(rng);
      verify(input);
    }
    std::vector<math::Vector> roots(mirrors.begin(), mirrors.end());
    for (size_t index = 0; index < roots.size(); ++index) {
      for (const math::Vector &normal : mirrors) {
        const math::Vector reflected =
            roots[index] - normal * (2.0f * math::dot(roots[index], normal));
        bool found = false;
        for (const math::Vector &root : roots)
          found |= (reflected - root).magnitude() < 1e-5f;
        if (!found) {
          HS_EXPECT_LT(roots.size(), size_t(30));
          if (roots.size() >= 30)
            return;
          roots.push_back(reflected);
        }
      }
    }
    HS_EXPECT_EQ(roots.size(), group == 0 ? size_t(12) : size_t(30));
    for (const math::Vector &normal : roots) {
      math::Vector tangent = math::cross(
          normal, std::abs(normal.x) < 0.5f ? math::Vector(1.0f, 0.0f, 0.0f)
                                            : math::Vector(0.0f, 1.0f, 0.0f));
      tangent = tangent / tangent.magnitude();
      const math::Vector bitangent = math::cross(normal, tangent);
      for (int angle = 0; angle < 64; ++angle) {
        const float phase = angle * (2.0f * math::PI_F / 64.0f);
        const math::Vector on_wall =
            tangent * std::cos(phase) + bitangent * std::sin(phase);
        for (const float offset :
             {-4e-6f, -2e-6f, -1.001e-6f, -1e-6f, -0.999e-6f, -1e-7f, 0.0f,
              1e-7f, 0.999e-6f, 1e-6f, 1.001e-6f, 2e-6f, 4e-6f})
          verify(on_wall + normal * offset);
      }
    }
    for (const math::Vector &first : roots)
      for (const math::Vector &second : roots) {
        const math::Vector intersection = math::cross(first, second);
        if (intersection.magnitude() > 1e-5f) {
          verify(intersection);
          verify(intersection * -1.0f);
        }
      }
  }
}

} // namespace hs_test::math3d_tests
