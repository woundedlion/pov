/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file dodecahedral_matrix_cache.h
 * @brief Runtime-owned dodecahedral matrix parity and lifetime tests. */

#include "tests/composed_effect/context.h"

namespace hs_test::composed_effect_tests {

namespace Dodecahedral = lenses::DodecahedralTable;
inline constexpr int DODECAHEDRAL_FACE_CELLS =
    Dodecahedral::FACE_STEPS *
    Dodecahedral::FACE_STEPS; ///< Classifier cells per face.
inline constexpr int DODECAHEDRAL_CELLS =
    6 * DODECAHEDRAL_FACE_CELLS; ///< Classifier cells across the cube.

/**
 * @brief Checks a runtime-owned cache's bytes through history and interval copies.
 * @param member Frame member holding the cache pointer.
 * @param flash Flash table the cache must not alias.
 * @param matches_flash Byte check of the cache against flash.
 */
inline void expect_cache_lifetime(auto member, const auto *flash,
                                  auto matches_flash) {
  reset_globals();
  pin_frame_clock(0);
  AshCloud<96, 20> effect;
  effect.init();
  const auto first = effect.frame_for_test();
  const auto *cache = first.*member;
  HS_EXPECT_TRUE(cache != nullptr);
  if (!cache)
    return;
  HS_EXPECT_TRUE(cache != flash);
  matches_flash(cache);
  run_frames(effect, 1);
  const auto previous = ComposedFrameWhiteBox::current_frame(effect);
  draw_pinned_frame(effect, 1);
  const auto current = ComposedFrameWhiteBox::current_frame(effect);
  for (float fraction : {0.0f, .25f, .5f, .75f, 1.0f})
    HS_EXPECT_TRUE(Pullback::FrameInterval(previous, current).at(fraction).*
                       member ==
                   cache);
  matches_flash(cache);
}

/**
 * @brief Doubles every element of the dodecahedral group matrices.
 * @return The doubled matrices.
 */
inline auto doubled_matrices() {
  auto doubled = Dodecahedral::GROUP.values;
  for (auto &matrix : doubled)
    for (auto &row : matrix)
      for (float &value : row)
        value *= 2.0f;
  return doubled;
}

/** @brief Owned matrices retain their exact bytes through history and interval copies. */
inline void test_dodecahedral_matrix_cache_lifetime() {
  static_assert(!Pullback::Spec::DODECAHEDRAL_CACHE.matrices);
  static_assert(sizeof(Pullback::OptionalDodecahedralMatrices<false>) == 1);
  static_assert(sizeof(Pullback::OptionalDodecahedralMatrices<true>) ==
                sizeof(Dodecahedral::GROUP.values));
  expect_cache_lifetime(
      &AshCloud<96, 20>::FrameState::dodecahedral_matrices,
      Dodecahedral::GROUP.values.data(), [](const auto *matrices) {
        HS_EXPECT_EQ(std::memcmp(matrices, Dodecahedral::GROUP.values.data(),
                                 sizeof(Dodecahedral::GROUP.values)),
                     0);
      });
}

/** @brief Checks a seeded million-direction sweep against flash folding.
 * @param seed Initial state of the deterministic direction generator.
 * @param cached_fold Fold operation using the cached rotation matrices.
 */
inline void expect_fold_parity(uint32_t seed, auto cached_fold) {
  uint32_t random = seed;
  const auto next = [&]() {
    xorshift32(random);
    return float(random & 0xffffff) * (2.0f / 0xffffff) - 1.0f;
  };
  for (int sample = 0; sample < 1000000; ++sample) {
    const float x = next();
    const float y = next();
    const float z = next();
    const auto input = math::Vector(x, y, z).normalized();
    const auto flash = lenses::dodecahedral_table_lens(input);
    const auto cached = cached_fold(input);
    if (std::memcmp(&flash, &cached, sizeof(flash)) != 0) {
      HS_CONTEXT("sample", sample);
      HS_EXPECT_EQ(std::memcmp(&flash, &cached, sizeof(flash)), 0);
      break;
    }
  }
}

/** @brief One million folded directions match the flash-backed outputs byte for byte. */
inline void test_dodecahedral_matrix_cache_fold_parity() {
  std::array<Dodecahedral::Matrix, Dodecahedral::GROUP.count> matrices;
  std::memcpy(matrices.data(), Dodecahedral::GROUP.values.data(),
              sizeof(matrices));
  expect_fold_parity(0x218bf41, [&](const math::Vector &input) {
    return lenses::dodecahedral_table_lens(input, matrices.data());
  });
}

/** @brief Interior lens samples use the supplied matrices and literal endpoints stay canonical. */
inline void test_dodecahedral_matrix_cache_lens_binding() {
  auto doubled = doubled_matrices();
  AshCloud<96, 20>::FrameState frame{};
  frame.dodecahedral_matrices = doubled.data();
  frame.temporal.fraction = .5f;
  const auto input = math::Vector(.1f, 1.0f, .2f).normalized();
  const auto actual =
      Pullback::Lens::DodecahedralTableKaleidoscope::apply(input, frame);
  const auto expected = 2.0f * input;
  HS_EXPECT_EQ(std::memcmp(&actual, &expected, sizeof(actual)), 0);
  const auto canonical = lenses::dodecahedral_kaleidoscope_lens(input);
  for (float endpoint : {0.0f, 1.0f}) {
    frame.temporal.fraction = endpoint;
    const auto literal =
        Pullback::Lens::DodecahedralTableKaleidoscope::apply(input, frame);
    HS_EXPECT_EQ(std::memcmp(&literal, &canonical, sizeof(literal)), 0);
  }
  frame.temporal.fraction = .5f;
  frame.dodecahedral_matrices = nullptr;
  const auto fallback =
      Pullback::Lens::DodecahedralTableKaleidoscope::apply(input, frame);
  const auto flash = lenses::dodecahedral_table_lens(input);
  HS_EXPECT_EQ(std::memcmp(&fallback, &flash, sizeof(fallback)), 0);
}

/** @brief Face maps retain exact classifier bytes through frame history. */
inline void test_dodecahedral_face_cache_lifetime() {
  static_assert(!Pullback::Spec::DODECAHEDRAL_CACHE.faces);
  static_assert(sizeof(Pullback::OptionalDodecahedralFaces<false>) == 1);
  static_assert(sizeof(Pullback::OptionalDodecahedralFaces<true>) ==
                DODECAHEDRAL_CELLS);
  expect_cache_lifetime(
      &AshCloud<96, 20>::FrameState::dodecahedral_faces, Dodecahedral::FACES[0],
      [](const auto *faces) {
        for (int face = 0; face < 6; ++face)
          HS_EXPECT_EQ(std::memcmp(faces + face * DODECAHEDRAL_FACE_CELLS,
                                   Dodecahedral::FACES[face],
                                   DODECAHEDRAL_FACE_CELLS),
                       0);
      });
}

/** @brief One million full-RAM folds match the original flash outputs byte for byte. */
inline void test_dodecahedral_face_cache_fold_parity() {
  const auto matrices = Dodecahedral::GROUP.values;
  std::array<uint8_t, DODECAHEDRAL_CELLS> faces;
  for (int face = 0; face < 6; ++face)
    std::copy_n(Dodecahedral::FACES[face], DODECAHEDRAL_FACE_CELLS,
                faces.data() + face * DODECAHEDRAL_FACE_CELLS);
  expect_fold_parity(0x72fab315, [&](const math::Vector &input) {
    return lenses::dodecahedral_table_lens(input, matrices.data(),
                                           faces.data());
  });
}

/** @brief Face views select the RAM classifiers while null views retain flash lookup. */
inline void test_dodecahedral_face_cache_lens_binding() {
  auto doubled = doubled_matrices();
  std::array<uint8_t, DODECAHEDRAL_CELLS> rejected;
  rejected.fill(255);
  AshCloud<96, 20>::FrameState frame{};
  frame.temporal.fraction = .5f;
  frame.dodecahedral_matrices = doubled.data();
  frame.dodecahedral_faces = rejected.data();
  const auto input = math::Vector(.1f, 1.0f, .2f).normalized();
  const auto canonical = lenses::dodecahedral_kaleidoscope_lens(input);
  const auto fallback =
      Pullback::Lens::DodecahedralTableKaleidoscope::apply(input, frame);
  HS_EXPECT_EQ(std::memcmp(&fallback, &canonical, sizeof(fallback)), 0);
  frame.dodecahedral_faces = nullptr;
  const auto flash =
      Pullback::Lens::DodecahedralTableKaleidoscope::apply(input, frame);
  const auto expected = 2.0f * input;
  HS_EXPECT_EQ(std::memcmp(&flash, &expected, sizeof(flash)), 0);
  frame.dodecahedral_faces = rejected.data();
  for (float endpoint : {0.0f, 1.0f}) {
    frame.temporal.fraction = endpoint;
    const auto literal =
        Pullback::Lens::DodecahedralTableKaleidoscope::apply(input, frame);
    HS_EXPECT_EQ(std::memcmp(&literal, &canonical, sizeof(literal)), 0);
  }
}

} // namespace hs_test::composed_effect_tests
