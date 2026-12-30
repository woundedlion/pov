/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
/** @file
 * @brief Palette-cycler test cases. */
#pragma once

#include <algorithm>
#include <array>
#include <cstddef>
#include <iterator>
#include <limits>

#include "core/color/color.h"
#include "core/color/generative_palette.h"
#include "core/color/palette_cycler.h"
#include "core/memory.h"
#include "effects/common/palette_recipes.h"
#include "tests/pixel_test_util.h"
#include "tests/test_fixture.h"
#include "tests/test_harness.h"

namespace hs_test::color_tests {

/** @brief Mode selector for GeneratedPaletteBank::step() and palette(). */
enum class BankMode { TRIADIC, COMPLEMENTARY, ANALOGOUS, JOURNEY };

// ============================================================================
// PaletteCycler
// ============================================================================

/** @brief Key palette cycling follows the configured morph sequence. */
inline void test_palette_cycler_key_morph_cycle() {
  const GenerativePalette first(PaletteRecipes::balanced_analogous(0.05f));
  const GenerativePalette second(PaletteRecipes::balanced_analogous(0.62f));
  const std::array<PaletteCycler::Entry, 2> entries = {{first, second}};

  alignas(std::max_align_t) static uint8_t
      cycler_buf[PaletteCycler::required_arena_bytes()];
  Arena cycler_arena(cycler_buf, sizeof(cycler_buf));
  alignas(std::max_align_t) static uint8_t
      ref_buf[2 * BakedPalette::required_arena_bytes()];
  Arena ref_arena(ref_buf, sizeof(ref_buf));

  static_assert(!std::is_copy_constructible_v<PaletteCycler>);
  static_assert(!std::is_copy_constructible_v<GeneratedPaletteBank>);
  PaletteCycler cycler;
  cycler.init(cycler_arena,
              {.entries = entries, .dwell_frames = 3, .fade_frames = 4});

  BakedPaletteStorage ref;
  ref.bake(ref_arena, first);
  expect_baked_equal(cycler.palette(), ref);
  HS_EXPECT_EQ(cycler.current_index(), 0);

  cycler.step();
  cycler.step();
  expect_baked_equal(cycler.palette(), ref);
  HS_EXPECT_FALSE(cycler.fading());

  cycler.step();
  HS_EXPECT_TRUE(cycler.fading());
  expect_baked_equal(cycler.palette(), ref);

  cycler.step();
  GenerativePalette expected_morph;
  expected_morph.morph_palettes(first, second, 0.25f);
  BakedPaletteStorage expected;
  expected.bake(ref_arena, expected_morph);
  expect_baked_equal(cycler.palette(), expected);

  cycler.step();
  cycler.step();
  cycler.step();
  HS_EXPECT_FALSE(cycler.fading());
  HS_EXPECT_EQ(cycler.current_index(), 1);
  ref.rebake(second);
  expect_baked_equal(cycler.palette(), ref);

  for (int i = 0; i < 7; ++i)
    cycler.step();
  HS_EXPECT_FALSE(cycler.fading());
  HS_EXPECT_EQ(cycler.current_index(), 0);
  ref.rebake(first);
  expect_baked_equal(cycler.palette(), ref);
}

/** @brief Different palette families crossfade through the same cycle. */
inline void test_palette_cycler_heterogeneous_crossfade() {
  Gradient ramp{{0.0f, CPixel(10u, 250u, 60u)}, {1.0f, CPixel(250u, 10u, 60u)}};
  SolidColorPalette solid(Color4(Pixel(9000, 21000, 43000), 1.0f));
  const GenerativePalette generative(PaletteRecipes::balanced_analogous(0.3f));

  alignas(std::max_align_t) static uint8_t
      buf[8 * BakedPalette::required_arena_bytes()];
  Arena arena(buf, sizeof(buf));

  BakedPaletteStorage prebaked;
  prebaked.bake(arena, solid);

  const std::array<PaletteCycler::Entry, 3> entries = {
      {ramp, prebaked.view(), generative}};

  PaletteCycler cycler;
  cycler.init(arena, {.entries = entries, .dwell_frames = 1, .fade_frames = 2});

  BakedPaletteStorage ramp_lut;
  ramp_lut.bake(arena, ramp);
  expect_baked_equal(cycler.palette(), ramp_lut);

  cycler.step();
  HS_EXPECT_TRUE(cycler.fading());
  cycler.step();
  BakedPaletteStorage expected;
  expected.bake(arena, ramp);
  expected.rebake_crossfade(ramp_lut, prebaked, 0.5f);
  expect_baked_equal(cycler.palette(), expected);

  cycler.step();
  HS_EXPECT_FALSE(cycler.fading());
  HS_EXPECT_EQ(cycler.current_index(), 1);
  expect_baked_equal(cycler.palette(), prebaked);

  cycler.step();
  cycler.step();
  cycler.step();
  HS_EXPECT_EQ(cycler.current_index(), 2);
  BakedPaletteStorage generative_lut;
  generative_lut.bake(arena, generative);
  expect_baked_equal(cycler.palette(), generative_lut);

  cycler.step();
  cycler.step();
  cycler.step();
  HS_EXPECT_EQ(cycler.current_index(), 0);
  expect_baked_equal(cycler.palette(), ramp_lut);
}

/** @brief Paused and static palette cycles preserve the current output. */
inline void test_palette_cycler_pause_and_static() {
  Gradient ramp{{0.0f, CPixel(0u, 0u, 0u)}, {1.0f, CPixel(255u, 255u, 255u)}};

  alignas(std::max_align_t) static uint8_t
      buf[6 * BakedPalette::required_arena_bytes()];
  Arena arena(buf, sizeof(buf));

  const std::array<PaletteCycler::Entry, 1> single = {{ramp}};
  PaletteCycler static_cycler;
  static_cycler.init(arena,
                     {.entries = single, .dwell_frames = 1, .fade_frames = 1});
  BakedPaletteStorage ref;
  ref.bake(arena, ramp);
  for (int i = 0; i < 5; ++i)
    static_cycler.step();
  HS_EXPECT_FALSE(static_cycler.fading());
  expect_baked_equal(static_cycler.palette(), ref);

  const GenerativePalette a(PaletteRecipes::balanced_analogous(0.1f));
  const GenerativePalette b(PaletteRecipes::balanced_analogous(0.6f));
  const std::array<PaletteCycler::Entry, 2> pair = {{a, b}};
  bool paused = true;
  PaletteCycler cycler;
  cycler.init(arena, {.entries = pair,
                      .dwell_frames = 1,
                      .fade_frames = 2,
                      .paused = &paused});
  for (int i = 0; i < 5; ++i)
    cycler.step();
  HS_EXPECT_FALSE(cycler.fading());
  HS_EXPECT_EQ(cycler.current_index(), 0);
  paused = false;
  cycler.step();
  HS_EXPECT_TRUE(cycler.fading());
}

/** @brief Golden-ratio hue rotations of the liquid and flyby palettes stay
 *         morph-compatible. */
inline void test_standalone_palette_rotations_morph_compatible() {
  constexpr float GOLDEN_STEP = 0.618034f;
  float rotation = 0.0f;
  GenerativePalette liquid_prev(
      EffectPaletteRecipes::standalone_liquid_at(0.0f));
  GenerativePalette flyby_prev(EffectPaletteRecipes::standalone_flyby_at(0.0f));
  for (int i = 0; i < 24; ++i) {
    rotation = math::wrap_t(rotation + GOLDEN_STEP);
    GenerativePalette liquid(
        EffectPaletteRecipes::standalone_liquid_at(rotation));
    GenerativePalette flyby(
        EffectPaletteRecipes::standalone_flyby_at(rotation));
    HS_EXPECT_TRUE(liquid_prev.morph_compatible(liquid));
    HS_EXPECT_TRUE(flyby_prev.morph_compatible(flyby));
    liquid_prev = liquid;
    flyby_prev = flyby;
  }
}

/** @brief Generates analogous palettes with advancing base hues.
 * @param context Pointer to the provider's call count.
 * @param sequence Palette index in generation order.
 * @param[out] out Generated palette. */
inline void scripted_next_palette(void *context, uint32_t sequence,
                                  GenerativePalette &out) {
  ++*static_cast<int *>(context);
  out = GenerativePalette(
      PaletteRecipes::balanced_analogous(0.1f + 0.2f * sequence));
}

/** @brief Generates tonal palettes with a bell-shaped chroma curve.
 * @param context Pointer to the provider's call count.
 * @param sequence Palette index in generation order.
 * @param[out] out Generated palette. */
inline void scripted_tonal_palette(void *context, uint32_t sequence,
                                   GenerativePalette &out) {
  ++*static_cast<int *>(context);
  out = GenerativePalette(
      PaletteRecipes::tonal_monochrome(0.1f + 0.2f * sequence));
}

/** @brief Backing buffer for palette_cycler_worst_case_arena_bytes(). */
alignas(std::max_align_t) inline uint8_t
    palette_cycler_budget_buf[PaletteCycler::required_arena_bytes() +
                              PaletteCycler::generated_arena_bytes() +
                              alignof(std::max_align_t)];

/**
 * @brief Largest arena offset @p init_fn reaches over every base misalignment.
 * @param init_fn Callable that initializes a fresh PaletteCycler in an Arena.
 * @return Peak bytes consumed, alignment padding included.
 */
template <typename InitFn>
size_t palette_cycler_worst_case_arena_bytes(InitFn &&init_fn) {
  size_t worst = 0;
  for (size_t shift = 0; shift < alignof(std::max_align_t); ++shift) {
    Arena arena(palette_cycler_budget_buf + shift,
                sizeof(palette_cycler_budget_buf) - shift);
    PaletteCycler cycler;
    init_fn(cycler, arena);
    worst = std::max(worst, arena.get_offset());
  }
  return worst;
}

/**
 * @brief Each init mode's worst-case arena use fits its declared byte budget.
 */
inline void test_palette_cycler_arena_components() {
  constexpr size_t DISPLAY = PaletteCycler::display_arena_bytes();
  constexpr size_t CROSSFADE = PaletteCycler::crossfade_arena_bytes();
  constexpr size_t MORPH = PaletteCycler::morph_arena_bytes();

  const GenerativePalette first(PaletteRecipes::balanced_analogous(0.05f));
  const GenerativePalette second(PaletteRecipes::balanced_analogous(0.62f));
  Gradient ramp{{0.0f, CPixel(10u, 250u, 60u)}, {1.0f, CPixel(250u, 10u, 60u)}};
  SolidColorPalette solid(Color4(Pixel(9000, 21000, 43000), 1.0f));

  const std::array<PaletteCycler::Entry, 1> single = {{first}};
  const std::array<PaletteCycler::Entry, 2> key_morph = {{first, second}};
  const std::array<PaletteCycler::Entry, 2> crossfade = {{ramp, solid}};
  const std::array<PaletteCycler::Entry, 3> mixed = {{first, second, ramp}};

  const size_t single_bytes =
      palette_cycler_worst_case_arena_bytes([&](PaletteCycler &c, Arena &a) {
        c.init(a, {.entries = single, .dwell_frames = 1, .fade_frames = 2});
      });
  HS_EXPECT_LE(single_bytes, DISPLAY);

  const size_t key_morph_bytes =
      palette_cycler_worst_case_arena_bytes([&](PaletteCycler &c, Arena &a) {
        c.init(a, {.entries = key_morph, .dwell_frames = 1, .fade_frames = 2});
      });
  HS_EXPECT_GT(key_morph_bytes, DISPLAY);
  HS_EXPECT_LE(key_morph_bytes, DISPLAY + MORPH);

  const size_t crossfade_bytes =
      palette_cycler_worst_case_arena_bytes([&](PaletteCycler &c, Arena &a) {
        c.init(a, {.entries = crossfade, .dwell_frames = 1, .fade_frames = 2});
      });
  HS_EXPECT_GT(crossfade_bytes, 2 * DISPLAY);
  HS_EXPECT_LE(crossfade_bytes, DISPLAY + CROSSFADE);

  const size_t mixed_bytes =
      palette_cycler_worst_case_arena_bytes([&](PaletteCycler &c, Arena &a) {
        c.init(a, {.entries = mixed, .dwell_frames = 1, .fade_frames = 2});
      });
  HS_EXPECT_GT(mixed_bytes, DISPLAY + CROSSFADE);
  HS_EXPECT_LE(mixed_bytes, PaletteCycler::required_arena_bytes());

  int provider_calls = 0;
  const size_t generated_bytes =
      palette_cycler_worst_case_arena_bytes([&](PaletteCycler &c, Arena &a) {
        c.init_generated(a, {.next = scripted_next_palette,
                             .context = &provider_calls,
                             .dwell_frames = 0,
                             .fade_frames = 2});
      });
  HS_EXPECT_LE(generated_bytes, PaletteCycler::generated_arena_bytes());
}

/** @brief Generated palettes advance through the configured cycle. */
inline void test_palette_cycler_generated_cycle() {
  alignas(std::max_align_t) static uint8_t
      buf[PaletteCycler::generated_arena_bytes() +
          3 * BakedPalette::required_arena_bytes()];
  Arena arena(buf, sizeof(buf));

  int provider_calls = 0;
  PaletteCycler cycler;
  cycler.init_generated(arena, {.next = scripted_next_palette,
                                .context = &provider_calls,
                                .dwell_frames = 0,
                                .fade_frames = 2});
  HS_EXPECT_EQ(provider_calls, 2);

  BakedPaletteStorage ref;
  ref.bake(arena, GenerativePalette(PaletteRecipes::balanced_analogous(0.1f)));
  expect_baked_equal(cycler.palette(), ref);

  cycler.step();
  HS_EXPECT_TRUE(cycler.fading());

  cycler.step();
  GenerativePalette mid;
  mid.morph_palettes(
      GenerativePalette(PaletteRecipes::balanced_analogous(0.1f)),
      GenerativePalette(PaletteRecipes::balanced_analogous(0.3f)), 0.5f);
  BakedPaletteStorage expected;
  expected.bake(arena, mid);
  expect_baked_equal(cycler.palette(), expected);

  cycler.step();
  HS_EXPECT_FALSE(cycler.fading());
  HS_EXPECT_EQ(provider_calls, 3);
  ref.rebake(GenerativePalette(PaletteRecipes::balanced_analogous(0.3f)));
  expect_baked_equal(cycler.palette(), ref);

  cycler.step();
  HS_EXPECT_TRUE(cycler.fading());

  // Re-initializing in entry mode must drop the generated-cycle state.
  const GenerativePalette first(PaletteRecipes::balanced_analogous(0.4f));
  const GenerativePalette second(PaletteRecipes::balanced_analogous(0.9f));
  const std::array<PaletteCycler::Entry, 2> pair = {{first, second}};
  alignas(std::max_align_t) static uint8_t
      reinit_buf[PaletteCycler::required_arena_bytes() +
                 BakedPalette::required_arena_bytes()];
  Arena reinit_arena(reinit_buf, sizeof(reinit_buf));
  cycler.init(reinit_arena,
              {.entries = pair, .dwell_frames = 0, .fade_frames = 2});

  cycler.step();
  cycler.step();
  GenerativePalette blended;
  blended.morph_palettes(first, second, 0.5f);
  BakedPaletteStorage blended_lut;
  blended_lut.bake(reinit_arena, blended);
  expect_baked_equal(cycler.palette(), blended_lut);
  HS_EXPECT_EQ(provider_calls, 3);
}

/** @brief A constant-chroma write keeps the axis curve, so a generated cycle
 *  whose recipe carries a non-constant chroma curve stays morphable. */
inline void test_palette_cycler_generated_chroma_keeps_morph() {
  GenerativePalette tonal(PaletteRecipes::tonal_monochrome(0.3f));
  const GenerativePalette untouched = tonal;
  tonal.set_constant_chroma(0.4f);
  HS_EXPECT_TRUE(tonal.morph_compatible(untouched));
  for (int i = 0; i <= 4; ++i)
    HS_EXPECT_NEAR(tonal.diagnose(i * 0.25f).q, 0.4f, 1e-3f);

  alignas(std::max_align_t) static uint8_t
      buf[PaletteCycler::generated_arena_bytes() +
          3 * BakedPalette::required_arena_bytes()];
  Arena arena(buf, sizeof(buf));
  int provider_calls = 0;
  PaletteCycler cycler;
  cycler.init_generated(arena, {.next = scripted_tonal_palette,
                                .context = &provider_calls,
                                .dwell_frames = 0,
                                .fade_frames = 2});
  cycler.set_generated_chroma(0.4f);
  // Each finish_fade checks the rechromed endpoint against a fresh provider
  // palette that still carries the recipe's curve.
  for (int frame = 0; frame < 12; ++frame)
    cycler.step();
  HS_EXPECT_GT(provider_calls, 4);
}

/** @brief A roster cycler advanced without display matches a displayed one at
 *         its next step. */
inline void test_palette_cycler_roster_hidden_advance_catches_up() {
  const GenerativePalette a(PaletteRecipes::balanced_analogous(0.2f));
  const GenerativePalette b(PaletteRecipes::balanced_analogous(0.7f));
  const GenerativePalette c(PaletteRecipes::tonal_monochrome(0.4f));
  HS_EXPECT_TRUE(a.morph_compatible(b));
  HS_EXPECT_FALSE(a.morph_compatible(c));
  for (const auto *target : {&b, &c}) {
    const std::array<PaletteCycler::Entry, 2> entries = {{a, *target}};
    for (int frames : {1, 3, 4, 5, 8, 17, 50}) {
      alignas(std::max_align_t)
          std::array<uint8_t, 2 * PaletteCycler::required_arena_bytes()>
              buffer{};
      Arena arena(buffer.data(), buffer.size());
      PaletteCycler full, hidden;
      full.init(arena,
                {.entries = entries, .dwell_frames = 3, .fade_frames = 4});
      hidden.init(arena,
                  {.entries = entries, .dwell_frames = 3, .fade_frames = 4});
      for (int frame = 0; frame < frames; ++frame) {
        full.step();
        hidden.advance_without_display();
      }
      full.step();
      hidden.step();
      expect_baked_equal(full.palette(), hidden.palette());
    }
  }
}

/** @brief A generated cycler advanced without display matches a displayed one
 *         and calls its provider as often. */
inline void test_palette_cycler_hidden_advance_catches_up() {
  alignas(std::max_align_t)
      std::array<uint8_t, PaletteCycler::generated_arena_bytes() + 32>
          full_buf{};
  alignas(std::max_align_t)
      std::array<uint8_t, PaletteCycler::generated_arena_bytes() + 32>
          hidden_buf{};
  Arena full_arena(full_buf.data(), full_buf.size());
  Arena hidden_arena(hidden_buf.data(), hidden_buf.size());
  int full_provider_calls = 0;
  int hidden_provider_calls = 0;
  PaletteCycler full;
  PaletteCycler hidden;
  full.init_generated(full_arena, {.next = scripted_next_palette,
                                   .context = &full_provider_calls,
                                   .dwell_frames = 0,
                                   .fade_frames = 17});
  hidden.init_generated(hidden_arena, {.next = scripted_next_palette,
                                       .context = &hidden_provider_calls,
                                       .dwell_frames = 0,
                                       .fade_frames = 17});

  for (int frame = 0; frame < 50; ++frame) {
    full.step();
    hidden.advance_without_display();
  }
  full.step();
  hidden.step();
  expect_baked_equal(full.palette(), hidden.palette());
  HS_EXPECT_EQ(full_provider_calls, hidden_provider_calls);
}

/** @brief A paused cycler bakes its hidden advance once, then holds. */
inline void test_palette_cycler_paused_hidden_advance_catches_up() {
  const GenerativePalette first(PaletteRecipes::balanced_analogous(0.2f));
  const GenerativePalette second(PaletteRecipes::balanced_analogous(0.7f));
  const GenerativePalette tonal(PaletteRecipes::tonal_monochrome(0.4f));
  for (const auto *target : {&second, &tonal}) {
    const std::array<PaletteCycler::Entry, 2> entries = {{first, *target}};
    for (int frames : {4, 8, 12}) {
      alignas(std::max_align_t)
          std::array<uint8_t, 2 * PaletteCycler::required_arena_bytes()>
              buffer{};
      Arena arena(buffer.data(), buffer.size());
      bool paused = false;
      PaletteCycler full, hidden;
      full.init(arena, {.entries = entries,
                        .dwell_frames = 3,
                        .fade_frames = 4,
                        .paused = &paused});
      hidden.init(arena, {.entries = entries,
                          .dwell_frames = 3,
                          .fade_frames = 4,
                          .paused = &paused});
      for (int frame = 0; frame < frames; ++frame) {
        full.step();
        hidden.advance_without_display();
      }
      paused = true;
      hidden.step();
      expect_baked_equal(full.palette(), hidden.palette());
      const uint32_t generation = hidden.bake_generation();
      hidden.step();
      HS_EXPECT_EQ(hidden.bake_generation(), generation);
      expect_baked_equal(full.palette(), hidden.palette());
    }
  }
  alignas(std::max_align_t)
      std::array<uint8_t, 2 * PaletteCycler::generated_arena_bytes()>
          buffer{};
  Arena arena(buffer.data(), buffer.size());
  bool paused = false;
  int full_calls = 0, hidden_calls = 0;
  PaletteCycler full, hidden;
  full.init_generated(arena, {.next = scripted_next_palette,
                              .context = &full_calls,
                              .dwell_frames = 3,
                              .fade_frames = 4,
                              .paused = &paused});
  hidden.init_generated(arena, {.next = scripted_next_palette,
                                .context = &hidden_calls,
                                .dwell_frames = 3,
                                .fade_frames = 4,
                                .paused = &paused});
  for (int frame = 0; frame < 4; ++frame) {
    full.step();
    hidden.advance_without_display();
  }
  paused = true;
  hidden.step();
  expect_baked_equal(full.palette(), hidden.palette());
  HS_EXPECT_EQ(full_calls, hidden_calls);
  const uint32_t generation = hidden.bake_generation();
  hidden.step();
  HS_EXPECT_EQ(hidden.bake_generation(), generation);
}

/** @brief The bake generation advances over a cycle and never holds still
 *         across a display-LUT change. */
inline void test_palette_cycler_bake_generation() {
  const GenerativePalette a(PaletteRecipes::balanced_analogous(0.2f));
  const GenerativePalette b(PaletteRecipes::balanced_analogous(0.7f));
  const std::array<PaletteCycler::Entry, 1> single = {{a}};
  const std::array<PaletteCycler::Entry, 2> pair = {{a, b}};

  alignas(std::max_align_t) static uint8_t
      buf[2 * PaletteCycler::required_arena_bytes() +
          PaletteCycler::generated_arena_bytes() +
          BakedPalette::required_arena_bytes()];
  Arena arena(buf, sizeof(buf));

  PaletteCycler held;
  held.init(arena, {.entries = single, .dwell_frames = 1, .fade_frames = 2});
  const uint32_t after_init = held.bake_generation();
  HS_EXPECT_NE(after_init, 0u);
  for (int i = 0; i < 4; ++i)
    held.step();
  HS_EXPECT_EQ(held.bake_generation(), after_init);

  PaletteCycler cycler;
  cycler.init(arena, {.entries = pair, .dwell_frames = 2, .fade_frames = 4});
  BakedPaletteStorage snapshot;
  snapshot.bake(arena, a);
  snapshot.rebake_copy(cycler.palette());
  uint32_t generation = cycler.bake_generation();
  uint32_t advances = 0;
  for (int i = 0; i < 24; ++i) {
    cycler.step();
    if (cycler.bake_generation() == generation) {
      expect_baked_equal(cycler.palette(), snapshot);
      continue;
    }
    ++advances;
    generation = cycler.bake_generation();
    snapshot.rebake_copy(cycler.palette());
  }
  HS_EXPECT_GT(advances, 0u);

  int provider_calls = 0;
  PaletteCycler generated;
  generated.init_generated(arena, {.next = scripted_next_palette,
                                   .context = &provider_calls,
                                   .dwell_frames = 0,
                                   .fade_frames = 3});
  const uint32_t before_chroma = generated.bake_generation();
  generated.set_generated_chroma(0.4f);
  HS_EXPECT_NE(generated.bake_generation(), before_chroma);
  generated.advance_without_display();
  generated.advance_without_display();
  const uint32_t hidden_generation = generated.bake_generation();
  generated.set_generated_chroma(0.8f);
  HS_EXPECT_EQ(generated.bake_generation(), hidden_generation);
  generated.step();
  HS_EXPECT_GT(generated.bake_generation(), hidden_generation);
}

/** @brief Deferred chroma updates bake once at the next sampled phase. */
inline void test_palette_cycler_deferred_chroma() {
  for (const int dwell : {0, 5}) {
    for (const int steps : {0, 2, 6}) {
      alignas(std::max_align_t) static uint8_t
          buf[2 * PaletteCycler::generated_arena_bytes()];
      Arena arena(buf, sizeof(buf));
      int calls_a = 0, calls_b = 0;
      PaletteCycler immediate, deferred;
      immediate.init_generated(arena, {.next = scripted_next_palette,
                                       .context = &calls_a,
                                       .dwell_frames = dwell,
                                       .fade_frames = 4});
      deferred.init_generated(arena, {.next = scripted_next_palette,
                                      .context = &calls_b,
                                      .dwell_frames = dwell,
                                      .fade_frames = 4});
      for (int i = 0; i < steps; ++i) {
        immediate.step();
        deferred.step();
      }
      const uint32_t generation = deferred.bake_generation();
      immediate.set_generated_chroma(0.4f);
      deferred.defer_generated_chroma(0.4f);
      HS_EXPECT_EQ(deferred.bake_generation(), generation);
      immediate.step();
      deferred.step();
      HS_EXPECT_EQ(deferred.bake_generation(), generation + 1);
      HS_EXPECT_EQ(calls_a, calls_b);
      expect_baked_equal(deferred.palette(), immediate.palette());
    }
  }
}

/** @brief With zero dwell, the next fade starts on the step after a fade
 *         lands. */
inline void test_palette_cycler_zero_dwell_chains_fades() {
  const GenerativePalette a(PaletteRecipes::balanced_analogous(0.2f));
  const GenerativePalette b(PaletteRecipes::balanced_analogous(0.7f));
  const std::array<PaletteCycler::Entry, 2> pair = {{a, b}};

  alignas(std::max_align_t) static uint8_t
      buf[PaletteCycler::required_arena_bytes() +
          2 * BakedPalette::required_arena_bytes()];
  Arena arena(buf, sizeof(buf));

  PaletteCycler cycler;
  cycler.init(arena, {.entries = pair, .dwell_frames = 0, .fade_frames = 2});

  BakedPaletteStorage ref;
  ref.bake(arena, a);
  expect_baked_equal(cycler.palette(), ref);
  HS_EXPECT_FALSE(cycler.fading());

  cycler.step();
  HS_EXPECT_TRUE(cycler.fading());

  cycler.step();
  GenerativePalette mid;
  mid.morph_palettes(a, b, 0.5f);
  BakedPaletteStorage expected;
  expected.bake(arena, mid);
  expect_baked_equal(cycler.palette(), expected);

  cycler.step();
  HS_EXPECT_FALSE(cycler.fading());
  HS_EXPECT_EQ(cycler.current_index(), 1);
  ref.rebake(b);
  expect_baked_equal(cycler.palette(), ref);

  cycler.step();
  HS_EXPECT_TRUE(cycler.fading());
}

/** @brief Restored clocks and endpoint recipes are independent of bank snapshots. */
inline void test_generated_palette_restore_cycler_clock_and_endpoints() {
  HS_EXPECT_TRUE(PaletteCycler::valid_generated_clock({.frame = 4}, 5, 2));
  HS_EXPECT_FALSE(PaletteCycler::valid_generated_clock(
      {.frame = 4, .fade_active = true}, 5, 2));
  HS_EXPECT_TRUE(PaletteCycler::valid_generated_clock(
      {.frame = 1, .fade_active = true}, 5, 2));
  alignas(std::max_align_t) static uint8_t
      storage[PaletteCycler::generated_arena_bytes() +
              BakedPalette::required_arena_bytes()];
  Arena arena(storage, sizeof(storage));
  uint32_t provider_hue = 0;
  PaletteCycler cycler;
  cycler.init_generated(
      arena, {.next =
                  [](void *context, uint32_t sequence, GenerativePalette &out) {
                    GeneratedPaletteBank::next_palette(
                        *static_cast<uint32_t *>(context), sequence,
                        {PaletteHarmony::TRIADIC}, 0.62f, out);
                  },
              .context = &provider_hue,
              .dwell_frames = GeneratedPaletteBank::DWELL_FRAMES,
              .fade_frames = GeneratedPaletteBank::FADE_FRAMES,
              .easing = math::ease_in_out_sin,
              .display_interval_frames = 2});
  BakedPaletteStorage expected;
  expected.bake(arena,
                GenerativePalette(PaletteRecipes::balanced_analogous(0.0f)));
  constexpr int FADE = GeneratedPaletteBank::FADE_FRAMES;
  constexpr uint32_t STEP = GeneratedPaletteBank::HUE_STEP;
  constexpr PaletteCycler::GeneratedClock CLOCKS[] = {
      {0, 2, false, false},
      {0, 2, true, false},
      {FADE / 2 + 1, 3, true, true},
      {FADE - 1, 7, true, false}};
  for (const auto harmony :
       {PaletteHarmony::TRIADIC, PaletteHarmony::COMPLEMENTARY,
        PaletteHarmony::ANALOGOUS})
    for (const float chroma : {0.3f, 0.8f})
      for (const uint32_t hue : {0u, STEP, 2 * STEP, UINT32_MAX - 10u})
        for (const auto &clock : CLOCKS) {
          provider_hue = hue;
          GeneratedPaletteBank::restore_cycler(cycler, clock, hue, {harmony},
                                               chroma);
          const auto actual_clock = cycler.generated_clock();
          HS_EXPECT_EQ(actual_clock.frame, clock.frame);
          HS_EXPECT_EQ(actual_clock.next_sequence, clock.next_sequence);
          HS_EXPECT_EQ(actual_clock.fade_active, clock.fade_active);
          HS_EXPECT_EQ(actual_clock.display_dirty, clock.display_dirty);
          HS_EXPECT_EQ(provider_hue, hue);
          const GenerativePalette from(PaletteRecipes::profile(
              PaletteDomain::STRAIGHT, harmony, AxisCurve::ASCENDING,
              PaletteRecipes::hue_turns(hue - STEP), chroma));
          const GenerativePalette to(PaletteRecipes::profile(
              PaletteDomain::STRAIGHT, harmony, AxisCurve::ASCENDING,
              PaletteRecipes::hue_turns(hue), chroma));
          if (clock.fade_active) {
            const float progress =
                float(clock.frame - clock.frame % 2) / float(FADE);
            GenerativePalette morph;
            morph.morph_palettes(from, to, math::ease_in_out_sin(progress));
            expected.rebake(morph);
          } else
            expected.rebake(from);
          expect_baked_equal(cycler.palette(), expected);
        }
}

/** @brief A second visible cycle matches the same cycle displayed alone mid-fade. */
inline void test_generated_palette_bank_second_cycle() {
  using Bank = GeneratedPaletteBank;
  constexpr BankMode MODES[] = {BankMode::TRIADIC, BankMode::COMPLEMENTARY,
                                BankMode::ANALOGOUS, BankMode::JOURNEY};
  alignas(std::max_align_t) uint8_t storage[2 * Bank::required_arena_bytes()];
  for (const auto visible : MODES)
    for (const auto second : MODES) {
      if (visible == second)
        continue;
      HS_CONTEXT("visible / second", int(visible), int(second));
      Arena arena(storage, sizeof(storage));
      Bank bank, reference;
      bank.init(arena, 0.62f, nullptr);
      reference.init(arena, 0.62f, nullptr);
      constexpr float MID_FADE = 1.0f + Bank::FADE_FRAMES / 2.0f;
      bank.step(visible, second, MID_FADE);
      reference.step(second, std::nullopt, MID_FADE);
      expect_baked_equal(bank.palette(second), reference.palette(second));
    }
}

/** @brief Hidden generated harmonies catch up with visible morph and chroma state. */
inline void test_generated_palette_bank_routes_and_rechromas() {
  alignas(std::max_align_t) static uint8_t
      storage[GeneratedPaletteBank::required_arena_bytes() +
              BakedPalette::required_arena_bytes()];
  Arena arena(storage, sizeof(storage));
  GeneratedPaletteBank bank;
  bank.init(arena, 0.62f, nullptr);
  BakedPaletteStorage expected;
  expected.bake(arena,
                GenerativePalette(PaletteRecipes::balanced_analogous(0.0f)));
  constexpr int FADE = GeneratedPaletteBank::FADE_FRAMES;
  constexpr uint32_t STEP = GeneratedPaletteBank::HUE_STEP;
  auto compare = [&](BankMode mode, PaletteHarmony harmony, int from_index,
                     float progress, float chroma, bool rechromed) {
    GenerativePalette from(PaletteRecipes::profile(
        PaletteDomain::STRAIGHT, harmony, AxisCurve::ASCENDING,
        math::wrap_t(from_index * float(STEP) / 256.0f), chroma));
    GenerativePalette to(PaletteRecipes::profile(
        PaletteDomain::STRAIGHT, harmony, AxisCurve::ASCENDING,
        math::wrap_t((from_index + 1) * float(STEP) / 256.0f), chroma));
    if (rechromed) {
      from.set_constant_chroma(chroma);
      to.set_constant_chroma(chroma);
    }
    HS_EXPECT_TRUE(from.morph_compatible(to));
    GenerativePalette morph;
    morph.morph_palettes(from, to, progress);
    expected.rebake(morph);
    hs_test::expect_baked_equal(bank.palette(mode), expected);
  };
  // Step n of a fade sits at progress (n - 1) / FADE.
  constexpr int QUARTER_STEPS = FADE / 4 + 1;
  for (int i = 0; i < QUARTER_STEPS; ++i)
    bank.step(BankMode::TRIADIC);
  compare(BankMode::TRIADIC, PaletteHarmony::TRIADIC, 0,
          float(QUARTER_STEPS - 1) / FADE, 0.62f, false);
  bank.step(BankMode::ANALOGOUS);
  compare(BankMode::ANALOGOUS, PaletteHarmony::ANALOGOUS, 0,
          float(QUARTER_STEPS) / FADE, 0.62f, false);
  bank.set_chroma(0.4f);
  constexpr BankMode MODES[] = {BankMode::TRIADIC, BankMode::COMPLEMENTARY,
                                BankMode::ANALOGOUS};
  constexpr PaletteHarmony HARMONIES[] = {PaletteHarmony::TRIADIC,
                                          PaletteHarmony::COMPLEMENTARY,
                                          PaletteHarmony::ANALOGOUS};
  for (int i = 0; i < 3; ++i) {
    bank.step(MODES[i]);
    compare(MODES[i], HARMONIES[i], 0, float(QUARTER_STEPS + 1 + i) / FADE,
            0.4f, true);
  }
  const PaletteCycleStyle journey{};
  expected.rebake(journey.endpoint(0, 0, 0.62f));
  hs_test::expect_baked_equal(bank.palette(BankMode::JOURNEY), expected);
  bank.step(BankMode::JOURNEY, std::nullopt, 0.0f);
  GenerativePalette journey_morph;
  journey_morph.morph_palettes(journey.endpoint(0, 0, 0.4f),
                               journey.endpoint(1, STEP, 0.4f),
                               float(QUARTER_STEPS + 3) / FADE);
  expected.rebake(journey_morph);
  hs_test::expect_baked_equal(bank.palette(BankMode::JOURNEY), expected);

  // The next fade starts after FADE_FRAMES + DWELL_FRAMES + 1 steps.
  for (int i = QUARTER_STEPS + 4;
       i < FADE + GeneratedPaletteBank::DWELL_FRAMES + 2; ++i)
    bank.step(BankMode::TRIADIC);
  bank.step(BankMode::COMPLEMENTARY);
  compare(BankMode::COMPLEMENTARY, PaletteHarmony::COMPLEMENTARY, 1,
          1.0f / FADE, 0.4f, true);
  uint32_t hue = 0;
  GenerativePalette previous;
  for (uint32_t sequence = 0; sequence < 3; ++sequence) {
    GenerativePalette generated;
    GeneratedPaletteBank::next_palette(
        hue, sequence, {PaletteHarmony::ANALOGOUS}, 0.4f, generated);
    HS_EXPECT_EQ(hue, sequence * STEP);
    const GenerativePalette reference(PaletteRecipes::profile(
        PaletteDomain::STRAIGHT, PaletteHarmony::ANALOGOUS,
        AxisCurve::ASCENDING, math::wrap_t(sequence * float(STEP) / 256.0f),
        0.4f));
    for (int i = 0; i <= 8; ++i)
      HS_EXPECT_EQ(generated.get(i / 8.0f).color,
                   reference.get(i / 8.0f).color);
    if (sequence > 0)
      HS_EXPECT_TRUE(previous.morph_compatible(generated));
    previous = generated;
  }
}

/** @brief Display cadence preserves clocks and samples exact full-rate bakes. */
inline void test_palette_cycler_generated_display_cadence() {
  for (int fade_frames : {5, 600}) {
    for (auto easing :
         std::array<float (*)(float), 2>{nullptr, math::ease_in_out_sin}) {
      alignas(std::max_align_t)
          std::array<uint8_t, 2 * PaletteCycler::generated_arena_bytes() +
                                  2 * BakedPalette::required_arena_bytes()>
              buffer{};
      Arena arena(buffer.data(), buffer.size());
      PaletteCycler full, sampled;
      int full_calls = 0, sampled_calls = 0;
      full.init_generated(arena, {.next = scripted_next_palette,
                                  .context = &full_calls,
                                  .dwell_frames = 0,
                                  .fade_frames = fade_frames,
                                  .easing = easing});
      sampled.init_generated(arena, {.next = scripted_next_palette,
                                     .context = &sampled_calls,
                                     .dwell_frames = 0,
                                     .fade_frames = fade_frames,
                                     .easing = easing,
                                     .display_interval_frames = 2});
      BakedPaletteStorage previous, endpoint;
      previous.clone_from(sampled.palette(), arena);
      endpoint.bake(arena, GenerativePalette());
      for (int step = 0; step < 2 * (fade_frames + 1); ++step) {
        HS_CONTEXT("step", step);
        const auto before = sampled.generated_clock();
        const uint32_t generation = sampled.bake_generation();
        previous.rebake_copy(sampled.palette());
        full.step();
        sampled.step();
        const auto clock = sampled.generated_clock();
        const auto reference = full.generated_clock();
        HS_EXPECT_EQ(clock.frame, reference.frame);
        HS_EXPECT_EQ(clock.next_sequence, reference.next_sequence);
        HS_EXPECT_EQ(clock.fade_active, reference.fade_active);
        HS_EXPECT_EQ(clock.display_dirty, reference.display_dirty);
        HS_EXPECT_EQ(sampled_calls, full_calls);
        const bool baked =
            before.fade_active && (!clock.fade_active || clock.frame % 2 == 0);
        HS_EXPECT_EQ(sampled.bake_generation(), generation + (baked ? 1u : 0u));
        if (baked)
          expect_baked_equal(sampled.palette(), full.palette());
        else
          expect_baked_equal(sampled.palette(), previous);
        if (before.fade_active && !clock.fade_active) {
          endpoint.rebake(GenerativePalette(PaletteRecipes::balanced_analogous(
              0.1f + 0.2f * (clock.next_sequence - 2))));
          expect_baked_equal(sampled.palette(), endpoint);
        }
      }
      HS_EXPECT_EQ(full.bake_generation(), 1u + 2u * fade_frames);
      HS_EXPECT_EQ(sampled.bake_generation(),
                   1u + 2u * ((fade_frames - 1) / 2 + 1));
    }
  }
}

/** @brief A copied generated cycle stays in sync across a fade boundary. */
inline void test_palette_cycler_copy_generated() {
  alignas(std::max_align_t)
      std::array<uint8_t, 2 * PaletteCycler::generated_arena_bytes()>
          buffer{};
  Arena arena(buffer.data(), buffer.size());
  PaletteCycler source, copy;
  int source_calls = 0, copy_calls = 0;
  source.init_generated(arena, {.next = scripted_next_palette,
                                .context = &source_calls,
                                .dwell_frames = 1,
                                .fade_frames = 4});
  copy.init_generated(arena, {.next = scripted_next_palette,
                              .context = &copy_calls,
                              .dwell_frames = 1,
                              .fade_frames = 4});
  source.step(7.5f);
  copy.copy_generated(source);
  const auto compare = [&] {
    const auto expected = source.generated_clock();
    const auto actual = copy.generated_clock();
    HS_EXPECT_EQ(actual.frame, expected.frame);
    HS_EXPECT_EQ(actual.sub_frame, expected.sub_frame);
    HS_EXPECT_EQ(actual.next_sequence, expected.next_sequence);
    HS_EXPECT_EQ(actual.fade_active, expected.fade_active);
    HS_EXPECT_EQ(actual.display_dirty, expected.display_dirty);
    expect_baked_equal(copy.palette(), source.palette());
  };
  compare();
  for (int step = 0; step < 8; ++step) {
    source.step(0.5f);
    copy.step(0.5f);
    compare();
  }
}

/** @brief Restore, chroma changes and paused catch-up retain the sampled phase. */
inline void test_palette_cycler_sampled_restore_and_catchup() {
  alignas(std::max_align_t)
      std::array<uint8_t, 3 * PaletteCycler::generated_arena_bytes() +
                              PaletteCycler::required_arena_bytes() +
                              BakedPalette::required_arena_bytes()>
          buffer{};
  Arena arena(buffer.data(), buffer.size());
  bool paused = false;
  int full_calls = 0, sampled_calls = 0, restored_calls = 0;
  PaletteCycler full, sampled, restored;
  const auto offset = [](float t) { return 0.25f + 0.75f * t; };
  full.init_generated(arena, {.next = scripted_next_palette,
                              .context = &full_calls,
                              .dwell_frames = 0,
                              .fade_frames = 8,
                              .easing = offset,
                              .paused = &paused});
  sampled.init_generated(arena, {.next = scripted_next_palette,
                                 .context = &sampled_calls,
                                 .dwell_frames = 0,
                                 .fade_frames = 8,
                                 .easing = offset,
                                 .paused = &paused,
                                 .display_interval_frames = 2});
  restored.init_generated(arena, {.next = scripted_next_palette,
                                  .context = &restored_calls,
                                  .dwell_frames = 0,
                                  .fade_frames = 8,
                                  .easing = offset,
                                  .paused = &paused,
                                  .display_interval_frames = 2});
  const GenerativePalette from(PaletteRecipes::balanced_analogous(0.1f));
  const GenerativePalette to(PaletteRecipes::balanced_analogous(0.3f));
  for (int frame = 0; frame < 4; ++frame) {
    full.step();
    sampled.step();
    if (frame < 2) {
      restored.restore_generated(sampled.generated_clock(), from, to);
      expect_baked_equal(restored.palette(), sampled.palette());
    }
  }
  HS_EXPECT_EQ(sampled.generated_clock().frame, 3u);
  HS_EXPECT_FALSE(sampled.generated_clock().display_dirty);
  restored.restore_generated(sampled.generated_clock(), from, to);
  expect_baked_equal(restored.palette(), sampled.palette());

  full.step();
  sampled.advance_without_display();
  sampled.advance_without_display();
  HS_EXPECT_EQ(sampled.generated_clock().frame, 5u);
  HS_EXPECT_TRUE(sampled.generated_clock().display_dirty);
  paused = true;
  const uint32_t generation = sampled.bake_generation();
  sampled.step();
  HS_EXPECT_EQ(sampled.generated_clock().frame, 5u);
  HS_EXPECT_FALSE(sampled.generated_clock().display_dirty);
  HS_EXPECT_EQ(sampled.bake_generation(), generation + 1);
  expect_baked_equal(sampled.palette(), full.palette());
  restored.restore_generated(sampled.generated_clock(), from, to);
  expect_baked_equal(restored.palette(), sampled.palette());
  full.set_generated_chroma(0.4f);
  sampled.set_generated_chroma(0.4f);
  restored.set_generated_chroma(0.4f);
  expect_baked_equal(sampled.palette(), full.palette());
  expect_baked_equal(restored.palette(), full.palette());

  const PaletteCycler::Entry entries[] = {from, to};
  sampled.init(arena,
               {.entries = entries, .dwell_frames = 0, .fade_frames = 4});
  sampled.step();
  sampled.step();
  GenerativePalette quarter;
  quarter.morph_palettes(from, to, 0.25f);
  BakedPaletteStorage expected;
  expected.bake(arena, quarter);
  expect_baked_equal(sampled.palette(), expected);
}

/** @brief Zero cycle speed freezes the timeline while still serving chroma rebakes. */
inline void test_palette_cycler_zero_speed_freezes_and_rechromas() {
  alignas(std::max_align_t)
      std::array<uint8_t, PaletteCycler::generated_arena_bytes() +
                              BakedPalette::required_arena_bytes()>
          buffer{};
  Arena arena(buffer.data(), buffer.size());
  int calls = 0;
  PaletteCycler cycler;
  cycler.init_generated(arena, {.next = scripted_next_palette,
                                .context = &calls,
                                .dwell_frames = 0,
                                .fade_frames = 8});
  for (int i = 0; i < 3; ++i)
    cycler.step();
  const auto frozen_clock = cycler.generated_clock();
  HS_EXPECT_TRUE(frozen_clock.fade_active);
  HS_EXPECT_EQ(frozen_clock.frame, 2u);
  BakedPaletteStorage snapshot;
  snapshot.clone_from(cycler.palette(), arena);

  for (int i = 0; i < 5; ++i)
    cycler.step(0.0f);
  cycler.advance_without_display(0.0f);
  HS_EXPECT_EQ(cycler.generated_clock().frame, frozen_clock.frame);
  HS_EXPECT_EQ(cycler.generated_clock().next_sequence,
               frozen_clock.next_sequence);
  HS_EXPECT_EQ(cycler.generated_clock().sub_frame, 0.0f);
  expect_baked_equal(cycler.palette(), snapshot);

  cycler.defer_generated_chroma(0.25f);
  HS_EXPECT_TRUE(cycler.generated_clock().display_dirty);
  cycler.step(0.0f);
  HS_EXPECT_FALSE(cycler.generated_clock().display_dirty);
  HS_EXPECT_EQ(cycler.generated_clock().frame, frozen_clock.frame);
  HS_EXPECT_FALSE(cycler.palette().same_entries(snapshot.view()));
}

/** @brief Fractional cycle speeds accumulate sub_frame and match smooth morph weights. */
inline void test_palette_cycler_fractional_speed() {
  alignas(std::max_align_t)
      std::array<uint8_t, 2 * PaletteCycler::generated_arena_bytes() +
                              PaletteCycler::required_arena_bytes() +
                              BakedPalette::required_arena_bytes()>
          buffer{};
  Arena arena(buffer.data(), buffer.size());
  int calls = 0, restored_calls = 0;
  PaletteCycler cycler, restored;
  cycler.init_generated(arena, {.next = scripted_next_palette,
                                .context = &calls,
                                .dwell_frames = 0,
                                .fade_frames = 8});
  restored.init_generated(arena, {.next = scripted_next_palette,
                                  .context = &restored_calls,
                                  .dwell_frames = 0,
                                  .fade_frames = 8});

  cycler.step(0.25f);
  HS_EXPECT_FALSE(cycler.generated_clock().fade_active);
  HS_EXPECT_EQ(cycler.generated_clock().frame, 0u);
  HS_EXPECT_NEAR(cycler.generated_clock().sub_frame, 0.25f, 1e-6f);

  for (int i = 0; i < 3; ++i)
    cycler.step(0.25f);
  HS_EXPECT_TRUE(cycler.generated_clock().fade_active);
  HS_EXPECT_EQ(cycler.generated_clock().frame, 0u);
  HS_EXPECT_NEAR(cycler.generated_clock().sub_frame, 0.0f, 1e-6f);

  cycler.step(0.25f);
  const auto clock = cycler.generated_clock();
  HS_EXPECT_TRUE(clock.fade_active);
  HS_EXPECT_EQ(clock.frame, 0u);
  HS_EXPECT_NEAR(clock.sub_frame, 0.25f, 1e-6f);
  HS_EXPECT_TRUE(PaletteCycler::valid_generated_clock(clock, 0, 8));

  const GenerativePalette from(PaletteRecipes::balanced_analogous(0.1f));
  const GenerativePalette to(PaletteRecipes::balanced_analogous(0.3f));
  GenerativePalette expected_morph;
  expected_morph.morph_palettes(from, to, 0.25f / 8.0f);
  BakedPaletteStorage expected;
  expected.bake(arena, expected_morph);
  expect_baked_equal(cycler.palette(), expected);

  restored.restore_generated(clock, from, to);
  expect_baked_equal(restored.palette(), cycler.palette());
  HS_EXPECT_NEAR(restored.generated_clock().sub_frame, 0.25f, 1e-6f);

  for (int i = 0; i < 31; ++i)
    cycler.step(0.25f);
  HS_EXPECT_FALSE(cycler.generated_clock().fade_active);
  HS_EXPECT_EQ(cycler.generated_clock().frame, 0u);
  HS_EXPECT_NEAR(cycler.generated_clock().sub_frame, 0.0f, 1e-6f);
  HS_EXPECT_EQ(cycler.generated_clock().next_sequence, 3u);
  expected.rebake(to);
  expect_baked_equal(cycler.palette(), expected);

  PaletteCycler roster;
  const PaletteCycler::Entry entries[] = {from, to};
  roster.init(arena, {.entries = entries,
                      .dwell_frames = 0,
                      .fade_frames = 4,
                      .easing = math::ease_in_out_sin});
  roster.step(0.5f);
  roster.step(0.5f);
  roster.step(0.5f);
  expected_morph.morph_palettes(from, to, math::ease_in_out_sin(0.5f / 4.0f));
  expected.rebake(expected_morph);
  expect_baked_equal(roster.palette(), expected);
}

/** @brief The maximum speed crosses a dwell at the largest admitted frame count. */
inline void test_palette_cycler_max_speed_crosses_long_dwell() {
  alignas(std::max_align_t)
      std::array<uint8_t, PaletteCycler::generated_arena_bytes()>
          buffer{};
  Arena arena(buffer.data(), buffer.size());
  int calls = 0;
  PaletteCycler cycler;
  constexpr int DWELL = std::numeric_limits<int>::max();
  cycler.init_generated(arena, {.next = scripted_next_palette,
                                .context = &calls,
                                .dwell_frames = DWELL,
                                .fade_frames = 4});
  const GenerativePalette from(PaletteRecipes::balanced_analogous(0.1f));
  const GenerativePalette to(PaletteRecipes::balanced_analogous(0.3f));
  const PaletteCycler::GeneratedClock clock{
      .frame = DWELL - static_cast<uint32_t>(PaletteCycler::MAX_SPEED) + 1u,
      .sub_frame = 0.5f};
  HS_EXPECT_TRUE(PaletteCycler::valid_generated_clock(clock, DWELL, 4));
  cycler.restore_generated(clock, from, to);

  cycler.step(PaletteCycler::MAX_SPEED);
  const auto next = cycler.generated_clock();
  HS_EXPECT_TRUE(next.fade_active);
  HS_EXPECT_EQ(next.frame, 1u);
  HS_EXPECT_EQ(next.sub_frame, 0.5f);
  HS_EXPECT_EQ(next.next_sequence, clock.next_sequence);
}

/** @brief Fast cycle speeds cross multiple fade boundaries and land cleanly. */
inline void test_palette_cycler_fast_and_multi_fade_speed() {
  alignas(std::max_align_t)
      std::array<uint8_t, PaletteCycler::generated_arena_bytes() +
                              BakedPalette::required_arena_bytes()>
          buffer{};
  Arena arena(buffer.data(), buffer.size());
  int calls = 0;
  PaletteCycler cycler;
  cycler.init_generated(arena, {.next = scripted_next_palette,
                                .context = &calls,
                                .dwell_frames = 0,
                                .fade_frames = 4});
  cycler.step(3.0f);
  HS_EXPECT_TRUE(cycler.generated_clock().fade_active);
  HS_EXPECT_EQ(cycler.generated_clock().frame, 2u);
  HS_EXPECT_EQ(cycler.generated_clock().next_sequence, 2u);

  const uint32_t before_gen = cycler.bake_generation();
  cycler.step(16.0f);
  const auto clock = cycler.generated_clock();
  HS_EXPECT_EQ(cycler.bake_generation(), before_gen + 1u);
  HS_EXPECT_TRUE(clock.fade_active);
  HS_EXPECT_EQ(clock.frame, 3u);
  HS_EXPECT_EQ(clock.next_sequence, 5u);

  const GenerativePalette from(
      PaletteRecipes::balanced_analogous(0.1f + 0.2f * 3));
  const GenerativePalette to(
      PaletteRecipes::balanced_analogous(0.1f + 0.2f * 4));
  GenerativePalette morph;
  morph.morph_palettes(from, to, 0.75f);
  BakedPaletteStorage expected;
  expected.bake(arena, morph);
  expect_baked_equal(cycler.palette(), expected);

  cycler.step(1.0f);
  HS_EXPECT_FALSE(cycler.generated_clock().fade_active);
  HS_EXPECT_EQ(cycler.generated_clock().frame, 0u);
  HS_EXPECT_EQ(cycler.generated_clock().next_sequence, 6u);
  expected.rebake(to);
  expect_baked_equal(cycler.palette(), expected);
}

/** @brief Display-interval quantization holds across fractional and fast speeds. */
inline void test_palette_cycler_display_interval_with_scaled_speed() {
  alignas(std::max_align_t)
      std::array<uint8_t, 2 * PaletteCycler::generated_arena_bytes()>
          buffer{};
  Arena arena(buffer.data(), buffer.size());
  int calls = 0, restored_calls = 0;
  PaletteCycler cycler, restored;
  cycler.init_generated(arena, {.next = scripted_next_palette,
                                .context = &calls,
                                .dwell_frames = 0,
                                .fade_frames = 8,
                                .display_interval_frames = 2});
  restored.init_generated(arena, {.next = scripted_next_palette,
                                  .context = &restored_calls,
                                  .dwell_frames = 0,
                                  .fade_frames = 8,
                                  .display_interval_frames = 2});
  const GenerativePalette from(PaletteRecipes::balanced_analogous(0.1f));
  const GenerativePalette to(PaletteRecipes::balanced_analogous(0.3f));

  // Dwell (1 frame) + 2 fade frames at 0.5x = 6 steps; bucket 0->1 happens on step 6.
  for (int i = 0; i < 5; ++i)
    cycler.step(0.5f);
  const uint32_t before_bucket = cycler.bake_generation();
  HS_EXPECT_EQ(cycler.generated_clock().frame, 1u);
  HS_EXPECT_NEAR(cycler.generated_clock().sub_frame, 0.5f, 1e-6f);
  cycler.step(0.5f);
  HS_EXPECT_EQ(cycler.generated_clock().frame, 2u);
  HS_EXPECT_EQ(cycler.bake_generation(), before_bucket + 1u);
  HS_EXPECT_FALSE(cycler.generated_clock().display_dirty);
  restored.restore_generated(cycler.generated_clock(), from, to);
  expect_baked_equal(restored.palette(), cycler.palette());

  // Jumping across a display bucket with an odd speed still rebakes on bucket change.
  cycler.step(3.0f);
  HS_EXPECT_EQ(cycler.generated_clock().frame, 5u);
  HS_EXPECT_EQ(cycler.bake_generation(), before_bucket + 2u);
  HS_EXPECT_FALSE(cycler.generated_clock().display_dirty);
  restored.restore_generated(cycler.generated_clock(), from, to);
  expect_baked_equal(restored.palette(), cycler.palette());
}

/** @brief Journey carries adjacent hues without revisiting recent gradients. */
inline void test_palette_journey_gradients() {
  const PaletteCycleStyle journey{};
  constexpr float CHROMA = PALETTE_DEFAULT_CHROMA;
  constexpr unsigned HISTORY = 30;
  std::array<std::array<float, 3>, HISTORY> recent{};
  float min_span = math::PI_F, max_span = 0;
  for (uint32_t n = 0; n < 256 + HISTORY; ++n) {
    const auto a = journey.endpoint(n, 0, CHROMA);
    const auto b = journey.endpoint(n + 1, 0, CHROMA);
    HS_EXPECT_TRUE(a.morph_compatible(b));
    std::array<float, 3> hues{};
    for (int key = 0; key < 3; ++key)
      hues[key] = a.resolved_oklch_key(key).h;
    for (unsigned lag = 1; lag <= HISTORY && lag <= n; ++lag) {
      const auto &past = recent[(n - lag) % HISTORY];
      float separation = 0;
      for (int key = 0; key < 3; ++key)
        separation =
            std::max(separation, fabsf(wrap_angle_pi(hues[key] - past[key])));
      HS_EXPECT_GT(separation, math::PI_F / 6);
    }
    recent[n % HISTORY] = hues;
    for (int key = 0; key < 2; ++key) {
      const auto left = a.resolved_oklch_key(key);
      const auto right = a.resolved_oklch_key(key + 1);
      HS_EXPECT_LT(left.L, right.L);
      HS_EXPECT_NEAR(wrap_angle_pi(right.h - b.resolved_oklch_key(key).h), 0.0f,
                     2e-5f);
    }
    const float span =
        fabsf(a.resolved_oklch_key(2).h - a.resolved_oklch_key(0).h);
    min_span = std::min(span, min_span);
    max_span = std::max(span, max_span);
  }
  HS_EXPECT_LT(min_span, 0.35f);
  HS_EXPECT_GT(max_span, math::PI_F);
  const auto full = journey.endpoint(0, 0, CHROMA);
  const auto soft =
      PaletteCycleStyle{std::nullopt, 0, 0}.endpoint(0, 0, CHROMA);
  HS_EXPECT_EQ(soft.diagnose(0).h_path, soft.diagnose(1).h_path);
  HS_EXPECT_GT(soft.diagnose(0).L, full.diagnose(0).L);
  HS_EXPECT_LT(soft.diagnose(1).L, full.diagnose(1).L);
  HS_EXPECT_GT(full.diagnose(0.5f).q, full.diagnose(0.0f).q);
  HS_EXPECT_EQ(journey.endpoint(0, 0, 0).diagnose(0.5f).C, 0.0f);
}

/** @brief GeneratedPaletteBank advances all harmonies together at scaled speed. */
inline void test_generated_palette_bank_scaled_speed_and_snapshot() {
  alignas(std::max_align_t)
      std::array<uint8_t, GeneratedPaletteBank::required_arena_bytes()>
          buffer{};
  Arena arena(buffer.data(), buffer.size());
  GeneratedPaletteBank bank;
  bank.init(arena, 0.62f, math::ease_in_out_sin);

  const auto start = bank.snapshot();
  bank.step(BankMode::COMPLEMENTARY, std::nullopt, 0.0f);
  const auto frozen = bank.snapshot();
  HS_EXPECT_EQ(frozen.cycles[1].frame, start.cycles[1].frame);
  HS_EXPECT_EQ(frozen.cycles[1].fade_active, start.cycles[1].fade_active);
  HS_EXPECT_EQ(frozen.cycles[1].sub_frame, 0.0f);

  bank.step(BankMode::COMPLEMENTARY, std::nullopt, 2.5f);
  const auto advanced = bank.snapshot();
  HS_EXPECT_TRUE(GeneratedPaletteBank::valid_snapshot(advanced));
  HS_EXPECT_TRUE(advanced.cycles[1].fade_active);
  HS_EXPECT_EQ(advanced.cycles[1].frame, 1u);
  HS_EXPECT_NEAR(advanced.cycles[1].sub_frame, 0.5f, 1e-6f);

  for (float bad : {-0.1f, 1.0f, std::numeric_limits<float>::quiet_NaN()}) {
    auto invalid = advanced;
    for (auto &cycle : invalid.cycles)
      cycle.sub_frame = bad;
    HS_EXPECT_FALSE(GeneratedPaletteBank::valid_snapshot(invalid));
  }
  for (float bad : {-0.1f, 1.1f, std::numeric_limits<float>::quiet_NaN()}) {
    auto invalid = advanced;
    invalid.chroma = bad;
    HS_EXPECT_FALSE(GeneratedPaletteBank::valid_snapshot(invalid));
  }
  auto mismatched = advanced;
  mismatched.cycles[1].fade_active = !advanced.cycles[1].fade_active;
  HS_EXPECT_FALSE(GeneratedPaletteBank::valid_snapshot(mismatched));
  mismatched = advanced;
  mismatched.cycles[0].sub_frame = 0.25f;
  HS_EXPECT_FALSE(GeneratedPaletteBank::valid_snapshot(mismatched));
}

/** @brief Snapshot clocks need sequence headroom and matching hues. */
inline void test_generated_palette_snapshot_sequence() {
  using Bank = GeneratedPaletteBank;
  Bank::Snapshot snapshot{};
  const auto set_sequence = [&](uint32_t sequence) {
    snapshot.hues.fill((sequence - 1) * Bank::HUE_STEP);
    for (auto &clock : snapshot.cycles)
      clock.next_sequence = sequence;
  };
  set_sequence(Bank::MAX_SNAPSHOT_SEQUENCE);
  HS_EXPECT_TRUE(Bank::valid_snapshot(snapshot));
  snapshot.chroma = 0.75f;
  for (auto &clock : snapshot.cycles) {
    clock.fade_active = true;
    clock.frame = Bank::FADE_FRAMES - 1;
  }
  alignas(std::max_align_t) uint8_t buffer[2 * Bank::required_arena_bytes()];
  Arena arena(buffer, sizeof(buffer));
  Bank live, restored;
  live.init(arena, snapshot.chroma, nullptr);
  restored.init(arena, snapshot.chroma, nullptr);
  live.restore_snapshot(snapshot);
  live.step(BankMode::TRIADIC);
  const auto capture = live.snapshot();
  HS_EXPECT_TRUE(Bank::valid_snapshot(capture));
  restored.restore_snapshot(capture);
  constexpr BankMode MODES[] = {BankMode::TRIADIC, BankMode::COMPLEMENTARY,
                                BankMode::ANALOGOUS, BankMode::JOURNEY};
  for (size_t i = 0; i < 2 * std::size(MODES); ++i) {
    const auto mode = MODES[i % std::size(MODES)];
    live.step(mode);
    restored.step(mode);
    for (float t : {0.0f, 0.3f, 0.75f, 1.0f}) {
      const auto a = live.palette(mode).get_color(t);
      const auto b = restored.palette(mode).get_color(t);
      HS_EXPECT_EQ(a, b);
    }
  }
  ++snapshot.hues.front();
  HS_EXPECT_FALSE(Bank::valid_snapshot(snapshot));
  set_sequence(Bank::MAX_SNAPSHOT_SEQUENCE + 1);
  HS_EXPECT_FALSE(Bank::valid_snapshot(snapshot));
}

} // namespace hs_test::color_tests
