/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once
/** @file
 * @brief Cached hue modulation qualification over cycling palettes.
 */

#include "tests/pullback/color/fixture.h"
#include "tests/pixel_test_util.h"

namespace hs_test::pullback_tests {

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
  using Mode = Pullback::Color::PaletteMode;
  live.step(Mode::TRIADIC);
  const auto capture = live.snapshot();
  HS_EXPECT_TRUE(Bank::valid_snapshot(capture));
  restored.restore_snapshot(capture);
  constexpr Mode MODES[] = {Mode::TRIADIC, Mode::COMPLEMENTARY, Mode::ANALOGOUS,
                            Mode::JOURNEY};
  for (size_t i = 0; i < 2 * std::size(MODES); ++i) {
    const auto mode = MODES[i % std::size(MODES)];
    live.step(mode);
    restored.step(mode);
    for (float t : {0.0f, 0.3f, 0.75f, 1.0f}) {
      const auto a = live.palette(mode).get_color(t);
      const auto b = restored.palette(mode).get_color(t);
      HS_EXPECT_EQ(a.r, b.r);
      HS_EXPECT_EQ(a.g, b.g);
      HS_EXPECT_EQ(a.b, b.b);
    }
  }
  ++snapshot.hues.front();
  HS_EXPECT_FALSE(Bank::valid_snapshot(snapshot));
  set_sequence(Bank::MAX_SNAPSHOT_SEQUENCE + 1);
  HS_EXPECT_FALSE(Bank::valid_snapshot(snapshot));
}

/**
 * @brief Cached hue modulation meets channel bounds across reachable palette intervals.
 * @details The QUICK tier runs a pairwise-covering subset of the offset,
 * chroma and harmony cases and samples every fourth value row and hue column;
 * HS_EFFECTS_FULL=1 runs every case over the whole grid.
 */
inline void test_pullback_cached_hue_qualification() {
  using namespace Pullback;
  using Policy = Color::GeneratedPalette<LabPaletteProvider>;
  using Layer = Color::Modulate<DisplacementLayerProvider>;
  constexpr uint32_t OFFSETS[] = {0u, 17u, 83u};
  constexpr float CHROMAS[] = {.314f, .718f, .788f, 1.f};
  constexpr Color::PaletteMode MODES[] = {Color::PaletteMode::TRIADIC,
                                          Color::PaletteMode::COMPLEMENTARY,
                                          Color::PaletteMode::ANALOGOUS};
  static_assert(std::size(MODES) == std::size(OFFSETS) &&
                std::size(CHROMAS) >= std::size(OFFSETS));
  const bool full = effects_full_suite();
  const int GRID_STRIDE = full ? 1 : 4;
  for (size_t o = 0; o < std::size(OFFSETS); ++o)
    for (size_t c = 0; c < std::size(CHROMAS); ++c)
      for (size_t m = 0; m < std::size(MODES); ++m) {
        // Every offset/chroma, offset/harmony and chroma/harmony pair.
        if (!full && (c + m) % std::size(OFFSETS) != o)
          continue;
        const uint32_t offset = OFFSETS[o];
        const float chroma = CHROMAS[c];
        const auto mode = MODES[m];
        HS_CONTEXT("cycle-offset", offset);
        HS_CONTEXT("chroma-milli", int(chroma * 1000));
        HS_CONTEXT("harmony", int(mode));
        std::array<uint8_t, GeneratedPaletteBank::required_arena_bytes() +
                                2 * BakedPalette::required_arena_bytes()>
            bytes{};
        Arena arena(bytes.data(), bytes.size());
        GeneratedPaletteBank bank;
        bank.init(arena, chroma, math::ease_in_out_sin);
        auto snapshot = bank.snapshot();
        for (size_t cycle = 0; cycle < snapshot.cycles.size(); ++cycle) {
          snapshot.cycles[cycle].next_sequence = 2 + offset;
          snapshot.hues[cycle] = (1 + offset) * GeneratedPaletteBank::HUE_STEP;
        }
        HS_EXPECT_TRUE(GeneratedPaletteBank::valid_snapshot(snapshot));
        bank.restore_snapshot(snapshot);

        BakedPaletteStorage from, to;
        from.clone_from(bank.palette(mode), arena);
        to.clone_from(bank.palette(mode), arena);
        std::array<PaletteLabLut, 2> caches;
        std::array<PaletteRgbHueLut, 2> rgb;
        PaletteFrame frame;
        frame.palette = &to.view();
        frame.temporal.palette = &from.view();
        frame.mechanic = {ColorModulation::Mechanic::HUE_ROTATION, 1.f};
        const auto prepared_layer = Layer::prepare(frame);
        int elapsed = 0, last = -1;
        FrameErrorStats errors;
        for (int target :
             {0, 1, 150, 300, 600, 899, 900, 901, 902, 1200, 1800}) {
          while (elapsed < target) {
            from.rebake_copy(bank.palette(mode));
            bank.step(mode);
            ++elapsed;
          }
          to.rebake_copy(bank.palette(mode));
          const int slot = (last + 1) % 2;
          auto &cache = caches[slot];
          cache.bake(from.view(), to.view());
          rgb[slot].bake(cache, last < 0 ? nullptr : &caches[last],
                         last < 0 ? nullptr : &rgb[last]);
          frame.lab = &cache;
          HS_EXPECT_TRUE(cache.rgb_nodes && cache.rgb_masks);
          for (float fraction : {.17f, .5f, .83f}) {
            frame.temporal.fraction = fraction;
            const auto prepared = Policy::prepare(frame);
            const int low_row =
                std::min(int(fraction * (PaletteLabLut::TIMES - 1)),
                         int(PaletteLabLut::TIMES) - 2);
            const auto *const low_mask =
                &rgb[slot].masks[cache.rgb_midpoint ? cache.rgb_midpoint_row
                                                    : low_row];
            const auto *const high_mask =
                &rgb[slot].masks[cache.rgb_midpoint ? cache.rgb_midpoint_row
                                                    : low_row + 1];
            HS_EXPECT_TRUE(prepared.lab.rgb_mask_low == low_mask);
            HS_EXPECT_TRUE(prepared.lab.rgb_mask_high ==
                           (low_mask == high_mask ? nullptr : high_mask));
            for (int value = 0; value < 256; value += GRID_STRIDE) {
              const float coordinate = (value + .5f) / 256;
              for (int hue = 0; hue < 128; hue += GRID_STRIDE) {
                const float scalar = 2.f * (hue + .5f) / 128 - 1.f;
                const FieldSample field{coordinate, .75f, math::Y_AXIS, scalar};
                ColorSample cached;
                HS_EXPECT_TRUE(
                    Policy::apply_shared_base(field, frame, prepared, cached));
                const auto pair = Policy::apply_pair(field, frame, prepared);
                auto direct =
                    blend_color_samples(pair.first, pair.second, fraction);
                const auto actual = finish_color_sample(
                    Layer::apply(cached, frame, prepared_layer));
                const auto expected = finish_color_sample(
                    Layer::apply(direct, frame, prepared_layer));
                HS_EXPECT_NEAR(actual.alpha, expected.alpha, 1e-7f);
                errors = compare_buffers(std::span(&expected.color, 1),
                                         std::span(&actual.color, 1), errors);
              }
            }
          }
          last = slot;
        }
        const double mean = errors.mean_absolute_error();
        std::printf(
            "  cached hue offset=%u chroma=%.3f mode=%d max=%u mean=%.9f channels=%zu samples=%zu\n",
            offset, double(chroma), int(mode), errors.max_absolute_error, mean,
            errors.compared_pixels * 3, errors.compared_pixels);
        HS_EXPECT_GT(errors.compared_pixels, size_t{0});
        HS_EXPECT_LE(float(errors.max_absolute_error), Layer::METRICS[0].limit);
        HS_EXPECT_LE(mean, Layer::METRICS[1].limit);
      }
}

} // namespace hs_test::pullback_tests
