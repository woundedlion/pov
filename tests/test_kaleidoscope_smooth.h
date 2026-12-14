/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
/** @file
 * @brief KaleidoscopeSmooth composed rendering regressions.
 */
#pragma once

#include "effects/KaleidoscopeSmooth.h"
#include "tests/pixel_test_util.h"
#include "tests/composed_chain_fixture.h"

namespace hs_test {
namespace kaleidoscope_smooth_tests {

using effects_tests::SMALL_H;
using effects_tests::SMALL_W;

using KaleidoscopeSmoothWhiteBox =
    ComposedWhiteBox<KaleidoscopeSmooth<SMALL_W, SMALL_H>>;

/**
 * @brief Smooth exports the expected identity and stage resources.
 */
inline void test_kaleidoscope_smooth_identity_and_controls() {
  using WB = KaleidoscopeSmoothWhiteBox;
  using FX = WB::FX;
  HS_EXPECT_TRUE(FX::EFFECT_ID == "kaleidoscope-smooth");
  static_assert(WB::Params::template HAS<"projection"> &&
                WB::Params::template HAS<"inner_warp"> &&
                WB::Params::template HAS<"affine"> &&
                WB::Params::template HAS<"source"> &&
                WB::Params::template HAS<"color">);
  static_assert(!WB::Params::template HAS<"lens"> &&
                !WB::Params::template HAS<"surface">);
  static_assert(
      sizeof(WB::Params) ==
      sizeof(Pullback::ProjectionParams) + sizeof(Pullback::MirrorParams) +
          sizeof(Pullback::AffineParams) + sizeof(Pullback::GridSourceParams) +
          sizeof(Pullback::ColorParams) +
          sizeof(
              Pullback::Modulation::Params<Pattern::SourceKind::NOISE,
                                           Pattern::Evaluation::BAKED_CUBE>));

  reset_globals();
  FX effect;
  effect.init();
  static constexpr const char *CONTROL_NAMES[] = {
      "Pattern Freq",
      "Speed",
      "Complexity",
      "Pattern Mix",
      "Singularity Fade",
      "Projection Spin Speed",
      "Projection Wander",
      "Camera Wander",
      "Planar Warp 2 Speed",
      "Mirror Rotation",
      "Mirror Cell X",
      "Mirror Cell Y",
      "Mirror Offset X",
      "Mirror Offset Y",
      "Planar Warp Speed",
      "Affine Rotation Rate",
      "Palette Chroma",
      "Palette Cycle Speed",
      "Palette Mapping",
      "Mapping Frequency",
      "Mapping Phase",
      "Mapping Gap",
      "Mapping Gap Mode",
      "Mapping Gap Profile",
      "Phase Oscillation Depth",
      "Phase Oscillation Speed",
      "Opacity at Value 0",
      "Opacity at Value 1",
      "Modulation Amount",
      "Pattern Scale",
      "Pattern Speed",
  };
  HS_EXPECT_EQ(effect.getParameters().size(), std::size(CONTROL_NAMES));
  HS_EXPECT_EQ(effect.getParameters().capacity(), WB::PARAM_CAPACITY);
  for (const char *name : CONTROL_NAMES)
    HS_EXPECT_TRUE(effect.getParameters().find(name) != nullptr);
}

/** @brief Smooth transitions linearly interpolate source complexity. */
inline void test_kaleidoscope_smooth_transition_contract() {
  using FX = KaleidoscopeSmoothWhiteBox::FX;
  check_preset_transition<FX>(
      [](const FX::Params &params) {
        return params.template get<"source">().complexity;
      },
      [](float from, float to, float amount) {
        return from + (to - from) * amount;
      });
}

/** @brief The exported chain renders each Smooth preset equivalently. */
inline void test_kaleidoscope_smooth_chain_equivalence() {
  for (size_t preset = 0;
       preset < KaleidoscopeSmoothWhiteBox::FX::PRESET_IDS.size(); ++preset)
    composed_chain_tests::verify_export<KaleidoscopeSmoothWhiteBox::FX>(preset);
}

inline int run_kaleidoscope_smooth_tests() {
  ModuleFixture fixture("kaleidoscope_smooth");
  HS_RUN(test_kaleidoscope_smooth_identity_and_controls);
  HS_RUN(test_kaleidoscope_smooth_transition_contract);
  HS_RUN(test_kaleidoscope_smooth_chain_equivalence);
  return fixture.result();
}

} // namespace kaleidoscope_smooth_tests
} // namespace hs_test
