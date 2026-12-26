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

using FX = KaleidoscopeSmooth<SMALL_W, SMALL_H>;

/**
 * @brief Smooth exports the expected identity and stage resources.
 */
inline void test_kaleidoscope_smooth_identity_and_controls() {
  HS_EXPECT_TRUE(FX::EFFECT_ID == "kaleidoscope-smooth");
  static_assert(FX::Params::template HAS<"projection"> &&
                FX::Params::template HAS<"inner_warp"> &&
                FX::Params::template HAS<"affine"> &&
                FX::Params::template HAS<"source"> &&
                FX::Params::template HAS<"color">);
  static_assert(!FX::Params::template HAS<"lens"> &&
                !FX::Params::template HAS<"surface">);
  static_assert(
      sizeof(FX::Params) ==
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
  HS_EXPECT_EQ(effect.getParameters().capacity(),
               ComposedFrameWhiteBox::param_capacity<FX>());
  for (const char *name : CONTROL_NAMES)
    required_param(effect, name);
}

/** @brief Smooth transitions linearly interpolate source complexity. */
inline void test_kaleidoscope_smooth_transition_contract() {
  using WB = ComposedFrameWhiteBox;
  reset_globals();
  FX effect;
  effect.init();
  HS_EXPECT_EQ(effect.getPresetCount(), FX::PRESET_IDS.size());
  HS_EXPECT_TRUE(WB::advance_preset(effect));
  HS_EXPECT_TRUE(WB::transition_active(effect));
  HS_EXPECT_EQ(effect.getPresetIndex(), size_t{1});
  const float from = FX::preset(0).params.get<"source">().complexity;
  const float to = FX::preset(1).params.get<"source">().complexity;
  uint16_t frames = 0;
  const auto drive = [&](float amount) {
    WB::drive_transition(effect, amount);
    ++frames;
  };
  for (float progress : {0.0f, 0.25f, 0.5f, 1.0f}) {
    drive(progress);
    HS_EXPECT_NEAR(WB::params(effect).get<"source">().complexity,
                   from + (to - from) * progress, 1e-6f);
    HS_EXPECT_TRUE(WB::transition_active(effect));
  }
  for (uint16_t frame = frames;
       frame + 1 < Segue::Preset::frames(FX::preset_departure(0)); ++frame)
    drive(0.5f);
  HS_EXPECT_TRUE(WB::transition_active(effect));
  drive(0.5f);
  HS_EXPECT_NEAR(WB::params(effect).get<"source">().complexity, to, 0.0f);
  HS_EXPECT_FALSE(WB::transition_active(effect));
}

/** @brief The exported chain renders each Smooth preset equivalently. */
inline void test_kaleidoscope_smooth_chain_equivalence() {
  for (size_t preset = 0; preset < FX::PRESET_IDS.size(); ++preset)
    composed_chain_tests::verify_export<FX>(preset);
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
