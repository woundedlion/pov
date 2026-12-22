/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
/** @file
 * @brief Cross-effect control cases. */
#pragma once

#include "effects/MeshFeedback.h"
#include "effects/Dynamo.h"
#include "effects/SphericalHarmonics.h"
#include "effects/RingSpin.h"
#include "effects/MindSplatter.h"
#include "effects/NeuralStorm.h"
#include "effects/DreamBalls.h"
#include "effects/Comets.h"
#include "effects/ShapeShifter.h"
#include "tests/effects/fixture.h"
#include "tests/effects/mesh_seam_oracle.h"
#include "tests/probe_test_util.h"
#include "tests/effects/parameter_probe.h"

namespace hs_test::effects_tests {

/** @brief Seam guards reject dark coverage and retain measured-frame ratios. */
inline void test_mesh_seam_dark_sample_guards() {
  constexpr int W = 16, H = 2;
  std::vector<Pixel> dark(W * H);
  std::vector<Pixel> lit(W * H);
  for (int y = 0; y < H; ++y)
    for (int x = 0; x < W; ++x) {
      const int triangle = x <= W / 2 ? x : W - x;
      lit[y * W + x] =
          Pixel(static_cast<uint16_t>(1000 + 1000 * triangle), 0, 0);
    }
  const auto check_guard = [](const MeshSeamSteps &steps, int expected,
                              const char *diagnostic) {
    expect_probe_failures(
        [&] { expect_mesh_seam_continuous(steps, "coverage companion"); },
        expected, diagnostic);
  };

  MeshSeamSteps measured;
  for (int frame = 0; frame < 8; ++frame)
    measured.add(lit, lit, W, H);
  HS_EXPECT_EQ(measured.arm_samples, 8);
  HS_EXPECT_EQ(measured.interior_samples, 8);
  check_guard(measured, 0, nullptr);

  MeshSeamSteps black;
  for (int frame = 0; frame < 8; ++frame)
    black.add(dark, dark, W, H);
  HS_EXPECT_EQ(black.frames, 8);
  HS_EXPECT_EQ(black.arm_samples, 0);
  HS_EXPECT_EQ(black.interior_samples, 0);
  check_guard(black, 4, "steps.arm_samples * 4");

  MeshSeamSteps mostly_dark;
  for (int frame = 0; frame < 8; ++frame)
    mostly_dark.add(frame < 2 ? lit : dark, frame < 2 ? lit : dark, W, H);
  HS_EXPECT_EQ(mostly_dark.frames, 8);
  HS_EXPECT_EQ(mostly_dark.arm_samples, 2);
  HS_EXPECT_EQ(mostly_dark.interior_samples, 2);
  check_guard(mostly_dark, 2, "steps.arm_samples * 4");

  auto spike = lit;
  for (int y = 0; y < H; ++y) {
    spike[y * W].r -= 500;
    spike[y * W + W / 2].r += 500;
  }
  MeshSeamSteps mixed;
  for (int frame = 0; frame < 4; ++frame)
    mixed.add(frame < 3 ? lit : dark, frame < 3 ? spike : dark, W, H);
  HS_EXPECT_EQ(mixed.frames, 4);
  HS_EXPECT_EQ(mixed.arm_samples, 3);
  HS_EXPECT_EQ(mixed.interior_samples, 3);
  HS_EXPECT_NEAR(mixed.mean_arm_ratios / mixed.arm_samples, 24.0 / 17.0, 1e-12);
  check_guard(mixed, 2, "steps.arm_ratios / steps.arm_samples");

  MeshSeamSteps flat_step;
  const std::vector<Pixel> bright(W * H, Pixel(1000, 0, 0));
  for (int frame = 0; frame < 3; ++frame)
    flat_step.add(lit, lit, W, H);
  flat_step.add(bright, dark, W, H);
  HS_EXPECT_EQ(flat_step.arm_samples, 4);
  HS_EXPECT_EQ(flat_step.interior_samples, 3);
  check_guard(flat_step, 2, "steps.arm_ratios / steps.arm_samples");

  std::vector<Pixel> interior_spike(W * H);
  for (int y = 0; y < H; ++y)
    for (int x = W / 4; x < 3 * W / 4; ++x)
      interior_spike[y * W + x] = Pixel(1000, 0, 0);
  MeshSeamSteps mid_arm_step = measured;
  mid_arm_step.add(interior_spike, interior_spike, W, H);
  HS_EXPECT_EQ(mid_arm_step.interior_samples, measured.interior_samples + 1);
  HS_EXPECT_TRUE(std::isinf(mid_arm_step.interior_ratios));
  check_guard(mid_arm_step, 1,
              "steps.interior_ratios / steps.interior_samples");

  std::vector<Pixel> asymmetric(32);
  for (int i = 0; i < 32; ++i) {
    const int x = i % 16;
    asymmetric[i] = Pixel(x < 5 || x >= 12 ? 0 : x < 8 ? 4000 : 5000, 0, 0);
  }
  MeshSeamSteps distant_edge = measured;
  distant_edge.add(asymmetric, asymmetric, 32, 1);
  HS_EXPECT_TRUE(std::isinf(distant_edge.interior_ratios));
  check_guard(distant_edge, 1,
              "steps.interior_ratios / steps.interior_samples");
}

/** @brief Parameter lints reject overwritten sliders and paused animation leaks. */
inline void test_parameter_lint_failure_guards() {
  class SliderEffect : public Effect {
  public:
    explicit SliderEffect(bool broken) : Effect(1, 1), broken(broken) {
      register_param("Value", &value, 0.0f, 1.0f);
    }
    void draw_frame() override {
      Canvas canvas(*this);
      if (broken)
        value = 0.0f;
    }
    float value = 0.0f;
    bool broken;
  };
  class AnimatedEffect : public Effect {
  public:
    explicit AnimatedEffect(bool broken) : Effect(1, 1), broken(broken) {
      register_animated_param("Value", &value, 0.0f, 1.0f);
    }
    void draw_frame() override {
      Canvas canvas(*this);
      if (frames++ > 0 && (broken || !animations_paused()))
        value += 0.0001f;
    }
    float value = 0.0f;
    int frames = 0;
    bool broken;
    bool discard_write = false;

  protected:
    void parameter_written() override {
      if (discard_write)
        value = 0.0f;
    }
  };

  for (bool broken : {false, true}) {
    reset_globals();
    {
      SliderEffect slider(broken);
      expect_probe_failures([&] { lint_dead_sliders(slider, "SliderEffect"); },
                            int(broken), broken ? "DEAD SLIDER" : nullptr);
    }
    reset_globals();
    AnimatedEffect animated(broken);
    expect_probe_failures(
        [&] { lint_animated_pause(animated, "AnimatedEffect"); }, int(broken),
        broken ? "PAUSE LEAK" : nullptr);
  }
  reset_globals();
  AnimatedEffect discard(false);
  discard.discard_write = true;
  expect_probe_failures(
      [&] { lint_animated_pause(discard, "DiscardAnimatedWrite"); }, 2,
      "animated control must apply the requested write");
}

/**
 * @brief Checks the full-frame query on four constructed effects.
 * @details MeshFeedback and Dynamo fold any_crosses_segments true; the two
 *          sampled non-crossing effects keep segment clipping.
 */
inline void test_needs_full_frame_gate() {
  // Each effect aliases the same static double buffer, so construct one at a
  // time.
  auto check = [&](Effect &fx, bool expected, const char *name) {
    HS_CONTEXT(name);
    fx.init();
    HS_EXPECT_EQ(fx.needs_full_frame(), expected);
  };

  // Cross-segment stateful effects -> full-frame.
  {
    reset_globals();
    MeshFeedback<DEFAULT_W, DEFAULT_H> fx;
    check(fx, true, "MeshFeedback");
  }
  {
    reset_globals();
    Dynamo<DEFAULT_W, DEFAULT_H> fx;
    check(fx, true, "Dynamo");
  }

  // Representative non-stateful effects -> keep band clipping (default false).
  {
    reset_globals();
    SphericalHarmonics<DEFAULT_W, DEFAULT_H> fx;
    check(fx, false, "SphericalHarmonics");
  }
  {
    reset_globals();
    RingSpin<DEFAULT_W, DEFAULT_H> fx;
    check(fx, false, "RingSpin");
  }
}

/**
 * @brief Checks preset wraparound and pausing on valid manual selections.
 * @tparam EffectT Effect with multiple authored presets.
 */
template <typename EffectT> inline void check_manual_preset_navigation() {
  constexpr size_t EXPECTED_COUNT = EffectT::authored_preset_count();
  HS_EXPECT_GT(EXPECTED_COUNT, size_t(1));
  reset_globals();
  EffectT effect;
  effect.init();
  HS_EXPECT_EQ(effect.getPresetCount(), EXPECTED_COUNT);
  HS_EXPECT_EQ(effect.getPresetIndex(), size_t(0));
  HS_EXPECT_FALSE(effect.selectPreset(EXPECTED_COUNT));
  HS_EXPECT_FALSE(effect.animations_paused());
  HS_EXPECT_TRUE(effect.previousPreset());
  HS_EXPECT_EQ(effect.getPresetIndex(), EXPECTED_COUNT - 1);
  HS_EXPECT_TRUE(effect.animations_paused());
  effect.setAnimationsPaused(false);
  HS_EXPECT_TRUE(effect.nextPreset());
  HS_EXPECT_EQ(effect.getPresetIndex(), size_t(0));
  HS_EXPECT_TRUE(effect.animations_paused());
}

/** @brief
 * Manual navigation selects and wraps presets according to each roster entry.
 */
inline void test_manual_preset_navigation() {
  check_manual_preset_navigation<MindSplatter<SMALL_W, SMALL_H>>();
  check_manual_preset_navigation<NeuralStorm<SMALL_W, SMALL_H>>();
  check_manual_preset_navigation<DreamBalls<SMALL_W, SMALL_H>>();
  check_manual_preset_navigation<Comets<SMALL_W, SMALL_H>>();
  check_manual_preset_navigation<MeshFeedback<SMALL_W, SMALL_H>>();
  check_manual_preset_navigation<ShapeShifter<SMALL_W, SMALL_H>>();
}

} // namespace hs_test::effects_tests
