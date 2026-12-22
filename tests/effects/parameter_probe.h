/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
/** @file
 * @brief Effect parameter probes for the dead-slider lint. */
#pragma once

#include "tests/effects/fixture.h"

namespace hs_test::effects_tests {

/** @brief Probes choose the farthest option, the opposite range quarter, or the flipped bool. */
inline void test_parameter_probe_targets() {
  static constexpr const int64_t IDS[] = {0, 1, 6};
  ParamDef sparse;
  sparse.min = 0;
  sparse.max = 6;
  sparse.option_count = std::size(IDS);
  sparse.option_values = IDS;
  sparse.target_type = ParamDef::TargetType::INT_U8;
  for (float current : {0.0f, 1.0f, 6.0f}) {
    float target = parameter_probe_target(sparse, current);
    HS_EXPECT_EQ(target, current == 6.0f ? 0.0f : 6.0f);
    HS_EXPECT_NE(target, current);
    HS_EXPECT_EQ(sparse.normalize(target), ParamSetResult::APPLIED);
  }
  ParamDef dense = sparse;
  dense.max = 2;
  dense.option_values = nullptr;
  HS_EXPECT_EQ(parameter_probe_target(dense, 0.0f), 1.5f);
  HS_EXPECT_EQ(parameter_probe_target(dense, 2.0f), 0.5f);
  ParamDef boolean;
  boolean.target_type = ParamDef::TargetType::BOOL;
  HS_EXPECT_EQ(parameter_probe_target(boolean, 0.0f), 1.0f);
  HS_EXPECT_EQ(parameter_probe_target(boolean, 1.0f), 0.0f);
  ParamDef slider;
  slider.min = -4;
  slider.max = 4;
  HS_EXPECT_EQ(parameter_probe_target(slider, 1.0f), -2.0f);
}

/** @brief The dead-slider lint probes a float-backed dropdown with an option value
 * and restores it. */
inline void test_float_dropdown_lint() {
  class DropdownEffect : public Effect {
  public:
    DropdownEffect() : Effect(1, 1) {
      static constexpr const char *OPTIONS[] = {"A", "B", "C"};
      register_param("Shape", &shape, OPTIONS, 3);
    }
    void draw_frame() override {
      Canvas canvas(*this);
      probed |= shape != initial;
    }
    float shape = 0;
    float initial = 0;
    bool probed = false;
  };
  DropdownEffect effect;
  for (float current : {0.0f, 1.0f, 2.0f}) {
    effect.shape = current;
    effect.initial = current;
    effect.probed = false;
    lint_dead_sliders(effect, "DropdownEffect");
    HS_EXPECT_TRUE(effect.probed);
    HS_EXPECT_EQ(effect.shape, current);
  }
}

} // namespace hs_test::effects_tests
