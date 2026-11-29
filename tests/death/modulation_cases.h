/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file
 * @brief Death cases for modulation resource admission guards. */

#include "tests/death/context.h"

namespace hs_test::death_tests {

/** @brief Death case: modulation hue nonfinite. */
inline void case_modulation_hue_nonfinite() {
  (void)ColorModulation::HueRotation::prepare({0.5f});
  death_admitted();
  (void)ColorModulation::HueRotation::prepare(
      {opaque(std::numeric_limits<float>::infinity())});
}
/** @brief Death case: modulation unit amount invalid. */
inline void case_modulation_unit_amount_invalid() {
  (void)ColorModulation::Opacity::prepare({0.5f});
  death_admitted();
  (void)ColorModulation::Opacity::prepare({opaque(2.0f)});
}
/** @brief Death case: modulation unknown prepare. */
inline void case_modulation_unknown_prepare() {
  ColorModulation::Params params;
  ColorModulation::validate(params);
  death_admitted();
  params.kind = static_cast<ColorModulation::Mechanic>(opaque(uint8_t{255}));
  ColorModulation::validate(params);
}
/** @brief Death case: modulation invalid initialization. */
inline void case_modulation_invalid_initialization() {
  ColorModulation::Config config;
  (void)Pullback::Modulation::init(config);
  death_admitted();
  config.enabled = false;
  config.version = opaque(uint16_t{0});
  (void)Pullback::Modulation::init(config);
}
/** @brief Death case: modulation invalid synchronization. */
inline void case_modulation_invalid_synchronization() {
  ColorModulation::Config config;
  auto state = Pullback::Modulation::init(config);
  Pullback::Modulation::synchronize(state, config);
  death_admitted();
  config.version = opaque(uint16_t{0});
  Pullback::Modulation::synchronize(state, config);
}
/** @brief Death case: modulation invalid preparation. */
inline void case_modulation_invalid_preparation() {
  ColorModulation::Config config;
  const auto state = Pullback::Modulation::init(config);
  Pullback::Modulation::Resources<> resources;
  (void)resources.prepare(config, state);
  death_admitted();
  config.version = opaque(uint16_t{0});
  (void)resources.prepare(config, state);
}
/** @brief Death case: modulation missing cube capacity. */
inline void case_modulation_missing_cube_capacity() {
  ColorModulation::Config config;
  config.mechanic.amount = 0.5f;
  const auto state = Pullback::Modulation::init(config);
  Pullback::Modulation::Resources<false> resources;
  (void)resources.prepare(config, state);
}

/** @brief Death case: modulation axial cube without baked owner. */
inline void case_modulation_axial_cube_without_baked_owner() {
  ColorModulation::Config config;
  config.mechanic.amount = 0.5f;
  const auto state = Pullback::Modulation::init(config);
  Pullback::Modulation::Resources<> resources;
  (void)resources.prepare(config, state);
  death_admitted();
  config.source = opaque(Pattern::SourceKind::DIRECTIONAL_SINE);
  (void)resources.prepare(config, state);
}

/** @brief Death case: modulation retain table size. */
inline void case_modulation_retain_table_size() {
  static int8_t cube[Pattern::SphereLutView::SIZE] = {};
  static int8_t table[Pattern::SphereLutView::SIZE] = {};
  static Pullback::Modulation::Prepared source;
  static Pullback::Modulation::Prepared destination;
  source.cube = {cube, true};
  (void)Pullback::Modulation::retain(&source, destination, table);
  death_admitted();
  (void)Pullback::Modulation::retain(
      &source, destination, std::span<int8_t>(table, opaque(size_t{1})));
}
/** @brief Death case: modulation retain linear cube. */
inline void case_modulation_retain_linear_cube() {
  static int8_t cube[Pattern::SphereLutView::SIZE] = {};
  static int8_t table[Pattern::SphereLutView::SIZE] = {};
  static float linear[1] = {};
  static Pullback::Modulation::Prepared source;
  static Pullback::Modulation::Prepared destination;
  source.cube = {cube, true};
  (void)Pullback::Modulation::retain(&source, destination, table);
  death_admitted();
  source.cube.linear_data = opaque(static_cast<const float *>(linear));
  (void)Pullback::Modulation::retain(&source, destination, table);
}

/** @brief Death case: modulation unknown kernel. */
inline void case_modulation_unknown_kernel() {
  (void)ColorModulation::kernel(
      static_cast<ColorModulation::Mechanic>(opaque(uint8_t{255})));
}
/** @brief Death case: modulation control index invalid. */
inline void case_modulation_control_index_invalid() {
  Pullback::Interp::Op::ModulationParams params;
  (void)params.extra_address(
      opaque(Pullback::Interp::Op::ModulationParams::EXTRA_SCHEMA.size()));
}

/** @brief Active spatial modulation requires its instance's prepared endpoint. */
inline void case_modulation_missing_endpoint() {
  using Op = Pullback::Interp::Op::ModulateColorV1;
  Op::Params params;
  params.modulation.evaluation = Pattern::Evaluation::DIRECT;
  params.modulation.mechanic.amount = 0.5f;
  Op::State state;
  state.key = "layer";
  Pullback::Modulation::Resources<false> resources;
  const auto &source = resources.prepare(params.modulation, {});
  const Pullback::Modulation::Endpoint endpoint{state.key, &source};
  Pullback::Interp::FrameContext context;
  context.modulations = std::span(&endpoint, 1);
  (void)Op::prepare(context, params, state);
  death_admitted();
  context.modulations = {};
  (void)Op::prepare(context, params, state);
}

} // namespace hs_test::death_tests
