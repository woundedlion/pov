/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file
 * @brief Knotwork fragment, transition and frame geometry tests.
 */

#include "effects/Knotwork.h"
#include "tests/composed_effect/context.h"
#include <cmath>
#include <memory>
#include <variant>

namespace hs_test::composed_effect_tests {

/** @brief Output and fragment read remain compatible in either edit order. */
inline void test_knotwork_fragment_edits() {
  using FX = Knotwork<SMALL_W, SMALL_H>;
  using Read = Pullback::Transfer::FragmentCoordinateParams;
  constexpr float CELL = static_cast<float>(Pattern::KnotworkOutput::CELL_GLOW);
  constexpr float RIBBONS =
      static_cast<float>(Pattern::KnotworkOutput::RIBBONS);
  const FreshGlobals globals;
  auto effect = std::make_unique<FX>();
  effect->init();
  const char *output =
      effect->getParameters().find("output") ? "output" : "source.output";
  const auto write = [&](const char *key, float value, bool allowed = true) {
    HS_EXPECT_EQ(effect->updateParameter(key, value),
                 allowed ? ParamSetResult::APPLIED
                         : ParamSetResult::INADMISSIBLE);
    HS_EXPECT_TRUE(FX::valid_params(effect->serialize_parameters().params));
  };
  for (float mode : {CELL, RIBBONS}) {
    for (auto read :
         {Read::IDENTITY, Read::PROGRESS, Read::SEGMENT, Read::DEPTH}) {
      const bool allowed =
          read == Read::IDENTITY || ((mode == CELL) == (read == Read::DEPTH));
      write("coordinate.read", Read::IDENTITY);
      write(output, mode);
      write("coordinate.read", read, allowed);
      write("coordinate.read", Read::IDENTITY);
      write(output, read == Read::DEPTH ? CELL : RIBBONS);
      write("coordinate.read", read);
      write(output, mode, allowed);
    }
  }
}

/** @brief Knotwork scales latitude and switches solids at the eased midpoint. */
inline void test_knotwork_collapse() {
  using FX = Knotwork<SMALL_W, SMALL_H>;
  const FreshGlobals globals;
  pin_frame_clock(0);
  auto effect = std::make_unique<FX>();
  effect->init();
  const auto collapse =
      std::get<Segue::Preset::Collapse>(FX::preset_departure(0));
  const int frames = collapse.frames;
  HS_EXPECT_GT(frames, 0);
  const int quarter = (frames + 2) / 4;
  draw_pinned_frame(*effect, 0);
  HS_EXPECT_TRUE(effect->start_document_transition(0, 1));
  for (int tick = 1; tick <= frames; ++tick) {
    draw_pinned_frame(*effect, tick);
    const bool full = tick == frames;
    const float progress = full ? 1.0f : collapse.easing(float(tick) / frames);
    const float height = fabsf(1.0f - 2.0f * progress);
    const bool closed = height == 0.0f;
    const auto source =
        effect->frame_for_test().params.template get<"source">();
    HS_EXPECT_EQ(source.solid, FX::preset(progress < 0.5f ? 0 : 1)
                                   .params.template get<"source">()
                                   .solid);
    if (tick != quarter && tick != frames - quarter && !closed && !full)
      continue;
    const auto rows = effect->screen_rows();
    bool lit = false;
    bool outer_lit = false;
    constexpr float EQUATOR = 0.5f * math::PI_F;
    for (int y = 0; y < SMALL_H; ++y) {
      const float phi = math::y_to_phi<SMALL_H>(y);
      const float offset = phi - EQUATOR;
      const bool outer = fabsf(offset) > 0.5f * EQUATOR;
      if (closed || full) {
        HS_EXPECT_EQ(rows.contains(y), full);
      } else {
        const float source_offset = offset / height;
        if (fabsf(fabsf(source_offset) - EQUATOR) > 1e-5f)
          HS_EXPECT_EQ(rows.contains(y), fabsf(source_offset) < EQUATOR);
        if (rows.contains(y))
          HS_EXPECT_NEAR(rows.cos_phi[y], cosf(EQUATOR + source_offset), 1e-5f);
      }
      for (int x = 0; x < SMALL_W; ++x) {
        const Pixel pixel = effect->display_buffer()[y * SMALL_W + x];
        if (pixel.r || pixel.g || pixel.b) {
          HS_EXPECT_TRUE(rows.contains(y));
          lit = true;
          outer_lit |= outer;
        }
      }
    }
    HS_EXPECT_EQ(lit, !closed);
    if (full)
      HS_EXPECT_TRUE(outer_lit);
  }
}

/** @brief Knotwork prepares a single geometry across a weave edit. */
inline void test_knotwork_frame_geometry() {
  using FX = Knotwork<SMALL_W, SMALL_H>;
  const FreshGlobals globals;
  FX::FrameState from{};
  auto to = from;
  from.params.template get<"source">().weave = 0.0f;
  to.params.template get<"source">().weave = 1.0f;
  to.params.template get<"source">().border = 0.5f;
  const Pullback::FrameInterval interval(from, to);
  auto store = std::make_unique<Pullback::Source::SphereKnotworkStore>();
  store->refresh(from.params.template get<"source">());
  int builds = 0;
  for (int column = 1; column <= 144; ++column) {
    const auto sampled = interval.at(column / 144.0f);
    const auto &source = sampled.params.template get<"source">();
    HS_EXPECT_EQ(source.weave, 1.0f);
    HS_EXPECT_EQ(source.border, 0.5f);
    builds += store->refresh(source);
  }
  HS_EXPECT_EQ(builds, 1);
}

} // namespace hs_test::composed_effect_tests
