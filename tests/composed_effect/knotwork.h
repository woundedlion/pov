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

/** @brief Knotwork admits compatible fragment reads and whole band counts. */
inline void test_knotwork_fragment_edits() {
  using FX = Knotwork<SMALL_W, SMALL_H>;
  using Read = Pullback::Transfer::FragmentCoordinateParams;
  constexpr float CELL = static_cast<float>(Pattern::KnotworkOutput::CELL_GLOW);
  constexpr float RIBBONS =
      static_cast<float>(Pattern::KnotworkOutput::RIBBONS);
  reset_globals();
  auto effect = std::make_unique<FX>();
  effect->init();
  const auto write = [&](const char *key, float value, bool allowed = true) {
    HS_EXPECT_EQ(effect->updateParameter(key, value),
                 allowed ? ParamSetResult::APPLIED
                         : ParamSetResult::INADMISSIBLE);
    HS_EXPECT_TRUE(FX::valid_params(effect->serialize_parameters().params));
  };
  write("coordinate.Repeats", 2.0f);
  write("coordinate.Repeats", 1.5f, false);
  for (float mode : {CELL, RIBBONS}) {
    for (auto read :
         {Read::IDENTITY, Read::PROGRESS, Read::SEGMENT, Read::DEPTH}) {
      const bool allowed =
          read == Read::IDENTITY || ((mode == CELL) == (read == Read::DEPTH));
      write("coordinate.read", Read::IDENTITY);
      write("output", mode);
      write("coordinate.read", read, allowed);
      write("coordinate.read", Read::IDENTITY);
      write("output", read == Read::DEPTH ? CELL : RIBBONS);
      write("coordinate.read", read);
      write("output", mode, allowed);
    }
  }
}

/** @brief Knotwork scales latitude and switches solids at the eased midpoint. */
inline void test_knotwork_collapse() {
  using FX = Knotwork<SMALL_W, SMALL_H>;
  reset_globals();
  pin_frame_clock(0);
  auto effect = std::make_unique<FX>();
  effect->init();
  const auto collapse =
      std::get<Segue::Preset::Collapse>(FX::preset_departure(0));
  const int frames = collapse.frames;
  HS_EXPECT_GT(frames, 0);
  float previous = 1.0f;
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
    const auto rows = effect->screen_rows();
    HS_EXPECT_NEAR(rows.start, previous, 1e-6f);
    previous = rows.finish;
    if (closed)
      HS_EXPECT_EQ(rows.finish, 0.0f);
    else if (!full && tick <= frames / 2)
      HS_EXPECT_LT(rows.finish, rows.start);
    else if (!full)
      HS_EXPECT_GT(rows.finish, rows.start);
    else
      HS_EXPECT_EQ(rows.finish, 1.0f);

    bool lit = false;
    bool outer_lit = false;
    constexpr float EQUATOR = 0.5f * math::PI_F;
    for (int x = 0; x < SMALL_W; ++x) {
      const auto column = rows.column(x);
      const float time = float(x % (SMALL_W / 2)) / (SMALL_W / 2);
      const float scale = rows.start + time * (rows.finish - rows.start);
      for (int y = 0; y < SMALL_H; ++y) {
        const float offset = math::y_to_phi<SMALL_H>(y) - EQUATOR;
        float sine, cosine;
        const bool visible = column.latitude(y, sine, cosine);
        if (fabsf(fabsf(offset) - scale * EQUATOR) > 1e-5f || closed || full)
          HS_EXPECT_EQ(visible, full || fabsf(offset) < scale * EQUATOR);
        if (visible && scale > 0.0f) {
          const float phi = EQUATOR + offset / scale;
          HS_EXPECT_NEAR(sine, sinf(phi), 1e-5f);
          HS_EXPECT_NEAR(cosine, cosf(phi), 1e-5f);
        }
        const Pixel pixel = effect->display_buffer()[y * SMALL_W + x];
        if (!is_black(pixel)) {
          HS_EXPECT_TRUE(visible);
          lit = true;
          outer_lit |= fabsf(offset) > 0.5f * EQUATOR;
        }
      }
    }
    {
      const ScopedTemporalSampling flat(false);
      const auto fixed = effect->screen_rows();
      HS_EXPECT_NEAR(fixed.start, height, 1e-6f);
      HS_EXPECT_NEAR(fixed.finish, height, 1e-6f);
    }
    HS_EXPECT_EQ(lit, !closed);
    if (full)
      HS_EXPECT_TRUE(outer_lit);
  }
}

/** @brief Knotwork prepares a single geometry across a weave edit. */
inline void test_knotwork_frame_geometry() {
  using FX = Knotwork<SMALL_W, SMALL_H>;
  reset_globals();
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

/** @brief A full-height Crumble draw leaves room to rebuild a ring weave. */
inline void test_knotwork_crumble_scratch() {
  reset_globals();
  auto store = std::make_unique<Pullback::Source::SphereKnotworkStore>();
  Pullback::Source::SphericalKnotworkSourceParams source{};
  source.ports = static_cast<uint8_t>(Pattern::KnotworkPorts::SIX);
  source.center = static_cast<uint8_t>(Pattern::KnotworkCenter::RING);
  {
    const Scan::CrumbleRows<288, 144> rows(0.5f, 0.65f, 13u);
    HS_EXPECT_TRUE(store->refresh(source));
    HS_EXPECT_EQ(scratch_arena_b.get_offset(), 144 * sizeof(float));
  }
  HS_EXPECT_EQ(scratch_arena_b.get_offset(), 0u);
}

} // namespace hs_test::composed_effect_tests
