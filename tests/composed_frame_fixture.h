/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
/** @file
 * @brief Controlled composed-effect frame fixtures.
 */
#pragma once

#include "core/render/pullback/composed_effect.h"
#include "tests/test_fixture.h"

namespace hs_test {

/** @brief Frame binding for one independently keyed authored stage.
 * @tparam Family Parameter family.
 * @tparam Kind Resource kind.
 * @tparam Key Authored resource key. */
template <typename Family, Pullback::ResourceKind Kind,
          Pullback::ResourceKey Key = "probe">
struct StageFrame {
  /** @brief Keyed parameter resource discovered by the fixture. */
  using Resource = Pullback::ParameterResource<Key, Family, Kind>;
  /** @brief Parameter block exposed by the probe. */
  using Params = Pullback::ComposedDetail::ParameterSet<
      Pullback::ComposedDetail::ResourceList<Resource>>;
  /** @brief Frame context containing the authored resource state. */
  using Frame = Pullback::FrameIntervalState<Params>;
  /** @brief Pipeline binding of the fixture frame. */
  using Binding = Pullback::Binding<Frame>;
};

/**
 * @brief Composed frame preparation with controlled parameters and clocks.
 * @details Skips timeline, choreography and palette cycling; callers supply
 *          fixed parameters and drive runtime clocks explicitly.
 */
struct ComposedFrameWhiteBox {
  /** @brief Persistent-arena bytes one instance claims.
   * @tparam FX Composed effect type.
   * @return The effect's footprint. */
  template <typename FX> static constexpr size_t footprint_bytes() {
    return FX::FOOTPRINT_BYTES;
  }

  /** @brief Reads live parameter storage.
   * @tparam FX Composed effect type.
   * @param effect Effect owning the parameters.
   * @return Live parameter block. */
  template <typename FX>
  static const typename FX::Params &params(const FX &effect) {
    return effect.params;
  }

  template <typename FX>
  static void set_params(FX &effect, const typename FX::Params &params) {
    effect.adopt_params(params);
  }

  template <typename FX> static void advance(FX &effect) {
    effect.advance_runtime();
    effect.update_spatial_frames();
    effect.palette.update_chroma();
  }

  template <typename FX> static typename FX::FrameState frame(FX &effect) {
    return effect.frame_for_test();
  }

  /** @brief Projection walk's initialized noise field.
   * @param effect Initialized composed effect.
   * @return Runtime-owned projection walk noise. */
  template <typename FX>
  static const FastNoiseLite &projection_noise(const FX &effect)
    requires(FX::ANIMATED_PROJECTION)
  {
    return effect.state->projection_walk_noise;
  }

  /** @brief Reads the retained current frame without preparing it again.
   * @tparam FX Composed effect type.
   * @param effect Effect whose last draw is inspected.
   * @return The current frame snapshot. */
  template <typename FX>
  static const typename FX::FrameState &current_frame(const FX &effect) {
    return effect.state->current;
  }

  /** @brief Reads the retained previous endpoint after a completed draw.
   * @tparam FX Composed effect type.
   * @param effect Effect owning the endpoint.
   * @return Retained frame until its next capture. */
  template <typename FX>
  static const typename FX::FrameState &previous_frame(const FX &effect) {
    using History =
        Spacetime::FrameHistory<typename FX::FrameState, FX::TEMPORAL_SAMPLING,
                                FX::HUE_ROTATION_LUT>;
    return static_cast<const History &>(*effect.state).previous;
  }

  template <typename FX>
  static const typename FX::Frame *prepared_frame(const FX &effect) {
    return effect.state->prepared ? &*effect.state->prepared : nullptr;
  }

  template <typename FX> static void advance_palette(FX &effect, int steps) {
    for (int step = 0; step < steps; ++step)
      effect.palette.cycler.step();
  }
};

template <typename Effect> struct ComposedWhiteBox {
  using FX = Effect;
  using Params = FX::Params;

  static constexpr size_t PARAM_CAPACITY = FX::PARAM_CAPACITY;

  static const Params &params(const FX &effect) { return effect.params; }
  static bool transition_active(const FX &effect) {
    return effect.transition.active;
  }
  static bool advance_preset(FX &effect) { return effect.advance_preset(); }
  static void drive_transition(FX &effect, float progress) {
    effect.run_transition(progress);
  }
};

template <typename FX, typename Value, typename Interpolate>
inline void check_preset_transition(Value value, Interpolate interpolate) {
  using WB = ComposedWhiteBox<FX>;
  reset_globals();
  FX effect;
  effect.init();
  HS_EXPECT_EQ(effect.getPresetCount(), FX::PRESET_IDS.size());
  HS_EXPECT_TRUE(WB::advance_preset(effect));
  HS_EXPECT_TRUE(WB::transition_active(effect));
  HS_EXPECT_EQ(effect.getPresetIndex(), size_t{1});
  const float from = value(FX::preset(0).params);
  const float to = value(FX::preset(1).params);
  uint16_t frames = 0;
  const auto drive = [&](float amount) {
    WB::drive_transition(effect, amount);
    ++frames;
  };
  for (float progress : {0.0f, 0.25f, 0.5f, 1.0f}) {
    drive(progress);
    HS_EXPECT_NEAR(value(WB::params(effect)), interpolate(from, to, progress),
                   1e-6f);
    HS_EXPECT_TRUE(WB::transition_active(effect));
  }
  for (uint16_t frame = frames;
       frame + 1 < Segue::Preset::frames(FX::preset_departure(0)); ++frame)
    drive(0.5f);
  HS_EXPECT_TRUE(WB::transition_active(effect));
  drive(0.5f);
  HS_EXPECT_NEAR(value(WB::params(effect)), to, 0.0f);
  HS_EXPECT_FALSE(WB::transition_active(effect));
}

} // namespace hs_test
