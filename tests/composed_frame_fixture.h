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

/** @brief Frame history with the effect's temporal and hue storage policies.
 * @tparam FX Composed effect specialization. */
template <typename FX>
using ComposedHistory =
    Spacetime::FrameHistory<typename FX::FrameState, FX::TEMPORAL_SAMPLING,
                            FX::HUE_ROTATION_LUT>;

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

  /** @brief Adopts the supplied parameter block.
   * @tparam FX Composed effect type.
   * @param effect Effect owning the live parameters.
   * @param params Parameters to adopt. */
  template <typename FX>
  static void set_params(FX &effect, const typename FX::Params &params) {
    effect.adopt_params(params);
  }

  /** @brief Advances runtime state, spatial frames, and palette chroma.
   * @tparam FX Composed effect type.
   * @param effect Effect to advance. */
  template <typename FX> static void advance(FX &effect) {
    effect.advance_runtime();
    effect.update_spatial_frames();
    effect.palette.update_chroma();
  }

  /** @brief Prepares and captures the current frame.
   * @tparam FX Composed effect type.
   * @param effect Effect to sample.
   * @return Frame snapshot. */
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
    return static_cast<const ComposedHistory<FX> &>(*effect.state).previous;
  }

  /** @brief Reads the cached prepared frame.
   * @tparam FX Composed effect type.
   * @param effect Effect to inspect.
   * @return Prepared frame, or null when absent. */
  template <typename FX>
  static const typename FX::Frame *prepared_frame(const FX &effect) {
    return effect.state->prepared ? &*effect.state->prepared : nullptr;
  }

  /** @brief Steps the palette cycle.
   * @tparam FX Composed effect type.
   * @param effect Effect owning the palette.
   * @param steps Number of cycle steps. */
  template <typename FX> static void advance_palette(FX &effect, int steps) {
    for (int step = 0; step < steps; ++step)
      effect.palette.cycler.step();
  }
};

/** @brief Direct access to a composed effect's parameters and preset transition.
 * @tparam Effect Composed effect type. */
template <typename Effect> struct ComposedWhiteBox {
  using FX = Effect;         ///< Effect type under test.
  using Params = FX::Params; ///< Live parameter block type.

  /// Capacity of the effect's parameter registry.
  static constexpr size_t PARAM_CAPACITY = FX::PARAM_CAPACITY;

  /** @brief Reads the live parameter storage.
   * @param effect Effect to inspect.
   * @return Live parameter block. */
  static const Params &params(const FX &effect) { return effect.params; }
  /** @brief Queries whether the preset transition is active.
   * @param effect Effect to inspect.
   * @return True during the transition. */
  static bool transition_active(const FX &effect) {
    return effect.transition.active;
  }
  /** @brief Requests the next preset.
   * @param effect Effect whose preset is advanced.
   * @return True if a transition was accepted. */
  static bool advance_preset(FX &effect) { return effect.advance_preset(); }
  /** @brief Advances the preset transition at the supplied progress.
   * @param effect Effect with the active transition.
   * @param progress Interpolation fraction. */
  static void drive_transition(FX &effect, float progress) {
    effect.run_transition(progress);
  }
};

/** @brief Checks the first preset transition against an interpolation oracle.
 * @tparam FX Composed effect type.
 * @tparam Value Parameter projection type.
 * @tparam Interpolate Interpolation oracle type.
 * @param value Extracts the tested value from a parameter block.
 * @param interpolate Computes the expected value from endpoints and progress. */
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
