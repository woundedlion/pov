/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file
 * @brief Timed preset departures for effect resource checks. */

#include "core/animation/preset_departure.h"
#include "core/control/preset_host.h"
#include "tests/test_fixture.h"

#include <array>
#include <cstddef>
#include <variant>

namespace hs_test {

/** @brief Drives automatic transitions without waiting for preset dwell.
 * @tparam EffectT Concrete effect. */
template <typename EffectT> struct DepartingEffect : EffectT {
  /// Whether the effect exposes automatic departures.
  static constexpr bool CHOREOGRAPHED =
      requires { EffectT::preset_departure(size_t{0}); };

  /** @param frame Frame clock for the draw. */
  void draw(int frame) { hs_test::draw_pinned_frame(*this, frame); }

  /** @brief Arms an automatic departure on the next draw.
   * @param index Source preset.
   * @param frame Frame clock for the first draw. */
  void depart(size_t index, int frame) {
    HS_CHECK(this->change_preset(index,
                                 PresetHost::PresetChangeOrigin::SYNCHRONIZED),
             "effect probe preset selection failed: %zu", index);
    if constexpr (CHOREOGRAPHED)
      this->hold_initial_preset(0);
    draw(frame);
    if constexpr (CHOREOGRAPHED) {
      using Base = typename EffectT::ChoreographedEffect;
      if (Segue::Preset::frames(EffectT::preset_departure(index)) > 0)
        HS_CHECK(this->Base::transition.active &&
                     this->Base::transition.from_index == index,
                 "effect probe missed departure from preset %zu", index);
    }
  }

  /** @brief Samples one departure per selected policy.
   * @tparam Steps Frame budget callable.
   * @param frame Next frame clock.
   * @param steps Number of frames to draw after arming, or zero to skip.
   * @return Next unused frame clock. */
  template <typename Steps> int measure_handoffs(int frame, Steps steps) {
    if constexpr (CHOREOGRAPHED) {
      using Base = typename EffectT::ChoreographedEffect;
      if (this->getPresetCount() < 2)
        return frame;
      std::array<bool, std::variant_size_v<Segue::Preset::Departure>>
          measured{};
      for (size_t index = 0; index < this->getPresetCount(); ++index) {
        const auto departure = EffectT::preset_departure(index);
        const int duration = Segue::Preset::frames(departure);
        if (!duration || measured[departure.index()])
          continue;
        const int limit = steps(departure, duration);
        if (!limit)
          continue;
        measured[departure.index()] = true;
        depart(index, frame++);
        for (int step = 0; step < limit && this->Base::transition.active;
             ++step)
          draw(frame++);
        if (limit >= duration)
          HS_CHECK(
              !this->Base::transition.active &&
                  (std::holds_alternative<Segue::Preset::Lerp>(departure) ||
                   this->Base::transition.adopted),
              "effect probe missed handoff from preset %zu", index);
      }
    }
    return frame;
  }
};

} // namespace hs_test
