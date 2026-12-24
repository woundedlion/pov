/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/**
 * @file preset_host.h
 * @brief PresetHost: tracks an effect's current preset and handles preset
 *        selection.
 */

#include "core/control/param_host.h"
#include "core/platform/platform.h"
#include <cstddef>
#include <cstdint>

/**
 * @brief Current preset index and preset selection for an effect.
 * @details configure_presets() sets the preset count. Every MANUAL,
 * SYNCHRONIZED and AUTOMATIC change goes through apply_preset(), which may
 * refuse it; a RESTORED change (a cancelled departure) is reported only
 * through preset_changed(). Manual selection pauses preset advancement;
 * advance_preset() does not.
 */
class PresetHost : public ParamHost {
public:
  /**
   * @brief Number of presets exposed for manual navigation.
   * @return Preset count.
   */
  size_t getPresetCount() const { return preset_count; }
  /**
   * @brief Index of the preset currently displayed.
   * @return Displayed preset index.
   */
  size_t getPresetIndex() const { return displayed_preset_index(); }
  /**
   * @brief Selects a preset and pauses advancement; false if refused.
   * @param index Preset index.
   * @return False when the change was refused.
   */
  bool selectPreset(size_t index) {
    if (!change_preset(index, PresetChangeOrigin::MANUAL))
      return false;
    setAnimationsPaused(true);
    return true;
  }
  /**
   * @brief Selects one preset without changing the preset pause state.
   * @param index Preset index.
   * @return False when the change was refused.
   */
  bool synchronizePreset(size_t index) {
    return preset_count > 0 &&
           ((index == preset_index && index == displayed_preset_index()) ||
            change_preset(index, PresetChangeOrigin::SYNCHRONIZED));
  }
#if defined(__EMSCRIPTEN__) || HS_ENABLE_TEST_HOOKS
  /** @brief Snaps an unpaused parameter blend to its target for capture. */
  virtual void settlePresetBlend() {}
#endif
  /**
   * @brief Selects and pauses the next preset.
   * @return False when the change was refused.
   */
  bool nextPreset() {
    return preset_count > 0 &&
           selectPreset((getPresetIndex() + 1) % preset_count);
  }
  /**
   * @brief Selects and pauses the previous preset.
   * @return False when the change was refused.
   */
  bool previousPreset() {
    return preset_count > 0 &&
           selectPreset((getPresetIndex() + preset_count - 1) % preset_count);
  }

protected:
  ~PresetHost() = default;

  /** @brief What caused a preset change; RESTORED is a timed departure, other
      than a Lerp, cancelled before it adopted its target, returning to the
      preset it was leaving. */
  enum class PresetChangeOrigin : uint8_t {
    AUTOMATIC,
    MANUAL,
    SYNCHRONIZED,
    RESTORED
  };

  /** @brief A preset change passed to preset_changed(), and to apply_preset()
      for every origin except RESTORED. */
  struct PresetChange {
    size_t from;               /**< Previously committed preset index. */
    size_t to;                 /**< Candidate preset index. */
    PresetChangeOrigin origin; /**< Source of the preset change. */
  };

  /**
   * @brief Preset whose parameters currently drive the display.
   * @return Displayed preset index.
   */
  virtual size_t displayed_preset_index() const { return preset_index; }

  /**
   * @brief Sets the preset count; call once with a positive count.
   * @param count Preset count; > 0.
   */
  HS_FLASH_MEMBER void configure_presets(size_t count) {
    HS_CHECK(count > 0, "preset count must be positive: count=%lu",
             static_cast<unsigned long>(count));
    HS_CHECK(preset_count == 0,
             "presets already configured: count=%lu previous=%lu",
             static_cast<unsigned long>(count),
             static_cast<unsigned long>(preset_count));
    preset_count = count;
  }

  /**
   * @brief Moves to the next preset, wrapping, as an AUTOMATIC change.
   * @return False when the change was refused.
   */
  HS_FLASH_MEMBER bool advance_preset() {
    return preset_count > 0 && change_preset((preset_index + 1) % preset_count,
                                             PresetChangeOrigin::AUTOMATIC);
  }

  /**
   * @brief Applies a preset change before the index is updated.
   * @return True to accept the change, false to refuse it.
   * @details A refusal leaves the index unchanged but does not undo anything
   *          this function already did.
   */
  virtual bool apply_preset(const PresetChange &) { return false; }
  /** @brief Runs after a successful preset change has been committed.
   * @details A RESTORED change may be delivered from inside `Timeline::clear()`;
   * it must not add or remove timeline events.
   */
  virtual void preset_changed(const PresetChange &) {}

  /**
   * @brief Offers a change to apply_preset(), commits it, then notifies.
   * @param index Candidate preset index.
   * @param origin Source of the change.
   * @return False if `index` is out of range or apply_preset() refused.
   */
  bool change_preset(size_t index, PresetChangeOrigin origin) {
    if (index >= preset_count)
      return false;
    const PresetChange change{preset_index, index, origin};
    if (!apply_preset(change))
      return false;
    preset_index = index;
    preset_changed(change);
    return true;
  }

#if HS_ENABLE_EFFECT_CONTROL_API
  /**
   * @brief Selects and pauses one authored preset for profiling, then logs it.
   * @param index Authored preset index; traps when out of range.
   * @param authored_count Authored preset count.
   */
  void select_profile_preset(size_t index, size_t authored_count) {
    HS_CHECK(index < authored_count, "profile preset index out of range");
    HS_CHECK(selectPreset(index), "profile preset selection failed");
    hs::log("Profile preset: %u/%u", static_cast<unsigned>(index),
            static_cast<unsigned>(authored_count));
  }
#endif

  size_t preset_count = 0; ///< Configured preset count; 0 until configured.
  size_t preset_index = 0; ///< Committed preset index.
};
