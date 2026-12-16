/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file preset_departure.h
 * @brief Automatic preset departure policies. */

#include <cstdint>
#include <variant>
#include "core/engine/concepts.h"
#include "core/math/easing.h"

namespace Segue {
/**
 * @brief Preset-transition policies: how ChoreographedEffect carries an
 * AUTOMATIC preset change onto its target parameter set.
 * @details Each preset names the policy it departs by (PresetEntry::segue),
 * whichever preset comes next. MANUAL and SYNCHRONIZED changes always snap.
 */
namespace Preset {

/** @brief Departure: adopt the next preset immediately; no transition state. */
struct Snap {};

/**
 * @brief Departure: parameter-space crossfade. ChoreographedEffect drives
 * the BLEND_PARAMS hook from the departing to the next set, defaulting to
 * described-field interpolation.
 */
struct Lerp {
  uint16_t frames = 0; /**< Frames the parameter crossfade spans. */
  EasingFn easing =
      math::ease_linear; /**< Easing applied to the blend progress. */
};

/**
 * @brief Departure: dims the departing preset, adopts the next at the first
 * progress sample >= 0.5, then brightens it back to full.
 * @details Even positive frame counts sample the zero-opacity midpoint; odd
 * counts skip it. ChoreographedEffect feeds opacity to
 * the PRESET_OPACITY hook; the fade holds full opacity while paused.
 */
struct Fade {
  uint16_t frames =
      0; /**< Dim/brighten duration; zero selects an immediate snap. */
  EasingFn easing = math::ease_linear; ///< Easing applied to fade progress.
};

/** @brief Compresses screen latitude to the equator, swaps presets at the
 * midpoint and expands the incoming image. */
struct Collapse {
  uint16_t frames = 0; ///< Total duration in frames, or zero to snap.
  EasingFn easing = math::ease_linear; ///< Easing applied to collapse progress.
};

/** @brief How a preset departs: the policy of the automatic transition that
 * leaves it. */
using Departure = std::variant<Snap, Lerp, Fade, Collapse>;

/** @brief Easing applied to transition progress.
 *  @param departure Preset transition policy.
 *  @return The selected curve, or linear for a snap. */
constexpr EasingFn easing(const Departure &departure) {
  if (const auto *lerp = std::get_if<Lerp>(&departure))
    return lerp->easing;
  if (const auto *fade = std::get_if<Fade>(&departure))
    return fade->easing;
  if (const auto *collapse = std::get_if<Collapse>(&departure))
    return collapse->easing;
  return math::ease_linear;
}

/** @brief Frames a departure spans; zero for Snap.
 *  @param departure Departure policy to measure.
 *  @return Duration in frames. */
constexpr uint16_t frames(const Departure &departure) {
  if (const auto *lerp = std::get_if<Lerp>(&departure))
    return lerp->frames;
  if (const auto *fade = std::get_if<Fade>(&departure))
    return fade->frames;
  if (const auto *collapse = std::get_if<Collapse>(&departure))
    return collapse->frames;
  return 0;
}

} // namespace Preset
} // namespace Segue
