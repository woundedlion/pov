/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file palette_wipe.h
 * @brief Palette snapshot transitions and their rebake window.
 */

#include "core/color/generative_palette.h"
#include "core/color/baked_palette.h"

/**
 * @brief One palette cross-fade: the snapshots a ColorWipe interpolates and
 *        the rebake window that follows it.
 * @details The snapshots must outlive the wipe — a ColorWipe holds references
 * to them — so a caller whose rollover can fire mid-wipe gates on in_flight().
 */
struct PaletteWipe {
  GenerativePalette::Snapshot start;  /**< Current wipe's start. */
  GenerativePalette::Snapshot target; /**< Current wipe's target. */
  int frames_remaining =
      0; /**< Frames left to rebake the LUT for the in-flight wipe. */
  bool pending = false; /**< Armed this frame; it first steps next frame. */

  /**
   * @brief True while an armed wipe still has rebake frames left.
   * @return Whether rebake frames remain.
   */
  bool in_flight() const { return frames_remaining > 0; }

  /** @return Whether the next step rebakes the palette. */
  bool rebakes_this_step() const { return !pending && in_flight(); }

  /**
   * @brief Captures the cross-fade endpoints and opens the rebake window.
   * @param from Palette the wipe starts from.
   * @param to Snapshot the wipe lands on.
   * @param frames Cross-fade duration, in frames.
   * @note Arms the state only; the caller schedules the ColorWipe over
   *       `start` and `target`.
   */
  void arm(const GenerativePalette &from, const GenerativePalette::Snapshot &to,
           int frames) {
    start = from.snapshot();
    target = to;
    frames_remaining = frames;
    pending = true;
  }

  /**
   * @brief Steps one frame of the rebake window.
   * @details A ColorWipe first advances on the frame after arming.
   * @tparam Source Palette type exposing Color4 get(float) const.
   * @param baked LUT rebaked from the wipe-mutated source.
   * @param source Palette mutated in place by the in-flight ColorWipe.
   */
  template <typename Source>
  void step(BakedPaletteStorage &baked, const Source &source) {
    if (pending) {
      pending = false;
    } else if (in_flight()) {
      baked.rebake(source);
      --frames_remaining;
    }
  }

  /**
   * @brief Advances the wipe, retaining the previous LUT for timed sampling.
   * @tparam Source Palette type exposing Color4 get(float) const.
   * @param baked Current LUT.
   * @param source Palette mutated by the in-flight ColorWipe.
   * @param drawn Separate baked storage for the previous LUT.
   * @param timed Whether columns interpolate between frames.
   * @return Whether this step captured the previous LUT.
   */
  template <typename Source>
  bool step(BakedPaletteStorage &baked, const Source &source,
            BakedPaletteStorage &drawn, bool timed) {
    const bool moves = timed && rebakes_this_step();
    if (moves)
      drawn.rebake_copy(baked);
    step(baked, source);
    return moves;
  }
};
