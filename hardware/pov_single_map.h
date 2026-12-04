/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */

/**
 * @file pov_single_map.h
 * @brief Pure strip index and column-cadence arithmetic for the single-board
 *        POV driver.
 *
 * Layout (one Teensy owns the whole S-LED strip; ROWS = S/2 = canvas height):
 *   The strip spans both sides of the ring. Its first half [0, S/2) is the top
 *   arm, physically reversed (LED 0 at the S pole, row S/2-1), and samples canvas
 *   column x; its second half [S/2, S) is the bottom arm, straight, and samples
 *   the opposite half of the image (column (x + W/2) % W). At rotation column x
 *   the two halves together paint exactly the two canvas columns x and
 *   (x + W/2) % W, one LED per (column, row).
 *
 * The strip midpoint, LEDs S/2-1 and S/2, sits at the N pole. The segmented
 * rig (pov::segment_map) wires its top segment the other way, LED 0 at the
 * N pole.
 */
#pragma once

#include <cstdint>
#include "hardware/dma_led_core.h"
#include "hardware/pov_segment_map.h"

namespace pov {

/** @brief Computes the frame index for the next single-board draw.
 * @param can_skip Whether the effect catches up missed windows.
 * @param target Next physical display window, indexed from one.
 * @param current Current effect frame index, zero before the first draw.
 * @return Next scheduled frame. */
constexpr uint32_t next_single_scheduled_frame(bool can_skip, uint64_t target,
                                               uint32_t current) {
  return can_skip ? static_cast<uint32_t>(target) : current + 1;
}

/// FastLED WS2801 data rate, in MHz.
inline constexpr uint32_t FASTLED_CLOCK_MHZ = 6;

/**
 * @brief WS2801 transfer and latch duration for a positive MHz clock.
 * @param leds Number of LEDs on the strip.
 * @param clock_mhz SPI clock in MHz; must be positive.
 * @return Duration in microseconds.
 */
constexpr unsigned long fastled_show_us(int leds, uint32_t clock_mhz) {
  return 1000UL + dma::transfer_us(3UL * leds, clock_mhz * 1000000UL);
}

/**
 * @brief Physical LED index of the top-half strip pixel sampling canvas row y.
 * @param y Canvas row index in [0, S/2).
 * @param S Total LED count on the strip; top half spans LEDs [0, S/2).
 * @return Strip LED index in [0, S/2) sampling row y.
 * @details Top half is wired reversed: row y -> LED S/2-1-y, so y=0 is the last
 *          top-half LED and y=S/2-1 the first.
 */
constexpr int strip_top_led(int y, int S) { return S / 2 - 1 - y; }

/**
 * @brief Physical LED index of the bottom-half strip pixel sampling canvas row y.
 * @param y Canvas row index in [0, S/2).
 * @param S Total LED count on the strip; bottom half spans LEDs [S/2, S).
 * @return Strip LED index in [S/2, S) sampling row y.
 * @details Bottom half is wired straight: row y -> LED S/2 + y.
 */
constexpr int strip_bottom_led(int y, int S) { return S / 2 + y; }

/**
 * @brief Canvas column the bottom half samples at rotation column x.
 * @param x Rotation (top-half) canvas column index in [0, w).
 * @param w Canvas width in columns.
 * @return Opposite-half canvas column (x + w/2) % w in [0, w).
 * @details The bottom half paints the opposite half of the image; the top half
 *          samples column x directly.
 */
constexpr int strip_opposite_col(int x, int w) {
  return segment_x_col(true, x, w);
}

/**
 * @brief Column-sweep timer period, in µs.
 * @param cols_per_min Columns swept per minute: RPM × canvas width.
 * @return Fractional microseconds per column.
 * @pre cols_per_min > 0.
 */
constexpr float column_interval_us(unsigned long cols_per_min) {
  return 60000000.0f / static_cast<float>(cols_per_min);
}

/**
 * @brief What the column ISR does at the end of a column.
 */
struct ColumnStep {
  int next_x;   /**< Rotation column the next ISR entry paints. */
  bool advance; /**< Whether the display buffer advances at that column. */
};

/**
 * @brief Advances the rotation column and reports the half-revolution flip.
 * @param x Rotation column just painted, in [0, w).
 * @param w Canvas width in columns; must be even.
 * @return The next column, and whether a display-buffer advance falls on it.
 * @details The two strip halves sample opposite canvas columns, so a whole
 *          frame is painted every half revolution: the buffer advances at the
 *          two half-revolution boundaries, columns 0 and w/2.
 */
constexpr ColumnStep step_column(int x, int w) {
  const int next_x = (x + 1) % w;
  return {next_x, next_x == 0 || next_x == w / 2};
}

/**
 * @brief Packs and submits one strip column, then advances the display
 *        boundary.
 * @tparam S Strip length in LEDs.
 * @tparam Read Callable `(x, y)` returning a canvas pixel.
 * @tparam Write Callable `(led, pixel)` storing one LED.
 * @tparam Submit Nullary callable that sends the packed strip.
 * @tparam Advance Nullary callable that advances the display buffer.
 * @param x Current canvas column.
 * @param width Canvas width in columns; must be even.
 * @param read Reads a canvas pixel.
 * @param write Writes one LED.
 * @param submit Sends the strip.
 * @param advance Called when the next column is a half-revolution boundary.
 * @return The next column.
 */
template <int S, typename Read, typename Write, typename Submit,
          typename Advance>
__attribute__((always_inline)) inline int
run_single_column(int x, int width, Read read, Write write, Submit submit,
                  Advance advance) {
  const int opposite = strip_opposite_col(x, width);
  for (int y = 0; y < S / 2; ++y) {
    write(strip_top_led(y, S), read(x, y));
    write(strip_bottom_led(y, S), read(opposite, y));
  }
  submit();
  const ColumnStep step = step_column(x, width);
  if (step.advance)
    advance();
  return step.next_x;
}

} // namespace pov
