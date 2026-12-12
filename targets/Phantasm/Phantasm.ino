/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */

/**
 * @file Phantasm.ino
 * @brief Phantasm — Multi-Teensy segmented POV display (288×144).
 *
 * Target: 4× Teensy 4.0 by default; 8× with PHANTASM_NUM_SEGMENTS=8
 * Total physical LEDs: 288 (72 per default segment, 144 per arm)
 * Virtual canvas: 288×144
 *
 * Each Teensy reads its hardware ID at boot (pins 21–23 as required) to
 * determine which segment of the LED strip it owns. Segment 0 is the sync
 * master; all boards switch effects in lockstep
 * (docs/specs/phantasm_frame_sync_spec.md).
 *
 * Hardware ID assignment is active-low (ground to set). IDs [0, N/2) map
 * arm A; IDs [N/2, N) map arm B. ID 0 has all straps open and is the master.
 */

#include <type_traits>
#include "targets/Phantasm/phantasm_target.h"
#include "targets/Phantasm/phantasm_playlist.h"

FLASHMEM void setup();
void loop();

namespace {
// Generated from the Phantasm playlist roster; table order is identical on
// every board (spec §6.1).
/** @brief One constructor per show row. */
const POV::EffectFactory EFFECT_FACTORIES[] = {
#define HS_PHANTASM_ROW(name, duration_seconds)                                \
  &construct_effect<name<CANVAS_W, CANVAS_H>>,
#include "targets/Phantasm/phantasm_playlist_rows.h"
};

/**
 * @brief Converts a show duration to whole revolutions.
 * @tparam Seconds Positive integral duration in seconds.
 * @return Revolution count representable by the show configuration.
 */
template <auto Seconds> consteval uint32_t show_revolutions() {
  constexpr uint64_t REVS_PER_SECOND = RPM / 60;
  static_assert(std::is_integral_v<decltype(Seconds)> && Seconds > 0);
  static_assert(Seconds <= UINT32_MAX / REVS_PER_SECOND);
  return static_cast<uint32_t>(Seconds * REVS_PER_SECOND);
}

/** @brief Each show row's duration in revolutions at RPM. */
constexpr uint32_t EFFECT_REVOLUTIONS[] = {
#define HS_PHANTASM_ROW(name, duration_seconds)                                \
  show_revolutions<duration_seconds>(),
#include "targets/Phantasm/phantasm_playlist_rows.h"
};

constexpr auto &EFFECT_SEEDS = HS_PHANTASM_EFFECT_SEEDS<CANVAS_W, CANVAS_H>;

static_assert(RPM % 60 == 0,
              "Phantasm show durations require whole revolutions per second");
static_assert(std::size(EFFECT_FACTORIES) == std::size(EFFECT_REVOLUTIONS));
static_assert(std::size(EFFECT_FACTORIES) == std::size(EFFECT_SEEDS));

// The boot check validates F_CPU_ACTUAL; this check uses the nominal F_CPU.
static_assert(phantasm_show_config(EFFECT_REVOLUTIONS).valid() == nullptr,
              "Phantasm pov::sync::Config invariants violated");
} // namespace

/** @brief Parks the sync output, brings up serial, then starts the driver. */
FLASHMEM void setup() {
  POV::park_sync_out();
  boot_serial();
  log_reset_cause();
  POV::begin();
}

/** @brief Runs the show; never returns. */
void loop() {
  POV::run_show(EFFECT_FACTORIES, &EFFECT_REVOLUTIONS, &EFFECT_SEEDS);
}
