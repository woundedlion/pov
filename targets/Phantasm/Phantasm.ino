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

/** @brief Boot selection sent over USB by the profiling runner. */
struct ProfileSelection {
  int first_effect = 0; ///< Initial playlist row.
  int segment = -1;     ///< Hardware straps or standalone segment override.
  bool active = false;  ///< Frame telemetry requested.
};

ProfileSelection profiling;

/**
 * @brief Waits for a profile selection while a USB host is attached.
 * @return Selection from `P` + two row digits + segment digit or `m` + LF, or
 * the default selection.
 */
HS_FLASH_MEMBER ProfileSelection read_profile_selection() {
  if (usb_configuration == 0)
    return {};
  char line[4]{};
  size_t length = 0;
  const auto started = millis();
  while (millis() - started < 1500) {
    const int byte = Serial.read();
    if (byte < 0) {
      delay(1);
      continue;
    }
    if (byte != '\n') {
      if (length < sizeof(line))
        line[length] = static_cast<char>(byte);
      if (length <= sizeof(line))
        ++length;
      continue;
    }
    const int effect = (line[1] - '0') * 10 + (line[2] - '0');
    const int segment = line[3] - '0';
    if (length == sizeof(line) && line[0] == 'P' && line[1] >= '0' &&
        line[1] <= '9' && line[2] >= '0' && line[2] <= '9' &&
        effect < int(std::size(EFFECT_FACTORIES)) &&
        (line[3] == 'm' || (segment >= 0 && segment < NUM_SEGMENTS)))
      return {effect, line[3] == 'm' ? -1 : segment, true};
    length = 0;
  }
  return {};
}
} // namespace

/** @brief Parks the sync output, brings up serial, then starts the driver. */
FLASHMEM void setup() {
  POV::park_sync_out();
  boot_serial();
  profiling = read_profile_selection();
  if (profiling.active)
    hs::configure_debug_telemetry(true);
  log_reset_cause();
  POV::begin(profiling.segment);
  if (profiling.active) {
    // no death case: Arduino-only profile startup.
    HS_CHECK(profiling.segment >= 0 || POV::segment_index() == 0,
             "synchronized profiling requires segment 0");
    hs::log("profile selected index=%d segment=%d role=%s rows=%u rpm=%d",
            profiling.first_effect, POV::segment_index(),
            profiling.segment >= 0 ? "standalone" : "synchronized",
            static_cast<unsigned>(std::size(EFFECT_FACTORIES)), RPM);
  }
}

/** @brief Runs the show; never returns. */
void loop() {
#ifdef HS_RENDER_HASH_PROBE
  POV::run_render_hash_probe(EFFECT_FACTORIES, &EFFECT_SEEDS);
#else
  POV::run_show(EFFECT_FACTORIES, &EFFECT_REVOLUTIONS, &EFFECT_SEEDS,
                profiling.segment >= 0, profiling.first_effect);
#endif
}
