/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */

/**
 * @file pov_sync_content.h
 * @brief Layer 3 of the Phantasm sync design (spec §6): the index-beacon
 *        codec and the per-board content tracker that the epoch and beacon
 *        paths both drive.
 */
#pragma once

#include "hardware/pov_sync_protocol.h"
#include "core/math/fast_math.h"
#include "core/math/math_constants.h"

#include <cstdint>

namespace pov {
namespace sync {

/**
 * Synchronized fade-through-clear envelope for one displayed column.
 * @param rev_in_effect Revolutions elapsed in the current effect.
 * @param effect_revolutions Effect length in revolutions.
 * @param column Flywheel rotation column (arm A's canvas column).
 * @param width Canvas width in columns.
 * @param fade_revolutions Fade-in and fade-out length in revolutions; 0
 *        disables the envelope.
 * @return Brightness multiplier in [0, 1]: eased up over the first
 *         @p fade_revolutions, down over the last.
 */
inline float effect_output_envelope(uint32_t rev_in_effect,
                                    uint32_t effect_revolutions, int32_t column,
                                    int32_t width,
                                    uint32_t fade_revolutions = 2) {
  if (fade_revolutions == 0 || width <= 0 || column < 0)
    return 1.0f;

  const uint64_t fade_columns = static_cast<uint64_t>(fade_revolutions) * width;
  uint64_t elapsed_columns = 0;
  bool fading_out = false;
  if (rev_in_effect < fade_revolutions) {
    elapsed_columns = static_cast<uint64_t>(rev_in_effect) * width + column;
  } else if (effect_revolutions > fade_revolutions &&
             rev_in_effect >= effect_revolutions - fade_revolutions) {
    if (rev_in_effect >= effect_revolutions)
      return 0.0f;
    elapsed_columns =
        static_cast<uint64_t>(rev_in_effect -
                              (effect_revolutions - fade_revolutions)) *
            width +
        column;
    fading_out = true;
  } else {
    return 1.0f;
  }

  if (elapsed_columns == 0)
    return fading_out ? 1.0f : 0.0f;
  if (elapsed_columns >= fade_columns)
    return fading_out ? 0.0f : 1.0f;
  const float progress =
      static_cast<float>(elapsed_columns) / static_cast<float>(fade_columns);
  const float eased = hs::clamp(
      0.5f - 0.5f * math::fast_cosf(math::PI_F * progress), 0.0f, 1.0f);
  return fading_out ? 1.0f - eased : eased;
}

// ── Layer 3: beacon codec (spec §6.4) ───────────────────────────────────────

/**
 * @brief Decoded index beacon: absolute effect index + revolution count
 * (mod 64).
 */
struct BeaconFrame {
  int32_t effect_index = 0; /**< Effect index, 0–63. */
  uint32_t rev_count = 0;   /**< Revolution within the effect, mod 64. */
};

/**
 * @brief Encodes a beacon as five base-8 digits.
 * @param effect_index Effect index (low 6 bits used).
 * @param rev_count Revolution count (low 6 bits used).
 * @param out Out: five digits [index_hi, index_lo, rev_hi, rev_lo, checksum].
 * @details Each digit is transmitted as a burst of (digit+1) pulses.
 */
constexpr void encode_beacon_digits(int32_t effect_index, uint32_t rev_count,
                                    uint8_t out[BEACON_DIGITS]) {
  const uint32_t idx = static_cast<uint32_t>(effect_index) & BEACON_FIELD_MASK;
  const uint32_t rev = rev_count & BEACON_FIELD_MASK;
  out[0] = static_cast<uint8_t>(idx >> 3);
  out[1] = static_cast<uint8_t>(idx & BEACON_MAX_DIGIT);
  out[2] = static_cast<uint8_t>(rev >> 3);
  out[3] = static_cast<uint8_t>(rev & BEACON_MAX_DIGIT);
  out[4] = out[0] ^ out[1] ^ out[2] ^ out[3];
}

/**
 * @brief Smallest signed revolution slip that maps @p current's 6-bit residue
 * onto a beacon's @p beacon_rev_count (spec §6.4 rev cross-check).
 * @param beacon_rev_count The beacon's rev_count digit pair (0–63).
 * @param current The board's current rev_in_effect (any magnitude).
 * @return A delta in [-32, 31]. The `+96 %64 -32` fold resolves the 63↔0 mod-64
 * seam, so a small slip across the wrap reads as a small *signed* delta (e.g.
 * current residue 62 vs beacon 0 → +2) rather than a ~64-rev jump. Slips of
 * magnitude ≥ 32 are aliased by the mod-64 (the protocol guarantees agreement
 * within 32 revs), so the caller treats them as the nearest-residue correction.
 */
constexpr int32_t beacon_rev_resync_delta(uint32_t beacon_rev_count,
                                          uint32_t current) {
  constexpr int32_t MODULUS = static_cast<int32_t>(BEACON_FIELD_MASK + 1);
  return ((static_cast<int32_t>(beacon_rev_count & BEACON_FIELD_MASK) -
           static_cast<int32_t>(current & BEACON_FIELD_MASK) +
           3 * (MODULUS / 2)) %
          MODULUS) -
         MODULUS / 2;
}

/**
 * @brief Assembles data bursts into beacon frames. Integrity by rejection
 * (spec §6.4): any out-of-range digit, stale partial frame, or checksum
 * mismatch drops the whole frame — later beacons can supply a replacement.
 */
class BeaconParser {
public:
  /**
   * @brief Feed one data burst into the frame assembler.
   * @param s The data burst.
   * @param cfg Protocol configuration.
   * @param out Out: the parsed frame, valid only when the return is true.
   * @param rejected Out: set when a frame (not merely a digit) was discarded.
   * @return True when a complete, checksum-valid frame was parsed into @p out.
   */
  bool feed(const BurstSnapshot &s, const Config &cfg, BeaconFrame *out,
            bool *rejected) {
    *rejected = false;
    if (n > 0 && (s.first_cycles - last_first_cycles) >
                     cfg.interdigit_timeout_cycles()) {
      n = 0; // stale partial frame: a new frame may start with this burst
      *rejected = true;
    }
    if (s.count < 1 || s.count > BEACON_MAX_DIGIT + 1) {
      if (n > 0)
        *rejected = true;
      n = 0;
      return false;
    }
    last_first_cycles = s.first_cycles;
    digits[n++] = static_cast<uint8_t>(s.count - 1);
    if (n < BEACON_DIGITS)
      return false;
    n = 0;
    if ((digits[0] ^ digits[1] ^ digits[2] ^ digits[3]) != digits[4]) {
      *rejected = true;
      return false;
    }
    out->effect_index = digits[0] * (BEACON_MAX_DIGIT + 1) + digits[1];
    out->rev_count =
        static_cast<uint32_t>(digits[2]) * (BEACON_MAX_DIGIT + 1u) + digits[3];
    return true;
  }

  /**
   * @brief Discards any partial frame in progress.
   */
  void reset() { n = 0; }
  /**
   * @brief Digits buffered in the partial frame under assembly.
   * @return Digit count, in [0, 5).
   */
  int32_t digit_count() const { return n; }

private:
  int32_t n = 0;
  uint8_t digits[BEACON_DIGITS] = {};
  uint32_t last_first_cycles = 0;
};

// ── Layer 3: content tracker (spec §6.1, §6.3) ──────────────────────────────

/**
 * @brief Per-board content state: which effect, which revolution, and the
 * deadline-scheduled epoch commit. Owned by the flywheel ISR via SyncBoard.
 */
struct ContentTracker {
  bool identity_known =
      false; /**< False until the master is seeded or a beacon supplies the index. */
  int32_t effect_index = 0; /**< Currently displayed effect index. */
  /**
   * @brief ZERO crossings since effect start.
   * @details For a beacon-joined board this starts from the beacon's mod-64
   * value: congruent, not absolute.
   */
  uint32_t rev_in_effect = 0;
  bool commit_pending = false;       /**< An epoch commit is scheduled. */
  uint32_t commit_in_revs = 0;       /**< ZERO crossings remaining until the
                                         scheduled commit boundary, with j already
                                        subtracted for the repeat this board
                                        heard (NOT the announce-phase length). */
  uint32_t refractory_revs_left = 0; /**< EPOCH dedup window (spec §6.1). */

  /**
   * @brief Accepts an EPOCH symbol and may open a commit window.
   * @param cfg Protocol configuration.
   * @return True if it opened a commit window (false inside the refractory
   * window — the §6.3 redundancy repeats land here).
   * @details The commit boundary is B + R + K, where B is the primary copy's
   * boundary (R = epoch_repeats, K = commit_revs). The copy index j
   * (0 = primary) is inferred from rev_in_effect, already incremented for the
   * symbol's boundary, so any copy counts down to the same boundary (§6.3.1).
   * The six-bit residue also identifies j for a beacon-joined board whose
   * revolution count is congruent modulo 64.
   */
  bool on_epoch_symbol(const Config &cfg) {
    if (refractory_revs_left > 0)
      return false;
    const uint32_t effect_revolutions =
        cfg.revolutions_for_effect(effect_index);
    uint32_t j = 0;
    const uint32_t into_train =
        (rev_in_effect - effect_revolutions) & BEACON_FIELD_MASK;
    if (into_train <= static_cast<uint32_t>(cfg.epoch_repeats))
      j = into_train;
    commit_pending = true;
    commit_in_revs =
        cfg.commit_revs + static_cast<uint32_t>(cfg.epoch_repeats) - j;
    refractory_revs_left = cfg.refractory_revs;
    return true;
  }

  /**
   * @brief Whether the construction window opens at this crossing/accept.
   * @param cfg Protocol configuration.
   * @return True at the single crossing/accept where the construction window —
   * the last K revolutions before the commit boundary — opens.
   * @details Fires exactly once per window. The visible blackout spans R+K
   * revolutions; the fail-dark construction window spans K.
   */
  bool construction_opens(const Config &cfg) const {
    return commit_pending && commit_in_revs == cfg.commit_revs;
  }

  /**
   * @brief Whether the board is in the construction window.
   * @param cfg Protocol configuration.
   * @return True throughout the construction window (fail-dark, spec §6.1).
   */
  bool constructing(const Config &cfg) const {
    return commit_pending && commit_in_revs <= cfg.commit_revs;
  }

  /**
   * @brief Output envelope, zero from the first accepted epoch until commit.
   * @param cfg Protocol configuration.
   * @param column Flywheel rotation column (arm A's canvas column).
   * @param width Canvas width, in columns.
   * @return Scale in [0, 1].
   * @details Zero while commit_pending, announce phase included. A
   * beacon-joined board on an effect longer than 64 revolutions steps to black
   * at its first accepted epoch instead of fading.
   */
  float output_envelope(const Config &cfg, int32_t column,
                        int32_t width) const {
    if (commit_pending)
      return 0.0f;
    return effect_output_envelope(
        rev_in_effect, cfg.revolutions_for_effect(effect_index), column, width);
  }

  /**
   * @brief Next effect's roster index.
   * @param cfg Protocol configuration.
   * @return The following index, wrapped to the roster.
   */
  int32_t next_index(const Config &cfg) const {
    return (effect_index + 1) % cfg.effect_count;
  }

  /**
   * @brief Advances revolution bookkeeping on a ZERO boundary flip.
   * @param cfg Protocol configuration.
   * @return True when the commit deadline is reached — the board must swap to
   * the (already constructed) next effect at exactly this boundary.
   */
  bool on_zero_crossing(const Config &cfg) {
    ++rev_in_effect;
    if (refractory_revs_left > 0)
      --refractory_revs_left;
    if (commit_pending && --commit_in_revs == 0) {
      commit_pending = false;
      effect_index = next_index(cfg);
      rev_in_effect = 0;
      return true;
    }
    return false;
  }
};

} // namespace sync
} // namespace pov
