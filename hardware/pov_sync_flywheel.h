/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */

/**
 * @file pov_sync_flywheel.h
 * @brief Layer 1 of the Phantasm sync design (spec §4): the per-board
 *        position-from-time flywheel and its snap discipline.
 */
#pragma once

#include "hardware/pov_sync_protocol.h"

#include <cstdint>

#include "core/math/periodic.h"
#include "core/platform/platform.h"

namespace pov {
namespace sync {

// ── Layer 1: the flywheel timebase (spec §4) ────────────────────────────────

/**
 * @brief Flywheel lock state: ACQUIRE (hunting) or LOCKED (disciplined).
 */
enum class LockState : uint8_t { ACQUIRE, LOCKED };

/**
 * @brief A locally-crossed boundary, reported by Flywheel::fold().
 */
struct Crossing {
  bool crossed = false;               /**< True if a boundary was crossed. */
  Boundary boundary = Boundary::NONE; /**< Which boundary was crossed. */
  uint32_t at_cycles = 0; /**< The exact (timebase) instant of the boundary. */
};

/**
 * @brief Position-from-time column generator with snap discipline.
 *
 * Position derives from the free-running clock (spec §4.1):
 *
 *   x = (x_boundary + (now − epoch_cycles)·(W/2) / cycles_per_half_rev) mod W
 *
 * using a cached fixed-point reciprocal. `epoch_cycles` is folded forward by
 * exactly cycles_per_half_rev at every locally-crossed boundary (the rebase rule); a
 * full unattended counter wrap loses revolution history. A snap re-bases the
 * epoch to a symbol's first-edge timestamp, so late classification still
 * yields the time-correct column (spec §5.2).
 */
class Flywheel {
public:
  /**
   * @brief Constructs a flywheel from protocol config.
   * @param cfg Protocol configuration.
   */
  explicit Flywheel(const Config &cfg)
      : period(cfg.cycles_per_half_rev), w(cfg.W), gate_cols(cfg.gate_cols),
        reject_fallback(cfg.reject_fallback) {
    set_cycles_per_half_rev(period);
  }

  /**
   * @brief Boot seeding (spec §8.5): epoch = now, boundary ZERO, ACQUIRE.
   * @param now Current timestamp, in cycles.
   */
  void seed(uint32_t now) {
    epoch_cycles = now;
    boundary = Boundary::ZERO;
    lock_state = LockState::ACQUIRE;
    consecutive_rejects = 0;
  }

  /**
   * @brief Forces the flywheel LOCKED.
   * @details For the master, which is the reference (spec §2).
   */
  void force_lock() { lock_state = LockState::LOCKED; }

  /**
   * @brief Current column at a given time.
   * @param at Timestamp to evaluate, in cycles.
   * @param fractional Optional indication that the exact phase lies beyond the column start.
   * @return Column index in [0, W).
   * @details Signed-safe for timestamps up to ±16 half-revolutions around the
   * epoch (±1.0 s at 480 RPM); snap evaluation may look slightly into the past.
   */
  int32_t position(uint32_t at, bool *fractional = nullptr) const {
    const uint32_t elapsed = at - epoch_cycles; // modular
    // `at` must lie within MIN_SAFE_HALF_REVS half-revs either side of the
    // epoch. Test the unsigned magnitude: a forward elapsed past the window
    // wraps to a small-negative int32 that slips under a signed bound.
    HS_AUDIT_CHECK(
        (elapsed < static_cast<uint32_t>(MIN_SAFE_HALF_REVS) * period ||
         elapsed >= 0u - static_cast<uint32_t>(MIN_SAFE_HALF_REVS) * period),
        "Flywheel::position: timestamp outside the signed-safe coast window");
    const uint32_t HALF_W = static_cast<uint32_t>(w / 2);
    const uint32_t U = elapsed + MIN_SAFE_HALF_REVS * period;
    uint32_t q =
        static_cast<uint32_t>((static_cast<uint64_t>(U) * reciprocal) >> 32);
    // The modular subtraction preserves the remainder even when both products wrap.
    const uint32_t rem = U * HALF_W - q * period;
    if (rem >= period)
      ++q;
    if (fractional)
      *fractional = rem != 0 && rem != period;
    const int32_t cols = static_cast<int32_t>(q - MIN_SAFE_HALF_REVS * HALF_W);
    return math::wrap_positive(boundary_column(boundary, w) + cols, w);
  }

  /**
   * @brief Tests the continuous phase against either boundary gate.
   * @param at Edge timestamp in cycles.
   * @return True within the inclusive gate of ZERO or HALF.
   */
  bool near_boundary(uint32_t at) const {
    return correction(at, nullptr) <= gate_cols;
  }

  /**
   * @brief The rebase rule: fold the epoch forward by one half-rev if a
   * boundary has been passed.
   * @param now Current timestamp, in cycles.
   * @return A Crossing; crossed=false when no boundary was passed.
   * @details Call in a loop until it returns crossed=false; a long coast
   * yields several crossings, each at its exact instant.
   */
  Crossing fold(uint32_t now) {
    const int32_t delta = static_cast<int32_t>(now - epoch_cycles);
    if (delta < 0 || static_cast<uint32_t>(delta) < period)
      return {};
    epoch_cycles += period;
    boundary = opposite(boundary);
    return {true, boundary, epoch_cycles};
  }

  /**
   * @brief Whether fold() has stopped being able to report crossings.
   * @param now Current timestamp, in cycles.
   * @return True when the modular elapsed cycles are in [2^31, 2^32).
   * @details fold() interprets that difference as negative and reports no
   * crossing. A full counter wrap loses the elapsed revolution history.
   */
  bool fold_stalled(uint32_t now) const {
    return static_cast<int32_t>(now - epoch_cycles) < 0;
  }

  /**
   * @brief Outcome of a snap attempt.
   */
  enum class SnapOutcome : uint8_t { ACCEPTED, REJECTED, REJECTED_FELL_BACK };

  /**
   * @brief Acceptance gate + re-base (spec §4.2, §5.3).
   * @param b Boundary the incoming symbol marks.
   * @param edge_cycles First-edge timestamp to re-base onto, in cycles.
   * @param error_cols Out: implied correction distance, in columns (may be
   * null).
   * @return ACCEPTED, REJECTED, or REJECTED_FELL_BACK.
   * @details LOCKED: accept only if the implied correction is ≤ G columns;
   * since G < W/4 this also checks boundary identity. reject_fallback
   * consecutive rejections fall back to ACQUIRE. ACQUIRE: hard snap, no gate.
   */
  SnapOutcome snap(Boundary b, uint32_t edge_cycles, int32_t *error_cols) {
    const int32_t err = correction(edge_cycles, &b);
    if (error_cols)
      *error_cols = err;
    if (lock_state == LockState::LOCKED && err > gate_cols) {
      return note_rejection() ? SnapOutcome::REJECTED_FELL_BACK
                              : SnapOutcome::REJECTED;
    }
    epoch_cycles = edge_cycles;
    boundary = b;
    lock_state = LockState::LOCKED;
    consecutive_rejects = 0;
    return SnapOutcome::ACCEPTED;
  }

  /**
   * @brief Count one implausible-symbol rejection toward the ACQUIRE fallback.
   * @return True when reject_fallback consecutive rejections concluded this
   * board's own timebase — not the wire — is at fault.
   * @details No-op outside LOCKED (spec §5.3).
   */
  bool note_rejection() {
    if (lock_state != LockState::LOCKED)
      return false;
    if (++consecutive_rejects >= reject_fallback) {
      lock_state = LockState::ACQUIRE;
      consecutive_rejects = 0;
      return true;
    }
    return false;
  }

  /**
   * @brief Current lock state.
   * @return ACQUIRE or LOCKED.
   */
  LockState lock() const { return lock_state; }
  /**
   * @brief Boundary identity at the current epoch.
   * @return The boundary at epoch_cycles.
   */
  Boundary current_boundary() const { return boundary; }
  /**
   * @brief Cycles remaining until the next boundary.
   * @param now Current timestamp, in cycles.
   * @return Signed cycles from @p now to the boundary one half-rev past the
   * epoch; negative once that boundary has passed (before fold() re-bases).
   */
  int32_t cycles_to_next_boundary(uint32_t now) const {
    return static_cast<int32_t>(epoch_cycles + period - now);
  }
  /**
   * @brief §4.3 frequency trim hook.
   * @param c New half-rev period, in cycles.
   */
  void set_cycles_per_half_rev(uint32_t c) {
    check_period(c);
    period = c;
    reciprocal =
        static_cast<uint32_t>((static_cast<uint64_t>(w / 2) << 32) / c);
  }

private:
  /**
   * @brief Rounds the continuous circular correction up to whole columns.
   * @param at Edge timestamp in cycles.
   * @param target Requested boundary, or nullptr for the nearest one.
   * @return Magnitude of the correction in columns.
   */
  int32_t correction(uint32_t at, const Boundary *target) const {
    bool fractional;
    const int32_t pos = position(at, &fractional);
    const int32_t half = w / 2;
    const int32_t to_half = pos < half ? half - pos : pos - half + fractional;
    const int32_t to_zero = pos < half ? pos + fractional : w - pos;
    if (target)
      return *target == Boundary::ZERO ? to_zero : to_half;
    return to_zero < to_half ? to_zero : to_half;
  }

  /**
   * @brief Traps a half-rev period position()'s arithmetic cannot carry.
   * @param p Candidate cycles_per_half_rev.
   * @details Valid range is (W/2, INT32_MAX / MIN_SAFE_HALF_REVS].
   */
  void check_period(uint32_t p) const {
    HS_CHECK(p > static_cast<uint32_t>(w / 2) &&
                 p <= static_cast<uint32_t>(INT32_MAX) / MIN_SAFE_HALF_REVS,
             "Flywheel: cycles_per_half_rev outside the range position()'s "
             "int32 elapsed window holds for MIN_SAFE_HALF_REVS of coast");
  }

  uint32_t period; /**< cycles_per_half_rev (optionally trimmed). */
  uint32_t reciprocal;
  int32_t w;
  int32_t gate_cols;
  int32_t reject_fallback;
  uint32_t epoch_cycles = 0;
  Boundary boundary = Boundary::ZERO; /**< Column identity at epoch_cycles. */
  LockState lock_state = LockState::ACQUIRE;
  int32_t consecutive_rejects = 0;
};

} // namespace sync
} // namespace pov
