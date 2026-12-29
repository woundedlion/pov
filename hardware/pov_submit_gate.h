/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */

/**
 * @file pov_submit_gate.h
 * @brief Pure, host-testable LED-submit and sync-pulse decisions for the
 *        POVSegmented ISR.
 *
 * The transport's accept/drop verdict is injected as a bool. Both submit
 * paths (fail-dark black frame and image column) clear their pending state on
 * an accepted submit; a drop retries on later flywheel wakes. A dark wake also
 * abandons a pending column retry, since the black frame overwrites its back
 * buffer.
 * Re-submission needs no repack: an overrun returns before the controller
 * swaps buffers.
 */
#pragma once

#include "hardware/pov_handoff.h"

#include <concepts>
#include <cstdint>
#include <utility>

namespace pov {

/** @brief What one flywheel wake hands to the LED transport. */
enum class SubmitAction : uint8_t {
  NONE,     /**< Nothing to submit this wake. */
  BLACK,    /**< Pack and submit an all-black frame (fail-dark). */
  COLUMN,   /**< Pack and submit the flywheel's canvas column. */
  RESUBMIT, /**< Re-submit the frame an earlier wake had dropped. */
};

/**
 * @brief Per-wake LED-submit decision and its two retry latches.
 * @details ISR-owned: every access is in the flywheel-ISR context.
 */
class SubmitGate {
public:
  /**
   * @brief Chooses this wake's submit.
   * @param dark True when the wake must fail dark: no lock/identity, the epoch
   *        construction window, no live effect, or the effect for this board's
   *        latest build request is not yet live.
   * @param render_column Canvas column the flywheel wants drawn, or < 0 when
   *        this wake repeats an already-rendered column.
   * @return The action to perform, then report back through settle().
   */
  SubmitAction choose(bool dark, int32_t render_column) {
    if (dark) {
      // The black frame overwrites the dropped column's back buffer.
      resubmit_needed = false;
      return black_frame_accepted ? SubmitAction::NONE : SubmitAction::BLACK;
    }
    black_frame_accepted = false;
    if (render_column >= 0)
      return SubmitAction::COLUMN;
    return resubmit_needed ? SubmitAction::RESUBMIT : SubmitAction::NONE;
  }

  /**
   * @brief Records the transport's verdict for the action choose() returned.
   * @param action The action just performed.
   * @param accepted submit_frame()'s return value; ignored for NONE.
   * @return True when the transport accepted a frame.
   */
  bool settle(SubmitAction action, bool accepted) {
    switch (action) {
    case SubmitAction::BLACK:
      black_frame_accepted = accepted;
      return accepted;
    case SubmitAction::COLUMN:
    case SubmitAction::RESUBMIT:
      resubmit_needed = !accepted;
      return accepted;
    case SubmitAction::NONE:
      break;
    }
    return false;
  }

  /**
   * @brief Whether the fail-dark black frame has been accepted.
   * @return True once the black frame is latched.
   */
  bool dark_latched() const { return black_frame_accepted; }
  /**
   * @brief Whether a dropped frame is still awaiting re-submission.
   * @return True while a re-submission is pending.
   */
  bool resubmit_pending() const { return resubmit_needed; }

private:
  bool black_frame_accepted =
      false; /**< Black frame accepted; no repeat needed. */
  bool resubmit_needed =
      false; /**< Back frame dropped on overrun; retry next wake. */
};

/**
 * @brief Width decision for the master's sync pulse on the shared sync wire.
 * @details ISR-owned. A wake that renders a frame drops the pin before it
 *          returns, widening the pulse to the rest of its body (spec §5.2); a
 *          wake that renders nothing holds the pin HIGH across the ISR
 *          boundary and drops it at the head of the next wake.
 */
class SyncPulseGate {
public:
  /**
   * @brief Claims a pulse the previous wake left HIGH.
   * @return True when the caller must drive the sync pin LOW now; the latch is
   *         cleared by the claim.
   */
  bool take_deferred_low() {
    if (!low_pending)
      return false;
    low_pending = false;
    return true;
  }

  /**
   * @brief Ends this wake's pulse, or defers it to the next wake.
   * @param pulse Whether this wake drove the sync pin HIGH.
   * @param did_render Whether the wake's LED work completed, widening the body
   *        enough to carry the pulse.
   * @return True when the caller must drive the sync pin LOW before returning.
   */
  bool settle(bool pulse, bool did_render) {
    if (!pulse)
      return false;
    if (did_render)
      return true;
    low_pending = true;
    return false;
  }

  /**
   * @brief Whether a pulse is being held HIGH across the ISR boundary.
   * @return True while the LOW edge is deferred.
   */
  bool low_deferred() const { return low_pending; }

private:
  bool low_pending = false; /**< Pulse held HIGH; drop it at the next wake. */
};

/**
 * @brief Effect-ownership state machine one wake advances.
 * @tparam T Candidate handoff type.
 * @details Mirrors pov::EffectHandoff.
 */
template <class T>
concept WakeHandoff = requires(T t, const WakeInputs &in) {
  { t.live() } -> std::convertible_to<const void *>;
  { t.apply_wake(in).live } -> std::convertible_to<const void *>;
  { t.apply_wake(in).commit_ok } -> std::convertible_to<bool>;
  { t.apply_wake(in).advance } -> std::convertible_to<bool>;
  { t.apply_wake(in).dark } -> std::convertible_to<bool>;
};

/**
 * @brief Effect pointer type a WakeHandoff hands the ISR.
 * @tparam Handoff Effect ownership state machine.
 */
template <class Handoff>
using WakeEffectPtr = decltype(std::declval<Handoff &>().live());

/**
 * @brief Flywheel tick: claims pending sync input and reports the wake's work.
 * @tparam T Candidate callable. Mirrors pov::sync::TickActions.
 */
template <class T>
concept WakeTick = requires(T t) {
  { t().render_column } -> std::convertible_to<int32_t>;
  { t().dark } -> std::convertible_to<bool>;
  { t().flip } -> std::convertible_to<bool>;
  { t().zero_crossing } -> std::convertible_to<bool>;
  { t().join_boundary } -> std::convertible_to<bool>;
  { t().commit } -> std::convertible_to<bool>;
  { t().pulse } -> std::convertible_to<bool>;
  { t().flip_count } -> std::convertible_to<uint32_t>;
  { t().adoption_flip } -> std::convertible_to<uint32_t>;
};

/**
 * @brief Reads this board's build-request generation.
 * @tparam T Candidate callable.
 */
template <class T>
concept WakeBuildGen = requires(T t) {
  { t() } -> std::convertible_to<uint32_t>;
};

/**
 * @brief Drives the sync pin HIGH or LOW.
 * @tparam T Candidate callable.
 */
template <class T>
concept WakeDriveSync = requires(T t, bool high) { t(high); };

/**
 * @brief Handles a missed epoch-commit deadline.
 * @tparam T Candidate callable.
 */
template <class T>
concept WakeCommitFailure = requires(T t) { t(); };

/**
 * @brief Applies a canvas column's output envelope to the live effect.
 * @tparam T Candidate callable.
 * @tparam Effect Live effect pointer type.
 */
template <class T, class Effect>
concept WakeSetEnvelope =
    requires(T t, Effect effect, int32_t column) { t(effect, column); };

/**
 * @brief Performs one submit action and reports whether the transport took it.
 * @tparam T Candidate callable.
 * @tparam Effect Live effect pointer type.
 */
template <class T, class Effect>
concept WakeSubmit =
    requires(T t, SubmitAction action, Effect effect, int32_t column) {
      { t(action, effect, column) } -> std::convertible_to<bool>;
    };

/**
 * @brief Publishes a queued frame at the display boundary.
 * @tparam T Candidate callable.
 * @tparam Effect Live effect pointer type.
 */
template <class T, class Effect>
concept WakeAdvance = requires(T t, Effect effect) { t(effect); };

/**
 * @brief Required hooks for one run_wake_sequence() call.
 * @tparam Tick Flywheel tick callable.
 * @tparam BuildGen Local build-request generation reader.
 * @tparam DriveSync Sync-pin driver.
 * @tparam CommitFailure Missed-commit handler.
 * @tparam SetEnvelope Output-envelope setter.
 * @tparam Submit LED transport action.
 * @tparam Advance Display-boundary publisher.
 */
template <class Tick, class BuildGen, class DriveSync, class CommitFailure,
          class SetEnvelope, class Submit, class Advance>
struct WakeHooks {
  Tick tick;          ///< Claims pending sync input and advances the flywheel.
  BuildGen build_gen; ///< Reads the local build-request generation.
  DriveSync drive_sync;         ///< Drives the sync pin to the requested level.
  CommitFailure commit_failure; ///< Handles a missed epoch commit deadline.
  SetEnvelope set_envelope; ///< Applies the current column's output envelope.
  Submit submit;            ///< Performs the selected LED transport action.
  Advance advance; ///< Publishes a queued frame at the display boundary.
};

/**
 * @brief Runs one segmented-driver wake in ISR order.
 * @param sync_pulse Sync-pin pulse-width state.
 * @param submit_gate LED-submit retry state.
 * @param handoff Effect ownership and display-window state.
 * @param hooks Callables the wake invokes.
 */
template <WakeHandoff Handoff, WakeTick Tick, WakeBuildGen BuildGen,
          WakeDriveSync DriveSync, WakeCommitFailure CommitFailure,
          typename SetEnvelope, typename Submit, typename Advance>
  requires WakeSetEnvelope<SetEnvelope, WakeEffectPtr<Handoff>> &&
           WakeSubmit<Submit, WakeEffectPtr<Handoff>> &&
           WakeAdvance<Advance, WakeEffectPtr<Handoff>>
__attribute__((always_inline)) inline void
run_wake_sequence(SyncPulseGate &sync_pulse, SubmitGate &submit_gate,
                  Handoff &handoff,
                  const WakeHooks<Tick, BuildGen, DriveSync, CommitFailure,
                                  SetEnvelope, Submit, Advance> &hooks) {
  // Per-hook locals: a hook called out of line escapes only its own object.
  Tick tick = hooks.tick;
  BuildGen build_gen = hooks.build_gen;
  DriveSync drive_sync = hooks.drive_sync;
  CommitFailure commit_failure = hooks.commit_failure;
  SetEnvelope set_envelope = hooks.set_envelope;
  Submit submit = hooks.submit;
  Advance advance = hooks.advance;

  if (sync_pulse.take_deferred_low())
    drive_sync(false);

  const auto actions = tick();
  if (actions.pulse)
    drive_sync(true);

  const uint32_t generation = build_gen();
  const auto wake =
      handoff.apply_wake({.commit = actions.commit,
                          .join_boundary = actions.join_boundary,
                          .dark = actions.dark,
                          .flip = actions.flip,
                          .zero_crossing = actions.zero_crossing,
                          .build_gen = generation,
                          .flip_count = actions.flip_count,
                          .adoption_flip = actions.adoption_flip});
  if (!wake.commit_ok) {
    // did_render=false: settle() can only defer, never end the pulse here.
    sync_pulse.settle(actions.pulse, /*did_render=*/false);
    commit_failure();
    return;
  }

  auto *effect = wake.live;
  if (effect != nullptr) {
    if (wake.advance)
      advance(effect);
    if (actions.render_column >= 0)
      set_envelope(effect, actions.render_column);
  }

  const SubmitAction action =
      submit_gate.choose(wake.dark, actions.render_column);
  const bool accepted = action != SubmitAction::NONE
                            ? submit(action, effect, actions.render_column)
                            : false;
  const bool did_render = submit_gate.settle(action, accepted);
  // RESUBMIT does not pack pixels or widen a same-wake sync pulse.
  const bool widened = did_render && action != SubmitAction::RESUBMIT;
  if (sync_pulse.settle(actions.pulse, widened))
    drive_sync(false);
}

} // namespace pov
