/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */

/**
 * @file pov_handoff.h
 * @brief Pure, host-testable effect-handoff state machine for POVSegmented.
 *
 * Ownership model (spec §8): the foreground constructs and deletes effect
 * instances; the ISR only ever dereferences the instance it has been handed via
 * live(). Clearing pending state and completing the release handshake guard
 * deletion. The commit-time generation check traps a missed build deadline; the
 * consumed-generation check prevents re-adoption:
 *
 *   - publish() stores pending_gen (relaxed) then pending_effect (release);
 *     the release store publishes the (effect, gen) pair and orders every
 *     constructor/draw write before the ISR's acquire load can observe it.
 *   - pending_acquire() loads pending_effect (acquire) then pending_gen
 *     (relaxed); the acquire pairs with publish()'s release.
 *   - request_release()/service_release() are a counter handshake: the
 *     foreground bumps req, the ISR drops the live pointer and copies req to
 *     ack (release). release_complete() is the foreground's wait predicate and
 *     loads ack with acquire, so the ISR's live_effect = nullptr is ordered
 *     before the caller's delete.
 */
#pragma once

#include <atomic>
#include <cstdint>

namespace pov {

/**
 * @brief One flywheel wake's sync-layer decisions, as the handoff consumes them.
 */
struct WakeInputs {
  bool commit = false;        /**< B+R+K epoch deadline reached (spec §6.1). */
  bool join_boundary = false; /**< ZERO crossing on the join grid. */
  bool dark = false;          /**< The sync layer wants black this wake. */
  bool flip = false;          /**< A display window opened this wake. */
  bool zero_crossing = false; /**< The opening flip crossed ZERO. */
  uint32_t build_gen = 0;     /**< This board's build-request generation. */
  uint32_t flip_count = 1;    /**< Accepted boundaries when a flip occurs. */
  uint32_t adoption_flip =
      1; /**< One-based index of the commit or join flip. */
};

/** @brief The open display window relative to the live effect's adoption. */
struct DisplayWindow {
  uint32_t index = 0;     /**< Half-turns elapsed since adoption. */
  bool arm_a_left = true; /**< Whether arm A sweeps the left half. */
};

/**
 * @brief Foreground↔ISR effect-handoff state machine.
 * @tparam T Effect pointee type.
 *
 * Each field has one writer (spec §8). The ISR writes live_effect,
 * consumed_gen and display_window. The foreground reads consumed_gen and
 * display_window and publishes pending_effect and pending_gen with interrupts
 * briefly disabled on the device. For teardown the foreground increments
 * release_req and the ISR acknowledges via release_ack.
 */
template <class T> class EffectHandoff {
public:
  /**
   * @brief An acquire-loaded (effect, generation) snapshot of the pending slot.
   */
  struct Pending {
    T *effect;    /**< Constructed instance awaiting adoption, or nullptr. */
    uint32_t gen; /**< Build generation the effect was constructed for. */
  };

  /**
   * @brief What a caller must still do once apply_wake() has run the sequence.
   */
  struct Wake {
    T *live = nullptr; /**< Effect live after this wake's adopt, or nullptr. */
    bool commit_ok = true; /**< False when a commit deadline found nothing
                                committable: the caller must trap. */
    bool adopted = false;  /**< An effect was taken live this wake. */
    bool advance = false;  /**< Run the advance hook on `live`. */
    bool dark = false;     /**< Sync requests black, no effect is live,
                            or the live build differs from the request. */
  };

  // ── Foreground side ────────────────────────────────────────────────────

  /**
   * @brief Requests the ISR drop its live pointer before the instance is freed.
   * @details Bumps the request counter; the ISR acknowledges within one wake-up.
   */
  void request_release() {
    release_req.fetch_add(1, std::memory_order_relaxed);
  }

  /**
   * @brief Foreground wait predicate for the teardown handshake.
   * @return True once the ISR has acknowledged every outstanding release.
   */
  bool release_complete() const {
    return release_ack.load(std::memory_order_acquire) ==
           release_req.load(std::memory_order_relaxed);
  }

  /**
   * @brief Clears the pending slot before the old instance is destroyed.
   */
  void clear_pending() {
    pending_effect.store(nullptr, std::memory_order_release);
  }

  /**
   * @brief Publishes a constructed (effect, generation) pair to the ISR.
   * @param effect Fully-constructed, first-frame-drawn instance.
   * @param gen Build generation the effect was constructed for.
   * @details The device brackets this call in interrupts-off so the pair
   *          publishes atomically w.r.t. the ISR; the release store still orders
   *          the constructor writes ahead of the ISR's acquire load on its own.
   */
  void publish(T *effect, uint32_t gen) {
    pending_gen.store(gen, std::memory_order_relaxed);
    pending_effect.store(effect, std::memory_order_release);
  }

  /**
   * @brief Whether the ISR has taken a given build generation live.
   * @param gen Build generation to test.
   * @return True if consumed_gen equals @p gen.
   */
  bool consumed(uint32_t gen) const {
    return consumed_gen.load(std::memory_order_relaxed) == gen;
  }

#ifdef HS_RENDER_HASH_PROBE
  /** @brief Diagnostic-only window override for offline framebuffer hashing. */
  void set_probe_window(DisplayWindow window) { publish_window(window); }
#endif

  // ── ISR side ───────────────────────────────────────────────────────────

  /**
   * @brief Services a pending teardown request: drop the live pointer and ack.
   * @details Idempotent — a no-op when no release is outstanding. The ack is a
   *          release store, pairing with release_complete()'s acquire load.
   */
  void service_release() {
    if (release_ack.load(std::memory_order_relaxed) !=
        release_req.load(std::memory_order_relaxed)) {
      live_effect = nullptr;
      release_ack.store(release_req.load(std::memory_order_relaxed),
                        std::memory_order_release);
    }
  }

  /**
   * @brief The effect the ISR currently renders (ISR-owned).
   * @return Live effect pointer, or nullptr.
   */
  T *live() const { return live_effect; }

  /**
   * @brief Acquire-loads the pending (effect, generation) pair.
   * @return The pending snapshot.
   * @details The acquire load pairs with publish()'s release store, ordering the
   *          constructed instance's member writes before any dereference.
   */
  Pending pending_acquire() const {
    T *e = pending_effect.load(std::memory_order_acquire);
    return {e, pending_gen.load(std::memory_order_relaxed)};
  }

  /**
   * @brief Whether a pending snapshot may be committed at the epoch deadline.
   * @param p A snapshot from pending_acquire().
   * @param build_gen Build-request generation from this board's SyncBoard::build_word().
   * @return True when the pending effect matches the current build request.
   * @details The caller's HS_CHECK traps when effect init overruns its window.
   */
  bool committable(const Pending &p, uint32_t build_gen) const {
    return p.effect != nullptr && p.gen == build_gen;
  }

  /**
   * @brief Whether a pending snapshot may be adopted at a join boundary.
   * @param p A snapshot from pending_acquire().
   * @param build_gen Build-request generation from this board's SyncBoard::build_word().
   * @return True when an unconsumed pending effect matches the current build request.
   * @details A visibility lag that fails the generation check delays join one grid
   *          step later — join is conditional where commit traps.
   */
  bool joinable(const Pending &p, uint32_t build_gen) const {
    return p.effect != nullptr &&
           p.gen != consumed_gen.load(std::memory_order_relaxed) &&
           p.gen == build_gen;
  }

  /**
   * @brief Takes a pending effect live and records its generation as consumed.
   * @param effect Instance to render.
   * @param gen Its build generation.
   */
  void adopt(T *effect, uint32_t gen) {
    live_effect = effect;
    consumed_gen.store(gen, std::memory_order_relaxed);
  }

  /** @brief Loads the window's phase and index together.
   * @return Snapshot of the open display window. */
  DisplayWindow current_window() const {
    const uint32_t packed = display_window.load(std::memory_order_relaxed);
    return {packed >> 1, (packed & 1u) != 0};
  }

  /**
   * @brief Runs the whole ISR-side handoff sequence for one flywheel wake.
   * @param in This wake's sync-layer decisions and local build-request generation.
   * @return The post-adopt live pointer plus the caller's remaining duties.
   * @details The step order is the contract: the teardown handshake runs before
   * the adopt, so a same-wake adopt cannot have its pointer dropped from under
   * it and the join arm's emptiness test sees the released state. The window
   * half publishes before the caller's advance hook can unblock a foreground
   * waiting in `buffer_free()`. Reading `live` after adoption lets the hook
   * run on the new effect in the same wake. Commit reports commit_ok=false
   * for the caller to trap on. A failed join gate waits for the next grid step.
   */
  __attribute__((always_inline)) Wake apply_wake(const WakeInputs &in) {
    service_release();
    Wake out;
    if (in.commit) {
      const Pending p = pending_acquire();
      out.commit_ok = committable(p, in.build_gen);
      if (out.commit_ok) {
        adopt(p.effect, p.gen);
        out.adopted = true;
      }
    } else if (in.join_boundary && !in.dark && live_effect == nullptr) {
      const Pending p = pending_acquire();
      if (joinable(p, in.build_gen)) {
        adopt(p.effect, p.gen);
        out.adopted = true;
      }
    }
    if (in.flip) {
      const uint32_t index = out.adopted
                                 ? in.flip_count - in.adoption_flip
                                 : current_window().index + in.flip_count;
      publish_window({index, in.zero_crossing});
    }
    out.live = live_effect;
    out.advance = in.flip && out.live != nullptr;
    out.dark = in.dark || out.live == nullptr ||
               in.build_gen != consumed_gen.load(std::memory_order_relaxed);
    return out;
  }

private:
  /** @brief Publishes the open window before the display buffer flip.
   * @param window The open window's index and arm phase. */
  void publish_window(DisplayWindow window) {
    display_window.store((window.index << 1) | uint32_t(window.arm_a_left),
                         std::memory_order_relaxed);
  }

  T *live_effect = nullptr; /**< Effect the ISR renders; ISR-owned. */
  std::atomic<T *> pending_effect{
      nullptr}; /**< Next effect; fg-written (release), ISR-read (acquire). */
  std::atomic<uint32_t> pending_gen{
      0}; /**< Build generation of pending_effect; fg-written. */
  std::atomic<uint32_t> consumed_gen{
      0}; /**< Build generation taken live; ISR-written. */
  std::atomic<uint32_t> release_req{
      0}; /**< Teardown request counter; fg-written. */
  std::atomic<uint32_t> release_ack{
      0}; /**< Teardown acknowledge counter; ISR-written. */
  std::atomic<uint32_t> display_window{
      1}; /**< ISR-written: window index above the arm-A-left bit. */
};

/**
 * @brief Rebuilds and publishes an effect after the ISR releases its
 *        predecessor.
 * @tparam T Effect type.
 * @tparam Wait Nullary callable run while the release is outstanding.
 * @tparam Destroy Nullary callable that tears down the old effect.
 * @tparam Build Nullary callable returning the new `T *`.
 * @tparam PublishBracket Callable that runs its nullary argument.
 * @param handoff Foreground/ISR effect handoff.
 * @param generation Build generation published with the new effect.
 * @param wait_release Polled until the ISR acknowledges the release.
 * @param destroy Tears down the released effect.
 * @param build Constructs the replacement effect.
 * @param publish_bracket Wraps the publish (e.g. in a critical section).
 * @return The newly built effect.
 */
template <typename T, typename Wait, typename Destroy, typename Build,
          typename PublishBracket>
T *rebuild_effect(EffectHandoff<T> &handoff, uint32_t generation,
                  Wait &&wait_release, Destroy &&destroy, Build &&build,
                  PublishBracket &&publish_bracket) {
  handoff.clear_pending();
  handoff.request_release();
  while (!handoff.release_complete())
    wait_release();
  destroy();
  T *effect = build();
  publish_bracket([&] { handoff.publish(effect, generation); });
  return effect;
}

} // namespace pov
