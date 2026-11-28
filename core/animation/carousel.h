/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

#include "core/color/palettes.h"

#ifndef HS_ANIMATION_INTERNAL
#error internal fragment of animation.h; include "animation.h" instead
#endif

/**
 * @file carousel.h
 * @brief Animation fragment: MeshCarousel, the double-buffered mesh slot pair.
 */

namespace Segue::detail {

/**
 * @brief Per-slot copies of a segue policy, one per carousel slot.
 * @tparam SegueT Segue policy.
 * @details Empty unless Segue::PER_TRANSITION_STATE holds.
 */
template <typename SegueT, bool = PER_TRANSITION_STATE<SegueT>>
struct LiveCopies {};

/** @brief LiveCopies for a policy whose coexisting transitions each need their
 * own state.
 * @tparam SegueT Segue policy. */
template <typename SegueT> struct LiveCopies<SegueT, true> {
  SegueT live[2]; ///< The copy each slot's live transition reads.
};

} // namespace Segue::detail

/**
 * @brief A double-buffered pair of persistent MeshState slots, the
 *        arena-compaction primitives effects need to swap between them, and a
 *        pluggable compile-time segue.
 * @tparam SegueT Segue policy (see namespace Segue) behind schedule_segue().
 * @details Holds two MeshState slots in `persistent_arena`. Effects generate
 * into the back slot, flip the front index, and reclaim the old slot; the
 * segue owns transition scheduling. Under Segue::PER_TRANSITION_STATE each slot
 * also holds the policy copy its live transition reads.
 */
template <typename SegueT = Segue::Crossfade>
class MeshCarousel : Segue::detail::LiveCopies<SegueT> {
  static_assert(Segue::check_policy<SegueT>());

public:
  /**
   * @brief Constructs an empty carousel with front slot index 0.
   */
  MeshCarousel() {}

  /**
   * @brief Gets the currently visible (front) mesh.
   * @return Const reference to the front MeshState slot.
   */
  const MeshState &current() const { return slots[front]; }

  /**
   * @brief Gets the currently visible (front) mesh (mutable).
   * @return Mutable reference to the front MeshState slot.
   */
  MeshState &current() { return slots[front]; }

  /**
   * @brief Direct slot access by index (for effects that need both).
   * @param i Slot index (0 or 1).
   * @return Const reference to the requested MeshState slot.
   */
  const MeshState &slot(int i) const {
    HS_CHECK(i == 0 || i == 1, "MeshCarousel slot index out of range");
    return slots[i];
  }

  /**
   * @brief Direct slot access by index (mutable).
   * @param i Slot index (0 or 1).
   * @return Mutable reference to the requested MeshState slot.
   */
  MeshState &slot(int i) {
    HS_CHECK(i == 0 || i == 1, "MeshCarousel slot index out of range");
    return slots[i];
  }

  /**
   * @brief Gets the front slot index (for capture in lambdas).
   * @return The index (0 or 1) of the front slot.
   */
  int front_index() const { return front; }

  /**
   * @brief Manually sets the front index (for effects that manage transitions
   * themselves).
   * @param idx The new front slot index (0 or 1).
   */
  void set_front(int idx) {
    HS_CHECK(idx == 0 || idx == 1, "MeshCarousel front index out of range");
    front = idx;
  }

  /**
   * @brief Schedules the segue's transition animation for the (already
   * front-flipped) incoming mesh.
   * @param timeline Timeline receiving the segue's animation.
   * @param slot Incoming mesh slot captured by @p draw_fn.
   * @param draw_fn Draws the incoming mesh; the float argument is the segue's
   * phase (opacity for Segue::Crossfade).
   * @param duration Total frames the mesh is on screen.
   * @param window Transition window length in frames, segue-interpreted.
   * @param paused Optional event-level pause gate handed to the scheduled
   * sprite; null leaves the transition unpausable.
   * @return Frames after which the effect should begin the next transition.
   */
  int schedule_segue(Timeline &timeline, int slot, SpriteFn draw_fn,
                     int duration, int window, const bool *paused = nullptr) {
    HS_CHECK(slot == front,
             "MeshCarousel segue scheduled before incoming slot flip");
    if constexpr (!PER_TRANSITION) {
      return segue_policy.schedule(timeline, std::move(draw_fn), duration,
                                   window, paused);
    } else {
      SegueT &live = this->live[slot];
      live = segue_policy;
      return live.schedule(timeline, std::move(draw_fn), duration, window,
                           paused);
    }
  }

  /**
   * @brief The policy the next scheduled transition adopts: retarget(),
   * reorder() and parameter writes go here.
   * @return Mutable reference to the segue policy.
   * @details Without Segue::PER_TRANSITION_STATE this is also the instance
   * every live transition reads, so a write lands on the next frame; with it,
   * live transitions keep the copy taken when they were scheduled.
   */
  SegueT &segue() { return segue_policy; }
  /** @brief Const view of the policy the next scheduled transition adopts.
   *  @return Const reference to the segue policy. */
  const SegueT &segue() const { return segue_policy; }
  /**
   * @brief The policy a slot's live transition reads.
   * @param slot Carousel slot (0 or 1) whose sprite draws.
   * @return The slot's copy under Segue::PER_TRANSITION_STATE, otherwise
   * segue().
   */
  __attribute__((always_inline)) const SegueT &segue(int slot) const {
    if constexpr (!PER_TRANSITION) {
      (void)slot;
      return segue_policy;
    } else {
      HS_CHECK(slot == 0 || slot == 1, "MeshCarousel slot index out of range");
      return this->live[slot];
    }
  }

  /**
   * @brief Frees the back slot and compacts, preserving only the front slot.
   * @tparam AfterReset Callable type invoked as `void(Arena&)`.
   * @param back_slot Slot to discard; must still be opposite the front slot.
   * @param after_reset Callback run immediately after the reset, while the
   * front slot is still evacuated.
   * @details @p after_reset can re-bake effect-owned persistent data into the
   * fresh arena before the front mesh is restored on top of it. Legal while no
   * sprite still draws the back slot.
   */
  template <typename AfterReset>
  void compact_keep_front(int back_slot, AfterReset after_reset) {
    HS_CHECK(back_slot == 1 - front,
             "MeshCarousel compacted after the incoming slot flip");
    slots[back_slot] = MeshState();
    Persist<MeshState> p(slots[front], scratch_arena_b, persistent_arena);
    reset_persistent_arena();
    after_reset(persistent_arena);
  }

  /**
   * @brief Frees both slots and compacts, evacuating nothing.
   * @tparam AfterReset Callable type invoked as `void(Arena&)`.
   * @param after_reset Callback run immediately after the reset.
   * @details Only legal while no sprite is still drawing either slot.
   * @note The front index is left as it was and now names an empty slot, so a
   * caller that regenerates only one slot must set_front() to it; otherwise
   * current() renders nothing.
   */
  template <typename AfterReset> void compact_drop_all(AfterReset after_reset) {
    slots[0] = MeshState();
    slots[1] = MeshState();
    reset_persistent_arena();
    after_reset(persistent_arena);
  }

  /**
   * @brief Evaluates the front slot's per-face segue phases into a bound
   * output buffer.
   * @param base Untransformed mesh; supplies the sweep faces under a
   * `LOCAL_SWEEP` policy.
   * @param transformed Displayed mesh; supplies face classes, and the sweep
   * faces otherwise.
   * @param phase Segue progress passed to the policy.
   * @param out Per-face phase output, indexed by face.
   * @pre `transformed` is classified with at least as many faces as the sweep.
   */
  __attribute__((always_inline)) void
  fill_face_phases(const MeshState &base, const MeshState &transformed,
                   float phase, ArenaVector<float> &out) const {
    fill_face_phases(front, base, transformed, phase, out);
  }

  /**
   * @brief Evaluates a slot's per-face segue phases into a bound output
   * buffer.
   * @param slot Carousel slot whose transition is evaluated.
   * @param base Untransformed mesh; supplies the sweep faces under a
   * `LOCAL_SWEEP` policy.
   * @param transformed Displayed mesh; supplies face classes, and the sweep
   * faces otherwise.
   * @param phase Segue progress passed to the policy.
   * @param out Per-face phase output, indexed by face.
   * @pre `transformed` is classified with at least as many faces as the sweep.
   */
  __attribute__((always_inline)) void
  fill_face_phases(int slot, const MeshState &base,
                   const MeshState &transformed, float phase,
                   ArenaVector<float> &out) const {
    constexpr bool LOCAL_SWEEP = requires { requires SegueT::LOCAL_SWEEP; };
    const MeshState &sweep = LOCAL_SWEEP ? base : transformed;
    const uint16_t *classes = transformed.get_topology_data();
    const uint16_t *indices = sweep.get_faces_data();
    const uint16_t *offsets = sweep.get_face_offsets_data();
    const uint8_t *counts = sweep.get_face_counts_data();
    HS_CHECK(transformed.get_topology_size() >= sweep.num_faces(),
             "MeshCarousel: face classes do not cover the swept faces");
    out.clear();
    constexpr bool UNIFORM_ENDPOINTS =
        requires { requires SegueT::UNIFORM_FACE_ENDPOINTS; };
    if constexpr (UNIFORM_ENDPOINTS) {
      if (phase == 0.0f || phase == 1.0f) {
        for (size_t face = 0; face < sweep.num_faces(); ++face)
          out.push_back(phase);
        return;
      }
    }
    for (size_t face = 0; face < sweep.num_faces(); ++face) {
      const math::Vector center = MeshOps::face_vertex_sum(
          sweep.vertices.data(), indices, offsets[face], counts[face]);
      const int cls = MeshPaletteBank::slot_of(classes[face]);
      const float offset = segue(slot).face_offset(
          math::normalized_or(center, math::UP), static_cast<int>(face), cls);
      const float fade = segue(slot).face_fade_frac(static_cast<int>(face));
      out.push_back(segue(slot).face_phase(phase, offset, fade));
    }
  }

private:
  MeshState slots[2]; /**< Front/back double-buffered mesh slots. */
  int front = 0;      /**< Index (0 or 1) of the visible front slot. */
  /** Whether each slot holds its own policy copy. */
  static constexpr bool PER_TRANSITION = Segue::PER_TRANSITION_STATE<SegueT>;
  /** The policy the next scheduled transition adopts. */
  SegueT segue_policy;
};
