/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/**
 * @file animation.h
 * @brief Animation umbrella header: the IAnimation interface, the AnimationBase
 * CRTP base, and the fragment includes.
 * @details Non-finite constructor arguments trap via HS_CHECK, except a
 * non-finite noise clock seed starts at zero. A non-finite live input or
 * setter value leaves the last good value in place.
 */

#include "core/animation/orientation.h"
#include "core/color/generative_palette.h"
#include "core/color/baked_palette.h"
#include "core/math/mobius.h"
#include "core/math/ripple.h"
#include <algorithm>
#include <cmath>
#include <functional>

#include <new> // std::launder
#include <type_traits>
#include <utility>
#include "core/math/3dmath.h"
#include "core/platform/platform.h"
#include "core/vendor/FastNoiseLite.h"
#include "core/math/geometry.h"
#include "core/engine/concepts.h" // Canvas, PlotFn/ScalarFn/TimerFn
#include "core/mesh/mesh.h"       // MeshOps
#include "core/memory.h"
#include "core/mesh/mesh_state.h"
#include "core/containers/static_circular_buffer.h"
#include "core/math/rotate.h"
#include "core/math/easing.h"

/**
 * @brief Non-templated interface for all animations.
 */
class IAnimation {
public:
  /**
   * @brief Virtual destructor for safe polymorphic deletion.
   */
  virtual ~IAnimation() = default;

  /**
   * @brief Advances the animation by one frame.
   * @param canvas The canvas buffer to draw into.
   */
  virtual void step(Canvas &canvas) = 0;
  /**
   * @brief Renders a held frame without advancing animation state.
   * @param canvas The current canvas buffer.
   * @details Defaults to a no-op.
   */
  virtual void step_paused(Canvas &canvas) { (void)canvas; }

  /**
   * @brief Reports whether the animation has finished.
   * @return True if the animation is done.
   */
  virtual bool done() const = 0;

  /**
   * @brief Reports whether the animation repeats after finishing.
   * @return True if the animation repeats.
   */
  virtual bool repeats() const = 0;

  /**
   * @brief Reports whether the animation has a finite duration.
   * @return True if it can reach done() on its own; false for an indefinite
   * (perpetual) animation that only ends via cancel(). Defaults to true.
   */
  virtual bool is_finite() const { return true; }

  /**
   * @brief Reports whether the animation was explicitly canceled.
   * @return True if cancel() drove it to done(); false for a natural end.
   * @details Defaults to false for animations with no cancel concept.
   */
  virtual bool is_canceled() const { return false; }

  /**
   * @brief Resets the animation to its start.
   */
  virtual void rewind() = 0;

  /**
   * @brief Fires the registered completion callback.
   */
  virtual void post_callback() = 0;

  /**
   * @brief Collapses the owned Orientation's motion-blur history.
   * @details Override in types that own an Orientation to collapse it.
   */
  virtual void collapse_orientation() {}

  /**
   * @brief Identity of the owned Orientation.
   * @return Pointer identifying the owned Orientation, or nullptr if none.
   * @details Animations sharing one Orientation return the same id, so it is
   * collapsed once per frame.
   */
  virtual const void *orientation_id() const { return nullptr; }
};
namespace Animation {

/**
 * @brief Defines the coordinate space for rotations.
 */
enum class Space {
  World, /**< Rotations are applied relative to the fixed world axes
            (Pre-multiply). */
  Local  /**< Rotations are applied relative to the object's current axes
            (Post-multiply). */
};

/**
 * @brief Type-independent timing, cancellation and completion-callback state
 * shared by every animation.
 */
class AnimationCommon : public IAnimation {
public:
  /**
   * @brief Marks the animation canceled.
   */
  void cancel() { canceled = true; }
  /**
   * @brief Checks if the animation is finished or canceled.
   * @return True if done.
   */
  bool done() const override {
    return canceled || (duration >= 0 && t >= static_cast<uint32_t>(duration));
  }
  /**
   * @brief Checks if the animation should repeat after finishing.
   * @return True if repeating.
   * @details A canceled animation never repeats.
   */
  bool repeats() const override { return repeat && !canceled; }
  /**
   * @brief Reports whether this animation was canceled (vs. ran to its end).
   * @return True once cancel() has been called.
   */
  bool is_canceled() const override { return canceled; }
  /**
   * @brief Reports whether the animation has a finite duration.
   * @return True if it can reach done() on its own (duration >= 0); false for an
   * indefinite (perpetual) animation that only ends via cancel().
   */
  bool is_finite() const override { return duration >= 0; }
  /**
   * @brief Advances the animation state by one frame.
   * @details This implementation ignores the canvas and increments the timer.
   */
  void step(Canvas &) override { t++; }

  /**
   * @brief Resets the internal timer to zero.
   */
  void rewind() override { t = 0; }

  /**
   * @brief Executes the completion callback, consuming it on cancellation.
   */
  void post_callback() override { dispatch_post(false); }

protected:
  /** @brief Invokes the completion callback and consumes terminal timer cycles.
   * @param timer_cycle True for direct dispatch by a repeating timer. */
  void dispatch_post(bool timer_cycle) {
    if (post) {
      post();
      if (canceled || (timer_cycle && !repeat))
        post = nullptr;
    }
  }

  /**
   * @brief Constructor for the shared animation state.
   * @param duration Total number of frames the animation should run (-1 for
   * indefinite; 0 runs one frame).
   * @param repeat If true, the animation rewinds and restarts when finished.
   */
  AnimationCommon(int duration, bool repeat)
      : duration(duration == 0 ? 1 : duration), repeat(repeat),
        canceled(false) {
    HS_CHECK(duration >= 0 || duration == -1,
             "AnimationBase duration must be >= 0 or -1 (perpetual)");
  }

  /**
   * @brief Default constructor: an indefinite, non-repeating animation.
   */
  AnimationCommon() : duration(-1), repeat(false), canceled(false) {}

  /**
   * @brief Ends the animation now through its duration rather than cancel().
   * @details done() becomes true while is_canceled() stays false, so the end
   * reads as a natural completion. Also clears `repeat`.
   */
  void finish() {
    duration = 0;
    repeat = false;
  }

  /**
   * @brief Evaluates a wired pause flag.
   * @param flag Optional pointer to an effect's pause bool (may be null).
   * @return True when a non-null flag points to a set bool.
   */
  static bool is_paused(const bool *flag) { return flag && *flag; }

  /**
   * @brief Stores the completion callback; traps if one is already set.
   * @param callback The function to execute at each completion.
   */
  void set_post(Fn<void(), 24> callback) {
    HS_CHECK(!post, "Animation: post callback already set");
    post = std::move(callback);
  }

  int duration;   /**< Total length of the animation in frames. */
  bool repeat;    /**< Flag indicating if the animation should repeat. */
  uint32_t t = 0; /**< Internal frame counter. Perpetual animations
                     (duration == -1) increment it forever; unsigned so the
                     wrap past 2^32 frames is defined. */

private:
  bool canceled;       /**< Flag to signal immediate cancellation. */
  Fn<void(), 24> post; /**< Callback executed when the animation finishes. */
};

/**
 * @brief Base class for all animations, providing core timing and state
 * management.
 * @tparam Derived The class inheriting from Animation (Curiously Recurring
 * Template Pattern).
 */
template <typename Derived> class AnimationBase : public AnimationCommon {
public:
  /**
   * @brief Sets a callback fired at the end of each completion cycle.
   *
   * Fires when the animation reaches done(): once for a one-shot, per cycle for
   * a repeating one. Do not attach a one-shot callback to a repeating target.
   * Traps (HS_CHECK) if a callback is already set.
   *
   * A callback that re-arms the chain by adding the next animation ends it for
   * good if that add is dropped on a full timeline; nothing retries.
   *
   * @param callback The function to execute at each completion.
   * @return LValue Reference to the derived animation object.
   */
  Derived &then(Fn<void(), 24> callback) & {
    set_post(std::move(callback));
    return static_cast<Derived &>(*this);
  }

  /**
   * @brief Sets a per-cycle completion callback (RValue overload).
   *
   * Same per-cycle semantics as the lvalue overload.
   * @param callback The function to execute at each completion.
   * @return RValue Reference to the derived animation object.
   */
  Derived &&then(Fn<void(), 24> callback) && {
    set_post(std::move(callback));
    return static_cast<Derived &&>(*this);
  }

protected:
  using AnimationCommon::AnimationCommon;
};

} // namespace Animation

// Internal fragments, in dependency order.
#define HS_ANIMATION_INTERNAL
#include "core/animation/timers.h"
#include "core/animation/params.h"
#include "core/animation/motion.h"
#include "core/animation/trails.h"
#include "core/animation/sprites.h"
#include "core/animation/timeline.h"
#include "core/animation/opleg.h"
#include "core/animation/segue.h"
#include "core/animation/carousel.h"
#undef HS_ANIMATION_INTERNAL

// Inline-storage budget audit over the concrete animation types.
/**
 * @brief Largest sizeof over a pack of types.
 * @return max(sizeof(Ts)...), in bytes.
 */
template <typename... Ts> constexpr size_t largest_sizeof() {
  return std::max({sizeof(Ts)...});
}

// Every non-templated Animation type belongs in this pack.
/// Largest sizeof over the non-templated Animation types, in bytes.
constexpr size_t LARGEST_CONCRETE_ANIM_SIZE = largest_sizeof<
    Animation::RandomTimer, Animation::PeriodicTimer, Animation::Transition,
    Animation::Mutation, Animation::Progress, Animation::Driver,
    Animation::Lerp, Animation::Sprite, Animation::ColorWipe,
    Animation::MobiusFlow, Animation::MobiusWarp, Animation::MobiusWarpCircular,
    Animation::LensPhase, Animation::OpLeg, Animation::MobiusWarpEvolving,
    Animation::Ripple, Animation::Noise, Animation::NoiseProduct>();
static_assert(
    LARGEST_CONCRETE_ANIM_SIZE <= TimelineEvent::MAX_ANIM_SIZE,
    "A concrete animation type exceeds the TimelineEvent inline-storage "
    "budget HS_TIMELINE_MAX_ANIM_BYTES; shrink the type or raise the budget.");
