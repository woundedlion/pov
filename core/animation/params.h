/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once
#include "core/math/scalar_kernels.h"

#ifndef HS_ANIMATION_INTERNAL
#error internal fragment of animation.h; include "animation.h" instead
#endif

/**
 * @file params.h
 * @brief Animation fragment: parameter drivers, Mobius warps, and
 * displacement-field animations.
 */

namespace Animation {

/**
 * @brief Adds an increment while retaining phase precision across wraps.
 * @param current Phase in [lo, lo + period).
 * @param inc Phase increment.
 * @param lo Lower phase bound.
 * @param period Positive phase period.
 * @return Advanced phase in [lo, lo + period).
 */
__attribute__((always_inline)) inline double
advance_wrapped(double current, double inc, double lo, double period) {
  const double hi = lo + period;
  double next = current + inc;
  if (next >= hi) {
    next -= period;
    if (next >= hi) {
      next = current + std::fmod(inc, period);
      if (next >= hi)
        next -= period;
    }
  } else if (next < lo) {
    next += period;
    if (next < lo) {
      next = current + std::fmod(inc, period);
      if (next < lo)
        next += period;
    }
  }
  return next >= hi ? lo : next;
}

/**
 * @brief Shared timing contract for finite parameter animations.
 * @tparam Derived Concrete animation type used by AnimationBase.
 */
template <typename Derived>
class FiniteParamAnimationBase : public AnimationBase<Derived> {
protected:
  /**
   * @brief Constructs the base; traps on a negative duration.
   * @param duration Length in frames; >= 0.
   * @param repeat Restarts on completion when true.
   */
  FiniteParamAnimationBase(int duration, bool repeat)
      : AnimationBase<Derived>(duration, repeat) {
    HS_CHECK(duration >= 0, "finite parameter animation duration must be >= 0");
  }

  /** @return Elapsed frames over duration, clamped to [0, 1]; 1 once the
   *          duration is zero. */
  float normalized_progress() const {
    // finish() zeroes duration; the animation is over, so report full progress
    // rather than dividing by it.
    if (this->duration <= 0)
      return 1.0f;
    return hs::clamp(static_cast<float>(this->t) / this->duration, 0.0f, 1.0f);
  }
};

/**
 * @brief Pause-gated step loop shared by the parameter animations.
 * @tparam Derived Concrete animation supplying `void advance(Canvas &)`.
 * @details A set pause flag skips both the frame counter and the derived work,
 * so a `.then`-chained animation never completes while paused.
 * @note The gate does not freeze an event's pending start delay;
 * Timeline::add_pausable does.
 */
template <typename Derived>
class PausableParamAnimationBase : public FiniteParamAnimationBase<Derived> {
public:
  /**
   * @brief Advances one frame unless the wired pause flag is set.
   * @param canvas The canvas buffer, forwarded to the derived advance().
   */
  void step(Canvas &canvas) override {
    if (this->is_paused(paused))
      return;
    FiniteParamAnimationBase<Derived>::step(canvas);
    static_cast<Derived *>(this)->advance(canvas);
  }

protected:
  /**
   * @brief Constructs the base with an optional pause gate.
   * @param duration Length in frames; >= 0.
   * @param repeat Restarts on completion when true.
   * @param paused Pause flag; null always runs. Must outlive the animation.
   */
  PausableParamAnimationBase(int duration, bool repeat, const bool *paused)
      : FiniteParamAnimationBase<Derived>(duration, repeat), paused(paused) {}

  const bool *paused; /**< Optional pause gate; null = always runs. */
};

/** @brief Step-only pause gate; pending timeline delays continue to elapse. */
struct ParamPauseOptions {
  const bool *paused = nullptr; ///< Pause gate; null = always runs.
};

/** @brief Repeat and step-only pause options for Mutation. */
struct MutationOptions {
  bool repeat = false;          ///< Restarts after each completed cycle.
  const bool *paused = nullptr; ///< Pause gate; null = always runs.
};

/** @brief Optional behaviour of a Transition. */
struct TransitionOptions {
  /** @brief Floors every stepped value, making the ramp an integer staircase
   * rather than a smooth sweep. */
  bool quantized = false;
  /** @brief Repeats the ramp indefinitely. */
  bool repeat = false;
  /** @brief Pause gate; null = always runs. */
  const bool *paused = nullptr;
};

/**
 * @brief An animation that smoothly transitions a float variable over time.
 */
class Transition : public PausableParamAnimationBase<Transition> {
public:
  using Options = TransitionOptions; ///< Quantize, repeat and pause options.

  /**
   * @brief Constructs a Transition animation.
   * @param mutant The float variable to modify.
   * @param to The target value.
   * @param duration The duration in frames.
   * @param easing_fn The easing function to use.
   * @param options Quantization, repeat and the pause gate.
   */
  Transition(float &mutant, float to, int duration, EasingFn easing_fn,
             const Options &options = {})
      : PausableParamAnimationBase(duration, options.repeat, options.paused),
        mutant(mutant), from(0.0f), to(to), easing_fn(easing_fn),
        quantized(options.quantized) {
    HS_CHECK(std::isfinite(to), "Transition target must be finite");
  }

  /**
   * @brief Applies one unpaused frame of the transition.
   * @details The start snapshot is taken on the first unpaused frame.
   */
  void advance(Canvas &) {
    // Snapshot the start once, on the first step. A repeating Transition rewinds
    // to t==0 with mutant == to, so re-snapshotting would freeze from = to.
    if (!captured) {
      from = mutant;
      captured = true;
    }
    const float progress = easing_fn(normalized_progress());
#if defined(__clang__)
    float n;
    if ((from <= 0.0f && to >= 0.0f) || (from >= 0.0f && to <= 0.0f)) {
#pragma clang fp reassociate(off)
      // Opposite-sign endpoint differences can overflow.
      n = (1.0f - progress) * from + progress * to;
    } else {
      n = std::lerp(from, to, progress);
    }
#else
    float n = std::lerp(from, to, progress);
#endif
    if (quantized) {
      n = std::floor(n);
    }
    mutant.get() = n;
  }

private:
  std::reference_wrapper<float>
      mutant;            /**< Reference to the float variable being animated. */
  float from;            /**< Starting value, captured on the first step. */
  float to;              /**< Target value. */
  EasingFn easing_fn;    /**< Easing curve. */
  bool quantized;        /**< Floors every stepped value. */
  bool captured = false; /**< True once `from` has been snapshotted. */
};

/**
 * @brief An animation that applies a custom function to a float variable over
 * time.
 */
class Mutation : public PausableParamAnimationBase<Mutation> {
public:
  using Options = MutationOptions; ///< Repeat and pause options.
  /**
   * @brief Constructs a Mutation animation.
   * @param mutant The float variable to modify.
   * @param f The custom mutation function: `float f(float eased_t)`.
   * @param duration The duration in frames.
   * @param easing_fn The easing function to apply to the time factor.
   * @param options Repeat and step-only pause gate; pending delays still elapse.
   */
  Mutation(float &mutant, ScalarFn f, int duration, EasingFn easing_fn,
           const Options &options = {})
      : PausableParamAnimationBase(duration, options.repeat, options.paused),
        mutant(mutant), f(std::move(f)), easing_fn(easing_fn) {}

  /**
   * @brief Applies one unpaused frame of the mutation.
   * @details A non-finite result of @c f is skipped rather than written.
   */
  void advance(Canvas &) {
    auto t_norm = normalized_progress();
    const float value = f(easing_fn(t_norm));
    if (std::isfinite(value))
      mutant.get() = value;
  }

private:
  std::reference_wrapper<float>
      mutant;         /**< Reference to the float variable being modified. */
  ScalarFn f;         /**< The custom function to apply. */
  EasingFn easing_fn; /**< Easing curve. */
};

/**
 * @brief An animation that invokes a callback with eased progress each frame.
 * @details Eased progress is clamped to [0, 1]; overshooting easings saturate
 * at endpoints.
 */
class Progress : public PausableParamAnimationBase<Progress> {
public:
  using Options = ParamPauseOptions; ///< Pause gate.
  /** @brief Per-frame callback signature: `void f(float eased_progress)`. */
  using StepFn = Fn<void(float), 16>;

  /**
   * @brief Constructs a Progress animation.
   * @param f Callback invoked once per unpaused frame with eased progress.
   * @param duration The duration in frames.
   * @param easing_fn The easing function applied to progress.
   * @param options Step-only pause gate; pending start delays still elapse.
   */
  Progress(StepFn f, int duration, EasingFn easing_fn,
           const Options &options = {})
      : PausableParamAnimationBase(duration, false, options.paused),
        f(std::move(f)), easing_fn(easing_fn) {}

  /**
   * @brief Invokes the callback once with this frame's eased progress.
   */
  void advance(Canvas &) {
    f(hs::clamp(easing_fn(normalized_progress()), 0.0f, 1.0f));
  }

private:
  StepFn f;           /**< Callback invoked with eased progress. */
  EasingFn easing_fn; /**< Easing curve. */
};

/** @brief Wrap and pause controls for a continuously advancing Driver. */
struct DriverOptions {
  bool wrap = true; ///< Wraps the driven value into [0, 1) each step.
  const bool *paused = nullptr; ///< Optional borrowed pause gate.
};

/**
 * @brief An animation that continuously increments a float variable over time.
 *
 * Perpetual, one-frame cycle (duration 1, repeat true): a `.then()` callback
 * fires once PER FRAME. Do not attach a one-shot callback expecting a single
 * fire.
 */
class Driver : public PausableParamAnimationBase<Driver> {
public:
  using Options = DriverOptions; ///< Wrap and pause controls.

  /**
   * @brief Constructs a Driver animation for continuous progression.
   * @param mutant The float variable to modify.
   * @param speed The amount to add per frame.
   * @param options Wrap and pause controls.
   */
  Driver(float &mutant, float speed, const DriverOptions &options = {})
      : PausableParamAnimationBase(1, true, options.paused), mutant(mutant),
        speed(speed), wrap(options.wrap) {
    // A non-finite speed permanently poisons `mutant` (wrap_t can't recover NaN).
    HS_CHECK(std::isfinite(speed), "Driver: fixed speed must be finite");
  }

  /**
   * @brief Constructs a Driver whose speed tracks a live param every step.
   * @param mutant The float variable to modify.
   * @param speed_src Pointer to a live value (e.g. a registered slider); the
   *   effective speed is `*speed_src * scale`, re-read each step.
   * @param scale Per-unit multiplier applied to *speed_src.
   * @param options Wrap and pause controls.
   * @details speed_src is re-read each step and must outlive the Driver.
   */
  Driver(float &mutant, const float *speed_src, float scale,
         const DriverOptions &options = {})
      : PausableParamAnimationBase(1, true, options.paused), mutant(mutant),
        speed(0.0f), wrap(options.wrap), speed_src(speed_src), scale(scale) {
    HS_CHECK(speed_src != nullptr, "Driver: live speed_src is null");
    HS_CHECK(std::isfinite(scale), "Driver: live speed scale must be finite");
    // On a non-finite initial read keep the 0.0f seed.
    float s = *speed_src * scale;
    if (std::isfinite(s))
      speed = s;
  }

  /// A live speed source requires a numeric scale.
  template <typename Scale>
    requires std::is_same_v<Scale, bool>
  Driver(float &, const float *, Scale, const DriverOptions & = {}) = delete;

  /**
   * @brief Adds one unpaused frame's worth of speed to the mutant.
   */
  void advance(Canvas &) {
    // Re-read the live source, keeping the last good speed on a non-finite read.
    if (speed_src) {
      float s = *speed_src * scale;
      if (std::isfinite(s))
        speed = s;
    }
    // Without wrap, float accumulation freezes once |mutant| ~ |speed| * 2^24.
    mutant.get() += speed;
    if (wrap) {
      mutant.get() = math::wrap_t(mutant.get());
    }
  }

  /**
   * @brief Gets the current speed.
   * @return The amount added to the mutant per frame.
   */
  float get_speed() const { return speed; }

  /**
   * @brief Sets the current speed.
   * @param new_speed The new amount to add per frame; a non-finite value is
   *   ignored, keeping the last good speed.
   * @pre No live speed_src is bound; step() would otherwise clobber the manual
   *   speed each frame from the source.
   */
  void set_speed(float new_speed) {
    HS_CHECK(!speed_src, "Driver::set_speed with a live speed_src bound");
    if (std::isfinite(new_speed))
      speed = new_speed;
  }

  /**
   * @brief Gets the current mutant value.
   * @return Const reference to the driven float variable.
   */
  const float &get_mutant() const { return mutant.get(); }

private:
  std::reference_wrapper<float> mutant; /**< Reference to the float variable. */
  float speed;                          /**< Amount added per frame. */
  bool wrap; /**< If true, wraps value to 0-1 range. */
  const float *speed_src =
      nullptr;        /**< Live speed source; null = fixed speed. */
  float scale = 1.0f; /**< Multiplier applied to *speed_src. */
};

/**
 * @brief An animation that interpolates between states.
 * @details Borrows the caller-owned subject, start and target, which must
 * outlive the animation.
 */
class Lerp : public PausableParamAnimationBase<Lerp> {
public:
  using Options = ParamPauseOptions; ///< Pause gate.
  /**
   * @brief Constructs a Lerp animation.
   * @tparam T Interpolated type implementing lerp(start, target, t).
   * @param subject The caller-owned object to write each frame.
   * @param start The caller-owned start state.
   * @param target The caller-owned target state.
   * @param duration The duration in frames.
   * @param easing_fn The easing function applied to progress.
   * @param options Step-only pause gate; pending start delays still elapse.
   */
  template <typename T>
  Lerp(T &subject, const T &start, const T &target, int duration,
       EasingFn easing_fn, const Options &options = {})
      : PausableParamAnimationBase(duration, false, options.paused),
        subject_ptr(&subject), start_ptr(&start), target_ptr(&target),
        easing(easing_fn) {
    do_lerp = [](void *subj, const void *s, const void *tgt, float t) {
      static_cast<T *>(subj)->lerp(*static_cast<const T *>(s),
                                   *static_cast<const T *>(tgt), t);
    };
  }

  // subject/start/target are borrowed across frames; reject temporaries.
  template <typename T>
  Lerp(T &subject, const T &&start, const T &target, int duration,
       EasingFn easing_fn, const Options &options = {}) = delete;
  template <typename T>
  Lerp(T &subject, const T &start, const T &&target, int duration,
       EasingFn easing_fn, const Options &options = {}) = delete;
  template <typename T>
  Lerp(T &subject, const T &&start, const T &&target, int duration,
       EasingFn easing_fn, const Options &options = {}) = delete;

  /**
   * @brief Applies one unpaused frame of the interpolation.
   */
  void advance(Canvas &) {
    float progress = normalized_progress();
    do_lerp(subject_ptr, start_ptr, target_ptr, easing(progress));
  }

private:
  void *subject_ptr;      /**< Pointer to the caller-owned subject. */
  const void *start_ptr;  /**< Pointer to the caller-owned start state. */
  const void *target_ptr; /**< Pointer to the caller-owned target state. */
  EasingFn easing;        /**< Easing curve applied to progress. */
  /** @brief Type-erased lerp thunk. */
  void (*do_lerp)(void *, const void *, const void *, float);
};

/**
 * @brief Interpolates a GenerativePalette between caller-owned snapshots.
 */
class ColorWipe : public PausableParamAnimationBase<ColorWipe> {
public:
  using Options = ParamPauseOptions; ///< Pause gate.
  /**
   * @brief Constructs a ColorWipe animation.
   * @param palette The GenerativePalette to animate.
   * @param start Caller-owned starting snapshot.
   * @param target Caller-owned target snapshot.
   * @param duration The duration in frames.
   * @param easing_fn The easing function.
   * @param options Step-only pause gate; pending start delays still elapse.
   * @details start and target must outlive the animation and remain unchanged
   *          until it completes.
   */
  ColorWipe(GenerativePalette &palette,
            const GenerativePalette::Snapshot &start,
            const GenerativePalette::Snapshot &target, int duration,
            EasingFn easing_fn, const Options &options = {})
      : PausableParamAnimationBase(duration, false, options.paused),
        palette(palette), start(start), target(target), easing_fn(easing_fn) {}

  ColorWipe(GenerativePalette &, const GenerativePalette::Snapshot &&,
            const GenerativePalette::Snapshot &, int, EasingFn,
            const Options & = {}) = delete;
  ColorWipe(GenerativePalette &, const GenerativePalette::Snapshot &,
            const GenerativePalette::Snapshot &&, int, EasingFn,
            const Options & = {}) = delete;
  ColorWipe(GenerativePalette &, const GenerativePalette::Snapshot &&,
            const GenerativePalette::Snapshot &&, int, EasingFn,
            const Options & = {}) = delete;

  /**
   * @brief Blends the palette one unpaused frame toward the target snapshot.
   */
  void advance(Canvas &) {
    float amount = normalized_progress();
    palette.get().morph_snapshots(start.get(), target.get(), easing_fn(amount));
  }

private:
  std::reference_wrapper<GenerativePalette>
      palette; /**< The palette being animated. */
  std::reference_wrapper<const GenerativePalette::Snapshot>
      start; /**< Stable starting state. */
  std::reference_wrapper<const GenerativePalette::Snapshot>
      target;         /**< Stable target state. */
  EasingFn easing_fn; /**< Easing curve. */
};

/** @brief Repeat behaviour of a MobiusFlow. */
struct MobiusFlowOptions {
  bool repeat = true; ///< Restarts after each completed cycle.
};

/**
 * @brief Animates the Mobius parameters for a continuous loxodromic flow.
 */
class MobiusFlow : public FiniteParamAnimationBase<MobiusFlow> {
public:
  using Options = MobiusFlowOptions; ///< Repeat behaviour.

  /**
   * @brief Constructs a MobiusFlow animation.
   * @param params Reference to the MobiusParams to animate.
   * @param num_rings Reference to the number of rings (scalar).
   * @param num_lines Reference to the number of lines (scalar).
   * @param duration Duration of the flow.
   * @param options Repeat behaviour.
   */
  HS_HOT_INLINE MobiusFlow(math::MobiusParams &params, const float &num_rings,
                           const float &num_lines, int duration,
                           const Options &options = {})
      : FiniteParamAnimationBase(duration, options.repeat), params(params),
        num_rings(num_rings), num_lines(num_lines) {}

  // num_rings/num_lines are borrowed every frame; reject temporaries.
  MobiusFlow(math::MobiusParams &params, const float &&num_rings,
             const float &num_lines, int duration,
             const Options &options = {}) = delete;
  MobiusFlow(math::MobiusParams &params, const float &num_rings,
             const float &&num_lines, int duration,
             const Options &options = {}) = delete;
  MobiusFlow(math::MobiusParams &params, const float &&num_rings,
             const float &&num_lines, int duration,
             const Options &options = {}) = delete;

  /**
   * @brief Steps the animation, updating params a and d.
   * @param canvas The canvas buffer (forwarded to the base step).
   */
  void step(Canvas &canvas) override {
    FiniteParamAnimationBase::step(canvas);
    float progress = normalized_progress();
    // Floor rings at 0 so the divisor rings + 1 stays >= 1.
    if (std::isfinite(num_rings.get()))
      last_rings = fmaxf(num_rings.get(), 0.0f);
    float log_period = 5.0f / (last_rings + 1);
    float flow_param = progress * log_period;
    float scale = expf(flow_param);
    float s = sqrtf(scale);
    if (std::isfinite(num_lines.get()))
      last_lines = fmaxf(num_lines.get(), 1.0f);
    float angle = progress * (2 * math::PI_F / last_lines);

    params.get().a.re = s * cosf(angle);
    params.get().a.im = s * sinf(angle);
    params.get().d.re = (1.0f / s) * cosf(-angle);
    params.get().d.im = (1.0f / s) * sinf(-angle);
  }

private:
  std::reference_wrapper<math::MobiusParams>
      params; /**< Mobius params to animate. */
  /** @brief Live ring count driving the log period. */
  std::reference_wrapper<const float> num_rings;
  /** @brief Live line count driving the angular step. */
  std::reference_wrapper<const float> num_lines;
  /** @brief Last finite ring count read, floored at 0. */
  float last_rings = 0.0f;
  /** @brief Last finite line count read, floored at 1. */
  float last_lines = 1.0f;
};

/** @brief Repeat and easing options of the Mobius warp animations. */
struct MobiusWarpOptions {
  bool repeat = true;                      ///< Restarts after each cycle.
  EasingFn easing = math::ease_in_out_sin; ///< Easing of each cycle.
};

/** @brief Finite phase timing with a live-bindable, last-finite magnitude.
 * @tparam Derived Concrete phase animation. */
template <typename Derived>
class ScaledPhaseBase : public FiniteParamAnimationBase<Derived> {
public:
  /** @brief Binds the magnitude to a value read each frame.
   * @param live_scale Value that outlives the animation. */
  void bind_scale(const float &live_scale) { scale_ref = &live_scale; }
  void bind_scale(const float &&) = delete;

protected:
  /** @brief Constructs the phase timing and initial magnitude.
   * @param scale Initial finite magnitude.
   * @param duration Cycle length in frames.
   * @param repeat Restarts completed cycles.
   * @param easing Phase easing. */
  ScaledPhaseBase(float scale, int duration, bool repeat, EasingFn easing)
      : FiniteParamAnimationBase<Derived>(duration, repeat), scale(scale),
        easing(easing) {}
  /** @return Eased cycle progress. */
  HS_HOT_INLINE float eased_progress() const {
    return easing(this->normalized_progress());
  }
  /** @return Current magnitude, retaining the last finite live value. */
  HS_HOT_INLINE float live_scale() {
    if (scale_ref) {
      const float next = *scale_ref;
      if (std::isfinite(next))
        scale = next;
    }
    return scale;
  }

private:
  float scale;                      ///< Last finite magnitude.
  EasingFn easing;                  ///< Phase easing.
  const float *scale_ref = nullptr; ///< Optional live magnitude source.
};

/**
 * @brief Shared body of the Mobius warp animations: one easing cycle per
 *        duration driving a live-bindable magnitude into param b.
 * @tparam Derived Concrete warp supplying
 *         `static void write_b(MobiusParams &, float scale, float angle)`.
 */
template <typename Derived>
class MobiusWarpBase : public ScaledPhaseBase<Derived> {
public:
  using Options = MobiusWarpOptions; ///< Repeat and easing options.

  /**
   * @brief Constructs a Mobius warp animation.
   * @param params Reference to the MobiusParams to animate.
   * @param scale The magnitude of the warp effect.
   * @param duration Duration of the warp.
   * @param options Repeat and the per-cycle easing.
   */
  HS_HOT_INLINE MobiusWarpBase(math::MobiusParams &params, float scale,
                               int duration, const Options &options = {})
      : ScaledPhaseBase<Derived>(scale, duration, options.repeat,
                                 options.easing),
        params(params) {
    HS_CHECK(std::isfinite(scale), "Mobius warp scale must be finite");
  }

  /**
   * @brief Publishes each step's angle and magnitude.
   * @param angle Receives the angle written into b, radians.
   * @param magnitude Receives the magnitude written into b.
   * @details Both referents must outlive the animation.
   */
  void bind_phase(float &angle, float &magnitude) {
    angle_out = &angle;
    magnitude_out = &magnitude;
  }

  /**
   * @brief Steps the animation, updating param b.
   * @param canvas The canvas buffer (forwarded to the base step).
   */
  void step(Canvas &canvas) override {
    FiniteParamAnimationBase<Derived>::step(canvas);
    float progress = this->eased_progress();
    float angle = progress * 2 * math::PI_F;
    const float s = this->live_scale();
    Derived::write_b(params.get(), s, angle);
    if (angle_out != nullptr) {
      *angle_out = angle;
      *magnitude_out = s;
    }
  }

private:
  std::reference_wrapper<math::MobiusParams>
      params;                     /**< Mobius params to animate. */
  float *angle_out = nullptr;     /**< Optional published angle. */
  float *magnitude_out = nullptr; /**< Optional published magnitude. */
};

/** @brief Repeating phase and magnitude driver for a lens generator. */
class LensPhase : public ScaledPhaseBase<LensPhase> {
public:
  /** @brief Constructs the clock driver.
   * @param angle Receives the phase, radians.
   * @param magnitude Receives the horizontal multiplier.
   * @param scale Horizontal multiplier.
   * @param duration Frames per revolution.
   * @param easing Phase easing. */
  LensPhase(float &angle, float &magnitude, float scale, int duration,
            EasingFn easing = math::ease_in_out_sin)
      : ScaledPhaseBase(scale, duration, true, easing), angle(angle),
        magnitude(magnitude) {
    HS_CHECK(std::isfinite(scale), "Lens phase scale must be finite");
  }
  /** @brief Publishes one clock sample. @param canvas Animation canvas. */
  void step(Canvas &canvas) override {
    ScaledPhaseBase::step(canvas);
    const float scale = live_scale();
    angle.get() = eased_progress() * math::TWO_PI_F;
    magnitude.get() = scale;
  }

private:
  std::reference_wrapper<float> angle;     ///< Published phase.
  std::reference_wrapper<float> magnitude; ///< Published multiplier.
};

/**
 * @brief Animates the Mobius parameters for a warping effect pulling the poles
 * together.
 */
class MobiusWarp : public MobiusWarpBase<MobiusWarp> {
public:
  using MobiusWarpBase::MobiusWarpBase;

private:
  friend class MobiusWarpBase<MobiusWarp>;

  static void write_b(math::MobiusParams &params, float scale, float angle) {
    params.b.re = scale * (cosf(angle) - 1.0f);
    params.b.im = scale * sinf(angle);
  }
};

/**
 * @brief Animates the Mobius parameters for a circular warping effect.
 */
class MobiusWarpCircular : public MobiusWarpBase<MobiusWarpCircular> {
public:
  using MobiusWarpBase::MobiusWarpBase;

  /**
   * @brief Writes the b this warp produces at one phase.
   * @param params Coefficients whose b is replaced.
   * @param scale Magnitude of b.
   * @param angle Phase angle, radians.
   */
  static void write_b(math::MobiusParams &params, float scale, float angle) {
    params.b.re = scale * cosf(angle);
    params.b.im = -scale * sinf(angle);
  }
};

/**
 * @brief Continuously modulates Mobius parameters to create an evolving warp.
 * @details Uses independently wrapped channel phases at multiple frequencies.
 *
 * This perpetual animation (duration -1, no repeat) completes only when
 * canceled. The next `Timeline::step()` runs its `.then()` callback.
 */
class MobiusWarpEvolving : public AnimationBase<MobiusWarpEvolving> {
public:
  static constexpr int CHANNEL_COUNT = 8; ///< Animated complex components.
  /// Per-channel phase rate multipliers on `speed`.
  static constexpr float FREQUENCIES[CHANNEL_COUNT] = {
      1.0f, 1.13f, 1.27f, 1.39f, 0.71f, 0.83f, 0.97f, 1.09f};

  /**
   * @brief Constructs a MobiusWarpEvolving animation.
   * @param params The params to animate.
   * @param scale Magnitude of modulation.
   * @param speed Phase advance in radians per frame before scaling by
   *        FREQUENCIES.
   * @note `base` snapshots `params` at construction and is latched at spawn;
   * live edits require a respawn (live `scale`/`speed` go through the setters).
   * @details Channel phases occupy 64 bytes in persistent_arena until its next
   * reset. Copies allocate independent phases; moves transfer the phase block.
   * Copying a moved-from warp yields zero phases.
   */
  MobiusWarpEvolving(math::MobiusParams &params, float scale = 0.5f,
                     float speed = 0.01f)
      : params(params), speed(speed), scale(scale), base(params),
        seed(hs::random()()) {
    HS_CHECK(std::isfinite(scale) && std::isfinite(speed),
             "MobiusWarpEvolving scale and speed must be finite");
    allocate_phases();
  }

  /**
   * @brief Copies `other` with an independently allocated phase block.
   * @param other Source warp.
   */
  MobiusWarpEvolving(const MobiusWarpEvolving &other) noexcept
      : AnimationBase(other), params(other.params), speed(other.speed),
        scale(other.scale), base(other.base), seed(other.seed) {
    if (other.channel_phases)
      other.check_alive();
    allocate_phases();
    copy_phases(other.channel_phases, channel_phases);
  }

  MobiusWarpEvolving &operator=(const MobiusWarpEvolving &other) noexcept {
    if (this == &other)
      return *this;
    if (other.channel_phases)
      other.check_alive();
    AnimationBase::operator=(other);
    params = other.params;
    speed = other.speed;
    scale = other.scale;
    base = other.base;
    seed = other.seed;
    if (!channel_phases)
      allocate_phases();
    else
      check_alive();
    copy_phases(other.channel_phases, channel_phases);
    return *this;
  }

  /**
   * @brief Takes `other`'s phase block, leaving it without one.
   * @param other Source warp.
   */
  MobiusWarpEvolving(MobiusWarpEvolving &&other) noexcept
      : AnimationBase(std::move(other)), params(other.params),
        speed(other.speed), scale(other.scale), base(other.base),
        seed(other.seed),
        channel_phases(std::exchange(other.channel_phases, nullptr)),
        phases_end(std::exchange(other.phases_end, 0)) {
#ifndef NDEBUG
    phases_stamp = other.phases_stamp;
    other.phases_stamp.clear();
#endif
  }

  MobiusWarpEvolving &operator=(MobiusWarpEvolving &&other) noexcept {
    if (this == &other)
      return *this;
    AnimationBase::operator=(std::move(other));
    params = other.params;
    speed = other.speed;
    scale = other.scale;
    base = other.base;
    seed = other.seed;
    channel_phases = std::exchange(other.channel_phases, nullptr);
    phases_end = std::exchange(other.phases_end, 0);
#ifndef NDEBUG
    phases_stamp = other.phases_stamp;
    other.phases_stamp.clear();
#endif
    return *this;
  }

  /**
   * @brief Sets the modulation speed. Non-finite values are ignored.
   * @param speed Phase advance in radians per frame before scaling by
   *        FREQUENCIES.
   */
  void set_speed(float speed) {
    if (std::isfinite(speed))
      this->speed = speed;
  }

  /**
   * @brief Sets the per-channel modulation magnitude.
   * @param scale New magnitude; a non-finite value is ignored.
   */
  void set_scale(float scale) {
    if (std::isfinite(scale))
      this->scale = scale;
  }

  /**
   * @brief Derives a per-channel phase offset from the seed and channel index.
   * @param i Channel index.
   * @return Phase offset in [0, 100) for that channel.
   */
  float phase(int i) const {
    uint32_t h = seed ^ (static_cast<uint32_t>(i) * 2654435761u);
    return (h & 0xFFFF) * (100.0f / 65536.0f);
  }

  /**
   * @brief Steps the animation, modulating all eight Mobius params.
   * @param canvas The canvas buffer (forwarded to the base step).
   */
  void step(Canvas &canvas) override {
    check_alive();
    AnimationBase::step(canvas);
    HS_PROFILE(animation_mobius_step);
    constexpr double PERIOD = 6.283185307179586476925286766559;
    for (int i = 0; i < CHANNEL_COUNT; ++i) {
      const double increment =
          static_cast<double>(speed) * static_cast<double>(FREQUENCIES[i]);
      channel_phases[i] =
          advance_wrapped(channel_phases[i], increment, 0.0, PERIOD);
    }
    float s = scale;

    params.get().a.re =
        base.a.re + sinf(static_cast<float>(channel_phases[0]) + phase(0)) * s;
    params.get().a.im =
        base.a.im + cosf(static_cast<float>(channel_phases[1]) + phase(1)) * s;

    params.get().b.re =
        base.b.re + sinf(static_cast<float>(channel_phases[2]) + phase(2)) * s;
    params.get().b.im =
        base.b.im + cosf(static_cast<float>(channel_phases[3]) + phase(3)) * s;

    params.get().c.re =
        base.c.re + sinf(static_cast<float>(channel_phases[4]) + phase(4)) * s;
    params.get().c.im =
        base.c.im + cosf(static_cast<float>(channel_phases[5]) + phase(5)) * s;

    params.get().d.re =
        base.d.re + sinf(static_cast<float>(channel_phases[6]) + phase(6)) * s;
    params.get().d.im =
        base.d.im + cosf(static_cast<float>(channel_phases[7]) + phase(7)) * s;
  }

private:
  std::reference_wrapper<math::MobiusParams>
      params;  /**< Mobius params to animate. */
  float speed; /**< Radians per frame before scaling by FREQUENCIES. */
  float scale; /**< Magnitude of the per-channel modulation. */
  math::MobiusParams base; /**< Baseline params captured at construction. */
  uint32_t seed;           /**< Seed for the per-channel phase offsets. */
  double *channel_phases = nullptr; /**< Wrapped channel phases (radians). */
  size_t phases_end = 0;            /**< Arena offset past the phase block. */
#ifndef NDEBUG
  ArenaBlockStamp phases_stamp;
#endif

  /** @brief Allocates and stamps an independent phase block. */
  void allocate_phases() {
    channel_phases = persistent_arena.make_n<double>(CHANNEL_COUNT);
    phases_end = persistent_arena.get_offset();
#ifndef NDEBUG
    phases_stamp.record(persistent_arena);
#endif
  }

  /** @brief Traps if the phase block was reclaimed while the warp is live. */
  void check_alive() const {
    HS_CHECK(persistent_arena.get_offset() >= phases_end,
             "MobiusWarpEvolving: phase arena rewound under a live warp");
#ifndef NDEBUG
    HS_CHECK(phases_stamp.block_alive(channel_phases,
                                      CHANNEL_COUNT * sizeof(double)),
             "MobiusWarpEvolving: phase storage reclaimed under a live warp");
#endif
  }

  /** @brief Copies src's phases into dst; a moved-from (null) src zero-fills. */
  static void copy_phases(const double *src, double *dst) {
    if (src)
      std::copy_n(src, CHANNEL_COUNT, dst);
    else
      std::fill_n(dst, CHANNEL_COUNT, 0.0);
  }
};

/**
 * @brief A ripple wavelet at one instant: what ripple_transform() reads.
 */
using RippleWave = RippleKernel::Wave;

/**
 * @brief Parameters for a ripple wave effect: its wave and where the wave
 * stood before its last step.
 */
struct RippleParams : RippleWave {
  float previous_amplitude = 0.0f; /**< Amplitude before the last step. */
  float previous_phase = 0.0f;     /**< Phase before the last step. */

  /** @brief Carries prepare_frame()'s refresh_from() hook. */
  static constexpr bool NEEDS_REFRESH_FROM = true;
  /** @brief Carries prepare_frame()'s sync() hook. */
  static constexpr bool NEEDS_SYNC = true;

  /**
   * @brief Refreshes live-tunable config from a template snapshot.
   * @param t Template params carrying the current slider values.
   * @details Copies only the shape fields. `amplitude` is excluded: Ripple
   * publishes the enveloped value every step.
   */
  void refresh_from(const RippleParams &t) {
    decay = t.decay;
    thickness = t.thickness;
  }

  /**
   * @brief The ripple at a fraction of its last step.
   * @param u 0 before the step, 1 after it.
   * @return A copy with amplitude and phase lerped to @p u and the
   * fast-reject bounds of that phase.
   */
  HS_FLASH_MEMBER RippleParams during_step(float u) const {
    RippleParams at = *this;
    at.amplitude = previous_amplitude + (amplitude - previous_amplitude) * u;
    at.phase = previous_phase + (phase - previous_phase) * u;
    at.sync();
    return at;
  }

  /** @brief Bounds on the wavelet `(1 - t^2) exp(-t^2 / 2)` over a range. */
  struct WaveletBounds {
    float level;     ///< Largest magnitude.
    float slope;     ///< Largest slope magnitude.
    float curvature; ///< Largest second-derivative magnitude.
  };
  /** @brief Bounds over the whole wavelet. */
  static constexpr WaveletBounds WAVELET{1.0f, 1.3802f, 3.0f};
  /** @brief Wavelet argument magnitude from which WAVELET_TAIL holds. */
  static constexpr float WAVELET_TAIL_START = 2.5f;
  /** @brief Bounds over the wavelet's tails. */
  static constexpr WaveletBounds WAVELET_TAIL{0.2307f, 0.3570f, 0.3488f};
  /** @brief Wavelet magnitude 15 exp(-8) at `RippleKernel::SUPPORT_HALF_WIDTHS`. */
  static constexpr float WAVELET_SUPPORT_STEP = 0.0050320f;

  /**
   * @brief Bound on how far the ripple's rotation of any point changes over
   * its last step.
   * @param bounds Bounds of the wavelet range the point stays in.
   * @return Amplitude and phase contributions in radians, using the range's
   * steepest slope. Excludes jumps at the wavelet support edge and at
   * `NEGLIGIBLE_AMPLITUDE`.
   */
  HS_FLASH_MEMBER float step_arc(const WaveletBounds &bounds = WAVELET) const {
    const float peak = fmaxf(fabsf(amplitude), fabsf(previous_amplitude));
    return fabsf(amplitude - previous_amplitude) * bounds.level +
           peak * bounds.slope * 2.0f / half_width() *
               fabsf(phase - previous_phase);
  }

  /**
   * @brief Bound on how far the ripple's rotation of any point strays from
   * the chord between its endpoint rotations over the last step.
   * @param bounds Bounds of the wavelet range the point stays in.
   * @return One eighth of the rotation's largest second derivative over the
   * step plus the wavelet's support-edge jump, in radians. Excludes the
   * jump at `NEGLIGIBLE_AMPLITUDE`.
   */
  HS_FLASH_MEMBER float bend_arc(const WaveletBounds &bounds = WAVELET) const {
    const float peak = fmaxf(fabsf(amplitude), fabsf(previous_amplitude));
    const float sweep = 2.0f / half_width() * fabsf(phase - previous_phase);
    return 0.125f * sweep *
               (2.0f * fabsf(amplitude - previous_amplitude) * bounds.slope +
                peak * bounds.curvature * sweep) +
           peak * WAVELET_SUPPORT_STEP;
  }
};

/**
 * @brief Animates a single ripple event: expanding outward and fading away.
 */
class Ripple : public AnimationBase<Ripple> {
public:
  /**
   * @brief Constructs a Ripple animation.
   * @param params Ripple parameters to animate. The initial `params.amplitude`
   *        scales the attack/decay envelope. Construction resets it to zero
   *        and subsequent steps overwrite it.
   * @param center Direction the ripple radiates from; normalized here. A zero
   *        center traps.
   * @param speed How fast the waves travel.
   * @param duration How long the ripple lasts in frames.
   */
  Ripple(RippleParams &params, const math::Vector &center, float speed = 0.2f,
         int duration = 100)
      : AnimationBase(duration, false), params(params), speed(speed),
        peak_amplitude(params.amplitude) {
    HS_CHECK(duration >= 2, "Ripple duration must be >= 2");
    HS_CHECK(std::isfinite(speed), "Ripple speed must be finite");
    HS_CHECK(math::finite(center), "Ripple center must be finite");
    HS_CHECK(std::isfinite(params.amplitude),
             "Ripple peak amplitude must be finite");
    this->params.get().center = center.normalized();
    this->params.get().phase = 0.0f;
    this->params.get().amplitude = 0.0f;
    this->params.get().previous_phase = 0.0f;
    this->params.get().previous_amplitude = 0.0f;
    this->params.get().sync();
  }

  /**
   * @brief Steps the ripple: advances the wave and updates its envelope.
   * @param canvas The canvas buffer (forwarded to the base step).
   */
  void step(Canvas &canvas) override {
    AnimationBase::step(canvas);
    settle();

    float progress = static_cast<float>(t) / duration;
    float envelope = 0.0f;

    // Past the duration the envelope is pinned to 0, so skip the wave work; the
    // amplitude is still published below so the last frame renders nothing.
    if (t < static_cast<uint32_t>(duration)) {
      params.get().phase += speed;

      // Attack: fast ramp over ~10% of duration, squared for a parabolic ease-in.
      float attack_dur = 0.1f;
      float attack = std::min(progress / attack_dur, 1.0f);
      attack = attack * attack;

      float decay = 1.0f - progress;

      envelope = attack * decay;

      params.get().sync();
    }

    params.get().amplitude = peak_amplitude * envelope;
  }

  /** @brief Holds the current wave across the column sweep. */
  HS_FLASH_MEMBER void step_paused(Canvas &) override { settle(); }

private:
  /** @brief Copies the current wave to the start of the step. */
  void settle() {
    params.get().previous_phase = params.get().phase;
    params.get().previous_amplitude = params.get().amplitude;
  }

  std::reference_wrapper<RippleParams> params; /**< Ripple params to animate. */
  float speed;          /**< Wave travel speed (phase increment per frame). */
  float peak_amplitude; /**< Attack/decay envelope scale. */
};

/**
 * @brief Periodic C2 trajectory for a nonperiodic noise field's time coordinate.
 * @details A 4096-unit phase loop is linear over [-960, 960] and turns smoothly
 * at coordinate extrema +/-1000. Finite seeds are interpreted modulo the
 * loop; non-finite seeds initialize the clock to zero.
 */
class NoiseTimeLoop {
public:
  /**
   * @brief Starts the loop at a seed time.
   * @param initial_time Seed, taken modulo the loop; non-finite starts at 0.
   */
  explicit NoiseTimeLoop(float initial_time)
      : phase(std::isfinite(initial_time)
                  ? advance_wrapped(0.0, initial_time, -double(HALF_PERIOD),
                                    2.0 * HALF_PERIOD)
                  : 0.0) {}

  /**
   * @brief Advances the trajectory. @pre speed is finite and nonzero.
   * @param speed Phase step this frame.
   * @return The noise time coordinate.
   */
  float advance(float speed) {
    HS_PROFILE(animation_noise_clock);
    phase =
        advance_wrapped(phase, speed, -double(HALF_PERIOD), 2.0 * HALF_PERIOD);
    const float magnitude = static_cast<float>(std::fabs(phase));
    float value;
    if (magnitude <= CENTER - BLEND_HALF_WIDTH) {
      value = magnitude;
    } else if (magnitude >= CENTER + BLEND_HALF_WIDTH) {
      value = HALF_PERIOD - magnitude;
    } else {
      const float u = (magnitude - CENTER) * (1.0f / BLEND_HALF_WIDTH);
      const float u2 = u * u;
      value = (CENTER - 0.375f * BLEND_HALF_WIDTH) +
              BLEND_HALF_WIDTH * u2 * (0.125f * u2 - 0.75f);
    }
    return phase < 0.0 ? -value : value;
  }

private:
  static constexpr float HALF_PERIOD = 2048.0f;
  static constexpr float CENTER = HALF_PERIOD * 0.5f;
  static constexpr float BLEND_HALF_WIDTH = 64.0f;
  double phase;
};

/** @brief Parameters for noise transformation. */
struct NoiseParams {
  float amplitude = 0.5f;      /**< Noise output amplitude. */
  float speed = 1.0f;          /**< Temporal evolution speed. */
  float frequency = 0.125f;    /**< Spatial frequency of the noise. */
  float time = 0.0f;           /**< Published noise sampling coordinate. */
  float scale = 4.0f;          /**< Spatial scale factor. */
  mutable FastNoiseLite noise; /**< Backing generator; mutable for lazy
                                  init/updates. */
  int seed = 1337; /**< Generator seed, mirrored from set_seed(); FastNoiseLite
                      keeps it private and its own default is 1337. */

  /** @brief Carries prepare_frame()'s refresh_from() hook. */
  static constexpr bool NEEDS_REFRESH_FROM = true;
  /** @brief Carries prepare_frame()'s sync() hook. */
  static constexpr bool NEEDS_SYNC = true;

  /**
   * @brief Constructs noise params with an OpenSimplex2 generator.
   */
  NoiseParams() { noise.SetNoiseType(FastNoiseLite::NoiseType_OpenSimplex2); }

  /**
   * @brief Syncs the generator's frequency with the `frequency` field.
   */
  void sync() const { noise.SetFrequency(frequency); }

  /**
   * @brief Seeds the generator and mirrors the value in `seed`.
   * @param s Seed to install.
   * @details Setting `noise.SetSeed()` directly leaves `seed` stale.
   */
  void set_seed(int s) {
    seed = s;
    noise.SetSeed(s);
  }

  /**
   * @brief Refreshes live-tunable config from a template snapshot.
   * @param t Template params carrying the current slider values.
   * @details Copies the slider-driven fields but not the `time` axis or the
   * backing generator, so a live edit reaches a spawned entity without resetting
   * its phase.
   */
  void refresh_from(const NoiseParams &t) {
    amplitude = t.amplitude;
    speed = t.speed;
    frequency = t.frequency;
    scale = t.scale;
  }
};

/** @brief Publishes finite, nonzero-speed noise-clock samples.
 * @tparam P Parameter block exposing speed and time.
 * @param params Live noise parameters.
 * @param clock Bounded phase state. */
template <typename P>
HS_HOT_INLINE inline void advance_noise_clock(std::reference_wrapper<P> params,
                                              NoiseTimeLoop &clock) {
  const float speed = params.get().speed;
  if (std::isfinite(speed) && speed != 0.0f)
    params.get().time = clock.advance(speed);
}

/**
 * @brief Animates a noise parameter block along a bounded, smoothly reversing
 * loop.
 * @details Captures time as the initial loop phase; later writes to time do not
 * reseed the clock. Zero and non-finite speeds preserve the published value.
 * @tparam P Parameter block exposing speed and time.
 */
template <typename P> class NoiseLoop : public AnimationBase<NoiseLoop<P>> {
public:
  /**
   * @brief Constructs a noise-loop animation.
   * @param params Reference to the parameter block to animate.
   * @param duration Duration in frames (-1 for indefinite).
   */
  NoiseLoop(P &params, int duration = -1)
      : AnimationBase<NoiseLoop>(duration, false), params(params),
        clock(params.time) {
    if (!std::isfinite(params.time))
      params.time = 0.0f;
  }

  /**
   * @brief Steps the animation, advancing the noise time field.
   * @param canvas The canvas buffer (forwarded to the base step).
   * @details `speed` is re-read from the live params every step, so a
   * non-finite one is ignored and the time axis held rather than poisoned.
   */
  void step(Canvas &canvas) override {
    AnimationBase<NoiseLoop>::step(canvas);
    advance_noise_clock(params, clock);
  }

private:
  std::reference_wrapper<P> params; /**< Noise params to animate. */
  NoiseTimeLoop clock;
};

/** @brief Animates NoiseParams along the bounded noise loop. */
using Noise = NoiseLoop<NoiseParams>;

/**
 * @brief Parameters for a spherical-cap bump displacement field.
 */
struct BumpParams {
  math::Vector center; /**< Bump center direction (unit vector). */
  math::Vector axis;   /**< Oriented stack axis the drape push acts along. */
  float radius = 0.5f; /**< Angular radius of the bump footprint (radians). */
  float amplitude =
      1.0f; /**< Drape gain; the weight saturates at full boundary clearance for gains > 1. */
  float envelope = 0.0f; /**< Footprint scale in [0, 1]. */
  float cos_radius =
      1.0f; /**< Cached cos(radius * envelope) fast-reject bound. */
  math::Vector previous_center;   /**< Center before the latest fall step. */
  float previous_envelope = 0.0f; /**< Envelope before the latest fall step. */

  /** @brief Carries prepare_frame()'s refresh_from() hook. */
  static constexpr bool NEEDS_REFRESH_FROM = true;
  /** @brief Carries prepare_frame()'s sync() hook. */
  static constexpr bool NEEDS_SYNC = true;

  /**
   * @brief Refreshes the effective-radius fast-reject bound.
   */
  void sync() { cos_radius = cosf(std::min(radius * envelope, math::PI_F)); }

  /**
   * @brief Refreshes live-tunable config from a template snapshot.
   * @param t Template params carrying the current slider values.
   * @details Copies only the drape gain; the footprint and lifecycle fields
   * belong to the spawned fall.
   */
  void refresh_from(const BumpParams &t) { amplitude = t.amplitude; }

  /**
   * @brief Upper bound on |bump_field| for this entity.
   * @return The effective footprint radius (the drape push is capped at the
   * boundary clearance).
   */
  float field_bound() const { return radius * envelope; }
};

/**
 * @brief Animates one bump falling from the world north pole to the south
 * pole along a fixed-azimuth meridian, in screen space.
 * @tparam CAP Sub-frame capacity of the orientation the push axis tracks.
 */
template <int CAP = 4> class BallDrop : public AnimationBase<BallDrop<CAP>> {
public:
  /**
   * @brief Constructs a BallDrop animation.
   * @param params Bump params to animate. Radius is spawn-time; amplitude is
   *        the live drape gain refreshed by prepare_frame().
   * @param orientation Frame whose oriented normal is the displaced stack's
   *        axis (the direction the bump pushes along); retained by pointer, so
   *        it must outlive the animation. The fall path itself is world-fixed.
   * @param normal Un-oriented stack axis.
   * @param azimuth Meridian the bump falls along (radians).
   * @param duration Fall time in frames.
   */
  BallDrop(BumpParams &params, const math::Orientation<CAP> &orientation,
           const math::Vector &normal, float azimuth, int duration)
      : AnimationBase<BallDrop<CAP>>(duration, false), params(params),
        orientation(&orientation), normal(normal), azimuth(azimuth) {
    HS_CHECK(duration >= 2, "BallDrop duration must be >= 2");
    HS_CHECK(std::isfinite(azimuth), "BallDrop azimuth must be finite");
    HS_CHECK(math::finite(normal), "BallDrop normal must be finite");
    HS_CHECK(std::isfinite(params.radius) && params.radius > 0.0f,
             "BallDrop needs a finite positive bump radius");
    params.envelope = 0.0f;
    params.previous_envelope = 0.0f;
    params.sync();
  }

  // The orientation is borrowed every frame; reject a temporary.
  BallDrop(BumpParams &params, const math::Orientation<CAP> &&orientation,
           const math::Vector &normal, float azimuth, int duration) = delete;

  /**
   * @brief Steps the fall: advances the bump's colatitude down the world
   * frame, re-derives the displacement axis from the stack's current
   * orientation, and ramps the pole-edge envelope so the bump emerges from
   * and vanishes into the poles smoothly.
   * @param canvas Frame canvas, forwarded to the base step.
   * @details The center and envelope the step replaces become the previous
   * ones; the first step has none and starts both at the new values.
   */
  void step(Canvas &canvas) override {
    AnimationBase<BallDrop<CAP>>::step(canvas);
    float progress =
        std::min(static_cast<float>(this->t) / this->duration, 1.0f);
    float phi = progress * math::PI_F;
    BumpParams &p = params.get();
    p.previous_center = p.center;
    p.previous_envelope = p.envelope;
    p.center = math::Vector(sinf(phi) * cosf(azimuth), cosf(phi),
                            sinf(phi) * sinf(azimuth));
    p.axis = math::make_basis(orientation->get(), normal).v;
    p.envelope = math::quintic_kernel(progress / EDGE_FRACTION) *
                 math::quintic_kernel((1.0f - progress) / EDGE_FRACTION);
    if (this->t == 1)
      settle();
    p.sync();
  }

  /** @brief Holds the current bump across the column sweep. */
  HS_FLASH_MEMBER void step_paused(Canvas &) override { settle(); }

  /** @brief Drops the fall's previous state, so the current one stands for
   *  both. */
  void settle() {
    BumpParams &p = params.get();
    p.previous_center = p.center;
    p.previous_envelope = p.envelope;
  }

private:
  static constexpr float EDGE_FRACTION =
      0.15f; /**< Fade window at either pole, as a fraction of the fall. */

  std::reference_wrapper<BumpParams> params; /**< Bump params to animate. */
  const math::Orientation<CAP>
      *orientation;    /**< Stack frame the push axis tracks; not owned. */
  math::Vector normal; /**< Un-oriented stack axis. */
  float azimuth;       /**< Fall meridian (radians). */
};

/**
 * @brief Parameters for a two-octave product noise field.
 */
struct NoiseProductParams {
  float amplitude = 0.0f;      /**< Field output amplitude. */
  float scale1 = 1.5f;         /**< Spatial frequency of the envelope octave. */
  float scale2 = 3.0f;         /**< Spatial frequency of the detail octave. */
  float speed = 0.03f;         /**< Loop phase advance per frame. */
  float time = 0.0f;           /**< Published noise sampling coordinate. */
  mutable FastNoiseLite noise; /**< Backing generator. */

  /** @brief Spatial offset decorrelating octave 2 from octave 1 at equal scales. */
  static constexpr float OCTAVE2_OFFSET = 50.0f;

  /** @brief Samples the envelope octave.
   * @param p Spatial sample point.
   * @param sample_time Noise time coordinate.
   * @return Envelope value. */
  HS_HOT_INLINE float octave1(const math::Vector &p, float sample_time) const {
    return noise.GetNoise(p.x * scale1, p.y * scale1,
                          p.z * scale1 + sample_time);
  }

  /** @brief Samples the detail octave.
   * @param p Spatial sample point.
   * @param sample_time Noise time coordinate.
   * @return Detail value. */
  HS_HOT_INLINE float octave2(const math::Vector &p, float sample_time) const {
    return noise.GetNoise(p.x * scale2 + OCTAVE2_OFFSET, p.y * scale2,
                          p.z * scale2 + sample_time);
  }

  /** @brief Carries prepare_frame()'s refresh_from() hook. */
  static constexpr bool NEEDS_REFRESH_FROM = true;
  /** @brief No derived state, so no prepare_frame() sync() hook. */
  static constexpr bool NEEDS_SYNC = false;

  /**
   * @brief Constructs params with an OpenSimplex2 generator at frequency 1.
   */
  NoiseProductParams() {
    noise.SetNoiseType(FastNoiseLite::NoiseType_OpenSimplex2);
    noise.SetFrequency(1.0f);
  }

  /**
   * @brief Refreshes live-tunable config from a template snapshot.
   * @param t Template params carrying the current slider values.
   * @details Copies the slider-driven fields but not the `time` axis or the
   * backing generator, so a live edit reaches a spawned entity without
   * resetting its phase.
   */
  void refresh_from(const NoiseProductParams &t) {
    amplitude = t.amplitude;
    scale1 = t.scale1;
    scale2 = t.scale2;
    speed = t.speed;
  }

  /**
   * @brief Upper bound on |noise_product_field| for this entity.
   * @return |amplitude| (|n1 * n2| <= 1).
   */
  float field_bound() const { return std::fabs(amplitude); }
};

/** @brief Animates NoiseProductParams along the bounded noise loop. */
using NoiseProduct = NoiseLoop<NoiseProductParams>;

} // namespace Animation
