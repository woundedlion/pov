/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/**
 * @file choreography.h
 * @brief ChoreographedEffect: preset choreography and schema-versioned parameter
 *        snapshots over one Params type.
 */

#include <cmath>
#include <cstdint>
#include <type_traits>
#include <utility>
#include <variant>

#include "core/animation/animation.h"
#include "core/control/presets.h"
#include "core/control/choreography_hooks.h"
#include "core/control/fields.h"
#include "core/platform/hash_constants.h"
#include "core/platform/platform.h"
#include "core/math/easing.h"
#include "core/render/canvas.h"

/**
 * @brief Base class for an effect driven by one parameter struct that cycles
 *        through a list of presets.
 * @details Each preset holds for its authored dwell, then moves to the next
 * by its departure policy: Snap switches at once, Lerp interpolates the
 * parameters, Fade and Collapse switch at eased progress 0.5, Crumble and
 * Melt drain the source and bring the target in with a second fall, and
 * Circle adopts the target on its first step.
 * Manual preset selection always snaps. The live parameters can be saved and
 * restored as snapshots tagged with `PARAMETER_SCHEMA_VERSION`.
 *
 * `Derived` must provide:
 * - `PARAMETER_SCHEMA_VERSION` and either `PRESET_DWELL_FRAMES` for a uniform
 *   dwell or `PRESET_DWELLS` in preset order.
 * - Parameter descriptions through the `PARAMETER_FIELDS` hook binding or
 *   `Params::FIELDS`, or validation through the `VALID_PARAMS` hook binding.
 * - `static consteval auto choreography_hooks()` returning a `Control::HookSet`
 *   owned by `HookOwner`. An empty binding list selects the base defaults.
 * - Its presets as `PresetEntry` rows in a `PRESETS` array, or through the
 *   `PRESET_ROW` hook binding with `PRESET_IDS` naming its rows. An effect
 *   with `PRESETS` may also declare `PRESET_IDS`, one per row. With none of
 *   these the effect has a single preset.
 * - Polar departures require `PRESET_IDS`, a `PRESET_OPACITY` binding, and
 *   `step_choreography()` every frame after the transition's step; that call
 *   adopts the target.
 *   Polar, frozen and Circle departures require `supports_departure()` and
 *   `release_departure()`. Timed Circles require `capture_circle_source()`.
 *
 * `Derived` calls `begin_choreography()` once from init(), then either calls
 * `step_choreography()` every frame or, without polar departures,
 * `advance_preset()` on its own schedule.
 * For frozen or polar departures, `Derived` clears `transition.pending` after
 * each draw. While
 * `(transition.holding() || transition.holding_arrival()) &&
 * !transition.pending`, it calls `step_frozen(canvas)` in place of
 * `timeline.step(canvas)`. Any caller of `step_frozen()` must provide
 * `capture_frozen_lerp()`.
 *
 * `Control::HookBinding` registers hooks with signature and declaration
 * ownership checks at construction.
 *
 * Optional bindings in `Control::ChoreographyHook`:
 * - `BLEND_PARAMS`: `void(float)` applies interpolated parameters.
 * - `PRESET_HEIGHT`: `void(float)` applies the latitude scale of a Collapse.
 * - `PRESET_OPACITY`: `void(float)` applies the opacity of a Fade, Crumble, or Melt.
 * - `ADOPT_PARAMS`: `void(const Params &)` installs snap and restore targets
 *   and handles timed transitions when `FINISH_BLEND` is unbound.
 * - `TRANSITION_ADMITTED`: static `bool(const Params &from, const Params &to)`
 *   returns false to refuse an automatic timed departure.
 * - `TRANSITION_ARMED`: `void(const Params &)` observes a Lerp's target.
 * - `FINISH_BLEND`: `void(const Params &)` adopts the target at the end of a
 *   Lerp, the midpoint of a Fade or Collapse, the clear step of a Crumble or
 *   Melt, or the first step of a Circle.
 * - `PRESET_PARAMS`: `Params(size_t)` computes a preset's parameters.
 * - `INITIAL_PARAMS`: static `Params()` supplies startup parameters.
 * - `AFTER_PROFILE_PRESET`: `void()` runs after selecting a profiling preset.
 * @tparam Derived The effect class deriving from this base.
 * @tparam ParamsT The effect's parameter struct.
 * @tparam HookOwner Type declaring the hook list; defaults to Derived.
 */
template <typename Derived, typename ParamsT, typename HookOwner = Derived>
class ChoreographedEffect : public Effect {
public:
  using Params = ParamsT; ///< The effect's parameter aggregate.

  /**
   * @brief Uses the parameter aggregate's static descriptions when present.
   * @return `Params::FIELDS`.
   */
  static constexpr auto parameter_fields()
    requires requires { Params::FIELDS; }
  {
    return Params::FIELDS;
  }

  /**
   * @brief Validates through the bound `VALID_PARAMS` hook, else the described field ranges.
   * @param value Parameters to check.
   * @return True when the parameters are valid.
   */
  static constexpr bool valid_params(const Params &value) {
    return valid_params_of(value);
  }

  /** @brief A parameter set tagged with the schema version that produced it. */
  struct ParameterSnapshot {
    /** `Derived::PARAMETER_SCHEMA_VERSION` at capture time. */
    uint32_t schema_version;
    Params params; /**< The captured parameter values. */
  };

  /**
   * @brief Captures the live parameters with the effect's schema version.
   * @return A snapshot restore_parameters() accepts while the effect's schema
   *         version is unchanged.
   */
  ParameterSnapshot serialize_parameters() const {
    return {Derived::PARAMETER_SCHEMA_VERSION, params};
  }

  /**
   * @brief Replaces the live parameters with a snapshot's.
   * @details Rejects, changing nothing, a snapshot with a different
   * `PARAMETER_SCHEMA_VERSION` or invalid parameters. On success any
   * transition in progress is cancelled and the dwell restarts; a cancelled
   * departure, other than a Lerp, that had not adopted its target returns to
   * the preset it was leaving.
   * @param snapshot Snapshot to restore.
   * @return True when the snapshot's schema version matches and its parameters
   *         are valid, false otherwise.
   */
  bool restore_parameters(const ParameterSnapshot &snapshot) {
    if (snapshot.schema_version != Derived::PARAMETER_SCHEMA_VERSION ||
        !valid_params_of(snapshot.params))
      return false;
    end_transition();
    adopt_target(snapshot.params);
    preset_dwell_remaining = preset_dwell(preset_index);
    return true;
  }

#if HS_ENABLE_EFFECT_CONTROL_API
  /**
   * @brief Selects and pauses one authored preset for profiling.
   * @param index Authored preset index.
   */
  void profile_select_preset(size_t index) {
    this->select_profile_preset(index, authored_preset_count());
    if constexpr (has_hook<Control::ChoreographyHook::AFTER_PROFILE_PRESET>())
      invoke_hook<Control::ChoreographyHook::AFTER_PROFILE_PRESET>();
  }

#ifdef HS_PROFILE_PRESET_TRANSITION
  /** @brief Starts the selected preset's segue on the first frame. */
  void profile_begin_preset_transition() { hold_initial_preset(0); }
#endif
#endif

  /**
   * @brief Number of presets the effect defines.
   * @return Authored preset count.
   */
  static consteval size_t authored_preset_count() { return preset_count_of(); }

  /** @brief How the preset at @p index moves to the next one; Snap for an
      effect with no preset rows.
   * @param index Preset index.
   * @return The preset's departure.
   */
  static constexpr Segue::Preset::Departure preset_departure(size_t index) {
    return preset_row(index).segue;
  }

  /** @brief Duration of an authored preset before automatic departure.
   * @param index Preset number.
   * @return Hold duration in frames. */
  static constexpr uint16_t preset_dwell(size_t index) {
    if constexpr (requires { Derived::PRESET_DWELLS; }) {
      static_assert(Derived::PRESET_DWELLS.size() == preset_count_of(),
                    "PRESET_DWELLS must hold one dwell per preset");
      return Derived::PRESET_DWELLS[index];
    } else
      return Derived::PRESET_DWELL_FRAMES;
  }

  /** @brief Conservative show budget: all dwells plus every departure
      except the last preset's. Completing a timed segue also consumes the
      next dwell's first frame, leaving one slack frame per included departure.
   * @return Conservative frame budget through the final dwell.
   */
  static consteval size_t cycle_frames() {
    size_t frames = 0;
    for (size_t index = 0; index < preset_count_of(); ++index)
      frames += preset_dwell(index);
    for (size_t index = 0; index + 1 < preset_count_of(); ++index)
      frames += Segue::Preset::frames(preset_departure(index));
    return frames;
  }

#if defined(__EMSCRIPTEN__) || HS_ENABLE_TEST_HOOKS
  /** @brief Finishes an unpaused Lerp without disturbing deferred departures. */
  void settlePresetBlend() override {
    if (!anims_paused && transition.active && !transition.defers_adoption)
      change_preset(preset_index, PresetChangeOrigin::SYNCHRONIZED);
  }

  /** @brief Arms an authored edge before its first draw.
   * @param from Origin preset index.
   * @param to Destination preset index.
   * @return True when the authored timed edge is armed.
   * @details Success selects `from` and resumes preset advancement.
   * A refused arming can leave `from` selected and preset advancement paused.
   * An invalid edge changes nothing. */
  bool start_document_transition(size_t from, size_t to) {
    if (authored_preset_count() < 2 || from >= authored_preset_count() ||
        to != (from + 1) % authored_preset_count() ||
        Segue::Preset::frames(preset_departure(from)) == 0)
      return false;
    if (!timeline.discard_unpinned(&transition.serial) ||
        !this->selectPreset(from) || !advance_preset())
      return false;
    this->setAnimationsPaused(false);
    return true;
  }
#endif

#if HS_ENABLE_TEST_HOOKS
  /** @brief Resolves the production preset row parameters.
   * @param index Preset index.
   * @return Parameters from the resolved preset row. */
  static Params test_preset_params(size_t index) {
    return preset_row(index).params;
  }
#endif

protected:
  /** @brief Whether an explicit hook binding is present.
   * @tparam Kind Customization point.
   * @return True for a bound hook. */
  template <Control::ChoreographyHook Kind> static consteval bool has_hook() {
    return decltype(Derived::choreography_hooks())::template HAS<Kind>;
  }

  /** @brief Calls an explicitly bound hook.
   * @tparam Kind Customization point.
   * @tparam Args Argument types.
   * @param args Hook arguments.
   * @return Hook result. */
  template <Control::ChoreographyHook Kind, typename... Args>
  constexpr decltype(auto) invoke_hook(Args &&...args) {
    return decltype(Derived::choreography_hooks())::template invoke<Kind>(
        derived(), std::forward<Args>(args)...);
  }

  /** @brief Whether hook-provided or embedded parameter descriptions exist.
   * @return True when fields are available. */
  static consteval bool has_parameter_fields() {
    return has_hook<Control::ChoreographyHook::PARAMETER_FIELDS>() ||
           requires { Params::FIELDS; };
  }

  /** @brief Resolves parameter descriptions from the bound hook or Params.
   * @return The parameter field descriptions. */
  static constexpr auto parameter_fields_of() {
    if constexpr (has_hook<Control::ChoreographyHook::PARAMETER_FIELDS>())
      return decltype(Derived::choreography_hooks())::template invoke_static<
          Control::ChoreographyHook::PARAMETER_FIELDS>();
    else
      return Params::FIELDS;
  }

  /** @brief Validates parameters through the bound hook or field descriptions.
   * @param value Parameter state to check.
   * @return True when the state is valid. */
  static constexpr bool valid_params_of(const Params &value) {
    if constexpr (has_hook<Control::ChoreographyHook::VALID_PARAMS>())
      return decltype(Derived::choreography_hooks())::template invoke_static<
          Control::ChoreographyHook::VALID_PARAMS>(value);
    else
      return Control::valid_fields(value, parameter_fields_of());
  }

  /** @brief Adopts a target through its hook or default assignment.
   * @param target Target parameter state. */
  void adopt_target(const Params &target) {
    if constexpr (has_hook<Control::ChoreographyHook::ADOPT_PARAMS>())
      invoke_hook<Control::ChoreographyHook::ADOPT_PARAMS>(target);
    else
      adopt_params(target);
  }

  /** @brief Finishes a transition through its hook or target adoption.
   * @param target Final parameter state. */
  void finish_target(const Params &target) {
    if constexpr (has_hook<Control::ChoreographyHook::FINISH_BLEND>())
      invoke_hook<Control::ChoreographyHook::FINISH_BLEND>(target);
    else
      adopt_target(target);
  }

  /** @brief Rejects bindings to inherited choreography defaults.
   * @tparam Kind Customization point.
   * @tparam Default Inherited default function pointer. */
  template <Control::ChoreographyHook Kind, auto Default>
  static consteval void reject_default_binding() {
    if constexpr (has_hook<Kind>()) {
      constexpr auto FUNCTION =
          decltype(Derived::choreography_hooks())::template function<Kind>();
      if constexpr (std::is_same_v<std::remove_cv_t<decltype(FUNCTION)>,
                                   decltype(Default)>)
        static_assert(FUNCTION != Default,
                      "choreography hooks: bound inherited default");
    }
  }

  /** @brief Checks optional bindings against inherited defaults. */
  static consteval void validate_hook_defaults() {
    reject_default_binding<Control::ChoreographyHook::ADOPT_PARAMS,
                           &ChoreographedEffect::adopt_params>();
    reject_default_binding<Control::ChoreographyHook::TRANSITION_ARMED,
                           &ChoreographedEffect::transition_armed>();
    reject_default_binding<Control::ChoreographyHook::VALID_PARAMS,
                           &ChoreographedEffect::valid_params>();
    if constexpr (has_parameter_fields()) {
      reject_default_binding<Control::ChoreographyHook::BLEND_PARAMS,
                             &ChoreographedEffect::blend_params>();

      if constexpr (requires { Params::FIELDS; })
        reject_default_binding<Control::ChoreographyHook::PARAMETER_FIELDS,
                               &ChoreographedEffect::parameter_fields>();
    }
  }

  /** @return The outgoing preset until a non-Lerp transition adopts its
   *          target, otherwise the committed preset. */
  HS_SIZE_FLASH_MEMBER size_t displayed_preset_index() const override {
    return transition.active && transition.defers_adoption &&
                   !transition.adopted
               ? transition.from_index
               : preset_index;
  }

  using Effect::register_described_params;

  /** @brief Registers the derived effect's typed parameter descriptions. */
  HS_SIZE_FLASH_MEMBER void register_described_params() {
    register_described_params<&ChoreographedEffect::parameter_fields_of>(
        params);
  }

  /**
   * @brief Interpolates the derived effect's described parameter members.
   * @param progress Transition progress in [0, 1].
   */
  HS_FLASH_MEMBER void blend_params(float progress) {
    static constexpr auto FIELDS = parameter_fields_of();
    Control::interpolate_fields(params, transition.from, transition.to,
                                progress, FIELDS);
  }

  /** @brief Constructs an inactive transition endpoint.
   * @return Default parameter state. */
  HS_SIZE_FLASH_MEMBER static Params default_endpoint() { return {}; }

  /** @brief An automatic preset transition's endpoints and progress. */
  struct Transition {
    Params from = default_endpoint(); ///< Departure parameters.
    Params to = default_endpoint();   ///< Destination parameters.
    bool active = false;         /**< False when no transition is in flight. */
    uint16_t elapsed_frames = 0; /**< Unpaused steps elapsed. */
    uint16_t frames = 0;         /**< Steps the departure spans. */
    bool defers_adoption =
        false;              ///< Defers target adoption to a visual handoff.
    bool collapses = false; ///< Scales latitude during the handoff.
    bool adopted = false;   /**< The target has been adopted. */
    bool pending = false;   ///< Gate Progress through the arming draw.
    uint16_t serial = 0; ///< Increments per armed transition; stale steps skip.
    size_t from_index = 0;        /**< Preset the transition is leaving. */
    bool freeze_outgoing = false; ///< Suspend simulation before handoff.
    bool polar = false;           ///< Drain the outgoing image.
    bool melt = false;            ///< Stretch the image along each meridian.
    bool circle = false;          ///< Reveal the incoming image through a cap.
    float control = 0.0f;         ///< Polar control or Circle antialias width.
    uint32_t seed = 0;            ///< Stable spatial seed for this edge.
    float eased = 0.0f; ///< Progress awaiting post-dispatch application.

    /** @return Whether the source interval must remain open. */
    bool holding() const {
      return active && freeze_outgoing && !adopted && !circle;
    }

    /** @return Whether Crumble is holding the target pose during arrival. */
    bool holding_arrival() const {
      return active && freeze_outgoing && polar && !melt && adopted;
    }

    /** @return Local clock for either polar fall, otherwise zero. */
    float descent() const { return active && polar ? eased : 0.0f; }
  };

  /**
   * @brief Constructs the effect base.
   * @param W Canvas width in pixels.
   * @param H Canvas height in pixels.
   * @param cfg Effect configuration.
   */
  HS_SIZE_FLASH_MEMBER ChoreographedEffect(int W, int H, EffectConfig cfg = {})
      : Effect(W, H, cfg) {
    static_assert(
        std::is_same_v<typename decltype(Derived::choreography_hooks())::Owner,
                       HookOwner>,
        "choreography hooks: declaration owner mismatch");
    static_assert(decltype(Derived::choreography_hooks())::template valid<
                      Params, PresetEntry<Params>>(),
                  "choreography hooks: wrong hook signature");
    validate_hook_defaults();
  }

  /**
   * @brief Installs @p target as the live parameters.
   * @param target Parameters to install.
   */
  void adopt_params(const Params &target) { params = target; }

  /** @brief Receives the destination parameters when a Lerp starts. */
  void transition_armed(const Params &) {}

  /**
   * @brief Sets the frames left before the next automatic transition.
   * @param frames Frames to hold; 0 starts a transition on the next step.
   */
  HS_FLASH_MEMBER void hold_initial_preset(uint16_t frames) {
    preset_dwell_remaining = frames;
  }

  /**
   * @brief Switches to the preset @p change names.
   * @details A manual or synchronized change snaps. An automatic change follows
   * the departing preset's policy and is refused while a transition is active.
   * An automatic timed departure is also refused if `TRANSITION_ADMITTED`
   * rejects the endpoints, the timeline is full, or a canceled transition's
   * event cannot be discarded, as during a timeline step. A full timeline
   * restarts the dwell.
   * @param change The requested preset change.
   * @return False if the change was refused.
   */
  HS_FLASH_MEMBER bool apply_preset(const PresetChange &change) override {
    if constexpr (has_parameter_fields())
      static_assert(Control::curves_supported(parameter_fields_of()),
                    "discrete fields require MIDPOINT or SNAP curves");
    if constexpr (has_parameter_fields() &&
                  !has_hook<Control::ChoreographyHook::VALID_PARAMS>() &&
                  !has_hook<Control::ChoreographyHook::PRESET_PARAMS>())
      static_assert(preset_rows_are_valid(),
                    "preset row is outside its parameter fields");
    constexpr auto FAULT = departure_fault();
    static_assert(FAULT != DepartureFault::DWELL,
                  "a preset's departure is not shorter than its dwell");
    static_assert(FAULT != DepartureFault::NULL_EASING,
                  "a timed departure has null easing");
    static_assert(FAULT != DepartureFault::POLAR,
                  "a polar control or duration is invalid");
    static_assert(FAULT != DepartureFault::CIRCLE_WIDTH,
                  "Circle antialias width is outside [0, MAX_ANTIALIAS_WIDTH]");
    static_assert(FAULT != DepartureFault::OPACITY,
                  "Fade and polar departures require a PRESET_OPACITY binding");
    static_assert(FAULT != DepartureFault::IDS,
                  "polar departures require PRESET_IDS");
    static_assert(
        FAULT != DepartureFault::RENDERER,
        "renderer does not support a frozen, polar or Circle departure");
    static_assert(FAULT != DepartureFault::HEIGHT,
                  "Collapse requires a PRESET_HEIGHT binding");
    static_assert(FAULT != DepartureFault::BLEND,
                  "Lerp requires a BLEND_PARAMS binding or parameter fields");
    if (change.origin == PresetChangeOrigin::AUTOMATIC && transition.active)
      return false;
    const Params target = preset_target(change.to);
    if constexpr (has_timed_departures()) {
      const Segue::Preset::Departure departure = preset_departure(change.from);
      const uint16_t frames = Segue::Preset::frames(departure);
      if (change.origin == PresetChangeOrigin::AUTOMATIC && frames > 0) {
        if constexpr (has_hook<
                          Control::ChoreographyHook::TRANSITION_ADMITTED>())
          if (!decltype(Derived::choreography_hooks())::template invoke_static<
                  Control::ChoreographyHook::TRANSITION_ADMITTED>(params,
                                                                  target))
            return false;
        if (timeline.has_owner(&transition.serial) &&
            !timeline.discard_unpinned(&transition.serial))
          return false;
        bool frozen = false;
        bool polar = false;
        if constexpr (has_frozen_departures())
          frozen = Segue::Preset::freezes_outgoing(departure) &&
                   (!has_circle_departures() ||
                    !std::holds_alternative<Segue::Preset::Circle>(departure));
        if constexpr (has_polar_departures())
          polar = Segue::Preset::polar(departure);
        const auto *lerp = std::get_if<Segue::Preset::Lerp>(&departure);
        const uint16_t transition_serial = transition.serial + 1;
        if (timeline.add_get(
                0,
                Animation::Progress(
                    [this, transition_serial](float progress) {
                      if (transition.serial == transition_serial)
                        run_transition(progress);
                    },
                    frames,
                    polar ? math::ease_linear
                          : Segue::Preset::easing(departure),
                    {.paused =
                         frozen || polar ? &transition.pending : nullptr}),
                Timeline::Pin::UNPINNED, &anims_paused,
                &transition.serial) == nullptr) {
          preset_dwell_remaining = preset_dwell(preset_index);
          return false;
        }
        transition = {
            .from = params,
            .to = target,
            .active = true,
            .frames = frames,
            .defers_adoption = lerp == nullptr,
            .collapses =
                std::holds_alternative<Segue::Preset::Collapse>(departure),
            .pending = frozen || polar,
            .serial = transition_serial,
            .from_index = change.from,
            .freeze_outgoing = frozen,
            .polar = polar};
        if constexpr (has_polar_departures()) {
          if (polar) {
            transition.melt =
                std::holds_alternative<Segue::Preset::Melt>(departure);
            transition.control = Segue::Preset::polar_control(departure);
            transition.seed =
                hs::instance_hash(Derived::PRESET_IDS[change.from],
                                  Derived::PRESET_IDS[change.to]);
          }
        }
        if constexpr (has_circle_departures()) {
          if (const auto *circle =
                  std::get_if<Segue::Preset::Circle>(&departure)) {
            transition.circle = true;
            transition.control = circle->antialias;
            transition.freeze_outgoing = circle->freeze_outgoing;
          }
        }
        if (lerp) {
          if constexpr (has_hook<Control::ChoreographyHook::TRANSITION_ARMED>())
            invoke_hook<Control::ChoreographyHook::TRANSITION_ARMED>(target);
        }
        return true;
      }
    }
    end_transition(false);
    adopt_target(target);
    preset_dwell_remaining = preset_dwell(change.to);
    return true;
  }

  /**
   * @brief Cancels any running transition after a manual parameter edit.
   * @details Restores full opacity and restarts the dwell.
   */
  HS_FLASH_MEMBER void parameter_written() override {
    end_transition();
    preset_dwell_remaining = preset_dwell(preset_index);
  }

  /**
   * @brief Sets the preset count and registers a timeline-clear hook that
   *        cancels transitions. Call once from init().
   */
  HS_SIZE_FLASH_MEMBER void begin_choreography() {
    configure_presets(preset_count_of());
    timeline.add_clear_hook(this, [](void *context) {
      auto &effect = *static_cast<ChoreographedEffect *>(context);
      effect.end_transition();
      effect.preset_dwell_remaining = preset_dwell(effect.preset_index);
    });
  }

  /** @return Whether this bank needs owner-only dispatch. */
  static consteval bool has_frozen_departures() {
    for (size_t index = 0; index < preset_count_of(); ++index) {
      const auto departure = preset_departure(index);
      if (!std::holds_alternative<Segue::Preset::Circle>(departure) &&
          Segue::Preset::freezes_outgoing(departure))
        return true;
    }
    return false;
  }

  /** @return Whether a departure drains the source. */
  static consteval bool has_polar_departures() {
    for (size_t index = 0; index < preset_count_of(); ++index)
      if (Segue::Preset::polar(preset_departure(index)))
        return true;
    return false;
  }

  /** @return Whether a timed departure reveals the target through a cap. */
  static consteval bool has_circle_departures() {
    for (size_t index = 0; index < preset_count_of(); ++index) {
      const auto departure = preset_departure(index);
      if (std::holds_alternative<Segue::Preset::Circle>(departure) &&
          Segue::Preset::frames(departure))
        return true;
    }
    return false;
  }

  /** @brief Drives transition progress at fixed simulation time.
   * @param canvas Current draw buffer. */
  HS_FLASH_MEMBER void step_frozen(Canvas &canvas) {
    const uint16_t before = transition.elapsed_frames;
    if (!timeline.step_owner(canvas, &transition.serial) ||
        (!anims_paused && transition.elapsed_frames == before)) {
      end_transition();
      preset_dwell_remaining = preset_dwell(preset_index);
      return;
    }
    if (before == transition.elapsed_frames || transition.polar)
      return;
    if (!transition.defers_adoption)
      derived().capture_frozen_lerp();
    apply_progress(transition.eased);
  }

  /// Counts down the dwell and starts the next preset's transition when it
  /// expires. Call every frame. While paused it does nothing, except that a
  /// Fade or Collapse shows the current endpoint in full.
  HS_FLASH_MEMBER void step_choreography() {
    if constexpr (preset_count_of() == 1)
      return;
    else {
      if constexpr (has_polar_departures()) {
        if (transition.active && transition.polar && !transition.adopted &&
            transition.elapsed_frames ==
                Segue::Preset::clear_step(transition.frames)) {
          adopt_departure();
          set_envelope(0.0f);
        }
      }
      if (anims_paused) {
        if (transition.active && transition.defers_adoption &&
            !transition.polar)
          set_envelope(1.0f);
        return;
      }
      if (transition.active)
        return;
      if (preset_dwell_remaining > 0 && --preset_dwell_remaining > 0)
        return;
      if (advance_preset()) {
        if (!transition.active || !transition.defers_adoption)
          log_preset();
      } else {
        preset_dwell_remaining = preset_dwell(preset_index);
      }
    }
  }

  /**
   * @brief Advances the running transition one step.
   * @param progress Eased transition progress in [0, 1].
   * @details Does nothing once the transition has been cancelled.
   */
  HS_FLASH_MEMBER void run_transition(float progress) {
    if (!transition.active)
      return;
    const bool complete = ++transition.elapsed_frames >= transition.frames;
    const float progress_value = complete ? 1.0f : progress;
    if constexpr (has_circle_departures()) {
      if (transition.circle) {
        if (!transition.adopted) {
          if (!complete)
            derived().capture_circle_source();
          else
            derived().release_departure();
          adopt_departure();
        }
        transition.eased = progress_value;
        if (complete) {
          transition.active = false;
          preset_dwell_remaining = preset_dwell(preset_index);
        }
        return;
      }
    }
    if constexpr (has_polar_departures()) {
      if (transition.polar) {
        transition.eased = Segue::Preset::polar_progress(
            transition.elapsed_frames, transition.frames,
            Segue::Preset::easing(preset_departure(transition.from_index)));
        if (transition.adopted)
          apply_progress(transition.eased);
        return;
      }
    }
    if constexpr (has_frozen_departures()) {
      if (transition.holding()) {
        transition.eased = progress_value;
        return;
      }
    }
    apply_progress(progress_value);
  }

  /** @brief Installs the destination on the first handoff draw. */
  void adopt_departure() {
    if constexpr (has_polar_departures() || has_frozen_departures()) {
      if (transition.polar || transition.holding())
        derived().release_departure();
    }
    finish_target(transition.to);
    transition.adopted = true;
    log_preset();
  }

  /** @brief Applies one unpaused transition step.
   * @param progress_value Eased progress, exactly one on completion. */
  HS_FLASH_MEMBER void apply_progress(float progress_value) {
    if (has_polar_departures() && transition.polar) {
      set_envelope(1.0f);
    } else if (transition.defers_adoption) {
      if (progress_value >= 0.5f && !transition.adopted)
        adopt_departure();
      set_envelope(fabsf(1.0f - 2.0f * progress_value));
    } else if constexpr (BLENDS) {
      if constexpr (has_hook<Control::ChoreographyHook::BLEND_PARAMS>())
        invoke_hook<Control::ChoreographyHook::BLEND_PARAMS>(progress_value);
      else
        blend_params(progress_value);
    }
    if (transition.elapsed_frames >= transition.frames) {
      if (!transition.defers_adoption) {
        finish_target(transition.to);
      }
      transition.active = false;
      preset_dwell_remaining = preset_dwell(preset_index);
    }
  }

  /** Live parameters; the registered sliders write straight into these. */
  Params params = runtime_initial_params();
  Transition transition; ///< The in-flight automatic preset transition.
  Timeline timeline;     ///< Runs the effect's animations.

private:
  Derived &derived() { return static_cast<Derived &>(*this); }

  /** @brief Whether a bound blend or described-field interpolation is available. */
  static constexpr bool BLENDS =
      has_hook<Control::ChoreographyHook::BLEND_PARAMS>() ||
      has_parameter_fields();

  /** @brief Applies the midpoint transition envelope.
   * @param value Visible fraction in [0, 1]. */
  void set_envelope(float value) {
    if constexpr (has_hook<Control::ChoreographyHook::PRESET_HEIGHT>()) {
      if (transition.collapses) {
        invoke_hook<Control::ChoreographyHook::PRESET_HEIGHT>(value);
        return;
      }
    }
    if constexpr (has_hook<Control::ChoreographyHook::PRESET_OPACITY>())
      invoke_hook<Control::ChoreographyHook::PRESET_OPACITY>(value);
  }

  /** @brief Logs the current preset number (profiling builds only). */
  void log_preset() {
#ifdef HS_PROFILE_ENABLE
    hs::log("Preset: %u/%u", static_cast<unsigned>(getPresetIndex() + 1),
            static_cast<unsigned>(getPresetCount()));
#endif
  }

  /** @brief Cancels any running transition and restores full visibility.
   * @param restore_preset Before a non-Lerp departure adopts its target,
   *        return to the preset it was leaving and call preset_changed().
   */
  HS_FLASH_MEMBER void end_transition(bool restore_preset = true) {
    if constexpr (has_circle_departures()) {
      if (transition.active && transition.circle && transition.adopted)
        derived().release_departure();
    }
    if constexpr (has_polar_departures() || has_frozen_departures()) {
      if (transition.active && (transition.polar || transition.holding()))
        derived().release_departure();
    }
    transition.pending = false;
    const bool defers_adoption =
        transition.active && transition.defers_adoption;
    const bool restore = defers_adoption && !transition.adopted &&
                         restore_preset &&
                         preset_index != transition.from_index;
    const PresetChange change{preset_index, transition.from_index,
                              PresetChangeOrigin::RESTORED};
    transition.active = false;
    if (restore)
      preset_index = change.to;
    if (defers_adoption)
      set_envelope(1.0f);
    if (restore)
      preset_changed(change);
  }

  /** @brief Preset count: `PRESET_IDS` when present, else the `PRESETS`
      table, else one. */
  static consteval size_t preset_count_of() {
    static_assert(
        !has_hook<Control::ChoreographyHook::PRESET_ROW>() || requires {
          Derived::PRESET_IDS;
        }, "a PRESET_ROW hook requires PRESET_IDS naming its rows");
    if constexpr (requires { Derived::PRESET_IDS; }) {
      if constexpr (requires { Derived::PRESETS; })
        static_assert(Derived::PRESET_IDS.size() == Derived::PRESETS.size(),
                      "PRESET_IDS and PRESETS must name the same presets: "
                      "preset_row() indexes the table with a PRESET_IDS "
                      "index");
      return Derived::PRESET_IDS.size();
    } else if constexpr (requires { Derived::PRESETS; })
      return Derived::PRESETS.size();
    else
      return 1;
  }

protected:
  /** @brief The row of the preset at @p index: the `PRESET_ROW` hook with
      `PRESET_IDS`, else the `PRESETS` table, else a single startup preset.
      @param index Preset row index.
      @return Requested preset row; a reference into `PRESETS` for a tabled
      effect. */
  static constexpr decltype(auto) preset_row(size_t index) {
    if constexpr (has_hook<Control::ChoreographyHook::PRESET_ROW>())
      return decltype(Derived::choreography_hooks())::template invoke_static<
          Control::ChoreographyHook::PRESET_ROW>(index);
    else if constexpr (requires { Derived::PRESETS; })
      return Derived::PRESETS[index];
    else {
      static_assert(preset_count_of() <= 1,
                    "an effect with several presets must define a PRESETS "
                    "table or a PRESET_ROW hook with PRESET_IDS");
      return PresetEntry<Params>{initial_params_of(), Segue::Preset::Snap{}};
    }
  }

private:
  /** @brief Whether authored preset rows satisfy the described fields. */
  static consteval bool preset_rows_are_valid() {
    for (size_t index = 0; index < preset_count_of(); ++index)
      if (!Control::valid_fields(preset_row(index).params,
                                 parameter_fields_of()))
        return false;
    return true;
  }

  /** @return Whether any authored departure uses a timed transition. */
  static consteval bool has_timed_departures() {
    for (size_t index = 0; index < preset_count_of(); ++index)
      if (Segue::Preset::frames(preset_departure(index)) != 0)
        return true;
    return false;
  }

  /** @brief Authored departure validation result. */
  enum class DepartureFault {
    NONE,         ///< Valid preset bank.
    DWELL,        ///< Departure reaches the end of the dwell.
    NULL_EASING,  ///< Timed departure without easing.
    POLAR,        ///< Invalid polar duration or control.
    CIRCLE_WIDTH, ///< Invalid Circle antialias width.
    OPACITY,      ///< Missing opacity hook.
    IDS,          ///< Missing polar seed identifiers.
    RENDERER,     ///< Unsupported rendering policy.
    HEIGHT,       ///< Missing height hook.
    BLEND,        ///< Missing interpolation policy.
  };

  /** @return First departure fault in preset order, or `NONE`. */
  static consteval DepartureFault departure_fault() {
    constexpr bool TAKES_OPACITY =
        has_hook<Control::ChoreographyHook::PRESET_OPACITY>();
    for (size_t index = 0; index < preset_count_of(); ++index) {
      const auto departure = preset_departure(index);
      const auto frames = Segue::Preset::frames(departure);
      if (frames >= preset_dwell(index))
        return DepartureFault::DWELL;
      if (frames > 0 && !Segue::Preset::easing(departure))
        return DepartureFault::NULL_EASING;
      if (!Segue::Preset::valid_polar(departure))
        return DepartureFault::POLAR;
      if (const auto *circle = std::get_if<Segue::Preset::Circle>(&departure)) {
        if (!(circle->antialias >= 0.0f &&
              circle->antialias <= Segue::Preset::Circle::MAX_ANTIALIAS_WIDTH))
          return DepartureFault::CIRCLE_WIDTH;
      }
      if (frames == 0)
        continue;
      if (Segue::Preset::polar(departure)) {
        if (!TAKES_OPACITY)
          return DepartureFault::OPACITY;
        if constexpr (!requires { Derived::PRESET_IDS; })
          return DepartureFault::IDS;
      }
      if (Segue::Preset::polar(departure) ||
          std::holds_alternative<Segue::Preset::Circle>(departure) ||
          Segue::Preset::freezes_outgoing(departure)) {
        if constexpr (requires { Derived::supports_departure(departure); }) {
          if (!Derived::supports_departure(departure))
            return DepartureFault::RENDERER;
        } else
          return DepartureFault::RENDERER;
      }
      if (std::holds_alternative<Segue::Preset::Collapse>(departure) &&
          !has_hook<Control::ChoreographyHook::PRESET_HEIGHT>())
        return DepartureFault::HEIGHT;
      if (std::holds_alternative<Segue::Preset::Fade>(departure) &&
          !TAKES_OPACITY)
        return DepartureFault::OPACITY;
      if (std::holds_alternative<Segue::Preset::Lerp>(departure) && !BLENDS)
        return DepartureFault::BLEND;
    }
    return DepartureFault::NONE;
  }

  /** @brief Startup parameters: the `INITIAL_PARAMS` hook when bound,
      else the first preset row's parameters. */
  static constexpr Params initial_params_of() {
    if constexpr (has_hook<Control::ChoreographyHook::INITIAL_PARAMS>())
      return decltype(Derived::choreography_hooks())::template invoke_static<
          Control::ChoreographyHook::INITIAL_PARAMS>();
    else if constexpr (has_hook<Control::ChoreographyHook::PRESET_ROW>() ||
                       requires { Derived::PRESETS; })
      return preset_row(size_t{0}).params;
    else
      return Params{};
  }

  /** @brief Materializes the authored startup values for a live effect.
   * @return The startup parameters. */
  HS_SIZE_FLASH_MEMBER static Params runtime_initial_params() {
    return initial_params_of();
  }

  /** @brief Parameters for the preset at @p index: the bound `PRESET_PARAMS`
      hook, else the preset row's. */
  Params preset_target(size_t index) {
    if constexpr (has_hook<Control::ChoreographyHook::PRESET_PARAMS>())
      return invoke_hook<Control::ChoreographyHook::PRESET_PARAMS>(index);
    else if constexpr (!has_hook<Control::ChoreographyHook::PRESET_ROW>() &&
                       !requires { Derived::PRESETS; } &&
                       preset_count_of() == 1)
      return runtime_initial_params();
    else
      return preset_row(index).params;
  }

  uint16_t preset_dwell_remaining = preset_dwell(0);
};
