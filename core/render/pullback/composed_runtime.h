/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <optional>
#include <type_traits>
#include <utility>
#include <variant>
#include "core/animation/orientation.h"
#include "core/color/authored_palette.h"
#include "core/color/palette_cycler.h"
#include "core/control/choreography.h"
#include "core/control/registry.h"
#include "core/math/noise_field.h"
#include "core/memory.h"
#include "core/platform/attributes.h"
#include "core/render/pullback/composed_admission.h"
#include "core/render/pullback/composed_clocks.h"
#include "core/render/pullback/composed_descriptors.h"
#include "core/render/pullback/composed_interval.h"
#include "core/render/pullback/composed_palette.h"
#include "core/render/pullback/composed_registration.h"
#include "core/render/pullback/composed_traits.h"
#include "core/render/pullback/runtime_seeds.h"
#include "core/render/scan.h"
#include "core/render/spacetime.h"
#include "core/render/spacetime/field.h"

#if HS_ENABLE_TEST_HOOKS
namespace hs_test {
struct ComposedFrameWhiteBox;
}
#endif

/** @file composed_runtime.h
 * @brief `ComposedEffect`, the lifecycle base of composed pullback effects.
 */

namespace Pullback {

/** @brief Registers a projection or camera orientation walk for one display width.
 * @tparam W Display width.
 * @param timeline Receives the walk at frame zero.
 * @param orientation Driven orientation.
 * @param noise Mutable generator owned by the composed effect.
 * @param seed Walk seed.
 * @param reseed Applies the authored generator seed after constructing the walk.
 * @param paused Optional pause flag owned by the composed effect. */
template <int W>
HS_SIZE_FLASH_MEMBER void
add_composed_walk(Timeline &timeline, math::Orientation<> &orientation,
                  FastNoiseLite &noise, int32_t seed, bool reseed,
                  const bool *paused = nullptr) {
  Animation::RandomWalk<W> walk(orientation, math::UP, noise,
                                typename Animation::RandomWalk<W>::Options{},
                                seed);
  if (reseed)
    noise.SetSeed(seed);
  timeline.add_get(0, std::move(walk), Timeline::Pin::UNPINNED, paused);
}

/**
 * @brief A complete composed effect: the shared lifecycle plus a pipeline
 *        declared by a ranked stage Spec.
 * @details Parameter and runtime storage derive from the Spec's pipeline
 * providers. Required `Derived` members: `EFFECT_ID`, `PRESET_IDS` (preset
 * identities by preset number), `PARAMETER_SCHEMA_VERSION` (changes with the
 * Params layout) and either `PRESET_DWELL_FRAMES` or `PRESET_DWELLS`.
 * Presets resolve through the `PRESET_ROW` hook with `PRESET_IDS`, then
 * `PRESETS`. Only single-preset effects may fall back to startup params.
 * Optional hook bindings:
 * `INITIAL_PARAMS` and `AFTER_COMPOSED_INIT`. Optional members:
 * `CAMERA_SPIN_RATE`, and `WARP_NOISE_SEED` /
 * `SOURCE_NOISE_SEED` / `SURFACE_NOISE_SEED` shadows.
 * `authored_instance(std::string_view)` maps resource keys to node labels.
 * `ScreenRows(params)` supplies polar samples, with `ScreenRows(params, &from)`
 * for Circle departures. Collapse, Crumble and Melt require built-in rows.
 * `prepare_interval_column(cache, interval, fraction)`
 * updates a cached frame at column time. A `shade()` shadow supplies the
 * per-pixel body. `prepare_column_shader(frame, x)` returns a column shader
 * accepting latitude sine and cosine. `draw_composed(canvas, interval)`
 * replaces the shading draw. The interval samples this draw's frame context
 * at a frame fraction through `at` and `at_into`, and holds the frame end on
 * a flat surface. `FROZEN_REDRAW` enables frozen departures for custom draws.
 * `advance_composed()` runs once per simulation advance after control updates
 * and before drawing, including a Fade's dark frame. Held departures and
 * polar-clear frames skip it.
 * `DESCRIPTOR_DIGEST` pins the pattern document for tooling. The registry
 * exposes `PRESET_BANK_DIGEST` to the simulator.
 * @tparam W Canvas width in pixels.
 * @tparam H Canvas height in pixels.
 * @tparam Derived The effect class deriving from this base.
 * @tparam SpecT The effect's `Spec`.
 * @tparam Ownership Whether Derived declares hooks or inherits composed
 * defaults.
 */
template <int W, int H, typename Derived, typename SpecT,
          Control::HookOwnership Ownership = Control::HookOwnership::AUTHORED>
class ComposedEffect
    : public ChoreographedEffect<
          Derived, ParamsFor<SpecT>,
          std::conditional_t<Ownership == Control::HookOwnership::INHERITED,
                             ComposedEffect<W, H, Derived, SpecT, Ownership>,
                             Derived>>,
      public ComposedTraits<W, SpecT>,
      public ComposedAdmission<ComposedEffect<W, H, Derived, SpecT, Ownership>>,
      private ComposedRegistration<
          ComposedEffect<W, H, Derived, SpecT, Ownership>,
          ComposedTraits<W, SpecT>>,
      private ProjectionWalkState<
          ComposedTraits<W, SpecT>::ANIMATED_PROJECTION>,
      private OuterCameraState<MetadataFor<SpecT>::OUTER_CAMERA> {
  using Traits = ComposedTraits<W, SpecT>;
  using ParamsT = ParamsFor<SpecT>;
  using Choreography = ChoreographedEffect<
      Derived, ParamsT,
      std::conditional_t<Ownership == Control::HookOwnership::INHERITED,
                         ComposedEffect, Derived>>;
  using Registration = ComposedRegistration<ComposedEffect, Traits>;
  using IntervalCache = ComposedIntervalCache<Traits>;
  using Clocks = ComposedClocks<Traits, ComposedEffect>;
  using SourceResource = typename ComposedDetail::FindResource<
      "source", typename ParamsT::ResourceTypes>::Type;
  using SourceSelector =
      typename ComposedDetail::FamilyOf<SourceResource>::Type;
  static constexpr bool HAS_PLANAR =
      requires { typename SourceSelector::PlanarWeights; };
  static constexpr bool FRAGMENT_SOURCE =
      std::is_same_v<SourceSelector, Source::SphericalKnotworkSourceParams> &&
      Traits::RenderPipeline::Validation::CONSUMES_FRAGMENTS;
  static constexpr bool HAS_GRAIN_STRIP =
      FRAGMENT_SOURCE && W == Scan::FrozenGrains::CANVAS_WIDTH &&
      H == Scan::FrozenGrains::CANVAS_HEIGHT;
  using SourceStore =
      std::conditional_t<FRAGMENT_SOURCE, Source::StrandKnotworkStore,
                         typename SourceStoreFor<SourceSelector>::Type>;
  static constexpr bool HAS_SOURCE_STORE =
      !std::is_same_v<SourceStore, ComposedDetail::NoSourceStore>;
  static constexpr bool HAS_ENDPOINT_STORE = requires {
    typename SourceStoreFor<SourceSelector>::template Endpoints<1>;
  };
  static constexpr bool CHECK_ENDPOINT_CAPACITY =
      HAS_SOURCE_STORE && HAS_ENDPOINT_STORE && Traits::SOURCE_MORPH;
  friend Clocks;
  friend Choreography;
  friend Registration;
  friend ComposedAdmission<ComposedEffect>;
#if HS_ENABLE_TEST_HOOKS
  friend struct hs_test::ComposedFrameWhiteBox;
#endif

public:
  using typename Traits::ColorFamily;
  using typename Traits::Frame;
  using typename Traits::FrameState;
  using typename Traits::Metadata;
  using typename Traits::Params;
  using typename Traits::RenderPipeline;
  /// Whether the projection orientation follows a random walk and spin.
  static constexpr bool ANIMATED_PROJECTION = Traits::ANIMATED_PROJECTION;
  /// Whether the color controls carry full authored sources.
  static constexpr bool AUTHORED_PALETTE = Traits::AUTHORED_PALETTE;
  /// Whether runtime identities follow authored nodes.
  static constexpr bool AUTHORED_TOPOLOGY = Traits::AUTHORED_TOPOLOGY;
  /// Whether the effect retains palette hue tables.
  static constexpr bool HUE_ROTATION_LUT = Traits::HUE_ROTATION_LUT;
  /// Whether the palette retains interval OKLab bases.
  static constexpr bool PALETTE_LAB_CACHE = Traits::PALETTE_LAB_CACHE;
  /// Whether the palette retains final hue colors over its interval bases.
  static constexpr bool PALETTE_RGB_CACHE = Traits::PALETTE_RGB_CACHE;
  /// Whether the effect samples time across each two-arm half-turn.
  static constexpr bool TEMPORAL_SAMPLING = Traits::TEMPORAL_SAMPLING;

  /** @brief Per-field noise seeds; an effect shadows one to decorrelate its
      field from the shared spatial phase. */
  static constexpr int32_t WARP_NOISE_SEED = EFFECT_NOISE_SEED;
  static constexpr int32_t SOURCE_NOISE_SEED = EFFECT_NOISE_SEED;  ///< Source.
  static constexpr int32_t SURFACE_NOISE_SEED = EFFECT_NOISE_SEED; ///< Surface.

  /** @brief Resolves a semantic resource key to its authored node label.
   * @param resource Parameter resource key.
   * @return The declared authored label, or the resource key. */
  static constexpr std::string_view
  authored_instance_label(std::string_view resource) {
    if constexpr (requires { Derived::authored_instance(resource); })
      return Derived::authored_instance(resource);
    else if constexpr (requires { SpecT::authored_instance(resource); })
      return SpecT::authored_instance(resource);
    else
      return resource;
  }

  /** @return Whether this renderer owns a complete four-segment source. */
  static consteval bool caches_crumble() {
    return HAS_GRAIN_STRIP && has_departure<Segue::Preset::Crumble>();
  }

  /** @brief Constructs the effect at W x H with its lens column-strobe mode. */
  HS_SIZE_FLASH_MEMBER ComposedEffect()
      : Choreography(W, H,
                     {.strobe = Metadata::STROBE_COLUMNS,
                      .reads_outside_band = caches_crumble(),
                      .replaces_frame = caches_crumble()}) {}

  /**
   * @brief Claims the runtime's persistent storage and registers the effect.
   * @details Every allocation this makes comes from `persistent_arena`, so the
   * effect heap-allocates nothing after init. The `AFTER_COMPOSED_INIT` hook
   * runs once the parameters, palette cycler and camera walks are live, before
   * the initial palette prepare.
   */
  HS_SIZE_FLASH_MEMBER void init() override {
    static_assert(
        device_footprint_bytes() <= DEVICE_PERSISTENT_BUDGET,
        "Pullback::ComposedEffect persistent footprint exceeds the device partition");
    static_assert(
        FOOTPRINT_BYTES <= DEFAULT_PERSISTENT_SIZE,
        "Pullback::ComposedEffect persistent footprint exceeds the target partition");
    static_assert(
        modulation_presets_are_supported(),
        "composed modulation preset exceeds its source or mechanic capability");
    static_assert(planar_presets_select_compiled_kinds(),
                  "a composed planar preset selects an uncompiled source kind");
    static_assert(!HAS_SOURCE_STORE || !Traits::SOURCE_MORPH ||
                      HAS_ENDPOINT_STORE,
                  "this stored source holds one endpoint and cannot morph");
    static_assert(crossfades_keep_source_store(),
                  "a preset crossfade changes its stored source geometry; "
                  "declare SOURCE_MORPH to store both endpoints, or depart by "
                  "Segue::Preset::Fade");
    static_assert(
        HS_ENABLE_PARAM_GUI_BRIDGE || crossfades_keep_palette_source(),
        "a preset crossfade changes its palette selection, which only "
        "a parameter-bridge build blends; depart by "
        "Segue::Preset::Fade");
    this->begin_choreography();
    state = persistent_arena.make<State>();
    refresh_source_store();
    if constexpr (HAS_PLANAR)
      source_state().weights = params.template get<"source">().weights();
    if constexpr (SpecT::HEX_MORPH_TABLE) {
      if (Choreography::authored_preset_count() > 1)
        state->prewarm(
            Choreography::preset_row(0).params.template get<"source">(),
            Choreography::preset_row(1).params.template get<"source">());
    }
    if constexpr (Traits::CACHE_DODECAHEDRAL_MATRICES)
      std::memcpy(state->dodecahedral_matrices.data(),
                  lenses::DodecahedralTable::GROUP.values.data(),
                  sizeof(state->dodecahedral_matrices));
    if constexpr (Traits::CACHE_DODECAHEDRAL_FACES)
      lenses::DodecahedralTable::unpack_faces(state->dodecahedral_faces);
    use_parameter_storage(persistent_arena,
                          persistent_arena.allocate_n<ParamDef>(PARAM_CAPACITY),
                          PARAM_CAPACITY);
    clocks.template seed<Derived>(state->resources);
    palette.init();
    if constexpr (SpecT::CIRCLE_DEPARTURES) {
      transition.from = params;
      circle_source = persistent_arena.make<CircleSource>(transition.from);
      circle_source->clocks.template seed<Derived>(
          circle_source->state.resources);
      circle_source->palette.init();
    }
    if constexpr (ANIMATED_PROJECTION) {
      constexpr int32_t SEED = [] {
        if constexpr (AUTHORED_TOPOLOGY &&
                      Metadata::PROJECTION != ProjectionKind::NONE)
          return static_cast<int32_t>(
              instance_hash(authored_instance_label("projection"),
                            projection_operator_id(Metadata::PROJECTION)));
        return PROJECTION_WALK_SEED;
      }();
      const bool *paused = nullptr;
      if constexpr (requires { params.template get<"projection">().frame; })
        paused = &projection_frame_paused;
      add_composed_walk<W>(timeline, this->projection_walk,
                           state->projection_walk_noise, SEED,
                           AUTHORED_TOPOLOGY, paused);
    }
    if constexpr (Metadata::OUTER_CAMERA)
      add_composed_walk<W>(timeline, this->outer_walk, state->outer_walk_noise,
                           CAMERA_WALK_SEED, false);
    this->register_parameters();
#ifdef ARDUINO
    if constexpr (SpecT::CACHE_FULL_GAMUT_LUT)
      init_gamut_lut(persistent_arena, GAMUT_LUT_ANGLE_STEPS,
                     GAMUT_LUT_L_STEPS);
#endif
    if constexpr (Choreography::template has_hook<
                      Control::ChoreographyHook::AFTER_COMPOSED_INIT>())
      this->template invoke_hook<
          Control::ChoreographyHook::AFTER_COMPOSED_INIT>();
    palette.prepare(state->current, *state, hue_rotation_lut_needed(params));
  }

  /** @brief Checks whether the renderer can reproduce a departure.
   * @param departure Timed policy requiring redraw or displacement.
   * @return Whether all required draw paths are available. */
  static consteval bool
  supports_departure(const Segue::Preset::Departure &departure) {
    if (std::holds_alternative<Segue::Preset::Circle>(departure))
      return SpecT::CIRCLE_DEPARTURES && SpecT::PERSISTENT_PREPARED_FRAME &&
             !owns_draws() && !ANIMATED_PROJECTION && !Metadata::OUTER_CAMERA &&
             !HAS_SOURCE_STORE && !HAS_PLANAR && !Traits::SOURCE_MORPH &&
             !Traits::CACHE_DODECAHEDRAL_MATRICES &&
             !Traits::CACHE_DODECAHEDRAL_FACES;
    if (std::holds_alternative<Segue::Preset::Collapse>(departure) ||
        std::holds_alternative<Segue::Preset::Crumble>(departure) ||
        std::holds_alternative<Segue::Preset::Melt>(departure))
      return !owns_draws() && !requires { typename Derived::ScreenRows; };
    if constexpr (owns_draws()) {
      if (Segue::Preset::freezes_outgoing(departure)) {
        if constexpr (requires { Derived::FROZEN_REDRAW; })
          return Derived::FROZEN_REDRAW;
        return false;
      }
    }
    return true;
  }

  /// Retains the last blend endpoint before its parameters change.
  HS_FLASH_MEMBER void capture_frozen_lerp() {
    if constexpr (TEMPORAL_SAMPLING)
      IntervalCache::capture(*state, state->current);
  }

  /// Retains the live source pose and phase clocks before adopting the target.
  HS_FLASH_MEMBER void capture_circle_source()
    requires SpecT::CIRCLE_DEPARTURES
  {
    auto &out = *circle_source;
    out.clocks.capture_circle(clocks, state->current);
    out.palette.capture_circle(palette);
    prepare_circle_source(out);
    if constexpr (TEMPORAL_SAMPLING)
      IntervalCache::capture(out.state, out.state.current);
    release_departure();
  }

  /// Drops borrowed endpoints before a discontinuous preset change.
  HS_FLASH_MEMBER void release_departure() {
    if constexpr (caches_crumble())
      grain_keys = {};
    if constexpr (TEMPORAL_SAMPLING) {
      if (state) {
        state->interval.reset();
        if constexpr (SpecT::PERSISTENT_PREPARED_FRAME)
          state->prepared.reset();
      }
      discontinuous = true;
    }
  }

  /// Steps the timeline and draws one live or held interval.
  HS_FLASH_MEMBER void draw_frame() override {
    Canvas canvas(*this);
    if constexpr (Choreography::has_frozen_departures()) {
      constexpr bool CRUMBLE = has_departure<Segue::Preset::Crumble>();
      const bool held_arrival = CRUMBLE && transition.holding_arrival();
      if ((transition.holding() || held_arrival) && !transition.pending) {
        const auto elapsed = transition.elapsed_frames;
        this->step_frozen(canvas);
        step_choreography();
        if (polar_clear(canvas))
          return;
        if constexpr (CRUMBLE) {
          if (held_arrival && (transition.active || transition.elapsed_frames ==
                                                        transition.frames)) {
            // Prepare the adopted pose once, then retain its column interval.
            const bool first_arrival =
                elapsed == Segue::Preset::clear_step(transition.frames);
            if (first_arrival)
              palette.step(true);
            draw_interval(canvas, !first_arrival);
            return;
          }
        }
        if (transition.holding() && (transition.swaps_at_midpoint ||
                                     elapsed == transition.elapsed_frames)) {
          draw_interval(canvas, true);
          return;
        }
        palette.step(true);
        draw_interval(canvas, false);
        return;
      }
    }
    if constexpr (ANIMATED_PROJECTION &&
                  requires { params.template get<"projection">().frame; })
      projection_frame_paused = !projection_frame_active();
    {
      HS_PROFILE(fx_timeline_step);
      timeline.step(canvas);
    }
    {
      HS_PROFILE(fx_advance);
      step_choreography();
      if (polar_clear(canvas))
        return;
#if HS_ENABLE_PARAM_GUI_BRIDGE
      if (!transition.active)
        palette.clear_source_fade();
#endif
      advance_runtime();
      update_spatial_frames();
      palette.step();
      if constexpr (advances_frames())
        static_cast<Derived &>(*this).advance_composed();
    }
    draw_interval(canvas, false);
    if constexpr (Choreography::has_frozen_departures() ||
                  has_polar_departures())
      transition.pending = false;
  }

  /** @brief Sets the screen latitude scale.
   * @param value Visible height in [0, 1]. */
  void set_preset_height(float value) { preset_height = value; }

  /** @brief Receives a fading departure's opacity.
   * @param value Opacity in [0, 1]; zero skips shading. */
  void set_preset_opacity(float value) { preset_opacity = value; }

  /**
   * @brief Shades one pixel; forwards to RenderPipeline::shade.
   * @param view Unit view direction for the pixel.
   * @param frame Per-frame transforms, params and LUTs from the runtime.
   * @return The pixel colour.
   */
  static HS_O3_FN Color4 shade(const math::Vector &view, const Frame &frame) {
    return RenderPipeline::shade(view, frame);
  }

  /** @brief Whether Derived advances its state on simulation steps, including
   *         a Fade's dark frame. Held departures and polar-clear frames skip it.
   * @return True when Derived declares advance_composed(). */
  static constexpr bool advances_frames() {
    return requires(Derived &effect) { effect.advance_composed(); };
  }

  /** @brief Whether Derived draws each frame from its interval.
   * @return True when Derived declares draw_composed(). */
  static constexpr bool owns_draws() {
    return requires(Derived &effect, Canvas &canvas,
                    const HeldFrameInterval<FrameState> &held) {
      effect.draw_composed(canvas, held);
    };
  }

  /** @brief Whether the default shader supports a factored column prefix.
   * @return True when the pipeline and effect permit factoring. */
  static constexpr bool factored_columns() {
    return SpecT::FACTORED_COLUMNS && RenderPipeline::LINEAR_COLUMNS &&
           &Derived::shade == &ComposedEffect::shade;
  }

  /** @brief Whether the default shader binds the modulation stack, which
   *         shares field samples and cube lookups across several layers.
   * @return True for a pipeline binding at least two layers and using the
   *         default shade function. */
  static constexpr bool stacked_columns() {
    return RenderPipeline::MODULATION_LAYERS >= 2 &&
           &Derived::shade == &ComposedEffect::shade;
  }

  /** @brief Shades one column using its owned or borrowed evaluator.
   * @param frame Prepared effect frame.
   * @param x Canvas column.
   * @param evaluator Column color evaluator.
   * @return Shader callable bound to the column's state. */
  template <typename Evaluator>
  static HS_HOT_INLINE auto stacked_column_shader(const Frame &frame, int x,
                                                  Evaluator evaluator) {
    if constexpr (factored_columns())
      return [&frame, basis = column_basis(frame, x),
              evaluator = std::move(evaluator)](float sine, float cosine) {
        return RenderPipeline::shade_column(sine, cosine, frame, basis,
                                            evaluator());
      };
    else if constexpr (SpecT::FACTORED_SPHERE_COLUMNS) {
      const auto basis = rotation_basis(frame, x);
      return [&frame, basis, evaluator = std::move(evaluator)](float sine,
                                                               float cosine) {
        return RenderPipeline::shade_rotated_column(sine, cosine, frame, basis,
                                                    evaluator());
      };
    } else
      return
          [&frame, evaluator = std::move(evaluator)](const math::Vector &view) {
            return RenderPipeline::shade(view, frame, evaluator());
          };
  }

  /** @brief Binds an independently usable shader for one column.
   * @tparam ALLOW_STACK Whether the modulation stack is permitted.
   * @param frame Prepared effect frame.
   * @param x Canvas column.
   * @return Shader callable for that column. */
  template <bool ALLOW_STACK = true>
  static HS_HOT_INLINE auto column_shader(const Frame &frame, int x) {
    if constexpr (requires { Derived::prepare_column_shader(frame, x); })
      return Derived::prepare_column_shader(frame, x);
    else if constexpr (ALLOW_STACK && stacked_columns())
      return stacked_column_shader(
          frame, x,
          [column = RenderPipeline::template bind_modulation_stack<Derived>(
               frame)]() -> const auto & { return column; });
    else if constexpr (factored_columns())
      return
          [&frame, basis = column_basis(frame, x)](float sine, float cosine) {
            return RenderPipeline::shade_column(sine, cosine, frame, basis);
          };
    else if constexpr (SpecT::FACTORED_SPHERE_COLUMNS &&
                       &Derived::shade == &ComposedEffect::shade) {
      const auto basis = rotation_basis(frame, x);
      return [&frame, basis](float sine, float cosine) {
        return RenderPipeline::shade_rotated_column(sine, cosine, frame, basis);
      };
    } else
      return [&frame](const math::Vector &view) {
        return Derived::shade(view, frame);
      };
  }

  /** @brief Binds the frame's color evaluator for every visible column at its time.
   * @tparam ALLOW_STACK Whether the modulation stack is permitted.
   * @param frame Prepared effect frame.
   * @return Factory mapping a visible column to its bound shader. */
  template <bool ALLOW_STACK = true>
  static HS_HOT_INLINE auto bind_column_shaders(const Frame &frame) {
    if constexpr (ALLOW_STACK && stacked_columns() &&
                  !requires { Derived::prepare_column_shader(frame, 0); })
      return [&frame,
              column = RenderPipeline::template bind_modulation_stack<Derived>(
                  frame)](int x) {
        return stacked_column_shader(
            frame, x,
            RenderPipeline::scan_evaluator(
                [&column]() -> const auto & { return column; }));
      };
    else
      return [&frame](int x) { return column_shader<ALLOW_STACK>(frame, x); };
  }

  /** @brief Prepares the factored spatial basis at one column's azimuth.
   * @param frame Prepared effect frame.
   * @param x Canvas column.
   * @return Column basis for the render pipeline. */
  static HS_HOT_INLINE auto column_basis(const Frame &frame, int x)
    requires(factored_columns())
  {
    return RenderPipeline::column_basis(frame,
                                        math::TrigLUT<W, H>::cos_theta(x),
                                        math::TrigLUT<W, H>::sin_theta[x]);
  }

  /** @brief Prepares the rotated basis at one column's azimuth.
   * @param frame Prepared effect frame.
   * @param x Canvas column.
   * @return Camera-rotated meridian basis. */
  static HS_HOT_INLINE auto rotation_basis(const Frame &frame, int x)
    requires(SpecT::FACTORED_SPHERE_COLUMNS)
  {
    return RenderPipeline::rotation_column_basis(
        frame, math::TrigLUT<W, H>::cos_theta(x),
        math::TrigLUT<W, H>::sin_theta[x]);
  }

  /** @return Screen latitude mapping for this draw. */
  auto screen_rows() const {
    if constexpr (has_departure<Segue::Preset::Collapse>()) {
      static_assert(supports_departure(Segue::Preset::Collapse{}),
                    "Collapse requires column shading with built-in rows");
      if (transition.active && transition.collapses &&
          !this->animations_paused())
        return Scan::CollapseRows<W, H>(
            preset_height, transition.elapsed_frames, transition.frames,
            Segue::Preset::easing(
                Choreography::preset_departure(transition.from_index)),
            transition.adopted);
      return Scan::CollapseRows<W, H>(preset_height);
    } else if constexpr (requires { typename Derived::ScreenRows; })
      return typename Derived::ScreenRows(params);
    else
      return math::TrigLUT<W, H>{};
  }

  /** @brief Draws a fixed frame using a factored prefix when available.
   * @param canvas Destination canvas.
   * @param frame Prepared frame to shade.
   * @tparam Rows Polar angle table.
   * @param rows Screen row mapping. */
  template <typename Rows>
  static void draw_static_columns(Canvas &canvas, const Frame &frame,
                                  const Rows &rows) {
    constexpr bool STACKED = SpecT::FIXED_COLUMN_STACK && stacked_columns();
    if constexpr (requires { Derived::prepare_column_shader(frame, 0); } ||
                  factored_columns() || STACKED ||
                  has_departure<Segue::Preset::Collapse>() ||
                  !std::is_same_v<Rows, math::TrigLUT<W, H>>) {
      Scan::Shader::draw_columns<W, H>(
          canvas, bind_column_shaders<SpecT::FIXED_COLUMN_STACK>(frame), rows);
    } else {
      Scan::Shader::draw_cached<W, H, 1>(canvas,
                                         [&frame](const math::Vector &view) {
                                           return Derived::shade(view, frame);
                                         });
    }
  }

  /** @brief Replaces the persistent prepared frame from one context.
   * @param context Current column or fixed-frame context.
   * @return The current arena-owned prepared frame. */
  HS_FLASH_MEMBER const Frame &
  prepare_persistent_frame(const FrameState &context)
    requires(SpecT::PERSISTENT_PREPARED_FRAME)
  {
    return state->prepared.emplace(context);
  }

  /** @brief Prepares and shades one fixed context.
   * @param canvas Destination canvas.
   * @param current Frame context.
   * @tparam Rows Polar angle table.
   * @param rows Screen row mapping. */
  template <typename Rows>
  HS_FLASH_MEMBER void draw_current_columns(Canvas &canvas,
                                            const FrameState &current,
                                            const Rows &rows) {
    if constexpr (owns_draws()) {
      HS_PROFILE(fx_shader_draw);
      static_cast<Derived &>(*this).draw_composed(
          canvas, HeldFrameInterval<FrameState>{current});
    } else if constexpr (SpecT::PERSISTENT_PREPARED_FRAME) {
      const Frame &frame = prepare_persistent_frame(current);
      HS_PROFILE(fx_shader_draw);
      draw_static_columns(canvas, frame, rows);
    } else {
      const Frame frame = RenderPipeline::prepare(current);
      HS_PROFILE(fx_shader_draw);
      draw_static_columns(canvas, frame, rows);
    }
  }

  /** @brief Whether the pipeline supplies a modulation source.
   *  @param source Requested source kind.
   *  @return False for displacement in a pipeline without path tracking. */
  static constexpr bool
  modulation_source_available(Pattern::SourceKind source) {
    return Metadata::PATH_TRACKED ||
           source != Pattern::SourceKind::DISPLACEMENT;
  }

  /** @brief Whether a parameter set is admissible, family by family.
   *  @param params Parameter set to check.
   *  @return True when every family is in range. */
  static bool valid_params(const Params &params) {
    bool admitted = true;
    params.visit([&]<typename Resource>(const auto &family) {
      admitted =
          admitted && family_refusal<Resource>(family, params) == nullptr;
    });
    return admitted;
  }

private:
  template <typename Resource>
  static const char *family_refusal(const typename Resource::Family &family,
                                    const Params &controls) {
    if (const char *warning = Pullback::refusal(family))
      return warning;
    if constexpr (std::is_same_v<typename Resource::Family,
                                 Transfer::FragmentCoordinateParams>) {
      if (const char *warning = family.refusal())
        return warning;
      if constexpr (FRAGMENT_SOURCE)
        if (const char *warning = fragment_refusal(
                Source::knotwork_fragment(controls.template get<"source">()),
                family.requirement()))
          return warning;
    }
    if constexpr (FRAGMENT_SOURCE && std::is_same_v<Resource, SourceResource>) {
      const char *refusal = nullptr;
      controls.visit([&]<typename Other>(const auto &value) {
        if constexpr (std::is_same_v<typename Other::Family,
                                     Transfer::FragmentCoordinateParams>)
          if (!refusal)
            refusal = fragment_refusal(Source::knotwork_fragment(family),
                                       value.requirement());
      });
      if (refusal)
        return refusal;
    }
    constexpr auto EDGE_WARNING = "edge fade requires projection edge distance";
    constexpr bool VARIABLE_CUBE =
        Metadata::PROJECTION_TOPOLOGY &&
        Metadata::PROJECTION == ProjectionKind::CUBED_SPHERE;
    [[maybe_unused]] constexpr auto uses_edges = [](const auto &value) {
      if constexpr (requires { value.coverage_mode; })
        return value.coverage_mode >=
               static_cast<uint8_t>(ProjectionCoverageMode::EDGE_FADE);
      else if constexpr (requires { value.envelope; })
        return value.envelope ==
               static_cast<uint8_t>(Warp::Envelope::EDGE_FADE);
      else
        return false;
    };
    if constexpr (VARIABLE_CUBE && Resource::KIND == ResourceKind::PROJECTION) {
      if (Projection::is_folded_cube(family.layout)) {
        bool required =
            Metadata::COVERAGE == ProjectionCoverageMode::EDGE_FADE ||
            Metadata::COVERAGE == ProjectionCoverageMode::EDGE_FADE_SQUARED;
        controls.visit([&]<typename Other>(const auto &value) {
          if constexpr (Other::KIND == ResourceKind::WARP ||
                        Other::KIND == ResourceKind::SOURCE)
            required = required || uses_edges(value);
        });
        if (required)
          return EDGE_WARNING;
      }
    } else if constexpr (Resource::KIND == ResourceKind::WARP ||
                         Resource::KIND == ResourceKind::SOURCE) {
      if constexpr (!Metadata::EDGE_DISTANCE_AVAILABLE) {
        if (uses_edges(family))
          return EDGE_WARNING;
      } else if constexpr (VARIABLE_CUBE) {
        if (uses_edges(family) &&
            Projection::is_folded_cube(
                controls.template get<"projection">().layout))
          return EDGE_WARNING;
      }
    }
    if constexpr (Resource::KIND == ResourceKind::MODULATION)
      if constexpr (Resource::Family::DYNAMIC && !Metadata::PATH_TRACKED)
        if (!modulation_source_available(family.modulation.source))
          return Modulation::INVALID_CONFIGURATION;
    if constexpr (Resource::KIND == ResourceKind::PROJECTION &&
                  Metadata::PROJECTION_TOPOLOGY &&
                  std::is_base_of_v<AtlasProjectionParams,
                                    typename Resource::Family>)
      if (!valid_projection_topology(Metadata::PROJECTION, family))
        return "projection topology selector is out of range";
    return nullptr;
  }

public:
#if HS_ENABLE_PARAM_GUI_BRIDGE
  /** @brief Reads the current tangent-field fold advisory.
   * @param name Registered parameter name.
   * @param strength Receives the finite threshold in parameter units.
   * @return Whether a finite threshold is available. */
  bool parameter_fold_strength(const char *name,
                               float &strength) const override {
    const ParamDef *def = this->parameters.find(name);
    if (def == nullptr)
      return false;
    bool available = false;
    params.visit([&]<typename Resource>(const auto &family) {
      if constexpr (requires { Surface::tangent_field(family, 0.0f); }) {
        if (def->target != &family.strength || !Pullback::valid(family))
          return;
        const auto field = Surface::tangent_field(family, 0.0f);
        strength = math::tangent_field::fold_strength(field.speed_bound(),
                                                      field.lipschitz_bound());
        available = std::isfinite(strength);
      }
    });
    return available;
  }

  /**
   * @brief Warning text for a slider whose last write was refused.
   * @param name Parameter name.
   * @return The family warning for the last refused parameter, else null.
   */
  const char *parameter_warning(const char *name) const override {
    return this->refused_parameter_warning(name);
  }
#endif
#if HS_ENABLE_TEST_HOOKS
  /** @brief Prepares and returns this draw's frame state.
      @return The prepare_frame() result. */
  FrameState frame_for_test() {
    FrameState frame{};
    prepare_frame(frame);
    return frame;
  }
#endif

protected:
  /** @return Device persistent bytes reserved for the composed runtime. */
  static consteval size_t device_footprint_bytes() {
    return footprint_bytes<State, true>();
  }

  /// Descriptors the arena-backed parameter array holds.
  static constexpr size_t PARAM_CAPACITY = Traits::PARAM_CAPACITY;

  using Choreography::params;

  /**
   * @brief Registers the effect's own described parameters in the Effect
   *        folder.
   * @tparam DESCRIBE Description of the effect's own fields.
   * @tparam Owner Object holding the described members.
   * @param owner Object holding the described members.
   * @details Fills the slots `SpecT::EFFECT_PARAMETERS` reserves.
   */
  template <auto DESCRIBE, typename Owner>
  HS_FLASH_MEMBER void register_effect_params(Owner &owner) {
#if HS_ENABLE_PARAM_GUI_BRIDGE
    const size_t first = this->getParameters().size();
#endif
    this->template register_described_params<DESCRIBE>(owner);
#if HS_ENABLE_PARAM_GUI_BRIDGE
    this->set_parameter_group_from(
        first, &Registration::PARAMETER_GROUPS[static_cast<size_t>(
                   Registration::ParameterStage::EFFECT)]);
#endif
  }

#if HS_ENABLE_PARAM_GUI_BRIDGE
  /**
   * @brief Refuses a write that would make its parameter family invalid.
   * @param parameter Descriptor being written.
   * @param value Proposed value.
   * @return False when the write is refused.
   */
  bool parameter_write_admitted(const ParamDef &parameter,
                                float value) override {
    return this->admit_parameter_write(parameter, value);
  }
#endif

  using Choreography::register_animated_param;
  using Choreography::step_choreography;
  using Choreography::timeline;
  using Choreography::transition;
  using Choreography::use_parameter_storage;

  /** @brief Adopts a target and rebuilds dependent state.
   *  @param target Parameters to adopt. */
  HS_FLASH_MEMBER void adopt_params(const Params &target) {
#if HS_ENABLE_PARAM_GUI_BRIDGE
    this->clear_refusal();
#endif
    params = target;
    readopt_derived_state();
  }

  /** @brief Ends any transition and rebuilds dependent state after a write. */
  HS_FLASH_MEMBER void parameter_written() override {
    Choreography::parameter_written();
    readopt_derived_state();
  }

  /** @brief Arms the palette and source-morph endpoints of a crossfade.
   *  @param target Crossfade's destination parameters. */
  HS_FLASH_MEMBER void transition_armed(const Params &target) {
    palette.arm(target.template get<"color">());
#if HS_ENABLE_PARAM_GUI_BRIDGE
    this->clear_refusal();
    palette.arm_source(transition.from.template get<"color">(),
                       transition.to.template get<"color">());
#endif
    if constexpr (Traits::SOURCE_MORPH) {
      auto &morph = state->source_morph;
      morph.fields_differ =
          Source::different_endpoint_fields(transition.from, target);
      transition.from.visit([&]<typename Resource>(const auto &family) {
        if constexpr (Resource::KIND == ResourceKind::MODULATION)
          if constexpr (Resource::Family::SPATIAL_OR_PATH) {
            const auto &next = target.template get<Resource::KEY>().modulation;
            if (family.modulation.source != next.source)
              morph.displacement =
                  family.modulation.source == Pattern::SourceKind::DISPLACEMENT
                      ? &this->transition.from
                      : &this->transition.to;
          }
      });
      if (morph.fields_differ || morph.displacement) {
        const auto departure =
            Choreography::preset_departure(transition.from_index);
        const auto &lerp = std::get<Segue::Preset::Lerp>(departure);
        if constexpr (SpecT::HEX_MORPH_TABLE)
          if (morph.fields_differ)
            state->active =
                state->select(transition.from.template get<"source">(),
                              target.template get<"source">());
        morph.from = &transition.from;
        morph.to = &transition.to;
        morph.ease = lerp.easing;
        morph.linear = morph.mix = 0.0f;
      }
    }
  }

  /**
   * @brief Writes the interpolated parameters of an in-flight transition.
   * @param progress Eased transition progress, 0 to 1.
   */
  HS_FLASH_MEMBER void blend_params(float progress) {
    if constexpr (HAS_PLANAR) {
      const auto a = transition.from.template get<"source">().weights();
      const auto b = transition.to.template get<"source">().weights();
      source_state().weights =
          SourceSelector::PlanarWeights::lerp_components(a, b, progress);
      params.visit([&]<typename Resource>(auto &family) {
        Source::sample_planar_family<Resource, SourceSelector>(
            family, transition.from.template get<Resource::KEY>(),
            transition.to.template get<Resource::KEY>(), progress, a, b);
      });
    } else
      Pullback::interpolate_into(params, transition.from, transition.to,
                                 progress);
    if constexpr (Traits::SOURCE_MORPH) {
      auto &morph = state->source_morph;
      if (morph.from) {
        morph.linear =
            static_cast<float>(transition.elapsed_frames) / transition.frames;
        morph.mix = progress;
      }
    }
    palette.blend(progress);
    this->refresh_modulation_controls();
  }

  /** @brief Ends an endpoint blend and marks discontinuous source changes. */
  HS_FLASH_MEMBER void clear_source_morph()
    requires Traits::SOURCE_MORPH
  {
    if (!state)
      return;
    auto &morph = state->source_morph;
    bool snapped = morph.snapped || (morph.from && morph.linear < 1.0f);
    if constexpr (HAS_SOURCE_STORE && HAS_ENDPOINT_STORE)
      if (!morph.from && !SourceStore::same_geometry(
                             state->current.params.template get<"source">(),
                             params.template get<"source">()))
        snapped = true;
    morph = {};
    morph.snapped = snapped;
    if constexpr (SpecT::HEX_MORPH_TABLE)
      state->active = {};
  }

  /** @brief Replaces the current planar blend with the live selector. */
  HS_FLASH_MEMBER void adopt_source()
    requires HAS_PLANAR
  {
    const auto weights = params.template get<"source">().weights();
    auto &source = source_state();
    source.snapped |= source.weights.exact != weights.exact;
    source.weights = weights;
  }

  /** @brief Admits a transition whose source endpoints fit the endpoint
   *         store together.
   * @param from Outgoing parameters.
   * @param to Incoming parameters.
   * @return True when the store can hold both source endpoints. */
  static HS_FLASH_MEMBER bool transition_admitted(const Params &from,
                                                  const Params &to)
    requires CHECK_ENDPOINT_CAPACITY
  {
    return StoredSource<ComposedEffect>::Type::holds_pair(
        from.template get<"source">(), to.template get<"source">());
  }

  /** @brief Starts the lens's repeating phase clock.
   * @param scale Horizontal generator multiplier.
   * @param duration Frames per revolution. */
  template <ResourceKey Key = "lens">
  HS_FLASH_MEMBER void start_lens_phase(float scale, int duration) {
    if constexpr (Params::template HAS<Key>) {
      auto &phase = clocks.template get<Key>();
      timeline.add(0, Animation::LensPhase(phase.angle, phase.magnitude, scale,
                                           duration));
    }
  }

public:
  /** @brief Default composed-effect choreography bindings.
   * @return Type-only hook list owned by this composed base. */
  static consteval auto choreography_hooks() {
    using Hooks = Control::HookSet<
        ComposedEffect,
        Control::HookBinding<Control::ChoreographyHook::VALID_PARAMS,
                             &ComposedEffect::valid_params>,
        Control::HookBinding<Control::ChoreographyHook::ADOPT_PARAMS,
                             &ComposedEffect::adopt_params>,
        Control::HookBinding<Control::ChoreographyHook::BLEND_PARAMS,
                             &ComposedEffect::blend_params>,
        Control::HookBinding<Control::ChoreographyHook::TRANSITION_ARMED,
                             &ComposedEffect::transition_armed>,
        Control::HookBinding<Control::ChoreographyHook::PRESET_HEIGHT,
                             &ComposedEffect::set_preset_height>,
        Control::HookBinding<Control::ChoreographyHook::PRESET_OPACITY,
                             &ComposedEffect::set_preset_opacity>>;
    if constexpr (CHECK_ENDPOINT_CAPACITY)
      return Hooks::template extend<
          ComposedEffect,
          Control::HookBinding<Control::ChoreographyHook::TRANSITION_ADMITTED,
                               &ComposedEffect::transition_admitted>>();
    else
      return Hooks{};
  }

  /** @brief Checks that every preset selects a compiled planar kind.
   * @return False when a preset names a kind outside the compiled set.
   * @details Compiled kinds no preset selects remain admissible. */
  static consteval bool planar_presets_select_compiled_kinds() {
    if constexpr (HAS_PLANAR)
      for (size_t index = 0; index < Choreography::authored_preset_count();
           ++index)
        if (!Source::valid(Choreography::preset_row(index)
                               .params.template get<"source">()))
          return false;
    return true;
  }

private:
  using Choreography::has_polar_departures;

  HS_HOT_INLINE bool polar_clear(Canvas &canvas) const {
    if constexpr (has_polar_departures()) {
      if (transition.active && transition.polar && transition.adopted &&
          preset_opacity <= 0.0f) {
        canvas.fill_display_clip(Pixel{});
        return true;
      }
    }
    return false;
  }

  HS_HOT_INLINE bool history_valid() const
    requires TEMPORAL_SAMPLING
  {
    if constexpr (Choreography::has_frozen_departures() ||
                  has_polar_departures() || SpecT::CIRCLE_DEPARTURES)
      return state->initialized && !discontinuous;
    return state->initialized;
  }

  template <typename Rows>
  HS_HOT_INLINE void shade_interval(Canvas &canvas, const Rows &rows) {
    if constexpr (TEMPORAL_SAMPLING) {
      if (state->interval) {
        const auto &sampler = *state->interval;
        if constexpr (reuses_columns())
          state->prepared.reset();
        HS_PROFILE(fx_shader_draw);
        if constexpr (owns_draws())
          static_cast<Derived &>(*this).draw_composed(canvas, sampler);
        else
          Scan::Shader::draw_column_times<W, H>(
              canvas,
              [&](int c) -> decltype(auto) {
                HS_PROFILE(fx_prepare_column);
                const float fraction = Spacetime::SamplingSurface<W>::time(c);
                if constexpr (reuses_columns())
                  return Derived::prepare_interval_column(state->prepared,
                                                          sampler, fraction);
                else if constexpr (SpecT::PERSISTENT_PREPARED_FRAME)
                  return state->prepared.emplace(sampler, fraction);
                else
                  return Frame(sampler, fraction);
              },
              [](const Frame &frame) { return bind_column_shaders(frame); },
              rows);
        return;
      }
    }
    draw_current_columns(canvas, state->current, rows);
  }

  HS_NO_UNIQUE_ADDRESS
  std::conditional_t<HAS_GRAIN_STRIP, Scan::FrozenGrainKeys, std::monostate>
      grain_keys{}; ///< Per-buffer strip identity for frozen grains.

  HS_HOT_INLINE void shade_departure(Canvas &canvas) {
    if constexpr (SpecT::CIRCLE_DEPARTURES) {
      if (transition.active && transition.circle && transition.adopted) {
        shade_circle(canvas);
        return;
      }
    }
    Scan::FrozenGrains frozen;
    if constexpr (caches_crumble()) {
      if (transition.active && transition.polar && !transition.melt &&
          transition.freeze_outgoing)
        frozen =
            grain_keys.acquire(canvas, transition.serial, transition.adopted);
      else
        grain_keys = {};
    }
    if constexpr (has_polar_departures()) {
      if (transition.active && transition.polar &&
          (transition.adopted ? transition.descent() < 1.0f
                              : transition.descent() > 0.0f)) {
        canvas.fill_display_clip(Pixel{});
        if (transition.melt) {
          if constexpr (has_departure<Segue::Preset::Melt>())
            shade_interval(canvas, Scan::MeltRows<W, H>(
                                       transition.descent(), transition.control,
                                       transition.seed, transition.adopted));
        } else if constexpr (has_departure<Segue::Preset::Crumble>()) {
          Scan::CrumbleRows<W, H> rows(transition.descent(), transition.control,
                                       transition.seed, transition.adopted);
          rows.frozen = frozen;
          shade_interval(canvas, rows);
        }
        return;
      }
    }
    shade_interval(canvas, screen_rows());
    if constexpr (caches_crumble())
      if (!transition.adopted)
        frozen.seed(canvas);
  }

  HS_HOT_INLINE void draw_interval(Canvas &canvas, bool held) {
    constexpr bool OPACITY =
        has_departure<Segue::Preset::Fade>() || has_polar_departures();
    if (!held) {
      prepare_frame(state->current);
      if constexpr (TEMPORAL_SAMPLING) {
        if constexpr (Choreography::has_frozen_departures() ||
                      has_polar_departures() || SpecT::CIRCLE_DEPARTURES) {
          if (discontinuous) {
            IntervalCache::capture(*state, state->current);
            discontinuous = false;
          }
        }
        IntervalCache::begin(*state, state->current);
      }
    }
    if constexpr (OPACITY || has_departure<Segue::Preset::Collapse>()) {
      if (preset_opacity <= 0.0f || preset_height <= 0.0f) {
        canvas.fill_display_clip(Pixel{});
        if constexpr (TEMPORAL_SAMPLING)
          if (!held)
            IntervalCache::capture(*state, state->current);
        return;
      }
    }
    if constexpr (TEMPORAL_SAMPLING) {
      if (!held && !Spacetime::flat_surface())
        IntervalCache::bake(*state, state->current, [](const Params &value) {
          return palette_cache_controls_eligible(value);
        });
    }
    shade_departure(canvas);
    if constexpr (TEMPORAL_SAMPLING)
      if (!Choreography::has_frozen_departures() ||
          (!transition.holding() && !(has_departure<Segue::Preset::Crumble>() &&
                                      transition.holding_arrival())))
        IntervalCache::capture(*state, state->current);
    if constexpr (OPACITY)
      if (preset_opacity < 1.0f)
        canvas.scale_display_clip(preset_opacity);
  }

  /** @brief Re-derives the planar blend, source morph, palette mapping and
      modulation controls from the current parameters. */
  HS_FLASH_MEMBER void readopt_derived_state() {
    if constexpr (HAS_PLANAR)
      adopt_source();
    if constexpr (Traits::SOURCE_MORPH)
      clear_source_morph();
    palette.adopt(params.template get<"color">());
    this->refresh_modulation_controls();
  }

  /** @brief Checks whether an authored endpoint can use a stationary cubic table. */
  template <typename Resource>
  static consteval bool authored_stationary_noise() {
    if constexpr (Resource::KIND == ResourceKind::MODULATION) {
      if constexpr (Resource::Family::DIRECT_NOISE || Resource::Family::DYNAMIC)
        for (size_t i = 0; i < Choreography::authored_preset_count(); ++i)
          if (Modulation::StationaryCubicNoise::supports(
                  Choreography::preset_row(i)
                      .params.template get<Resource::KEY>()
                      .modulation))
            return true;
    }
    return false;
  }

  template <typename Policy> static consteval bool has_departure() {
    for (size_t index = 0; index < Choreography::authored_preset_count();
         ++index)
      if (std::holds_alternative<Policy>(Choreography::preset_departure(index)))
        return true;
    return false;
  }

  static consteval bool crossfades_keep_source_store() {
    if constexpr (HAS_SOURCE_STORE && !Traits::SOURCE_MORPH) {
      const size_t count = Choreography::authored_preset_count();
      for (size_t index = 0; count > 1 && index < count; ++index)
        if (std::holds_alternative<Segue::Preset::Lerp>(
                Choreography::preset_departure(index)) &&
            !SourceStore::same_geometry(
                Choreography::preset_row(index).params.template get<"source">(),
                Choreography::preset_row((index + 1) % count)
                    .params.template get<"source">()))
          return false;
    }
    return true;
  }

  static consteval bool crossfades_keep_palette_source() {
    if constexpr (Traits::AUTHORED_PALETTE) {
      const size_t count = Choreography::authored_preset_count();
      for (size_t index = 0; count > 1 && index < count; ++index)
        if (std::holds_alternative<Segue::Preset::Lerp>(
                Choreography::preset_departure(index)) &&
            ComposedPalette<Traits>::different_selections(
                Choreography::preset_row(index).params.template get<"color">(),
                Choreography::preset_row((index + 1) % count)
                    .params.template get<"color">()))
          return false;
    }
    return true;
  }

  /** @brief Endpoint block bytes: the single store's, or more when two
   *         consecutive authored presets need more together. */
  static consteval size_t source_endpoint_bytes() {
    using Endpoints =
        typename SourceStoreFor<SourceSelector>::template Endpoints<1>;
    size_t bytes = SourceStore::BYTES;
    const size_t count = Choreography::authored_preset_count();
    for (size_t index = 0; count > 1 && index < count; ++index)
      bytes = std::max(
          bytes,
          Endpoints::pair_bytes(
              Choreography::preset_row(index).params.template get<"source">(),
              Choreography::preset_row((index + 1) % count)
                  .params.template get<"source">()));
    return bytes;
  }

  /** @brief The runtime's source store: both endpoints while the source
   *         morphs. Sized lazily, once the authored presets are complete.
   * @tparam Runtime This runtime. */
  template <typename Runtime> struct StoredSource {
    static consteval auto select() {
      if constexpr (HAS_SOURCE_STORE && HAS_ENDPOINT_STORE &&
                    Traits::SOURCE_MORPH)
        return std::type_identity<
            typename SourceStoreFor<SourceSelector>::template Endpoints<
                Runtime::source_endpoint_bytes()>>{};
      else
        return std::type_identity<SourceStore>{};
    }
    using Type = typename decltype(select())::type; ///< Store type.
  };

  static consteval bool modulation_presets_are_supported() {
    bool supported = true;
    Choreography::preset_row(0).params.visit([&]<typename Resource>(
                                                 const auto &family) {
      if constexpr (Resource::KIND == ResourceKind::MODULATION)
        for (size_t index = 0; index < Choreography::authored_preset_count();
             ++index) {
          const auto config = Choreography::preset_row(index)
                                  .params.template get<Resource::KEY>()
                                  .modulation;
          if constexpr (Resource::Family::DYNAMIC)
            supported = supported && modulation_source_available(config.source);
          else
            supported = supported && Resource::Family::supports_preset(
                                         family.modulation, config);
        }
    });
    return supported;
  }

  /// Empty frame extension for effects without source morphs.
  struct EmptySourceMorph {};
  template <typename Parameters> struct SourceMorphStorage {
    Source::EndpointMorph<Parameters> source_morph;
  };
  using MorphStorage =
      std::conditional_t<Traits::SOURCE_MORPH, SourceMorphStorage<Params>,
                         EmptySourceMorph>;

  template <typename OwnedResources>
  struct StateLayout
      : ProjectionWalkNoise<ANIMATED_PROJECTION>,
        OuterCameraNoise<Metadata::OUTER_CAMERA>,
        OptionalHueRotationLut<HUE_ROTATION_LUT>,
        IntervalCache::LabLuts,
        OptionalDodecahedralMatrices<Traits::CACHE_DODECAHEDRAL_MATRICES>,
        OptionalDodecahedralFaces<Traits::CACHE_DODECAHEDRAL_FACES>,
        IntervalCache::RgbLuts,
        IntervalCache::History,
        Registration::Storage,
        ComposedDetail::ResourcePlanarWeights<SourceResource>,
        MorphStorage,
        StoredSource<ComposedEffect>::Type,
        std::conditional_t<SpecT::HEX_MORPH_TABLE, Source::HexMorphTables,
                           std::monostate> {
    OwnedResources resources;
    std::conditional_t<AUTHORED_PALETTE, AuthoredPaletteResources,
                       std::monostate>
        authored_palette;
    FrameState current = Spacetime::initial_frame_context<FrameState>();
    std::conditional_t<SpecT::PERSISTENT_PREPARED_FRAME, std::optional<Frame>,
                       std::monostate>
        prepared;
    typename IntervalCache::Interval interval;
  };

  /** @brief Admits the first eligible resources whose complete layout fits the arena. */
  template <typename Resource>
  static consteval bool stationary_noise_resource() {
    if constexpr (authored_stationary_noise<Resource>()) {
      using Candidate =
          StateLayout<typename Clocks::template Through<Resource>::Storage>;
      return footprint_bytes<Candidate, true>() <= DEVICE_PERSISTENT_BUDGET;
    }
    return false;
  }

public:
  /** @brief Whether every resource with a stationary authored noise preset
   *  owns its cubic table.
   * @return False when the persistent budget declines a table, which then
   *         evaluates that noise directly. */
  static consteval bool stationary_noise_resident() {
    return []<typename... Resource>(ComposedDetail::ResourceList<Resource...>) {
      return ((!authored_stationary_noise<Resource>() ||
               stationary_noise_resource<Resource>()) &&
              ...);
    }(typename Params::ResourceTypes{});
  }

private:
  using State = StateLayout<typename Clocks::Storage>;

  template <typename Layout> struct CircleSourceLayout {
    explicit CircleSourceLayout(const Params &params)
        : clocks(params), palette(params.template get<"color">()) {}

    Layout state;
    Clocks clocks;
    ComposedPalette<Traits> palette;
  };

  using CircleSource = CircleSourceLayout<State>;

  template <typename Layout, bool Device = false>
  static consteval size_t footprint_bytes() {
    constexpr size_t LIVE = Traits::template footprint_bytes<Layout, Device>();
    if constexpr (SpecT::CIRCLE_DEPARTURES)
      return LIVE + sizeof(CircleSourceLayout<Layout>) +
             alignof(CircleSourceLayout<Layout>) +
             PaletteCycler::generated_arena_bytes() +
             (AUTHORED_PALETTE ? BakedPalette::required_arena_bytes() : 0) +
             (TEMPORAL_SAMPLING ? BakedPalette::required_arena_bytes() : 0);
    return LIVE;
  }

  HS_FLASH_MEMBER void prepare_circle_source(CircleSource &out) {
    auto &frame = out.state.current;
    frame.params = transition.from;
    frame.resources = {};
    frame.palette_lab_lut = nullptr;
    out.palette.prepare(frame, out.state,
                        hue_rotation_lut_needed(transition.from));
    out.clocks.prepare_views(frame, nullptr);
    if constexpr (TEMPORAL_SAMPLING) {
      frame.temporal = {frame.palette, frame.hue_rotation_lut, 1.0f};
      frame.temporal.hue_rotation_gamut = frame.hue_rotation_gamut;
    }
  }

  /** @return Whether the effect updates a prepared frame across column times. */
  static consteval bool reuses_columns() {
    return requires(std::optional<Frame> &storage,
                    const FrameInterval<FrameState> &interval) {
      Derived::prepare_interval_column(storage, interval, 0.5f);
    };
  }

  static HS_HOT_INLINE const Frame &circle_frame(State &endpoint,
                                                 float fraction) {
    if constexpr (TEMPORAL_SAMPLING) {
      if (endpoint.interval) {
        if constexpr (reuses_columns())
          return Derived::prepare_interval_column(endpoint.prepared,
                                                  *endpoint.interval, fraction);
        else
          return endpoint.prepared.emplace(*endpoint.interval, fraction);
      }
    }
    return *endpoint.prepared;
  }

  template <typename Shader>
  static HS_HOT_INLINE Pixel circle_pixel(Shader &shader, float sp, float cp,
                                          float ct, float st) {
    const auto shaded = [&] {
      if constexpr (requires { shader(sp, cp); })
        return shader(sp, cp);
      else
        return shader(math::Vector{sp * ct, cp, sp * st});
    }();
    if constexpr (std::is_same_v<std::remove_cvref_t<decltype(shaded)>, Pixel>)
      return shaded;
    else
      return shaded.color * shaded.alpha;
  }

  HS_HOT_FLASH_MEMBER void shade_circle(Canvas &canvas) {
    auto &out = *circle_source;
    auto &from = out.state;
    if constexpr (TEMPORAL_SAMPLING)
      from.interval.reset();
    if (!transition.freeze_outgoing) {
      out.clocks.advance_circle(clocks);
      out.palette.advance();
      out.palette.step();
      prepare_circle_source(out);
      if constexpr (TEMPORAL_SAMPLING)
        if (!Spacetime::flat_surface())
          IntervalCache::bake(from, from.current,
                              palette_cache_controls_eligible);
    }
    if constexpr (TEMPORAL_SAMPLING) {
      if constexpr (reuses_columns()) {
        from.prepared.reset();
        state->prepared.reset();
      }
      if (!from.interval)
        from.prepared.emplace(from.current);
      if (!state->interval)
        state->prepared.emplace(state->current);
    } else {
      from.prepared.emplace(from.current);
      state->prepared.emplace(state->current);
    }
    const Segue::Preset::CircleRim rim(transition.eased, transition.control, H);
    const auto rows = [&] {
      if constexpr (requires { typename Derived::ScreenRows; })
        return typename Derived::ScreenRows(params, &transition.from);
      else
        return math::TrigLUT<W, H>{};
    }();
    using Rows = std::remove_cvref_t<decltype(rows)>;
    Scan::Shader::draw_column_times<W, H>(
        canvas,
        [&](int c) {
          const float t = Spacetime::SamplingSurface<W>::time(c);
          return std::array{&circle_frame(from, t), &circle_frame(*state, t)};
        },
        [&](const auto &frames, int x) {
          return [source = column_shader(*frames[0], x),
                  target = column_shader(*frames[1], x), &rim,
                  ct = Rows::cos_theta(x), st = Rows::sin_theta[x]](
                     float sp, float cp) mutable -> Pixel {
            const float weight = rim.weight(sp * st);
            if (weight >= 1.0f)
              return circle_pixel(target, sp, cp, ct, st);
            const Pixel pixel = circle_pixel(source, sp, cp, ct, st);
            if (weight <= 0.0f)
              return pixel;
            return pixel.lerp16(circle_pixel(target, sp, cp, ct, st),
                                frac_to_q16(weight));
          };
        },
        rows);
    if constexpr (TEMPORAL_SAMPLING)
      if (!transition.freeze_outgoing)
        IntervalCache::capture(from, from.current);
  }

  HS_FLASH_INLINE auto &source_state()
    requires HAS_PLANAR
  {
    return static_cast<ComposedDetail::ResourcePlanarWeights<SourceResource> &>(
        *state);
  }

  /** @brief Rebuilds the stored source geometry when the live source needs it. */
  HS_FLASH_INLINE void refresh_source_store() {
    if constexpr (HAS_SOURCE_STORE) {
      HS_PROFILE(fx_source_store);
      using Store = typename StoredSource<ComposedEffect>::Type;
      if constexpr (!std::is_same_v<Store, SourceStore>) {
        const auto &morph = state->source_morph;
        if (morph.from && morph.fields_differ) {
          static_cast<Store &>(*state).refresh(
              morph.from->template get<"source">(),
              morph.to->template get<"source">());
          return;
        }
      }
      static_cast<Store &>(*state).refresh(params.template get<"source">());
    }
  }

  /// Persistent-arena bytes one instance claims.
  static constexpr size_t FOOTPRINT_BYTES = footprint_bytes<State>();

  /** @brief Registered flexible-modulation names.
   * @return Arena-owned names, or null before init(). */
  typename Registration::Storage *modulation_control_storage() { return state; }

  /** @brief Whether the current authored projection frame advances.
   * @return False for an identity projection frame. */
  bool projection_frame_active() const {
    if constexpr (requires { params.template get<"projection">().frame; })
      return params.template get<"projection">().frame !=
             static_cast<uint8_t>(ProjectionFrame::IDENTITY);
    return true;
  }

  /** @brief Whether the projection frame is the tilted spin-wander frame.
   * @return Whether the authored frame is `SPIN_WANDER_TILTED` when the
   *         frame is a parameter, else `TILTED_PROJECTION_FRAME`. */
  bool projection_frame_tilted() const {
    if constexpr (requires { params.template get<"projection">().frame; })
      return params.template get<"projection">().frame ==
             static_cast<uint8_t>(ProjectionFrame::SPIN_WANDER_TILTED);
    return Traits::TILTED_PROJECTION_FRAME;
  }

  /** @brief Steps the resource clocks, the projection and camera spins and
      the palette wobble. */
  HS_FLASH_MEMBER void advance_runtime() {
    if constexpr (Traits::SOURCE_MORPH && TEMPORAL_SAMPLING)
      clocks.advance(&state->source_morph,
                     history_valid() ? &state->previous.source_morph : nullptr);
    else if constexpr (Traits::SOURCE_MORPH)
      clocks.advance(&state->source_morph);
    else
      clocks.advance();
    if constexpr (ANIMATED_PROJECTION)
      if (projection_frame_active())
        this->projection_spin = advance_frame_spin(
            this->projection_spin,
            this->params.template get<"projection">().spin_rate);
    if constexpr (Metadata::OUTER_CAMERA &&
                  requires { Derived::CAMERA_SPIN_RATE; })
      this->camera_spin =
          advance_frame_spin(this->camera_spin, Derived::CAMERA_SPIN_RATE);
    palette.advance();
  }

  HS_FLASH_MEMBER void update_spatial_frames() {
    if constexpr (ANIMATED_PROJECTION)
      if (projection_frame_active())
        this->update_projection_frame(
            this->params.template get<"projection">().wander,
            projection_frame_tilted());
    if constexpr (Metadata::OUTER_CAMERA) {
      constexpr bool SPIN = requires { Derived::CAMERA_SPIN_RATE; };
      this->template update_camera_frame<SPIN>(
          this->params.template get<"projection">().camera_wander);
    }
  }

  /** @brief Checks the authored cache qualification domain.
   * @param value Frame parameters.
   * @return Whether the color controls admit interval caching. */
  static bool palette_cache_controls_eligible(const Params &value) {
    if constexpr (SpecT::INITIAL_CACHE_CONTROLS_ONLY) {
      const auto initial = Derived::initial_params();
      bool matches =
          value.template get<"color">() == initial.template get<"color">();
      value.visit([&]<typename Resource>(const auto &family) {
        if constexpr (Resource::KIND == ResourceKind::MODULATION)
          matches =
              matches && family.modulation ==
                             initial.template get<Resource::KEY>().modulation;
      });
      return matches;
    } else
      return true;
  }

  static HS_FLASH_MEMBER bool hue_rotation_lut_needed(const Params &params) {
    if constexpr (!SpecT::LAZY_HUE_ROTATION_LUT)
      return true;
    else {
      bool needed = false;
      params.visit([&]<typename Resource>(const auto &family) {
        if constexpr (Resource::KIND == ResourceKind::MODULATION) {
          const auto &config = family.modulation;
          needed |=
              config.mechanic.kind == ColorModulation::Mechanic::HUE_ROTATION &&
              ColorModulation::active(config.enabled, config.mechanic);
        }
      });
      return needed;
    }
  }

  /**
   * @brief Bakes the frame's LUTs and snapshots everything the scan reads.
   * @details Temporal draws retain palette and source endpoints through the
   * scan.
   * @param frame Receives this draw's frame state.
   */
  HS_FLASH_MEMBER void prepare_frame(FrameState &frame) {
    refresh_source_store();
    HS_PROFILE(fx_prepare_frame);
    palette.prepare(frame, *state, hue_rotation_lut_needed(params));
    frame.projection_conjugate = projection_frame_active()
                                     ? this->frame_conjugate()
                                     : math::Quaternion{};
    frame.outer_conjugate = this->camera_conjugate();
    frame.palette_lab_lut = nullptr;
    if constexpr (Traits::CACHE_DODECAHEDRAL_MATRICES)
      frame.dodecahedral_matrices = state->dodecahedral_matrices.data();
    else
      frame.dodecahedral_matrices = nullptr;
    if constexpr (Traits::CACHE_DODECAHEDRAL_FACES)
      frame.dodecahedral_faces = state->dodecahedral_faces.data();
    else
      frame.dodecahedral_faces = nullptr;
    frame.params = params;
    if constexpr (HAS_SOURCE_STORE)
      static_cast<const typename StoredSource<ComposedEffect>::Type &>(*state)
          .bind(frame);
    frame.resources = {};
    const FrameState *retained = nullptr;
    if constexpr (TEMPORAL_SAMPLING)
      if (history_valid())
        retained = &state->previous;
    if constexpr (Traits::SOURCE_MORPH) {
      if (!transition.active && state->source_morph.from)
        clear_source_morph();
      frame.source_morph = state->source_morph;
      if constexpr (SpecT::HEX_MORPH_TABLE)
        frame.hex_tables = state->active;
      state->source_morph.snapped = false;
    }
    clocks.prepare_views(frame, retained);
    if constexpr (HAS_PLANAR) {
      auto &source = frame.resources.template get<"source">();
      source.weights = source_state().weights;
      source.snapped = source_state().snapped;
      source_state().snapped = false;
    }
    if constexpr (TEMPORAL_SAMPLING) {
      frame.temporal = {frame.palette, frame.hue_rotation_lut, 1.0f};
      frame.temporal.hue_rotation_gamut = frame.hue_rotation_gamut;
    }
  }

  State *state = nullptr;
  /// Empty storage for effects without Circle departures.
  struct NoCircleSource {};
  HS_NO_UNIQUE_ADDRESS
  std::conditional_t<SpecT::CIRCLE_DEPARTURES, CircleSource *, NoCircleSource>
      circle_source{};
  Clocks clocks{this->params};
  float preset_height = 1.0f;
  float preset_opacity = 1.0f;
  bool projection_frame_paused = false;
  bool discontinuous = false;
  ComposedPalette<Traits> palette{this->params.template get<"color">()};
};

} // namespace Pullback
