/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * LICENSE: ALL RIGHTS RESERVED. No redistribution or use without explicit
 * permission.
 */
#pragma once

/**
 * @file Comets.h
 * @brief A comet head tracing spherical Lissajous curves, dragging a fading
 *        trail.
 */

#include "core/math/scalar_kernels.h"
#include "core/platform/effect_identity.h"
#include "core/animation/orientation.h"
#include <array>
#include "effects/common/palette_recipes.h"
#include "core/control/choreography.h"
#include "core/engine/engine.h"

namespace hs_test {
namespace effects_tests {
struct CometsWhiteBox;
} // namespace effects_tests
} // namespace hs_test

/** @brief Comets' live parameter set: the preset-driven Lissajous function
 *  plus the slider-bound render values. */
struct CometsParams {
  math::LissajousParams function; /**< Path function the comet head traces. */
  float alpha = 1.0f;     /**< Overall trail opacity multiplier in [0, 1]. */
  float thickness = 0.0f; /**< Comet body half-width; initial_params() seeds the
                               resolution-derived default. */
  int cycle_duration = 80; /**< Duration of one motion cycle, in frames. */
  bool debug_bb = false;   /**< When true, draws the fragment bounding box. */
};

/**
 * @brief Comet whose head traces a spherical Lissajous curve, dragging a
 *        fading trail behind it.
 * @tparam W Canvas width in pixels.
 * @tparam H Canvas height in pixels.
 * @details Automatic preset changes snap to the next Lissajous entry. An
 *          independent timer wipes to a fresh palette, including while preset
 *          advancement is paused. Manual selection restarts the path.
 */
template <int W, int H>
class Comets : public ChoreographedEffect<Comets<W, H>, CometsParams> {
  using Choreography = ChoreographedEffect<Comets<W, H>, CometsParams>;
  friend Choreography;

public:
  /// Machine/display identity and compatibility keys.
  static constexpr hs::EffectIdentity EFFECT_IDENTITY =
      hs::effect_identities::Comets::VALUE;
  /// Canonical machine ID.
  static constexpr std::string_view EFFECT_ID = EFFECT_IDENTITY.machine_id;

  /// Live parameter set.
  using Params = CometsParams;

  static constexpr int TRAIL_LENGTH = Animation::
      TRAIL_HISTORY_LENGTH; /**< Number of past orientations retained in the comet trail. */
  static constexpr int ORIENTATION_SUBSTEPS = Animation::
      TRAIL_ORIENTATION_SUBSTEPS; /**< Interpolation slots per Orientation, shared by the recorded trail
               and Motion. */

  /** Snaps the path function. */
  static constexpr Segue::Preset::Snap DEPARTURE{};
  /// Snapshot schema version; changes with the `Params` layout.
  static constexpr uint32_t PARAMETER_SCHEMA_VERSION = 2;
  /** Preset cadence: two default-duration motion cycles. */
  static constexpr uint16_t PRESET_DWELL_FRAMES = 160;
  static_assert(PRESET_DWELL_FRAMES == 2 * Params{}.cycle_duration);

  /// Frames between palette changes.
  static constexpr uint16_t PALETTE_PERIOD_FRAMES = 160;

  /** @brief Angular width of one canvas column, the comet thickness unit. */
  static constexpr float THICKNESS_PX = math::RADIANS_PER_COLUMN<W>;

  static constexpr float ALPHA_MIN = 0.0f, ALPHA_MAX = 1.0f;
  /** @var ALPHA_MIN
   *  @brief Lower bound of `CometsParams::alpha`. */
  /** @var ALPHA_MAX
   *  @brief Upper bound of `CometsParams::alpha`. */
  static constexpr float THICKNESS_MIN = 0.0f,
                         THICKNESS_MAX = 7.0f * THICKNESS_PX;
  /** @var THICKNESS_MIN
   *  @brief Lower bound of `CometsParams::thickness`, in radians. */
  /** @var THICKNESS_MAX
   *  @brief Upper bound of `CometsParams::thickness`: seven columns. */
  static constexpr int CYCLE_DURATION_MIN = 10, CYCLE_DURATION_MAX = 200;
  /** @var CYCLE_DURATION_MIN
   *  @brief Lower bound of `CometsParams::cycle_duration`, in frames. */
  /** @var CYCLE_DURATION_MAX
   *  @brief Upper bound of `CometsParams::cycle_duration`, in frames. */

  /**
   * @brief Startup parameters: the first preset's path at full opacity.
   * @return Initial `Params`.
   */
  static Params initial_params() {
    return {.function = PRESETS[0].params, .thickness = 2.1f * THICKNESS_PX};
  }

  /** @brief Shared registration, validation and interpolation descriptions.
   *  @return Tuple of `Control::Field` descriptors, one per parameter. */
  static constexpr auto parameter_fields() {
    return std::tuple{
        Control::Field<Params, float>{
            .id = "alpha",
            .member = &Params::alpha,
            .name = "Alpha",
            .spec = {.min = ALPHA_MIN, .max = ALPHA_MAX}},
        Control::Field<Params, float>{
            .id = "thickness",
            .member = &Params::thickness,
            .name = "Thickness",
            .spec = {.min = THICKNESS_MIN, .max = THICKNESS_MAX}},
        Control::Field<Params, int>{
            .id = "cycle_duration",
            .member = &Params::cycle_duration,
            .name = "Cycle Dur",
            .spec = {.min = CYCLE_DURATION_MIN, .max = CYCLE_DURATION_MAX}},
        Control::Field<Params, bool>{.id = "debug_bb",
                                     .member = &Params::debug_bb,
                                     .name = "Debug BB",
                                     .spec = {.min = 0, .max = 1}}};
  }

  /**
   * @brief Checks the path function is finite with m2 > 0 and every field
   *        is in range.
   * @param p Candidate parameters.
   * @return True when `p` is renderable.
   */
  static bool valid_params(const Params &p) {
    const auto &function = p.function;
    if (!std::isfinite(function.m1) || !std::isfinite(function.m2) ||
        !std::isfinite(function.a) || !std::isfinite(function.domain) ||
        !(function.m2 > 0.0f) || !Control::valid_fields(p, parameter_fields()))
      return false;
    const float closed = closing_domain(function);
    return std::isfinite(closed) && std::isfinite(function.m1 * closed) &&
           std::isfinite(function.m1 * closed - function.a) &&
           std::isfinite(function.m2 * closed);
  }

  /** @brief Comet head state: world orientation, recorded trail, body axis. */
  using Node = Animation::TrailBody<TRAIL_LENGTH, ORIENTATION_SUBSTEPS>;

  /**
   * @brief Constructs the effect at the templated canvas resolution.
   */
  HS_FLASH_MEMBER Comets()
      : Choreography(W, H,
                     pipeline_config<decltype(filters)>({.strobe = true})),
        palette(
            EffectPaletteRecipes::comets(PaletteRecipes::random_base_turns())) {
  }

  /**
   * @brief Allocates state and wires up the animation timeline.
   */
  HS_FLASH_MEMBER void init() override {
    begin_choreography();
    node = persistent_arena.make<Node>();

    baked_palette.bake(persistent_arena, palette);
    drawn_palette.bake(persistent_arena, palette);

    this->register_described_params();

    // motion is null here; Motion captures `path` by reference.
    update_path();
    timeline.add(
        0, Animation::RandomWalk<W>(orientation, math::random_vector(), noise));
    timeline.add(
        0, Animation::PeriodicTimer(PALETTE_PERIOD_FRAMES,
                                    [this](Canvas &) { update_palette(); },
                                    {.repeat = true}));
    // Infinite and pinned, so the retained handle stays valid.
    motion = timeline.add_get(
        0,
        Animation::Motion<W, ORIENTATION_SUBSTEPS>(
            node->orientation, path, params.cycle_duration, {.repeat = true}),
        Timeline::Pin::PINNED);
  }

  /**
   * @brief Advances and renders one frame of the comet.
   */
  void draw_frame() override {
    Canvas canvas(*this);
    apply_if_changed(params.cycle_duration, last_cycle_dur, [&](int cd) {
      if (motion)
        motion->set_duration(cd);
    });

    {
      HS_PROFILE(cm_timeline_step);
      timeline.step(canvas);
    }
    step_choreography();

    // A wipe rebakes the LUT once per frame after its arming frame.
    const bool palette_moves =
        !Spacetime::flat_surface() && wipe.rebakes_this_step();
    {
      HS_PROFILE(cm_wipe_rebake);
      if (palette_moves)
        drawn_palette.rebake_copy(baked_palette);
      wipe.step(baked_palette, palette);
    }

    const bool was_full = node->trail.length() == TRAIL_LENGTH;
    node->trail.record(node->orientation);

    // Alpha below one slider LSB: skip rasterizing; the trail still records.
    if (params.alpha < MIN_VISIBLE_ALPHA)
      return;

    draw_trail(canvas, palette_moves, was_full);
  }

private:
  using Choreography::begin_choreography;
  using Choreography::params;
  using Choreography::step_choreography;
  using Choreography::timeline;

  /**
   * @brief Scans the trail's discs.
   * @param canvas Target canvas.
   * @param palette_moves Whether the palette LUT changed since the last
   *        frame; each column then shades at its sweep time between
   *        `drawn_palette` and the current LUT.
   * @param was_full Whether recording evicted the oldest frame.
   * @details Each column sees the orientation and trail colors at its sweep
   * time. New sub-poses light only the columns swept after their birth.
   */
  void draw_trail(Canvas &canvas, bool palette_moves, bool was_full) {
    HS_PROFILE(cm_draw_trail);
    ScratchScope column_guard(scratch_arena_a);
    Scan::ColumnBasis column_basis =
        Scan::prepare_column_basis<W, H>(scratch_arena_a, orientation);
    Scan::ColumnBasisScope column_scope(canvas, column_basis);
    // The newest record's sub-poses are reached over this frame.
    const size_t length = node->trail.length();
    const auto &newest = node->trail.get(length - 1);
    const float span = static_cast<float>(was_full ? TRAIL_LENGTH : length);
    const auto [scale, shift] = Animation::TrailAge{span, was_full}.start();
    const auto &previous_palette =
        palette_moves ? drawn_palette : baked_palette;
    const bool timed = !Spacetime::flat_surface();
    const int newest_last = timed ? newest.length() - 1 : 0;
    // A disc that cannot reach the clip over the frame draws nothing.
    const bool culls = !params.debug_bb && !canvas.debug();
    const float sweep = column_basis.azimuth ? column_basis.sweep_arc : 0.0f;
    const ClipRegion &clip = Scan::source_clip<W, H>(filters, canvas);
    const auto cap =
        Plot::make_swept_cap_clip<W, H>(clip, params.thickness, sweep);
    deep_tween(node->trail, [&](size_t record, size_t sub,
                                const math::Quaternion &q, float t) {
      math::Vector v_local = math::rotate(node->v, q);
      math::Vector v_final = orientation.orient(v_local);
      if (culls && !Plot::cap_may_touch_clip<H>(cap, v_final))
        return;
      Color4 color = baked_palette.get(t);
      color.alpha *= math::quintic_kernel(t) * params.alpha;
      column_basis.birth = newest_last > 0 && record + 1 == length
                               ? static_cast<float>(sub) / newest_last
                               : 0.0f;

      HS_PROFILE_DEEP(cm_point_scan);
      if (timed) {
        const float previous_t = fminf(1.0f, t * scale + shift);
        Color4 drawn = previous_palette.get(previous_t);
        drawn.alpha *= math::quintic_kernel(previous_t) * params.alpha;
        auto timed_shader = [&](const math::Vector &, Fragment &f, float u) {
          f.color = drawn.lerp(color, u);
        };
        Scan::Point::draw<W, H, false>(filters, canvas, v_final,
                                       params.thickness, timed_shader,
                                       params.debug_bb);
      } else {
        auto fragment_shader = [&](const math::Vector &, Fragment &f) {
          f.color = color;
        };
        Scan::Point::draw<W, H, false>(filters, canvas, v_final,
                                       params.thickness, fragment_shader,
                                       params.debug_bb);
      }
    });
  }

  /** @brief Params for preset @p index: the live slider values with the
   *  table's function patched in, so a rollover swaps only the path. */
  Params preset_params(size_t index) {
    Params p = params;
    p.function = PRESETS[index].params;
    return p;
  }

  /** @brief Adopts a snap or snapshot target and rebuilds the path from it. */
  void adopt_params(const Params &target) {
    params = target;
    update_path();
  }

  /** @brief A manual selection restarts the authored path deterministically.
   *  @param change The requested preset change.
   *  @return False if the change was refused. */
  HS_FLASH_MEMBER bool
  apply_preset(const Effect::PresetChange &change) override {
    if (!Choreography::apply_preset(change))
      return false;
    if (change.origin == Effect::PresetChangeOrigin::MANUAL) {
      node->orientation.set(math::Quaternion());
      node->trail.clear();
      if (motion) {
        motion->rewind();
        motion->reanchor();
      }
    }
    return true;
  }

  friend struct ::hs_test::effects_tests::CometsWhiteBox;

  /**
   * @brief Snaps an authored domain to the nearest length that closes the curve.
   * @param config The Lissajous parameters whose domain is being snapped.
   * @return The closing domain: lissajous(m1, m2, a, closed_domain) equals the
   *         t=0 start (0,1,0) up to float error.
   * @details The curve returns to (0,1,0) only when m2*domain is a multiple
   *          of 2*PI. The cycle count floors at 1 so m2*domain < PI does not
   *          freeze the head at path_fn(0).
   */
  static float closing_domain(const math::LissajousParams &config) {
    HS_CHECK(config.m2 > 0,
             "Comets Lissajous entry needs m2 > 0; m2 divides the domain");
    float closing_cycles =
        std::round(config.m2 * config.domain / (2 * math::PI_F));
    if (closing_cycles < 1.0f)
      closing_cycles = 1.0f;
    return 2 * math::PI_F * closing_cycles / config.m2;
  }

  /**
   * @brief Rebuilds the path function from the live function params.
   * @details Snaps the traversal length so the spherical Lissajous curve
   *          closes exactly, keeping the trace continuous across loops and
   *          function switches.
   */
  HS_FLASH_MEMBER void update_path() {
    math::LissajousParams config = params.function;
    float closed_domain = closing_domain(config);
    // Four scalars fill PlotFn's inline capacity.
    const float m1 = config.m1, m2 = config.m2, a = config.a;
    path.f = [m1, m2, a, closed_domain](float t) {
      return math::lissajous(m1, m2, a, t * closed_domain);
    };
    // Without a re-anchor the head teleports for one frame at the path swap.
    if (motion)
      motion->reanchor();
  }

  /**
   * @brief Rolls the palette over to a freshly generated one via a ColorWipe.
   * @details Arms the rebake gate for the wipe's duration and skips the
   *          rollover while a previous wipe is still in flight.
   */
  HS_FLASH_MEMBER void update_palette() {
    // A second wipe would clobber the snapshots the live one references.
    if (wipe.in_flight())
      return;
    wipe.arm(palette,
             GenerativePalette{EffectPaletteRecipes::comets(
                                   PaletteRecipes::random_base_turns())}
                 .snapshot(),
             WIPE_FRAMES);
    timeline.add(0, Animation::ColorWipe(palette, wipe.start, wipe.target,
                                         WIPE_FRAMES, math::ease_linear));
  }

  static constexpr int WIPE_FRAMES =
      48; /**< Duration of a palette cross-fade ColorWipe, in frames. */

  // Persistent allocations: the comet Node and the two palette LUTs.
  static constexpr size_t FOOTPRINT_BYTES =
      2 * BakedPalette::required_arena_bytes() + sizeof(Node) + alignof(Node);
  static_assert(FOOTPRINT_BYTES <= DEVICE_PERSISTENT_BUDGET,
                "Comets persistent footprint exceeds the default partition; "
                "retune TRAIL_LENGTH or carve arenas");

  FastNoiseLite noise; /**< Noise source driving the head's RandomWalk. */
  Pipeline<W, H>
      filters; /**< Render filter pipeline applied to drawn fragments. */
  ProceduralPath path; /**< Current path function the comet head traces. */
  math::Orientation<>
      orientation; /**< World orientation walked by the RandomWalk. */
  GenerativePalette
      palette; /**< Active color palette (mutated by an in-flight ColorWipe). */
  BakedPaletteStorage
      baked_palette; /**< LUT-baked copy of `palette` sampled by the shader. */
  BakedPaletteStorage drawn_palette; /**< The LUT the previous frame drew,
                                        while a wipe rebakes `baked_palette`. */
  /** @brief Authored Lissajous presets.
   *  @details m1 and m2 are the azimuthal rate about Y and the polar-angle
   *           rate in radians per unit t. The azimuthal phase shift a is in
   *           radians and domain is the traversal length in t. */
  static constexpr std::array<PresetEntry<math::LissajousParams>, 12> PRESETS =
      {{// {m1, m2, a, domain}
        {{1.06f, 1.06f, 0, 5.909f}, DEPARTURE},
        {{6.06f, 1.0f, 0, 2 * math::PI_F}, DEPARTURE},
        {{6.02f, 4.01f, 0, 3.132f}, DEPARTURE},
        {{46.62f, 62.16f, 0, 0.404f}, DEPARTURE},
        {{46.26f, 69.39f, 0, 0.272f}, DEPARTURE},
        {{19.44f, 9.72f, 0, 0.646f}, DEPARTURE},
        {{8.51f, 17.01f, 0, 0.739f}, DEPARTURE},
        {{7.66f, 6.38f, 0, 4.924f}, DEPARTURE},
        {{8.75f, 5.0f, 0, 5.027f}, DEPARTURE},
        {{11.67f, 14.58f, 0, 2.154f}, DEPARTURE},
        {{11.67f, 8.75f, 0, 2.154f}, DEPARTURE},
        {{10.94f, 8.75f, 0, 2.872f}, DEPARTURE}}};
  Node *node = nullptr; /**< Arena-allocated comet head state. */
  PaletteWipe wipe;     /**< Cross-fade state of the palette rollover. */
  Animation::Motion<W, ORIENTATION_SUBSTEPS> *motion =
      nullptr; /**< Handle to the infinite Motion driving the head along `path`. */
  int last_cycle_dur =
      -1; /**< Last applied Cycle Dur, in frames; -1 forces a first apply. */

public:
  /** @brief Explicit choreography customization bindings.
   * @return Type-only hook list. */
  static consteval auto choreography_hooks() {
    return Control::HookSet<
        Comets,
        Control::HookBinding<Control::ChoreographyHook::INITIAL_PARAMS,
                             &Comets::initial_params>,
        Control::HookBinding<Control::ChoreographyHook::PARAMETER_FIELDS,
                             &Comets::parameter_fields>,
        Control::HookBinding<Control::ChoreographyHook::VALID_PARAMS,
                             &Comets::valid_params>,
        Control::HookBinding<Control::ChoreographyHook::PRESET_PARAMS,
                             &Comets::preset_params>,
        Control::HookBinding<Control::ChoreographyHook::ADOPT_PARAMS,
                             &Comets::adopt_params>>{};
  }
};
