/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * LICENSE: ALL RIGHTS RESERVED. No redistribution or use without explicit
 * permission.
 */
#pragma once

/**
 * @file PlacedRingField.h
 * @brief A placed ring traced over a projected twin wave that shares its
 *        motion and material.
 */

#include <array>
#include <cmath>
#include <optional>
#include <string_view>
#include <tuple>
#include "core/animation/animation.h"
#include "core/platform/effect_identity.h"
#include "core/render/filter/screen_anti_alias.h"
#include "core/render/filter/world_mobius.h"
#include "core/render/filter/world_orient.h"
#include "core/render/placement_binding.h"
#include "core/render/plot/placed.h"
#include "core/render/pullback/composed_effect.h"
#include "core/render/ring.h"
#include "core/render/scan/raster.h"
#include "core/render/sdf/rings.h"

#if HS_ENABLE_TEST_HOOKS
namespace hs_test::effects_tests {
struct PlacedRingFieldWhiteBox;
}
#endif

/** @brief Stage spec for `PlacedRingField`. */
struct PlacedRingFieldSpec : Pullback::Spec {
  static constexpr PaletteHarmony HARMONY = PaletteHarmony::ANALOGOUS;
  static constexpr auto PROJECTION_MOTION =
      Pullback::ProjectionMotion::ANIMATED;
  /// Samples animation continuously across each two-arm half-turn.
  static constexpr auto TEMPORAL = Pullback::TemporalPolicy::phase();
  /// Shades rigidly placed fields from factored meridian bases.
  static constexpr bool FACTORED_COLUMNS = true;
  /// Prepares material frames in the effect's scratch slot.
  static constexpr bool PERSISTENT_PREPARED_FRAME = false;
  /// Registers Show Origin after the stage parameters.
  static constexpr size_t EFFECT_PARAMETERS = 1;
  /**
   * @brief Stage chain: camera rotation, stereographic projection, twin-wave
   *  source, generated palette, noise hue modulation.
   * @tparam B The effect's Binding.
   */
  template <typename B>
  using Pipeline = Pullback::Pipeline<
      B, Pullback::Stage::Rotate<Pullback::OuterCameraProvider<B>>,
      Pullback::Stage::Placed<
          Pullback::CodeEmission::INLINE_ONLY,
          Pullback::Stage::Project<typename Pullback::ProjectionPolicyFor<
              Pullback::ProjectionKind::STEREOGRAPHIC, B>::Type>>,
      Pullback::Stage::Sample<
          typename Pullback::SourcePolicyFor<Pullback::TwinWaveSourceParams,
                                             B>::Type,
          Pullback::Weight::Projection,
          typename Pullback::CoveragePolicyFor<
              Pullback::ProjectionCoverageMode::WEIGHT_SQUARED, B, void>::Type>,
      Pullback::Stage::Colorize<
          Pullback::Color::GeneratedPalette<Pullback::ColorProvider<
              B, Pullback::Color::BrightnessEnvelope::NONE>>>,
      Pullback::Stage::Modulate<
          Pullback::Color::Modulate<Pullback::ModulationProvider<
              B, "modulation", Pattern::SourceKind::NOISE,
              Pattern::Evaluation::BAKED_CUBE>>>>;
};
/// Parameter block derived from `PlacedRingFieldSpec`.
using PlacedRingFieldParams = Pullback::ParamsFor<PlacedRingFieldSpec>;

/**
 * @brief A ring placed by a rotation and a stretching Mobius map, painted with
 *        the projected twin wave its full-screen field shows.
 * @tparam W Canvas width in pixels.
 * @tparam H Canvas height in pixels.
 * @details The field and the ring sample one material at the same local
 * direction and sweep time. Show Origin marks each ring's progress origin.
 */
template <int W, int H>
class PlacedRingField
    : public Pullback::ComposedEffect<W, H, PlacedRingField<W, H>,
                                      PlacedRingFieldSpec> {
  using Base = Pullback::ComposedEffect<W, H, PlacedRingField<W, H>,
                                        PlacedRingFieldSpec>;
#if HS_ENABLE_TEST_HOOKS
  friend struct ::hs_test::effects_tests::PlacedRingFieldWhiteBox;
#endif

public:
  using Params = PlacedRingFieldParams; ///< Live parameter struct.
  using typename Base::Frame;           ///< Prepared material frame.
  using typename Base::FrameState;      ///< Material frame context.
  using GridPipeline = typename Base::RenderPipeline; ///< Material pipeline.

  /// Machine/display identity and compatibility keys.
  static constexpr hs::EffectIdentity EFFECT_IDENTITY =
      hs::effect_identities::PlacedRingField::VALUE;
  /// Canonical machine ID.
  static constexpr std::string_view EFFECT_ID = EFFECT_IDENTITY.machine_id;
  /// Preset identities, indexed by preset number.
  static constexpr std::array<std::string_view, 4> PRESET_IDS{
      "placed-ring", "rigid-ring", "ring-stack", "scanned-stroke"};
  /// Frames each preset holds before advancing.
  static constexpr uint16_t PRESET_DWELL_FRAMES = 480;
  /// Params layout version; snapshots tagged with another are rejected.
  static constexpr uint32_t PARAMETER_SCHEMA_VERSION = 1;

  /** @brief How the ring is stroked. */
  enum class Stroke : uint8_t {
    PLOT, ///< Traced by Plot through the placement.
    SCAN, ///< Scanned by its local distance and half-width.
  };

  /** @brief How the field writes the canvas. */
  enum class FieldWrite : uint8_t {
    REPLACE_BEHIND, ///< Replaces every pixel before the ring draws.
    OVER_IN_FRONT,  ///< Composites source-over after the ring draws.
  };

  /** @brief Geometry, placement and draw order of one preset. */
  struct Layout {
    bool mobius;         ///< The placement stretches through the Mobius map.
    Stroke stroke;       ///< Ring stroke route.
    FieldWrite field;    ///< Field write operation and order.
    float field_opacity; ///< Field coverage, multiplying material alpha.
    int rings;           ///< Coaxial rings sharing the placement.
  };

  /// Preset layouts, indexed by preset number.
  static constexpr std::array<Layout, 4> LAYOUTS{{
      {true, Stroke::PLOT, FieldWrite::REPLACE_BEHIND, 0.35f, 1},
      {false, Stroke::PLOT, FieldWrite::REPLACE_BEHIND, 0.35f, 1},
      {true, Stroke::PLOT, FieldWrite::REPLACE_BEHIND, 0.25f, 3},
      {true, Stroke::SCAN, FieldWrite::OVER_IN_FRONT, 0.5f, 1},
  }};
  static_assert(LAYOUTS.size() == PRESET_IDS.size());

  /// Largest coaxial ring count of any layout.
  static constexpr int MAX_RINGS = 3;
  /// Local ring radii, in hemisphere units, by ring index.
  static constexpr std::array<float, MAX_RINGS> RING_RADII{0.6f, 1.0f, 1.4f};
  /// Progress span the origin marker covers.
  static constexpr float ORIGIN_MARK = 0.04f;
  /// Origin marker color.
  static constexpr Pixel ORIGIN_COLOR{65535, 65535, 52000};
  /// Scanned stroke half-width, radians.
  static constexpr float SCAN_HALF_WIDTH = 0.035f;
  /// Frames per placement rotation turn.
  static constexpr int ROTATION_FRAMES = 640;
  /// Frames per Mobius stretch oscillation.
  static constexpr int STRETCH_FRAMES = 288;
  /// Mobius flow duration at the oscillation's peak.
  static constexpr float STRETCH_AMPLITUDE = 0.9f;
  /// Generator of the Mobius stretch.
  static constexpr math::MobiusGenerator STRETCH{
      {0.55f, 0.15f}, {0.18f, -0.06f}, {-0.12f, 0.1f}};

  /** @brief Draw traversal a material preparation serves. */
  enum class Traversal : uint8_t {
    FIELD, ///< Full-screen field columns.
    PLOT,  ///< Plot edge-column visits.
    SCAN,  ///< Scanned stroke pixels.
  };

  /** @brief Display options outside the preset parameters. */
  struct Display {
    bool show_origin = false; ///< Marks each ring's progress origin.
  };

  /** @brief GUI descriptions of the display options.
   * @return Tuple of `Control::Field` descriptors. */
  static constexpr auto display_fields() {
    return std::tuple{
        Control::Field<Display, bool>{.id = "show_origin",
                                      .member = &Display::show_origin,
                                      .name = "Show Origin",
                                      .spec = {.min = 0, .max = 1}}};
  }

  /** @brief Material preparations per traversal since construction. */
  struct Preparations {
    uint32_t field = 0; ///< Field traversal preparations.
    uint32_t plot = 0;  ///< Plot traversal preparations.
    uint32_t scan = 0;  ///< Scan traversal preparations.
  };

  /**
   * @brief One prepared material frame in scratch storage, re-prepared in
   *        place when the sweep time it serves changes.
   * @tparam Interval Frame-interval sampler offering `at_into`.
   * @details Holds at most one live prepared frame and its bound modulation
   * stack. A request at the held time reuses both.
   */
  template <typename Interval> class MaterialSlot {
  public:
    /// Modulation stack bound to the held frame.
    using Bound =
        decltype(GridPipeline::template bind_modulation_stack<PlacedRingField>(
            std::declval<const Frame &>()));

    /**
     * @brief Reserves the frame storage.
     * @param interval Frame interval; must outlive the slot.
     * @param arena Scratch arena; the storage lives until its scope closes.
     * @param counts Receives one count per preparation.
     */
    MaterialSlot(const Interval &interval, Arena &arena, Preparations &counts)
        : interval(interval), frame(arena.allocate_n<Frame>(1)),
          counts(counts) {}
    ~MaterialSlot() {
      if (held)
        frame->~Frame();
    }
    MaterialSlot(const MaterialSlot &) = delete;
    MaterialSlot &operator=(const MaterialSlot &) = delete;

    /**
     * @brief The material at a sweep time, prepared only when the slot holds
     *        another time.
     * @tparam T Traversal the preparation is counted against.
     * @param t Frame fraction in [0, 1].
     * @return This slot, holding @p t.
     */
    template <Traversal T> HS_HOT_INLINE const MaterialSlot &at(float t) {
      if (!held || t != time)
        prepare<T>(t);
      return *this;
    }

    /** @brief The held prepared frame.
     * @return The frame at time(). */
    const Frame &prepared() const { return *frame; }

    /** @brief The held frame's bound evaluator, for one scan column.
     * @return GridPipeline::scan_evaluator() over the bound stack. */
    auto evaluator() const {
      return GridPipeline::scan_evaluator(
          [this]() -> const Bound & { return *bound; });
    }

    /** @brief Straight-alpha material at a local direction.
     * @param local Unit local direction.
     * @return The material at the held time. */
    HS_HOT_INLINE Color4 shade(const math::Vector &local) const {
      return GridPipeline::shade(local, *frame, evaluator()());
    }

    /** @brief The held sweep time.
     * @return Frame fraction of the held frame. */
    float held_time() const { return time; }

  private:
    template <Traversal T> HS_FLASH_MEMBER void prepare(float t) {
      if constexpr (T == Traversal::FIELD) {
        HS_PROFILE(prf_field_prepare);
        prepare_at(t);
        ++counts.field;
      } else if constexpr (T == Traversal::PLOT) {
        HS_PROFILE(prf_plot_prepare);
        prepare_at(t);
        ++counts.plot;
      } else {
        HS_PROFILE(prf_scan_prepare);
        prepare_at(t);
        ++counts.scan;
      }
    }

    HS_FLASH_MEMBER void prepare_at(float t) {
      if (held) {
        interval.at_into(frame->ctx, t);
        GridPipeline::prepare_into(frame->ctx, &frame->prepared);
      } else {
        ::new (static_cast<void *>(frame)) Frame(interval, t);
        held = true;
      }
      bound.emplace(
          GridPipeline::template bind_modulation_stack<PlacedRingField>(
              *frame));
      time = t;
    }

    const Interval &interval;   ///< Frame interval sampled.
    Frame *frame;               ///< Scratch storage of the held frame.
    std::optional<Bound> bound; ///< Stack bound to the held frame.
    Preparations &counts;       ///< Preparation counters.
    float time = 0.0f;          ///< Held frame fraction.
    bool held = false;          ///< The storage holds a prepared frame.
  };

  /** @brief Premultiplied color and coverage. */
  struct Premultiplied {
    float r = 0.0f; ///< Red times alpha.
    float g = 0.0f; ///< Green times alpha.
    float b = 0.0f; ///< Blue times alpha.
    float a = 0.0f; ///< Alpha.
  };

  /** @brief Premultiplies a straight-alpha color.
   * @param color Straight-alpha color.
   * @return Its premultiplied channels. */
  static Premultiplied premultiply(const Color4 &color) {
    return {color.color.r * color.alpha, color.color.g * color.alpha,
            color.color.b * color.alpha, color.alpha};
  }

  /** @brief Composites a premultiplied color over a pixel.
   * @param under Destination pixel.
   * @param over Premultiplied source.
   * @return over + under · (1 − over.a). */
  static Pixel composite_over(const Pixel &under, const Premultiplied &over) {
    const float keep = 1.0f - over.a;
    return Pixel(round_linear_channel(over.r + under.r * keep),
                 round_linear_channel(over.g + under.g * keep),
                 round_linear_channel(over.b + under.b * keep));
  }

  /**
   * @brief Composites column shaders source-over the canvas, one prepared
   *        state per sweep time.
   * @tparam SAMPLES Samples per pixel: 1, or 4 on the 2x2 grid.
   * @tparam PrepareTime Callable taking a first-arm column and returning the
   *         state its two columns share.
   * @tparam Prepare Callable `(state, x)` returning column x's shader.
   * @param canvas Destination canvas.
   * @param prepare_time Prepares the state of each admitted sweep time.
   * @param prepare Binds a column's shader; with one sample it takes what
   *        Scan::Shader::draw_columns()'s shaders take, with four it takes a
   *        unit direction.
   * @details The samples' premultiplied color and alpha resolve over the
   * pixel's footprint before one composite.
   */
  template <int SAMPLES = 1, typename PrepareTime, typename Prepare>
  HS_FLASH_MEMBER static void draw_columns_over(Canvas &canvas,
                                                PrepareTime &&prepare_time,
                                                Prepare &&prepare) {
    static_assert(SAMPLES == 1 || SAMPLES == 4,
                  "draw_columns_over: one sample or the 2x2 grid");
    Scan::check_canvas_dims<W, H>(canvas);
    if (!math::TrigLUT<W, H>::initialized)
      math::TrigLUT<W, H>::init();
    const ClipRegion &clip = canvas.clip();
    Scan::Shader::check_lut_domain<W, H>(clip);
    const int y_begin = clip.render_y_start();
    const int y_end = clip.render_y_end();
    [[maybe_unused]] const Scan::Shader::SsaaGrid<W, H> grid;
    Scan::walk_clip_column_times<W>(
        clip.x_clip(), [&](int c, bool near, bool far) {
          auto &&state = prepare_time(c);
          for (int arm = 0; arm < 2; ++arm) {
            if (!(arm ? far : near))
              continue;
            const int x = c + arm * (W / 2);
            auto shader = prepare(state, x);
            for (int y = y_begin; y < y_end; ++y) {
              Premultiplied source;
              if constexpr (SAMPLES == 1) {
                source = premultiply(column_sample(shader, x, y));
              } else {
                Scan::Shader::SsaaGrid<W, H> row = grid;
                row.set_row(y);
                for (int i = 0; i < SAMPLES; ++i) {
                  const Premultiplied s = premultiply(shader(row.at(x, i)));
                  source.r += s.r;
                  source.g += s.g;
                  source.b += s.b;
                  source.a += s.a;
                }
                constexpr float MEAN = 1.0f / SAMPLES;
                source = {source.r * MEAN, source.g * MEAN, source.b * MEAN,
                          source.a * MEAN};
              }
              canvas(x, y) = composite_over(canvas(x, y), source);
            }
          }
        });
  }

  /** @brief Parameters of the first preset; every preset varies from them.
   * @return The preset-0 `Params`. */
  static constexpr Params initial_params() {
    Params value;
    value.template get<"projection">().camera_wander = 1.0f;
    value.template get<"projection">().spin_rate = 0.0f;
    value.template get<"projection">().wander = 1.0f;
    value.template get<"projection">().singularity_fade = 3.0f;
    value.template get<"color">().mapping_frequency = 1.0f;
    value.template get<"color">().mapping_phase = 0.0f;
    value.template get<"color">().palette_chroma = 0.8f;
    value.template get<"color">().palette_mapping =
        Pullback::Color::PaletteMapping::LINEAR;
    value.template get<"color">().phase_oscillation_depth = 0.0f;
    value.template get<"color">().phase_oscillation_speed = 0.0f;
    value.template get<"color">().opacity_high = 1.0f;
    value.template get<"color">().opacity_low = 1.0f;
    value.template get<"modulation">().modulation.mechanic.amount = 0.226f;
    value.template get<"modulation">().modulation.enabled = true;
    value.template get<"modulation">().modulation.evaluation =
        Pattern::Evaluation::BAKED_CUBE;
    value.template get<"modulation">().modulation.mechanic.kind =
        ColorModulation::Mechanic::HUE_ROTATION;
    value.template get<"modulation">().modulation.source =
        Pattern::SourceKind::NOISE;
    value.template get<"modulation">().modulation.noise.scale = 1.4721563f;
    value.template get<"modulation">().modulation.noise.speed = 0.000138f;
    value.template get<"source">().angle_rate = 0.027f;
    value.template get<"source">().secondary_rate = 0.8f;
    value.template get<"source">().pattern_freq = 5.0f;
    value.template get<"source">().speed = 0.12859823f;
    return value;
  }

  /**
   * @brief The preset at index in PRESET_IDS and how it departs.
   * @param index Preset number; an index past the last yields preset 0.
   * @return The preset's parameters and departure segue.
   */
  HS_FLASH_MEMBER static constexpr PresetEntry<Params> preset(size_t index) {
    Params value = initial_params();
    if (index == 1) {
      value.template get<"source">().pattern_freq = 3.5f;
      value.template get<"color">().palette_chroma = 0.6f;
    } else if (index == 2) {
      value.template get<"source">().pattern_freq = 7.0f;
      value.template get<"color">().mapping_frequency = 1.5f;
    } else if (index == 3) {
      value.template get<"source">().pattern_freq = 4.0f;
      value.template get<"color">().palette_chroma = 1.0f;
    }
    return {value, Segue::Preset::Lerp{240, math::ease_in_out_sin}};
  }

  /** @brief Registers the display options and starts the placement
   *         rotation. */
  HS_FLASH_MEMBER void after_composed_init() {
    this->template register_described_params<&PlacedRingField::display_fields>(
        display);
    this->timeline.add(
        0, Animation::Rotation<W>(orientation, ROTATION_AXIS.normalized(),
                                  math::TWO_PI_F, ROTATION_FRAMES,
                                  math::ease_linear, {.repeat = true}));
  }

  /** @brief Explicit choreography customization bindings.
   * @return Type-only hook list. */
  static consteval auto choreography_hooks() {
    return Base::choreography_hooks()
        .template extend<
            PlacedRingField,
            Control::HookBinding<Control::ChoreographyHook::INITIAL_PARAMS,
                                 &PlacedRingField::initial_params>,
            Control::HookBinding<Control::ChoreographyHook::PRESET_ROW,
                                 &PlacedRingField::preset>,
            Control::HookBinding<Control::ChoreographyHook::AFTER_COMPOSED_INIT,
                                 &PlacedRingField::after_composed_init>>();
  }

  /** @brief Material preparations since construction.
   * @return Counts by traversal. */
  const Preparations &preparation_counts() const { return preparations; }

  /** @brief The layout of the displayed preset.
   * @return LAYOUTS at the displayed preset index. */
  const Layout &layout() const {
    return LAYOUTS[this->displayed_preset_index() % LAYOUTS.size()];
  }

  /** @brief Commits the stretch controls and advances the Mobius interval,
   *         once per logical frame before any draw. */
  HS_FLASH_MEMBER void advance_composed() {
    const float phase =
        math::TWO_PI_F *
        static_cast<float>(this->timeline.frame() % STRETCH_FRAMES) /
        STRETCH_FRAMES;
    mobius_controls =
        math::mobius_exp(STRETCH, STRETCH_AMPLITUDE * sinf(phase));
    mobius.advance();
  }

  /**
   * @brief Draws the field and the ring in the layout's order.
   * @tparam Interval Frame-interval sampler.
   * @param canvas Destination canvas.
   * @param interval This draw's material interval.
   */
  template <typename Interval>
  HS_FLASH_MEMBER void draw_composed(Canvas &canvas, const Interval &interval) {
    ScratchScope scope(scratch_arena_a);
    MaterialSlot<Interval> slot(interval, scratch_arena_a, preparations);
    const Layout &current = layout();
    if (current.mobius)
      draw_layers(canvas, slot, Render::leading_placement(stages), current);
    else
      draw_layers(canvas, slot,
                  Render::bind_single_valued(Scan::stage_at<0>(stages)),
                  current);
  }

private:
  /// Axis of the placement rotation.
  static constexpr math::Vector ROTATION_AXIS{0.28f, 0.92f, 0.27f};

  /** @brief Rings of the layout in local coordinates.
   * @param index Ring index.
   * @return The index-th coaxial local ring. */
  Render::Ring local_ring(int index) const {
    return Render::Ring(ring_basis, RING_RADII[index], 0.0f);
  }

  /** @brief Marks the ring's progress origin.
   * @param material Material color.
   * @param progress Ring progress in [0, 1).
   * @return The origin color within ORIGIN_MARK of progress 0, else
   *         @p material. */
  static Color4 mark_origin(const Color4 &material, float progress) {
    return progress < ORIGIN_MARK ? Color4(ORIGIN_COLOR, 1.0f) : material;
  }

  /** @brief The material of a ring sample.
   * @tparam T Traversal the sample's preparation counts against.
   * @param slot Material slot.
   * @param local Unit local direction of the sample.
   * @param f Fragment receiving the color.
   * @param t The sample's sweep time. */
  template <Traversal T, typename Slot>
  HS_HOT_INLINE static void stroke_color(Slot &slot, const math::Vector &local,
                                         Fragment &f, float t) {
    f.color = slot.template at<T>(t).shade(local);
  }

  /** @brief The color of a ring sample, marked at its progress origin when
   *         Display::show_origin is on.
   * @tparam T Traversal the sample's preparation counts against.
   * @param slot Material slot.
   * @param local Unit local direction of the sample.
   * @param f Fragment whose v0 holds ring progress; receives the color.
   * @param t The sample's sweep time. */
  template <Traversal T, typename Slot>
  HS_HOT_INLINE void ring_color(Slot &slot, const math::Vector &local,
                                Fragment &f, float t) const {
    stroke_color<T>(slot, local, f, t);
    if (display.show_origin)
      f.color = mark_origin(f.color, f.v0);
  }

  /** @brief A column's sweep time.
   * @param c First-arm column.
   * @return Its frame fraction; the frame end on a flat surface. */
  static float column_time(int c) {
    return Spacetime::flat_surface() ? 1.0f
                                     : Spacetime::SamplingSurface<W>::time(c);
  }

  /** @brief Shades one pixel with a column shader.
   * @param shader Column shader taking latitude sine and cosine or a unit
   *        direction.
   * @param x Column.
   * @param y Row.
   * @return The shader's color. */
  template <typename Shader>
  HS_HOT_INLINE static Color4 column_sample(Shader &shader, int x, int y) {
    const float sine = math::TrigLUT<W, H>::sin_phi[y];
    const float cosine = math::TrigLUT<W, H>::cos_phi[y];
    if constexpr (std::is_invocable_v<Shader &, float, float>)
      return shader(sine, cosine);
    else
      return shader(math::Vector(sine * math::TrigLUT<W, H>::cos_theta(x),
                                 cosine,
                                 sine * math::TrigLUT<W, H>::sin_theta[x]));
  }

  /**
   * @brief A field column shader at one sweep time.
   * @param slot Slot holding the time's material.
   * @param at Placement prepared at that time.
   * @param x Canvas column.
   * @param opacity Field coverage.
   * @return Shader of the column's pixels: a factored meridian under a rigid
   *         placement, else each pixel pulled back to its local direction.
   */
  template <typename Slot, typename AtTime>
  HS_HOT_INLINE static auto field_column(const Slot &slot, const AtTime &at,
                                         int x, float opacity) {
    if constexpr (AtTime::RIGID) {
      const math::Quaternion inverse = at.pose().conjugate();
      const math::Vector equator(math::TrigLUT<W, H>::cos_theta(x), 0.0f,
                                 math::TrigLUT<W, H>::sin_theta[x]);
      const auto basis = GridPipeline::column_basis(
          slot.prepared(), math::rotate(equator, inverse),
          math::rotate(math::Y_AXIS, inverse));
      return [&slot, basis, evaluator = slot.evaluator(),
              opacity](float sine, float cosine) {
        Color4 color = GridPipeline::shade_column(sine, cosine, slot.prepared(),
                                                  basis, evaluator());
        color.alpha *= opacity;
        return color;
      };
    } else {
      return [&slot, &at, evaluator = slot.evaluator(),
              opacity](const math::Vector &display) {
        Color4 color = GridPipeline::shade(at.to_local(display),
                                           slot.prepared(), evaluator());
        color.alpha *= opacity;
        return color;
      };
    }
  }

  /**
   * @brief Draws the full-screen field at each admitted sweep time.
   * @param canvas Destination canvas.
   * @param slot Material slot.
   * @param placement Object placement.
   * @param write Write operation.
   * @param opacity Field coverage.
   */
  template <typename Slot, typename PlacementT>
  HS_FLASH_MEMBER void draw_field(Canvas &canvas, Slot &slot,
                                  const PlacementT &placement, FieldWrite write,
                                  float opacity) {
    using AtTime = typename PlacementT::AtTime;
    std::optional<AtTime> at;
    const auto prepare_time = [&](int c) -> const AtTime & {
      const float t = column_time(c);
      slot.template at<Traversal::FIELD>(t);
      return at.emplace(placement.at(t));
    };
    const auto prepare = [&](const AtTime &time, int x) {
      return field_column(slot, time, x, opacity);
    };
    if (write == FieldWrite::REPLACE_BEHIND)
      Scan::Shader::draw_column_times<W, H>(canvas, prepare_time, prepare);
    else
      draw_columns_over(canvas, prepare_time, prepare);
  }

  /**
   * @brief Strokes each layout ring with the material at its local points.
   * @param canvas Destination canvas.
   * @param slot Material slot.
   * @param placement Object placement.
   * @param current Displayed layout.
   */
  template <typename Slot, typename PlacementT>
  HS_FLASH_MEMBER void draw_rings(Canvas &canvas, Slot &slot,
                                  const PlacementT &placement,
                                  const Layout &current) {
    for (int i = 0; i < current.rings; ++i) {
      const Render::Ring ring = local_ring(i);
      if (current.stroke == Stroke::PLOT) {
        const auto stroke = [&](const math::Vector &local, Fragment &f,
                                float t) {
          ring_color<Traversal::PLOT>(slot, local, f, t);
        };
        Plot::draw_placed_ring<W, H>(plot_sink, canvas, placement, ring,
                                     stroke);
      } else if constexpr (!PlacementT::RIGID) {
        const auto stroke = [&](const math::Vector &local, Fragment &f,
                                float t) {
          ring_color<Traversal::SCAN>(slot, local, f, t);
        };
        Scan::rasterize<W, H>(stages, canvas, SDF::Ring(ring, SCAN_HALF_WIDTH),
                              TimedShaderRef(stroke));
      }
    }
  }

  /**
   * @brief Draws one frame's layers in the layout's order.
   * @param canvas Destination canvas.
   * @param slot Material slot.
   * @param placement Object placement shared by the field and the rings.
   * @param current Displayed layout.
   */
  template <typename Slot, typename PlacementT>
  HS_FLASH_MEMBER void draw_layers(Canvas &canvas, Slot &slot,
                                   const PlacementT &placement,
                                   const Layout &current) {
    const auto field = [&] {
      HS_PROFILE(prf_field_draw);
      draw_field(canvas, slot, placement, current.field, current.field_opacity);
    };
    const auto rings = [&] {
      HS_PROFILE(prf_ring_draw);
      draw_rings(canvas, slot, placement, current);
    };
    if (current.field == FieldWrite::REPLACE_BEHIND) {
      field();
      rings();
    } else {
      rings();
      field();
    }
  }

  static_assert(
      [] {
        for (const Layout &entry : LAYOUTS)
          if ((entry.stroke == Stroke::SCAN && !entry.mobius) ||
              entry.rings < 1 || entry.rings > MAX_RINGS)
            return false;
        return true;
      }(),
      "a scanned stroke needs the Mobius placement; rings fit RING_RADII");

  /// Local frame of the coaxial rings.
  math::Basis ring_basis = math::make_basis(
      math::Quaternion(), math::Vector(0.35f, 0.25f, 0.9f).normalized());
  math::Orientation<> orientation;    ///< Placement rotation.
  math::MobiusParams mobius_controls; ///< Live stretch coefficients.
  Render::MobiusPlacement mobius{mobius_controls}; ///< Stretch interval.
  /// Placement stages the scanned stroke pulls pixels back through.
  Pipeline<W, H, Filter::World::Orient, Filter::World::Mobius> stages{
      orientation, mobius};
  /// Screen stages the traced ring plots into.
  Pipeline<W, H, Filter::Screen::AntiAlias<W, H>> plot_sink;
  Preparations preparations; ///< Material preparations by traversal.
  Display display;           ///< Display options.
};
