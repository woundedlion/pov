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
#include <string_view>
#include <tuple>
#include "core/animation/animation.h"
#include "core/platform/effect_identity.h"
#include "core/render/filter/screen_anti_alias.h"
#include "core/render/filter/world_mobius.h"
#include "core/render/filter/world_orient.h"
#include "core/render/placed_material.h"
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
  /// Prepares material frames in scratch storage per draw.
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

  /** @brief Geometry, placement and draw order of one preset. */
  struct Layout {
    bool mobius;   ///< The placement stretches through the Mobius map.
    Stroke stroke; ///< Ring stroke route.
    Render::FieldWrite field; ///< REPLACE draws behind the rings, OVER after.
    float field_opacity;      ///< Field coverage, multiplying material alpha.
    int rings;                ///< Coaxial rings sharing the placement.
  };

  /// Preset layouts, indexed by preset number.
  static constexpr std::array<Layout, 4> LAYOUTS{{
      {true, Stroke::PLOT, Render::FieldWrite::REPLACE, 0.35f, 1},
      {false, Stroke::PLOT, Render::FieldWrite::REPLACE, 0.35f, 1},
      {true, Stroke::PLOT, Render::FieldWrite::REPLACE, 0.25f, 3},
      {true, Stroke::SCAN, Render::FieldWrite::OVER, 0.5f, 1},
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
                                      .spec = {.preset = false}}};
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
    return {value, Segue::Preset::Fade{240}};
  }

  /** @brief Registers the display options and starts the placement
   *         rotation. */
  HS_FLASH_MEMBER void after_composed_init() {
    this->template register_effect_params<&PlacedRingField::display_fields>(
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
  const Render::MaterialPreparations &preparation_counts() const {
    return preparations;
  }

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
    const Layout &current = layout();
    Arena &material_arena = !current.mobius && Spacetime::flat_surface()
                                ? scratch_arena_b
                                : scratch_arena_a;
    ScratchScope scope(material_arena);
    auto material = Render::material<GridPipeline, PlacedRingField>(
        interval, material_arena, preparations);
    if (current.mobius)
      draw_layers(canvas, material, Render::leading_placement(stages), current);
    else
      draw_layers(canvas, material,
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

  /** @brief The color of a ring sample, marked at its progress origin when
   *         Display::show_origin is on.
   * @param material Material at the sample.
   * @param progress Ring progress in [0, 1).
   * @return The finished sample color. */
  Color4 ring_color(const Color4 &material, float progress) const {
    return display.show_origin ? mark_origin(material, progress) : material;
  }

  /**
   * @brief Strokes each layout ring with the material at its local points.
   * @param canvas Destination canvas.
   * @param material Bound material.
   * @param placement Object placement.
   * @param current Displayed layout.
   */
  template <typename MaterialT, typename PlacementT>
  HS_FLASH_MEMBER void draw_rings(Canvas &canvas, MaterialT &material,
                                  const PlacementT &placement,
                                  const Layout &current) {
    const auto finish = [this](const Color4 &color, const Fragment &f) {
      return ring_color(color, f.v0);
    };
    for (int i = 0; i < current.rings; ++i) {
      const Render::Ring ring = local_ring(i);
      if (current.stroke == Stroke::PLOT) {
        Plot::draw_placed_ring<W, H>(
            plot_sink, canvas, placement, ring,
            Render::on_surface<Render::MaterialTraversal::PLOT>(material,
                                                                finish));
      } else if constexpr (!PlacementT::RIGID) {
        const auto stroke = Render::on_surface<Render::MaterialTraversal::SCAN>(
            material, finish);
        Scan::rasterize<W, H>(stages, canvas, SDF::Ring(ring, SCAN_HALF_WIDTH),
                              TimedShaderRef(stroke));
      }
    }
  }

  /**
   * @brief Draws one frame's layers in the layout's order.
   * @param canvas Destination canvas.
   * @param material Bound material.
   * @param placement Object placement shared by the field and the rings.
   * @param current Displayed layout.
   */
  template <typename MaterialT, typename PlacementT>
  HS_FLASH_MEMBER void draw_layers(Canvas &canvas, MaterialT &material,
                                   const PlacementT &placement,
                                   const Layout &current) {
    const auto field = [&] {
      HS_PROFILE(prf_field_draw);
      Render::on_field<W, H>(canvas, material, placement, current.field_opacity,
                             current.field);
    };
    const auto rings = [&] {
      HS_PROFILE(prf_ring_draw);
      draw_rings(canvas, material, placement, current);
    };
    if (current.field == Render::FieldWrite::REPLACE) {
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
  Render::MaterialPreparations preparations; ///< Preparations by traversal.
  Display display;                           ///< Display options.
};
