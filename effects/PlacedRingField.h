/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * LICENSE: ALL RIGHTS RESERVED. No redistribution or use without explicit
 * permission.
 */
#pragma once

/**
 * @file PlacedRingField.h
 * @brief A forward-plotted medial weave with a traveling material.
 */

#include <array>
#include <cmath>
#include <string_view>
#include <tuple>
#include "core/animation/animation.h"
#include "core/math/scalar_kernels.h"
#include "core/mesh/solids.h"
#include "core/platform/effect_identity.h"
#include "core/render/filter/screen_anti_alias.h"
#include "core/render/filter/world_mobius.h"
#include "core/render/filter/world_orient.h"
#include "core/render/placed_material.h"
#include "core/render/placement_binding.h"
#include "core/render/plot/placed.h"
#include "core/render/pullback/composed_effect.h"
#include "core/render/shading.h"

#if HS_ENABLE_TEST_HOOKS
namespace hs_test::effects_tests {
struct PlacedRingFieldWhiteBox;
}
#endif

/** @brief Stage spec for `PlacedRingField`. */
struct PlacedRingFieldSpec : Pullback::Spec {
  static constexpr PaletteHarmony HARMONY = PaletteHarmony::TRIADIC;
  static constexpr auto PROJECTION_MOTION =
      Pullback::ProjectionMotion::ANIMATED;
  /// Samples animation continuously across each two-arm half-turn.
  static constexpr auto TEMPORAL = Pullback::TemporalPolicy::phase();
  /// Supports the factored meridian material evaluator.
  static constexpr bool FACTORED_COLUMNS = true;
  /// Prepares material frames in scratch storage per draw.
  static constexpr bool PERSISTENT_PREPARED_FRAME = false;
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
              Pullback::ProjectionCoverageMode::NONE, B, void>::Type>,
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
 * @brief An interlaced medial graph painted with a projected twin wave.
 * @tparam W Canvas width in pixels.
 * @tparam H Canvas height in pixels.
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
  /// Preset IDs retained for existing simulator links.
  static constexpr std::array<std::string_view, 4> PRESET_IDS{
      "placed-ring", "rigid-ring", "ring-stack", "scanned-stroke"};
  /// Frames each preset holds before advancing.
  static constexpr uint16_t PRESET_DWELL_FRAMES = 480;
  /// Params layout version; snapshots tagged with another are rejected.
  static constexpr uint32_t PARAMETER_SCHEMA_VERSION = 2;

  /** @brief Parameters of the first preset; every preset varies from them.
   * @return The preset-0 `Params`. */
  static constexpr Params initial_params() {
    Params value;
    value.template get<"projection">().camera_wander = 0.25f;
    value.template get<"projection">().spin_rate = 0.0f;
    value.template get<"projection">().wander = 0.35f;
    value.template get<"projection">().singularity_fade = 1.6f;
    value.template get<"color">().mapping_frequency = 2.3f;
    value.template get<"color">().mapping_phase = 0.0f;
    value.template get<"color">().palette_chroma = 1.0f;
    value.template get<"color">().palette_mapping =
        Pullback::Color::PaletteMapping::LINEAR;
    value.template get<"color">().phase_oscillation_depth = 0.0f;
    value.template get<"color">().phase_oscillation_speed = 0.0f;
    value.template get<"color">().opacity_high = 1.0f;
    value.template get<"color">().opacity_low = 0.0f;
    value.template get<"modulation">().modulation.mechanic.amount = 0.14f;
    value.template get<"modulation">().modulation.enabled = true;
    value.template get<"modulation">().modulation.evaluation =
        Pattern::Evaluation::BAKED_CUBE;
    value.template get<"modulation">().modulation.mechanic.kind =
        ColorModulation::Mechanic::HUE_ROTATION;
    value.template get<"modulation">().modulation.source =
        Pattern::SourceKind::NOISE;
    value.template get<"modulation">().modulation.noise.scale = 1.4721563f;
    value.template get<"modulation">().modulation.noise.speed = 0.000138f;
    value.template get<"source">().angle_rate = 0.043f;
    value.template get<"source">().secondary_rate = 0.63f;
    value.template get<"source">().pattern_freq = 3.0f;
    value.template get<"source">().speed = 0.095f;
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
      value.template get<"source">().pattern_freq = 2.0f;
      value.template get<"source">().speed = 0.065f;
      value.template get<"color">().mapping_frequency = 1.35f;
    } else if (index == 2) {
      value.template get<"source">().pattern_freq = 5.0f;
      value.template get<"source">().speed = 0.15f;
      value.template get<"color">().mapping_phase = 0.35f;
    } else if (index == 3) {
      value.template get<"source">().pattern_freq = 3.7f;
      value.template get<"source">().secondary_rate = 1.12f;
      value.template get<"color">().mapping_frequency = 3.6f;
    }
    return {value, Segue::Preset::Fade{240}};
  }

  /** @brief Registers the solid selector and starts the placement rotation. */
  HS_FLASH_MEMBER void after_composed_init() {
    this->template register_effect_params<&PlacedRingField::control_fields>(
        controls);
    weave_vertices.bind(persistent_arena, Solids::MAX_SOLID_EDGES);
    weave_edges.bind(persistent_arena, Solids::MAX_SOLID_FACE_SLOTS);
    weave_start_owners.bind(persistent_arena, Solids::MAX_SOLID_EDGES);
    prepare_weave();
#if HS_ENABLE_PARAM_GUI_BRIDGE
    this->set_parameter_updated_hook(
        [](ParamHost *host, const char *, bool is_enum) {
          if (is_enum)
            static_cast<PlacedRingField *>(host)->prepare_weave();
        });
#endif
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

  /** @brief Advances the Mobius placement interval once per frame. */
  HS_FLASH_MEMBER void advance_composed() {
#if !HS_ENABLE_PARAM_GUI_BRIDGE
    prepare_weave();
#endif
    const float phase =
        math::TWO_PI_F *
        static_cast<float>(this->timeline.frame() % STRETCH_FRAMES) /
        STRETCH_FRAMES;
    mobius_controls =
        math::mobius_exp(STRETCH, STRETCH_AMPLITUDE * sinf(phase));
    mobius.advance();
  }

  /**
   * @brief Draws the weave at each destination column's sweep time.
   * @tparam Interval Material frame interval sampler.
   * @param canvas Destination canvas.
   * @param interval Material interval.
   */
  template <typename Interval>
  HS_FLASH_MEMBER void draw_composed(Canvas &canvas, const Interval &interval) {
    ScratchScope scope(scratch_arena_a);
    auto material = Render::material<GridPipeline, PlacedRingField>(
        interval, scratch_arena_a, preparations);
    const auto shader = Render::on_surface<Render::MaterialTraversal::PLOT>(
        material, [this](const Color4 &color, const Fragment &f) {
          return shade_weave(color, f);
        });
    const WeaveEndpoints endpoints{weave_vertices, weave_edges};
    if (this->displayed_preset_index() == 1)
      Plot::draw_placed_edges<W, H>(
          plot_sink, canvas,
          Render::bind_single_valued(Scan::stage_at<0>(stages)),
          weave_edges.size(), endpoints, shader, true, false);
    else
      Plot::draw_placed_edges<W, H>(
          plot_sink, canvas, Render::leading_placement(stages),
          weave_edges.size(), endpoints, shader, true, false);
  }

private:
  static constexpr math::Vector ROTATION_AXIS{0.28f, 0.92f, 0.27f};
  static constexpr int ROTATION_FRAMES = 640;
  static constexpr int STRETCH_FRAMES = 288;
  static constexpr float STRETCH_AMPLITUDE = 0.9f;
  static constexpr math::MobiusGenerator STRETCH{
      {0.55f, 0.15f}, {0.18f, -0.06f}, {-0.12f, 0.1f}};

  static constexpr float WEAVE_GAP = 0.18f;
  static constexpr uint16_t NO_OWNER = UINT16_MAX;

  struct Controls {
    Solids::BaseMesh solid = Solids::BaseMesh::CUBE;
  };

  static constexpr auto control_fields() {
    return std::tuple{Control::Field<Controls, Solids::BaseMesh>{
        .id = "base_mesh",
        .member = &Controls::solid,
        .name = "Base Mesh",
        .spec = {.min = 0,
                 .max = static_cast<int64_t>(Solids::BASE_MESH_COUNT) - 1,
                 .preset = false,
                 .options = Solids::BASE_MESH_OPTIONS,
                 .export_options = Solids::BASE_MESH_EXPORT_OPTIONS,
                 .option_count = Solids::BASE_MESH_COUNT}}};
  }

  HS_FLASH_MEMBER void prepare_weave() {
    if (!weave_edges.empty() && prepared_solid == controls.solid)
      return;

    ScratchScope source_scope(scratch_arena_a);
    ScratchScope temporary_scope(scratch_arena_b);
    const auto &entry = Solids::get_entry(static_cast<size_t>(controls.solid));
    const PolyMesh source = entry.generate(scratch_arena_a, scratch_arena_b);
    const PolyMesh rectified =
        MeshOps::ambo(source, scratch_arena_a, scratch_arena_b);

    weave_vertices.clear();
    weave_vertices.append_bulk(rectified.vertices.data(),
                               rectified.vertices.size());
    weave_edges.clear();
    weave_start_owners.clear();
    for (size_t i = 0; i < weave_vertices.size(); ++i)
      weave_start_owners.push_back(NO_OWNER);

    // Ambo emits the descendants of the input faces before the vertex figures.
    size_t offset = 0;
    for (size_t face = 0; face < source.face_counts.size(); ++face) {
      const size_t count = rectified.face_counts[face];
      for (size_t corner = 0; corner < count; ++corner) {
        const uint16_t from = rectified.faces[offset + corner];
        const uint16_t to = rectified.faces[offset + (corner + 1) % count];
        if (weave_start_owners[from] == NO_OWNER)
          weave_start_owners[from] = static_cast<uint16_t>(weave_edges.size());
        weave_edges.push_back({from, to});
      }
      offset += count;
    }
    prepared_solid = controls.solid;
  }

  struct WeaveEndpoints {
    static constexpr bool STATIC = true;
    const ArenaVector<math::Vector> &vertices;
    const ArenaVector<Plot::Mesh::Edge> &edges;

    void operator()(size_t edge, float, math::Vector &a,
                    math::Vector &b) const {
      a = vertices[edges[edge].u];
      b = vertices[edges[edge].v];
    }
  };

  Color4 shade_weave(const Color4 &color, const Fragment &f) const {
    if (f.v0 == 0.0f) {
      const auto edge = static_cast<size_t>(f.v2);
      if (weave_start_owners[weave_edges[edge].u] != edge)
        return Color4(color.color, 0.0f);
    }
    Color4 pulse = shape_pulse(color, f);
    pulse.alpha *= Render::underpass_alpha(f.v0, WEAVE_GAP);
    return pulse;
  }

  static Color4 shape_pulse(const Color4 &color, const Fragment &) {
    const float thread = math::smooth_ramp(0.12f, 0.33f, color.alpha);
    const float crest = math::smooth_ramp(0.42f, 0.76f, color.alpha);
    return Color4(color.color, color.alpha * (0.36f * thread + 0.64f * crest));
  }

  math::Orientation<> orientation;
  math::MobiusParams mobius_controls;
  Render::MobiusPlacement mobius{mobius_controls};
  Pipeline<W, H, Filter::World::Orient, Filter::World::Mobius> stages{
      orientation, mobius};
  Pipeline<W, H, Filter::Screen::AntiAlias<W, H>> plot_sink;
  Render::MaterialPreparations preparations;
  Controls controls;
  Solids::BaseMesh prepared_solid = Solids::BaseMesh::CUBE;
  ArenaVector<math::Vector> weave_vertices;
  ArenaVector<Plot::Mesh::Edge> weave_edges;
  ArenaVector<uint16_t> weave_start_owners;
};
