/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * LICENSE: ALL RIGHTS RESERVED. No redistribution or use without explicit
 * permission.
 */
#pragma once

/**
 * @file PlacedRingField.h
 * @brief A moving medial weave shaded by a stationary hexagonal field.
 */

#include <algorithm>
#include <array>
#include <cmath>
#include <iterator>
#include <string_view>
#include <tuple>
#include "core/animation/animation.h"
#include "core/color/palette_selection.h"
#include "core/math/scalar_kernels.h"
#include "core/mesh/solids.h"
#include "core/platform/effect_identity.h"
#include "core/render/filter/screen_anti_alias.h"
#include "core/render/filter/world_mobius.h"
#include "core/render/filter/world_orient.h"
#include "core/render/plot/column_forward.h"
#include "core/render/plot/mesh.h"
#include "core/render/pullback/composed_effect.h"
#include "core/render/shading.h"

#if HS_ENABLE_TEST_HOOKS
namespace hs_test::effects_tests {
struct PlacedRingFieldWhiteBox;
}
#endif

/** @brief Stage spec for `PlacedRingField`. */
struct PlacedRingFieldSpec : Pullback::Spec {
  static constexpr auto PROJECTION_MOTION = Pullback::ProjectionMotion::STATIC;
  static constexpr bool PERSISTENT_PREPARED_FRAME = false; ///< Uses scratch.
  /// Effect-local fields exposed alongside the material pipeline.
  static constexpr size_t EFFECT_PARAMETERS = 2;

  /// Stationary hexagonal cell source.
  using HexCells =
      Pullback::FixedTessellationParams<Pattern::TessellationKind::HEXAGONAL,
                                        Pattern::TessellationFill::CELLS>;

  /** @brief Fixed display-space material pipeline.
   * @tparam B The effect's binding. */
  template <typename B>
  using Pipeline = Pullback::Pipeline<
      B,
      Pullback::Stage::Project<typename Pullback::ProjectionPolicyFor<
          Pullback::ProjectionKind::EQUIRECTANGULAR, B>::Type>,
      Pullback::Stage::Sample<
          typename Pullback::SourcePolicyFor<HexCells, B>::Type,
          Pullback::Weight::Projection, Pullback::ProjectionCoverage::Weight>,
      Pullback::Stage::Colorize<
          Pullback::Color::GeneratedPalette<Pullback::AuthoredColorProvider<
              B, Pullback::Color::BrightnessEnvelope::ASCENDING>>>>;
};
/// Parameter block derived from `PlacedRingFieldSpec`.
using PlacedRingFieldParams = Pullback::ParamsFor<PlacedRingFieldSpec>;

/**
 * @brief An interlaced medial graph painted with a stationary hexagonal tiling.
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
  /// Preset identities, indexed by preset number.
  static constexpr std::array<std::string_view, 1> PRESET_IDS{
      "catalog-defaults"};
  /// Frames in the catalog-default preset slot.
  static constexpr uint16_t PRESET_DWELL_FRAMES = 600;
  /// Params layout version; snapshots tagged with another are rejected.
  static constexpr uint32_t PARAMETER_SCHEMA_VERSION = 8;

  /** @brief Builds the catalog-default parameters.
   * @return Hexagonal cell and palette settings. */
  static constexpr Params initial_params() {
    Params value;
    auto &source = value.template get<"source">();
    source.cell_scale = 43.0f / math::TWO_PI_F;
    source.cell_shape = 1.0f;
    source.cell_softness = 0.2277459204f;
    source.cell_radius = 0.4275822341f;

    auto &color = value.template get<"color">();
    color.palette_type = static_cast<uint8_t>(AuthoredPaletteType::PROCEDURAL);
    constexpr auto FIRE_GLOW = std::find(std::begin(AUTHORED_PALETTE_NAME_IDS),
                                         std::end(AUTHORED_PALETTE_NAME_IDS),
                                         std::string_view{"fire-glow"});
    static_assert(FIRE_GLOW != std::end(AUTHORED_PALETTE_NAME_IDS));
    color.palette_name =
        static_cast<uint8_t>(FIRE_GLOW - std::begin(AUTHORED_PALETTE_NAME_IDS));
    color.palette_chroma = 1.0f;
    color.brightness_envelope = Pullback::Color::BrightnessEnvelope::ASCENDING;
    return value;
  }

  /** @brief Returns the single material preset.
   * @return Catalog defaults with a snap departure. */
  HS_FLASH_MEMBER static constexpr PresetEntry<Params> preset(size_t) {
    return {initial_params(), Segue::Preset::Snap{}};
  }

  /** @brief Registers the weave controls, builds the weave and fade tables
   * and starts the placement rotation. */
  HS_FLASH_MEMBER void after_composed_init() {
    constexpr size_t VERTICES = Solids::MAX_SOLID_EDGES;
    constexpr size_t EDGES = Solids::MAX_SOLID_FACE_SLOTS;
    constexpr size_t WEAVE_BYTES =
        VERTICES * (sizeof(math::Vector) + sizeof(uint16_t)) +
        EDGES * (sizeof(Plot::Mesh::Edge) + 2 * sizeof(float)) +
        alignof(math::Vector) + alignof(uint16_t) + alignof(Plot::Mesh::Edge) +
        2 * alignof(float);
    static_assert(
        Base::device_footprint_bytes() + WEAVE_BYTES +
                Filter::World::Orient::storage_bytes(W) <=
            DEVICE_PERSISTENT_BUDGET,
        "PlacedRingField persistent footprint exceeds the device partition");
    this->template register_effect_params<&PlacedRingField::control_fields>(
        controls);
    filters.init_storage(persistent_arena);
    weave_vertices.bind(persistent_arena, VERTICES);
    weave_edges.bind(persistent_arena, EDGES);
    weave_start_owners.bind(persistent_arena, VERTICES);
    weave_arc_lengths.bind(persistent_arena, EDGES);
    weave_fade_fractions.bind(persistent_arena, EDGES);
    prepare_weave();
    prepare_fades();
#if HS_ENABLE_PARAM_GUI_BRIDGE
    this->set_parameter_updated_hook(
        [](ParamHost *host, const char *, bool is_enum) {
          auto &effect = *static_cast<PlacedRingField *>(host);
          if (is_enum)
            effect.prepare_weave();
          effect.prepare_fades();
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

  /** @brief Refreshes changed weave and fade tables in builds without the GUI
   * bridge, then advances the Mobius placement interval. */
  HS_FLASH_MEMBER void advance_composed() {
#if !HS_ENABLE_PARAM_GUI_BRIDGE
    prepare_weave();
    prepare_fades();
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
   * @brief Draws moving arcs through a material fixed in display space.
   * @param canvas Destination canvas.
   * @param interval Held material frame.
   */
  HS_FLASH_MEMBER void
  draw_composed(Canvas &canvas,
                const Pullback::HeldFrameInterval<FrameState> &interval) {
    ScratchScope scope(scratch_arena_a);
    auto *context = scratch_arena_a.make<FrameState>(interval.frame);
    auto &source = context->params.template get<"source">();
    // Longitude wraps after a whole number of horizontal lattice periods.
    source.cell_scale =
        std::max(1.0f, roundf(source.cell_scale * math::TWO_PI_F)) /
        math::TWO_PI_F;
    auto *frame = scratch_arena_a.make<typename GridPipeline::Frame>(*context);
    const auto shader = [this, frame](const math::Vector &display, Fragment &f,
                                      float) {
      f.color = shade_weave(GridPipeline::shade(display, *frame), f);
    };
    const WeaveEndpoints endpoints{weave_vertices, weave_edges};
    Plot::draw_edges_ahead<W, H, /*GROUP_TIMES=*/true>(
        filters, canvas, weave_edges.size(), endpoints, shader,
        Plot::PoseAhead(nullptr), /*source_positions=*/false,
        /*chained=*/false);
  }

private:
  static constexpr math::Vector ROTATION_AXIS{0.28f, 0.92f, 0.27f};
  static constexpr int ROTATION_FRAMES = 640;
  static constexpr int STRETCH_FRAMES = 288;
  static constexpr float STRETCH_AMPLITUDE = 0.9f;
  static constexpr math::MobiusGenerator STRETCH{
      {0.55f, 0.15f}, {0.18f, -0.06f}, {-0.12f, 0.1f}};

  struct Controls {
    Solids::BaseMesh solid = Solids::BaseMesh::CUBE;
    float fade_degrees = 23.0f;
  };

  static constexpr auto control_fields() {
    return std::tuple{
        Control::Field<Controls, Solids::BaseMesh>{
            .id = "base_mesh",
            .member = &Controls::solid,
            .name = "Base Mesh",
            .spec = {.min = 0,
                     .max = static_cast<int64_t>(Solids::BASE_MESH_COUNT) - 1,
                     .preset = false,
                     .options = Solids::BASE_MESH_OPTIONS,
                     .export_options = Solids::BASE_MESH_EXPORT_OPTIONS,
                     .option_count = Solids::BASE_MESH_COUNT}},
        Control::Field<Controls, float>{
            .id = "weave_fade_degrees",
            .member = &Controls::fade_degrees,
            .name = "Weave Fade (deg)",
            .spec = {.min = 1.0f, .max = 45.0f, .preset = false}}};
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
    weave_arc_lengths.clear();
    weave_fade_fractions.clear();
    for (size_t i = 0; i < weave_vertices.size(); ++i)
      weave_start_owners.emplace_back();

    // Ambo emits the descendants of the input faces before the vertex figures.
    size_t offset = 0;
    for (size_t face = 0; face < source.face_counts.size(); ++face) {
      const size_t count = rectified.face_counts[face];
      for (size_t corner = 0; corner < count; ++corner) {
        const uint16_t from = rectified.faces[offset + corner];
        const uint16_t to = rectified.faces[offset + (corner + 1) % count];
        weave_edges.push_back({from, to});
        weave_arc_lengths.push_back(
            math::angle_between(weave_vertices[from], weave_vertices[to]));
      }
      offset += count;
    }
    Plot::Mesh::assign_woven_start_owners(
        weave_edges, weave_start_owners.data(), weave_start_owners.size());
    prepared_solid = controls.solid;
  }

  HS_FLASH_MEMBER void prepare_fades() {
    if (!weave_fade_fractions.empty() &&
        prepared_fade_degrees == controls.fade_degrees)
      return;

    ScratchScope scope(scratch_arena_a);
    float *crossing_fades =
        scratch_arena_a.allocate_n<float>(weave_vertices.size());
    const float requested = controls.fade_degrees * math::RADIANS_PER_DEGREE;
    std::fill_n(crossing_fades, weave_vertices.size(), requested);
    for (size_t i = 0; i < weave_edges.size(); ++i) {
      float &fade = crossing_fades[weave_edges[i].v];
      fade = std::min(fade, weave_arc_lengths[i]);
    }

    weave_fade_fractions.clear();
    for (size_t i = 0; i < weave_edges.size(); ++i)
      weave_fade_fractions.push_back(crossing_fades[weave_edges[i].v] /
                                     weave_arc_lengths[i]);
    prepared_fade_degrees = controls.fade_degrees;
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

  Color4 shade_weave(Color4 color, const Fragment &f) const {
    const auto edge = static_cast<size_t>(f.v2);
    if (f.v0 == 0.0f && !Plot::Mesh::owns_woven_start_sample(
                            weave_edges, weave_start_owners.data(), edge))
      return Color4(color.color, 0.0f);
    color.alpha *= Render::underpass_alpha(f.v0, weave_fade_fractions[edge]);
    return color;
  }

  math::Orientation<> orientation;
  math::MobiusParams mobius_controls;
  Render::MobiusPlacement mobius{mobius_controls};
  Pipeline<W, H, Filter::World::Orient, Filter::World::Mobius,
           Filter::Screen::AntiAlias<W, H>>
      filters{Filter::World::Orient(orientation), Filter::World::Mobius(mobius),
              Filter::Screen::AntiAlias<W, H>()};
  Controls controls;
  Solids::BaseMesh prepared_solid = Solids::BaseMesh::CUBE;
  ArenaVector<math::Vector> weave_vertices;
  ArenaVector<Plot::Mesh::Edge> weave_edges;
  ArenaVector<uint16_t> weave_start_owners;
  ArenaVector<float> weave_arc_lengths;
  ArenaVector<float> weave_fade_fractions;
  float prepared_fade_degrees = 0.0f;
};
