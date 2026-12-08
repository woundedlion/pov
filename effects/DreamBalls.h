/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * LICENSE: ALL RIGHTS RESERVED. No redistribution or use without explicit
 * permission.
 */
#pragma once

/**
 * @file DreamBalls.h
 * @brief Orbiting copies of a polyhedral wireframe, cycling through solid
 *        presets.
 */

#include "core/math/scalar_kernels.h"
#include "core/platform/effect_identity.h"
#include "core/animation/orientation.h"
#include "core/control/choreography.h"
#include "core/engine/engine.h"

#include <algorithm>
#include <array>
#include <limits>

namespace DreamBallsDetail {
/// Default `DreamBallsParams::weave_gap`.
inline constexpr float WEAVE_GAP_DEFAULT = 0.18f;
} // namespace DreamBallsDetail

namespace hs_test {
namespace effects_tests {
struct DreamBallsWhiteBox;
} // namespace effects_tests
} // namespace hs_test

/**
 * @brief DreamBalls' live, slider-bound render parameters; also the per-preset
 *        value set.
 */
struct DreamBallsParams {
  /// Polyhedron selector.
  using BaseMesh = Solids::BaseMesh;

  /** @brief Selects automatic, source, or forced-medial weave topology. */
  enum class WeaveTopology : uint8_t {
    AUTOMATIC,
    ORIGINAL_WITH_DEFECTS,
    MEDIAL,
  };

  /// Solid whose wireframe is drawn.
  BaseMesh base_mesh = BaseMesh::TETRAHEDRON;
  /// Edge set the woven wireframe draws.
  WeaveTopology weave_topology = WeaveTopology::AUTOMATIC;
  /// Under-crossing fade width at each edge's end, as a fraction of the edge.
  float weave_gap = DreamBallsDetail::WEAVE_GAP_DEFAULT;
  /// Orbiting copies; truncated to an integer, at least 1.
  float num_copies = 1.0f;
  /// Tangent-plane orbit radius of each vertex, in unit-sphere lengths.
  float offset_radius = 0.0f;
  /// Orbit rate; the orbit phase advances 0.01 * this turns per frame.
  float offset_speed = 0.0f;
  /// Wireframe opacity multiplier in [0, 1].
  float alpha = 0.0f;

  bool operator==(const DreamBallsParams &) const = default;
};

/**
 * @brief Orbiting copies of a polyhedral wireframe, cycling through solid
 *        presets.
 * @tparam W Canvas width in pixels.
 * @tparam H Canvas height in pixels.
 * @details Each vertex is displaced in its own tangent plane before being
 *          re-projected onto the sphere.
 */
template <int W, int H>
class DreamBalls
    : public ChoreographedEffect<DreamBalls<W, H>, DreamBallsParams> {
  using Choreography = ChoreographedEffect<DreamBalls<W, H>, DreamBallsParams>;
  friend Choreography;

public:
  /// Machine/display identity and compatibility keys.
  static constexpr hs::EffectIdentity EFFECT_IDENTITY =
      hs::effect_identities::DreamBalls::VALUE;
  /// Canonical machine ID.
  static constexpr std::string_view EFFECT_ID = EFFECT_IDENTITY.machine_id;

  using Params = DreamBallsParams;             ///< Live parameter set.
  using BaseMesh = Solids::BaseMesh;           ///< Polyhedron selector.
  using WeaveTopology = Params::WeaveTopology; ///< Weave edge-set selector.

  /** Snaps. Presets advance at each sprite hand-off; the dwell countdown
      never runs. */
  static constexpr Segue::Preset::Snap DEPARTURE{};
  /// Snapshot schema version; changes with the `Params` layout.
  static constexpr uint32_t PARAMETER_SCHEMA_VERSION = 1;
  /** Bookkeeping only; mirrors the sprite hand-off period. */
  static constexpr uint16_t PRESET_DWELL_FRAMES = 320;

  /** @brief Shared registration, validation and interpolation descriptions.
   *  @return Tuple of `Control::Field` descriptors, one per parameter. */
  static constexpr auto parameter_fields() {
    return std::tuple{
        Control::Field<Params, BaseMesh>{
            .id = "base_mesh",
            .member = &Params::base_mesh,
            .name = "Base Mesh",
            .spec = {.min = 0,
                     .max = static_cast<int64_t>(SOLID_COUNT) - 1,
                     .animated = true,
                     .options = Solids::BASE_MESH_OPTIONS,
                     .export_options = Solids::BASE_MESH_EXPORT_OPTIONS,
                     .option_count = SOLID_COUNT}},
        Control::Field<Params, WeaveTopology>{
            .id = "weave_topology",
            .member = &Params::weave_topology,
            .name = "Weave Topology",
            .spec = {.min = 0,
                     .max = static_cast<int64_t>(
                                std::size(WEAVE_TOPOLOGY_OPTIONS)) -
                            1,
                     .animated = true,
                     .options = WEAVE_TOPOLOGY_OPTIONS,
                     .export_options = WEAVE_TOPOLOGY_EXPORT_OPTIONS,
                     .option_count = std::size(WEAVE_TOPOLOGY_OPTIONS)}},
        Control::Field<Params, float>{.id = "weave_gap",
                                      .member = &Params::weave_gap,
                                      .name = "Weave Gap",
                                      .spec = {.min = WEAVE_GAP_MIN,
                                               .max = WEAVE_GAP_MAX,
                                               .animated = true}},
        Control::Field<Params, float>{
            .id = "num_copies",
            .member = &Params::num_copies,
            .name = "Copies",
            .spec = {.min = COPIES_MIN, .max = COPIES_MAX, .animated = true}},
        Control::Field<Params, float>{
            .id = "offset_radius",
            .member = &Params::offset_radius,
            .name = "Radius",
            .spec = {.min = RADIUS_MIN, .max = RADIUS_MAX, .animated = true}},
        Control::Field<Params, float>{
            .id = "offset_speed",
            .member = &Params::offset_speed,
            .name = "Speed",
            .spec = {.min = SPEED_MIN, .max = SPEED_MAX, .animated = true}},
        Control::Field<Params, float>{
            .id = "alpha",
            .member = &Params::alpha,
            .name = "Alpha",
            .spec = {.min = ALPHA_MIN, .max = ALPHA_MAX, .animated = true}}};
  }

  /** @brief Constructs the effect with the anti-alias screen filter. */
  HS_FLASH_MEMBER DreamBalls()
      : Choreography(W, H,
                     pipeline_config<decltype(filters)>({.strobe = true})),
        filters(Filter::Screen::AntiAlias<W, H>()),
        timed_filters(Filter::World::Orient(drawn_orientation),
                      Filter::Screen::AntiAlias<W, H>()) {}

  /**
   * @brief Builds mesh data, bakes palette LUTs, registers live sliders, and
   *        starts the spawn/spin/orbit animation chain.
   */
  void init() override {
    begin_choreography();
    ArenaSplit{SCRATCH_A_BYTES, DEFAULT_SCRATCH_B_SIZE}.configure();
    loaded_solids = persistent_arena.make_n<SolidData>(SOLID_COUNT);
    timed_filters.init_storage(persistent_arena);
    setup_solids();

    blood_stream_composition.bind(&blood_stream_palette, &blood_stream_fade);
    // Deduced extent: a short list would leave a preset's palette null.
    const Palette *const palettes[] = {
        &blood_stream_falloff,   &blood_stream_falloff,
        &Palettes::RICH_SUNSET,  &Palettes::LAVENDER_LAKE,
        &Palettes::MAUVE_FADE,   &Palettes::CORAL_BLUE,
        &Palettes::BRUISED_MOSS, &Palettes::LAVENDER_LAKE,
        &Palettes::PLUM_SUNRISE, &Palettes::BRUISED_MANGO};
    static_assert(std::size(palettes) == PRESET_COUNT,
                  "DreamBalls: one palette per PRESETS entry");
    std::copy_n(std::begin(palettes), PRESET_COUNT, preset_palettes.begin());
    live_palette = preset_palettes[0];
    baked_palettes[0].bake(persistent_arena, *live_palette);
    baked_palettes[1].bake(persistent_arena, *live_palette);

    this->register_described_params();

    timeline.add(
        0, Animation::PeriodicTimer(SPIN_PERIOD_FRAMES,
                                    [this](Canvas &) { this->spin_slices(); },
                                    {.repeat = true}));
    timeline.add(
        WALK_DELAY_FRAMES,
        Animation::RandomWalk<W>(global_orientation, math::Y_AXIS, noise,
                                 Animation::RandomWalk<W>::Options::Languid()));
    // Wrap the integrated phase to [0,1) so the orbit trig stays in precise range.
    timeline.add(0,
                 Animation::Driver(orbit_phase, &params.offset_speed, 0.01f));

    crossfade.overlap = CROSSFADE_OVERLAP;
    spawn_sprite();
  }

  /**
   * @brief Advances the timeline, which drives all spawning and rendering.
   */
  void draw_frame() override {
    Canvas canvas(*this);
    // Mirror live slider edits into the active sprite's snapshot; the previous
    // sprite's slot stays at the values it was spawned with.
    param_slots[active_bake] = params;
    plateau_hold.step(anims_paused);
    {
      HS_PROFILE(db_timeline_step);
      timeline.step(canvas);
    }
  }

private:
  using Choreography::anims_paused;
  using Choreography::begin_choreography;
  using Choreography::params;
  using Choreography::timeline;

  /**
   * @brief Tracks the committed preset's palette; a non-automatic change also
   *        retargets the live sprite.
   * @details An automatic advance leaves the rebake to the following
   * spawn_sprite(), so the new palette lands on the fresh sprite's slot.
   * @param change The committed preset change.
   */
  HS_FLASH_MEMBER void
  preset_changed(const Effect::PresetChange &change) override {
    pose_history.reset();
    live_palette = preset_palettes[change.to];
    if (change.origin != Effect::PresetChangeOrigin::AUTOMATIC) {
      baked_palettes[active_bake].rebake(*live_palette);
      param_slots[active_bake] = params;
    }
#ifdef HS_PROFILE_ENABLE
    hs::log("Preset: %u/%u", static_cast<unsigned>(change.to + 1),
            static_cast<unsigned>(this->getPresetCount()));
#endif
  }

  friend struct ::hs_test::effects_tests::DreamBallsWhiteBox;

  static constexpr float COPIES_MIN = 1.0f, COPIES_MAX = 20.0f;
  static constexpr float RADIUS_MIN = 0.0f, RADIUS_MAX = 1.0f;
  static_assert(RADIUS_MIN >= 0.0f && RADIUS_MAX <= 1.0f,
                "orbit_bounds is certified for radius in [0, 1]");
  static constexpr float SPEED_MIN = 0.0f, SPEED_MAX = 5.0f;
  static constexpr float ALPHA_MIN = 0.0f, ALPHA_MAX = 1.0f;
  static constexpr float WEAVE_GAP_MIN = 0.02f, WEAVE_GAP_MAX = 0.45f;
  static constexpr size_t PRESET_COUNT = 10;
  static constexpr size_t SOLID_COUNT = Solids::BASE_MESH_COUNT;
  static constexpr const char *WEAVE_TOPOLOGY_OPTIONS[] = {
      "Automatic", "Original with defects", "Medial"};
  static constexpr const char *WEAVE_TOPOLOGY_EXPORT_OPTIONS[] = {
      "WeaveTopology::AUTOMATIC", "WeaveTopology::ORIGINAL_WITH_DEFECTS",
      "WeaveTopology::MEDIAL"};
  static_assert(SOLID_COUNT == std::size(Solids::simple_registry) +
                                   std::size(Solids::catalan_registry));
  static_assert(std::size(WEAVE_TOPOLOGY_OPTIONS) ==
                std::size(WEAVE_TOPOLOGY_EXPORT_OPTIONS));
  static_assert(std::size(WEAVE_TOPOLOGY_OPTIONS) ==
                static_cast<size_t>(WeaveTopology::MEDIAL) + 1);

  /** Orbit phase in turns, wrapped to [0,1). */
  float orbit_phase = 0.0f;

  /** Per-vertex phase increment (radians), keyed by vertex emission order to
      decorrelate the orbits. */
  static constexpr float VERTEX_PHASE_STAGGER = 0.1f;

  /** @brief Precomputed solid geometry baked into the persistent arena. */
  struct SolidData {
    MeshState mesh_state; /**< Baked vertices and faces. */
    /** First tangent-basis vector per vertex; the second is cross(vertex, u). */
    ArenaVector<math::Vector> tangent_u;
    ArenaVector<Plot::Mesh::Edge>
        original_edges; /**< Unique edges of the source mesh. */
    ArenaVector<Plot::Mesh::Edge>
        automatic_edges; /**< Oriented source or medial edges. */
    ArenaVector<Plot::Mesh::Edge>
        medial_edges; /**< Forced-medial edges for four-regular solids. */
    bool four_regular = false; /**< Every source vertex has degree four. */
  };

  SolidData *loaded_solids = nullptr;
  /** @brief Registry solids the medial-edge term of FOOTPRINT_BYTES covers. */
  static constexpr size_t FOUR_REGULAR_SOLID_COUNT = 5;
  static_assert(Solids::MAX_SOLID_VERTICES <=
                    static_cast<size_t>(Plot::Mesh::DEDUP_CAPACITY),
                "a baked solid must fit the wireframe edge-dedup bitset");

  FastNoiseLite noise;

  math::Orientation<> global_orientation;

  math::Orientation<> drawn_orientation; /**< Retained draw endpoint poses. */
  Params drawn_params;        /**< Parameters of the preceding visible draw. */
  float drawn_phase = 0.0f;   /**< Orbit phase used by the preceding draw. */
  float drawn_opacity = 0.0f; /**< Opacity of the preceding draw. */
  float phase_start = 0.0f;   /**< Unwrapped orbit start for this draw. */
  float opacity_start = 0.0f; /**< Opacity at this draw's start. */
  float motion_bound = 0.0f;  /**< Orbit displacement over the frame. */
  Spacetime::PathBound orbit_path{}; ///< Source vertex derivative bounds.
  Spacetime::Retained<math::Quaternion>
      pose_history; ///< Last visible draw pose.
  bool sprite_unseen =
      true; /**< Whether the current sprite has no visible draw. */

  Pipeline<W, H, Filter::Screen::AntiAlias<W, H>> filters;
  /** Column-time pipeline applying the draw poses to unoriented meshes. */
  Pipeline<W, H, Filter::World::Orient, Filter::Screen::AntiAlias<W, H>>
      timed_filters;
  /** Frames between spin events. */
  static constexpr int SPIN_PERIOD_FRAMES = 160;
  /** Frames in a spin animation. */
  static constexpr int SPIN_FRAMES = 80;
  /** Frames before the orientation walk starts. */
  static constexpr int WALK_DELAY_FRAMES = 9;
  static constexpr int SPRITE_LIFE = 320; /**< Visible frames per sprite. */
  static constexpr int FADE_WINDOW = 32;  /**< Fade-in/out length in frames. */
  /** Only zero overlap is supported by the shared draw history. */
  static constexpr int CROSSFADE_OVERLAP = 0;
  static_assert(CROSSFADE_OVERLAP == 0,
                "DreamBalls draw_scene retains one sprite's draw endpoints");
  /** Frames between sprite hand-offs, which also paces the preset advance. */
  static constexpr int SPRITE_PERIOD = SPRITE_LIFE - CROSSFADE_OVERLAP;
  static_assert(PRESET_DWELL_FRAMES == SPRITE_PERIOD);

  /**
   * @brief Two baked LUTs, ping-ponged per spawn.
   * @details Spawning rebakes the inactive slot; a manual preset change rebakes
   *          the active sprite's slot.
   */
  BakedPaletteStorage baked_palettes[2];
  /** @brief Scratch space for framed meshes, captured controls and cadence. */
  static constexpr size_t SCRATCH_A_BYTES = 32 * 1024;
  static constexpr size_t FOOTPRINT_BYTES =
      Filter::World::Orient::storage_bytes(W) +
      2 * BakedPalette::required_arena_bytes() +
      SOLID_COUNT * sizeof(SolidData) +
      SOLID_COUNT * (Solids::MAX_SOLID_VERTICES * 2 * sizeof(math::Vector) +
                     Solids::MAX_SOLID_FACE_SLOTS * sizeof(uint16_t) +
                     Solids::MAX_SOLID_FACES * sizeof(uint8_t) +
                     3 * Solids::MAX_SOLID_EDGES * sizeof(Plot::Mesh::Edge)) +
      FOUR_REGULAR_SOLID_COUNT * 2 * Solids::MAX_SOLID_EDGES *
          sizeof(Plot::Mesh::Edge);
  static_assert(FOOTPRINT_BYTES <=
                    ArenaSplit{SCRATCH_A_BYTES, DEFAULT_SCRATCH_B_SIZE}
                        .device_persistent(),
                "DreamBalls persistent footprint exceeds its partition");
  // Medial topology turns every source edge into a woven vertex.
  static constexpr size_t WOVEN_VERTEX_BOUND =
      Solids::MAX_SOLID_EDGES > Solids::MAX_SOLID_VERTICES
          ? Solids::MAX_SOLID_EDGES
          : Solids::MAX_SOLID_VERTICES;
  // Woven staging in scratch_a: per-vertex buffers and the framed mesh.
  static constexpr size_t SCRATCH_A_PEAK_BYTES =
      (4 * WOVEN_VERTEX_BOUND + 2 * Solids::MAX_SOLID_EDGES) *
          sizeof(math::Vector) +
      Plot::Mesh::EDGE_MAX_POINTS * sizeof(Fragment) +
      Plot::rasterize_scratch_a_bytes<W>();
  static_assert(SCRATCH_A_PEAK_BYTES <= SCRATCH_A_BYTES,
                "DreamBalls woven staging exceeds its scratch_a budget; "
                "retune the solid bounds or carve a larger scratch arena");
  // Woven staging in scratch_b: the framed edge list and weave-start owners.
  static constexpr size_t SCRATCH_B_PEAK_BYTES =
      2 * Solids::MAX_SOLID_EDGES * sizeof(Plot::Mesh::Edge) +
      WOVEN_VERTEX_BOUND * sizeof(uint16_t) +
      (WOVEN_VERTEX_BOUND + 2 * Solids::MAX_SOLID_EDGES) *
          (2 * sizeof(math::Vector) + sizeof(uint8_t)) +
      alignof(math::Vector);
  static_assert(
      SCRATCH_B_PEAK_BYTES <= DEFAULT_SCRATCH_B_SIZE,
      "DreamBalls woven staging exceeds the default scratch_b budget; "
      "retune the solid bounds or carve a larger scratch arena");
  int active_bake = 0; /**< Slot of the current (most-recently baked) sprite;
                             the next spawn flips this before baking. */
  /**
   * @brief Per-sprite render-param snapshots, ping-ponged with baked_palettes.
   * @details Each sprite renders from its spawn-time slot; live sliders reach
   *          only the active slot.
   */
  Params param_slots[2];
  /** @brief Sprite hand-off crossfade; overlap is CROSSFADE_OVERLAP, set at
   *         init(). */
  Segue::Crossfade crossfade;
  /** Departure gate at the sprite plateau boundary. */
  Segue::PlateauHold plateau_hold;

  ProceduralPalette blood_stream_palette = Palettes::BLOOD_STREAM;
  AlphaFalloffShade blood_stream_fade{[](float t) { return 1.0f - t; }};
  StaticPalette<ProceduralPalette, Coords<>, Colors<AlphaFalloffShade>,
                /*Wrap=*/false>
      blood_stream_composition;
  PaletteFacade<decltype(blood_stream_composition)> blood_stream_falloff{
      &blood_stream_composition};

  static constexpr std::array<PresetEntry<Params>, PRESET_COUNT> PRESETS = {{
      {{BaseMesh::RHOMBICUBOCTAHEDRON, WeaveTopology::AUTOMATIC,
        DreamBallsDetail::WEAVE_GAP_DEFAULT, 18.0f, 0.3f, 0.4f, 0.7f},
       DEPARTURE},
      {{BaseMesh::RHOMBICOSIDODECAHEDRON, WeaveTopology::AUTOMATIC,
        DreamBallsDetail::WEAVE_GAP_DEFAULT, 6.0f, 0.05f, 1.0f, 0.7f},
       DEPARTURE},
      {{BaseMesh::TRUNCATED_CUBOCTAHEDRON, WeaveTopology::AUTOMATIC,
        DreamBallsDetail::WEAVE_GAP_DEFAULT, 6.0f, 0.16f, 1.0f, 0.3f},
       DEPARTURE},
      {{BaseMesh::ICOSIDODECAHEDRON, WeaveTopology::AUTOMATIC,
        DreamBallsDetail::WEAVE_GAP_DEFAULT, 10.0f, 0.16f, 1.0f, 0.3f},
       DEPARTURE},
      {{BaseMesh::SNUB_CUBE, WeaveTopology::AUTOMATIC,
        DreamBallsDetail::WEAVE_GAP_DEFAULT, 4.534f, 0.153f, 2.025f, 0.3f},
       DEPARTURE},
      {{BaseMesh::TRUNCATED_DODECAHEDRON, WeaveTopology::AUTOMATIC,
        DreamBallsDetail::WEAVE_GAP_DEFAULT, 4.515f, 0.179f, 1.89f, 0.7f},
       DEPARTURE},
      {{BaseMesh::TRIAKIS_ICOSAHEDRON, WeaveTopology::AUTOMATIC,
        DreamBallsDetail::WEAVE_GAP_DEFAULT, 4.515f, 0.131f, 1.89f, 0.7f},
       DEPARTURE},
      {{BaseMesh::TRIAKIS_ICOSAHEDRON, WeaveTopology::AUTOMATIC,
        DreamBallsDetail::WEAVE_GAP_DEFAULT, 6.0f, 0.078f, 1.0f, 0.3f},
       DEPARTURE},
      {{BaseMesh::DISDYAKIS_TRIACONTAHEDRON, WeaveTopology::AUTOMATIC,
        DreamBallsDetail::WEAVE_GAP_DEFAULT, 6.0f, 0.03f, 1.0f, 0.3f},
       DEPARTURE},
      {{BaseMesh::TRIAKIS_ICOSAHEDRON, WeaveTopology::AUTOMATIC,
        DreamBallsDetail::WEAVE_GAP_DEFAULT, 6.0f, 0.03f, 1.0f, 0.3f},
       DEPARTURE},
  }};

  /** @brief Per-preset palette, patched at init(). */
  std::array<const Palette *, PRESET_COUNT> preset_palettes = {};
  /** @brief The committed preset's palette; spawns bake from this. */
  const Palette *live_palette = nullptr;

  HS_FLASH_MEMBER static bool source_is_four_regular(const MeshState &mesh,
                                                     Arena &scratch) {
    ScratchScope guard(scratch);
    uint8_t *degrees = scratch.allocate_n<uint8_t>(mesh.vertices.size());
    std::fill_n(degrees, mesh.vertices.size(), static_cast<uint8_t>(0));

    for (uint16_t vertex : mesh.faces) {
      HS_CHECK(vertex < mesh.vertices.size(),
               "DreamBalls: face slot indexes a vertex outside the mesh");
      degrees[vertex]++;
    }
    for (size_t i = 0; i < mesh.vertices.size(); ++i)
      if (degrees[i] != 4)
        return false;
    return true;
  }

  static float under_gap_alpha(float edge_t, float gap) {
    return math::cubic_kernel((1.0f - edge_t) / gap);
  }

  /** @brief Edge array the woven scene draws for @p solid. */
  HS_HOT_INLINE static const ArenaVector<Plot::Mesh::Edge> &
  woven_edges(const SolidData &solid, bool medial) {
    return medial && solid.four_regular ? solid.medial_edges
                                        : solid.automatic_edges;
  }

  /** @brief Vertex count the woven scene's edges index into. */
  HS_HOT_INLINE static size_t woven_vertex_count(const SolidData &solid,
                                                 bool medial) {
    return medial ? solid.original_edges.size()
                  : solid.mesh_state.vertices.size();
  }

  HS_FLASH_MEMBER static void
  assign_woven_start_owners(const ArenaVector<Plot::Mesh::Edge> &edges,
                            uint16_t *owners, size_t vertex_count) {
    std::fill_n(owners, vertex_count, UINT16_MAX);
    for (size_t edge_index = 0; edge_index < edges.size(); ++edge_index) {
      const uint16_t vertex = edges[edge_index].u;
      HS_CHECK(vertex < vertex_count,
               "DreamBalls: woven edge start vertex outside the owner table");
      if (owners[vertex] == UINT16_MAX)
        owners[vertex] = static_cast<uint16_t>(edge_index);
    }
  }

  static bool
  owns_woven_start_sample(const ArenaVector<Plot::Mesh::Edge> &edges,
                          const uint16_t *owners, size_t edge_index) {
    HS_CHECK(edge_index < edges.size(),
             "DreamBalls: woven owner query edge index out of range");
    return owners[edges[edge_index].u] == edge_index;
  }

  HS_FLASH_MEMBER static math::Vector woven_vertex(const SolidData &solid,
                                                   bool medial, size_t vertex) {
    if (!medial)
      return solid.mesh_state.vertices[vertex];
    const auto &edge = solid.original_edges[vertex];
    return math::normalized_or(solid.mesh_state.vertices[edge.u] +
                                   solid.mesh_state.vertices[edge.v],
                               solid.mesh_state.vertices[edge.u]);
  }

  HS_FLASH_MEMBER static void prepare_woven_buffers(
      const SolidData &solid, bool medial,
      const ArenaVector<Plot::Mesh::Edge> &edges,
      ArenaVector<math::Vector> &base_vertices,
      ArenaVector<math::Vector> &frame_u, ArenaVector<math::Vector> &offsets,
      MeshState &framed_mesh, ArenaVector<Plot::Mesh::Edge> &framed_edges) {
    const size_t vertex_count = woven_vertex_count(solid, medial);
    const size_t edge_count = edges.size();

    base_vertices.bind(scratch_arena_a, vertex_count);
    frame_u.bind(scratch_arena_a, vertex_count);
    for (size_t vertex = 0; vertex < vertex_count; ++vertex) {
      const math::Vector base = woven_vertex(solid, medial, vertex);
      base_vertices.push_back(base);
      // Medial vertices are edge midpoints, absent from the baked table.
      frame_u.push_back(medial ? math::tangent_axis(base)
                               : solid.tangent_u[vertex]);
    }

    offsets.bind(scratch_arena_a, vertex_count);
    for (size_t vertex = 0; vertex < vertex_count; ++vertex)
      offsets.push_back(math::Vector());

    framed_mesh.vertices.bind(scratch_arena_a, vertex_count + edge_count);
    for (size_t vertex = 0; vertex < vertex_count + edge_count; ++vertex)
      framed_mesh.vertices.push_back(math::Vector());

    framed_edges.bind(scratch_arena_b, edge_count);
    for (size_t edge = 0; edge < edge_count; ++edge)
      framed_edges.push_back(
          {edges[edge].u, static_cast<uint16_t>(vertex_count + edge)});
  }

  /**
   * @brief Generates each selectable solid and bakes its geometry into the
   *        persistent arena once at init.
   */
  HS_FLASH_MEMBER void setup_solids() {
    size_t four_regular_solids = 0;
    for (size_t solid_idx = 0; solid_idx < SOLID_COUNT; ++solid_idx) {
      const Solids::Entry &entry = Solids::get_entry(solid_idx);
      auto &data = loaded_solids[solid_idx];

      hs::generate(persistent_arena, [&](Arena &target, Arena &a,
                                         Arena &b) HS_FLASH_MEMBER {
        PolyMesh m = Solids::finalize_solid(entry.generate(a, b), a);

        HS_CHECK(m.vertices.size() <= Solids::MAX_SOLID_VERTICES &&
                     m.faces.size() <= Solids::MAX_SOLID_FACE_SLOTS &&
                     m.face_counts.size() <= Solids::MAX_SOLID_FACES,
                 "DreamBalls selectable solid exceeds footprint bounds");

        data.mesh_state.vertices.bind(target, m.vertices.size());
        for (const auto &v : m.vertices) {
          data.mesh_state.vertices.push_back(v);
        }

        data.mesh_state.faces.bind(target, m.faces.size());
        data.mesh_state.face_counts.bind(target, m.face_counts.size());

        int flat_idx = 0;
        for (size_t i = 0; i < m.face_counts.size(); ++i) {
          int count = m.face_counts[i];
          data.mesh_state.face_counts.push_back((uint8_t)count);
          for (int c = 0; c < count; ++c) {
            data.mesh_state.faces.push_back(m.faces[flat_idx++]);
          }
        }

        data.tangent_u.bind(target, data.mesh_state.vertices.size());
        for (const auto &v : data.mesh_state.vertices)
          data.tangent_u.push_back(math::tangent_axis(v));

        // On a closed 2-manifold faces.size() (Σ face degrees) is exactly 2·E.
        size_t edge_count = data.mesh_state.faces.size() / 2;
        data.original_edges.bind(target, edge_count);
        Plot::Mesh::extract_edges(data.mesh_state, data.original_edges);
        HS_CHECK(data.original_edges.size() == edge_count,
                 "DreamBalls edge extraction over/under-filled the edge bind");

        data.four_regular = source_is_four_regular(data.mesh_state, b);
        const size_t automatic_edge_count =
            data.four_regular ? edge_count : 2 * edge_count;
        data.automatic_edges.bind(target, automatic_edge_count);
        if (data.four_regular) {
          ++four_regular_solids;
          HS_CHECK(four_regular_solids <= FOUR_REGULAR_SOLID_COUNT,
                   "DreamBalls registry holds more four-regular solids than "
                   "the persistent footprint budgets");
          Plot::Mesh::extract_four_regular_edges(data.mesh_state,
                                                 data.automatic_edges, b);
          data.medial_edges.bind(target, 2 * edge_count);
          Plot::Mesh::extract_medial_edges(data.mesh_state, data.original_edges,
                                           data.medial_edges);
          HS_CHECK(data.medial_edges.size() == 2 * edge_count,
                   "DreamBalls medial topology edge count mismatch");
        } else {
          Plot::Mesh::extract_medial_edges(data.mesh_state, data.original_edges,
                                           data.automatic_edges);
        }
        HS_CHECK(data.automatic_edges.size() == automatic_edge_count,
                 "DreamBalls automatic topology edge count mismatch");
      });
    }
  }

  /**
   * @brief Spawns one fading sprite for the current preset and schedules the
   *        next spawn one period later.
   * @details The preset's params were adopted when it was committed; the spawn
   *          rebakes the inactive palette slot for the fresh sprite.
   */
  HS_FLASH_MEMBER void spawn_sprite() {
    pose_history.reset();
    sprite_unseen = true;
    // Ping-pong so the rebake never lands on the previous sprite's slot.
    active_bake ^= 1;
    baked_palettes[active_bake].rebake(*live_palette);
    const int bake_slot = active_bake;
    param_slots[bake_slot] = params;

    auto draw_fn = [this, bake_slot](Canvas &canvas, float opacity) {
      HS_PROFILE(db_draw);
      if (!crossfade.visible(opacity))
        return;
      const Params &sprite_params = param_slots[bake_slot];
      if (sprite_params.alpha < MIN_VISIBLE_ALPHA) {
        if (bake_slot == active_bake)
          pose_history.reset();
        return;
      }
      const auto &solid =
          loaded_solids[static_cast<size_t>(sprite_params.base_mesh)];
      ScratchScope scratch_a_guard(scratch_arena_a);

      // Slot captured at spawn, not active_bake.
      this->draw_scene(canvas, sprite_params, crossfade.opacity(opacity), solid,
                       baked_palettes[bake_slot]);
    };

    plateau_hold.reset();
    const int period = crossfade.schedule(timeline, draw_fn, SPRITE_LIFE,
                                          FADE_WINDOW, plateau_hold.gate());

    HS_CHECK(period == SPRITE_PERIOD,
             "DreamBalls: sprite hand-off drifted off its expected cycle");

    plateau_hold.arm_plateau_end(timeline, SPRITE_LIFE - FADE_WINDOW);

    // A sprite paused mid fade-out hands off to a respawn of the same preset.
    timeline.add_pausable(period,
                          Animation::PeriodicTimer(
                              0,
                              [this](Canvas &) {
                                if (!anims_paused) {
                                  const bool advanced = this->advance_preset();
                                  HS_CHECK(advanced,
                                           "DreamBalls: automatic preset "
                                           "advance must succeed");
                                }
                                this->spawn_sprite();
                              }),
                          plateau_hold.gate());
  }

  /** @brief Orbit phase plus angular offsets in the caller's summation order. */
  HS_HOT_INLINE static float orbit_angle(float phase_turns, float first_offset,
                                         float second_offset) {
    return phase_turns * 2 * math::PI_F + first_offset + second_offset;
  }

  /**
   * @brief Unit orbit offset in the tangent plane at a vertex.
   * @param base Unit vertex direction whose tangent plane carries the orbit.
   * @param u First tangent-basis vector; cross(base, u) spans the second.
   * @param phase Orbit angle in radians.
   * @return The unit offset direction at that phase.
   */
  HS_HOT_INLINE static math::Vector
  tangent_orbit_offset(const math::Vector &base, const math::Vector &u,
                       float phase) {
    return u * math::fast_cosf(phase) +
           math::cross(base, u) * math::fast_sinf(phase);
  }

  /** @brief Projects a vertex with its tangent orbit offset to the sphere.
   * @param base Unit vertex direction.
   * @param offset Unit tangent offset at the orbit phase.
   * @param radius Orbit radius.
   * @return Displaced unit vertex. */
  HS_HOT_INLINE static math::Vector orbit_vertex(const math::Vector &base,
                                                 const math::Vector &offset,
                                                 float radius) {
    return math::normalized_or(base + offset * radius, base);
  }

  /**
   * @brief Orbits each vertex in a small circle within its own tangent plane,
   *        then re-projects onto the unit sphere.
   * @param base Source mesh whose vertices are orbited.
   * @param target Destination mesh receiving the displaced vertices.
   * @param tangent_u Per-vertex first tangent-basis vector; the second spanning
   *        vector is cross(vertex, u).
   * @param p Render params; p.offset_radius is the orbit radius.
   * @param angle_offset Per-copy phase offset in radians.
   * @details The per-vertex phase staggers orbits by vertex index, not by
   *          spatial proximity.
   */
  HS_FLASH_MEMBER void
  update_displaced_mesh(const MeshState &base, MeshState &target,
                        const ArenaVector<math::Vector> &tangent_u,
                        const Params &p, float angle_offset) {
    size_t count = base.vertices.size();
    float r = p.offset_radius;

    HS_CHECK(target.vertices.size() == base.vertices.size(),
             "DreamBalls: displaced-mesh target not pre-sized to base");

    for (size_t i = 0; i < count; ++i) {
      const math::Vector &v = base.vertices[i];

      const float angle =
          orbit_angle(orbit_phase, i * VERTEX_PHASE_STAGGER, angle_offset);

      target.vertices[i] =
          orbit_vertex(v, tangent_orbit_offset(v, tangent_u[i], angle), r);
    }
  }

  /** @brief Number of scene copies, with a minimum of one. */
  static int copy_count(const Params &params) {
    const int copies = static_cast<int>(params.num_copies);
    return copies < 1 ? 1 : copies;
  }

  /** @brief Applies the frame's global orientation in place. */
  HS_HOT_INLINE void orient_mesh(MeshState &mesh) {
    HS_PROFILE(db_orient);
    for (auto &vertex : mesh.vertices)
      vertex = global_orientation.orient(vertex);
  }

  /** @brief Computes scene fade and woven-gap edge opacity.
   * @param p Scene controls.
   * @param opacity Frame-end scene opacity.
   * @param progress Edge coordinate.
   * @param t Frame fraction.
   * @return Edge alpha multiplier. */
  HS_HOT_INLINE float edge_alpha(const Params &p, float opacity, float progress,
                                 float t) const {
    const float fade =
        t == 1.0f ? opacity : opacity_start + (opacity - opacity_start) * t;
    return p.alpha * fade * under_gap_alpha(progress, p.weave_gap);
  }

  /** @brief Orients and plots one scene mesh at its sweep times.
   * @tparam Edges Edge collection.
   * @tparam Shader Scene shader.
   * @tparam At Vertex path evaluator.
   * @param canvas Destination.
   * @param mesh Frame-end vertices.
   * @param edges Mesh edges.
   * @param shader Edge shader.
   * @param at Vertex position at a frame fraction. */
  template <typename Edges, typename Shader, typename At>
  HS_HOT_INLINE void plot_scene(Canvas &canvas, MeshState &mesh,
                                const Edges &edges, Shader &shader, At &at) {
    const bool timed = !Spacetime::flat_surface();
    if (!timed)
      orient_mesh(mesh);
    HS_PROFILE(db_mesh_plot);
    const Plot::GeometryCallback geometry{
        .evaluate = at, .path = orbit_path, .source_positions = false};
    if (timed)
      Plot::Mesh::draw_timed<W, H>(timed_filters, canvas, mesh, edges, shader,
                                   geometry, motion_bound);
    else
      Plot::Mesh::draw_timed<W, H>(filters, canvas, mesh, edges, shader,
                                   geometry, motion_bound);
  }

  HS_HOT_FLASH_MEMBER void draw_woven_scene(Canvas &canvas, const Params &p,
                                            const SolidData &solid, bool medial,
                                            float opacity,
                                            const BakedPalette &baked) {
    const auto &edges = woven_edges(solid, medial);
    const size_t vertex_count = woven_vertex_count(solid, medial);
    const size_t edge_count = edges.size();

    ArenaVector<math::Vector> base_vertices;
    ArenaVector<math::Vector> frame_u;
    ArenaVector<math::Vector> offsets;
    MeshState framed_mesh;
    ScratchScope scratch_b_guard(scratch_arena_b);
    ArenaVector<Plot::Mesh::Edge> framed_edges;
    prepare_woven_buffers(solid, medial, edges, base_vertices, frame_u, offsets,
                          framed_mesh, framed_edges);

    uint16_t *start_owners = scratch_arena_b.allocate_n<uint16_t>(vertex_count);
    assign_woven_start_owners(edges, start_owners, vertex_count);

    auto woven_shader = [&](const math::Vector &, Fragment &f,
                            float t) HS_HOT_INLINE {
      Color4 c = baked.get(f.v0);
      c.alpha *= edge_alpha(p, opacity, f.v0, t);
      if (f.v0 == 0.0f) {
        const size_t edge_index = static_cast<size_t>(f.v2);
        if (!owns_woven_start_sample(edges, start_owners, edge_index))
          c.alpha = 0.0f;
      }
      f.color = c;
    };

    const int num_copies = copy_count(p);
    for (int copy = 0; copy < num_copies; ++copy) {
      const float copy_offset =
          (static_cast<float>(copy) / num_copies) * 2 * math::PI_F;
      {
        HS_PROFILE(db_displace);
        for (size_t vertex = 0; vertex < vertex_count; ++vertex) {
          const math::Vector &base = base_vertices[vertex];
          const float phase =
              orbit_angle(orbit_phase, copy_offset,
                          static_cast<float>(vertex) * VERTEX_PHASE_STAGGER);
          offsets[vertex] = tangent_orbit_offset(base, frame_u[vertex], phase);
          framed_mesh.vertices[vertex] =
              orbit_vertex(base, offsets[vertex], p.offset_radius);
        }

        for (size_t edge_index = 0; edge_index < edge_count; ++edge_index) {
          const auto &edge = edges[edge_index];
          const math::Vector &from = base_vertices[edge.u];
          const math::Vector &to = base_vertices[edge.v];
          const math::Vector head_offset =
              math::parallel_transport(from, to, offsets[edge.u]);
          framed_mesh.vertices[vertex_count + edge_index] =
              orbit_vertex(to, head_offset, p.offset_radius);
        }
      }

      auto at = [&](size_t vertex, float t) HS_HOT_INLINE {
        if (t == 1.0f)
          return framed_mesh.vertices[vertex];
        const bool head = vertex >= vertex_count;
        const size_t source = head ? edges[vertex - vertex_count].u : vertex;
        const size_t target = head ? edges[vertex - vertex_count].v : vertex;
        const auto &from = base_vertices[source];
        const auto &to = base_vertices[target];
        const float phase = orbit_angle(
            phase_start + (orbit_phase - phase_start) * t, copy_offset,
            static_cast<float>(source) * VERTEX_PHASE_STAGGER);
        auto offset = tangent_orbit_offset(from, frame_u[source], phase);
        if (head)
          offset = math::parallel_transport(from, to, offset);
        return orbit_vertex(to, offset, p.offset_radius);
      };

      plot_scene(canvas, framed_mesh, framed_edges, woven_shader, at);
    }
  }

  /** @brief A source orbit's displacement and derivative bounds. */
  struct OrbitBounds {
    float motion = 0.0f;         ///< Angular displacement over the frame.
    Spacetime::PathBound path{}; ///< Normalized source derivative bounds.
  };

  /** @brief Bounds a normalized Bhaskara orbit over one frame.
   * @param orbit Orbit phase change in radians.
   * @param radius Tangent orbit radius, in [0, 1].
   * @return Displacement and second-derivative bounds; a moving orbit has
   *         unbounded third derivative at the trig folds.
   * @see docs/dreamballs_orbit_bound.md */
  HS_HOT_INLINE static OrbitBounds orbit_bounds(float orbit, float radius) {
    if (orbit == 0.0f || radius == 0.0f)
      return {};
    const float rho = radius / sqrtf(1.0f + radius * radius);
    return {
        1.025f * rho * fabsf(orbit),
        {1.06f * rho * orbit * orbit, std::numeric_limits<float>::infinity()}};
  }

  HS_HOT_FLASH_MEMBER void draw_original_scene(Canvas &canvas, const Params &p,
                                               const SolidData &solid,
                                               TimedShaderRef fragment_shader) {
    MeshState target;
    {
      HS_PROFILE(db_mesh_copy);
      MeshOps::transform(solid.mesh_state, target, scratch_arena_a);
    }

    const int num_copies = copy_count(p);
    for (int copy = 0; copy < num_copies; ++copy) {
      const float offset =
          (static_cast<float>(copy) / num_copies) * 2 * math::PI_F;
      {
        HS_PROFILE(db_displace);
        update_displaced_mesh(solid.mesh_state, target, solid.tangent_u, p,
                              offset);
      }

      auto at = [&](size_t vertex, float t) HS_HOT_INLINE {
        if (t == 1.0f)
          return target.vertices[vertex];
        const auto &base = solid.mesh_state.vertices[vertex];
        const float angle =
            orbit_angle(phase_start + (orbit_phase - phase_start) * t,
                        vertex * VERTEX_PHASE_STAGGER, offset);
        return orbit_vertex(
            base, tangent_orbit_offset(base, solid.tangent_u[vertex], angle),
            p.offset_radius);
      };

      plot_scene(canvas, target, solid.original_edges, fragment_shader, at);
    }
  }

  /**
   * @brief Draws p.num_copies orbiting wireframe shells of the preset's solid.
   * @param canvas Render target.
   * @param p Live render params (copy count, radius, alpha, etc.).
   * @param opacity This sprite's crossfade opacity scaling edge alpha.
   * @param solid Source geometry and precomputed weave topology.
   * @param baked Baked palette LUT supplying edge colors.
   * @details Automatic mode parallel-transports each crossing's outgoing frame
   *          to the hidden end of every incoming edge. Defect mode retains the
   *          source mesh's shared vertex framing.
   */
  HS_HOT_FLASH_MEMBER void draw_scene(Canvas &canvas, const Params &p,
                                      float opacity, const SolidData &solid,
                                      const BakedPalette &baked) {
    HS_PROFILE(db_draw_scene);
    const bool continuous = pose_history.initialized && p == drawn_params;
    drawn_orientation.set(continuous
                              ? pose_history.start(global_orientation.get())
                              : global_orientation.get());
    drawn_orientation.push(global_orientation.get());
    phase_start =
        continuous
            ? orbit_phase - std::remainder(orbit_phase - drawn_phase, 1.0f)
            : orbit_phase;
    opacity_start = continuous ? drawn_opacity : sprite_unseen ? 0.0f : opacity;
    const float orbit = fabsf(orbit_phase - phase_start) * 2.0f * math::PI_F;
    const auto bounds = orbit_bounds(orbit, p.offset_radius);
    motion_bound = bounds.motion;
    orbit_path = bounds.path;

    if (p.weave_topology == WeaveTopology::ORIGINAL_WITH_DEFECTS) {
      auto fragment_shader = [&](const math::Vector &, Fragment &f, float t)
                                 HS_HOT_INLINE {
                                   Color4 c = baked.get(f.v0);
                                   c.alpha *= edge_alpha(p, opacity, f.v0, t);
                                   f.color = c;
                                 };
      draw_original_scene(canvas, p, solid, fragment_shader);
    } else {
      const bool medial =
          p.weave_topology == WeaveTopology::MEDIAL || !solid.four_regular;
      draw_woven_scene(canvas, p, solid, medial, opacity, baked);
    }
    pose_history.capture(global_orientation.get());
    drawn_phase = orbit_phase;
    drawn_opacity = opacity;
    drawn_params = p;
    sprite_unseen = false;
  }

  /**
   * @brief Kicks off a full-turn rotation of the global orientation about a
   *        fresh random axis.
   */
  void spin_slices() {
    math::Vector axis = math::random_vector();
    timeline.add(0, Animation::Rotation<W>(global_orientation, axis,
                                           2 * math::PI_F, SPIN_FRAMES,
                                           math::ease_in_out_sin));
  }

public:
  /** @brief Explicit choreography customization bindings.
   * @return Type-only hook list. */
  static consteval auto choreography_hooks() {
    return Control::HookSet<
        DreamBalls,
        Control::HookBinding<Control::ChoreographyHook::PARAMETER_FIELDS,
                             &DreamBalls::parameter_fields>>{};
  }
};
