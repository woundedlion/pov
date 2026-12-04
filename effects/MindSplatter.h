/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * LICENSE: ALL RIGHTS RESERVED. No redistribution or use without explicit
 * permission.
 */
#pragma once

/**
 * @file MindSplatter.h
 * @brief Particles sprayed from Platonic-solid emitters toward dual-solid
 *        attractors through a Mobius warp.
 */

#include "core/math/scalar_kernels.h"
#include "core/platform/effect_identity.h"
#include "core/animation/orientation.h"
#include "core/math/mobius.h"
#include "core/control/choreography.h"
#include "core/engine/engine.h"
#include "effects/generated/mind_splatter_palette_bank.h"

namespace hs_test {
namespace effects_tests {
struct MindSplatterWhiteBox;
} // namespace effects_tests
} // namespace hs_test

/**
 * @brief Animated MindSplatter parameters snapshot.
 * @details active_count is engine-written (read-only); the remaining fields
 *          are driven by the preset Lerp or by user input when paused.
 */
struct MindSplatterParams {
  /** Emitter solid; attractors sit on its dual. */
  Solids::BaseMesh base_mesh = Solids::BaseMesh::CUBE;
  float friction = 0.85f;       /**< Velocity retention per step. */
  float well_strength = 0.85f;  /**< Attractor pull strength. */
  float initial_speed = 0.025f; /**< Spawn speed in units per step. */
  float angular_speed = 0.2f;   /**< Emission phase rate (rad/emit). */
  float warp_scale = 0.6f;      /**< Mobius warp magnitude. */
  float active_count = 0.0f;    /**< Live particle count (engine-written). */
};

static_assert(sizeof(MindSplatterParams) == 7 * sizeof(float));

/**
 * @brief Particle effect spraying from Platonic-solid emitters toward
 *        dual-solid attractors through a Mobius warp.
 * @tparam W Canvas width in pixels.
 * @tparam H Canvas height in pixels.
 * @details Presets cyclically lerp friction/well-strength/speed/warp params
 *          and switch the base mesh; the field is randomly re-warped on a timer.
 */
template <int W, int H>
class MindSplatter
    : public ChoreographedEffect<MindSplatter<W, H>, MindSplatterParams> {
  using Choreography =
      ChoreographedEffect<MindSplatter<W, H>, MindSplatterParams>;
  friend Choreography;

public:
  /// Machine/display identity and compatibility keys.
  static constexpr hs::EffectIdentity EFFECT_IDENTITY =
      hs::effect_identities::MindSplatter::VALUE;
  /// Canonical machine ID.
  static constexpr std::string_view EFFECT_ID = EFFECT_IDENTITY.machine_id;

  using BaseMesh = Solids::BaseMesh; ///< Selectable solid enum.
  using Params = MindSplatterParams; ///< Live parameter struct.

  /** Crossfades the live parameters; pause freezes an in-flight crossfade. */
  static constexpr Segue::Preset::Lerp DEPARTURE{48, math::ease_linear};
  /// Params layout version; snapshots tagged with another are rejected.
  static constexpr uint32_t PARAMETER_SCHEMA_VERSION = 1;
  /** Frames each preset holds before its departure blend. */
  static constexpr uint16_t PRESET_DWELL_FRAMES = 112;
  /** Frames the initial preset holds before its departure blend. */
  static constexpr uint16_t INITIAL_DWELL_FRAMES =
      PRESET_DWELL_FRAMES + DEPARTURE.frames;

  /** @brief Show budget including the extended initial dwell.
   * @return Conservative frames through the final preset dwell. */
  static consteval size_t cycle_frames() {
    return Choreography::cycle_frames() + INITIAL_DWELL_FRAMES -
           PRESET_DWELL_FRAMES;
  }

  /**
   * @brief Constructs the effect with its strobe pipeline configuration.
   */
  HS_FLASH_MEMBER MindSplatter()
      : Choreography(W, H,
                     pipeline_config<decltype(filters)>(
                         {.strobe = true, .can_skip_frames = true})),
        particle_system() {}

  /**
   * @brief Registers params, builds the particle system, and starts the warp scheduler.
   */
  HS_FLASH_MEMBER void init() override {
    ArenaSplit{SCRATCH_BYTES, COLUMN_SCRATCH_B_BYTES}.configure();
    begin_choreography();
    timed_filters.init_storage(persistent_arena);

    // GLOBAL_ARENA_SIZE is inflated on host; check the device arena.
    static constexpr size_t DEVICE_ARENA_BYTES = DEVICE_GLOBAL_ARENA_SIZE;
    static constexpr size_t POOL_BYTES =
        sizeof(Animation::Particle<TRAIL_LEN>) * NUM_PARTICLES;
    static constexpr size_t AUX_RESERVE_BYTES = 6 * 1024;
    static_assert(
        POOL_BYTES + AUX_RESERVE_BYTES +
                Filter::World::Orient::storage_bytes(W) <=
            DEVICE_ARENA_BYTES - SCRATCH_BYTES - COLUMN_SCRATCH_B_BYTES,
        "MindSplatter particle pool + attractor/emitter storage overflow the device "
        "persistent arena");

    // One trail at a time stages its fragments, the pre-shader positions the
    // deferred hole shader reads, and the gate arrays in scratch_a, all live
    // across rasterize. A live tip is appended past the stored history.
    static_assert(TRAIL_POINTS * (sizeof(Fragment) + sizeof(math::Vector)) +
                          Plot::rasterize_scratch_a_bytes<W>(0, TRAIL_POINTS) <=
                      SCRATCH_BYTES,
                  "MindSplatter trail staging exceeds its scratch_a split; "
                  "retune TRAIL_LEN or enlarge the split");

    this->register_described_params();

    timeline.add(0, Animation::RandomWalk<W>(orientation, math::Y_AXIS, noise));

    // First dwell spans a full cadence period (dwell + blend).
    hold_initial_preset(INITIAL_DWELL_FRAMES);

    build_particle_system();
    schedule_warp();
  }

  /**
   * @brief Steps the timeline, pushes live params into the particle system,
   *        advances it, then renders the particles.
   */
  void draw_frame() override {
    Canvas canvas(*this);
#if defined(HS_PROFILE_ENABLE) && defined(HS_PROFILE_MSP_WARMUP)
    if (profile_warmup != 0) {
      advance_undrawn_frames(canvas, profile_warmup);
      profile_warmup = 0;
    }
#endif
    if (const uint32_t due = canvas.scheduled_frame();
        due > next_display_frame) {
      HS_PROFILE(msp_catch_up);
      advance_undrawn_frames(canvas, due - next_display_frame);
      next_display_frame = due;
    }
    ++next_display_frame;
    step_state(canvas);
    draw_particles(canvas);
    warp_history.capture(mobius.b);
  }

  /** @brief Shared registration, validation and interpolation descriptions.
   *  @return Tuple of `Control::Field` descriptors, one per parameter. */
  static constexpr auto parameter_fields() {
    return std::tuple{
        Control::Field<Params, BaseMesh>{
            .id = "base_mesh",
            .member = &Params::base_mesh,
            .name = "Base Mesh",
            .spec = {.min = 0,
                     .max = static_cast<int64_t>(
                                Solids::PLATONIC_BASE_MESH_COUNT) -
                            1,
                     .animated = true,
                     .options = Solids::BASE_MESH_OPTIONS,
                     .export_options = Solids::BASE_MESH_EXPORT_OPTIONS,
                     .option_count = Solids::PLATONIC_BASE_MESH_COUNT}},
        Control::Field<Params, float>{.id = "friction",
                                      .member = &Params::friction,
                                      .name = "Friction",
                                      .spec = {.min = FRICTION_MIN,
                                               .max = FRICTION_MAX,
                                               .animated = true}},
        Control::Field<Params, float>{.id = "well_strength",
                                      .member = &Params::well_strength,
                                      .name = "Well Str",
                                      .spec = {.min = WELL_STRENGTH_MIN,
                                               .max = WELL_STRENGTH_MAX,
                                               .animated = true}},
        Control::Field<Params, float>{.id = "initial_speed",
                                      .member = &Params::initial_speed,
                                      .name = "Init Spd",
                                      .spec = {.min = INITIAL_SPEED_MIN,
                                               .max = INITIAL_SPEED_MAX,
                                               .animated = true}},
        Control::Field<Params, float>{.id = "angular_speed",
                                      .member = &Params::angular_speed,
                                      .name = "Ang Spd",
                                      .spec = {.min = ANGULAR_SPEED_MIN,
                                               .max = ANGULAR_SPEED_MAX,
                                               .animated = true}},
        Control::Field<Params, float>{.id = "warp_scale",
                                      .member = &Params::warp_scale,
                                      .name = "Warp",
                                      .spec = {.min = WARP_SCALE_MIN,
                                               .max = WARP_SCALE_MAX,
                                               .animated = true}},
        Control::Field<Params, float>{.id = "active_count",
                                      .member = &Params::active_count,
                                      .name = "Particles",
                                      .spec = {.min = 0.0f,
                                               .max = (float)NUM_PARTICLES,
                                               .readonly = true},
                                      .interpolated = false,
                                      .validated = false}};
  }

private:
  uint32_t next_display_frame = 1; /**< One-based index of the next step. */

#if defined(HS_PROFILE_ENABLE) && defined(HS_PROFILE_MSP_WARMUP)
  /** @brief State-only steps remaining before the first profile render. */
  unsigned profile_warmup = HS_PROFILE_MSP_WARMUP;
#endif
  /** @brief Advances simulation and warp history without drawing.
   * @param canvas Current frame context.
   * @param frames Number of simulation steps to advance. */
  HS_FLASH_MEMBER void advance_undrawn_frames(Canvas &canvas, uint32_t frames) {
    for (uint32_t frame = 0; frame < frames; ++frame) {
      step_state(canvas);
      warp_history.capture(mobius.b);
    }
  }

  HS_HOT_INLINE void step_state(Canvas &canvas) {
    {
      HS_PROFILE(msp_timeline_step);
      timeline.step(canvas);
    }
    step_choreography();

    if (params.base_mesh != active_base_mesh)
      configure_particle_geometry(params.base_mesh);

    particle_system.friction = params.friction;
    for (size_t i = 0; i < particle_system.attractors.size(); ++i)
      particle_system.attractors[i].strength = params.well_strength;
    {
      HS_PROFILE(msp_particle_step);
      particle_system.step(canvas);
    }
    params.active_count = (float)particle_system.active();
  }

  using Choreography::begin_choreography;
  using Choreography::hold_initial_preset;
  using Choreography::step_choreography;
  using Choreography::params;
  using Choreography::timeline;

  friend struct ::hs_test::effects_tests::MindSplatterWhiteBox;

  /** @brief Per-particle trail length. */
  static constexpr int TRAIL_LEN = 8;
  /** Trail capacity including the live tip. */
  static constexpr int TRAIL_POINTS = TRAIL_LEN + 1;
  static_assert(TRAIL_POINTS < 32,
                "the uint32_t trail visibility mask needs one bit per edge");

  /** @brief Frames between stored trail anchors. */
  static constexpr int TRAIL_SAMPLE_STRIDE = 3;

  /** @brief Trail vertices one column walk draws. */
  static constexpr size_t COLUMN_CHUNK_VERTICES = 224;

  /** @brief Most lattice points of a steady trail edge the point route
   *         plots in place of the column walk. */
  static constexpr int STEADY_POINTS = 8;

  /** @brief A timed trail vertex's source motion and shading inputs. */
  struct TrailVertex {
    math::Vector origin; /**< Pre-warp position at the frame end. */
    math::Vector back;   /**< Unit direction the head turned back along. */
    float turn;          /**< Head turn over the frame, radians; 0 at rest. */
    float progress; /**< Trail progress, 0 at the tail and 1 at the head. */
    float fade;     /**< Life times the event-horizon falloff. */
    const Pixel *palette; /**< The particle's palette. */
  };

  /** @brief scratch_a split: one still trail's staging, or a column chunk. */
  static constexpr size_t SCRATCH_BYTES = 16 * 1024;
  static_assert(
      COLUMN_CHUNK_VERTICES * (sizeof(math::Vector) + sizeof(TrailVertex) +
                               sizeof(Plot::Mesh::Edge)) +
              TRAIL_POINTS * (sizeof(TrailVertex) + 3 * sizeof(math::Vector)) +
              8 * alignof(TrailVertex) + Plot::Mesh::column_scratch_a_bytes() <=
          SCRATCH_BYTES,
      "MindSplatter column chunk exceeds its scratch_a split");

  /** @brief scratch_b split: the column chunk's vertex paths. */
  static constexpr size_t COLUMN_SCRATCH_B_BYTES =
      (Plot::Mesh::column_scratch_b_bytes(COLUMN_CHUNK_VERTICES) + 15) / 16 *
      16;

  /**
   * @brief Fixed particle pool capacity.
   * @details Footprint is host/device-identical (snorm16 trail entries,
   *          uint32_t ring indices).
   */
  static constexpr int NUM_PARTICLES = 1672;

  static constexpr int MAX_EMITTERS = Solids::Dodecahedron::NUM_VERTS;
  static constexpr int MAX_ATTRACTORS = Solids::Dodecahedron::NUM_VERTS;

  typedef Animation::ParticleSystem<W, NUM_PARTICLES, TRAIL_LEN, MAX_EMITTERS,
                                    MAX_ATTRACTORS, true, TRAIL_SAMPLE_STRIDE>
      ParticleSystem;

  static constexpr float FRICTION_MIN = 0.5f, FRICTION_MAX = 1.0f;
  static constexpr float WELL_STRENGTH_MIN = 0.0f, WELL_STRENGTH_MAX = 20.0f;
  static constexpr float INITIAL_SPEED_MIN = 0.0f, INITIAL_SPEED_MAX = 0.5f;
  static constexpr float ANGULAR_SPEED_MIN = 0.0f, ANGULAR_SPEED_MAX = 1.0f;
  static constexpr float WARP_SCALE_MIN = 0.0f, WARP_SCALE_MAX = 5.0f;
  static constexpr float EVENT_HORIZON = 0.2f;
  static constexpr float GRAVITY = 0.001f;
  static constexpr float PARTICLE_LIFETIME_FRAMES = 160.0f;
  static constexpr float ATTRACTOR_KILL_RADIUS = 0.003f;

  template <size_t N>
  static consteval bool
  event_horizons_do_not_overlap(const std::array<math::Vector, N> &vertices) {
    constexpr float MIN_CHORD_SQUARED = 4.0f * EVENT_HORIZON * EVENT_HORIZON;
    for (size_t i = 0; i < N; ++i) {
      for (size_t j = i + 1; j < N; ++j) {
        const float dx = vertices[i].x - vertices[j].x;
        const float dy = vertices[i].y - vertices[j].y;
        const float dz = vertices[i].z - vertices[j].z;
        if (dx * dx + dy * dy + dz * dz <= MIN_CHORD_SQUARED)
          return false;
      }
    }
    return true;
  }
  static_assert(
      event_horizons_do_not_overlap(Solids::Tetrahedron::vertices) &&
          event_horizons_do_not_overlap(Solids::Cube::vertices) &&
          event_horizons_do_not_overlap(Solids::Octahedron::vertices) &&
          event_horizons_do_not_overlap(Solids::Dodecahedron::vertices) &&
          event_horizons_do_not_overlap(Solids::Icosahedron::vertices),
      "MindSplatter event-horizon caps must not overlap");

  static consteval bool attractors_are_signed_axes() {
    constexpr std::array<math::Vector, 6> AXES = {math::X_AXIS, -math::X_AXIS,
                                                  math::Y_AXIS, -math::Y_AXIS,
                                                  math::Z_AXIS, -math::Z_AXIS};
    if (Solids::Octahedron::vertices.size() != AXES.size())
      return false;
    for (size_t i = 0; i < AXES.size(); ++i) {
      const math::Vector &v = Solids::Octahedron::vertices[i];
      if (v.x != AXES[i].x || v.y != AXES[i].y || v.z != AXES[i].z)
        return false;
    }
    return true;
  }
  // ParticleSystem's signed-axis physics pairs attractors[2p]/[2p+1] as the
  // plus/minus poles of axis p, so the emission order is part of the contract.
  static_assert(attractors_are_signed_axes(),
                "MindSplatter attractors must be the six signed axes in "
                "+X,-X,+Y,-Y,+Z,-Z order");

  static inline float octahedral_hole_alpha(const math::Vector &p,
                                            float cos_event_horizon) {
    const float m = fmaxf(fabsf(p.x), fmaxf(fabsf(p.y), fabsf(p.z)));
    if (m < cos_event_horizon) {
      HS_PLOT_RENDER_COUNT(hole_early_outs);
      return 1.0f;
    }
    const float d = math::fast_acos(hs::clamp(m, -1.0f, 1.0f));
    return math::quintic_kernel(d / EVENT_HORIZON);
  }

  float attractor_hole_alpha(const math::Vector &p,
                             float cos_event_horizon) const {
    float alpha = 1.0f;
    for (const auto &attractor : particle_system.attractors) {
      const float cos_distance = math::dot(p, attractor.position);
      if (cos_distance < cos_event_horizon)
        continue;
      const float distance =
          math::fast_acos(hs::clamp(cos_distance, -1.0f, 1.0f));
      alpha *= math::quintic_kernel(distance / EVENT_HORIZON);
      if (alpha != 1.0f)
        return alpha;
    }
    return alpha;
  }

  HS_HOT_INLINE float hole_alpha(const math::Vector &position,
                                 float cos_event_horizon) const {
    return active_base_mesh == BaseMesh::CUBE
               ? octahedral_hole_alpha(position, cos_event_horizon)
               : attractor_hole_alpha(position, cos_event_horizon);
  }

#if HS_ENABLE_TEST_ORACLES
  float reference_attractor_hole_alpha(const math::Vector &p,
                                       float cos_event_horizon) const {
    float alpha = 1.0f;
    for (const auto &attractor : particle_system.attractors) {
      const float cos_distance = math::dot(p, attractor.position);
      if (cos_distance < cos_event_horizon)
        continue;
      const float distance =
          math::fast_acos(hs::clamp(cos_distance, -1.0f, 1.0f));
      alpha *= math::quintic_kernel(distance / EVENT_HORIZON);
    }
    return alpha;
  }
#endif

  // well_strength is pre-scaled by the preset's own friction because the
  // integrator applies v <- friction*v + impulse, dragging velocity before the
  // attractor impulse.
  static constexpr size_t PRESET_COUNT = 8;
  static constexpr std::array<PresetEntry<Params>, PRESET_COUNT> PRESETS{{
      {{.base_mesh = BaseMesh::CUBE,
        .friction = 0.85f,
        .well_strength = 0.85f,
        .initial_speed = 0.025f,
        .angular_speed = 0.2f},
       DEPARTURE},
      {{.base_mesh = BaseMesh::CUBE,
        .friction = 1.0f,
        .well_strength = 9.06f,
        .initial_speed = 0.5f,
        .angular_speed = 0.069f},
       DEPARTURE},
      {{.base_mesh = BaseMesh::CUBE,
        .friction = 0.9645f,
        .well_strength = 16.280001f,
        .initial_speed = 0.1f,
        .angular_speed = 1.0f},
       DEPARTURE},
      {{.base_mesh = BaseMesh::OCTAHEDRON,
        .friction = 0.93f,
        .well_strength = 1.74f,
        .initial_speed = 0.1f,
        .angular_speed = 1.0f},
       DEPARTURE},
      {{.base_mesh = BaseMesh::TETRAHEDRON,
        .friction = 1.0f,
        .well_strength = 4.6f,
        .initial_speed = 0.5f,
        .angular_speed = 0.055f,
        .warp_scale = 0.0f},
       DEPARTURE},
      {{.base_mesh = BaseMesh::DODECAHEDRON,
        .friction = 1.0f,
        .well_strength = 15.32f,
        .initial_speed = 0.5f,
        .angular_speed = 0.361f},
       DEPARTURE},
      {{.base_mesh = BaseMesh::CUBE,
        .friction = 0.7465f,
        .well_strength = 1.54f,
        .initial_speed = 0.5f,
        .angular_speed = 0.164f},
       DEPARTURE},
      {{.base_mesh = BaseMesh::CUBE,
        .friction = 1.0f,
        .well_strength = 4.6f,
        .initial_speed = 0.5f,
        .angular_speed = 0.164f,
        .warp_scale = 0.0f},
       DEPARTURE},
  }};

  // orientation/noise/mobius are borrowed by timeline-resident animations.
  math::Orientation<> orientation;
  FastNoiseLite noise;
  math::MobiusParams mobius; /**< Current Mobius warp parameters. */
  Filter::Screen::DirectAntiAliasSink<W, H> filters;
  /** @brief Timed trails: orientation at column times, then anti-aliasing. */
  Pipeline<W, H, Filter::World::Orient, Filter::Screen::AntiAlias<W, H>>
      timed_filters{Filter::World::Orient(orientation),
                    Filter::Screen::AntiAlias<W, H>()};
  Spacetime::Retained<math::Complex>
      warp_history; ///< Previous simulation frame's warp endpoint.
  ParticleSystem particle_system;
  /**
   * @brief Per-emitter accumulated emission angle (radians, wrapped to
   *        [0, 2pi)).
   * @details Integrates Ang Spd on every emitter tick, including ticks whose
   *          spawn is dropped at pool capacity.
   */
  std::array<float, MAX_EMITTERS> emit_phases;
  static_assert(MINDSPLATTER_PALETTE_COUNT == UINT8_MAX + 1,
                "palette_sequence wraps over the whole palette bank");
  uint8_t palette_sequence = 0;
  /**
   * @brief Per-emitter tangent-plane basis, rebuilt by
   *        configure_particle_geometry() on each base-mesh change.
   * @details EmitterFn's inline capture is too small for a Basis, so the
   *          emitter callback indexes this array by the captured i.
   */
  std::array<math::Basis, MAX_EMITTERS> emitter_basis;
  std::array<math::Vector, MAX_EMITTERS> emitter_positions;
  BaseMesh active_base_mesh = BaseMesh::CUBE;

#if HS_ENABLE_TEST_ORACLES
  bool reference_orientation = false;
  bool reference_vertex_pass = false;
  bool reference_hole_kernel = false;
#endif

  HS_HOT_INLINE static Pixel sample_trail_palette(const Pixel *colors,
                                                  float t) {
    const float index =
        t * static_cast<float>(MINDSPLATTER_PALETTE_LUT_SIZE - 1);
    if (index <= 0.0f)
      return colors[0];
    return lut_sample_pixel(colors, MINDSPLATTER_PALETTE_LUT_SIZE, index);
  }

  static HS_HOT_INLINE Color4 trail_color(const Pixel *palette, float progress,
                                          float fade) {
    const float alpha = fmaxf(0.0f, fminf(fmaxf(0.0f, progress), fade));
    return Color4(sample_trail_palette(palette, 1.0f - progress), alpha);
  }

  HS_FLASH_MEMBER static std::span<const math::Vector>
  emitter_vertices(BaseMesh base_mesh) {
    switch (base_mesh) {
    case BaseMesh::TETRAHEDRON:
      return Solids::Tetrahedron::vertices;
    case BaseMesh::CUBE:
      return Solids::Cube::vertices;
    case BaseMesh::OCTAHEDRON:
      return Solids::Octahedron::vertices;
    case BaseMesh::DODECAHEDRON:
      return Solids::Dodecahedron::vertices;
    case BaseMesh::ICOSAHEDRON:
      return Solids::Icosahedron::vertices;
    default:
      HS_CHECK(false, "MindSplatter base mesh must be Platonic");
      return {};
    }
  }

  HS_FLASH_MEMBER static std::span<const math::Vector>
  attractor_vertices(BaseMesh base_mesh) {
    switch (base_mesh) {
    case BaseMesh::TETRAHEDRON:
      return Solids::Tetrahedron::vertices;
    case BaseMesh::CUBE:
      return Solids::Octahedron::vertices;
    case BaseMesh::OCTAHEDRON:
      return Solids::Cube::vertices;
    case BaseMesh::DODECAHEDRON:
      return Solids::Icosahedron::vertices;
    case BaseMesh::ICOSAHEDRON:
      return Solids::Dodecahedron::vertices;
    default:
      HS_CHECK(false, "MindSplatter base mesh must be Platonic");
      return {};
    }
  }

  HS_FLASH_MEMBER void configure_particle_geometry(BaseMesh base_mesh) {
    const std::span<const math::Vector> emitters = emitter_vertices(base_mesh);
    const std::span<const math::Vector> attractors =
        attractor_vertices(base_mesh);

    particle_system.emitters.clear();
    particle_system.attractors.clear();
    particle_system.set_signed_axis_attractors(base_mesh == BaseMesh::CUBE);
    emit_phases.fill(0.0f);

    for (const math::Vector &v : attractors) {
      const math::Vector position = base_mesh == BaseMesh::TETRAHEDRON ? -v : v;
      particle_system.add_attractor(position, params.well_strength,
                                    ATTRACTOR_KILL_RADIUS, EVENT_HORIZON);
    }

    HS_CHECK(emitters.size() <= emitter_positions.size() &&
                 emitters.size() <= emitter_basis.size(),
             "MindSplatter: emitter count exceeds fixed storage");
    for (size_t i = 0; i < emitters.size(); ++i) {
      emitter_positions[i] = emitters[i];
      emitter_basis[i] =
          math::make_basis(math::Quaternion(), emitter_positions[i]);
      particle_system.add_emitter([this, i](ParticleSystem &) {
        float angle = emit_phases[i];
        emit_phases[i] =
            fmodf(emit_phases[i] + params.angular_speed, 2.0f * math::PI_F);

        const math::Basis &basis = emitter_basis[i];
        math::Vector vel = (basis.u * math::fast_cosf(angle) +
                            basis.w * math::fast_sinf(angle)) *
                           params.initial_speed;

        const uint16_t color_seed = static_cast<uint16_t>(palette_sequence++)
                                    << 8;
        if (particle_system.active() < particle_system.pool.capacity()) {
          particle_system.spawn(emitter_positions[i], vel, color_seed);
        }
      });
    }

    active_base_mesh = base_mesh;
  }

  /**
   * @brief Builds the particle system.
   * @details Installs the selected Platonic emitter solid with its dual as
   *          the attractor solid. Single-shot: ParticleSystem::init traps on a
   *          second call.
   */
  HS_FLASH_MEMBER void build_particle_system() {
    particle_system.init(persistent_arena, params.friction, GRAVITY,
                         PARTICLE_LIFETIME_FRAMES);
    palette_sequence = 0;
    configure_particle_geometry(params.base_mesh);
  }

  /**
   * @brief Renders all particles through the Mobius warp, dimming each fragment
   *        by the attractor event-horizon kernels and coloring from its
   *        per-particle flash palette.
   * @param canvas Target canvas to draw the particle system into.
   */
  void draw_particles(Canvas &canvas) {
    HS_PROFILE(msp_draw_particles);
    if (warp_history.initialized && !Spacetime::flat_surface())
      draw_column_trails(canvas);
    else
      draw_particles_with(filters, canvas);
  }

  /** @brief The warp over one frame: its translation b moves, its other
   *         coefficients stay the identity's. */
  struct FrameWarp {
    math::Complex start; /**< Translation at the frame's start. */
    math::Complex step;  /**< Translation change over the frame. */
    bool active;         /**< Whether b is nonzero at either end. */

    /** @brief Turns the head back by the remaining fraction of its step.
     * @param vertex The source vertex.
     * @param remaining Fraction of the step still ahead.
     * @return The vertex's unwarped position. */
    HS_HOT_INLINE static math::Vector source_at(const TrailVertex &vertex,
                                                float remaining) {
      if (vertex.turn == 0.0f)
        return vertex.origin;
      float sine, cosine;
      math::poly_sincosf_0_pi(vertex.turn * remaining, sine, cosine);
      return vertex.origin * cosine - vertex.back * sine;
    }

    /** @brief A trail vertex's warped source position at a frame fraction.
     * @param vertex The vertex.
     * @param t Frame fraction.
     * @return Its position turned back by the rest of its step, under the
     *         translation at @p t. */
    HS_HOT_FLASH_MEMBER math::Vector at(const TrailVertex &vertex,
                                        float t) const {
      const math::Vector source = source_at(vertex, 1.0f - t);
      if (!active)
        return source;
      math::MobiusParams warp;
      warp.b = math::Complex(start.re + step.re * t, start.im + step.im * t);
      return math::mobius_transform(source, warp);
    }
  };

  /** @brief Places a trail's source and warped endpoint samples.
   * @tparam Particle Particle carrying the trail history.
   * @param p Trail particle.
   * @param trail_len Recorded history length.
   * @param points History plus live-tip sample count.
   * @param warp Retained warp endpoints.
   * @param translation Frame-end warp.
   * @param end_pose Frame-end orientation.
   * @param trail Receives source positions.
   * @param warped Receives warped positions.
   * @param world Receives normalized world positions.
   */
  template <typename Particle>
  HS_O3_FN HS_HOT_INLINE void prepare_trail_sources(
      const Particle &p, int trail_len, int points, const FrameWarp &warp,
      const math::MobiusParams &translation,
      const math::RotationMatrix &end_pose, TrailVertex *trail,
      math::Vector *warped, math::Vector *world) {
    for (int j = 0; j < points; ++j) {
      trail[j].origin =
          j < trail_len ? p.history.get(static_cast<size_t>(j)) : p.position;
      warped[j] = warp.active
                      ? math::mobius_transform(trail[j].origin, translation)
                      : trail[j].origin;
      world[j] = Plot::EdgeWorldsheet::normalize(end_pose.apply(warped[j]));
    }
  }

  /** @brief Finds the trail edges whose swept bounds reach the canvas.
   * @tparam Cull Swept-edge culler.
   * @param cull Canvas culler.
   * @param world World endpoint positions.
   * @param points Sample count.
   * @param pad Angular motion bound, radians.
   * @return Bit j marks the edge from j to j-1.
   */
  template <typename Cull>
  HS_O3_FN HS_HOT_INLINE uint32_t visible_trail_edges(const Cull &cull,
                                                      const math::Vector *world,
                                                      int points, float pad) {
    uint32_t visible = 0;
    for (int j = points - 1; j > 0; --j) {
      const math::Vector pair[2] = {world[j], world[j - 1]};
      if (!cull.rejects(pair, 2, pad))
        visible |= 1u << j;
    }
    return visible;
  }

  /** @brief Prepares the visible trail's fade, motion and start samples.
   * @tparam Particle Particle carrying trail motion.
   * @param p Trail particle.
   * @param points Sample count.
   * @param visible Visible-edge bit mask.
   * @param life Normalized particle life.
   * @param cos_event_horizon Hole angular cutoff cosine.
   * @param turn Head turn over the frame, radians.
   * @param speed Particle angular speed.
   * @param palette Trail palette samples.
   * @param warp Retained warp endpoints.
   * @param start_warp Fixed frame-start warp.
   * @param start_pose Frame-start orientation.
   * @param warped Frame-end warped positions.
   * @param trail Receives shading and motion attributes.
   * @param starts Receives frame-start world positions.
   */
  template <typename Particle>
  HS_O3_FN HS_HOT_INLINE void prepare_trail_attributes(
      const Particle &p, int points, uint32_t visible, float life,
      float cos_event_horizon, float turn, float speed, const Pixel *palette,
      const FrameWarp &warp, const math::MobiusParams &start_warp,
      const math::RotationMatrix &start_pose, const math::Vector *warped,
      TrailVertex *trail, math::Vector *starts) {
    const float denominator = static_cast<float>(points - 1);
    const bool moving_warp = warp.step.re != 0.0f || warp.step.im != 0.0f;
    for (int j = 0; j < points; ++j) {
      if (!(visible & ((1u << j) | (2u << j))))
        continue;
      const float hole = hole_alpha(trail[j].origin, cos_event_horizon);
      trail[j].back = {};
      trail[j].turn = 0.0f;
      if (j == points - 1 && turn != 0.0f) {
        trail[j].turn = turn;
        trail[j].back = p.velocity * (1.0f / speed);
      }
      trail[j].progress = static_cast<float>(j) / denominator;
      trail[j].fade = life * hole;
      trail[j].palette = palette;
      math::Vector position = warped[j];
      if (moving_warp || trail[j].turn != 0.0f) {
        const auto source = FrameWarp::source_at(trail[j], 1.0f);
        position =
            warp.active ? math::mobius_transform(source, start_warp) : source;
      }
      starts[j] = Plot::EdgeWorldsheet::normalize(start_pose.apply(position));
    }
  }

  /**
   * @brief Draws every trail at its columns' times.
   * @param canvas Target canvas.
   * @details Anchors hold still in the source and move only with the warp,
   * whose translation moves linearly over the frame; a head also turns back
   * along its great circle by its last step, except in its first frame. Each
   * trail is a chain from its head to its tail, whose fully faded tail vertex
   * is not plotted. The walk's swept bounds cull each trail whole, then edge
   * by edge. An edge whose lattice keeps the same few intervals over the
   * whole frame is its lattice points, each a single sample on the path
   * between its frame-end positions, which the point route plots; the column
   * walk draws the rest in chunks. Either shades a sample with its edge
   * ends' interpolated progress and fade.
   */
  HS_HOT_FLASH_MEMBER void draw_column_trails(Canvas &canvas) {
    const float cos_event_horizon = math::fast_cosf(EVENT_HORIZON);
    const math::Complex previous_warp = warp_history.start(mobius.b);
    const FrameWarp warp{previous_warp,
                         math::Complex(mobius.b.re - previous_warp.re,
                                       mobius.b.im - previous_warp.im),
                         previous_warp.re != 0.0f || previous_warp.im != 0.0f ||
                             mobius.b.re != 0.0f || mobius.b.im != 0.0f};
    math::MobiusParams translation;
    translation.b = mobius.b;
    math::MobiusParams start_translation;
    start_translation.b = previous_warp;
    const float shift = warp.step.magnitude();
    const float reach = fmaxf(warp.start.magnitude(), mobius.b.magnitude());
    const float cosh_d = 1.0f + 0.5f * reach * reach;
    const float stretch = cosh_d + sqrtf(cosh_d * cosh_d - 1.0f);
    const float inv_max_life =
        1.0f / static_cast<float>(particle_system.max_life);
    const float cap = particle_system.motion_cap;
    const auto cull = Plot::SweptEdgeCull<W>::template of<H>(canvas);
    const float spin = timed_filters.sweep_arc();
    const Spacetime::PoseTable &poses = *timed_filters.pose_table(canvas);
    const math::RotationMatrix start_pose = poses.at(0);
    const math::RotationMatrix end_pose = poses.at(poses.times());
    filters.prepare(canvas);

    ScratchScope chunk_scope(scratch_arena_a);
    Plot::ColumnChainDraw<W, H, COLUMN_CHUNK_VERTICES, decltype(timed_filters),
                          TrailVertex>
        draw(scratch_arena_a, timed_filters, canvas,
             stretch * cap + 2.0f * shift + spin, &poses, spin);
    auto &chunk = draw.chunk;
    static_assert(TRAIL_POINTS <= COLUMN_CHUNK_VERTICES,
                  "a whole trail must fit one begin_chain");
    auto *trail = scratch_arena_a.allocate_n<TrailVertex>(TRAIL_POINTS);
    auto *starts = scratch_arena_a.allocate_n<math::Vector>(TRAIL_POINTS);
    auto *warped = scratch_arena_a.allocate_n<math::Vector>(TRAIL_POINTS);
    auto *world = scratch_arena_a.allocate_n<math::Vector>(TRAIL_POINTS);
    float chunk_motion = 0.0f;

    auto path = [&](size_t i, float t) HS_HOT_FLASH_MEMBER {
      return warp.at(chunk.template attribute<0>(i), t);
    };
    auto vertex_path = [&](size_t i) HS_HOT_FLASH_MEMBER {
      const float turn = chunk.template attribute<0>(i).turn;
      return turn == 0.0f
                 ? Spacetime::PathBound::translated_point(shift,
                                                          chunk.position(i).y)
                 : Spacetime::PathBound::warped_great_circle(turn, shift,
                                                             reach);
    };
    auto shade = [](const TrailVertex &head, const TrailVertex &tail,
                    float s) HS_HOT_INLINE {
      const float progress =
          head.progress + (tail.progress - head.progress) * s;
      const float fade = head.fade + (tail.fade - head.fade) * s;
      return trail_color(head.palette, progress, fade);
    };
    auto color = [&](size_t head, size_t tail, float s, float) HS_HOT_INLINE {
      return shade(chunk.template attribute<0>(head),
                   chunk.template attribute<0>(tail), s);
    };
    auto store = [&](size_t slot, size_t source) HS_HOT_INLINE {
      chunk.position(slot) = warped[source];
      chunk.template attribute<0>(slot) = trail[source];
    };
    draw.geometry.evaluate = path;
    draw.geometry.vertex_path = vertex_path;
    auto flush = [&]() HS_HOT_INLINE {
      draw.flush(color, chunk_motion);
      chunk_motion = 0.0f;
    };

    const int active = particle_system.active();
    for (int i = 0; i < active; ++i) {
      const auto &p = particle_system.pool[i];
      if (p.life == 0)
        continue;
      const int trail_len = static_cast<int>(p.history.length());
      const bool live_tip = particle_system.appends_live_tip(p);
      const int points = trail_len + (live_tip ? 1 : 0);
      if (points < 2)
        continue;
      const float speed = p.velocity.magnitude();
      const float turn = p.life + 1 < particle_system.max_life && speed > 0.0f
                             ? fminf(speed, cap)
                             : 0.0f;
      const float motion = stretch * turn + 2.0f * shift;
      const float pad = motion + spin;
      prepare_trail_sources(p, trail_len, points, warp, translation, end_pose,
                            trail, warped, world);
      if (cull.rejects_chain(world, points, pad))
        continue;
      const uint32_t visible = visible_trail_edges(cull, world, points, pad);
      if (visible == 0)
        continue;
      const float life = fminf(static_cast<float>(p.life) * inv_max_life, 1.0f);
      const Pixel *palette = MINDSPLATTER_PALETTES[p.color_seed >> 8];
      prepare_trail_attributes(p, points, visible, life, cos_event_horizon,
                               turn, speed, palette, warp, start_translation,
                               start_pose, warped, trail, starts);
      chunk.begin_chain(static_cast<size_t>(points), flush);
      chunk_motion = fmaxf(chunk_motion, motion);
      auto flush_edge = [&]() HS_HOT_INLINE {
        flush();
        chunk_motion = motion;
      };
      for (int j = points - 1; j > 0; --j) {
        if (!(visible & (1u << j)))
          continue;
        draw.template plot_edge<true>(
            filters, {static_cast<uint16_t>(j), static_cast<uint16_t>(j - 1)},
            {starts[j], starts[j - 1]}, {world[j], world[j - 1]}, STEADY_POINTS,
            [&](float s)
                HS_HOT_INLINE { return shade(trail[j], trail[j - 1], s); },
            store, flush_edge, nullptr, true);
      }
    }
    flush();
  }

  template <typename Sink>
  void draw_particles_with(Sink &sink, Canvas &canvas) {
    if constexpr (requires { sink.prepare(canvas); })
      sink.prepare(canvas);

    const float cos_event_horizon = math::fast_cosf(EVENT_HORIZON);
    const math::RotationMatrix rotation(orientation.get());
    const Pixel *trail_palette = nullptr;

    // Position pass: Mobius warp + orientation (decides cullability).
    auto vertex_shader = [&](Fragment &f) {
      f.pos = math::mobius_transform(f.pos, mobius);
#if HS_ENABLE_TEST_ORACLES
      if (reference_orientation) {
        f.pos = orientation.orient(f.pos);
        return;
      }
#endif
      f.pos = rotation.apply(f.pos);
    };

    // Attractor event-horizon falloff from the pre-warp position.
    auto hole_shader = [&](FragmentRegisters f,
                           const math::Vector &original_pos) {
#if HS_ENABLE_TEST_ORACLES
      if (reference_hole_kernel) {
        f.v3 *= reference_attractor_hole_alpha(original_pos, cos_event_horizon);
        return;
      }
#endif
      f.v3 *= hole_alpha(original_pos, cos_event_horizon);
    };

    auto fragment_shader = [&](const math::Vector &, Fragment &f) {
      HS_AUDIT_CHECK(trail_palette != nullptr,
                     "particle palette must precede shading");
      if (f.v0 <= 0.0f || f.v0 >= 1.0f)
        HS_PLOT_RENDER_COUNT(palette_endpoints);
      else
        HS_PLOT_RENDER_COUNT(palette_interpolated);
      f.color = trail_color(trail_palette, f.v0, f.v3);
    };

    // v2 mapper doubles as a per-particle palette bind; it runs before the
    // particle's fragments shade. v2 itself is unused.
    auto prepare_trail_palette = [&](const auto &p, int) {
      trail_palette = MINDSPLATTER_PALETTES[p.color_seed >> 8];
      return 0.0f;
    };

    HS_CHECK(particle_system.active() <= particle_system.pool.capacity(),
             "MindSplatter particle index space exceeds pool capacity");
    {
      HS_PROFILE(msp_particle_scan);
#if HS_ENABLE_TEST_ORACLES
      if (reference_vertex_pass) {
        Plot::ParticleSystem::draw<W, H>(sink, canvas, particle_system,
                                         fragment_shader, vertex_shader,
                                         hole_shader, prepare_trail_palette);
        return;
      }
#endif
      using DirectSink = Filter::Screen::DirectAntiAliasSink<W, H>;
      if constexpr (std::same_as<std::remove_cvref_t<Sink>, DirectSink>) {
        Plot::ParticleSystem::draw_fused_vertex<W, H, true>(
            sink, canvas, particle_system, fragment_shader, vertex_shader,
            hole_shader, prepare_trail_palette);
      } else {
        Plot::ParticleSystem::draw_fused_vertex<W, H>(
            sink, canvas, particle_system, fragment_shader, vertex_shader,
            hole_shader, prepare_trail_palette);
      }
    }
  }

  /**
   * @brief Arms a one-shot random timer that triggers the next warp.
   */
  void schedule_warp() {
    auto timer = Animation::RandomTimer({.min = 180, .max = 300},
                                        [this](Canvas &) { perform_warp(); });
    timeline.add(0, timer);
  }

  /**
   * @brief Runs one Mobius warp animation, then re-arms the timer for the next.
   */
  void perform_warp() {
    auto warp = Animation::MobiusWarp(mobius, params.warp_scale, 160,
                                      {.repeat = false});
    warp.bind_scale(params.warp_scale);
    warp.then([this]() { schedule_warp(); });
    timeline.add(0, warp);
  }

  void adopt_params(const Params &target) {
    params = target;
    params.active_count = static_cast<float>(particle_system.active());
  }

public:
  /** @brief Explicit choreography customization bindings.
   * @return Type-only hook list. */
  static consteval auto choreography_hooks() {
    return Control::HookSet<
        MindSplatter,
        Control::HookBinding<Control::ChoreographyHook::PARAMETER_FIELDS,
                             &MindSplatter::parameter_fields>,
        Control::HookBinding<Control::ChoreographyHook::ADOPT_PARAMS,
                             &MindSplatter::adopt_params>>{};
  }
};
