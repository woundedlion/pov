/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * LICENSE: ALL RIGHTS RESERVED. No redistribution or use without explicit
 * permission.
 */
#pragma once

/** @file NeuralStorm.h
 * @brief Chemotactic filaments carrying traveling pulses on the sphere.
 */

#include "core/animation/chemotaxis.h"
#include "core/color/baked_palette.h"
#include "core/color/composition.h"
#include "core/control/choreography.h"
#include "core/engine/engine.h"
#include "core/platform/effect_identity.h"
#include "core/render/filter/world_orient.h"
#include "core/render/plot/point_route.h"
#include "core/spatial/excitable_field.h"

#include <algorithm>
#include <array>
#include <cstddef>

namespace hs_test::effects_tests {
struct NeuralStormWhiteBox;
}

namespace neural_storm {
inline constexpr int TINT_SEED_COUNT = 256; ///< Distinct walker tint seeds.
inline constexpr int HUE_STEPS = 128;       ///< Tint bins per hue turn.
inline constexpr size_t WALKER_BYTES = 64;  ///< Size of one packed walker.
inline constexpr size_t TINT_BYTES =
    BakedPalette::required_arena_bytes() +
    TINT_SEED_COUNT * sizeof(int8_t); ///< Baked palette and seed offsets.
inline constexpr size_t ARENA_ALIGNMENT =
    alignof(std::max_align_t); ///< Arena partition alignment.
inline constexpr ArenaSplit SPLIT{(TINT_BYTES + ARENA_ALIGNMENT - 1) /
                                      ARENA_ALIGNMENT * ARENA_ALIGNMENT,
                                  0}; ///< Scratch budget.
inline constexpr size_t FIXED_BYTES =
    ReactionGraph::ExcitableField::BYTES +
    ReactionGraph::CubemapLUT::BYTES; ///< Field and lookup storage.
static_assert(ReactionGraph::ExcitableField::SCRATCH_BYTES <= SPLIT.scratch_a);
static_assert(FIXED_BYTES < SPLIT.device_persistent());
inline constexpr int CAPACITY = (SPLIT.device_persistent() - FIXED_BYTES) /
                                WALKER_BYTES; ///< Device pool capacity.
} // namespace neural_storm

/** @brief Neural Storm controls in simulation steps and radians. */
struct NeuralStormParams {
  float population = neural_storm::CAPACITY; ///< Target number of walkers.
  float sensor_distance = .092f;             ///< Forward sensing arc.
  float sensor_angle = .506f;                ///< Side sensor bearing.
  float turn = .42f;        ///< Turn toward a stronger side sample.
  float exploration = .24f; ///< Random heading deviation on open paths.
  float speed = .021f;      ///< Resting arc per step.
  float diffusion = .32f;   ///< Fraction mixed with neighboring nodes.
  float evaporation = .08f; ///< Fraction of trail density lost per step.
  float threshold = .35f;   ///< Conductivity threshold in deposits.
  float spark_rate = .49f; ///< Spontaneous firings per thousand eligible nodes.
  float refractory = 24;   ///< Recovery steps after a visible pulse.
  float surge = .026f;     ///< Additional arc at maximum excitation.
  float hue = 0;           ///< Palette rotation in turns.
  float brightness = 1;    ///< Master emission gain.
  float noise_frequency = 32; ///< Noise scale over the walker seed range.
  float noise_strength = .1f; ///< Peak-to-peak strand hue variation in turns.
};

/** @brief A swarm that lays down its own conductive paths.
 * @tparam W,H Canvas dimensions.
 */
template <int W, int H>
class NeuralStorm
    : public ChoreographedEffect<NeuralStorm<W, H>, NeuralStormParams> {
  using Base = ChoreographedEffect<NeuralStorm<W, H>, NeuralStormParams>;
  friend Base;
  friend struct hs_test::effects_tests::NeuralStormWhiteBox;
  using Base::params;
  static constexpr int HISTORY = 7;
  static constexpr float LATITUDE_HUE_SPAN = .12f;
  static constexpr uint16_t DEPOSIT = 1024;
  /** @brief Minimum walker lifetime in steps. */
  static constexpr int MIN_WALKER_LIFE = 600;
  /** @brief Exclusive upper bound on walker lifetime in steps. */
  static constexpr int MAX_WALKER_LIFE = 1200;
  /** @brief Steps at the start of a pulse that stimulate neighbors. */
  static constexpr uint8_t FIRING_STEPS = 6;
  /** @brief Trail density that triggers crowding jitter. */
  static constexpr uint16_t CROWDING_DENSITY = 6 * DEPOSIT;
  /** @brief Maximum accumulated trail density per node. */
  static constexpr uint16_t DENSITY_CAP = 35 * DEPOSIT;
  /** @brief Trough escape limit as a multiple of the turn angle. */
  static constexpr float ESCAPE_TURN_MULTIPLIER = 2.16f;
  /** @brief Maximum random deflection in radians above the crowding threshold. */
  static constexpr float CROWDED_JITTER = .93f;
  /** @brief Shorter canvases dim in proportion to their row count. */
  static constexpr float FULL_GAIN_ROWS = 90.f;
  /** @brief Fraction of peak intensity between pulses. */
  static constexpr float RESTING_INTENSITY = .21f;
  /** @brief Additional intensity fraction at peak excitation. */
  static constexpr float PULSE_INTENSITY = .79f;
  static constexpr float MAX_SPEED = .03f;
  static constexpr float MAX_SURGE = .035f;
  /** @brief Six prior anchors in newest-first order, plus a live tip. */
  struct Walker {
    /// Missing trail entry outside the range of `Snorm3::encode`.
    static constexpr math::Snorm3 NO_ANCHOR{INT16_MIN, 0, 0};

    math::Vector position;   ///< Unquantized tip.
    math::Vector velocity;   ///< Tangent motion.
    uint16_t color_seed = 0; ///< Tint seed and excitation.
    uint16_t life = 0;       ///< Remaining steps.
    /// Start positions, most recent first.
    std::array<math::Snorm3, HISTORY - 1> trail{};

    /** @brief Tests for an empty trail entry.
     * @param anchor Encoded trail position.
     * @return Whether the anchor is absent. */
    static constexpr bool missing(const math::Snorm3 &anchor) {
      return anchor.x == NO_ANCHOR.x;
    }

    /** @return Current direction. */
    const math::Vector &get_position() const { return position; }
    /** @param p Integrated direction. */
    void set_position(const math::Vector &p) { position = p; }

    /** @brief Starts a new trail.
     * @param p Initial direction.
     * @param v Initial heading.
     * @param seed Palette seed.
     * @param frames Lifetime in frames. */
    void init(const math::Vector &p, const math::Vector &v, uint16_t seed,
              float frames) {
      position = p;
      velocity = v;
      color_seed = seed;
      life = Animation::particle_life_frames(frames);
      trail.fill(NO_ANCHOR);
    }

    /** @brief Captures the tip immediately before integration. */
    void record_start() {
      std::move_backward(trail.begin(), trail.end() - 1, trail.end());
      trail.front() = math::Snorm3::encode(position);
    }
  };
  static_assert(sizeof(Walker) == neural_storm::WALKER_BYTES);
  using Particles = Animation::ParticleSystem<W, neural_storm::CAPACITY, 0, 0,
                                              0, false, 1, Walker>;

public:
  using Params = NeuralStormParams; ///< Snapshot layout.
  static constexpr auto EFFECT_IDENTITY =
      hs::effect_identities::NeuralStorm::VALUE; ///< Stable effect keys.
  static constexpr auto EFFECT_ID =
      EFFECT_IDENTITY.machine_id;                         ///< Canonical ID.
  static constexpr uint32_t PARAMETER_SCHEMA_VERSION = 3; ///< Snapshot schema.
  static constexpr uint16_t PRESET_DWELL_FRAMES =
      240; ///< Frames between blends.
  /// Preset names in playback order.
  static constexpr std::array<std::string_view, 4> PRESET_IDS{
      "neural-storm", "synapse", "mycelium", "bioluminescence"};

  /** @brief Creates a column-timed point renderer. */
  HS_FLASH_MEMBER NeuralStorm()
      : Base(W, H, pipeline_config<decltype(sink)>({.strobe = true})) {}

  /** @brief Binds the lattice, sensor lookup and particle pool. */
  HS_FLASH_MEMBER void init() override {
    neural_storm::SPLIT.configure();
    this->begin_choreography();
    this->register_described_params();
#if HS_ENABLE_PARAM_GUI_BRIDGE
    static constexpr ParameterGroup WALKERS{"walkers-and-trails",
                                            "Walkers & Trails", 0};
    static constexpr ParameterGroup SPARKS{"sparks-and-pulses",
                                           "Sparks & Pulses", 1};
    static constexpr ParameterGroup APPEARANCE{"appearance", "Appearance", 2};
    this->set_parameter_group_from(0, &WALKERS);
    this->set_parameter_group_from(8, &SPARKS);
    this->set_parameter_group_from(12, &APPEARANCE);
#endif
    field.init(persistent_arena);
    nodes.build(persistent_arena, ReactionGraph::node_positions);
    particles.init(persistent_arena, 1, 0, MAX_WALKER_LIFE);
    particles.motion_cap = MAX_SPEED + MAX_SURGE;
    this->timeline.add(0, Animation::RandomWalk<W>(
                              orientation, math::Y_AXIS, walk_noise,
                              Animation::RandomWalk<W>::Options::Languid()));
  }

  /** @brief Advances the network once and renders the moving filaments. */
  HS_HOT_FLASH_MEMBER void draw_frame() override {
    Canvas canvas(*this);
    {
      HS_PROFILE(ns_timeline_step);
      this->timeline.step(canvas);
      this->step_choreography();
    }
    advance(canvas);
    render(canvas);
  }

  /** @return Shared control, validation and interpolation descriptors. */
  static constexpr auto parameter_fields() {
    auto slider = [](const char *id, float Params::*member, const char *label,
                     float lo, float hi) {
      return Control::Field<Params>{
          .id = id,
          .member = member,
          .name = label,
          .spec = {.min = lo, .max = hi, .animated = true}};
    };
    return std::tuple{
        slider("population", &Params::population, "Population", 256,
               neural_storm::CAPACITY),
        slider("sensor_distance", &Params::sensor_distance, "Sensor Distance",
               .05f, .2f),
        slider("sensor_angle", &Params::sensor_angle, "Sensor Angle", .2f,
               1.05f),
        slider("turn", &Params::turn, "Turn", .05f, .85f),
        slider("exploration", &Params::exploration, "Exploration", 0, .65f),
        slider("speed", &Params::speed, "Speed", .008f, MAX_SPEED),
        slider("diffusion", &Params::diffusion, "Diffusion", 0, .8f),
        slider("evaporation", &Params::evaporation, "Evaporation", .02f, .3f),
        slider("threshold", &Params::threshold, "Threshold", 0, 5),
        slider("spark_rate", &Params::spark_rate, "Spark Rate", 0, 5),
        slider("refractory", &Params::refractory, "Refractory", 0, 100),
        slider("surge", &Params::surge, "Surge", 0, MAX_SURGE),
        slider("hue", &Params::hue, "Hue", -.5f, .5f),
        slider("brightness", &Params::brightness, "Brightness", 0, 1),
        slider("noise_frequency", &Params::noise_frequency, "Noise Frequency",
               1, 128),
        slider("noise_strength", &Params::noise_strength, "Noise Strength", 0,
               1)};
  }

  /** @return Bindings for the preset controller. */
  static consteval auto choreography_hooks() {
    return Control::HookSet<
        NeuralStorm,
        Control::HookBinding<Control::ChoreographyHook::PARAMETER_FIELDS,
                             &NeuralStorm::parameter_fields>>{};
  }

private:
  static constexpr Segue::Preset::Lerp BLEND{64, math::ease_linear};
  static constexpr std::array<PresetEntry<Params>, 4> PRESETS{
      {{{}, BLEND},
       {{.sensor_distance = .14f,
         .turn = .31f,
         .exploration = .14f,
         .diffusion = .23f,
         .evaporation = .06f,
         .threshold = .7f,
         .spark_rate = .24f,
         .refractory = 48,
         .surge = .034f,
         .hue = .15f},
        BLEND},
       {{.sensor_distance = .068f,
         .sensor_angle = .69f,
         .turn = .58f,
         .exploration = .28f,
         .speed = .013f,
         .diffusion = .19f,
         .evaporation = .12f,
         .threshold = .62f,
         .spark_rate = .34f,
         .surge = .011f,
         .hue = -.38f},
        BLEND},
       {{.sensor_distance = .119f,
         .sensor_angle = .42f,
         .exploration = .17f,
         .speed = .016f,
         .diffusion = .45f,
         .threshold = .46f,
         .spark_rate = 1.3f,
         .refractory = 36,
         .surge = .019f,
         .hue = -.08f},
        BLEND}}};
  ReactionGraph::ExcitableField field;
  ReactionGraph::CubemapLUT nodes;
  Particles particles;
  math::Orientation<> orientation;
  FastNoiseLite walk_noise;
  Filter::World::Orient orient{orientation};
  const HueRotateBase strand = make_hue_rotate_base(Color4(155, 43, 255));
  const HueRotateBase flash = make_hue_rotate_base(Color4(66, 251, 255));
  Filter::Screen::DirectAntiAliasSink<W, H> sink;
  Plot::PointRoute<W, H> points;

  /** @brief Replenishes explorers and retires surplus walkers.
   * @return Size of the prefix to steer before integration. */
  HS_FLASH_MEMBER int populate() {
    HS_PROFILE(ns_population);
    const int target = static_cast<int>(params.population + .5f);
    for (int i = target; i < particles.active(); ++i)
      particles.pool[i].life = 0;
    while (particles.active() < target) {
      const auto position = math::random_vector();
      const auto axis = math::perpendicular_axis(position);
      const float angle = hs::rand_f(0, 2 * math::PI_F);
      const auto tint_seed = static_cast<uint16_t>(
          hs::rand_int(0, neural_storm::TINT_SEED_COUNT) << 8);
      particles.spawn(position,
                      axis * cosf(angle) +
                          math::cross(position, axis) * sinf(angle),
                      tint_seed);
      auto &p = particles.pool[particles.active() - 1];
      p.life = hs::rand_int(MIN_WALKER_LIFE, MAX_WALKER_LIFE);
    }
    return target;
  }

  /** @brief Samples one common field before depositing the next trails.
   * @param canvas Current frame context. */
  HS_SIZE_FLASH_MEMBER void advance(Canvas &canvas) {
    HS_PROFILE(ns_advance);
    {
      HS_PROFILE(ns_field);
      const float probability = params.spark_rate * .001f;
      field.step({params.diffusion, params.evaporation},
                 {FIRING_STEPS, static_cast<uint8_t>(params.refractory + .5f)},
                 static_cast<uint16_t>(params.threshold * DEPOSIT),
                 [probability](int) { return hs::rand_f() < probability; });
    }
    const Animation::Chemotaxis steering(
        {.distance = params.sensor_distance,
         .angle = params.sensor_angle,
         .turn = params.turn,
         .escape = ESCAPE_TURN_MULTIPLIER * params.turn,
         .jitter = params.exploration,
         .crowding = CROWDING_DENSITY,
         .crowded_jitter = CROWDED_JITTER});
    const int count = populate();
    auto sample = [this](const math::Vector &position) {
      return field.density(nodes.lookup(position));
    };
    {
      HS_PROFILE(ns_steer);
      for (int i = 0; i < count; ++i) {
        auto &p = particles.pool[i];
        p.record_start();
        const auto heading = steering.heading(p.position, p.velocity, sample,
                                              [] { return hs::rand_f(-1, 1); });
        const auto state = field.excitation(nodes.lookup(p.position));
        const float pulse = ReactionGraph::Excitation::pulse(state);
        p.color_seed = (p.color_seed & 0xff00u) | state;
        p.velocity = heading * (params.speed + params.surge * pulse);
      }
    }
    {
      HS_PROFILE(ns_integrate);
      particles.step(canvas);
    }
    {
      HS_PROFILE(ns_deposit);
      for (int i = 0; i < particles.active(); ++i)
        field.deposit(nodes.lookup(particles.pool[i].position), DEPOSIT,
                      DENSITY_CAP);
    }
  }

  /** @brief Cyclic hue rotation of the strand color. */
  struct StrandPalette {
    const HueRotateBase &base; ///< Precomputed base color.
    float hue;                 ///< Preset hue in turns.

    /** @param t Hue offset in turns.
     * @return Rotated strand color. */
    Color4 get(float t) const { return hue_rotate(base, hue + t); }

    /** @return True because a full hue turn returns to the starting color. */
    bool loops_domain() const { return true; }
  };

  /** @brief Draws each retained step as a point moving between its two anchors.
   * @param canvas Current frame context. */
  HS_HOT_FLASH_MEMBER void render(Canvas &canvas) {
    constexpr int HUE_STEPS = neural_storm::HUE_STEPS;
    constexpr int TINT_SEED_COUNT = neural_storm::TINT_SEED_COUNT;
    HS_PROFILE(ns_render);
    const math::RotationMatrix rotation(orient.placement().endpoint());
    const math::RotationMatrix previous_rotation(orient.placement().at(0).pose);
    const auto flash_color = hue_rotate(flash, params.hue).color;
    const float gain = params.brightness * std::min(1.f, H / FULL_GAIN_ROWS);
    ScratchScope tint_storage(scratch_arena_a);
    BakedPaletteStorage palette;
    palette.bake(scratch_arena_a, StrandPalette{strand, params.hue});
    auto *tints = scratch_arena_a.allocate_n<int8_t>(TINT_SEED_COUNT);
    float seed_coordinate = 0.f;
    const DriftModifier tint_noise(&seed_coordinate, params.noise_frequency,
                                   .5f * params.noise_strength);
    for (int i = 0; i < TINT_SEED_COUNT; ++i) {
      seed_coordinate = i * (1.f / TINT_SEED_COUNT);
      const float offset = tint_noise.modify(0.f) * HUE_STEPS;
      tints[i] = static_cast<int>(HUE_STEPS / 2 + .5f + offset) - HUE_STEPS / 2;
    }
    sink.prepare(canvas);
    points.prepare(canvas, particles.motion_cap + orient.sweep_arc() + .0001f);
    HS_PROFILE(ns_trails);
    points.plot_batch(sink, canvas, [&](auto emit) HS_SIZE_FLASH_MEMBER {
      for (int i = 0; i < particles.active(); ++i) {
        const auto &p = particles.pool[i];
        const auto pulse = ReactionGraph::Excitation::pulse(
            static_cast<uint8_t>(p.color_seed));
        const int latitude = static_cast<int>(.5f * LATITUDE_HUE_SPAN *
                                              HUE_STEPS * p.position.y);
        const unsigned hue =
            (latitude + tints[p.color_seed >> 8]) & (HUE_STEPS - 1);
        const auto light = palette.get_color_unit(hue * (1.f / HUE_STEPS))
                               .lerp16(flash_color, frac_to_q16(pulse));
        const float intensity =
            gain * (RESTING_INTENSITY + PULSE_INTENSITY * pulse);
        math::Vector end = p.position;
        for (int age = 0; age < HISTORY - 1; ++age) {
          const auto &anchor = p.trail[age];
          if (Walker::missing(anchor))
            break;
          const auto previous = anchor.decode();
          auto start = [&]() { return previous_rotation.apply(previous); };
          auto shade = [&]() {
            const float fade = 1.f - static_cast<float>(age) / (HISTORY - 1);
            return Color4(light, intensity * fade * fade);
          };
          emit(rotation.apply(end), start, shade);
          end = previous;
        }
      }
    });
  }
};
