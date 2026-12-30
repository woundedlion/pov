/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * LICENSE: ALL RIGHTS RESERVED. No redistribution or use without explicit
 * permission.
 */
#pragma once

/**
 * @file Thrusters.h
 * @brief Rotating distorted ring that periodically fires, spawning opposed
 *        expanding rings.
 */

#include "core/render/spacetime/field.h"
#include "core/platform/effect_identity.h"
#include "core/animation/orientation.h"
#include "core/engine/engine.h"

namespace hs_test {
namespace effects_tests {
struct ThrustersWhiteBox;
} // namespace effects_tests
} // namespace hs_test

/**
 * @brief Rotating, palette-shaded distorted ring that periodically "fires".
 * @tparam W Canvas width in pixels.
 * @tparam H Canvas height in pixels.
 * @details Each fire warps the ring, spins the global orientation about a
 *          derived axis, and spawns a pair of opposed expanding thruster rings
 *          that grow and fade.
 */
template <int W, int H> class Thrusters : public Effect {
public:
  /// Machine/display identity and compatibility keys.
  static constexpr hs::EffectIdentity EFFECT_IDENTITY =
      hs::effect_identities::Thrusters::VALUE;
  /// Canonical machine ID.
  static constexpr std::string_view EFFECT_ID = EFFECT_IDENTITY.machine_id;

  /**
   * @brief Constructs the effect, seeding the filters and warp state.
   */
  HS_FLASH_MEMBER Thrusters()
      : Effect(W, H, pipeline_config<decltype(filters)>({.strobe = true})),
        filters(Filter::Screen::AntiAlias<W, H>()), ring_vec(0.5f, 0.5f, 0.5f),
        amplitude(0), warp_phase(0), t_global(0),
        warp_anim(
            amplitude, [](float) { return 0.0f; }, 0, math::ease_linear) {}

  /**
   * @brief Registers tunable params, bakes the ring palette, and seeds the
   *        timeline.
   * @details Adds a persistent ring sprite plus a random thruster-fire timer.
   */
  HS_FLASH_MEMBER void init() override {
    register_described_params<&Thrusters::parameter_fields>(params);

    // Inigo Quilez cosine palette: color(t) = bias + amp*cos(2π(freq*t + phase)).
    palette.bake(persistent_arena,
                 dot_keyed(ProceduralPalette(/*bias*/ {0.5f, 0.5f, 0.5f},
                                             /*amp*/ {0.5f, 0.5f, 0.5f},
                                             /*freq*/ {0.3f, 0.3f, 0.3f},
                                             /*phase*/ {0.0f, 0.2f, 0.6f})));

    ring_vec.normalize();

    timeline.add(
        0, Animation::Sprite(
               [this](Canvas &c, float opacity) { draw_ring(c, opacity); }, -1,
               {.fade_in = {16, math::ease_in_sin}}));

    timeline.add(
        0, Animation::RandomTimer({.min = 16, .max = 48, .repeat = true},
                                  [this](Canvas &) { on_fire_thruster(); }));
  }

  /**
   * @brief Advances one frame of the effect.
   * @details Steps the timeline and warp animation, expires dead thrusters,
   *          then advances and draws each live thruster.
   */
  void draw_frame() override {
    Canvas canvas(*this);

    t_global = (t_global + 1) % WARP_PERIOD_FRAMES;

    {
      HS_PROFILE(th_timeline_step);
      timeline.step(canvas);
    }
    if (!warp_anim.done()) {
      HS_PROFILE(th_warp_step);
      warp_anim.step(canvas);
    }

    {
      HS_PROFILE(th_thrusters);
      // Expire finished thrusters from the front (FIFO: all share the same LIFE,
      // so the front always expires first).
      while (!thrusters.is_empty() && thrusters.front().expired()) {
        thrusters.pop_front();
      }

      for (size_t i = 0; i < thrusters.size(); ++i) {
        ThrusterContext &ctx = thrusters[i];
        const float opacity = ThrusterContext::fade_for(ctx.age);
        draw_thruster(canvas, ctx, ctx.radius_at(), opacity);
        ++ctx.age;
      }
    }
  }

private:
  /// Warp waves per ring turn.
  static constexpr int WARP_SPATIAL_CYCLES = 2;
  static_assert(WARP_SPATIAL_CYCLES % 2 == 0,
                "timed ring vertices fold antipodes onto one shift");
  /// Warp waves per WARP_PERIOD_FRAMES.
  static constexpr int WARP_TEMPORAL_CYCLES = 3;
  /// Period of the warp's frame counter.
  static constexpr int WARP_PERIOD_FRAMES = 32;
  /// Warp amplitude decay duration in frames.
  static constexpr int WARP_DECAY_FRAMES = 32;
  /// Thrust-axis rotation duration in frames.
  static constexpr int SPIN_FRAMES = 128;

  /**
   * @brief One spawned thruster ring aged frame-by-frame to drive growth/fade.
   * @details A point on the unit sphere with its own orientation snapshot.
   */
  struct ThrusterContext {
    static constexpr int LIFE = 16; /**< Visible lifetime in frames. */
    /**
     * @brief Frames over which the ring radius grows from 0 to RADIUS_MAX.
     * @details After this many frames the radius holds.
     */
    static constexpr int RADIUS_GROW_FRAMES = 8;
    static constexpr float RADIUS_MAX = 0.3f; /**< Peak ring radius. */

    int age = 0;           /**< Frames elapsed since (re)spawn. */
    math::Quaternion pose; /**< Orientation at spawn time. */
    math::Vector point;    /**< Thrust point on the unit sphere. */

    /**
     * @brief Reinitializes this slot for a freshly spawned thruster.
     * @param o Orientation snapshot to copy in.
     * @param p Thrust point on the unit sphere.
     */
    void reset(const math::Quaternion &o, const math::Vector &p) {
      pose = o;
      point = p;
      age = 0;
    }

    /** @brief Growth at a fractional frame age.
     * @param age Frames since spawn.
     * @return Radius as a fraction of a hemisphere. */
    static HS_HOT_INLINE float radius_for(float age) {
      return RADIUS_MAX *
             hs::clamp((age + 1.0f) / RADIUS_GROW_FRAMES, 0.0f, 1.0f);
    }

    /** @brief Fade-out at a fractional frame age.
     * @param age Frames since spawn.
     * @return Opacity in [0, 1]. */
    static HS_HOT_INLINE float fade_for(float age) {
      return 1.0f - math::ease_out_expo(hs::clamp(age / LIFE, 0.0f, 1.0f));
    }

    /**
     * @brief Linear ring radius for the frame being drawn.
     * @return Radius as a fraction of a hemisphere, in [0, RADIUS_MAX].
     * @details Uses age + 1 (not age) so the first draw renders one linear step
     *          in rather than radius 0, reaching RADIUS_MAX after
     *          RADIUS_GROW_FRAMES frames.
     */
    float radius_at() const { return radius_for(age); }

    /**
     * @brief Whether the slot has outlived LIFE and is recyclable.
     */
    bool expired() const { return age >= LIFE; }
  };

  StaticCircularBuffer<ThrusterContext, 16>
      thrusters; /**< Live thruster ring slots (FIFO). */

  friend struct ::hs_test::effects_tests::ThrustersWhiteBox;

  /**
   * @brief Warp amplitude decay curve over a fire's life, t in [0, 1].
   * @param t Normalized progress through the warp Mutation, 0 at fire, 1 at end.
   * @return Warp amplitude: exactly 0.7 at t=0, decaying to exactly 0 at t=1.
   * @details 0.7*exp(-2t), shifted and renormalized to reach zero at t=1.
   */
  static float warp_decay(float t) {
    constexpr float FLOOR = 0.1353352832f; // expf(-2)
    return 0.7f * (expf(-2.0f * t) - FLOOR) / (1.0f - FLOOR);
  }

  /**
   * @brief Handles a fire event.
   * @details Computes an opposed pair of thrust points on the ring, picks a
   *          random warp phase, restarts the warp decay, spins the orientation
   *          about the axis derived from the thrust point, and spawns both
   *          thrusters.
   */
  HS_FLASH_MEMBER void on_fire_thruster() {
    // read the warp state before the fire mutates it
    const float phase = warp_phase;
    const float amp = amplitude;
    const int frame = t_global;

    warp_phase = hs::rand_f() * 2 * math::PI_F;
    warp_reset = true;

    auto r_fn = [phase, amp, frame](float t) {
      return ring_fn(t, phase, amp, frame);
    };
    const Render::DistortedRing ring(
        Render::Ring(math::make_basis(math::Quaternion(), ring_vec),
                     params.radius),
        r_fn);
    math::Vector thrust_point = ring.point(phase / (2.0f * math::PI_F));
    math::Vector thrust_opp =
        ring.point((phase + math::PI_F) / (2.0f * math::PI_F));

    warp_anim = Animation::Mutation(amplitude, warp_decay, WARP_DECAY_FRAMES,
                                    math::ease_linear);

    // The warp can carry thrust_point onto ring_vec, vanishing their cross
    // product; the spin axis is arbitrary when parallel, so fall back.
    math::Vector thrust_axis =
        math::normalized_or(math::cross(orientation.orient(thrust_point),
                                        orientation.orient(ring_vec)),
                            math::Y_AXIS);
    timeline.add(0, Animation::Rotation<W>(orientation, thrust_axis,
                                           2 * math::PI_F, SPIN_FRAMES,
                                           math::ease_out_expo));

    spawn_thruster(thrust_point);
    spawn_thruster(thrust_opp);
  }

  /**
   * @brief Pushes a fresh thruster at `point`, evicting the oldest if full.
   * @param point Thrust point on the unit sphere where the ring spawns.
   */
  HS_FLASH_MEMBER void spawn_thruster(const math::Vector &point) {
    thrusters.push_back(ThrusterContext());
    thrusters.back().reset(orientation.get(), point);
  }

  /**
   * @brief Radial distortion of the ring at parameter t.
   * @param t Ring parameter in [0, 1) around the circumference.
   * @param phase Spatial warp phase in radians.
   * @param amp Warp amplitude in radians.
   * @param frame Frame counter driving the temporal wave.
   * @return Signed angular radius offset in radians.
   * @details Product of a spatial warp wave and a temporal wave, scaled by
   *          `amp`. Pure in its arguments.
   */
  static float ring_fn(float t, float phase, float amp, int frame) {
    // phase is radians; sin_wave's phase is cycles.
    return math::sin_wave(-1, 1, WARP_SPATIAL_CYCLES,
                          phase / (2 * math::PI_F))(t) *
           math::sin_wave(-1, 1, WARP_TEMPORAL_CYCLES,
                          0)(static_cast<float>(frame) / WARP_PERIOD_FRAMES) *
           amp;
  }

  /**
   * @brief Draws one thruster as a white ring at the given radius.
   * @param c Canvas to render into.
   * @param ctx Thruster slot supplying orientation and thrust point.
   * @param radius Ring radius as a fraction of a hemisphere.
   * @param opacity Fade factor in [0, 1]; multiplied by the global alpha param.
   */
  void draw_thruster(Canvas &c, const ThrusterContext &ctx, float radius,
                     float opacity) {
    // Master alpha below one slider LSB: skip rasterizing. Thrusters keep aging in
    // draw_frame(), so they reappear mid-life when alpha rises.
    if (params.alpha < MIN_VISIBLE_ALPHA)
      return;
    HS_PROFILE(th_thruster_draw);
    math::Basis basis = math::make_basis(ctx.pose, ctx.point);
    const auto growth = [](float age) {
      return ThrusterContext::radius_for(age);
    };
    const auto fade = [](float age) { return ThrusterContext::fade_for(age); };
    const auto shader = [this](const math::Vector &, Fragment &f,
                               float fade_factor) {
      f.color = Color4(CRGB(255, 255, 255));
      // Opacity scales both color and alpha, so the lifetime fade is quadratic.
      f.color.color = f.color.color * fade_factor;
      f.color.alpha = fade_factor * params.alpha;
    };
    const auto bound = [radius](float, float start_radius) {
      return Spacetime::PathBound::rotation(fabsf(radius - start_radius) *
                                            (math::PI_F * 0.5f));
    };
    Plot::Ring::draw_growing<W, H>(filters, c, Render::Ring(basis, radius),
                                   ctx.age, ctx.age - 1, ThrusterContext::LIFE,
                                   ctx.age > 0, opacity, growth, fade, shader,
                                   bound);
  }

  /**
   * @brief Draws the main warped ring, palette-shaded by fragment angle.
   * @param c Canvas to render into.
   * @param opacity Fade factor in [0, 1]; multiplied by the global alpha param.
   */
  void draw_ring(Canvas &c, float opacity) {
    const RingEndpoint current{orientation.get(), amplitude, warp_phase,
                               t_global, opacity};
    RingEndpoint start = ring_history.start(current);
    if (warp_reset) {
      start.amplitude = current.amplitude;
      start.phase = current.phase;
      start.frame = current.frame;
    }
    ring_history.capture(current);
    warp_reset = false;
    // Master alpha below one slider LSB: skip rasterizing. The warp and spin still
    // advance in draw_frame(), so the ring reappears in place when alpha rises.
    if (params.alpha < MIN_VISIBLE_ALPHA)
      return;
    HS_PROFILE(th_ring_draw);
    math::Basis basis = math::make_basis(orientation.get(), ring_vec);

    const bool flat = Spacetime::flat_surface();
    const float alpha_start = params.alpha * (flat ? opacity : start.opacity);
    const float alpha_delta = params.alpha * opacity - alpha_start;
    auto fragment_shader = [this, alpha_start, alpha_delta](
                               const math::Vector &v, Fragment &f, float t) {
      // The LUT is keyed by dot(X_AXIS, v), which is v.x for unit v.
      f.color = Color4(palette.get_color(dot_key(v.x)),
                       alpha_start + alpha_delta * t);
    };

    auto shift = [&current](float t) {
      return ring_fn(t, current.phase, current.amplitude, current.frame);
    };
    const Render::DistortedRing ring(Render::Ring(basis, params.radius), shift);
    if (flat) {
      auto still = Plot::detail::frame_end_shader(fragment_shader);
      Plot::DistortedRing::draw<W, H>(filters, c, ring, still);
      return;
    }
    ScratchScope pose_storage(scratch_arena_b);
    math::Orientation<2> drawn_pose(start.pose);
    drawn_pose.push(current.pose);
    Spacetime::PoseTable poses;
    poses.bind(scratch_arena_b, W);
    poses.build(drawn_pose);
    const Render::Ring local_ring(
        math::make_basis(math::Quaternion(), ring_vec), params.radius);
    const math::Basis local_basis = local_ring.progress_basis();
    const float local_polar = local_ring.polar();
    auto vertex = [&](size_t i, float t) {
      // ring_fn has period 1/2 in t, so antipodal vertices share a shift.
      const float coordinate = float(i % (W / 2)) / W;
      auto distortion = [&] {
        if (t == 1.0f)
          return shift(coordinate);
        const float first =
            ring_fn(coordinate, start.phase, start.amplitude, start.frame);
        return t == 0.0f ? first : first + (shift(coordinate) - first) * t;
      };
      return Plot::ring_vertex<W>(local_basis, local_polar + distortion(), i);
    };
    Plot::GeometryCallback geometry{
        vertex, Spacetime::PathBound::rotation(fabsf(start.amplitude) +
                                               fabsf(current.amplitude))};
    const float spin = Spacetime::rotation_chord_bound(
        math::RotationMatrix(start.pose), math::RotationMatrix(current.pose));
    Plot::DistortedRing::draw_timed<W, H>(filters, c, ring, fragment_shader,
                                          geometry, &poses, spin);
  }

  /** @brief State sampled by the main ring's sprite draw. */
  struct RingEndpoint {
    math::Quaternion pose;  /**< Drawn world orientation. */
    float amplitude = 0.0f; /**< Drawn warp amplitude. */
    float phase = 0.0f;     /**< Drawn spatial phase, radians. */
    int frame = 0;          /**< Drawn modulation frame. */
    float opacity = 0.0f;   /**< Sprite fade factor. */
  };
  Spacetime::Retained<RingEndpoint> ring_history;
  bool warp_reset = false; /**< A fire changed the warp since the last draw. */

  BakedPaletteStorage palette; /**< Ring-shading LUT, keyed by dot(X, v). */

  // One palette LUT in the persistent arena.
  static constexpr size_t FOOTPRINT_BYTES =
      BakedPalette::required_arena_bytes();
  static_assert(FOOTPRINT_BYTES <= DEVICE_PERSISTENT_BUDGET,
                "Thrusters persistent footprint exceeds the default partition");

  Pipeline<W, H, Filter::Screen::AntiAlias<W, H>>
      filters; /**< Anti-aliasing render pipeline. */

  math::Vector ring_vec; /**< Unit normal of the main ring's plane. */
  float amplitude;       /**< Current warp amplitude driven by warp_anim. */
  float warp_phase; /**< Spatial warp phase in radians, randomized per fire. */
  int t_global;     /**< Frame counter in [0, WARP_PERIOD_FRAMES). */
  Animation::Mutation
      warp_anim; /**< Restartable warp-amplitude decay animation. */

  /**
   * @brief Global orientation, spun by each fire.
   * @details Declared before `timeline` so it outlives the Rotations that point
   * here, which ~Timeline clears on teardown.
   */
  math::Orientation<> orientation;
  Timeline timeline; /**< Animation timeline for sprite/timer/spin. */

  /**
   * @brief User-tunable parameters described by parameter_fields().
   */
  struct Params {
    float radius = 1.0f; /**< Ring radius as a fraction of a hemisphere. */
    float alpha = 0.2f;  /**< Global opacity multiplier in [0, 1]. */
  } params;

  /** @brief GUI parameter descriptions, in registration order.
   *  @return Tuple of `Control::Field` descriptors, one per parameter. */
  static constexpr auto parameter_fields() {
    return std::tuple{
        // Radius 0 and 2 collapse the ring to ring_vec and its antipode.
        Control::Field<Params, float>{.id = "radius",
                                      .member = &Params::radius,
                                      .name = "Radius",
                                      .spec = {.min = 0.1f, .max = 1.9f}},
        Control::Field<Params, float>{.id = "alpha",
                                      .member = &Params::alpha,
                                      .name = "Alpha",
                                      .spec = {.min = 0.0f, .max = 1.0f}}};
  }
};
