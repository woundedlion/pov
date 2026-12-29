/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * LICENSE: ALL RIGHTS RESERVED. No redistribution or use without explicit
 * permission.
 */
#pragma once

/**
 * @file MobiusRings.h
 * @brief Rotating sphere of latitude rings and longitude lines warped through
 *        a Mobius transform.
 */

#include "core/platform/effect_identity.h"
#include "core/animation/orientation.h"
#include "core/math/periodic.h"
#include "effects/common/palette_recipes.h"
#include "core/engine/engine.h"
#include "core/render/placement.h"
#include <memory>

namespace hs_test {
namespace effects_tests {
struct MobiusRingsWhiteBox;
} // namespace effects_tests
} // namespace hs_test

/**
 * @brief Renders a rotating sphere of latitude rings and longitude lines warped
 *        through a Möbius transform.
 * @tparam W Canvas width in pixels.
 * @tparam H Canvas height in pixels.
 * @details Every sampled point is pushed through a Möbius transform so the grid
 *          continuously inflates/deflates between two "holes" on the sphere.
 */
template <int W, int H> class MobiusRings : public Effect {
  // Distinct type keys for Pipeline::get<T>; no per-subclass behaviour.
  class NorthHole : public Filter::World::Hole {
  public:
    using Filter::World::Hole::Hole;
  };

  class SouthHole : public Filter::World::Hole {
  public:
    using Filter::World::Hole::Hole;
  };

public:
  /// Machine/display identity and compatibility keys.
  static constexpr hs::EffectIdentity EFFECT_IDENTITY =
      hs::effect_identities::MobiusRings::VALUE;
  /// Canonical machine ID.
  static constexpr std::string_view EFFECT_ID = EFFECT_IDENTITY.machine_id;

  /**
   * @brief Builds the palettes and the render filter pipeline.
   */
  HS_FLASH_MEMBER MobiusRings()
      : Effect(W, H, pipeline_config<decltype(filters)>({.strobe = true})),
        palette(EffectPaletteRecipes::mobius_rings(
            PaletteRecipes::random_base_turns())),
        filters(NorthHole(math::Y_AXIS, 1.2f), SouthHole(-math::Y_AXIS, 1.2f),
                Filter::World::Orient(orientation),
                Filter::Screen::AntiAlias<W, H>()) {}

  /**
   * @brief Sizes the arenas, exposes the user params, and arms the timeline
   *        animations.
   * @details Arms a circling Möbius warp, a steady Y-axis spin, a periodic
   *          palette wipe, and out-of-phase sine mutations driving the
   *          ring/line counts.
   */
  HS_FLASH_MEMBER void init() override {
    ArenaSplit{SCRATCH_A_BYTES, SCRATCH_B_BYTES}.configure();

    filters.init_storage(persistent_arena);
    baked_palette.bake(persistent_arena, palette);
    drawn_palette.bake(persistent_arena, palette);
    curve_directions = persistent_arena.allocate_n<CurveDirection>(CURVE_SIDES);
    curve_edges.bind(persistent_arena, CURVE_SIDES);
    for (int vertex = 0; vertex < CURVE_SIDES; ++vertex) {
      const float theta =
          (static_cast<float>(vertex) * 2.0f + 1.0f) * math::PI_F / CURVE_SIDES;
      curve_directions[vertex] = {cosf(theta), sinf(theta)};
      curve_edges.push_back(
          {static_cast<uint16_t>(vertex),
           static_cast<uint16_t>((vertex + 1) % CURVE_SIDES)});
    }

    register_described_params<&MobiusRings::parameter_fields>(params);

    timeline.add(0, Animation::MobiusWarpCircular(warp_controls, 1.0f, 160))
        .add(0,
             Animation::Rotation<W>(orientation, math::Y_AXIS, 2 * math::PI_F,
                                    400, math::ease_linear, {.repeat = true}))
        .add(0, Animation::PeriodicTimer(WIPE_PERIOD,
                                         [this](Canvas &) { wipe_palette(); },
                                         {.repeat = true}))
        .add_pausable(
            0,
            Animation::Mutation(params.num_rings,
                                math::sin_wave(1.0f, 12.0f, 1.0f, 0.5f), 320,
                                math::ease_linear, {.repeat = true}),
            &anims_paused)
        .add_pausable(
            0,
            Animation::Mutation(params.num_lines,
                                math::sin_wave(1.0f, 12.0f, 1.0f, 0.0f), 320,
                                math::ease_linear, {.repeat = true}),
            &anims_paused);
  }

  /**
   * @brief Advances the phase and draws one frame of rings and longitudes.
   * @details Advances the warp interval, then recomputes the holes'
   *          counter-rotation before drawing.
   */
  void draw_frame() override {
    Canvas canvas(*this);
    {
      HS_PROFILE(mr_timeline_step);
      timeline.step(canvas);
    }
    warp.advance();

    bool palette_moves;
    {
      HS_PROFILE(mr_wipe_rebake);
      palette_moves = wipe.step(baked_palette, palette, drawn_palette,
                                !Spacetime::flat_surface());
    }

    // Integer modulo before the float cast: a float frame counter would lose
    // integer precision past 2^24.
    float phase = static_cast<float>(timeline.frame() % SCROLL_PERIOD) /
                  static_cast<float>(SCROLL_PERIOD);

    const math::MobiusParams &end_warp = warp.end();
    const math::Quaternion q =
        counter_rotation(math::mobius_transform(math::Y_AXIS, end_warp) +
                         math::mobius_transform(-math::Y_AXIS, end_warp));
    const Render::PlacedMobius placed = placed_warp(end_warp, q);

    filters.template get<NorthHole>().set_origin(
        placed.to_display(math::Y_AXIS));
    filters.template get<SouthHole>().set_origin(
        placed.to_display(-math::Y_AXIS));

    const Endpoint end{q, phase, params.alpha, params.num_rings,
                       params.num_lines};
    const Endpoint start = history.start(end);
    history.capture(end);
    HS_PROFILE(mr_draw_grid);
    if (!Spacetime::flat_surface()) {
      draw_timed_grid(canvas, start, end, palette_moves);
      return;
    }

    draw_axis_rings(canvas, math::Y_AXIS, params.num_rings, phase, placed);
    draw_longitudes(canvas, params.num_lines, phase, placed);
  }

private:
  friend struct ::hs_test::effects_tests::MobiusRingsWhiteBox;

  static constexpr int CURVE_SIDES = W / 4;
  struct CurveDirection {
    float cosine;
    float sine;
  };

  // Scratch A: one curve's fragment buffer plus rasterize's sub-step cache.
  static constexpr size_t SCRATCH_A_BYTES = 8 * 1024;
  static_assert(SCRATCH_A_BYTES >= (CURVE_SIDES + 2) * sizeof(Fragment) +
                                       Plot::rasterize_scratch_a_bytes<W>(),
                "scratch arena A must fit a curve's fragment buffer and "
                "rasterize's sub-step cache at once");
  /// Vertex captures and column-time pole origins.
  static constexpr size_t SCRATCH_B_BYTES = 24 * 1024;
  static constexpr size_t FOOTPRINT_BYTES =
      Filter::World::Orient::storage_bytes(W) +
      2 * BakedPalette::required_arena_bytes() +
      CURVE_SIDES * sizeof(CurveDirection) + alignof(CurveDirection) +
      CURVE_SIDES * sizeof(Plot::Mesh::Edge) + alignof(Plot::Mesh::Edge);
  static_assert(
      FOOTPRINT_BYTES <=
          ArenaSplit{SCRATCH_A_BYTES, SCRATCH_B_BYTES}.device_persistent(),
      "MobiusRings persistent footprint exceeds its device partition");

  static constexpr float CONFORMAL_LOG_MIN = -2.5f;
  static constexpr float CONFORMAL_LOG_MAX = 2.5f;
  static constexpr float CONFORMAL_LOG_RANGE =
      CONFORMAL_LOG_MAX - CONFORMAL_LOG_MIN;
  static constexpr int SCROLL_PERIOD =
      120; /**< Frames per full grid-scroll cycle. */

  /**
   * @brief Counter-rotation swinging the transformed-pole midpoint back onto +Z.
   * @param mid Sum of the two Möbius-transformed poles.
   * @return Rotation mapping the normalized midpoint to +Z, or identity when the
   *         two poles cancel (mid ~ 0 at the strip singularity).
   */
  static math::Quaternion counter_rotation(math::Vector mid) {
    if (mid.length() > 0.001f) {
      mid.normalize();
      return math::make_rotation(mid, math::Z_AXIS);
    }
    return math::Quaternion();
  }

  /**
   * @brief The warp followed by a counter-rotation, prepared as one map.
   * @param map Warp coefficients.
   * @param rotation Counter-rotation applied after the warp.
   * @return The composed Möbius map with its inverse.
   */
  static Render::PlacedMobius placed_warp(const math::MobiusParams &map,
                                          const math::Quaternion &rotation) {
    return Render::PlacedMobius(
        math::mobius_compose(Render::PlacedRotation{rotation}.mobius(), map));
  }

  /**
   * @brief The frame's warp and counter-rotation prepared at a frame fraction.
   * @param rotation Frame counter-rotation interpolation.
   * @param t Frame fraction in [0, 1].
   * @return placed_warp() of the warp interval and the counter-rotation at
   *         @p t.
   */
  HS_LATE_FLASH_MEMBER Render::PlacedMobius
  placed_at(const Spacetime::TemporalRotation &rotation, float t) const {
    return placed_warp(warp.params_at(t), rotation.sample(t));
  }

  /** @brief Maps a conformal ring coordinate to its polar angle.
   * @param coordinate Position in the conformal log range.
   * @return Polar angle in radians. */
  HS_HOT_INLINE static float ring_polar(float coordinate) {
    return 2.0f *
           atanf(expf(-CONFORMAL_LOG_MIN - coordinate * CONFORMAL_LOG_RANGE));
  }

  /**
   * @brief Maps a longitude height to its scrolled conformal-radius palette
   *        coordinate.
   * @param y Longitude height along the pole axis, in [-1, 1].
   * @param phase Scroll offset subtracted from the coordinate.
   * @return Palette coordinate in [0, 1]; the poles y = +/-1 saturate to 1.0
   *         before the singular conformal radius R = sqrt((1+y)/(1-y)) is
   *         formed.
   */
  static float conformal_coord(float y, float phase) {
    constexpr float POLE_EPS = 1e-6f;
    if (1.0f - fabsf(y) < POLE_EPS)
      return 1.0f;
    float log_r = 0.5f * logf((1.0f + y) / (1.0f - y));
    float t = (log_r - CONFORMAL_LOG_MIN) / CONFORMAL_LOG_RANGE;
    return math::wrap(t - phase, 1.0f);
  }

  /**
   * @brief Generates a fresh palette and schedules a WIPE_FRAMES cross-fade
   *        into it.
   */
  HS_FLASH_MEMBER void wipe_palette() {
    wipe.arm(palette,
             GenerativePalette{EffectPaletteRecipes::mobius_rings(
                                   PaletteRecipes::random_base_turns())}
                 .snapshot(),
             WIPE_FRAMES);
    timeline.add(0, Animation::ColorWipe(palette, wipe.start, wipe.target,
                                         WIPE_FRAMES, math::ease_linear));
  }

  static_assert(CURVE_SIDES * sizeof(math::Vector) + alignof(math::Vector) +
                        Plot::Mesh::column_scratch_a_bytes() <=
                    SCRATCH_A_BYTES,
                "MobiusRings temporal edge staging exceeds scratch_a");
  static_assert((W / 2 + 1) * (sizeof(NorthHole) + sizeof(SouthHole)) +
                        alignof(NorthHole) + alignof(SouthHole) +
                        Plot::Mesh::column_scratch_b_bytes(CURVE_SIDES) <=
                    SCRATCH_B_BYTES,
                "MobiusRings temporal poles and paths exceed scratch_b");

  /**
   * @brief A single Möbius-warped curve to draw.
   * @details Holds the spherical-polygon basis and the sampling radius for a
   *          given ring/line index.
   */
  struct Curve {
    math::Basis basis; /**< Orthonormal basis of the spherical polygon. */
    float radius; /**< Angular radius as a fraction of a hemisphere, in [0, 2];
                     1 is a great circle. */
  };

  /**
   * @brief Shared body for both grid passes: samples, warps, and rasterizes
   *        ceil(num) curves.
   * @tparam CurveFn Callable (int i) -> Curve yielding the {basis, radius}.
   * @tparam ShaderFn Callable (int i, float opacity) -> fragment shader
   *         (const Vector&, Fragment&).
   * @param canvas Render target for this frame.
   * @param num Fractional curve count; ceil(num) curves are drawn.
   * @param placed Warp and counter-rotation at the frame end.
   * @param curve_fn Supplies the {basis, radius} for curve i.
   * @param make_shader Builds curve i's fragment shader, once per curve.
   * @details Each curve is sampled as a spherical polygon, mapped through
   *          @p placed, then rasterized.
   */
  template <typename CurveFn, typename ShaderFn>
  void draw_curves(Canvas &canvas, float num,
                   const Render::PlacedMobius &placed, CurveFn curve_fn,
                   ShaderFn make_shader) {
    int count = static_cast<int>(std::ceil(num));
    for (int i = 0; i < count; ++i) {
      ScratchScope frag_guard(scratch_arena_a);
      Curve curve = curve_fn(i);

      Fragments fragments;
      // Polygon::sample emits CURVE_SIDES + 1 points (one closing overlap).
      fragments.bind(scratch_arena_a, CURVE_SIDES + 2);
      Plot::Polygon<Plot::GeodesicProjection>::sample(
          fragments, Render::Polygon(curve.basis, curve.radius, CURVE_SIDES));

      // Warp the sampled points in place; v0 carries the polyline parameter and
      // the sampler's arc-length/index registers are unused here.
      size_t n = fragments.size();
      for (size_t k = 0; k < n; ++k) {
        Fragment &f = fragments[k];
        f.pos = placed.to_display(f.pos);
        f.v1 = 0.0f;
        f.v2 = 0.0f;
      }

      float opacity = hs::clamp(num - static_cast<float>(i), 0.0f, 1.0f);

      auto fragment_shader = make_shader(i, opacity);

      // Polygon::sample closes the ring with an overlap vertex, so the seam
      // pixel belongs to the opening segment.
      Plot::rasterize<W, H>(filters, canvas, fragments, fragment_shader,
                            {.omit_end = true});
    }
  }

  /**
   * @brief Draws num latitude rings around normal.
   * @param canvas Render target for this frame.
   * @param normal Axis the rings encircle, a unit vector.
   * @param num Fractional ring count; ceil(num) rings are drawn.
   * @param phase Scroll offset in [0, 1) advancing the ring radii.
   * @param placed Warp and counter-rotation at the frame end.
   * @details Each ring's radius spans the shared conformal log range and is
   *          scrolled by phase, mapped through an atan so spacing matches the
   *          stereographic projection.
   */
  void draw_axis_rings(Canvas &canvas, const math::Vector &normal, float num,
                       float phase, const Render::PlacedMobius &placed) {
    const math::Basis ring_basis = math::make_basis(math::Quaternion(), normal);

    draw_curves(
        canvas, num, placed,
        [&](int i) -> Curve {
          float t = math::wrap((static_cast<float>(i) / num) + phase, 1.0f);
          float radius = ring_polar(t) / (math::PI_F / 2.0f);
          return {ring_basis, radius};
        },
        [&](int i, float opacity) {
          Color4 c = baked_palette.get(static_cast<float>(i) / num);
          c.alpha *= opacity * params.alpha;
          return
              [c](const math::Vector &, Fragment &f_val) { f_val.color = c; };
        });
  }

  /**
   * @brief Draws num longitude lines (great circles through the poles).
   * @param canvas Render target for this frame.
   * @param num Fractional line count; ceil(num) lines are drawn.
   * @param phase Scroll offset in [0, 1) advancing the hue gradient.
   * @param placed Warp and counter-rotation at the frame end.
   * @details The color comes from the conformal radius of the source great
   *          circle's parameter, so the hue gradient is anchored to the pre-warp
   *          curve and scrolls with phase.
   */
  void draw_longitudes(Canvas &canvas, float num, float phase,
                       const Render::PlacedMobius &placed) {
    draw_curves(
        canvas, num, placed,
        [&](int i) -> Curve {
          float theta = (static_cast<float>(i) / num) * math::PI_F;
          math::Vector normal(cosf(theta), 0.0f, -sinf(theta));
          math::Vector v = normal;
          math::Vector w = math::Y_AXIS;
          math::Vector u = math::cross(v, w);
          return {math::Basis{u, v, w}, 1.0f};
        },
        [&](int, float opacity) {
          const float alpha = opacity * params.alpha;
          return [this, phase, alpha](const math::Vector &, Fragment &f_val) {
            float y = math::fast_sinf((f_val.v0 + 0.5f / CURVE_SIDES) * 2.0f *
                                      math::PI_F);
            Color4 c = baked_palette.get(conformal_coord(y, phase));
            c.alpha *= alpha;
            f_val.color = c;
          };
        });
  }

  /** @brief Retained counter-rotation, colour and grid-density endpoint. */
  struct Endpoint {
    math::Quaternion rotation; ///< Counter-rotation.
    float phase = 0.0f;        ///< Palette scroll in turns.
    float alpha = 0.0f;        ///< Overall opacity.
    float rings = 0.0f;        ///< Latitude count.
    float lines = 0.0f;        ///< Longitude count.

    /** @brief Selects the grid density.
     * @param axis Zero for rings, one for meridians.
     * @return Fractional curve count. */
    float curve_count(int axis) const { return axis == 0 ? rings : lines; }
  };
  Spacetime::Retained<Endpoint> history; ///< Previous animation endpoint.

  /** @brief Prepares each column's warped pole-hole filters.
   * @tparam Maps Warp and counter-rotation cache by frame fraction.
   * @param maps Placed maps by frame fraction.
   * @param north,south Receives per-column pole-hole filters.
   */
  template <typename Maps>
  HS_O3_FN HS_HOT_INLINE void prepare_grid_holes(Maps &maps, NorthHole *north,
                                                 SouthHole *south) {
    for (int c = 0; c <= W / 2; ++c) {
      const auto &placed = maps.at(static_cast<float>(c) / (W / 2));
      std::construct_at(&north[c], filters.template get<NorthHole>());
      std::construct_at(&south[c], filters.template get<SouthHole>());
      north[c].set_origin(placed.to_display(math::Y_AXIS));
      south[c].set_origin(placed.to_display(-math::Y_AXIS));
    }
  }

  /** @brief Frame motion shared by the grid curves. */
  struct GridMotion {
    Spacetime::PathBound bound; ///< Warp and rotation derivative bounds.
    float shift;                ///< Warp translation distance.
    float reach;                ///< Maximum endpoint translation magnitude.
    float motion;               ///< Warp and rotation displacement bound.
    float phase_delta;          ///< Wrapped palette phase advance.
    /// Whether colour crosses from `drawn_palette` to `baked_palette`.
    bool palette_moves;
  };

  /** @brief Draws one grid curve, splitting a wrapped phase at its seam.
   * @tparam Maps Warp and counter-rotation cache by frame fraction.
   * @param canvas Render target.
   * @param start,end Retained animation endpoints.
   * @param maps Placed maps by frame fraction.
   * @param grid Frame motion.
   * @param north,south Per-column pole-hole filters.
   * @param axis Ring or meridian grid axis.
   * @param i Curve index.
   */
  template <typename Maps>
  HS_O3_FN HS_HOT_INLINE void
  draw_timed_grid_curve(Canvas &canvas, const Endpoint &start,
                        const Endpoint &end, Maps &maps, const GridMotion &grid,
                        NorthHole *north, SouthHole *south, int axis, int i) {
    const float first_num = start.curve_count(axis);
    const float num = end.curve_count(axis);
    auto &sink = filters.template after<SouthHole>();
    const bool had_curve = i < ceilf(first_num);
    const bool has_curve = i < ceilf(num);
    float first_index = static_cast<float>(i) / fmaxf(first_num, 1e-6f);
    float last_index = static_cast<float>(i) / fmaxf(num, 1e-6f);
    float wrap_first =
        axis == 0 ? math::wrap(first_index + start.phase, 1.0f) : first_index;
    float wrap_last =
        axis == 0 ? math::wrap(last_index + end.phase, 1.0f) : last_index;
    if (!had_curve) {
      wrap_first = wrap_last;
      first_index = last_index;
    }
    if (!has_curve) {
      wrap_last = wrap_first;
      last_index = first_index;
    }
    const bool wraps = axis == 0 && fabsf(wrap_last - wrap_first) > 0.5f;
    if (wraps)
      wrap_last = math::nearest_copy(wrap_last, wrap_first, 1.0f);
    for (int part = 0; part < (wraps ? 2 : 1); ++part) {
      ScratchScope curve_scope(scratch_arena_a);
      const float offset = part == 0                ? 0.0f
                           : wrap_last > wrap_first ? -1.0f
                                                    : 1.0f;
      const float first = wrap_first + offset;
      const float last = wrap_last + offset;
      const float source_rate =
          (last - first) * (axis == 0 ? CONFORMAL_LOG_RANGE : math::PI_F);
      const auto source_path = Spacetime::PathBound::warped_great_circle(
          source_rate, grid.shift, grid.reach);
      const float curve_displacement =
          grid.motion + fabsf(source_rate) * (2.0f + grid.reach * grid.reach);
      const Spacetime::PathBound curve_bound{
          grid.bound.second + 2.0f * source_path.second,
          grid.bound.third + 4.0f * source_path.third +
              curve_displacement * curve_displacement * curve_displacement};
      auto ring_basis = math::make_basis(math::Quaternion(), math::Y_AXIS);
      if (axis == 0 && CONFORMAL_LOG_MIN + last * CONFORMAL_LOG_RANGE < 0.0f)
        ring_basis.u = -ring_basis.u;
      struct SourceCircle {
        math::Vector center;
        math::Vector cosine_axis;
        math::Vector sine_axis;
        float radius;
      };
      Render::FractionCache circles([&](float t) HS_HOT_INLINE {
        const float coordinate = hs::lerp(first, last, t);
        if (axis == 0) {
          const float radius = ring_polar(coordinate);
          return SourceCircle{ring_basis.v * cosf(radius), ring_basis.u,
                              ring_basis.w, sinf(radius)};
        }
        const float angle = coordinate * math::PI_F;
        const math::Vector normal(cosf(angle), 0.0f, -sinf(angle));
        return SourceCircle{{0.0f, 0.0f, 0.0f},
                            math::cross(normal, math::Y_AXIS),
                            math::Y_AXIS,
                            1.0f};
      });
      auto evaluate = [&](size_t vertex, float t) HS_HOT_INLINE {
        const auto &circle = circles.at(t);
        const auto direction = curve_directions[vertex];
        const auto source =
            circle.center + (circle.cosine_axis * direction.cosine +
                             circle.sine_axis * direction.sine) *
                                circle.radius;
        return maps.at(t).to_display(source.normalized());
      };
      auto *vertices = scratch_arena_a.allocate_n<math::Vector>(CURVE_SIDES);
      for (int k = 0; k < CURVE_SIDES; ++k)
        vertices[k] = evaluate(k, 1.0f);
      const float opacity = hs::clamp(num - static_cast<float>(i), 0.0f, 1.0f);
      const float first_opacity =
          hs::clamp(first_num - static_cast<float>(i), 0.0f, 1.0f);
      auto shader = [&](const math::Vector &v, Fragment &f,
                        float t) HS_HOT_INLINE {
        const float source_coordinate = hs::lerp(first, last, t);
        if (axis == 0 &&
            (source_coordinate < 0.0f || source_coordinate >= 1.0f)) {
          f.color.alpha = 0.0f;
          return;
        }
        const float phase = start.phase + grid.phase_delta * t;
        const float coordinate =
            axis == 0
                ? hs::lerp(first_index, last_index, t)
                : conformal_coord(math::fast_sinf(((f.v2 + f.v0) / CURVE_SIDES +
                                                   0.5f / CURVE_SIDES) *
                                                  2.0f * math::PI_F),
                                  phase);
        f.color = baked_palette.get(coordinate);
        if (grid.palette_moves)
          f.color = drawn_palette.get(coordinate).lerp(f.color, t);
        f.color.alpha *= hs::lerp(first_opacity, opacity, t) *
                         hs::lerp(start.alpha, end.alpha, t);
        const int column =
            std::clamp(static_cast<int>(t * (W / 2) + 0.5f), 0, W / 2);
        auto &north_hole = north[column];
        auto &south_hole = south[column];
        float alpha = 0.0f;
        north_hole.plot(v, f.color.color, f.age, f.color.alpha,
                        [&](const math::Vector &p, const Pixel &color,
                            float age, float a) HS_HOT_INLINE {
                          south_hole.plot(p, color, age, a,
                                          [&](const math::Vector &,
                                              const Pixel &, float, float a2)
                                              HS_HOT_INLINE { alpha = a2; });
                        });
        f.color.alpha = alpha;
      };
      const Plot::GeometryCallback geometry{.evaluate = evaluate,
                                            .path = curve_bound,
                                            .chained = true,
                                            .rigid_lattice = true};
      Plot::Mesh::draw_column_edges<W, H>(
          sink, canvas, Plot::Mesh::VertexSpan{{vertices, CURVE_SIDES}},
          curve_edges, shader, geometry, curve_displacement);
    }
  }

  /** @brief Draws the warped grid through column-time vertex captures.
   * @param canvas Destination frame.
   * @param start,end Retained animation endpoints.
   * @param palette_moves Whether the palette LUT changed since the last frame;
   *        each column then shades at its sweep time between `drawn_palette`
   *        and the current LUT. */
  HS_HOT_FLASH_MEMBER void draw_timed_grid(Canvas &canvas,
                                           const Endpoint &start,
                                           const Endpoint &end,
                                           bool palette_moves) {
    ScratchScope frame_scope(scratch_arena_b);
    auto *north = scratch_arena_b.allocate_n<NorthHole>(W / 2 + 1);
    auto *south = scratch_arena_b.allocate_n<SouthHole>(W / 2 + 1);
    const Spacetime::TemporalRotation rotation(start.rotation, end.rotation);
    Render::FractionCache maps([&](float t) { return placed_at(rotation, t); });
    prepare_grid_holes(maps, north, south);
    const auto [shift, reach] = warp.translation_bound();
    const float turn =
        Spacetime::rotation_angle(end.rotation * start.rotation.conjugate());
    const auto warp_path =
        Spacetime::PathBound::warped_great_circle(0, shift, reach);
    const float motion = turn + 2.0f * shift;
    const Spacetime::PathBound bound{
        warp_path.second + turn * turn + 4.0f * turn * shift,
        warp_path.third + motion * motion * motion +
            3.0f * turn * warp_path.second};
    const GridMotion grid{.bound = bound,
                          .shift = shift,
                          .reach = reach,
                          .motion = motion,
                          .phase_delta =
                              std::remainder(end.phase - start.phase, 1.0f),
                          .palette_moves = palette_moves};
    for (int axis = 0; axis < 2; ++axis) {
      const int count = static_cast<int>(
          ceilf(fmaxf(start.curve_count(axis), end.curve_count(axis))));
      for (int i = 0; i < count; ++i) {
        draw_timed_grid_curve(canvas, start, end, maps, grid, north, south,
                              axis, i);
      }
    }
  }

  static constexpr int WIPE_FRAMES =
      60; /**< Palette cross-fade duration, in frames. */
  static constexpr int WIPE_PERIOD =
      120; /**< Frames between palette rollovers. */
  static_assert(WIPE_PERIOD > WIPE_FRAMES,
                "MobiusRings: a rollover firing mid-wipe would clobber the "
                "snapshots the live ColorWipe still references");

  GenerativePalette palette; /**< Currently displayed palette. */
  PaletteWipe wipe;          /**< Cross-fade state of the palette rollover. */
  BakedPaletteStorage
      baked_palette; /**< LUT-baked copy of `palette` the shaders sample. */
  BakedPaletteStorage drawn_palette; /**< The LUT the previous frame drew,
                                        while a wipe rebakes `baked_palette`. */
  CurveDirection *curve_directions =
      nullptr;                               ///< Timed-curve vertex directions.
  ArenaVector<Plot::Mesh::Edge> curve_edges; ///< Closed timed-curve topology.
  /**
   * @brief User-tunable parameters.
   * @details num_rings/num_lines are animated counts driven by the Mutation
   *          timelines; alpha is the overall opacity multiplier. Declared before
   *          `timeline` so the counts outlive the Mutations that point here.
   */
  struct Params {
    /** Animated latitude-ring count; defaults to the ring Mutation's opening
     * sample. */
    float num_rings = 12.0f;
    /** Animated longitude-line count; defaults to the line Mutation's opening
     * sample. */
    float num_lines = 1.0f;
    float alpha = 0.2f; /**< Overall opacity multiplier in [0, 1]. */
  } params;

  /** @brief GUI parameter descriptions, in registration order.
   *  @return Tuple of `Control::Field` descriptors, one per parameter. */
  static constexpr auto parameter_fields() {
    return std::tuple{
        Control::Field<Params, float>{
            .id = "num_rings",
            .member = &Params::num_rings,
            .name = "Rings",
            .spec = {.min = 0.0f, .max = 20.0f, .animated = true}},
        Control::Field<Params, float>{
            .id = "num_lines",
            .member = &Params::num_lines,
            .name = "Lines",
            .spec = {.min = 0.0f, .max = 20.0f, .animated = true}},
        Control::Field<Params, float>{.id = "alpha",
                                      .member = &Params::alpha,
                                      .name = "Alpha",
                                      .spec = {.min = 0.0f, .max = 1.0f}}};
  }

  /**
   * @brief Spinning render orientation.
   * @details Declared before `timeline` so it outlives the Rotation that points
   * here, which ~Timeline clears on teardown.
   */
  math::Orientation<> orientation;
  /** @brief Warp coefficients the circling warp animates; declared before
   *  `timeline` so they outlive the animation that points here. */
  math::MobiusParams warp_controls;
  Render::MobiusPlacement warp{warp_controls}; ///< Frame warp interval.
  Timeline timeline; /**< Drives warp, spin, palette wipe, and mutations. */

  /** @brief Render filter pipeline: two hole fades, orientation, anti-alias. */
  Pipeline<W, H, NorthHole, SouthHole, Filter::World::Orient,
           Filter::Screen::AntiAlias<W, H>>
      filters;
};
