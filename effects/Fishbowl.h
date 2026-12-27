/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * LICENSE: ALL RIGHTS RESERVED. No redistribution or use without explicit
 * permission.
 */
#pragma once

/**
 * @file Fishbowl.h
 * @brief Undulating string of orientation trails drawn as an anti-aliased
 *        multiline.
 */

#include "core/math/scalar_kernels.h"
#include "core/platform/effect_identity.h"
#include "core/animation/orientation.h"
#include "core/engine/engine.h"
#include "core/control/choreography.h"
#include <algorithm>
#include <array>
#include <string_view>

namespace hs_test {
namespace effects_tests {
struct FishbowlWhiteBox;
} // namespace effects_tests
} // namespace hs_test

/** @brief Live-tunable parameters exposed as sliders. */
struct FishbowlParams {
  float alpha;             /**< Overall trail opacity in [0, 1]. */
  int cycle_duration;      /**< Motion cycle duration in frames. */
  float speed;             /**< Noise field evolution speed. */
  float jitter_amp;        /**< Noise displacement amplitude. */
  float noise_freq;        /**< Noise spatial frequency. */
  float scale_factor;      /**< Palette coordinate scale factor. */
  float cycle_speed;       /**< Palette cycle phase advance per step. */
  float duty_cycle = 0.5f; /**< Lit fraction of each palette cycle. */
};

/**
 * @brief Undulating string of orientation trails drawn as an anti-aliased
 *        multiline colored by trail position.
 * @tparam W Canvas width in pixels.
 * @tparam H Canvas height in pixels.
 * @details A single node random-walks and follows a Lissajous path while a
 *          noise transformer warps its trail each frame.
 */
template <int W, int H>
class Fishbowl : public ChoreographedEffect<Fishbowl<W, H>, FishbowlParams> {
  using Choreography = ChoreographedEffect<Fishbowl<W, H>, FishbowlParams>;
  friend Choreography;
  using Choreography::params;
  using Choreography::timeline;
  using Choreography::begin_choreography;
  using Choreography::step_choreography;

public:
  /// Machine/display identity and compatibility keys.
  static constexpr hs::EffectIdentity EFFECT_IDENTITY =
      hs::effect_identities::Fishbowl::VALUE;
  /// Canonical machine ID.
  static constexpr std::string_view EFFECT_ID = EFFECT_IDENTITY.machine_id;

  using Params = FishbowlParams; ///< Live parameter set.
  /// Preset change snaps.
  static constexpr Segue::Preset::Snap DEPARTURE{};
  /// Snapshot schema version; changes with the `Params` layout.
  static constexpr uint32_t PARAMETER_SCHEMA_VERSION = 2;
  /// Bookkeeping only; the single preset never advances.
  static constexpr uint16_t PRESET_DWELL_FRAMES = 1;
  static constexpr float ALPHA_MIN = 0.0f, ALPHA_MAX = 1.0f;
  /** @var ALPHA_MIN
   *  @brief Lower bound of `FishbowlParams::alpha`. */
  /** @var ALPHA_MAX
   *  @brief Upper bound of `FishbowlParams::alpha`. */
  static constexpr int CYCLE_DURATION_MIN = 10, CYCLE_DURATION_MAX = 200;
  /** @var CYCLE_DURATION_MIN
   *  @brief Lower bound of `FishbowlParams::cycle_duration`, in frames. */
  /** @var CYCLE_DURATION_MAX
   *  @brief Upper bound of `FishbowlParams::cycle_duration`, in frames. */
  static constexpr float SPEED_MIN = 0.0f, SPEED_MAX = 5.0f;
  /** @var SPEED_MIN
   *  @brief Lower bound of `FishbowlParams::speed`. */
  /** @var SPEED_MAX
   *  @brief Upper bound of `FishbowlParams::speed`. */
  static constexpr float JITTER_AMP_MIN = 0.0f, JITTER_AMP_MAX = 10.0f;
  /** @var JITTER_AMP_MIN
   *  @brief Lower bound of `FishbowlParams::jitter_amp`. */
  /** @var JITTER_AMP_MAX
   *  @brief Upper bound of `FishbowlParams::jitter_amp`. */
  static constexpr float NOISE_FREQ_MIN = 0.01f, NOISE_FREQ_MAX = 10.0f;
  /** @var NOISE_FREQ_MIN
   *  @brief Lower bound of `FishbowlParams::noise_freq`. */
  /** @var NOISE_FREQ_MAX
   *  @brief Upper bound of `FishbowlParams::noise_freq`. */
  static constexpr float SCALE_FACTOR_MIN = 1.0f, SCALE_FACTOR_MAX = 500.0f;
  /** @var SCALE_FACTOR_MIN
   *  @brief Lower bound of `FishbowlParams::scale_factor`. */
  /** @var SCALE_FACTOR_MAX
   *  @brief Upper bound of `FishbowlParams::scale_factor`. */
  static constexpr float CYCLE_SPEED_MIN = 0.0f, CYCLE_SPEED_MAX = 1.0f;
  /** @var CYCLE_SPEED_MIN
   *  @brief Lower bound of `FishbowlParams::cycle_speed`. */
  /** @var CYCLE_SPEED_MAX
   *  @brief Upper bound of `FishbowlParams::cycle_speed`. */
  static constexpr float DUTY_CYCLE_MIN = 0.0f, DUTY_CYCLE_MAX = 1.0f;
  /** @var DUTY_CYCLE_MIN
   *  @brief Lower bound of `FishbowlParams::duty_cycle`. */
  /** @var DUTY_CYCLE_MAX
   *  @brief Upper bound of `FishbowlParams::duty_cycle`. */
  /** @brief Shared registration, validation and interpolation descriptions.
   *  @return Tuple of `Control::Field` descriptors, one per parameter. */
  static constexpr auto parameter_fields() {
    return std::tuple{
        Control::Field<Params, float>{
            .id = "alpha",
            .member = &Params::alpha,
            .name = "Alpha",
            .spec = {.min = ALPHA_MIN, .max = ALPHA_MAX}},
        Control::Field<Params, int>{
            .id = "cycle_duration",
            .member = &Params::cycle_duration,
            .name = "Cycle Dur",
            .spec = {.min = CYCLE_DURATION_MIN, .max = CYCLE_DURATION_MAX}},
        Control::Field<Params, float>{
            .id = "speed",
            .member = &Params::speed,
            .name = "Speed",
            .spec = {.min = SPEED_MIN, .max = SPEED_MAX}},
        Control::Field<Params, float>{
            .id = "jitter_amp",
            .member = &Params::jitter_amp,
            .name = "Jitter Amp",
            .spec = {.min = JITTER_AMP_MIN, .max = JITTER_AMP_MAX}},
        Control::Field<Params, float>{
            .id = "noise_freq",
            .member = &Params::noise_freq,
            .name = "Noise Scale",
            .spec = {.min = NOISE_FREQ_MIN, .max = NOISE_FREQ_MAX}},
        Control::Field<Params, float>{
            .id = "scale_factor",
            .member = &Params::scale_factor,
            .name = "Scale Factor",
            .spec = {.min = SCALE_FACTOR_MIN, .max = SCALE_FACTOR_MAX}},
        Control::Field<Params, float>{
            .id = "cycle_speed",
            .member = &Params::cycle_speed,
            .name = "Cycle Speed",
            .spec = {.min = CYCLE_SPEED_MIN, .max = CYCLE_SPEED_MAX}},
        Control::Field<Params, float>{
            .id = "duty_cycle",
            .member = &Params::duty_cycle,
            .name = "Duty Cycle",
            .spec = {.min = DUTY_CYCLE_MIN, .max = DUTY_CYCLE_MAX}}};
  }

  /// Preset identities, indexed by preset number.
  static constexpr std::array<std::string_view, 1> PRESET_IDS{"fire-trail"};
  /// Past orientations retained in the trail.
  static constexpr int TRAIL_LENGTH = Animation::TRAIL_HISTORY_LENGTH;
  /// Interpolation slots per recorded orientation.
  static constexpr int ORIENTATION_SUBSTEPS =
      Animation::TRAIL_ORIENTATION_SUBSTEPS;
  /// Capacity of the per-frame trail vertex buffer.
  static constexpr int MAX_FRAGMENTS = 2 * TRAIL_LENGTH * ORIENTATION_SUBSTEPS;

  /** @brief Compact multiline control point carrying its palette coordinate. */
  struct TrailVertex {
    math::Vector pos; ///< Unit-sphere position.
    float palette_t;  ///< Fill-scaled palette coordinate.

    /**
     * @brief Fragment at `pos` with `palette_t` in v3.
     * @return The converted fragment.
     */
    operator Fragment() const {
      Fragment fragment;
      fragment.pos = pos;
      fragment.v3 = palette_t;
      return fragment;
    }
  };

  /** @brief The single animated body: orientation, trail, base direction. */
  using Node = Animation::TrailBody<TRAIL_LENGTH, ORIENTATION_SUBSTEPS>;

  /**
   * @brief Constructs the effect and its members.
   * @details The path seeds to +Y until init() installs the Lissajous curve.
   */
  HS_FLASH_MEMBER Fishbowl()
      : Choreography(W, H,
                     pipeline_config<decltype(filters)>({.strobe = true})),
        filters(Filter::Screen::AntiAlias<W, H>()),
        path([](float) { return math::Vector(0, 1, 0); }),
        fire_palette({{0.00f, CPixel{0x000000}},
                      {0.18f, CPixel{0x260000}},
                      {0.40f, CPixel{0xD01000}},
                      {0.62f, CPixel{0xFF7800}},
                      {0.78f, CPixel{0xFFE080}},
                      {0.84f, CPixel{0xFFF8E8}},
                      {1.00f, CPixel{0x000000}}}),
        noise_xform(timeline) {}

  /** @brief Trail vertices one column walk draws. */
  static constexpr size_t COLUMN_CHUNK_VERTICES = 256;
  /** @brief Most lattice points of a steady trail edge the point route plots
   *  in place of the column walk. */
  static constexpr int STEADY_POINTS = 4;
  /** @brief Screen steps, at least, between the trail vertices drawn. */
  static constexpr float DRAWN_SPACING = 1.0f;

  /// Peak still-trail scratch A demand in bytes for vertices, history indices,
  /// the Multiline fragment buffer and rasterize's sub-step cache.
  static constexpr size_t STILL_SCRATCH_A =
      MAX_FRAGMENTS * (sizeof(TrailVertex) + sizeof(uint16_t)) +
      (MAX_FRAGMENTS + 2) * sizeof(Fragment) +
      Plot::rasterize_scratch_a_bytes<W>() + 3 * alignof(Fragment);
  /// Peak timed-trail scratch A demand in bytes for vertices, history indices,
  /// frame-end positions, drawn vertex indices and one walk chunk.
  static constexpr size_t TIMED_SCRATCH_A =
      MAX_FRAGMENTS *
          (sizeof(TrailVertex) + 2 * sizeof(uint16_t) + sizeof(math::Vector)) +
      COLUMN_CHUNK_VERTICES *
          (sizeof(math::Vector) + sizeof(uint16_t) + sizeof(Plot::Mesh::Edge)) +
      Plot::Mesh::column_scratch_a_bytes() + 8 * alignof(math::Vector);
  /// Scratch arena A size, in bytes.
  static constexpr size_t SCRATCH_A_BYTES =
      (std::max(STILL_SCRATCH_A, TIMED_SCRATCH_A) + 15) / 16 * 16;
  /// Scratch arena B size, in bytes: the timed walk chunk's vertex paths.
  static constexpr size_t SCRATCH_B_BYTES =
      (Plot::Mesh::column_scratch_b_bytes(COLUMN_CHUNK_VERTICES) + 15) / 16 *
      16;

  // Persistent allocations: the noise transformer pool, the Node and the warp cache.
  /// Pool entry of the trail noise transformer.
  using NoiseEntity = typename NoiseTransformer<1>::Entity;
  /// Persistent arena demand, in bytes, alignment included.
  static constexpr size_t FOOTPRINT_BYTES =
      sizeof(Node) + alignof(Node) + sizeof(NoiseEntity) +
      alignof(NoiseEntity) + sizeof(int) + alignof(int) +
      MAX_FRAGMENTS * sizeof(math::Snorm3) + alignof(math::Snorm3);
  static_assert(
      FOOTPRINT_BYTES <=
          ArenaSplit{SCRATCH_A_BYTES, SCRATCH_B_BYTES}.device_persistent(),
      "Fishbowl persistent footprint exceeds its partition; "
      "retune TRAIL_LENGTH/ORIENTATION_SUBSTEPS or enlarge the split");

  /**
   * @brief Carves arenas, installs the Lissajous path and wires up the
   *        timeline.
   */
  HS_FLASH_MEMBER void init() override {
    begin_choreography();
    ArenaSplit{SCRATCH_A_BYTES, SCRATCH_B_BYTES}.configure();

    noise_xform.init_storage(persistent_arena);
    node = persistent_arena.make<Node>();
    warped_history = persistent_arena.allocate_n<math::Snorm3>(MAX_FRAGMENTS);

    static_palette.bind(&fire_palette, &scale_mod, &cycle_mod, &duty_mod);

    this->register_described_params();

    noise_xform.template_params.amplitude = params.jitter_amp;
    noise_xform.template_params.frequency = params.noise_freq;
    noise_xform.template_params.speed = params.speed;

    // m2 * domain = 5 * 2*PI: path.f(1) == path.f(0), so the curve closes.
    static constexpr math::LissajousParams PATH_CONFIG{12.0f, 5.0f, 0,
                                                       2 * math::PI_F};
    path.f = [](float t) {
      return math::lissajous(PATH_CONFIG.m1, PATH_CONFIG.m2, PATH_CONFIG.a,
                             t * PATH_CONFIG.domain);
    };

    auto *warp = noise_xform.spawn_pinned(0, -1);
    HS_CHECK(warp, "Fishbowl: pinned noise spawn must succeed");

    timeline.add(
        0, Animation::RandomWalk<W>(orientation, math::random_vector(), noise));
    motion = timeline.add_get(
        0,
        Animation::Motion<W, ORIENTATION_SUBSTEPS>(
            node->orientation, path, params.cycle_duration, {.repeat = true}),
        Timeline::Pin::PINNED);

    timeline.add(
        0, Animation::Driver(cycle_phase, &palette_speed, 1.0f).then([this] {
          palette_advance = palette_speed;
        }));

    last_cycle_duration = params.cycle_duration;
  }

  /**
   * @brief Advances and renders one frame of the effect.
   */
  HS_HOT_FLASH_MEMBER void draw_frame() override {
    Canvas canvas(*this);
    const bool was_full = node->trail.length() == TRAIL_LENGTH;
    palette_advance = 0.0f;
    palette_speed = palette_phase_speed(params.cycle_speed, params.scale_factor,
                                        node->trail.length());
    apply_if_changed(params.cycle_duration, last_cycle_duration,
                     [&](int cd) HS_HOT_INLINE {
                       if (motion)
                         motion->set_duration(cd);
                     });

    {
      HS_PROFILE(fish_timeline_step);
      step_choreography();
      timeline.step(canvas);
    }

    // prepare_frame() copies the template into each active entity.
    {
      HS_PROFILE(fish_noise_prepare);
      noise_xform.template_params.frequency = params.noise_freq;
      noise_xform.template_params.amplitude = params.jitter_amp;
      noise_xform.template_params.speed = params.speed;
      noise_xform.prepare_frame();
    }

    node->trail.record(node->orientation);
    if (was_full)
      history_head = (history_head + 1) % TRAIL_LENGTH;

    // Alpha below one slider LSB: skip drawing; the trail still records.
    if (params.alpha < MIN_VISIBLE_ALPHA) {
      history_ready = false;
      return;
    }

    render_trail(canvas, was_full, palette_advance);
  }

private:
  friend struct ::hs_test::effects_tests::FishbowlWhiteBox;
  /** @brief Builds adaptive trail vertices and their history indices.
   * @param vertices Receives adaptive trail samples.
   * @param history_indices Receives each sample's retained-history index.
   * @param fill_scale Trail palette-coordinate scale.
   * @return Number of active trail records.
   */
  HS_O3_FN HS_HOT_INLINE size_t
  build_trail_vertices(ArenaVector<TrailVertex> &vertices,
                       uint16_t *history_indices, float fill_scale) {
    size_t active = 0;
    {
      HS_PROFILE(fish_build_vertices);
      math::Quaternion previous_q;
      math::Vector previous_pos;
      float previous_t = 0.0f;
      bool have_previous = false;
      deep_tween_frames(node->trail, [&](size_t record, size_t first,
                                         const math::Quaternion *qs,
                                         const float *ts,
                                         int count) HS_HOT_INLINE {
        ++active;
        const auto &frame = node->trail.get(record);
        const size_t slot = (history_head + record) % TRAIL_LENGTH;
        if (first > 0)
          warped_history[slot * 2 * ORIENTATION_SUBSTEPS] =
              math::Snorm3::encode(warped_position(frame.get(0)));
        const bool newborn = record + 1 == node->trail.length();
        auto stage = [&](const math::Vector &pos, float t, size_t index,
                         const math::Quaternion &q) HS_HOT_INLINE {
          if (!history_ready || newborn) {
            const auto old =
                history_ready ? noise_transform(previous_pose.orient(
                                                    math::rotate(node->v, q)),
                                                previous_noise)
                              : pos;
            warped_history[index] = math::Snorm3::encode(old);
          }
          history_indices[vertices.size()] = static_cast<uint16_t>(index);
          vertices.push_back({pos, t * fill_scale});
        };
        for (int k = 0; k < count; ++k) {
          const auto &q = qs[k];
          const float t = ts[k];
          const size_t index =
              slot * 2 * ORIENTATION_SUBSTEPS + (first + k) * 2;
          const math::Vector pos = warped_position(q);
          if (have_previous) {
            const math::Quaternion mid_q = math::slerp(previous_q, q, 0.5f);
            const math::Vector mid_pos = warped_position(mid_q);
            if (needs_adaptive_midpoint(previous_pos, mid_pos, pos))
              stage(mid_pos, 0.5f * (previous_t + t), index - 1, mid_q);
            else
              warped_history[index - 1] = math::Snorm3::encode(mid_pos);
          }
          stage(pos, t, index, q);
          previous_q = q;
          previous_pos = pos;
          previous_t = t;
          have_previous = true;
        }
      });
    }

    return active;
  }

  /** @brief Retains current endpoints and returns the trail's motion bound.
   * @param vertices Current samples; receives frame-start positions.
   * @param history_indices Retained-history index for each sample.
   * @return Maximum endpoint angular displacement, radians.
   */
  HS_O3_FN HS_HOT_INLINE float
  retain_trail_endpoints(ArenaVector<TrailVertex> &vertices,
                         const uint16_t *history_indices) {
    float bound = 0.0f;
    for (size_t i = 0; i < vertices.size(); ++i) {
      const auto current = vertices[i].pos;
      const size_t index = history_indices[i];
      vertices[i].pos = warped_history[index].decode();
      bound = fmaxf(bound, math::angle_between(vertices[i].pos, current));
      warped_history[index] = math::Snorm3::encode(current);
    }
    return bound;
  }

  /** @brief Renders the recorded trail and retains its warped endpoints.
   * @param canvas Target frame.
   * @param was_full Whether recording evicted the oldest frame.
   * @param phase_delta Unwrapped palette phase advance for this frame. */
  HS_HOT_FLASH_MEMBER void render_trail(Canvas &canvas, bool was_full,
                                        float phase_delta) {
    ScratchScope scratch_a_guard(scratch_arena_a);
    ArenaVector<TrailVertex> vertices(scratch_arena_a, MAX_FRAGMENTS);
    auto *history_indices = scratch_arena_a.allocate_n<uint16_t>(MAX_FRAGMENTS);
    const float fill_scale = palette_fill_scale(node->trail.length());

    const bool growing = node->trail.get(node->trail.length() - 1).length() > 1;
    const float active = static_cast<float>(
        build_trail_vertices(vertices, history_indices, fill_scale));

    const bool timed = !Spacetime::flat_surface();
    Fragments points;
    math::Vector *ends = nullptr;
    if (timed) {
      ends = scratch_arena_a.allocate_n<math::Vector>(vertices.size());
      for (size_t i = 0; i < vertices.size(); ++i)
        ends[i] = vertices[i].pos;
    } else {
      points.bind(scratch_arena_a, vertices.size() + 1);
      Plot::Multiline::sample(points, vertices);
    }
    const float bound = retain_trail_endpoints(vertices, history_indices);
    const float palette_shift = phase_delta / params.scale_factor -
                                (was_full ? 1.0f / TRAIL_LENGTH : 0.0f);
    const float eviction_step = was_full ? 1.0f / active : 0.0f;
    const float fill_step =
        !was_full && active > 1.0f ? 1.0f / (active - 1.0f) : 0.0f;
    auto shade = [=, this](float palette_t, float time) HS_HOT_INLINE {
      const float age_t = palette_t / fill_scale;
      const float age_shift = eviction_step + age_t * fill_step;
      Color4 color = shade_trail(palette_t - (1.0f - time) * palette_shift,
                                 age_t + (1.0f - time) * age_shift);
      const float birth =
          growing ? fmaxf(0.0f, age_t * active - (active - 1.0f)) : 0.0f;
      if (time < birth)
        color.alpha = 0.0f;
      return color;
    };
    {
      HS_PROFILE(fish_multiline_draw);
      if (timed) {
        draw_timed_trail(canvas, vertices, ends, bound, shade);
      } else {
        auto still_shader =
            [&](const math::Vector &, Fragment &frag)
                HS_HOT_INLINE { frag.color = shade(frag.v3, 1.0f); };
        Plot::rasterize<W, H>(filters, canvas, points, still_shader);
      }
    }
    previous_pose = orientation;
    previous_noise = noise_xform.active_params(0);
    history_ready = true;
  }

  /**
   * @brief Draws the trail at its columns' times.
   * @tparam Shade Callable `(float palette_t, float t) -> Color4`.
   * @param canvas Target canvas.
   * @param starts Trail vertices at the frame's start, palette coordinates
   * included.
   * @param ends The same vertices' positions at the frame's end.
   * @param bound Bound on a vertex's motion over the frame, radians.
   * @param shade Sample color.
   * @details Each vertex moves along the chord between its warped positions
   * at the frame's ends. Each kept vertex is at least DRAWN_SPACING screen
   * steps from the last one drawn, except the head, which is always kept.
   * The trail is a chain from its head to its fully faded tail. Edges
   * are culled by the walk's swept bounds, steady short edges are plotted as
   * points and the column walk draws the rest in fixed groups of trail edges.
   */
  template <typename Shade>
  HS_HOT_FLASH_MEMBER void
  draw_timed_trail(Canvas &canvas, const ArenaVector<TrailVertex> &starts,
                   const math::Vector *ends, float bound, const Shade &shade) {
    const size_t count_vertices = starts.size();
    if (count_vertices < 2)
      return;
    const auto cull = Plot::SweptEdgeCull<W>::template of<H>(canvas);

    ScratchScope kept_scope(scratch_arena_a);
    auto *kept = scratch_arena_a.allocate_n<uint16_t>(count_vertices);
    size_t kept_count = 0;
    kept[kept_count++] = 0;
    math::PixelCoords last = math::vector_to_pixel<W, H>(ends[0]);
    for (size_t j = 1; j < count_vertices; ++j) {
      const math::PixelCoords at = math::vector_to_pixel<W, H>(ends[j]);
      const float dx = math::centered_remainder(at.x - last.x, float(W));
      const float dy = at.y - last.y;
      if (j + 1 == count_vertices ||
          dx * dx + dy * dy >= DRAWN_SPACING * DRAWN_SPACING) {
        kept[kept_count++] = static_cast<uint16_t>(j);
        last = at;
      }
    }

    Plot::ColumnChainDraw<W, H, COLUMN_CHUNK_VERTICES, decltype(filters),
                          uint16_t>
        draw(scratch_arena_a, filters, canvas, bound + 2.0f * math::PI_F / W);
    auto &chunk = draw.chunk;

    auto chord_position = [&](size_t i, float t) HS_HOT_FLASH_MEMBER {
      const math::Vector &from = starts[chunk.template attribute<0>(i)].pos;
      const math::Vector &to = chunk.position(i);
      return t == 1.0f ? to : (from + (to - from) * t);
    };
    auto coordinate = [&](size_t slot) HS_HOT_INLINE {
      return starts[chunk.template attribute<0>(slot)].palette_t;
    };
    auto color = [&](size_t, float palette_t, float time)
                     HS_HOT_INLINE { return shade(palette_t, time); };
    auto store = [&](size_t slot, size_t source) HS_HOT_INLINE {
      chunk.position(slot) = ends[source];
      chunk.template attribute<0>(slot) = static_cast<uint16_t>(source);
    };
    draw.geometry.evaluate = chord_position;
    auto flush = [&]() HS_HOT_INLINE { draw.flush(coordinate, color, bound); };

    size_t batch_end = kept_count - 1;
    for (size_t k = batch_end; k > 0; --k) {
      if (k == batch_end) {
        const size_t edges = std::min(k, COLUMN_CHUNK_VERTICES - 1);
        chunk.reserve_chain(edges + 1, flush);
        batch_end -= edges;
      }
      const size_t head = kept[k], tail = kept[k - 1];
      const math::Vector end_pair[2] = {ends[head], ends[tail]};
      if (cull.rejects(end_pair, 2, bound))
        continue;
      const math::Vector start_pair[2] = {
          Plot::EdgeWorldsheet::normalize(starts[head].pos),
          Plot::EdgeWorldsheet::normalize(starts[tail].pos)};
      const float head_t = starts[head].palette_t;
      const float tail_t = starts[tail].palette_t;
      draw.plot_edge(
          filters, {static_cast<uint16_t>(head), static_cast<uint16_t>(tail)},
          start_pair, end_pair, STEADY_POINTS,
          [&](float s, float time) HS_HOT_INLINE {
            return shade(head_t + (tail_t - head_t) * s, time);
          },
          store, flush);
    }
    flush();
  }

  /**
   * @brief Palette-coordinate modifier lighting only part of each cycle.
   * @details Compresses the whole gradient into the leading `duty_cycle`
   * fraction of every cycle; the remainder holds t = 1, the gradient's black
   * stop.
   */
  struct DutyCycleModifier {
    /// Returns a coordinate in [0, 1].
    static constexpr bool bounded_output = true;
    /// Wraps the input coordinate.
    static constexpr bool rebounds_input = true;

    /// Borrowed active fraction of each palette cycle.
    const float *duty_cycle;

    float modify(float t) const {
      const float u = math::wrap_t(t);
      const float duty = *duty_cycle;
      return duty > 0.0f && u < duty ? u / duty : 1.0f;
    }
  };

  /**
   * @brief Palette-coordinate scale for a partly filled trail.
   * @param trail_length Recorded trail length after this frame's record().
   * @return Recorded length over capacity, so a sample's coordinate depends on
   * its absolute slot rather than its normalized position.
   */
  static float palette_fill_scale(size_t trail_length) {
    return static_cast<float>(trail_length) / TRAIL_LENGTH;
  }

  /**
   * @brief Cycle-phase advance per frame, compensated while the trail fills.
   * @param cycle_speed Slider phase advance per frame.
   * @param scale_factor Palette coordinate scale factor.
   * @param trail_length Recorded trail length *before* this frame's record().
   * @return Phase advance to drive `cycle_phase` with this frame.
   * @details A full trail shifts every sample one slot per frame; while it
   * fills, slots are static and the driver supplies that shift. The frame that
   * fills the last slot evicts nothing, hence the pre-record length.
   */
  static float palette_phase_speed(float cycle_speed, float scale_factor,
                                   size_t trail_length) {
    if (trail_length < TRAIL_LENGTH)
      return cycle_speed - scale_factor / TRAIL_LENGTH;
    return cycle_speed;
  }

  /**
   * @brief Trail sample oriented into the view frame and warped by the noise
   *        field.
   * @param q Recorded trail orientation.
   * @return Unit position on the sphere.
   */
  HS_HOT_ITCM_MEMBER math::Vector
  warped_position(const math::Quaternion &q) const {
    const math::Vector pos =
        noise_xform.transform(orientation.orient(math::rotate(node->v, q)));
    return math::normalized_or(pos, math::Vector(1, 0, 0));
  }

  /**
   * @brief True when a warped segment bows far enough to need a midpoint
   *        vertex.
   * @param a Segment start.
   * @param mid Warped midpoint of the segment.
   * @param b Segment end.
   * @return True once `mid` strays a quarter pixel-column from the geodesic
   * midpoint of `a` and `b`.
   */
  HS_FLASH_INLINE static bool needs_adaptive_midpoint(const math::Vector &a,
                                                      const math::Vector &mid,
                                                      const math::Vector &b) {
    constexpr float MAX_ERROR = 0.25f * math::RADIANS_PER_COLUMN<W>;
    const math::Vector geodesic_mid = math::slerp(a, b, 0.5f);
    return math::angle_between(mid, geodesic_mid) > MAX_ERROR;
  }

  /**
   * @brief Samples the fire palette and applies the trail fade.
   * @param palette_t Fill-scaled palette coordinate.
   * @param age_t Normalized trail age, 0 at the tail and 1 at the head.
   * @return Palette colour faded by the age kernel and master alpha.
   * @details The gradient's black stops read as transparent, not as black
   * over the background.
   */
  HS_HOT_INLINE Color4 shade_trail(float palette_t, float age_t) const {
    Color4 color = static_palette.get(palette_t);
    if (color.color == Pixel())
      color.alpha = 0.0f;
    color.alpha *= math::quintic_kernel(age_t) * params.alpha;
    return color;
  }

  math::Snorm3 *warped_history =
      nullptr;             /**< Quantized endpoints and midpoints. */
  size_t history_head = 0; /**< Oldest record's warp-cache slot. */
  bool history_ready =
      false; /**< Whether the warp cache contains a drawn frame. */
  math::Orientation<> previous_pose;     /**< Last drawn random-walk pose. */
  Animation::NoiseParams previous_noise; /**< Last drawn noise field. */
  FastNoiseLite noise; /**< Noise source for the random walk. */
  Pipeline<W, H, Filter::Screen::AntiAlias<W, H>>
      filters;         /**< Anti-aliasing render pipeline. */
  ProceduralPath path; /**< Lissajous path the node follows. */
  math::Orientation<>
      orientation; /**< Random-walk orientation reference frame. */

  static constexpr Params PRESET{.alpha = 1.0f,
                                 .cycle_duration = 80,
                                 .speed = 0.235f,
                                 .jitter_amp = 2.88f,
                                 .noise_freq = 0.26974f,
                                 .scale_factor = 84.832001f,
                                 .cycle_speed = 0.672f,
                                 .duty_cycle = 0.5f};
  static constexpr std::array<PresetEntry<Params>, 1> PRESETS{
      {{PRESET, DEPARTURE}}};

  ScaleModifier scale_mod{
      &params.scale_factor}; /**< Palette scale coordinate modifier. */
  CycleModifier cycle_mod{
      &cycle_phase}; /**< Palette cycle coordinate modifier. */
  /// Palette coordinate modifier that reserves the inactive fraction at black.
  DutyCycleModifier duty_mod{&params.duty_cycle};
  Gradient fire_palette;
  StaticPalette<Gradient,
                Coords<ScaleModifier, CycleModifier, DutyCycleModifier>,
                Colors<>, false>
      static_palette; /**< Bound palette sampled per fragment. */
  Animation::Motion<W, ORIENTATION_SUBSTEPS> *motion =
      nullptr; /**< Retained motion handle for live Cycle Dur updates. */
  int last_cycle_duration = -1; /**< Last applied cycle duration, in frames. */
  float cycle_phase = 0.0f;     /**< Current palette cycle phase. */
  float palette_speed = 0.0f;   /**< Fill-compensated palette phase speed. */
  float palette_advance = 0.0f; ///< Unwrapped phase advance applied this frame.
  Node *node = nullptr; /**< The single animated body, arena-allocated. */
  NoiseTransformer<1>
      noise_xform; /**< Warps the trail with noise each frame. */

public:
  /** @brief Explicit choreography customization bindings.
   * @return Type-only hook list. */
  static consteval auto choreography_hooks() {
    return Control::HookSet<
        Fishbowl,
        Control::HookBinding<Control::ChoreographyHook::PARAMETER_FIELDS,
                             &Fishbowl::parameter_fields>>{};
  }
};
