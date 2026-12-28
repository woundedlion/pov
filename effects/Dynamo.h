/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * LICENSE: ALL RIGHTS RESERVED. No redistribution or use without explicit
 * permission.
 */
#pragma once

/**
 * @file Dynamo.h
 * @brief A snaking strand of trailing nodes under palettes that sweep in via
 *        angular color wipes.
 */

#include "core/platform/effect_identity.h"
#include "core/animation/orientation.h"
#include "effects/common/palette_recipes.h"
#include "core/engine/engine.h"

namespace hs_test {
namespace effects_tests {
struct DynamoWhiteBox;
struct DynamoTemporalOracle;
} // namespace effects_tests
} // namespace hs_test

/**
 * @brief A snaking strand of nodes pulled across the sphere, leaving fading
 *        trails, with palettes that sweep in via angular color wipes.
 * @tparam W Canvas width in pixels.
 * @tparam H Canvas height in pixels.
 * @details Speed, gap, trail length, and wipe duration are live sliders;
 *          direction, rotation, and wipes are driven by random timers.
 */
template <int W, int H> class Dynamo : public Effect {
  /** @brief Evenly spaced Y-axis copies of the strand the pipeline emits. */
  static constexpr int STRAND_COPIES = 3;
  using CopyPoses = std::array<Spacetime::PoseTable, STRAND_COPIES>;

public:
  /// Machine/display identity and compatibility keys.
  static constexpr hs::EffectIdentity EFFECT_IDENTITY =
      hs::effect_identities::Dynamo::VALUE;
  /// Canonical machine ID.
  static constexpr std::string_view EFFECT_ID = EFFECT_IDENTITY.machine_id;

  /**
   * @brief Constructs the effect, seeding the initial palette and filter
   *        pipeline.
   */
  HS_FLASH_MEMBER Dynamo()
      : Effect(W, H, pipeline_config<decltype(filters)>({.strobe = true})),
        initial_palette(make_palette()),
        filters(Filter::World::Trails<TRAIL_CAPACITY>(1),
                Filter::World::Replicate<W>(STRAND_COPIES),
                Filter::World::Orient(orientation),
                Filter::Screen::AntiAlias<W, H>()) {}

  /**
   * @brief Registers sliders, seeds node rows, primes the baked-palette LUT
   *        pool, and schedules the random reverse/wipe/rotate timers.
   */
  void init() override {
    filters.init_storage(persistent_arena);

    nodes = persistent_arena.make_n<Node>(NUM_NODES);

    register_described_params<&Dynamo::parameter_fields>(params);

    for (size_t i = 0; i < NUM_NODES; ++i) {
      nodes[i].y = math::phi_to_y<H>(static_cast<float>(i) * math::PI_F /
                                     (NUM_NODES - 1));
    }

    // Allocate the LUT pool once; rebake() refills in place.
    for (auto &bp : baked_palettes)
      bp.bake(persistent_arena, initial_palette);

    timeline
        .add(0, Animation::RandomTimer({.min = 4, .max = 64, .repeat = true},
                                       [this](Canvas &) { reverse(); }))
        .add(0, Animation::RandomTimer(
                    {.min = WIPE_INTERVAL_MIN, .max = 64, .repeat = true},
                    [this](Canvas &) { color_wipe(); }))
        .add(0, Animation::RandomTimer({.min = 48, .max = 160, .repeat = true},
                                       [this](Canvas &) { rotate(); }));
  }

  /**
   * @brief Renders one frame.
   */
  void draw_frame() override {
    Canvas canvas(*this);

    // Rapid cap rebounds synchronize the fade of points clamped on each dip.
    const float ceiling = static_cast<float>(trail_length_ceiling());
    if (ceiling <= params.trail_ceiling) {
      params.trail_ceiling = ceiling;
      trail_headroom_frames = 0;
    } else if (++trail_headroom_frames == TRAIL_RECOVERY_FRAMES) {
      ++params.trail_ceiling;
      trail_headroom_frames = 0;
    }
    const int lifetime = hs::clamp(params.trail_length, 1,
                                   static_cast<int>(params.trail_ceiling));
    filters.template get<Filter::World::Trails<TRAIL_CAPACITY>>().set_lifetime(
        lifetime);

    wipe_starts = effective_boundaries;
    {
      HS_PROFILE(dy_timeline_step);
      timeline.step(canvas);
    }

    prepare_wipe_boundaries();

    if (lifetime == 1)
      draw_strand<true>(canvas);
    else
      draw_strand<false>(canvas);
    // A completed wipe can still be visible in early columns.
    reap_completed_wipes();
  }

private:
  friend struct ::hs_test::effects_tests::DynamoWhiteBox;
  friend struct ::hs_test::effects_tests::DynamoTemporalOracle;

  /**
   * @brief Advances and draws the live strand, then replays its trail.
   * @tparam SINGLE_FRAME The effective trail lifetime is one frame.
   * @param canvas Destination frame.
   */
  template <bool SINGLE_FRAME> void draw_strand(Canvas &canvas) {
    // Carry the fractional part of |speed| across frames so |speed| < 1 still
    // advances the strand instead of truncating to zero.
    const float effective_speed = params.speed * speed_direction;
    speed_accumulator += std::abs(effective_speed);
    const int steps = static_cast<int>(speed_accumulator);
    speed_accumulator -= static_cast<float>(steps);
    emitted_points = 0;
    {
      HS_PROFILE(dy_draw_nodes);
      ScratchScope pose_storage(scratch_arena_b);
      CopyPoses copy_poses;
      if (!Spacetime::flat_surface())
        prepare_copy_poses(copy_poses);
      if (steps == 0) {
        // Re-emit the strand in place; otherwise a Trail Len of 1 blanks it on
        // zero-step frames and sub-unit speeds flicker.
        draw_nodes<SINGLE_FRAME>(canvas, 0.0f, copy_poses);
      } else {
        for (int i = steps - 1; i >= 0; --i) {
          pull(effective_speed);
          draw_nodes<SINGLE_FRAME>(canvas, static_cast<float>(i) / steps,
                                   copy_poses);
        }
      }
    }
    points_per_emission = emitted_points / (steps > 0 ? steps : 1);

    {
      HS_PROFILE(dy_filter_flush);
      flush_trail<SINGLE_FRAME>(canvas);
    }
  }

  /**
   * @brief Replays the trail's points, then ages them.
   * @tparam SINGLE_FRAME The effective trail lifetime is one frame.
   * @param canvas Destination frame.
   * @details Trails replays each point with t = its age fraction (newest 0,
   *          oldest 1), so the trail fades along the palette.
   */
  template <bool SINGLE_FRAME> void flush_trail(Canvas &canvas) {
    if (Spacetime::flat_surface())
      filters.flush(
          canvas,
          [this](const math::Vector &v, float t) {
            return color(v, SINGLE_FRAME ? SINGLE_FRAME_T : t);
          },
          1.0f);
    else
      flush_timed<SINGLE_FRAME>(canvas);
  }

  /**
   * @brief One point on the strand: grid position (x,y) and per-step velocity.
   */
  struct Node {
    /**
     * @brief Constructs a node at the origin with zero velocity.
     */
    Node() : x(0), y(0), v(0) {}

    int x;   /**< Grid column. */
    float y; /**< Fractional display row. */
    int v;   /**< Per-step velocity along x. */
  };

  /**
   * @brief The effect's canonical generative-palette recipe.
   */
  static GenerativePalette make_palette() {
    return GenerativePalette{
        EffectPaletteRecipes::dynamo(PaletteRecipes::random_base_turns())};
  }

  /**
   * @brief Flips travel direction via a private sign.
   * @details Effective speed is params.speed * speed_direction.
   */
  void reverse() { speed_direction *= -1; }

  /**
   * @brief Schedules a half-turn rotation about a random axis, eased in/out.
   */
  void rotate() {
    timeline.add(0,
                 Animation::Rotation<W>(orientation, math::random_vector(),
                                        math::PI_F, 40, math::ease_in_out_sin));
  }

  /**
   * @brief Pushes a fresh palette at the front and animates its boundary angle
   *        from -WIPE_BLEND_WIDTH up to PI + WIPE_BLEND_WIDTH, sweeping the
   *        new colors and their blend band across the whole sphere.
   * @details Drops the wipe, logging once, while the boundary buffer is full;
   *          that bound keeps boundary_slot from aliasing a reissued ring slot.
   */
  void color_wipe() {
    if (palette_boundaries.is_full()) {
      if (!logged_palettes_full) {
        logged_palettes_full = true;
        hs::log("Dynamo: palettes full, dropping color wipe");
      }
      return;
    }
    logged_palettes_full = false;

    palette_boundaries.push_front(-WIPE_BLEND_WIDTH);
    rotate_and_rebake_front(make_palette());
    prepare_wipe_boundaries();

    // Stamp WIPE_COMPLETE on completion (not pop_back): overlapping wipes can
    // finish out of order, so pop_back would evict a still-animating boundary.
    float *boundary_slot = &palette_boundaries.front();
    timeline.add(
        0, Animation::Transition(palette_boundaries.front(),
                                 math::PI_F + WIPE_BLEND_WIDTH,
                                 params.wipe_duration, math::ease_linear)
               .then([boundary_slot]() { *boundary_slot = WIPE_COMPLETE; }));
  }

  /**
   * @brief Collapses color wipes whose Transition has finished (boundary
   *        stamped with WIPE_COMPLETE).
   * @details Pops only from the back (FIFO), so a wipe that finished early
   *          waits its turn.
   */
  void reap_completed_wipes() {
    while (!palette_boundaries.is_empty() &&
           palette_boundaries.back() >= WIPE_COMPLETE) {
      palette_boundaries.pop_back();
    }
  }

  /**
   * @brief Realigns the LUT pool after a palette_boundaries push_front and
   *        bakes the new front.
   * @details Slot MAX_PALETTES-1 is free to recycle: palette_boundaries holds
   *          at most MAX_PALETTES-2 entries before its push_front.
   * @param palette Palette swept in by the new boundary.
   */
  void rotate_and_rebake_front(const GenerativePalette &palette) {
    BakedPaletteStorage recycled = std::move(baked_palettes[MAX_PALETTES - 1]);
    for (size_t i = MAX_PALETTES - 1; i > 0; --i)
      baked_palettes[i] = std::move(baked_palettes[i - 1]);
    for (size_t i = palette_boundaries.size() - 1; i > 0; --i)
      wipe_starts[i] = wipe_starts[i - 1];
    wipe_starts[0] = -WIPE_BLEND_WIDTH;
    baked_palettes[0] = std::move(recycled);
    baked_palettes[0].rebake(palette);
  }

  /** @brief Builds monotone boundary positions for color sampling. */
  void prepare_wipe_boundaries() {
    float boundary = -WIPE_BLEND_WIDTH;
    for (size_t i = 0; i < palette_boundaries.size(); ++i) {
      boundary = fmaxf(boundary, palette_boundaries[i]);
      effective_boundaries[i] = fminf(boundary, math::PI_F + WIPE_BLEND_WIDTH);
    }
  }

  /**
   * @brief Picks the color for a direction at a palette parameter.
   * @param v Unit sample direction; the angle between it and PALETTE_NORMAL
   *          selects a palette band.
   * @param t Palette parameter in [0, 1] indexing into the baked LUT.
   * @param time Column's frame fraction.
   * @return The blended Color4 for the sampled band, with a WIPE_BLEND_WIDTH-wide
   *         crossfade across each boundary.
   */
  Color4 color(const math::Vector &v, float t, float time = 1.0f) {
    if (palette_boundaries.size() == 0)
      return baked_palettes[0].get(t);
    const float a =
        math::fast_acos(hs::clamp(math::dot(v, PALETTE_NORMAL), -1.0f, 1.0f));
    const auto boundary = [&](size_t i) {
      return hs::lerp(wipe_starts[i], effective_boundaries[i], time);
    };
    size_t first = 0;
    for (size_t i = palette_boundaries.size(); i > 0; --i)
      if (a >= boundary(i - 1) + WIPE_BLEND_WIDTH) {
        first = i;
        break;
      }
    Color4 result = baked_palettes[first].get(t);
    for (size_t i = first; i < palette_boundaries.size(); ++i) {
      const float blend = hs::clamp((a - (boundary(i) - WIPE_BLEND_WIDTH)) /
                                        (2 * WIPE_BLEND_WIDTH),
                                    0.0f, 1.0f);
      if (blend == 0.0f)
        continue;
      const Color4 next = baked_palettes[i + 1].get(t);
      result =
          blend == 1.0f
              ? next
              : Color4(result.color.lerp16(next.color, float_to_pixel16(blend)),
                       hs::lerp(result.alpha, next.alpha, blend));
    }
    return result;
  }

  static constexpr float STRAND_ALPHA = 0.5f;
  /** @brief Palette coordinate of a one-frame trail; the palette's ends are
   *         black. */
  static constexpr float SINGLE_FRAME_T = 0.5f;

  /** @brief Samples the strand palette and opacity.
   * @tparam SINGLE_FRAME The effective trail lifetime is one frame.
   * @param v Strand direction.
   * @param time Column's frame fraction.
   * @return Strand color. */
  template <bool SINGLE_FRAME>
  HS_HOT_INLINE Color4 strand_color(const math::Vector &v, float time = 1.0f) {
    Color4 result = color(v, SINGLE_FRAME ? SINGLE_FRAME_T : 0.0f, time);
    result.alpha *= STRAND_ALPHA;
    return result;
  }

  /**
   * @brief Plots the strand for this sub-step.
   * @tparam SINGLE_FRAME The effective trail lifetime is one frame.
   * @param canvas Target canvas to plot into.
   * @param age Trail age fed to the Trails filter (0 = newest).
   * @param copy_poses Frame's per-copy poses for column-time rendering.
   * @details The head node is a half-alpha point; each following node is a
   *          half-alpha line back to its predecessor.
   */
  template <bool SINGLE_FRAME>
  void draw_nodes(Canvas &canvas, float age, const CopyPoses &copy_poses) {
    if (!Spacetime::flat_surface()) {
      draw_nodes_timed<SINGLE_FRAME>(canvas, age, copy_poses);
      return;
    }
    auto &trails =
        filters.template get<Filter::World::Trails<TRAIL_CAPACITY>>();
    const uint32_t before = trails.records();
    for (size_t i = 0; i < NUM_NODES; ++i) {
      if (i == 0) {
        auto from = math::pixel_to_vector<W, H>(static_cast<float>(nodes[i].x),
                                                nodes[i].y);
        const Color4 c = strand_color<SINGLE_FRAME>(from);
        filters.plot(canvas, from, c.color, age, c.alpha);
      } else {
        auto from = math::pixel_to_vector<W, H>(
            static_cast<float>(nodes[i - 1].x), nodes[i - 1].y);
        auto to = math::pixel_to_vector<W, H>(static_cast<float>(nodes[i].x),
                                              nodes[i].y);
        auto fragment_shader = [this](const math::Vector &v, Fragment &f) {
          f.color = strand_color<SINGLE_FRAME>(v);
        };
        Fragment f_from;
        f_from.pos = from;
        f_from.age = age;
        Fragment f_to;
        f_to.pos = to;
        f_to.age = age;
        Plot::Line::draw<W, H>(filters, canvas, f_from, f_to, fragment_shader);
      }
    }
    emitted_points += trails.records() - before;
  }

  /** @brief Builds the frame's per-copy poses in scratch B.
   * @param poses Tables retained through the frame's strand emissions. */
  HS_HOT_FLASH_MEMBER void prepare_copy_poses(CopyPoses &poses) const {
    for (int copy = 0; copy < STRAND_COPIES; ++copy) {
      poses[copy].bind(scratch_arena_b, W);
      const math::Quaternion rotation = math::make_rotation(
          math::Y_AXIS,
          math::TWO_PI_F * static_cast<float>(copy) / STRAND_COPIES);
      math::Quaternion history[math::Orientation<>::CAPACITY];
      for (int i = 0; i < orientation.length(); ++i)
        history[i] = orientation.get(i) * rotation;
      poses[copy].build(history, orientation.length());
    }
  }

  /** @brief Draws live strands once per selected copy at column time.
   * @tparam SINGLE_FRAME The effective trail lifetime is one frame.
   * @param canvas Destination frame.
   * @param age Emission's incoming trail age.
   * @param poses Frame's prepared per-copy poses. */
  template <bool SINGLE_FRAME = false>
  HS_HOT_FLASH_MEMBER void draw_nodes_timed(Canvas &canvas, float age,
                                            const CopyPoses &poses) {
    ScratchScope storage_a(scratch_arena_a);
    auto *vertices = scratch_arena_a.allocate_n<math::Vector>(NUM_NODES);
    ArenaVector<Plot::Mesh::Edge> edges(scratch_arena_a, NUM_NODES - 1);
    for (size_t i = 0; i < NUM_NODES; ++i) {
      vertices[i] = math::pixel_to_vector<W, H>(static_cast<float>(nodes[i].x),
                                                nodes[i].y);
      if (i > 0)
        edges.push_back(
            {static_cast<uint16_t>(i - 1), static_cast<uint16_t>(i)});
    }
    auto &trails =
        filters.template get<Filter::World::Trails<TRAIL_CAPACITY>>();
    const uint32_t before = trails.records();
    const float sweep = filters.sweep_arc();
    Plot::PointRoute<W, H> point;
    point.prepare(canvas, sweep);
    auto shader =
        [this](const math::Vector &v, Fragment &f, float time)
            HS_HOT_INLINE { f.color = strand_color<SINGLE_FRAME>(v, time); };
    Plot::GeometryCallback geometry;
    geometry.rigid_lattice = true;
    for (int copy = 0; copy < STRAND_COPIES; ++copy) {
      filters.select_copy(copy);
      const auto &copy_poses = poses[copy];
      Plot::Mesh::draw_column_edges<W, H>(
          filters, canvas, Plot::Mesh::VertexSpan{{vertices, NUM_NODES}}, edges,
          shader, geometry, 0.0f, &copy_poses, sweep, copy, age);
      const auto v = math::normalized_or(vertices[0], math::Y_AXIS);
      const auto end = copy_poses.rotate(v, 1.0f);
      const auto start = copy_poses.rotate(v, 0.0f);
      const auto middle = copy_poses.rotate(v, 0.5f);
      point.plot(
          filters.template after<Filter::World::Orient>(), canvas, end,
          [&]() HS_HOT_INLINE { return start; },
          [&](float time)
              HS_HOT_INLINE { return strand_color<SINGLE_FRAME>(v, time); },
          middle - (start + end) * 0.5f);
      trails.record_world_sample(v, age);
    }
    emitted_points += trails.records() - before;
  }

  /** @brief Replays each source sample through its selected copy's motion.
   * @tparam SINGLE_FRAME The effective trail lifetime is one frame.
   * @param canvas Destination frame. */
  template <bool SINGLE_FRAME = false>
  HS_HOT_FLASH_MEMBER void flush_timed(Canvas &canvas) {
    Plot::PointRoute<W, H> route;
    route.prepare(canvas, filters.sweep_arc());
    const bool wiping = !palette_boundaries.is_empty();
    filters.template get<Filter::World::Trails<TRAIL_CAPACITY>>().flush_samples(
        [&](const math::Vector &source, float t, float) HS_HOT_INLINE {
          if constexpr (SINGLE_FRAME)
            t = SINGLE_FRAME_T;
          Color4 fixed;
          if (!wiping) {
            fixed = baked_palettes[0].get(t);
            if (fixed.alpha <= Filter::TRAIL_EMIT_ALPHA_FLOOR)
              return;
          }
          const auto v = math::normalized_or(source, math::Y_AXIS);
          for (int copy = 0; copy < STRAND_COPIES; ++copy) {
            filters.select_copy(copy);
            const auto start = filters.next.world_at(canvas, v, 0.0f);
            const auto end = filters.next.world_at(canvas, v, 1.0f);
            const auto middle = filters.next.world_at(canvas, v, 0.5f);
            route.plot(
                filters.template after<Filter::World::Orient>(), canvas, end,
                [&]() HS_HOT_INLINE { return start; },
                [&](float time) HS_HOT_INLINE {
                  if (!wiping)
                    return fixed;
                  Color4 sample = color(source, t, time);
                  if (sample.alpha <= Filter::TRAIL_EMIT_ALPHA_FLOOR)
                    sample.alpha = 0.0f;
                  return sample;
                },
                middle - (start + end) * 0.5f);
          }
        });
  }

  /**
   * @brief Longest trail, in frames, the ring can hold at the current rate.
   * @return Frame count in [1, TRAIL_LEN_MAX]; TRAIL_LEN_MAX before the first
   *         frame is measured.
   * @details Steady-state occupancy is points-per-frame x lifetime; a longer
   *          trail overruns the unordered ring and evicts points of arbitrary
   *          age. A frame takes at most |speed| + 1 steps.
   */
  int trail_length_ceiling() const {
    if (points_per_emission == 0)
      return TRAIL_LEN_MAX;
    const uint32_t emissions =
        static_cast<uint32_t>(std::abs(params.speed)) + 1;
    return hs::clamp(
        static_cast<int>(TRAIL_CAPACITY / (points_per_emission * emissions)), 1,
        TRAIL_LEN_MAX);
  }

  /**
   * @brief Advances the strand one whole step.
   * @param effective_speed Signed speed whose direction the head node moves in.
   * @details Drags each following node toward its predecessor, keeping every
   *          link within `gap`.
   */
  void pull(float effective_speed) {
    nodes[0].v = dir(effective_speed);
    move(nodes[0]);
    for (size_t i = 1; i < NUM_NODES; ++i) {
      drag(nodes[i - 1], nodes[i]);
    }
  }

  /**
   * @brief Pulls `follower` toward `leader`.
   * @param leader Node the follower chases.
   * @param follower Node moved this step.
   * @details If moving one step would leave the gap too wide, the follower
   *          takes the shortest wrapped path toward the leader until within
   *          `gap`; otherwise it just steps once.
   */
  void drag(const Node &leader, Node &follower) {
    int dest = math::wrap(follower.x + follower.v, W);
    if (math::shortest_distance(dest, leader.x, W) > params.gap) {
      const int d = math::wrap(leader.x - follower.x, W);
      follower.v = (d <= W / 2) ? 1 : -1;
      while (math::shortest_distance(follower.x, leader.x, W) > params.gap) {
        move(follower);
      }
    } else {
      move(follower);
    }
  }

  /**
   * @brief Advances a node by its velocity, wrapping x into [0, W).
   * @param node Node to move in place.
   */
  void move(Node &node) { node.x = math::wrap(node.x + node.v, W); }

  /**
   * @brief Computes the unit travel direction for a signed speed.
   * @param speed Signed speed value.
   * @return -1 for negative speed, otherwise +1.
   */
  int dir(float speed) const { return speed < 0 ? -1 : 1; }

  /**
   * @brief Current sphere orientation.
   */
  math::Orientation<> orientation;
  Timeline timeline; /**< Drives reverse/wipe/rotate animations and timers. */

  static constexpr int WIPE_DURATION_MAX = 100; ///< Maximum wipe frames.
  static constexpr int WIPE_INTERVAL_MIN = 20;  ///< Minimum timer interval.
  /// Includes both end palettes of the longest live wipe sequence.
  static constexpr size_t MAX_PALETTES =
      WIPE_DURATION_MAX / WIPE_INTERVAL_MIN + 2;
  static_assert(MAX_PALETTES + 3 <= Timeline::MAX_EVENTS,
                "Dynamo needs three timers, one rotation, and all live wipes");
  static constexpr int TRAIL_LEN_MAX =
      100; /**< "Trail Len" slider max, and the ceiling "Trail Cap" reports. */
  /// Consecutive frames of headroom per additional frame of trail.
  static constexpr int TRAIL_RECOVERY_FRAMES = 16;
  static constexpr float SPEED_MAX = 10.0f;
  /** @brief Upper bound of the "Gap" slider; below W/2 so the gap constraint can bind. */
  static constexpr int GAP_MAX = 20;
  static_assert(2 * GAP_MAX < W,
                "Gap max must stay below W/2 so the gap constraint can bind");
  static constexpr float WIPE_BLEND_WIDTH = math::PI_F / 4;
  /**
   * @brief Sentinel a completed wipe writes into its boundary slot so
   *        reap_completed_wipes() can collapse it.
   * @details The live range is [-WIPE_BLEND_WIDTH, PI + WIPE_BLEND_WIDTH].
   */
  static constexpr float WIPE_COMPLETE = 100.0f;
#if HS_RUNTIME_DISPLAY_GEOMETRY
  static constexpr size_t NODE_CAPACITY = 2 * (H - 1) + 1;
  const size_t NUM_NODES =
      static_cast<size_t>(math::PI_F * math::ROWS_PER_RADIAN<H> + 0.999f) + 1;
#else
  static constexpr size_t NUM_NODES =
      static_cast<size_t>(math::PI_F * math::ROWS_PER_RADIAN<H> + 0.999f) + 1;
  static constexpr size_t NODE_CAPACITY = NUM_NODES;
#endif
  static_assert(STRAND_COPIES * Spacetime::PoseTable::storage_bytes(W) +
                        Plot::Mesh::column_scratch_b_bytes(NODE_CAPACITY) <=
                    DEFAULT_SCRATCH_B_SIZE,
                "Dynamo frame poses and vertex paths exceed scratch B");
  /** @brief Reference axis for band angle selection. */
  static constexpr math::Vector PALETTE_NORMAL = math::Z_AXIS;
  /**
   * @brief Compile-time Trails storage capacity (max buffered trail points).
   * @details trail_length_ceiling() keeps the live trail inside it.
   */
  static constexpr int TRAIL_CAPACITY = 29000;
  GenerativePalette initial_palette; /**< Palette shown before any wipe. */
  StaticCircularBuffer<float, MAX_PALETTES - 1>
      palette_boundaries; /**< Wipe boundary angles. */
  std::array<float, MAX_PALETTES - 1>
      wipe_starts{}; /**< Monotone wipe boundaries at frame start. */
  std::array<float, MAX_PALETTES - 1>
      effective_boundaries{}; /**< Monotone wipe boundaries at frame end. */
  /**
   * @brief Baked 256-entry LUTs, newest first; palette_boundaries[i] separates
   *        LUTs i and i+1.
   * @details A wipe push rotates them to match (rotate_and_rebake_front); a
   *          reap pops from the back, which shifts nothing.
   */
  std::array<BakedPaletteStorage, MAX_PALETTES> baked_palettes;

  // Persistent allocations: nodes, the Trails ring, the baked palette LUTs
  // and the Orient pose table.
  static constexpr size_t FOOTPRINT_BYTES =
      NODE_CAPACITY * sizeof(Node) + alignof(Node) +
      TRAIL_CAPACITY *
          sizeof(typename Filter::World::Trails<TRAIL_CAPACITY>::Item) +
      alignof(typename Filter::World::Trails<TRAIL_CAPACITY>::Item) +
      MAX_PALETTES * BakedPalette::required_arena_bytes() +
      Filter::World::Orient::storage_bytes(W);
  static_assert(FOOTPRINT_BYTES <= DEVICE_PERSISTENT_BUDGET,
                "Dynamo persistent footprint exceeds the default partition; "
                "retune TRAIL_CAPACITY/MAX_PALETTES or carve arenas");

  Node *nodes = nullptr; /**< Arena-backed strand nodes. */

  /**
   * @brief Travel direction toggled by reverse(); separate from the "Speed"
   *        slider.
   */
  int speed_direction = 1;
  /**
   * @brief Fractional-step carry so |speed| < 1 still advances the strand.
   */
  float speed_accumulator = 0.0f;

  /** @brief Trail source samples recorded this frame (Trails::records() delta). */
  uint32_t emitted_points = 0;
  /** @brief Trail source samples one strand emission recorded, measured last frame. */
  uint32_t points_per_emission = 0;
  /// Consecutive frames with room to raise the trail cap.
  uint8_t trail_headroom_frames = 0;

  /** @brief Palettes-full log latch cleared when a wipe is accepted. */
  bool logged_palettes_full = false;

  /**
   * @brief Filter pipeline applied to plotted points before color resolution.
   */
  Pipeline<W, H, Filter::World::Trails<TRAIL_CAPACITY>,
           Filter::World::Replicate<W>, Filter::World::Orient,
           Filter::Screen::AntiAlias<W, H>>
      filters;

  /**
   * @brief Live slider-backed parameters for the effect.
   * @details trail_ceiling is engine-written (read-only); the rest are sliders.
   */
  struct Params {
    float speed = 2.0f;     /**< Strand travel speed. */
    int gap = 5;            /**< Target spacing between adjacent nodes. */
    int trail_length = 8;   /**< Requested trail length. */
    int wipe_duration = 20; /**< Color-wipe transition duration. */
    /** Rate-limited trail cap in frames (engine-written). */
    float trail_ceiling = static_cast<float>(TRAIL_LEN_MAX);
  } params;

  /** @brief GUI parameter descriptions, in registration order.
   *  @return Tuple of `Control::Field` descriptors, one per parameter. */
  static constexpr auto parameter_fields() {
    return std::tuple{
        Control::Field<Params, float>{
            .id = "speed",
            .member = &Params::speed,
            .name = "Speed",
            .spec = {.min = -SPEED_MAX, .max = SPEED_MAX}},
        Control::Field<Params, int>{.id = "gap",
                                    .member = &Params::gap,
                                    .name = "Gap",
                                    .spec = {.min = 1, .max = GAP_MAX}},
        Control::Field<Params, int>{.id = "trail_length",
                                    .member = &Params::trail_length,
                                    .name = "Trail Len",
                                    .spec = {.min = 1, .max = TRAIL_LEN_MAX}},
        Control::Field<Params, float>{
            .id = "trail_ceiling",
            .member = &Params::trail_ceiling,
            .name = "Trail Cap",
            .spec = {.min = 1.0f,
                     .max = static_cast<float>(TRAIL_LEN_MAX),
                     .readonly = true,
                     .preset = false}},
        Control::Field<Params, int>{
            .id = "wipe_duration",
            .member = &Params::wipe_duration,
            .name = "Wipe Dur",
            .spec = {.min = 1, .max = WIPE_DURATION_MAX}}};
  }
};
