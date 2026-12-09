/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/**
 * @file branch_forest.h
 * @brief Plot::BranchForest: frame-time and column-time Plot strokes for
 *        Animation::BranchGrowth.
 */

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <span>

#include "core/animation/branch_growth.h"
#include "core/math/geometry.h"
#include "core/memory.h"
#include "core/platform/attributes.h"
#include "core/render/canvas.h"
#include "core/render/plot/cull.h"
#include "core/render/plot/mesh.h"
#include "core/render/plot/polyline.h"
#include "core/render/plot/raster.h"
#include "core/render/shading.h"

namespace Plot {

/** @brief Per-chain shading constants passed to frame-time fragment binders. */
struct BranchChainMeta {
  uint16_t block_slot = 0xFFFFu; /**< Owning block slot in the pool. */
  uint8_t head_run = 0u;         /**< First live run index of this chain. */
  uint8_t generation = 0u;       /**< Branch generation depth. */
  uint8_t depth_norm_scale = 1u; /**< Generation normalization divisor. */
  Animation::BranchFadeCurve fade_curve =
      Animation::BranchFadeCurve::SMOOTH; /**< Block fade curve. */
  float life_frames = 1.0f;               /**< Run lifetime in frames. */
  float frame_span_frames = 1.0f;         /**< Frame delta (eval - start). */
  float energy = 1.0f;                    /**< Normalized chain energy. */
  float root_hue = 0.0f;                  /**< Root lineage hue in [0, 1). */
  float depth_norm = 0.0f;                /**< Clamped generation / scale. */
};

/** @brief Compact 16-byte per-vertex attribute stored in ColumnChainDraw. */
struct BranchChainAttr {
  float age_start_frames = 0.0f; /**< Node age at frame start, in frames. */
  float noise_unit = 0.0f;       /**< Sampled field value in [0, 1]. */
  float life_frames = 1.0f;      /**< Run lifetime in frames. */
  uint8_t gen_and_curve = 0u;    /**< Low 4 bits gen; bits 4..5 fade curve. */
  uint8_t depth_norm_scale = 1u; /**< Generation normalization divisor. */
  uint8_t energy_u8 = 255u;      /**< Quantized chain energy in [0, 255]. */
  uint8_t root_hue_u8 = 0u;      /**< Quantized root hue in [0, 255]. */

  /** @return Generation depth in [0, 15]. */
  uint8_t generation() const { return gen_and_curve & 0x0Fu; }

  /** @return Block fade curve enum. */
  Animation::BranchFadeCurve fade_curve() const {
    return static_cast<Animation::BranchFadeCurve>((gen_and_curve >> 4) &
                                                   0x03u);
  }

  /** @return Normalized depth in [0, 1]. */
  float depth_norm() const {
    const float div =
        static_cast<float>(depth_norm_scale > 0u ? depth_norm_scale : 1u);
    return fminf(1.0f, static_cast<float>(generation()) / div);
  }

  /** @return Normalized chain energy in [0, 1]. */
  float energy() const {
    return static_cast<float>(energy_u8) * (1.0f / 255.0f);
  }

  /** @return Root lineage hue in [0, 1). */
  float root_hue() const {
    return static_cast<float>(root_hue_u8) * (1.0f / 255.0f);
  }

  /** @brief Unpacks per-chain metadata from a vertex attribute. */
  BranchChainMeta meta(uint16_t block_slot, uint8_t head_run,
                       float frame_span_frames) const {
    return {.block_slot = block_slot,
            .head_run = head_run,
            .generation = generation(),
            .depth_norm_scale = depth_norm_scale,
            .fade_curve = fade_curve(),
            .life_frames = life_frames,
            .frame_span_frames = frame_span_frames,
            .energy = energy(),
            .root_hue = root_hue(),
            .depth_norm = depth_norm()};
  }

  /** @brief Packs one vertex attribute from block/run scalars. */
  static BranchChainAttr make(float age_start_frames, float noise_unit,
                              float life_frames, uint8_t generation,
                              Animation::BranchFadeCurve curve,
                              uint8_t depth_norm_scale, uint8_t energy_u8,
                              uint8_t root_hue_u8) {
    return {
        .age_start_frames = age_start_frames,
        .noise_unit = noise_unit,
        .life_frames = life_frames,
        .gen_and_curve =
            static_cast<uint8_t>((generation & 0x0Fu) |
                                 ((static_cast<uint8_t>(curve) & 0x03u) << 4)),
        .depth_norm_scale = depth_norm_scale,
        .energy_u8 = energy_u8,
        .root_hue_u8 = root_hue_u8,
    };
  }
};
static_assert(sizeof(BranchChainAttr) == 16);

/** @brief Identity source-to-world functor used when no world transform runs. */
struct BranchIdentityTransform {
  /** @brief Returns @p p unchanged. */
  HS_HOT_INLINE math::Vector operator()(const math::Vector &p) const {
    return p;
  }
};

/**
 * @brief Plot strokes over Animation::BranchGrowth forests in frame-time and
 *        column-time.
 */
struct BranchForest {
  /**
   * @brief Draws all visible chains in a branching forest on a flat surface at
   *        a single frame evaluation instant.
   * @tparam W,H Canvas dimensions.
   * @tparam PIECE_MAX_NODES Maximum vertices per rasterized piece.
   * @tparam IncludeScan Also draw blocks marked with the Scan flag.
   * @tparam ForestT Animation::BranchGrowth specialization.
   * @tparam PipelineT Frame-time pipeline (typically AntiAlias only).
   * @tparam BindChainFn Callable `(const BranchChainMeta &)`.
   * @tparam FragmentShaderT Callable `(const math::Vector &, Fragment &)`.
   * @tparam TransformFn Callable `(const math::Vector &) -> math::Vector`.
   * @param forest Branching forest state.
   * @param pipeline Frame-time pipeline.
   * @param canvas Destination canvas and active clip band.
   * @param bind_chain Per-chain binder invoked before a chain's pieces.
   * @param fragment_shader Fragment shader reading v0..v3 and bound metadata.
   * @param eval_time_q8 Optional evaluation Q8 tick (`std::nullopt` defaults
   *        to `forest.frame_end_q8()`).
   * @param to_world Source-to-world transform applied once per staged node.
   */
  template <int W, int H, size_t PIECE_MAX_NODES = 64, bool IncludeScan = false,
            typename ForestT, typename PipelineT, typename BindChainFn,
            typename FragmentShaderT,
            typename TransformFn = BranchIdentityTransform>
  static HS_HOT_FLASH_MEMBER void
  draw_frame_time(const ForestT &forest, PipelineT &pipeline, Canvas &canvas,
                  BindChainFn &&bind_chain, FragmentShaderT &&fragment_shader,
                  std::optional<uint32_t> eval_time_q8 = std::nullopt,
                  TransformFn &&to_world = BranchIdentityTransform{}) {
    static_assert(PIECE_MAX_NODES >= 2 && PIECE_MAX_NODES <= 64,
                  "BranchForest PIECE_MAX_NODES must lie in [2, 64]");
    static_assert(
        BLOCK_SCRATCH_BYTES + PIECE_MAX_NODES * sizeof(Fragment) +
                PIECE_MAX_NODES * sizeof(DecodedNode) + PIECE_MAX_NODES +
                Plot::rasterize_scratch_a_bytes<W>(0, PIECE_MAX_NODES) <=
            DEFAULT_SCRATCH_A_SIZE,
        "BranchForest frame-time piece exceeds DEFAULT_SCRATCH_A_SIZE");

    const uint32_t frame_start_q8 = forest.frame_start_q8();
    const uint32_t eval_q8 =
        eval_time_q8.has_value() ? *eval_time_q8 : forest.frame_end_q8();
    const float frame_span_frames =
        static_cast<float>(static_cast<int32_t>(eval_q8 - frame_start_q8)) *
        INV_TIME_SCALE;

    const ClipRegion &cr = canvas.clip();
    const bool clip_active = !cr.is_full();
    const ClipRegion::XClip xc = cr.x_clip();
    static constexpr bool HOIST_CULL = PipelineT::world_transform_is_identity;
    CartesianQuadrantClip cartesian_clip;
    if constexpr (HOIST_CULL)
      cartesian_clip = make_cartesian_quadrant_clip<W, H>(cr);

    const ArenaVector<math::Vector> empty_orig;
    ScratchScope scratch_scope(scratch_arena_a);
    BlockWork work = alloc_block_work();

    for (const Animation::BranchBlockHeader *b = forest.first_block(); b;
         b = forest.next_block(b)) {
      if (b->slot == 0xFFFFu || b->retired_count >= b->run_count)
        continue;
      if constexpr (!IncludeScan) {
        if (b->is_scan())
          continue;
      }

      build_next_cont(forest, *b, work.next_cont);

      for (uint8_t head_r = b->retired_count; head_r < b->run_count; ++head_r) {
        ChainSlice slice;
        if (!assemble_chain(forest, *b, head_r, eval_q8, eval_q8, work, slice))
          continue;

        const float slot_run_id =
            static_cast<float>((static_cast<uint32_t>(b->slot) << 8) | head_r);
        const BranchChainMeta meta{
            .block_slot = b->slot,
            .head_run = head_r,
            .generation = slice.generation,
            .depth_norm_scale = b->depth_norm_scale_u8,
            .fade_curve = b->fade_curve(),
            .life_frames = static_cast<float>(slice.life_q8) * INV_TIME_SCALE,
            .frame_span_frames = frame_span_frames,
            .energy = slice.energy,
            .root_hue = b->root_hue(),
            .depth_norm = slice.depth_norm};
        bind_chain(meta);

        const uint16_t total_vis = slice.vis_end - slice.vis_start + 1u;
        if (total_vis == 1u) {
          if (!slice.keep_root)
            continue;
          DecodedNode only{};
          load_node(forest, *b, slice, slice.vis_start, work.births_tmp, only);
          Fragment frag;
          frag.pos = to_world(only.pos);
          frag.v0 = 1.0f;
          frag.v1 = static_cast<float>(
                        static_cast<int32_t>(frame_start_q8 - only.birth_q8)) *
                    INV_TIME_SCALE;
          frag.v2 = slot_run_id;
          frag.v3 = only.noise_unit;
          frag.age = 0.0f;
          if constexpr (HOIST_CULL) {
            if (clip_active) {
              const math::PixelCoords pc =
                  math::vector_to_pixel<W, H>(frag.pos);
              if (!antialiased_dot_visible_in_clip<W, H>(cr, xc, pc.y, pc.x))
                continue;
            }
          }
          Polyline::plot_point(pipeline, canvas, frag, fragment_shader);
          continue;
        }

        const float prog_denom =
            slice.has_cut_tip
                ? (static_cast<float>(slice.last_born_global) + slice.cut_u)
                : static_cast<float>(slice.last_born_global > 0u
                                         ? slice.last_born_global
                                         : 1u);
        const float inv_prog_denom =
            prog_denom > 0.0f ? (1.0f / prog_denom) : 1.0f;

        uint16_t hi = slice.vis_end;
        while (hi > slice.vis_start) {
          const uint16_t max_step = static_cast<uint16_t>(PIECE_MAX_NODES - 1);
          const uint16_t lo = (hi - slice.vis_start > max_step)
                                  ? static_cast<uint16_t>(hi - max_step)
                                  : slice.vis_start;
          const size_t piece_len = static_cast<size_t>(hi - lo + 1u);
          const bool is_last_piece = (lo == slice.vis_start);
          const bool omit_end = !is_last_piece || !slice.keep_root;

          ScratchScope piece_scope(scratch_arena_a);
          auto *decoded = scratch_arena_a.allocate_n<DecodedNode>(piece_len);
          unpack_piece_tip_to_root(forest, *b, slice, lo, hi, work.births_tmp,
                                   decoded);

          Fragments trail(scratch_arena_a, piece_len);
          for (size_t k = 0; k < piece_len; ++k) {
            const uint16_t g = static_cast<uint16_t>(hi - k);
            const DecodedNode &dn = decoded[k];
            Fragment f;
            f.pos = to_world(dn.pos);
            if (slice.has_cut_tip && g == slice.vis_end) {
              f.v0 = 1.0f;
            } else {
              f.v0 = static_cast<float>(g) * inv_prog_denom;
            }
            f.v1 = static_cast<float>(
                       static_cast<int32_t>(frame_start_q8 - dn.birth_q8)) *
                   INV_TIME_SCALE;
            f.v2 = slot_run_id;
            f.v3 = dn.noise_unit;
            f.age = 0.0f;
            trail.push_back(f);
          }

          std::nullptr_t no_deferred = nullptr;
          Polyline::draw_prepared<W, H, HOIST_CULL, true, true>(
              pipeline, canvas, cartesian_clip, clip_active, trail, empty_orig,
              false, fragment_shader, no_deferred, omit_end);
          hi = lo;
        }
      }
    }
  }

  /**
   * @brief Draws all visible chains in a branching forest at each column's own
   *        time across a spinning sweep (or non-rotation world stages).
   * @tparam W,H Canvas dimensions.
   * @tparam CHUNK_CAP Vertex capacity per ColumnChainDraw chunk.
   * @tparam PIECE_MAX_NODES Maximum vertices unpacked per piece slice.
   * @tparam STEADY_POINTS Max steady-lattice points routed via PointRoute.
   * @tparam IncludeScan Also draw blocks marked with the Scan flag.
   * @tparam ForestT Animation::BranchGrowth specialization.
   * @tparam TimedPipelineT Column-time world+screen pipeline.
   * @tparam PointSinkT Screen sink used by steady-edge PointRoute plotting.
   * @tparam ShadeSampleFn Callable `(const BranchChainAttr &, float age_start,
   *         float noise_unit, float time) -> Color4`.
   */
  template <int W, int H, size_t CHUNK_CAP = 256, size_t PIECE_MAX_NODES = 64,
            int STEADY_POINTS = 4, bool IncludeScan = false, typename ForestT,
            typename TimedPipelineT, typename PointSinkT,
            typename ShadeSampleFn>
  static HS_HOT_FLASH_MEMBER void
  draw_column_time(const ForestT &forest, TimedPipelineT &timed_pipeline,
                   PointSinkT &point_sink, Canvas &canvas,
                   ShadeSampleFn &&shade_sample,
                   const Spacetime::PoseTable *prepared_poses = nullptr,
                   float prepared_sweep = 0.0f) {
    static_assert(PIECE_MAX_NODES >= 2 && PIECE_MAX_NODES <= 64,
                  "BranchForest PIECE_MAX_NODES must lie in [2, 64]");
    static_assert(PIECE_MAX_NODES <= CHUNK_CAP,
                  "BranchForest PIECE_MAX_NODES must fit CHUNK_CAP");
    static_assert(CHUNK_CAP * (sizeof(math::Vector) + sizeof(BranchChainAttr) +
                               sizeof(Mesh::Edge)) +
                          BLOCK_SCRATCH_BYTES +
                          PIECE_MAX_NODES *
                              (3 * sizeof(math::Vector) +
                               sizeof(BranchChainAttr) + sizeof(DecodedNode)) +
                          8 * alignof(math::Vector) +
                          Mesh::column_scratch_a_bytes() <=
                      DEFAULT_SCRATCH_A_SIZE,
                  "BranchForest column chunk exceeds DEFAULT_SCRATCH_A_SIZE");
    static_assert(Mesh::column_scratch_b_bytes(CHUNK_CAP) <=
                      DEFAULT_SCRATCH_B_SIZE,
                  "BranchForest column paths exceed DEFAULT_SCRATCH_B_SIZE");

    const uint32_t frame_start_q8 = forest.frame_start_q8();
    const uint32_t frame_end_q8 = forest.frame_end_q8();

    constexpr bool HAS_POSE_PATH = TimedPipelineT::table_world_stages ||
                                   TimedPipelineT::world_transform_is_identity;

    ScratchScope block_scope(scratch_arena_a);
    BlockWork work = alloc_block_work();

    auto run_rigid = [&]() HS_HOT_INLINE {
      Polyline::run_column_chains<W, H, CHUNK_CAP, BranchChainAttr>(
          timed_pipeline, canvas, prepared_poses, prepared_sweep,
          [&](const auto &cull, float spin,
              const math::RotationMatrix &start_pose,
              const math::RotationMatrix &end_pose,
              const math::RotationMatrix &end_to_start, auto &draw) {
            auto &chunk = draw.chunk;
            auto *sources =
                scratch_arena_a.allocate_n<math::Vector>(PIECE_MAX_NODES);
            auto *starts =
                scratch_arena_a.allocate_n<math::Vector>(PIECE_MAX_NODES);
            auto *world =
                scratch_arena_a.allocate_n<math::Vector>(PIECE_MAX_NODES);
            auto *attrs =
                scratch_arena_a.allocate_n<BranchChainAttr>(PIECE_MAX_NODES);
            auto *decoded =
                scratch_arena_a.allocate_n<DecodedNode>(PIECE_MAX_NODES);

            auto flush_color = [&](size_t head_slot, size_t tail_slot, float s,
                                   float time) HS_HOT_INLINE {
              const BranchChainAttr &ha =
                  chunk.template attribute<0>(head_slot);
              const BranchChainAttr &ta =
                  chunk.template attribute<0>(tail_slot);
              const float age_start =
                  ha.age_start_frames +
                  (ta.age_start_frames - ha.age_start_frames) * s;
              const float noise =
                  ha.noise_unit + (ta.noise_unit - ha.noise_unit) * s;
              return shade_sample(ha, age_start, noise, time);
            };
            auto flush = [&]() HS_HOT_INLINE { draw.flush(flush_color, 0.0f); };

            for (const Animation::BranchBlockHeader *b = forest.first_block();
                 b; b = forest.next_block(b)) {
              if (b->slot == 0xFFFFu || b->retired_count >= b->run_count)
                continue;
              if constexpr (!IncludeScan) {
                if (b->is_scan())
                  continue;
              }

              build_next_cont(forest, *b, work.next_cont);

              for (uint8_t head_r = b->retired_count; head_r < b->run_count;
                   ++head_r) {
                ChainSlice slice;
                if (!assemble_chain(forest, *b, head_r, frame_start_q8,
                                    frame_end_q8, work, slice))
                  continue;

                const float life_frames =
                    static_cast<float>(slice.life_q8) * INV_TIME_SCALE;
                const BranchChainAttr base_attr = BranchChainAttr::make(
                    0.0f, 0.0f, life_frames, slice.generation, b->fade_curve(),
                    b->depth_norm_scale_u8, slice.energy_u8, b->root_hue_u8);

                const uint16_t total_vis = slice.vis_end - slice.vis_start + 1u;
                if (total_vis == 1u) {
                  if (!slice.keep_root)
                    continue;
                  DecodedNode only{};
                  load_node(forest, *b, slice, slice.vis_start, work.births_tmp,
                            only);
                  const math::Vector w_end =
                      EdgeWorldsheet::normalize(end_pose.apply(only.pos));
                  const math::Vector w_start =
                      EdgeWorldsheet::normalize(start_pose.apply(only.pos));
                  const float age_start =
                      static_cast<float>(static_cast<int32_t>(frame_start_q8 -
                                                              only.birth_q8)) *
                      INV_TIME_SCALE;
                  auto start_fn = [&]() HS_HOT_INLINE { return w_start; };
                  auto root_shade = [&](float time) HS_HOT_INLINE {
                    return shade_sample(base_attr, age_start, only.noise_unit,
                                        time);
                  };
                  draw.point_route().plot(point_sink, canvas, w_end, start_fn,
                                          root_shade);
                  continue;
                }

                uint16_t hi = slice.vis_end;
                bool first_piece = true;
                while (hi > slice.vis_start) {
                  const uint16_t max_step =
                      static_cast<uint16_t>(PIECE_MAX_NODES - 1);
                  const uint16_t lo = (hi - slice.vis_start > max_step)
                                          ? static_cast<uint16_t>(hi - max_step)
                                          : slice.vis_start;
                  const size_t piece_len = static_cast<size_t>(hi - lo + 1u);
                  const bool is_last_piece = (lo == slice.vis_start);

                  unpack_piece_tip_to_root(forest, *b, slice, lo, hi,
                                           work.births_tmp, decoded);

                  for (size_t k = 0; k < piece_len; ++k) {
                    const DecodedNode &dn = decoded[k];
                    sources[k] = dn.pos;
                    starts[k] =
                        EdgeWorldsheet::normalize(start_pose.apply(dn.pos));
                    world[k] =
                        EdgeWorldsheet::normalize(end_pose.apply(dn.pos));
                    BranchChainAttr va = base_attr;
                    va.age_start_frames =
                        static_cast<float>(static_cast<int32_t>(frame_start_q8 -
                                                                dn.birth_q8)) *
                        INV_TIME_SCALE;
                    va.noise_unit = dn.noise_unit;
                    attrs[k] = va;
                  }

                  if (first_piece) {
                    chunk.begin_chain(piece_len, flush);
                    first_piece = false;
                  } else {
                    chunk.begin_chain(0u, flush);
                  }

                  auto store = [&](size_t slot, size_t source) HS_HOT_INLINE {
                    chunk.position(slot) = sources[source];
                    chunk.template attribute<0>(slot) = attrs[source];
                  };

                  for (size_t e = 0; e + 1 < piece_len; ++e) {
                    const size_t head = e;
                    const size_t tail = e + 1;
                    const math::Vector pair[2] = {world[head], world[tail]};
                    if (cull.rejects(pair, 2, spin))
                      continue;
                    const BranchChainAttr &ha = attrs[head];
                    const BranchChainAttr &ta = attrs[tail];
                    draw.plot_edge(
                        point_sink,
                        {static_cast<uint16_t>(head),
                         static_cast<uint16_t>(tail)},
                        {starts[head], starts[tail]},
                        {world[head], world[tail]}, STEADY_POINTS,
                        [&](float s, float time) HS_HOT_INLINE {
                          const float age_start =
                              ha.age_start_frames +
                              (ta.age_start_frames - ha.age_start_frames) * s;
                          const float noise =
                              ha.noise_unit +
                              (ta.noise_unit - ha.noise_unit) * s;
                          return shade_sample(ha, age_start, noise, time);
                        },
                        store, flush, &end_to_start);
                  }

                  if (is_last_piece && slice.keep_root) {
                    const size_t r = piece_len - 1u;
                    const BranchChainAttr &ra = attrs[r];
                    auto start_fn = [&]() HS_HOT_INLINE { return starts[r]; };
                    auto root_shade = [&](float time) HS_HOT_INLINE {
                      return shade_sample(ra, ra.age_start_frames,
                                          ra.noise_unit, time);
                    };
                    draw.point_route().plot(point_sink, canvas, world[r],
                                            start_fn, root_shade);
                  }

                  hi = lo;
                }
              }
            }
            flush();
          });
    };

    if constexpr (HAS_POSE_PATH) {
      run_rigid();
      return;
    } else {
      if (prepared_poses != nullptr) {
        run_rigid();
        return;
      }

      // World stages beyond rigid pose tables run point-by-point forward column
      // evaluation.
      auto *sources = scratch_arena_a.allocate_n<math::Vector>(PIECE_MAX_NODES);
      auto *attrs =
          scratch_arena_a.allocate_n<BranchChainAttr>(PIECE_MAX_NODES);
      auto *decoded = scratch_arena_a.allocate_n<DecodedNode>(PIECE_MAX_NODES);

      for (const Animation::BranchBlockHeader *b = forest.first_block(); b;
           b = forest.next_block(b)) {
        if (b->slot == 0xFFFFu || b->retired_count >= b->run_count)
          continue;
        if constexpr (!IncludeScan) {
          if (b->is_scan())
            continue;
        }

        build_next_cont(forest, *b, work.next_cont);

        for (uint8_t head_r = b->retired_count; head_r < b->run_count;
             ++head_r) {
          ChainSlice slice;
          if (!assemble_chain(forest, *b, head_r, frame_start_q8, frame_end_q8,
                              work, slice))
            continue;

          const float life_frames =
              static_cast<float>(slice.life_q8) * INV_TIME_SCALE;
          const BranchChainAttr base_attr = BranchChainAttr::make(
              0.0f, 0.0f, life_frames, slice.generation, b->fade_curve(),
              b->depth_norm_scale_u8, slice.energy_u8, b->root_hue_u8);

          const uint16_t total_vis = slice.vis_end - slice.vis_start + 1u;
          if (total_vis == 1u) {
            if (!slice.keep_root)
              continue;
            DecodedNode only{};
            load_node(forest, *b, slice, slice.vis_start, work.births_tmp,
                      only);
            sources[0] = only.pos;
            attrs[0] = base_attr;
            attrs[0].age_start_frames = static_cast<float>(static_cast<int32_t>(
                                            frame_start_q8 - only.birth_q8)) *
                                        INV_TIME_SCALE;
            attrs[0].noise_unit = only.noise_unit;
            auto edge_shade = [&](size_t, size_t, float, float time) {
              return shade_sample(attrs[0], attrs[0].age_start_frames,
                                  attrs[0].noise_unit, time);
            };
            Polyline::draw_forward_polyline_piece<W, H>(timed_pipeline, canvas,
                                                        {sources, size_t{1}},
                                                        edge_shade, false);
            continue;
          }

          uint16_t hi = slice.vis_end;
          while (hi > slice.vis_start) {
            const uint16_t max_step =
                static_cast<uint16_t>(PIECE_MAX_NODES - 1);
            const uint16_t lo = (hi - slice.vis_start > max_step)
                                    ? static_cast<uint16_t>(hi - max_step)
                                    : slice.vis_start;
            const size_t piece_len = static_cast<size_t>(hi - lo + 1u);
            const bool is_last_piece = (lo == slice.vis_start);
            const bool omit_end = !is_last_piece || !slice.keep_root;

            unpack_piece_tip_to_root(forest, *b, slice, lo, hi, work.births_tmp,
                                     decoded);

            for (size_t k = 0; k < piece_len; ++k) {
              const DecodedNode &dn = decoded[k];
              sources[k] = dn.pos;
              BranchChainAttr va = base_attr;
              va.age_start_frames = static_cast<float>(static_cast<int32_t>(
                                        frame_start_q8 - dn.birth_q8)) *
                                    INV_TIME_SCALE;
              va.noise_unit = dn.noise_unit;
              attrs[k] = va;
            }

            auto edge_shade = [&](size_t head, size_t tail, float s,
                                  float time) {
              const BranchChainAttr &ha = attrs[head];
              const BranchChainAttr &ta = attrs[tail];
              const float age_start =
                  ha.age_start_frames +
                  (ta.age_start_frames - ha.age_start_frames) * s;
              const float noise =
                  ha.noise_unit + (ta.noise_unit - ha.noise_unit) * s;
              return shade_sample(ha, age_start, noise, time);
            };
            Polyline::draw_forward_polyline_piece<W, H>(timed_pipeline, canvas,
                                                        {sources, piece_len},
                                                        edge_shade, omit_end);
            hi = lo;
          }
        }
      }
    }
  }

private:
  static constexpr float INV_TIME_SCALE =
      1.0f / static_cast<float>(Animation::BRANCH_TIME_SCALE);

  struct DecodedNode {
    math::Vector pos;
    uint32_t birth_q8 = 0u;
    float noise_unit = 0.0f;
  };

  struct BlockWork {
    uint8_t *next_cont = nullptr;
    uint8_t *chain_runs = nullptr;
    uint16_t *run_prefix = nullptr;
    uint32_t *births_tmp = nullptr;
  };

  static constexpr size_t BLOCK_SCRATCH_BYTES =
      Animation::BRANCH_MAX_BLOCK_RUNS + Animation::BRANCH_MAX_BLOCK_RUNS +
      (Animation::BRANCH_MAX_BLOCK_RUNS + 1) * sizeof(uint16_t) +
      Animation::BRANCH_PLOT_RUN_NODES * sizeof(uint32_t) +
      4 * alignof(uint32_t);

  static HS_HOT_INLINE BlockWork alloc_block_work() {
    BlockWork w;
    w.next_cont =
        scratch_arena_a.allocate_n<uint8_t>(Animation::BRANCH_MAX_BLOCK_RUNS);
    w.chain_runs =
        scratch_arena_a.allocate_n<uint8_t>(Animation::BRANCH_MAX_BLOCK_RUNS);
    w.run_prefix = scratch_arena_a.allocate_n<uint16_t>(
        Animation::BRANCH_MAX_BLOCK_RUNS + 1);
    w.births_tmp =
        scratch_arena_a.allocate_n<uint32_t>(Animation::BRANCH_PLOT_RUN_NODES);
    return w;
  }

  struct ChainSlice {
    const uint8_t *chain_runs = nullptr;
    const uint16_t *run_prefix = nullptr;
    uint16_t run_count = 0u;
    bool has_prepended_parent = false;
    DecodedNode prepended_parent{};
    bool has_cut_tip = false;
    DecodedNode cut_tip{};
    float cut_u = 0.0f;
    uint16_t last_born_global = 0u;
    uint16_t vis_start = 0u;
    uint16_t vis_end = 0u;
    bool keep_root = true;
    uint8_t generation = 0u;
    uint8_t energy_u8 = 255u;
    float energy = 1.0f;
    float depth_norm = 0.0f;
    uint32_t life_q8 = 1u;
  };

  template <typename ForestT>
  static HS_HOT_INLINE void
  build_next_cont(const ForestT &forest, const Animation::BranchBlockHeader &b,
                  uint8_t *next_cont) {
    for (uint8_t r = 0u; r < b.run_count; ++r)
      next_cont[r] = 0xFFu;
    for (uint8_t r = b.retired_count; r < b.run_count; ++r) {
      const Animation::BranchRunHeader &rh = forest.run_header(b, r);
      if (rh.is_dead() || rh.node_count == 0u || !rh.is_continuation())
        continue;
      if (rh.parent_run >= b.retired_count && rh.parent_run < r &&
          !forest.run_header(b, rh.parent_run).is_dead()) {
        next_cont[rh.parent_run] = r;
      }
    }
  }

  template <typename ForestT>
  static HS_HOT_FLASH_MEMBER bool
  assemble_chain(const ForestT &forest, const Animation::BranchBlockHeader &b,
                 uint8_t head_r, uint32_t eval_start_q8, uint32_t eval_end_q8,
                 const BlockWork &work, ChainSlice &out) {
    const Animation::BranchRunHeader &head_rh = forest.run_header(b, head_r);
    if (head_rh.is_dead() || head_rh.node_count == 0u)
      return false;
    if (head_rh.is_continuation() && head_rh.parent_run >= b.retired_count &&
        head_rh.parent_run < head_r &&
        !forest.run_header(b, head_rh.parent_run).is_dead())
      return false;

    out = ChainSlice{};
    out.chain_runs = work.chain_runs;
    out.run_prefix = work.run_prefix;
    out.generation = head_rh.generation();
    out.energy_u8 = head_rh.energy_u8;
    out.energy = head_rh.energy();
    out.depth_norm = fminf(1.0f, static_cast<float>(out.generation) /
                                     static_cast<float>(std::max<uint8_t>(
                                         1u, b.depth_norm_scale_u8)));
    out.life_q8 = std::max<uint32_t>(1u, forest.run_life_q8(b, out.generation));

    bool parent_drawn = false;
    if (!head_rh.owns_first()) {
      if (head_rh.parent_run >= b.dropped_count &&
          head_rh.parent_run < b.run_count) {
        const Animation::BranchRunHeader &prh =
            forest.run_header(b, head_rh.parent_run);
        if (!prh.is_dead() && head_rh.parent_node < prh.node_count) {
          forest.decode_run_births(b, head_rh.parent_run, work.births_tmp);
          const uint32_t p_birth = work.births_tmp[head_rh.parent_node];
          const Animation::BranchPlotNode ppn =
              forest.read_plot_node(b, head_rh.parent_run, head_rh.parent_node);
          out.prepended_parent = {ppn.pos(), p_birth, ppn.noise_unit()};
          out.has_prepended_parent = true;
          const uint32_t p_life = forest.run_life_q8(b, prh.generation());
          parent_drawn =
              (head_rh.parent_run >= b.retired_count) &&
              (p_birth <= eval_end_q8) &&
              (static_cast<uint64_t>(p_birth) + p_life > eval_start_q8);
        }
      }
    } else if (head_r == 0u && b.parent_slot != 0xFFFFu) {
      const Animation::BranchBlockHeader *pblk = nullptr;
      if (forest.resolve_block_parent(b, pblk) &&
          b.parent_run >= pblk->retired_count &&
          b.parent_run < pblk->run_count) {
        const Animation::BranchRunHeader &prh =
            forest.run_header(*pblk, b.parent_run);
        if (!prh.is_dead() && b.parent_node < prh.node_count) {
          forest.decode_run_births(*pblk, b.parent_run, work.births_tmp);
          const uint32_t p_birth = work.births_tmp[b.parent_node];
          const uint32_t p_life = forest.run_life_q8(*pblk, prh.generation());
          parent_drawn =
              (p_birth <= eval_end_q8) &&
              (static_cast<uint64_t>(p_birth) + p_life > eval_start_q8);
        }
      }
    }

    uint16_t prefix = out.has_prepended_parent ? 1u : 0u;
    uint16_t run_cnt = 0u;
    for (uint8_t r = head_r; r != 0xFFu; r = work.next_cont[r]) {
      work.chain_runs[run_cnt] = r;
      work.run_prefix[run_cnt] = prefix;
      prefix =
          static_cast<uint16_t>(prefix + forest.run_header(b, r).node_count);
      ++run_cnt;
    }
    work.run_prefix[run_cnt] = prefix;
    out.run_count = run_cnt;

    bool any_born = false;
    bool any_live = false;
    uint16_t first_live_global = 0u;
    uint16_t last_born_global = 0u;
    DecodedNode last_born_node{};
    bool have_next = false;
    uint8_t next_run = 0u;
    uint8_t next_local = 0u;
    uint32_t next_birth = 0u;

    auto visit = [&](uint16_t global_idx, uint32_t birth_q8, uint8_t run_idx,
                     uint8_t local_idx, bool is_prepended) HS_HOT_INLINE {
      if (birth_q8 <= eval_end_q8) {
        any_born = true;
        last_born_global = global_idx;
        if (is_prepended) {
          last_born_node = out.prepended_parent;
        } else {
          const Animation::BranchPlotNode pn =
              forest.read_plot_node(b, run_idx, local_idx);
          last_born_node = {pn.pos(), birth_q8, pn.noise_unit()};
        }
        if (!any_live &&
            static_cast<uint64_t>(birth_q8) + out.life_q8 > eval_start_q8) {
          any_live = true;
          first_live_global = global_idx;
        }
        return true;
      }
      have_next = true;
      next_run = run_idx;
      next_local = local_idx;
      next_birth = birth_q8;
      return false;
    };

    bool scanning = true;
    if (out.has_prepended_parent)
      scanning = visit(0u, out.prepended_parent.birth_q8, 0u, 0u, true);

    for (uint16_t j = 0u; scanning && j < run_cnt; ++j) {
      const uint8_t r = work.chain_runs[j];
      const Animation::BranchRunHeader &rh = forest.run_header(b, r);
      forest.decode_run_births(b, r, work.births_tmp);
      const uint16_t base = work.run_prefix[j];
      for (uint8_t k = 0u; k < rh.node_count; ++k) {
        if (!visit(static_cast<uint16_t>(base + k), work.births_tmp[k], r, k,
                   false)) {
          scanning = false;
          break;
        }
      }
    }

    if (!any_born)
      return false;

    if (have_next && last_born_node.birth_q8 < eval_end_q8 &&
        next_birth > eval_end_q8) {
      const uint32_t span_q8 = next_birth - last_born_node.birth_q8;
      const float u =
          static_cast<float>(eval_end_q8 - last_born_node.birth_q8) /
          static_cast<float>(span_q8);
      if (u > 0.0f) {
        const Animation::BranchPlotNode npn =
            forest.read_plot_node(b, next_run, next_local);
        const math::Vector npos = npn.pos();
        const float nnoise = npn.noise_unit();
        out.has_cut_tip = true;
        out.cut_u = u;
        out.cut_tip.pos = math::normalized_or(
            last_born_node.pos * (1.0f - u) + npos * u, last_born_node.pos);
        out.cut_tip.birth_q8 = eval_end_q8;
        out.cut_tip.noise_unit = last_born_node.noise_unit +
                                 (nnoise - last_born_node.noise_unit) * u;
      }
    }

    if (!any_live && !out.has_cut_tip)
      return false;

    out.last_born_global = last_born_global;
    out.vis_start = any_live
                        ? (first_live_global > 0u
                               ? static_cast<uint16_t>(first_live_global - 1u)
                               : uint16_t{0u})
                        : last_born_global;
    out.vis_end = out.has_cut_tip ? static_cast<uint16_t>(last_born_global + 1u)
                                  : last_born_global;
    out.keep_root = (out.vis_start == 0u) && any_live &&
                    (first_live_global == 0u) && !parent_drawn;
    return true;
  }

  template <typename ForestT>
  static HS_HOT_INLINE void
  load_node(const ForestT &forest, const Animation::BranchBlockHeader &b,
            const ChainSlice &slice, uint16_t global_idx, uint32_t *births_tmp,
            DecodedNode &out) {
    if (slice.has_cut_tip && global_idx == slice.vis_end) {
      out = slice.cut_tip;
      return;
    }
    if (slice.has_prepended_parent && global_idx == 0u) {
      out = slice.prepended_parent;
      return;
    }
    for (uint16_t j = 0u; j < slice.run_count; ++j) {
      if (global_idx >= slice.run_prefix[j] &&
          global_idx < slice.run_prefix[j + 1u]) {
        const uint8_t r = slice.chain_runs[j];
        const uint8_t local =
            static_cast<uint8_t>(global_idx - slice.run_prefix[j]);
        forest.decode_run_births(b, r, births_tmp);
        const Animation::BranchPlotNode pn = forest.read_plot_node(b, r, local);
        out = {pn.pos(), births_tmp[local], pn.noise_unit()};
        return;
      }
    }
  }

  template <typename ForestT>
  static HS_HOT_INLINE void
  unpack_piece_tip_to_root(const ForestT &forest,
                           const Animation::BranchBlockHeader &b,
                           const ChainSlice &slice, uint16_t lo, uint16_t hi,
                           uint32_t *births_tmp, DecodedNode *out_tip_to_root) {
    size_t write_k = 0u;
    uint16_t cur = hi;
    if (slice.has_cut_tip && cur == slice.vis_end) {
      out_tip_to_root[write_k++] = slice.cut_tip;
      if (cur == lo)
        return;
      --cur;
    }

    // Walk backward across only the 1-2 runs overlapping [lo .. cur].
    int j = static_cast<int>(slice.run_count) - 1;
    while (j >= 0 && slice.run_prefix[j] > cur)
      --j;

    while (j >= 0 && cur >= lo) {
      const uint16_t r_start = slice.run_prefix[j];
      const uint16_t r_end = slice.run_prefix[j + 1u];
      if (cur < r_end && cur >= r_start) {
        const uint8_t r = slice.chain_runs[j];
        forest.decode_run_births(b, r, births_tmp);
        const uint16_t seg_lo = lo > r_start ? lo : r_start;
        while (true) {
          const uint8_t local = static_cast<uint8_t>(cur - r_start);
          const Animation::BranchPlotNode pn =
              forest.read_plot_node(b, r, local);
          out_tip_to_root[write_k++] = {pn.pos(), births_tmp[local],
                                        pn.noise_unit()};
          if (cur == seg_lo)
            break;
          --cur;
        }
        if (cur == lo)
          return;
        --cur;
      }
      --j;
    }

    if (slice.has_prepended_parent && cur == 0u && lo == 0u)
      out_tip_to_root[write_k] = slice.prepended_parent;
  }
};

} // namespace Plot
