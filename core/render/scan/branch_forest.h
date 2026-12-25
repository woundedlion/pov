/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/**
 * @file branch_forest.h
 * @brief Scan::BranchForest: SDF::Polyline rasterization over Scan blocks
 *        in Animation::BranchGrowth.
 */

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <type_traits>

#include "core/animation/branch_growth.h"
#include "core/animation/orientation.h"
#include "core/math/geometry.h"
#include "core/memory.h"
#include "core/platform/attributes.h"
#include "core/render/canvas.h"
#include "core/render/filter/screen_direct_aa_sink.h"
#include "core/render/scan/column_basis.h"
#include "core/render/scan/raster.h"
#include "core/render/sdf/shapes.h"
#include "core/render/shading.h"
#include "core/render/spacetime.h"

namespace Scan {

/** @brief Stroke appearance parameters for Scan::BranchForest. */
struct BranchScanStyle {
  float line_width = 2.4f;     ///< Authored half-width in pixels.
  float width_taper = 0.78f;   ///< Per-generation width shrink in [0, 1].
  float glow_intensity = 1.0f; ///< Glow intensity in [0, 1.5].
};

/** @brief Telemetry counters collected during a Scan::BranchForest draw pass. */
struct BranchScanDrawStats {
  uint32_t groups_visited = 0u;    ///< Visible or inspected Scan runs.
  uint32_t groups_culled = 0u;     ///< Runs skipped by coarse clip-band check.
  uint32_t groups_drawn = 0u;      ///< Multi/single-member groups rasterized.
  uint32_t expanded_members = 0u;  ///< Total members expanded into scratch.
  uint32_t max_group_members = 0u; ///< Peak member count in one Polyline call.
  uint32_t growing_draws = 0u;     ///< Growing member raster calls.
  uint32_t stale_joins_skipped =
      0u; ///< Joined entries whose child no longer resolved.
};

namespace detail {

/** @brief Shading metadata indexed by the winning polyline member. */
struct BranchScanMemberMeta {
  math::Vector world_a{};     ///< Start endpoint in raster space (unit).
  math::Vector edge_a{};      ///< Start tangent plane normal cross(n, a).
  math::Vector world_b{};     ///< End endpoint in raster space (unit).
  float arc_len = 0.0f;       ///< Arc length used for u recovery.
  float start_age_a = 0.0f;   ///< Age at frame start at world_a, frames.
  float age_delta = 0.0f;     ///< End age minus start age, frames.
  float noise_a = 0.0f;       ///< Normalized [0, 1] noise at world_a.
  float noise_delta = 0.0f;   ///< End noise minus start noise.
  float life_frames = 1.0f;   ///< Run lifetime, frames.
  float energy = 1.0f;        ///< Run energy in [0, 1].
  float glow_gain = 1.0f;     ///< Constant run opacity multiplier.
  float root_hue = 0.0f;      ///< Root lineage hue in [0, 1).
  float depth_norm = 0.0f;    ///< Clamped generation / depth_norm_scale.
  float authored_half = 0.0f; ///< Tapered authored half-width in radians.
  uint8_t generation = 0u;    ///< Generation depth.
  bool split_from_previous =
      false; ///< Complementary clip planes at prior joint.
  Animation::BranchFadeCurve fade_curve =
      Animation::BranchFadeCurve::SMOOTH; ///< Block fade curve.
};

/** @brief Finds the unit turn bisector pointing toward the next point.
 * @param prev Previous path point.
 * @param mid Vertex of the turn.
 * @param next Next path point.
 * @param valid Set when the turn defines a bisector.
 * @return Bisector, or zero for a degenerate turn. */
HS_HOT_INLINE inline math::Vector branch_turn_bisector(const math::Vector &prev,
                                                       const math::Vector &mid,
                                                       const math::Vector &next,
                                                       bool &valid) {
  const math::Vector vb = prev - mid * math::dot(prev, mid);
  const math::Vector vf = next - mid * math::dot(next, mid);
  const float lb2 = math::dot(vb, vb);
  const float lf2 = math::dot(vf, vf);
  if (lb2 < 1e-12f || lf2 < 1e-12f) {
    valid = false;
    return math::Vector(0.0f, 0.0f, 0.0f);
  }
  const math::Vector diff = vf * (1.0f / sqrtf(lf2)) - vb * (1.0f / sqrtf(lb2));
  const float d2 = math::dot(diff, diff);
  if (d2 < 1e-10f) {
    valid = false;
    return math::Vector(0.0f, 0.0f, 0.0f);
  }
  valid = true;
  return diff * (1.0f / sqrtf(d2));
}

/** @brief Attaches a clip plane when the member cap can cross it.
 * @param member Polyline member being prepared.
 * @param clip_n Inward unit normal of the clip plane.
 * @param inclusive Whether points on the plane are kept. */
HS_HOT_INLINE inline void maybe_attach_clip_plane(SDF::PolylineMember &member,
                                                  const math::Vector &clip_n,
                                                  bool inclusive) {
  if (member.clip_count >= 2u)
    return;
  if (member.line.len <= math::PI_F &&
      member.line.cap.radius < 0.5f * math::PI_F) {
    const float dp = math::dot(member.line.mid, clip_n);
    if (dp > member.line.cap.sin_radius + 1e-3f)
      return;
  }
  const uint8_t idx = member.clip_count++;
  member.clip_n[idx] = clip_n;
  if (inclusive)
    member.clip_inclusive =
        static_cast<uint8_t>(member.clip_inclusive | (1u << idx));
  else
    member.clip_inclusive =
        static_cast<uint8_t>(member.clip_inclusive & ~(1u << idx));
}

/** @brief Resolves the join node a run shares with its parent run.
 * @tparam ForestT Animation::BranchGrowth specialization.
 * @param forest Forest holding @p blk.
 * @param blk Block holding both runs.
 * @param rh Run whose first node its parent owns.
 * @param out_birth_q8 Receives the run's start time.
 * @param out_noise_u7 Receives the join noise, or zero without a live parent.
 * @return Join position, or the X axis without a live parent. */
template <typename ForestT>
HS_HOT_INLINE inline math::Vector
decode_parent_join(const ForestT &forest,
                   const Animation::BranchBlockHeader &blk,
                   const Animation::BranchRunHeader &rh, uint32_t &out_birth_q8,
                   uint8_t &out_noise_u7) {
  out_birth_q8 = forest.run_start_q8(blk, rh);
  if (rh.parent_run >= blk.dropped_count && rh.parent_run < blk.run_count) {
    const auto pn = forest.read_plot_node(blk, rh.parent_run, rh.parent_node);
    out_noise_u7 = static_cast<uint8_t>(pn.noise_and_end & 0x7Fu);
    return pn.pos();
  }
  out_noise_u7 = 0u;
  return math::X_AXIS;
}

/** @brief Decoded endpoints, births and end node of a run's first member. */
struct DecodedMemberEnd {
  math::Vector local_a;               ///< Start endpoint, unrotated.
  math::Vector local_b;               ///< End endpoint, unrotated.
  math::Vector local_next_end;        ///< Second member's end, unrotated.
  bool has_next = false;              ///< Whether a second member exists.
  Animation::BranchScanNode end_sn{}; ///< Stored end node.
  uint32_t birth_a = 0u;              ///< Birth time of `local_a`.
  uint32_t birth_b = 0u;              ///< Birth time of `local_b`.
  uint8_t noise_a_u7 = 0u;            ///< Seven-bit noise at `local_a`.
  float lat_a_rad = 0.0f;             ///< Latitude of `local_a`, radians.
  float arc_unit = 0.0f;              ///< Radians per stored arc unit.
  uint8_t end_node_idx = 0u;          ///< Run index of the end node.
};

/** @brief Decodes the first member of a run.
 * @tparam ForestT Animation::BranchGrowth specialization.
 * @param forest Forest holding @p cblk.
 * @param cblk Scan block holding the run.
 * @param crun_idx Run index in @p cblk.
 * @param out Receives the decoded member.
 * @return False for a dead run or one without a complete member. */
template <typename ForestT>
HS_HOT_FLASH_MEMBER inline bool
decode_first_member(const ForestT &forest,
                    const Animation::BranchBlockHeader &cblk, uint8_t crun_idx,
                    DecodedMemberEnd &out) {
  const auto &crh = forest.run_header(cblk, crun_idx);
  if (crh.is_dead() || crh.node_count == 0u)
    return false;
  const auto run = forest.scan_run(cblk, crun_idx);
  const auto &grp = run.group;
  out.arc_unit = Animation::detail::decode_arc_unit(grp.arc_unit_code);
  const uint32_t start_q8 = forest.run_start_q8(cblk, crh);
  const uint32_t unit_q8 = crh.time_unit_q8();
  uint32_t cur_birth = start_q8;
  uint8_t first_end_candidate = 0u;

  if (crh.owns_first()) {
    if (crh.node_count < 2u)
      return false;
    const auto sn0 = run.node(0u);
    cur_birth += static_cast<uint32_t>(sn0.base.hop_units) * unit_q8;
    out.local_a = sn0.base.pos();
    out.birth_a = cur_birth;
    out.noise_a_u7 = static_cast<uint8_t>(sn0.base.noise_and_end & 0x7Fu);
    out.lat_a_rad = Animation::detail::decode_lat_i16(sn0.lat_i16);
    first_end_candidate = 1u;
  } else {
    out.local_a =
        decode_parent_join(forest, cblk, crh, out.birth_a, out.noise_a_u7);
    out.lat_a_rad = asinf(hs::clamp(out.local_a.y, -1.0f, 1.0f));
  }
  for (uint8_t k = first_end_candidate; k < crh.node_count; ++k) {
    const auto snk = run.node(k);
    cur_birth += static_cast<uint32_t>(snk.base.hop_units) * unit_q8;
    if (snk.base.member_end() || k + 1u == crh.node_count) {
      out.end_sn = snk;
      out.local_b = snk.base.pos();
      out.birth_b = cur_birth;
      out.end_node_idx = k;
      break;
    }
  }

  out.has_next = false;
  for (uint8_t k = static_cast<uint8_t>(out.end_node_idx + 1u);
       k < crh.node_count; ++k) {
    const auto snk = run.node(k);
    if (snk.base.member_end() || k + 1u == crh.node_count) {
      out.local_next_end = snk.base.pos();
      out.has_next = true;
      break;
    }
  }
  return true;
}

/** @brief Child run a joined entry names. */
struct JoinedRun {
  const Animation::BranchBlockHeader *block =
      nullptr;      ///< Child block, or null for a stale entry.
  uint8_t run = 0u; ///< Run index in `block`.
};

/** @brief Resolves a joined entry to its live child run.
 * @tparam ForestT Animation::BranchGrowth specialization.
 * @param forest Forest holding @p blk.
 * @param blk Block holding the parent run.
 * @param run_idx Parent run index in @p blk.
 * @param entry Joined entry of the parent run.
 * @return Child run, with a null block for a stale entry. */
template <typename ForestT>
HS_HOT_FLASH_MEMBER inline JoinedRun
resolve_joined(const ForestT &forest, const Animation::BranchBlockHeader &blk,
               uint8_t run_idx, const Animation::BranchJoinedEntry &entry) {
  const uint8_t node_count = forest.run_header(blk, run_idx).node_count;
  if (!entry.is_block_slot()) {
    const uint8_t child = static_cast<uint8_t>(entry.index());
    if (child < blk.retired_count || child >= blk.run_count)
      return {};
    const auto &crh = forest.run_header(blk, child);
    if (crh.is_dead() || crh.is_continuation() || crh.parent_run != run_idx ||
        crh.parent_node >= node_count)
      return {};
    return {&blk, child};
  }
  const uint16_t cslot = entry.index();
  if (cslot >= static_cast<uint16_t>(ForestT::BLOCK_CAPACITY) ||
      forest.handle(cslot).state == 0u)
    return {};
  const auto *cblk =
      forest.block_by_slot(cslot, forest.handle(cslot).generation);
  if (!cblk || !cblk->is_scan() || cblk->parent_slot != blk.slot ||
      cblk->parent_gen != forest.handle(blk.slot).generation ||
      cblk->parent_run != run_idx || cblk->parent_node >= node_count)
    return {};
  for (uint8_t child = cblk->retired_count; child < cblk->run_count; ++child) {
    const auto &crh = forest.run_header(*cblk, child);
    if (crh.parent_run == 0xFFu && !crh.is_dead() && !crh.is_continuation())
      return {cblk, child};
  }
  return {};
}

} // namespace detail

/**
 * @brief Swept SDF polyline stroke over Scan-flagged blocks of BranchGrowth.
 */
struct BranchForest {
  /** @brief Maximum members per Scan group draw (`SCAN_RUN + JOIN_LIMIT`). */
  static constexpr size_t DEFAULT_MAX_LINES =
      static_cast<size_t>(Animation::BRANCH_DEFAULT_SCAN_RUN) +
      static_cast<size_t>(Animation::BRANCH_DEFAULT_SCAN_JOIN_LIMIT);

  /**
   * @brief Rasterizes visible Scan blocks in @p forest as `SDF::Polyline` groups.
   * @tparam W Canvas width in columns.
   * @tparam H Canvas height in rows.
   * @tparam MAX_LINES Maximum members in a single Polyline draw.
   * @tparam OrientationCAP Pose history capacity of @p orientation.
   * @tparam ForestT Animation::BranchGrowth specialization.
   * @tparam PipelineT Scan pipeline (DirectAntiAliasSink or typed pipeline).
   * @tparam ShadeColorFn Callable `(BranchFadeCurve, float age_norm, float noise, float depth_norm, float root_hue, uint8_t generation, float energy) -> Color4` returning the base color.
   *   The scan multiplies its alpha by the run's fade, glow gain and width profile.
   * @param forest Branching growth forest.
   * @param pipeline Destination pipeline.
   * @param canvas Destination canvas and active clip band.
   * @param style Width, taper, and glow parameters.
   * @param shade_color Color evaluator per pixel.
   * @param orientation Optional world orientation. Rotates members and
   *        overrides the canvas's column basis under temporal sampling.
   * @param out_stats Optional telemetry sink for tests/profiling.
   */
  template <int W, int H, size_t MAX_LINES = DEFAULT_MAX_LINES,
            int OrientationCAP = 1, typename ForestT, typename PipelineT,
            typename ShadeColorFn>
  static HS_HOT_FLASH_MEMBER void
  draw(const ForestT &forest, PipelineT &pipeline, Canvas &canvas,
       const BranchScanStyle &style, ShadeColorFn &&shade_color,
       const math::Orientation<OrientationCAP> *orientation = nullptr,
       BranchScanDrawStats *out_stats = nullptr) {
    static_assert(MAX_LINES >= 2u, "BranchForest MAX_LINES must be >= 2");
    static_assert(
        sizeof(Scan::ColumnBasisTable<W, H>) +
                MAX_LINES * (sizeof(SDF::PolylineMember) +
                             sizeof(detail::BranchScanMemberMeta)) <=
            DEFAULT_SCRATCH_A_SIZE,
        "Scan::BranchForest scratch A allocation exceeds DEFAULT_SCRATCH_A_SIZE");
    static_assert(
        4u * sizeof(SDF::SpanBuffer<MAX_LINES>) <= DEFAULT_SCRATCH_B_SIZE,
        "Scan::BranchForest span buffers exceed DEFAULT_SCRATCH_B_SIZE");

    auto require_capacity = [](size_t nodes, size_t joins) {
      HS_CHECK(nodes + joins <= MAX_LINES,
               "Scan::BranchForest: forest scan limits exceed MAX_LINES");
    };
    require_capacity(forest.scan_run_limit_value(),
                     forest.scan_join_limit_value());

    constexpr float INV_TIME =
        1.0f / static_cast<float>(Animation::BRANCH_TIME_SCALE);
    const uint32_t frame_start_q8 = forest.frame_start_q8();
    const uint32_t frame_end_q8 = forest.frame_end_q8();
    const float frame_span = static_cast<float>(static_cast<int32_t>(
                                 frame_end_q8 - frame_start_q8)) *
                             INV_TIME;

    ScratchScope scratch_a(scratch_arena_a);
    Scan::ColumnBasis col_basis{};
    const math::Quaternion current_rot =
        orientation ? orientation->get() : math::Quaternion();
    const bool rot_active = orientation && !(fabsf(current_rot.v.x) < 1e-6f &&
                                             fabsf(current_rot.v.y) < 1e-6f &&
                                             fabsf(current_rot.v.z) < 1e-6f);
    const math::RotationMatrix rot_mat(current_rot);
    if (orientation && !Spacetime::flat_surface()) {
      col_basis =
          Scan::prepare_column_basis<W, H>(scratch_arena_a, *orientation);
    } else if (canvas.column_basis()) {
      col_basis = *canvas.column_basis();
    }
    const Scan::ColumnBasis *active_cb =
        (col_basis.azimuth || col_basis.birth > 0.0f) ? &col_basis : nullptr;

    auto *members =
        scratch_a.get_arena().allocate_n<SDF::PolylineMember>(MAX_LINES);
    auto *metas =
        scratch_a.get_arena().allocate_n<detail::BranchScanMemberMeta>(
            MAX_LINES);

    constexpr float PIXEL_RAD = math::PI_F / static_cast<float>(H);
    constexpr float LAT_QUANTUM = Animation::detail::LAT_QUANTUM;
    float glow_radius[Animation::BRANCH_GENERATION_COUNT]{};
    float authored_half[Animation::BRANCH_GENERATION_COUNT]{};
    float cos_th_pad[Animation::BRANCH_GENERATION_COUNT]{};
    float sin_th_pad[Animation::BRANCH_GENERATION_COUNT]{};
    for (int g = 0; g < Animation::BRANCH_GENERATION_COUNT; ++g) {
      const float taper = powf(fmaxf(0.12f, 1.0f - style.width_taper * 0.45f),
                               static_cast<float>(g));
      authored_half[g] = style.line_width * taper * PIXEL_RAD;
      glow_radius[g] = fmaxf(
          PIXEL_RAD, authored_half[g] * (1.0f + 0.35f * style.glow_intensity));
      const float th_pad = SDF::Line::scan_pad(glow_radius[g]);
      cos_th_pad[g] = cosf(th_pad);
      sin_th_pad[g] = sinf(th_pad);
    }

    const auto member_meta =
        [&](const SDF::Line &line, uint32_t birth_a, uint32_t birth_b,
            uint8_t noise_a, uint8_t noise_b, float life_frames, float energy,
            float root_hue, float depth_norm, uint8_t gen,
            Animation::BranchFadeCurve curve) HS_HOT_INLINE {
          const float age_a = static_cast<float>(static_cast<int32_t>(
                                  frame_start_q8 - birth_a)) *
                              INV_TIME;
          const float age_b = static_cast<float>(static_cast<int32_t>(
                                  frame_start_q8 - birth_b)) *
                              INV_TIME;
          const float noise_start =
              static_cast<float>(noise_a) * (1.0f / 127.0f);
          const float noise_end = static_cast<float>(noise_b) * (1.0f / 127.0f);
          return detail::BranchScanMemberMeta{
              .world_a = line.a,
              .edge_a = line.edge_a,
              .world_b = line.b,
              .arc_len = line.len,
              .start_age_a = age_a,
              .age_delta = age_b - age_a,
              .noise_a = noise_start,
              .noise_delta = noise_end - noise_start,
              .life_frames = life_frames,
              .energy = energy,
              .glow_gain =
                  ForestT::sample_glow_gain(style.glow_intensity, energy),
              .root_hue = root_hue,
              .depth_norm = depth_norm,
              .authored_half = authored_half[gen],
              .generation = gen,
              .fade_curve = curve,
          };
        };

    const ClipRegion &cr = source_clip<W, H>(pipeline, canvas);
    const bool clip_active = !cr.is_full();
    float sweep_pad = active_cb ? active_cb->sweep_arc : 0.0f;
    if (clip_active && active_cb && active_cb->azimuth &&
        (!orientation || Spacetime::flat_surface()))
      sweep_pad += active_cb->drift.length();
    const int clip_y_lo = cr.render_y_start();
    const int clip_y_hi = cr.render_y_end() - 1;

    auto xform = [&](const math::Vector &p) HS_HOT_INLINE -> math::Vector {
      return rot_active ? rot_mat.apply(p) : p;
    };

    auto scan_line = [&](const math::Vector &a, const math::Vector &b,
                         float glow, uint8_t gen, float lat_a, float lat_b,
                         const Animation::BranchScanNode &node, float arc_len)
                         HS_HOT_INLINE -> SDF::Line {
      if (rot_active)
        return SDF::Line::from_scan_rotated(a, b, glow, cos_th_pad[gen],
                                            sin_th_pad[gen], arc_len);
      return SDF::Line::from_scan_stored(
          a, b, glow, cos_th_pad[gen], sin_th_pad[gen], lat_a, lat_b,
          LAT_QUANTUM, Animation::detail::decode_az_i16(node.cap_az_i16),
          arc_len, node.turn_flag != 0u);
    };

    // First member end of the run continuing `run_idx`, once it has begun.
    auto continuation_end = [&](const Animation::BranchBlockHeader &blk,
                                uint8_t run_idx, math::Vector &out_end)
                                HS_HOT_FLASH_MEMBER -> bool {
      // Forks can separate a run and its continuation in death order.
      for (uint8_t nr = static_cast<uint8_t>(run_idx + 1u); nr < blk.run_count;
           ++nr) {
        const auto &nrh = forest.run_header(blk, nr);
        if (!nrh.is_continuation() || nrh.is_dead() ||
            nrh.parent_run != run_idx || nrh.node_count == 0u)
          continue;
        detail::DecodedMemberEnd ndm{};
        if (!detail::decode_first_member(forest, blk, nr, ndm) ||
            ndm.birth_a >= frame_end_q8)
          return false;
        out_end = ndm.local_b;
        return true;
      }
      return false;
    };

    auto child_first_member_eligible =
        [&](const Animation::BranchBlockHeader &cblk, uint8_t crun_idx,
            detail::DecodedMemberEnd &dm, float &out_weight)
            HS_HOT_FLASH_MEMBER -> bool {
      const auto &crh = forest.run_header(cblk, crun_idx);
      if (crh.is_dead() || crh.is_continuation())
        return false;
      if (!detail::decode_first_member(forest, cblk, crun_idx, dm))
        return false;
      // Growing members draw alone, never joined.
      if (dm.birth_b > frame_start_q8)
        return false;
      const uint32_t life_q8 = forest.run_life_q8(cblk, crh.generation());
      const float age_norm = static_cast<float>(static_cast<int32_t>(
                                 frame_start_q8 - dm.birth_b)) /
                             static_cast<float>(life_q8);
      out_weight = ForestT::fade_alpha(cblk.fade_curve(), age_norm);
      return out_weight > 0.0f;
    };

    auto is_joined_to_parent =
        [&](const Animation::BranchBlockHeader &cblk, uint8_t crun_idx,
            math::Vector &out_split_plane_world, bool &out_has_split_plane)
            HS_HOT_FLASH_MEMBER -> bool {
      const auto &crh = forest.run_header(cblk, crun_idx);
      if (crh.is_continuation() || crh.is_dead())
        return false;

      const Animation::BranchBlockHeader *pblk = nullptr;
      uint8_t prun_idx = 0xFFu;
      uint16_t entry_index = cblk.slot;
      if (crh.parent_run != 0xFFu) {
        if (crh.parent_run < cblk.retired_count ||
            crh.parent_run >= cblk.run_count)
          return false;
        pblk = &cblk;
        prun_idx = crh.parent_run;
        entry_index = crun_idx;
      } else {
        if (!forest.resolve_block_parent(cblk, pblk))
          return false;
        prun_idx = cblk.parent_run;
      }
      if (!pblk->is_scan() || prun_idx < pblk->retired_count ||
          prun_idx >= pblk->run_count)
        return false;
      const auto &prh = forest.run_header(*pblk, prun_idx);
      if (prh.is_dead() || forest.run_start_q8(*pblk, prh) >= frame_end_q8)
        return false;

      const auto parent = forest.scan_run(*pblk, prun_idx);
      const auto &pgrp = parent.group;
      const auto *jents = parent.joined;
      bool found = false;
      for (uint8_t j = 0u; j < pgrp.joined_cap && !found; ++j) {
        if (jents[j].is_empty() || jents[j].index() != entry_index)
          continue;
        const detail::JoinedRun child =
            detail::resolve_joined(forest, *pblk, prun_idx, jents[j]);
        found = child.block == &cblk && child.run == crun_idx;
      }
      if (!found)
        return false;

      detail::DecodedMemberEnd dm{};
      float w = 0.0f;
      if (!child_first_member_eligible(cblk, crun_idx, dm, w))
        return false;
      out_has_split_plane = false;
      if (dm.has_next) {
        out_split_plane_world = detail::branch_turn_bisector(
            xform(dm.local_a), xform(dm.local_b), xform(dm.local_next_end),
            out_has_split_plane);
      }
      return true;
    };

    const auto prepare_polyline = [](SDF::Polyline<MAX_LINES> &poly,
                                     const SDF::PolylineMember *slice,
                                     uint8_t count) HS_HOT_INLINE {
      if (count != 1u || !poly.bind_single(slice))
        poly.finalize(slice, count);
    };

    auto run_raster = [&](const SDF::Polyline<MAX_LINES> &shape,
                          const detail::BranchScanMemberMeta
                              *shape_metas) HS_HOT_FLASH_MEMBER {
      const float glow = style.glow_intensity;
      auto shader = [&](const math::Vector &, Fragment &f,
                        float time) HS_HOT_FLASH_MEMBER {
        const int idx = hs::clamp(static_cast<int>(f.v3 + 0.5f), 0,
                                  static_cast<int>(MAX_LINES) - 1);
        const detail::BranchScanMemberMeta &mm = shape_metas[idx];
        if (mm.start_age_a + time * frame_span < 0.0f) {
          f.color = Color4(Pixel(), 0.0f);
          return;
        }
        float u = 0.0f;
        if (mm.arc_len > 1e-5f) {
          const float tangent = math::dot(f.pos, mm.edge_a);
          const float dot_a = math::dot(f.pos, mm.world_a);
          float arc = tangent < 0.0f ? -1.0f : math::fast_atan2(tangent, dot_a);
          if (arc < 0.0f || arc > mm.arc_len)
            arc = math::dot(f.pos, mm.world_b) > dot_a ? mm.arc_len : 0.0f;
          u = hs::clamp(arc / mm.arc_len, 0.0f, 1.0f);
        }
        const float age_start = mm.start_age_a + mm.age_delta * u;
        const float age_frames = age_start + time * frame_span;
        const auto [age_norm, fade] =
            ForestT::sample_fade(mm.fade_curve, age_frames, mm.life_frames);
        const float alpha = fade * mm.glow_gain;
        if (alpha <= 0.0f) {
          f.color = Color4(Pixel(), 0.0f);
          return;
        }
        const float nval = mm.noise_a + mm.noise_delta * u;
        Color4 c = shade_color(mm.fade_curve, age_norm, nval, mm.depth_norm,
                               mm.root_hue, mm.generation, mm.energy);
        float profile_scale = 1.0f;
        if (glow_radius[mm.generation] <= PIXEL_RAD * 1.001f) {
          profile_scale = fminf(1.0f, mm.authored_half / PIXEL_RAD);
        } else {
          const float shrink = 1.0f - 0.55f * (age_norm * age_norm);
          const float core_half = fmaxf(PIXEL_RAD, mm.authored_half * shrink);
          const float t_core = hs::clamp(1.0f - f.v1 / core_half, 0.0f, 1.0f);
          const float core_boost = 0.72f + 0.28f * glow * (t_core * t_core);
          profile_scale = fminf(1.0f, core_boost);
        }
        c.alpha *= alpha * profile_scale;
        f.color = c;
      };
      if constexpr (!pulls_back_world<PipelineT>) {
        if (!Spacetime::flat_surface()) {
          const Scan::ColumnBasis meridian{};
          Scan::rasterize_column_time_flash<W, H, false>(
              pipeline, canvas, shape, shader, canvas.debug(),
              active_cb ? *active_cb : meridian);
          return;
        }
      }
      Scan::ColumnBasisScope cb_scope(canvas, col_basis);
      Scan::rasterize<W, H, false>(pipeline, canvas, shape,
                                   ::TimedShaderRef(shader), false);
    };

    for (const Animation::BranchBlockHeader *b = forest.first_block(); b;
         b = forest.next_block(b)) {
      if (!b->is_live() || !b->is_scan())
        continue;

      const float depth_scale = static_cast<float>(b->depth_norm_scale_u8);
      const Animation::BranchFadeCurve curve = b->fade_curve();
      const float root_hue = b->root_hue();

      for (uint8_t r = b->retired_count; r < b->run_count; ++r) {
        const auto &rh = forest.run_header(*b, r);
        if (rh.is_dead() || rh.node_count == 0u)
          continue;

        const uint32_t r_start_q8 = forest.run_start_q8(*b, rh);
        if (r_start_q8 >= frame_end_q8)
          continue;

        if (out_stats)
          ++out_stats->groups_visited;

        const uint8_t gen = rh.generation();
        const float gen_glow = glow_radius[gen];
        const auto run = forest.scan_run(*b, r);
        const auto &grp = run.group;
        require_capacity(rh.node_count - static_cast<size_t>(rh.owns_first()),
                         grp.joined_cap);

        // Coarse group clip-band cull before expanding any members.
        if (clip_active) {
          float g_phi_lo = 0.0f, g_phi_hi = math::PI_F;
          const float pad =
              gen_glow + SDF::BOUNDS_MARGIN + sweep_pad + LAT_QUANTUM;
          if (!rot_active) {
            const float lmin =
                Animation::detail::decode_lat_i16(grp.phi_min_i16);
            const float lmax =
                Animation::detail::decode_lat_i16(grp.phi_max_i16);
            g_phi_lo = fmaxf(0.0f, (0.5f * math::PI_F - lmax) - pad);
            g_phi_hi = fminf(math::PI_F, (0.5f * math::PI_F - lmin) + pad);
          } else {
            const math::Vector w_axis =
                rot_mat.apply(Animation::branch_decode_octahedral(
                    grp.cap_oct_x, grp.cap_oct_y));
            const float c_phi =
                math::fast_acos(hs::clamp(w_axis.y, -1.0f, 1.0f));
            const float c_rad =
                (static_cast<float>(grp.cap_radius_u16) * (1.0f / 65535.0f)) *
                    math::PI_F +
                SDF::MOVED_AXIS_SLACK;
            g_phi_lo = fmaxf(0.0f, c_phi - c_rad - pad);
            g_phi_hi = fminf(math::PI_F, c_phi + c_rad + pad);
          }
          const SDF::Bounds gb = SDF::phi_bounds_to_rows<H>(g_phi_lo, g_phi_hi);
          if (gb.y_max < clip_y_lo || gb.y_min > clip_y_hi) {
            bool joined_reaches = false;
            if (grp.joined_cap > 0u) {
              // A joined child can reach one simplified member plus the widest
              // stroke's glow past the group.
              const float reach_pad =
                  Animation::BRANCH_SCAN_SIMPLIFY_MAX_ARC + glow_radius[0];
              const SDF::Bounds jgb = SDF::phi_bounds_to_rows<H>(
                  fmaxf(0.0f, g_phi_lo - reach_pad),
                  fminf(math::PI_F, g_phi_hi + reach_pad));
              joined_reaches =
                  !(jgb.y_max < clip_y_lo || jgb.y_min > clip_y_hi);
            }
            if (!joined_reaches) {
              if (out_stats)
                ++out_stats->groups_culled;
              continue;
            }
          }
        }

        math::Vector parent_split_plane{};
        bool has_parent_split_plane = false;
        const bool skip_first_member = is_joined_to_parent(
            *b, r, parent_split_plane, has_parent_split_plane);

        const float arc_unit =
            Animation::detail::decode_arc_unit(grp.arc_unit_code);
        const uint32_t life_q8 = forest.run_life_q8(*b, gen);
        const float life_frames = static_cast<float>(life_q8) * INV_TIME;
        const float energy = rh.energy();
        const float depth_norm =
            fminf(1.0f, static_cast<float>(gen) / depth_scale);
        const uint32_t unit_q8 = rh.time_unit_q8();

        // Collect all nodes & member spans of this run (up to MAX_LINES).
        math::Vector prev_local_p{};
        uint32_t prev_birth_q8 = r_start_q8;
        uint8_t prev_noise_u7 = 0u;
        float prev_lat_rad = 0.0f;
        uint32_t run_cum_units = 0u;
        uint8_t node_start = 0u;

        // Track boundary positions for adjacent-draw bisector planes.
        math::Vector prev_draw_before_p{};
        bool has_prev_draw_plane = false;
        math::Vector prev_draw_anchor_p{};

        if (rh.owns_first()) {
          const auto sn0 = run.node(0u);
          run_cum_units += sn0.base.hop_units;
          prev_local_p = sn0.base.pos();
          prev_birth_q8 = r_start_q8 + run_cum_units * unit_q8;
          prev_noise_u7 = static_cast<uint8_t>(sn0.base.noise_and_end & 0x7Fu);
          prev_lat_rad = Animation::detail::decode_lat_i16(sn0.lat_i16);
          node_start = 1u;
        } else {
          prev_local_p = detail::decode_parent_join(
              forest, *b, rh, prev_birth_q8, prev_noise_u7);
          prev_lat_rad = asinf(hs::clamp(prev_local_p.y, -1.0f, 1.0f));
          node_start = 0u;
        }

        // For continuation runs whose previous run is drawn, capture prior member start.
        if (rh.is_continuation() && rh.parent_run >= b->retired_count &&
            rh.parent_run < b->run_count) {
          const auto &prh = forest.run_header(*b, rh.parent_run);
          const uint8_t min_nodes = prh.owns_first() ? 2u : 1u;
          if (!prh.is_dead() && prh.node_count >= min_nodes) {
            const auto parent = forest.scan_run(*b, rh.parent_run);
            bool found_prev = false;
            for (int k = static_cast<int>(prh.node_count) - 2; k >= 0; --k) {
              const auto psn = parent.node(static_cast<uint8_t>(k));
              if (psn.base.member_end() || (prh.owns_first() && k == 0)) {
                prev_draw_before_p = xform(psn.base.pos());
                found_prev = true;
                break;
              }
            }
            if (!found_prev && !prh.owns_first()) {
              uint32_t dummy_b = 0u;
              uint8_t dummy_n = 0u;
              prev_draw_before_p = xform(detail::decode_parent_join(
                  forest, *b, prh, dummy_b, dummy_n));
              found_prev = true;
            }
            if (found_prev) {
              prev_draw_anchor_p = xform(prev_local_p);
              has_prev_draw_plane = true;
            }
          }
        }

        // First member index check (if skipped via join, member 0 was already counted in parent).
        uint8_t member_idx = 0u;
        uint8_t settled_count = 0u;
        // Growing members occupy the scratch tail in traversal order.
        size_t growing_begin = MAX_LINES;
        constexpr bool DIRECT_PIXELS =
            std::is_same_v<PipelineT,
                           Filter::Screen::DirectAntiAliasSink<W, H>>;
        math::Vector settled_tail_plane{};
        bool has_settled_tail_plane = false;

        math::Vector first_settled_next_end{};
        bool have_first_settled = false;
        math::Vector prev_settled_start{};
        math::Vector prev_settled_end{};

        for (uint8_t k = node_start;
             k < rh.node_count && prev_birth_q8 < frame_end_q8; ++k) {
          const auto sn = run.node(k);
          run_cum_units += sn.base.hop_units;
          const uint32_t cur_birth_q8 = r_start_q8 + run_cum_units * unit_q8;
          const bool is_end = sn.base.member_end() || (k + 1u == rh.node_count);
          if (!is_end)
            continue;

          const math::Vector cur_local_p = sn.base.pos();
          const uint8_t cur_noise_u7 =
              static_cast<uint8_t>(sn.base.noise_and_end & 0x7Fu);
          const float cur_lat_rad =
              Animation::detail::decode_lat_i16(sn.lat_i16);

          const bool skip_this = (member_idx == 0u && skip_first_member);
          ++member_idx;

          const bool growing_now = (cur_birth_q8 > frame_start_q8);
          const float age_youngest_norm =
              static_cast<float>(
                  static_cast<int32_t>(frame_start_q8 - cur_birth_q8)) /
              static_cast<float>(life_q8);
          const float clamped_young_norm =
              growing_now ? 0.0f : hs::clamp(age_youngest_norm, 0.0f, 1.0f);
          const float w = growing_now
                              ? 1.0f
                              : ForestT::fade_alpha(curve, clamped_young_norm);

          if (!skip_this && (growing_now || w > 0.0f)) {
            const float arc_len =
                fminf(static_cast<float>(sn.arc_units) * arc_unit, math::PI_F);
            const math::Vector wa = xform(prev_local_p);
            const math::Vector wb = xform(cur_local_p);
            const SDF::Line line = scan_line(
                wa, wb, gen_glow, gen, prev_lat_rad, cur_lat_rad, sn, arc_len);

            SDF::PolylineMember pm{};
            pm.line = line;
            pm.weight = w;
            auto meta = member_meta(line, prev_birth_q8, cur_birth_q8,
                                    prev_noise_u7, cur_noise_u7, life_frames,
                                    energy, root_hue, depth_norm, gen, curve);

            if (growing_now) {
              if (growing_begin < MAX_LINES) {
                auto &prev = members[growing_begin];
                bool valid = false;
                const auto plane = detail::branch_turn_bisector(
                    metas[growing_begin].world_a, wa, wb, valid);
                if (valid) {
                  const uint8_t prev_clips = prev.clip_count;
                  detail::maybe_attach_clip_plane(prev, -plane, true);
                  detail::maybe_attach_clip_plane(pm, plane, false);
                  if constexpr (DIRECT_PIXELS)
                    meta.split_from_previous =
                        prev.clip_count > prev_clips && pm.clip_count > 0u;
                }
              } else if (have_first_settled) {
                settled_tail_plane = detail::branch_turn_bisector(
                    prev_settled_start, prev_settled_end, wb,
                    has_settled_tail_plane);
                if (has_settled_tail_plane)
                  detail::maybe_attach_clip_plane(pm, settled_tail_plane,
                                                  false);
              } else if (has_parent_split_plane) {
                detail::maybe_attach_clip_plane(pm, parent_split_plane, false);
              } else if (has_prev_draw_plane) {
                bool valid_prev = false;
                const auto plane = detail::branch_turn_bisector(
                    prev_draw_before_p, prev_draw_anchor_p, wb, valid_prev);
                if (valid_prev)
                  detail::maybe_attach_clip_plane(pm, plane, false);
              }
              --growing_begin;
              members[growing_begin] = pm;
              metas[growing_begin] = meta;
            } else {
              if (!have_first_settled) {
                have_first_settled = true;
                first_settled_next_end = wb;
              }
              prev_settled_start = wa;
              prev_settled_end = wb;
              members[settled_count] = pm;
              metas[settled_count] = meta;
              ++settled_count;
            }
          }

          prev_local_p = cur_local_p;
          prev_birth_q8 = cur_birth_q8;
          prev_noise_u7 = cur_noise_u7;
          prev_lat_rad = cur_lat_rad;
        }

        // A distant member can fold back across the joint's bisector.
        const auto clip_settled = [&](const math::Vector &plane,
                                      bool at_tail) HS_HOT_INLINE {
          float remaining = 2.0f * gen_glow;
          for (uint8_t i = 0u; i < settled_count && remaining > 0.0f; ++i) {
            auto &member = members[at_tail ? settled_count - 1u - i : i];
            detail::maybe_attach_clip_plane(member, plane, at_tail);
            remaining -= member.line.len;
          }
        };
        if (settled_count > 0u) {
          if (has_parent_split_plane) {
            clip_settled(parent_split_plane, false);
          } else if (has_prev_draw_plane) {
            bool valid_prev = false;
            const math::Vector n_from_prev = detail::branch_turn_bisector(
                prev_draw_before_p, prev_draw_anchor_p, first_settled_next_end,
                valid_prev);
            if (valid_prev)
              clip_settled(n_from_prev, false);
          }
          if (has_settled_tail_plane)
            clip_settled(-settled_tail_plane, true);
        }

        const bool growing_tail = growing_begin < MAX_LINES;
        math::Vector next_end{};
        if ((settled_count > 0u || growing_tail) &&
            prev_birth_q8 < frame_end_q8 && continuation_end(*b, r, next_end)) {
          bool valid = false;
          const auto plane = detail::branch_turn_bisector(
              growing_tail ? metas[growing_begin].world_a : prev_settled_start,
              growing_tail ? metas[growing_begin].world_b : prev_settled_end,
              xform(next_end), valid);
          if (valid) {
            if (growing_tail) {
              detail::maybe_attach_clip_plane(members[growing_begin], -plane,
                                              true);
            } else {
              clip_settled(-plane, true);
            }
          }
        }

        // Attach first member of each active joined child into this group.
        uint8_t joined_added = 0u;
        if (grp.joined_cap > 0u) {
          const auto *jents = run.joined;
          for (uint8_t j = 0u; j < grp.joined_cap; ++j) {
            if (jents[j].is_empty())
              continue;
            const auto [cblk, crun_idx] =
                detail::resolve_joined(forest, *b, r, jents[j]);
            if (!cblk) {
              if (out_stats)
                ++out_stats->stale_joins_skipped;
              continue;
            }
            detail::DecodedMemberEnd dm{};
            float cw = 0.0f;
            if (!child_first_member_eligible(*cblk, crun_idx, dm, cw))
              continue;

            const auto &crh = forest.run_header(*cblk, crun_idx);
            const uint8_t cgen = crh.generation();
            const float cglow = glow_radius[cgen];
            const float arc_len =
                fminf(static_cast<float>(dm.end_sn.arc_units) * dm.arc_unit,
                      math::PI_F);
            const math::Vector wa = xform(dm.local_a);
            const math::Vector wb = xform(dm.local_b);
            const float c_lat_b =
                Animation::detail::decode_lat_i16(dm.end_sn.lat_i16);
            const SDF::Line cline = scan_line(wa, wb, cglow, cgen, dm.lat_a_rad,
                                              c_lat_b, dm.end_sn, arc_len);

            SDF::PolylineMember cpm{};
            cpm.line = cline;
            cpm.weight = cw;
            if (dm.has_next ||
                continuation_end(*cblk, crun_idx, dm.local_next_end)) {
              bool valid_cjoin = false;
              const math::Vector n_to_cnext = detail::branch_turn_bisector(
                  wa, wb, xform(dm.local_next_end), valid_cjoin);
              if (valid_cjoin)
                detail::maybe_attach_clip_plane(cpm, -n_to_cnext, true);
            }

            const uint32_t clife_q8 = forest.run_life_q8(*cblk, cgen);
            members[settled_count] = cpm;
            const float child_depth =
                fminf(1.0f, static_cast<float>(cgen) /
                                static_cast<float>(cblk->depth_norm_scale_u8));
            metas[settled_count] = member_meta(
                cline, dm.birth_a, dm.birth_b, dm.noise_a_u7,
                static_cast<uint8_t>(dm.end_sn.base.noise_and_end & 0x7Fu),
                static_cast<float>(clife_q8) * INV_TIME, crh.energy(),
                cblk->root_hue(), child_depth, cgen, cblk->fade_curve());
            ++settled_count;
            ++joined_added;
          }
        }

        // Without joined children all members share one radius and
        // chain, so equal weight lets distance alone decide ownership.
        if (joined_added == 0u) {
          for (uint8_t m = 0u; m < settled_count; ++m)
            members[m].weight = 1.0f;
        }

        if (settled_count > 0u) {
          SDF::Polyline<MAX_LINES> poly;
          prepare_polyline(poly, members, settled_count);
          if (out_stats) {
            ++out_stats->groups_drawn;
            out_stats->expanded_members += settled_count;
            if (settled_count > out_stats->max_group_members)
              out_stats->max_group_members = settled_count;
          }
          run_raster(poly, metas);
        }

        for (size_t end = MAX_LINES; end > growing_begin;) {
          uint8_t count = 1u;
          if constexpr (DIRECT_PIXELS) {
            if (!canvas.debug() && end - growing_begin >= 2u &&
                metas[end - 2u].split_from_previous)
              count = 2u;
          }
          end -= count;
          SDF::Polyline<MAX_LINES> gpoly;
          prepare_polyline(gpoly, members + end, count);
          if (out_stats) {
            ++out_stats->growing_draws;
            out_stats->expanded_members += count;
          }
          run_raster(gpoly, metas + end);
        }
      }
    }
  }
};

} // namespace Scan
