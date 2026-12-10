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

#include "core/animation/branch_growth.h"
#include "core/animation/orientation.h"
#include "core/math/geometry.h"
#include "core/memory.h"
#include "core/platform/attributes.h"
#include "core/render/canvas.h"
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
  uint32_t growing_draws = 0u;     ///< Standalone 1-member growing draws.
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
  float start_age_b = 0.0f;   ///< Age at frame start at world_b, frames.
  float noise_a = 0.0f;       ///< Normalized [0, 1] noise at world_a.
  float noise_b = 0.0f;       ///< Normalized [0, 1] noise at world_b.
  float life_frames = 1.0f;   ///< Run lifetime, frames.
  float energy = 1.0f;        ///< Run energy in [0, 1].
  float root_hue = 0.0f;      ///< Root lineage hue in [0, 1).
  float depth_norm = 0.0f;    ///< Clamped generation / depth_norm_scale.
  float authored_half = 0.0f; ///< Tapered authored half-width in radians.
  uint8_t generation = 0u;    ///< Generation depth.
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

/** @brief Prepares the SDF line for a rotated branch arc.
 * @param a Rotated first endpoint.
 * @param b Rotated second endpoint.
 * @param th Stroke half-width in radians.
 * @param cos_th_pad Cosine of the padded stroke half-width.
 * @param sin_th_pad Sine of the padded stroke half-width.
 * @param arc_len Arc length in radians.
 * @return Line prepared in raster space. */
HS_HOT_INLINE inline SDF::Line
build_rotated_scan_line(const math::Vector &a, const math::Vector &b, float th,
                        float cos_th_pad, float sin_th_pad, float arc_len) {
  const math::Vector cr = math::cross(a, b);
  const float cr2 = cr.x * cr.x + cr.y * cr.y + cr.z * cr.z;
  const float dot_ab = hs::clamp(math::dot(a, b), -1.0f, 1.0f);
  if (dot_ab < 0.0f || (cr2 >= math::EPS_CROSS_SQ && arc_len > math::PI_F))
    return SDF::Line(a, b, th);

  SDF::Line out;
  out.a = a;
  out.b = b;
  out.thickness = th;
  if (cr2 < math::EPS_CROSS_SQ) {
    out.len = 0.0f;
    out.n = math::Vector(0, 0, 0);
    out.edge_a = math::Vector(0, 0, 0);
    out.edge_b = math::Vector(0, 0, 0);
  } else {
    out.n = cr * (1.0f / sqrtf(cr2));
    out.edge_a = math::cross(out.n, a);
    out.edge_b = math::cross(b, out.n);
    out.len = fminf(arc_len, math::PI_F);
  }

  const float phi_a = math::fast_acos(hs::clamp(a.y, -1.0f, 1.0f));
  const float phi_b = math::fast_acos(hs::clamp(b.y, -1.0f, 1.0f));
  float phi_lo = fminf(phi_a, phi_b) - SDF::MOVED_AXIS_SLACK;
  float phi_hi = fmaxf(phi_a, phi_b) + SDF::MOVED_AXIS_SLACK;
  if (cr2 >= math::EPS_CROSS_SQ &&
      ((out.edge_a.y > 0.0f) != (-out.edge_b.y > 0.0f))) {
    const float peak = sqrtf(fmaxf(0.0f, 1.0f - out.n.y * out.n.y));
    const bool north_turn =
        (out.edge_a.y > 0.0f) || (out.edge_a.y == 0.0f && out.edge_b.y >= 0.0f);
    const float phi_ext = math::fast_acos(north_turn ? peak : -peak);
    phi_lo = fminf(phi_lo, phi_ext - SDF::MOVED_AXIS_SLACK);
    phi_hi = fmaxf(phi_hi, phi_ext + SDF::MOVED_AXIS_SLACK);
  }
  const float margin = th + SDF::BOUNDS_MARGIN;

  out.mid = math::normalized_or(a + b, math::X_AXIS);
  const float r_val = sqrtf(out.mid.x * out.mid.x + out.mid.z * out.mid.z);
  const float alpha_angle = math::fast_atan2(out.mid.z, out.mid.x);
  const float cos_half = sqrtf(fmaxf(0.0f, 0.5f * (1.0f + dot_ab)));
  const float sin_half = sqrtf(fmaxf(0.0f, 0.5f * (1.0f - dot_ab)));
  constexpr float AZ_QUANTUM = math::PI_F / 32767.0f;
  constexpr float FAST_ATAN2_PAD =
      static_cast<float>(math::FAST_ATAN2_MAX_ERROR);
  const float cap_radius =
      fminf(out.len * 0.5f + th + 3.0f * SDF::ANNULAR_ANGLE_PAD + AZ_QUANTUM +
                FAST_ATAN2_PAD,
            math::PI_F);
  float cos_rad = cos_half * cos_th_pad - sin_half * sin_th_pad;
  float sin_rad = sin_half * cos_th_pad + cos_half * sin_th_pad;
  if (cap_radius >= math::PI_F) {
    cos_rad = -1.0f;
    sin_rad = 0.0f;
  }
  out.cap = {out.mid.y,
             r_val,
             alpha_angle,
             fmaxf(0.0f, phi_lo - margin),
             fminf(math::PI_F, phi_hi + margin),
             cap_radius,
             cos_rad,
             sin_rad};
  out.cap_horiz_valid = r_val >= SDF::MIN_HORIZONTAL_PROJ;
  return out;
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
   * @brief Renders all visible Scan blocks in @p forest through Scan::rasterize.
   * @tparam W Canvas width in columns.
   * @tparam H Canvas height in rows.
   * @tparam MAX_LINES Maximum members in a single Polyline draw.
   * @tparam OrientationCAP Pose history capacity of @p orientation.
   * @tparam ForestT Animation::BranchGrowth specialization.
   * @tparam PipelineT Scan pipeline (DirectAntiAliasSink or typed pipeline).
   * @tparam ShadeColorFn Callable `(BranchFadeCurve, float age_norm, float noise, float depth_norm, float root_hue, uint8_t generation, float energy) -> Color4` returning pre-fade-alpha or post-glow base Color4; the Scan width profile applies glow & alpha scaling.
   * @param forest Branching growth forest.
   * @param pipeline Destination pipeline.
   * @param canvas Destination canvas and active clip band.
   * @param style Width, taper, and glow parameters.
   * @param shade_color Color evaluator per pixel.
   * @param orientation Optional world orientation; rotates members when set and installs Scan::ColumnBasis under temporal sampling.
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
        (col_basis.azimuth || col_basis.birth > 0.0f) ? &col_basis
                                                      : canvas.column_basis();
    const float sweep_pad = active_cb ? active_cb->sweep_arc : 0.0f;

    auto *members =
        scratch_a.get_arena().allocate_n<SDF::PolylineMember>(MAX_LINES);
    auto *metas =
        scratch_a.get_arena().allocate_n<detail::BranchScanMemberMeta>(
            MAX_LINES);

    constexpr float PIXEL_RAD = math::PI_F / static_cast<float>(H);
    constexpr float LAT_QUANTUM = (0.5f * math::PI_F) / 32767.0f;
    constexpr float AZ_QUANTUM = math::PI_F / 32767.0f;
    float glow_radius[16]{};
    float authored_half[16]{};
    float cos_th_pad[16]{};
    float sin_th_pad[16]{};
    for (int g = 0; g < 16; ++g) {
      const float taper = powf(fmaxf(0.12f, 1.0f - style.width_taper * 0.45f),
                               static_cast<float>(g));
      authored_half[g] = style.line_width * taper * PIXEL_RAD;
      glow_radius[g] = fmaxf(
          PIXEL_RAD, authored_half[g] * (1.0f + 0.35f * style.glow_intensity));
      constexpr float FAST_ATAN2_PAD =
          static_cast<float>(math::FAST_ATAN2_MAX_ERROR);
      const float th_pad = glow_radius[g] + 3.0f * SDF::ANNULAR_ANGLE_PAD +
                           AZ_QUANTUM + FAST_ATAN2_PAD;
      cos_th_pad[g] = cosf(th_pad);
      sin_th_pad[g] = sinf(th_pad);
    }

    const ClipRegion &cr = canvas.clip();
    const bool clip_active = !cr.is_full();
    const int clip_y_lo = cr.render_y_start();
    const int clip_y_hi = cr.render_y_end() - 1;

    auto xform = [&](const math::Vector &p) HS_HOT_INLINE -> math::Vector {
      return rot_active ? rot_mat.apply(p) : p;
    };

    auto decode_parent_join = [&](const Animation::BranchBlockHeader &blk,
                                  const Animation::BranchRunHeader &rh,
                                  uint32_t &out_birth_q8, uint8_t &out_noise_u7)
                                  HS_HOT_INLINE -> math::Vector {
      if (rh.parent_run != 0xFFu && rh.parent_run >= blk.dropped_count &&
          rh.parent_run < blk.run_count) {
        const auto pn =
            forest.read_plot_node(blk, rh.parent_run, rh.parent_node);
        out_noise_u7 = static_cast<uint8_t>(pn.noise_and_end & 0x7Fu);
        out_birth_q8 = forest.run_start_q8(blk, rh);
        return pn.pos();
      }
      const Animation::BranchBlockHeader *pblk = nullptr;
      if (forest.resolve_block_parent(blk, pblk)) {
        const auto pn =
            forest.read_plot_node(*pblk, blk.parent_run, blk.parent_node);
        out_noise_u7 = static_cast<uint8_t>(pn.noise_and_end & 0x7Fu);
        out_birth_q8 = forest.run_start_q8(blk, rh);
        return pn.pos();
      }
      out_noise_u7 = 0u;
      out_birth_q8 = forest.run_start_q8(blk, rh);
      return math::X_AXIS;
    };

    // Decoded endpoints, births and end node of a run's first member.
    struct DecodedMemberEnd {
      math::Vector local_a;
      math::Vector local_b;
      math::Vector local_next_end;
      bool has_next = false;
      Animation::BranchScanNode end_sn{};
      uint32_t birth_a = 0u;
      uint32_t birth_b = 0u;
      uint8_t noise_a_u7 = 0u;
      float lat_a_rad = 0.0f;
      float arc_unit = 0.0f;
      uint8_t end_node_idx = 0u;
    };

    auto decode_first_member = [&](const Animation::BranchBlockHeader &cblk,
                                   uint8_t crun_idx, DecodedMemberEnd &out)
                                   HS_HOT_FLASH_MEMBER -> bool {
      const auto &crh = forest.run_header(cblk, crun_idx);
      if (crh.is_dead() || crh.node_count == 0u)
        return false;
      const auto &grp = forest.scan_group_record(cblk, crun_idx);
      out.arc_unit = Animation::detail::decode_arc_unit(grp.arc_unit_code);
      const uint32_t start_q8 = forest.run_start_q8(cblk, crh);
      const uint32_t unit_q8 = crh.time_unit_q8();
      uint32_t cur_birth = start_q8;

      if (crh.owns_first()) {
        if (crh.node_count < 2u)
          return false;
        const auto sn0 = forest.read_scan_node(cblk, crun_idx, 0u);
        cur_birth += static_cast<uint32_t>(sn0.base.hop_units) * unit_q8;
        out.local_a = sn0.base.pos();
        out.birth_a = cur_birth;
        out.noise_a_u7 = static_cast<uint8_t>(sn0.base.noise_and_end & 0x7Fu);
        out.lat_a_rad = Animation::detail::decode_lat_i16(sn0.lat_i16);
        for (uint8_t k = 1u; k < crh.node_count; ++k) {
          const auto snk = forest.read_scan_node(cblk, crun_idx, k);
          cur_birth += static_cast<uint32_t>(snk.base.hop_units) * unit_q8;
          if (snk.base.member_end() || k + 1u == crh.node_count) {
            out.end_sn = snk;
            out.local_b = snk.base.pos();
            out.birth_b = cur_birth;
            out.end_node_idx = k;
            break;
          }
        }
      } else {
        out.local_a =
            decode_parent_join(cblk, crh, out.birth_a, out.noise_a_u7);
        out.lat_a_rad = asinf(hs::clamp(out.local_a.y, -1.0f, 1.0f));
        for (uint8_t k = 0u; k < crh.node_count; ++k) {
          const auto snk = forest.read_scan_node(cblk, crun_idx, k);
          cur_birth += static_cast<uint32_t>(snk.base.hop_units) * unit_q8;
          if (snk.base.member_end() || k + 1u == crh.node_count) {
            out.end_sn = snk;
            out.local_b = snk.base.pos();
            out.birth_b = cur_birth;
            out.end_node_idx = k;
            break;
          }
        }
      }

      out.has_next = false;
      for (uint8_t k = static_cast<uint8_t>(out.end_node_idx + 1u);
           k < crh.node_count; ++k) {
        const auto snk = forest.read_scan_node(cblk, crun_idx, k);
        if (snk.base.member_end() || k + 1u == crh.node_count) {
          out.local_next_end = snk.base.pos();
          out.has_next = true;
          break;
        }
      }
      return true;
    };

    auto child_first_member_eligible =
        [&](const Animation::BranchBlockHeader &cblk, uint8_t crun_idx,
            DecodedMemberEnd &dm, float &out_weight)
            HS_HOT_FLASH_MEMBER -> bool {
      const auto &crh = forest.run_header(cblk, crun_idx);
      if (crh.is_dead() || crh.is_continuation())
        return false;
      if (!decode_first_member(cblk, crun_idx, dm))
        return false;
      // Growing members draw alone, never joined.
      if (dm.birth_b > frame_start_q8)
        return false;
      const uint32_t life_q8 = forest.run_life_q8(cblk, crh.generation());
      const float age_norm = static_cast<float>(static_cast<int32_t>(
                                 frame_start_q8 - dm.birth_b)) /
                             static_cast<float>(life_q8 > 0u ? life_q8 : 1u);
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
      uint8_t pnode_idx = 0xFFu;
      bool in_same_block = false;
      if (crh.parent_run != 0xFFu) {
        if (crh.parent_run < cblk.retired_count ||
            crh.parent_run >= cblk.run_count)
          return false;
        pblk = &cblk;
        prun_idx = crh.parent_run;
        pnode_idx = crh.parent_node;
        in_same_block = true;
      } else {
        if (crun_idx != 0u || !forest.resolve_block_parent(cblk, pblk))
          return false;
        prun_idx = cblk.parent_run;
        pnode_idx = cblk.parent_node;
      }
      if (!pblk->is_scan() || prun_idx < pblk->retired_count ||
          prun_idx >= pblk->run_count)
        return false;
      const auto &prh = forest.run_header(*pblk, prun_idx);
      if (prh.is_dead() || pnode_idx >= prh.node_count ||
          forest.run_start_q8(*pblk, prh) >= frame_end_q8)
        return false;

      const auto &pgrp = forest.scan_group_record(*pblk, prun_idx);
      const auto *jents = forest.scan_joined_entries(*pblk, prun_idx);
      bool found = false;
      for (uint8_t j = 0u; j < pgrp.joined_cap; ++j) {
        if (jents[j].is_empty())
          continue;
        if (in_same_block && !jents[j].is_block_slot() &&
            jents[j].index() == crun_idx) {
          found = true;
          break;
        }
        if (!in_same_block && jents[j].is_block_slot() &&
            jents[j].index() == cblk.slot) {
          found = true;
          break;
        }
      }
      if (!found)
        return false;

      DecodedMemberEnd dm{};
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

    auto run_raster =
        [&](const SDF::Polyline<MAX_LINES> &shape) HS_HOT_FLASH_MEMBER {
          const float glow = style.glow_intensity;
          auto shader = [&](const math::Vector &, Fragment &f,
                            float time) HS_HOT_FLASH_MEMBER {
            const int idx = hs::clamp(static_cast<int>(f.v3 + 0.5f), 0,
                                      static_cast<int>(MAX_LINES) - 1);
            const detail::BranchScanMemberMeta &mm = metas[idx];
            const float dot_a = math::dot(f.pos, mm.world_a);
            float u = 0.0f;
            if (mm.arc_len > 1e-5f) {
              float arc = math::fast_atan2(math::dot(f.pos, mm.edge_a), dot_a);
              if (arc < 0.0f || arc > mm.arc_len)
                arc = math::dot(f.pos, mm.world_b) > dot_a ? mm.arc_len : 0.0f;
              u = hs::clamp(arc / mm.arc_len, 0.0f, 1.0f);
            }
            const float age_start =
                mm.start_age_a + (mm.start_age_b - mm.start_age_a) * u;
            const float age_frames = age_start + time * frame_span;
            if (age_frames < 0.0f || age_frames >= mm.life_frames) {
              f.color = Color4(Pixel(), 0.0f);
              return;
            }
            const float age_norm = age_frames / mm.life_frames;
            const float fade = ForestT::fade_alpha(mm.fade_curve, age_norm);
            if (fade <= 0.0f) {
              f.color = Color4(Pixel(), 0.0f);
              return;
            }
            const float nval = mm.noise_a + (mm.noise_b - mm.noise_a) * u;
            Color4 c = shade_color(mm.fade_curve, age_norm, nval, mm.depth_norm,
                                   mm.root_hue, mm.generation, mm.energy);
            const float energy_boost = hs::clamp(
                0.45f + 0.55f * glow * (0.65f + 0.35f * mm.energy), 0.0f, 1.0f);
            float profile_scale = 1.0f;
            if (f.size <= PIXEL_RAD * 1.001f) {
              profile_scale = fminf(1.0f, mm.authored_half / PIXEL_RAD);
            } else {
              const float shrink = 1.0f - 0.55f * (age_norm * age_norm);
              const float core_half =
                  fmaxf(PIXEL_RAD, mm.authored_half * shrink);
              const float t_core =
                  hs::clamp(1.0f - f.v1 / core_half, 0.0f, 1.0f);
              const float core_boost = 0.72f + 0.28f * glow * (t_core * t_core);
              profile_scale = fminf(1.0f, core_boost);
            }
            c.alpha *= fade * energy_boost * profile_scale;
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

      const uint8_t dnorm_div =
          b->depth_norm_scale_u8 > 0u ? b->depth_norm_scale_u8 : 1u;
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
        const auto &grp = forest.scan_group_record(*b, r);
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
              // Joined children can extend by up to ~0.4 rad + child thickness.
              const float reach_pad =
                  Animation::BRANCH_SCAN_SIMPLIFY_MAX_ARC + gen_glow;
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
        const float depth_norm = fminf(1.0f, static_cast<float>(gen) /
                                                 static_cast<float>(dnorm_div));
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
          const auto sn0 = forest.read_scan_node(*b, r, 0u);
          run_cum_units += sn0.base.hop_units;
          prev_local_p = sn0.base.pos();
          prev_birth_q8 = r_start_q8 + run_cum_units * unit_q8;
          prev_noise_u7 = static_cast<uint8_t>(sn0.base.noise_and_end & 0x7Fu);
          prev_lat_rad = Animation::detail::decode_lat_i16(sn0.lat_i16);
          node_start = 1u;
        } else {
          prev_local_p =
              decode_parent_join(*b, rh, prev_birth_q8, prev_noise_u7);
          prev_lat_rad = asinf(hs::clamp(prev_local_p.y, -1.0f, 1.0f));
          node_start = 0u;
        }

        // For continuation runs whose previous run is drawn, capture prior member start.
        if (rh.is_continuation() && rh.parent_run >= b->retired_count &&
            rh.parent_run < b->run_count) {
          const auto &prh = forest.run_header(*b, rh.parent_run);
          const uint8_t min_nodes = prh.owns_first() ? 2u : 1u;
          if (!prh.is_dead() && prh.node_count >= min_nodes) {
            bool found_prev = false;
            for (int k = static_cast<int>(prh.node_count) - 2; k >= 0; --k) {
              const auto psn = forest.read_scan_node(*b, rh.parent_run,
                                                     static_cast<uint8_t>(k));
              if (psn.base.member_end() || (prh.owns_first() && k == 0)) {
                prev_draw_before_p = xform(psn.base.pos());
                found_prev = true;
                break;
              }
            }
            if (!found_prev && !prh.owns_first()) {
              uint32_t dummy_b = 0u;
              uint8_t dummy_n = 0u;
              prev_draw_before_p =
                  xform(decode_parent_join(*b, prh, dummy_b, dummy_n));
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
        bool has_growing = false;
        SDF::PolylineMember growing_member{};
        detail::BranchScanMemberMeta growing_meta{};
        math::Vector group_tail_end{};
        math::Vector group_tail_next{};
        bool has_tail_bisector_with_growing = false;

        // Scan member 0..end of run to gather settled members and optional growing member.
        math::Vector first_settled_next_end{};
        bool have_first_settled = false;
        bool first_settled_clip_prev = false;
        math::Vector prev_settled_start{};
        math::Vector prev_settled_end{};

        for (uint8_t k = node_start; k < rh.node_count; ++k) {
          const auto sn = forest.read_scan_node(*b, r, k);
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

          if (prev_birth_q8 >= frame_end_q8) {
            prev_local_p = cur_local_p;
            prev_birth_q8 = cur_birth_q8;
            prev_noise_u7 = cur_noise_u7;
            prev_lat_rad = cur_lat_rad;
            continue;
          }

          const bool growing_now = (cur_birth_q8 > frame_start_q8);
          const float age_youngest_norm =
              static_cast<float>(
                  static_cast<int32_t>(frame_start_q8 - cur_birth_q8)) /
              static_cast<float>(life_q8 > 0u ? life_q8 : 1u);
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
            const SDF::Line line =
                !rot_active
                    ? SDF::Line::from_scan_stored(
                          wa, wb, gen_glow, cos_th_pad[gen], sin_th_pad[gen],
                          prev_lat_rad, cur_lat_rad, LAT_QUANTUM,
                          Animation::detail::decode_az_i16(sn.cap_az_i16),
                          arc_len, sn.turn_flag != 0u)
                    : detail::build_rotated_scan_line(wa, wb, gen_glow,
                                                      cos_th_pad[gen],
                                                      sin_th_pad[gen], arc_len);

            SDF::PolylineMember pm{};
            pm.line = line;
            pm.weight = w;
            detail::BranchScanMemberMeta meta{
                .world_a = line.a,
                .edge_a = line.edge_a,
                .world_b = line.b,
                .arc_len = line.len,
                .start_age_a = static_cast<float>(static_cast<int32_t>(
                                   frame_start_q8 - prev_birth_q8)) *
                               INV_TIME,
                .start_age_b = static_cast<float>(static_cast<int32_t>(
                                   frame_start_q8 - cur_birth_q8)) *
                               INV_TIME,
                .noise_a = static_cast<float>(prev_noise_u7) * (1.0f / 127.0f),
                .noise_b = static_cast<float>(cur_noise_u7) * (1.0f / 127.0f),
                .life_frames = life_frames,
                .energy = energy,
                .root_hue = root_hue,
                .depth_norm = depth_norm,
                .authored_half = authored_half[gen],
                .generation = gen,
                .fade_curve = curve,
            };

            if (growing_now) {
              // Growing member renders as its own 1-member draw; stop adding to group.
              if (have_first_settled) {
                group_tail_end = prev_settled_end;
                group_tail_next = wb;
                has_tail_bisector_with_growing = true;
              }
              has_growing = true;
              growing_member = pm;
              growing_meta = meta;
              if (have_first_settled) {
                bool valid_bis = false;
                const math::Vector n_to_grow = detail::branch_turn_bisector(
                    prev_settled_start, prev_settled_end, wb, valid_bis);
                if (valid_bis)
                  detail::maybe_attach_clip_plane(growing_member, n_to_grow,
                                                  false);
              } else if (has_parent_split_plane) {
                detail::maybe_attach_clip_plane(growing_member,
                                                parent_split_plane, false);
              } else if (has_prev_draw_plane) {
                bool valid_prev = false;
                const math::Vector n_from_prev = detail::branch_turn_bisector(
                    prev_draw_before_p, prev_draw_anchor_p, wb, valid_prev);
                if (valid_prev)
                  detail::maybe_attach_clip_plane(growing_member, n_from_prev,
                                                  false);
              }
              break;
            }

            if (!have_first_settled) {
              have_first_settled = true;
              first_settled_clip_prev = has_prev_draw_plane;
              first_settled_next_end = wb;
            }
            prev_settled_start = wa;
            prev_settled_end = wb;
            members[settled_count] = pm;
            metas[settled_count] = meta;
            ++settled_count;
          }

          prev_local_p = cur_local_p;
          prev_birth_q8 = cur_birth_q8;
          prev_noise_u7 = cur_noise_u7;
          prev_lat_rad = cur_lat_rad;
        }

        // Apply group-level boundary clip planes on the group's settled members.
        if (settled_count > 0u) {
          if (has_parent_split_plane) {
            for (uint8_t m = 0u; m < settled_count; ++m) {
              detail::maybe_attach_clip_plane(members[m], parent_split_plane,
                                              false);
            }
          } else if (first_settled_clip_prev) {
            bool valid_prev = false;
            const math::Vector n_from_prev = detail::branch_turn_bisector(
                prev_draw_before_p, prev_draw_anchor_p, first_settled_next_end,
                valid_prev);
            if (valid_prev) {
              for (uint8_t m = 0u; m < settled_count; ++m) {
                detail::maybe_attach_clip_plane(members[m], n_from_prev, false);
              }
            }
          }
          if (has_tail_bisector_with_growing) {
            bool valid_grow = false;
            const math::Vector n_to_grow =
                detail::branch_turn_bisector(prev_settled_start, group_tail_end,
                                             group_tail_next, valid_grow);
            if (valid_grow) {
              for (uint8_t m = 0u; m < settled_count; ++m) {
                detail::maybe_attach_clip_plane(members[m], -n_to_grow, true);
              }
            }
          } else {
            // Find continuation run of r (forks may appear between them in death order).
            for (uint8_t nr = static_cast<uint8_t>(r + 1u); nr < b->run_count;
                 ++nr) {
              const auto &nrh = forest.run_header(*b, nr);
              if (nrh.is_continuation() && !nrh.is_dead() &&
                  nrh.parent_run == r && nrh.node_count > 0u) {
                DecodedMemberEnd ndm{};
                if (decode_first_member(*b, nr, ndm) &&
                    ndm.birth_a < frame_end_q8) {
                  bool valid_cont = false;
                  const math::Vector n_to_next = detail::branch_turn_bisector(
                      prev_settled_start, prev_settled_end, xform(ndm.local_b),
                      valid_cont);
                  if (valid_cont) {
                    for (uint8_t m = 0u; m < settled_count; ++m) {
                      detail::maybe_attach_clip_plane(members[m], -n_to_next,
                                                      true);
                    }
                  }
                }
                break;
              }
            }
          }
        }

        // Attach first member of each active joined child into this group.
        uint8_t joined_added = 0u;
        if (grp.joined_cap > 0u) {
          const auto *jents = forest.scan_joined_entries(*b, r);
          const uint16_t this_slot_gen = forest.handle(b->slot).generation;
          for (uint8_t j = 0u; j < grp.joined_cap; ++j) {
            if (jents[j].is_empty())
              continue;
            const Animation::BranchBlockHeader *cblk = nullptr;
            uint8_t crun_idx = 0u;
            bool stale = false;
            if (!jents[j].is_block_slot()) {
              crun_idx = static_cast<uint8_t>(jents[j].index());
              if (crun_idx < b->retired_count || crun_idx >= b->run_count) {
                stale = true;
              } else {
                const auto &crh = forest.run_header(*b, crun_idx);
                if (crh.is_dead() || crh.is_continuation() ||
                    crh.parent_run != r || crh.parent_node >= rh.node_count)
                  stale = true;
                else
                  cblk = b;
              }
            } else {
              const uint16_t cslot = jents[j].index();
              if (cslot >= static_cast<uint16_t>(ForestT::BLOCK_CAPACITY) ||
                  forest.handle(cslot).state == 0u) {
                stale = true;
              } else {
                const uint8_t cgen = forest.handle(cslot).generation;
                const auto *cand = forest.block_by_slot(cslot, cgen);
                if (!cand || !cand->is_scan() || cand->retired_count > 0u ||
                    cand->run_count == 0u || cand->parent_slot != b->slot ||
                    cand->parent_gen != this_slot_gen ||
                    cand->parent_run != r ||
                    cand->parent_node >= rh.node_count ||
                    forest.run_header(*cand, 0u).parent_run != 0xFFu) {
                  stale = true;
                } else {
                  cblk = cand;
                  crun_idx = 0u;
                }
              }
            }
            if (stale || !cblk) {
              if (out_stats)
                ++out_stats->stale_joins_skipped;
              continue;
            }
            DecodedMemberEnd dm{};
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
            const SDF::Line cline =
                !rot_active
                    ? SDF::Line::from_scan_stored(
                          wa, wb, cglow, cos_th_pad[cgen], sin_th_pad[cgen],
                          dm.lat_a_rad, c_lat_b, LAT_QUANTUM,
                          Animation::detail::decode_az_i16(
                              dm.end_sn.cap_az_i16),
                          arc_len, dm.end_sn.turn_flag != 0u)
                    : detail::build_rotated_scan_line(
                          wa, wb, cglow, cos_th_pad[cgen], sin_th_pad[cgen],
                          arc_len);

            SDF::PolylineMember cpm{};
            cpm.line = cline;
            cpm.weight = cw;
            if (dm.has_next) {
              bool valid_cjoin = false;
              const math::Vector n_to_cnext = detail::branch_turn_bisector(
                  wa, wb, xform(dm.local_next_end), valid_cjoin);
              if (valid_cjoin)
                detail::maybe_attach_clip_plane(cpm, -n_to_cnext, true);
            }

            const uint32_t clife_q8 = forest.run_life_q8(*cblk, cgen);
            const uint8_t cdiv =
                cblk->depth_norm_scale_u8 > 0u ? cblk->depth_norm_scale_u8 : 1u;
            members[settled_count] = cpm;
            metas[settled_count] = {
                .world_a = cline.a,
                .edge_a = cline.edge_a,
                .world_b = cline.b,
                .arc_len = cline.len,
                .start_age_a = static_cast<float>(static_cast<int32_t>(
                                   frame_start_q8 - dm.birth_a)) *
                               INV_TIME,
                .start_age_b = static_cast<float>(static_cast<int32_t>(
                                   frame_start_q8 - dm.birth_b)) *
                               INV_TIME,
                .noise_a = static_cast<float>(dm.noise_a_u7) * (1.0f / 127.0f),
                .noise_b =
                    static_cast<float>(dm.end_sn.base.noise_and_end & 0x7Fu) *
                    (1.0f / 127.0f),
                .life_frames = static_cast<float>(clife_q8) * INV_TIME,
                .energy = crh.energy(),
                .root_hue = cblk->root_hue(),
                .depth_norm = fminf(1.0f, static_cast<float>(cgen) /
                                              static_cast<float>(cdiv)),
                .authored_half = authored_half[cgen],
                .generation = cgen,
                .fade_curve = cblk->fade_curve(),
            };
            ++settled_count;
            ++joined_added;
          }
        }

        // Spec §7.2a: without joined children all members share one radius and
        // chain, so equal weight lets distance alone decide ownership.
        if (joined_added == 0u) {
          for (uint8_t m = 0u; m < settled_count; ++m)
            members[m].weight = 1.0f;
        }

        if (settled_count > 0u) {
          SDF::Polyline<MAX_LINES> poly;
          poly.finalize(members, settled_count);
          if (out_stats) {
            ++out_stats->groups_drawn;
            out_stats->expanded_members += settled_count;
            if (settled_count > out_stats->max_group_members)
              out_stats->max_group_members = settled_count;
          }
          run_raster(poly);
        }

        if (has_growing) {
          // Single-member growing draw occupies index 0 in scratch safely after group.
          members[0] = growing_member;
          metas[0] = growing_meta;
          SDF::Polyline<MAX_LINES> gpoly;
          gpoly.finalize(members, 1u);
          if (out_stats) {
            ++out_stats->growing_draws;
            ++out_stats->expanded_members;
          }
          run_raster(gpoly);
        }
      }
    }
  }
};

} // namespace Scan
