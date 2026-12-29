/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/**
 * @file scan_pack.h
 * @brief Scan run packing for branch growth.
 */

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <cstring>

#include "core/animation/branch_growth/layout.h"
#include "core/math/3dmath.h"
#include "core/platform/attributes.h"

namespace Animation::detail {

/// Per-node scratch for packing one Scan run.
struct ScanPackScratch {
  float seg_arcs[BRANCH_PLOT_RUN_NODES];     ///< Member arc lengths in radians.
  int16_t seg_az[BRANCH_PLOT_RUN_NODES];     ///< Encoded cap azimuths.
  uint8_t seg_turn[BRANCH_PLOT_RUN_NODES];   ///< Latitude turn flags.
  int16_t node_lat[BRANCH_PLOT_RUN_NODES];   ///< Encoded node latitudes.
  uint8_t mandatory[BRANCH_PLOT_RUN_NODES];  ///< Nodes required as member ends.
  math::Vector p_arr[BRANCH_PLOT_RUN_NODES]; ///< Decoded unit positions.
  uint32_t birth_arr[BRANCH_PLOT_RUN_NODES]; ///< Birth times in ticks.
  uint8_t member_end_arr[BRANCH_PLOT_RUN_NODES]; ///< Retained member ends.
};

/**
 * @brief Writes the Scan group, child joins and nodes of a planned run.
 * @tparam W Display width in columns.
 * @param pack Temporary per-node storage.
 * @param scratch Planned runs and nodes.
 * @param old_r Run index before pruning.
 * @param sr Source run descriptor.
 * @param dr Packed run header.
 * @param hops Quantized hop durations.
 * @param final_runs Number of retained runs.
 * @param join_reserved Child slots in the group.
 * @param keep_free Child slots reserved for later joins.
 * @param blk_ptr Destination block.
 * @param write_off Byte offset advanced past the run payload.
 */
template <int W>
HS_FLASH_MEMBER void
pack_scan_run(ScanPackScratch &pack, const PlanBuildScratch &scratch,
              uint8_t old_r, const PlanBuildScratch::RunDesc &sr,
              const BranchRunHeader &dr, const uint8_t *hops,
              uint16_t final_runs, uint8_t join_reserved, uint8_t keep_free,
              uint8_t *blk_ptr, size_t &write_off) {
  auto *grp = reinterpret_cast<BranchScanGroupRecord *>(blk_ptr + write_off);
  auto *jents = reinterpret_cast<BranchJoinedEntry *>(
      blk_ptr + write_off + sizeof(BranchScanGroupRecord));
  uint8_t join_count = 0u;
  const uint8_t join_limit = join_reserved - std::min(join_reserved, keep_free);
  for (uint16_t c = 0u; c < final_runs && join_count < join_limit; ++c) {
    const auto &cr = scratch.runs[scratch.run_order[c]];
    if (cr.parent_run == old_r && !(cr.gen_flags & BRANCH_RUN_CONTINUATION))
      jents[join_count++].raw = c;
  }
  for (uint8_t j = join_count; j < join_reserved; ++j)
    jents[j] = BranchJoinedEntry{};
  write_off += scan_group_bytes(join_reserved);

  std::memset(pack.mandatory, 0, sizeof(pack.mandatory));
  pack.mandatory[0] = 1u;
  pack.mandatory[sr.node_count - 1u] = 1u;
  for (uint16_t c = 0u; c < final_runs; ++c) {
    const uint8_t old_c = scratch.run_order[c];
    const auto &cr = scratch.runs[old_c];
    if (cr.parent_run == old_r && !(cr.gen_flags & BRANCH_RUN_CONTINUATION) &&
        cr.parent_node < sr.node_count) {
      pack.mandatory[cr.parent_node] = 1u;
    }
  }

  std::memset(pack.member_end_arr, 0, sizeof(pack.member_end_arr));
  uint32_t run_cum_units = 0u;
  const uint32_t r_unit = dr.time_unit_q8();
  float lat_min = 1e9f, lat_max = -1e9f;
  float max_arc = 0.0f;
  math::Vector centroid(0.0f, 0.0f, 0.0f);
  math::Vector join_p{};
  if (!dr.owns_first()) {
    const uint16_t p_abs =
        scratch.runs[sr.parent_run].first_node + sr.parent_node;
    join_p = scratch.node_pos(p_abs);
    centroid += join_p;
    const float plat = unit_latitude(join_p);
    lat_min = plat;
    lat_max = plat;
  }

  std::memset(pack.seg_arcs, 0, sizeof(pack.seg_arcs));
  std::memset(pack.seg_az, 0, sizeof(pack.seg_az));
  std::memset(pack.seg_turn, 0, sizeof(pack.seg_turn));

  for (uint8_t k = 0u; k < sr.node_count; ++k) {
    const uint16_t ni = sr.first_node + k;
    pack.p_arr[k] = scratch.node_pos(ni);
    run_cum_units += hops[k];
    pack.birth_arr[k] = sr.start_q8 + run_cum_units * r_unit;
    centroid += pack.p_arr[k];
    const float lat = unit_latitude(pack.p_arr[k]);
    pack.node_lat[k] = encode_lat_i16(lat);
    if (lat < lat_min)
      lat_min = lat;
    if (lat > lat_max)
      lat_max = lat;
  }

  auto assign_member_fields = [&](uint8_t k_end, const math::Vector &p0,
                                  const math::Vector &p1) HS_FLASH_MEMBER {
    pack.member_end_arr[k_end] = 1u;
    const float arc = unit_arc(p0, p1);
    pack.seg_arcs[k_end] = arc;
    if (arc > max_arc)
      max_arc = arc;
    const ScanMemberFields fields =
        scan_member_fields(p0, p1, lat_min, lat_max);
    pack.seg_az[k_end] = fields.cap_az_i16;
    pack.seg_turn[k_end] = fields.turn_flag;
  };

  auto point_at = [&](uint8_t index) HS_HOT_INLINE {
    return ScanSpanPoint{pack.p_arr[index], pack.birth_arr[index]};
  };

  if (!dr.owns_first()) {
    assign_member_fields(0u, join_p, pack.p_arr[0]);
  } else {
    pack.member_end_arr[0] = 1u;
  }
  uint8_t cur_start = 0u;
  while (cur_start + 1u < sr.node_count) {
    uint8_t best_end = static_cast<uint8_t>(cur_start + 1u);
    if (pack.mandatory[best_end] == 0u) {
      for (uint8_t cand = static_cast<uint8_t>(cur_start + 2u);
           cand < sr.node_count; ++cand) {
        if (!scan_span_within_tol<W>(point_at(cur_start), point_at(cand),
                                     static_cast<uint8_t>(cur_start + 1u), cand,
                                     point_at))
          break;
        best_end = cand;
        if (pack.mandatory[cand] != 0u)
          break;
      }
    }
    assign_member_fields(best_end, pack.p_arr[cur_start], pack.p_arr[best_end]);
    cur_start = best_end;
  }

  const uint8_t arc_code = choose_arc_unit_code(max_arc);
  const float arc_unit = decode_arc_unit(arc_code);
  const math::Vector cap_axis =
      math::normalized_or(centroid, pack.p_arr[sr.node_count - 1u]);
  float max_rad = 0.0f;
  if (!dr.owns_first())
    max_rad = unit_arc(cap_axis, join_p);
  for (uint8_t k = 0u; k < sr.node_count; ++k) {
    const float r = unit_arc(cap_axis, pack.p_arr[k]);
    if (r > max_rad)
      max_rad = r;
  }
  grp->lat_min_i16 = encode_lat_min_i16(lat_min - LAT_QUANTUM);
  grp->lat_max_i16 = encode_lat_max_i16(lat_max + LAT_QUANTUM);
  branch_encode_octahedral(cap_axis, grp->cap_oct_x, grp->cap_oct_y);
  grp->cap_radius_u16 = encode_cap_radius_u16(max_rad, max_arc);
  grp->arc_unit_code = arc_code;
  grp->joined_cap = join_reserved;

  for (uint8_t k = 0u; k < sr.node_count; ++k) {
    const uint16_t ni = sr.first_node + k;
    BranchScanNode sn{};
    sn.base.oct_x = scratch.node_oct[ni * 2u];
    sn.base.oct_y = scratch.node_oct[ni * 2u + 1u];
    sn.base.hop_units = hops[k];
    sn.base.noise_and_end = scratch.node_noise_and_end[ni];
    sn.base.set_member_end(pack.member_end_arr[k] != 0u);
    sn.lat_i16 = pack.node_lat[k];
    store_scan_member_fields(sn, {pack.seg_az[k], pack.seg_turn[k]},
                             pack.seg_arcs[k], arc_unit);
    std::memcpy(blk_ptr + write_off, &sn, sizeof(BranchScanNode));
    write_off += sizeof(BranchScanNode);
  }
}

} // namespace Animation::detail
