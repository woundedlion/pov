/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/**
 * @file branch_growth.h
 * @brief Fixed-capacity spherical branching growth simulation and compact pool.
 */

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <utility>

#include "core/animation/animation.h"
#include "core/math/3dmath.h"
#include "core/math/noise_field.h"
#include "core/vendor/FastNoiseLite_config.h"
#include "core/vendor/FastNoiseLite.h"

namespace Animation {

/** @brief Lifecycle mode of root spawning and tip grafting. */
enum class BranchGrowthMode : uint8_t {
  CONTINUOUS, ///< Spawn roots continuously up to max_active_tips.
  RELAY,      ///< Graft continuation spans onto finished leader tips.
  BURST,      ///< Wait for fadeout, then spawn a synchronized root wave.
};

/** @brief Spatial arrangement of root seeds on the unit sphere. */
enum class BranchRootLayout : uint8_t {
  SCATTER,   ///< Uniformly distributed positions and tangent headings.
  SINGLE,    ///< All roots radiate from the north pole.
  BIPOLAR,   ///< Roots alternate between north and south poles.
  EQUATOR,   ///< Roots tilt alternately north and south from the equator.
  SYMMETRIC, ///< Fibonacci hubs with seeded spoke headings.
  LOOP,      ///< Closed polygon at latitude set by tropism.
  CAGE,      ///< Twelve edges of the regular octahedron.
};

/** @brief Recursive subdivision rule for planned spans. */
enum class BranchMidpointMode : uint8_t {
  LIGHTNING, ///< Stochastic + noise midpoint displacement.
  DRAGON,    ///< Alternating (+1 / -1) Heighway Dragon fold.
  LEVY,      ///< Symmetric (+1 / +1) Levy C fold.
  KOCH,      ///< Four-segment Koch / Cesaro ridge.
  FLOWSNAKE, ///< Three-segment Gosper S-meander.
};

/** @brief Brightness decay curve over a run's lifetime. */
enum class BranchFadeCurve : uint8_t {
  SMOOTH,    ///< Smoothstep decay from 1 to 0.
  LINEAR,    ///< Linear decay from 1 to 0.
  AFTERGLOW, ///< Power decay (1 - age)^2.1.
  CRISP,     ///< Holds full brightness then drops cleanly at the tail.
};

/** @brief OpenSimplex2 noise basis used to steer or displace branches. */
enum class BranchNoiseType : uint8_t {
  NONE,    ///< Zero perturbation.
  SIMPLEX, ///< Multi-octave 3D OpenSimplex2 FBm.
  CURL,    ///< Spherical curl of the OpenSimplex2 FBm gradient.
  RIDGED,  ///< Multi-octave ridged OpenSimplex2 multifractal.
  WARPED,  ///< Domain-warped 3D OpenSimplex2 FBm.
};

/** @brief Coupling between sampled field and branch geometry. */
enum class BranchSteeringMode : uint8_t {
  DEFLECT,   ///< Deflect heading or midpoint by scalar / curl driver.
  ALIGN,     ///< Steer toward local field flow direction.
  MODULATED, ///< Scale fork probability and amplitude by field magnitude.
};

/** @brief Fragment coloring axis. */
enum class BranchColorMode : uint8_t {
  DEPTH,   ///< Palette lookup by normalized hierarchy depth.
  AGE,     ///< Palette lookup by normalized age.
  NOISE,   ///< Palette lookup by local noise value.
  LINEAGE, ///< Palette depth blended with root lineage hue.
};

/** @brief Workbench palette identifier. */
enum class BranchPalette : uint8_t {
  BIOLUMINESCENT, ///< Cyan-teal bioluminescence.
  PLASMA,         ///< Violet-white arc plasma.
  EMBER,          ///< Solar amber-crimson ember.
  CORAL,          ///< Warm reef coral.
  GLACIER,        ///< Ice blue glacier frost.
  LICHEN,         ///< Golden lichen.
};

/** @brief Active renderer stroke for newly written blocks. */
enum class BranchStroke : uint8_t {
  PLOT, ///< One-pixel antialiased geodesic polyline stroke.
  SCAN, ///< Swept SDF polyline stroke with width, taper, and glow.
};

/** @brief Simulation and rendering parameters matching the workbench export. */
struct BranchingParams {
  BranchGrowthMode growth_mode =
      BranchGrowthMode::CONTINUOUS;                         ///< Lifecycle mode.
  BranchRootLayout root_layout = BranchRootLayout::BIPOLAR; ///< Root layout.
  uint8_t seeds = 4;     ///< Root seed count.
  uint8_t max_depth = 1; ///< Maximum apical depth.
  uint8_t branches = 2;  ///< Apical child count.
  float branch_angle_rad =
      34.0f * (math::PI_F / 180.0f); ///< Spread angle, radians.
  float asymmetry = 0.08f;           ///< Sibling angular skew.
  float spiral = 0.0f;               ///< Intrinsic curvature.
  float span_arc = 1.55f;            ///< Primary span arc, radians.
  float fork_scale = 0.62f;          ///< Child arc multiplier.
  float speed_scale = 0.82f;         ///< Child speed multiplier.
  float angle_jitter = 0.35f;        ///< Random angle variation.
  float interval_jitter = 0.28f;     ///< Random span variation.
  float termination_chance = 0.1f;   ///< Prune probability.
  BranchMidpointMode midpoint_mode =
      BranchMidpointMode::LIGHTNING; ///< Subdivision motif.
  uint8_t subdivisions = 5;          ///< Subdivision depth.
  uint8_t fork_depth = 3;            ///< Maximum fork order.
  float jaggedness = 0.28f;          ///< Displacement scale.
  float roughness = 0.86f;           ///< Per-level scale decay.
  float midpoint_fork = 0.58f;       ///< Midpoint fork chance.
  float midpoint_bias = 0.0f;        ///< Bisection asymmetry.
  float leader_bias = 0.72f;         ///< Dominant leader chance.
  float tropism = 0.0f;              ///< Polar pull [-1, 1].
  float growth_speed = 2.6f;         ///< Growth speed, rad/s.
  float spawn_rate = 3.4f;           ///< Continuous spawns/s.
  uint16_t max_active_tips = 320;    ///< Active tip cap.
  BranchFadeCurve fade_curve = BranchFadeCurve::AFTERGLOW; ///< Fadeout curve.
  float fade_seconds = 1.9f; ///< Generation-0 life, seconds.
  float fork_ttl = 0.56f;    ///< Per-generation life scale.
  BranchNoiseType noise_type = BranchNoiseType::RIDGED; ///< Noise basis.
  BranchSteeringMode steering_mode =
      BranchSteeringMode::MODULATED; ///< Field coupling.
  bool animate_noise = true;         ///< Advance noise phase.
  float noise_drift = 0.3f;          ///< Time-loop speed factor.
  float noise_scale = 3.2f;          ///< Spatial frequency.
  float noise_strength = 1.35f;      ///< Steering strength.
  float noise_speed = 1.15f;         ///< Base noise evolution.
  uint8_t octaves = 3;               ///< Fractal octave count.
  float lacunarity = 2.1f;           ///< Octave frequency ratio.
  float gain = 0.55f;                ///< Octave amplitude ratio.
  float smoothing = 0.25f;           ///< Heading inertia [0, 1].
  uint32_t seed = 1337u;             ///< Deterministic 32-bit seed.
  BranchColorMode color_mode =
      BranchColorMode::AGE;                      ///< Fragment color mapping.
  BranchPalette palette = BranchPalette::PLASMA; ///< Color palette.
  BranchStroke stroke = BranchStroke::PLOT;      ///< Stroke renderer.
  float line_width = 2.4f;                       ///< Half-width in pixels.
  float width_taper = 0.78f;                     ///< Generation width taper.
  float glow_intensity = 1.15f;                  ///< Core glow intensity.

  HS_SIZE_FLASH_MEMBER bool operator==(const BranchingParams &) const = default;
};

/// Fixed-point time shift: 1/256 frame resolution.
inline constexpr uint32_t BRANCH_TIME_SHIFT = 8u;
/// Fixed-point ticks per frame.
inline constexpr uint32_t BRANCH_TIME_SCALE = 1u << BRANCH_TIME_SHIFT;
/// Rebase threshold at half the 32-bit unsigned clock range.
inline constexpr uint32_t BRANCH_REBASE_THRESHOLD = 1u << 31;
/// Amount subtracted from all stored times on rebase.
inline constexpr uint32_t BRANCH_REBASE_STEP = 1u << 30;
/// Maximum nodes in a Plot run.
inline constexpr uint8_t BRANCH_PLOT_RUN_NODES = 64u;
/// Default maximum members in a Scan run.
inline constexpr uint8_t BRANCH_DEFAULT_SCAN_RUN = 16u;
/// Default maximum joined children per Scan group.
inline constexpr uint8_t BRANCH_DEFAULT_SCAN_JOIN_LIMIT = 8u;
/// Default side-shoot join slots added to a steered Scan chain's apical reserve.
inline constexpr uint8_t BRANCH_DEFAULT_SCAN_SIDESHOOT_RESERVE = 1u;
/// Maximum spatial deviation (radians, ~0.25 px at 144 rows) allowed when merging Scan hops.
inline constexpr float BRANCH_SCAN_SIMPLIFY_ARC_TOL =
    0.25f * (math::PI_F / 144.0f);
/// Maximum arc length (radians) for a single simplified Scan member.
inline constexpr float BRANCH_SCAN_SIMPLIFY_MAX_ARC = 0.40f;
/// Maximum runs in a single block.
inline constexpr uint16_t BRANCH_MAX_BLOCK_RUNS = 255u;
/// Maximum tip capacity accepted by the simulation.
inline constexpr uint16_t BRANCH_MAX_TIP_CAP = 512u;
/// Maximum steered hop arc in radians.
inline constexpr float BRANCH_MAX_ARC_STEP = 0.024f;
/// Steered hops per side-shoot opportunity.
inline constexpr uint8_t BRANCH_SIDE_SHOOT_HOP_PERIOD = 4u;
/// Maximum planned leaf chord arc in radians.
inline constexpr float BRANCH_MAX_PLAN_ARC = 0.1f;
/// Minimum target leaf arc in radians (~2.3 px at W=288) for adaptive subdivision.
inline constexpr float BRANCH_MIN_SUBDIV_ARC = 0.05f;
/// Maximum duration of a single hop in seconds.
inline constexpr float BRANCH_MAX_HOP_SECONDS = 16.0f;
/// Maximum pool capacity addressable by 16-bit 4-byte word offsets.
inline constexpr size_t BRANCH_MAX_POOL_BYTES = 262140u;

/**
 * @brief Murmur3-finalizer hash mixing a 32-bit seed and salt.
 * @param seed Base 32-bit seed.
 * @param salt Stream or node salt.
 * @return Avalanche-mixed unsigned 32-bit integer.
 */
HS_FLASH_INLINE inline uint32_t branch_mix_seed(uint32_t seed, uint32_t salt) {
  uint32_t h = seed ^ (salt * 0x9e3779b9u);
  h = (h ^ (h >> 16)) * 0x85ebca6bu;
  h = (h ^ (h >> 13)) * 0xc2b2ae35u;
  return h ^ (h >> 16);
}

/**
 * @brief Deterministic uniform float in [0, 1) from seed and salt.
 * @param seed Base 32-bit seed.
 * @param salt Stream index.
 * @return Uniform value in [0, 1).
 */
HS_FLASH_INLINE inline float branch_seeded_unit(uint32_t seed, uint32_t salt) {
  // Largest binary32 integer below 2^32.
  constexpr uint32_t MAX_HASH = 0xFFFFFF00u;
  return static_cast<float>(std::min(branch_mix_seed(seed, salt), MAX_HASH)) *
         (1.0f / 4294967296.0f);
}

/**
 * @brief Packs a unit direction onto two signed 16-bit octahedral coordinates.
 * @param v Unit direction vector.
 * @param out_x Receives packed octahedral x.
 * @param out_y Receives packed octahedral y.
 */
HS_FLASH_INLINE inline void branch_encode_octahedral(const math::Vector &v,
                                                     int16_t &out_x,
                                                     int16_t &out_y) {
  const float sum = std::fabs(v.x) + std::fabs(v.y) + std::fabs(v.z);
  const float inv = sum > 1e-12f ? (1.0f / sum) : 0.0f;
  float ox = v.x * inv;
  float oy = v.y * inv;
  if (v.z < 0.0f) {
    const float old_x = ox;
    ox = (1.0f - std::fabs(oy)) * copysignf(1.0f, old_x);
    oy = (1.0f - std::fabs(old_x)) * copysignf(1.0f, oy);
  }
  out_x = static_cast<int16_t>(lroundf(hs::clamp(ox, -1.0f, 1.0f) * 32767.0f));
  out_y = static_cast<int16_t>(lroundf(hs::clamp(oy, -1.0f, 1.0f) * 32767.0f));
}

/**
 * @brief Decodes signed 16-bit octahedral coordinates back to a unit vector.
 * @param ix Packed octahedral x.
 * @param iy Packed octahedral y.
 * @return Normalized 3D unit vector.
 */
HS_HOT_INLINE inline math::Vector branch_decode_octahedral(int16_t ix,
                                                           int16_t iy) {
  constexpr float INV = 1.0f / 32767.0f;
  float x = static_cast<float>(ix) * INV;
  float y = static_cast<float>(iy) * INV;
  const float z = 1.0f - std::fabs(x) - std::fabs(y);
  if (z < 0.0f) {
    const float old_x = x;
    x = (1.0f - std::fabs(y)) * copysignf(1.0f, old_x);
    y = (1.0f - std::fabs(old_x)) * copysignf(1.0f, y);
  }
  return math::Vector(x, y, z).normalized();
}

/** @brief Compact 6-byte node stored in Plot runs and at the head of Scan nodes. */
struct BranchPlotNode {
  int16_t oct_x;     ///< Octahedral x coordinate.
  int16_t oct_y;     ///< Octahedral y coordinate.
  uint8_t hop_units; ///< Cumulative-rounded hop duration in run time units.
  uint8_t
      noise_and_end; ///< Bits 0..6: 7-bit noise; bit 7: Scan member-end flag.

  /** @return Decoded unit position on the sphere. */
  HS_HOT_INLINE math::Vector pos() const {
    return branch_decode_octahedral(oct_x, oct_y);
  }
  /** @return Noise value normalized to [0, 1]. */
  float noise_unit() const {
    return static_cast<float>(noise_and_end & 0x7Fu) * (1.0f / 127.0f);
  }
  /** @return Whether this node closes a Scan member. */
  bool member_end() const { return (noise_and_end & 0x80u) != 0u; }
  /**
   * @brief Sets the Scan member-end flag without altering noise bits.
   * @param end Whether this node closes a Scan member.
   */
  void set_member_end(bool end) {
    noise_and_end = end ? static_cast<uint8_t>(noise_and_end | 0x80u)
                        : static_cast<uint8_t>(noise_and_end & 0x7Fu);
  }
};
static_assert(sizeof(BranchPlotNode) == 6);

/** @brief 12-byte node stored in Scan runs with precomputed line-bound fields. */
struct BranchScanNode {
  BranchPlotNode base; ///< Position, hop count, noise, and member-end flag.
  int16_t lat_i16;     ///< Quantized latitude in [-pi/2, pi/2].
  int16_t cap_az_i16;  ///< Quantized bounding-cap azimuth in [-pi, pi].
  uint8_t arc_units;   ///< Member arc length in run arc units, rounded up.
  uint8_t turn_flag;   ///< Bit 0: latitude turns inside the member ending here.
};
static_assert(sizeof(BranchScanNode) == 12);

/** @brief Number of generation values in a packed run header. */
inline constexpr int BRANCH_GENERATION_COUNT = 16;
static_assert((BRANCH_GENERATION_COUNT & (BRANCH_GENERATION_COUNT - 1)) == 0);

/** @brief Run header flags packed into BranchRunHeader::gen_and_flags. */
enum BranchRunFlags : uint8_t {
  BRANCH_RUN_OWNS_FIRST = 0x10u, ///< Run stores its own starting node.
  BRANCH_RUN_CONTINUATION =
      0x20u,               ///< Run continues the previous run of a chain.
  BRANCH_RUN_DEAD = 0x40u, ///< Run is refused or cancelled and draws nothing.
  BRANCH_RUN_COUNTED = 0x80u, ///< Fork head contributes to the growing count.
};

static_assert(BRANCH_GENERATION_COUNT == BRANCH_RUN_OWNS_FIRST,
              "Branch generation values must fit below the run flag bits");

/** @brief 8-byte header for one consecutive run of up to 64 nodes. */
struct BranchRunHeader {
  uint8_t node_count;     ///< Number of stored nodes in this run.
  uint8_t parent_run;     ///< Parent run index within block, or 0xFF.
  uint8_t parent_node;    ///< Node index within parent_run.
  uint8_t time_unit_code; ///< Power-of-two Q8 time unit shift (1 << code).
  uint16_t
      start_offset;  ///< Start time offset from block base_time, in Q8 ticks.
  uint8_t energy_u8; ///< Quantized branch energy in [0, 255].
  uint8_t
      gen_and_flags; ///< Low 4 bits: generation; high 4 bits: BranchRunFlags.

  /** @return Generation depth (0..15). */
  uint8_t generation() const {
    return gen_and_flags & (BRANCH_GENERATION_COUNT - 1);
  }
  /** @return Energy normalized to [0, 1]. */
  float energy() const {
    return static_cast<float>(energy_u8) * (1.0f / 255.0f);
  }
  /** @return Whether this run stores its own first node. */
  bool owns_first() const {
    return (gen_and_flags & BRANCH_RUN_OWNS_FIRST) != 0u;
  }
  /** @return Whether this run continues a prior run in the same chain. */
  bool is_continuation() const {
    return (gen_and_flags & BRANCH_RUN_CONTINUATION) != 0u;
  }
  /** @return Whether this run was refused or cancelled. */
  bool is_dead() const { return (gen_and_flags & BRANCH_RUN_DEAD) != 0u; }
  /** @return Fixed-point Q8 time unit for hop counts in this run. */
  uint32_t time_unit_q8() const { return 1u << time_unit_code; }
};
static_assert(sizeof(BranchRunHeader) == 8);

/** @brief 12-byte Scan group bounding record stored ahead of a Scan run's nodes. */
struct BranchScanGroupRecord {
  int16_t phi_min_i16; ///< Minimum latitude band bound.
  int16_t phi_max_i16; ///< Maximum latitude band bound.
  int16_t cap_oct_x;   ///< Group bounding cap axis octahedral x.
  int16_t cap_oct_y;   ///< Group bounding cap axis octahedral y.
  uint16_t
      cap_radius_u16; ///< Group bounding cap radius in [0, pi] -> [0, 65535].
  uint8_t arc_unit_code; ///< Power-of-two arc unit shift.
  uint8_t joined_cap;    ///< Number of 2-byte joined child entries following.
};
static_assert(sizeof(BranchScanGroupRecord) == 12);

/** @brief 2-byte joined-child slot stored after BranchScanGroupRecord. */
struct BranchJoinedEntry {
  uint16_t raw =
      0xFFFFu; ///< 0xFFFF empty; bit 15 clear = run idx; bit 15 set = block slot.

  /** @return True when this entry names no child. */
  bool is_empty() const { return raw == 0xFFFFu; }
  /** @return True when this entry references a child block slot. */
  bool is_block_slot() const { return raw != 0xFFFFu && (raw & 0x8000u) != 0u; }
  /** @return In-block run index or child block slot depending on is_block_slot(). */
  uint16_t index() const { return raw & 0x7FFFu; }
};
static_assert(sizeof(BranchJoinedEntry) == 2);

namespace detail {

/** @brief Total bytes preceding a Scan run's nodes.
 * @param joined_cap Reserved joined-child slots.
 * @return Bytes occupied by the group record and joined-child slots. */
constexpr size_t scan_group_bytes(size_t joined_cap) {
  return sizeof(BranchScanGroupRecord) + joined_cap * sizeof(BranchJoinedEntry);
}

} // namespace detail

/** @brief Block header flags packed into BranchBlockHeader::flags. */
enum BranchBlockFlags : uint8_t {
  BRANCH_BLOCK_CURVE_MASK = 0x03u, ///< Low 2 bits store BranchFadeCurve.
  BRANCH_BLOCK_STEERED = 0x04u,    ///< Block holds a steered chain reservation.
  BRANCH_BLOCK_SCAN = 0x08u,       ///< Block carries Scan member/group data.
  BRANCH_BLOCK_GROWING =
      0x10u, ///< Steered reservation still actively appending.
};

/** @brief 32-byte block header stored contiguously in the pool. */
struct BranchBlockHeader {
  uint16_t slot;         ///< Handle table slot index.
  uint16_t size_words;   ///< Total block size in 4-byte words.
  uint8_t run_count;     ///< Total runs written into this block.
  uint8_t retired_count; ///< Retired prefix count of runs.
  uint8_t
      dropped_count; ///< Compaction-dropped runs (runs[i] at i - dropped_count).
  uint8_t flags;     ///< Fade curve, steered, and Scan flags.
  uint32_t serial;   ///< Total-order creation serial.
  uint32_t base_time;  ///< Block time origin in Q8 ticks.
  uint32_t end_time;   ///< Latest death time across all runs in Q8 ticks.
  uint16_t life0_16;   ///< Generation-0 lifetime in 1/16 frame units.
  uint8_t fork_ttl_u8; ///< Per-generation life multiplier in [0, 255].
  uint8_t root_hue_u8; ///< Root lineage hue in [0, 255].
  uint8_t depth_norm_scale_u8; ///< Total hierarchy divisor >= 1.
  uint8_t parent_gen;          ///< Parent handle slot generation at link time.
  uint16_t parent_slot;        ///< Parent block slot, or 0xFFFF if none.
  uint8_t parent_run;          ///< Parent run index within parent block.
  uint8_t parent_node;         ///< Parent node index within parent run.
  uint16_t reserved;           ///< Padding to 32 bytes.

  /** @return Whether the block has a live pool slot and unretired runs. */
  bool is_live() const { return slot != 0xFFFFu && retired_count < run_count; }
  /** @return Block's fade curve. */
  BranchFadeCurve fade_curve() const {
    return static_cast<BranchFadeCurve>(flags & BRANCH_BLOCK_CURVE_MASK);
  }
  /** @return Whether this block is a steered chain reservation. */
  bool is_steered() const { return (flags & BRANCH_BLOCK_STEERED) != 0u; }
  /** @return Whether this block carries Scan data. */
  bool is_scan() const { return (flags & BRANCH_BLOCK_SCAN) != 0u; }
  /** @return Whether a steered tip may still append to this block. */
  bool is_growing() const { return (flags & BRANCH_BLOCK_GROWING) != 0u; }
  /** @return Block byte size in the pool. */
  size_t byte_size() const { return static_cast<size_t>(size_words) * 4u; }
  /** @return Fork TTL multiplier in [0, 1]. */
  float fork_ttl() const {
    return static_cast<float>(fork_ttl_u8) * (1.0f / 255.0f);
  }
  /** @return Root hue in [0, 1]. */
  float root_hue() const {
    return static_cast<float>(root_hue_u8) * (1.0f / 255.0f);
  }
};
static_assert(sizeof(BranchBlockHeader) == 32);

/** @brief Handle table entry mapping a block slot to its pool word offset. */
struct BranchHandle {
  uint16_t offset_words =
      0xFFFFu;             ///< Pool offset in 4-byte words (or free-list link).
  uint8_t generation = 0u; ///< Incremented each time the slot is freed.
  uint8_t state = 0u;      ///< 0 = free, 1 = live.
};
static_assert(sizeof(BranchHandle) == 4);

/** @brief Active tip state (<= 80 bytes). */
struct BranchTip {
  math::Vector pos;              ///< Current unit sphere position.
  math::Vector heading;          ///< Current unit tangent heading.
  float ang_vel = 0.0f;          ///< Filtered angular velocity, rad/rad.
  float energy = 1.0f;           ///< Current branch energy.
  float arc_since_split = 0.0f;  ///< Steered arc accumulated in current chain.
  float target_split_arc = 0.0f; ///< Total arc before apical split/termination.
  float base_split_arc = 0.0f;   ///< Unjittered split arc for child scaling.
  float speed_scale = 1.0f;      ///< Speed multiplier.
  float root_hue = 0.0f;         ///< Root lineage hue.
  uint32_t node_seed = 0u;       ///< Deterministic chain seed.
  uint32_t path_time_q8 = 0u;    ///< Current tip birth time in Q8 ticks.
  uint16_t block_slot = 0xFFFFu; ///< Active block slot.
  uint16_t reserved_nodes =
      0u; ///< Steered nodes remaining in active block reservation.
  uint16_t hop_count = 0u; ///< Steered hops written in this chain.
  uint16_t relay_gen = 0u; ///< Relay graft count.
  uint8_t run_index = 0u;  ///< Active run index in block.
  uint8_t generation = 0u; ///< Chain generation depth.
  uint8_t fork_order = 0u; ///< Side-shoot order (0 for main/apical).
  uint8_t flags = 0u;      ///< Active/apical/relay flags.

  uint8_t scan_member_start =
      0xFFu; ///< Run node index starting current open Scan member (0xFF = parent join).
  uint8_t run_cap = 0u; ///< Nodes per run in the steered block reservation.
  uint8_t pad[1]{};     ///< Alignment padding.

  /// Occupied tip slot.
  static constexpr uint8_t FLAG_ACTIVE = 0x01u;
  /// Apical split at chain end.
  static constexpr uint8_t FLAG_CAN_APICAL_SPLIT = 0x02u;
  /// Tip carries the relay lineage.
  static constexpr uint8_t FLAG_IS_RELAY_LEADER = 0x04u;
  /// Tip growth has started.
  static constexpr uint8_t FLAG_GROWING = 0x08u;

  /** @return True when slot is occupied. */
  bool active() const { return (flags & FLAG_ACTIVE) != 0u; }
  /** @return True when chain splits apically at its end. */
  bool can_apical_split() const {
    return (flags & FLAG_CAN_APICAL_SPLIT) != 0u;
  }
  /** @return True when chain triggers a relay graft at its end. */
  bool is_relay_leader() const { return (flags & FLAG_IS_RELAY_LEADER) != 0u; }
  /** @return True when chain has started and not yet ended. */
  bool growing() const { return (flags & FLAG_GROWING) != 0u; }
};
static_assert(sizeof(BranchTip) <= 80);

/** @brief Structural event ordering kind (lower precedes higher at equal time). */
enum class BranchEventKind : uint8_t {
  CHAIN_END = 0,     ///< A chain finishes growing.
  FORK_START = 1,    ///< A scheduled midpoint fork starts growing.
  FORK_END = 2,      ///< A midpoint fork finishes growing.
  SIM_SPAWN = 4,     ///< Continuous periodic root spawn.
  BURST_RESPAWN = 5, ///< Burst wave respawn after cooldown.
};

/** @brief 12-byte event entry in the simulation priority heap. */
struct BranchEvent {
  uint32_t time_q8 = 0u; ///< Scheduled event time in Q8 ticks.
  uint32_t serial = 0u;  ///< Creating chain/block serial for total order.
  uint16_t block_slot = 0xFFFFu; ///< Target block or tip handle slot.
  uint8_t kind = 0u;             ///< BranchEventKind.
  uint8_t ordinal = 0u;          ///< Disambiguating child/run ordinal.

  /**
   * @param other Event to compare against.
   * @return True if this event precedes the other in heap order.
   */
  HS_HOT_INLINE bool precedes(const BranchEvent &other) const {
    if (time_q8 != other.time_q8)
      return time_q8 < other.time_q8;
    if (kind != other.kind)
      return kind < other.kind;
    if (serial != other.serial)
      return serial < other.serial;
    return ordinal < other.ordinal;
  }
};
static_assert(sizeof(BranchEvent) == 12);

/** @brief Live simulation counters and occupancy metrics. */
struct BranchGrowthStats {
  uint32_t active_tips = 0;    ///< Live tip records.
  uint32_t growing_chains = 0; ///< Chains currently growing (start <= t < end).
  uint32_t scheduled_chains = 0; ///< Chains scheduled ahead (t < start).
  uint32_t live_blocks = 0;      ///< Live blocks in pool.
  uint32_t live_runs = 0;        ///< Live non-retired runs.
  uint32_t live_nodes = 0;       ///< Nodes in live runs.
  uint32_t pool_bytes = 0;       ///< Bytes currently used at pool tail.
  uint32_t peak_pool_bytes = 0;  ///< High-water mark of pool bytes.
  uint32_t dropped_spawns = 0;   ///< Spawns dropped due to full tables/pool.
  uint32_t dropped_forks = 0;    ///< Forks dropped due to capacity limits.
  uint32_t dropped_events = 0;   ///< Event pushes rejected by the heap.
  uint32_t compactions = 0;      ///< Number of pool compactions run.
  uint32_t noise_evals = 0;      ///< Cumulative scalar noise evaluations.
  uint32_t max_generation = 0;   ///< Highest generation reached since regrow.
  float sim_time_sec = 0.0f;     ///< Elapsed simulation seconds (non-wrapped).
  float noise_phase = 0.0f;      ///< Wrapped noise loop phase in [0, 1).
};

/**
 * @brief OpenSimplex2 noise evaluator matching the branching engine contract.
 * @details Uses unmodified FastNoiseLite with frequency 1.0 on lattice coordinates
 * and a dedicated single-octave warp object for domain warping.
 */
class BranchNoiseField {
public:
  /**
   * @brief Configures the scalar and domain-warp generators.
   * @param params Active branching parameters.
   */
  HS_SIZE_FLASH_MEMBER void configure(const BranchingParams &params) {
    type = params.noise_type;
    const int octaves = std::clamp<int>(params.octaves, 1, 5);
    const uint32_t seed = params.seed;

    scalar_fnl.SetNoiseType(FastNoiseLite::NoiseType_OpenSimplex2);
    scalar_fnl.SetFrequency(1.0f);
    scalar_fnl.SetSeed(static_cast<int>(seed));
    scalar_fnl.SetFractalOctaves(octaves);
    scalar_fnl.SetFractalLacunarity(params.lacunarity);
    scalar_fnl.SetFractalGain(params.gain);
    scalar_fnl.SetFractalType(type == BranchNoiseType::RIDGED
                                  ? FastNoiseLite::FractalType_Ridged
                                  : FastNoiseLite::FractalType_FBm);

    // Single-octave domain warp sets mFractalBounding = 1.0 so amp stays exact.
    warp_fnl.SetNoiseType(FastNoiseLite::NoiseType_OpenSimplex2);
    warp_fnl.SetFractalType(FastNoiseLite::FractalType_None);
    warp_fnl.SetFractalOctaves(1);
    warp_fnl.SetDomainWarpType(FastNoiseLite::DomainWarpType_OpenSimplex2);
    warp_fnl.SetFrequency(0.8f);
    warp_fnl.SetDomainWarpAmp(1.15f);
    warp_fnl.SetSeed(static_cast<int>(branch_mix_seed(seed, 503u)));
  }

  /**
   * @brief Evaluates the scalar noise field at unit sphere point @p p.
   * @param p Unit sphere direction.
   * @param sample_scale Spatial lattice scale.
   * @param loop_offset Precomputed noise_sphere_loop_offset(phase).
   * @param eval_counter Optional counter incremented per FastNoiseLite call.
   * @return Noise value approximately in [-1, 1].
   */
  HS_HOT_FLASH_MEMBER float
  sample_scalar(const math::Vector &p, float sample_scale,
                const math::Vector &loop_offset,
                uint32_t *eval_counter = nullptr) const {
    if (type == BranchNoiseType::NONE)
      return 0.0f;
    const math::Vector q(p.x * sample_scale + loop_offset.x,
                         p.y * sample_scale + loop_offset.y,
                         p.z * sample_scale + loop_offset.z);
    return sample_scalar_at_lattice(q, eval_counter);
  }

  /**
   * @brief Samples scalar and projected tangent flow in (heading, lateral = p x h).
   * @param p Unit sphere point.
   * @param h Unit tangent heading at @p p.
   * @param sample_scale Spatial scale.
   * @param loop_offset Precomputed noise_sphere_loop_offset(phase).
   * @param need_gradient True when steering_mode is ALIGN or noise_type is CURL.
   * @param out_scalar Receives scalar sample.
   * @param out_flow_h Receives gradient or curl along @p h.
   * @param out_flow_b Receives gradient or curl along `p x h`.
   * @param eval_counter Optional sample counter.
   */
  HS_HOT_FLASH_MEMBER void
  sample_tangent_field(const math::Vector &p, const math::Vector &h,
                       float sample_scale, const math::Vector &loop_offset,
                       bool need_gradient, float &out_scalar, float &out_flow_h,
                       float &out_flow_b,
                       uint32_t *eval_counter = nullptr) const {
    if (type == BranchNoiseType::NONE) {
      out_scalar = 0.0f;
      out_flow_h = 0.0f;
      out_flow_b = 0.0f;
      return;
    }

    const math::Vector q = p * sample_scale + loop_offset;
    out_scalar = sample_scalar_at_lattice(q, eval_counter);
    if (!need_gradient) {
      out_flow_h = 0.0f;
      out_flow_b = 0.0f;
      return;
    }

    const math::Vector grad =
        math::tetrahedral_gradient(
            q,
            [&](const math::Vector &probe) HS_HOT_INLINE {
              return sample_scalar_at_lattice(probe, eval_counter);
            }) *
        sample_scale;

    const math::Vector b = math::cross(p, h);
    const float grad_h = math::dot(grad, h);
    const float grad_b = math::dot(grad, b);
    if (type == BranchNoiseType::CURL) {
      out_flow_h = -grad_b;
      out_flow_b = grad_h;
    } else {
      out_flow_h = grad_h;
      out_flow_b = grad_b;
    }
  }

private:
  HS_HOT_INLINE float sample_scalar_at_lattice(const math::Vector &q,
                                               uint32_t *eval_counter) const {
    float qx = q.x;
    float qy = q.y;
    float qz = q.z;
    if (type == BranchNoiseType::WARPED) {
      warp_fnl.DomainWarp(qx, qy, qz);
      if (eval_counter)
        ++(*eval_counter);
    }
    if (eval_counter)
      ++(*eval_counter);
    return hs::clamp(scalar_fnl.GetNoise(qx, qy, qz), -1.0f, 1.0f);
  }

  FastNoiseLite scalar_fnl;
  FastNoiseLite warp_fnl;
  BranchNoiseType type = BranchNoiseType::NONE;
};

namespace detail {

/**
 * @brief Rotates a vector around a unit axis.
 * @param v Vector to rotate.
 * @param axis Unit rotation axis.
 * @param angle Signed rotation in radians.
 * @return Rotated vector.
 */
HS_HOT_FLASH_MEMBER inline math::Vector
rotate_around_axis(const math::Vector &v, const math::Vector &axis,
                   float angle) {
  const float c = cosf(angle);
  const float s = sinf(angle);
  const float d = math::dot(axis, v);
  const math::Vector cr = math::cross(axis, v);
  return v * c + cr * s + axis * (d * (1.0f - c));
}

/**
 * @brief Interpolates along a great-circle arc between unit vectors.
 * @param p Arc start.
 * @param q Arc end.
 * @param u Fraction of the arc in [0, 1].
 * @param out_theta Optional destination for the arc angle in radians.
 * @return Interpolated unit vector.
 */
HS_HOT_FLASH_MEMBER inline math::Vector slerp_unit(const math::Vector &p,
                                                   const math::Vector &q,
                                                   float u,
                                                   float *out_theta = nullptr) {
  const float d = hs::clamp(math::dot(p, q), -1.0f, 1.0f);
  const float theta = acosf(d);
  if (out_theta)
    *out_theta = theta;
  if (theta < 1e-5f)
    return p;
  const float sin_theta = sinf(theta);
  if (sin_theta < 1e-4f) {
    const math::Vector b = math::perpendicular_axis(p);
    const float a = u * theta;
    return (p * cosf(a) + b * sinf(a)).normalized();
  }
  const float w0 = sinf((1.0f - u) * theta) / sin_theta;
  const float w1 = sinf(u * theta) / sin_theta;
  return (p * w0 + q * w1).normalized();
}

/**
 * @param p Unit position at the tangent origin.
 * @param q Unit position toward which the tangent points.
 * @return Unit tangent toward q, or an arbitrary unit tangent if degenerate.
 */
HS_HOT_FLASH_MEMBER inline math::Vector
sphere_tangent_toward(const math::Vector &p, const math::Vector &q) {
  const math::Vector t = q - p * math::dot(q, p);
  const float len2 = math::dot(t, t);
  if (len2 > 1e-12f)
    return t * (1.0f / sqrtf(len2));
  return math::perpendicular_axis(p);
}

/**
 * @brief Includes an interior great-circle latitude extremum in Scan bounds.
 * @param prev_p Previous unit position.
 * @param p Current unit position.
 * @param io_lat_min Current minimum latitude in radians.
 * @param io_lat_max Current maximum latitude in radians.
 * @return 1 if the arc has an interior latitude extremum, otherwise 0.
 */
HS_FLASH_MEMBER inline uint8_t
expand_scan_turn_bounds(const math::Vector &prev_p, const math::Vector &p,
                        float &io_lat_min, float &io_lat_max) {
  const math::Vector n = math::cross(prev_p, p);
  const float n2 = math::dot(n, n);
  if (n2 <= 1e-14f)
    return 0u;
  const math::Vector n_u = n * (1.0f / sqrtf(n2));
  const float ta_y = -math::cross(prev_p, n_u).y;
  const float tb_y = math::cross(n_u, p).y;
  if ((ta_y > 0.0f) == (tb_y > 0.0f))
    return 0u;
  const float lat_ext = asinf(sqrtf(fmaxf(0.0f, 1.0f - n_u.y * n_u.y)));
  if (ta_y > 0.0f) {
    if (lat_ext > io_lat_max)
      io_lat_max = lat_ext;
  } else {
    if (-lat_ext < io_lat_min)
      io_lat_min = -lat_ext;
  }
  return 1u;
}

/// One step of the signed 16-bit latitude encoding, in radians.
inline constexpr float LAT_QUANTUM = (0.5f * math::PI_F) / 32767.0f;

/**
 * @param lat_rad Latitude in radians.
 * @return Signed 16-bit encoding over [-pi/2, pi/2].
 */
HS_HOT_INLINE inline int16_t encode_lat_i16(float lat_rad) {
  constexpr float INV_HALF_PI = 2.0f / math::PI_F;
  return static_cast<int16_t>(
      lroundf(hs::clamp(lat_rad * INV_HALF_PI, -1.0f, 1.0f) * 32767.0f));
}

/**
 * @param lat_i16 Encoded latitude.
 * @return Latitude in radians.
 */
inline float decode_lat_i16(int16_t lat_i16) {
  return (static_cast<float>(lat_i16) * (1.0f / 32767.0f)) *
         (0.5f * math::PI_F);
}

/**
 * @param lat_rad Latitude in radians.
 * @return Signed 16-bit encoding over [-pi/2, pi/2] rounded down (conservative floor).
 */
HS_HOT_INLINE inline int16_t encode_lat_min_i16(float lat_rad) {
  constexpr float INV_HALF_PI = 2.0f / math::PI_F;
  return static_cast<int16_t>(
      floorf(hs::clamp(lat_rad * INV_HALF_PI, -1.0f, 1.0f) * 32767.0f));
}

/**
 * @param lat_rad Latitude in radians.
 * @return Signed 16-bit encoding over [-pi/2, pi/2] rounded up (conservative ceil).
 */
HS_HOT_INLINE inline int16_t encode_lat_max_i16(float lat_rad) {
  constexpr float INV_HALF_PI = 2.0f / math::PI_F;
  return static_cast<int16_t>(
      ceilf(hs::clamp(lat_rad * INV_HALF_PI, -1.0f, 1.0f) * 32767.0f));
}

/**
 * @param radius Angular cap radius in radians.
 * @param pad_arc Member arc in radians for the nonconvex cap margin.
 * @return Conservative unsigned 16-bit encoding over [0, pi].
 */
HS_HOT_INLINE inline uint16_t encode_cap_radius_u16(float radius,
                                                    float pad_arc) {
  if (radius > 0.5f * math::PI_F)
    radius = fminf(math::PI_F, radius + 0.5f * pad_arc);
  radius = fminf(math::PI_F, radius + 5e-4f);
  return static_cast<uint16_t>(std::min<long>(
      65535l,
      lroundf(ceilf(hs::clamp(radius / math::PI_F, 0.0f, 1.0f) * 65535.0f))));
}

/**
 * @param az_rad Azimuth in radians.
 * @return Signed 16-bit encoding over [-pi, pi].
 */
HS_HOT_INLINE inline int16_t encode_az_i16(float az_rad) {
  constexpr float INV_PI = 1.0f / math::PI_F;
  return static_cast<int16_t>(
      lroundf(hs::clamp(az_rad * INV_PI, -1.0f, 1.0f) * 32767.0f));
}

/// Encoded midpoint azimuth and turn flag for a Scan member.
struct ScanMemberFields {
  int16_t cap_az_i16; ///< Encoded member midpoint azimuth.
  uint8_t turn_flag;  ///< Whether the arc turns in latitude.
};

/**
 * @param start Unit position at the start of the member.
 * @param end Unit position at the end of the member.
 * @param lat_min Minimum latitude, widened for a turn.
 * @param lat_max Maximum latitude, widened for a turn.
 * @return Midpoint azimuth and turn flag.
 */
HS_HOT_INLINE inline ScanMemberFields
scan_member_fields(const math::Vector &start, const math::Vector &end,
                   float &lat_min, float &lat_max) {
  const math::Vector sum = start + end;
  const math::Vector mid = sum.length() > 1e-6f ? sum.normalized() : end;
  return {encode_az_i16(atan2f(mid.z, mid.x)),
          expand_scan_turn_bounds(start, end, lat_min, lat_max)};
}

/**
 * @param node Member-end node.
 * @param fields Member midpoint azimuth and turn flag.
 * @param arc Member arc length in radians.
 * @param arc_unit Radians per quantized arc unit.
 */
HS_HOT_INLINE inline void store_scan_member_fields(BranchScanNode &node,
                                                   ScanMemberFields fields,
                                                   float arc, float arc_unit) {
  node.cap_az_i16 = fields.cap_az_i16;
  node.arc_units = static_cast<uint8_t>(
      std::min<long>(255l, lroundf(ceilf(arc / arc_unit))));
  node.turn_flag = fields.turn_flag;
}

/// Position and absolute Q8 birth time of an interior Scan node.
struct ScanSpanPoint {
  math::Vector pos;  ///< Unit direction.
  uint32_t birth_q8; ///< Absolute birth time in Q8 ticks.
};

/**
 * @tparam W Canvas width in columns.
 * @tparam PointAt Callable returning a ScanSpanPoint at a node index.
 * @param start Span start.
 * @param end Span end.
 * @param first First interior node index.
 * @param past_end One past the last interior node index.
 * @param point_at Reads interior nodes in ascending index order.
 * @return Whether the points fit the span's spatial and birth-time tolerances.
 */
template <int W, typename PointAt>
HS_HOT_INLINE inline bool
scan_span_within_tol(ScanSpanPoint start, ScanSpanPoint end, uint8_t first,
                     uint8_t past_end, PointAt point_at) {
  const float full_arc =
      acosf(hs::clamp(math::dot(start.pos, end.pos), -1.0f, 1.0f));
  if (full_arc > BRANCH_SCAN_SIMPLIFY_MAX_ARC || full_arc < 1e-5f)
    return false;
  const math::Vector cr = math::cross(start.pos, end.pos);
  const float cr2 = math::dot(cr, cr);
  if (cr2 < math::EPS_CROSS_SQ)
    return false;
  const math::Vector nu = cr * (1.0f / sqrtf(cr2));
  const math::Vector ea = math::cross(nu, start.pos);
  const math::Vector eb = math::cross(end.pos, nu);
  constexpr uint32_t TIME_TOL_Q8 =
      std::max<uint32_t>(1u, BRANCH_TIME_SCALE / (W / 2));
  const int64_t dt_full = static_cast<int64_t>(end.birth_q8) - start.birth_q8;
  for (uint8_t i = first; i < past_end; ++i) {
    const ScanSpanPoint point = point_at(i);
    if (math::dot(point.pos, ea) < 0.0f || math::dot(point.pos, eb) < 0.0f)
      return false;
    const float dev =
        asinf(hs::clamp(fabsf(math::dot(point.pos, nu)), 0.0f, 1.0f));
    if (dev > BRANCH_SCAN_SIMPLIFY_ARC_TOL)
      return false;
    const float arc =
        acosf(hs::clamp(math::dot(start.pos, point.pos), -1.0f, 1.0f));
    const float u = hs::clamp(arc / full_arc, 0.0f, 1.0f);
    const int64_t predicted =
        static_cast<int64_t>(start.birth_q8) +
        llround(static_cast<double>(dt_full) * static_cast<double>(u));
    const auto error =
        std::llabs(static_cast<int64_t>(point.birth_q8) - predicted);
    if (static_cast<uint64_t>(error) > TIME_TOL_Q8)
      return false;
  }
  return true;
}

/**
 * @param az_i16 Encoded azimuth.
 * @return Azimuth in radians.
 */
inline float decode_az_i16(int16_t az_i16) {
  return (static_cast<float>(az_i16) * (1.0f / 32767.0f)) * math::PI_F;
}

/**
 * @param max_hop_q8 Largest hop duration in Q8 ticks.
 * @return Smallest power-of-two time-unit exponent that fits 254 units,
 * capped at 15.
 */
inline uint8_t choose_time_unit_code(uint32_t max_hop_q8) {
  if (max_hop_q8 <= 254u)
    return 0u;
  const uint32_t min_unit = (max_hop_q8 + 253u) / 254u;
  uint8_t code = 0u;
  uint32_t unit = 1u;
  while (unit < min_unit && code < 15u) {
    unit <<= 1u;
    ++code;
  }
  return code;
}

/**
 * @param max_arc Largest arc length in radians.
 * @return Smallest arc-unit code that fits 255 units, capped at 16.
 */
HS_HOT_INLINE inline uint8_t choose_arc_unit_code(float max_arc) {
  constexpr int MIN_EXP = -16;
  uint8_t code = 0u;
  while (code < 16u) {
    const float unit = ldexpf(1.0f, static_cast<int>(code) + MIN_EXP);
    if (ceilf(max_arc / unit) <= 255.0f)
      return code;
    ++code;
  }
  return 16u;
}

/**
 * @param code Arc-unit exponent biased by 16.
 * @return Arc length per encoded unit in radians.
 */
inline float decode_arc_unit(uint8_t code) {
  return ldexpf(1.0f, static_cast<int>(code) - 16);
}

/**
 * @brief Resolves subdivision depth and branching factor for a motif.
 * @param mode Midpoint motif.
 * @param requested Requested subdivision depth.
 * @param out_max Effective maximum depth.
 * @param out_base Number of subspans per subdivision.
 */
inline void motif_subdivision_info(BranchMidpointMode mode, uint8_t requested,
                                   uint8_t &out_max, uint32_t &out_base) {
  if (mode == BranchMidpointMode::KOCH) {
    out_max = requested < 5u ? requested : 5u;
    out_base = 4u;
  } else if (mode == BranchMidpointMode::FLOWSNAKE) {
    out_max = requested < 6u ? requested : 6u;
    out_base = 3u;
  } else {
    out_max = requested;
    out_base = 2u;
  }
}

/**
 * @brief Caps requested subdivision depth so leaf segments stay near or above
 *        BRANCH_MIN_SUBDIV_ARC.
 * @param mode Midpoint motif.
 * @param requested Requested subdivision depth.
 * @param span_arc Great-circle arc of the span in radians.
 * @param out_max Receives effective maximum subdivision depth.
 * @param out_base Receives number of subspans per subdivision.
 */
HS_FLASH_MEMBER inline void adaptive_subdivision_info(BranchMidpointMode mode,
                                                      uint8_t requested,
                                                      float span_arc,
                                                      uint8_t &out_max,
                                                      uint32_t &out_base) {
  motif_subdivision_info(mode, requested, out_max, out_base);
  if (out_max == 0u)
    return;
  const float shrink =
      mode == BranchMidpointMode::KOCH
          ? 3.0f
          : (mode == BranchMidpointMode::FLOWSNAKE ? 2.65f : 2.0f);
  float leaf_arc = span_arc;
  uint8_t levels = 0u;
  while (levels < out_max && leaf_arc > BRANCH_MIN_SUBDIV_ARC) {
    leaf_arc /= shrink;
    ++levels;
  }
  out_max = levels;
}

/// Scratch layout used during one single-call plan build inside 16 KB.
struct PlanBuildScratch {
  static constexpr size_t MAX_NODES = 960u; ///< Node scratch capacity.
  static constexpr size_t MAX_RUNS = 255u;  ///< Run scratch capacity.
  static constexpr size_t MAX_FORKS = 80u;  ///< Fork queue capacity.

  /// Temporary run record before pruning, sorting, and packing.
  struct RunDesc {
    uint32_t start_q8;   ///< Run start time in Q8 ticks.
    uint32_t death_q8;   ///< Last node's expiry time in Q8 ticks.
    uint16_t first_node; ///< Index into the scratch node arrays.
    uint8_t node_count;  ///< Number of nodes held in scratch for this run.
    uint8_t parent_run;  ///< Scratch parent run index, or 0xFF for no parent.
    uint8_t parent_node; ///< Node index within the parent run.
    uint8_t energy_u8;   ///< Energy in [0, 1] encoded as [0, 255].
    uint8_t gen_flags;   ///< Generation in the low nibble, run flags above.
  };
  static_assert(sizeof(RunDesc) == 16);

  /// Deferred midpoint fork with its attachment and growth parameters.
  struct QueuedFork {
    uint32_t birth_q8;     ///< Fork scheduling time in Q8 ticks.
    uint32_t fork_seed;    ///< Deterministic seed for fork geometry.
    float energy;          ///< Fork energy after parental falloff.
    float speed_scale;     ///< Fork speed multiplier.
    int16_t oct_qx;        ///< Octahedral x coordinate of the fork endpoint.
    int16_t oct_qy;        ///< Octahedral y coordinate of the fork endpoint.
    uint16_t parent_run;   ///< Scratch index of the attachment run.
    uint8_t parent_node;   ///< Attachment node index in the parent run.
    uint8_t fork_subs;     ///< Subdivision depth for the fork.
    uint8_t fork_order;    ///< Midpoint fork nesting level.
    uint8_t tree_depth;    ///< Fork generation for lifetime and render data.
    uint8_t chirality_pos; ///< 1 for positive chirality, 0 for negative.
    uint8_t pad;           ///< Alignment padding.
  };
  static_assert(sizeof(QueuedFork) == 28);

  // SOA node storage (9 bytes/node).
  uint32_t node_birth_q8[MAX_NODES]; ///< Absolute node birth times in Q8 ticks.
  int16_t node_oct[MAX_NODES * 2];   ///< Interleaved octahedral x and y.
  uint8_t
      node_noise_and_end[MAX_NODES]; ///< Seven-bit noise and member-end flag.
  uint8_t pad_nodes[3];              ///< Padding before run storage.

  RunDesc runs[MAX_RUNS];       ///< Run records in build order.
  QueuedFork forks[MAX_FORKS];  ///< Pending forks in queue order.
  uint8_t run_order[MAX_RUNS];  ///< Kept run indices in expiry order.
  uint8_t old_to_new[MAX_RUNS]; ///< Build-to-packed index map, 0xFF if absent.
  uint8_t chain_fork_order[MAX_RUNS]; ///< Nesting level used for run pruning.
};

static_assert(sizeof(PlanBuildScratch) <= DEFAULT_SCRATCH_A_SIZE,
              "PlanBuildScratch must fit inside 16 KB scratch arena A");

/// Iterative span/fork task frame kept in scratch_arena_b instead of recursion.
struct MidpointTask {
  static constexpr uint8_t KIND_SUBDIVIDE = 0u;  ///< Subdivide this span.
  static constexpr uint8_t KIND_QUEUE_FORK = 1u; ///< Queue an endpoint fork.
  math::Vector a;                                ///< First endpoint.
  math::Vector b;                                ///< Second endpoint.
  uint32_t seed = 0u;            ///< Deterministic subdivision seed.
  float delta = 0.0f;            ///< Displacement amplitude.
  float local_mag = 0.0f;        ///< Local displacement magnitude.
  uint8_t kind = KIND_SUBDIVIDE; ///< Pending span operation.
  uint8_t level = 0u;            ///< Remaining subdivision depth.
  int8_t chirality = 1;          ///< Signed turn direction.
};

} // namespace detail

/**
 * @brief Fixed-capacity spherical branching growth simulation.
 * @tparam W Display width in columns.
 * @tparam POOL_BYTES Byte capacity of the contiguous block/run/node pool.
 * @tparam BLOCK_CAP Maximum simultaneous live block handles.
 * @tparam TIP_CAP Maximum active tips / steered wavefronts.
 * @tparam EVENT_CAP Priority heap capacity for structural events.
 */
template <int W, int POOL_BYTES, int BLOCK_CAP, int TIP_CAP, int EVENT_CAP>
class BranchGrowth
    : public AnimationBase<
          BranchGrowth<W, POOL_BYTES, BLOCK_CAP, TIP_CAP, EVENT_CAP>> {
  static_assert(POOL_BYTES >= 4096 && POOL_BYTES % 4 == 0 &&
                    static_cast<size_t>(POOL_BYTES) <= BRANCH_MAX_POOL_BYTES,
                "POOL_BYTES must be a 4-byte multiple in [4096, 262140]");
  static_assert(BLOCK_CAP > 0 && BLOCK_CAP <= 32767,
                "BLOCK_CAP must fit 15-bit joined block slots");
  static_assert(TIP_CAP > 0 && TIP_CAP <= BRANCH_MAX_TIP_CAP,
                "TIP_CAP must be in [1, 512]");
  static_assert(EVENT_CAP >= TIP_CAP + 4); // Chain ends and lifecycle events.

public:
  static constexpr int POOL_CAPACITY = POOL_BYTES; ///< Pool capacity in bytes.
  static constexpr int BLOCK_CAPACITY = BLOCK_CAP; ///< Handle table capacity.
  static constexpr int TIP_CAPACITY = TIP_CAP;     ///< Tip table capacity.
  static constexpr int EVENT_CAPACITY = EVENT_CAP; ///< Event heap capacity.

  /**
   * @brief Binds pool, handles, tips, and event queue storage from @p arena once.
   * @param arena Persistent arena providing all storage.
   * @param frames_per_second Simulation frame rate used for second-to-frame conversion.
   */
  HS_SIZE_FLASH_MEMBER void init(Arena &arena, float frames_per_second) {
    HS_CHECK(!pool_bound(), "BranchGrowth::init called twice");
    HS_CHECK(frames_per_second > 0.0f && std::isfinite(frames_per_second),
             "BranchGrowth::init requires positive finite frame rate");
    fps_value = frames_per_second;

    pool_buf = reinterpret_cast<uint8_t *>(
        arena.allocate_n<uint32_t>(static_cast<size_t>(POOL_BYTES) / 4u));
    handles.bind(arena, static_cast<size_t>(BLOCK_CAP));
    tips.bind(arena, static_cast<size_t>(TIP_CAP));
    events.bind(arena, static_cast<size_t>(EVENT_CAP));

    for (int i = 0; i < BLOCK_CAP; ++i)
      handles.emplace_back();
    for (int i = 0; i < TIP_CAP; ++i)
      tips.emplace_back();
    for (int i = 0; i < EVENT_CAP; ++i)
      events.emplace_back();
    clear_storage();
  }

  /**
   * @brief Clears all stored geometry and reseeds initial roots.
   * @param new_params Initial parameters.
   */
  HS_SIZE_FLASH_MEMBER void regrow(const BranchingParams &new_params) {
    HS_CHECK(pool_bound(), "BranchGrowth::regrow before init");
    clear_storage();
    params = clamp_params(new_params);
    noise.configure(params);
    noise_phase_value = 0.0f;
    sim_elapsed_frames = 0.0;
    stats_data = {};
    stats_data.noise_phase = noise_phase_value;

    spawn_wave_event(now_q8, 0u);
    run_until(now_q8);
    refresh_counts();
  }

  /**
   * @brief Updates active parameters for future hops, spawns, and plans.
   * @details Existing blocks keep their written geometry, lifetime, fade curve,
   * and stroke.
   * @param new_params Updated parameters.
   */
  HS_SIZE_FLASH_MEMBER void set_params(const BranchingParams &new_params) {
    params = clamp_params(new_params);
    noise.configure(params);
  }

  /**
   * @brief Stops old growing chains at their current hop and starts new roots.
   * @details Used when structural fields change without clearing already-grown
   * branches. Runs that have yet to start are marked dead. Started planned
   * runs drop the nodes after their in-progress hop.
   * @param new_params Committed new structural parameters.
   */
  HS_FLASH_MEMBER void commit_structural(const BranchingParams &new_params) {
    HS_CHECK(pool_bound(), "BranchGrowth::commit_structural before init");

    // Cancel every growing tip, seal any open Scan member, and rebuild free list.
    for (int i = 0; i < TIP_CAP; ++i) {
      if (tips[i].active())
        seal_steered_tip_last_node(tips[i]);
      tips[i] = BranchTip{};
      tips[i].block_slot = static_cast<uint16_t>(i + 1);
    }
    tips[TIP_CAP - 1].block_slot = 0xFFFFu;
    free_tip_head = 0u;
    active_tip_count = 0u;
    growing_chain_count = 0u;

    // Stop unstarted runs/suffixes at frame_start and reclaim unused slack on compaction.
    size_t off = 0;
    while (off < pool_used) {
      auto *hdr = reinterpret_cast<BranchBlockHeader *>(pool_buf + off);
      const size_t blk_bytes = hdr->byte_size();
      hdr->flags = static_cast<uint8_t>(hdr->flags & ~BRANCH_BLOCK_GROWING);
      if (hdr->is_live()) {
        trim_trailing_empty_runs(*hdr);
        const uint8_t base_drop = hdr->dropped_count;
        auto *runs = reinterpret_cast<BranchRunHeader *>(
            pool_buf + off + sizeof(BranchBlockHeader));

        if (!hdr->is_steered())
          truncate_planned_runs(off, *hdr);

        uint32_t new_end = hdr->base_time;
        for (uint8_t r = hdr->retired_count; r < hdr->run_count; ++r) {
          BranchRunHeader &rh = runs[r - base_drop];
          if (rh.is_dead())
            continue;
          const uint32_t d = compute_run_death(*hdr, r, rh);
          if (d > new_end)
            new_end = d;
        }
        hdr->end_time = new_end;
      }
      off += blk_bytes;
    }

    // Clear pending events so old scheduled forks/spawns never fire.
    event_count = 0;

    burst_pending = false;

    set_params(new_params);
    spawn_wave_event(frame_start_ticks, next_serial++);
    run_until(frame_start_ticks);
    refresh_counts();
  }

  /**
   * @brief Advances simulation state by @p frames frames without needing a Canvas.
   * @param frames Frame delta (1.0f for normal step).
   */
  HS_FLASH_MEMBER void advance(float frames) {
    HS_CHECK(pool_bound(), "BranchGrowth::advance before init");
    if (!(frames > 0.0f) || !std::isfinite(frames))
      return;

    const float frame_dt_sec = frames / fps_value;
    if (params.animate_noise && params.noise_speed > 0.0f) {
      const float step_units =
          frame_dt_sec * params.noise_speed * (1.0f + params.noise_drift);
      const float delta_turns =
          step_units / (math::TWO_PI_F * math::NOISE_LOOP_RADIUS);
      noise_phase_value = math::wrap_t(noise_phase_value + delta_turns);
    }

    uint32_t delta_q8 = BRANCH_TIME_SCALE;
    if (frames != 1.0f) {
      const double ticks = sim_elapsed_frames * BRANCH_TIME_SCALE;
      const double remainder = ticks - std::round(ticks);
      delta_q8 = static_cast<uint32_t>(std::round(
          static_cast<double>(frames) * BRANCH_TIME_SCALE + remainder));
    }
    frame_start_ticks = now_q8;
    const uint32_t target_q8 = now_q8 + delta_q8;

    retire_before(frame_start_ticks);

    const float phase_rate_per_q8 =
        (params.animate_noise && params.noise_speed > 0.0f)
            ? (params.noise_speed * (1.0f + params.noise_drift)) /
                  (fps_value * static_cast<float>(BRANCH_TIME_SCALE) *
                   math::TWO_PI_F * math::NOISE_LOOP_RADIUS)
            : 0.0f;

    phase_base_q8 = frame_start_ticks;
    phase_at_base =
        noise_phase_value - static_cast<float>(delta_q8) * phase_rate_per_q8;
    phase_per_q8 = phase_rate_per_q8;

    // Ensure lifecycle spawn/burst triggers exist if tree became idle.
    ensure_lifecycle_event(frame_start_ticks);

    // Advance all active steered tips until their next structural event or past target_q8.
    advance_steered_tips(target_q8);

    // Process structural events in total (time, kind, serial, ordinal) order.
    run_until(target_q8);

    // After events, make sure any remaining steered tips reach past target_q8.
    advance_steered_tips(target_q8);

    now_q8 = target_q8;
    frame_end_ticks = target_q8;
    sim_elapsed_frames += static_cast<double>(frames);

    if (now_q8 >= BRANCH_REBASE_THRESHOLD)
      rebase_clocks();

    refresh_counts();
  }

  /**
   * @brief Advances the simulation by one animation frame.
   * @param canvas Current animation canvas.
   */
  HS_FLASH_MEMBER void step(Canvas &canvas) override {
    AnimationBase<BranchGrowth<W, POOL_BYTES, BLOCK_CAP, TIP_CAP,
                               EVENT_CAP>>::step(canvas);
    advance(1.0f);
  }

  /**
   * @brief Evaluates fadeout curve for normalized age in [0, 1].
   * @param curve Block fade curve.
   * @param age_norm Normalized age `(t - birth) / life`.
   * @return Alpha in [0, 1].
   */
  HS_HOT_INLINE static float fade_alpha(BranchFadeCurve curve, float age_norm) {
    if (age_norm < 0.0f || age_norm >= 1.0f)
      return 0.0f;
    switch (curve) {
    case BranchFadeCurve::SMOOTH: {
      const float s = age_norm * age_norm * (3.0f - 2.0f * age_norm);
      return 1.0f - s;
    }
    case BranchFadeCurve::LINEAR:
      return 1.0f - age_norm;
    case BranchFadeCurve::AFTERGLOW:
      return powf(1.0f - age_norm, 2.1f);
    case BranchFadeCurve::CRISP: {
      if (age_norm <= 0.66f)
        return 1.0f;
      const float u = (age_norm - 0.66f) * (1.0f / 0.34f);
      return 1.0f - u * u * (3.0f - 2.0f * u);
    }
    }
    return 0.0f;
  }

  /**
   * @brief Evaluates growth gate and fade alpha for a node birth, time, and life.
   * @param curve Block fade curve.
   * @param birth_q8 Node birth time in Q8 ticks.
   * @param time_q8 Evaluation time in Q8 ticks.
   * @param life_q8 Run lifetime in Q8 ticks.
   * @return Alpha in [0, 1] (0 before birth or after death).
   */
  HS_HOT_INLINE static float fade_alpha(BranchFadeCurve curve,
                                        uint32_t birth_q8, uint32_t time_q8,
                                        uint32_t life_q8) {
    if (time_q8 < birth_q8 || life_q8 == 0u)
      return 0.0f;
    const uint32_t age_q8 = time_q8 - birth_q8;
    if (age_q8 >= life_q8)
      return 0.0f;
    return fade_alpha(curve,
                      static_cast<float>(age_q8) / static_cast<float>(life_q8));
  }

  /** @brief Age and opacity of a branch sample. */
  struct SampleWeight {
    float age_norm; ///< Age as a fraction of the run lifetime.
    float alpha;    ///< Fade and glow weight, zero outside the run lifetime.
  };

  /** @brief Evaluates fade inside a sample's lifetime window.
   * @param curve Run fade curve.
   * @param age_frames Sample age in frames.
   * @param life_frames Run lifetime in frames.
   * @return Normalized age and fade opacity. */
  HS_HOT_INLINE static SampleWeight
  sample_fade(BranchFadeCurve curve, float age_frames, float life_frames) {
    if (age_frames < 0.0f || age_frames >= life_frames)
      return {0.0f, 0.0f};
    const float age_norm = age_frames / life_frames;
    const float fade = fade_alpha(curve, age_norm);
    return {age_norm, fade <= 0.0f ? 0.0f : fade};
  }

  /** @brief Returns the constant glow multiplier for one run.
   * @param glow Glow intensity.
   * @param energy Normalized run energy.
   * @return Opacity multiplier in [0, 1]. */
  HS_HOT_INLINE static float sample_glow_gain(float glow, float energy) {
    return hs::clamp(0.45f + 0.55f * glow * (0.65f + 0.35f * energy), 0.0f,
                     1.0f);
  }

  /** @brief Evaluates the branch lifetime window, fade curve and glow.
   * @param curve Run fade curve.
   * @param age_frames Sample age in frames.
   * @param life_frames Run lifetime in frames.
   * @param glow Glow intensity.
   * @param energy Normalized run energy.
   * @return Age and opacity weight. */
  HS_HOT_INLINE static SampleWeight sample_weight(BranchFadeCurve curve,
                                                  float age_frames,
                                                  float life_frames, float glow,
                                                  float energy) {
    auto sample = sample_fade(curve, age_frames, life_frames);
    if (sample.alpha <= 0.0f)
      return sample;
    sample.alpha *= sample_glow_gain(glow, energy);
    return sample;
  }

  /** @return Current frame start time in Q8 ticks. */
  uint32_t frame_start_q8() const { return frame_start_ticks; }
  /** @return Current frame end time in Q8 ticks. */
  uint32_t frame_end_q8() const { return frame_end_ticks; }
  /** @return Configured frame rate in frames per second. */
  float frames_per_second() const { return fps_value; }
  /** @return Current noise loop phase in [0, 1). */
  float noise_phase() const { return noise_phase_value; }
  /**
   * @brief Sets the noise loop phase.
   * @param phase Cycle fraction, wrapped to [0, 1).
   */
  void set_noise_phase(float phase) {
    noise_phase_value = math::wrap_t(phase);
    phase_base_q8 = now_q8;
    phase_at_base = noise_phase_value;
    stats_data.noise_phase = noise_phase_value;
  }
  /** @return Active simulation parameters. */
  const BranchingParams &active_params() const { return params; }
  /** @return Configured noise evaluator. */
  const BranchNoiseField &noise_field() const { return noise; }
  /** @return Latest simulation statistics. */
  const BranchGrowthStats &stats() const { return stats_data; }

  /** @return Bytes currently allocated up to pool tail. */
  size_t pool_bytes_used() const { return pool_used; }
  /** @return Total pool capacity in bytes. */
  size_t pool_capacity() const { return static_cast<size_t>(POOL_BYTES); }
  /** @return Pointer to raw pool bytes. */
  const uint8_t *pool_data() const { return pool_buf; }

  /** @return Pointer to first block in storage order, or nullptr if pool empty. */
  const BranchBlockHeader *first_block() const {
    if (pool_used < sizeof(BranchBlockHeader))
      return nullptr;
    return reinterpret_cast<const BranchBlockHeader *>(pool_buf);
  }

  /**
   * @brief Advances to the next contiguous block in pool storage order.
   * @param current Current block pointer inside the pool.
   * @return Next block pointer, or nullptr at pool end.
   */
  const BranchBlockHeader *next_block(const BranchBlockHeader *current) const {
    if (!current)
      return nullptr;
    const size_t off = reinterpret_cast<const uint8_t *>(current) - pool_buf +
                       current->byte_size();
    if (off + sizeof(BranchBlockHeader) > pool_used)
      return nullptr;
    return reinterpret_cast<const BranchBlockHeader *>(pool_buf + off);
  }

  /** @return Current maximum members per Scan run. */
  uint8_t scan_run_limit_value() const { return scan_run_limit; }

  /** @return Current maximum joined children per Scan group. */
  uint8_t scan_join_limit_value() const { return scan_join_limit; }

  /** @return Side-shoot join slots added to the steered Scan apical reserve. */
  uint8_t scan_sideshoot_reserve_value() const {
    return scan_sideshoot_reserve;
  }

  /**
   * @param slot Handle table index.
   * @return Handle table entry at that index.
   */
  const BranchHandle &handle(uint16_t slot) const {
    HS_CHECK(slot < static_cast<uint16_t>(BLOCK_CAP),
             "BranchGrowth::handle slot out of range");
    return handles[slot];
  }

  /**
   * @brief Resolves a block slot and generation to its live block header.
   * @param slot Handle slot index.
   * @param expected_gen Expected handle generation.
   * @return Block header pointer if live and matching, else nullptr.
   */
  HS_FLASH_MEMBER const BranchBlockHeader *
  block_by_slot(uint16_t slot, uint8_t expected_gen) const {
    if (slot >= static_cast<uint16_t>(BLOCK_CAP))
      return nullptr;
    const BranchHandle &h = handles[slot];
    if (h.state == 0u || h.generation != expected_gen)
      return nullptr;
    if (block_offset(h) + sizeof(BranchBlockHeader) > pool_used)
      return nullptr;
    return block_at(slot);
  }

  /**
   * @brief Resolves a block's parent block/run/node reference if still unretired.
   * @param child Child block header.
   * @param out_parent Receives resolved parent block pointer.
   * @return True when parent block exists, generation matches, and parent_run is live.
   */
  HS_FLASH_MEMBER bool
  resolve_block_parent(const BranchBlockHeader &child,
                       const BranchBlockHeader *&out_parent) const {
    if (child.parent_slot == 0xFFFFu)
      return false;
    const BranchBlockHeader *p =
        block_by_slot(child.parent_slot, child.parent_gen);
    if (!p || child.parent_run < p->retired_count ||
        child.parent_run >= p->run_count)
      return false;
    out_parent = p;
    return true;
  }

  /**
   * @param block Owning block.
   * @param run_idx Absolute run index in [block.dropped_count, block.run_count).
   * @return Run header in pool storage.
   */
  HS_HOT_INLINE const BranchRunHeader &
  run_header(const BranchBlockHeader &block, uint8_t run_idx) const {
    HS_CHECK(run_idx >= block.dropped_count && run_idx < block.run_count,
             "BranchGrowth::run_header index out of range");
    const uint8_t *base = reinterpret_cast<const uint8_t *>(&block);
    const auto *runs = reinterpret_cast<const BranchRunHeader *>(
        base + sizeof(BranchBlockHeader));
    return runs[run_idx - block.dropped_count];
  }

  /**
   * @brief Computes byte offset of @p run_idx's node/group payload from block start.
   * @param block Owning block.
   * @param run_idx Absolute run index in `[block.dropped_count, block.run_count)`.
   * @return Byte offset from `&block`.
   */
  HS_FLASH_MEMBER size_t run_payload_offset(const BranchBlockHeader &block,
                                            uint8_t run_idx) const {
    const uint8_t live_headers = block.run_count - block.dropped_count;
    size_t off = sizeof(BranchBlockHeader) +
                 static_cast<size_t>(live_headers) * sizeof(BranchRunHeader);
    const size_t node_bytes =
        block.is_scan() ? sizeof(BranchScanNode) : sizeof(BranchPlotNode);
    for (uint8_t r = block.dropped_count; r < run_idx; ++r) {
      const BranchRunHeader &rh = run_header(block, r);
      if (block.is_scan()) {
        const auto *grp = reinterpret_cast<const BranchScanGroupRecord *>(
            reinterpret_cast<const uint8_t *>(&block) + off);
        off += detail::scan_group_bytes(grp->joined_cap);
      }
      off += static_cast<size_t>(rh.node_count) * node_bytes;
    }
    return off;
  }

  /**
   * @param block Owning Scan block.
   * @param run_idx Absolute run index.
   * @return Scan group record stored before the run's nodes.
   */
  const BranchScanGroupRecord &scan_group_record(const BranchBlockHeader &block,
                                                 uint8_t run_idx) const {
    HS_CHECK(block.is_scan(), "scan_group_record requires Scan block");
    const size_t off = run_payload_offset(block, run_idx);
    return *reinterpret_cast<const BranchScanGroupRecord *>(
        reinterpret_cast<const uint8_t *>(&block) + off);
  }

  /**
   * @param block Owning Scan block.
   * @param run_idx Absolute run index.
   * @return Pointer to the run's joined-child array.
   */
  const BranchJoinedEntry *scan_joined_entries(const BranchBlockHeader &block,
                                               uint8_t run_idx) const {
    HS_CHECK(block.is_scan(), "scan_joined_entries requires Scan block");
    const size_t off = run_payload_offset(block, run_idx);
    return reinterpret_cast<const BranchJoinedEntry *>(
        reinterpret_cast<const uint8_t *>(&block) + off +
        sizeof(BranchScanGroupRecord));
  }

  /**
   * @param block Owning block.
   * @param run_idx Absolute run index.
   * @param node_idx Zero-based node index within the run.
   * @return Plot fields copied from the stored Plot or Scan node.
   */
  BranchPlotNode read_plot_node(const BranchBlockHeader &block, uint8_t run_idx,
                                uint8_t node_idx) const {
    (void)checked_plot_run(block, run_idx, node_idx);
    return run_nodes(block, run_payload_offset(block, run_idx)).read(node_idx);
  }

  /**
   * @param block Owning block.
   * @param run_idx Absolute run index.
   * @param node_idx Zero-based node index within the run.
   * @param out_birth_q8 Receives the node's absolute Q8 birth time.
   * @return Plot fields copied from the stored Plot or Scan node.
   */
  BranchPlotNode read_plot_node(const BranchBlockHeader &block, uint8_t run_idx,
                                uint8_t node_idx,
                                uint32_t &out_birth_q8) const {
    const auto &rh = checked_plot_run(block, run_idx, node_idx);
    const RunNodes nodes = run_nodes(block, run_payload_offset(block, run_idx));
    out_birth_q8 = run_start_q8(block, rh) +
                   hop_units_sum(nodes, node_idx + 1u) * rh.time_unit_q8();
    return nodes.read(node_idx);
  }

  /**
   * @param block Owning Scan block.
   * @param run_idx Absolute run index.
   * @param node_idx Zero-based node index within the run.
   * @return Copy of the stored Scan node.
   */
  BranchScanNode read_scan_node(const BranchBlockHeader &block, uint8_t run_idx,
                                uint8_t node_idx) const {
    HS_CHECK(block.is_scan(), "read_scan_node requires Scan block");
    const BranchRunHeader &rh = run_header(block, run_idx);
    HS_CHECK(node_idx < rh.node_count, "read_scan_node index out of range");
    const RunNodes nodes = run_nodes(block, run_payload_offset(block, run_idx));
    BranchScanNode sn{};
    std::memcpy(&sn, nodes.base + static_cast<size_t>(node_idx) * nodes.stride,
                sizeof(BranchScanNode));
    return sn;
  }

  /**
   * @brief Computes a run's lifetime in Q8 ticks.
   * @param block Owning block.
   * @param generation Generation index (0..15).
   * @return Lifetime in Q8 ticks, floored at 0.05 s.
   */
  HS_HOT_INLINE uint32_t run_life_q8(const BranchBlockHeader &block,
                                     uint8_t generation) const {
    const float life0_frames =
        static_cast<float>(block.life0_16) * (1.0f / 16.0f);
    const float life0_sec = life0_frames / fps_value;
    const float gen_life_sec =
        fmaxf(0.05f, life0_sec * powf(block.fork_ttl(),
                                      static_cast<float>(generation)));
    return static_cast<uint32_t>(
        std::max(1l, lroundf(gen_life_sec * fps_value *
                             static_cast<float>(BRANCH_TIME_SCALE))));
  }

  /**
   * @param block Owning block.
   * @param rh Run header.
   * @return Absolute run start time in Q8 ticks.
   */
  static uint32_t run_start_q8(const BranchBlockHeader &block,
                               const BranchRunHeader &rh) {
    return block.base_time + rh.start_offset;
  }

  /**
   * @brief Decodes absolute node birth times in Q8 ticks.
   * @param block Owning block.
   * @param run_idx Absolute run index.
   * @param out_births_q8 Destination with room for every stored node in the run.
   * @return Node view valid until the pool changes. Read only indices below the node count.
   */
  auto decode_run_births(const BranchBlockHeader &block, uint8_t run_idx,
                         uint32_t *out_births_q8) const {
    const BranchRunHeader &rh = run_header(block, run_idx);
    if (rh.node_count == 0u)
      return RunNodes{};
    const RunNodes nodes = run_nodes(block, run_payload_offset(block, run_idx));
    const uint32_t unit = rh.time_unit_q8();
    uint32_t cur = run_start_q8(block, rh);
    for (uint8_t i = 0; i < rh.node_count; ++i) {
      cur += static_cast<uint32_t>(nodes.hop(i)) * unit;
      out_births_q8[i] = cur;
    }
    return nodes;
  }

  /** @return Read-only tip arena, including inactive slots. */
  const ArenaVector<BranchTip> &tip_pool() const { return tips; }

  /** @brief Compacts the pool directly (exposed for testing compaction cost). */
  void compact_now() { compact_pool(); }

  /**
   * @brief Sets the Scan run and join reservation limits.
   * @param run_limit Maximum nodes per run, in [2, 64]. Values outside this range trap.
   * @param join_limit Maximum joined children per run. Values above 32 trap.
   * @param sideshoot_reserve Side-shoot join slots added to the apical reserve.
   */
  void set_scan_limits(
      uint8_t run_limit, uint8_t join_limit,
      uint8_t sideshoot_reserve = BRANCH_DEFAULT_SCAN_SIDESHOOT_RESERVE) {
    HS_CHECK(run_limit >= 2u && run_limit <= BRANCH_PLOT_RUN_NODES,
             "BranchGrowth::set_scan_limits run_limit out of [2, 64]");
    HS_CHECK(join_limit <= 32u,
             "BranchGrowth::set_scan_limits join_limit out of [0, 32]");
    scan_run_limit = run_limit;
    scan_join_limit = join_limit;
    scan_sideshoot_reserve = std::min(join_limit, sideshoot_reserve);
  }

private:
  bool pool_bound() const { return pool_buf != nullptr; }

  uint8_t run_node_cap() const {
    return params.stroke == BranchStroke::SCAN ? scan_run_limit
                                               : BRANCH_PLOT_RUN_NODES;
  }

  HS_SIZE_FLASH_MEMBER static BranchingParams clamp_params(BranchingParams p) {
    p.seeds = std::clamp<uint8_t>(p.seeds, 1u, 16u);
    p.max_depth = std::clamp<uint8_t>(p.max_depth, 1u, 9u);
    p.branches = std::clamp<uint8_t>(p.branches, 1u, 6u);
    p.subdivisions = std::clamp<uint8_t>(p.subdivisions, 0u, 8u);
    p.fork_depth = std::clamp<uint8_t>(p.fork_depth, 0u, 5u);
    p.max_active_tips = std::clamp<uint16_t>(p.max_active_tips, 1u,
                                             static_cast<uint16_t>(TIP_CAP));
    p.growth_speed = hs::clamp(p.growth_speed, 0.05f, 16.0f);
    p.fade_seconds = hs::clamp(p.fade_seconds, 0.05f, 250.0f);
    p.fork_ttl = hs::clamp(p.fork_ttl, 0.05f, 1.0f);
    p.octaves = std::clamp<uint8_t>(p.octaves, 1u, 5u);
    return p;
  }

  static size_t block_offset(const BranchHandle &handle) {
    return static_cast<size_t>(handle.offset_words) * 4u;
  }

  HS_HOT_INLINE const BranchBlockHeader *block_at(uint16_t slot) const {
    HS_AUDIT_CHECK(slot < static_cast<uint16_t>(BLOCK_CAP) &&
                   handles[slot].state != 0u);
    return reinterpret_cast<const BranchBlockHeader *>(
        pool_buf + block_offset(handles[slot]));
  }

  BranchBlockHeader *block_at(uint16_t slot) {
    return const_cast<BranchBlockHeader *>(std::as_const(*this).block_at(slot));
  }

  BranchRunHeader &mutable_run_header(BranchBlockHeader &block,
                                      uint8_t run) const {
    return const_cast<BranchRunHeader &>(run_header(block, run));
  }

  HS_SIZE_FLASH_MEMBER void clear_storage() {
    pool_used = 0;
    event_count = 0;
    now_q8 = 0;
    phase_base_q8 = 0u;
    phase_at_base = 0.0f;
    phase_per_q8 = 0.0f;
    frame_start_ticks = 0;
    frame_end_ticks = 0;
    next_serial = 1u;
    spawn_counter = 0u;
    growing_chain_count = 0u;
    active_tip_count = 0u;

    burst_pending = false;

    for (int i = 0; i < BLOCK_CAP; ++i) {
      handles[i].offset_words = static_cast<uint16_t>(i + 1);
      handles[i].generation = 0u;
      handles[i].state = 0u;
    }
    handles[BLOCK_CAP - 1].offset_words = 0xFFFFu;
    free_handle_head = 0u;

    for (int i = 0; i < TIP_CAP; ++i) {
      tips[i] = BranchTip{};
      tips[i].block_slot = static_cast<uint16_t>(i + 1);
    }
    tips[TIP_CAP - 1].block_slot = 0xFFFFu;
    free_tip_head = 0u;
  }

  HS_HOT_INLINE uint32_t seconds_to_q8(float sec) const {
    const double ticks =
        static_cast<double>(sec) * fps_value * BRANCH_TIME_SCALE;
    return static_cast<uint32_t>(std::max(1.0, std::round(ticks)));
  }

  HS_HOT_INLINE uint32_t hop_arc_to_q8(float arc, float speed_scale) const {
    const float spd = fmaxf(0.01f, params.growth_speed * speed_scale);
    const float sec = fminf(BRANCH_MAX_HOP_SECONDS, arc / spd);
    return seconds_to_q8(sec);
  }

  HS_HOT_INLINE math::Vector loop_offset_at(uint32_t time_q8) const {
    const float dt =
        static_cast<float>(static_cast<int32_t>(time_q8 - phase_base_q8));
    return math::noise_sphere_loop_offset(phase_at_base + dt * phase_per_q8);
  }

  HS_HOT_INLINE const BranchRunHeader &
  checked_plot_run(const BranchBlockHeader &block, uint8_t run_idx,
                   uint8_t node_idx) const {
    const auto &rh = run_header(block, run_idx);
    HS_CHECK(node_idx < rh.node_count, "read_plot_node index out of range");
    return rh;
  }

  struct RunNodes {
    const uint8_t *base;
    size_t stride;

    BranchPlotNode read(uint8_t idx) const {
      BranchPlotNode node{};
      std::memcpy(&node, base + static_cast<size_t>(idx) * stride,
                  sizeof(node));
      return node;
    }

    uint8_t hop(uint8_t idx) const {
      return base[static_cast<size_t>(idx) * stride +
                  offsetof(BranchPlotNode, hop_units)];
    }
  };

  HS_HOT_INLINE static RunNodes run_nodes(const BranchBlockHeader &block,
                                          size_t payload_off) {
    const auto *payload =
        reinterpret_cast<const uint8_t *>(&block) + payload_off;
    if (!block.is_scan())
      return {payload, sizeof(BranchPlotNode)};

    const auto *grp = reinterpret_cast<const BranchScanGroupRecord *>(payload);
    return {payload + detail::scan_group_bytes(grp->joined_cap),
            sizeof(BranchScanNode)};
  }

  HS_FLASH_MEMBER static uint32_t hop_units_sum(const RunNodes &nodes,
                                                uint8_t count) {
    uint32_t units = 0u;
    for (uint8_t i = 0; i < count; ++i)
      units += nodes.hop(i);
    return units;
  }

  HS_FLASH_MEMBER void truncate_planned_runs(size_t off,
                                             BranchBlockHeader &hdr) {
    const uint8_t base_drop = hdr.dropped_count;
    auto *runs = reinterpret_cast<BranchRunHeader *>(pool_buf + off +
                                                     sizeof(BranchBlockHeader));
    ScratchScope sc(scratch_arena_a);
    const uint8_t live_cnt = hdr.run_count - base_drop;
    bool any_truncated = false;
    auto *run_starts =
        scratch_arena_a.allocate_n<size_t>(live_cnt > 0u ? live_cnt : 1u);
    auto *run_bytes =
        scratch_arena_a.allocate_n<size_t>(live_cnt > 0u ? live_cnt : 1u);
    const size_t node_bytes =
        hdr.is_scan() ? sizeof(BranchScanNode) : sizeof(BranchPlotNode);
    size_t cur_pay = sizeof(BranchBlockHeader) +
                     static_cast<size_t>(live_cnt) * sizeof(BranchRunHeader);
    for (uint8_t r = base_drop; r < hdr.run_count; ++r) {
      BranchRunHeader &rh = runs[r - base_drop];
      run_starts[r - base_drop] = cur_pay;
      size_t r_sz = 0u;
      if (hdr.is_scan()) {
        const auto *grp = reinterpret_cast<const BranchScanGroupRecord *>(
            pool_buf + off + cur_pay);
        r_sz += detail::scan_group_bytes(grp->joined_cap);
      }
      r_sz += static_cast<size_t>(rh.node_count) * node_bytes;
      run_bytes[r - base_drop] = r_sz;
      cur_pay += r_sz;
    }

    auto *keep_counts =
        scratch_arena_a.allocate_n<uint8_t>(live_cnt > 0u ? live_cnt : 1u);
    for (uint8_t r = base_drop; r < hdr.run_count; ++r) {
      BranchRunHeader &rh = runs[r - base_drop];
      keep_counts[r - base_drop] = rh.node_count;
      rh.gen_and_flags =
          static_cast<uint8_t>(rh.gen_and_flags & ~BRANCH_RUN_COUNTED);
      if (r < hdr.retired_count || rh.is_dead())
        continue;
      const uint32_t r_start = hdr.base_time + rh.start_offset;
      if (r_start > frame_start_ticks) {
        rh.gen_and_flags |= BRANCH_RUN_DEAD;
        continue;
      }
      if (rh.node_count > 1u) {
        const uint32_t unit = rh.time_unit_q8();
        uint32_t cur_birth = r_start;
        const RunNodes nodes = run_nodes(hdr, run_starts[r - base_drop]);
        for (uint8_t k = 0u; k < rh.node_count; ++k) {
          cur_birth += static_cast<uint32_t>(nodes.hop(k)) * unit;
          if (cur_birth > frame_start_ticks) {
            // Keep in-progress hop k; cancel subsequent nodes.
            const uint8_t keep_n = static_cast<uint8_t>(k + 1u);
            if (keep_n < rh.node_count) {
              keep_counts[r - base_drop] = keep_n;
              any_truncated = true;
            }
            break;
          }
        }
      }
    }

    if (any_truncated) {
      size_t dst_pay = sizeof(BranchBlockHeader) +
                       static_cast<size_t>(live_cnt) * sizeof(BranchRunHeader);
      for (uint8_t r = base_drop; r < hdr.run_count; ++r) {
        const uint8_t lr = r - base_drop;
        BranchRunHeader &rh = runs[lr];
        const uint8_t old_count = rh.node_count;
        const size_t trimmed_nodes =
            static_cast<size_t>(old_count - keep_counts[lr]) * node_bytes;
        const size_t new_r_sz = run_bytes[lr] - trimmed_nodes;
        if (dst_pay != run_starts[lr]) {
          std::memmove(pool_buf + off + dst_pay,
                       pool_buf + off + run_starts[lr], new_r_sz);
        }
        rh.node_count = keep_counts[lr];
        if (hdr.is_scan() && rh.node_count > 0u &&
            keep_counts[lr] < old_count) {
          const auto *grp = reinterpret_cast<const BranchScanGroupRecord *>(
              pool_buf + off + dst_pay);
          const size_t n_base =
              dst_pay + detail::scan_group_bytes(grp->joined_cap);
          const uint8_t last_idx = static_cast<uint8_t>(rh.node_count - 1u);
          BranchScanNode last_sn{};
          std::memcpy(&last_sn,
                      pool_buf + off + n_base +
                          static_cast<size_t>(last_idx) *
                              sizeof(BranchScanNode),
                      sizeof(BranchScanNode));
          if (!last_sn.base.member_end()) {
            // Planned Scan runs start with a member end.
            BranchScanNode start_sn{};
            uint8_t start_idx = last_idx;
            do {
              --start_idx;
              std::memcpy(&start_sn,
                          pool_buf + off + n_base +
                              static_cast<size_t>(start_idx) *
                                  sizeof(BranchScanNode),
                          sizeof(BranchScanNode));
            } while (!start_sn.base.member_end());
            const math::Vector start_p = start_sn.base.pos();
            const math::Vector end_p = last_sn.base.pos();
            const float arc =
                acosf(hs::clamp(math::dot(start_p, end_p), -1.0f, 1.0f));
            const float arc_unit = detail::decode_arc_unit(grp->arc_unit_code);
            float dummy_lo = 1e9f, dummy_hi = -1e9f;
            detail::store_scan_member_fields(
                last_sn,
                detail::scan_member_fields(start_p, end_p, dummy_lo, dummy_hi),
                arc, arc_unit);
            last_sn.base.set_member_end(true);
            std::memcpy(pool_buf + off + n_base +
                            static_cast<size_t>(last_idx) *
                                sizeof(BranchScanNode),
                        &last_sn, sizeof(BranchScanNode));
          }
        }
        dst_pay += new_r_sz;
      }
    }
  }

  HS_FLASH_MEMBER uint32_t run_end_q8(const BranchBlockHeader &block,
                                      uint8_t run_idx,
                                      const BranchRunHeader &rh) const {
    const uint32_t start = run_start_q8(block, rh);
    if (rh.node_count == 0u)
      return start;
    const RunNodes nodes = run_nodes(block, run_payload_offset(block, run_idx));
    return start + hop_units_sum(nodes, rh.node_count) * rh.time_unit_q8();
  }

  HS_FLASH_MEMBER uint32_t compute_run_death(const BranchBlockHeader &block,
                                             uint8_t run_idx,
                                             const BranchRunHeader &rh) const {
    const uint32_t end = run_end_q8(block, run_idx, rh);
    return rh.node_count == 0u ? end
                               : end + run_life_q8(block, rh.generation());
  }

  uint16_t alloc_handle() {
    if (free_handle_head == 0xFFFFu)
      return 0xFFFFu;
    const uint16_t slot = free_handle_head;
    free_handle_head = handles[slot].offset_words;
    handles[slot].state = 1u;
    return slot;
  }

  void free_handle(uint16_t slot) {
    if (slot >= static_cast<uint16_t>(BLOCK_CAP) || handles[slot].state == 0u)
      return;
    handles[slot].state = 0u;
    handles[slot].generation =
        static_cast<uint8_t>(handles[slot].generation + 1u);
    handles[slot].offset_words = free_handle_head;
    free_handle_head = slot;
  }

  uint16_t alloc_tip() {
    if (free_tip_head == 0xFFFFu)
      return 0xFFFFu;
    const uint16_t idx = free_tip_head;
    free_tip_head = tips[idx].block_slot;
    tips[idx] = BranchTip{};
    tips[idx].flags = BranchTip::FLAG_ACTIVE;
    ++active_tip_count;
    return idx;
  }

  HS_FLASH_MEMBER void free_tip(uint16_t idx) {
    if (idx >= static_cast<uint16_t>(TIP_CAP) || !tips[idx].active())
      return;
    if (tips[idx].growing() && growing_chain_count > 0u)
      --growing_chain_count;
    tips[idx].flags = 0u;
    tips[idx].block_slot = free_tip_head;
    free_tip_head = idx;
    if (active_tip_count > 0u)
      --active_tip_count;
  }

  HS_FLASH_MEMBER bool push_event(const BranchEvent &ev) {
    if (event_count >= static_cast<uint32_t>(EVENT_CAP)) {
      ++stats_data.dropped_events;
      return false;
    }
    uint32_t i = event_count++;
    while (i > 0u) {
      const uint32_t p = (i - 1u) >> 1u;
      if (!ev.precedes(events[p]))
        break;
      events[i] = events[p];
      i = p;
    }
    events[i] = ev;
    return true;
  }

  HS_FLASH_MEMBER BranchEvent pop_event() {
    const BranchEvent top = events[0];
    events[0] = events[--event_count];
    uint32_t i = 0u;
    while (true) {
      const uint32_t l = 2u * i + 1u;
      const uint32_t r = l + 1u;
      uint32_t best = i;
      if (l < event_count && events[l].precedes(events[best]))
        best = l;
      if (r < event_count && events[r].precedes(events[best]))
        best = r;
      if (best == i)
        break;
      std::swap(events[i], events[best]);
      i = best;
    }
    return top;
  }

  HS_FLASH_MEMBER void spawn_wave_event(uint32_t time_q8, uint32_t serial) {
    if (params.growth_mode == BranchGrowthMode::CONTINUOUS) {
      push_event({time_q8, serial, 0xFFFFu,
                  static_cast<uint8_t>(BranchEventKind::SIM_SPAWN), 0u});
    } else {
      push_event({time_q8, serial, 0xFFFFu,
                  static_cast<uint8_t>(BranchEventKind::BURST_RESPAWN), 0u});
    }
  }

  HS_FLASH_MEMBER void ensure_lifecycle_event(uint32_t frame_start) {
    if (params.growth_mode == BranchGrowthMode::CONTINUOUS) {
      bool has_spawn = false;
      for (uint32_t i = 0; i < event_count; ++i) {
        if (events[i].kind ==
            static_cast<uint8_t>(BranchEventKind::SIM_SPAWN)) {
          has_spawn = true;
          break;
        }
      }
      if (!has_spawn) {
        const float rate = fmaxf(0.1f, params.spawn_rate);
        const uint32_t dt_q8 = seconds_to_q8(1.0f / rate);
        push_event({frame_start + dt_q8, next_serial++, 0xFFFFu,
                    static_cast<uint8_t>(BranchEventKind::SIM_SPAWN), 0u});
      }
      if (live_chain_count() == 0u) {
        push_event({frame_start, next_serial++, 0xFFFFu,
                    static_cast<uint8_t>(BranchEventKind::SIM_SPAWN), 1u});
      }
    } else if (live_chain_count() == 0u && !burst_pending) {
      bool has_respawn = false;
      for (uint32_t i = 0; i < event_count; ++i) {
        if (events[i].kind ==
            static_cast<uint8_t>(BranchEventKind::BURST_RESPAWN)) {
          has_respawn = true;
          break;
        }
      }
      if (!has_respawn) {
        if (params.growth_mode == BranchGrowthMode::RELAY) {
          push_event({frame_start, next_serial++, 0xFFFFu,
                      static_cast<uint8_t>(BranchEventKind::BURST_RESPAWN),
                      0u});
        } else {
          const uint32_t wait_q8 = seconds_to_q8(0.92f * params.fade_seconds);
          burst_pending = push_event(
              {frame_start + wait_q8, next_serial++, 0xFFFFu,
               static_cast<uint8_t>(BranchEventKind::BURST_RESPAWN), 0u});
        }
      }
    }
  }

  uint32_t live_chain_count() const {
    uint32_t count = active_tip_count;
    for (uint32_t i = 0; i < event_count; ++i) {
      const auto k = static_cast<BranchEventKind>(events[i].kind);
      if (k == BranchEventKind::FORK_START || k == BranchEventKind::FORK_END)
        ++count;
    }
    return count;
  }

  uint8_t root_count_for(uint8_t requested) const {
    if (params.root_layout == BranchRootLayout::CAGE)
      return 12u;
    if (params.root_layout == BranchRootLayout::LOOP)
      return requested < 3u ? 3u : requested;
    return requested < 1u ? 1u : requested;
  }

  HS_FLASH_MEMBER void retire_before(uint32_t cutoff_q8) {
    size_t off = 0;
    while (off < pool_used) {
      auto *hdr = reinterpret_cast<BranchBlockHeader *>(pool_buf + off);
      if (hdr->is_live()) {
        auto *runs = reinterpret_cast<BranchRunHeader *>(
            pool_buf + off + sizeof(BranchBlockHeader));
        while (hdr->retired_count < hdr->run_count) {
          const uint8_t run = hdr->retired_count;
          if (hdr->is_growing() &&
              (run + 1u == hdr->run_count ||
               runs[run + 1u - hdr->dropped_count].node_count == 0u))
            break;
          BranchRunHeader &rh = runs[run - hdr->dropped_count];
          if (!rh.is_dead() && compute_run_death(*hdr, run, rh) >= cutoff_q8)
            break;
          release_fork_count(rh);
          ++hdr->retired_count;
        }
        if (hdr->retired_count >= hdr->run_count) {
          free_handle(hdr->slot);
          hdr->slot = 0xFFFFu;
        }
      }
      off += hdr->byte_size();
    }
  }

  HS_FLASH_MEMBER void trim_trailing_empty_runs(BranchBlockHeader &block) {
    uint8_t keep_count = block.run_count;
    while (keep_count > block.retired_count) {
      const BranchRunHeader &tail = run_header(block, keep_count - 1u);
      if (!tail.is_dead() || tail.node_count != 0u)
        break;
      --keep_count;
    }
    if (keep_count == block.run_count)
      return;

    const size_t payload_start = run_payload_offset(block, block.dropped_count);
    const size_t payload_end = run_payload_offset(block, keep_count);
    const size_t shift = static_cast<size_t>(block.run_count - keep_count) *
                         sizeof(BranchRunHeader);
    auto *bytes = reinterpret_cast<uint8_t *>(&block);
    std::memmove(bytes + payload_start - shift, bytes + payload_start,
                 payload_end - payload_start);
    block.run_count = keep_count;
  }

  HS_FLASH_MEMBER void compact_pool() {
    ++stats_data.compactions;
    size_t read_off = 0;
    size_t write_off = 0;
    while (read_off < pool_used) {
      auto *src = reinterpret_cast<BranchBlockHeader *>(pool_buf + read_off);
      const size_t src_bytes = src->byte_size();
      if (!src->is_live()) {
        if (src->slot != 0xFFFFu)
          free_handle(src->slot);
        read_off += src_bytes;
        continue;
      }

      if (!src->is_growing()) {
        trim_trailing_empty_runs(*src);
        if (src->retired_count >= src->run_count) {
          free_handle(src->slot);
          src->slot = 0xFFFFu;
          read_off += src_bytes;
          continue;
        }
      }

      uint8_t drop = src->retired_count;
      if (drop > src->dropped_count && src->is_steered() && src->is_scan()) {
        // The first Scan member borrows its origin from the preceding run.
        const auto &rh = run_header(*src, drop);
        const auto nodes = run_nodes(*src, run_payload_offset(*src, drop));
        uint32_t end =
            run_start_q8(*src, rh) + run_life_q8(*src, rh.generation());
        --drop;
        for (uint8_t i = 0; i < rh.node_count; ++i) {
          const auto node = nodes.read(i);
          end += node.hop_units * rh.time_unit_q8();
          if (node.member_end()) {
            if (end < frame_start_ticks)
              ++drop;
            break;
          }
        }
      }
      const uint8_t newly_retired = drop - src->dropped_count;
      const size_t actual_end_off =
          src->is_growing() ? src_bytes
                            : run_payload_offset(*src, src->run_count);
      const size_t keep_payload_start = run_payload_offset(*src, drop);
      const size_t keep_payload_bytes = actual_end_off - keep_payload_start;
      const uint8_t new_live = src->run_count - drop;
      const size_t unaligned_new =
          sizeof(BranchBlockHeader) +
          static_cast<size_t>(new_live) * sizeof(BranchRunHeader) +
          keep_payload_bytes;
      const size_t new_bytes = (unaligned_new + 3u) & ~size_t(3u);

      if (newly_retired == 0u && new_bytes == src_bytes) {
        if (write_off != read_off)
          std::memmove(pool_buf + write_off, pool_buf + read_off, src_bytes);
        auto *dst = reinterpret_cast<BranchBlockHeader *>(pool_buf + write_off);
        handles[dst->slot].offset_words = static_cast<uint16_t>(write_off / 4u);
        write_off += src_bytes;
        read_off += src_bytes;
        continue;
      }

      // Slide live runs toward front of block, dropping the retired prefix and slack.
      BranchBlockHeader saved = *src;
      saved.dropped_count = drop;
      saved.size_words = static_cast<uint16_t>(new_bytes / 4u);

      uint8_t *dst_ptr = pool_buf + write_off;
      const uint8_t *src_ptr = pool_buf + read_off;
      std::memmove(dst_ptr + sizeof(BranchBlockHeader),
                   src_ptr + sizeof(BranchBlockHeader) +
                       static_cast<size_t>(newly_retired) *
                           sizeof(BranchRunHeader),
                   static_cast<size_t>(new_live) * sizeof(BranchRunHeader));
      std::memmove(dst_ptr + sizeof(BranchBlockHeader) +
                       static_cast<size_t>(new_live) * sizeof(BranchRunHeader),
                   src_ptr + keep_payload_start, keep_payload_bytes);
      std::memcpy(dst_ptr, &saved, sizeof(BranchBlockHeader));
      handles[saved.slot].offset_words = static_cast<uint16_t>(write_off / 4u);
      write_off += new_bytes;
      read_off += src_bytes;
    }
    pool_used = write_off;
  }

  bool ensure_pool_room(size_t needed_bytes) {
    if (pool_used + needed_bytes <= static_cast<size_t>(POOL_BYTES))
      return true;
    compact_pool();
    return pool_used + needed_bytes <= static_cast<size_t>(POOL_BYTES);
  }

  HS_FLASH_MEMBER void rebase_clocks() {
    auto sub = [](uint32_t &t) HS_HOT_INLINE {
      t = t >= BRANCH_REBASE_STEP ? t - BRANCH_REBASE_STEP : 0u;
    };
    sub(now_q8);
    sub(frame_start_ticks);
    sub(frame_end_ticks);
    sub(phase_base_q8);

    for (int i = 0; i < TIP_CAP; ++i) {
      if (tips[i].active())
        sub(tips[i].path_time_q8);
    }
    for (uint32_t i = 0; i < event_count; ++i)
      sub(events[i].time_q8);
    size_t off = 0;
    while (off < pool_used) {
      auto *hdr = reinterpret_cast<BranchBlockHeader *>(pool_buf + off);
      sub(hdr->base_time);
      sub(hdr->end_time);
      off += hdr->byte_size();
    }
  }

  void create_root_geometry(uint8_t index, uint8_t total, uint32_t node_seed,
                            math::Vector &out_p, math::Vector &out_h,
                            math::Vector &out_fixed_end,
                            bool &out_has_fixed) const {
    static constexpr std::array<std::array<math::Vector, 2>, 12> OCT_EDGES = {{
        {math::Vector(0, 1, 0), math::Vector(1, 0, 0)},
        {math::Vector(0, 1, 0), math::Vector(0, 0, 1)},
        {math::Vector(0, 1, 0), math::Vector(-1, 0, 0)},
        {math::Vector(0, 1, 0), math::Vector(0, 0, -1)},
        {math::Vector(0, -1, 0), math::Vector(1, 0, 0)},
        {math::Vector(0, -1, 0), math::Vector(0, 0, 1)},
        {math::Vector(0, -1, 0), math::Vector(-1, 0, 0)},
        {math::Vector(0, -1, 0), math::Vector(0, 0, -1)},
        {math::Vector(1, 0, 0), math::Vector(0, 0, 1)},
        {math::Vector(0, 0, 1), math::Vector(-1, 0, 0)},
        {math::Vector(-1, 0, 0), math::Vector(0, 0, -1)},
        {math::Vector(0, 0, -1), math::Vector(1, 0, 0)},
    }};
    const float u0 = branch_seeded_unit(node_seed, 1u);
    const float u1 = branch_seeded_unit(node_seed, 2u);
    const float u2 = branch_seeded_unit(node_seed, 3u);
    out_has_fixed = false;

    if (params.root_layout == BranchRootLayout::LOOP) {
      const uint8_t n = total < 3u ? 3u : total;
      const uint8_t i0 = index % n;
      const uint8_t i1 = static_cast<uint8_t>((i0 + 1u) % n);
      const float lat = params.tropism * 0.55f;
      const float cl = cosf(lat);
      const float sl = sinf(lat);
      const float a0 =
          (static_cast<float>(i0) / static_cast<float>(n)) * math::TWO_PI_F;
      const float a1 =
          (static_cast<float>(i1) / static_cast<float>(n)) * math::TWO_PI_F;
      out_p = math::Vector(cl * cosf(a0), sl, cl * sinf(a0));
      out_fixed_end = math::Vector(cl * cosf(a1), sl, cl * sinf(a1));
      out_h = detail::sphere_tangent_toward(out_p, out_fixed_end);
      out_has_fixed = true;
      return;
    }
    if (params.root_layout == BranchRootLayout::CAGE) {
      const auto &edge = OCT_EDGES[index % 12u];
      out_p = edge[0];
      out_fixed_end = edge[1];
      out_h = detail::sphere_tangent_toward(out_p, out_fixed_end);
      out_has_fixed = true;
      return;
    }

    const float tot = static_cast<float>(total > 0u ? total : 1u);
    switch (params.root_layout) {
    case BranchRootLayout::SINGLE: {
      out_p = math::Vector(0.0f, 1.0f, 0.0f);
      const float az = (static_cast<float>(index) / tot) * math::TWO_PI_F +
                       (u0 - 0.5f) * params.angle_jitter * 0.35f;
      out_h = math::Vector(cosf(az), 0.0f, sinf(az));
      break;
    }
    case BranchRootLayout::BIPOLAR: {
      const bool north = (index % 2u) == 0u;
      out_p = math::Vector(0.0f, north ? 1.0f : -1.0f, 0.0f);
      const uint8_t half = static_cast<uint8_t>((total + 1u) / 2u);
      const float hf = static_cast<float>(half > 0u ? half : 1u);
      const float slot = static_cast<float>(index / 2u);
      const float az = (slot / hf) * math::TWO_PI_F +
                       (north ? 0.0f : math::PI_F / hf) + (u0 - 0.5f) * 0.25f;
      out_h = math::Vector(cosf(az), 0.0f, sinf(az));
      break;
    }
    case BranchRootLayout::EQUATOR: {
      const float az = (static_cast<float>(index) / tot) * math::TWO_PI_F;
      out_p = math::Vector(cosf(az), 0.0f, sinf(az));
      const float tilt =
          ((index % 2u) == 0u ? 1.0f : -1.0f) * (0.95f + (u0 - 0.5f) * 0.35f);
      const float tx = -sinf(az);
      const float tz = cosf(az);
      out_h = math::Vector(cosf(tilt) * tx, sinf(tilt), cosf(tilt) * tz);
      break;
    }
    case BranchRootLayout::SYMMETRIC: {
      const uint8_t hubs = std::clamp<uint8_t>(total, 2u, 16u);
      const uint8_t hi = index % hubs;
      const float y = 1.0f - 2.0f * ((static_cast<float>(hi) + 0.5f) /
                                     static_cast<float>(hubs));
      const float r = sqrtf(fmaxf(0.0f, 1.0f - y * y));
      constexpr float GOLDEN = math::PI_F * (3.0f - 2.2360679775f);
      const float theta = static_cast<float>(hi) * GOLDEN;
      out_p = math::Vector(r * cosf(theta), y, r * sinf(theta));
      const math::Vector e1 = math::perpendicular_axis(out_p);
      const math::Vector e2 = math::cross(out_p, e1);
      const float az = u0 * math::TWO_PI_F;
      out_h = (e1 * cosf(az) + e2 * sinf(az)).normalized();
      break;
    }
    case BranchRootLayout::SCATTER:
    default: {
      const float z = 1.0f - 2.0f * u0;
      const float r = sqrtf(fmaxf(0.0f, 1.0f - z * z));
      const float phi = u1 * math::TWO_PI_F;
      out_p = math::Vector(r * cosf(phi), z, r * sinf(phi));
      const math::Vector e1 = math::perpendicular_axis(out_p);
      const math::Vector e2 = math::cross(out_p, e1);
      const float az = u2 * math::TWO_PI_F;
      out_h = (e1 * cosf(az) + e2 * sinf(az)).normalized();
      break;
    }
    }
  }

  HS_FLASH_MEMBER math::Vector
  project_span_endpoint(const math::Vector &p, const math::Vector &h, float arc,
                        const math::Vector &loop_off) {
    const float macro_n = noise.sample_scalar(p, params.noise_scale, loop_off,
                                              &stats_data.noise_evals);
    const float clamped_arc = hs::clamp(arc, 0.02f, 2.75f);
    const float by = p.z * h.x - p.x * h.z;
    const float bend =
        (params.spiral * 0.55f + macro_n * params.noise_strength * 0.22f +
         by * params.tropism * 0.65f) *
        clamped_arc;
    const math::Vector sh =
        std::fabs(bend) > 1e-6f ? detail::rotate_around_axis(h, p, bend) : h;
    math::Vector w = math::cross(p, sh);
    const float w2 = math::dot(w, w);
    w = w2 > 1e-14f ? w * (1.0f / sqrtf(w2)) : math::perpendicular_axis(p);
    return detail::rotate_around_axis(p, w, clamped_arc).normalized();
  }

  struct PlanBuildContext {
    detail::PlanBuildScratch *scratch = nullptr;
    math::Vector loop_off{};
    uint16_t node_count = 0u;
    uint16_t run_count = 0u;
    uint16_t fork_head = 0u;
    uint16_t fork_tail = 0u;
    int32_t fork_remaining = 0;
    uint32_t cur_birth_q8 = 0u;
    math::Vector cur_pos{};
    uint16_t cur_run_idx = 0u;
    uint8_t cur_run_nodes = 0u;
    uint8_t max_run_nodes = 64u;
    uint8_t effective_max = 0u;

    uint32_t dropped_forks = 0u;
    bool aborted = false;
  };

  HS_FLASH_MEMBER void build_emit_leaf(PlanBuildContext &ctx,
                                       const math::Vector &q, float speed_scale,
                                       uint8_t generation, uint8_t fork_order,
                                       float energy) {
    if (ctx.aborted)
      return;
    const float d = hs::clamp(math::dot(ctx.cur_pos, q), -1.0f, 1.0f);
    const float arc = acosf(d);
    const uint32_t pieces =
        arc > BRANCH_MAX_PLAN_ARC
            ? static_cast<uint32_t>(ceilf(arc / BRANCH_MAX_PLAN_ARC))
            : 1u;
    const float n_scalar = noise.sample_scalar(
        q, params.noise_scale, ctx.loop_off, &stats_data.noise_evals);
    const uint8_t n_u7 = quantize_noise_u7(n_scalar);
    const math::Vector start_p = ctx.cur_pos;

    for (uint32_t i = 1u; i <= pieces; ++i) {
      if (ctx.node_count >= detail::PlanBuildScratch::MAX_NODES) {
        ctx.aborted = true;
        return;
      }
      const math::Vector wp =
          (i == pieces) ? q
                        : detail::slerp_unit(start_p, q,
                                             static_cast<float>(i) /
                                                 static_cast<float>(pieces));
      const float step_arc =
          acosf(hs::clamp(math::dot(ctx.cur_pos, wp), -1.0f, 1.0f));
      const uint32_t hop_q8 =
          step_arc > 1e-6f ? hop_arc_to_q8(step_arc, speed_scale) : 1u;
      ctx.cur_birth_q8 += hop_q8;

      const uint16_t ni = ctx.node_count++;
      int16_t ox = 0, oy = 0;
      branch_encode_octahedral(wp, ox, oy);
      ctx.scratch->node_birth_q8[ni] = ctx.cur_birth_q8;
      ctx.scratch->node_oct[ni * 2u] = ox;
      ctx.scratch->node_oct[ni * 2u + 1u] = oy;
      ctx.scratch->node_noise_and_end[ni] = static_cast<uint8_t>(n_u7 | 0x80u);
      ctx.cur_pos = wp;

      auto &run = ctx.scratch->runs[ctx.cur_run_idx];
      ++run.node_count;
      if (run.node_count >= ctx.max_run_nodes) {
        // Seal current run and open a continuation run owning a copy of this node.
        const uint32_t life_q8 = compute_gen_life_q8(generation);
        run.death_q8 = ctx.cur_birth_q8 + life_q8;
        if ((fork_order == 0u &&
             ctx.cur_birth_q8 - ctx.scratch->runs[0].start_q8 > UINT16_MAX) ||
            ctx.run_count >= detail::PlanBuildScratch::MAX_RUNS ||
            ctx.node_count >= detail::PlanBuildScratch::MAX_NODES) {
          ctx.aborted = true;
          return;
        }
        const uint16_t prev_run = ctx.cur_run_idx;
        const uint8_t prev_last = static_cast<uint8_t>(run.node_count - 1u);
        const uint16_t dup_ni = ctx.node_count++;
        ctx.scratch->node_birth_q8[dup_ni] = ctx.cur_birth_q8;
        ctx.scratch->node_oct[dup_ni * 2u] = ox;
        ctx.scratch->node_oct[dup_ni * 2u + 1u] = oy;
        ctx.scratch->node_noise_and_end[dup_ni] =
            static_cast<uint8_t>(n_u7 | 0x80u);

        const uint16_t next_r = ctx.run_count++;
        auto &nr = ctx.scratch->runs[next_r];
        nr.start_q8 = ctx.cur_birth_q8;
        nr.death_q8 = ctx.cur_birth_q8 + life_q8;
        nr.first_node = dup_ni;
        nr.node_count = 1u;
        nr.parent_run = static_cast<uint8_t>(prev_run);
        nr.parent_node = prev_last;
        nr.energy_u8 = quantize_unit_u8(energy);
        nr.gen_flags = static_cast<uint8_t>(
            (generation & (BRANCH_GENERATION_COUNT - 1)) |
            BRANCH_RUN_OWNS_FIRST | BRANCH_RUN_CONTINUATION);
        ctx.scratch->chain_fork_order[next_r] = fork_order;
        ctx.cur_run_idx = next_r;
      }
    }
  }

  HS_FLASH_MEMBER uint32_t compute_gen_life_q8(uint8_t generation) const {
    const float sec =
        fmaxf(0.05f, params.fade_seconds *
                         powf(params.fork_ttl, static_cast<float>(generation)));
    return seconds_to_q8(sec);
  }

  HS_FLASH_MEMBER void
  build_midpoint_span(PlanBuildContext &ctx, const math::Vector &start_p,
                      const math::Vector &end_p, uint8_t init_level,
                      uint8_t max_levels, uint8_t fork_order,
                      uint8_t tree_depth, float energy, float speed_scale,
                      int8_t init_chi, uint32_t init_seed,
                      detail::MidpointTask *task_stack, size_t task_cap) {
    if (ctx.aborted)
      return;
    const float total_arc =
        acosf(hs::clamp(math::dot(start_p, end_p), -1.0f, 1.0f));
    uint8_t eff_max = 0u;
    uint32_t m_base = 2u;
    detail::adaptive_subdivision_info(params.midpoint_mode, max_levels,
                                      total_arc, eff_max, m_base);

    auto queue_forks_at = [&](const math::Vector &pivot, const math::Vector &q,
                              uint8_t level, uint32_t span_seed, float delta,
                              float local_mag) HS_FLASH_MEMBER {
      if (params.fork_depth == 0u || !(params.midpoint_fork > 0.0f) ||
          fork_order >= params.fork_depth)
        return;
      const uint8_t rem_levels = static_cast<uint8_t>(eff_max - level);
      if (eff_max >= 2u && rem_levels < 2u)
        return;

      const float emphasis =
          fmaxf(0.0f, (static_cast<float>(params.fork_depth) - 2.0f) / 3.0f);
      const bool central_split = (level == 0u);
      const uint8_t min_fork_subs =
          (emphasis > 0.0f && (central_split || rem_levels >= 3u))
              ? (eff_max < 3u ? eff_max : 3u)
              : 1u;
      const uint8_t fork_subs =
          eff_max == 1u ? 0u
                        : static_cast<uint8_t>((rem_levels - 1u) > min_fork_subs
                                                   ? (rem_levels - 1u)
                                                   : min_fork_subs);
      int32_t fork_edges = 1;
      for (uint8_t k = 0; k < fork_subs; ++k)
        fork_edges *= static_cast<int32_t>(m_base);
      if (fork_edges > ctx.fork_remaining)
        return;

      const bool prominent =
          emphasis > 0.0f && fork_order > 0u && central_split;
      const float tier_mult =
          fork_order == 0u ? 1.0f
                           : (prominent ? 1.75f : 0.45f + 0.35f * emphasis);
      const float mod_factor =
          params.steering_mode == BranchSteeringMode::MODULATED
              ? (0.35f + 1.15f * local_mag)
              : 1.0f;
      const float eff_prob =
          fminf(1.0f, params.midpoint_fork * tier_mult * mod_factor);
      if (branch_seeded_unit(span_seed, 7u) >= eff_prob)
        return;

      const float rem_extent =
          acosf(hs::clamp(math::dot(pivot, q), -1.0f, 1.0f));
      if (rem_extent < 0.012f)
        return;

      const int fork_slots = params.branches > 1u ? (params.branches - 1) : 1;
      const float outward = delta >= 0.0f ? 1.0f : -1.0f;
      const float base_angle =
          params.branch_angle_rad *
          (params.steering_mode == BranchSteeringMode::MODULATED
               ? (0.65f + 0.7f * local_mag)
               : 1.0f);
      const float energy_falloff = 0.58f + 0.2f * emphasis;
      const float prominent_reach =
          prominent ? (1.14f + 0.22f * emphasis) : 1.0f;
      const math::Vector fwd = detail::sphere_tangent_toward(pivot, q);

      const uint16_t parent_run = ctx.cur_run_idx;
      const uint8_t parent_node =
          static_cast<uint8_t>(ctx.scratch->runs[parent_run].node_count - 1u);

      for (int f = 0; f < fork_slots && fork_edges <= ctx.fork_remaining; ++f) {
        const uint32_t f_seed =
            branch_mix_seed(span_seed, 301u + static_cast<uint32_t>(f) * 43u);
        if (fork_order >= 1u && params.termination_chance > 0.0f &&
            branch_seeded_unit(f_seed, 1u) < params.termination_chance) {
          continue;
        }
        ctx.fork_remaining -= fork_edges;
        if (ctx.fork_tail >= detail::PlanBuildScratch::MAX_FORKS) {
          ++ctx.dropped_forks;
          continue;
        }
        const float side = ((f % 2 == 0) ? outward : -outward) *
                           (1.0f + static_cast<float>(f / 2) * 0.35f);
        const float angle =
            side * base_angle * (1.1f - params.leader_bias * 0.25f) +
            params.asymmetry * base_angle * 0.4f +
            (branch_seeded_unit(f_seed, 2u) * 2.0f - 1.0f) * base_angle *
                params.angle_jitter * 0.5f;
        const math::Vector fh =
            detail::rotate_around_axis(fwd, pivot, angle).normalized();
        const float fork_len = fmaxf(
            0.02f, rem_extent * params.fork_scale * prominent_reach *
                       (1.0f + (branch_seeded_unit(f_seed, 3u) * 2.0f - 1.0f) *
                                   params.interval_jitter * 0.4f));
        const math::Vector fork_end =
            project_span_endpoint(pivot, fh, fork_len, ctx.loop_off);

        auto &qf = ctx.scratch->forks[ctx.fork_tail++];
        qf.birth_q8 = ctx.cur_birth_q8;
        qf.fork_seed = f_seed;
        qf.energy = energy * energy_falloff;
        qf.speed_scale = speed_scale * params.speed_scale;
        branch_encode_octahedral(fork_end, qf.oct_qx, qf.oct_qy);
        qf.parent_run = parent_run;
        qf.parent_node = parent_node;
        qf.fork_subs = fork_subs;
        qf.fork_order = static_cast<uint8_t>(fork_order + 1u);
        qf.tree_depth = static_cast<uint8_t>(tree_depth + 1u);
        qf.chirality_pos = side >= 0.0f ? 1u : 0u;
      }
    };

    size_t sp = 0u;
    task_stack[sp++] = {start_p,    end_p,
                        init_seed,  0.0f,
                        0.0f,       detail::MidpointTask::KIND_SUBDIVIDE,
                        init_level, init_chi};

    while (sp > 0u && !ctx.aborted) {
      const detail::MidpointTask t = task_stack[--sp];
      if (t.kind == detail::MidpointTask::KIND_QUEUE_FORK) {
        queue_forks_at(t.a, t.b, t.level, t.seed, t.delta, t.local_mag);
        continue;
      }

      const math::Vector p = t.a;
      const math::Vector q = t.b;
      const uint8_t level = t.level;
      const int8_t chirality = t.chirality;
      const uint32_t span_seed = t.seed;

      if (level >= eff_max) {
        build_emit_leaf(ctx, q, speed_scale, tree_depth, fork_order, energy);
        continue;
      }

      const float span_extent = acosf(hs::clamp(math::dot(p, q), -1.0f, 1.0f));
      if (span_extent < 0.0035f) {
        build_emit_leaf(ctx, q, speed_scale, tree_depth, fork_order, energy);
        continue;
      }

      const float level_scale =
          params.noise_scale *
          powf(params.lacunarity, static_cast<float>(level) * 0.32f);
      const float jit = (branch_seeded_unit(span_seed, 1u) * 2.0f - 1.0f) *
                        params.interval_jitter * 0.22f;
      const float u_mid =
          hs::clamp(0.5f +
                        (params.midpoint_mode == BranchMidpointMode::KOCH
                             ? 0.0f
                             : params.midpoint_bias) +
                        jit,
                    0.2f, 0.8f);

      auto displaced_point_at = [&](float frac, int8_t sign_rule, uint32_t salt,
                                    float &out_delta,
                                    float &out_local_mag) HS_FLASH_MEMBER {
        const math::Vector m0 = detail::slerp_unit(p, q, frac);
        const math::Vector tan_v = detail::sphere_tangent_toward(m0, q);
        const math::Vector binorm = math::cross(m0, tan_v);
        const bool need_grad =
            params.steering_mode == BranchSteeringMode::ALIGN ||
            params.noise_type == BranchNoiseType::CURL;
        float scalar = 0.0f, fh = 0.0f, fb = 0.0f;
        noise.sample_tangent_field(m0, tan_v, level_scale, ctx.loop_off,
                                   need_grad, scalar, fh, fb,
                                   &stats_data.noise_evals);
        out_local_mag = fminf(1.0f, std::fabs(scalar));
        const float driver = params.steering_mode == BranchSteeringMode::ALIGN
                                 ? hs::clamp(fb * 0.6f, -1.4f, 1.4f)
                                 : (params.noise_type == BranchNoiseType::CURL
                                        ? hs::clamp(fb * 0.5f, -1.4f, 1.4f)
                                        : scalar);
        const float mod_amp =
            params.steering_mode == BranchSteeringMode::MODULATED
                ? (0.55f + 0.9f * out_local_mag)
                : 1.0f;
        const float amp = params.jaggedness * span_extent *
                          powf(params.roughness, static_cast<float>(level)) *
                          mod_amp;

        float delta = 0.0f;
        if (params.midpoint_mode == BranchMidpointMode::LIGHTNING) {
          const float crackle =
              (branch_seeded_unit(span_seed, salt) * 2.0f - 1.0f) *
              (1.0f - params.smoothing * 0.85f);
          delta = amp * (crackle + driver * params.noise_strength * 0.55f);
        } else {
          const float micro =
              (branch_seeded_unit(span_seed, salt) * 2.0f - 1.0f) *
              (1.0f - params.smoothing) * 0.25f;
          delta = amp * (static_cast<float>(sign_rule) *
                             (1.0f + driver * params.noise_strength * 0.45f) +
                         micro);
        }
        delta = hs::clamp(delta, -0.85f * span_extent, 0.85f * span_extent);
        out_delta = delta;
        return (m0 * cosf(delta) + binorm * sinf(delta)).normalized();
      };

      // no death case: clamp_params and motif_subdivision_info bound task depth
      HS_CHECK(sp + 5u <= task_cap, "midpoint task stack overflow");

      if (params.midpoint_mode == BranchMidpointMode::KOCH) {
        const float half_gap =
            hs::clamp(1.0f / 6.0f + params.midpoint_bias * 0.36f, 0.03f, 0.38f);
        const float u_a = fmaxf(0.08f, 0.5f - half_gap);
        const float u_b = fminf(0.92f, 0.5f + half_gap);
        const math::Vector a = detail::slerp_unit(p, q, u_a);
        const math::Vector b = detail::slerp_unit(p, q, u_b);
        float delta = 0.0f, mag = 0.0f;
        const math::Vector peak =
            displaced_point_at(0.5f, chirality, 2u, delta, mag);

        const uint8_t nl = static_cast<uint8_t>(level + 1u);
        task_stack[sp++] = {
            b,    q,        branch_mix_seed(span_seed, 53u),
            0.0f, 0.0f,     detail::MidpointTask::KIND_SUBDIVIDE,
            nl,   chirality};
        task_stack[sp++] = {
            peak, b,        branch_mix_seed(span_seed, 37u),
            0.0f, 0.0f,     detail::MidpointTask::KIND_SUBDIVIDE,
            nl,   chirality};
        task_stack[sp++] = {peak,      q,
                            span_seed, delta,
                            mag,       detail::MidpointTask::KIND_QUEUE_FORK,
                            level,     chirality};
        task_stack[sp++] = {
            a,    peak,     branch_mix_seed(span_seed, 23u),
            0.0f, 0.0f,     detail::MidpointTask::KIND_SUBDIVIDE,
            nl,   chirality};
        task_stack[sp++] = {
            p,    a,        branch_mix_seed(span_seed, 11u),
            0.0f, 0.0f,     detail::MidpointTask::KIND_SUBDIVIDE,
            nl,   chirality};
        continue;
      }

      if (params.midpoint_mode == BranchMidpointMode::FLOWSNAKE) {
        float d1 = 0.0f, m1_mag = 0.0f, d2 = 0.0f, m2_mag = 0.0f;
        const math::Vector m1 =
            displaced_point_at(0.35f, chirality, 2u, d1, m1_mag);
        const math::Vector m2 = displaced_point_at(
            0.65f, static_cast<int8_t>(-chirality), 4u, d2, m2_mag);
        const uint8_t nl = static_cast<uint8_t>(level + 1u);
        const int8_t neg_chi = static_cast<int8_t>(-chirality);
        task_stack[sp++] = {
            m2,   q,        branch_mix_seed(span_seed, 47u),
            0.0f, 0.0f,     detail::MidpointTask::KIND_SUBDIVIDE,
            nl,   chirality};
        task_stack[sp++] = {m1,   m2,     branch_mix_seed(span_seed, 31u),
                            0.0f, 0.0f,   detail::MidpointTask::KIND_SUBDIVIDE,
                            nl,   neg_chi};
        task_stack[sp++] = {m1,        q,
                            span_seed, d1,
                            m1_mag,    detail::MidpointTask::KIND_QUEUE_FORK,
                            level,     chirality};
        task_stack[sp++] = {
            p,    m1,       branch_mix_seed(span_seed, 17u),
            0.0f, 0.0f,     detail::MidpointTask::KIND_SUBDIVIDE,
            nl,   chirality};
        continue;
      }

      float delta = 0.0f, mag = 0.0f;
      const math::Vector mid =
          displaced_point_at(u_mid, chirality, 2u, delta, mag);
      const int8_t left_chi =
          params.midpoint_mode == BranchMidpointMode::DRAGON ? 1 : chirality;
      const int8_t right_chi =
          params.midpoint_mode == BranchMidpointMode::DRAGON ? -1 : chirality;
      const uint8_t nl = static_cast<uint8_t>(level + 1u);
      task_stack[sp++] = {mid,  q,        branch_mix_seed(span_seed, 41u),
                          0.0f, 0.0f,     detail::MidpointTask::KIND_SUBDIVIDE,
                          nl,   right_chi};
      task_stack[sp++] = {mid,       q,
                          span_seed, delta,
                          mag,       detail::MidpointTask::KIND_QUEUE_FORK,
                          level,     chirality};
      task_stack[sp++] = {p,    mid,     branch_mix_seed(span_seed, 19u),
                          0.0f, 0.0f,    detail::MidpointTask::KIND_SUBDIVIDE,
                          nl,   left_chi};
    }
  }

  // Computes encoded hop units and run time_unit_code for one run, returning
  // its exact decoded death time.
  static uint32_t encode_run_hops(const uint32_t *births_q8,
                                  uint16_t first_node, uint8_t node_count,
                                  uint32_t start_q8, bool owns_first,
                                  uint32_t life_q8, uint8_t *out_hops,
                                  uint8_t &out_time_code) {
    uint32_t max_hop = 0u;
    uint32_t prev = start_q8;
    for (uint8_t i = 0; i < node_count; ++i) {
      const uint32_t b = births_q8[first_node + i];
      const uint32_t dt = b > prev ? (b - prev) : 0u;
      if (dt > max_hop)
        max_hop = dt;
      prev = b;
    }
    out_time_code = detail::choose_time_unit_code(max_hop);
    const uint32_t unit = 1u << out_time_code;
    uint32_t stored_units = 0u;
    for (uint8_t i = 0; i < node_count; ++i) {
      if (owns_first && i == 0u) {
        out_hops[0] = 0u;
        continue;
      }
      const uint32_t cum = births_q8[first_node + i] - start_q8;
      uint32_t total_units = (cum + (unit >> 1u)) / unit;
      if (total_units < stored_units)
        total_units = stored_units;
      uint32_t delta = total_units - stored_units;
      if (delta > 255u) {
        delta = 255u;
        total_units = stored_units + 255u;
      }
      out_hops[i] = static_cast<uint8_t>(delta);
      stored_units = total_units;
    }
    return start_q8 + stored_units * unit + life_q8;
  }

  struct ParentLink {
    uint16_t slot = 0xFFFFu;
    uint8_t generation = 0u;
    uint8_t run = 0u;
    uint8_t node = 0u;
  };

  HS_HOT_INLINE static uint8_t quantize_noise_u7(float noise_sample) {
    return static_cast<uint8_t>(
        lroundf(hs::clamp(0.5f + 0.5f * noise_sample, 0.0f, 1.0f) * 127.0f));
  }

  HS_HOT_INLINE static uint8_t quantize_unit_u8(float value) {
    return static_cast<uint8_t>(lroundf(hs::clamp(value, 0.0f, 1.0f) * 255.0f));
  }

  HS_FLASH_MEMBER void init_block_header(BranchBlockHeader &block,
                                         uint16_t slot, size_t aligned_bytes,
                                         uint8_t run_count, uint32_t base_q8,
                                         uint32_t serial, float root_hue,
                                         uint8_t flags,
                                         ParentLink parent) const {
    block.slot = slot;
    block.size_words = static_cast<uint16_t>(aligned_bytes / 4u);
    block.run_count = run_count;
    const uint8_t scan_flag = params.stroke == BranchStroke::SCAN
                                  ? static_cast<uint8_t>(BRANCH_BLOCK_SCAN)
                                  : uint8_t{0u};
    block.flags = static_cast<uint8_t>(
        flags | scan_flag |
        (static_cast<uint8_t>(params.fade_curve) & BRANCH_BLOCK_CURVE_MASK));
    block.serial = serial;
    block.base_time = base_q8;
    block.end_time = base_q8;
    const float life0_frames =
        hs::clamp(params.fade_seconds * fps_value, 0.05f, 4095.9f);
    block.life0_16 = static_cast<uint16_t>(lroundf(life0_frames * 16.0f));
    block.fork_ttl_u8 = quantize_unit_u8(params.fork_ttl);
    block.root_hue_u8 = quantize_unit_u8(root_hue);
    block.depth_norm_scale_u8 = static_cast<uint8_t>(std::max<int>(
        1, static_cast<int>(params.max_depth) - 1 +
               (params.midpoint_fork > 0.0f ? params.fork_depth : 0)));
    block.parent_slot = parent.slot;
    block.parent_gen = parent.generation;
    block.parent_run = parent.run;
    block.parent_node = parent.node;
  }

  struct ChainLaunch {
    const math::Vector *fixed_end = nullptr;
    float target_arc;
    float base_arc;
    uint8_t generation = 0u;
    uint8_t fork_order = 0u;
    float energy = 1.0f;
    float speed_scale = 1.0f;
    float root_hue;
    int8_t chirality = 1;
    uint32_t node_seed;
    uint32_t start_q8;
    uint32_t budget_edges = 0u;
    bool can_apical_split = false;
    bool is_relay_leader = false;
    uint16_t relay_gen = 0u;
    ParentLink parent{};
    uint8_t parent_join_keep = 0u; ///< Parent-run join slots left free.
    float initial_ang_vel = 0.0f;
  };

  // Writes a planned build (main run + BFS forks) in one call using scratch_arena_a.
  HS_FLASH_MEMBER uint16_t write_planned_block(
      const math::Vector &start_p, const math::Vector &end_p, uint32_t base_q8,
      uint32_t serial, uint8_t generation, float energy, float speed_scale,
      float root_hue, int8_t chirality, uint32_t node_seed,
      uint32_t max_total_edges, uint8_t main_end_extra_joins, ParentLink parent,
      math::Vector &out_end_pos, math::Vector &out_end_heading,
      uint32_t &out_main_end_q8, uint8_t &out_main_last_run) {
    ScratchScope guard(scratch_arena_a);
    auto *scratch = scratch_arena_a.allocate_n<detail::PlanBuildScratch>(1);
    PlanBuildContext ctx{};
    ctx.scratch = scratch;
    ctx.loop_off = loop_offset_at(base_q8);
    ctx.max_run_nodes = run_node_cap();

    const float main_arc =
        acosf(hs::clamp(math::dot(start_p, end_p), -1.0f, 1.0f));
    uint32_t m_base = 2u;
    detail::adaptive_subdivision_info(params.midpoint_mode, params.subdivisions,
                                      main_arc, ctx.effective_max, m_base);
    uint32_t main_bound = 1u;
    for (uint8_t k = 0; k < ctx.effective_max; ++k)
      main_bound *= m_base;
    ctx.fork_remaining =
        main_bound < max_total_edges
            ? static_cast<int32_t>(max_total_edges - main_bound)
            : 0;

    // Seed node 0 of chain 0.
    int16_t ox0 = 0, oy0 = 0;
    branch_encode_octahedral(start_p, ox0, oy0);
    const float n0 = noise.sample_scalar(start_p, params.noise_scale,
                                         ctx.loop_off, &stats_data.noise_evals);
    const uint8_t n0_u7 = quantize_noise_u7(n0);
    scratch->node_birth_q8[0] = base_q8;
    scratch->node_oct[0] = ox0;
    scratch->node_oct[1] = oy0;
    scratch->node_noise_and_end[0] = static_cast<uint8_t>(n0_u7 | 0x80u);
    ctx.node_count = 1u;

    const uint32_t life0_q8 = compute_gen_life_q8(generation);
    scratch->runs[0] = {
        base_q8,
        base_q8 + life0_q8,
        0u,
        1u,
        0xFFu,
        0u,
        quantize_unit_u8(energy),
        static_cast<uint8_t>((generation & (BRANCH_GENERATION_COUNT - 1)) |
                             BRANCH_RUN_OWNS_FIRST)};
    scratch->chain_fork_order[0] = 0u;
    ctx.run_count = 1u;
    ctx.cur_run_idx = 0u;
    ctx.cur_birth_q8 = base_q8;
    ctx.cur_pos = start_p;

    uint16_t main_last_old = 0u;
    {
      ScratchScope task_guard(scratch_arena_b);
      static constexpr size_t TASK_STACK_CAP = 64u;
      auto *task_stack =
          scratch_arena_b.allocate_n<detail::MidpointTask>(TASK_STACK_CAP);

      build_midpoint_span(ctx, start_p, end_p, 0u, params.subdivisions, 0u,
                          generation, energy, speed_scale, chirality, node_seed,
                          task_stack, TASK_STACK_CAP);
      ctx.aborted = false; // Main run truncation stops only extra forks.

      // Record main run completion state before building BFS forks.
      out_main_end_q8 = ctx.cur_birth_q8;
      out_end_pos = ctx.cur_pos;
      if (ctx.node_count >= 2u) {
        // A terminal continuation owns a duplicate of the last node.
        const uint16_t prev_node =
            ctx.node_count - 2u -
            (scratch->runs[ctx.cur_run_idx].node_count == 1u);
        const math::Vector prev_p =
            branch_decode_octahedral(scratch->node_oct[prev_node * 2u],
                                     scratch->node_oct[prev_node * 2u + 1u]);
        const math::Vector d = out_end_pos - prev_p;
        out_end_heading =
            detail::sphere_tangent_toward(out_end_pos, out_end_pos + d);
      } else {
        out_end_heading = detail::sphere_tangent_toward(start_p, end_p);
      }

      // Seal final run of main chain.
      main_last_old = ctx.cur_run_idx;
      {
        auto &last_main = scratch->runs[main_last_old];
        last_main.death_q8 = ctx.cur_birth_q8 + life0_q8;
      }

      // Process queued forks breadth-first.
      while (ctx.fork_head < ctx.fork_tail) {
        const auto qf = scratch->forks[ctx.fork_head++];
        if (ctx.run_count >= detail::PlanBuildScratch::MAX_RUNS ||
            ctx.node_count + 2u > detail::PlanBuildScratch::MAX_NODES) {
          ++ctx.dropped_forks;
          continue;
        }

        const uint16_t run_before = ctx.run_count;
        const uint16_t node_before = ctx.node_count;
        const uint16_t saved_tail = ctx.fork_tail;

        const auto &prun = scratch->runs[qf.parent_run];
        const uint16_t p_abs_node = prun.first_node + qf.parent_node;
        const math::Vector pivot =
            branch_decode_octahedral(scratch->node_oct[p_abs_node * 2u],
                                     scratch->node_oct[p_abs_node * 2u + 1u]);
        const math::Vector fend =
            branch_decode_octahedral(qf.oct_qx, qf.oct_qy);

        // Fork start uses parent node's decoded birth (approx exact in build).
        const uint32_t fork_start_q8 = scratch->node_birth_q8[p_abs_node];
        const uint32_t fork_life_q8 = compute_gen_life_q8(qf.tree_depth);

        // Copy pivot node temporarily at node_before; decide owns_first after building.
        const uint16_t f_run = ctx.run_count++;
        scratch->node_birth_q8[node_before] = fork_start_q8;
        scratch->node_oct[node_before * 2u] =
            scratch->node_oct[p_abs_node * 2u];
        scratch->node_oct[node_before * 2u + 1u] =
            scratch->node_oct[p_abs_node * 2u + 1u];
        scratch->node_noise_and_end[node_before] =
            scratch->node_noise_and_end[p_abs_node];
        ctx.node_count = node_before + 1u;

        scratch->runs[f_run] = {fork_start_q8,
                                fork_start_q8 + fork_life_q8,
                                node_before,
                                1u,
                                static_cast<uint8_t>(qf.parent_run),
                                qf.parent_node,
                                quantize_unit_u8(qf.energy),
                                static_cast<uint8_t>((qf.tree_depth & 0x0Fu) |
                                                     BRANCH_RUN_OWNS_FIRST)};
        scratch->chain_fork_order[f_run] = qf.fork_order;
        ctx.cur_run_idx = f_run;
        ctx.cur_birth_q8 = fork_start_q8;
        ctx.cur_pos = pivot;

        build_midpoint_span(ctx, pivot, fend, 0u, qf.fork_subs, qf.fork_order,
                            qf.tree_depth, qf.energy, qf.speed_scale,
                            qf.chirality_pos ? int8_t(1) : int8_t(-1),
                            qf.fork_seed, task_stack, TASK_STACK_CAP);

        if (ctx.aborted || scratch->runs[f_run].node_count < 2u) {
          ctx.run_count = run_before;
          ctx.node_count = node_before;
          ctx.fork_tail = saved_tail;
          ctx.aborted = false;
          ++ctx.dropped_forks;
          continue;
        }

        scratch->runs[ctx.cur_run_idx].death_q8 =
            ctx.cur_birth_q8 + fork_life_q8;

        // Decide shared vs owned first node: share when parent dies >= first edge death.
        const uint32_t first_edge_death =
            scratch->node_birth_q8[node_before + 1u] + fork_life_q8;
        if (prun.death_q8 >= first_edge_death) {
          auto &r0 = scratch->runs[f_run];
          r0.first_node = static_cast<uint16_t>(node_before + 1u);
          r0.node_count = static_cast<uint8_t>(r0.node_count - 1u);
          r0.gen_flags =
              static_cast<uint8_t>(r0.gen_flags & ~BRANCH_RUN_OWNS_FIRST);
          for (uint16_t i = saved_tail; i < ctx.fork_tail; ++i) {
            auto &fork = scratch->forks[i];
            if (fork.parent_run == f_run)
              --fork.parent_node;
          }
          if (f_run != ctx.cur_run_idx)
            --scratch->runs[f_run + 1u].parent_node;
        }
      }
    }

    if (ctx.run_count == 0u || scratch->runs[0].node_count < 2u) {
      ++stats_data.dropped_spawns;
      return 0xFFFFu;
    }

    const uint16_t keep_runs = ctx.run_count;
    for (uint16_t r = main_last_old + 1u; r < keep_runs; ++r) {
      if (scratch->runs[r].start_q8 - base_q8 > UINT16_MAX) {
        scratch->runs[r].gen_flags |= BRANCH_RUN_DEAD;
      }
    }

    const bool is_scan = (params.stroke == BranchStroke::SCAN);
    const size_t node_bytes =
        is_scan ? sizeof(BranchScanNode) : sizeof(BranchPlotNode);

    auto scan_joins_for_run =
        [&](uint16_t r_idx, uint16_t active_runs, uint8_t max_fork_allowed)
            HS_FLASH_MEMBER -> uint8_t {
      uint8_t cnt = 0u;
      for (uint16_t c = 0u; c < active_runs; ++c) {
        if (scratch->chain_fork_order[c] <= max_fork_allowed &&
            scratch->runs[c].parent_run == r_idx &&
            !(scratch->runs[c].gen_flags & BRANCH_RUN_CONTINUATION) &&
            cnt < scan_join_limit) {
          ++cnt;
        }
      }
      if (r_idx == main_last_old) {
        const uint16_t total =
            static_cast<uint16_t>(cnt) + main_end_extra_joins;
        cnt = static_cast<uint8_t>(std::min<uint16_t>(total, scan_join_limit));
      }
      return cnt;
    };

    auto measure_block_bytes =
        [&](uint16_t active_runs, uint8_t max_fork_allowed)
            HS_FLASH_MEMBER -> size_t {
      uint16_t kept = 0u;
      size_t payload = 0u;
      for (uint16_t r = 0u; r < active_runs; ++r) {
        if (scratch->chain_fork_order[r] > max_fork_allowed)
          continue;
        ++kept;
        if (is_scan) {
          const uint8_t join_cnt =
              scan_joins_for_run(r, active_runs, max_fork_allowed);
          payload += detail::scan_group_bytes(join_cnt);
        }
        payload +=
            static_cast<size_t>(scratch->runs[r].node_count) * node_bytes;
      }
      const size_t raw = sizeof(BranchBlockHeader) +
                         static_cast<size_t>(kept) * sizeof(BranchRunHeader) +
                         payload;
      return (raw + 3u) & ~size_t(3u);
    };

    // Drop deepest fork tiers if pool doesn't fit after compaction.
    uint8_t max_allowed_fork = params.fork_depth;
    size_t needed_bytes = measure_block_bytes(keep_runs, max_allowed_fork);
    if (!ensure_pool_room(needed_bytes)) {
      while (max_allowed_fork > 0u &&
             pool_used + needed_bytes > static_cast<size_t>(POOL_BYTES)) {
        --max_allowed_fork;
        needed_bytes = measure_block_bytes(keep_runs, max_allowed_fork);
      }
      if (pool_used + needed_bytes > static_cast<size_t>(POOL_BYTES)) {
        ++stats_data.dropped_spawns;
        return 0xFFFFu;
      }
    }

    // Count dropped forks from max_allowed_fork truncation + scratch truncation.
    uint8_t dropped_here = static_cast<uint8_t>(
        ctx.dropped_forks > 255u ? 255u : ctx.dropped_forks);
    uint16_t final_runs = 0u;
    for (uint16_t r = 0u; r < keep_runs; ++r) {
      if (scratch->chain_fork_order[r] <= max_allowed_fork) {
        scratch->run_order[final_runs++] = static_cast<uint8_t>(r);
      } else if (!(scratch->runs[r].gen_flags & BRANCH_RUN_CONTINUATION) &&
                 dropped_here < 255u) {
        ++dropped_here;
      }
    }
    stats_data.dropped_forks += dropped_here;

    // Sort kept runs earliest-death first (stable order).
    for (uint16_t i = 1u; i < final_runs; ++i) {
      const uint8_t key = scratch->run_order[i];
      const uint32_t key_death = scratch->runs[key].death_q8;
      uint16_t j = i;
      while (j > 0u) {
        const uint8_t prev = scratch->run_order[j - 1u];
        if (scratch->runs[prev].death_q8 <= key_death)
          break;
        scratch->run_order[j] = prev;
        --j;
      }
      scratch->run_order[j] = key;
    }
    std::fill_n(scratch->old_to_new, keep_runs, uint8_t(0xFFu));
    for (uint16_t i = 0u; i < final_runs; ++i)
      scratch->old_to_new[scratch->run_order[i]] = static_cast<uint8_t>(i);
    out_main_last_run =
        main_last_old < keep_runs && scratch->old_to_new[main_last_old] != 0xFFu
            ? scratch->old_to_new[main_last_old]
            : 0u;

    const uint16_t slot = alloc_handle();
    if (slot == 0xFFFFu) {
      ++stats_data.dropped_spawns;
      return 0xFFFFu;
    }

    handles[slot].offset_words = static_cast<uint16_t>(pool_used / 4u);
    uint8_t *blk_ptr = pool_buf + pool_used;
    std::memset(blk_ptr, 0, needed_bytes);

    auto *blk = reinterpret_cast<BranchBlockHeader *>(blk_ptr);
    init_block_header(*blk, slot, needed_bytes,
                      static_cast<uint8_t>(final_runs), base_q8, serial,
                      root_hue, 0u, parent);

    auto *out_runs = reinterpret_cast<BranchRunHeader *>(
        blk_ptr + sizeof(BranchBlockHeader));
    size_t write_off =
        sizeof(BranchBlockHeader) +
        static_cast<size_t>(final_runs) * sizeof(BranchRunHeader);

    ScratchScope pack_guard(scratch_arena_b);
    uint8_t *hops = scratch_arena_b.allocate_n<uint8_t>(64u);
    uint8_t *join_indices = is_scan ? scratch_arena_b.allocate_n<uint8_t>(
                                          std::max<size_t>(scan_join_limit, 1u))
                                    : nullptr;
    float *seg_arcs =
        is_scan ? scratch_arena_b.allocate_n<float>(64u) : nullptr;
    int16_t *seg_az =
        is_scan ? scratch_arena_b.allocate_n<int16_t>(64u) : nullptr;
    uint8_t *seg_turn =
        is_scan ? scratch_arena_b.allocate_n<uint8_t>(64u) : nullptr;
    int16_t *node_lat =
        is_scan ? scratch_arena_b.allocate_n<int16_t>(64u) : nullptr;
    uint8_t *mandatory =
        is_scan ? scratch_arena_b.allocate_n<uint8_t>(64u) : nullptr;
    math::Vector *p_arr =
        is_scan ? scratch_arena_b.allocate_n<math::Vector>(64u) : nullptr;
    uint32_t *birth_arr =
        is_scan ? scratch_arena_b.allocate_n<uint32_t>(64u) : nullptr;
    uint8_t *member_end_arr =
        is_scan ? scratch_arena_b.allocate_n<uint8_t>(64u) : nullptr;

    for (uint16_t i = 0u; i < final_runs; ++i) {
      const uint8_t old_r = scratch->run_order[i];
      const auto &sr = scratch->runs[old_r];
      BranchRunHeader &dr = out_runs[i];
      dr.node_count = sr.node_count;
      dr.parent_run =
          sr.parent_run == 0xFFu ? 0xFFu : scratch->old_to_new[sr.parent_run];
      dr.parent_node = sr.parent_node;
      dr.start_offset = static_cast<uint16_t>(
          std::min<uint32_t>(sr.start_q8 - base_q8, 65535u));
      dr.energy_u8 = sr.energy_u8;
      dr.gen_and_flags = sr.gen_flags;

      std::memset(hops, 0, 64u);
      const uint32_t life_q8 = run_life_q8(*blk, dr.generation());
      const uint32_t death_q8 = encode_run_hops(
          scratch->node_birth_q8, sr.first_node, sr.node_count, sr.start_q8,
          dr.owns_first(), life_q8, hops, dr.time_unit_code);
      if (death_q8 > blk->end_time)
        blk->end_time = death_q8;

      if (is_scan) {
        // Count and populate joined children in this block.
        std::memset(join_indices, 0xFFu, std::max<size_t>(scan_join_limit, 1u));
        uint8_t sorted_join_cnt = 0u;
        for (uint16_t c = 0u; c < final_runs; ++c) {
          const uint8_t old_c = scratch->run_order[c];
          const auto &cr = scratch->runs[old_c];
          if (cr.parent_run == old_r &&
              !(cr.gen_flags & BRANCH_RUN_CONTINUATION) &&
              sorted_join_cnt < scan_join_limit) {
            join_indices[sorted_join_cnt++] = static_cast<uint8_t>(c);
          }
        }
        const uint8_t join_reserved =
            scan_joins_for_run(old_r, keep_runs, max_allowed_fork);
        auto *grp =
            reinterpret_cast<BranchScanGroupRecord *>(blk_ptr + write_off);
        auto *jents = reinterpret_cast<BranchJoinedEntry *>(
            blk_ptr + write_off + sizeof(BranchScanGroupRecord));
        for (uint8_t j = 0u; j < join_reserved; ++j) {
          jents[j].raw = (j < sorted_join_cnt)
                             ? static_cast<uint16_t>(join_indices[j])
                             : uint16_t{0xFFFFu};
        }
        write_off += detail::scan_group_bytes(join_reserved);

        // Identify mandatory member-end nodes and simplify collinear/linear spans.
        std::memset(mandatory, 0, 64u);
        mandatory[0] = 1u;
        if (sr.node_count > 0u)
          mandatory[sr.node_count - 1u] = 1u;
        for (uint16_t c = 0u; c < final_runs; ++c) {
          const uint8_t old_c = scratch->run_order[c];
          const auto &cr = scratch->runs[old_c];
          if (cr.parent_run == old_r &&
              !(cr.gen_flags & BRANCH_RUN_CONTINUATION) &&
              cr.parent_node < sr.node_count) {
            mandatory[cr.parent_node] = 1u;
          }
        }

        std::memset(member_end_arr, 0, 64u);
        uint32_t run_cum_units = 0u;
        const uint32_t r_unit = dr.time_unit_q8();
        float lat_min = 1e9f, lat_max = -1e9f;
        float max_arc = 0.0f;
        math::Vector centroid(0.0f, 0.0f, 0.0f);
        math::Vector join_p{};
        if (!dr.owns_first()) {
          const uint16_t p_abs =
              scratch->runs[sr.parent_run].first_node + sr.parent_node;
          join_p = branch_decode_octahedral(scratch->node_oct[p_abs * 2u],
                                            scratch->node_oct[p_abs * 2u + 1u]);
          centroid += join_p;
          const float plat = asinf(hs::clamp(join_p.y, -1.0f, 1.0f));
          lat_min = plat;
          lat_max = plat;
        }

        std::memset(seg_arcs, 0, 64u * sizeof(float));
        std::memset(seg_az, 0, 64u * sizeof(int16_t));
        std::memset(seg_turn, 0, 64u);
        std::memset(node_lat, 0, 64u * sizeof(int16_t));

        for (uint8_t k = 0u; k < sr.node_count; ++k) {
          const uint16_t ni = sr.first_node + k;
          p_arr[k] = branch_decode_octahedral(scratch->node_oct[ni * 2u],
                                              scratch->node_oct[ni * 2u + 1u]);
          run_cum_units += hops[k];
          birth_arr[k] = sr.start_q8 + run_cum_units * r_unit;
          centroid += p_arr[k];
          const float lat = asinf(hs::clamp(p_arr[k].y, -1.0f, 1.0f));
          node_lat[k] = detail::encode_lat_i16(lat);
          if (lat < lat_min)
            lat_min = lat;
          if (lat > lat_max)
            lat_max = lat;
        }

        auto assign_member_fields =
            [&](uint8_t k_end, const math::Vector &p0, const math::Vector &p1)
                HS_FLASH_MEMBER {
                  member_end_arr[k_end] = 1u;
                  const float arc = math::angle_between(p0, p1);
                  seg_arcs[k_end] = arc;
                  if (arc > max_arc)
                    max_arc = arc;
                  const detail::ScanMemberFields fields =
                      detail::scan_member_fields(p0, p1, lat_min, lat_max);
                  seg_az[k_end] = fields.cap_az_i16;
                  seg_turn[k_end] = fields.turn_flag;
                };

        auto point_at = [&](uint8_t index) HS_HOT_INLINE {
          return detail::ScanSpanPoint{p_arr[index], birth_arr[index]};
        };

        if (!dr.owns_first() && sr.node_count > 0u) {
          assign_member_fields(0u, join_p, p_arr[0]);
        } else if (sr.node_count > 0u) {
          member_end_arr[0] = 1u;
        }
        uint8_t cur_start = 0u;
        while (cur_start + 1u < sr.node_count) {
          uint8_t best_end = static_cast<uint8_t>(cur_start + 1u);
          if (mandatory[best_end] == 0u) {
            for (uint8_t cand = static_cast<uint8_t>(cur_start + 2u);
                 cand < sr.node_count; ++cand) {
              if (!detail::scan_span_within_tol<W>(
                      point_at(cur_start), point_at(cand),
                      static_cast<uint8_t>(cur_start + 1u), cand, point_at))
                break;
              best_end = cand;
              if (mandatory[cand] != 0u)
                break;
            }
          }
          assign_member_fields(best_end, p_arr[cur_start], p_arr[best_end]);
          cur_start = best_end;
        }

        const uint8_t arc_code = detail::choose_arc_unit_code(max_arc);
        const float arc_unit = detail::decode_arc_unit(arc_code);
        const math::Vector cap_axis = centroid.length() > 1e-6f
                                          ? centroid.normalized()
                                          : p_arr[sr.node_count - 1u];
        float max_rad = 0.0f;
        if (!dr.owns_first())
          max_rad = acosf(hs::clamp(math::dot(cap_axis, join_p), -1.0f, 1.0f));
        for (uint8_t k = 0u; k < sr.node_count; ++k) {
          const float r =
              acosf(hs::clamp(math::dot(cap_axis, p_arr[k]), -1.0f, 1.0f));
          if (r > max_rad)
            max_rad = r;
        }
        grp->phi_min_i16 =
            detail::encode_lat_min_i16(lat_min - detail::LAT_QUANTUM);
        grp->phi_max_i16 =
            detail::encode_lat_max_i16(lat_max + detail::LAT_QUANTUM);
        branch_encode_octahedral(cap_axis, grp->cap_oct_x, grp->cap_oct_y);
        grp->cap_radius_u16 = detail::encode_cap_radius_u16(max_rad, max_arc);
        grp->arc_unit_code = arc_code;
        grp->joined_cap = join_reserved;

        for (uint8_t k = 0u; k < sr.node_count; ++k) {
          const uint16_t ni = sr.first_node + k;
          BranchScanNode sn{};
          sn.base.oct_x = scratch->node_oct[ni * 2u];
          sn.base.oct_y = scratch->node_oct[ni * 2u + 1u];
          sn.base.hop_units = hops[k];
          sn.base.noise_and_end = scratch->node_noise_and_end[ni];
          sn.base.set_member_end(member_end_arr[k] != 0u);
          sn.lat_i16 = node_lat[k];
          detail::store_scan_member_fields(sn, {seg_az[k], seg_turn[k]},
                                           seg_arcs[k], arc_unit);
          std::memcpy(blk_ptr + write_off, &sn, sizeof(BranchScanNode));
          write_off += sizeof(BranchScanNode);
        }
      } else {
        for (uint8_t k = 0u; k < sr.node_count; ++k) {
          const uint16_t ni = sr.first_node + k;
          BranchPlotNode pn{};
          pn.oct_x = scratch->node_oct[ni * 2u];
          pn.oct_y = scratch->node_oct[ni * 2u + 1u];
          pn.hop_units = hops[k];
          pn.noise_and_end = scratch->node_noise_and_end[ni];
          std::memcpy(blk_ptr + write_off, &pn, sizeof(BranchPlotNode));
          write_off += sizeof(BranchPlotNode);
        }
      }
    }

    pool_used += needed_bytes;
    if (pool_used > stats_data.peak_pool_bytes)
      stats_data.peak_pool_bytes = static_cast<uint32_t>(pool_used);

    return slot;
  }

  HS_FLASH_MEMBER void post_next_block_event(BranchBlockHeader &blk,
                                             uint32_t cursor_q8,
                                             uint8_t cursor_kind,
                                             uint8_t cursor_ordinal,
                                             bool inclusive) {
    uint32_t best_time = UINT32_MAX;
    uint8_t best_kind = 255u;
    uint8_t best_run = 255u;
    bool found = false;

    auto after_cursor = [&](uint32_t t, uint8_t k, uint8_t ord) HS_HOT_INLINE {
      if (t != cursor_q8)
        return t > cursor_q8;
      if (k != cursor_kind)
        return k > cursor_kind;
      return inclusive ? (ord >= cursor_ordinal) : (ord > cursor_ordinal);
    };
    auto better_than_best = [&](uint32_t t, uint8_t k, uint8_t ord)
                                HS_HOT_INLINE {
                                  if (!found)
                                    return true;
                                  if (t != best_time)
                                    return t < best_time;
                                  if (k != best_kind)
                                    return k < best_kind;
                                  return ord < best_run;
                                };

    for (uint8_t r = blk.retired_count; r < blk.run_count; ++r) {
      const BranchRunHeader &rh = run_header(blk, r);
      if (rh.is_dead() || rh.is_continuation() || rh.parent_run == 0xFFu)
        continue;

      const uint32_t r_start = run_start_q8(blk, rh);
      constexpr uint8_t K_START =
          static_cast<uint8_t>(BranchEventKind::FORK_START);
      constexpr uint8_t K_END = static_cast<uint8_t>(BranchEventKind::FORK_END);
      if (after_cursor(r_start, K_START, r) &&
          better_than_best(r_start, K_START, r)) {
        best_time = r_start;
        best_kind = K_START;
        best_run = r;
        found = true;
      }

      // Compute end time across r and any continuation runs of the same fork chain.
      uint8_t tail_r = r;
      uint32_t r_end = r_start;
      bool advancing = true;
      while (advancing) {
        const BranchRunHeader &cur_rh = run_header(blk, tail_r);
        r_end = run_end_q8(blk, tail_r, cur_rh);
        advancing = false;
        for (uint8_t c = blk.retired_count; c < blk.run_count; ++c) {
          const BranchRunHeader &crh = run_header(blk, c);
          if (!crh.is_dead() && crh.is_continuation() &&
              crh.parent_run == tail_r) {
            tail_r = c;
            advancing = true;
            break;
          }
        }
      }
      if (after_cursor(r_end, K_END, r) && better_than_best(r_end, K_END, r)) {
        best_time = r_end;
        best_kind = K_END;
        best_run = r;
        found = true;
      }
    }
    if (found &&
        !push_event({best_time, blk.serial, blk.slot, best_kind, best_run})) {
      // A successor always fits in the slot freed by its predecessor.
      HS_AUDIT_CHECK(inclusive, "Block fork successor has no event slot");
      for (uint8_t r = blk.retired_count; r < blk.run_count; ++r) {
        const BranchRunHeader &rh = run_header(blk, r);
        if (!rh.is_dead() && !rh.is_continuation() && rh.parent_run != 0xFFu) {
          mark_fork_subtree_dead(blk, r);
          ++stats_data.dropped_forks;
        }
      }
    }
  }

  HS_FLASH_MEMBER void run_until(uint32_t target_q8) {
    while (event_count > 0u && events[0].time_q8 <= target_q8) {
      const BranchEvent ev = pop_event();
      process_event(ev);
      advance_steered_tips(target_q8);
    }
  }

  HS_FLASH_MEMBER void process_event(const BranchEvent &ev) {
    const auto kind = static_cast<BranchEventKind>(ev.kind);
    switch (kind) {
    case BranchEventKind::SIM_SPAWN: {
      if (growing_chain_count < params.max_active_tips) {
        const uint8_t count = root_count_for(params.seeds);
        const uint8_t idx = static_cast<uint8_t>(spawn_counter % count);
        const uint32_t wave_salt = spawn_counter / count;
        ++spawn_counter;
        const uint32_t n_seed = branch_mix_seed(
            params.seed, spawn_counter * 7919u + wave_salt * 31u + 17u);
        spawn_root_tip(idx, count, n_seed, ev.time_q8, true);
      } else {
        ++stats_data.dropped_spawns;
      }
      if (ev.ordinal == 0u &&
          params.growth_mode == BranchGrowthMode::CONTINUOUS) {
        const float rate = fmaxf(0.1f, params.spawn_rate);
        push_event({ev.time_q8 + seconds_to_q8(1.0f / rate), next_serial++,
                    0xFFFFu, static_cast<uint8_t>(BranchEventKind::SIM_SPAWN),
                    0u});
      }
      break;
    }
    case BranchEventKind::BURST_RESPAWN: {
      burst_pending = false;
      const uint8_t n = root_count_for(params.seeds);
      const uint8_t max_relay =
          params.root_layout == BranchRootLayout::CAGE ? 4u : n;
      if (ev.ordinal > 0u) {
        const uint8_t total = ev.block_slot != 0xFFFFu && ev.block_slot > 0u
                                  ? static_cast<uint8_t>(ev.block_slot)
                                  : n;
        const uint8_t idx = static_cast<uint8_t>(ev.ordinal - 1u);
        const uint32_t seq = spawn_counter++;
        const uint32_t n_seed = branch_mix_seed(params.seed, seq * 7919u + 17u);
        if (growing_chain_count < params.max_active_tips) {
          spawn_root_tip(idx, total, n_seed, ev.time_q8, idx < max_relay);
        } else {
          ++stats_data.dropped_spawns;
        }
        break;
      }

      if (params.growth_mode == BranchGrowthMode::RELAY && n > 1u) {
        const float span_sec =
            fmaxf(0.03f, params.span_arc) / fmaxf(0.01f, params.growth_speed);
        float cycle_sec = span_sec;
        const float step_ratio =
            fmaxf(0.05f, params.fork_scale) / fmaxf(0.05f, params.speed_scale);
        float gen_sec = span_sec;
        for (uint8_t d = 1u; d < params.max_depth; ++d) {
          gen_sec *= step_ratio;
          cycle_sec += gen_sec;
          if (cycle_sec >= params.fade_seconds)
            break;
        }
        const float stagger_sec = fminf(cycle_sec, params.fade_seconds);
        const uint32_t stagger_q8 = seconds_to_q8(stagger_sec);

        const uint32_t seq0 = spawn_counter++;
        const uint32_t seed0 = branch_mix_seed(params.seed, seq0 * 7919u + 17u);
        if (growing_chain_count < params.max_active_tips) {
          spawn_root_tip(0u, n, seed0, ev.time_q8, 0u < max_relay);
        } else {
          ++stats_data.dropped_spawns;
        }
        for (uint8_t i = 1u; i < n; ++i) {
          const uint32_t delay_q8 = static_cast<uint32_t>(
              (static_cast<uint64_t>(stagger_q8) * i) / n);
          push_event({ev.time_q8 + delay_q8, next_serial++,
                      static_cast<uint16_t>(n),
                      static_cast<uint8_t>(BranchEventKind::BURST_RESPAWN),
                      static_cast<uint8_t>(i + 1u)});
        }
        break;
      }

      const uint32_t base_serial = spawn_counter;
      spawn_counter += n;
      for (uint8_t i = 0; i < n; ++i) {
        const uint32_t n_seed =
            branch_mix_seed(params.seed, (base_serial + i) * 7919u + 17u);
        if (growing_chain_count < params.max_active_tips) {
          spawn_root_tip(i, n, n_seed, ev.time_q8, i < max_relay);
        } else {
          ++stats_data.dropped_spawns;
        }
      }
      break;
    }
    case BranchEventKind::CHAIN_END: {
      const uint16_t tip_idx = ev.block_slot;
      if (tip_idx >= static_cast<uint16_t>(TIP_CAP) || !tips[tip_idx].active())
        break;
      const BranchTip finished = tips[tip_idx];
      free_tip(tip_idx);
      if (finished.block_slot < static_cast<uint16_t>(BLOCK_CAP) &&
          handles[finished.block_slot].state != 0u) {
        auto *fblk = block_at(finished.block_slot);
        fblk->flags = static_cast<uint8_t>(fblk->flags & ~BRANCH_BLOCK_GROWING);
      }

      // End precedes start: room is checked AFTER removing finished tip.
      const uint16_t room = growing_chain_count < params.max_active_tips
                                ? static_cast<uint16_t>(params.max_active_tips -
                                                        growing_chain_count)
                                : 0u;
      if (room > 0u) {
        if (finished.can_apical_split() &&
            finished.generation + 1u < params.max_depth) {
          split_tip(finished, room, ev.time_q8);
        } else if (params.growth_mode == BranchGrowthMode::RELAY &&
                   finished.is_relay_leader()) {
          create_relay_graft(finished, ev.time_q8);
        }
      }
      break;
    }
    case BranchEventKind::FORK_START: {
      const uint16_t slot = ev.block_slot;
      if (slot >= static_cast<uint16_t>(BLOCK_CAP) || handles[slot].state == 0u)
        break;
      auto *blk = block_at(slot);
      if (blk->serial != ev.serial)
        break;
      if (ev.ordinal >= blk->retired_count && ev.ordinal < blk->run_count) {
        BranchRunHeader &rh = mutable_run_header(*blk, ev.ordinal);
        if (!rh.is_dead()) {
          if (growing_chain_count >= params.max_active_tips) {
            mark_fork_subtree_dead(*blk, ev.ordinal);
            ++stats_data.dropped_forks;
          } else {
            rh.gen_and_flags |= BRANCH_RUN_COUNTED;
            ++growing_chain_count;
            if (rh.generation() > stats_data.max_generation)
              stats_data.max_generation = rh.generation();
          }
        }
      }
      post_next_block_event(*blk, ev.time_q8, ev.kind, ev.ordinal, false);
      break;
    }
    case BranchEventKind::FORK_END: {
      const uint16_t slot = ev.block_slot;
      if (slot >= static_cast<uint16_t>(BLOCK_CAP) || handles[slot].state == 0u)
        break;
      auto *blk = block_at(slot);
      if (blk->serial != ev.serial)
        break;
      if (ev.ordinal >= blk->retired_count && ev.ordinal < blk->run_count)
        release_fork_count(mutable_run_header(*blk, ev.ordinal));
      post_next_block_event(*blk, ev.time_q8, ev.kind, ev.ordinal, false);
      break;
    }
    }
  }

  void release_fork_count(BranchRunHeader &run) {
    if ((run.gen_and_flags & BRANCH_RUN_COUNTED) != 0u) {
      run.gen_and_flags =
          static_cast<uint8_t>(run.gen_and_flags & ~BRANCH_RUN_COUNTED);
      --growing_chain_count;
    }
  }

  void mark_fork_subtree_dead(BranchBlockHeader &blk, uint8_t root_run) {
    auto *runs = reinterpret_cast<BranchRunHeader *>(
        reinterpret_cast<uint8_t *>(&blk) + sizeof(BranchBlockHeader));
    BranchRunHeader &root = runs[root_run - blk.dropped_count];
    release_fork_count(root);
    root.gen_and_flags |= BRANCH_RUN_DEAD;
    bool changed = true;
    while (changed) {
      changed = false;
      for (uint8_t r = blk.retired_count; r < blk.run_count; ++r) {
        BranchRunHeader &rh = runs[r - blk.dropped_count];
        if (rh.is_dead() || rh.parent_run == 0xFFu)
          continue;
        if (rh.parent_run >= blk.dropped_count &&
            runs[rh.parent_run - blk.dropped_count].is_dead()) {
          release_fork_count(rh);
          rh.gen_and_flags |= BRANCH_RUN_DEAD;
          changed = true;
        }
      }
    }
  }

  void spawn_root_tip(uint8_t index, uint8_t total, uint32_t node_seed,
                      uint32_t start_q8, bool is_relay_leader) {
    math::Vector p, h, fixed_end;
    bool has_fixed = false;
    create_root_geometry(index, total, node_seed, p, h, fixed_end, has_fixed);
    const float jit = 1.0f + (branch_seeded_unit(node_seed, 4u) * 2.0f - 1.0f) *
                                 params.interval_jitter * 0.6f;
    const float base_arc =
        has_fixed ? acosf(hs::clamp(math::dot(p, fixed_end), -1.0f, 1.0f))
                  : fmaxf(0.03f, params.span_arc);
    const float target_arc =
        has_fixed ? base_arc : fmaxf(0.025f, base_arc * jit);
    const float root_hue =
        fmodf(static_cast<float>(index) /
                      static_cast<float>(total > 0u ? total : 1u) +
                  branch_seeded_unit(node_seed, 5u) * 0.08f,
              1.0f);

    launch_chain(p, h,
                 {.fixed_end = has_fixed ? &fixed_end : nullptr,
                  .target_arc = target_arc,
                  .base_arc = base_arc,
                  .root_hue = root_hue,
                  .node_seed = node_seed,
                  .start_q8 = start_q8,
                  .budget_edges = 2048u,
                  .can_apical_split = !has_fixed,
                  .is_relay_leader = is_relay_leader});
  }

  /// @brief Captures the tip's current block generation and last owned node.
  /// @param tip Parent tip.
  /// @return Parent block, run and node link.
  HS_HOT_INLINE ParentLink parent_link(const BranchTip &tip) const {
    ParentLink link{.slot = tip.block_slot, .run = tip.run_index};
    if (tip.block_slot < static_cast<uint16_t>(BLOCK_CAP)) {
      const auto &handle = handles[tip.block_slot];
      link.generation = handle.generation;
      if (handle.state != 0u) {
        link.node = static_cast<uint8_t>(
            run_header(*block_at(tip.block_slot), tip.run_index).node_count -
            1u);
      }
    }
    return link;
  }

  HS_FLASH_MEMBER void split_tip(const BranchTip &parent, uint16_t room,
                                 uint32_t split_q8) {
    const uint8_t count = static_cast<uint8_t>(
        room < params.branches ? room
                               : (params.branches < 1u ? 1u : params.branches));
    float local_mod = 0.0f;
    if (params.steering_mode == BranchSteeringMode::MODULATED) {
      local_mod = noise.sample_scalar(parent.pos, params.noise_scale,
                                      loop_offset_at(split_q8),
                                      &stats_data.noise_evals);
    }
    const float base_angle =
        params.branch_angle_rad *
        (params.steering_mode == BranchSteeringMode::MODULATED
             ? (0.65f + 0.7f * std::fabs(local_mod))
             : 1.0f);
    const float next_base_arc =
        fmaxf(0.02f, parent.base_split_arc * params.fork_scale);
    const uint8_t next_depth = static_cast<uint8_t>(parent.generation + 1u);
    const float next_speed = parent.speed_scale * params.speed_scale;
    const bool is_lateral =
        count > 1u &&
        branch_seeded_unit(parent.node_seed, 11u) < params.leader_bias;
    const ParentLink link = parent_link(parent);

    bool spawned_leader = false;
    for (uint8_t k = 0u; k < count; ++k) {
      const uint32_t c_seed = branch_mix_seed(
          parent.node_seed, 100u + static_cast<uint32_t>(k) * 37u);
      if (next_depth >= 2u && params.termination_chance > 0.0f &&
          spawned_leader &&
          branch_seeded_unit(c_seed, 1u) < params.termination_chance) {
        continue;
      }
      float theta = 0.0f;
      float len_scale = 1.0f;
      float next_energy = parent.energy;
      if (count == 1u) {
        theta = params.asymmetry * base_angle * 0.4f +
                (branch_seeded_unit(c_seed, 2u) * 2.0f - 1.0f) * base_angle *
                    params.angle_jitter * 0.4f;
        len_scale = 1.0f;
        next_energy = parent.energy * 0.92f;
      } else if (is_lateral && k == 0u) {
        theta = -params.asymmetry * base_angle * 0.25f +
                (branch_seeded_unit(c_seed, 2u) * 2.0f - 1.0f) * base_angle *
                    params.angle_jitter * 0.25f;
        len_scale = 1.08f;
        next_energy = parent.energy * 0.94f;
      } else if (is_lateral) {
        const float side_sign = ((k % 2u == 1u) ? 1.0f : -1.0f) *
                                ((parent.generation % 2u == 0u) ? 1.0f : -1.0f);
        theta = side_sign * base_angle *
                    (0.85f + 0.25f * static_cast<float>((k - 1u) / 2u)) +
                params.asymmetry * base_angle * 0.35f +
                (branch_seeded_unit(c_seed, 2u) * 2.0f - 1.0f) * base_angle *
                    params.angle_jitter * 0.5f;
        len_scale = 0.82f;
        next_energy = parent.energy * 0.72f;
      } else {
        const float t =
            (static_cast<float>(k) / static_cast<float>(count - 1u)) * 2.0f -
            1.0f;
        theta = t * base_angle + params.asymmetry * base_angle * 0.55f +
                (branch_seeded_unit(c_seed, 2u) * 2.0f - 1.0f) * base_angle *
                    params.angle_jitter * 0.65f;
        const float asym_sign = params.asymmetry > 0.0f
                                    ? 1.0f
                                    : (params.asymmetry < 0.0f ? -1.0f : 0.0f);
        len_scale = 1.0f - std::fabs(params.asymmetry) * 0.18f * t * asym_sign;
        next_energy = parent.energy * 0.82f;
      }

      const math::Vector ch =
          detail::rotate_around_axis(parent.heading, parent.pos, theta)
              .normalized();
      const float jit_len =
          1.0f + (branch_seeded_unit(c_seed, 3u) * 2.0f - 1.0f) *
                     params.interval_jitter * 0.6f;
      const float mod_len =
          params.steering_mode == BranchSteeringMode::MODULATED
              ? (1.12f - 0.45f * std::fabs(local_mod))
              : 1.0f;
      const float target_arc =
          fmaxf(0.018f, next_base_arc * len_scale * jit_len * mod_len);

      const bool child_leader = parent.is_relay_leader() && !spawned_leader;
      spawned_leader = true;
      launch_chain(parent.pos, ch,
                   {.target_arc = target_arc,
                    .base_arc = next_base_arc * len_scale,
                    .generation = next_depth,
                    .energy = next_energy,
                    .speed_scale = next_speed,
                    .root_hue = parent.root_hue,
                    .chirality = static_cast<int8_t>(k % 2u == 0u ? 1 : -1),
                    .node_seed = c_seed,
                    .start_q8 = split_q8,
                    .budget_edges = 768u,
                    .can_apical_split = true,
                    .is_relay_leader = child_leader,
                    .relay_gen = parent.relay_gen,
                    .parent = link,
                    .initial_ang_vel = parent.ang_vel * 0.45f});
    }
  }

  void create_relay_graft(const BranchTip &leaf, uint32_t graft_q8) {
    const uint16_t relay_gen = static_cast<uint16_t>(leaf.relay_gen + 1u);
    const uint32_t graft_seed =
        branch_mix_seed(leaf.node_seed, relay_gen * 104729u + 19u);
    const float swing = (branch_seeded_unit(graft_seed, 2u) * 2.0f - 1.0f) *
                            params.branch_angle_rad * 0.45f +
                        params.asymmetry * 0.2f;
    const math::Vector p = leaf.pos.normalized();
    const math::Vector rh = detail::rotate_around_axis(leaf.heading, p, swing);
    math::Vector h = rh - p * math::dot(rh, p);
    h = math::dot(h, h) > 1e-12f ? h.normalized() : math::perpendicular_axis(p);

    const float graft_scale =
        0.72f + 0.28f * branch_seeded_unit(graft_seed, 3u);
    const float base_arc = fmaxf(0.06f, params.span_arc * graft_scale);
    const float energy =
        0.84f + 0.16f * ((relay_gen % 4u == 0u)
                             ? 1.0f
                             : powf(0.92f, static_cast<float>(relay_gen % 4u)));
    const bool can_split = params.root_layout != BranchRootLayout::LOOP &&
                           params.root_layout != BranchRootLayout::CAGE;
    const ParentLink link = parent_link(leaf);

    launch_chain(
        p, h,
        {.target_arc = base_arc,
         .base_arc = base_arc,
         .energy = energy,
         .root_hue = leaf.root_hue,
         .chirality = static_cast<int8_t>(relay_gen % 2u == 0u ? 1 : -1),
         .node_seed = graft_seed,
         .start_q8 = graft_q8,
         .budget_edges = 1024u,
         .can_apical_split = can_split,
         .is_relay_leader = true,
         .relay_gen = relay_gen,
         .parent = link,
         .initial_ang_vel = leaf.ang_vel * 0.35f});
  }

  HS_FLASH_MEMBER void launch_chain(const math::Vector &p,
                                    const math::Vector &h,
                                    const ChainLaunch &launch) {
    const uint16_t tip_idx = alloc_tip();
    if (tip_idx == 0xFFFFu) {
      ++stats_data.dropped_spawns;
      return;
    }

    const uint32_t serial = next_serial++;
    const bool is_planned = (params.subdivisions > 0u) || launch.fixed_end;

    if (is_planned) {
      if (event_count >= static_cast<uint32_t>(EVENT_CAP)) {
        ++stats_data.dropped_events;
        ++stats_data.dropped_spawns;
        free_tip(tip_idx);
        return;
      }
      const math::Vector end_p =
          launch.fixed_end
              ? *launch.fixed_end
              : project_span_endpoint(p, h, launch.target_arc,
                                      loop_offset_at(launch.start_q8));
      math::Vector end_pos, end_heading;
      uint32_t end_q8 = launch.start_q8;
      uint8_t main_last_run = 0u;
      const uint8_t main_end_joins = launch.can_apical_split
                                         ? params.branches
                                         : (launch.is_relay_leader ? 1u : 0u);
      const uint16_t slot = write_planned_block(
          p, end_p, launch.start_q8, serial, launch.generation, launch.energy,
          launch.speed_scale, launch.root_hue, launch.chirality,
          launch.node_seed, launch.budget_edges, main_end_joins, launch.parent,
          end_pos, end_heading, end_q8, main_last_run);
      if (slot == 0xFFFFu) {
        free_tip(tip_idx);
        return;
      }
      stats_data.max_generation =
          std::max<uint32_t>(stats_data.max_generation, launch.generation);
      attach_scan_joined_block(launch.parent, slot, launch.parent_join_keep);

      BranchTip &tip = tips[tip_idx];
      tip.pos = end_pos;
      tip.heading = end_heading;
      tip.ang_vel = launch.initial_ang_vel;
      tip.energy = launch.energy;
      tip.target_split_arc = launch.target_arc;
      tip.base_split_arc = launch.base_arc;
      tip.speed_scale = launch.speed_scale;
      tip.root_hue = launch.root_hue;
      tip.node_seed = launch.node_seed;
      tip.path_time_q8 = end_q8;
      tip.block_slot = slot;
      tip.reserved_nodes = 0u;
      tip.relay_gen = launch.relay_gen;
      tip.run_index = main_last_run;
      tip.generation = launch.generation;
      tip.fork_order = launch.fork_order;
      tip.flags = static_cast<uint8_t>(
          BranchTip::FLAG_ACTIVE | BranchTip::FLAG_GROWING |
          (launch.can_apical_split ? BranchTip::FLAG_CAN_APICAL_SPLIT : 0u) |
          (launch.is_relay_leader ? BranchTip::FLAG_IS_RELAY_LEADER : 0u));
      ++growing_chain_count;

      push_event({end_q8, serial, tip_idx,
                  static_cast<uint8_t>(BranchEventKind::CHAIN_END), 0u});
      auto *blk = block_at(slot);
      if (blk->run_count > 1u)
        post_next_block_event(*blk, launch.start_q8, 0u, 0u, true);
      return;
    }

    // Steered chain: reserve full multi-run block capacity at admission.
    const uint8_t run_cap = run_node_cap();
    const uint16_t max_block_nodes = static_cast<uint16_t>(std::min<uint32_t>(
        65535u, static_cast<uint32_t>(BRANCH_MAX_BLOCK_RUNS) * run_cap));
    const uint16_t total_hops = static_cast<uint16_t>(std::min<int>(
        static_cast<int>(max_block_nodes) - 1,
        std::max<int>(1, static_cast<int>(
                             ceilf(launch.target_arc / BRANCH_MAX_ARC_STEP)))));
    const uint16_t total_nodes = static_cast<uint16_t>(total_hops + 1u);
    const uint16_t slot = reserve_steered_block(
        p, launch.start_q8, serial, launch.generation, launch.energy,
        launch.root_hue, launch.speed_scale, total_nodes,
        launch.can_apical_split, launch.is_relay_leader, launch.parent);
    if (slot == 0xFFFFu) {
      free_tip(tip_idx);
      ++stats_data.dropped_spawns;
      return;
    }
    stats_data.max_generation =
        std::max<uint32_t>(stats_data.max_generation, launch.generation);
    attach_scan_joined_block(launch.parent, slot, launch.parent_join_keep);

    BranchTip &tip = tips[tip_idx];
    tip.pos = p;
    tip.heading = h;
    tip.ang_vel = launch.initial_ang_vel;
    tip.energy = launch.energy;
    tip.arc_since_split = 0.0f;
    tip.target_split_arc = launch.target_arc;
    tip.base_split_arc = launch.base_arc;
    tip.speed_scale = launch.speed_scale;
    tip.root_hue = launch.root_hue;
    tip.node_seed = launch.node_seed;
    tip.path_time_q8 = launch.start_q8;
    tip.block_slot = slot;
    tip.reserved_nodes = static_cast<uint16_t>(total_nodes - 1u);
    tip.hop_count = 0u;
    tip.relay_gen = launch.relay_gen;
    tip.run_index = 0u;
    tip.generation = launch.generation;
    tip.fork_order = launch.fork_order;
    tip.scan_member_start = 0u;
    tip.run_cap = run_cap;
    tip.flags = static_cast<uint8_t>(
        BranchTip::FLAG_ACTIVE | BranchTip::FLAG_GROWING |
        (launch.can_apical_split ? BranchTip::FLAG_CAN_APICAL_SPLIT : 0u) |
        (launch.is_relay_leader ? BranchTip::FLAG_IS_RELAY_LEADER : 0u));
    ++growing_chain_count;
  }

  // Joined children an apical split or relay graft adds at the chain end.
  uint8_t apical_join_need(bool can_apical, bool is_relay) const {
    return can_apical ? params.branches : (is_relay ? 1u : 0u);
  }

  // Joins child_slot only while more than keep_free parent-run slots are empty.
  HS_FLASH_MEMBER void attach_scan_joined_block(ParentLink parent,
                                                uint16_t child_slot,
                                                uint8_t keep_free = 0u) {
    if (params.stroke != BranchStroke::SCAN || parent.slot == 0xFFFFu ||
        child_slot == 0xFFFFu)
      return;
    const BranchBlockHeader *pblk =
        block_by_slot(parent.slot, parent.generation);
    if (!pblk || !pblk->is_scan() || parent.run < pblk->dropped_count ||
        parent.run >= pblk->run_count)
      return;
    const size_t off = run_payload_offset(*pblk, parent.run);
    uint8_t *base = reinterpret_cast<uint8_t *>(block_at(parent.slot)) + off;
    const auto *grp = reinterpret_cast<const BranchScanGroupRecord *>(base);
    auto *jents = reinterpret_cast<BranchJoinedEntry *>(
        base + sizeof(BranchScanGroupRecord));
    uint8_t first_empty = 0xFFu;
    uint8_t empty = 0u;
    for (uint8_t j = 0u; j < grp->joined_cap; ++j) {
      if (jents[j].is_empty()) {
        if (empty++ == 0u)
          first_empty = j;
      }
    }
    if (empty > keep_free)
      jents[first_empty].raw =
          static_cast<uint16_t>(0x8000u | (child_slot & 0x7FFFu));
  }

  HS_FLASH_MEMBER uint16_t reserve_steered_block(
      const math::Vector &start_p, uint32_t base_q8, uint32_t serial,
      uint8_t generation, float energy, float root_hue, float speed_scale,
      uint16_t total_nodes, bool can_apical, bool is_relay, ParentLink parent) {
    const uint8_t run_cap = run_node_cap();
    const uint8_t num_runs = static_cast<uint8_t>(std::min<uint16_t>(
        BRANCH_MAX_BLOCK_RUNS,
        static_cast<uint16_t>((total_nodes + run_cap - 1u) / run_cap)));
    const bool is_scan = params.stroke == BranchStroke::SCAN;
    const size_t node_bytes =
        is_scan ? sizeof(BranchScanNode) : sizeof(BranchPlotNode);
    const uint8_t side_join_res =
        is_scan ? std::min<uint8_t>(
                      scan_join_limit,
                      static_cast<uint8_t>(
                          (run_cap + BRANCH_SIDE_SHOOT_HOP_PERIOD - 1u) /
                          BRANCH_SIDE_SHOOT_HOP_PERIOD))
                : 0u;
    const uint8_t end_join_res =
        is_scan ? static_cast<uint8_t>(std::min<int>(
                      scan_join_limit,
                      std::max(side_join_res, scan_sideshoot_reserve) +
                          apical_join_need(can_apical, is_relay)))
                : 0u;
    // The stop test can end a chain one hop short of its reservation; when the
    // last run holds one node, the tip then ends in the run before it.
    const uint8_t apical_runs =
        (num_runs > 1u &&
         total_nodes == static_cast<uint16_t>((num_runs - 1u) * run_cap + 1u))
            ? 2u
            : 1u;
    const auto run_join_res = [&](uint8_t r) HS_HOT_INLINE {
      return r + apical_runs >= num_runs ? end_join_res : side_join_res;
    };
    const size_t scan_hdr_total =
        is_scan ? (static_cast<size_t>(num_runs - apical_runs) *
                       detail::scan_group_bytes(side_join_res) +
                   static_cast<size_t>(apical_runs) *
                       detail::scan_group_bytes(end_join_res))
                : 0u;
    const size_t raw_bytes =
        sizeof(BranchBlockHeader) +
        static_cast<size_t>(num_runs) * sizeof(BranchRunHeader) +
        scan_hdr_total + static_cast<size_t>(total_nodes) * node_bytes;
    const size_t aligned_bytes = (raw_bytes + 3u) & ~size_t(3u);

    if (!ensure_pool_room(aligned_bytes))
      return 0xFFFFu;

    const uint16_t slot = alloc_handle();
    if (slot == 0xFFFFu)
      return 0xFFFFu;

    handles[slot].offset_words = static_cast<uint16_t>(pool_used / 4u);
    uint8_t *blk_ptr = pool_buf + pool_used;
    std::memset(blk_ptr, 0, aligned_bytes);

    auto *blk = reinterpret_cast<BranchBlockHeader *>(blk_ptr);
    init_block_header(*blk, slot, aligned_bytes, num_runs, base_q8, serial,
                      root_hue, BRANCH_BLOCK_STEERED | BRANCH_BLOCK_GROWING,
                      parent);
    blk->end_time = base_q8 + run_life_q8(*blk, generation);

    const uint32_t max_hop_q8 = hop_arc_to_q8(BRANCH_MAX_ARC_STEP, speed_scale);
    const uint8_t t_code = detail::choose_time_unit_code(max_hop_q8);
    const uint8_t e_u8 = quantize_unit_u8(energy);
    auto *runs = reinterpret_cast<BranchRunHeader *>(blk_ptr +
                                                     sizeof(BranchBlockHeader));
    for (uint8_t r = 0u; r < num_runs; ++r) {
      BranchRunHeader &rh = runs[r];
      rh.node_count = (r == 0u) ? 1u : 0u;
      rh.parent_run = (r == 0u) ? 0xFFu : static_cast<uint8_t>(r - 1u);
      rh.parent_node = (r == 0u) ? 0u : static_cast<uint8_t>(run_cap - 1u);
      rh.time_unit_code = t_code;
      rh.start_offset = 0u;
      rh.energy_u8 = e_u8;
      rh.gen_and_flags = static_cast<uint8_t>(
          (generation & (BRANCH_GENERATION_COUNT - 1)) |
          (r == 0u ? BRANCH_RUN_OWNS_FIRST
                   : (BRANCH_RUN_CONTINUATION | BRANCH_RUN_DEAD)));
    }

    const float n0 =
        noise.sample_scalar(start_p, params.noise_scale,
                            loop_offset_at(base_q8), &stats_data.noise_evals);
    const uint8_t n0_u7 = quantize_noise_u7(n0);
    size_t write_off = sizeof(BranchBlockHeader) +
                       static_cast<size_t>(num_runs) * sizeof(BranchRunHeader);
    if (is_scan) {
      // Pre-initialize all reserved continuation group records so run_payload_offset
      // always observes the exact joined_cap layout across every run.
      const float lat = asinf(hs::clamp(start_p.y, -1.0f, 1.0f));
      const uint8_t max_arc_code =
          detail::choose_arc_unit_code(BRANCH_SCAN_SIMPLIFY_MAX_ARC);
      size_t grp_off = write_off;
      for (uint8_t r = 0u; r < num_runs; ++r) {
        const uint8_t jcap = run_join_res(r);
        if (r == 0u) {
          auto *grp =
              reinterpret_cast<BranchScanGroupRecord *>(blk_ptr + write_off);
          grp->phi_min_i16 =
              detail::encode_lat_min_i16(lat - detail::LAT_QUANTUM);
          grp->phi_max_i16 =
              detail::encode_lat_max_i16(lat + detail::LAT_QUANTUM);
          branch_encode_octahedral(start_p, grp->cap_oct_x, grp->cap_oct_y);
          grp->cap_radius_u16 = 0u;
          grp->arc_unit_code = max_arc_code;
          grp->joined_cap = jcap;
          auto *jents = reinterpret_cast<BranchJoinedEntry *>(
              blk_ptr + write_off + sizeof(BranchScanGroupRecord));
          for (uint8_t j = 0u; j < jcap; ++j)
            jents[j].raw = 0xFFFFu;
          write_off += detail::scan_group_bytes(jcap);
          BranchScanNode sn{};
          branch_encode_octahedral(start_p, sn.base.oct_x, sn.base.oct_y);
          sn.base.hop_units = 0u;
          sn.base.noise_and_end = static_cast<uint8_t>(n0_u7 | 0x80u);
          sn.lat_i16 = detail::encode_lat_i16(lat);
          std::memcpy(blk_ptr + write_off, &sn, sizeof(BranchScanNode));
        } else {
          auto *grp =
              reinterpret_cast<BranchScanGroupRecord *>(blk_ptr + grp_off);
          grp->arc_unit_code = max_arc_code;
          grp->joined_cap = jcap;
          auto *jents = reinterpret_cast<BranchJoinedEntry *>(
              blk_ptr + grp_off + sizeof(BranchScanGroupRecord));
          for (uint8_t j = 0u; j < jcap; ++j)
            jents[j].raw = 0xFFFFu;
        }
        grp_off += detail::scan_group_bytes(jcap) +
                   static_cast<size_t>(run_cap) * sizeof(BranchScanNode);
      }
    } else {
      BranchPlotNode pn{};
      branch_encode_octahedral(start_p, pn.oct_x, pn.oct_y);
      pn.hop_units = 0u;
      pn.noise_and_end = static_cast<uint8_t>(n0_u7 | 0x80u);
      std::memcpy(blk_ptr + write_off, &pn, sizeof(BranchPlotNode));
    }

    pool_used += aligned_bytes;
    if (pool_used > stats_data.peak_pool_bytes)
      stats_data.peak_pool_bytes = static_cast<uint32_t>(pool_used);
    return slot;
  }

  HS_FLASH_MEMBER void advance_steered_tips(uint32_t target_q8) {
    for (int i = 0; i < TIP_CAP; ++i) {
      BranchTip &tip = tips[i];
      if (!tip.active() || !tip.growing() || tip.reserved_nodes == 0u)
        continue;

      while (tip.path_time_q8 <= target_q8 && tip.reserved_nodes > 0u) {
        const float rem =
            fmaxf(0.0f, tip.target_split_arc - tip.arc_since_split);
        const float arc =
            fminf(BRANCH_MAX_ARC_STEP, rem > 1e-5f ? rem : BRANCH_MAX_ARC_STEP);
        const uint32_t hop_q8 = hop_arc_to_q8(arc, tip.speed_scale);
        const uint32_t next_q8 = tip.path_time_q8 + hop_q8;

        const bool need_grad =
            params.steering_mode == BranchSteeringMode::ALIGN ||
            params.noise_type == BranchNoiseType::CURL;
        float scalar = 0.0f, fh = 0.0f, fb = 0.0f;
        noise.sample_tangent_field(tip.pos, tip.heading, params.noise_scale,
                                   loop_offset_at(next_q8), need_grad, scalar,
                                   fh, fb, &stats_data.noise_evals);
        float target_turn = params.spiral * 2.5f;
        if (params.steering_mode == BranchSteeringMode::ALIGN) {
          const float mag = hypotf(fh, fb);
          if (mag > 1e-4f)
            target_turn +=
                atan2f(fb / mag, fh / mag) * params.noise_strength * 2.2f;
        } else {
          const float driver = params.noise_type == BranchNoiseType::CURL
                                   ? hs::clamp(fb * 0.55f, -1.5f, 1.5f)
                                   : scalar;
          target_turn += driver * params.noise_strength * 3.4f;
        }
        if (params.tropism != 0.0f) {
          const float by =
              tip.pos.z * tip.heading.x - tip.pos.x * tip.heading.z;
          target_turn += by * params.tropism * 2.4f;
        }

        // Heading smoothing per unit of arc (continuous exponential filter).
        const float filter_rate =
            (1.0f - params.smoothing * 0.92f) / BRANCH_MAX_ARC_STEP;
        const float alpha = 1.0f - expf(-filter_rate * arc);
        tip.ang_vel = tip.ang_vel * (1.0f - alpha) + target_turn * alpha;
        const float turn_angle = tip.ang_vel * arc;
        if (std::fabs(turn_angle) > 1e-7f)
          tip.heading =
              detail::rotate_around_axis(tip.heading, tip.pos, turn_angle);

        math::Vector w = math::cross(tip.pos, tip.heading);
        w = math::dot(w, w) > 1e-14f ? w.normalized()
                                     : math::perpendicular_axis(tip.pos);
        tip.pos = detail::rotate_around_axis(tip.pos, w, arc).normalized();
        const math::Vector nh = detail::rotate_around_axis(tip.heading, w, arc);
        math::Vector th = nh - tip.pos * math::dot(nh, tip.pos);
        tip.heading = math::dot(th, th) > 1e-14f
                          ? th.normalized()
                          : math::perpendicular_axis(tip.pos);

        tip.arc_since_split += arc;
        ++tip.hop_count;
        tip.path_time_q8 = next_q8;

        const uint8_t n_u7 = quantize_noise_u7(scalar);
        const bool appended = append_steered_node(tip, n_u7);

        // Lateral side-shoot once per BRANCH_SIDE_SHOOT_HOP_PERIOD hops.
        const float rem_after = tip.target_split_arc - tip.arc_since_split;
        if (appended && params.fork_depth > 0u && params.midpoint_fork > 0.0f &&
            tip.fork_order < params.fork_depth &&
            (tip.hop_count % BRANCH_SIDE_SHOOT_HOP_PERIOD) ==
                BRANCH_SIDE_SHOOT_HOP_PERIOD - 1u &&
            rem_after > BRANCH_MAX_ARC_STEP * 4.0f) {
          const uint32_t step_key =
              branch_mix_seed(tip.node_seed, tip.hop_count);
          const float chance =
              params.midpoint_fork * (tip.fork_order > 0u ? 0.22f : 0.44f);
          if (branch_seeded_unit(step_key, 12u) < chance) {
            if (growing_chain_count >= params.max_active_tips) {
              ++stats_data.dropped_forks;
            } else {
              const float side =
                  branch_seeded_unit(step_key, 13u) < 0.5f ? -1.0f : 1.0f;
              const float spread =
                  side * params.branch_angle_rad *
                  (0.75f + 0.5f * branch_seeded_unit(step_key, 14u));
              const math::Vector sh =
                  detail::rotate_around_axis(tip.heading, tip.pos, spread)
                      .normalized();
              const float shoot_arc = fmaxf(BRANCH_MAX_ARC_STEP * 3.0f,
                                            rem_after * params.fork_scale);
              seal_steered_tip_last_node(tip);
              const uint8_t p_gen = handles[tip.block_slot].generation;
              const auto *blk = block_at(tip.block_slot);
              const BranchRunHeader &prh = run_header(*blk, tip.run_index);
              const uint8_t p_node = static_cast<uint8_t>(prh.node_count - 1u);
              // The chain can still end in this run: keep its end joins free.
              const uint8_t join_keep =
                  tip.reserved_nodes + prh.node_count <= tip.run_cap + 1
                      ? apical_join_need(tip.can_apical_split(),
                                         tip.is_relay_leader())
                      : 0u;
              launch_chain(
                  tip.pos, sh,
                  {.target_arc = shoot_arc,
                   .base_arc = shoot_arc,
                   .generation = static_cast<uint8_t>(tip.generation + 1u),
                   .fork_order = static_cast<uint8_t>(tip.fork_order + 1u),
                   .energy = tip.energy * 0.68f,
                   .speed_scale = tip.speed_scale * params.speed_scale,
                   .root_hue = tip.root_hue,
                   .node_seed = branch_mix_seed(step_key, 16u),
                   .start_q8 = next_q8,
                   .parent = {.slot = tip.block_slot,
                              .generation = p_gen,
                              .run = tip.run_index,
                              .node = p_node},
                   .parent_join_keep = join_keep,
                   .initial_ang_vel = tip.ang_vel * 0.5f});
            }
          }
        }

        if (tip.arc_since_split + 1e-5f >= tip.target_split_arc ||
            tip.reserved_nodes == 0u) {
          seal_steered_tip_last_node(tip);
          tip.reserved_nodes = 0u;
          uint32_t serial = next_serial++;
          if (tip.block_slot < static_cast<uint16_t>(BLOCK_CAP) &&
              handles[tip.block_slot].state != 0u) {
            auto *fblk = block_at(tip.block_slot);
            fblk->flags =
                static_cast<uint8_t>(fblk->flags & ~BRANCH_BLOCK_GROWING);
            serial = fblk->serial;
          }
          if (!push_event({tip.path_time_q8, serial, static_cast<uint16_t>(i),
                           static_cast<uint8_t>(BranchEventKind::CHAIN_END),
                           0u}))
            free_tip(static_cast<uint16_t>(i));
          break;
        }
      }
    }
  }

  HS_FLASH_MEMBER void seal_steered_tip_last_node(const BranchTip &tip) {
    if (tip.block_slot >= static_cast<uint16_t>(BLOCK_CAP) ||
        handles[tip.block_slot].state == 0u)
      return;
    auto *blk = block_at(tip.block_slot);
    auto *blk_ptr = reinterpret_cast<uint8_t *>(blk);
    if (!blk->is_scan() || tip.run_index < blk->dropped_count ||
        tip.run_index >= blk->run_count)
      return;
    const BranchRunHeader &rh = run_header(*blk, tip.run_index);
    if (rh.node_count == 0u)
      return;
    const size_t base_off = run_payload_offset(*blk, tip.run_index);
    const auto *grp =
        reinterpret_cast<const BranchScanGroupRecord *>(blk_ptr + base_off);
    const size_t node_off =
        base_off + detail::scan_group_bytes(grp->joined_cap) +
        static_cast<size_t>(rh.node_count - 1u) * sizeof(BranchScanNode);
    BranchScanNode sn{};
    std::memcpy(&sn, blk_ptr + node_off, sizeof(BranchScanNode));
    if (!sn.base.member_end()) {
      sn.base.set_member_end(true);
      std::memcpy(blk_ptr + node_off, &sn, sizeof(BranchScanNode));
    }
  }

  HS_FLASH_MEMBER bool append_steered_node(BranchTip &tip, uint8_t noise_u7) {
    if (tip.block_slot >= static_cast<uint16_t>(BLOCK_CAP) ||
        handles[tip.block_slot].state == 0u) {
      tip.reserved_nodes = 0u;
      return false;
    }
    auto *blk = block_at(tip.block_slot);
    auto *blk_ptr = reinterpret_cast<uint8_t *>(blk);
    const uint8_t run_cap = tip.run_cap;
    const bool is_scan = blk->is_scan();
    math::Vector prev_join_p{};
    if (run_header(*blk, tip.run_index).node_count >= run_cap) {
      // Advance into the next pre-reserved continuation run in the same block.
      if (tip.run_index + 1u >= blk->run_count) {
        seal_steered_tip_last_node(tip);
        tip.reserved_nodes = 0u;
        return false;
      }
      seal_steered_tip_last_node(tip);
      const BranchRunHeader &prev_rh = run_header(*blk, tip.run_index);
      const uint32_t prev_end_q8 = run_end_q8(*blk, tip.run_index, prev_rh);
      const uint32_t rel_off =
          prev_end_q8 >= blk->base_time ? (prev_end_q8 - blk->base_time) : 0u;
      if (rel_off > UINT16_MAX) {
        tip.reserved_nodes = 0u;
        tip.flags &= ~(BranchTip::FLAG_CAN_APICAL_SPLIT |
                       BranchTip::FLAG_IS_RELAY_LEADER);
        return false;
      }
      prev_join_p =
          read_plot_node(*blk, tip.run_index,
                         static_cast<uint8_t>(prev_rh.node_count - 1u))
              .pos();

      ++tip.run_index;
      tip.scan_member_start = 0xFFu;
      BranchRunHeader &nrh = mutable_run_header(*blk, tip.run_index);
      nrh.gen_and_flags =
          static_cast<uint8_t>(nrh.gen_and_flags & ~BRANCH_RUN_DEAD);
      nrh.start_offset = static_cast<uint16_t>(rel_off);
      if (is_scan) {
        const size_t nbase = run_payload_offset(*blk, tip.run_index);
        auto *ngrp = reinterpret_cast<BranchScanGroupRecord *>(blk_ptr + nbase);
        const float jlat = asinf(hs::clamp(prev_join_p.y, -1.0f, 1.0f));
        ngrp->phi_min_i16 =
            detail::encode_lat_min_i16(jlat - detail::LAT_QUANTUM);
        ngrp->phi_max_i16 =
            detail::encode_lat_max_i16(jlat + detail::LAT_QUANTUM);
        branch_encode_octahedral(prev_join_p, ngrp->cap_oct_x, ngrp->cap_oct_y);
        ngrp->cap_radius_u16 = 0u;
        ngrp->arc_unit_code =
            detail::choose_arc_unit_code(BRANCH_SCAN_SIMPLIFY_MAX_ARC);
      }
    }

    BranchRunHeader &rh = mutable_run_header(*blk, tip.run_index);
    uint32_t unit = rh.time_unit_q8();
    const uint32_t start_q8 = blk->base_time + rh.start_offset;
    const uint32_t cum = tip.path_time_q8 - start_q8;
    const size_t base_off = run_payload_offset(*blk, tip.run_index);
    const RunNodes nodes = run_nodes(*blk, base_off);
    const size_t node_off = static_cast<size_t>(nodes.base - blk_ptr);
    const size_t node_sz = nodes.stride;
    uint32_t prev_units = hop_units_sum(nodes, rh.node_count);

    uint32_t target_units = (cum + (unit >> 1u)) / unit;
    if (target_units > prev_units + 255u) {
      // A live speed edit can exceed the original run's hop budget.
      const uint32_t delta = cum - prev_units * unit;
      rh.time_unit_code = detail::choose_time_unit_code(delta);
      const uint32_t old_unit = unit;
      unit = rh.time_unit_q8();
      uint32_t elapsed = 0u;
      prev_units = 0u;
      for (uint8_t i = 0; i < rh.node_count; ++i) {
        elapsed += nodes.hop(i) * old_unit;
        const uint32_t rounded = (elapsed + (unit >> 1u)) / unit;
        blk_ptr[node_off + i * node_sz + offsetof(BranchPlotNode, hop_units)] =
            static_cast<uint8_t>(rounded - prev_units);
        prev_units = rounded;
      }
      target_units = (cum + (unit >> 1u)) / unit;
    }
    target_units = std::clamp(target_units, prev_units, prev_units + 255u);
    const uint32_t hop_units = target_units - prev_units;
    const uint32_t decoded_birth = start_q8 + target_units * unit;
    const uint32_t death_q8 = decoded_birth + run_life_q8(*blk, tip.generation);
    if (death_q8 > blk->end_time)
      blk->end_time = death_q8;

    const uint8_t idx = rh.node_count++;
    if (is_scan) {
      auto *grp = reinterpret_cast<BranchScanGroupRecord *>(blk_ptr + base_off);
      float lat_min = detail::decode_lat_i16(grp->phi_min_i16);
      float lat_max = detail::decode_lat_i16(grp->phi_max_i16);
      const float lat = asinf(hs::clamp(tip.pos.y, -1.0f, 1.0f));
      const int16_t lat_i16 = detail::encode_lat_i16(lat);
      if (lat - detail::LAT_QUANTUM < lat_min)
        lat_min = lat - detail::LAT_QUANTUM;
      if (lat + detail::LAT_QUANTUM > lat_max)
        lat_max = lat + detail::LAT_QUANTUM;

      auto load_run_pos_birth = [&](uint8_t n_idx, math::Vector &out_p,
                                    uint32_t &out_b) HS_FLASH_MEMBER {
        if (n_idx == 0xFFu) {
          out_p = prev_join_p;
          if (prev_join_p.x == 0.0f && prev_join_p.y == 0.0f &&
              prev_join_p.z == 0.0f && rh.parent_run != 0xFFu) {
            const BranchRunHeader &prh = run_header(*blk, rh.parent_run);
            out_p = read_plot_node(*blk, rh.parent_run,
                                   static_cast<uint8_t>(prh.node_count - 1u))
                        .pos();
          }
          out_b = start_q8;
          return;
        }
        out_p = nodes.read(n_idx).pos();
        out_b = start_q8 +
                hop_units_sum(nodes, static_cast<uint8_t>(n_idx + 1u)) * unit;
      };

      math::Vector start_p{};
      uint32_t start_birth = start_q8;
      load_run_pos_birth(tip.scan_member_start, start_p, start_birth);
      if (idx > 0u) {
        BranchScanNode prev_sn{};
        std::memcpy(&prev_sn, blk_ptr + node_off + (idx - 1u) * node_sz,
                    sizeof(BranchScanNode));
        if (!prev_sn.base.member_end()) {
          const uint8_t first =
              tip.scan_member_start == 0xFFu
                  ? 0u
                  : static_cast<uint8_t>(tip.scan_member_start + 1u);
          uint32_t units = (start_birth - start_q8) / unit;
          const bool merged = detail::scan_span_within_tol<W>(
              {start_p, start_birth}, {tip.pos, decoded_birth}, first, idx,
              [&](uint8_t index) HS_HOT_INLINE {
                const BranchPlotNode node = nodes.read(index);
                units += node.hop_units;
                return detail::ScanSpanPoint{node.pos(),
                                             start_q8 + units * unit};
              });
          if (!merged) {
            prev_sn.base.set_member_end(true);
            std::memcpy(blk_ptr + node_off + (idx - 1u) * node_sz, &prev_sn,
                        sizeof(BranchScanNode));
            tip.scan_member_start = static_cast<uint8_t>(idx - 1u);
            start_p = prev_sn.base.pos();
          }
        } else {
          tip.scan_member_start = static_cast<uint8_t>(idx - 1u);
          start_p = prev_sn.base.pos();
        }
      }

      const float seg_arc =
          acosf(hs::clamp(math::dot(start_p, tip.pos), -1.0f, 1.0f));
      const detail::ScanMemberFields fields =
          detail::scan_member_fields(start_p, tip.pos, lat_min, lat_max);
      if (fields.turn_flag) {
        lat_min -= detail::LAT_QUANTUM;
        lat_max += detail::LAT_QUANTUM;
      }
      grp->phi_min_i16 = detail::encode_lat_min_i16(lat_min);
      grp->phi_max_i16 = detail::encode_lat_max_i16(lat_max);
      const math::Vector cap_axis =
          branch_decode_octahedral(grp->cap_oct_x, grp->cap_oct_y);
      const float dist =
          acosf(hs::clamp(math::dot(cap_axis, tip.pos), -1.0f, 1.0f));
      const uint16_t dist_u16 = detail::encode_cap_radius_u16(dist, seg_arc);
      if (dist_u16 > grp->cap_radius_u16)
        grp->cap_radius_u16 = dist_u16;
      const float arc_unit = detail::decode_arc_unit(grp->arc_unit_code);
      const bool seal_now = (idx + 1u >= run_cap) || (tip.reserved_nodes <= 1u);
      BranchScanNode sn{};
      branch_encode_octahedral(tip.pos, sn.base.oct_x, sn.base.oct_y);
      sn.base.hop_units = static_cast<uint8_t>(hop_units);
      sn.base.noise_and_end =
          static_cast<uint8_t>(noise_u7 | (seal_now ? 0x80u : 0x00u));
      sn.lat_i16 = lat_i16;
      detail::store_scan_member_fields(sn, fields, seg_arc, arc_unit);
      std::memcpy(blk_ptr + node_off + idx * node_sz, &sn,
                  sizeof(BranchScanNode));
    } else {
      BranchPlotNode pn{};
      branch_encode_octahedral(tip.pos, pn.oct_x, pn.oct_y);
      pn.hop_units = static_cast<uint8_t>(hop_units);
      pn.noise_and_end = static_cast<uint8_t>(noise_u7 | 0x80u);
      std::memcpy(blk_ptr + node_off + idx * node_sz, &pn,
                  sizeof(BranchPlotNode));
    }
    if (tip.reserved_nodes > 0u)
      --tip.reserved_nodes;
    return true;
  }

  HS_FLASH_MEMBER void refresh_counts() {
    uint32_t blks = 0u, runs = 0u, nodes = 0u, scheduled = 0u;
    const BranchBlockHeader *b = first_block();
    while (b) {
      if (b->is_live()) {
        ++blks;
        for (uint8_t r = b->retired_count; r < b->run_count; ++r) {
          const BranchRunHeader &rh = run_header(*b, r);
          if (rh.is_dead())
            continue;
          ++runs;
          nodes += rh.node_count;
          if (!rh.is_continuation() && run_start_q8(*b, rh) > frame_end_ticks)
            ++scheduled;
        }
      }
      b = next_block(b);
    }
    stats_data.active_tips = active_tip_count;
    stats_data.growing_chains = growing_chain_count;
    stats_data.scheduled_chains = scheduled;
    stats_data.live_blocks = blks;
    stats_data.live_runs = runs;
    stats_data.live_nodes = nodes;
    stats_data.pool_bytes = static_cast<uint32_t>(pool_used);
    stats_data.sim_time_sec =
        static_cast<float>(sim_elapsed_frames / static_cast<double>(fps_value));
    stats_data.noise_phase = noise_phase_value;
  }

  BranchingParams params{};
  BranchNoiseField noise;
  float fps_value = 16.0f;
  float noise_phase_value = 0.0f;
  double sim_elapsed_frames = 0.0;

  uint8_t *pool_buf = nullptr;
  size_t pool_used = 0u;
  ArenaVector<BranchHandle> handles;
  ArenaVector<BranchTip> tips;
  ArenaVector<BranchEvent> events;

  uint16_t free_handle_head = 0xFFFFu;
  uint16_t free_tip_head = 0xFFFFu;
  uint32_t event_count = 0u;
  uint32_t now_q8 = 0u;
  uint32_t frame_start_ticks = 0u;
  uint32_t frame_end_ticks = 0u;
  uint32_t next_serial = 1u;
  uint32_t spawn_counter = 0u;
  uint32_t growing_chain_count = 0u;
  uint32_t active_tip_count = 0u;

  bool burst_pending = false;

  uint32_t phase_base_q8 = 0u;
  float phase_at_base = 0.0f;
  float phase_per_q8 = 0.0f;

  uint8_t scan_run_limit = BRANCH_DEFAULT_SCAN_RUN;
  uint8_t scan_join_limit = BRANCH_DEFAULT_SCAN_JOIN_LIMIT;
  uint8_t scan_sideshoot_reserve = BRANCH_DEFAULT_SCAN_SIDESHOOT_RESERVE;

  BranchGrowthStats stats_data{};
};

} // namespace Animation
