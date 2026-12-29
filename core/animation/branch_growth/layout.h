/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/**
 * @file layout.h
 * @brief Branch growth parameters, packed pool records, and planning helpers.
 */

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <optional>

#include "core/math/3dmath.h"
#include "core/math/noise_field.h"
#include "core/math/spherical.h"
#include "core/memory.h"
#include "core/vendor/FastNoiseLite_config.h"
#include "core/vendor/FastNoiseLite.h"

namespace Animation {

/** @brief Lifecycle mode of root spawning and tip grafting. */
enum class BranchGrowthMode : uint8_t {
  CONTINUOUS, ///< Spawn roots continuously up to max_active_tips.
  RELAY,      ///< Graft continuation spans onto finished leader tips.
  BURST,      ///< Spawn a synchronized root wave as the last one fades out.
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
  COUNT,     ///< Number of decay curves.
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
  DEFLECT, ///< Deflect heading or midpoint by scalar / curl driver.
  ALIGN,   ///< Steer toward local field flow direction.
  /// As DEFLECT, with endpoint splits and subdivided spans (displacement, fork
  /// chance and spread) also scaled by field magnitude.
  MODULATED,
};

/** @brief Fragment coloring axis. */
enum class BranchColorMode : uint8_t {
  DEPTH,   ///< Palette lookup by normalized hierarchy depth.
  AGE,     ///< Palette lookup by normalized age.
  NOISE,   ///< Palette lookup by local noise value.
  LINEAGE, ///< Palette lookup by root hue, advanced per generation and wrapped.
};

/** @brief Branch color palette. */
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
      34.0f * math::RADIANS_PER_DEGREE; ///< Spread angle, radians.
  float asymmetry = 0.08f;              ///< Sibling angular skew.
  float spiral = 0.0f;                  ///< Intrinsic curvature.
  float span_arc = 1.55f;               ///< Primary span arc, radians.
  float fork_scale = 0.62f;             ///< Child arc multiplier.
  float speed_scale = 0.82f;            ///< Child speed multiplier.
  float angle_jitter = 0.35f;           ///< Random angle variation.
  float interval_jitter = 0.28f;        ///< Random span variation.
  float termination_chance = 0.1f;      ///< Prune probability.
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
  /// Generation-0 life in seconds, bounded by packed frame capacity.
  float fade_seconds = 1.9f;
  float fork_ttl = 0.56f; ///< Per-generation life scale.
  BranchNoiseType noise_type = BranchNoiseType::RIDGED; ///< Noise basis.
  BranchSteeringMode steering_mode =
      BranchSteeringMode::MODULATED; ///< Field coupling.
  bool animate_noise = true;         ///< Advance noise phase.
  float noise_drift = 0.3f;          ///< Speed factor is 1 + noise_drift.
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

/**
 * @brief Whether growth under these parameters samples the noise gradient.
 * @param params Growth parameters.
 * @return True for aligned steering and for curl noise.
 */
HS_HOT_INLINE inline bool needs_gradient(const BranchingParams &params) {
  return params.steering_mode == BranchSteeringMode::ALIGN ||
         params.noise_type == BranchNoiseType::CURL;
}

/// Fixed-point time shift: 1/256 frame resolution.
inline constexpr uint32_t BRANCH_TIME_SHIFT = 8u;
/// Fixed-point ticks per frame.
inline constexpr uint32_t BRANCH_TIME_SCALE = 1u << BRANCH_TIME_SHIFT;
/// Frames per fixed-point tick.
inline constexpr float BRANCH_FRAMES_PER_TICK =
    1.0f / static_cast<float>(BRANCH_TIME_SCALE);
/// Rebase threshold at half the 32-bit unsigned clock range.
inline constexpr uint32_t BRANCH_REBASE_THRESHOLD = 1u << 31;
/// Amount subtracted from all stored times on rebase.
inline constexpr uint32_t BRANCH_REBASE_STEP = 1u << 30;
/// Fraction of remaining fade time to wait before the next BURST wave.
inline constexpr float BRANCH_BURST_WAIT_FRACTION = 0.92f;
/// Maximum nodes in a Plot run.
inline constexpr uint8_t BRANCH_PLOT_RUN_NODES = 64u;
/// Default maximum nodes in a Scan run.
inline constexpr uint8_t BRANCH_DEFAULT_SCAN_RUN = 16u;
/// Default maximum joined children per Scan group.
inline constexpr uint8_t BRANCH_DEFAULT_SCAN_JOIN_LIMIT = 8u;
/// Default minimum side-shoot join slots in a steered Scan chain's end runs,
/// before the apical slots are added.
inline constexpr uint8_t BRANCH_DEFAULT_SCAN_SIDESHOOT_RESERVE = 1u;
/// Maximum spatial deviation (radians, ~0.25 px at 144 rows) allowed when merging Scan hops.
inline constexpr float BRANCH_SCAN_SIMPLIFY_ARC_TOL =
    0.25f * (math::PI_F / 144.0f);
/// Maximum arc length (radians) for a single simplified Scan member.
inline constexpr float BRANCH_SCAN_SIMPLIFY_MAX_ARC = 0.40f;
/// Absent block or tip slot, including the end of a free list.
inline constexpr uint16_t BRANCH_NO_SLOT = 0xFFFFu;
/// Absent run index within a block.
inline constexpr uint8_t BRANCH_NO_RUN = 0xFFu;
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
/// Leaf arc in radians at or below which subdivision stops.
inline constexpr float BRANCH_MIN_SUBDIV_ARC = 0.05f;
/// Maximum duration of a single hop in seconds.
inline constexpr float BRANCH_MAX_HOP_SECONDS = 16.0f;
/// Maximum pool capacity addressable by 16-bit 4-byte word offsets.
inline constexpr size_t BRANCH_MAX_POOL_BYTES = 262140u;

/**
 * @brief Signed interval between branch timestamps.
 * @param later_q8 End time in ticks.
 * @param earlier_q8 Start time in ticks.
 * @return Elapsed frames, negative for a future start.
 */
HS_HOT_INLINE inline float branch_frames_between(uint32_t later_q8,
                                                 uint32_t earlier_q8) {
  return static_cast<float>(static_cast<int32_t>(later_q8 - earlier_q8)) *
         BRANCH_FRAMES_PER_TICK;
}

/**
 * @brief Converts a run lifetime to frames.
 * @param life_q8 Lifetime in ticks.
 * @return Lifetime in frames.
 */
HS_HOT_INLINE inline float branch_life_frames(uint32_t life_q8) {
  return static_cast<float>(life_q8) * BRANCH_FRAMES_PER_TICK;
}

/**
 * @brief Murmur3-finalizer hash mixing a 32-bit seed and salt.
 * @param seed Base 32-bit seed.
 * @param salt Stream or node salt.
 * @return Avalanche-mixed unsigned 32-bit integer.
 */
HS_FLASH_INLINE inline uint32_t branch_mix_seed(uint32_t seed, uint32_t salt) {
  return math::fmix32(seed ^ (salt * 0x9e3779b9u));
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
 * @param unit Uniform sample in [0, 1).
 * @return Signed jitter in [-1, 1).
 */
constexpr float branch_jitter(float unit) { return unit * 2.0f - 1.0f; }

/**
 * @brief Packs a unit direction onto two signed 16-bit octahedral coordinates.
 * @param v Unit direction vector.
 * @param out_x Receives packed octahedral x.
 * @param out_y Receives packed octahedral y.
 */
HS_FLASH_INLINE inline void branch_encode_octahedral(const math::Vector &v,
                                                     int16_t &out_x,
                                                     int16_t &out_y) {
  float ox, oy;
  math::octahedral_encode(v, ox, oy);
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
  return math::octahedral_decode(static_cast<float>(ix) * INV,
                                 static_cast<float>(iy) * INV);
}

/** @brief Compact 6-byte node stored in Plot runs and at the head of Scan nodes. */
struct BranchPlotNode {
  static constexpr uint8_t MEMBER_END = 0x80u; ///< Scan member-end bit.
  static constexpr uint8_t NOISE_MASK = MEMBER_END - 1u; ///< Packed noise bits.

  int16_t oct_x;     ///< Octahedral x coordinate.
  int16_t oct_y;     ///< Octahedral y coordinate.
  uint8_t hop_units; ///< Cumulative-rounded hop duration in run time units.
  uint8_t
      noise_and_end; ///< Bits 0..6: 7-bit noise; bit 7: Scan member-end flag.

  /** @return Decoded unit position on the sphere. */
  HS_HOT_INLINE math::Vector pos() const {
    return branch_decode_octahedral(oct_x, oct_y);
  }
  /** @return Seven-bit noise value. */
  HS_HOT_INLINE uint8_t noise_u7() const { return noise_and_end & NOISE_MASK; }
  /** @return Noise value normalized to [0, 1]. */
  float noise_unit() const {
    return static_cast<float>(noise_u7()) * (1.0f / 127.0f);
  }
  /** @return Whether this node closes a Scan member. */
  bool member_end() const { return (noise_and_end & MEMBER_END) != 0u; }
  /**
   * @brief Sets the Scan member-end flag without altering noise bits.
   * @param end Whether this node closes a Scan member.
   */
  void set_member_end(bool end) {
    noise_and_end =
        end ? static_cast<uint8_t>(noise_and_end | MEMBER_END) : noise_u7();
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
/** @brief Packed generation bits. */
inline constexpr uint8_t BRANCH_GENERATION_MASK = BRANCH_GENERATION_COUNT - 1;
static_assert((BRANCH_GENERATION_COUNT & BRANCH_GENERATION_MASK) == 0);

/** @brief Run header flags packed into BranchRunHeader::gen_and_flags. */
enum BranchRunFlags : uint8_t {
  BRANCH_RUN_OWNS_FIRST = 0x10u, ///< Run stores its own starting node.
  BRANCH_RUN_CONTINUATION =
      0x20u, ///< Run continues the previous run of a chain.
  /// Refused, cancelled or reserved but unopened runs draw nothing.
  BRANCH_RUN_DEAD = 0x40u,
  BRANCH_RUN_COUNTED = 0x80u, ///< Fork head contributes to the growing count.
};

static_assert(BRANCH_GENERATION_COUNT == BRANCH_RUN_OWNS_FIRST,
              "Branch generation values must fit below the run flag bits");

/** @brief 8-byte header for one consecutive run of up to 64 nodes. */
struct BranchRunHeader {
  /// No parent run within this block.
  static constexpr uint8_t NO_PARENT = BRANCH_NO_RUN;

  uint8_t node_count;     ///< Number of stored nodes in this run.
  uint8_t parent_run;     ///< Parent run index within block, or NO_PARENT.
  uint8_t parent_node;    ///< Node index within parent_run.
  uint8_t time_unit_code; ///< Power-of-two Q8 time unit shift (1 << code).
  uint16_t
      start_offset;  ///< Start time offset from block base_time, in Q8 ticks.
  uint8_t energy_u8; ///< Quantized branch energy in [0, 255].
  uint8_t
      gen_and_flags; ///< Low 4 bits: generation; high 4 bits: BranchRunFlags.

  /** @return Generation depth (0..15). */
  uint8_t generation() const { return gen_and_flags & BRANCH_GENERATION_MASK; }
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
  /** @return Whether the run is refused, cancelled or reserved but unopened. */
  bool is_dead() const { return (gen_and_flags & BRANCH_RUN_DEAD) != 0u; }
  /** @return Fixed-point Q8 time unit for hop counts in this run. */
  uint32_t time_unit_q8() const { return 1u << time_unit_code; }
};
static_assert(sizeof(BranchRunHeader) == 8);

/** @brief 12-byte Scan group bounding record stored ahead of a Scan run's nodes. */
struct BranchScanGroupRecord {
  int16_t lat_min_i16; ///< Minimum latitude band bound.
  int16_t lat_max_i16; ///< Maximum latitude band bound.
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
  static constexpr uint16_t EMPTY = 0xFFFFu;             ///< No joined child.
  static constexpr uint16_t BLOCK_BIT = 0x8000u;         ///< Child block tag.
  static constexpr uint16_t INDEX_MASK = BLOCK_BIT - 1u; ///< Child index bits.

  uint16_t raw = EMPTY; ///< Untagged run index or tagged block slot.

  /**
   * @brief Encodes a child block reference.
   * @param slot Child block slot in [0, 32766].
   * @return Tagged block slot.
   */
  static constexpr BranchJoinedEntry block_slot(uint16_t slot) {
    return {static_cast<uint16_t>(BLOCK_BIT | (slot & INDEX_MASK))};
  }
  /** @return True when this entry names no child. */
  bool is_empty() const { return raw == EMPTY; }
  /** @return True when this entry references a child block slot. */
  bool is_block_slot() const { return !is_empty() && (raw & BLOCK_BIT) != 0u; }
  /** @return In-block run index or child block slot depending on is_block_slot(). */
  uint16_t index() const { return raw & INDEX_MASK; }
};
static_assert(sizeof(BranchJoinedEntry) == 2);

namespace detail {

/**
 * @param bytes Unpadded block size.
 * @return Size in bytes rounded up to a pool word.
 */
HS_HOT_INLINE constexpr size_t align_pool_bytes(size_t bytes) {
  return (bytes + 3u) & ~size_t(3u);
}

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
static_assert(static_cast<uint8_t>(BranchFadeCurve::COUNT) <=
                  BRANCH_BLOCK_CURVE_MASK + 1u,
              "Branch fade curves must fit their two-bit field");

/** @brief 28-byte block header stored contiguously in the pool. */
struct BranchBlockHeader {
  uint16_t slot;         ///< Handle table slot index.
  uint16_t size_words;   ///< Total block size in 4-byte words.
  uint8_t run_count;     ///< Total runs written into this block.
  uint8_t retired_count; ///< Retired prefix count of runs.
  uint8_t
      dropped_count; ///< Compaction-dropped runs (runs[i] at i - dropped_count).
  uint8_t flags;     ///< Fade curve plus steered, Scan and growing flags.
  uint32_t serial;   ///< Total-order creation serial.
  uint32_t base_time;          ///< Block time origin in Q8 ticks.
  uint16_t life0_16;           ///< Generation-0 lifetime in 1/16 frame units.
  uint8_t fork_ttl_u8;         ///< Per-generation life multiplier in [0, 255].
  uint8_t root_hue_u8;         ///< Root lineage hue in [0, 255].
  uint8_t depth_norm_scale_u8; ///< Total hierarchy divisor >= 1.
  uint8_t parent_gen;          ///< Parent handle slot generation at link time.
  uint16_t parent_slot;        ///< Parent block slot, or BRANCH_NO_SLOT.
  uint8_t parent_run;          ///< Parent run index within parent block.
  uint8_t parent_node;         ///< Parent node index within parent run.
  uint16_t reserved;           ///< Padding to 28 bytes.

  /** @return Whether the block has a live pool slot and unretired runs. */
  bool is_live() const {
    return slot != BRANCH_NO_SLOT && retired_count < run_count;
  }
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
  /** @brief Normalizes branch depth against the block's hierarchy.
   * @param generation Run generation.
   * @return Depth in [0, 1]. */
  HS_HOT_INLINE float depth_norm(uint8_t generation) const {
    return fminf(1.0f, static_cast<float>(generation) /
                           static_cast<float>(depth_norm_scale_u8));
  }
};
static_assert(sizeof(BranchBlockHeader) == 28);

/** @brief Handle table entry mapping a block slot to its pool word offset. */
struct BranchHandle {
  uint16_t offset_words =
      BRANCH_NO_SLOT;      ///< Pool offset in 4-byte words (or free-list link).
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
  uint16_t block_slot = BRANCH_NO_SLOT; ///< Active block slot.
  uint16_t reserved_nodes =
      0u; ///< Steered nodes remaining in active block reservation.
  uint16_t hop_count = 0u; ///< Steered hops written in this chain.
  uint16_t relay_gen = 0u; ///< Relay graft count.
  uint8_t run_index = 0u;  ///< Active run index in block.
  uint8_t generation = 0u; ///< Chain generation depth.
  uint8_t fork_order = 0u; ///< Side-shoot order (0 for main/apical).
  uint8_t flags = 0u;      ///< Active/apical/relay/growing flags.

  uint8_t scan_member_start =
      PARENT_JOIN;      ///< Starting node of the open Scan member.
  uint8_t run_cap = 0u; ///< Nodes per run in the steered block reservation.

  /// Open Scan member starts at the parent join.
  static constexpr uint8_t PARENT_JOIN = 0xFFu;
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
  CHAIN_END,     ///< A chain finishes growing.
  FORK_START,    ///< A scheduled midpoint fork starts growing.
  FORK_END,      ///< A midpoint fork finishes growing.
  SIM_SPAWN,     ///< Continuous periodic root spawn.
  BURST_RESPAWN, ///< Burst wave respawn after cooldown.
};

/** @brief 12-byte event entry in the simulation priority heap. */
struct BranchEvent {
  uint32_t time_q8 = 0u; ///< Scheduled event time in Q8 ticks.
  uint32_t serial = 0u;  ///< Creating chain/block serial for total order.
  /// Block or tip slot, or root count for a staggered BURST_RESPAWN.
  uint16_t block_slot = BRANCH_NO_SLOT;
  BranchEventKind kind =
      BranchEventKind::CHAIN_END; ///< Ordering at equal times.
  /// Child/run ordinal, one-based BURST_RESPAWN root index
  /// or nonzero for a one-shot SIM_SPAWN.
  uint8_t ordinal = 0u;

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
  uint32_t active_tips = 0; ///< Live tip records.
  /// Chains currently growing (start <= t < end), including a steered shoot
  /// from the moment its tip is allocated.
  uint32_t growing_chains = 0;
  /// Planned chains scheduled ahead (t < start).
  uint32_t scheduled_chains = 0;
  uint32_t live_blocks = 0;     ///< Live blocks in pool.
  uint32_t live_runs = 0;       ///< Live non-retired runs.
  uint32_t live_nodes = 0;      ///< Nodes in live runs.
  uint32_t pool_bytes = 0;      ///< Bytes currently used at pool tail.
  uint32_t peak_pool_bytes = 0; ///< High-water mark of pool bytes.
  /// Spawns lost to the active-tip limit, a full table, event heap or pool,
  /// or a block with no initial edge.
  uint32_t dropped_spawns = 0;
  /// Forks lost to capacity, start-offset overflow or an empty build.
  uint32_t dropped_forks = 0;
  uint32_t dropped_events = 0; ///< Event pushes rejected by the heap.
  uint32_t compactions = 0;    ///< Number of pool compactions run.
  uint32_t noise_evals = 0;    ///< FastNoiseLite calls including domain warps.
  uint32_t max_generation = 0; ///< Highest generation reached since regrow.
  float sim_time_sec = 0.0f;   ///< Elapsed simulation seconds (non-wrapped).
  float noise_phase = 0.0f;    ///< Wrapped noise loop phase in [0, 1).
};

/**
 * @brief OpenSimplex2 scalar and domain-warp noise for branch steering.
 * @details The scalar generator samples lattice coordinates at frequency 1.0.
 * A separate single-octave generator supplies the domain warp.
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
   * @return Noise value in [-1, 1], or 0 for NONE.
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
   * @param need_gradient Whether to sample the flow outputs, as
   * needs_gradient() decides.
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
  return math::rotate_about_axis(v, axis, c, s);
}

/**
 * @param a First unit vector.
 * @param b Second unit vector.
 * @return Shorter great-circle arc in radians.
 */
HS_HOT_INLINE inline float unit_arc(const math::Vector &a,
                                    const math::Vector &b) {
  const float cosine = math::dot(a, b);
  // Keep the seeded planner's rounding for ordinary arcs. Near coincidence
  // the dot product loses the angle, so measure the chord instead.
  if (cosine > 0.999998f)
    return math::geodesic_angle(a, b);
  return acosf(fmaxf(cosine, -1.0f));
}

/**
 * @brief Interpolates along a great-circle arc between unit vectors.
 * @param p Arc start.
 * @param q Arc end.
 * @param theta Precomputed arc length in radians.
 * @param u Fraction of the arc in [0, 1].
 * @return Interpolated unit vector.
 */
HS_HOT_FLASH_MEMBER inline math::Vector
slerp_unit(const math::Vector &p, const math::Vector &q, float theta, float u) {
  if (theta < 1e-5f)
    return p;
  const float sin_theta = sinf(theta);
  if (theta > math::PI_F - 1e-4f) {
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

/** @brief Placement of a root on the unit sphere. */
struct RootGeometry {
  math::Vector pos;                      ///< Unit position.
  math::Vector heading;                  ///< Unit tangent heading.
  std::optional<math::Vector> fixed_end; ///< Endpoint of a fixed span.
};

/**
 * @brief Places a root on the unit sphere.
 * @param params Root layout and steering parameters.
 * @param index Zero-based root index.
 * @param total Number of roots in the wave.
 * @param node_seed Seed for placement and heading jitter.
 * @return Root placement, with an endpoint when the layout fixes the span.
 */
HS_FLASH_MEMBER inline RootGeometry
create_root_geometry(const BranchingParams &params, uint8_t index,
                     uint8_t total, uint32_t node_seed) {
  RootGeometry root;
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
    root.pos = math::Vector(cl * cosf(a0), sl, cl * sinf(a0));
    root.fixed_end = math::Vector(cl * cosf(a1), sl, cl * sinf(a1));
    root.heading = sphere_tangent_toward(root.pos, *root.fixed_end);
    return root;
  }
  if (params.root_layout == BranchRootLayout::CAGE) {
    const auto &edge = OCT_EDGES[index % 12u];
    root.pos = edge[0];
    root.fixed_end = edge[1];
    root.heading = sphere_tangent_toward(root.pos, *root.fixed_end);
    return root;
  }

  const float tot = static_cast<float>(total > 0u ? total : 1u);
  switch (params.root_layout) {
  case BranchRootLayout::SINGLE: {
    root.pos = math::Vector(0.0f, 1.0f, 0.0f);
    const float az = (static_cast<float>(index) / tot) * math::TWO_PI_F +
                     (u0 - 0.5f) * params.angle_jitter * 0.35f;
    root.heading = math::Vector(cosf(az), 0.0f, sinf(az));
    break;
  }
  case BranchRootLayout::BIPOLAR: {
    const bool north = (index % 2u) == 0u;
    root.pos = math::Vector(0.0f, north ? 1.0f : -1.0f, 0.0f);
    const uint8_t half = static_cast<uint8_t>((total + 1u) / 2u);
    const float hf = static_cast<float>(half > 0u ? half : 1u);
    const float slot = static_cast<float>(index / 2u);
    const float az = (slot / hf) * math::TWO_PI_F +
                     (north ? 0.0f : math::PI_F / hf) + (u0 - 0.5f) * 0.25f;
    root.heading = math::Vector(cosf(az), 0.0f, sinf(az));
    break;
  }
  case BranchRootLayout::EQUATOR: {
    const float az = (static_cast<float>(index) / tot) * math::TWO_PI_F;
    root.pos = math::Vector(cosf(az), 0.0f, sinf(az));
    const float tilt =
        ((index % 2u) == 0u ? 1.0f : -1.0f) * (0.95f + (u0 - 0.5f) * 0.35f);
    const float tx = -sinf(az);
    const float tz = cosf(az);
    root.heading = math::Vector(cosf(tilt) * tx, sinf(tilt), cosf(tilt) * tz);
    break;
  }
  case BranchRootLayout::SYMMETRIC: {
    const uint8_t hubs = std::clamp<uint8_t>(total, 2u, 16u);
    const uint8_t hi = index % hubs;
    root.pos = math::fib_spiral(hubs, 0.5f, hi);
    root.pos.z = -root.pos.z; // Hubs advance toward +z.
    const math::Vector e1 = math::perpendicular_axis(root.pos);
    const math::Vector e2 = math::cross(root.pos, e1);
    const float az = u0 * math::TWO_PI_F;
    root.heading = (e1 * cosf(az) + e2 * sinf(az)).normalized();
    break;
  }
  case BranchRootLayout::SCATTER:
  default: {
    const float z = 1.0f - 2.0f * u0;
    const float r = sqrtf(fmaxf(0.0f, 1.0f - z * z));
    const float phi = u1 * math::TWO_PI_F;
    root.pos = math::Vector(r * cosf(phi), z, r * sinf(phi));
    const math::Vector e1 = math::perpendicular_axis(root.pos);
    const math::Vector e2 = math::cross(root.pos, e1);
    const float az = u2 * math::TWO_PI_F;
    root.heading = (e1 * cosf(az) + e2 * sinf(az)).normalized();
    break;
  }
  }
  return root;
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
 * @param v Unit direction.
 * @return Latitude in radians.
 */
HS_HOT_INLINE inline float unit_latitude(const math::Vector &v) {
  return asinf(hs::clamp(v.y, -1.0f, 1.0f));
}

/**
 * @param lat_rad Latitude in radians.
 * @return Clamped latitude in signed 16-bit units before rounding.
 */
HS_HOT_INLINE inline float scale_lat_i16(float lat_rad) {
  constexpr float INV_HALF_PI = 2.0f / math::PI_F;
  return hs::clamp(lat_rad * INV_HALF_PI, -1.0f, 1.0f) * 32767.0f;
}

/**
 * @param lat_rad Latitude in radians.
 * @return Signed 16-bit encoding over [-pi/2, pi/2].
 */
HS_HOT_INLINE inline int16_t encode_lat_i16(float lat_rad) {
  return static_cast<int16_t>(lroundf(scale_lat_i16(lat_rad)));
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
  return static_cast<int16_t>(floorf(scale_lat_i16(lat_rad)));
}

/**
 * @param lat_rad Latitude in radians.
 * @return Signed 16-bit encoding over [-pi/2, pi/2] rounded up (conservative ceil).
 */
HS_HOT_INLINE inline int16_t encode_lat_max_i16(float lat_rad) {
  return static_cast<int16_t>(ceilf(scale_lat_i16(lat_rad)));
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
  const math::Vector mid = math::normalized_or(start + end, end);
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
  const float full_arc = unit_arc(start.pos, end.pos);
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
    // The absolute normal projection is the sine of cross-track distance.
    if (fabsf(math::dot(point.pos, nu)) > sinf(BRANCH_SCAN_SIMPLIFY_ARC_TOL))
      return false;
    const float arc = unit_arc(start.pos, point.pos);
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
 * @param ticks Elapsed ticks.
 * @param unit Ticks per run time unit.
 * @return Nearest whole number of units, with ties rounded up.
 */
HS_HOT_INLINE inline uint32_t round_to_units(uint32_t ticks, uint32_t unit) {
  return (ticks + (unit >> 1u)) / unit;
}

/**
 * @brief Quantizes a run's cumulative birth times into byte-sized deltas.
 * @param births_q8 Absolute node birth times in Q8 ticks.
 * @param first_node Index of the run's first node.
 * @param node_count Number of nodes in the run.
 * @param start_q8 Absolute start time in Q8 ticks.
 * @param owns_first Whether the first node starts at time zero relative to the run.
 * @param out_hops Encoded time deltas in run order.
 * @param out_time_code Power-of-two exponent of the time unit.
 */
HS_FLASH_MEMBER inline void
encode_run_hops(const uint32_t *births_q8, uint16_t first_node,
                uint8_t node_count, uint32_t start_q8, bool owns_first,
                uint8_t *out_hops, uint8_t &out_time_code) {
  uint32_t max_hop = 0u;
  uint32_t prev = start_q8;
  for (uint8_t i = 0; i < node_count; ++i) {
    const uint32_t b = births_q8[first_node + i];
    const uint32_t dt = b > prev ? (b - prev) : 0u;
    if (dt > max_hop)
      max_hop = dt;
    prev = b;
  }
  out_time_code = choose_time_unit_code(max_hop);
  const uint32_t unit = 1u << out_time_code;
  uint32_t stored_units = 0u;
  for (uint8_t i = 0; i < node_count; ++i) {
    if (owns_first && i == 0u) {
      out_hops[0] = 0u;
      continue;
    }
    const uint32_t cum = births_q8[first_node + i] - start_q8;
    uint32_t total_units = round_to_units(cum, unit);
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
 * @brief Opens a steered Scan group whose bounds hold only its origin.
 * @param grp Group record to seed; `joined_cap` and joined entries are untouched.
 * @param origin Unit position of the group's first node.
 */
HS_FLASH_MEMBER inline void seed_scan_group(BranchScanGroupRecord &grp,
                                            const math::Vector &origin) {
  const float lat = unit_latitude(origin);
  grp.lat_min_i16 = encode_lat_min_i16(lat - LAT_QUANTUM);
  grp.lat_max_i16 = encode_lat_max_i16(lat + LAT_QUANTUM);
  branch_encode_octahedral(origin, grp.cap_oct_x, grp.cap_oct_y);
  grp.cap_radius_u16 = 0u;
  grp.arc_unit_code = choose_arc_unit_code(BRANCH_SCAN_SIMPLIFY_MAX_ARC);
}

/**
 * @brief Stops at the requested depth or the first depth with an estimated
 *        leaf arc at or below `BRANCH_MIN_SUBDIV_ARC`, whichever comes first.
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
  const bool koch = mode == BranchMidpointMode::KOCH;
  const bool flowsnake = mode == BranchMidpointMode::FLOWSNAKE;
  out_max = requested;
  out_base = koch ? 4u : flowsnake ? 3u : 2u;
  if (out_max == 0u)
    return;
  const float shrink = koch ? 3.0f : flowsnake ? 2.65f : 2.0f;
  float leaf_arc = span_arc;
  uint8_t levels = 0u;
  while (levels < out_max && leaf_arc > BRANCH_MIN_SUBDIV_ARC) {
    leaf_arc /= shrink;
    ++levels;
  }
  out_max = levels;
}

/// Scratch layout for one plan build.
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
    uint8_t parent_run;  ///< Parent index or BranchRunHeader::NO_PARENT.
    uint8_t parent_node; ///< Node index within the parent run.
    uint8_t energy_u8;   ///< Energy in [0, 1] encoded as [0, 255].
    uint8_t gen_flags;   ///< Generation in the low nibble, run flags above.
  };
  static_assert(sizeof(RunDesc) == 16);

  /// Deferred midpoint fork with its attachment and growth parameters.
  struct QueuedFork {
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
  static_assert(sizeof(QueuedFork) == 24);

  // SOA node storage (9 bytes/node).
  uint32_t node_birth_q8[MAX_NODES]; ///< Absolute node birth times in Q8 ticks.
  int16_t node_oct[MAX_NODES * 2];   ///< Interleaved octahedral x and y.
  uint8_t
      node_noise_and_end[MAX_NODES]; ///< Seven-bit noise and member-end flag.

  RunDesc runs[MAX_RUNS];             ///< Run records in build order.
  QueuedFork forks[MAX_FORKS];        ///< Pending forks in queue order.
  uint8_t run_order[MAX_RUNS];        ///< Kept run indices in expiry order.
  uint8_t old_to_new[MAX_RUNS];       ///< Packed index or BRANCH_NO_RUN.
  uint8_t chain_fork_order[MAX_RUNS]; ///< Nesting level used for run pruning.

  /**
   * @brief Stores a packed node in the plan.
   * @param index Absolute scratch node index.
   * @param birth_q8 Absolute birth time in Q8 ticks.
   * @param oct_x Octahedral x coordinate.
   * @param oct_y Octahedral y coordinate.
   * @param noise_and_end Packed noise and member-end flag.
   */
  HS_FLASH_INLINE void store_node(uint16_t index, uint32_t birth_q8,
                                  int16_t oct_x, int16_t oct_y,
                                  uint8_t noise_and_end) {
    node_birth_q8[index] = birth_q8;
    node_oct[index * 2u] = oct_x;
    node_oct[index * 2u + 1u] = oct_y;
    node_noise_and_end[index] = noise_and_end;
  }

  /**
   * @brief Reads a plan node position.
   * @param index Absolute scratch node index.
   * @return Decoded unit position on the sphere.
   */
  HS_FLASH_INLINE math::Vector node_pos(uint16_t index) const {
    return branch_decode_octahedral(node_oct[index * 2u],
                                    node_oct[index * 2u + 1u]);
  }
};

static_assert(sizeof(PlanBuildScratch) <= DEFAULT_SCRATCH_A_SIZE,
              "PlanBuildScratch must fit inside the default scratch arena A");

/// Iterative span/fork task frame kept in scratch_arena_b instead of recursion.
struct MidpointTask {
  static constexpr uint8_t KIND_SUBDIVIDE = 0u;  ///< Subdivide this span.
  static constexpr uint8_t KIND_QUEUE_FORK = 1u; ///< Queue midpoint forks.
  math::Vector a;                ///< Span start, or the fork pivot.
  math::Vector b;                ///< Span end.
  uint32_t seed = 0u;            ///< Deterministic subdivision seed.
  float delta = 0.0f;            ///< Signed midpoint displacement in radians.
  float local_mag = 0.0f;        ///< Midpoint noise magnitude in [0, 1].
  uint8_t kind = KIND_SUBDIVIDE; ///< Pending span operation.
  uint8_t level = 0u;            ///< Subdivision depth, zero at the root.
  int8_t chirality = 1;          ///< Signed turn direction.
};

} // namespace detail

} // namespace Animation
