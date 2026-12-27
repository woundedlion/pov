/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */

/**
 * @file branch_growth_bindings.h
 * @brief Embind bridge exposing a standalone Animation::BranchGrowth session.
 */
#pragma once

#include "targets/wasm/ts_types.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <emscripten/bind.h>
#include <emscripten/val.h>
#include <limits>
#include <memory>
#include <string>
#include <string_view>
#include <vector>

#include "targets/wasm/branch_growth_sim.h"
#include "core/control/params.h"
#include "core/memory.h"
#include "targets/wasm/payload_clone.h"
#include "targets/wasm/payload_decode_guard.h"
#include "targets/wasm/wasm_predicates.h"

namespace wasm_branch {

/**
 * @brief Reads a floating-point parameter from JavaScript.
 * @param obj JavaScript parameter object.
 * @param key Property name.
 * @param fallback Value when the property is not a finite number.
 * @return Finite property value or the fallback.
 */
inline float read_float_field(const emscripten::val &obj, const char *key,
                              float fallback) {
  const emscripten::val v = obj[key];
  if (!v.isNumber())
    return fallback;
  const float f = v.as<float>();
  return std::isfinite(f) ? f : fallback;
}

/**
 * @brief Reads an unsigned parameter without narrowing overflow.
 * @tparam UInt Destination integer type.
 * @param obj JavaScript parameter object.
 * @param key Property name.
 * @param fallback Value when the property cannot be represented as an int.
 * @return Truncated property value clamped to the destination range, or the fallback.
 */
template <typename UInt>
inline UInt read_bounded_uint_field(const emscripten::val &obj, const char *key,
                                    UInt fallback) {
  const emscripten::val v = obj[key];
  if (!v.isNumber())
    return fallback;
  const double d = std::trunc(v.as<double>());
  if (!std::isfinite(d) || d < std::numeric_limits<int>::min() ||
      d > std::numeric_limits<int>::max())
    return fallback;
  return static_cast<UInt>(std::clamp(
      d, 0.0, static_cast<double>(std::numeric_limits<UInt>::max())));
}

/**
 * @brief Reads an unsigned 32-bit parameter from JavaScript.
 * @param obj JavaScript parameter object.
 * @param key Property name.
 * @param fallback Value when the property is not a finite nonnegative number.
 * @return Truncated property value capped at the unsigned 32-bit maximum,
 * or the fallback.
 */
inline uint32_t read_u32_field(const emscripten::val &obj, const char *key,
                               uint32_t fallback) {
  const emscripten::val v = obj[key];
  if (!v.isNumber())
    return fallback;
  const double d = v.as<double>();
  if (!std::isfinite(d) || d < 0.0)
    return fallback;
  return static_cast<uint32_t>(std::fmin(d, 4294967295.0));
}

/**
 * @brief Reads a boolean parameter from JavaScript.
 * @param obj JavaScript parameter object.
 * @param key Property name.
 * @param fallback Value when the property is not a boolean.
 * @return Boolean property or the fallback.
 */
inline bool read_bool_field(const emscripten::val &obj, const char *key,
                            bool fallback) {
  const emscripten::val v = obj[key];
  if (!hs_wasm::is_js_boolean(v))
    return fallback;
  return v.as<bool>();
}

/**
 * @brief Reads a string parameter from JavaScript.
 * @param obj JavaScript parameter object.
 * @param key Property name.
 * @return String property or an empty string.
 */
inline std::string read_str_field(const emscripten::val &obj, const char *key) {
  const emscripten::val v = obj[key];
  if (!v.isString())
    return {};
  return v.as<std::string>();
}

/**
 * @brief One workbench name of an engine enumerator.
 * @tparam E Engine enum.
 */
template <typename E> struct NamedValue {
  std::string_view name; ///< Case-sensitive workbench name.
  E value;               ///< Enumerator it selects.
};

/** @brief Workbench growth mode names. */
inline constexpr NamedValue<Animation::BranchGrowthMode> GROWTH_MODES[] = {
    {"continuous", Animation::BranchGrowthMode::CONTINUOUS},
    {"relay", Animation::BranchGrowthMode::RELAY},
    {"burst", Animation::BranchGrowthMode::BURST}};

/** @brief Workbench root layout names. */
inline constexpr NamedValue<Animation::BranchRootLayout> ROOT_LAYOUTS[] = {
    {"scatter", Animation::BranchRootLayout::SCATTER},
    {"single", Animation::BranchRootLayout::SINGLE},
    {"bipolar", Animation::BranchRootLayout::BIPOLAR},
    {"equator", Animation::BranchRootLayout::EQUATOR},
    {"symmetric", Animation::BranchRootLayout::SYMMETRIC},
    {"loop", Animation::BranchRootLayout::LOOP},
    {"cage", Animation::BranchRootLayout::CAGE}};

/** @brief Workbench midpoint mode names. */
inline constexpr NamedValue<Animation::BranchMidpointMode> MIDPOINT_MODES[] = {
    {"lightning", Animation::BranchMidpointMode::LIGHTNING},
    {"dragon", Animation::BranchMidpointMode::DRAGON},
    {"levy", Animation::BranchMidpointMode::LEVY},
    {"koch", Animation::BranchMidpointMode::KOCH},
    {"flowsnake", Animation::BranchMidpointMode::FLOWSNAKE}};

/** @brief Workbench fade curve names. */
inline constexpr NamedValue<Animation::BranchFadeCurve> FADE_CURVES[] = {
    {"smooth", Animation::BranchFadeCurve::SMOOTH},
    {"linear", Animation::BranchFadeCurve::LINEAR},
    {"afterglow", Animation::BranchFadeCurve::AFTERGLOW},
    {"crisp", Animation::BranchFadeCurve::CRISP}};

/** @brief Workbench noise type names. */
inline constexpr NamedValue<Animation::BranchNoiseType> NOISE_TYPES[] = {
    {"none", Animation::BranchNoiseType::NONE},
    {"simplex", Animation::BranchNoiseType::SIMPLEX},
    {"curl", Animation::BranchNoiseType::CURL},
    {"ridged", Animation::BranchNoiseType::RIDGED},
    {"warped", Animation::BranchNoiseType::WARPED}};

/** @brief Workbench steering mode names. */
inline constexpr NamedValue<Animation::BranchSteeringMode> STEERING_MODES[] = {
    {"deflect", Animation::BranchSteeringMode::DEFLECT},
    {"align", Animation::BranchSteeringMode::ALIGN},
    {"modulated", Animation::BranchSteeringMode::MODULATED}};

/** @brief Workbench color mode names. */
inline constexpr NamedValue<Animation::BranchColorMode> COLOR_MODES[] = {
    {"depth", Animation::BranchColorMode::DEPTH},
    {"age", Animation::BranchColorMode::AGE},
    {"noise", Animation::BranchColorMode::NOISE},
    {"lineage", Animation::BranchColorMode::LINEAGE}};

/** @brief Workbench palette names. */
inline constexpr NamedValue<Animation::BranchPalette> PALETTES[] = {
    {"bioluminescent", Animation::BranchPalette::BIOLUMINESCENT},
    {"plasma", Animation::BranchPalette::PLASMA},
    {"ember", Animation::BranchPalette::EMBER},
    {"coral", Animation::BranchPalette::CORAL},
    {"glacier", Animation::BranchPalette::GLACIER},
    {"lichen", Animation::BranchPalette::LICHEN}};

/** @brief Workbench stroke names. */
inline constexpr NamedValue<Animation::BranchStroke> STROKES[] = {
    {"scan", Animation::BranchStroke::SCAN},
    {"plot", Animation::BranchStroke::PLOT}};

/**
 * @brief Maps a workbench name to its engine enumerator.
 * @tparam E Engine enum.
 * @tparam N Table length.
 * @param s Case-sensitive name.
 * @param names Names to search.
 * @param fallback Value for an unrecognized name.
 * @return Matching enumerator or the fallback.
 */
template <typename E, size_t N>
E parse_name(const std::string &s, const NamedValue<E> (&names)[N],
             E fallback) {
  for (const auto &entry : names)
    if (s == entry.name)
      return entry.value;
  return fallback;
}

/**
 * @brief Decodes workbench parameters into engine units and ranges.
 * @param js JavaScript parameters, or undefined or null for engine defaults.
 * @return Decoded engine parameters.
 */
inline Animation::BranchingParams decode_params(const emscripten::val &js) {
  Animation::BranchingParams p{};
  if (js.isUndefined() || js.isNull())
    return p;

  p.growth_mode =
      parse_name(read_str_field(js, "growthMode"), GROWTH_MODES, p.growth_mode);
  p.root_layout =
      parse_name(read_str_field(js, "rootLayout"), ROOT_LAYOUTS, p.root_layout);
  p.seeds = read_bounded_uint_field(js, "rootCount", p.seeds);
  p.max_depth = read_bounded_uint_field(js, "maxDepth", p.max_depth);
  p.branches = read_bounded_uint_field(js, "childCount", p.branches);
  p.branch_angle_rad =
      read_float_field(js, "branchAngle",
                       p.branch_angle_rad * (180.0f / math::PI_F)) *
      math::RADIANS_PER_DEGREE;
  p.asymmetry = read_float_field(js, "branchAsymmetry", p.asymmetry);
  p.spiral = read_float_field(js, "spiral", p.spiral);
  p.span_arc = read_float_field(js, "splitInterval", p.span_arc);
  p.fork_scale = read_float_field(js, "lengthDecay", p.fork_scale);
  p.speed_scale = read_float_field(js, "speedDecay", p.speed_scale);
  p.angle_jitter = read_float_field(js, "angleJitter", p.angle_jitter);
  p.interval_jitter = read_float_field(js, "intervalJitter", p.interval_jitter);
  p.termination_chance =
      read_float_field(js, "terminationChance", p.termination_chance);
  p.midpoint_mode = parse_name(read_str_field(js, "midpointMode"),
                               MIDPOINT_MODES, p.midpoint_mode);
  p.subdivisions = read_bounded_uint_field(js, "subdivisions", p.subdivisions);
  p.fork_depth = read_bounded_uint_field(js, "forkDepth", p.fork_depth);
  p.jaggedness = read_float_field(js, "jaggedness", p.jaggedness);
  p.roughness = read_float_field(js, "roughness", p.roughness);
  p.midpoint_fork = read_float_field(js, "midpointForkChance", p.midpoint_fork);
  p.midpoint_bias = read_float_field(js, "midpointBias", p.midpoint_bias);
  p.leader_bias = read_float_field(js, "lateralChance", p.leader_bias);
  p.tropism = read_float_field(js, "tropism", p.tropism);
  p.growth_speed = read_float_field(js, "growthSpeed", p.growth_speed);
  p.spawn_rate = read_float_field(js, "spawnRate", p.spawn_rate);
  p.max_active_tips =
      read_bounded_uint_field(js, "maxActiveTips", p.max_active_tips);
  p.fade_curve =
      parse_name(read_str_field(js, "fadeCurve"), FADE_CURVES, p.fade_curve);
  p.fade_seconds = read_float_field(js, "fadeDuration", p.fade_seconds);
  p.fork_ttl = read_float_field(js, "depthFadeScale", p.fork_ttl);
  p.noise_type =
      parse_name(read_str_field(js, "noiseType"), NOISE_TYPES, p.noise_type);
  p.steering_mode = parse_name(read_str_field(js, "steeringMode"),
                               STEERING_MODES, p.steering_mode);
  p.animate_noise = read_bool_field(js, "animateNoise", p.animate_noise);
  p.noise_drift = read_float_field(js, "noiseDrift", p.noise_drift);
  p.noise_scale = read_float_field(js, "noiseScale", p.noise_scale);
  p.noise_strength = read_float_field(js, "noiseStrength", p.noise_strength);
  p.noise_speed = read_float_field(js, "noiseSpeed", p.noise_speed);
  p.octaves = read_bounded_uint_field(js, "octaves", p.octaves);
  p.lacunarity = read_float_field(js, "lacunarity", p.lacunarity);
  p.gain = read_float_field(js, "gain", p.gain);
  p.smoothing = read_float_field(js, "smoothing", p.smoothing);
  p.seed = read_u32_field(js, "seed", p.seed);
  p.color_mode =
      parse_name(read_str_field(js, "colorMode"), COLOR_MODES, p.color_mode);
  p.palette = parse_name(read_str_field(js, "palette"), PALETTES, p.palette);
  p.stroke = parse_name(read_str_field(js, "stroke"), STROKES, p.stroke);
  p.line_width = read_float_field(js, "lineWidth", p.line_width);
  p.width_taper = read_float_field(js, "widthTaper", p.width_taper);
  p.glow_intensity = read_float_field(js, "glowIntensity", p.glow_intensity);
  return p;
}

/** @brief Exports a snapshot of growth and pool counters.
 * @param st Current forest statistics.
 * @return JavaScript statistics record. */
inline BranchGrowthStatsValue
stats_value(const Animation::BranchGrowthStats &st) {
  emscripten::val out = emscripten::val::object();
  out.set("activeTips", st.active_tips);
  out.set("growingChains", st.growing_chains);
  out.set("scheduledChains", st.scheduled_chains);
  out.set("liveBlocks", st.live_blocks);
  out.set("liveRuns", st.live_runs);
  out.set("liveNodes", st.live_nodes);
  out.set("poolBytes", st.pool_bytes);
  out.set("peakPoolBytes", st.peak_pool_bytes);
  out.set("droppedSpawns", st.dropped_spawns);
  out.set("droppedForks", st.dropped_forks);
  out.set("droppedEvents", st.dropped_events);
  out.set("compactions", st.compactions);
  out.set("noiseEvals", st.noise_evals);
  out.set("maxGeneration", st.max_generation);
  out.set("simTimeSec", st.sim_time_sec);
  out.set("noisePhase", st.noise_phase);
  return BranchGrowthStatsValue(out);
}

} // namespace wasm_branch

/**
 * @brief JS-owned session hosting a fixed-capacity C++ BranchGrowth simulation.
 */
class BranchGrowthSession {
public:
  /**
   * @brief Initializes the simulation and its backing arena.
   * @param fps Frames per second. Nonpositive or nonfinite values use 16 FPS.
   */
  explicit BranchGrowthSession(float fps)
      : arena_backing(wasm_branch::ARENA_BYTES, 0u),
        arena(arena_backing.data(), arena_backing.size()),
        sim(std::make_unique<wasm_branch::WorkbenchBranchSim>()) {
    const float effective_fps =
        (std::isfinite(fps) && fps > 0.0f) ? fps : 16.0f;
    sim->init(arena, effective_fps);
  }
  ~BranchGrowthSession() {
    // no death case: Embind-only callback
    HS_CHECK(
        !decoding,
        "delete() of a BranchGrowthSession from a caller accessor during decode");
  }

  /**
   * @brief Clears pool geometry and reseeds initial roots.
   * @param params Workbench parameters for the new growth.
   * @return APPLIED for a cloneable non-array object, null or undefined
   *         (defaults). Otherwise MALFORMED_PAYLOAD with nothing changed.
   */
  ParamSetResult regrow(const NullableObjectValue &params) {
    return with_decoded_params(params,
                               [this](const auto &p) { sim->regrow(p); });
  }

  /**
   * @brief Updates parameters while preserving existing geometry.
   * @param params Workbench parameters for subsequent hops, spawns, and plans.
   * @return APPLIED for a cloneable non-array object, null or undefined
   *         (defaults). Otherwise MALFORMED_PAYLOAD with nothing changed.
   */
  ParamSetResult setParams(const NullableObjectValue &params) {
    return with_decoded_params(params,
                               [this](const auto &p) { sim->set_params(p); });
  }

  /**
   * @brief Advances simulation time.
   * @param frames Positive frame delta, which may be fractional; deltas above
   *        4,194,303 frames are ignored.
   */
  void advance(float frames) {
    if (frames > MAX_ADVANCE_FRAMES)
      return;
    sim->advance(frames);
  }

  /** @return Current noise loop phase in [0, 1). */
  float noisePhase() const { return sim->noise_phase(); }

  /**
   * @brief Sets the noise loop phase.
   * @param phase Phase in turns, wrapped to [0, 1). Nonfinite values set
   * the phase to zero.
   */
  void setNoisePhase(float phase) {
    sim->set_noise_phase(std::isfinite(phase) ? phase : 0.0f);
  }

  /** @return Snapshot of simulation statistics and pool occupancy. */
  BranchGrowthStatsValue stats() const {
    return wasm_branch::stats_value(sim->stats());
  }

  /**
   * @brief Packs visible segments into typed attribute buffers.
   * @param max_segments Maximum segments to pack, bounded by pool capacity.
   * @return Number of segments packed.
   */
  uint32_t packSegments(uint32_t max_segments) {
    max_segments = std::min(max_segments, MAX_PACKED_SEGMENTS);
    if (max_segments == 0u) {
      packed_segments = 0u;
      return 0u;
    }
    if (seg_start_buf.size() < static_cast<size_t>(max_segments) * 3u) {
      seg_start_buf.resize(static_cast<size_t>(max_segments) * 3u);
      seg_end_buf.resize(static_cast<size_t>(max_segments) * 3u);
      seg_meta_buf.resize(static_cast<size_t>(max_segments) * 4u);
      seg_timing_buf.resize(static_cast<size_t>(max_segments) * 4u);
    }

    const float sim_sec = sim->stats().sim_time_sec;
    const float q8_per_sec = sim->frames_per_second() *
                             static_cast<float>(Animation::BRANCH_TIME_SCALE);
    const float inv_q8_per_sec = 1.0f / q8_per_sec;
    const uint32_t now_q8 = sim->frame_end_q8();
    std::array<uint32_t, Animation::BRANCH_PLOT_RUN_NODES> births{};

    uint32_t count = 0u;
    const auto *b = sim->first_block();
    while (b && count < max_segments) {
      if (b->is_live()) {
        const float fade_curve_id =
            static_cast<float>(static_cast<uint8_t>(b->fade_curve()));
        for (uint8_t r = b->retired_count;
             r < b->run_count && count < max_segments; ++r) {
          const auto &rh = sim->run_header(*b, r);
          if (rh.is_dead() || rh.node_count == 0u)
            continue;
          const uint32_t start_q8 = sim->run_start_q8(*b, rh);
          if (start_q8 > now_q8)
            continue;
          const auto nodes = sim->decode_run_births(*b, r, births.data());
          const uint8_t gen = rh.generation();
          const uint32_t life_q8 = sim->run_life_q8(*b, gen);
          const float life_sec = static_cast<float>(life_q8) * inv_q8_per_sec;
          const float energy = rh.energy();

          bool have_prev = false;
          math::Vector prev_pos{};
          uint32_t prev_birth_q8 = 0u;
          float prev_noise = 0.0f;
          if (!rh.owns_first() && rh.parent_run >= b->dropped_count &&
              rh.parent_run < b->run_count) {
            const auto &prh = sim->run_header(*b, rh.parent_run);
            if (!prh.is_dead() && rh.parent_node < prh.node_count) {
              const auto ppn = sim->read_plot_node(
                  *b, rh.parent_run, rh.parent_node, prev_birth_q8);
              prev_pos = ppn.pos();
              prev_noise = ppn.noise_unit();
              have_prev = true;
            }
          }

          for (uint8_t k = 0u; k < rh.node_count && count < max_segments; ++k) {
            const auto pn = nodes.read(k);
            const math::Vector cur_pos = pn.pos();
            const uint32_t cur_birth_q8 = births[k];
            const float cur_noise = pn.noise_unit();
            if (k == 0u && !have_prev) {
              prev_pos = cur_pos;
              prev_birth_q8 = cur_birth_q8;
              prev_noise = cur_noise;
              have_prev = true;
              continue;
            }

            if (prev_birth_q8 > now_q8)
              break;

            math::Vector end_pos = cur_pos;
            uint32_t end_birth_q8 = cur_birth_q8;
            float end_noise = cur_noise;
            bool clipped_growing = false;
            if (cur_birth_q8 > now_q8) {
              const uint32_t span_q8 = cur_birth_q8 - prev_birth_q8;
              const float u = span_q8 > 0u
                                  ? static_cast<float>(now_q8 - prev_birth_q8) /
                                        static_cast<float>(span_q8)
                                  : 0.0f;
              if (u <= 0.0f)
                break;
              end_pos = (prev_pos * (1.0f - u) + cur_pos * u).normalized();
              end_birth_q8 = now_q8;
              end_noise = prev_noise + (cur_noise - prev_noise) * u;
              clipped_growing = true;
            }

            const uint32_t age_q8 = now_q8 - end_birth_q8;
            if (age_q8 < life_q8) {
              const float birth_start_sec =
                  sim_sec -
                  static_cast<float>(now_q8 - prev_birth_q8) * inv_q8_per_sec;
              const float birth_end_sec =
                  sim_sec - static_cast<float>(age_q8) * inv_q8_per_sec;
              const size_t i3 = static_cast<size_t>(count) * 3u;
              const size_t i4 = static_cast<size_t>(count) * 4u;
              seg_start_buf[i3] = prev_pos.x;
              seg_start_buf[i3 + 1u] = prev_pos.y;
              seg_start_buf[i3 + 2u] = prev_pos.z;
              seg_end_buf[i3] = end_pos.x;
              seg_end_buf[i3 + 1u] = end_pos.y;
              seg_end_buf[i3 + 2u] = end_pos.z;
              seg_meta_buf[i4] = birth_end_sec;
              seg_meta_buf[i4 + 1u] = static_cast<float>(gen);
              seg_meta_buf[i4 + 2u] = energy;
              seg_meta_buf[i4 + 3u] = end_noise;
              seg_timing_buf[i4] = birth_start_sec;
              seg_timing_buf[i4 + 1u] = birth_end_sec;
              seg_timing_buf[i4 + 2u] = life_sec;
              seg_timing_buf[i4 + 3u] = fade_curve_id;
              ++count;
            }
            if (clipped_growing)
              break;
            prev_pos = cur_pos;
            prev_birth_q8 = cur_birth_q8;
            prev_noise = cur_noise;
          }
        }
      }
      b = sim->next_block(b);
    }
    packed_segments = count;
    return count;
  }

  /**
   * @brief Packs active growing tips into the position buffer.
   * @details Each planned chain reports its endpoint.
   * @param max_tips Maximum tips to pack, bounded by tip capacity.
   * @return Number of tips packed.
   */
  uint32_t packTips(uint32_t max_tips) {
    max_tips =
        std::min(max_tips, static_cast<uint32_t>(sim->tip_pool().size()));
    if (tip_pos_buf.size() < static_cast<size_t>(max_tips) * 3u)
      tip_pos_buf.resize(static_cast<size_t>(max_tips) * 3u);
    uint32_t count = 0u;
    for (const auto &t : sim->tip_pool()) {
      if (!t.active() || !t.growing())
        continue;
      if (count >= max_tips)
        break;
      const size_t i3 = static_cast<size_t>(count) * 3u;
      tip_pos_buf[i3] = t.pos.x;
      tip_pos_buf[i3 + 1u] = t.pos.y;
      tip_pos_buf[i3 + 2u] = t.pos.z;
      ++count;
    }
    packed_tips = count;
    return count;
  }

  /** @return Temporary Float32Array view of packed segment start XYZ coordinates. */
  Float32ViewValue segStartView() const {
    return Float32ViewValue(emscripten::val(emscripten::typed_memory_view(
        static_cast<size_t>(packed_segments) * 3u, seg_start_buf.data())));
  }
  /** @return Temporary Float32Array view of packed segment end XYZ coordinates. */
  Float32ViewValue segEndView() const {
    return Float32ViewValue(emscripten::val(emscripten::typed_memory_view(
        static_cast<size_t>(packed_segments) * 3u, seg_end_buf.data())));
  }
  /**
   * @return Temporary Float32Array view with each segment's end birth time in
   * seconds, generation, energy, and noise.
   */
  Float32ViewValue segMetaView() const {
    return Float32ViewValue(emscripten::val(emscripten::typed_memory_view(
        static_cast<size_t>(packed_segments) * 4u, seg_meta_buf.data())));
  }
  /**
   * @return Temporary Float32Array view with each segment's start birth time,
   * end birth time, and lifetime in seconds, then its fade curve ID.
   */
  Float32ViewValue segTimingView() const {
    return Float32ViewValue(emscripten::val(emscripten::typed_memory_view(
        static_cast<size_t>(packed_segments) * 4u, seg_timing_buf.data())));
  }
  /** @return Temporary Float32Array view of packed tip XYZ unit positions.
   * A planned chain's position is its endpoint. */
  Float32ViewValue tipPosView() const {
    return Float32ViewValue(emscripten::val(emscripten::typed_memory_view(
        static_cast<size_t>(packed_tips) * 3u, tip_pos_buf.data())));
  }

private:
  template <typename Apply>
  ParamSetResult with_decoded_params(const NullableObjectValue &params,
                                     Apply &&apply) {
    const PayloadDecodeGuard guard(&decoding);
    const emscripten::val input = clone_payload(params);
    if (!params.isNull() && !params.isUndefined() &&
        (!hs_wasm::is_js_object(input) || hs_wasm::is_js_array(input)))
      return ParamSetResult::MALFORMED_PAYLOAD;
    apply(wasm_branch::decode_params(input));
    return ParamSetResult::APPLIED;
  }

  static constexpr uint32_t MAX_PACKED_SEGMENTS =
      wasm_branch::WorkbenchBranchSim::POOL_CAPACITY /
      sizeof(Animation::BranchPlotNode);
  // Rounds below the BranchGrowth::advance clock limit, which exceeds
  // BRANCH_REBASE_STEP while the clock stays below BRANCH_REBASE_THRESHOLD.
  static constexpr float MAX_ADVANCE_FRAMES = static_cast<float>(
      Animation::BRANCH_REBASE_STEP / Animation::BRANCH_TIME_SCALE - 1u);
  static_assert(MAX_ADVANCE_FRAMES == 4194303.0f);
  std::vector<uint8_t> arena_backing;
  Arena arena;
  std::unique_ptr<wasm_branch::WorkbenchBranchSim> sim;
  std::vector<float> seg_start_buf;
  std::vector<float> seg_end_buf;
  std::vector<float> seg_meta_buf;
  std::vector<float> seg_timing_buf;
  std::vector<float> tip_pos_buf;
  uint32_t packed_segments = 0u;
  uint32_t packed_tips = 0u;
  bool decoding = false;
};

/** @brief Registers BranchGrowthSession with Embind. */
inline void bind_branch_growth() {
  emscripten::class_<BranchGrowthSession>("BranchGrowthSession")
      .constructor<float>()
      .function("regrow", &BranchGrowthSession::regrow)
      .function("setParams", &BranchGrowthSession::setParams)
      .function("advance", &BranchGrowthSession::advance)
      .function("noisePhase", &BranchGrowthSession::noisePhase)
      .function("setNoisePhase", &BranchGrowthSession::setNoisePhase)
      .function("stats", &BranchGrowthSession::stats)
      .function("packSegments", &BranchGrowthSession::packSegments)
      .function("packTips", &BranchGrowthSession::packTips)
      .function("segStartView", &BranchGrowthSession::segStartView)
      .function("segEndView", &BranchGrowthSession::segEndView)
      .function("segMetaView", &BranchGrowthSession::segMetaView)
      .function("segTimingView", &BranchGrowthSession::segTimingView)
      .function("tipPosView", &BranchGrowthSession::tipPosView);
}
