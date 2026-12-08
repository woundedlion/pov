/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */

/**
 * @file branch_growth_bindings.h
 * @brief Embind bridge exposing Animation::BranchGrowth to the daydream workbench.
 */
#pragma once

#include "targets/wasm/ts_types.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <emscripten/bind.h>
#include <emscripten/val.h>
#include <memory>
#include <string>
#include <vector>

#include "core/animation/branch_growth.h"
#include "core/memory.h"

namespace wasm_branch {

/// Fixed-capacity branching simulation sized for all nine presets in Plot and Scan.
using WorkbenchBranchSim = Animation::BranchGrowth<144, 147456, 768, 512, 768>;

inline float read_float_field(const emscripten::val &obj, const char *key,
                              float fallback) {
  const emscripten::val v = obj[key];
  if (v.isUndefined() || v.isNull())
    return fallback;
  const float f = v.as<float>();
  return std::isfinite(f) ? f : fallback;
}

inline int read_int_field(const emscripten::val &obj, const char *key,
                          int fallback) {
  const emscripten::val v = obj[key];
  if (v.isUndefined() || v.isNull())
    return fallback;
  return v.as<int>();
}

inline uint32_t read_u32_field(const emscripten::val &obj, const char *key,
                               uint32_t fallback) {
  const emscripten::val v = obj[key];
  if (v.isUndefined() || v.isNull())
    return fallback;
  const double d = v.as<double>();
  if (!std::isfinite(d) || d < 0.0)
    return fallback;
  return static_cast<uint32_t>(std::fmin(d, 4294967295.0));
}

inline bool read_bool_field(const emscripten::val &obj, const char *key,
                            bool fallback) {
  const emscripten::val v = obj[key];
  if (v.isUndefined() || v.isNull())
    return fallback;
  return v.as<bool>();
}

inline std::string read_str_field(const emscripten::val &obj, const char *key,
                                  const char *fallback) {
  const emscripten::val v = obj[key];
  if (!v.isString())
    return fallback;
  return v.as<std::string>();
}

inline Animation::BranchGrowthMode
parse_growth_mode(const std::string &s, Animation::BranchGrowthMode fb) {
  if (s == "continuous")
    return Animation::BranchGrowthMode::CONTINUOUS;
  if (s == "relay")
    return Animation::BranchGrowthMode::RELAY;
  if (s == "burst")
    return Animation::BranchGrowthMode::BURST;
  return fb;
}

inline Animation::BranchRootLayout
parse_root_layout(const std::string &s, Animation::BranchRootLayout fb) {
  if (s == "scatter")
    return Animation::BranchRootLayout::SCATTER;
  if (s == "single")
    return Animation::BranchRootLayout::SINGLE;
  if (s == "bipolar")
    return Animation::BranchRootLayout::BIPOLAR;
  if (s == "equator")
    return Animation::BranchRootLayout::EQUATOR;
  if (s == "symmetric")
    return Animation::BranchRootLayout::SYMMETRIC;
  if (s == "loop")
    return Animation::BranchRootLayout::LOOP;
  if (s == "cage")
    return Animation::BranchRootLayout::CAGE;
  return fb;
}

inline Animation::BranchMidpointMode
parse_midpoint_mode(const std::string &s, Animation::BranchMidpointMode fb) {
  if (s == "lightning")
    return Animation::BranchMidpointMode::LIGHTNING;
  if (s == "dragon")
    return Animation::BranchMidpointMode::DRAGON;
  if (s == "levy")
    return Animation::BranchMidpointMode::LEVY;
  if (s == "koch")
    return Animation::BranchMidpointMode::KOCH;
  if (s == "flowsnake")
    return Animation::BranchMidpointMode::FLOWSNAKE;
  return fb;
}

inline Animation::BranchFadeCurve
parse_fade_curve(const std::string &s, Animation::BranchFadeCurve fb) {
  if (s == "smooth")
    return Animation::BranchFadeCurve::SMOOTH;
  if (s == "linear")
    return Animation::BranchFadeCurve::LINEAR;
  if (s == "afterglow")
    return Animation::BranchFadeCurve::AFTERGLOW;
  if (s == "crisp")
    return Animation::BranchFadeCurve::CRISP;
  return fb;
}

inline Animation::BranchNoiseType
parse_noise_type(const std::string &s, Animation::BranchNoiseType fb) {
  if (s == "none")
    return Animation::BranchNoiseType::NONE;
  if (s == "simplex")
    return Animation::BranchNoiseType::SIMPLEX;
  if (s == "curl")
    return Animation::BranchNoiseType::CURL;
  if (s == "ridged")
    return Animation::BranchNoiseType::RIDGED;
  if (s == "warped")
    return Animation::BranchNoiseType::WARPED;
  return fb;
}

inline Animation::BranchSteeringMode
parse_steering_mode(const std::string &s, Animation::BranchSteeringMode fb) {
  if (s == "deflect")
    return Animation::BranchSteeringMode::DEFLECT;
  if (s == "align")
    return Animation::BranchSteeringMode::ALIGN;
  if (s == "modulated")
    return Animation::BranchSteeringMode::MODULATED;
  return fb;
}

inline Animation::BranchColorMode
parse_color_mode(const std::string &s, Animation::BranchColorMode fb) {
  if (s == "depth")
    return Animation::BranchColorMode::DEPTH;
  if (s == "age")
    return Animation::BranchColorMode::AGE;
  if (s == "noise")
    return Animation::BranchColorMode::NOISE;
  if (s == "lineage")
    return Animation::BranchColorMode::LINEAGE;
  return fb;
}

inline Animation::BranchPalette parse_palette(const std::string &s,
                                              Animation::BranchPalette fb) {
  if (s == "bioluminescent")
    return Animation::BranchPalette::BIOLUMINESCENT;
  if (s == "plasma")
    return Animation::BranchPalette::PLASMA;
  if (s == "ember")
    return Animation::BranchPalette::EMBER;
  if (s == "coral")
    return Animation::BranchPalette::CORAL;
  if (s == "glacier")
    return Animation::BranchPalette::GLACIER;
  if (s == "lichen")
    return Animation::BranchPalette::LICHEN;
  return fb;
}

inline Animation::BranchingParams decode_params(const ObjectValue &js) {
  Animation::BranchingParams p{};
  if (js.isUndefined() || js.isNull())
    return p;

  p.growth_mode = parse_growth_mode(
      read_str_field(js, "growthMode", "continuous"), p.growth_mode);
  p.root_layout = parse_root_layout(read_str_field(js, "rootLayout", "bipolar"),
                                    p.root_layout);
  p.seeds = static_cast<uint8_t>(
      std::clamp(read_int_field(js, "rootCount", p.seeds), 1, 16));
  p.max_depth = static_cast<uint8_t>(
      std::clamp(read_int_field(js, "maxDepth", p.max_depth), 1, 9));
  p.branches = static_cast<uint8_t>(
      std::clamp(read_int_field(js, "childCount", p.branches), 1, 6));
  p.branch_angle_rad =
      read_float_field(js, "branchAngle",
                       p.branch_angle_rad * (180.0f / math::PI_F)) *
      (math::PI_F / 180.0f);
  p.asymmetry = read_float_field(js, "branchAsymmetry", p.asymmetry);
  p.spiral = read_float_field(js, "spiral", p.spiral);
  p.span_arc = read_float_field(js, "splitInterval", p.span_arc);
  p.fork_scale = read_float_field(js, "lengthDecay", p.fork_scale);
  p.speed_scale = read_float_field(js, "speedDecay", p.speed_scale);
  p.angle_jitter = read_float_field(js, "angleJitter", p.angle_jitter);
  p.interval_jitter = read_float_field(js, "intervalJitter", p.interval_jitter);
  p.termination_chance =
      read_float_field(js, "terminationChance", p.termination_chance);
  p.midpoint_mode = parse_midpoint_mode(
      read_str_field(js, "midpointMode", "lightning"), p.midpoint_mode);
  p.subdivisions = static_cast<uint8_t>(
      std::clamp(read_int_field(js, "subdivisions", p.subdivisions), 0, 8));
  p.fork_depth = static_cast<uint8_t>(
      std::clamp(read_int_field(js, "forkDepth", p.fork_depth), 0, 5));
  p.jaggedness = read_float_field(js, "jaggedness", p.jaggedness);
  p.roughness = read_float_field(js, "roughness", p.roughness);
  p.midpoint_fork = read_float_field(js, "midpointForkChance", p.midpoint_fork);
  p.midpoint_bias = read_float_field(js, "midpointBias", p.midpoint_bias);
  p.leader_bias = read_float_field(js, "lateralChance", p.leader_bias);
  p.tropism = read_float_field(js, "tropism", p.tropism);
  p.growth_speed = read_float_field(js, "growthSpeed", p.growth_speed);
  p.spawn_rate = read_float_field(js, "spawnRate", p.spawn_rate);
  p.max_active_tips = static_cast<uint16_t>(std::clamp(
      read_int_field(js, "maxActiveTips", p.max_active_tips), 1, 512));
  p.fade_curve = parse_fade_curve(read_str_field(js, "fadeCurve", "afterglow"),
                                  p.fade_curve);
  p.fade_seconds = read_float_field(js, "fadeDuration", p.fade_seconds);
  p.fork_ttl = read_float_field(js, "depthFadeScale", p.fork_ttl);
  p.noise_type =
      parse_noise_type(read_str_field(js, "noiseType", "ridged"), p.noise_type);
  p.steering_mode = parse_steering_mode(
      read_str_field(js, "steeringMode", "modulated"), p.steering_mode);
  p.animate_noise = read_bool_field(js, "animateNoise", p.animate_noise);
  p.noise_drift = read_float_field(js, "noiseDrift", p.noise_drift);
  p.noise_scale = read_float_field(js, "noiseScale", p.noise_scale);
  p.noise_strength = read_float_field(js, "noiseStrength", p.noise_strength);
  p.noise_speed = read_float_field(js, "noiseSpeed", p.noise_speed);
  p.octaves = static_cast<uint8_t>(
      std::clamp(read_int_field(js, "octaves", p.octaves), 1, 5));
  p.lacunarity = read_float_field(js, "lacunarity", p.lacunarity);
  p.gain = read_float_field(js, "gain", p.gain);
  p.smoothing = read_float_field(js, "smoothing", p.smoothing);
  p.seed = read_u32_field(js, "seed", p.seed);
  p.color_mode =
      parse_color_mode(read_str_field(js, "colorMode", "age"), p.color_mode);
  p.palette = parse_palette(read_str_field(js, "palette", "plasma"), p.palette);
  const std::string stroke_s = read_str_field(js, "stroke", "plot");
  p.stroke = stroke_s == "scan" ? Animation::BranchStroke::SCAN
                                : Animation::BranchStroke::PLOT;
  p.line_width = read_float_field(js, "lineWidth", p.line_width);
  p.width_taper = read_float_field(js, "widthTaper", p.width_taper);
  p.glow_intensity = read_float_field(js, "glowIntensity", p.glow_intensity);
  return p;
}

} // namespace wasm_branch

/**
 * @brief JS-owned session hosting a fixed-capacity C++ BranchGrowth simulation.
 */
class BranchGrowthSession {
public:
  /** @brief Allocates backing arena storage and initializes simulation state. */
  explicit BranchGrowthSession(float fps)
      : arena_backing(ARENA_BYTES, 0u),
        arena(arena_backing.data(), arena_backing.size()),
        sim(std::make_unique<wasm_branch::WorkbenchBranchSim>()) {
    const float clamped_fps = (std::isfinite(fps) && fps > 0.0f) ? fps : 16.0f;
    sim->init(arena, clamped_fps);
  }

  /** @brief Clears all pool geometry and reseeds initial roots from @p params. */
  void regrow(const ObjectValue &params) {
    sim->regrow(wasm_branch::decode_params(params));
  }

  /** @brief Updates non-structural simulation parameters cleanly in place. */
  void setParams(const ObjectValue &params) {
    sim->set_params(wasm_branch::decode_params(params));
  }

  /** @brief Stops growing chains cleanly at current hop and starts new roots. */
  void commitStructural(const ObjectValue &params) {
    sim->commit_structural(wasm_branch::decode_params(params));
  }

  /** @brief Advances simulation time by @p frames frames. */
  void advance(float frames) { sim->advance(frames); }

  /** @brief Returns current wrapped noise loop phase in [0, 1). */
  float noisePhase() const { return sim->noise_phase(); }

  /** @brief Sets wrapped noise loop phase in [0, 1). */
  void setNoisePhase(float phase) { sim->set_noise_phase(phase); }

  /** @brief Returns current simulation statistics and occupancy metrics. */
  BranchGrowthStatsValue stats() const {
    const auto &st = sim->stats();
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
    out.set("compactions", st.compactions);
    out.set("noiseEvals", st.noise_evals);
    out.set("maxGeneration", st.max_generation);
    out.set("simTimeSec", st.sim_time_sec);
    out.set("noisePhase", st.noise_phase);
    return BranchGrowthStatsValue(out);
  }

  /** @brief Packs currently visible segments into typed attribute buffers. */
  uint32_t packSegments(uint32_t max_segments) {
    if (max_segments == 0u) {
      packed_segments = 0u;
      return 0u;
    }
    if (seg_start_buf.size() < static_cast<size_t>(max_segments) * 3u) {
      seg_start_buf.resize(static_cast<size_t>(max_segments) * 3u);
      seg_end_buf.resize(static_cast<size_t>(max_segments) * 3u);
      seg_meta_buf.resize(static_cast<size_t>(max_segments) * 4u);
      seg_timing_buf.resize(static_cast<size_t>(max_segments) * 4u);
      seg_extra_buf.resize(static_cast<size_t>(max_segments) * 2u);
    }

    const float sim_sec = sim->stats().sim_time_sec;
    const float q8_per_sec = sim->frames_per_second() *
                             static_cast<float>(Animation::BRANCH_TIME_SCALE);
    const float inv_q8_per_sec = 1.0f / q8_per_sec;
    const uint32_t now_q8 = sim->frame_end_q8();
    std::array<uint32_t, 64> births{};
    std::array<uint32_t, 64> parent_births{};

    uint32_t count = 0u;
    const auto *b = sim->first_block();
    while (b && count < max_segments) {
      if (b->slot != 0xFFFFu && b->retired_count < b->run_count) {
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
          sim->decode_run_births(*b, r, births.data());
          const uint8_t gen = rh.generation();
          const uint32_t life_q8 = sim->run_life_q8(*b, gen);
          const float life_sec = static_cast<float>(life_q8) * inv_q8_per_sec;
          const float depth_norm =
              std::min(1.0f, static_cast<float>(gen) /
                                 static_cast<float>(std::max<uint8_t>(
                                     1u, b->depth_norm_scale_u8)));
          const float energy = rh.energy();
          const float root_hue = b->root_hue();

          bool have_prev = false;
          math::Vector prev_pos{};
          uint32_t prev_birth_q8 = 0u;
          float prev_noise = 0.0f;
          if (!rh.owns_first() && rh.parent_run >= b->dropped_count &&
              rh.parent_run < b->run_count) {
            const auto &prh = sim->run_header(*b, rh.parent_run);
            if (!prh.is_dead() && rh.parent_node < prh.node_count) {
              sim->decode_run_births(*b, rh.parent_run, parent_births.data());
              const auto ppn =
                  sim->read_plot_node(*b, rh.parent_run, rh.parent_node);
              prev_pos = ppn.pos();
              prev_birth_q8 = parent_births[rh.parent_node];
              prev_noise = ppn.noise_unit();
              have_prev = true;
            }
          }

          for (uint8_t k = 0u; k < rh.node_count && count < max_segments; ++k) {
            const auto pn = sim->read_plot_node(*b, r, k);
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
              const size_t i2 = static_cast<size_t>(count) * 2u;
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
              seg_extra_buf[i2] = depth_norm;
              seg_extra_buf[i2 + 1u] = root_hue;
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

  /** @brief Packs active growing tip positions into the tip buffer. */
  uint32_t packTips(uint32_t max_tips) {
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

  /** @brief Returns a temporary view over the packed segment start XYZ coordinates. */
  Float32ViewValue segStartView() const {
    return Float32ViewValue(emscripten::val(emscripten::typed_memory_view(
        static_cast<size_t>(packed_segments) * 3u, seg_start_buf.data())));
  }
  /** @brief Returns a temporary view over the packed segment end XYZ coordinates. */
  Float32ViewValue segEndView() const {
    return Float32ViewValue(emscripten::val(emscripten::typed_memory_view(
        static_cast<size_t>(packed_segments) * 3u, seg_end_buf.data())));
  }
  /** @brief Returns a temporary view over segment metadata `[birthEndSec, gen, energy, noise]`. */
  Float32ViewValue segMetaView() const {
    return Float32ViewValue(emscripten::val(emscripten::typed_memory_view(
        static_cast<size_t>(packed_segments) * 4u, seg_meta_buf.data())));
  }
  /** @brief Returns a temporary view over segment timing `[birthStartSec, birthEndSec, lifeSec, fadeCurve]`. */
  Float32ViewValue segTimingView() const {
    return Float32ViewValue(emscripten::val(emscripten::typed_memory_view(
        static_cast<size_t>(packed_segments) * 4u, seg_timing_buf.data())));
  }
  /** @brief Returns a temporary view over segment extra `[depthNorm, rootHue]`. */
  Float32ViewValue segExtraView() const {
    return Float32ViewValue(emscripten::val(emscripten::typed_memory_view(
        static_cast<size_t>(packed_segments) * 2u, seg_extra_buf.data())));
  }
  /** @brief Returns a temporary view over packed active tip XYZ unit positions. */
  Float32ViewValue tipPosView() const {
    return Float32ViewValue(emscripten::val(emscripten::typed_memory_view(
        static_cast<size_t>(packed_tips) * 3u, tip_pos_buf.data())));
  }

  /** @brief Evaluates the active OpenSimplex2 scalar field at unit vector `(x,y,z)` and @p phase. */
  float sampleNoiseScalar(float x, float y, float z, float phase) const {
    const math::Vector loop = math::noise_sphere_loop_offset(phase);
    return sim->noise_field().sample_scalar(math::Vector(x, y, z).normalized(),
                                            sim->active_params().noise_scale,
                                            loop);
  }

  /** @brief Evaluates scalar and projected tangent flow components at `(p, h)`. */
  BranchTangentSampleValue sampleTangentField(float px, float py, float pz,
                                              float hx, float hy, float hz,
                                              float phase,
                                              bool need_grad) const {
    float scalar = 0.0f, fh = 0.0f, fb = 0.0f;
    sim->noise_field().sample_tangent_field(
        math::Vector(px, py, pz).normalized(),
        math::Vector(hx, hy, hz).normalized(), sim->active_params().noise_scale,
        math::noise_sphere_loop_offset(phase), need_grad, scalar, fh, fb);
    emscripten::val out = emscripten::val::object();
    out.set("scalar", scalar);
    out.set("flowH", fh);
    out.set("flowB", fb);
    return BranchTangentSampleValue(out);
  }

  /** @brief Fills an RGBA equirectangular backdrop texture from the active noise field. */
  void fillBackdropField(uint32_t width, uint32_t height, float phase) {
    if (width == 0u || height == 0u) {
      backdrop_bytes = 0u;
      return;
    }
    const size_t total =
        static_cast<size_t>(width) * static_cast<size_t>(height) * 4u;
    if (backdrop_buf.size() < total)
      backdrop_buf.resize(total);
    backdrop_bytes = total;
    const math::Vector loop = math::noise_sphere_loop_offset(phase);
    const float scale = sim->active_params().noise_scale;
    const auto &field = sim->noise_field();
    const float inv_w = 1.0f / static_cast<float>(width);
    const float inv_h = 1.0f / static_cast<float>(height);
    for (uint32_t y = 0u; y < height; ++y) {
      const float lat =
          math::PI_F * (0.5f - (static_cast<float>(y) + 0.5f) * inv_h);
      const float cos_lat = cosf(lat);
      const float sin_lat = sinf(lat);
      for (uint32_t x = 0u; x < width; ++x) {
        const float lon =
            (2.0f * math::PI_F) * ((static_cast<float>(x) + 0.5f) * inv_w) -
            math::PI_F;
        const math::Vector dir(cos_lat * cosf(lon), sin_lat,
                               cos_lat * sinf(lon));
        const float unit = hs::clamp(
            0.5f + 0.5f * field.sample_scalar(dir, scale, loop), 0.0f, 1.0f);
        const uint8_t v = static_cast<uint8_t>(lroundf(unit * 255.0f));
        const size_t idx =
            (static_cast<size_t>(y) * static_cast<size_t>(width) +
             static_cast<size_t>(x)) *
            4u;
        backdrop_buf[idx] = v;
        backdrop_buf[idx + 1u] = v;
        backdrop_buf[idx + 2u] = v;
        backdrop_buf[idx + 3u] = 255u;
      }
    }
  }

  /** @brief Returns a temporary view over the packed RGBA equirectangular backdrop texture. */
  Uint8ViewValue backdropView() const {
    return Uint8ViewValue(emscripten::val(
        emscripten::typed_memory_view(backdrop_bytes, backdrop_buf.data())));
  }

private:
  static constexpr size_t ARENA_BYTES = 262144u;
  std::vector<uint8_t> arena_backing;
  Arena arena;
  std::unique_ptr<wasm_branch::WorkbenchBranchSim> sim;
  std::vector<float> seg_start_buf;
  std::vector<float> seg_end_buf;
  std::vector<float> seg_meta_buf;
  std::vector<float> seg_timing_buf;
  std::vector<float> seg_extra_buf;
  std::vector<float> tip_pos_buf;
  std::vector<uint8_t> backdrop_buf;
  uint32_t packed_segments = 0u;
  uint32_t packed_tips = 0u;
  size_t backdrop_bytes = 0u;
};

/** @brief Registers BranchGrowthSession with Embind. */
inline void bind_branch_growth() {
  emscripten::class_<BranchGrowthSession>("BranchGrowthSession")
      .constructor<float>()
      .function("regrow", &BranchGrowthSession::regrow)
      .function("setParams", &BranchGrowthSession::setParams)
      .function("commitStructural", &BranchGrowthSession::commitStructural)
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
      .function("segExtraView", &BranchGrowthSession::segExtraView)
      .function("tipPosView", &BranchGrowthSession::tipPosView)
      .function("fillBackdropField", &BranchGrowthSession::fillBackdropField)
      .function("backdropView", &BranchGrowthSession::backdropView)
      .function("sampleNoiseScalar", &BranchGrowthSession::sampleNoiseScalar)
      .function("sampleTangentField", &BranchGrowthSession::sampleTangentField);
}
