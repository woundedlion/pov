/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file sphere_animation.h
 * @brief Ripple burst scheduling and grouped, radial-table evaluation. */

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <string_view>

#include "core/math/scalar_noise.h"
#include "core/memory.h"
#include "core/render/pullback/surface.h"
#include "core/render/pullback/runtime_seeds.h"

namespace Pullback::SphereAnimation {

/// Scheduled burst slots.
inline constexpr uint32_t RIPPLE_BURST_GROUPS = 4;
/// Scheduled waves per burst.
inline constexpr size_t RIPPLE_WAVES_PER_BURST = 4;
/// Frames between successive waves of one burst.
inline constexpr float RIPPLE_STAGGER_FRAMES = 16.0f;
/// Age of a retired wave.
inline constexpr float RIPPLE_RETIRED_AGE = 1000.0f;
/// Minimum restorable age, with a one-frame margin before the latest wave.
inline constexpr float RIPPLE_MIN_SNAPSHOT_AGE =
    -RIPPLE_STAGGER_FRAMES * (RIPPLE_WAVES_PER_BURST - 1) - 1.0f;
static_assert((uint64_t{1} << 32) % RIPPLE_BURST_GROUPS == 0);

/** @brief Ring index of a wave within its burst.
 * @param burst Burst sequence number.
 * @param wave Wave index in the burst.
 * @return Index into the scheduler's wave array. */
constexpr size_t wave_slot(uint32_t burst, size_t wave) {
  return (burst % RIPPLE_BURST_GROUPS) * RIPPLE_WAVES_PER_BURST + wave;
}

/** @brief Ripple burst rate, wave count and center mode. */
struct BurstRippleParams : Surface::PeriodicRippleParams {
  constexpr bool operator==(const BurstRippleParams &) const = default;

  static constexpr char OPERATOR_ID[] =
      "sphere.displace.ripple.v2";  ///< Catalog identity.
  float burst_rate = 1.0f / 128.0f; ///< Bursts per frame.
  uint8_t burst_size =
      RIPPLE_WAVES_PER_BURST - 1; ///< Ripples per burst minus one.
  uint8_t random_center = 1;      ///< One random center per burst when enabled.
  /// Interpolable periodic-wave and burst-rate fields.
  static constexpr auto FIELDS = [] {
    auto fields = concat_fields<BurstRippleParams>(
        Surface::PeriodicRippleParams::FIELDS,
        std::array{Field<BurstRippleParams>{
            "burst-rate", &BurstRippleParams::burst_rate, "Burst Rate", 0.0f,
            1.0f / 64.0f, FieldCurve::LERP}});
    for (auto &field : fields)
      if (std::string_view(field.id) == "period")
        field.name = "Ripple Duration";
    return fields;
  }();
};

static_assert(
    [] {
      float maximum_rate = -1.0f;
      float maximum_period = -1.0f;
      for (const auto &field : BurstRippleParams::FIELDS) {
        if (field.member == &BurstRippleParams::burst_rate)
          maximum_rate = field.max;
        if (field.member == &BurstRippleParams::period)
          maximum_period = field.max;
      }
      return maximum_rate >= 0.0f && maximum_period >= 0.0f &&
             RIPPLE_BURST_GROUPS >
                 maximum_rate *
                     (maximum_period +
                      RIPPLE_STAGGER_FRAMES * (RIPPLE_WAVES_PER_BURST - 1));
    }(),
    "A burst slot must outlive the final wave in the burst");

/** @brief One scheduled wave in a ripple burst. */
struct RippleWave {
  float age =
      RIPPLE_RETIRED_AGE; ///< Frames since launch; negative before launch.
  uint32_t burst = 0;     ///< Burst identity shared by its waves.
};
/** @brief Ripple burst scheduler state. */
struct RippleState {
  double phase = 0;         ///< Elapsed burst interval fraction. Fires at 1.
  uint32_t seed = 0;        ///< Instance seed for burst origins.
  uint32_t burst_count = 0; ///< Bursts launched.
  uint32_t frames = 0;      ///< Frames advanced.
  std::array<RippleWave, RIPPLE_BURST_GROUPS * RIPPLE_WAVES_PER_BURST>
      waves{}; ///< Scheduled ripple waves.
};

/** @brief Rewinds wave ages from a frame endpoint to its sampled time.
 * @tparam Waves Scheduled wave collection.
 * @param waves Wave ages to update.
 * @param frames Frames between endpoints.
 * @param fraction Fraction elapsed between endpoints. */
template <typename Waves>
HS_HOT_INLINE inline void rewind_wave_ages(Waves &waves, uint32_t frames,
                                           float fraction) {
  for (auto &wave : waves)
    wave.age -= frames * (1.0f - fraction);
}

/** @brief Advances the scheduler by one frame.
 * @tparam Params Ripple controls.
 * @param state Scheduler state.
 * @param params Current controls. */
template <typename Params>
HS_FLASH_MEMBER inline void advance_ripple(RippleState &state,
                                           const Params &params) {
  ++state.frames;
  for (auto &wave : state.waves)
    wave.age = fminf(wave.age + 1.0f, RIPPLE_RETIRED_AGE);
  state.phase += params.burst_rate;
  const bool first = state.burst_count == 0 &&
                     state.waves[wave_slot(UINT32_MAX, 0)].burst != UINT32_MAX;
  if (!first && state.phase < 1.0f)
    return;
  if (!first)
    state.phase -= 1.0f;
  const float age =
      first ? 1.0f : static_cast<float>(state.phase / params.burst_rate);
  for (uint8_t i = 0; i <= params.burst_size; ++i)
    state.waves[wave_slot(state.burst_count, i)] = {
        age - RIPPLE_STAGGER_FRAMES * i, state.burst_count};
  ++state.burst_count;
}

/** @brief Deterministic uniform center for a burst.
 * @param seed Instance seed.
 * @param burst Burst identity.
 * @return Unit center direction. */
HS_HOT_FLASH_MEMBER inline math::Vector ripple_center(uint32_t seed,
                                                      uint32_t burst) {
  const uint32_t hash = math::lowbias32(seed ^ (burst * 0x9e3779b9U));
  const float y = 2.0f * static_cast<float>(hash & 0xffffU) / 65535.0f - 1.0f;
  const float azimuth =
      static_cast<float>(hash >> 16) * (math::TWO_PI_F / 65536.0f);
  const float radius = sqrtf(fmaxf(0.0f, 1.0f - y * y));
  return {radius * cosf(azimuth), y, radius * sinf(azimuth)};
}

/** @brief Random centers shared by all column times of a burst epoch. */
struct BurstCenters {
  /// Random centers indexed by burst % RIPPLE_BURST_GROUPS.
  std::array<math::Vector, RIPPLE_BURST_GROUPS> centers;
  /// Seed of the cached burst sequence.
  uint32_t seed = 0;
  /// Burst counter of the cached epoch.
  uint32_t count = 0;
  /// Whether the cache has been populated.
  bool ready = false;

  /** @brief Refreshes the random centers for the scheduler's burst epoch.
   * @param state Ripple scheduler state. */
  void prepare(const RippleState &state) {
    if (matches(state))
      return;
    for (uint32_t lag = 1; lag <= RIPPLE_BURST_GROUPS; ++lag) {
      const uint32_t burst = state.burst_count - lag;
      centers[burst % RIPPLE_BURST_GROUPS] = ripple_center(state.seed, burst);
    }
    seed = state.seed;
    count = state.burst_count;
    ready = true;
  }
  /** @brief Tests whether the scheduler can reuse the cached centers.
   * @param state Ripple scheduler state.
   * @return Whether the seed and burst count still match. */
  bool matches(const RippleState &state) const {
    return ready && count == state.burst_count && seed == state.seed;
  }
};

/** @brief Net rotation and absolute travel along one radial ray. */
using RadialTransfer = RippleKernel::RadialTransfer;

/** @brief Scalar inputs to an ordered radial endpoint bake. */
struct RadialCurveKey {
  std::array<float, 4> shape{}; ///< Period, strength, decay and thickness.
  std::array<float, RIPPLE_WAVES_PER_BURST>
      ages{};        ///< Active wave ages in launch order.
  uint8_t count = 0; ///< Active wave count.

  /** @brief Tests bitwise identity of all curve inputs.
   * @param other Previously baked endpoint inputs.
   * @return Whether both ordered radial curves have identical inputs. */
  bool matches(const RadialCurveKey &other) const {
    return count == other.count &&
           std::memcmp(shape.data(), other.shape.data(), sizeof(shape)) == 0 &&
           std::memcmp(ages.data(), other.ages.data(), count * sizeof(float)) ==
               0;
  }
};

/** @brief Endpoint transfer curves for one burst center. */
struct RadialGroup {
  static constexpr size_t SAMPLES =
      257;                ///< Nodes per phase-aligned endpoint grid.
  math::Vector center;    ///< Shared burst center.
  float cos_near = -1.0f; ///< Innermost support bound across endpoints.
  float cos_far = 1.0f;   ///< Outermost support bound across endpoints.
  std::array<RadialTransfer, SAMPLES> previous; ///< One-frame-old wave ages.
  std::array<RadialTransfer, SAMPLES> current;  ///< Current wave ages.
  float attack_rate = 1.0f;   ///< Endpoint blend rate through the attack knee.
  RadialCurveKey current_key; ///< Inputs of the cached current endpoint.
};

/** @brief Persistent radial curves baked once for a frame. */
struct RadialTables {
  std::array<RadialGroup, RIPPLE_BURST_GROUPS>
      groups; ///< Burst groups in launch order.
  std::array<std::array<uint8_t, RadialGroup::SAMPLES - 1>, RIPPLE_BURST_GROUPS>
      valid_cells{};             ///< Finalized endpoint-pair cell validity.
  float origin_cells = 0.0f;     ///< Current grid origin in cells.
  float phase_step_cells = 0.0f; ///< Wavefront advance in cells per frame.
  uint8_t count = 0;             ///< Active group count.
  bool enabled = false; ///< Whether the parameters admit radial interpolation.
  bool validity_ready =
      false; ///< Whether the endpoint-pair validity was baked.
};

/** @brief Active ripple kernels in launch order. */
struct PreparedRipples {
  std::array<Surface::PreparedRipple,
             RIPPLE_BURST_GROUPS * RIPPLE_WAVES_PER_BURST>
      waves;         ///< Active kernels.
  uint8_t count = 0; ///< Active wave count.
  bool defer_cosines =
      false; ///< Individual cosine bands are needed only for a sequential fallback.
};

/** @brief Optional cosine support for each consecutive center in launch order. */
struct RippleGroupBands {
  std::array<RippleKernel::GroupSupport, RIPPLE_BURST_GROUPS>
      groups; ///< Center bands.
  std::array<RippleKernel::AngularSupport,
             RIPPLE_BURST_GROUPS * RIPPLE_WAVES_PER_BURST>
      angular; ///< Wavelet bands in launch order.
  /// Contiguous live wave interval for a burst group.
  struct ActiveRange {
    /// Maximum travel plus the pole exclusion.
    float pole_margin = RippleKernel::POLE_EXCLUSION + 1e-6f;
    uint8_t first = 0; ///< First active wave index in the group.
    uint8_t end = 0;   ///< One past the last active wave index.
  };
  std::array<ActiveRange, RIPPLE_BURST_GROUPS> active; ///< Active group ranges.
  double inverse_width = 0; ///< Shared half-width reciprocal, zero on fallback.
  uint8_t count = 0;        ///< Prepared groups; zero beyond capacity.
};

/** @brief Prepares exact group boundaries and conservative support.
 * @param prepared Wave kernels in launch order.
 * @return Groups with support and pole margins. */
HS_SIZE_FLASH_MEMBER inline RippleGroupBands
ripple_group_bands(const PreparedRipples &prepared) {
  RippleGroupBands result;
  bool ordered = true;
  uint8_t i = 0;
  while (i < prepared.count) {
    if (result.count == result.groups.size()) {
      result.count = 0;
      return result;
    }
    auto &range = result.active[result.count];
    auto &group = result.groups[result.count++];
    const auto &center = prepared.waves[i].ripple.center;
    float preceding_travel = 0.0f;
    float near_angle = math::PI_F, far_angle = 0.0f;
    do {
      const auto &wave = prepared.waves[i++].ripple;
      auto &angular = result.angular[i - 1];
      angular = RippleKernel::AngularSupport::prepare(wave);
      if (wave.amplitude > RippleKernel::NEGLIGIBLE_AMPLITUDE) {
        if (prepared.defer_cosines) {
          near_angle = fminf(near_angle, angular.near);
          far_angle = fmaxf(far_angle, angular.far);
        } else {
          RippleKernel::include_support(group.near, group.far, wave);
        }
        ordered &= wave.decay == 0 &&
                   angular.half_width == result.angular[0].half_width &&
                   wave.phase >= 0.0f && wave.phase <= math::PI_F &&
                   angular.half_width <= math::PI_F;
        if (!range.end) {
          range.first = i - 1;
        } else {
          const auto &previous = result.angular[range.end - 1];
          ordered &= range.end == i - 1 && previous.far >= angular.far &&
                     previous.near - preceding_travel >= angular.near;
        }
        // Bound the wavelet peak, exponential approximation and radial addition.
        preceding_travel = wave.amplitude * 1.00002f + 1e-6f;
        range.pole_margin += preceding_travel;
        range.end = i;
      }
    } while (
        i < prepared.count &&
        RippleKernel::same_center(prepared.waves[i].ripple.center, center));
    if (prepared.defer_cosines && range.end) {
      group.near = near_angle <= 0.0f ? 1.0f : cosf(near_angle);
      group.far = far_angle >= math::PI_F ? -1.0f : cosf(far_angle);
    }
    // Cosine is 1-Lipschitz. Include fast_acos error and endpoint rounding.
    constexpr float MARGIN = static_cast<float>(math::FAST_ACOS_MAX_ERROR) +
                             2.0f * std::numeric_limits<float>::epsilon();
    group.near += MARGIN;
    group.far -= MARGIN;
    if (group.near >= 1.0f)
      group.near = std::numeric_limits<float>::infinity();
    if (group.far <= -1.0f)
      group.far = -std::numeric_limits<float>::infinity();
    group.end = i;
  }
  if (ordered && result.count)
    result.inverse_width =
        1.0 / static_cast<double>(result.angular[0].half_width);
  return result;
}

/** @brief Exact waves and their conservative group bounds. */
struct SupportedRipples {
  PreparedRipples ripples; ///< Active kernels in launch order.
  RippleGroupBands support = ripple_group_bands(ripples); ///< Prepared bands.
};

/** @brief Applies prepared waves in launch order.
 * @param input Unit direction.
 * @param prepared Prepared wave kernels.
 * @param track_path Whether to accumulate angular travel.
 * @return Displaced direction and travel. */
HS_HOT_FLASH_MEMBER inline SurfaceResult
sequential_ripples(const math::Vector &input, const PreparedRipples &prepared,
                   bool track_path) {
  return RippleKernel::sequential<SurfaceResult>(
      input,
      [&](uint8_t index) HS_HOT_INLINE {
        auto wave = prepared.waves[index].ripple;
        if (prepared.defer_cosines &&
            wave.amplitude > RippleKernel::NEGLIGIBLE_AMPLITUDE)
          wave.sync();
        return wave;
      },
      prepared.count, track_path);
}

/** @brief Groups consecutive waves sharing a center into one radial basis.
 * @param input Unit direction.
 * @param prepared Prepared wave kernels in launch order.
 * @param track_path Whether to accumulate angular travel.
 * @param support Optional precomputed cosine band for each consecutive center.
 * @return Displaced direction and travel. */
HS_HOT_ITCM_MEMBER inline SurfaceResult
grouped_ripples(const math::Vector &input, const PreparedRipples &prepared,
                bool track_path, const RippleGroupBands *support = nullptr) {
  if (support && !support->count)
    support = nullptr;
  return RippleKernel::grouped<SurfaceResult>(
      input,
      [&](uint8_t index) HS_HOT_INLINE -> const RippleKernel::Wave & {
        return prepared.waves[index].ripple;
      },
      prepared.count, track_path,
      [&]() HS_HOT_INLINE {
        return sequential_ripples(input, prepared, track_path);
      },
      support ? support->groups.data() : nullptr,
      support ? support->angular.data() : nullptr);
}

/** @brief Applies descending zero-decay waves in their original order.
 * @param input Unit sphere direction.
 * @param prepared Waves and their grouped bounds.
 * @param track_path Whether to accumulate displacement path length.
 * @return Displaced direction and any measured path length. */
HS_HOT_ITCM_MEMBER inline SurfaceResult
supported_ripples(const math::Vector &input, const SupportedRipples &prepared,
                  bool track_path = false) {
  const auto &ripples = prepared.ripples;
  const auto &bands = prepared.support;
  if (!bands.inverse_width)
    return grouped_ripples(input, ripples, track_path, &bands);
  SurfaceResult result{input, 0.0f};
  for (unsigned g = 0; g < bands.count; ++g) {
    const auto &range = bands.active[g];
    unsigned i = range.first;
    if (i == range.end)
      continue;
    const auto &center = ripples.waves[i].ripple.center;
    const auto &group = bands.groups[g];
    const auto start = result.sphere;
    const float cosine = math::dot(center, start);
    if (cosine > group.near || cosine < group.far)
      continue;
    float distance = math::fast_acos(cosine);
    const bool check_poles = distance <= range.pole_margin ||
                             distance >= math::PI_F - range.pole_margin;
    // The next near edge recedes farther than this wave can move the sample.
    while (i < range.end && distance < bands.angular[i].near)
      ++i;
    float angle = 0.0f;
    for (; i < range.end && distance <= bands.angular[i].far; ++i) {
      const auto &wave = ripples.waves[i].ripple;
      // The binary64 reciprocal product rounds to the binary32 quotient.
      const float offset = static_cast<float>(
          static_cast<double>(distance - wave.phase) * bands.inverse_width);
      const float t = 2.0f * offset;
      const float delta = wave.amplitude * (1.0f - t * t) *
                          math::fast_expf_normal_range(-0.5f * t * t);
      distance += delta;
      if (check_poles &&
          !(distance > RippleKernel::POLE_EXCLUSION &&
            distance < math::PI_F - RippleKernel::POLE_EXCLUSION) &&
          delta != 0.0f)
        return sequential_ripples(input, ripples, track_path);
      angle += delta;
      result.path_length += fabsf(delta);
    }
    if (angle != 0.0f &&
        !RippleKernel::rotate_group(start, center, angle, result.sphere))
      return sequential_ripples(input, ripples, track_path);
  }
  if (!track_path)
    result.path_length = 0.0f;
  return result;
}

/** @brief Evaluates a same-center wave sequence in radial coordinates.
 * @param distance Initial angular distance.
 * @param waves Prepared waves in launch order.
 * @param count Number of waves.
 * @return Net rotation and travel, or a negative path at a pole crossing. */
inline RadialTransfer radial_transfer(
    float distance,
    const std::array<Surface::PreparedRipple, RIPPLE_WAVES_PER_BURST> &waves,
    uint8_t count) {
  return RippleKernel::radial_transfer(
      distance,
      [&](uint8_t index) HS_HOT_INLINE -> const RippleKernel::Wave & {
        return waves[index].ripple;
      },
      count);
}

/** @brief Bakes cell validity after both endpoint curves are finalized.
 * @param tables Finalized curves; clear validity_ready before later edits. */
HS_FLASH_MEMBER inline void prepare_radial_validity(RadialTables &tables) {
  tables.validity_ready = false;
  for (uint8_t index = 0; index < tables.count; ++index) {
    const auto &group = tables.groups[index];
    auto &cells = tables.valid_cells[index];
    for (size_t cell = 0; cell < cells.size(); ++cell)
      cells[cell] = !(group.previous[cell].path < 0.0f ||
                      group.previous[cell + 1].path < 0.0f ||
                      group.current[cell].path < 0.0f ||
                      group.current[cell + 1].path < 0.0f);
  }
  tables.validity_ready = true;
}

/// Strength range qualified for radial interpolation.
inline constexpr std::array RADIAL_STRENGTH = {0.0f, 0.15f};
/// Thickness range qualified for radial interpolation, in radians.
inline constexpr std::array RADIAL_THICKNESS = {0.7f, 1.4f};
/// Period range qualified for radial interpolation, in frames.
inline constexpr std::array RADIAL_PERIOD = {60.0f, 143.0f};
/// Decay range qualified for radial interpolation.
inline constexpr std::array RADIAL_DECAY = {0.0f, 5.0f};

static_assert(
    [] {
      using Params = Surface::PeriodicRippleParams;
      const auto within = [](float Params::*member,
                             std::array<float, 2> range) {
        for (const auto &field : Params::FIELDS)
          if (field.member == member)
            return field.min >= range.front() && field.max <= range.back();
        return false;
      };
      return within(&Params::strength, RADIAL_STRENGTH) &&
             within(&Params::thickness, RADIAL_THICKNESS) &&
             within(&Params::decay, RADIAL_DECAY) &&
             within(&Params::period, {0.0f, RADIAL_PERIOD.back()});
    }(),
    "Ripple fields must stay within the qualified radial interpolation domain");

/** @brief Bakes radial endpoints, reusing bitwise-matching current curves.
 * @tparam Params Ripple controls.
 * @param params Current controls.
 * @param state Current scheduler state.
 * @param tables Persistent destination.
 * @param immutable_view Whether the curves remain immutable until the next bake. */
template <typename Params>
HS_HOT_FLASH_MEMBER inline void
prepare_radial_tables(const Params &params, const RippleState &state,
                      RadialTables &tables, bool immutable_view = false) {
  const uint8_t cached_count = tables.enabled ? tables.count : 0;
  tables.validity_ready = false;
  tables.count = 0;
  tables.enabled = params.strength >= RADIAL_STRENGTH.front() &&
                   params.strength <= RADIAL_STRENGTH.back() &&
                   params.thickness >= RADIAL_THICKNESS.front() &&
                   params.thickness <= RADIAL_THICKNESS.back() &&
                   params.period >= RADIAL_PERIOD.front() &&
                   params.period <= RADIAL_PERIOD.back() &&
                   params.decay >= RADIAL_DECAY.front() &&
                   params.decay <= RADIAL_DECAY.back();
  if (!tables.enabled)
    return;
  // Fixed-point phase keeps consecutive endpoint grids aligned through frame wrap.
  constexpr uint32_t SCALE = 65536;
  const auto advance = static_cast<uint32_t>(
      (RadialGroup::SAMPLES - 1) / params.period * SCALE + 0.5f);
  const uint32_t old_phase = ((state.frames - 1) * advance) % SCALE;
  const uint32_t next_phase = old_phase + advance;
  const size_t offset = next_phase / SCALE;
  const float old_origin = float(old_phase) / SCALE;
  const bool same_grid = tables.origin_cells == old_origin;
  tables.origin_cells = float(next_phase % SCALE) / SCALE;
  tables.phase_step_cells = float(advance) / SCALE;
  const auto sample = [](size_t index, float origin, const auto &waves,
                         uint8_t count) {
    const float distance =
        (index + origin) * (math::PI_F / (RadialGroup::SAMPLES - 1));
    return distance <= math::PI_F ? radial_transfer(distance, waves, count)
                                  : RadialTransfer{0.0f, -1.0f};
  };
  ScratchScope scratch(scratch_arena_a);
  auto &current_waves = *scratch_arena_a.make_default_initialized<
      std::array<std::array<Surface::PreparedRipple, RIPPLE_WAVES_PER_BURST>,
                 RIPPLE_BURST_GROUPS>>();
  auto &current_keys = *scratch_arena_a.make_default_initialized<
      std::array<RadialCurveKey, RIPPLE_BURST_GROUPS>>();
  for (uint32_t lag = RIPPLE_BURST_GROUPS; lag > 0; --lag) {
    const uint32_t burst = state.burst_count - lag;
    std::array<Surface::PreparedRipple, RIPPLE_WAVES_PER_BURST> previous;
    auto &current = current_waves[tables.count];
    RadialCurveKey previous_key{
        {params.period, params.strength, params.decay, params.thickness}};
    auto &current_key = current_keys[tables.count];
    current_key.shape = previous_key.shape;
    uint8_t previous_count = 0, current_count = 0;
    float attack_rate = 1.0f;
    for (size_t i = 0; i < RIPPLE_WAVES_PER_BURST; ++i) {
      const auto &wave = state.waves[wave_slot(burst, i)];
      if (wave.burst != burst)
        continue;
      if (wave.age >= 0.0f && wave.age < params.period) {
        current_key.ages[current_count] = wave.age;
        current[current_count++] = Surface::prepare_ripple(
            params, wave.age / params.period, math::Y_AXIS);
      }
      const float previous_age = wave.age - 1.0f;
      const float knee =
          params.period / Surface::RIPPLE_ATTACK_RATE - previous_age;
      if (knee > 0.0f && knee < 1.0f)
        attack_rate = 1.0f / knee;
      if (previous_age >= 0.0f && previous_age < params.period) {
        previous_key.ages[previous_count] = previous_age;
        previous[previous_count++] = Surface::prepare_ripple(
            params, previous_age / params.period, math::Y_AXIS);
      }
    }
    if (!previous_count && !current_count)
      continue;
    auto &group = tables.groups[tables.count];
    group.attack_rate = attack_rate;
    group.cos_near = -1.0f;
    group.cos_far = 1.0f;
    bool active = false;
    const auto include_support = [&](const auto &waves, uint8_t count) {
      for (uint8_t i = 0; i < count; ++i) {
        const auto &wave = waves[i].ripple;
        if (wave.amplitude <= RippleKernel::NEGLIGIBLE_AMPLITUDE)
          continue;
        active = true;
        RippleKernel::include_support(group.cos_near, group.cos_far, wave);
      }
    };
    include_support(previous, previous_count);
    include_support(current, current_count);
    if (!active)
      continue;
    ++tables.count;
    group.center = params.random_center
                       ? ripple_center(state.seed, burst)
                       : Surface::prepare_ripple_center(params);
    previous_key.count = previous_count;
    current_key.count = current_count;
    std::fill_n(group.previous.begin(), offset, RadialTransfer{0.0f, -1.0f});
    bool reused = false;
    for (uint8_t cached = 0; cached < cached_count; ++cached)
      if (same_grid &&
          previous_key.matches(tables.groups[cached].current_key)) {
        std::memcpy(group.previous.data() + offset,
                    tables.groups[cached].current.data(),
                    (RadialGroup::SAMPLES - offset) * sizeof(RadialTransfer));
        reused = true;
        break;
      }
    if (!reused)
      for (size_t i = offset; i < RadialGroup::SAMPLES; ++i)
        group.previous[i] =
            sample(i - offset, old_origin, previous, previous_count);
  }
  for (uint8_t group_index = 0; group_index < tables.count; ++group_index) {
    auto &group = tables.groups[group_index];
    for (size_t i = 0; i < RadialGroup::SAMPLES; ++i)
      group.current[i] =
          sample(i, tables.origin_cells, current_waves[group_index],
                 current_keys[group_index].count);
    if (group.attack_rate > 1.0f && params.decay > 0.0f) {
      constexpr float MAX_ATTENUATION_DRIFT = 0.005f / RIPPLE_BURST_GROUPS;
      // One minus exp(-x) is bounded by x over the outward phase step.
      const float attenuation = params.decay * (math::PI_F / params.period);
      const float max_advance = 1.0f - 1.0f / group.attack_rate;
      const float scale = attenuation * max_advance;
      for (size_t i = 0; i < RadialGroup::SAMPLES; ++i) {
        const float travel =
            fmaxf(group.previous[i].path, group.current[i].path);
        if (travel * scale > MAX_ATTENUATION_DRIFT)
          group.previous[i] = {0.0f, -1.0f};
      }
    }
    group.current_key = current_keys[group_index];
  }
  if (immutable_view)
    prepare_radial_validity(tables);
}

/** @brief Spatial and temporal interpolation weights for a sampled column. */
struct RadialBlend {
  const RadialTables *tables = nullptr; ///< Admitted tables for the column.
  float shift = 0.0f;                   ///< Grid offset in cells.
  std::array<float, RIPPLE_BURST_GROUPS>
      weights{}; ///< Current endpoint weights.

  /** @brief Prepares the blend for each active burst group.
   * @param source Optional admitted tables.
   * @param fraction Current endpoint fraction. */
  RadialBlend(const RadialTables *source, float fraction) {
    if (!source || !source->enabled)
      return;
    tables = source;
    shift = source->phase_step_cells * (1.0f - fraction) - source->origin_cells;
    for (uint8_t i = 0; i < source->count; ++i)
      weights[i] = fminf(1.0f, fraction * source->groups[i].attack_rate);
  }
};

/** @brief Attempts interpolated radial curves without exact fallback.
 * @param input Unit direction.
 * @param track_path Whether to accumulate angular travel.
 * @param blend Radial interpolation state for this column.
 * @param result Receives displaced direction and travel on success.
 * @return Whether every transfer was admitted. */
HS_HOT_ITCM_MEMBER inline bool try_radial_ripples(const math::Vector &input,
                                                  bool track_path,
                                                  const RadialBlend &blend,
                                                  SurfaceResult &result) {
  result = {input, 0.0f};
  const auto *tables = blend.tables;
  if (!tables)
    return false;
  for (uint8_t group_index = 0; group_index < tables->count; ++group_index) {
    const auto &group = tables->groups[group_index];
    const math::Vector start = result.sphere;
    const float distance_cos = math::dot(group.center, start);
    if (distance_cos > group.cos_near || distance_cos < group.cos_far)
      continue;
    const float distance = math::fast_acos(distance_cos);
    RadialTransfer transfer;
    if (!RippleKernel::sample_transfer(
            group.previous, group.current, distance, blend.weights[group_index],
            track_path, transfer,
            tables->validity_ready ? tables->valid_cells[group_index].data()
                                   : nullptr,
            blend.shift))
      return false;
    if (track_path)
      result.path_length += transfer.path;
    if (transfer.angle == 0.0f)
      continue;
    if (!RippleKernel::rotate_radial_group(start, group.center, distance_cos,
                                           transfer.angle, result.sphere))
      return false;
  }
  return true;
}

/** @brief Attempts a radial transfer for one column fraction.
 * @param input Unit direction.
 * @param track_path Whether to accumulate angular travel.
 * @param tables Optional current-owned transfer curves.
 * @param fraction Current endpoint fraction.
 * @param result Receives the displaced direction and travel on success.
 * @return Whether every transfer was admitted. */
HS_HOT_INLINE inline bool try_radial_ripples(const math::Vector &input,
                                             bool track_path,
                                             const RadialTables *tables,
                                             float fraction,
                                             SurfaceResult &result) {
  return try_radial_ripples(input, track_path, RadialBlend{tables, fraction},
                            result);
}

/** @brief Applies radial curves, restarting exact fallback from the input.
 * @tparam Fallback Exact-kernel callable.
 * @param input Unit direction.
 * @param track_path Whether to accumulate angular travel.
 * @param tables Optional current-owned transfer curves.
 * @param fraction Current endpoint weight.
 * @param fallback Resolves the original input with exact kernels.
 * @return Displaced direction and travel. */
template <typename Fallback>
HS_HOT_INLINE inline SurfaceResult
radial_ripples(const math::Vector &input, bool track_path,
               const RadialTables *tables, float fraction,
               const Fallback &fallback) {
  SurfaceResult result;
  if (try_radial_ripples(input, track_path, tables, fraction, result))
    return result;
  return fallback(input);
}

/** @brief Applies radial curves with caller-prepared exact fallback kernels.
 * @param input Unit direction.
 * @param prepared Current column's exact wave kernels.
 * @param track_path Whether to accumulate angular travel.
 * @param tables Optional current-owned transfer curves.
 * @param fraction Current endpoint weight.
 * @return Displaced direction and travel. */
HS_HOT_INLINE inline SurfaceResult
radial_ripples(const math::Vector &input, const PreparedRipples &prepared,
               bool track_path, const RadialTables *tables, float fraction) {
  return radial_ripples(input, track_path, tables, fraction,
                        [&](const math::Vector &original) HS_HOT_INLINE {
                          return grouped_ripples(original, prepared,
                                                 track_path);
                        });
}

/** @brief Prepares the active wave kernels.
 * @tparam Params Ripple controls.
 * @param params Current controls.
 * @param state Scheduler state.
 * @param defer_cosines Whether grouped support will be computed before sampling.
 * @param cache Optional cache of random burst centers.
 * @return Active kernels in launch order. */
template <typename Params>
HS_HOT_FLASH_MEMBER inline PreparedRipples
prepare_ripples(const Params &params, const RippleState &state,
                bool defer_cosines = false,
                const BurstCenters *cache = nullptr) {
  PreparedRipples result;
  const bool cached = cache && cache->matches(state);
  result.defer_cosines = defer_cosines;
  const double inverse_period =
      params.period > 0.0f ? 1.0 / static_cast<double>(params.period) : 0.0;
  for (uint32_t lag = RIPPLE_BURST_GROUPS; lag > 0; --lag) {
    const uint32_t burst = state.burst_count - lag;
    math::Vector center;
    bool center_ready = false;
    for (size_t i = 0; i < RIPPLE_WAVES_PER_BURST; ++i) {
      const auto &wave = state.waves[wave_slot(burst, i)];
      if (wave.age < 0.0f || wave.age >= params.period || wave.burst != burst)
        continue;
      if (!center_ready) {
        if (!params.random_center)
          center = Surface::prepare_ripple_center(params);
        else if (cached)
          center = cache->centers[burst % RIPPLE_BURST_GROUPS];
        else
          center = ripple_center(state.seed, burst);
        center_ready = true;
      }
      result.waves[result.count++] = Surface::prepare_ripple_at_progress(
          params,
          static_cast<float>(static_cast<double>(fabsf(wave.age)) *
                             inverse_period),
          center, !defer_cosines);
    }
  }
  return result;
}

} // namespace Pullback::SphereAnimation
