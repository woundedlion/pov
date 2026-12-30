/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

#include "core/platform/build_features.h"

#if HS_ENABLE_CHAIN_INTERPRETER

#include "core/pattern/noise.h"
#include "core/render/pullback/operators/model.h"
#include "core/render/pullback/stage.h"
#include "core/render/pullback/runtime_seeds.h"
#include "core/render/pullback/spatial_walk.h"
#include "core/render/spacetime/field.h"

/**
 * @file common.h
 * @brief Vocabulary the per-family operator headers share: instance-owned
 *        clocks and noise fields, and the shared noise-basis value table.
 */

namespace Pullback {

namespace Interp {

/**
 * @brief Typed operator models; make_operator_descriptor() erases each into
 *        one OPERATOR_TABLE entry.
 * @details Every model declares this contract (optional members marked):
 * - `ID` — `const char *` stable versioned operator id, unique in the table.
 * - `NAME` — `const char *` display name, unique in the table.
 * - `Input`, `Output` — canonical carriers; the family rank may not decrease.
 * - `Params` — trivially copyable family block with default member values;
 *   its `FIELDS` (`Field<Params>` array) lists the float fields and the
 *   optional `TOPOLOGY` (`TopologyField<Params>` array) its structural enum8s.
 * - `EXTRA_SCHEMA`, `extra_address`, `sample_extra`: optional Params hooks for
 *   additional schema fields, erased addresses and parameter interpolation.
 * - `set_enum_blend(const std::optional<EnumBlend> &)` and
 *   `field_sources(std::string_view)`: optional Params hooks for preview
 *   selector blends and the planar-kind mask of a field id.
 * - `temporal_hold_field`: optional fields whose change keeps one evaluation
 *   at the column-sampled params instead of one per endpoint.
 * - `State` — default-constructible instance state; usually inherited from
 *   ValueStateModel, PhaseClockModel or StatelessModel. State may cache
 *   parameter-derived resources in `prepare`.
 * - `Prepared` — trivially destructible per-frame block built by `prepare`.
 * - `init(State &, InstanceId)` — instance-state initialization.
 *   `ValueStateModel` supplies a default.
 * - Specialize `RuntimeStateCodec<State>` in `snapshot.h` for state that
 *   must survive a snapshot. The primary template captures nothing.
 * - `migrate(State &dst, const State &src, InstanceId)` — clones into a fresh
 *   `dst`; returns Status.
 * - `advance(State &, const Params &)` — steps per-frame clocks.
 * - `modulation_key(const State &)` — optional source instance label.
 * - `fold_strength(const Params &)` — optional conservative fold advisory strength, or infinity.
 * - Free `temporal_interval(const State &, const State &)` and
 *   `temporal_sample` overloads — optional retained clock intervals and
 *   column-time state sampling.
 * - `prepare(const FrameContext &, const Params &, const State &)` — returns
 *   the frame's `Prepared`. A model reading its source's lattice declares it
 *   with a trailing `const TranslationLattice &` instead; an entry's source
 *   is `ChainProgram::lattice_source`.
 * - `run(const Input &, const FrameContext &, const Params &,
 *   const Prepared &)` — returns the per-sample `Output`. Models declaring
 *   `FRAGMENT_INPUT` omit `run`.
 * - `FRAGMENT_INPUT` and `apply(float, const Fragment &, const Prepared &)`
 *   — optional material hook. The runtime forwards the input carrier and
 *   the paired source calls `apply` for each visible hit.
 *   `fragment_requirement(const Params &)` optionally narrows the input
 *   convention for the selected controls.
 * - `FRAGMENT_OUTPUT` and `FRAGMENTS` (`FragmentSource`) — optional producer
 *   hooks for an adjacent material. The source state must be clockless
 *   and its output must be a field sample.
 * - `history_continuous(const Params &, const Params &)` — optional endpoint
 *   compatibility check for column-time sampling.
 * - `sample(const PlaneSample &, const Params &, const Prepared &)` and
 *   `finish_source(const PlaneSample &, float, const Params &, const FrameContext &)`
 *   — optional pair for raw planar sampling followed by weighting and
 *   coverage during source-morph preview.
 * - `blend_source_fields(const FieldSample &, const FieldSample &, float)`
 *   — optional, FIELD output only. Blends two evaluated `run` samples during
 *   source-morph preview when the model has no `sample`/`finish_source` pair.
 * - `plane_bound(const Params &, float input_bound)` — required when `Output`
 *   is PlaneSample: output magnitude bound given the input's; optionally with
 *   a trailing `const TranslationLattice &` of its source.
 * - `translation_lattice(const Params &)` — optional; the translation symmetry
 *   the output reports to the entries whose source it is.
 * - `validate(const Params &)` — optional; admission warning or null. A model
 *   declaring it must SNAP every field or declare `ADMISSIBILITY_CONVEXITY`.
 * - `ADMISSIBILITY_CONVEXITY` — optional non-empty string stating the
 *   convexity contract of the admissible parameter set.
 * - `EDGE_DISTANCE_AVAILABLE` — optional, default false; a projection's plane
 *   carries edge distance downstream.
 * - `edge_distance_available(const Params &)` — optional override for a
 *   projection whose cut distances depend on the selected layout.
 * - `requires_edge_distance(const Params &)` — optional bool predicate;
 *   whether the selected topology consumes projection edge distance.
 * - `APPROXIMATE`, `ORACLE`, `METRICS`, `NON_FLOATING_FIELDS_EXACT` —
 *   optional approximation metadata; an approximate operator declares an
 *   oracle and metrics including a final framebuffer bound.
 * - `validate_frame`, `project` — projection-family hooks: frame-policy check
 *   and the per-family local-direction projection.
 */
namespace Op {

/** @brief Requests path-length measurement from a spatial kernel. */
inline constexpr bool MEASURE_PATH_LENGTH = true;
/** @brief Requests edge-distance measurement from a projection. */
inline constexpr bool MEASURE_EDGE_DISTANCE = true;

using SphereAnimation::WALK_OPTIONS;
using SphereAnimation::SpatialWalkState;
using SphereAnimation::SpatialWalkInterval;
using SphereAnimation::init_walk;
using SphereAnimation::advance_walk;
using SphereAnimation::temporal_interval;
using SphereAnimation::temporal_sample;

/** @brief One wrapped phase clock.
 * @details Column-time samples may lie outside [0, `Period`).
 * @tparam Period Phase period. */
template <float Period> struct PeriodicPhase {
  float phase = 0.0f; ///< Phase modulo `Period`.
};

/** @brief Prepares the clock between consecutive endpoints.
 * @tparam Period Phase period.
 * @param from Previous state.
 * @param to Current state.
 * @return Prepared interval. */
template <float Period>
inline Spacetime::ClockInterval
temporal_interval(const PeriodicPhase<Period> &from,
                  const PeriodicPhase<Period> &to) {
  return {from.phase, to.phase, Period};
}

/** @brief Applies the prepared clock to a column state.
 * @tparam Period Phase period.
 * @tparam Params Operator parameter block.
 * @param out Copy of the current state.
 * @param interval Prepared frame interval.
 * @param fraction Frame fraction in [0, 1]. */
template <float Period, typename Params>
inline void temporal_sample(PeriodicPhase<Period> &out,
                            const Spacetime::ClockInterval &interval,
                            const Params &, float fraction) {
  out.phase = interval.sample(fraction);
}

/** @brief Instance state of the noise-driven operators: the owned field plus
    the loop phase PhaseClockModel advances. */
struct NoisePhaseState : PeriodicPhase<1.0f> {
  FastNoiseLite noise;    ///< Instance-owned noise field.
  int32_t noise_seed = 0; ///< Seed of `noise`.
};

/** @brief Value-state operator with one normalized loop clock. */
template <typename StateT> struct PhaseClockModel : ValueStateModel<StateT> {
  template <typename Params>
  static void advance(StateT &state, const Params &params) {
    if constexpr (requires { params.noise_time_rate; })
      state.phase = Pattern::advance_noise_phase(state.phase, params);
    else
      state.phase = Pattern::advance_turn_phase(state.phase, params.speed);
  }
};

/**
 * @brief Seeds the instance noise field from the instance hash.
 * @param state Noise state to initialise.
 * @param id Chain-entry identity; `stable_hash` becomes the seed.
 */
inline void init_noise_phase(NoisePhaseState &state, InstanceId id) {
  state.noise_seed = static_cast<int32_t>(id.stable_hash);
  init_effect_noise(state.noise, state.noise_seed);
}

/** @brief Noise-basis topology values, in math::NoiseBasis order. */
inline constexpr auto &NOISE_BASIS_IDS = math::NOISE_BASIS_IDS;
static_assert(std::size(NOISE_BASIS_IDS) ==
              static_cast<size_t>(math::NoiseBasis::RIDGED3) + 1);

/**
 * @brief Bounds a noise-driven operator's basis enum8.
 * @details Per-pixel basis switches rely on this check and carry no guard.
 * @param basis Raw `math::NoiseBasis` value.
 */
inline void check_noise_basis(uint8_t basis) {
  HS_CHECK(basis <= static_cast<uint8_t>(math::NoiseBasis::RIDGED3),
           "pullback operator: invalid noise basis");
}

} // namespace Op

} // namespace Interp

} // namespace Pullback

#endif // HS_ENABLE_CHAIN_INTERPRETER
