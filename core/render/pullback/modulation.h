/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

#include "core/color/modulation.h"
#include "core/control/fields.h"
#include "core/render/pullback/fields.h"
#include "core/pattern/noise.h"
#include "core/pattern/sources.h"
#include "core/pattern/sphere_lut.h"
#include "core/render/pullback/runtime_seeds.h"
#include <array>
#include <span>
#include <variant>
#include <string_view>
#include <utility>

/** @file modulation.h
 * @brief Sphere modulation validation, scheduling and owned resources. */

namespace Pullback::Modulation {
/// Warning for a refused modulation recipe.
inline constexpr const char *INVALID_CONFIGURATION =
    "invalid modulation configuration";
using Config = ColorModulation::Config; ///< Canonical passive configuration.
/** @brief The selected source's versioned clock. */
struct State {
  Pattern::SourceKind source = Pattern::SourceKind::NOISE; ///< Clock recipe.
  uint16_t version = ColorModulation::RECIPE_VERSION;      ///< Recipe version.
  Pattern::PhaseState phase; ///< Selected source phase in turns.
  bool initialized = false;  ///< Whether the source was initialized.
  constexpr bool operator==(const State &) const = default;
};
/** @brief Tests a source recipe, including disabled configurations.
 * @param config Canonical recipe.
 * @return Whether parameters and the selected strategy are admitted. */
inline bool valid(const Config &config) {
  if (config.version != ColorModulation::RECIPE_VERSION ||
      !ColorModulation::valid(config.mechanic) ||
      config.evaluation > Pattern::Evaluation::BAKED_CUBE)
    return false;
  bool admitted = false;
  float band = 0.0f;
  float limit = Pattern::MAX_BAKED_AXIAL_FREQUENCY;
  switch (config.source) {
  case Pattern::SourceKind::DISPLACEMENT:
    return true;
  case Pattern::SourceKind::NOISE:
    admitted = Pattern::SphereNoise::valid(config.noise);
    band = config.noise.scale;
    limit = Pattern::MAX_BAKED_NOISE_SCALE;
    break;
  case Pattern::SourceKind::DIRECTIONAL_SINE:
    admitted = Pattern::DirectionalSine::valid(config.sine);
    band = config.sine.frequency;
    break;
  case Pattern::SourceKind::SPHERE_INTERFERENCE:
    admitted = Pattern::SphereInterference::valid(config.interference);
    band =
        fmaxf(config.interference.frequency, config.interference.frequency_b);
    break;
  case Pattern::SourceKind::SPHERE_SMOOTH_GRID:
    admitted = Pattern::SphereSmoothGrid::valid(config.grid);
    band = config.grid.frequency + config.grid.frequency_b;
    break;
  }
  return admitted && (config.evaluation != Pattern::Evaluation::BAKED_CUBE ||
                      band <= limit);
}
/** @brief Initializes the selected source clock.
 * @param config Source recipe.
 * @return Initialized typed source state. */
inline State init(const Config &config) {
  HS_CHECK(valid(config), "invalid modulation initialization recipe");
  Pattern::PhaseState phase;
  switch (config.source) {
  case Pattern::SourceKind::DISPLACEMENT:
    break;
  case Pattern::SourceKind::NOISE:
    phase = Pattern::SphereNoise::init_state(config.noise);
    break;
  case Pattern::SourceKind::DIRECTIONAL_SINE:
    phase = Pattern::DirectionalSine::init_state(config.sine);
    break;
  case Pattern::SourceKind::SPHERE_INTERFERENCE:
    phase = Pattern::SphereInterference::init_state(config.interference);
    break;
  case Pattern::SourceKind::SPHERE_SMOOTH_GRID:
    phase = Pattern::SphereSmoothGrid::init_state(config.grid);
    break;
  }
  return {config.source, config.version, phase, true};
}
/** @brief Adopts source identity without reinterpreting clocks.
 * @param state Scheduled source state.
 * @param config Current configuration. */
HS_SIZE_FLASH_MEMBER inline void synchronize(State &state,
                                             const Config &config) {
  HS_CHECK(valid(config), "invalid modulation synchronization recipe");
  if (!state.initialized || state.source != config.source ||
      state.version != config.version)
    state = init(config);
}
/** @brief Advances the selected clock once, including disabled recipes.
 * @param state Scheduled source state.
 * @param config Current controls. */
inline void advance(State &state, const Config &config) {
  synchronize(state, config);
  switch (config.source) {
  case Pattern::SourceKind::DISPLACEMENT:
    break;
  case Pattern::SourceKind::NOISE:
    state.phase = Pattern::SphereNoise::advance(state.phase, config.noise);
    break;
  case Pattern::SourceKind::DIRECTIONAL_SINE:
    state.phase = Pattern::DirectionalSine::advance(state.phase, config.sine);
    break;
  case Pattern::SourceKind::SPHERE_INTERFERENCE:
    state.phase =
        Pattern::SphereInterference::advance(state.phase, config.interference);
    break;
  case Pattern::SourceKind::SPHERE_SMOOTH_GRID:
    state.phase = Pattern::SphereSmoothGrid::advance(state.phase, config.grid);
    break;
  }
}
/** @brief Topology equality required for endpoint color interpolation.
 * @param a Previous recipe.
 * @param b Current recipe.
 * @return Whether both endpoints have identical topology. */
HS_SIZE_FLASH_MEMBER inline bool same_topology(const Config &a,
                                               const Config &b) {
  return a.enabled == b.enabled && a.source == b.source &&
         a.version == b.version && a.evaluation == b.evaluation &&
         a.mechanic.kind == b.mechanic.kind;
}
/** @brief Checks an unchanged directional sine recipe.
 * @param a Previous recipe.
 * @param b Current recipe.
 * @return Whether both endpoints share every wave control. */
HS_FLASH_MEMBER inline bool sine_phase_compatible(const Config &a,
                                                  const Config &b) {
  return b.evaluation == Pattern::Evaluation::DIRECT && a.sine == b.sine;
}
/** @brief Checks recipes admitted by column-phase color sampling.
 * @param a Previous recipe.
 * @param b Current recipe.
 * @return Whether the spatial recipe supports continuous column-phase sampling. */
inline bool phase_compatible(const Config &a, const Config &b) {
  if (!same_topology(a, b))
    return false;
  if (b.source == Pattern::SourceKind::DISPLACEMENT)
    return true;
  if (b.source == Pattern::SourceKind::NOISE)
    return b.evaluation == Pattern::Evaluation::BAKED_CUBE ||
           (b.evaluation == Pattern::Evaluation::DIRECT && a.noise == b.noise &&
            a.seed == b.seed);
  if (b.source == Pattern::SourceKind::DIRECTIONAL_SINE)
    return sine_phase_compatible(a, b);
  return b.source == Pattern::SourceKind::SPHERE_SMOOTH_GRID &&
         b.evaluation == Pattern::Evaluation::DIRECT && a.grid == b.grid;
}
/** @brief Checks unchanged axial recipes in either evaluation.
 * @param a Previous recipe.
 * @param b Current recipe.
 * @return Whether a sine, interference or smooth-grid recipe keeps every wave
 *         control, so its column phase interpolates. */
inline bool axial_phase_compatible(const Config &a, const Config &b) {
  if (!same_topology(a, b))
    return false;
  switch (b.source) {
  case Pattern::SourceKind::DIRECTIONAL_SINE:
    return a.sine == b.sine;
  case Pattern::SourceKind::SPHERE_INTERFERENCE:
    return a.interference == b.interference;
  case Pattern::SourceKind::SPHERE_SMOOTH_GRID:
    return a.grid == b.grid;
  case Pattern::SourceKind::NOISE:
  case Pattern::SourceKind::DISPLACEMENT:
    break;
  }
  return false;
}
/** @brief Checks direct configured-single noise endpoints whose generator
 *         controls or seed may differ.
 * @param a Previous recipe.
 * @param b Current recipe.
 * @return Whether both endpoints can be sampled at one column loop phase. */
inline bool noise_pair_compatible(const Config &a, const Config &b) {
  return same_topology(a, b) && b.source == Pattern::SourceKind::NOISE &&
         b.evaluation == Pattern::Evaluation::DIRECT &&
         a.noise.variant == Pattern::NoiseVariant::CONFIGURED_SINGLE &&
         b.noise.variant == Pattern::NoiseVariant::CONFIGURED_SINGLE &&
         a.noise.basis == b.noise.basis && a.noise.contrast == b.noise.contrast;
}
/** @brief Interpolates controls within one recipe topology.
 * @param a Previous controls.
 * @param b Current controls.
 * @param fraction Current weight.
 * @pre The source controls of both endpoints are valid.
 * @return Current topology, with continuous selected controls interpolated. */
inline Config interpolate(const Config &a, const Config &b, float fraction) {
  if (!same_topology(a, b))
    return b;
  if (fraction <= 0.0f)
    return a;
  if (fraction >= 1.0f)
    return b;
  Config result = b;
  result.mechanic.amount =
      hs::lerp(a.mechanic.amount, b.mechanic.amount, fraction);
  const auto blend_axis = [fraction](const math::Vector &start,
                                     const math::Vector &end) {
    if (start.x == end.x && start.y == end.y && start.z == end.z)
      return end;
    const auto start_unit = Pattern::SphereDirection::admit(start).value();
    const auto end_unit = Pattern::SphereDirection::admit(end).value();
    const auto blended = start_unit + (end_unit - start_unit) * fraction;
    return Pattern::SphereDirection::valid(blended) ? blended : end;
  };
  const auto wave = [&](const auto &start, const auto &end, auto &out) {
    out.axis = blend_axis(start.axis, end.axis);
    out.frequency = hs::lerp(start.frequency, end.frequency, fraction);
    out.offset = hs::lerp(start.offset, end.offset, fraction);
    out.speed = hs::lerp(start.speed, end.speed, fraction);
  };
  switch (b.source) {
  case Pattern::SourceKind::DISPLACEMENT:
    break;
  case Pattern::SourceKind::NOISE:
    if (a.noise.basis == b.noise.basis && a.noise.variant == b.noise.variant) {
      result.noise.scale =
          Control::apply_curve(Control::FieldCurve::LOG_POSITIVE, a.noise.scale,
                               b.noise.scale, fraction);
      result.noise.speed = hs::lerp(a.noise.speed, b.noise.speed, fraction);
      result.noise.contrast =
          hs::lerp(a.noise.contrast, b.noise.contrast, fraction);
    }
    break;
  case Pattern::SourceKind::DIRECTIONAL_SINE:
    wave(a.sine, b.sine, result.sine);
    break;
  case Pattern::SourceKind::SPHERE_INTERFERENCE:
    wave(a.interference, b.interference, result.interference);
    result.interference.axis_b =
        blend_axis(a.interference.axis_b, b.interference.axis_b);
    result.interference.frequency_b = hs::lerp(
        a.interference.frequency_b, b.interference.frequency_b, fraction);
    result.interference.offset_b =
        hs::lerp(a.interference.offset_b, b.interference.offset_b, fraction);
    break;
  case Pattern::SourceKind::SPHERE_SMOOTH_GRID:
    wave(a.grid, b.grid, result.grid);
    result.grid.axis_b = blend_axis(a.grid.axis_b, b.grid.axis_b);
    result.grid.frequency_b =
        hs::lerp(a.grid.frequency_b, b.grid.frequency_b, fraction);
    if (result.evaluation == Pattern::Evaluation::BAKED_CUBE &&
        result.grid.frequency + result.grid.frequency_b >
            Pattern::MAX_BAKED_AXIAL_FREQUENCY)
      result.grid.frequency_b =
          Pattern::MAX_BAKED_AXIAL_FREQUENCY - result.grid.frequency;
    result.grid.offset_b = hs::lerp(a.grid.offset_b, b.grid.offset_b, fraction);
    break;
  }
  return result;
}
/** @brief Immutable prepared source variant. */
using Source = std::variant<
    Pattern::SphereNoise::Prepared, Pattern::DirectionalSine::Prepared,
    Pattern::SphereInterference::Prepared, Pattern::SphereSmoothGrid::Prepared>;
/// Slots of the prepared source variant.
enum SourceSlot : size_t { NOISE, SINE, INTERFERENCE, GRID };
static_assert(std::variant_size_v<Source> == GRID + 1);
struct Prepared;
/// Prepared source callback accepting a normalized sphere direction.
using Evaluator = float (*)(const Prepared &, const Pattern::SphereDirection &);
/** @brief Identity of an immutable table and the evaluator that consumes it. */
struct ImmutableTable {
  /// Prepared source callback accepting a shared cube lookup tap.
  using TapEvaluator = float (*)(const Prepared &,
                                 const Pattern::SphereLutSample &);
  /// Direction-based evaluator.
  Evaluator evaluator;
  /// Evaluator reusing the caller's interpolation tap.
  TapEvaluator sample_tap;
};
/** @brief One endpoint's immutable source inputs and borrowed scalar table. */
struct Prepared {
  Config config; ///< Endpoint recipe and controls.
  State state;   ///< Endpoint source clock.
  Source source; ///< Prepared source, including an owned noise generator.
  Pattern::SphereLutView cube{nullptr, false}; ///< Optional scalar table.
  Evaluator evaluate = nullptr;                ///< Resolved sampler.
  const ImmutableTable *immutable_table =
      nullptr; ///< Borrowed for this evaluator.
};
namespace Detail {
/** @brief Samples configured unit-scale noise at its phase-zero loop point.
 * @param prepared Endpoint from the unit-frequency default noise generator.
 * @param direction Admitted sphere direction.
 * @return Signed noise scalar. */
inline float
sample_unit_noise_origin(const Prepared &prepared,
                         const Pattern::SphereDirection &direction) {
  const auto &v = direction.value();
  const math::Vector q{v.x + math::NOISE_LOOP_RADIUS, v.y, v.z};
  return Pattern::SphereNoise::sample_coordinate(
      q, std::get<NOISE>(prepared.source), true);
}
/** @brief Samples an immutable source at its registered variant index.
 * @tparam Sampler Built-in sphere sampler.
 * @tparam Index Active source variant.
 * @param prepared Prepared endpoint.
 * @param direction Admitted sphere direction.
 * @return The source scalar. */
template <typename Sampler, size_t Index>
inline float sample_direct(const Prepared &prepared,
                           const Pattern::SphereDirection &direction) {
  return Sampler::sample(direction, std::get<Index>(prepared.source));
}
/// Built-in evaluators in source variant order.
inline constexpr auto DIRECT_SAMPLERS = [] {
  std::array<Evaluator, std::variant_size_v<Source>> samplers{};
  samplers[NOISE] = &sample_direct<Pattern::SphereNoise, NOISE>;
  samplers[SINE] = &sample_direct<Pattern::DirectionalSine, SINE>;
  samplers[INTERFERENCE] =
      &sample_direct<Pattern::SphereInterference, INTERFERENCE>;
  samplers[GRID] = &sample_direct<Pattern::SphereSmoothGrid, GRID>;
  return samplers;
}();
} // namespace Detail
/** @brief Samples the prepared byte cube along an admitted direction.
 * @param prepared Endpoint source with cube storage.
 * @param direction Admitted unit coordinate.
 * @return Interpolated signed scalar. */
inline float sample_cube(const Prepared &prepared,
                         const Pattern::SphereDirection &direction) {
  return Pattern::sample_sphere_lut(prepared.cube, direction);
}
/** @brief Fills the missing corners of one noise cell.
 * @param prepared Borrowed mutable cache owned by the live or retained frame.
 * @param offset Top left index in the cube.
 * @details Quantized samples occupy [-127,127]. INT8_MIN marks an unvisited point. */
HS_HOT_ITCM_MEMBER inline void fill_noise_tap(const Prepared &prepared,
                                              int offset) {
  constexpr int n = Pattern::SphereLutView::FACE_STEPS;
  auto *table = const_cast<int8_t *>(prepared.cube.data);
  const auto &noise = std::get<NOISE>(prepared.source);
  for (int d : {0, 1, n, n + 1}) {
    const int i = offset + d;
    if (table[i] != INT8_MIN)
      continue;
    const auto direction = Pattern::sphere_face_direction(
        i / (n * n), Pattern::sphere_face_grid_coordinate(i % n),
        Pattern::sphere_face_grid_coordinate(i / n % n));
    const auto q = Pattern::SphereNoise::shift_coordinate(direction, noise);
    float s = noise.noise.get_noise_single_unit_default(q.x, q.y, q.z);
    if (noise.variant == Pattern::NoiseVariant::OCTAVE_CONTOUR)
      s = Pattern::noise_contrast(s, noise.contrast);
    table[i] = Pattern::encode_sphere_lut_sample(s);
  }
}
/** @brief Samples an eager or partially baked noise cube.
 * @param prepared Noise endpoint.
 * @param tap Four corners and interpolation weights.
 * @return Interpolated signed value. */
HS_HOT_INLINE inline float read_noise_tap(const Prepared &prepared,
                                          const Pattern::SphereLutSample &tap) {
  constexpr int n = Pattern::SphereLutView::FACE_STEPS;
  const auto *p = prepared.cube.data + tap.offset;
  if (p[0] == INT8_MIN || p[1] == INT8_MIN || p[n] == INT8_MIN ||
      p[n + 1] == INT8_MIN)
    fill_noise_tap(prepared, tap.offset);
  return tap.sample_data(prepared.cube.data);
}
/** @brief Samples a cube whose noise texels are populated on demand.
 * @param prepared Noise endpoint.
 * @param v Admitted direction.
 * @return Signed value. */
inline float sample_partial_noise(const Prepared &prepared,
                                  const Pattern::SphereDirection &v) {
  return read_noise_tap(prepared, Pattern::prepare_sphere_lut_sample(v));
}
/** @brief Defers moving simplex cube evaluation until a visible tap requests it.
 * @tparam Store Owner of the noise recipe and byte cube.
 * @param owner Persistent endpoint storage.
 * @param config Layer controls.
 * @param clock Current phase.
 * @return Prepared source borrowing the owner's storage. */
template <class Store>
const Prepared &prepare_visible(Store &owner, const Config &config,
                                const State &clock) {
  if (config.source != Pattern::SourceKind::NOISE ||
      config.evaluation != Pattern::Evaluation::BAKED_CUBE || !config.enabled ||
      (config.noise.speed == 0.f &&
       ColorModulation::active(config.enabled, config.mechanic)) ||
      config.noise.basis != math::NoiseBasis::SIMPLEX)
    return owner.prepare(config, clock);
  Config direct = config;
  direct.evaluation = Pattern::Evaluation::DIRECT;
  owner.prepare(direct, clock);
  owner.reset();
  auto &p = owner.prepared;
  p.config = config;
  owner.table.fill(INT8_MIN);
  p.cube = {owner.table.data(), true};
  p.evaluate = sample_partial_noise;
  return p;
}

/** @brief Samples one admitted direction without reading mutable controls.
 * @param prepared Endpoint source.
 * @param direction Admitted unit coordinate.
 * @return Signed scalar in [-1, 1]. */
inline float sample(const Prepared &prepared,
                    const Pattern::SphereDirection &direction) {
  HS_AUDIT_CHECK(prepared.evaluate);
  return Pattern::bounded_scalar(prepared.evaluate(prepared, direction));
}
/** @brief Samples two immutable endpoints at one admitted direction.
 * @param previous Retained endpoint.
 * @param current Current endpoint.
 * @param direction Shared admitted coordinate.
 * @return Retained scalar followed by current scalar. */
HS_HOT_INLINE inline std::pair<float, float>
sample_pair(const Prepared &previous, const Prepared &current,
            const Pattern::SphereDirection &direction) {
  if (&previous == &current) {
    const float scalar = sample(current, direction);
    return {scalar, scalar};
  }
  if (previous.evaluate == sample_cube && current.evaluate == sample_cube &&
      previous.cube.active && current.cube.active) {
    const auto tap = Pattern::prepare_sphere_lut_sample(direction);
    return {Pattern::bounded_scalar(tap.sample(previous.cube)),
            Pattern::bounded_scalar(tap.sample(current.cube))};
  }
  return {sample(previous, direction), sample(current, direction)};
}
/** @brief Complete spatial cache identity, independent of mechanic and palette. */
struct FieldIdentity {
  Pattern::SourceKind source;     ///< Source kind.
  uint16_t version;               ///< Source version.
  Pattern::Evaluation evaluation; ///< Evaluation layout selector.
  Pattern::NoiseParams noise;     ///< Noise parameters and generator selection.
  Pattern::SineParams sine;       ///< Directional sine parameters.
  Pattern::InterferenceParams interference; ///< Interference parameters.
  Pattern::GridParams grid;                 ///< Grid parameters.
  int32_t seed;                             ///< Generator seed.
  Pattern::PhaseState phase;                ///< Source state.
  uint16_t bake_layout_version =
      Pattern::SphereLutView::LAYOUT_VERSION; ///< Cube storage version.
  constexpr bool operator==(const FieldIdentity &) const = default;
};
namespace Detail {
/** @brief Visits common inputs and the selected source's recipe.
 * @tparam Target Configuration or identity receiving the visited fields.
 * @tparam Phase Const or mutable target phase.
 * @tparam Visitor Field comparison or assignment.
 * @param source Source configuration.
 * @param phase Source phase.
 * @param target Target fields.
 * @param target_phase Target phase.
 * @param visit Returns whether to continue visiting.
 * @return False for a stopped visit or an unknown source. */
template <typename Target, typename Phase, typename Visitor>
HS_HOT_INLINE inline bool
visit_field_inputs(const Config &source, const Pattern::PhaseState &phase,
                   Target &target, Phase &target_phase, Visitor visit) {
  if (!visit(source.source, target.source) ||
      !visit(source.version, target.version) ||
      !visit(source.evaluation, target.evaluation) ||
      !visit(phase, target_phase))
    return false;
  switch (source.source) {
  case Pattern::SourceKind::DISPLACEMENT:
    return true;
  case Pattern::SourceKind::NOISE:
    return visit(source.seed, target.seed) && visit(source.noise, target.noise);
  case Pattern::SourceKind::DIRECTIONAL_SINE:
    return visit(source.sine, target.sine);
  case Pattern::SourceKind::SPHERE_INTERFERENCE:
    return visit(source.interference, target.interference);
  case Pattern::SourceKind::SPHERE_SMOOTH_GRID:
    return visit(source.grid, target.grid);
  }
  return false;
}
} // namespace Detail

/** @brief Builds the selected source identity without dormant parameters.
 * @param config Endpoint configuration.
 * @param state Endpoint source state.
 * @return Complete source and bake identity. */
inline FieldIdentity field_identity(const Config &config, const State &state) {
  FieldIdentity identity{};
  Detail::visit_field_inputs(config, state.phase, identity, identity.phase,
                             [](const auto &input, auto &output) {
                               output = input;
                               return true;
                             });
  return identity;
}
/** @brief Keyed immutable source prepared for one modulation node. */
struct Endpoint {
  std::string_view key;     ///< Exact instance label.
  const Prepared *prepared; ///< Borrowed spatial source; null for displacement.
};

/** @brief Looks up a modulation source by exact instance label.
 * @param endpoints Prepared sources.
 * @param key Instance label.
 * @return Borrowed source, or null when absent or displacement-driven. */
inline const Prepared *find_endpoint(std::span<const Endpoint> endpoints,
                                     std::string_view key) {
  for (const auto &endpoint : endpoints)
    if (endpoint.key == key)
      return endpoint.prepared;
  return nullptr;
}

/** @brief Source controls of one authored modulation stage.
 * @tparam SourceV Source capability.
 * @tparam EvaluationV Spatial evaluation strategy.
 * @tparam DynamicV Whether presets may change source topology.
 * @tparam AllowDisplacement Whether presets may select path length instead. */
template <Pattern::SourceKind SourceV, Pattern::Evaluation EvaluationV,
          bool DynamicV = false, bool AllowDisplacement = false>
struct Params {
  constexpr bool operator==(const Params &) const = default;

  static constexpr auto SOURCE = SourceV;         ///< Source capability.
  static constexpr auto EVALUATION = EvaluationV; ///< Storage strategy.
  /// Whether the family can switch between its spatial source and displacement.
  static constexpr bool SPATIAL_OR_PATH = AllowDisplacement;
  static constexpr bool DYNAMIC =
      DynamicV; ///< Whether presets may change topology.
  static_assert(!AllowDisplacement ||
                (!DynamicV && SourceV != Pattern::SourceKind::DISPLACEMENT));
  /// Whether the source can be selected with this family's storage.
  /// @param source Requested source kind.
  /// @return Whether the family can represent that source.
  static constexpr bool supports_source(Pattern::SourceKind source) {
    return DynamicV || source == SourceV ||
           (AllowDisplacement && source == Pattern::SourceKind::DISPLACEMENT);
  }
  /// Whether two bank rows share a supported source and mechanic layout.
  /// @param initial Initial preset's recipe.
  /// @param row Candidate preset recipe.
  /// @return Whether the candidate fits the compiled layer.
  static constexpr bool supports_preset(const Config &initial,
                                        const Config &row) {
    if constexpr (AllowDisplacement)
      return supports_source(row.source) && row.evaluation == EvaluationV &&
             row.mechanic.kind == initial.mechanic.kind;
    return row.source == initial.source && row.evaluation == EvaluationV &&
           row.mechanic.kind == initial.mechanic.kind;
  }
  /// Whether a document edit preserves this family's topology.
  /// @param from Current recipe.
  /// @param to Edited recipe.
  /// @return Whether the edit fits the compiled layer.
  static bool accepts_edit(const Config &from, const Config &to) {
    if constexpr (DynamicV)
      return true;
    if constexpr (AllowDisplacement)
      return supports_source(to.source) && from.enabled == to.enabled &&
             from.version == to.version && from.evaluation == to.evaluation &&
             from.mechanic.kind == to.mechanic.kind;
    return same_topology(from, to);
  }
  /// Whether the fixed source is directly evaluated noise.
  static constexpr bool DIRECT_NOISE =
      !DynamicV && SourceV == Pattern::SourceKind::NOISE &&
      EvaluationV == Pattern::Evaluation::DIRECT;
  /// Whether the fixed spatial source is a baked cube.
  static constexpr bool CUBE_SOURCE =
      !DynamicV && SourceV != Pattern::SourceKind::DISPLACEMENT &&
      EvaluationV == Pattern::Evaluation::BAKED_CUBE;
  /// Whether the fixed source is a baked sine, interference or smooth grid.
  static constexpr bool AXIAL_CUBE =
      CUBE_SOURCE && SourceV != Pattern::SourceKind::NOISE;
  /// Whether the fixed axial source keeps its column phase in either
  /// evaluation.
  static constexpr bool AXIAL_PHASE =
      AXIAL_CUBE ||
      (!DynamicV && SourceV == Pattern::SourceKind::SPHERE_INTERFERENCE);
  /// Whether a column may blend differing direct noise endpoints.
  static constexpr bool COLUMN_PAIRS = DynamicV || DIRECT_NOISE;
  /// Whether a column may evaluate an unready axial source analytically.
  static constexpr bool COLUMN_AXIAL = DynamicV;
  /// Whether the fixed source is a baked noise cube.
  static constexpr bool CUBE_NOISE =
      !DynamicV && SourceV == Pattern::SourceKind::NOISE &&
      EvaluationV == Pattern::Evaluation::BAKED_CUBE;
  /// Whether the source may sample sphere space.
  static constexpr bool SPATIAL =
      DynamicV || SourceV != Pattern::SourceKind::DISPLACEMENT;
  /// Whether the source may bake a sphere cube.
  static constexpr bool CUBE_STORAGE =
      DynamicV || EvaluationV == Pattern::Evaluation::BAKED_CUBE;
  Config modulation = [] {
    Config value;
    value.source = SourceV;
    value.evaluation = EvaluationV;
    value.seed = HUE_NOISE_SEED;
    return value;
  }(); ///< Canonical source and mechanic recipe.
  static constexpr std::array<Field<Params>, 0> FIELDS{}; ///< Nested controls.
};

/// Maximum absolute hue rotation offered by modulation controls, in turns.
inline constexpr float MAX_HUE_AMOUNT = 4.0f;

/**
 * @brief X-macro roster of the color.modulate.v1 control slots, in schema
 *        order.
 * @param F Float row: F(slot, id, member, sources, octave, min, max, curve).
 * @param E Selector row: E(slot, id, member, sources, octave, ids).
 * @details `member` is the field path in `ColorModulation::Config`. `sources`
 * is a `Controls::SourceMask`; an `octave` row is live only for
 * octave-contour noise. Ids are wire format.
 */
#define HS_MODULATION_SLOTS(F, E)                                              \
  F(MODULATION_AMOUNT, "modulation-amount", mechanic.amount, ANY_SOURCE,       \
    false, -MAX_HUE_AMOUNT, MAX_HUE_AMOUNT, LERP)                              \
  F(PATTERN_SCALE, "pattern-scale", noise.scale, NOISE_SOURCE, false,          \
    Pattern::MIN_NOISE_SCALE, Pattern::MAX_NOISE_SCALE, LOG_POSITIVE)          \
  F(PATTERN_SPEED, "pattern-speed", noise.speed, NOISE_SOURCE, false,          \
    -Pattern::MAX_NOISE_SPEED, Pattern::MAX_NOISE_SPEED, LERP)                 \
  F(PATTERN_CONTRAST, "pattern-contrast", noise.contrast, NOISE_SOURCE, true,  \
    0.0f, Pattern::MAX_NOISE_CONTRAST, LERP)                                   \
  F(SINE_AXIS_X, "sine-axis-x", sine.axis.x, SINE_SOURCE, false, -64.0f,       \
    64.0f, LERP)                                                               \
  F(SINE_AXIS_Y, "sine-axis-y", sine.axis.y, SINE_SOURCE, false, -64.0f,       \
    64.0f, LERP)                                                               \
  F(SINE_AXIS_Z, "sine-axis-z", sine.axis.z, SINE_SOURCE, false, -64.0f,       \
    64.0f, LERP)                                                               \
  F(SINE_FREQUENCY, "sine-frequency", sine.frequency, SINE_SOURCE, false,      \
    0.0f, Pattern::MAX_AXIAL_FREQUENCY, LERP)                                  \
  F(SINE_OFFSET, "sine-offset", sine.offset, SINE_SOURCE, false, -64.0f,       \
    64.0f, LERP)                                                               \
  F(SINE_SPEED, "sine-speed", sine.speed, SINE_SOURCE, false,                  \
    -Pattern::MAX_ANALYTIC_SPEED, Pattern::MAX_ANALYTIC_SPEED, LERP)           \
  F(INTERFERENCE_AXIS_X, "interference-axis-x", interference.axis.x,           \
    INTERFERENCE_SOURCE, false, -64.0f, 64.0f, LERP)                           \
  F(INTERFERENCE_AXIS_Y, "interference-axis-y", interference.axis.y,           \
    INTERFERENCE_SOURCE, false, -64.0f, 64.0f, LERP)                           \
  F(INTERFERENCE_AXIS_Z, "interference-axis-z", interference.axis.z,           \
    INTERFERENCE_SOURCE, false, -64.0f, 64.0f, LERP)                           \
  F(INTERFERENCE_FREQUENCY, "interference-frequency", interference.frequency,  \
    INTERFERENCE_SOURCE, false, 0.0f, Pattern::MAX_AXIAL_FREQUENCY, LERP)      \
  F(INTERFERENCE_OFFSET, "interference-offset", interference.offset,           \
    INTERFERENCE_SOURCE, false, -64.0f, 64.0f, LERP)                           \
  F(INTERFERENCE_SPEED, "interference-speed", interference.speed,              \
    INTERFERENCE_SOURCE, false, -Pattern::MAX_ANALYTIC_SPEED,                  \
    Pattern::MAX_ANALYTIC_SPEED, LERP)                                         \
  F(INTERFERENCE_AXIS_B_X, "interference-axis-b-x", interference.axis_b.x,     \
    INTERFERENCE_SOURCE, false, -64.0f, 64.0f, LERP)                           \
  F(INTERFERENCE_AXIS_B_Y, "interference-axis-b-y", interference.axis_b.y,     \
    INTERFERENCE_SOURCE, false, -64.0f, 64.0f, LERP)                           \
  F(INTERFERENCE_AXIS_B_Z, "interference-axis-b-z", interference.axis_b.z,     \
    INTERFERENCE_SOURCE, false, -64.0f, 64.0f, LERP)                           \
  F(INTERFERENCE_FREQUENCY_B, "interference-frequency-b",                      \
    interference.frequency_b, INTERFERENCE_SOURCE, false, 0.0f,                \
    Pattern::MAX_AXIAL_FREQUENCY, LERP)                                        \
  F(INTERFERENCE_OFFSET_B, "interference-offset-b", interference.offset_b,     \
    INTERFERENCE_SOURCE, false, -64.0f, 64.0f, LERP)                           \
  F(GRID_AXIS_X, "grid-axis-x", grid.axis.x, GRID_SOURCE, false, -64.0f,       \
    64.0f, LERP)                                                               \
  F(GRID_AXIS_Y, "grid-axis-y", grid.axis.y, GRID_SOURCE, false, -64.0f,       \
    64.0f, LERP)                                                               \
  F(GRID_AXIS_Z, "grid-axis-z", grid.axis.z, GRID_SOURCE, false, -64.0f,       \
    64.0f, LERP)                                                               \
  F(GRID_FREQUENCY, "grid-frequency", grid.frequency, GRID_SOURCE, false,      \
    0.0f, Pattern::MAX_AXIAL_FREQUENCY, LERP)                                  \
  F(GRID_OFFSET, "grid-offset", grid.offset, GRID_SOURCE, false, -64.0f,       \
    64.0f, LERP)                                                               \
  F(GRID_SPEED, "grid-speed", grid.speed, GRID_SOURCE, false,                  \
    -Pattern::MAX_ANALYTIC_SPEED, Pattern::MAX_ANALYTIC_SPEED, LERP)           \
  F(GRID_AXIS_B_X, "grid-axis-b-x", grid.axis_b.x, GRID_SOURCE, false, -64.0f, \
    64.0f, LERP)                                                               \
  F(GRID_AXIS_B_Y, "grid-axis-b-y", grid.axis_b.y, GRID_SOURCE, false, -64.0f, \
    64.0f, LERP)                                                               \
  F(GRID_AXIS_B_Z, "grid-axis-b-z", grid.axis_b.z, GRID_SOURCE, false, -64.0f, \
    64.0f, LERP)                                                               \
  F(GRID_FREQUENCY_B, "grid-frequency-b", grid.frequency_b, GRID_SOURCE,       \
    false, 0.0f, Pattern::MAX_AXIAL_FREQUENCY, LERP)                           \
  F(GRID_OFFSET_B, "grid-offset-b", grid.offset_b, GRID_SOURCE, false, -64.0f, \
    64.0f, LERP)                                                               \
  E(MODULATION_ENABLED, "modulation-enabled", enabled, ANY_SOURCE, false,      \
    ENABLED_IDS)                                                               \
  E(MODULATION_SOURCE, "modulation-source", source, ANY_SOURCE, false,         \
    SOURCE_IDS)                                                                \
  E(MODULATION_EVALUATION, "modulation-evaluation", evaluation, ANY_SOURCE,    \
    false, EVALUATION_IDS)                                                     \
  E(MODULATION_MECHANIC, "modulation-mechanic", mechanic.kind, ANY_SOURCE,     \
    false, MECHANIC_IDS)                                                       \
  E(PATTERN_NOISE_BASIS, "pattern-noise-basis", noise.basis, NOISE_SOURCE,     \
    true, BASIS_IDS)                                                           \
  E(PATTERN_NOISE_VARIANT, "pattern-noise-variant", noise.variant,             \
    NOISE_SOURCE, false, VARIANT_IDS)

/** @brief Controls of one color.modulate.v1 operator. */
struct Controls {
private:
#define HS_MODULATION_SLOT_ENUM(SLOT, ...) SLOT,
  enum Slot : size_t {
    HS_MODULATION_SLOTS(HS_MODULATION_SLOT_ENUM, HS_MODULATION_SLOT_ENUM)
        SLOT_COUNT
  };
#undef HS_MODULATION_SLOT_ENUM
  /// Sources whose recipe reads a slot, one bit per `Pattern::SourceKind`.
  enum SourceMask : uint8_t {
    ANY_SOURCE = 0, ///< Live for every source, including displacement.
    NOISE_SOURCE = 1u << static_cast<unsigned>(Pattern::SourceKind::NOISE),
    SINE_SOURCE =
        1u << static_cast<unsigned>(Pattern::SourceKind::DIRECTIONAL_SINE),
    INTERFERENCE_SOURCE =
        1u << static_cast<unsigned>(Pattern::SourceKind::SPHERE_INTERFERENCE),
    GRID_SOURCE =
        1u << static_cast<unsigned>(Pattern::SourceKind::SPHERE_SMOOTH_GRID)
  };
  /** @brief Whether a slot's source mask admits a recipe.
   * @param c Current source and mechanic recipe.
   * @param sources Slot source mask.
   * @param octave Whether the slot needs octave-contour noise.
   * @return Whether the recipe reads the slot. */
  static constexpr bool live(const ColorModulation::Config &c,
                             SourceMask sources, bool octave) {
    if (sources == ANY_SOURCE)
      return true;
    const auto source = static_cast<unsigned>(c.source);
    if (source >= 8 || !(sources & (1u << source)))
      return false;
    return !octave || c.noise.variant == Pattern::NoiseVariant::OCTAVE_CONTOUR;
  }

  /// Default source and mechanic recipe.
  static constexpr ColorModulation::Config DEFAULT_MODULATION = [] {
    ColorModulation::Config value;
    value.seed = HUE_NOISE_SEED;
    return value;
  }();

public:
  ColorModulation::Config modulation =
      DEFAULT_MODULATION; ///< Canonical source and mechanic recipe.
  static constexpr std::array<Field<Controls>, 0>
      FIELDS{}; ///< Nested recipe controls.
  static constexpr std::array<TopologyField<Controls>, 0>
      TOPOLOGY{}; ///< Nested recipe selectors.
  /// Modulation enable values.
  static constexpr const char *ENABLED_IDS[] = {"disabled", "enabled"};
  /// Pattern source values.
  static constexpr const char *SOURCE_IDS[] = {
      "noise", "directional-sine", "sphere-interference", "sphere-smooth-grid",
      "displacement"};
  static_assert(std::size(SOURCE_IDS) ==
                static_cast<size_t>(Pattern::SourceKind::DISPLACEMENT) + 1);
  /// Pattern evaluation values.
  static constexpr const char *EVALUATION_IDS[] = {"direct", "baked-cube"};
  static_assert(std::size(EVALUATION_IDS) ==
                static_cast<size_t>(Pattern::Evaluation::BAKED_CUBE) + 1);
  /// Color mechanic values.
  static constexpr const char *MECHANIC_IDS[] = {
      "hue-rotation", "positive-lightness-lift", "opacity"};
  static_assert(std::size(MECHANIC_IDS) ==
                static_cast<size_t>(ColorModulation::Mechanic::OPACITY) + 1);
  /// Noise octave formula values.
  static constexpr auto &BASIS_IDS = math::NOISE_BASIS_IDS;
  /// Noise sampling policy values.
  static constexpr const char *VARIANT_IDS[] = {"configured-single",
                                                "octave-contour"};
  static_assert(std::size(VARIANT_IDS) ==
                static_cast<size_t>(Pattern::NoiseVariant::OCTAVE_CONTOUR) + 1);
#define HS_MODULATION_FLOAT_ROW(SLOT, ID, MEMBER, SOURCES, OCTAVE, MIN, MAX,   \
                                CURVE)                                         \
  ParamFieldInfo{ID,                                                           \
                 nullptr,                                                      \
                 MIN,                                                          \
                 MAX,                                                          \
                 DEFAULT_MODULATION.MEMBER,                                    \
                 FieldCurve::CURVE,                                            \
                 false,                                                        \
                 0,                                                            \
                 0,                                                            \
                 nullptr,                                                      \
                 nullptr,                                                      \
                 0},
#define HS_MODULATION_ENUM_ROW(SLOT, ID, MEMBER, SOURCES, OCTAVE, IDS)         \
  ParamFieldInfo{ID,                                                           \
                 nullptr,                                                      \
                 0,                                                            \
                 0,                                                            \
                 0,                                                            \
                 FieldCurve::SNAP,                                             \
                 true,                                                         \
                 static_cast<uint8_t>(std::size(IDS)),                         \
                 static_cast<uint8_t>(DEFAULT_MODULATION.MEMBER),              \
                 IDS,                                                          \
                 nullptr,                                                      \
                 0},
  /// Modulation parameter schema with defaults from the canonical config.
  static constexpr std::array<ParamFieldInfo, SLOT_COUNT> EXTRA_SCHEMA{
      HS_MODULATION_SLOTS(HS_MODULATION_FLOAT_ROW, HS_MODULATION_ENUM_ROW)};
#undef HS_MODULATION_FLOAT_ROW
#undef HS_MODULATION_ENUM_ROW
  /** @brief Mutable canonical control addresses.
   * @param index Index in the appended schema.
   * @return Canonical configuration field address. */
  HS_FLASH_MEMBER void *extra_address(size_t index) {
    return address(modulation, index);
  }
  /** @brief Addresses a canonical configuration field.
   * @param c Live source and mechanic recipe.
   * @param index Schema index.
   * @return Address in the supplied recipe. */
  HS_FLASH_MEMBER static void *address(ColorModulation::Config &c,
                                       size_t index) {
#define HS_MODULATION_SLOT_ADDRESS(SLOT, ID, MEMBER, ...)                      \
  case SLOT:                                                                   \
    return &c.MEMBER;
    switch (index) {
      HS_MODULATION_SLOTS(HS_MODULATION_SLOT_ADDRESS,
                          HS_MODULATION_SLOT_ADDRESS)
    }
#undef HS_MODULATION_SLOT_ADDRESS
    HS_CHECK(false, "invalid modulation field index");
    return nullptr;
  }
  /** @brief Whether the current recipe uses a registered control.
   * @param c Current source and mechanic recipe.
   * @param index Canonical schema index.
   * @return Whether the control accepts native parameter writes. */
  HS_FLASH_MEMBER static bool active(const ColorModulation::Config &c,
                                     size_t index) {
#define HS_MODULATION_SLOT_LIVE(SLOT, ID, MEMBER, SOURCES, OCTAVE, ...)        \
  case SLOT:                                                                   \
    return live(c, SOURCES, OCTAVE);
    switch (index) {
      HS_MODULATION_SLOTS(HS_MODULATION_SLOT_LIVE, HS_MODULATION_SLOT_LIVE)
    }
#undef HS_MODULATION_SLOT_LIVE
#undef HS_MODULATION_SLOTS
    return false;
  }

  /** @brief Interpolates mechanic controls only across matching recipe topology.
   * @param out Interpolated parameters.
   * @param a Previous parameters.
   * @param b Current parameters.
   * @param t Current weight. */
  static void sample_extra(Controls &out, const Controls &a, const Controls &b,
                           float t) {
    out.modulation = b.modulation;
    if (Modulation::same_topology(a.modulation, b.modulation))
      out.modulation.mechanic.amount = hs::lerp(
          a.modulation.mechanic.amount, b.modulation.mechanic.amount, t);
  }

  /** @brief Tests whether a field change keeps one evaluation at the
   *        column-sampled parameters.
   * @param field Parameter schema index.
   * @return True for every modulation field. */
  static constexpr bool temporal_hold_field(uint16_t field) {
    (void)field;
    return true;
  }
};
static_assert(field_curves_supported<Controls>(),
              "modulation schema: unsupported registered field curve");

/** @brief One live authored modulation control. */
struct ControlField {
  const char *name = nullptr; ///< Display label.
  float *value = nullptr;     ///< Live parameter address.
  float min = 0.0f;           ///< Lower bound.
  float max = 0.0f;           ///< Upper bound.
};
/// Label of the modulation amount control.
inline constexpr const char *AMOUNT_LABEL = "Modulation Amount";
/// Label of a modulation source's speed control.
inline constexpr const char *SPEED_LABEL = "Pattern Speed";
/** @brief Label of a modulation source's spatial scale control.
 * @param source Selected modulation source.
 * @return Scale or frequency label. */
constexpr const char *source_scale_label(Pattern::SourceKind source) {
  return source == Pattern::SourceKind::NOISE ? "Pattern Scale"
                                              : "Pattern Frequency";
}
/** @brief Enumerates the amount and selected source controls.
 * @param config Live source recipe.
 * @param source Spatial source whose controls the provider exposes.
 * @return Control descriptors; null addresses mark unused entries. */
HS_FLASH_MEMBER inline std::array<ControlField, 3>
control_fields(Config &config, Pattern::SourceKind source) {
  const bool unit = ColorModulation::unit_mechanic(config.mechanic.kind);
  const float axial_max = config.evaluation == Pattern::Evaluation::BAKED_CUBE
                              ? Pattern::MAX_BAKED_AXIAL_FREQUENCY
                              : Pattern::MAX_AXIAL_FREQUENCY;
  std::array<ControlField, 3> fields{};
  fields[0] = {AMOUNT_LABEL, &config.mechanic.amount,
               unit ? 0.0f : -MAX_HUE_AMOUNT, unit ? 1.0f : MAX_HUE_AMOUNT};
  switch (source) {
  case Pattern::SourceKind::NOISE:
    fields[1] = {source_scale_label(source), &config.noise.scale,
                 Pattern::MIN_NOISE_SCALE,
                 config.evaluation == Pattern::Evaluation::BAKED_CUBE
                     ? Pattern::MAX_BAKED_NOISE_SCALE
                     : Pattern::MAX_NOISE_SCALE};
    fields[2] = {SPEED_LABEL, &config.noise.speed, -Pattern::MAX_NOISE_SPEED,
                 Pattern::MAX_NOISE_SPEED};
    break;
  case Pattern::SourceKind::DIRECTIONAL_SINE:
    fields[1] = {source_scale_label(source), &config.sine.frequency, 0.0f,
                 axial_max};
    fields[2] = {SPEED_LABEL, &config.sine.speed, -Pattern::MAX_ANALYTIC_SPEED,
                 Pattern::MAX_ANALYTIC_SPEED};
    break;
  case Pattern::SourceKind::SPHERE_INTERFERENCE:
    fields[1] = {source_scale_label(source), &config.interference.frequency,
                 0.0f, axial_max};
    fields[2] = {SPEED_LABEL, &config.interference.speed,
                 -Pattern::MAX_ANALYTIC_SPEED, Pattern::MAX_ANALYTIC_SPEED};
    break;
  case Pattern::SourceKind::SPHERE_SMOOTH_GRID:
    fields[1] = {source_scale_label(source), &config.grid.frequency, 0.0f,
                 axial_max};
    fields[2] = {SPEED_LABEL, &config.grid.speed, -Pattern::MAX_ANALYTIC_SPEED,
                 Pattern::MAX_ANALYTIC_SPEED};
    break;
  case Pattern::SourceKind::DISPLACEMENT:
    break;
  }
  return fields;
}

/// Controls for the currently selected source.
/// @param config Live source recipe.
/// @return Addresses and metadata of its editable controls.
inline std::array<ControlField, 3> control_fields(Config &config) {
  return control_fields(config, config.source);
}

/** @brief Owned prepared endpoint and optional scalar cube. */
template <bool Baked = true> struct Resources {
  Resources() = default;
  Resources(const Resources &) = delete;
  Resources &operator=(const Resources &) = delete;
  Prepared prepared; ///< Current prepared source.
  std::array<int8_t, Baked ? Pattern::SphereLutView::SIZE : 0>
      table{};                                   ///< Scalar cube.
  Pattern::SphereBakeCache<FieldIdentity> cache; ///< Resident cube identity.
  uint32_t bake_generation = 0; ///< Number of completed cube bakes.
  /** @brief Invalidates derived resources after restore or ownership changes. */
  void reset() { cache.reset(); }
  /** @brief Prepares immutable inputs and refreshes a changed cube.
   * @param config Current recipe.
   * @param clock Current source state.
   * @return Borrowed prepared endpoint. */
  HS_HOT_FLASH_MEMBER const Prepared &prepare(const Config &config,
                                              const State &clock) {
    HS_CHECK(valid(config), "invalid modulation preparation recipe");
    State selected = clock;
    synchronize(selected, config);
    prepared.config = config;
    prepared.state = selected;
    prepared.immutable_table = nullptr;
    prepared.cube = {table.data(),
                     config.enabled &&
                         config.evaluation == Pattern::Evaluation::BAKED_CUBE};
    decltype(Prepared::evaluate) direct = nullptr;
    switch (config.source) {
    case Pattern::SourceKind::DISPLACEMENT:
      prepared.cube.active = false;
      prepared.evaluate = nullptr;
      return prepared;
    case Pattern::SourceKind::NOISE: {
      FastNoiseLite noise;
      init_effect_noise(noise, config.seed);
      prepared.source.emplace<NOISE>(
          Pattern::SphereNoise::prepare(config.noise, selected.phase, noise));
      direct = Detail::DIRECT_SAMPLERS[NOISE];
      if (config.noise.variant == Pattern::NoiseVariant::CONFIGURED_SINGLE &&
          config.noise.scale == 1.0f && selected.phase.phase_turns == 0.0f)
        direct = Detail::sample_unit_noise_origin;
      break;
    }
    case Pattern::SourceKind::DIRECTIONAL_SINE:
      prepared.source.emplace<SINE>(
          Pattern::DirectionalSine::prepare(config.sine, selected.phase));
      direct = Detail::DIRECT_SAMPLERS[SINE];
      break;
    case Pattern::SourceKind::SPHERE_INTERFERENCE:
      prepared.source.emplace<INTERFERENCE>(
          Pattern::SphereInterference::prepare(config.interference,
                                               selected.phase));
      direct = Detail::DIRECT_SAMPLERS[INTERFERENCE];
      break;
    case Pattern::SourceKind::SPHERE_SMOOTH_GRID:
      prepared.source.emplace<GRID>(
          Pattern::SphereSmoothGrid::prepare(config.grid, selected.phase));
      direct = Detail::DIRECT_SAMPLERS[GRID];
      break;
    }
    prepared.evaluate = config.evaluation == Pattern::Evaluation::BAKED_CUBE
                            ? sample_cube
                            : direct;
    if (prepared.cube.active) {
      HS_CHECK(Baked, "modulation owner has no baked cube capacity");
      if constexpr (Baked) {
        HS_CHECK(config.source == Pattern::SourceKind::NOISE,
                 "modulation: axial cube needs BakedResources");
        const FieldIdentity identity = field_identity(config, selected);
        if (cache.template refresh<Pattern::SphereNoise>(
                std::span<int8_t, Pattern::SphereLutView::SIZE>(table),
                identity, std::get<NOISE>(prepared.source)))
          ++bake_generation;
      }
    }
    return prepared;
  }
};

/** @brief Owned endpoint whose cube may hold any spatial source.
 * @tparam Baked Cube capacity of the base owner. */
template <bool Baked = true> struct BakedResources : Resources<Baked> {
  using Base = Resources<Baked>; ///< Noise and direct owner.
  /** @brief Prepares immutable inputs and refreshes a changed cube.
   * @param config Current recipe.
   * @param clock Current source state.
   * @return Borrowed prepared endpoint. */
  HS_FLASH_MEMBER const Prepared &prepare(const Config &config,
                                          const State &clock) {
    if constexpr (Baked) {
      if (config.evaluation != Pattern::Evaluation::BAKED_CUBE ||
          config.source == Pattern::SourceKind::NOISE ||
          config.source == Pattern::SourceKind::DISPLACEMENT || !valid(config))
        return Base::prepare(config, clock);
      Config direct = config;
      direct.evaluation = Pattern::Evaluation::DIRECT;
      Base::prepare(direct, clock);
      auto &prepared = this->prepared;
      prepared.config = config;
      prepared.cube = {this->table.data(), config.enabled};
      prepared.evaluate = sample_cube;
      if (config.enabled &&
          bake_axial(config, field_identity(config, prepared.state)))
        ++this->bake_generation;
      return prepared;
    } else
      return Base::prepare(config, clock);
  }

private:
  /** @brief Rebakes a changed axial source.
   * @param config Axial recipe.
   * @param identity Complete source identity.
   * @return Whether the cube was rebuilt. */
  HS_FLASH_MEMBER bool bake_axial(const Config &config,
                                  const FieldIdentity &identity) {
    const std::span<int8_t, Pattern::SphereLutView::SIZE> output(this->table);
    switch (config.source) {
    case Pattern::SourceKind::DIRECTIONAL_SINE:
      return this->cache.template refresh<Pattern::DirectionalSine>(
          output, identity, std::get<SINE>(this->prepared.source));
    case Pattern::SourceKind::SPHERE_INTERFERENCE:
      return this->cache.template refresh<Pattern::SphereInterference>(
          output, identity, std::get<INTERFERENCE>(this->prepared.source));
    case Pattern::SourceKind::SPHERE_SMOOTH_GRID:
      return this->cache.template refresh<Pattern::SphereSmoothGrid>(
          output, identity, std::get<GRID>(this->prepared.source));
    case Pattern::SourceKind::NOISE:
    case Pattern::SourceKind::DISPLACEMENT:
      break;
    }
    return false;
  }
};
/** @brief Owned endpoint that samples a baked axial recipe analytically.
 * @details Its cube holds only noise; a sine, interference or smooth-grid
 * recipe in either evaluation uses its direct sampler.
 * @tparam Baked Cube capacity of the base owner. */
template <bool Baked = true> struct AnalyticAxialResources : Resources<Baked> {
  using Base = Resources<Baked>; ///< Noise and direct owner.
  /** @brief Prepares immutable inputs and refreshes a changed noise cube.
   * @param config Current recipe.
   * @param clock Current source state.
   * @return Borrowed prepared endpoint. */
  HS_HOT_INLINE const Prepared &prepare(const Config &config,
                                        const State &clock) {
    if (config.evaluation == Pattern::Evaluation::BAKED_CUBE &&
        config.source != Pattern::SourceKind::NOISE &&
        config.source != Pattern::SourceKind::DISPLACEMENT)
      return prepare_analytic(config, clock);
    return Base::prepare(config, clock);
  }

private:
  /** @brief Prepares a baked axial recipe with its direct sampler.
   * @param config Baked axial recipe.
   * @param clock Current source state.
   * @return Borrowed prepared endpoint. */
  HS_LATE_FLASH_MEMBER const Prepared &prepare_analytic(const Config &config,
                                                        const State &clock) {
    if (!valid(config))
      return Base::prepare(config, clock);
    Config direct = config;
    direct.evaluation = Pattern::Evaluation::DIRECT;
    Base::prepare(direct, clock);
    this->prepared.config = config;
    return this->prepared;
  }
};
} // namespace Pullback::Modulation
