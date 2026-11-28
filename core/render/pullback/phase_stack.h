/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file phase_stack.h
 * @brief Reuse of equal modulation sources at a shared column phase. */

#include "core/render/pullback/modulation_stack.h"
#include "core/render/pullback/palette_cache.h"
#include "core/render/spacetime/field.h"
#include <tuple>

namespace Pullback::Color {

/** @brief One ordered layer's spatial sampling policy and column state.
 * @tparam Phase Prepared phase type.
 * @tparam Sine Whether this layer samples directional sine phases. */
template <typename Phase, bool Sine> struct PhaseLayer {
  using Prepared = Phase;                  ///< Typed column state.
  static constexpr bool SINE_PHASE = Sine; ///< Directional sine support.
  const Phase &state;                      ///< Prepared source and mechanic.
};

/** @brief Whether a phase layer is ready or admits a column-phase fallback.
 * @tparam Pairs Whether direct noise endpoints may differ in generator.
 * @tparam Axial Whether interference and baked axial sources are admitted.
 * @param state Prepared layer.
 * @return Whether `sample_column_phase` can evaluate the layer. */
template <bool Pairs, bool Axial>
inline bool column_phase_layer_admitted(const PhaseModulationState &state) {
  if (state.ready || !modulation_active(state))
    return true;
  if (state.path_mix.active() ||
      (state.mechanic.kind != ColorModulation::Mechanic::HUE_ROTATION &&
       state.mechanic.kind !=
           ColorModulation::Mechanic::POSITIVE_LIGHTNESS_LIFT))
    return false;
  if (state.source == Pattern::SourceKind::DISPLACEMENT)
    return true;
  if (!state.previous || !state.current || !state.previous->evaluate ||
      !state.current->evaluate)
    return false;
  const auto &a = state.previous->config;
  const auto &b = state.current->config;
  switch (state.source) {
  case Pattern::SourceKind::NOISE:
    if (b.evaluation == Pattern::Evaluation::BAKED_CUBE)
      return state.previous->cube.active && state.current->cube.active &&
             Modulation::phase_compatible(a, b);
    return Modulation::noise_pair_compatible(a, b) &&
           (Pairs || Modulation::phase_compatible(a, b));
  case Pattern::SourceKind::DIRECTIONAL_SINE:
  case Pattern::SourceKind::SPHERE_SMOOTH_GRID:
    return (Axial || b.evaluation == Pattern::Evaluation::DIRECT) &&
           Modulation::axial_phase_compatible(a, b);
  case Pattern::SourceKind::SPHERE_INTERFERENCE:
    return Axial && Modulation::axial_phase_compatible(a, b);
  case Pattern::SourceKind::DISPLACEMENT:
    break;
  }
  return false;
}

/** @brief Samples a layer's endpoints at the column phase.
 * @tparam Axial Whether interference is evaluated.
 * @param field Source coordinates and displacement travel.
 * @param state Admitted layer.
 * @param fraction Column interval weight.
 * @param scratch Lookups shared by the column tail.
 * @return Source scalar before the mechanic. */
template <bool Axial>
HS_HOT_INLINE inline float
sample_column_phase(const FieldSample &field, const PhaseModulationState &state,
                    float fraction, PhaseScratch &scratch) {
  if (state.source == Pattern::SourceKind::DISPLACEMENT)
    return field.path_length;
  const auto &a = *state.previous;
  const auto &b = *state.current;
  const auto phase = [fraction](float from, float to) {
    return Spacetime::ClockInterval(from, to, 1.0f).sample(fraction);
  };
  if (state.source == Pattern::SourceKind::NOISE) {
    if (b.config.evaluation == Pattern::Evaluation::BAKED_CUBE) {
      const auto &tap = scratch.tap(field.sphere);
      return hs::lerp(Pattern::bounded_scalar(tap.sample(a.cube)),
                      Pattern::bounded_scalar(tap.sample(b.cube)), fraction);
    }
    const auto offset = math::noise_sphere_loop_offset(
        phase(a.state.phase.phase_turns, b.state.phase.phase_turns));
    const auto &unit = scratch.admit(field.sphere).value();
    const auto sample = [&](const Pattern::SphereNoise::Prepared &noise) {
      return Pattern::bounded_scalar(Pattern::SphereNoise::sample_fallback(
          math::noise_sphere_coordinate(unit, noise.scale, offset), noise));
    };
    return hs::lerp(sample(std::get<0>(a.source)),
                    sample(std::get<0>(b.source)), fraction);
  }
  if (state.source == Pattern::SourceKind::DIRECTIONAL_SINE) {
    auto wave = std::get<1>(b.source);
    wave.phase_turns =
        phase(std::get<1>(a.source).phase_turns, wave.phase_turns);
    return Pattern::DirectionalSine::sample(scratch.admit(field.sphere), wave);
  }
  const auto wave_pair = [&](const auto &old, auto waves) {
    waves.a.phase_turns = phase(old.a.phase_turns, waves.a.phase_turns);
    waves.b.phase_turns = phase(old.b.phase_turns, waves.b.phase_turns);
    return waves;
  };
  if constexpr (Axial)
    if (state.source == Pattern::SourceKind::SPHERE_INTERFERENCE)
      return Pattern::SphereInterference::sample(
          scratch.admit(field.sphere),
          wave_pair(std::get<2>(a.source), std::get<2>(b.source)));
  return Pattern::SphereSmoothGrid::sample(
      scratch.admit(field.sphere),
      wave_pair(std::get<3>(a.source), std::get<3>(b.source)));
}

/** @brief Column-bound palette and ordered phase modulation sources. */
class PhaseModulationStack {
  struct Operation {
    const PhaseModulationState *state;
    float (*sample)(const FieldSample &, const PhaseModulationState &,
                    PhaseScratch &);
    uint8_t source;
  };
  using Apply = void (*)(ColorSample &, const PhaseModulationStack &);
  std::array<Operation, MAX_ORDERED_MODULATION_LAYERS> operations;
  const TemporalGeneratedPaletteState &palette;
  float fraction;
  Apply apply;
  uint8_t count;
  bool cached_base;
  uint16_t color_weight;
  float common_alpha = -1.0f;

  HS_HOT_FLASH_MEMBER ColorSample
  canonical_base(const FieldSample &field) const {
    const auto controls = palette_controls(field, palette.current);
    if (fraction <= 0.0f || fraction >= 1.0f)
      return apply_palette_endpoint_impl(
          field, fraction <= 0.0f ? palette.previous : palette.current,
          controls.value, controls.opacity, controls.gain);

    const auto &a = palette.previous;
    const auto &b = palette.current;
    const auto sample = [&](const BakedPalette &endpoint) {
      return common_alpha >= 0.0f
                 ? Color4(endpoint.get_color(controls.value), common_alpha)
                 : endpoint.get(controls.value);
    };
    const Color4 current = sample(*b.palette);
    const bool same_palette = a.palette == b.palette;
    const Color4 previous = same_palette ? current : sample(*a.palette);
    const bool same_rgb = previous.color == current.color;
    const auto *a_hue = a.hue_rotation.active ? a.hue_rotation.data : nullptr;
    const auto *b_hue = b.hue_rotation.active ? b.hue_rotation.data : nullptr;
    const bool retain_hue =
        same_rgb && a_hue == b_hue &&
        a.hue_rotation.gamut_mask == b.hue_rotation.gamut_mask;

    const Pixel rgb = same_rgb
                          ? current.color
                          : previous.color.lerp16(current.color, color_weight);
    const float alpha = current.alpha * controls.opacity;
    ColorSample result{
        Color4(rgb, same_palette || common_alpha >= 0.0f
                        ? alpha
                        : hs::lerp(previous.alpha * controls.opacity, alpha,
                                   fraction)),
        field,
        retain_hue ? b_hue : nullptr,
        controls.value,
        0.0f,
        controls.gain};
    result.hue_rotation_gamut =
        retain_hue ? b.hue_rotation.gamut_mask : nullptr;
    return result;
  }

  template <size_t I, typename Tuple, size_t... Earlier>
  void bind_source(const Tuple &layers, std::index_sequence<Earlier...>) {
    const auto &layer = std::get<I>(layers);
    using Layer = std::tuple_element_t<I, Tuple>;
    auto &op = operations[I];
    op = {&layer.state,
          sample_bound_phase<typename Layer::Prepared, Layer::SINE_PHASE>, I};
    if constexpr (I > 0) {
      if (!modulation_active(layer.state))
        return;
      const auto check = [&]<size_t J>() {
        const auto &prior = std::get<J>(layers);
        if (op.source == I && modulation_active(prior.state) &&
            same_modulation_phase<Layer::SINE_PHASE,
                                  std::tuple_element_t<J, Tuple>::SINE_PHASE>(
                layer.state, prior.state)) {
          op.source = operations[J].source;
          apply = &apply_repeated;
        }
      };
      (check.template operator()<Earlier>(), ...);
    }
  }

  template <typename... Layers>
  static void apply_distinct(ColorSample &sample,
                             const PhaseModulationStack &stack) {
    PhaseScratch scratch;
    [&]<size_t... I>(std::index_sequence<I...>) {
      (apply_phase_modulation<typename Layers::Prepared, Layers::SINE_PHASE>(
           sample,
           static_cast<const typename Layers::Prepared &>(
               *stack.operations[I].state),
           scratch),
       ...);
    }(std::index_sequence_for<Layers...>{});
  }

  HS_HOT_FLASH_MEMBER static void
  apply_repeated(ColorSample &sample, const PhaseModulationStack &stack) {
    PhaseScratch scratch;
    std::array<float, MAX_ORDERED_MODULATION_LAYERS> values;
    for (uint8_t i = 0; i < stack.count; ++i) {
      const auto &op = stack.operations[i];
      if (modulation_active(*op.state)) {
        if (op.source == i)
          values[i] = op.sample(sample.field, *op.state, scratch);
        apply_perceptual_scalar(sample, values[op.source], op.state->mechanic);
      }
    }
  }

  static bool active_byte_cube(const CubePhaseModulationState &layer) {
    return modulation_active(layer) &&
           layer.source == Pattern::SourceKind::NOISE && layer.cube_previous &&
           layer.cube_current && layer.cube_previous->data &&
           layer.cube_current->data && !layer.cube_previous->linear_data &&
           !layer.cube_current->linear_data;
  }

  HS_HOT_ITCM_MEMBER static void
  apply_byte_cubes(ColorSample &sample, const PhaseModulationStack &stack) {
    const auto tap =
        Pattern::prepare_sphere_lut_sample_unchecked(sample.field.sphere);
    std::array<float, MAX_ORDERED_MODULATION_LAYERS> values;
    for (uint8_t i = 0; i < stack.count; ++i) {
      const auto &op = stack.operations[i];
      if (op.source == i) {
        const auto &cube =
            static_cast<const CubePhaseModulationState &>(*op.state);
        const auto *a = cube.cube_previous->data;
        const auto *b = cube.cube_current->data;
        const float previous = Pattern::bounded_scalar(tap.sample_data(a));
        values[i] = tap.same_byte_corners(a, b)
                        ? previous
                        : hs::lerp(previous,
                                   Pattern::bounded_scalar(tap.sample_data(b)),
                                   cube.cube_fraction);
      }
      apply_perceptual_scalar(sample, values[op.source], op.state->mechanic);
    }
  }

  /** @brief Applies a column's layers, then the RGB hue-table carrier's
   * brightness gain.
   * @tparam LAYERS Unsettled application.
   * @param sample Carrier, updated in place.
   * @param stack Bound phase stack. */
  template <Apply LAYERS>
  HS_HOT_FLASH_MEMBER static void
  apply_settled(ColorSample &sample, const PhaseModulationStack &stack) {
    LAYERS(sample, stack);
    settle_palette_rgb_gain(sample);
  }

  /** @brief Settling forms of one layer composition's applications. */
  struct SettledApplications {
    Apply distinct;      ///< Settling distinct-source application.
    Apply cubes;         ///< Byte-cube application, or null.
    Apply settled_cubes; ///< Settling byte-cube application, or null.
  };

  /// Settling forms of the applications of one layer composition.
  template <typename... Layers>
  static constexpr SettledApplications SETTLED = [] {
    SettledApplications result{&apply_settled<&apply_distinct<Layers...>>,
                               nullptr, nullptr};
    if constexpr ((std::same_as<typename Layers::Prepared,
                                CubePhaseModulationState> &&
                   ...)) {
      result.cubes = &apply_byte_cubes;
      result.settled_cubes = &apply_settled<&apply_byte_cubes>;
    }
    return result;
  }();

  /** @brief Settles the column's carriers after their layers when an
   * envelope's gain can reach the RGB hue tables.
   * @param settled Settling forms of the column's applications. */
  HS_SIZE_FLASH_MEMBER void select_settled(const SettledApplications &settled) {
    if (!cached_base || !palette.lab.rgb_low ||
        palette.current.brightness_envelope == BrightnessEnvelope::NONE)
      return;
    apply = apply == &apply_repeated ? &apply_settled<&apply_repeated>
            : apply == settled.cubes ? settled.settled_cubes
                                     : settled.distinct;
  }

  HS_HOT_INLINE Color4 shade_layers(ColorSample &sample) const {
    apply(sample, *this);
    return finish_color_sample(sample);
  }

  /** @brief Applies ready layers through their bound samplers and unready
   * layers at the column phase.
   * @tparam Pairs Whether direct noise endpoints may differ.
   * @tparam Axial Whether axial sources are evaluated analytically.
   * @tparam SETTLE Whether the RGB hue-table carrier's gain is settled.
   * @param sample Carrier, updated in place.
   * @param stack Bound phase stack. */
  template <bool Pairs, bool Axial, bool SETTLE>
  HS_LATE_FLASH_MEMBER static void
  apply_column_phase(ColorSample &sample, const PhaseModulationStack &stack) {
    PhaseScratch scratch;
    std::array<float, MAX_ORDERED_MODULATION_LAYERS> values;
    for (uint8_t i = 0; i < stack.count; ++i) {
      const auto &op = stack.operations[i];
      if (modulation_active(*op.state)) {
        if (op.source == i)
          values[i] = op.state->ready
                          ? op.sample(sample.field, *op.state, scratch)
                          : sample_column_phase<Axial>(sample.field, *op.state,
                                                       stack.fraction, scratch);
        apply_perceptual_scalar(sample, values[op.source], op.state->mechanic);
      }
    }
    if constexpr (SETTLE)
      settle_palette_rgb_gain(sample);
  }

public:
  /** @brief Binds phase layers whose unready layers sample at the column
   * phase.
   * @tparam Pairs Whether direct noise endpoints may differ.
   * @tparam Axial Whether axial sources are evaluated analytically.
   * @tparam SETTLE Whether a brightness gain may reach the RGB hue tables.
   * @tparam Layers Typed phase layers.
   * @param base Palette endpoints.
   * @param weight Current column weight.
   * @param cached Whether the interval base cache admits this column.
   * @param inputs Prepared phase layer views.
   * @return Stack applying every layer once per sample. */
  template <bool Pairs, bool Axial, bool SETTLE, typename... Layers>
  static PhaseModulationStack
  bind_column_phase(const TemporalGeneratedPaletteState &base, float weight,
                    bool cached, Layers... inputs) {
    PhaseModulationStack stack(base, weight, cached, inputs...);
    stack.apply = &apply_column_phase<Pairs, Axial, false>;
    if constexpr (SETTLE)
      if (cached && base.lab.rgb_low &&
          base.current.brightness_envelope != BrightnessEnvelope::NONE)
        stack.apply = &apply_column_phase<Pairs, Axial, true>;
    return stack;
  }

  /// Selects the constructor that applies a brightness gain to RGB hue tables.
  struct SettleGain {};
  /// Tag of the gain-settling constructor.
  static constexpr SettleGain SETTLE_GAIN{};

  /** @brief Binds phase sources, settling RGB hue-table carriers under a
   * brightness gain.
   * @tparam Layers Typed phase layers.
   * @param base Palette endpoints.
   * @param weight Current column weight.
   * @param cached Whether the interval base cache admits this column.
   * @param inputs Prepared phase layer views. */
  template <typename... Layers>
  PhaseModulationStack(SettleGain, const TemporalGeneratedPaletteState &base,
                       float weight, bool cached, Layers... inputs)
      : PhaseModulationStack(base, weight, cached, inputs...) {
    select_settled(SETTLED<Layers...>);
  }

  /** @brief Binds phase sources and palette cache admission in authored order.
   * @tparam Layers Typed phase layers.
   * @param base Palette endpoints.
   * @param weight Current column weight.
   * @param cached Whether the interval base cache admits this column.
   * @param inputs Prepared phase layer views. */
  template <typename... Layers>
  PhaseModulationStack(const TemporalGeneratedPaletteState &base, float weight,
                       bool cached, Layers... inputs)
      : palette(base), fraction(weight), apply(&apply_distinct<Layers...>),
        count(sizeof...(Layers)), cached_base(cached),
        color_weight(frac_to_q16(weight)) {
    if (!cached && weight > 0.0f && weight < 1.0f &&
        base.previous.palette != base.current.palette) {
      const auto a = base.previous.palette->constant_alpha();
      const auto b = base.current.palette->constant_alpha();
      if (a && b == a)
        common_alpha = *a;
    }
    static_assert(sizeof...(Layers) <= MAX_ORDERED_MODULATION_LAYERS);
    const auto layers = std::tuple{inputs...};
    [&]<size_t... I>(std::index_sequence<I...>) {
      (bind_source<I>(layers, std::make_index_sequence<I>{}), ...);
    }(std::index_sequence_for<Layers...>{});
    if constexpr ((std::same_as<typename Layers::Prepared,
                                CubePhaseModulationState> &&
                   ...))
      if ((active_byte_cube(inputs.state) && ...))
        apply = &apply_byte_cubes;
  }

  /** @brief Shades a field using its shared palette base and bound phase sources.
   * @param field Pixel coordinates and coverage.
   * @return Final straight-alpha color. */
  HS_HOT_ITCM_MEMBER Color4 shade(const FieldSample &field) const {
    if (cached_base) {
      using Core = GeneratedPaletteCore<true, true, false>;
      ColorSample sample;
      Core::apply_shared_base_ready(field, palette, sample);
      apply(sample, *this);
      return Core::finish_phase_base(sample, palette);
    }
    auto sample = canonical_base(field);
    return shade_layers(sample);
  }
};

} // namespace Pullback::Color
