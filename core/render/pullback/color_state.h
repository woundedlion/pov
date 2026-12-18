/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file
 * @brief Prepared palette and modulation endpoint state. */

#include "core/render/pullback/color_controls.h"
#include "core/math/scalar_kernels.h"
#include "core/math/3dmath.h"
#include "core/color/palette_selection.h"
#include "core/render/pullback/contract.h"
#include "core/render/pullback/fields.h"
#include "core/color/hue_rotation_lut.h"
#include "core/color/palette_lab_lut.h"
#include "core/render/pullback/modulation_temporal.h"
#include "core/render/pullback/chamber_noise_cache.h"

namespace Pullback::Color {

/** @brief Per-frame generated-palette controls and immutable resources. */
struct GeneratedPaletteState {
  PaletteMappingWeights mapping;   ///< Mapping weights.
  float mapping_frequency;         ///< Palette repeats.
  float mapping_offset;            ///< Mapping phase.
  const BakedPalette *palette;     ///< Base palette.
  HueRotationLutView hue_rotation; ///< Optional base-palette hue table.
  BrightnessEnvelope brightness_envelope =
      BrightnessEnvelope::NONE; ///< Gain shape.
  PaletteGapMode mapping_gap_mode =
      PaletteGapMode::FIT; ///< Fit vs mask gap mode.
  PaletteGapProfile mapping_gap_profile =
      PaletteGapProfile::SYMMETRIC; ///< Gap fade edge profile.
  float brightness_bottom = 0.0f;   ///< Low gain.
  float brightness_top = 1.0f;      ///< High gain.
  float opacity_low = 1.0f;         ///< Alpha at value zero.
  float opacity_high = 1.0f;        ///< Alpha at value one.
  float mapping_gap = 0.0f;         ///< Transparent gap length in run widths.
};
/** @brief Gets the active hue-rotation table.
 * @param state Prepared palette endpoint.
 * @return Active table, or null when disabled. */
HS_HOT_INLINE inline const Pixel *
active_hue_table(const GeneratedPaletteState &state) {
  return state.hue_rotation.active ? state.hue_rotation.data : nullptr;
}

/** @brief Compares the table and gamut mask of two palette endpoints.
 * @param a First palette endpoint.
 * @param b Second palette endpoint.
 * @return Whether their hue-rotation resources match. */
HS_HOT_INLINE inline bool same_hue_table(const GeneratedPaletteState &a,
                                         const GeneratedPaletteState &b) {
  return active_hue_table(a) == active_hue_table(b) &&
         a.hue_rotation.gamut_mask == b.hue_rotation.gamut_mask;
}

/** @brief Retained palette resources and column progress. */
struct TemporalPaletteResources {
  const BakedPalette *palette = nullptr; ///< Previous palette.
  const Pixel *hue_rotation = nullptr;   ///< Previous hue table.
  float fraction = 1.0f;                 ///< Current endpoint weight.
  bool same_palette = false; ///< Identical endpoint palette entries.
  bool phase_compatible =
      false; ///< Stable modulation recipes across the interval.
  const HueRotationGamutMask *hue_rotation_gamut =
      nullptr; ///< Previous hue cell flags.
};
/** @brief Prepared generated-palette endpoint pair. */
struct TemporalGeneratedPaletteState {
  GeneratedPaletteState current;  ///< Current palette.
  GeneratedPaletteState previous; ///< Retained palette.
  float fraction = 1.0f;          ///< Current endpoint weight.
  PaletteLabTimeView lab{};       ///< Optional interval base cache.
};
/** @brief Samples an endpoint with shared palette controls.
 * @param sample Shared field coordinates.
 * @param state Endpoint resources.
 * @param value Prepared palette coordinate.
 * @param opacity Shared coverage and opacity.
 * @param gain Shared final brightness.
 * @return Canonical deferred endpoint. */
HS_HOT_INLINE inline ColorSample
apply_palette_endpoint_impl(const FieldSample &sample,
                            const GeneratedPaletteState &state, float value,
                            float opacity, float gain) {
  Color4 color = state.palette->get(value);
  color.alpha *= opacity;
  ColorSample result{color, sample, active_hue_table(state), value, 0.0f, gain};
  result.hue_rotation_gamut = state.hue_rotation.gamut_mask;
  return result;
}
/** @brief Samples a canonical endpoint from ITCM.
 * @param sample Shared field coordinates.
 * @param state Endpoint resources.
 * @param value Prepared palette coordinate.
 * @param opacity Shared coverage and opacity.
 * @param gain Shared final brightness.
 * @return Canonical deferred endpoint. */
HS_HOT_ITCM_MEMBER inline ColorSample
apply_palette_endpoint(const FieldSample &sample,
                       const GeneratedPaletteState &state, float value,
                       float opacity, float gain) {
  return apply_palette_endpoint_impl(sample, state, value, opacity, gain);
}
/** @brief Resolves coverage and value-opacity gain before any gap window.
 * @param sample Sampled field and coverage.
 * @param state Palette opacity controls.
 * @return Coverage-scaled value opacity. */
HS_HOT_INLINE inline float
palette_base_opacity(const FieldSample &sample,
                     const GeneratedPaletteState &state) {
  return sample.coverage *
         hs::lerp(state.opacity_low, state.opacity_high, sample.value);
}
/** @brief Maps a sampled field value onto palette coordinate and gap alpha.
 * @param sample Sampled field.
 * @param state Palette mapping controls.
 * @return Prepared palette coordinate and gap alpha multiplier. */
HS_HOT_INLINE inline PaletteMappingSample
palette_mapping(const FieldSample &sample, const GeneratedPaletteState &state) {
  return palette_mapping_sample(sample.value, state.mapping,
                                state.mapping_frequency, state.mapping_offset,
                                state.mapping_gap, state.mapping_gap_mode,
                                state.mapping_gap_profile);
}
/** @brief Resolves palette opacity at the sampled field value.
 * @param sample Sampled field and coverage.
 * @param state Palette opacity and gap controls.
 * @return Coverage-scaled opacity including any transparent mapping gap. */
HS_HOT_INLINE inline float palette_opacity(const FieldSample &sample,
                                           const GeneratedPaletteState &state) {
  return palette_base_opacity(sample, state) *
         palette_mapping_gap_alpha(sample.value, state.mapping_frequency,
                                   state.mapping_offset, state.mapping_gap,
                                   state.mapping_gap_profile);
}
/** @brief Maps a sampled field value onto the palette coordinate.
 * @param sample Sampled field.
 * @param state Palette mapping controls.
 * @return Prepared palette coordinate. */
HS_HOT_INLINE inline float palette_value(const FieldSample &sample,
                                         const GeneratedPaletteState &state) {
  return palette_mapping(sample, state).coordinate;
}
/** @brief Resolves the envelope brightness gain at the sampled field value.
 * @param sample Sampled field.
 * @param state Palette envelope controls.
 * @return Final brightness gain. */
HS_HOT_INLINE inline float palette_gain(const FieldSample &sample,
                                        const GeneratedPaletteState &state) {
  return brightness_envelope_gain(sample.value, state.brightness_envelope,
                                  state.brightness_bottom,
                                  state.brightness_top);
}
/** @brief Palette controls shared by every endpoint of one sample. */
struct PaletteSampleControls {
  float value;   ///< Prepared palette coordinate.
  float opacity; ///< Coverage-scaled opacity.
  float gain;    ///< Final brightness gain.
};
/** @brief Resolves the palette coordinate, opacity and gain of a sample.
 * @param sample Sampled field and coverage.
 * @param state Palette controls.
 * @return Shared endpoint controls. */
HS_HOT_INLINE inline PaletteSampleControls
palette_controls(const FieldSample &sample,
                 const GeneratedPaletteState &state) {
  const auto mapped = palette_mapping(sample, state);
  return {mapped.coordinate, palette_base_opacity(sample, state) * mapped.alpha,
          palette_gain(sample, state)};
}
/** @brief Composites a foreground color over an underlay in straight alpha.
 * @param top Foreground color with brightness gain already applied.
 * @param under Background color with brightness gain already applied.
 * @return Straight-alpha composite using `blend_alpha`. */
HS_HOT_INLINE inline Color4 composite_over(const Color4 &top,
                                           const Color4 &under) {
  const float out_a = top.alpha + under.alpha * (1.0f - top.alpha);
  if (out_a <= 1.0e-6f)
    return Color4(Pixel(0, 0, 0), 0.0f);
  const float weight = top.alpha / out_a;
  return Color4(blend_alpha(weight)(under.color, top.color), out_a);
}
/** @brief Composites two layers, blending symmetrically at equal height.
 * @param top Upper layer in straight alpha.
 * @param under Lower layer in straight alpha.
 * @param z_blend Height separation factor in [0, 1]; 1 selects standard over.
 * @return Straight-alpha composite. */
HS_HOT_INLINE inline Color4
composite_equal_height(const Color4 &top, const Color4 &under, float z_blend) {
  if (z_blend >= 1.0f)
    return composite_over(top, under);
  const float w_top =
      top.alpha * (1.0f - 0.5f * (1.0f - z_blend) * under.alpha);
  const float w_bot =
      under.alpha * (1.0f - 0.5f * (1.0f + z_blend) * top.alpha);
  const float out_a = w_top + w_bot;
  if (out_a <= 1.0e-6f)
    return Color4(Pixel(0, 0, 0), 0.0f);
  return Color4(blend_alpha(w_top / out_a)(under.color, top.color), out_a);
}
/** @brief Resolves lower-layer crossing transmission for a translucent caster.
 * @param caster_cov Geometric coverage of the upper strand in [0, 1].
 * @param caster_alpha Palette opacity of the upper strand in [0, 1].
 * @param raw_trans Geometric crossing transmission at full opacity in [0, 1].
 * @return Lower-layer transmission multiplier in [0, 1] without
 *         double-attenuating the upper strand's own alpha. */
HS_HOT_INLINE inline float
crossing_transmission(float caster_cov, float caster_alpha, float raw_trans) {
  if (raw_trans >= 1.0f || caster_alpha <= 0.0f)
    return 1.0f;
  const float remain = 1.0f - caster_cov * caster_alpha;
  if (remain <= 1.0e-6f)
    return raw_trans;
  const float shadow =
      caster_alpha * caster_alpha * (1.0f - caster_cov) * (1.0f - raw_trans);
  return fmaxf(0.0f, 1.0f - shadow / remain);
}
/** @brief Checks for neutral palette mapping, brightness and opacity.
 * @param state Prepared palette controls.
 * @return Whether the palette can be sampled directly. */
HS_HOT_INLINE inline bool
identity_palette_controls(const GeneratedPaletteState &state) {
  return state.mapping.exact == static_cast<uint8_t>(PaletteMapping::LINEAR) &&
         state.mapping_frequency == 1.0f && state.mapping_offset == 0.0f &&
         state.mapping_gap == 0.0f &&
         state.brightness_envelope == BrightnessEnvelope::NONE &&
         state.opacity_low == 1.0f && state.opacity_high == 1.0f;
}

/** @brief Share one copy of the mapping curves and gap profiles across layers.
 * @param value Raw strand value.
 * @param state Shared palette controls.
 * @return Palette coordinate and opacity from the gap window. */
HS_HOT_FLASH_MEMBER inline PaletteMappingSample
map_layer(float value, const GeneratedPaletteState &state) {
  return palette_mapping_sample(
      value, state.mapping, state.mapping_frequency, state.mapping_offset,
      state.mapping_gap, state.mapping_gap_mode, state.mapping_gap_profile);
}

/** @brief Final layered color before any downstream modulation. */
struct LayeredColor {
  Color4 color;     ///< Composited endpoint.
  float coordinate; ///< Foreground palette coordinate.
};

/** @brief Shares the layer mappings and crossing weights of both endpoints.
 * @param sample Field carrying one or two underlays.
 * @param a Retained opaque palette.
 * @param b Current opaque palette and shared mapping.
 * @param fraction Weight of the current palette.
 * @return Endpoint composites interpolated at the column time. */
HS_HOT_FLASH_MEMBER inline Color4
shade_opaque_pair(const LayeredFieldSample &sample,
                  const GeneratedPaletteState &a,
                  const GeneratedPaletteState &b, float fraction) {
  const auto top = map_layer(sample.value, b);
  const auto under = map_layer(sample.under_value(), b);
  const bool equal = sample.top_z_blend_q16 < 65535u;
  float alpha = sample.coverage * top.alpha;
  Pixel previous =
      alpha > 0.0f ? a.palette->get_color(top.coordinate) : Pixel{};
  const bool blend = a.palette != b.palette;
  Pixel current =
      blend && alpha > 0.0f ? b.palette->get_color(top.coordinate) : Pixel{};
  // Each layer has the same coverage at both endpoints. Quantize the
  // straight-alpha weight once, then interpolate the two RGB pairs separately.
  const auto add = [&](float value, float amount,
                       bool equal_height) HS_HOT_FLASH_MEMBER {
    if (amount <= 0.0f)
      return;
    float upper = alpha;
    float lower = amount * (1.0f - alpha);
    if (equal_height) {
      const float z = sample.top_z_blend();
      upper = alpha * (1.0f - 0.5f * (1.0f - z) * amount);
      lower = amount * (1.0f - 0.5f * (1.0f + z) * alpha);
    }
    alpha = upper + lower;
    if (alpha <= 1.0e-6f) {
      previous = current = Pixel{};
      alpha = 0.0f;
      return;
    }
    const uint16_t weight = frac_to_q16(upper / alpha);
    previous = a.palette->get_color(value).lerp16(previous, weight);
    if (blend)
      current = b.palette->get_color(value).lerp16(current, weight);
  };
  bool done = alpha >= 1.0f && !equal;
  if (!done) {
    const float trans = crossing_transmission(sample.coverage, top.alpha,
                                              sample.under_transmission());
    const float opacity = sample.under_coverage() * trans * under.alpha;
    if (opacity > 0.0f) {
      add(under.coordinate, opacity, equal && sample.coverage > 0.0f);
      done = alpha >= 1.0f && (!equal || sample.coverage > 0.0f);
    }
  }
  if (sample.has_underlay2() && !done) {
    const float t0 = crossing_transmission(sample.coverage, top.alpha,
                                           sample.under2_trans0());
    const float t1 = crossing_transmission(sample.under_coverage(), under.alpha,
                                           sample.under2_trans1());
    const auto other = map_layer(sample.under2_value(), b);
    add(other.coordinate, sample.under2_coverage() * t0 * t1 * other.alpha,
        equal && sample.coverage <= 0.0f);
  }
  return Color4(blend ? previous.lerp16(current, frac_to_q16(fraction))
                      : previous,
                alpha);
}

/** @brief Maps a layered field sample to a composited color and palette coordinate.
 * @param sample Layered field sample with positive underlay coverage.
 * @param state Palette controls and resources.
 * @return Straight-alpha composite of foreground over underlays. */
HS_SIZE_FLASH_MEMBER inline LayeredColor
shade_layered_palette(const LayeredFieldSample &sample,
                      const GeneratedPaletteState &state) {
  const bool equal_top = sample.top_z_blend_q16 < 65535u;
  if (identity_palette_controls(state)) {
    Color4 acc(Pixel(0, 0, 0), 0.0f);
    if (sample.coverage > 0.0f) {
      acc = state.palette->get(sample.value);
      acc.alpha *= sample.coverage;
      if (acc.alpha >= 1.0f && !equal_top)
        return {acc, sample.value};
    }
    if (sample.under_coverage_q16 != 0u) {
      Color4 under = state.palette->get(sample.under_value());
      under.alpha *= sample.under_coverage() * sample.under_transmission();
      acc = (equal_top && sample.coverage > 0.0f)
                ? composite_equal_height(acc, under, sample.top_z_blend())
                : composite_over(acc, under);
      if (acc.alpha >= 1.0f && (!equal_top || sample.coverage > 0.0f))
        return {acc, sample.value};
    }
    if (sample.has_underlay2()) {
      Color4 under2 = state.palette->get(sample.under2_value());
      under2.alpha *= sample.under2_coverage() * sample.under2_trans0() *
                      sample.under2_trans1();
      acc = (equal_top && sample.coverage <= 0.0f)
                ? composite_equal_height(acc, under2, sample.top_z_blend())
                : composite_over(acc, under2);
    }
    if (sample.has_underlay3() && acc.alpha < 1.0f) {
      Color4 under3 = state.palette->get(sample.under3_value());
      under3.alpha *= sample.under3_coverage() * sample.under3_trans0() *
                      sample.under3_trans1() * sample.under3_trans2();
      acc = composite_over(acc, under3);
    }
    return {acc, sample.value};
  }
  const auto top_map = map_layer(sample.value, state);
  const float top_palette_alpha =
      hs::lerp(state.opacity_low, state.opacity_high, sample.value) *
      top_map.alpha;
  const float top_o = sample.coverage * top_palette_alpha;
  Color4 acc(Pixel(0, 0, 0), 0.0f);
  if (top_o > 0.0f) {
    const float top_g = palette_gain(sample, state);
    acc = state.palette->get(top_map.coordinate);
    acc.alpha *= top_o;
    if (top_g != 1.0f)
      acc.color = acc.color * top_g;
    if (acc.alpha >= 1.0f && !equal_top)
      return {acc, top_map.coordinate};
  }

  float under_palette_alpha = 0.0f;
  if (sample.under_coverage_q16 != 0u || sample.under2_trans1_q16 < 65535u ||
      sample.under3_trans1_q16 < 65535u) {
    const float uv = sample.under_value();
    const auto under_map = map_layer(uv, state);
    under_palette_alpha =
        hs::lerp(state.opacity_low, state.opacity_high, uv) * under_map.alpha;
    if (sample.under_coverage_q16 != 0u) {
      const float eff_trans = crossing_transmission(
          sample.coverage, top_palette_alpha, sample.under_transmission());
      const float under_o =
          sample.under_coverage() * eff_trans * under_palette_alpha;
      if (under_o > 0.0f) {
        const float under_g = brightness_envelope_gain(
            uv, state.brightness_envelope, state.brightness_bottom,
            state.brightness_top);
        Color4 under = state.palette->get(under_map.coordinate);
        under.alpha *= under_o;
        if (under_g != 1.0f)
          under.color = under.color * under_g;
        acc = (equal_top && sample.coverage > 0.0f)
                  ? composite_equal_height(acc, under, sample.top_z_blend())
                  : composite_over(acc, under);
        if (acc.alpha >= 1.0f && (!equal_top || sample.coverage > 0.0f))
          return {acc, top_map.coordinate};
      }
    }
  }

  float under2_palette_alpha = 0.0f;
  if (sample.has_underlay2() || sample.under3_trans2_q16 < 65535u) {
    const float u2v = sample.under2_value();
    const float eff_trans0 = crossing_transmission(
        sample.coverage, top_palette_alpha, sample.under2_trans0());
    const float eff_trans1 = crossing_transmission(
        sample.under_coverage(), under_palette_alpha, sample.under2_trans1());
    const auto u2_map = map_layer(u2v, state);
    const float u2_opacity =
        hs::lerp(state.opacity_low, state.opacity_high, u2v);
    under2_palette_alpha = u2_opacity * u2_map.alpha;
    const float u2_o = sample.under2_coverage() * eff_trans0 * eff_trans1 *
                       u2_opacity * u2_map.alpha;
    if (u2_o > 0.0f) {
      const float u2_g = brightness_envelope_gain(
          u2v, state.brightness_envelope, state.brightness_bottom,
          state.brightness_top);
      Color4 under2 = state.palette->get(u2_map.coordinate);
      under2.alpha *= u2_o;
      if (u2_g != 1.0f)
        under2.color = under2.color * u2_g;
      acc = (equal_top && sample.coverage <= 0.0f)
                ? composite_equal_height(acc, under2, sample.top_z_blend())
                : composite_over(acc, under2);
    }
  }

  if (sample.has_underlay3() && acc.alpha < 1.0f) {
    const float u3v = sample.under3_value();
    const float eff_trans0 = crossing_transmission(
        sample.coverage, top_palette_alpha, sample.under3_trans0());
    const float eff_trans1 = crossing_transmission(
        sample.under_coverage(), under_palette_alpha, sample.under3_trans1());
    const float eff_trans2 = crossing_transmission(
        sample.under2_coverage(), under2_palette_alpha, sample.under3_trans2());
    const auto u3_map = map_layer(u3v, state);
    const float u3_o =
        sample.under3_coverage() * eff_trans0 * eff_trans1 * eff_trans2 *
        hs::lerp(state.opacity_low, state.opacity_high, u3v) * u3_map.alpha;
    if (u3_o > 0.0f) {
      const float u3_g = brightness_envelope_gain(
          u3v, state.brightness_envelope, state.brightness_bottom,
          state.brightness_top);
      Color4 under3 = state.palette->get(u3_map.coordinate);
      under3.alpha *= u3_o;
      if (u3_g != 1.0f)
        under3.color = under3.color * u3_g;
      acc = composite_over(acc, under3);
    }
  }

  return {acc, top_map.coordinate};
}

/** @brief Packs layered color for downstream stages.
 * @param sample Field and its underlays.
 * @param state Palette controls and resources.
 * @return Deferred color carrier with gain already applied. */
HS_HOT_INLINE inline ColorSample
apply_generated_palette_layered(const LayeredFieldSample &sample,
                                const GeneratedPaletteState &state) {
  const auto result = shade_layered_palette(sample, state);
  return {result.color, sample, nullptr, result.coordinate, 0.0f, 1.0f};
}

/** @brief Maps a sampled field into the color carrier.
 * @param sample Sampled field.
 * @param state Palette controls and resources.
 * @return Base color with deferred brightness. */
HS_HOT_ITCM_MEMBER inline ColorSample
apply_generated_palette(const FieldSample &sample,
                        const GeneratedPaletteState &state) {
  const auto controls = palette_controls(sample, state);
  return apply_palette_endpoint_impl(sample, state, controls.value,
                                     controls.opacity, controls.gain);
}
/** @brief Maps a layered field sample into the color carrier.
 * @param sample Layered field sample.
 * @param state Palette controls and resources.
 * @return Straight-alpha composite when underlay is present, else base color. */
HS_HOT_INLINE inline ColorSample
apply_generated_palette(const LayeredFieldSample &sample,
                        const GeneratedPaletteState &state) {
  if (__builtin_expect(sample.has_underlay(), 0))
    return apply_generated_palette_layered(sample, state);
  return apply_generated_palette(static_cast<const FieldSample &>(sample),
                                 state);
}
/** @brief Completes deferred color adjustments.
 * @param sample Color carrier.
 * @return Final straight-alpha color. */
inline Color4 finish(const ColorSample &sample) {
  return finish_color_sample(sample);
}

/** @brief Blends two authored mechanic contributions into one unit-strength scalar.
 * @param from_scalar Outgoing endpoint's signal.
 * @param from_amount Outgoing mechanic strength.
 * @param to_scalar Incoming endpoint's signal.
 * @param to_amount Incoming mechanic strength.
 * @param fraction Incoming endpoint weight.
 * @return Equivalent signal for a unit-strength mechanic. */
template <ColorModulation::Mechanic Kind>
HS_HOT_INLINE inline float
blend_modulation_scalar(float from_scalar, float from_amount, float to_scalar,
                        float to_amount, float fraction) {
  using M = ColorModulation::Mechanic;
  if constexpr (Kind == M::HUE_ROTATION)
    return math::wrap_t(
        hs::lerp(from_amount * from_scalar, to_amount * to_scalar, fraction));
  else if constexpr (Kind == M::POSITIVE_LIGHTNESS_LIFT)
    return hs::lerp(from_amount * hs::clamp(from_scalar, 0.0f, 1.0f),
                    to_amount * hs::clamp(to_scalar, 0.0f, 1.0f), fraction);
  else {
    static_assert(Kind == M::OPACITY);
    const auto opacity = [](float scalar, float amount) {
      return ColorModulation::Opacity::apply(Color4(Pixel(0, 0, 0), 1.0f),
                                             scalar, {amount})
          .alpha;
    };
    return 2.0f * hs::lerp(opacity(from_scalar, from_amount),
                           opacity(to_scalar, to_amount), fraction) -
           1.0f;
  }
}

/** @brief Blends contributions for a runtime mechanic.
 * @param kind Color transformation.
 * @param from_scalar Outgoing endpoint's signal.
 * @param from_amount Outgoing mechanic strength.
 * @param to_scalar Incoming endpoint's signal.
 * @param to_amount Incoming mechanic strength.
 * @param fraction Incoming endpoint weight.
 * @return Equivalent signal for a unit-strength mechanic. */
HS_HOT_FLASH_MEMBER inline float
blend_modulation_scalar(ColorModulation::Mechanic kind, float from_scalar,
                        float from_amount, float to_scalar, float to_amount,
                        float fraction) {
  using M = ColorModulation::Mechanic;
  if (kind == M::HUE_ROTATION)
    return blend_modulation_scalar<M::HUE_ROTATION>(
        from_scalar, from_amount, to_scalar, to_amount, fraction);
  if (kind == M::POSITIVE_LIGHTNESS_LIFT)
    return blend_modulation_scalar<M::POSITIVE_LIGHTNESS_LIFT>(
        from_scalar, from_amount, to_scalar, to_amount, fraction);
  return blend_modulation_scalar<M::OPACITY>(from_scalar, from_amount,
                                             to_scalar, to_amount, fraction);
}

/** @brief Authored spatial and displacement signals for one changing layer. */
struct PathModulationMix {
  /// Mechanic strength of the spatial endpoint.
  float spatial_amount = 0.0f;
  /// Mechanic strength of the displacement endpoint.
  float path_amount = 0.0f;
  /// Incoming endpoint weight, or negative when inactive.
  float fraction = -1.0f;
  /// Whether the displacement endpoint is outgoing.
  bool path_first = false;

  /// @return Whether the layer carries a source transition.
  bool active() const { return fraction >= 0.0f; }

  /** @brief Blends source signals for a statically selected mechanic.
   * @param spatial Spatial source signal.
   * @param path Displacement path length.
   * @return Equivalent signal for a unit-strength mechanic. */
  template <ColorModulation::Mechanic Kind>
  HS_HOT_INLINE float sample(float spatial, float path) const {
    return sample_with(blend_modulation_scalar<Kind>, spatial, path);
  }

  /** @brief Blends source signals for a runtime mechanic.
   * @param kind Color transformation.
   * @param spatial Spatial source signal.
   * @param path Displacement path length.
   * @return Equivalent signal for a unit-strength mechanic. */
  HS_HOT_INLINE float sample(ColorModulation::Mechanic kind, float spatial,
                             float path) const {
    return sample_with(
        [kind](float a, float amount_a, float b, float amount_b, float t) {
          return blend_modulation_scalar(kind, a, amount_a, b, amount_b, t);
        },
        spatial, path);
  }

private:
  template <typename Blend>
  HS_HOT_INLINE float sample_with(Blend blend, float spatial,
                                  float path) const {
    if (path_first)
      return blend(path, path_amount, spatial, spatial_amount, fraction);
    return blend(spatial, spatial_amount, path, path_amount, fraction);
  }
};

/** @brief One color modulation's prepared endpoint pair. */
struct ModulationState {
  const Modulation::Prepared *current = nullptr;  ///< Current spatial source.
  const Modulation::Prepared *previous = nullptr; ///< Retained spatial source.
  Pattern::SourceKind source = Pattern::SourceKind::NOISE; ///< Scalar source.
  ColorModulation::Params mechanic; ///< Color operation and strength.
  bool enabled = false;             ///< Whether this layer contributes.
  bool paired_cube_ready =
      false; ///< Immutable endpoints admit shared cube taps.
  /// Transition between a spatial and a displacement signal.
  PathModulationMix path_mix{};
  /** @brief Selects or blends the signal this layer consumes.
   * @param spatial Spatial source signal.
   * @param path Displacement path length.
   * @return Signal after any enabled source transition. */
  template <bool MixPath = true>
  HS_HOT_INLINE float scalar(float spatial, float path) const {
    if constexpr (MixPath)
      if (path_mix.active())
        return path_mix.sample(mechanic.kind, spatial, path);
    return spatial;
  }
};

/** @brief Interval-base cache tier of a borrowed palette view. */
enum class CacheTier : uint8_t {
  NONE, ///< No OKLab rows, or only one RGB hue table.
  LAB,  ///< OKLab rows without RGB hue tables.
  RGB   ///< OKLab rows with both RGB hue tables.
};

/** @brief Cache tier of a borrowed palette view.
 * @param lab Interval cache view.
 * @return The view's tier. */
HS_HOT_INLINE inline CacheTier cache_tier(const PaletteLabTimeView &lab) {
  if (!lab.low)
    return CacheTier::NONE;
  if (lab.rgb_low && lab.rgb_high)
    return CacheTier::RGB;
  return !lab.rgb_low && !lab.rgb_high ? CacheTier::LAB : CacheTier::NONE;
}

/** @brief Whether a modulation layer changes color.
 * @param modulation Layer controls.
 * @return Whether the layer is enabled with nonzero strength. */
HS_HOT_INLINE inline bool modulation_active(const ModulationState &modulation) {
  return ColorModulation::active(modulation.enabled, modulation.mechanic);
}

/** @brief Whether a modulation layer is inert or only rotates hue.
 * @param modulation Layer controls.
 * @return Whether the layer leaves everything but hue unchanged. */
HS_HOT_INLINE inline bool hue_only(const ModulationState &modulation) {
  return ColorModulation::hue_only(modulation.enabled, modulation.mechanic);
}

/** @brief Finishing route of a cached palette followed by one layer. */
enum class CachedColorPath : uint8_t {
  CANONICAL,       ///< Canonical endpoint blending.
  RGB_PHASE,       ///< RGB hue tables at one column phase.
  LAB_ENDPOINT,    ///< OKLab rows at the current endpoint.
  LAB_HUE_INTERVAL ///< OKLab rows with an interpolated hue.
};

/** @brief Selects the cached finishing route of a palette and one layer.
 * @param prepared Palette endpoints and cache view.
 * @param modulation Layer controls.
 * @param fraction Column endpoint weight.
 * @param phase_ready Whether the layer admits one shared column phase.
 * @return The admitted route, or CANONICAL. */
HS_HOT_INLINE inline CachedColorPath
cached_color_path(const TemporalGeneratedPaletteState &prepared,
                  const ModulationState &modulation, float fraction,
                  bool phase_ready) {
  const bool flat =
      prepared.current.brightness_envelope == BrightnessEnvelope::NONE;
  switch (cache_tier(prepared.lab)) {
  case CacheTier::RGB:
    return interval_fraction(prepared.fraction) && flat && phase_ready &&
                   hue_only(modulation)
               ? CachedColorPath::RGB_PHASE
               : CachedColorPath::CANONICAL;
  case CacheTier::LAB:
    if (fraction == 1.0f && prepared.fraction == 1.0f && flat &&
        hue_only(modulation))
      return CachedColorPath::LAB_ENDPOINT;
    if (fraction == prepared.fraction && fraction > 0.0f && fraction < 1.0f &&
        modulation_active(modulation) &&
        modulation.mechanic.kind == ColorModulation::Mechanic::HUE_ROTATION &&
        flat)
      return CachedColorPath::LAB_HUE_INTERVAL;
    return CachedColorPath::CANONICAL;
  case CacheTier::NONE:
    break;
  }
  return CachedColorPath::CANONICAL;
}

/** @brief Eligible spatial source prepared at the column phase. */
struct PhaseModulationState : ModulationState {
  /// Interpolated axial phases; a directional sine uses the first wave.
  Pattern::SphereSmoothGrid::Prepared grid{};
  const Pattern::SphereNoise::Prepared *noise =
      nullptr; ///< Direct generator; stationary tables borrow current->immutable_table.
  math::Vector noise_offset{}; ///< Noise loop at the column phase.
  bool ready = false;          ///< Whether one shared color tail is admitted.
};

/** @brief Endpoint noise cubes blended by a baked-noise color tail. */
struct CubePhaseModulationState : PhaseModulationState {
  const Pattern::SphereLutView *cube_previous = nullptr; ///< Retained cube.
  const Pattern::SphereLutView *cube_current = nullptr;  ///< Current cube.
  float cube_fraction = 0.0f; ///< Current cube weight.
};

/** @brief Column phase of a family whose source is axial interference. */
struct InterferencePhaseModulationState : PhaseModulationState {};
static_assert(sizeof(Pattern::SphereSmoothGrid::Prepared) == 40);

/** @brief Optional chamber patches shared by a direct-noise color tail.
 * @tparam Chart Chart of the borrowed patches. */
template <typename Chart> struct ChamberChartPhaseState : PhaseModulationState {
  using NoiseChart = Chart; ///< Chart of the borrowed patches.
  const Modulation::ChamberChartPatch<Chart> *noise_previous =
      nullptr; ///< Retained samples.
  const Modulation::ChamberChartPatch<Chart> *noise_current =
      nullptr;                       ///< Current samples.
  math::Quaternion noise_to_chamber; ///< Inverse column projection.
  float noise_fraction = 0.0f;       ///< Current endpoint weight.
  float noise_phase = 0.0f;          ///< Loop phase for uncached lookups.
  bool lazy_noise_offset = false;    ///< Resolve the loop offset on fallback.
};

/** @brief Chamber patches over the dodecahedral chart. */
struct ChamberPhaseModulationState
    : ChamberChartPhaseState<Modulation::DodecahedralChamberChart> {};

/** @brief Column phase state borrowing patches of a chart.
 * @tparam Chart Chart of the borrowed patches. */
template <typename Chart>
using ChamberPhaseStateFor = std::conditional_t<
    std::is_same_v<Chart, Modulation::DodecahedralChamberChart>,
    ChamberPhaseModulationState, ChamberChartPhaseState<Chart>>;

/** @brief Whether a phase state borrows chamber noise patches.
 * @tparam Phase Prepared modulation phase type. */
template <typename Phase>
inline constexpr bool CHAMBER_PHASE = requires {
  typename Phase::NoiseChart;
  requires std::same_as<Phase,
                        ChamberPhaseStateFor<typename Phase::NoiseChart>>;
};

/** @brief Samples one prepared phase, sharing per-pixel cube coordinates.
 * @tparam Phase Prepared modulation phase type.
 * @tparam SinePhase Whether to sample directional-sine phase sources.
 * @param field Source coordinates and displacement travel.
 * @param prepared Ready column phase.
 * @param scratch Lookups shared by this phase tail.
 * @return Source scalar before its mechanic. */
template <typename Phase, bool SinePhase = true>
HS_HOT_INLINE inline float sample_phase_scalar(const FieldSample &field,
                                               const Phase &prepared,
                                               PhaseScratch &scratch)
  requires std::is_base_of_v<PhaseModulationState, Phase>
{
  float scalar = 0.0f;
  if (prepared.source == Pattern::SourceKind::DISPLACEMENT)
    scalar = field.path_length;
  else if (prepared.source == Pattern::SourceKind::NOISE) {
    if constexpr (std::is_same_v<Phase, CubePhaseModulationState>)
      if (prepared.cube_current) {
        const auto &cube = scratch.tap(field.sphere);
        return hs::lerp(
            Pattern::bounded_scalar(cube.sample(*prepared.cube_previous)),
            Pattern::bounded_scalar(cube.sample(*prepared.cube_current)),
            prepared.cube_fraction);
      }
    if (!prepared.noise)
      return Pattern::bounded_scalar(
          prepared.current->immutable_table->sample_tap(
              *prepared.current, scratch.tap(field.sphere)));
    bool cached = false;
    if constexpr (CHAMBER_PHASE<Phase>)
      if (prepared.noise_previous && prepared.noise_current)
        cached = Modulation::sample_chamber_noise(
            field.sphere, prepared.noise_to_chamber, *prepared.noise_previous,
            *prepared.noise_current, prepared.noise_fraction, scalar);
    if (!cached) {
      const auto &noise = *prepared.noise;
      auto noise_offset = prepared.noise_offset;
      if constexpr (CHAMBER_PHASE<Phase>)
        if (prepared.lazy_noise_offset)
          noise_offset = math::noise_sphere_loop_offset(prepared.noise_phase);
      const auto q = math::noise_sphere_coordinate(
          scratch.admit(field.sphere).value(), noise.scale, noise_offset);
      scalar = Pattern::bounded_scalar(
          Pattern::SphereNoise::sample_fallback(q, noise));
    }
  } else {
    if constexpr (SinePhase)
      if (prepared.source == Pattern::SourceKind::DIRECTIONAL_SINE)
        return Pattern::DirectionalSine::sample(scratch.admit(field.sphere),
                                                prepared.grid.a);
    if constexpr (std::is_same_v<Phase, InterferencePhaseModulationState>)
      if (prepared.source == Pattern::SourceKind::SPHERE_INTERFERENCE)
        return Pattern::SphereInterference::sample(scratch.admit(field.sphere),
                                                   prepared.grid);
    scalar = Pattern::SphereSmoothGrid::sample(scratch.admit(field.sphere),
                                               prepared.grid);
  }
  return scalar;
}

/** @brief Accumulates one deferred hue rotation.
 * @param hue Prior hue in turns.
 * @param scalar Source value.
 * @param mechanic Rotation controls.
 * @return Wrapped hue in turns. */
HS_HOT_INLINE inline float
accumulate_hue(float hue, float scalar,
               const ColorModulation::Params &mechanic) {
  return math::wrap_t(hue + math::wrap_t(mechanic.amount * scalar));
}

/** @brief Samples a cached RGB palette with the accumulated phase hue.
 * @param sample Field coordinates and coverage.
 * @param prepared Cached interval base and palette controls.
 * @param hue Accumulated hue in turns.
 * @return Final straight-alpha color. */
HS_HOT_INLINE inline Color4
cached_phase_color(const FieldSample &sample,
                   const TemporalGeneratedPaletteState &prepared, float hue) {
  const auto &state = prepared.current;
  const auto mapped = palette_mapping(sample, state);
  const float alpha = palette_base_opacity(sample, state) * mapped.alpha;
  if (alpha <= 0.0f)
    return Color4(Pixel(0, 0, 0), 0.0f);
  return Color4(PaletteRgbHueLut::sample(prepared.lab, mapped.coordinate, hue),
                alpha);
}

/** @brief Finishes a cached RGB phase through its flash-resident entry point.
 * @param sample Field coordinates and coverage.
 * @param prepared Cached interval base and palette controls.
 * @param hue Accumulated hue in turns.
 * @return Final straight-alpha color. */
HS_HOT_FLASH_MEMBER inline Color4
finish_cached_phase(const FieldSample &sample,
                    const TemporalGeneratedPaletteState &prepared, float hue) {
  return cached_phase_color(sample, prepared, hue);
}

/** @brief Finishes a cached RGB palette through one prepared phase.
 * @tparam Phase Prepared modulation phase type.
 * @tparam SinePhase Whether directional-sine phase sampling is supported.
 * @param sample Shared field coordinates.
 * @param prepared Prepared palette endpoints.
 * @param modulation Ready column phase.
 * @param output Receives the final straight-alpha color.
 * @return Whether this phase and RGB cache admit direct finishing. */
template <typename Phase, bool SinePhase = true>
HS_HOT_FLASH_MEMBER inline bool
shade_cached_phase(const FieldSample &sample,
                   const TemporalGeneratedPaletteState &prepared,
                   const Phase &modulation, Color4 &output)
  requires std::is_base_of_v<PhaseModulationState, Phase>
{
  if (cached_color_path(prepared, modulation, prepared.fraction,
                        modulation.ready) != CachedColorPath::RGB_PHASE)
    return false;
  PhaseScratch scratch;
  const float hue =
      modulation_active(modulation)
          ? accumulate_hue(0.0f,
                           Color::sample_phase_scalar<Phase, SinePhase>(
                               sample, modulation, scratch),
                           modulation.mechanic)
          : 0.0f;
  output = finish_cached_phase(sample, prepared, hue);
  return true;
}

/** @brief Accumulates one deferred positive lightness lift.
 * @param lift Prior lift.
 * @param scalar Source value.
 * @param mechanic Lift controls.
 * @return Combined unit-range lift. */
HS_HOT_INLINE inline float
accumulate_lift(float lift, float scalar,
                const ColorModulation::Params &mechanic) {
  const float lift_value = mechanic.amount * hs::clamp(scalar, 0.0f, 1.0f);
  return lift + (1.0f - lift) * lift_value;
}

/** @brief Updates deferred perceptual state from one scalar.
 * @param sample Carrier to update.
 * @param scalar Source value.
 * @param mechanic Ordered perceptual operation. */
HS_HOT_INLINE inline void
apply_perceptual_scalar(ColorSample &sample, float scalar,
                        const ColorModulation::Params &mechanic) {
  HS_AUDIT_CHECK(mechanic.kind != ColorModulation::Mechanic::OPACITY);
  if (mechanic.kind == ColorModulation::Mechanic::HUE_ROTATION)
    sample.pending_hue = accumulate_hue(sample.pending_hue, scalar, mechanic);
  else
    sample.pending_lift =
        accumulate_lift(sample.pending_lift, scalar, mechanic);
}

/** @brief Finishes an RGB hue-table carrier's color under its brightness gain,
 * leaving no deferred adjustment.
 * @param sample Unlifted carrier bound to RGB hue tables, updated in place. */
HS_HOT_FLASH_MEMBER inline void finish_palette_rgb_gain(ColorSample &sample) {
  const float scale = sample.brightness_gain * Q16_TO_UNIT;
  sample.brightness_gain = 1.0f;
  const Pixel rgb = finish_color_sample(sample).color;
  sample.color.color =
      Pixel(frac_to_q16(rgb.r * scale), frac_to_q16(rgb.g * scale),
            frac_to_q16(rgb.b * scale));
  sample.pending_hue = 0.0f;
  sample.pending_lift = 0.0f;
  sample.hue_rotation = nullptr;
  sample.hue_rotation_gamut = nullptr;
  sample.has_cached_lab = false;
  sample.cached_rgb = nullptr;
}

/** @brief Applies the brightness gain of an RGB hue-table carrier, whose
 * tables hold unit-gain colors, once its color layers are applied.
 * @param sample Carrier after every color layer, updated in place. */
HS_HOT_INLINE inline void settle_palette_rgb_gain(ColorSample &sample) {
  if (sample.cached_rgb && sample.has_cached_lab &&
      sample.pending_lift == 0.0f && sample.brightness_gain != 1.0f)
    finish_palette_rgb_gain(sample);
}

/** @brief Evaluates a bound phase source using its concrete prepared type.
 * @tparam Phase Type of the bound phase.
 * @tparam SinePhase Whether directional sine is supported.
 * @param field Spatial sample.
 * @param state Bound source phase of type Phase.
 * @param scratch Shared spatial lookups.
 * @return Signed scalar before color modulation. */
template <typename Phase, bool SinePhase>
HS_HOT_FLASH_MEMBER inline float
sample_bound_phase(const FieldSample &field, const PhaseModulationState &state,
                   PhaseScratch &scratch) {
  if constexpr (std::same_as<Phase, CubePhaseModulationState>) {
    if (state.source != Pattern::SourceKind::NOISE ||
        !static_cast<const CubePhaseModulationState &>(state).cube_current)
      return sample_bound_phase<PhaseModulationState, SinePhase>(field, state,
                                                                 scratch);
  }
  if constexpr (CHAMBER_PHASE<Phase>)
    if (state.source != Pattern::SourceKind::NOISE)
      return sample_bound_phase<PhaseModulationState, SinePhase>(field, state,
                                                                 scratch);
  return sample_phase_scalar<Phase, SinePhase>(
      field, static_cast<const Phase &>(state), scratch);
}

/** @brief Applies a prepared column phase to a color carrier.
 * @tparam Phase Prepared modulation phase type.
 * @tparam SinePhase Whether directional-sine phase sampling is supported.
 * @param sample Carrier to update.
 * @param prepared Layer state.
 * @param scratch Cached analytic samples for this phase. */
template <typename Phase, bool SinePhase>
HS_HOT_FLASH_MEMBER inline void apply_phase_modulation(ColorSample &sample,
                                                       const Phase &prepared,
                                                       PhaseScratch &scratch)
  requires std::is_base_of_v<PhaseModulationState, Phase>
{
  if (!modulation_active(prepared))
    return;
  apply_perceptual_scalar(
      sample,
      sample_bound_phase<Phase, SinePhase>(sample.field, prepared, scratch),
      prepared.mechanic);
}

/** @brief Applies one modulation mechanic to a color carrier.
 * @param sample Carrier to update.
 * @param scalar Source value.
 * @param mechanic Ordered mechanic. */
HS_HOT_INLINE inline void
apply_mechanic_scalar(ColorSample &sample, float scalar,
                      const ColorModulation::Params &mechanic) {
  if (mechanic.kind == ColorModulation::Mechanic::HUE_ROTATION ||
      mechanic.kind == ColorModulation::Mechanic::POSITIVE_LIGHTNESS_LIFT)
    apply_perceptual_scalar(sample, scalar, mechanic);
  else {
    HS_AUDIT_CHECK(mechanic.kind == ColorModulation::Mechanic::OPACITY);
    sample.color = ColorModulation::Opacity::apply(sample.color, scalar,
                                                   {mechanic.amount});
  }
}
/** @brief Applies one ordered modulation layer.
 * @param sample Color and source coordinates, updated in place.
 * @param state Layer controls and endpoint sources.
 * @param previous Whether to sample the retained endpoint.
 * @tparam MixPath Whether the layer can blend path and spatial signals.
 */
template <bool MixPath = true>
HS_HOT_ITCM_MEMBER inline void
apply_modulation_in_place(ColorSample &sample, const ModulationState &state,
                          bool previous = false) {
  if (!modulation_active(state))
    return;
  float scalar;
  if (state.source == Pattern::SourceKind::DISPLACEMENT)
    scalar = sample.field.path_length;
  else {
    const auto *source = previous ? state.previous : state.current;
    HS_AUDIT_CHECK(source);
    scalar = Modulation::sample(
        *source, Pattern::SphereDirection::admit(sample.field.sphere));
  }
  apply_mechanic_scalar(sample,
                        state.scalar<MixPath>(scalar, sample.field.path_length),
                        state.mechanic);
}

/** @brief Applies one layer to retained and current color endpoints.
 * @tparam MixPath Whether the layer can blend path and spatial signals.
 * @param previous Retained color carrier.
 * @param current Current color carrier.
 * @param state Layer controls and immutable sources. */
template <bool MixPath = true>
HS_HOT_ITCM_MEMBER inline void
apply_modulation_pair_in_place(ColorSample &previous, ColorSample &current,
                               const ModulationState &state) {
  if (!modulation_active(state))
    return;
  if (state.source == Pattern::SourceKind::DISPLACEMENT ||
      previous.field.sphere != current.field.sphere) {
    apply_modulation_in_place<MixPath>(previous, state, true);
    apply_modulation_in_place<MixPath>(current, state, false);
    return;
  }
  HS_AUDIT_CHECK(state.previous && state.current);
  const auto direction = Pattern::SphereDirection::admit(current.field.sphere);
  const auto scalars =
      Modulation::sample_pair(*state.previous, *state.current, direction);
  apply_mechanic_scalar(
      previous,
      state.scalar<MixPath>(scalars.first, previous.field.path_length),
      state.mechanic);
  apply_mechanic_scalar(
      current, state.scalar<MixPath>(scalars.second, current.field.path_length),
      state.mechanic);
}

/** @brief Applies one ordered modulation layer to a copy.
 * @tparam MixPath Whether the layer can blend path and spatial signals.
 * @param input Color and source coordinates.
 * @param state Layer controls and endpoint sources.
 * @param previous Whether to sample the retained endpoint.
 * @return Modulated color carrier. */
template <bool MixPath = true>
inline ColorSample apply_modulation(const ColorSample &input,
                                    const ModulationState &state,
                                    bool previous = false) {
  ColorSample output = input;
  apply_modulation_in_place<MixPath>(output, state, previous);
  return output;
}

} // namespace Pullback::Color
