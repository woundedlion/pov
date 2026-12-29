/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
/** @file
 * @brief Color comparison helpers and named palette references.
 */
#pragma once

#include <array>
#include <cmath>

#include "core/color/color_space.h"
#include "core/color/palettes.h"
#include "core/math/3dmath.h"

namespace hs_test {

#define HS_TEST_NAMED_PALETTE(name, A, B, C, D) &Palettes::name,
/// Procedural palette references in roster order.
inline constexpr const Palette *NAMED_PALETTES[] = {
    HS_PROCEDURAL_PALETTE_LIST(HS_TEST_NAMED_PALETTE)};
#undef HS_TEST_NAMED_PALETTE

#define HS_TEST_COEFFICIENTS(name, A, B, C, D)                                 \
  std::array<std::array<float, 3>, 4>{{{HS_PALETTE_VEC3 A},                    \
                                       {HS_PALETTE_VEC3 B},                    \
                                       {HS_PALETTE_VEC3 C},                    \
                                       {HS_PALETTE_VEC3 D}}},
/// Procedural cosine coefficients in roster order.
inline constexpr auto NAMED_PALETTE_COEFFICIENTS =
    std::array{HS_PROCEDURAL_PALETTE_LIST(HS_TEST_COEFFICIENTS)};
#undef HS_TEST_COEFFICIENTS

/**
 * @brief Per-channel budget of an identity pass through OKLab.
 * @details Hue rotation and chroma scaling at identity use fast_cbrt.
 * The srgb_to_oklch to oklch_to_pixel round trip uses cbrtf and polar
 * conversion. Both paths include float to uint16 rounding.
 */
inline constexpr float OKLAB_ROUND_TRIP_TOL = 16.0f;

/** @brief Converts a linear RGB16 pixel to OKLab with precise cube roots.
 * @param pixel Linear RGB16 input.
 * @return Perceptual color coordinates. */
inline OKLab pixel_to_oklab(const Pixel &pixel) {
  const auto rgb = pixel_to_linrgb(pixel);
  return linear_rgb_to_oklab(rgb.r, rgb.g, rgb.b);
}

/**
 * @brief Wraps a hue difference into [-PI, PI] for circular comparison.
 * @param dh Raw hue difference in radians.
 * @return The difference in [-PI, PI], or non-finite input unchanged.
 */
inline float wrap_hue_delta(float dh) {
  if (!std::isfinite(dh))
    return dh;
  return std::remainder(dh, 2.0f * math::PI_F);
}

} // namespace hs_test
