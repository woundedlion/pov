/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
/** @file
 * @brief sRGB and linear LUTs against the float reference.
 */
#pragma once

#include <cmath>

#include "core/color/color.h"
#include "tests/color_test_util.h"
#include "tests/pixel_test_util.h"
#include "tests/test_fixture.h"
#include "tests/test_harness.h"

namespace hs_test::color_tests {

// ============================================================================
// sRGB <-> linear LUTs vs. float reference
// ============================================================================

/**
 * @brief Verifies sRGB 0 maps to linear 0 and sRGB 255 to max linear.
 */
inline void test_srgb_to_linear_endpoints() {
  HS_EXPECT_EQ(srgb_to_linear(0), 0);
  HS_EXPECT_EQ(srgb_to_linear(255), 65535);
}

/** @brief Split-table and float encoding agree with the full sRGB LUT. */
inline void test_linear_to_srgb8_matches_lut_and_float() {
  constexpr float TIE_TOLERANCE = 1e-3f;
  int split_mismatches = 0;
  int float_mismatches = 0;
  for (int v = 0; v <= 65535; ++v) {
    const uint8_t encoded = linear_to_srgb_lut[v];
    if (linear_to_srgb8(static_cast<uint16_t>(v)) != encoded)
      ++split_mismatches;
    const float level = linear_to_srgb_float(v / 65535.0f) * 255.0f;
    if (std::fabs(level - std::floor(level) - 0.5f) > TIE_TOLERANCE &&
        static_cast<uint8_t>(level + 0.5f) != encoded)
      ++float_mismatches;
  }
  HS_EXPECT_EQ(split_mismatches, 0);
  HS_EXPECT_EQ(float_mismatches, 0);
}

/**
 * @brief Pins MIN_ENCODABLE_ALPHA to the normalized first integer linear
 *        channel that encodes off zero.
 * @details Lower integer inputs encode to sRGB 0. This per-sample cutoff is
 *          distinct from the smaller fractional peak that rounds up to that
 *          first input during pixel accumulation.
 */
inline void test_min_encodable_alpha_is_the_encode_floor() {
  const int V = static_cast<int>(MIN_ENCODABLE_ALPHA * 65535.0f + 0.5f);
  HS_EXPECT_EQ(MIN_ENCODABLE_ALPHA, static_cast<float>(V) / 65535.0f);
  HS_EXPECT_GE(linear_to_srgb8(static_cast<uint16_t>(V)), 1);
  for (int u = 0; u < V; ++u)
    HS_EXPECT_EQ(linear_to_srgb8(static_cast<uint16_t>(u)), 0);
}

/**
 * @brief Verifies the 8-bit -> 16-bit linear LUT matches the float reference.
 * @details Matches the float reference (scaled to 16-bit) across all 256 entries
 *          within rounding tolerance.
 */
inline void test_srgb_linear_lut_vs_float_reference() {
  for (int s = 0; s <= 255; ++s) {
    float ref = srgb_to_linear_float(s / 255.0f) * 65535.0f;
    float lut = static_cast<float>(srgb_to_linear(static_cast<uint8_t>(s)));
    HS_EXPECT_NEAR(lut, ref, 0.5f);
  }
}

/**
 * @brief Verifies sRGB -> linear (LUT) -> sRGB (LUT) recovers the 8-bit value.
 */
inline void test_srgb_linear_roundtrip_lut() {
  for (int s = 0; s <= 255; ++s) {
    uint16_t lin = srgb_to_linear(static_cast<uint8_t>(s));
    uint8_t back = linear_to_srgb_lut[lin];
    HS_EXPECT_EQ(static_cast<int>(back), s);
  }
}

/**
 * @brief Verifies srgb_to_linear_interp recovers sub-pixel precision.
 * @details Interpolates between LUT entries so sub-8-bit fractions resolve to
 *          distinct, ordered, monotonic 16-bit values rather than collapsing to
 *          one bucket. Endpoints and 1/255 steps still match the integer LUT.
 */
inline void test_srgb_to_linear_interp_recovers_subpixel_precision() {
  // Endpoints match the integer LUT.
  HS_EXPECT_EQ(srgb_to_linear_interp(0.0f), 0);
  HS_EXPECT_EQ(srgb_to_linear_interp(1.0f), 65535);

  // At exact 1/255 steps the interpolated value equals the integer LUT entry
  // (within float rounding).
  for (int s = 0; s <= 255; ++s) {
    int interp = srgb_to_linear_interp(s / 255.0f);
    int lut = srgb_to_linear(static_cast<uint8_t>(s));
    HS_EXPECT_NEAR(interp, lut, 2);
  }

  // Two sRGB values in the SAME 8-bit bucket (200) but at different fractions
  // must map to DIFFERENT, ordered 16-bit linear values.
  uint16_t a = srgb_to_linear_interp(200.2f / 255.0f);
  uint16_t b = srgb_to_linear_interp(200.8f / 255.0f);
  HS_EXPECT_GT(b, a);
  // ...and both lie between the two LUT entries being interpolated.
  uint16_t e200 = srgb_to_linear(200), e201 = srgb_to_linear(201);
  HS_EXPECT_GE(a, e200);
  HS_EXPECT_LE(a, e201);
  HS_EXPECT_TRUE(b >= e200 && b <= e201);

  // Monotonic non-decreasing across the full range.
  uint16_t prev = 0;
  for (int k = 0; k <= 1000; ++k) {
    uint16_t v = srgb_to_linear_interp(k / 1000.0f);
    if (k > 0)
      HS_EXPECT_GE(v, prev);
    prev = v;
  }
}

/**
 * @brief Verifies the float reference sRGB<->linear round-trip recovers values.
 * @details sRGB -> linear -> sRGB through the float reference functions recovers
 *          the original 8-bit value within half a level.
 */
inline void test_srgb_linear_roundtrip_float() {
  for (int s = 0; s <= 255; ++s) {
    float f = s / 255.0f;
    float lin = srgb_to_linear_float(f);
    float back = linear_to_srgb_float(lin);
    HS_EXPECT_NEAR(back * 255.0f, static_cast<float>(s), 0.5f);
  }
}

} // namespace hs_test::color_tests
