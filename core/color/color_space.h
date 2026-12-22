/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file color_space.h
 * @brief Perceptual color spaces, gamut mapping, and blending.
 */

#include "core/math/scalar_kernels.h"
#include "core/color/pixel.h"
#include "core/color/gamut_lut.h"
#include "core/math/3dmath.h"
#include "core/memory.h"

/**
 * @brief High-precision sRGB float [0,1] -> linear float [0,1].
 * @param s sRGB value in [0, 1].
 * @return Linear value in [0, 1].
 */
inline float srgb_to_linear_float(float s) {
  return (s <= 0.04045f) ? s / 12.92f : powf((s + 0.055f) / 1.055f, 2.4f);
}

/**
 * @brief Inverse: linear float [0,1] -> sRGB float [0,1].
 * @param l Linear value in [0, 1].
 * @return sRGB value in [0, 1].
 */
inline float linear_to_srgb_float(float l) {
  return (l <= 0.0031308f) ? l * 12.92f
                           : 1.055f * powf(l, 1.0f / 2.4f) - 0.055f;
}

// ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
// OKLab / OKLCH Color Space (Björn Ottosson, 2020)
// ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

/**
 * @brief OKLab perceptual color: lightness L and chroma axes a, b.
 */
struct OKLab {
  float L; ///< Lightness in [0, 1].
  float a; ///< Green-red axis; negative is green.
  float b; ///< Blue-yellow axis; negative is blue.
};
/** @brief Rotates the OKLab chroma axes while preserving lightness.
 * @param lab Perceptual color.
 * @param cosine,sine Prepared angle components.
 * @return Rotated perceptual color. */
HS_HOT_INLINE inline OKLab rotate_chroma(OKLab lab, float cosine, float sine) {
  return {lab.L, lab.a * cosine - lab.b * sine, lab.a * sine + lab.b * cosine};
}

/**
 * @brief OKLCH polar color: lightness L, chroma C, hue h (radians).
 */
struct OKLCH {
  float L; ///< Lightness in [0, 1].
  float C; ///< Chroma, >= 0.
  float h; ///< Hue angle, radians.
};

/** @brief Cone-response (LMS) triple, the OKLab intermediate before the cube-root
 *  nonlinearity. */
struct LMS {
  float l; ///< Long-wavelength cone response.
  float m; ///< Medium-wavelength cone response.
  float s; ///< Short-wavelength cone response.
};

/** @brief Linear-RGB triple; channels may lie outside the display gamut. */
struct LinRGB {
  float r; ///< Linear red.
  float g; ///< Linear green.
  float b; ///< Linear blue.
};

/**
 * @brief Linear-RGB -> LMS cone response (the first OKLab matrix).
 * @param r Linear red in [0, 1].
 * @param g Linear green in [0, 1].
 * @param b Linear blue in [0, 1].
 * @return The (l, m, s) cone responses, before the cube-root nonlinearity.
 */
HS_O3_FN inline LMS linear_rgb_to_lms(float r, float g, float b) {
  return {0.4122214708f * r + 0.5363325363f * g + 0.0514459929f * b,
          0.2119034982f * r + 0.6806995451f * g + 0.1073969566f * b,
          0.0883024619f * r + 0.2817188376f * g + 0.6299787005f * b};
}

/**
 * @brief Cube-rooted LMS -> OKLab (the second OKLab matrix).
 * @param l_cbrt Cube-rooted l cone response.
 * @param m_cbrt Cube-rooted m cone response.
 * @param s_cbrt Cube-rooted s cone response.
 * @return The color in OKLab space.
 */
HS_O3_FN inline OKLab lms_to_oklab(float l_cbrt, float m_cbrt, float s_cbrt) {
  return {
      0.2104542553f * l_cbrt + 0.7936177850f * m_cbrt - 0.0040720468f * s_cbrt,
      1.9779984951f * l_cbrt - 2.4285922050f * m_cbrt + 0.4505937099f * s_cbrt,
      0.0259040371f * l_cbrt + 0.7827717662f * m_cbrt - 0.8086757660f * s_cbrt};
}

/**
 * @brief Converts linear RGB [0,1] to OKLab.
 * @param r Linear red in [0, 1].
 * @param g Linear green in [0, 1].
 * @param b Linear blue in [0, 1].
 * @return The color in OKLab space.
 */
inline OKLab linear_rgb_to_oklab(float r, float g, float b) {
  LMS lms = linear_rgb_to_lms(r, g, b);
  return lms_to_oklab(cbrtf(lms.l), cbrtf(lms.m), cbrtf(lms.s));
}

/**
 * @brief Converts linear RGB [0,1] to OKLab through fast_cbrt.
 * @param r Linear red in [0, 1].
 * @param g Linear green in [0, 1].
 * @param b Linear blue in [0, 1].
 * @return The color in OKLab space, accurate to fast_cbrt.
 */
__attribute__((always_inline)) inline OKLab
linear_rgb_to_oklab_fast(float r, float g, float b) {
  LMS lms = linear_rgb_to_lms(r, g, b);
  return lms_to_oklab(math::fast_cbrt(lms.l), math::fast_cbrt(lms.m),
                      math::fast_cbrt(lms.s));
}

/// Row-major OKLab (L, a, b) -> cube-rooted LMS matrix.
inline constexpr float OKLAB_TO_LMS_CBRT[3][3] = {
    {1.0f, 0.3963377774f, 0.2158037573f},
    {1.0f, -0.1055613458f, -0.0638541728f},
    {1.0f, -0.0894841775f, -1.2914855480f}};

/// Row-major cubed-LMS -> linear-RGB matrix (applied after cubing).
inline constexpr float LMS_CBRT_TO_RGB[3][3] = {
    {4.0767416621f, -3.3077115913f, 0.2309699292f},
    {-1.2684380046f, 2.6097574011f, -0.3413193965f},
    {-0.0041960863f, -0.7034186147f, 1.7076147010f}};

/**
 * @brief Converts OKLab to cube-rooted LMS (the inverse OKLab matrix).
 * @param lab Source color in OKLab space.
 * @param l_cbrt Out: cube-rooted l cone response.
 * @param m_cbrt Out: cube-rooted m cone response.
 * @param s_cbrt Out: cube-rooted s cone response.
 */
HS_O3_FN inline void oklab_to_lms_cbrt(OKLab lab, float &l_cbrt, float &m_cbrt,
                                       float &s_cbrt) {
  l_cbrt =
      lab.L + OKLAB_TO_LMS_CBRT[0][1] * lab.a + OKLAB_TO_LMS_CBRT[0][2] * lab.b;
  m_cbrt =
      lab.L + OKLAB_TO_LMS_CBRT[1][1] * lab.a + OKLAB_TO_LMS_CBRT[1][2] * lab.b;
  s_cbrt =
      lab.L + OKLAB_TO_LMS_CBRT[2][1] * lab.a + OKLAB_TO_LMS_CBRT[2][2] * lab.b;
}

/**
 * @brief Converts cube-rooted LMS to unclamped linear RGB (cube + RGB matrix).
 * @param l_cbrt Cube-rooted l cone response.
 * @param m_cbrt Cube-rooted m cone response.
 * @param s_cbrt Cube-rooted s cone response.
 * @param r Out: linear red (may exit gamut before clamping).
 * @param g Out: linear green.
 * @param b Out: linear blue.
 */
HS_O3_FN
inline void lms_cbrt_to_linear_rgb(float l_cbrt, float m_cbrt, float s_cbrt,
                                   float &r, float &g, float &b) {
  float l = l_cbrt * l_cbrt * l_cbrt, m = m_cbrt * m_cbrt * m_cbrt,
        s = s_cbrt * s_cbrt * s_cbrt;

  r = +LMS_CBRT_TO_RGB[0][0] * l + LMS_CBRT_TO_RGB[0][1] * m +
      LMS_CBRT_TO_RGB[0][2] * s;
  g = +LMS_CBRT_TO_RGB[1][0] * l + LMS_CBRT_TO_RGB[1][1] * m +
      LMS_CBRT_TO_RGB[1][2] * s;
  b = +LMS_CBRT_TO_RGB[2][0] * l + LMS_CBRT_TO_RGB[2][1] * m +
      LMS_CBRT_TO_RGB[2][2] * s;
}

/**
 * @brief Converts OKLab to unclamped linear RGB.
 * @param lab Source color in OKLab space.
 * @param r Out: linear red.
 * @param g Out: linear green.
 * @param b Out: linear blue.
 */
HS_O3_FN inline void oklab_to_linear_rgb(OKLab lab, float &r, float &g,
                                         float &b) {
  float l_cbrt, m_cbrt, s_cbrt;
  oklab_to_lms_cbrt(lab, l_cbrt, m_cbrt, s_cbrt);
  lms_cbrt_to_linear_rgb(l_cbrt, m_cbrt, s_cbrt, r, g, b);
}

/**
 * @brief Converts OKLab to unclamped linear RGB.
 * @param lab Source color in OKLab space.
 * @return The linear-RGB triple (may exit gamut before clamping).
 */
HS_O3_FN inline LinRGB oklab_to_linear_rgb(OKLab lab) {
  LinRGB rgb;
  oklab_to_linear_rgb(lab, rgb.r, rgb.g, rgb.b);
  return rgb;
}

/// Lowest linear channel admitted by the numerical gamut gate.
inline constexpr float LINEAR_RGB_GAMUT_MIN = -1e-4f;
/// Highest linear channel admitted by the numerical gamut gate.
inline constexpr float LINEAR_RGB_GAMUT_MAX = 1.0f + 1e-4f;

/**
 * @brief Tests whether a linear-RGB triple lies inside the [0,1] display cube.
 * @param r Finite linear red.
 * @param g Finite linear green.
 * @param b Finite linear blue.
 * @return True if every channel is within [0,1] (with a small epsilon slack).
 */
HS_O3_FN inline bool linear_rgb_in_gamut(float r, float g, float b) {
  const float least = __builtin_fminf(__builtin_fminf(r, g), b);
  const float most = __builtin_fmaxf(__builtin_fmaxf(r, g), b);
  return least >= LINEAR_RGB_GAMUT_MIN && most <= LINEAR_RGB_GAMUT_MAX;
}

/** @brief Chroma backoff from the refined gamut crossing, OKLab units.
 *  @details Keeps re-converted channels inside the gamut gate. */
inline constexpr float GAMUT_CLIP_MARGIN = 2e-5f;

/** @brief Achromatic chroma threshold, OKLab units.
 *  @details Colors below this threshold are gray with no usable hue angle. */
inline constexpr float OKLCH_ACHROMATIC_C = 1e-4f;

/**
 * @brief Gamut boundary bracket grid and the scales indexing it.
 * @details Defaults to the full-resolution flash master.
 */
struct GamutLut {
  /** @brief Flash master, or an arena copy once one is armed. */
  const uint16_t *table = GAMUT_LUT;
  /** @brief Diamond-angle buckets over [0, 4). */
  int angle_steps = GAMUT_LUT_ANGLE_STEPS;
  /** @brief Lightness buckets over [0, 1]. */
  int l_steps = GAMUT_LUT_L_STEPS;
  /** @brief angle_steps / 4, the index scale. */
  float angle_scale = GAMUT_LUT_ANGLE_STEPS * 0.25f;
  /** @brief l_steps, the index scale. */
  float l_scale = GAMUT_LUT_L_STEPS;
};

/**
 * @brief A gamut-grid cell, with the un-truncated coordinates it was binned
 *        from.
 */
struct GamutCell {
  float angle;         /**< Diamond angle scaled onto the angle grid. */
  float lightness;     /**< Lightness scaled onto the L grid. */
  int angle_index;     /**< Clamped truncation of `angle`. */
  int lightness_index; /**< Clamped truncation of `lightness`. */
};

/**
 * @brief Bins a hue direction and lightness onto a gamut grid.
 * @param lut Grid to index: the flash master or an arena copy.
 * @param L OKLab lightness, already clamped to [0, 1].
 * @param a OKLab a coordinate of the hue direction.
 * @param b OKLab b coordinate of the hue direction.
 * @return The cell the ray falls in, plus its fractional coordinates.
 * @details The direction is only binned, so it need not be unit length.
 */
__attribute__((always_inline)) inline GamutCell
gamut_cell(const GamutLut &lut, float L, float a, float b) {
  const float angle = math::diamond_angle(b, a) * lut.angle_scale;
  const float lightness = L * lut.l_scale;
  return {angle, lightness,
          static_cast<int>(hs::clamp(angle, 0.0f, float(lut.angle_steps - 1))),
          static_cast<int>(hs::clamp(lightness, 0.0f, float(lut.l_steps - 1)))};
}

namespace detail {

/** @brief Word offset of a cell's minimum and maximum chroma pair.
 * @param angle_steps Number of angle buckets per lightness row.
 * @param lightness_index Lightness row.
 * @param angle_index Angle bucket.
 * @return Offset of the pair's minimum.
 */
__attribute__((always_inline)) constexpr int
gamut_entry_offset(int angle_steps, int lightness_index, int angle_index) {
  return (lightness_index * angle_steps + angle_index) * 2;
}

/**
 * @brief The single live boundary grid.
 * @details Points at the flash master until init_gamut_lut() arms an arena
 * copy; configure_arenas() restores the master. constinit because other
 * translation units' static initializers may clip through it.
 */
inline constinit GamutLut gamut_lut_state;

} // namespace detail

/** @brief Borrows the active boundary grid.
 * @return Read-only grid binding; initialization and reset may replace it. */
inline const GamutLut &gamut_lut() { return detail::gamut_lut_state; }

/** @brief The full-resolution flash grid. */
inline constexpr GamutLut GAMUT_LUT_MASTER{};

/** @brief Coarsest accepted downsample, an empirical clipping-quality limit.
 *  @details At any grid the GAMUT_SCAN_STEPS walk can stride over a narrow
 *  out-of-gamut gap into a disconnected in-gamut interval on a few rays and
 *  land past the first exit by up to 0.05 chroma; a finer grid lowers how many
 *  rays do that, not by how far. */
inline constexpr int GAMUT_LUT_MIN_ANGLE_STEPS = 128;
/// Coarsest accepted lightness downsample of the gamut grid.
inline constexpr int GAMUT_LUT_MIN_L_STEPS = 64;

/**
 * @brief Downsamples GAMUT_LUT into @p arena and points the clip path at it.
 * @param arena Storage must stay valid until release_gamut_lut(); only a copy
 *        in persistent_arena is released automatically (configure_arenas(),
 *        reset_persistent_arena()). Other arena owners must call
 *        release_gamut_lut() before reusing that storage.
 * @param angle_steps Diamond-angle buckets; must divide GAMUT_LUT_ANGLE_STEPS
 *        and be at least GAMUT_LUT_MIN_ANGLE_STEPS.
 * @param l_steps Lightness buckets; must divide GAMUT_LUT_L_STEPS and be at
 *        least GAMUT_LUT_MIN_L_STEPS.
 * @details The one-argument gamut_scale_to_boundary_lut() uses full-resolution
 * copies; gamut_continuous_chroma_sample() reads the flash master. A coarse cell
 * merges its minima and maxima, which does not certify enclosure of every
 * ray's first exit. Costs gamut_lut_bytes(angle_steps, l_steps) arena bytes.
 */
HS_FLASH_MEMBER inline void init_gamut_lut(Arena &arena, int angle_steps,
                                           int l_steps) {
  HS_CHECK(&arena != &scratch_arena_a && &arena != &scratch_arena_b,
           "init_gamut_lut: global LUT requires non-scratch storage");
  HS_CHECK(angle_steps >= GAMUT_LUT_MIN_ANGLE_STEPS &&
               l_steps >= GAMUT_LUT_MIN_L_STEPS &&
               GAMUT_LUT_ANGLE_STEPS % angle_steps == 0 &&
               GAMUT_LUT_L_STEPS % l_steps == 0,
           "init_gamut_lut: %d x %d must divide the %d x %d flash master and "
           "be at least %d x %d",
           angle_steps, l_steps, GAMUT_LUT_ANGLE_STEPS, GAMUT_LUT_L_STEPS,
           GAMUT_LUT_MIN_ANGLE_STEPS, GAMUT_LUT_MIN_L_STEPS);

  const int sa = GAMUT_LUT_ANGLE_STEPS / angle_steps;
  const int sl = GAMUT_LUT_L_STEPS / l_steps;
  uint16_t *dst = arena.allocate_n<uint16_t>(angle_steps * l_steps * 2);

  for (int l = 0; l < l_steps; ++l) {
    for (int a = 0; a < angle_steps; ++a) {
      uint16_t c_lo = 0xFFFF, c_hi = 0;
      for (int dl = 0; dl < sl; ++dl) {
        for (int da = 0; da < sa; ++da) {
          const int offset = detail::gamut_entry_offset(
              GAMUT_LUT_ANGLE_STEPS, l * sl + dl, a * sa + da);
          c_lo = std::min(c_lo, GAMUT_LUT[offset]);
          c_hi = std::max(c_hi, GAMUT_LUT[offset + 1]);
        }
      }
      const int offset = detail::gamut_entry_offset(angle_steps, l, a);
      dst[offset] = c_lo;
      dst[offset + 1] = c_hi;
    }
  }

  detail::gamut_lut_state = {dst, angle_steps, l_steps, angle_steps * 0.25f,
                             static_cast<float>(l_steps)};
}

/**
 * @brief Drops any arena copy and points the clip path back at the flash master.
 */
inline void release_gamut_lut() { detail::gamut_lut_state = GamutLut{}; }

/**
 * @brief Registration that drops the copy when the persistent arena is handed
 * out again (configure_arenas(), reset_persistent_arena()).
 */
inline const ArenaResetHook GAMUT_LUT_RESET_HOOK{release_gamut_lut};

/** @brief Walk steps per stored gamut bracket.
 *  @details Searches for the first exit in equal steps; out-of-gamut gaps
 *  shorter than one step are missed. */
inline constexpr int GAMUT_SCAN_STEPS = 4;

/** @brief Bisections within the straddling walk step.
 *  @details The residual is the bracket width over GAMUT_SCAN_STEPS, halved
 *  once per bisection. */
inline constexpr int GAMUT_BRACKET_STEPS = 3;
/** Extra bisections over the whole-ray fallback [0, lo], on top of
 * GAMUT_BRACKET_STEPS. */
inline constexpr int GAMUT_FALLBACK_BRACKET_STEPS = 5;

/**
 * @brief Refines a sampled gamut crossing inside a bracketed scale range.
 * @param L Lightness held fixed along the ray.
 * @param a Unit OKLab a of the hue direction; the ray is u * (a, b).
 * @param b Unit OKLab b of the hue direction. Brackets and result are chroma.
 * @param lo Bracket lower bound; probed, not assumed to be in gamut.
 * @param hi Bracket upper bound; probed, and returned only if it is in gamut.
 * @return The refined scale, in gamut by construction.
 * @details Each probe tests the per-channel cubic in u with
 * linear_rgb_in_gamut(). A `lo` outside the gamut falls back to [0, lo]; the
 * scan can miss an out-of-gamut interval between probes.
 */
HS_O3_FN __attribute__((noinline)) inline float
gamut_bracket_refine(float L, float a, float b, float lo, float hi) {
  const float kl = OKLAB_TO_LMS_CBRT[0][1] * a + OKLAB_TO_LMS_CBRT[0][2] * b;
  const float km = OKLAB_TO_LMS_CBRT[1][1] * a + OKLAB_TO_LMS_CBRT[1][2] * b;
  const float ks = OKLAB_TO_LMS_CBRT[2][1] * a + OKLAB_TO_LMS_CBRT[2][2] * b;

  const float kl2 = kl * kl, kl3 = kl2 * kl;
  const float km2 = km * km, km3 = km2 * km;
  const float ks2 = ks * ks, ks3 = ks2 * ks;
  const float l3 = L * L * L, q = 3.0f * L * L, c = 3.0f * L;

  const float r3 = LMS_CBRT_TO_RGB[0][0] * kl3 + LMS_CBRT_TO_RGB[0][1] * km3 +
                   LMS_CBRT_TO_RGB[0][2] * ks3;
  const float r2 =
      c * (LMS_CBRT_TO_RGB[0][0] * kl2 + LMS_CBRT_TO_RGB[0][1] * km2 +
           LMS_CBRT_TO_RGB[0][2] * ks2);
  const float r1 =
      q * (LMS_CBRT_TO_RGB[0][0] * kl + LMS_CBRT_TO_RGB[0][1] * km +
           LMS_CBRT_TO_RGB[0][2] * ks);
  const float g3 = LMS_CBRT_TO_RGB[1][0] * kl3 + LMS_CBRT_TO_RGB[1][1] * km3 +
                   LMS_CBRT_TO_RGB[1][2] * ks3;
  const float g2 =
      c * (LMS_CBRT_TO_RGB[1][0] * kl2 + LMS_CBRT_TO_RGB[1][1] * km2 +
           LMS_CBRT_TO_RGB[1][2] * ks2);
  const float g1 =
      q * (LMS_CBRT_TO_RGB[1][0] * kl + LMS_CBRT_TO_RGB[1][1] * km +
           LMS_CBRT_TO_RGB[1][2] * ks);
  const float b3 = LMS_CBRT_TO_RGB[2][0] * kl3 + LMS_CBRT_TO_RGB[2][1] * km3 +
                   LMS_CBRT_TO_RGB[2][2] * ks3;
  const float b2 =
      c * (LMS_CBRT_TO_RGB[2][0] * kl2 + LMS_CBRT_TO_RGB[2][1] * km2 +
           LMS_CBRT_TO_RGB[2][2] * ks2);
  const float b1 =
      q * (LMS_CBRT_TO_RGB[2][0] * kl + LMS_CBRT_TO_RGB[2][1] * km +
           LMS_CBRT_TO_RGB[2][2] * ks);

  const auto inside = [&](float u) {
    const float rv = ((r3 * u + r2) * u + r1) * u + l3;
    const float gv = ((g3 * u + g2) * u + g1) * u + l3;
    const float bv = ((b3 * u + b2) * u + b1) * u + l3;
    return linear_rgb_in_gamut(rv, gv, bv);
  };

  float x = lo, y = hi;
  int bracket_steps = GAMUT_BRACKET_STEPS;
  if (inside(lo)) {
    const float step = (hi - lo) * (1.0f / GAMUT_SCAN_STEPS);
    int i = 0;
    for (; i < GAMUT_SCAN_STEPS; ++i) {
      y = (i + 1 == GAMUT_SCAN_STEPS) ? hi : x + step;
      if (!inside(y))
        break;
      x = y;
    }
    if (i == GAMUT_SCAN_STEPS)
      return hi;
  } else {
    // The cell minimum over-reads its region; fall back to the whole ray.
    x = 0.0f;
    y = lo;
    bracket_steps += GAMUT_FALLBACK_BRACKET_STEPS;
  }

  for (int i = 0; i < bracket_steps; ++i) {
    const float mid = 0.5f * (x + y);
    if (inside(mid))
      x = mid;
    else
      y = mid;
  }
  return x;
}

/**
 * @brief Estimates sRGB gamut-boundary chroma along a hue direction.
 * @param L OKLab lightness, clamped to [0,1].
 * @param a Unit OKLab a coordinate of the hue direction.
 * @param b Unit OKLab b coordinate of the hue direction.
 * @return The refined sampled crossing minus the shared numerical margin.
 */
HS_O3_FN __attribute__((noinline)) inline float
gamut_max_chroma(float L, float a, float b) {
  const GamutLut &lut = gamut_lut();
  L = hs::clamp(L, 0.0f, 1.0f);
  if (L == 0.0f || L == 1.0f)
    return 0.0f;

  const GamutCell cell = gamut_cell(lut, L, a, b);
  const uint16_t *entry = &lut.table[detail::gamut_entry_offset(
      lut.angle_steps, cell.lightness_index, cell.angle_index)];
  const float c_lo = static_cast<float>(entry[0]) * GAMUT_LUT_INV_SCALE;
  const float c_hi = static_cast<float>(entry[1]) * GAMUT_LUT_INV_SCALE;
  const float boundary = gamut_bracket_refine(L, a, b, c_lo, c_hi);
  return fmaxf(0.0f, boundary - GAMUT_CLIP_MARGIN);
}

/**
 * @brief Estimates sRGB gamut-boundary chroma at an OKLCH coordinate.
 * @param L OKLab lightness, clamped to [0,1].
 * @param h Hue in radians.
 * @return The refined sampled crossing minus the shared numerical margin.
 */
HS_O3_FN __attribute__((noinline)) inline float gamut_max_chroma(float L,
                                                                 float h) {
  return gamut_max_chroma(L, cosf(h), sinf(h));
}

namespace detail {
/** @brief Samples the continuous envelope inside the lightness domain.
 * @param L Lightness strictly between zero and one.
 * @param a OKLab a coordinate of the hue direction.
 * @param b OKLab b coordinate of the hue direction.
 * @return Interpolated chroma boundary.
 */
HS_HOT_FLASH_MEMBER inline float gamut_interior_chroma_sample(float L, float a,
                                                              float b) {
  // This path consumes the stored minima directly, so a
  // coarse grid's width is never narrowed back.
  const GamutLut &lut = GAMUT_LUT_MASTER;

  const GamutCell cell = gamut_cell(lut, L, a, b);
  const int ai = cell.angle_index;
  const int li = cell.lightness_index;
  const float af = cell.angle - floorf(cell.angle);
  const float lf = cell.lightness - floorf(cell.lightness);

  const int angles[3] = {(ai + lut.angle_steps - 1) % lut.angle_steps, ai,
                         (ai + 1) % lut.angle_steps};
  const int lightnesses[3] = {std::max(li - 1, 0), li,
                              std::min(li + 1, lut.l_steps - 1)};
  const auto read_cell_minimum = [&](int row, int column) {
    const int offset = gamut_entry_offset(lut.angle_steps, row, column);
    return static_cast<float>(lut.table[offset]) * GAMUT_LUT_INV_SCALE;
  };

  float cell_minima[3][3];
  for (int row = 0; row < 3; ++row)
    for (int column = 0; column < 3; ++column)
      cell_minima[row][column] =
          read_cell_minimum(lightnesses[row], angles[column]);

  const auto vertex_minimum = [&](int row, int column) {
    return __builtin_fminf(
        __builtin_fminf(cell_minima[row][column], cell_minima[row][column + 1]),
        __builtin_fminf(cell_minima[row + 1][column],
                        cell_minima[row + 1][column + 1]));
  };
  const float v00 = vertex_minimum(0, 0);
  const float v10 = vertex_minimum(0, 1);
  const float v01 = vertex_minimum(1, 0);
  const float v11 = vertex_minimum(1, 1);
  const float angle_blend = math::cubic_kernel(af);
  const float lightness_blend = math::cubic_kernel(lf);
  const float low = li == 0 ? 0.0f : v00 + (v10 - v00) * angle_blend;
  const float high =
      li == lut.l_steps - 1 ? 0.0f : v01 + (v11 - v01) * angle_blend;
  return low + (high - low) * lightness_blend;
}

} // namespace detail

/**
 * @brief Samples a continuous, conservative gamut envelope along a hue
 *        direction.
 * @param L OKLab lightness, clamped to [0,1].
 * @param a OKLab a coordinate of the hue direction.
 * @param b OKLab b coordinate of the hue direction.
 * @return A conservative chroma boundary that varies continuously in L and hue.
 * @details The direction is only binned, so it need not be exactly unit
 * length.
 */
inline float gamut_continuous_chroma_sample(float L, float a, float b) {
  if (!(L > 0.0f && L < 1.0f))
    return 0.0f;
  return detail::gamut_interior_chroma_sample(L, a, b);
}

/**
 * @brief Samples the continuous gamut envelope at a hue angle.
 * @param L OKLab lightness, clamped to [0,1].
 * @param h Hue in radians.
 * @return A conservative chroma boundary that varies continuously in L and hue.
 */
HS_FLASH_MEMBER inline float gamut_continuous_chroma_sample(float L, float h) {
  return gamut_continuous_chroma_sample(L, cosf(h), sinf(h));
}

/**
 * @brief Returns a hue-smoothed, in-gamut chroma envelope.
 * @details The filtered value is capped by the center sample, so smoothing can
 * only move a color farther inside the gamut.
 * @param L OKLab lightness, clamped to [0,1].
 * @param cos_h Cosine of the hue.
 * @param sin_h Sine of the hue.
 * @return Smoothed chroma boundary.
 */
HS_FLASH_MEMBER inline float gamut_continuous_chroma(float L, float cos_h,
                                                     float sin_h) {
  if (!(L > 0.0f && L < 1.0f))
    return 0.0f;
  constexpr float STEP_SIN = 0x1.415e54p-4f; // sinf(PI_F / 40.0f)
  constexpr float STEP_COS = 0x1.fe6bf2p-1f; // cosf(PI_F / 40.0f)
  constexpr float STEP2_SIN = 2.0f * STEP_SIN * STEP_COS;
  constexpr float STEP2_COS = STEP_COS * STEP_COS - STEP_SIN * STEP_SIN;
  const auto tap = [&](float ds, float dc) HS_FLASH_MEMBER {
    return detail::gamut_interior_chroma_sample(L, cos_h * dc - sin_h * ds,
                                                sin_h * dc + cos_h * ds);
  };
  const float center = detail::gamut_interior_chroma_sample(L, cos_h, sin_h);
  const float smoothed =
      (tap(-STEP2_SIN, STEP2_COS) + 2.0f * tap(-STEP_SIN, STEP_COS) +
       4.0f * center + 2.0f * tap(STEP_SIN, STEP_COS) +
       tap(STEP2_SIN, STEP2_COS)) *
      0.1f;
  return __builtin_fminf(center, smoothed);
}

/**
 * @brief Returns a hue-smoothed, in-gamut chroma envelope.
 * @param L OKLab lightness, clamped to [0,1].
 * @param h Hue in radians.
 * @return Smoothed chroma boundary.
 */
HS_FLASH_MEMBER inline float gamut_continuous_chroma(float L, float h) {
  return gamut_continuous_chroma(L, cosf(h), sinf(h));
}

/**
 * @brief Reduces OKLab chroma using a refined sampled gamut boundary.
 * @param lab Source color; lightness is clamped to [0,1].
 * @return The source color or its fixed-lightness, fixed-hue projection.
 */
HS_O3_FN __attribute__((noinline)) inline OKLab
gamut_clip_preserve_chroma(OKLab lab) {
  lab.L = hs::clamp(lab.L, 0.0f, 1.0f);
  const float c_sq = lab.a * lab.a + lab.b * lab.b;
  // divide guard on the hue direction, not the OKLCH_ACHROMATIC_C classifier
  if (!(c_sq > 1e-12f))
    return {lab.L, 0.0f, 0.0f};

  const float c = sqrtf(c_sq);
  const float inverse_c = 1.0f / c;
  const float c_max =
      gamut_max_chroma(lab.L, lab.a * inverse_c, lab.b * inverse_c);
  if (c <= c_max)
    return lab;
  const float scale = c_max * inverse_c;
  return {lab.L, lab.a * scale, lab.b * scale};
}

/**
 * @brief OKLab -> linear RGB with chroma-reduction gamut mapping off the fast
 * path.
 * @param lab Source color in OKLab space.
 * @param r Out: linear red in [0,1] (may sit a hair past the bound; callers
 * still clamp).
 * @param g Out: linear green.
 * @param b Out: linear blue.
 * @details Converts directly first; only when the result leaves the [0,1] cube
 * does it apply gamut_clip_preserve_chroma and re-convert.
 */
inline void oklab_to_linear_rgb_gamut(OKLab lab, float &r, float &g, float &b) {
  oklab_to_linear_rgb(lab, r, g, b);
  if (!linear_rgb_in_gamut(r, g, b)) {
    HS_PROFILE_DEEP(gamut_clip);
    oklab_to_linear_rgb(gamut_clip_preserve_chroma(lab), r, g, b);
  }
}

/**
 * @brief OKLab -> linear RGB with chroma-reduction gamut mapping off the fast
 * path.
 * @param lab Source color in OKLab space.
 * @return The gamut-mapped linear-RGB triple (may sit a hair past the bound;
 * callers still clamp).
 */
inline LinRGB oklab_to_linear_rgb_gamut(OKLab lab) {
  LinRGB rgb;
  oklab_to_linear_rgb_gamut(lab, rgb.r, rgb.g, rgb.b);
  return rgb;
}

/**
 * @brief Builds the cbrt-LMS-space 3x3 equivalent to an OKLab chroma rotation.
 * @param ca Cosine of the rotation angle.
 * @param sa Sine of the rotation angle.
 * @param k Out: row-major 3x3 acting on cube-rooted LMS.
 * @details The OKLab a/b rotation is linear in cube-rooted LMS, so
 * oklab_to_lms_cbrt . rotate . lms_to_oklab folds into one matrix.
 */
inline void hue_rotate_lms_matrix(float ca, float sa, float k[9]) {
  for (int i = 0; i < 3; ++i) {
    OKLab lab = lms_to_oklab(i == 0 ? 1.0f : 0.0f, i == 1 ? 1.0f : 0.0f,
                             i == 2 ? 1.0f : 0.0f);
    float l_cbrt, m_cbrt, s_cbrt;
    oklab_to_lms_cbrt(rotate_chroma(lab, ca, sa), l_cbrt, m_cbrt, s_cbrt);
    k[i] = l_cbrt;
    k[3 + i] = m_cbrt;
    k[6 + i] = s_cbrt;
  }
}

/**
 * @brief Rescales an OKLab color onto a tabulated sRGB gamut boundary.
 * @param lab Source color; lightness is clamped to [0, 1] first.
 * @param lut Boundary grid to read: the flash master or an arena copy.
 * @return The color scaled to the tabulated boundary chroma for its hue and
 *         lightness cell, or the neutral axis when chroma underflows.
 * @details Scales unconditionally, so an in-gamut color is pushed outward to
 * the boundary; call only once the color is known to be out of gamut. The
 * one-Newton-step reciprocal square root is one-sided low, so the rescale
 * lands at or inside the boundary.
 */
__attribute__((always_inline)) inline OKLab
gamut_scale_to_boundary_lut(OKLab lab, const GamutLut &lut) {
  lab.L = hs::clamp(lab.L, 0.0f, 1.0f);
  const float chroma_sq = lab.a * lab.a + lab.b * lab.b;
  if (!(chroma_sq > 1e-12f))
    return {lab.L, 0.0f, 0.0f};
  const float inverse_chroma = math::fast_rsqrt<1>(chroma_sq);
  const GamutCell cell = gamut_cell(lut, lab.L, lab.a, lab.b);
  const uint16_t stored = lut.table[detail::gamut_entry_offset(
      lut.angle_steps, cell.lightness_index, cell.angle_index)];
  const float max_chroma =
      fmaxf(0.0f, static_cast<float>(stored) * GAMUT_LUT_INV_SCALE -
                      GAMUT_CLIP_MARGIN);
  const float scale = max_chroma * inverse_chroma;
  return {lab.L, lab.a * scale, lab.b * scale};
}

/**
 * @brief Cube-rooted LMS to linear RGB, chroma-scaled onto the live gamut grid.
 * @param l_cbrt Cube-rooted l cone response of an out-of-gamut color.
 * @param m_cbrt Cube-rooted m cone response.
 * @param s_cbrt Cube-rooted s cone response.
 * @param r Out: linear red on or inside the tabulated boundary.
 * @param g Out: linear green.
 * @param b Out: linear blue.
 * @details Scales directly to the stored cell minimum instead of refining the
 * bracket. The sampled grid supplies no certified chroma-deficit bound against
 * the exact first exit. Reads gamut_lut().
 */
HS_O3_FN __attribute__((noinline)) inline void
lms_cbrt_scale_to_gamut_lut(float l_cbrt, float m_cbrt, float s_cbrt, float &r,
                            float &g, float &b) {
  const OKLab lab = gamut_scale_to_boundary_lut(
      lms_to_oklab(l_cbrt, m_cbrt, s_cbrt), gamut_lut());
  oklab_to_linear_rgb(lab, r, g, b);
}

/** @brief Gamut-clip policy: chroma reduction refined by bracket bisection. */
struct LmsChromaClip {
  /**
   * @brief Maps an out-of-gamut cube-rooted LMS color into gamut.
   * @param l Cube-rooted l cone response.
   * @param m Cube-rooted m cone response.
   * @param s Cube-rooted s cone response.
   * @param r Out: linear red.
   * @param g Out: linear green.
   * @param b Out: linear blue.
   */
  HS_O3_FN static inline void apply(float l, float m, float s, float &r,
                                    float &g, float &b) {
    const OKLab lab = lms_to_oklab(l, m, s);
    oklab_to_linear_rgb(gamut_clip_preserve_chroma(lab), r, g, b);
  }
};

/** @brief Gamut-clip policy: chroma scale read from `gamut_lut()`. */
struct LmsLutClip {
  /**
   * @brief Maps an out-of-gamut cube-rooted LMS color into gamut.
   * @param l Cube-rooted l cone response.
   * @param m Cube-rooted m cone response.
   * @param s Cube-rooted s cone response.
   * @param r Out: linear red.
   * @param g Out: linear green.
   * @param b Out: linear blue.
   */
  HS_O3_FN static inline void apply(float l, float m, float s, float &r,
                                    float &g, float &b) {
    lms_cbrt_scale_to_gamut_lut(l, m, s, r, g, b);
  }
};

/**
 * @brief Applies a cbrt-LMS 3x3 and converts to linear RGB, gamut-mapping an
 * out-of-gamut result through @p Clip.
 * @tparam Clip Policy with static `apply(l, m, s, r, g, b)`.
 * @param k Row-major 3x3 acting on cube-rooted LMS.
 * @param l_cbrt Cube-rooted l cone response.
 * @param m_cbrt Cube-rooted m cone response.
 * @param s_cbrt Cube-rooted s cone response.
 * @param r Out: linear red.
 * @param g Out: linear green.
 * @param b Out: linear blue.
 */
template <typename Clip>
HS_O3_FN inline void lms_cbrt_transform_rgb_impl(const float k[9], float l_cbrt,
                                                 float m_cbrt, float s_cbrt,
                                                 float &r, float &g, float &b) {
  float ul = k[0] * l_cbrt + k[1] * m_cbrt + k[2] * s_cbrt;
  float um = k[3] * l_cbrt + k[4] * m_cbrt + k[5] * s_cbrt;
  float us = k[6] * l_cbrt + k[7] * m_cbrt + k[8] * s_cbrt;
  lms_cbrt_to_linear_rgb(ul, um, us, r, g, b);
  if (!linear_rgb_in_gamut(r, g, b)) {
    HS_PROFILE_DEEP(gamut_clip);
    Clip::apply(ul, um, us, r, g, b);
  }
}

/**
 * @brief Two-color form of `lms_cbrt_transform_rgb_impl`.
 * @tparam Clip Policy with static `apply(l, m, s, r, g, b)`.
 * @param k Row-major 3x3 acting on cube-rooted LMS.
 * @param l0 First color's cube-rooted l.
 * @param m0 First color's cube-rooted m.
 * @param s0 First color's cube-rooted s.
 * @param l1 Second color's cube-rooted l.
 * @param m1 Second color's cube-rooted m.
 * @param s1 Second color's cube-rooted s.
 * @param r0 Out: first color's linear red.
 * @param g0 Out: first color's linear green.
 * @param b0 Out: first color's linear blue.
 * @param r1 Out: second color's linear red.
 * @param g1 Out: second color's linear green.
 * @param b1 Out: second color's linear blue.
 */
template <typename Clip>
HS_O3_FN inline void
lms_cbrt_transform_rgb2_impl(const float k[9], float l0, float m0, float s0,
                             float l1, float m1, float s1, float &r0, float &g0,
                             float &b0, float &r1, float &g1, float &b1) {
  float ul0 = k[0] * l0 + k[1] * m0 + k[2] * s0;
  float ul1 = k[0] * l1 + k[1] * m1 + k[2] * s1;
  float um0 = k[3] * l0 + k[4] * m0 + k[5] * s0;
  float um1 = k[3] * l1 + k[4] * m1 + k[5] * s1;
  float us0 = k[6] * l0 + k[7] * m0 + k[8] * s0;
  float us1 = k[6] * l1 + k[7] * m1 + k[8] * s1;
  lms_cbrt_to_linear_rgb(ul0, um0, us0, r0, g0, b0);
  lms_cbrt_to_linear_rgb(ul1, um1, us1, r1, g1, b1);
  bool ok0 = linear_rgb_in_gamut(r0, g0, b0);
  bool ok1 = linear_rgb_in_gamut(r1, g1, b1);
  if (!ok0) {
    HS_PROFILE_DEEP(gamut_clip);
    Clip::apply(ul0, um0, us0, r0, g0, b0);
  }
  if (!ok1) {
    HS_PROFILE_DEEP(gamut_clip);
    Clip::apply(ul1, um1, us1, r1, g1, b1);
  }
}

/**
 * @brief Applies a cbrt-LMS 3x3 (from hue_rotate_lms_matrix, optionally
 * uniformly scaled) and converts to linear RGB with gamut mapping.
 * @param k Row-major 3x3 acting on cube-rooted LMS.
 * @param l_cbrt Cube-rooted l cone response.
 * @param m_cbrt Cube-rooted m cone response.
 * @param s_cbrt Cube-rooted s cone response.
 * @param r Out: gamut-mapped linear red (may sit a hair past the bound;
 * callers still clamp).
 * @param g Out: linear green.
 * @param b Out: linear blue.
 * @details In-gamut colors never leave cbrt-LMS; the OKLab form is recomputed
 * only on the chroma-clip slow path.
 */
HS_O3_FN
inline void lms_cbrt_transform_rgb(const float k[9], float l_cbrt, float m_cbrt,
                                   float s_cbrt, float &r, float &g, float &b) {
  lms_cbrt_transform_rgb_impl<LmsChromaClip>(k, l_cbrt, m_cbrt, s_cbrt, r, g,
                                             b);
}

/**
 * @brief Two-pixel lms_cbrt_transform_rgb sharing one code path.
 * @param k Row-major 3x3 acting on cube-rooted LMS.
 * @param l0 Cube-rooted l cone response of the first pixel.
 * @param m0 Cube-rooted m of the first pixel.
 * @param s0 Cube-rooted s of the first pixel.
 * @param l1 Cube-rooted l of the second pixel.
 * @param m1 Cube-rooted m of the second pixel.
 * @param s1 Cube-rooted s of the second pixel.
 * @param r0 Out: gamut-mapped linear red of the first pixel.
 * @param g0 Out: linear green of the first pixel.
 * @param b0 Out: linear blue of the first pixel.
 * @param r1 Out: linear red of the second pixel.
 * @param g1 Out: linear green of the second pixel.
 * @param b1 Out: linear blue of the second pixel.
 * @details Results match two lms_cbrt_transform_rgb calls bit for bit when
 * floating-point reassociation is disabled.
 */
HS_O3_FN
inline void lms_cbrt_transform_rgb2(const float k[9], float l0, float m0,
                                    float s0, float l1, float m1, float s1,
                                    float &r0, float &g0, float &b0, float &r1,
                                    float &g1, float &b1) {
  lms_cbrt_transform_rgb2_impl<LmsChromaClip>(k, l0, m0, s0, l1, m1, s1, r0, g0,
                                              b0, r1, g1, b1);
}

/**
 * @brief lms_cbrt_transform_rgb with the tabulated chroma clip.
 * @param k Row-major 3x3 acting on cube-rooted LMS.
 * @param l_cbrt Cube-rooted l cone response.
 * @param m_cbrt Cube-rooted m cone response.
 * @param s_cbrt Cube-rooted s cone response.
 * @param r Out: linear red on or inside the tabulated boundary.
 * @param g Out: linear green.
 * @param b Out: linear blue.
 * @details Same in-gamut path as lms_cbrt_transform_rgb; an out-of-gamut color
 * goes through lms_cbrt_scale_to_gamut_lut() instead of the bracket bisection.
 */
HS_O3_FN
inline void lms_cbrt_transform_rgb_lut(const float k[9], float l_cbrt,
                                       float m_cbrt, float s_cbrt, float &r,
                                       float &g, float &b) {
  lms_cbrt_transform_rgb_impl<LmsLutClip>(k, l_cbrt, m_cbrt, s_cbrt, r, g, b);
}

/**
 * @brief Two-pixel lms_cbrt_transform_rgb_lut sharing one code path.
 * @param k Row-major 3x3 acting on cube-rooted LMS.
 * @param l0 Cube-rooted l cone response of the first pixel.
 * @param m0 Cube-rooted m of the first pixel.
 * @param s0 Cube-rooted s of the first pixel.
 * @param l1 Cube-rooted l of the second pixel.
 * @param m1 Cube-rooted m of the second pixel.
 * @param s1 Cube-rooted s of the second pixel.
 * @param r0 Out: linear red of the first pixel.
 * @param g0 Out: linear green of the first pixel.
 * @param b0 Out: linear blue of the first pixel.
 * @param r1 Out: linear red of the second pixel.
 * @param g1 Out: linear green of the second pixel.
 * @param b1 Out: linear blue of the second pixel.
 * @details Results match two scalar calls bit for bit when floating-point
 * reassociation is disabled.
 */
HS_O3_FN
inline void lms_cbrt_transform_rgb2_lut(const float k[9], float l0, float m0,
                                        float s0, float l1, float m1, float s1,
                                        float &r0, float &g0, float &b0,
                                        float &r1, float &g1, float &b1) {
  lms_cbrt_transform_rgb2_impl<LmsLutClip>(k, l0, m0, s0, l1, m1, s1, r0, g0,
                                           b0, r1, g1, b1);
}

/**
 * @brief Quantizes a [0,1] linear channel to a 16-bit Pixel component.
 * @param v Linear channel value; clamped to [0, 1].
 * @return The channel as a 16-bit value in [0, 65535].
 * @details Clamps, then rounds to nearest.
 */
HS_O3_FN inline uint16_t float_to_pixel16(float v) { return frac_to_q16(v); }

/**
 * @brief Normalizes a 16-bit linear Pixel to a linear-RGB [0,1] triple.
 * @param p Source color in 16-bit linear space.
 * @return The three channels scaled by 1/65535.
 */
__attribute__((always_inline)) inline LinRGB pixel_to_linrgb(const Pixel &p) {
  return {p.r * Q16_TO_UNIT, p.g * Q16_TO_UNIT, p.b * Q16_TO_UNIT};
}

/**
 * @brief Converts a 16-bit linear Pixel to OKLab using fast cube roots.
 * @param p Source color in 16-bit linear space.
 * @return The color in OKLab space.
 */
__attribute__((always_inline)) inline OKLab
pixel_to_oklab_fast(const Pixel &p) {
  const LinRGB rgb = pixel_to_linrgb(p);
  return linear_rgb_to_oklab_fast(rgb.r, rgb.g, rgb.b);
}

/**
 * @brief Quantizes a linear-RGB [0,1] triple to a 16-bit linear Pixel.
 * @param rgb Source channels; each is clamped to [0, 1].
 * @return The triple as a 16-bit linear Pixel.
 */
__attribute__((always_inline)) inline Pixel linrgb_to_pixel(const LinRGB &rgb) {
  return Pixel(float_to_pixel16(rgb.r), float_to_pixel16(rgb.g),
               float_to_pixel16(rgb.b));
}

/** @brief Scales OKLab chroma and maps the result into the linear RGB gamut.
 * @param color Source linear RGB color.
 * @param scale Chroma multiplier.
 * @return Gamut-mapped linear RGB color. */
__attribute__((always_inline)) inline Pixel
scale_oklab_chroma(const Pixel &color, float scale) {
  OKLab lab = pixel_to_oklab_fast(color);
  lab.a *= scale;
  lab.b *= scale;
  return linrgb_to_pixel(oklab_to_linear_rgb_gamut(lab));
}

/**
 * @brief Quantizes a [0,1] linear channel to an 8-bit sRGB component.
 * @param l Linear channel value; clamped to [0, 1].
 * @return The channel as an 8-bit sRGB value in [0, 255].
 */
inline uint8_t linear_float_to_srgb8(float l) {
  return static_cast<uint8_t>(
      hs::clamp(linear_to_srgb_float(hs::clamp(l, 0.0f, 1.0f)) * 255.0f + 0.5f,
                0.0f, 255.0f));
}

/**
 * @brief Rotates the (a,b) chroma plane in OKLab on a linear-RGB float triple.
 * @param r In/out: linear red in [0, 1].
 * @param g In/out: linear green.
 * @param b In/out: linear blue.
 * @param ca Cosine of the rotation angle.
 * @param sa Sine of the rotation angle.
 * @details Preserves lightness to fast_cbrt accuracy; out-of-gamut rotations
 * reduce chroma during gamut mapping.
 */
HS_O3_FN inline void hue_rotate_rgb(float &r, float &g, float &b, float ca,
                                    float sa) {
  OKLab lab = linear_rgb_to_oklab_fast(r, g, b);

  oklab_to_linear_rgb_gamut(rotate_chroma(lab, ca, sa), r, g, b);
}

/**
 * @brief Perceptual (OKLab) hue rotation with a precomputed rotation.
 * @param c Source color.
 * @param ca Cosine of the rotation angle.
 * @param sa Sine of the rotation angle.
 * @return The hue-rotated color.
 */
inline Color4 hue_rotate(const Color4 &c, float ca, float sa) {
  LinRGB rgb = pixel_to_linrgb(c.color);

  hue_rotate_rgb(rgb.r, rgb.g, rgb.b, ca, sa);

  Color4 result = c;
  result.color = linrgb_to_pixel(rgb);
  return result;
}

/**
 * @brief Cosine/sine of a turn angle from fast trig, renormalized to unit
 * length.
 * @param turns Angle in turns (0..1 = full turn).
 * @param ca Out: cosine of the angle.
 * @param sa Out: sine of the angle.
 * @details fast trig is non-orthonormal; renormalizing keeps a chroma rotation
 * length-preserving (else the scaling compounds per frame under feedback).
 */
__attribute__((always_inline)) inline void
turn_to_unit_cos_sin(float turns, float &ca, float &sa) {
  float angle = turns * (2.0f * math::PI_F);
  ca = math::fast_cosf(angle);
  sa = math::fast_sinf(angle);
  float inv = 1.0f / sqrtf(ca * ca + sa * sa);
  ca *= inv;
  sa *= inv;
}

/**
 * @brief Perceptual (OKLab) hue rotation by a turn amount.
 * @param c Source color.
 * @param amount Rotation in turns (0..1 = full turn).
 * @return The hue-rotated color.
 */
inline Color4 hue_rotate(const Color4 &c, float amount) {
  float ca, sa;
  turn_to_unit_cos_sin(amount, ca, sa);
  return hue_rotate(c, ca, sa);
}

/**
 * @brief A Color4 pre-converted to OKLab for repeated hue rotations.
 * @details hue_rotate(base, amount) matches hue_rotate(c, amount) exactly.
 */
struct HueRotateBase {
  OKLab lab;   /**< Base color in OKLab. */
  Color4 base; /**< Original color; alpha is carried into each result. */
};

/**
 * @brief Precomputes the OKLab form of a color for repeated hue rotations.
 * @param c Base color.
 * @return The precomputed base for hue_rotate(base, amount).
 */
inline HueRotateBase make_hue_rotate_base(const Color4 &c) {
  return {pixel_to_oklab_fast(c.color), c};
}

/**
 * @brief Perceptual (OKLab) hue rotation of a precomputed base color.
 * @param hb Precomputed base from make_hue_rotate_base().
 * @param amount Rotation in turns (0..1 = full turn).
 * @return The hue-rotated color.
 */
inline Color4 hue_rotate(const HueRotateBase &hb, float amount) {
  float ca, sa;
  turn_to_unit_cos_sin(amount, ca, sa);

  float r, g, b;
  oklab_to_linear_rgb_gamut(rotate_chroma(hb.lab, ca, sa), r, g, b);

  Color4 result = hb.base;
  result.color = linrgb_to_pixel({r, g, b});
  return result;
}

/**
 * @brief Rescales an OKLab color onto the flash master's gamut boundary.
 * @param lab Source color; lightness is clamped to [0, 1] first.
 * @return The color scaled to the tabulated boundary chroma for its hue and
 *         lightness cell, or the neutral axis when chroma underflows.
 * @details Uses a full-resolution arena copy when armed, otherwise the flash
 * master; coarse copies do not narrow the result.
 */
HS_HOT_ITCM_MEMBER inline OKLab gamut_scale_to_boundary_lut(OKLab lab) {
  GamutLut lut = GAMUT_LUT_MASTER;
  if (gamut_lut().angle_steps == GAMUT_LUT_ANGLE_STEPS &&
      gamut_lut().l_steps == GAMUT_LUT_L_STEPS)
    lut.table = gamut_lut().table;
  return gamut_scale_to_boundary_lut(lab, lut);
}

/**
 * @brief Applies tabulated gamut clipping to a converted OKLab color.
 * @param raw Unmapped linear RGB for @p lab.
 * @param lab Source color.
 * @return Linear RGB on or inside the tabulated boundary (may sit a hair past
 *         the cube; callers still clamp).
 */
HS_HOT_INLINE inline LinRGB gamut_map_lut(LinRGB raw, const OKLab &lab) {
  if (linear_rgb_in_gamut(raw.r, raw.g, raw.b))
    return raw;
  HS_PROFILE_DEEP(gamut_clip);
  return oklab_to_linear_rgb(gamut_scale_to_boundary_lut(lab));
}

/** @brief Converts OKLab to linear RGB with tabulated gamut clipping.
 * @param lab Source color.
 * @return Gamut-mapped linear RGB. */
inline LinRGB oklab_to_linear_rgb_lut_gamut(OKLab lab) {
  return gamut_map_lut(oklab_to_linear_rgb(lab), lab);
}

/**
 * @brief Cosine and sine of a turn angle from a parabolic approximation.
 * @param turns Angle in turns; wrapped internally.
 * @param cosine Output cosine.
 * @param sine Output sine.
 * @details Not renormalized, unlike turn_to_unit_cos_sin(), so a rotation
 * built from it slightly scales the rotated vector.
 */
inline void hue_cos_sin(float turns, float &cosine, float &sine) {
  const float x = 2.0f * (turns - roundf(turns));
  const auto sine_turn = [](float value) HS_HOT_INLINE {
    const float parabolic = 4.0f * value * (1.0f - fabsf(value));
    return parabolic * (0.775f + 0.225f * fabsf(parabolic));
  };
  sine = sine_turn(x);
  cosine = sine_turn(0.5f - fabsf(x));
}

/**
 * @brief Rotates OKLab hue and returns gamut-mapped linear RGB.
 * @param lab Perceptual input color.
 * @param amount Rotation in turns (0..1 = full turn).
 * @return Hue-rotated linear RGB before quantization.
 * @details Uses hue_cos_sin(), so chroma scales slightly with @p amount; each
 * call rotates a fresh base, so the scaling never compounds.
 */
inline LinRGB hue_rotate_lut_gamut_rgb(OKLab lab, float amount) {
  float cosine, sine;
  hue_cos_sin(amount, cosine, sine);
  lab = rotate_chroma(lab, cosine, sine);
  return oklab_to_linear_rgb_lut_gamut(lab);
}

/** @brief Rotates a perceptual base and quantizes its gamut-mapped RGB.
 * @param base Precomputed perceptual base and alpha.
 * @param amount Rotation in turns.
 * @return Hue-rotated color with the base alpha. */
inline Color4 hue_rotate_lut_gamut(const HueRotateBase &base, float amount) {
  return Color4(linrgb_to_pixel(hue_rotate_lut_gamut_rgb(base.lab, amount)),
                base.base.alpha);
}

/**
 * @brief Perceptual (OKLab) hue rotation clipped straight off the gamut LUT.
 * @param color Source color.
 * @param amount Rotation in turns (0..1 = full turn).
 * @return The hue-rotated color, carrying the source alpha.
 */
inline Color4 hue_rotate_lut_gamut(const Color4 &color, float amount) {
  return hue_rotate_lut_gamut(make_hue_rotate_base(color), amount);
}

/**
 * @brief Blends two straight-alpha colors in premultiplied linear space.
 * @param from Color at mix 0.
 * @param to Color at mix 1.
 * @param mix Blend weight; clamped to [0, 1].
 * @return The blend, unpremultiplied back to straight alpha; a zero-alpha
 *         result carries zero RGB. mix 0 and mix 1 return the corresponding
 *         endpoint verbatim, RGB included.
 * @details Weighting is premultiplied, so a transparent endpoint contributes
 * no RGB — the opposite of Color4::lerp(), which interpolates color and alpha
 * independently.
 */
HS_FLASH_INLINE inline Color4 blend_outputs(const Color4 &from,
                                            const Color4 &to, float mix) {
  mix = hs::clamp(mix, 0.0f, 1.0f);
  if (mix == 0.0f)
    return from;
  if (mix == 1.0f)
    return to;
  float from_weight = from.alpha * (1.0f - mix);
  float to_weight = to.alpha * mix;
  float alpha = from_weight + to_weight;
  float denominator = alpha;
  if (alpha < 0x1p-126f) {
    // Both products can round to zero before their sum becomes representable.
    constexpr float SCALE = 0x1p24f;
    from_weight = (from.alpha * SCALE) * (1.0f - mix);
    to_weight = (to.alpha * SCALE) * mix;
    denominator = from_weight + to_weight;
    alpha = denominator / SCALE;
    if (alpha == 0.0f)
      return Color4();
  }
  const float inv_alpha = 1.0f / denominator;
  return Color4(Pixel(round_linear_channel((from.color.r * from_weight +
                                            to.color.r * to_weight) *
                                           inv_alpha),
                      round_linear_channel((from.color.g * from_weight +
                                            to.color.g * to_weight) *
                                           inv_alpha),
                      round_linear_channel((from.color.b * from_weight +
                                            to.color.b * to_weight) *
                                           inv_alpha)),
                alpha);
}

/**
 * @brief Converts OKLab (Cartesian a,b) to OKLCH (polar C, h).
 * @param lab Source color in OKLab space.
 * @return The color in OKLCH space; hue h in radians.
 */
inline OKLCH oklab_to_oklch(OKLab lab) {
  float c = sqrtf(lab.a * lab.a + lab.b * lab.b);
  float h = atan2f(lab.b, lab.a);
  return {lab.L, c, h};
}

/**
 * @brief Converts OKLCH (polar) to OKLab (Cartesian).
 * @param lch Source color in OKLCH space.
 * @return The color in OKLab space.
 */
inline OKLab oklch_to_oklab(OKLCH lch) {
  return {lch.L, lch.C * cosf(lch.h), lch.C * sinf(lch.h)};
}

/**
 * @brief Convenience: sRGB [0-255] channels to OKLCH.
 * @param r Red channel in [0, 255].
 * @param g Green channel in [0, 255].
 * @param b Blue channel in [0, 255].
 * @return The color in OKLCH space.
 */
inline OKLCH srgb_to_oklch(uint8_t r, uint8_t g, uint8_t b) {
  float rf = srgb_to_linear_lut[r] * Q16_TO_UNIT;
  float gf = srgb_to_linear_lut[g] * Q16_TO_UNIT;
  float bf = srgb_to_linear_lut[b] * Q16_TO_UNIT;
  return oklab_to_oklch(linear_rgb_to_oklab(rf, gf, bf));
}

/**
 * @brief Converts a 16-bit linear Pixel to OKLCH.
 * @param p Source color in 16-bit linear space.
 * @return The color in OKLCH space.
 */
inline OKLCH pixel_to_oklch(const Pixel &p) {
  LinRGB rgb = pixel_to_linrgb(p);
  return oklab_to_oklch(linear_rgb_to_oklab(rgb.r, rgb.g, rgb.b));
}

/**
 * @brief Converts OKLCH to a 16-bit linear Pixel (gamut-clamped).
 * @param lch Source color in OKLCH space.
 * @return The color as a linear-space Pixel.
 */
inline Pixel oklch_to_pixel(OKLCH lch) {
  LinRGB rgb = oklab_to_linear_rgb_gamut(oklch_to_oklab(lch));
  return linrgb_to_pixel(rgb);
}

/**
 * @brief Wraps an angle in radians to [-pi, pi].
 * @param x Angle to wrap; any magnitude.
 * @return The equivalent angle in [-pi, pi]. Both endpoints are reachable: an
 * exact half turn keeps the sign it arrived with.
 */
inline float wrap_angle_pi(float x) {
  // At large |x| the subtraction below rounds away and the loop never finishes.
  // Negated so NaN takes this branch too.
  if (!(fabsf(x) <= 4.0f * math::PI_F))
    x = fmodf(x, 2.0f * math::PI_F);
  while (x > math::PI_F)
    x -= 2.0f * math::PI_F;
  while (x < -math::PI_F)
    x += 2.0f * math::PI_F;
  return x;
}

/**
 * @brief Interpolates two OKLCH colors along the shortest-arc hue.
 * @param a Start color at t == 0.
 * @param b End color at t == 1.
 * @param t Blend weight; may extrapolate outside [0, 1].
 * @return The interpolated OKLCH color with L and C clamped valid.
 * @details Clamping keeps an extrapolated t from yielding negative L or C;
 * hue is left free to wrap.
 */
inline OKLCH lerp_oklch(OKLCH a, OKLCH b, float t) {
  // An achromatic (gray) endpoint has no meaningful hue angle: take the
  // chromatic endpoint's hue for the whole segment. If both ends are gray,
  // pin it to 0.
  float h;
  if (a.C < OKLCH_ACHROMATIC_C && b.C < OKLCH_ACHROMATIC_C) {
    h = 0.0f;
  } else if (a.C < OKLCH_ACHROMATIC_C) {
    h = b.h;
  } else if (b.C < OKLCH_ACHROMATIC_C) {
    h = a.h;
  } else {
    h = a.h + wrap_angle_pi(b.h - a.h) * t;
  }
  float l = hs::clamp(a.L + (b.L - a.L) * t, 0.0f, 1.0f);
  float c = std::max(0.0f, a.C + (b.C - a.C) * t);
  return {l, c, h};
}
