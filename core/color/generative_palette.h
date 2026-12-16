/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file generative_palette.h
 * @brief Recipe-compiled perceptual palettes and stock recipes.
 */

#include "core/math/scalar_kernels.h"
#include "core/math/3dmath.h"
#include "core/color/palette.h"
#include "core/color/palette_recipe.h"
#include "core/color/color_space.h"
#include "core/math/periodic.h"

/**
 * @brief A perceptual palette compiled from a PaletteRecipe.
 * @details Evaluates in OKLab/OKLCh from a small set of control keys plus a
 * lightness and a chroma axis, and clips to sRGB on the way out of get().
 */
class GenerativePalette : public Palette {
public:
  /** @brief One authored control point, in the palette's own chroma basis. */
  struct ControlKey {
    float L; /**< Lightness in [0, 1]. */
    /** Gamut-relative q under a relative chroma basis, absolute C otherwise;
     *  ChromaBasis picks which. */
    float chroma;
    float h; /**< Hue in radians; unwrapped, so it may exceed a turn. */

    /**
     * @brief Constructs a key from its three coordinates.
     * @param lightness Lightness in [0, 1].
     * @param chroma Chroma control in the palette's chroma basis.
     * @param hue Hue in radians, unwrapped.
     */
    constexpr ControlKey(float lightness = 0.0f, float chroma = 0.0f,
                         float hue = 0.0f)
        : L(lightness), chroma(chroma), h(hue) {}
  };

  /**
   * @brief The morphable subset of a palette's state, in 48 bytes.
   * @details Carries the keys and both axes, not the evaluation policy and not
   * the loop-closing hue: a snapshot lerp keeps the receiving palette's own.
   */
  struct Snapshot {
    /** Quantized lightness and chroma plus the raw hue bits. */
    struct Key {
      /// Little-endian: 12-bit L and 12-bit chroma, then the float hue.
      std::array<uint8_t, 7> bytes{};
    };

    std::array<Key, PALETTE_MAX_KEYS> keys{}; ///< First `key_count` used.
    float lightness_low = 0.0f;               ///< Lightness axis lower bound.
    float lightness_high = 0.0f;              ///< Lightness axis upper bound.
    float chroma_low = 0.0f;  ///< Chroma-control axis lower bound.
    float chroma_high = 0.0f; ///< Chroma-control axis upper bound.
    uint8_t key_count = 0;    ///< Live keys, at most `PALETTE_MAX_KEYS`.
    AxisCurve lightness_curve = AxisCurve::CONSTANT; ///< Lightness profile.
    AxisCurve chroma_curve = AxisCurve::CONSTANT;    ///< Chroma profile.
    uint8_t reserved = 0;                            ///< Padding; always 0.
  };

  /** @brief Authoring readout of one evaluated coordinate. */
  struct Diagnostic {
    float L; /**< Requested OKLab lightness before gamut clipping. */
    float C; /**< Requested OKLCh chroma before gamut clipping. */
    /** LOCAL_GAMUT reports the headroom-limited chroma control. ABSOLUTE
     *  reports C / C_max, or the chroma control when C_max is zero. */
    float q;
    float C_max;  /**< Gamut chroma envelope at (L, h_final). */
    float h_path; /**< Hue the color path interpolated. */
    /** h_path after hue torsion. OKLAB_CARTESIAN torsions each key before
     *  interpolating, so it reports h_path there. */
    float h_final;
    /** True when the color left sRGB and get() clipped it. */
    bool fallback_mapped;
  };

  static_assert(sizeof(Snapshot) == 48);

  /** @brief Compiles the default recipe. */
  HS_FLASH_MEMBER GenerativePalette() { initialize(PaletteRecipe{}); }

  /**
   * @brief Compiles a recipe, trapping on a rejected one.
   * @param recipe Recipe to canonicalize and compile.
   * @details try_compile() is the non-trapping form.
   */
  HS_FLASH_MEMBER explicit GenerativePalette(const PaletteRecipe &recipe) {
    PaletteRecipe canonical;
    PaletteCompileStatus status;
    const bool compiled = canonicalize(recipe, canonical, status);
    HS_CHECK(compiled, "GenerativePalette recipe error %d at field %d",
             static_cast<int>(status.code), static_cast<int>(status.field));
    initialize(canonical);
  }

  /**
   * @brief Compiles a recipe without trapping on rejection.
   * @param input Recipe to validate and normalize.
   * @param output Receives the compiled palette; untouched on rejection.
   * @param canonical Receives the normalized recipe the palette was built
   * from; untouched on rejection.
   * @param status Receives the verdict and the offending PaletteRecipeField on
   * both outcomes, and the bitmasks of every silent normalization on success;
   * a rejection clears them along with the recipe they described.
   * @return True when @p input compiled.
   */
  static bool try_compile(const PaletteRecipe &input, GenerativePalette &output,
                          PaletteRecipe &canonical,
                          PaletteCompileStatus &status) {
    PaletteRecipe next_recipe;
    if (!canonicalize(input, next_recipe, status))
      return false;

    GenerativePalette next(Unchecked{}, next_recipe);
    output = next;
    canonical = next_recipe;
    return true;
  }

  /** @brief Validates and normalizes a palette recipe without compiling it.
   * @param input Recipe to validate and normalize.
   * @param canonical Receives the normalized recipe on success.
   * @param status Receives validation and normalization details.
   * @return True when the recipe is valid. */
  static bool canonical_recipe(const PaletteRecipe &input,
                               PaletteRecipe &canonical,
                               PaletteCompileStatus &status) {
    return canonicalize(input, canonical, status);
  }

  /**
   * @brief Captures the morphable state.
   * @return This palette's keys and axes, quantized into 48 bytes.
   */
  Snapshot snapshot() const {
    Snapshot result{};
    result.key_count = key_count;
    result.lightness_low = lightness_axis.low;
    result.lightness_high = lightness_axis.high;
    result.chroma_low = chroma_axis.low;
    result.chroma_high = chroma_axis.high;
    result.lightness_curve = lightness_axis.curve;
    result.chroma_curve = chroma_axis.curve;
    for (int i = 0; i < key_count; ++i)
      result.keys[i] = encode_snapshot_key(keys[i], is_chromatic(keys[i]));
    return result;
  }

  /**
   * @brief Resolves one control key out of a snapshot.
   * @param snapshot Snapshot to read.
   * @param index Key index; clamped to the snapshot's key range.
   * @return The key with both axes applied, or a zeroed key when the snapshot
   * holds none.
   */
  static ControlKey snapshot_key(const Snapshot &snapshot, int index) {
    const int last = std::min<int>(snapshot.key_count, PALETTE_MAX_KEYS) - 1;
    if (last < 0)
      return {};
    index = hs::clamp(index, 0, last);
    return resolve_axes(
        decode_snapshot_key(snapshot.keys[index]),
        {snapshot.lightness_low, snapshot.lightness_high,
         snapshot.lightness_curve},
        {snapshot.chroma_low, snapshot.chroma_high, snapshot.chroma_curve},
        index, last);
  }

  /** @brief How the coordinate is folded across the key run. @return Domain. */
  PaletteDomain palette_domain() const { return domain; }
  /** @brief The space segments interpolate in. @return Color path. */
  ColorPath palette_color_path() const { return color_path; }
  /**
   * @brief Relative-chroma ceiling as a fraction of the gamut envelope.
   * @return Headroom fraction.
   */
  float palette_headroom() const { return headroom; }
  /**
   * @brief Hue shift per unit lightness away from L = 0.5, in radians.
   * @return Torsion in radians.
   */
  float palette_hue_torsion() const { return hue_torsion; }
  /**
   * @brief Start of the source sub-window the keys map across.
   * @return Window start.
   */
  float palette_input_offset() const { return input_offset; }
  /**
   * @brief Width of the source sub-window the keys map across.
   * @return Window width.
   */
  float palette_input_span() const { return input_span; }
  /** @brief Number of live control keys. @return Key count. */
  uint8_t palette_key_count() const { return key_count; }

  /** @brief Sets every control key to one chroma.
   *  @param chroma Chroma in [0, 1], read in the palette's ChromaBasis:
   *  gamut-relative under LOCAL_GAMUT or absolute OKLCh chroma under ABSOLUTE.
   *  get() clips values past the hue's gamut boundary back to it.
   *  @details Collapses the chroma axis to a single value but keeps its curve,
   *  so morph_compatible() against untouched palettes is preserved. */
  HS_FLASH_MEMBER void set_constant_chroma(float chroma) {
    chroma = hs::clamp(chroma, 0.0f, 1.0f);
    chroma_axis = {chroma, chroma, chroma_axis.curve};
    for (int i = 0; i < key_count; ++i)
      keys[i].chroma = chroma;
  }

  /**
   * @brief True when the second half replays the first.
   * @return Whether the domain mirrors.
   */
  bool mirrors_domain() const { return domain == PaletteDomain::MIRROR; }
  /** @brief True when t = 1 rejoins t = 0. @return Whether the domain loops. */
  bool loops_domain() const { return domain == PaletteDomain::LOOP; }

  /**
   * @brief Reports what one coordinate resolved to, for authoring tools.
   * @param t Palette coordinate; clamped to [0, 1].
   * @return Requested OKLCh values before gamut clipping, the gamut envelope,
   * and a flag indicating whether clipping was needed.
   */
  Diagnostic diagnose(float t) const {
    const Evaluated value =
        finish_evaluation(evaluate_path(t, Detail::WITH_DIAGNOSTICS));
    return {value.lab.L,          value.C,      value.q,
            value.C_max,          value.h_path, value.h_final,
            value.fallback_mapped};
  }

  /**
   * @brief Resolves one control key to the OKLCh color it authors.
   * @param index Key index; clamped to the live key range.
   * @return The key with both axes, the chroma basis and hue torsion applied,
   * or a zeroed color when the palette holds no keys.
   */
  OKLCH resolved_oklch_key(int index) const {
    const int last = static_cast<int>(key_count) - 1;
    if (last < 0)
      return {};
    index = hs::clamp(index, 0, last);
    return resolve_key(
        resolve_axes(keys[index], lightness_axis, chroma_axis, index, last),
        true);
  }

  /**
   * @brief True when this palette and @p other can be key-morphed by morph_palettes().
   * @details Requires identical evaluation policy plus corresponding segment
   * hue deltas within half a turn of each other. A loop additionally requires
   * the same integer closing travel, or its seam breaks mid-morph.
   * @param other Candidate morph partner.
   * @return Whether the pair can be key-morphed.
   */
  bool morph_compatible(const GenerativePalette &other) const {
    if (domain != other.domain || easing != other.easing ||
        color_path != other.color_path || chroma_basis != other.chroma_basis ||
        complementary_harmony != other.complementary_harmony ||
        lightness_axis.curve != other.lightness_axis.curve ||
        chroma_axis.curve != other.chroma_axis.curve ||
        key_count != other.key_count || headroom != other.headroom ||
        hue_torsion != other.hue_torsion ||
        falloff_start != other.falloff_start ||
        input_offset != other.input_offset || input_span != other.input_span)
      return false;
    for (int i = 1; i < key_count; ++i) {
      if (fabsf((keys[i].h - keys[i - 1].h) -
                (other.keys[i].h - other.keys[i - 1].h)) >= math::PI_F)
        return false;
    }
    if (domain == PaletteDomain::LOOP) {
      if (fabsf((closing_hue - keys[key_count - 1].h) -
                (other.closing_hue - other.keys[key_count - 1].h)) >=
          math::PI_F)
        return false;
      if (loop_turns() != other.loop_turns())
        return false;
    }
    return true;
  }

  /**
   * @brief Morphs this palette between two palettes with matching key counts.
   * @param from Source palette (amount = 0).
   * @param to Target palette (amount = 1).
   * @param amount Blend amount; clamped to [0, 1].
   * @details Amounts 0 and 1 copy the respective endpoint, including its
   * policy and analytic axes. Interior amounts adopt @p from's policy and
   * interpolate the snapshot keys and the loop-closing hue delta.
   * @p from and @p to need the same key count; a LOOP pair also needs the same
   * integer closing travel. Mismatched axis curves morph through CUSTOM (see
   * morph_snapshots()). PaletteCycler additionally requires morph_compatible().
   */
  HS_FLASH_MEMBER void morph_palettes(const GenerativePalette &from,
                                      const GenerativePalette &to,
                                      float amount) {
    amount = hs::clamp(amount, 0.0f, 1.0f);
    if (amount == 0.0f) {
      *this = from;
      return;
    }
    if (amount == 1.0f) {
      *this = to;
      return;
    }
    // Read both endpoints before the assignment: either may alias *this.
    const Snapshot from_keys = from.snapshot();
    const Snapshot to_keys = to.snapshot();
    const float closing_from = from.closing_hue - from.keys[0].h;
    const float closing_to = to.closing_hue - to.keys[0].h;
    *this = from;
    morph_snapshots(from_keys, to_keys, amount);
    closing_hue =
        keys[0].h + closing_from + (closing_to - closing_from) * amount;
  }

  /**
   * @brief Morphs this palette's keys between two snapshots.
   * @param from Source keys (amount = 0).
   * @param to Target keys (amount = 1).
   * @param amount Blend amount; clamped to [0, 1].
   * @details Keeps this palette's evaluation policy. Both snapshots must carry
   * the same key count. A LOOP domain keeps its own closing travel, re-anchored
   * to the morphed first key. A pair whose axis curves disagree morphs through
   * CUSTOM at every amount, so an endpoint lands on its key run rather than its
   * analytic axis curve.
   */
  HS_FLASH_MEMBER void morph_snapshots(const Snapshot &from, const Snapshot &to,
                                       float amount) {
    HS_CHECK(
        from.key_count >= 2 && from.key_count <= PALETTE_MAX_KEYS &&
            to.key_count >= 2 && to.key_count <= PALETTE_MAX_KEYS &&
            from.key_count == to.key_count,
        "GenerativePalette::morph_snapshots snapshot key count out of range");
    amount = hs::clamp(amount, 0.0f, 1.0f);
    const float closing_travel = closing_hue - keys[0].h;
    const bool matched_curves = from.lightness_curve == to.lightness_curve &&
                                from.chroma_curve == to.chroma_curve;
    if (matched_curves && amount == 0.0f)
      assign(from);
    else if (matched_curves && amount == 1.0f)
      assign(to);
    else
      lerp_keys(from, to, amount);
    closing_hue = keys[0].h + closing_travel;
  }

  /**
   * @brief Evaluates the palette at one coordinate.
   * @param t Palette coordinate; clamped to [0, 1].
   * @return The color, clipped into sRGB at fixed lightness and hue, always
   * fully opaque.
   */
  HS_FLASH_MEMBER Color4 get(float t) const override {
    const LinRGB rgb =
        oklab_to_linear_rgb_gamut(evaluate_path(t, Detail::COLOR_ONLY).lab);
    return Color4(linrgb_to_pixel(rgb), 1.0f);
  }

private:
  HS_FLASH_MEMBER void lerp_keys(const Snapshot &from, const Snapshot &to,
                                 float amount) {
    // Mixed axis curves morph through CUSTOM so the per-key samples apply.
    lightness_axis = {
        from.lightness_low + (to.lightness_low - from.lightness_low) * amount,
        from.lightness_high +
            (to.lightness_high - from.lightness_high) * amount,
        from.lightness_curve == to.lightness_curve ? from.lightness_curve
                                                   : AxisCurve::CUSTOM,
    };
    chroma_axis = {
        from.chroma_low + (to.chroma_low - from.chroma_low) * amount,
        from.chroma_high + (to.chroma_high - from.chroma_high) * amount,
        from.chroma_curve == to.chroma_curve ? from.chroma_curve
                                             : AxisCurve::CUSTOM,
    };
    key_count = from.key_count;
    std::array<ControlKey, PALETTE_MAX_KEYS> from_keys{};
    std::array<ControlKey, PALETTE_MAX_KEYS> to_keys{};
    for (int i = 0; i < key_count; ++i) {
      from_keys[i] = snapshot_key(from, i);
      to_keys[i] = snapshot_key(to, i);
    }
    int anchor = 0;
    for (int i = 0; i < key_count; ++i) {
      if (is_chromatic(from_keys[i]) && is_chromatic(to_keys[i])) {
        anchor = i;
        break;
      }
    }

    const float anchor_delta =
        wrap_angle_pi(to_keys[anchor].h - from_keys[anchor].h);
    // Only the shared anchor takes the shortest arc. Segment travel includes whole turns.
    std::array<float, PALETTE_MAX_KEYS> relative{};
    auto segment_delta = [&](int i) {
      return (to_keys[i].h - to_keys[i - 1].h) -
             (from_keys[i].h - from_keys[i - 1].h);
    };
    for (int i = anchor + 1; i < key_count; ++i)
      relative[i] = relative[i - 1] + segment_delta(i);
    for (int i = anchor - 1; i >= 0; --i)
      relative[i] = relative[i + 1] - segment_delta(i + 1);
    for (int i = 0; i < key_count; ++i) {
      const float hue = from_keys[i].h + (anchor_delta + relative[i]) * amount;
      keys[i] = {from_keys[i].L + (to_keys[i].L - from_keys[i].L) * amount,
                 from_keys[i].chroma +
                     (to_keys[i].chroma - from_keys[i].chroma) * amount,
                 hue};
    }
    for (int i = key_count; i < PALETTE_MAX_KEYS; ++i)
      keys[i] = {};
  }

  /** @brief Tag selecting the constructor that skips recipe validation. */
  struct Unchecked {};

  struct Segment {
    ControlKey left;
    ControlKey right;
    ControlKey envelope;
    float visibility;
    float progress;
    float relationship_position;
  };

  struct Evaluated {
    OKLab lab;
    float C;
    float q;
    float C_max;
    float h_path;
    float h_final;
    bool fallback_mapped;
  };

  /** @brief Whether a path evaluation also fills its diagnostic fields. */
  enum class Detail : uint8_t { COLOR_ONLY, WITH_DIAGNOSTICS };

  struct PathEvaluation {
    OKLab lab;
    /** Zero unless the evaluation was asked for diagnostics. */
    float q;
    float h_path;
    float h_final;
    /** Zero unless the evaluation was asked for diagnostics, or the color path
     *  needed the envelope to realize its chroma. */
    float C_max;
  };

  struct AxisState {
    float low;
    float high;
    AxisCurve curve;
  };

  static constexpr float MAX_SWEEP_TURNS = 16.0f;
  static constexpr float MAX_CUSTOM_DELTA = 16.0f;
  static constexpr float MAX_CUSTOM_ABS_INPUT = 4096.0f;
  static constexpr float MAX_CHROMA_CONTROL = 1.0f;
  static constexpr float MAX_ABS_TORSION = 4.0f * math::PI_F;
  static constexpr float SWEEP_INTEGER_EPS = 1e-6f;
  static constexpr float DIRECTED_TURN_EPS = 1e-5f;
  static constexpr float SNAPSHOT_AXIS_STEPS = 4095.0f;

  static float evaluate_axis(float low, float high, AxisCurve curve,
                             float position) {
    position = hs::clamp(position, 0.0f, 1.0f);
    switch (curve) {
    case AxisCurve::CONSTANT:
      return low;
    case AxisCurve::ASCENDING:
      return low + (high - low) * position;
    case AxisCurve::DESCENDING:
      return high + (low - high) * position;
    case AxisCurve::BELL:
      return low + (high - low) * math::unit_bell(position);
    case AxisCurve::CUP:
      return high - (high - low) * math::unit_bell(position);
    case AxisCurve::CUSTOM:
      HS_CHECK(false, "evaluate_axis: a CUSTOM axis is resolved by the caller");
    }
    return 0.0f;
  }

  static AxisState axis_state(const AxisControls &controls) {
    if (controls.curve == AxisCurve::CONSTANT) {
      const float value = hs::clamp(controls.center, 0.0f, 1.0f);
      return {value, value, controls.curve};
    }
    return {hs::clamp(controls.center - controls.range * 0.5f, 0.0f, 1.0f),
            hs::clamp(controls.center + controls.range * 0.5f, 0.0f, 1.0f),
            controls.curve};
  }

  /** @brief @p key with each non-CUSTOM axis re-evaluated at key @p index of
   *  @p last, the authored value standing for a CUSTOM axis. */
  static ControlKey resolve_axes(ControlKey key, const AxisState &lightness,
                                 const AxisState &chroma, int index, int last) {
    const float position = last > 0 ? index / float(last) : 0.0f;
    if (lightness.curve != AxisCurve::CUSTOM)
      key.L = evaluate_axis(lightness.low, lightness.high, lightness.curve,
                            position);
    if (chroma.curve != AxisCurve::CUSTOM)
      key.chroma =
          evaluate_axis(chroma.low, chroma.high, chroma.curve, position);
    return key;
  }

  HS_FLASH_MEMBER GenerativePalette(Unchecked, const PaletteRecipe &recipe) {
    initialize(recipe);
  }

  static PaletteRecipeField indexed_field(PaletteRecipeField first, int index) {
    return static_cast<PaletteRecipeField>(static_cast<uint8_t>(first) + index);
  }

  static uint64_t field_bit(PaletteRecipeField field) {
    static_assert(static_cast<uint8_t>(PaletteRecipeField::COUNT) <=
                      8 * sizeof(PaletteAdjustments::wrapped_fields),
                  "field_bit needs one bit per PaletteRecipeField; widen the "
                  "adjustment masks alongside the enum");
    return uint64_t{1} << static_cast<uint8_t>(field);
  }

  static bool fail(PaletteCompileStatus &status, PaletteCompileCode code,
                   PaletteRecipeField field) {
    status.adjustments = {};
    status.code = code;
    status.field = field;
    return false;
  }

  template <typename Enum> static bool enum_in_range(Enum value, Enum last) {
    return static_cast<uint8_t>(value) <= static_cast<uint8_t>(last);
  }

  static bool finite(float value, PaletteRecipeField field,
                     PaletteCompileStatus &status) {
    return std::isfinite(value) ||
           fail(status, PaletteCompileCode::NON_FINITE, field);
  }

  HS_FLASH_MEMBER static void clamp_field(float &value, float low, float high,
                                          PaletteRecipeField field,
                                          PaletteCompileStatus &status) {
    const float clamped = hs::clamp(value, low, high);
    if (clamped != value) {
      value = clamped;
      status.adjustments.clamped_fields |= field_bit(field);
    }
  }

  static bool validate_enums(const PaletteRecipe &recipe,
                             PaletteCompileStatus &status) {
    if (!enum_in_range(recipe.domain, PaletteDomain::LOOP))
      return fail(status, PaletteCompileCode::INVALID_ENUM,
                  PaletteRecipeField::PALETTE_DOMAIN);
    if (!enum_in_range(recipe.easing, SegmentEase::SMOOTHSTEP))
      return fail(status, PaletteCompileCode::INVALID_ENUM,
                  PaletteRecipeField::EASING);
    if (!enum_in_range(recipe.color_path, ColorPath::OKLAB_CARTESIAN))
      return fail(status, PaletteCompileCode::INVALID_ENUM,
                  PaletteRecipeField::COLOR_PATH);
    if (!enum_in_range(recipe.hue.mode, HueMode::CUSTOM))
      return fail(status, PaletteCompileCode::INVALID_ENUM,
                  PaletteRecipeField::HUE_MODE);
    if (recipe.hue.mode == HueMode::HARMONY &&
        !enum_in_range(recipe.hue.harmony, PaletteHarmony::SQUARE))
      return fail(status, PaletteCompileCode::INVALID_ENUM,
                  PaletteRecipeField::HARMONY);
    if (!enum_in_range(recipe.hue.direction, HueDirection::COUNTERCLOCKWISE))
      return fail(status, PaletteCompileCode::INVALID_ENUM,
                  PaletteRecipeField::HUE_DIRECTION);
    if (!enum_in_range(recipe.lightness.curve, AxisCurve::CUSTOM))
      return fail(status, PaletteCompileCode::INVALID_ENUM,
                  PaletteRecipeField::LIGHTNESS_CURVE);
    if (!enum_in_range(recipe.chroma.axis.curve, AxisCurve::CUSTOM))
      return fail(status, PaletteCompileCode::INVALID_ENUM,
                  PaletteRecipeField::CHROMA_CURVE);
    // PATH_MINIMUM is a reserved ordinal with no implementation.
    if (!enum_in_range(recipe.chroma.basis, ChromaBasis::ABSOLUTE) ||
        recipe.chroma.basis == ChromaBasis::PATH_MINIMUM)
      return fail(status, PaletteCompileCode::INVALID_ENUM,
                  PaletteRecipeField::CHROMA_BASIS);
    return true;
  }

  static uint8_t control_key_count(const PaletteRecipe &recipe) {
    if (recipe.hue.mode == HueMode::SWEEP)
      return 2;
    if (recipe.hue.mode == HueMode::CUSTOM)
      return 3;
    switch (recipe.hue.harmony) {
    case PaletteHarmony::ANALOGOUS:
    case PaletteHarmony::SPLIT_COMPLEMENTARY:
    case PaletteHarmony::TRIADIC:
      return 3;
    case PaletteHarmony::ACCENTED_ANALOGOUS:
    case PaletteHarmony::TETRADIC:
    case PaletteHarmony::SQUARE:
      return 4;
    case PaletteHarmony::MONOCHROMATIC:
    case PaletteHarmony::COMPLEMENTARY:
      return 2;
    }
    return 2;
  }

  static bool validate_finite(const PaletteRecipe &recipe,
                              PaletteCompileStatus &status) {
    if (recipe.hue.mode != HueMode::CUSTOM &&
        !finite(recipe.hue.base_turns, PaletteRecipeField::BASE_TURNS, status))
      return false;
    if (recipe.hue.mode == HueMode::HARMONY &&
        !finite(recipe.hue.spread_turns, PaletteRecipeField::SPREAD_TURNS,
                status))
      return false;
    if (recipe.hue.mode == HueMode::SWEEP &&
        !finite(recipe.hue.sweep_turns, PaletteRecipeField::SWEEP_TURNS,
                status))
      return false;
    const uint8_t key_count = control_key_count(recipe);
    for (int i = 0; recipe.hue.mode == HueMode::CUSTOM && i < key_count; ++i) {
      if (!finite(recipe.hue.custom_turns[i],
                  indexed_field(PaletteRecipeField::CUSTOM_TURNS_0, i), status))
        return false;
    }
    if (recipe.lightness.curve != AxisCurve::CUSTOM &&
        (!finite(recipe.lightness.center, PaletteRecipeField::LIGHTNESS_CENTER,
                 status) ||
         !finite(recipe.lightness.range, PaletteRecipeField::LIGHTNESS_RANGE,
                 status)))
      return false;
    for (int i = 0;
         recipe.lightness.curve == AxisCurve::CUSTOM && i < key_count; ++i) {
      if (!finite(recipe.lightness.custom[i],
                  indexed_field(PaletteRecipeField::LIGHTNESS_CUSTOM_0, i),
                  status))
        return false;
    }
    if (recipe.chroma.axis.curve != AxisCurve::CUSTOM &&
        (!finite(recipe.chroma.axis.center, PaletteRecipeField::CHROMA_CENTER,
                 status) ||
         !finite(recipe.chroma.axis.range, PaletteRecipeField::CHROMA_RANGE,
                 status)))
      return false;
    for (int i = 0;
         recipe.chroma.axis.curve == AxisCurve::CUSTOM && i < key_count; ++i) {
      if (!finite(recipe.chroma.axis.custom[i],
                  indexed_field(PaletteRecipeField::CHROMA_CUSTOM_0, i),
                  status))
        return false;
    }
    return (recipe.chroma.basis == ChromaBasis::ABSOLUTE ||
            finite(recipe.chroma.headroom, PaletteRecipeField::CHROMA_HEADROOM,
                   status)) &&
           finite(recipe.hue_torsion, PaletteRecipeField::HUE_TORSION,
                  status) &&
           (recipe.domain != PaletteDomain::FALLOFF ||
            finite(recipe.falloff_start, PaletteRecipeField::FALLOFF_START,
                   status)) &&
           finite(recipe.input.offset, PaletteRecipeField::INPUT_OFFSET,
                  status) &&
           finite(recipe.input.span, PaletteRecipeField::INPUT_SPAN, status);
  }

  HS_FLASH_MEMBER static bool canonicalize(const PaletteRecipe &input,
                                           PaletteRecipe &canonical,
                                           PaletteCompileStatus &status) {
    status = {};
    if (input.schema_version != PaletteRecipe::SCHEMA_VERSION)
      return fail(status, PaletteCompileCode::INVALID_SCHEMA,
                  PaletteRecipeField::SCHEMA_VERSION);
    if (!validate_enums(input, status))
      return false;

    PaletteRecipe recipe = input;
    const uint8_t key_count = control_key_count(recipe);
    const PaletteRecipe defaults;
    auto canonicalize_field = [&](auto &value, const auto &replacement,
                                  PaletteRecipeField field) {
      if (value != replacement) {
        value = replacement;
        status.adjustments.canonicalized_fields |= field_bit(field);
      }
    };
    if (recipe.hue.mode != HueMode::HARMONY) {
      canonicalize_field(recipe.hue.harmony, defaults.hue.harmony,
                         PaletteRecipeField::HARMONY);
      canonicalize_field(recipe.hue.spread_turns, defaults.hue.spread_turns,
                         PaletteRecipeField::SPREAD_TURNS);
    }
    if (recipe.hue.mode == HueMode::HARMONY &&
        (recipe.hue.harmony == PaletteHarmony::MONOCHROMATIC ||
         recipe.hue.harmony == PaletteHarmony::COMPLEMENTARY ||
         recipe.hue.harmony == PaletteHarmony::TRIADIC ||
         recipe.hue.harmony == PaletteHarmony::SQUARE))
      canonicalize_field(recipe.hue.spread_turns, defaults.hue.spread_turns,
                         PaletteRecipeField::SPREAD_TURNS);
    if (recipe.hue.mode == HueMode::CUSTOM)
      canonicalize_field(recipe.hue.base_turns, defaults.hue.base_turns,
                         PaletteRecipeField::BASE_TURNS);
    if (recipe.hue.mode != HueMode::SWEEP)
      canonicalize_field(recipe.hue.sweep_turns, defaults.hue.sweep_turns,
                         PaletteRecipeField::SWEEP_TURNS);
    for (int i = recipe.hue.mode == HueMode::CUSTOM ? key_count : 0;
         i < PALETTE_MAX_KEYS; ++i)
      canonicalize_field(recipe.hue.custom_turns[i],
                         defaults.hue.custom_turns[i],
                         indexed_field(PaletteRecipeField::CUSTOM_TURNS_0, i));
    if (recipe.lightness.curve == AxisCurve::CONSTANT)
      canonicalize_field(recipe.lightness.range, defaults.lightness.range,
                         PaletteRecipeField::LIGHTNESS_RANGE);
    if (recipe.lightness.curve == AxisCurve::CUSTOM) {
      canonicalize_field(recipe.lightness.center, defaults.lightness.center,
                         PaletteRecipeField::LIGHTNESS_CENTER);
      canonicalize_field(recipe.lightness.range, defaults.lightness.range,
                         PaletteRecipeField::LIGHTNESS_RANGE);
    }
    for (int i = recipe.lightness.curve == AxisCurve::CUSTOM ? key_count : 0;
         i < PALETTE_MAX_KEYS; ++i)
      canonicalize_field(
          recipe.lightness.custom[i], defaults.lightness.custom[i],
          indexed_field(PaletteRecipeField::LIGHTNESS_CUSTOM_0, i));
    if (recipe.chroma.axis.curve == AxisCurve::CONSTANT)
      canonicalize_field(recipe.chroma.axis.range, defaults.chroma.axis.range,
                         PaletteRecipeField::CHROMA_RANGE);
    if (recipe.chroma.axis.curve == AxisCurve::CUSTOM) {
      canonicalize_field(recipe.chroma.axis.center, defaults.chroma.axis.center,
                         PaletteRecipeField::CHROMA_CENTER);
      canonicalize_field(recipe.chroma.axis.range, defaults.chroma.axis.range,
                         PaletteRecipeField::CHROMA_RANGE);
    }
    for (int i = recipe.chroma.axis.curve == AxisCurve::CUSTOM ? key_count : 0;
         i < PALETTE_MAX_KEYS; ++i)
      canonicalize_field(recipe.chroma.axis.custom[i],
                         defaults.chroma.axis.custom[i],
                         indexed_field(PaletteRecipeField::CHROMA_CUSTOM_0, i));
    if (recipe.domain != PaletteDomain::FALLOFF)
      canonicalize_field(recipe.falloff_start, defaults.falloff_start,
                         PaletteRecipeField::FALLOFF_START);
    if (recipe.chroma.basis == ChromaBasis::ABSOLUTE)
      canonicalize_field(recipe.chroma.headroom, 1.0f,
                         PaletteRecipeField::CHROMA_HEADROOM);
    if (!validate_finite(recipe, status))
      return false;
    clamp_field(recipe.input.offset, 0.0f, 1.0f,
                PaletteRecipeField::INPUT_OFFSET, status);
    clamp_field(recipe.input.span, 0.0f, 1.0f - recipe.input.offset,
                PaletteRecipeField::INPUT_SPAN, status);
    const float wrapped_base = math::wrap_t(recipe.hue.base_turns);
    if (wrapped_base != recipe.hue.base_turns) {
      recipe.hue.base_turns = wrapped_base;
      status.adjustments.wrapped_fields |=
          field_bit(PaletteRecipeField::BASE_TURNS);
    }
    clamp_field(recipe.hue.spread_turns, 0.0f, 0.25f,
                PaletteRecipeField::SPREAD_TURNS, status);
    if (recipe.hue.mode == HueMode::SWEEP &&
        fabsf(recipe.hue.sweep_turns) > MAX_SWEEP_TURNS)
      return fail(status, PaletteCompileCode::HUE_LIMIT,
                  PaletteRecipeField::SWEEP_TURNS);

    for (int i = 0; recipe.hue.mode == HueMode::CUSTOM && i < key_count; ++i) {
      if (fabsf(recipe.hue.custom_turns[i]) > MAX_CUSTOM_ABS_INPUT)
        return fail(status, PaletteCompileCode::HUE_LIMIT,
                    indexed_field(PaletteRecipeField::CUSTOM_TURNS_0, i));
    }
    float custom_offset = floorf(recipe.hue.custom_turns[0]);
    if (recipe.hue.custom_turns[0] - custom_offset >= 1.0f) {
      recipe.hue.custom_turns[0] = 0.0f;
      status.adjustments.canonicalized_fields |=
          field_bit(PaletteRecipeField::CUSTOM_TURNS_0);
      custom_offset = 0.0f;
    }
    if (custom_offset != 0.0f) {
      for (int i = 0; i < key_count; ++i) {
        recipe.hue.custom_turns[i] -= custom_offset;
        status.adjustments.canonicalized_fields |=
            field_bit(indexed_field(PaletteRecipeField::CUSTOM_TURNS_0, i));
      }
    }
    for (int i = 1; i < key_count; ++i) {
      if (fabsf(recipe.hue.custom_turns[i] - recipe.hue.custom_turns[i - 1]) >
          MAX_CUSTOM_DELTA)
        return fail(status, PaletteCompileCode::HUE_LIMIT,
                    indexed_field(PaletteRecipeField::CUSTOM_TURNS_0, i));
    }

    clamp_field(recipe.lightness.center, 0.0f, 1.0f,
                PaletteRecipeField::LIGHTNESS_CENTER, status);
    clamp_field(recipe.lightness.range, 0.0f, 1.0f,
                PaletteRecipeField::LIGHTNESS_RANGE, status);
    for (int i = 0; i < PALETTE_MAX_KEYS; ++i) {
      clamp_field(recipe.lightness.custom[i], 0.0f, 1.0f,
                  indexed_field(PaletteRecipeField::LIGHTNESS_CUSTOM_0, i),
                  status);
    }

    clamp_field(recipe.chroma.axis.center, 0.0f, MAX_CHROMA_CONTROL,
                PaletteRecipeField::CHROMA_CENTER, status);
    clamp_field(recipe.chroma.axis.range, 0.0f, MAX_CHROMA_CONTROL,
                PaletteRecipeField::CHROMA_RANGE, status);
    for (int i = 0; i < PALETTE_MAX_KEYS; ++i) {
      clamp_field(recipe.chroma.axis.custom[i], 0.0f, MAX_CHROMA_CONTROL,
                  indexed_field(PaletteRecipeField::CHROMA_CUSTOM_0, i),
                  status);
    }
    if (recipe.chroma.basis != ChromaBasis::ABSOLUTE)
      clamp_field(recipe.chroma.headroom, 0.0f, 1.0f,
                  PaletteRecipeField::CHROMA_HEADROOM, status);

    if (fabsf(recipe.hue_torsion) > MAX_ABS_TORSION)
      return fail(status, PaletteCompileCode::HUE_LIMIT,
                  PaletteRecipeField::HUE_TORSION);
    if (recipe.domain == PaletteDomain::FALLOFF) {
      if (!(recipe.falloff_start > 2.0f / 3.0f && recipe.falloff_start < 1.0f))
        return fail(status, PaletteCompileCode::INVALID_FALLOFF_START,
                    PaletteRecipeField::FALLOFF_START);
    }

    if (recipe.domain == PaletteDomain::LOOP &&
        recipe.hue.mode == HueMode::SWEEP) {
      const float turns = roundf(recipe.hue.sweep_turns);
      if (fabsf(recipe.hue.sweep_turns - turns) > SWEEP_INTEGER_EPS)
        return fail(status, PaletteCompileCode::NON_INTEGER_LOOP_SWEEP,
                    PaletteRecipeField::SWEEP_TURNS);
      if (recipe.hue.sweep_turns != turns)
        status.adjustments.canonicalized_fields |=
            field_bit(PaletteRecipeField::SWEEP_TURNS);
      recipe.hue.sweep_turns = turns;
    }

    canonical = recipe;
    return true;
  }

  /** @brief Whole turns of a loop's closing travel from the first key. */
  int loop_turns() const {
    return static_cast<int>(
        roundf((closing_hue - keys[0].h) * (1.0f / (2.0f * math::PI_F))));
  }

  HS_FLASH_MEMBER static float directed_delta(float delta,
                                              HueDirection direction) {
    const float wrapped = math::wrap_t(delta);
    switch (direction) {
    case HueDirection::SHORTEST:
      if (wrapped < 0.5f)
        return wrapped;
      if (wrapped > 0.5f)
        return wrapped - 1.0f;
      return delta < 0.0f ? -0.5f : 0.5f;
    case HueDirection::CLOCKWISE:
    case HueDirection::COUNTERCLOCKWISE:
      if (wrapped <= DIRECTED_TURN_EPS || wrapped >= 1.0f - DIRECTED_TURN_EPS)
        return 0.0f;
      return direction == HueDirection::CLOCKWISE ? wrapped - 1.0f : wrapped;
    }
    return 0.0f;
  }

  HS_FLASH_MEMBER static void resolve_axis(const AxisControls &controls,
                                           uint8_t count,
                                           float out[PALETTE_MAX_KEYS]) {
    const AxisState axis = axis_state(controls);
    for (int i = 0; i < count; ++i) {
      const float position = i / float(count - 1);
      out[i] = axis.curve == AxisCurve::CUSTOM
                   ? controls.custom[i]
                   : evaluate_axis(axis.low, axis.high, axis.curve, position);
    }
  }

  HS_FLASH_MEMBER static float resolve_harmony(const PaletteRecipe &recipe,
                                               float hues[PALETTE_MAX_KEYS]) {
    const float base = recipe.hue.base_turns;
    const float spread = recipe.hue.spread_turns;
    const float orientation =
        recipe.hue.direction == HueDirection::CLOCKWISE ? -1.0f : 1.0f;
    // Offsets, not absolute hues: differencing base-shifted hues rounds a
    // half-turn step to either side of directed_delta's SHORTEST tie.
    float relationship[4] = {};
    uint8_t relationship_count = 3;
    switch (recipe.hue.harmony) {
    case PaletteHarmony::MONOCHROMATIC:
      relationship[0] = 0.0f;
      relationship_count = 1;
      break;
    case PaletteHarmony::ANALOGOUS:
      relationship[0] = -orientation * spread;
      relationship[1] = 0.0f;
      relationship[2] = orientation * spread;
      break;
    case PaletteHarmony::ACCENTED_ANALOGOUS:
      relationship[0] = -orientation * spread;
      relationship[1] = 0.0f;
      relationship[2] = orientation * spread;
      relationship[3] = orientation * 0.5f;
      relationship_count = 4;
      break;
    case PaletteHarmony::COMPLEMENTARY:
      relationship[0] = 0.0f;
      relationship[1] = orientation * 0.5f;
      relationship_count = 2;
      break;
    case PaletteHarmony::SPLIT_COMPLEMENTARY:
      relationship[0] = 0.0f;
      relationship[1] = orientation * (0.5f - spread);
      relationship[2] = orientation * (0.5f + spread);
      break;
    case PaletteHarmony::TRIADIC:
      relationship[0] = 0.0f;
      relationship[1] = orientation / 3.0f;
      relationship[2] = orientation * 2.0f / 3.0f;
      break;
    case PaletteHarmony::TETRADIC:
      relationship[0] = 0.0f;
      relationship[1] = orientation * spread;
      relationship[2] = orientation * 0.5f;
      relationship[3] = orientation * (0.5f + spread);
      relationship_count = 4;
      break;
    case PaletteHarmony::SQUARE:
      relationship[0] = 0.0f;
      relationship[1] = orientation * 0.25f;
      relationship[2] = orientation * 0.5f;
      relationship[3] = orientation * 0.75f;
      relationship_count = 4;
      break;
    }

    for (int i = 1; i < relationship_count; ++i)
      relationship[i] = relationship[i - 1] +
                        directed_delta(relationship[i] - relationship[i - 1],
                                       recipe.hue.direction);
    const float closing_delta =
        directed_delta(relationship[0] - relationship[relationship_count - 1],
                       recipe.hue.direction);
    for (int i = 0; i < relationship_count; ++i)
      relationship[i] += base;

    const uint8_t key_count = control_key_count(recipe);
    for (int i = 0; i < key_count; ++i) {
      const float position = i / float(key_count - 1);
      const float scaled = position * (relationship_count - 1);
      const int left = std::min(static_cast<int>(scaled),
                                static_cast<int>(relationship_count) - 1);
      const int right =
          std::min(left + 1, static_cast<int>(relationship_count) - 1);
      const float amount = scaled - left;
      hues[i] = relationship[left] +
                (relationship[right] - relationship[left]) * amount;
    }
    return closing_delta;
  }

  HS_FLASH_MEMBER static void resolve_hues(const PaletteRecipe &recipe,
                                           uint8_t key_count,
                                           float hues[PALETTE_MAX_KEYS],
                                           float &closing_hue) {
    if (recipe.hue.mode == HueMode::HARMONY) {
      const float closing_delta = resolve_harmony(recipe, hues);
      closing_hue = hues[key_count - 1] + closing_delta;
      return;
    } else if (recipe.hue.mode == HueMode::SWEEP) {
      float sweep = recipe.hue.sweep_turns;
      if (recipe.hue.direction == HueDirection::CLOCKWISE)
        sweep = -fabsf(sweep);
      else if (recipe.hue.direction == HueDirection::COUNTERCLOCKWISE)
        sweep = fabsf(sweep);
      if (recipe.domain == PaletteDomain::LOOP) {
        for (int i = 0; i < key_count; ++i)
          hues[i] =
              recipe.hue.base_turns + sweep * i / static_cast<float>(key_count);
        closing_hue = hues[0] + sweep;
        return;
      }
      for (int i = 0; i < key_count; ++i)
        hues[i] = recipe.hue.base_turns +
                  sweep * i / static_cast<float>(key_count - 1);
    } else {
      for (int i = 0; i < key_count; ++i)
        hues[i] = recipe.hue.custom_turns[i];
    }

    closing_hue =
        hues[key_count - 1] +
        directed_delta(hues[0] - hues[key_count - 1], recipe.hue.direction);
  }

  HS_FLASH_MEMBER void initialize(const PaletteRecipe &recipe) {
    float lightness[PALETTE_MAX_KEYS];
    float chroma[PALETTE_MAX_KEYS];
    float hues[PALETTE_MAX_KEYS];
    key_count = control_key_count(recipe);
    lightness_axis = axis_state(recipe.lightness);
    chroma_axis = axis_state(recipe.chroma.axis);
    resolve_axis(recipe.lightness, key_count, lightness);
    resolve_axis(recipe.chroma.axis, key_count, chroma);
    resolve_hues(recipe, key_count, hues, closing_hue);

    for (int i = 0; i < key_count; ++i)
      keys[i] = {lightness[i], chroma[i], hues[i] * 2.0f * math::PI_F};
    for (int i = key_count; i < PALETTE_MAX_KEYS; ++i)
      keys[i] = {};
    closing_hue *= 2.0f * math::PI_F;
    input_offset = recipe.input.offset;
    input_span = recipe.input.span;
    domain = recipe.domain;
    easing = recipe.easing;
    color_path = recipe.color_path;
    complementary_harmony = recipe.hue.mode == HueMode::HARMONY &&
                            recipe.hue.harmony == PaletteHarmony::COMPLEMENTARY;
    chroma_basis = recipe.chroma.basis;
    headroom = recipe.chroma.headroom;
    hue_torsion = recipe.hue_torsion;
    falloff_start = recipe.falloff_start;
  }

  void assign(const Snapshot &snapshot) {
    HS_CHECK(snapshot.key_count >= 2 && snapshot.key_count <= PALETTE_MAX_KEYS,
             "GenerativePalette::assign snapshot key count out of range");
    key_count = snapshot.key_count;
    lightness_axis = {snapshot.lightness_low, snapshot.lightness_high,
                      snapshot.lightness_curve};
    chroma_axis = {snapshot.chroma_low, snapshot.chroma_high,
                   snapshot.chroma_curve};
    for (int i = 0; i < key_count; ++i)
      keys[i] = decode_snapshot_key(snapshot.keys[i]);
    for (int i = key_count; i < PALETTE_MAX_KEYS; ++i)
      keys[i] = {};
  }

  static Snapshot::Key encode_snapshot_key(const ControlKey &key,
                                           bool chromatic) {
    // One quantum must decode as chromatic, so lifting a chromatic key off
    // zero below cannot land back on the achromatic side.
    static_assert(1.0f / SNAPSHOT_AXIS_STEPS >= OKLCH_ACHROMATIC_C);
    Snapshot::Key result{};
    const uint32_t lightness = static_cast<uint32_t>(
        roundf(hs::clamp(key.L, 0.0f, 1.0f) * SNAPSHOT_AXIS_STEPS));
    const float key_chroma = hs::clamp(key.chroma, 0.0f, 1.0f);
    uint32_t chroma =
        static_cast<uint32_t>(roundf(key_chroma * SNAPSHOT_AXIS_STEPS));
    // Chromatic keys retain their hue even below half a chroma quantum.
    if (chroma == 0 && chromatic)
      chroma = 1;
    const uint32_t axes = lightness | (chroma << 12);
    result.bytes[0] = static_cast<uint8_t>(axes);
    result.bytes[1] = static_cast<uint8_t>(axes >> 8);
    result.bytes[2] = static_cast<uint8_t>(axes >> 16);
    uint32_t hue_bits;
    std::memcpy(&hue_bits, &key.h, sizeof(hue_bits));
    for (int i = 0; i < 4; ++i)
      result.bytes[i + 3] = static_cast<uint8_t>(hue_bits >> (8 * i));
    return result;
  }

  static ControlKey decode_snapshot_key(const Snapshot::Key &key) {
    const uint32_t axes = uint32_t{key.bytes[0]} |
                          (uint32_t{key.bytes[1]} << 8) |
                          (uint32_t{key.bytes[2]} << 16);
    const float lightness = (axes & 0xFFFu) * (1.0f / SNAPSHOT_AXIS_STEPS);
    const float chroma = ((axes >> 12) & 0xFFFu) * (1.0f / SNAPSHOT_AXIS_STEPS);
    uint32_t hue_bits = 0;
    for (int i = 0; i < 4; ++i)
      hue_bits |= uint32_t{key.bytes[i + 3]} << (8 * i);
    float hue;
    std::memcpy(&hue, &hue_bits, sizeof(hue));
    return {lightness, chroma, hue};
  }

  bool is_chromatic(float chroma) const {
    return chroma_basis == ChromaBasis::LOCAL_GAMUT
               ? chroma > 0.0f
               : chroma >= OKLCH_ACHROMATIC_C;
  }

  bool is_chromatic(const ControlKey &key) const {
    return is_chromatic(key.chroma);
  }

  float apply_easing(float progress) const {
    switch (easing) {
    case SegmentEase::LINEAR:
      return progress;
    case SegmentEase::COSINE:
      return 0.5f - 0.5f * math::fast_cosf(math::PI_F * progress);
    case SegmentEase::SMOOTHSTEP:
      return math::cubic_kernel(progress);
    }
    return progress;
  }

  float window_position(float position) const {
    return input_offset + hs::clamp(position, 0.0f, 1.0f) * input_span;
  }

  HS_FLASH_MEMBER Segment select_base_segment(float position) const {
    position = hs::clamp(position, 0.0f, 1.0f);
    const float scaled = position * (key_count - 1);
    const int left =
        std::min(static_cast<int>(scaled), static_cast<int>(key_count) - 2);
    const int right = left + 1;
    const float progress = apply_easing(scaled - left);
    return {keys[left], keys[right], sample_envelope(position),
            1.0f,       progress,    position};
  }

  HS_FLASH_MEMBER float sample_hue(float position) const {
    const Segment segment = select_base_segment(position);
    return segment.left.h +
           (segment.right.h - segment.left.h) * segment.progress;
  }

  HS_FLASH_MEMBER Segment select_segment(float t) const {
    t = hs::clamp(t, 0.0f, 1.0f);

    if (domain == PaletteDomain::LOOP) {
      const float main_end = (key_count - 1.0f) / key_count;
      const float relationship = window_position(math::unit_bell(t));
      if (t < main_end) {
        Segment segment = select_base_segment(window_position(t / main_end));
        segment.relationship_position = relationship;
        return segment;
      }

      const float progress = apply_easing((t - main_end) / (1.0f - main_end));
      const float start_position = window_position(0.0f);
      const float end_position = window_position(1.0f);
      const ControlKey start = sample_envelope(start_position);
      const ControlKey end = sample_envelope(end_position);
      const ControlKey envelope{
          end.L + (start.L - end.L) * progress,
          end.chroma + (start.chroma - end.chroma) * progress, 0.0f};
      const float winding = closing_hue - keys[0].h;
      const ControlKey left{0.0f, 0.0f, sample_hue(end_position)};
      const ControlKey right{0.0f, 0.0f, sample_hue(start_position) + winding};
      return {left, right, envelope, 1.0f, progress, relationship};
    }

    float position = t;
    float visibility = 1.0f;
    switch (domain) {
    case PaletteDomain::STRAIGHT:
      break;
    case PaletteDomain::MIRROR:
      position = 2.0f * std::min(t, 1.0f - t);
      break;
    case PaletteDomain::VIGNETTE:
      if (t < 0.1f) {
        position = 0.0f;
        visibility = apply_easing(t * 10.0f);
      } else if (t > 0.9f) {
        position = 1.0f;
        visibility = 1.0f - apply_easing((t - 0.9f) * 10.0f);
      } else {
        position = (t - 0.1f) * 1.25f;
      }
      break;
    case PaletteDomain::FALLOFF:
      if (t <= 2.0f / 3.0f) {
        position = t * 1.5f;
      } else {
        position = 1.0f;
        if (t < falloff_start)
          visibility = 1.0f - apply_easing((t - 2.0f / 3.0f) /
                                           (falloff_start - 2.0f / 3.0f));
        else
          visibility = 0.0f;
      }
      break;
    case PaletteDomain::LOOP:
      break;
    }

    Segment segment = select_base_segment(window_position(position));
    segment.visibility = visibility;
    return segment;
  }

  HS_FLASH_MEMBER ControlKey sample_envelope(float position) const {
    position = hs::clamp(position, 0.0f, 1.0f);
    const float scaled = position * (key_count - 1);
    const int left =
        std::min(static_cast<int>(scaled), static_cast<int>(key_count) - 1);
    const int right = std::min(left + 1, static_cast<int>(key_count) - 1);
    const float progress = apply_easing(scaled - floorf(scaled));
    const float lightness =
        lightness_axis.curve == AxisCurve::CUSTOM
            ? keys[left].L + (keys[right].L - keys[left].L) * progress
            : evaluate_axis(lightness_axis.low, lightness_axis.high,
                            lightness_axis.curve, position);
    const float chroma =
        chroma_axis.curve == AxisCurve::CUSTOM
            ? keys[left].chroma +
                  (keys[right].chroma - keys[left].chroma) * progress
            : evaluate_axis(chroma_axis.low, chroma_axis.high,
                            chroma_axis.curve, position);
    return {lightness, chroma, 0.0f};
  }

  float chroma_from_boundary(float control, float boundary) const {
    return chroma_basis == ChromaBasis::LOCAL_GAMUT
               ? __builtin_fminf(control, headroom) * boundary
               : std::max(0.0f, control);
  }

  HS_FLASH_MEMBER float diagnostic_q(float C, float boundary,
                                     float control) const {
    if (chroma_basis == ChromaBasis::LOCAL_GAMUT)
      return __builtin_fminf(control, headroom);
    return boundary > 0.0f ? C / boundary : control;
  }

  float key_hue(const ControlKey &key, bool chromatic) const {
    return (chromatic ? key.h : 0.0f) + hue_torsion * (key.L - 0.5f);
  }

  HS_FLASH_MEMBER OKLCH resolve_key(const ControlKey &key,
                                    bool chromatic) const {
    const float hue = key_hue(key, chromatic);
    const float boundary = chromatic && chroma_basis == ChromaBasis::LOCAL_GAMUT
                               ? gamut_continuous_chroma(key.L, hue)
                               : 0.0f;
    const float c =
        chromatic ? chroma_from_boundary(key.chroma, boundary) : 0.0f;
    return {key.L, c, hue};
  }

  HS_FLASH_MEMBER OKLab key_lab(const ControlKey &key, bool chromatic) const {
    const float hue = key_hue(key, chromatic);
    const float cos_h = cosf(hue);
    const float sin_h = sinf(hue);
    const float boundary = chromatic && chroma_basis == ChromaBasis::LOCAL_GAMUT
                               ? gamut_continuous_chroma(key.L, cos_h, sin_h)
                               : 0.0f;
    const float c =
        chromatic ? chroma_from_boundary(key.chroma, boundary) : 0.0f;
    return {key.L, c * cos_h, c * sin_h};
  }

  HS_FLASH_MEMBER PathEvaluation evaluate_cartesian_path(
      const ControlKey &left_key, const ControlKey &right_key, bool chromatic,
      float progress, float control, Detail detail) const {
    const OKLab left = key_lab(left_key, chromatic);
    const OKLab right = key_lab(right_key, chromatic);
    return interpolate_cartesian(left, right, progress, control, detail);
  }

  HS_FLASH_MEMBER PathEvaluation interpolate_cartesian(OKLab left, OKLab right,
                                                       float progress,
                                                       float control,
                                                       Detail detail) const {
    const OKLab lab{left.L + (right.L - left.L) * progress,
                    left.a + (right.a - left.a) * progress,
                    left.b + (right.b - left.b) * progress};
    if (detail == Detail::COLOR_ONLY)
      return {lab, 0.0f, 0.0f, 0.0f, 0.0f};
    const OKLCH lch = oklab_to_oklch(lab);
    const float h_path = lch.C >= OKLCH_ACHROMATIC_C ? lch.h : 0.0f;
    const float boundary = gamut_continuous_chroma(lch.L, h_path);
    return {lab, diagnostic_q(lch.C, boundary, control), h_path, h_path,
            boundary};
  }

  HS_FLASH_MEMBER PathEvaluation evaluate_arc_path(float L, float control,
                                                   float left_h, float right_h,
                                                   bool chromatic,
                                                   float progress,
                                                   Detail detail) const {
    const bool diagnostics = detail != Detail::COLOR_ONLY;
    const float h_path =
        chromatic ? left_h + (right_h - left_h) * progress : 0.0f;
    const float h_final = h_path + hue_torsion * (L - 0.5f);
    const float cos_h = cosf(h_final);
    const float sin_h = sinf(h_final);
    const bool relative = chroma_basis == ChromaBasis::LOCAL_GAMUT;
    const float boundary = (relative || diagnostics)
                               ? gamut_continuous_chroma(L, cos_h, sin_h)
                               : 0.0f;
    const float c = chroma_from_boundary(control, boundary);
    return {{L, c * cos_h, c * sin_h},
            diagnostics ? diagnostic_q(c, boundary, control) : 0.0f,
            h_path,
            h_final,
            boundary};
  }

  HS_FLASH_MEMBER Evaluated
  finish_evaluation(const PathEvaluation &path) const {
    const OKLCH lch = oklab_to_oklch(path.lab);
    float r, g, blue;
    oklab_to_linear_rgb(path.lab, r, g, blue);
    return {path.lab,
            lch.C,
            path.q,
            path.C_max,
            path.h_path,
            path.h_final,
            !linear_rgb_in_gamut(r, g, blue)};
  }

  HS_FLASH_MEMBER PathEvaluation evaluate_path(float t, Detail detail) const {
    if (domain == PaletteDomain::LOOP &&
        color_path == ColorPath::OKLAB_CARTESIAN && !complementary_harmony &&
        (input_offset != 0.0f || input_span != 1.0f)) {
      const float main_end = (key_count - 1.0f) / key_count;
      if (t >= main_end) {
        const Segment end = select_base_segment(window_position(1.0f));
        const Segment start = select_base_segment(window_position(0.0f));
        const auto endpoint = [&](const Segment &edge) {
          const float l = edge.envelope.L;
          const float control = edge.envelope.chroma;
          return evaluate_cartesian_path({l, control, edge.left.h},
                                         {l, control, edge.right.h},
                                         is_chromatic(control), edge.progress,
                                         control, Detail::COLOR_ONLY)
              .lab;
        };
        const float progress = apply_easing(
            (hs::clamp(t, 0.0f, 1.0f) - main_end) / (1.0f - main_end));
        const float from = end.envelope.chroma;
        const float to = start.envelope.chroma;
        return interpolate_cartesian(endpoint(end), endpoint(start), progress,
                                     from + (to - from) * progress, detail);
      }
    }
    const Segment segment = select_segment(t);
    const ControlKey envelope = segment.envelope;
    const float progress = complementary_harmony
                               ? apply_easing(segment.relationship_position)
                               : segment.progress;
    const float left_h = complementary_harmony ? keys[0].h : segment.left.h;
    const float right_h =
        complementary_harmony ? keys[key_count - 1].h : segment.right.h;
    const float visibility = segment.visibility;
    const float l = envelope.L * visibility;
    const float control = envelope.chroma * visibility;
    const bool chromatic = is_chromatic(control);
    if (color_path == ColorPath::OKLAB_CARTESIAN)
      return evaluate_cartesian_path({l, control, left_h},
                                     {l, control, right_h}, chromatic, progress,
                                     control, detail);
    return evaluate_arc_path(l, control, left_h, right_h, chromatic, progress,
                             detail);
  }

  std::array<ControlKey, PALETTE_MAX_KEYS> keys{};
  uint8_t key_count{};
  AxisState lightness_axis{};
  AxisState chroma_axis{};
  float closing_hue{};
  float headroom{};
  float hue_torsion{};
  float falloff_start{};
  float input_offset{};
  float input_span{};
  PaletteDomain domain{};
  SegmentEase easing{};
  ColorPath color_path{};
  ChromaBasis chroma_basis{};
  bool complementary_harmony{};
};

static_assert(sizeof(GenerativePalette) <= 160);

namespace PaletteRecipes {

/**
 * @brief Converts an 8-bit hue wheel position to turns.
 * @param hue Wheel position; only the low 8 bits are read.
 * @return Hue in turns, [0, 1).
 */
inline float hue_turns(uint32_t hue) {
  return static_cast<float>(hue & 0xFFu) * (1.0f / 256.0f);
}

/**
 * @brief A base hue drawn uniformly from the 256-step hue wheel.
 * @return Hue in turns, [0, 1).
 */
HS_FLASH_MEMBER inline float random_base_turns() {
  return hue_turns(static_cast<uint32_t>(hs::rand_int(0, 256)));
}

/**
 * @brief Builds the common defaults for a domain and named hue harmony.
 * @param domain Coordinate domain.
 * @param harmony Hue harmony.
 * @param base_turns Base hue in turns.
 * @return The recipe.
 */
inline PaletteRecipe harmony(PaletteDomain domain, PaletteHarmony harmony,
                             float base_turns = 0.0f) {
  PaletteRecipe recipe;
  recipe.domain = domain;
  recipe.hue.harmony = harmony;
  recipe.hue.base_turns = base_turns;
  return recipe;
}

/**
 * @brief Builds the default straight-domain analogous recipe.
 * @param base_turns Base hue in turns.
 * @return The recipe.
 */
inline PaletteRecipe balanced_analogous(float base_turns = 0.0f) {
  return harmony(PaletteDomain::STRAIGHT, PaletteHarmony::ANALOGOUS,
                 base_turns);
}

/**
 * @brief Builds a named harmony with an explicit lightness profile.
 * @param domain Coordinate domain.
 * @param harmony Hue harmony.
 * @param lightness_curve Lightness axis shape.
 * @param base_turns Base hue in turns.
 * @param chroma Chroma axis center.
 * @return The recipe.
 */
inline PaletteRecipe profile(PaletteDomain domain, PaletteHarmony harmony,
                             AxisCurve lightness_curve, float base_turns,
                             float chroma = PALETTE_DEFAULT_CHROMA) {
  PaletteRecipe recipe = PaletteRecipes::harmony(domain, harmony, base_turns);
  recipe.lightness.curve = lightness_curve;
  if (lightness_curve != AxisCurve::CONSTANT) {
    recipe.lightness.center = 0.52f;
    recipe.lightness.range = 0.72f;
  }
  recipe.chroma.axis.center = chroma;
  return recipe;
}

/**
 * @brief Builds profile() with a uniformly selected base hue.
 * @param domain Coordinate domain.
 * @param harmony Hue harmony.
 * @param lightness_curve Lightness axis shape.
 * @param chroma Chroma axis center.
 * @return The recipe.
 */
HS_FLASH_MEMBER inline PaletteRecipe
random_profile(PaletteDomain domain, PaletteHarmony harmony,
               AxisCurve lightness_curve,
               float chroma = PALETTE_DEFAULT_CHROMA) {
  return profile(domain, harmony, lightness_curve, random_base_turns(), chroma);
}

/**
 * @brief Builds a custom three-key recipe from OKLCH control colors.
 * @param domain Coordinate domain.
 * @param a First key; an achromatic key takes the nearest chromatic hue.
 * @param b Middle key.
 * @param c Last key.
 * @return Recipe with absolute chroma and custom hue/lightness/chroma.
 */
inline PaletteRecipe from_oklch_keys(PaletteDomain domain, OKLCH a, OKLCH b,
                                     OKLCH c) {
  OKLCH *keys[] = {&a, &b, &c};
  for (int i = 0; i < 3; ++i) {
    if (keys[i]->C >= OKLCH_ACHROMATIC_C)
      continue;
    int nearest = -1;
    for (int j = 0; j < 3; ++j)
      if (keys[j]->C >= OKLCH_ACHROMATIC_C &&
          (nearest < 0 || std::abs(j - i) < std::abs(nearest - i)))
        nearest = j;
    keys[i]->h = nearest < 0 ? 0.0f : keys[nearest]->h;
  }
  b.h = a.h + wrap_angle_pi(b.h - a.h);
  c.h = b.h + wrap_angle_pi(c.h - b.h);
  PaletteRecipe recipe;
  recipe.domain = domain;
  recipe.hue.mode = HueMode::CUSTOM;
  recipe.hue.custom_turns[0] = a.h / (2.0f * math::PI_F);
  recipe.hue.custom_turns[1] = b.h / (2.0f * math::PI_F);
  recipe.hue.custom_turns[2] = c.h / (2.0f * math::PI_F);
  recipe.lightness.curve = AxisCurve::CUSTOM;
  recipe.lightness.custom[0] = a.L;
  recipe.lightness.custom[1] = b.L;
  recipe.lightness.custom[2] = c.L;
  recipe.chroma.basis = ChromaBasis::ABSOLUTE;
  recipe.chroma.axis.curve = AxisCurve::CUSTOM;
  recipe.chroma.axis.custom[0] = a.C;
  recipe.chroma.axis.custom[1] = b.C;
  recipe.chroma.axis.custom[2] = c.C;
  return recipe;
}

/**
 * @brief Converts three encoded colors into a custom OKLCH recipe.
 * @param domain Coordinate domain.
 * @param a First key color.
 * @param b Middle key color.
 * @param c Last key color.
 * @return Recipe from from_oklch_keys().
 */
inline PaletteRecipe from_colors(PaletteDomain domain, const CPixel &a,
                                 const CPixel &b, const CPixel &c) {
  return from_oklch_keys(domain, pixel_to_oklch(Pixel(a)),
                         pixel_to_oklch(Pixel(b)), pixel_to_oklch(Pixel(c)));
}

/**
 * @brief Builds a constant-lightness loop spanning one complete hue turn.
 * @param base_turns Starting hue in turns.
 * @return The recipe.
 */
inline PaletteRecipe isolight_spectral_loop(float base_turns = 0.0f) {
  PaletteRecipe recipe;
  recipe.domain = PaletteDomain::LOOP;
  recipe.hue.mode = HueMode::SWEEP;
  recipe.hue.base_turns = base_turns;
  recipe.hue.sweep_turns = 1.0f;
  recipe.lightness.center = 0.62f;
  recipe.chroma.axis.center = 0.72f;
  return recipe;
}

/**
 * @brief Builds a straight monochrome ramp with bell-shaped chroma.
 * @param base_turns Hue in turns.
 * @return The recipe.
 */
inline PaletteRecipe tonal_monochrome(float base_turns = 0.0f) {
  PaletteRecipe recipe = harmony(PaletteDomain::STRAIGHT,
                                 PaletteHarmony::MONOCHROMATIC, base_turns);
  recipe.lightness.curve = AxisCurve::ASCENDING;
  recipe.lightness.center = 0.52f;
  recipe.lightness.range = 0.72f;
  recipe.chroma.axis.curve = AxisCurve::BELL;
  recipe.chroma.axis.center = 0.52f;
  recipe.chroma.axis.range = 0.42f;
  return recipe;
}

} // namespace PaletteRecipes
