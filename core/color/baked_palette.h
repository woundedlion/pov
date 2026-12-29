/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file baked_palette.h
 * @brief Arena-backed palette tables and crossfade sampling.
 */

#include <cstring>
#include <optional>
#include <utility>
#include "core/color/palette.h"
#include "core/memory.h"
#include "core/math/fast_math.h"

/** @brief Domain shape that sets a palette bake's seam copies. */
struct BakeDomain {
  bool mirrors = false; ///< Sample the first half and mirror it into the rest.
  bool loops = false;   ///< Copy entry 0 to the last entry; mirrors wins.
};

/**
 * @brief Samples a palette domain and copies its exact mirror or loop seam.
 * @tparam Size Table entry count.
 * @tparam Sample Callable `(int index, float t)`.
 * @tparam Copy Callable `(int dst, int src)`.
 * @param domain Mirror and loop shape of the sampled domain.
 * @param sample Writes the entry at `index` from palette coordinate `t`.
 * @param copy Copies entry `src` into entry `dst`.
 */
template <int Size, typename Sample, typename Copy>
inline void bake_palette_schedule(BakeDomain domain, Sample sample, Copy copy) {
  static_assert(Size >= 2, "palette table needs at least two entries");
  const int count =
      domain.mirrors ? (Size + 1) / 2 : (domain.loops ? Size - 1 : Size);
  for (int i = 0; i < count; ++i)
    sample(i, static_cast<float>(i) / (Size - 1));
  if (domain.mirrors) {
    for (int i = 0; i < Size / 2; ++i)
      copy(Size - 1 - i, i);
  } else if (domain.loops) {
    copy(Size - 1, 0);
  }
}

/**
 * @brief Read-only view of a 256-entry arena-backed color/alpha table.
 * @details Copies share table storage and never grant mutation rights.
 */
class BakedPalette {
public:
  static constexpr int LUT_SIZE = 256; ///< Table entries per channel.

  /**
   * @brief Conservative arena byte budget for a table, with alignment allowances.
   * @return Byte budget.
   */
  static constexpr size_t required_arena_bytes() {
    return LUT_SIZE * sizeof(Pixel) + ALPHA_WORDS * sizeof(uint16_t) +
           alignof(Pixel) + alignof(uint16_t);
  }

  /**
   * @brief Default-constructs an empty view; bind it before sampling.
   */
  BakedPalette() = default;

  /**
   * @brief Fast lookup with linear interpolation between adjacent entries.
   * @param t Lookup coordinate; clamped to [0, 1] (NaN folds to the last entry).
   * @return The interpolated color.
   */
  Color4 get(float t) const {
    Color4 out;
    sample_into(t, out);
    return out;
  }

  /**
   * @brief Samples only the interpolated RGB channels.
   * @param t Lookup coordinate; clamped to [0, 1].
   * @return The pixel get() gives for the same index, without interpolating
   * alpha.
   */
  __attribute__((always_inline)) Pixel get_color(float t) const {
    HS_AUDIT_CHECK(colors != nullptr, "BakedPalette::get_color before bake()");
    const float idx = clamped_index(t);
    return sample_color_index(idx);
  }

  /**
   * @brief Samples only the interpolated alpha channel.
   * @param t Lookup coordinate; clamped to [0, 1] (NaN folds to the last entry).
   * @return The alpha get() gives for the same index.
   */
  __attribute__((always_inline)) float get_alpha(float t) const {
    HS_AUDIT_CHECK(alpha_q16 != nullptr,
                   "BakedPalette::get_alpha before bake()");
    const float idx = clamped_index(t);
    const int lo = lut_index_lo(idx);
    if (lo >= LUT_SIZE - 1)
      return alpha_q16[LUT_SIZE - 1] * Q16_TO_UNIT;
    return lerp_q16(alpha_q16[lo], alpha_q16[lo + 1],
                    lut_index_weight(idx, lo)) *
           Q16_TO_UNIT;
  }

  /** @brief Checks whether every baked entry has the same alpha.
   * @return The shared alpha, or no value when the table varies. */
  std::optional<float> constant_alpha() const {
    HS_AUDIT_CHECK(alpha_q16 != nullptr,
                   "BakedPalette::constant_alpha before bake()");
    if (!alpha_q16[LUT_SIZE])
      return std::nullopt;
    return alpha_q16[0] * Q16_TO_UNIT;
  }

  /**
   * @brief Samples RGB for a coordinate already clamped to [0, 1].
   * @param t Finite lookup coordinate in [0, 1].
   * @return The pixel get() gives for the same index.
   */
  __attribute__((always_inline)) Pixel get_color_unit(float t) const {
    HS_AUDIT_CHECK(colors != nullptr,
                   "BakedPalette::get_color_unit before bake()");
    // Also traps NaN: both comparisons fail.
    HS_AUDIT_CHECK(t >= 0.0f && t <= 1.0f);
    return sample_color_index(t * (LUT_SIZE - 1));
  }

  /**
   * @brief get_color_unit() channels times @p scale, before any rounding.
   * @param t Finite lookup coordinate in [0, 1].
   * @param scale Factor applied to every channel.
   * @param rgb Receives the scaled red, green and blue channels.
   */
  __attribute__((always_inline)) void
  get_color_unit_scaled(float t, float scale, float (&rgb)[3]) const {
    HS_AUDIT_CHECK(colors != nullptr,
                   "BakedPalette::get_color_unit_scaled before bake()");
    HS_AUDIT_CHECK(t >= 0.0f && t <= 1.0f);
    const float idx = t * (LUT_SIZE - 1);
    const int lo = std::min(lut_index_lo(idx), LUT_SIZE - 2);
    const float frac = (idx - static_cast<float>(lo)) * scale;
    const Pixel &below = colors[lo];
    const Pixel &above = colors[lo + 1];
    const float red = static_cast<float>(below.r);
    const float green = static_cast<float>(below.g);
    const float blue = static_cast<float>(below.b);
    rgb[0] = red * scale + (static_cast<float>(above.r) - red) * frac;
    rgb[1] = green * scale + (static_cast<float>(above.g) - green) * frac;
    rgb[2] = blue * scale + (static_cast<float>(above.b) - blue) * frac;
  }

  /**
   * @brief Whether two tables hold equal entries.
   * @param other Baked table to compare.
   * @return True when every color and alpha entry matches.
   */
  __attribute__((always_inline)) bool
  same_entries(const BakedPalette &other) const {
    HS_AUDIT_CHECK(colors != nullptr && other.colors != nullptr,
                   "BakedPalette::same_entries before bake()");
    return std::memcmp(colors, other.colors, LUT_SIZE * sizeof(Pixel)) == 0 &&
           std::memcmp(alpha_q16, other.alpha_q16,
                       LUT_SIZE * sizeof(uint16_t)) == 0;
  }

  /**
   * @brief Returns a read-only handle to this arena-backed table.
   * @return Copy of this view; shares the table storage.
   */
  BakedPalette view() const { return *this; }

private:
  friend class BakedPaletteStorage;
  friend BakedPalette bake_palette_blend(Arena &, const BakedPalette &,
                                         const BakedPalette &, float);
  // The final word records whether all 256 alpha samples match.
  static constexpr size_t ALPHA_WORDS = LUT_SIZE + 1;

  __attribute__((always_inline)) static float clamped_index(float t) {
    // Clamp NaN to the last entry before the integer conversion.
    return hs::clamp(t * (LUT_SIZE - 1), 0.0f,
                     static_cast<float>(LUT_SIZE - 1));
  }

  __attribute__((always_inline)) Pixel sample_color_index(float idx) const {
    if (idx <= 0.0f)
      return colors[0];
    return lut_sample_pixel(colors, LUT_SIZE, idx);
  }

  __attribute__((always_inline)) void sample_into(float t, Color4 &out) const {
    HS_AUDIT_CHECK(colors != nullptr && alpha_q16 != nullptr,
                   "BakedPalette::get before bake()");
    const float idx = clamped_index(t);
    const int lo = lut_index_lo(idx);
    if (lo >= LUT_SIZE - 1) {
      out = Color4(colors[LUT_SIZE - 1], alpha_q16[LUT_SIZE - 1] * Q16_TO_UNIT);
      return;
    }
    const uint16_t weight = lut_index_weight(idx, lo);
    out = Color4(colors[lo].lerp16(colors[lo + 1], weight),
                 lerp_q16(alpha_q16[lo], alpha_q16[lo + 1], weight) *
                     Q16_TO_UNIT);
  }
  Pixel *colors = nullptr;
  uint16_t *alpha_q16 = nullptr;
};
/**
 * @brief Exclusive mutation rights to one arena-backed palette table.
 * @details Moves transfer mutation rights. Views remain valid while their arena
 * storage remains live and observe subsequent rebakes.
 */
class BakedPaletteStorage {
public:
  BakedPaletteStorage() = default;
  BakedPaletteStorage(const BakedPaletteStorage &) = delete;
  BakedPaletteStorage &operator=(const BakedPaletteStorage &) = delete;
  /**
   * @brief Takes the table and its mutation rights from @p other.
   * @param other Source storage; left unbound.
   */
  BakedPaletteStorage(BakedPaletteStorage &&other) noexcept
      : table(other.table) {
    other.table.colors = nullptr;
    other.table.alpha_q16 = nullptr;
  }
  BakedPaletteStorage &operator=(BakedPaletteStorage &&other) noexcept {
    if (this != &other) {
      table.colors = std::exchange(other.table.colors, nullptr);
      table.alpha_q16 = std::exchange(other.table.alpha_q16, nullptr);
    }
    return *this;
  }

  /**
   * @brief Borrows the read-only view while this storage object lives.
   * @return The table view.
   */
  const BakedPalette &view() const & { return table; }
  const BakedPalette &view() const && = delete;
  /**
   * @brief Borrows the read-only view while this storage object lives.
   * @return The table view.
   */
  operator const BakedPalette &() const & { return table; }
  operator const BakedPalette &() const && = delete;

  /**
   * @brief Interpolated lookup; see `BakedPalette::get`.
   * @param t Lookup coordinate; clamped to [0, 1].
   * @return The interpolated color.
   */
  Color4 get(float t) const { return table.get(t); }
  /**
   * @brief RGB-only lookup; see `BakedPalette::get_color`.
   * @param t Lookup coordinate; clamped to [0, 1].
   * @return The interpolated pixel.
   */
  __attribute__((always_inline)) Pixel get_color(float t) const {
    return table.get_color(t);
  }
  /**
   * @brief RGB lookup; see `BakedPalette::get_color_unit`.
   * @param t Lookup coordinate, already in [0, 1].
   * @return The interpolated pixel.
   */
  __attribute__((always_inline)) Pixel get_color_unit(float t) const {
    return table.get_color_unit(t);
  }
  /**
   * @brief Alpha-only lookup; see `BakedPalette::get_alpha`.
   * @param t Lookup coordinate; clamped to [0, 1].
   * @return The interpolated alpha in [0, 1].
   */
  __attribute__((always_inline)) float get_alpha(float t) const {
    return table.get_alpha(t);
  }

  /**
   * @brief Bakes any source into a 256-entry LUT in the given arena.
   * @tparam Source Type exposing Color4 get(float) const.
   * @param arena Arena to allocate the LUT from.
   * @param source Source palette or composition to sample.
   */
  template <typename Source>
  HS_FLASH_MEMBER void bake(Arena &arena, const Source &source) {
    BakedPaletteStorage pending;
    pending.allocate_table(arena);
    pending.rebake(source);
    *this = std::move(pending);
  }

  /**
   * @brief Refills the existing LUT without allocating. Use for animated palettes.
   * @tparam Source Type exposing Color4 get(float) const.
   * @param source Source palette or composition to sample.
   * @details Entry i samples t = i / (LUT_SIZE - 1), so a wrapping source's
   * last entry holds its own value at t = 1. Mirrored sources copy the first
   * half in reverse; looping sources copy entry 0 to the last entry so the seam
   * is exact.
   */
  template <typename Source> HS_FLASH_MEMBER void rebake(const Source &source) {
    HS_CHECK(table.colors != nullptr && table.alpha_q16 != nullptr,
             "BakedPaletteStorage::rebake before bake()");
    BakeDomain domain;
    if constexpr (requires { source.mirrors_domain(); })
      domain.mirrors = source.mirrors_domain();
    if constexpr (requires { source.loops_domain(); })
      domain.loops = source.loops_domain();
    bake_palette_schedule<BakedPalette::LUT_SIZE>(
        domain,
        [&](int i, float t) HS_FLASH_MEMBER {
          const Color4 sample = source.get(t);
          table.colors[i] = sample.color;
          table.alpha_q16[i] = frac_to_q16(sample.alpha);
        },
        [&](int destination, int source_index) HS_FLASH_MEMBER {
          table.colors[destination] = table.colors[source_index];
          table.alpha_q16[destination] = table.alpha_q16[source_index];
        });
    update_constant_alpha();
  }

  /**
   * @brief Bakes this LUT as the w-blend of two baked palettes.
   * @param arena Arena the blended LUT is allocated from.
   * @param from The w = 0 endpoint; must be baked.
   * @param to The w = 1 endpoint; must be baked.
   * @param w Blend weight clamped to [0, 1] (NaN maps to 1).
   * @details Blends entry-wise with the fixed-point lerp. Neither endpoint may
   * be this palette; the fresh allocation would retarget it before the blend
   * reads it.
   */
  HS_FLASH_MEMBER void bake_blend(Arena &arena, const BakedPalette &from,
                                  const BakedPalette &to, float w) {
    HS_CHECK(from.colors && from.alpha_q16 && to.colors && to.alpha_q16,
             "BakedPaletteStorage::bake_blend before bake()");
    HS_CHECK(&from != &table && &to != &table,
             "BakedPaletteStorage::bake_blend endpoint is the output");
    allocate_table(arena);
    const float wc = hs::clamp(w, 0.0f, 1.0f);
    fill_blend(from, to, wc);
  }

  /**
   * @brief Refills this LUT with a verbatim copy of another baked LUT.
   * @param src Source palette; must be baked and must not alias this storage.
   */
  HS_FLASH_MEMBER void rebake_copy(const BakedPalette &src) {
    HS_CHECK(table.colors != nullptr && table.alpha_q16 != nullptr,
             "BakedPaletteStorage::rebake_copy before bake()");
    HS_CHECK(src.colors != nullptr && src.alpha_q16 != nullptr,
             "BakedPaletteStorage::rebake_copy before src bake()");
    HS_CHECK(src.colors != table.colors,
             "BakedPaletteStorage::rebake_copy from itself");
    HS_CHECK(src.alpha_q16 != table.alpha_q16,
             "BakedPaletteStorage::rebake_copy aliases output alpha");
    memcpy(table.colors, src.colors, BakedPalette::LUT_SIZE * sizeof(Pixel));
    memcpy(table.alpha_q16, src.alpha_q16,
           BakedPalette::ALPHA_WORDS * sizeof(uint16_t));
  }

  /**
   * @brief Refills this LUT with the w-blend of two baked palettes, without
   * allocating.
   * @param from The w = 0 endpoint; must be baked.
   * @param to The w = 1 endpoint; must be baked.
   * @param w Blend weight; clamped to [0, 1] (NaN folds to 1).
   * @details At w <= 0 or w >= 1 the endpoint LUT is copied verbatim, so
   * crossfade boundaries are bit-exact. Neither endpoint may alias this LUT's
   * storage; the endpoints may alias each other.
   */
  HS_FLASH_MEMBER void rebake_crossfade(const BakedPalette &from,
                                        const BakedPalette &to, float w) {
    const float wc = hs::clamp(w, 0.0f, 1.0f);
    if (wc == 0.0f) {
      rebake_copy(from);
      return;
    }
    if (wc == 1.0f) {
      rebake_copy(to);
      return;
    }
    HS_CHECK(table.colors != nullptr && table.alpha_q16 != nullptr,
             "BakedPaletteStorage::rebake_crossfade before bake()");
    HS_CHECK(from.colors && from.alpha_q16 && to.colors && to.alpha_q16,
             "BakedPaletteStorage::rebake_crossfade before endpoint bake()");
    HS_CHECK(
        from.colors != table.colors && to.colors != table.colors,
        "BakedPaletteStorage::rebake_crossfade endpoint aliases the output");
    HS_CHECK(from.alpha_q16 != table.alpha_q16 &&
                 to.alpha_q16 != table.alpha_q16,
             "BakedPaletteStorage::rebake_crossfade aliases output alpha");
    fill_blend(from, to, wc);
  }

  /**
   * @brief Deep-copies the LUT from another BakedPalette into the given arena.
   * @param src Source palette to copy; must already be baked and must not be
   * this palette.
   * @param arena Arena to allocate the new LUT from.
   * @details The fresh allocation retargets this storage before the copy reads
   * @p src, so a self-clone traps.
   */
  void clone_from(const BakedPalette &src, Arena &arena) {
    HS_CHECK(src.colors != nullptr && src.alpha_q16 != nullptr,
             "BakedPaletteStorage::clone_from before src bake()");
    HS_CHECK(&src != &table, "BakedPaletteStorage::clone_from from itself");
    allocate_table(arena);
    rebake_copy(src);
  }

private:
  BakedPalette table;

  /** @brief Allocates the color entries, alpha entries and constant-alpha flag.
   * @param arena Arena to allocate the table from. */
  HS_SIZE_FLASH_MEMBER void allocate_table(Arena &arena) {
    table.colors = arena.allocate_n<Pixel>(BakedPalette::LUT_SIZE);
    table.alpha_q16 = arena.allocate_n<uint16_t>(BakedPalette::ALPHA_WORDS);
  }

  HS_SIZE_FLASH_MEMBER void update_constant_alpha() {
    const auto *alpha = table.alpha_q16;
    table.alpha_q16[BakedPalette::LUT_SIZE] =
        std::memcmp(alpha, alpha + 1,
                    (BakedPalette::LUT_SIZE - 1) * sizeof(*alpha)) == 0;
  }

  friend BakedPalette bake_palette_blend(Arena &, const BakedPalette &,
                                         const BakedPalette &, float);

  template <bool BlendAlpha>
  __attribute__((always_inline)) static void
  blend_entries(BakedPalette &dest, const BakedPalette &from,
                const BakedPalette &to, uint16_t weight) {
    for (int i = 0; i < BakedPalette::LUT_SIZE; ++i) {
      dest.colors[i] = from.colors[i].lerp16(to.colors[i], weight);
      if constexpr (BlendAlpha)
        dest.alpha_q16[i] =
            lerp_q16(from.alpha_q16[i], to.alpha_q16[i], weight);
    }
  }

  // wc must already be clamped to [0, 1].
  HS_FLASH_MEMBER void fill_blend(const BakedPalette &from,
                                  const BakedPalette &to, float wc) {
    blend_entries<true>(table, from, to, frac_to_q16(wc));
    update_constant_alpha();
  }
};

/**
 * @brief Bake-time adapter mapping a LUT coordinate from the cos domain into a
 *        source palette's angle parameter.
 * @tparam Source Type exposing Color4 get(float) const over t = angle/PI.
 * @details Folds d -> acos(d)/PI into the bake so a lookup keys the LUT by
 * the raw dot product via dot_key(d); get(u) returns the source at
 * acos(1 - 2u)/PI.
 */
template <typename Source> struct DotKeyed {
  /// Whether @p Source wraps its coordinate.
  static constexpr bool WRAPS_COORDINATE = palette_wraps_coordinate<Source>();

  const Source &source; ///< Borrowed palette sampled over t = angle/PI.
  /**
   * @brief Samples the source at the angle for a LUT coordinate.
   * @param u LUT coordinate in [0, 1]; u = 0 is d = 1, u = 1 is d = -1.
   * @return `source.get(acos(1 - 2u) / PI)`.
   */
  Color4 get(float u) const {
    float d = hs::clamp(1.0f - 2.0f * u, -1.0f, 1.0f);
    return source.get(math::fast_acos(d) / math::PI_F);
  }
};

/**
 * @brief Wraps a palette source for a DotKeyed bake.
 * @tparam Source Palette type with `get(float)`.
 * @param source Palette sampled over t = angle/PI; must outlive the bake call.
 * @return Adapter referencing `source`.
 */
template <typename Source>
inline DotKeyed<Source> dot_keyed(const Source &source) {
  return DotKeyed<Source>{source};
}

/**
 * @brief LUT coordinate for cos-value d = dot(axis, v).
 * @details Inverse of DotKeyed's mapping.
 * @param d Cosine; clamped to [-1, 1].
 * @return LUT coordinate in [0, 1].
 */
inline float dot_key(float d) {
  return (1.0f - hs::clamp(d, -1.0f, 1.0f)) * 0.5f;
}

/**
 * @brief Resolves a crossfade into a read-only table view.
 * @param arena Receives a fresh table only for an interior blend weight.
 * @param from The w = 0 endpoint.
 * @param to The w = 1 endpoint.
 * @param w Blend weight; endpoint weights share the endpoint table.
 * @return View that borrows endpoint storage at endpoint weights and shares
 *         the source alpha table when both endpoints have the same constant alpha.
 */
inline BakedPalette bake_palette_blend(Arena &arena, const BakedPalette &from,
                                       const BakedPalette &to, float w) {
  if (w <= 0.0f)
    return from;
  if (w >= 1.0f)
    return to;
  if (from.colors && to.colors && from.alpha_q16 && to.alpha_q16 &&
      from.alpha_q16[BakedPalette::LUT_SIZE] &&
      to.alpha_q16[BakedPalette::LUT_SIZE] &&
      from.alpha_q16[0] == to.alpha_q16[0]) {
    BakedPalette blended = from;
    blended.colors = arena.allocate_n<Pixel>(BakedPalette::LUT_SIZE);
    BakedPaletteStorage::blend_entries<false>(blended, from, to,
                                              frac_to_q16(w));
    return blended;
  }
  BakedPaletteStorage blended;
  blended.bake_blend(arena, from, to, w);
  return blended.view();
}

/**
 * @brief Bank of N baked palettes for bulk Persist/clone operations.
 */
struct BakedPaletteBank {
  static constexpr int N = 6;     ///< Bank size.
  BakedPaletteStorage entries[N]; ///< Owned palette tables.

  /**
   * @brief Deep-copies all entries into a target arena.
   * @param src Source bank to copy from.
   * @param dst Destination bank to fill.
   * @param arena Arena to allocate the cloned LUTs from.
   * @details Required by Cloneable.
   */
  HS_FLASH_MEMBER static void clone(const BakedPaletteBank &src,
                                    BakedPaletteBank &dst, Arena &arena) {
    for (int i = 0; i < N; ++i)
      dst.entries[i].clone_from(src.entries[i], arena);
  }
};
