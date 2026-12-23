/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file authored_palette.h
 * @brief Cached authored palette-source selection and baking.
 */

#include "core/color/generative_palette.h"
#include "core/color/palettes.h"
#include "core/color/palette_selection.h"

#include <utility>
#include <variant>

/** @brief Baked authored palette with a cache keyed by its source controls. */
class AuthoredPaletteResources {
public:
  /** @brief Resolves authored controls into an owned table.
   * @param arena Persistent table allocation arena.
   * @param params Current color operator parameters.
   * @param chroma Common perceptual chroma control.
   * @pre The palette type is not cycling-generated.
   * @return View of the owned table. Rebakes update it in place. */
  HS_SIZE_FLASH_MEMBER __attribute__((flatten)) const BakedPalette &
  prepare(Arena &arena, const AuthoredPaletteSelection &params, float chroma) {
    if (!initialized || !same_source(params, previous) ||
        chroma != previous_chroma) {
      using Type = AuthoredPaletteType;
      const auto type = static_cast<Type>(params.palette_type);
      const bool same_generated =
          initialized && type == Type::GENERATED &&
          params.palette_type == previous.palette_type &&
          same_generated_recipe(params, chroma);
      previous = params;
      previous_chroma = chroma;
      if (same_generated)
        return palette.view();

      ScratchScope scratch(scratch_arena_a);
      Source *source = scratch_arena_a.make<Source>();
      if (type == Type::GENERATED) {
        store(arena, source->emplace<GenerativePalette>(
                         generated_recipe(params, chroma)));
      } else if (type == Type::GRADIENT) {
        const auto stop = [](float position, float r, float g, float b) {
          const auto channel = [](float value) {
            return static_cast<uint8_t>(hs::clamp(value, 0.0f, 1.0f) * 255.0f +
                                        0.5f);
          };
          return std::pair<float, CPixel>{
              position, CPixel(channel(r), channel(g), channel(b))};
        };
        const auto &gradient = source->emplace<Gradient>(
            {stop(0.0f, params.gradient_start_r, params.gradient_start_g,
                  params.gradient_start_b),
             stop(0.5f, params.gradient_middle_r, params.gradient_middle_g,
                  params.gradient_middle_b),
             stop(1.0f, params.gradient_end_r, params.gradient_end_g,
                  params.gradient_end_b)});
        store(arena, ChromaSource{gradient, chroma});
      } else {
        HS_CHECK(params.palette_name < std::size(COEFFICIENTS) &&
                     params.palette_name_b < std::size(COEFFICIENTS),
                 "invalid named palette index");
        const auto &a = COEFFICIENTS[params.palette_name];
        if (type == Type::MUTATING) {
          const auto &b = COEFFICIENTS[params.palette_name_b];
          auto &mutating = source->emplace<MutatingPalette>(a.a, a.b, a.c, a.d,
                                                            b.a, b.b, b.c, b.d);
          mutating.mutate(params.palette_mutation);
          store(arena, ChromaSource{mutating, chroma});
        } else {
          HS_CHECK(type == Type::PROCEDURAL, "invalid authored palette type");
          store(arena, ChromaSource{source->emplace<ProceduralPalette>(
                                        a.a, a.b, a.c, a.d),
                                    chroma});
        }
      }
      initialized = true;
      ++bakes;
    }
    return palette.view();
  }

  /** @brief Number of table bakes. @return Monotonic bake generation. */
  uint32_t bake_generation() const { return bakes; }

  /** @brief Number of named palette recipes. @return Roster size. */
  static constexpr size_t named_palette_count() {
    return std::size(COEFFICIENTS);
  }

private:
  /** @brief Builds the recipe represented by generated palette controls.
   * @param params Current color operator parameters.
   * @param chroma Common perceptual chroma control.
   * @return Recipe to canonicalize and compile. */
  static PaletteRecipe generated_recipe(const AuthoredPaletteSelection &params,
                                        float chroma) {
    PaletteRecipe recipe;
    recipe.hue.harmony = static_cast<PaletteHarmony>(params.palette_harmony);
    recipe.hue.base_turns = params.palette_hue;
    recipe.hue.spread_turns = params.palette_spread;
    recipe.lightness.curve =
        static_cast<AxisCurve>(params.palette_lightness_curve);
    recipe.lightness.center = params.palette_lightness;
    recipe.lightness.range = params.palette_lightness_range;
    recipe.chroma.axis.center = chroma;
    return recipe;
  }

  /** @brief Compares generated controls after recipe normalization.
   * @param params Current color operator parameters.
   * @param chroma Common perceptual chroma control.
   * @return Whether they describe the previously baked recipe. */
  HS_FLASH_MEMBER bool
  same_generated_recipe(const AuthoredPaletteSelection &params,
                        float chroma) const {
    PaletteRecipe current, cached;
    PaletteCompileStatus status;
    return GenerativePalette::canonical_recipe(generated_recipe(params, chroma),
                                               current, status) &&
           GenerativePalette::canonical_recipe(
               generated_recipe(previous, previous_chroma), cached, status) &&
           current == cached;
  }

  /** @brief Compares controls read by the selected source.
   * @param current Current selection.
   * @param cached Previously baked selection.
   * @return Whether the source recipe is unchanged and its indices valid. */
  static bool same_source(const AuthoredPaletteSelection &current,
                          const AuthoredPaletteSelection &cached) {
    if (current.palette_type != cached.palette_type)
      return false;
    using Type = AuthoredPaletteType;
    switch (static_cast<Type>(current.palette_type)) {
    case Type::GENERATED:
      return current.palette_hue == cached.palette_hue &&
             current.palette_spread == cached.palette_spread &&
             current.palette_harmony == cached.palette_harmony &&
             current.palette_lightness_curve ==
                 cached.palette_lightness_curve &&
             current.palette_lightness == cached.palette_lightness &&
             current.palette_lightness_range == cached.palette_lightness_range;
    case Type::GRADIENT:
      return current.gradient_start_r == cached.gradient_start_r &&
             current.gradient_start_g == cached.gradient_start_g &&
             current.gradient_start_b == cached.gradient_start_b &&
             current.gradient_middle_r == cached.gradient_middle_r &&
             current.gradient_middle_g == cached.gradient_middle_g &&
             current.gradient_middle_b == cached.gradient_middle_b &&
             current.gradient_end_r == cached.gradient_end_r &&
             current.gradient_end_g == cached.gradient_end_g &&
             current.gradient_end_b == cached.gradient_end_b;
    case Type::PROCEDURAL:
    case Type::MUTATING:
      if (current.palette_name >= std::size(COEFFICIENTS) ||
          current.palette_name_b >= std::size(COEFFICIENTS))
        return false;
      return current.palette_name == cached.palette_name &&
             (static_cast<Type>(current.palette_type) == Type::PROCEDURAL ||
              (current.palette_name_b == cached.palette_name_b &&
               current.palette_mutation == cached.palette_mutation));
    default:
      return false;
    }
  }
  /** @brief Cosine coefficients of one named palette. */
  struct Coefficients {
    std::array<float, 3> a; ///< Bias.
    std::array<float, 3> b; ///< Amplitude.
    std::array<float, 3> c; ///< Frequency.
    std::array<float, 3> d; ///< Phase.
  };
  /** @brief Applies the common chroma control around the palette default. */
  struct ChromaSource {
    const Palette &source; ///< Source sampled before adjustment.
    float chroma;          ///< Common chroma value.
    /** @brief Samples with perceptual chroma scaling.
     * @param t Palette coordinate.
     * @return Source color with adjusted chroma. */
    Color4 get(float t) const {
      Color4 color = source.get(t);
      if (chroma != PALETTE_DEFAULT_CHROMA)
        color.color =
            scale_oklab_chroma(color.color, chroma / PALETTE_DEFAULT_CHROMA);
      return color;
    }
  };
  /** @brief Fills the table, allocating it on first use.
   * @tparam Sampled Palette source type.
   * @param arena Persistent table allocation arena.
   * @param sampled Source to sample. */
  template <typename Sampled>
  __attribute__((always_inline)) void store(Arena &arena,
                                            const Sampled &sampled) {
    if (initialized)
      palette.rebake(sampled);
    else
      palette.bake(arena, sampled);
  }
  /** @brief Emits one row of named cosine coefficients.
   * @param name Palette identifier.
   * @param A Bias triple.
   * @param B Amplitude triple.
   * @param C Frequency triple.
   * @param D Phase triple. */
#define HS_SHADER_PALETTE_COEFFICIENTS(name, A, B, C, D)                       \
  Coefficients{{HS_PALETTE_VEC3 A},                                            \
               {HS_PALETTE_VEC3 B},                                            \
               {HS_PALETTE_VEC3 C},                                            \
               {HS_PALETTE_VEC3 D}},
  /** @brief Named cosine coefficients in roster order. */
  inline static constexpr Coefficients COEFFICIENTS[] = {
      HS_PROCEDURAL_PALETTE_LIST(HS_SHADER_PALETTE_COEFFICIENTS)};
#undef HS_SHADER_PALETTE_COEFFICIENTS

  /** @brief Scratch storage for whichever source the selection names. */
  using Source = std::variant<std::monostate, GenerativePalette, Gradient,
                              MutatingPalette, ProceduralPalette>;

  BakedPaletteStorage palette;
  AuthoredPaletteSelection previous;
  float previous_chroma = 0.0f;
  bool initialized = false;
  uint32_t bakes = 0;
};

static_assert(AuthoredPaletteResources::named_palette_count() ==
              std::size(AUTHORED_PALETTE_NAME_IDS));

#define HS_AUTHORED_PALETTE_NAME(name, A, B, C, D) #name,
static_assert(
    [] {
      constexpr const char *ROSTER_NAMES[] = {
          HS_PROCEDURAL_PALETTE_LIST(HS_AUTHORED_PALETTE_NAME)};
      for (size_t i = 0; i < std::size(ROSTER_NAMES); ++i) {
        const char *name = ROSTER_NAMES[i];
        const char *id = AUTHORED_PALETTE_NAME_IDS[i];
        while (*name || *id) {
          const char folded = *name == '_' ? '-'
                              : *name >= 'A' && *name <= 'Z'
                                  ? *name + ('a' - 'A')
                                  : *name;
          if (folded != *id)
            return false;
          ++name;
          ++id;
        }
      }
      return true;
    }(),
    "authored palette wire ids must match the procedural roster order");
#undef HS_AUTHORED_PALETTE_NAME
