/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file
 * @brief Death cases for color and palette guards. */

#include "core/color/hue_rotation_row.h"
#include "tests/death/context.h"

namespace hs_test::death_tests {

/** @brief A wrapping hue row rejects a zero period. */
inline void case_hue_rotation_row_cyclic_zero_period() {
  HueRotationRow<4> row;
  const HueRotateBase base{};
  row.bind(base, opaque(0.0f), true);
}

/** @brief Admits the palette fixture, then prepares it with one invalid field.
 * @tparam Mutate Palette parameter mutator type.
 * @param mutate Callable that invalidates the admitted parameters. */
template <typename Mutate> inline void reject_authored_palette(Mutate mutate) {
  using namespace Pullback::Interp::Op;
  reset_globals();
  AuthoredPaletteResources resources;
  GeneratedPaletteParams params;
  params.palette_type = static_cast<uint8_t>(PaletteType::PROCEDURAL);
  const auto &palette =
      resources.prepare(persistent_arena, params, params.palette_chroma);
  if (palette.get(0.5f).alpha != 1.0f)
    death_fixture_failed("valid named palette companion failed");
  death_admitted();
  mutate(params);
  (void)resources.prepare(persistent_arena, params, params.palette_chroma);
}

/** @brief Authored named palettes reject an out-of-range second roster index. */
inline void case_shader_palette_invalid_named_index() {
  reject_authored_palette(
      [](auto &params) { params.palette_name_b = opaque<uint8_t>(255); });
}

/** @brief Authored palette baking rejects an unknown named palette. */
inline void case_shader_palette_invalid_name() {
  reject_authored_palette(
      [](auto &params) { params.palette_name = opaque<uint8_t>(255); });
}

/** @brief Authored palette baking rejects the cycling palette family. */
inline void case_shader_palette_invalid_type() {
  reject_authored_palette([](auto &params) {
    params.palette_type = opaque<uint8_t>(static_cast<uint8_t>(
        Pullback::Interp::Op::PaletteType::CYCLING_GENERATED));
  });
}

/** @brief Gamut LUT initialization rejects scratch_arena_a as storage. */
inline void case_gamut_lut_scratch_a() {
  init_gamut_lut(scratch_arena_a, GAMUT_LUT_MIN_ANGLE_STEPS,
                 GAMUT_LUT_MIN_L_STEPS);
}

/** @brief Gamut LUT initialization rejects scratch_arena_b as storage. */
inline void case_gamut_lut_scratch_b() {
  init_gamut_lut(scratch_arena_b, GAMUT_LUT_MIN_ANGLE_STEPS,
                 GAMUT_LUT_MIN_L_STEPS);
}

/** @brief Gamut LUT rejects an angular resolution that cannot divide its master. */
inline void case_gamut_lut_invalid_divisor() {
  reset_globals();
  init_gamut_lut(persistent_arena, GAMUT_LUT_MIN_ANGLE_STEPS,
                 GAMUT_LUT_MIN_L_STEPS);
  if (gamut_lut().angle_steps == GAMUT_LUT_MIN_ANGLE_STEPS)
    death_admitted();
  reset_persistent_arena();
  init_gamut_lut(persistent_arena, opaque(GAMUT_LUT_MIN_ANGLE_STEPS + 1),
                 GAMUT_LUT_MIN_L_STEPS);
}

/**
 * @brief Death case: a HueWobbleShade depth past the fast-trig argument range.
 */
inline void case_hue_wobble_depth_out_of_range() {
  static float phase = 0.0f;
  HueWobbleShade shade(&phase, 1.0f, opaque(1.0e6f));
  (void)shade;
}

/**
 * @brief Death case: a negative IridescentShade weight must trap.
 */
inline void case_iridescent_weight_negative() {
  static float phase = 0.0f;
  IridescentShade shade(&phase, 3.0f, opaque(-0.5f));
  (void)shade;
}

/**
 * @brief Death case: AlphaFalloffShade requires a non-null callback.
 */
inline void case_alpha_falloff_null() {
  auto fn = opaque<AlphaFalloffShade::FalloffFunction>(nullptr);
  AlphaFalloffShade shade(fn);
  (void)shade;
}

/** @brief Checks a valid interval before rejecting an invalid generated cadence.
 * @param interval Invalid display interval.
 * @param fade_frames Generated palette fade length. */
inline void reject_palette_display_interval(int interval, int fade_frames) {
  alignas(std::max_align_t) static uint8_t
      storage[2 * PaletteCycler::generated_arena_bytes()];
  Arena arena(storage, sizeof(storage));
  PaletteCycler cycler;
  const auto provider = [](void *, uint32_t, GenerativePalette &out) {
    out = GenerativePalette();
  };
  cycler.init_generated(arena, {.next = provider,
                                .dwell_frames = 0,
                                .fade_frames = fade_frames,
                                .display_interval_frames = 2});
  death_admitted();
  cycler.init_generated(arena, {.next = provider,
                                .dwell_frames = 0,
                                .fade_frames = fade_frames,
                                .display_interval_frames = opaque(interval)});
}

/** @brief Generated display intervals must be nonzero. */
inline void case_palette_cadence_zero() {
  reject_palette_display_interval(0, 4);
}

/** @brief Generated display intervals cannot exceed their fade. */
inline void case_palette_cadence_past_fade() {
  reject_palette_display_interval(5, 4);
}

/** @brief Generated display intervals must fit their stored width. */
inline void case_palette_cadence_past_storage() {
  reject_palette_display_interval(256, 600);
}

/** @brief The palette cycler rejects a change to a live entry's gamut policy. */
inline void case_palette_cycler_mutated_policy() {
  static uint8_t storage[8192];
  Arena arena(storage, sizeof(storage));
  GenerativePalette first, second;
  const PaletteCycler::Entry entries[] = {first, second};
  PaletteCycler cycler;
  cycler.init(arena, {.entries = entries, .dwell_frames = 0, .fade_frames = 4});
  PaletteRecipe changed;
  changed.chroma.headroom = 0.5f;
  second = GenerativePalette(changed);
  cycler.step();
  cycler.step();
}

/** @brief The palette cycler rejects restoring generated state before generated initialization. */
inline void case_palette_cycler_restore_without_generated_init() {
  PaletteCycler cycler;
  GenerativePalette palette;
  cycler.restore_generated({}, palette, palette);
}

/** @brief Initializes a generated palette cycler with a four-frame fade.
 * @param cycler Cycler under test. */
inline void init_admitted_generated_cycler(PaletteCycler &cycler) {
  alignas(std::max_align_t) static uint8_t
      storage[PaletteCycler::generated_arena_bytes()];
  static Arena arena(storage, sizeof(storage));
  arena.reset();
  cycler.init_generated(
      arena, {.next = [](void *, uint32_t,
                         GenerativePalette &out) { out = GenerativePalette(); },
              .dwell_frames = 0,
              .fade_frames = 4});
}

/** @brief A generated cycle rejects an uninitialized copy source. */
inline void case_palette_cycler_copy_without_generated_source() {
  PaletteCycler destination;
  init_admitted_generated_cycler(destination);
  const PaletteCycler source{};
  destination.copy_generated(source);
}

/** @brief Restoring generated endpoints rejects incompatible policies. */
inline void case_palette_cycler_restore_incompatible() {
  PaletteCycler cycler;
  init_admitted_generated_cycler(cycler);
  const GenerativePalette from;
  cycler.restore_generated({.next_sequence = 2, .fade_active = true}, from,
                           from);
  death_admitted();
  PaletteRecipe recipe;
  recipe.domain = PaletteDomain::MIRROR;
  const GenerativePalette to(recipe);
  cycler.restore_generated({.next_sequence = 2, .fade_active = true}, from, to);
}

/** @brief PaletteCycler::step rejects negative speed multipliers. */
inline void case_palette_cycler_negative_speed() {
  PaletteCycler cycler;
  init_admitted_generated_cycler(cycler);
  cycler.step(opaque(0.5f));
  death_admitted();
  cycler.step(opaque(-0.1f));
}

/** @brief PaletteCycler::step rejects non-finite speed multipliers. */
inline void case_palette_cycler_nan_speed() {
  PaletteCycler cycler;
  init_admitted_generated_cycler(cycler);
  cycler.step(opaque(1.0f));
  death_admitted();
  cycler.step(opaque(std::numeric_limits<float>::quiet_NaN()));
}

/** @brief PaletteCycler rejects speed multipliers above its advance limit. */
inline void case_palette_cycler_excessive_speed() {
  PaletteCycler cycler;
  init_admitted_generated_cycler(cycler);
  cycler.advance_without_display(opaque(1.0f));
  death_admitted();
  cycler.advance_without_display(opaque(PaletteCycler::MAX_SPEED + 1.0f));
}

/** @brief Restoring generated state rejects out-of-range sub_frame values. */
inline void case_palette_cycler_restore_invalid_sub_frame() {
  PaletteCycler cycler;
  init_admitted_generated_cycler(cycler);
  const GenerativePalette from;
  cycler.restore_generated(
      {.next_sequence = 2, .fade_active = true, .sub_frame = 0.5f}, from, from);
  death_admitted();
  cycler.restore_generated(
      {.next_sequence = 2, .fade_active = true, .sub_frame = opaque(1.0f)},
      from, from);
}

/** @brief Admits a two-entry roster, then retries with one invalid setting.
 * @tparam Mutate Roster settings mutator type.
 * @param mutate Callable that invalidates the admitted roster settings. */
template <typename Mutate> inline void reject_palette_roster(Mutate mutate) {
  alignas(std::max_align_t) static uint8_t
      storage[2 * PaletteCycler::required_arena_bytes()];
  Arena arena(storage, sizeof(storage));
  const GenerativePalette palette;
  std::array<PaletteCycler::Entry, PaletteCycler::MAX_ENTRIES + 1> entries;
  entries.fill(palette);
  PaletteCycler::RosterSpec spec{.entries = std::span(entries).first(2),
                                 .dwell_frames = 0,
                                 .fade_frames = 4};
  PaletteCycler cycler;
  cycler.init(arena, spec);
  death_admitted();
  mutate(spec, entries);
  cycler.init(arena, spec);
}

/** @brief A palette roster cannot exceed its entry capacity. */
inline void case_palette_cycler_entry_count() {
  reject_palette_roster([](auto &spec, auto &entries) {
    spec.entries = std::span(entries).first(opaque(entries.size()));
  });
}

/** @brief Each palette roster entry must reference a palette. */
inline void case_palette_cycler_empty_entry() {
  reject_palette_roster([](auto &, auto &entries) { entries[opaque(1)] = {}; });
}

/** @brief A palette cycle rejects a negative dwell. */
inline void case_palette_cycler_negative_dwell() {
  reject_palette_roster(
      [](auto &spec, auto &) { spec.dwell_frames = opaque(-1); });
}

/** @brief A palette cycle rejects an empty fade. */
inline void case_palette_cycler_zero_fade() {
  reject_palette_roster(
      [](auto &spec, auto &) { spec.fade_frames = opaque(0); });
}

/** @brief A generated cycle requires a provider. */
inline void case_palette_cycler_null_provider() {
  PaletteCycler cycler;
  init_admitted_generated_cycler(cycler);
  death_admitted();
  alignas(std::max_align_t) static uint8_t
      storage[PaletteCycler::generated_arena_bytes()];
  Arena arena(storage, sizeof(storage));
  cycler.init_generated(arena,
                        {.next = opaque<PaletteCycler::NextPaletteFn>(nullptr),
                         .dwell_frames = 0,
                         .fade_frames = 4});
}

/** @brief Initializes a generated cycle with a policy mismatch at one sequence.
 * @param cycler Cycler under test.
 * @param arena Backing allocator.
 * @param mismatch Sequence number of the incompatible palette. */
inline void init_mismatched_generated_cycler(PaletteCycler &cycler,
                                             Arena &arena, uint32_t &mismatch) {
  cycler.init_generated(
      arena, {.next =
                  [](void *context, uint32_t sequence, GenerativePalette &out) {
                    PaletteRecipe recipe;
                    if (sequence == *static_cast<uint32_t *>(context))
                      recipe.domain = PaletteDomain::MIRROR;
                    out = GenerativePalette(recipe);
                  },
              .context = &mismatch,
              .dwell_frames = 0,
              .fade_frames = 4});
}

/** @brief A generated cycle rejects incompatible initial palettes. */
inline void case_palette_cycler_incompatible_initial() {
  PaletteCycler cycler;
  init_admitted_generated_cycler(cycler);
  death_admitted();
  alignas(std::max_align_t) static uint8_t
      storage[PaletteCycler::generated_arena_bytes()];
  Arena arena(storage, sizeof(storage));
  uint32_t mismatch = opaque(1u);
  init_mismatched_generated_cycler(cycler, arena, mismatch);
}

/** @brief A generated cycle rejects an incompatible successor palette. */
inline void case_palette_cycler_incompatible_retarget() {
  alignas(std::max_align_t) static uint8_t
      storage[PaletteCycler::generated_arena_bytes()];
  Arena arena(storage, sizeof(storage));
  PaletteCycler cycler;
  uint32_t mismatch = opaque(3u);
  init_mismatched_generated_cycler(cycler, arena, mismatch);
  cycler.step(5.0f);
  if (cycler.generated_clock().next_sequence != 3u)
    death_fixture_failed("compatible retarget did not run");
  death_admitted();
  cycler.step(5.0f);
}

/** @brief A chroma change requires a generated cycle. */
inline void case_palette_cycler_chroma_without_generated_init() {
  PaletteCycler generated;
  init_admitted_generated_cycler(generated);
  generated.defer_generated_chroma(0.5f);
  death_admitted();
  PaletteCycler cycler;
  opaque(&cycler)->defer_generated_chroma(0.5f);
}

/** @brief A generative palette rejects an invalid recipe. */
inline void case_generative_palette_rejected_recipe() {
  PaletteRecipe recipe;
  (void)GenerativePalette(recipe);
  death_admitted();
  recipe.chroma.headroom = opaque(std::numeric_limits<float>::quiet_NaN());
  (void)GenerativePalette(recipe);
}

/** @brief A snapshot morph rejects different key counts. */
inline void case_generative_palette_morph_key_count() {
  PaletteRecipe recipe;
  recipe.hue.harmony = PaletteHarmony::TRIADIC;
  const GenerativePalette three(recipe);
  recipe.hue.harmony = PaletteHarmony::TETRADIC;
  const GenerativePalette four(recipe);
  GenerativePalette palette(three);
  palette.morph_snapshots(three.snapshot(), three.snapshot(), opaque(0.5f));
  death_admitted();
  palette.morph_snapshots(three.snapshot(), four.snapshot(), opaque(0.5f));
}

/**
 * @brief Death case: GeneratedPaletteBank::palette rejects a mode outside the
 *        harmony enum.
 */
inline void case_generated_palette_bank_unknown_mode() {
  enum class Mode : uint8_t { TRIADIC, COMPLEMENTARY, ANALOGOUS, JOURNEY };
  GeneratedPaletteBank bank;
  (void)bank.palette(opaque(static_cast<Mode>(4)));
}

/** @brief Independent baked palette endpoints and output storage. */
struct PaletteGuardFixture {
  /// Backing bytes for the palette tables.
  uint8_t storage[4 * BakedPalette::required_arena_bytes()];
  /// Allocator for the independent tables.
  Arena arena{storage, sizeof(storage)};
  /// Solid color used to bake the endpoints.
  SolidColorPalette source{Color4(Pixel(255, 0, 0), 1.0f)};
  /// Baked first endpoint.
  BakedPaletteStorage first;
  /// Baked second endpoint.
  BakedPaletteStorage second;
  /// Destination for palette operations.
  BakedPaletteStorage output;

  /** @brief Bakes both endpoints into disjoint storage. */
  PaletteGuardFixture() {
    first.bake(arena, source);
    second.bake(arena, source);
  }
};

/** @brief A baked palette cannot be cloned onto itself. */
inline void case_baked_palette_clone_from_self() {
  PaletteGuardFixture f;
  const BakedPalette &self = opaque(&f.first)->view();
  f.first.clone_from(self, f.arena);
}

/** @brief A blend output cannot alias an endpoint. */
inline void case_baked_palette_bake_blend_self() {
  PaletteGuardFixture f;
  f.output.bake(f.arena, f.source);
  const BakedPalette &self = opaque(&f.output)->view();
  f.output.bake_blend(f.arena, f.first.view(), self, opaque(0.5f));
}

/** @brief A rebake requires output storage. */
inline void case_baked_palette_rebake_unbaked() {
  PaletteGuardFixture f;
  f.output.bake(f.arena, f.source);
  f.output.rebake(f.source);
  death_admitted();
  BakedPaletteStorage unbaked;
  opaque(&unbaked)->rebake(f.source);
}

/** @brief A bake blend requires baked endpoints. */
inline void case_baked_palette_bake_blend_unbaked_endpoint() {
  PaletteGuardFixture f;
  f.output.bake_blend(f.arena, f.first.view(), f.second.view(), 0.5f);
  death_admitted();
  const BakedPalette empty;
  f.output.bake_blend(f.arena, *opaque(&empty), f.second.view(), 0.5f);
}

/** @brief A rebake copy requires output storage. */
inline void case_baked_palette_rebake_copy_unbaked_output() {
  PaletteGuardFixture f;
  f.output.bake(f.arena, f.source);
  f.output.rebake_copy(f.first.view());
  death_admitted();
  BakedPaletteStorage unbaked;
  opaque(&unbaked)->rebake_copy(f.first.view());
}

/** @brief A rebake copy requires a baked source. */
inline void case_baked_palette_rebake_copy_unbaked_source() {
  PaletteGuardFixture f;
  f.output.bake(f.arena, f.source);
  f.output.rebake_copy(f.first.view());
  death_admitted();
  const BakedPalette empty;
  f.output.rebake_copy(*opaque(&empty));
}

/** @brief A copied palette view still aliases its backing storage. */
inline void case_baked_palette_rebake_copy_aliased_view() {
  PaletteGuardFixture f;
  f.output.bake(f.arena, f.source);
  f.output.rebake_copy(f.first.view());
  death_admitted();
  const BakedPalette alias = f.output.view();
  f.output.rebake_copy(*opaque(&alias));
}

/** @brief An interior rebake crossfade requires output storage. */
inline void case_baked_palette_rebake_crossfade_unbaked_output() {
  PaletteGuardFixture f;
  f.output.bake(f.arena, f.source);
  f.output.rebake_crossfade(f.first.view(), f.second.view(), 0.5f);
  death_admitted();
  BakedPaletteStorage unbaked;
  opaque(&unbaked)->rebake_crossfade(f.first.view(), f.second.view(), 0.5f);
}

/** @brief An interior rebake crossfade requires baked endpoints. */
inline void case_baked_palette_rebake_crossfade_unbaked_endpoint() {
  PaletteGuardFixture f;
  f.output.bake(f.arena, f.source);
  f.output.rebake_crossfade(f.first.view(), f.second.view(), 0.5f);
  death_admitted();
  const BakedPalette empty;
  f.output.rebake_crossfade(f.first.view(), *opaque(&empty), 0.5f);
}

/** @brief A crossfade endpoint cannot alias the output through a copied view. */
inline void case_baked_palette_rebake_crossfade_aliased_view() {
  PaletteGuardFixture f;
  f.output.bake(f.arena, f.source);
  f.output.rebake_crossfade(f.first.view(), f.second.view(), 0.5f);
  death_admitted();
  const BakedPalette alias = f.output.view();
  f.output.rebake_crossfade(f.first.view(), *opaque(&alias), 0.5f);
}

/** @brief A copy cannot overwrite its source's shared alpha plane. */
inline void case_baked_palette_rebake_copy_shared_alpha() {
  PaletteGuardFixture f;
  f.first.rebake_copy(f.second.view());
  const auto blend =
      bake_palette_blend(f.arena, f.first.view(), f.second.view(), 0.5f);
  death_admitted();
  f.first.rebake_copy(*opaque(&blend));
}

/** @brief A crossfade cannot overwrite its source's shared alpha plane. */
inline void case_baked_palette_rebake_crossfade_shared_alpha() {
  PaletteGuardFixture f;
  f.first.rebake_crossfade(f.second.view(), f.second.view(), 0.5f);
  const auto blend =
      bake_palette_blend(f.arena, f.first.view(), f.second.view(), 0.5f);
  death_admitted();
  f.first.rebake_crossfade(f.second.view(), *opaque(&blend), 0.5f);
}

/** @brief A palette clone requires a baked source. */
inline void case_baked_palette_clone_from_unbaked_source() {
  PaletteGuardFixture f;
  f.output.clone_from(f.first.view(), f.arena);
  death_admitted();
  const BakedPalette empty;
  f.output.clone_from(*opaque(&empty), f.arena);
}

/**
 * @brief Death case: a Gradient built from an empty stop list must trap.
 * @details The constructor requires at least one stop before reading the
 *          first stop's position and color.
 */
inline void case_gradient_no_stops() {
  Gradient grad({}); // empty stop list
  (void)grad;
}

/**
 * @brief Death case: a Gradient stop position outside [0,1] must trap.
 * @details A stop position becomes a rounded LUT index via
 *          static_cast<int>(pos * 255 + 0.5f); sufficiently out-of-range
 *          positions can write beyond the table.
 */
inline void case_gradient_stop_out_of_range() {
  Gradient grad{{0.0f, CPixel(0u, 0u, 0u)},
                {1.5f, CPixel(255u, 255u, 255u)}}; // pos > 1
  (void)grad;
}

/** @brief A negative first gradient stop traps. */
inline void case_gradient_stop_negative() {
  Gradient grad{{-0.5f, CPixel(0u, 0u, 0u)}, {1.0f, CPixel(255u, 255u, 255u)}};
  (void)grad;
}

/**
 * @brief Death case: descending (unsorted) Gradient stops must trap.
 * @details Segments are only filled when end > start, so a
 *          transposed/unsorted pair would silently degenerate to wrong output.
 */
inline void case_gradient_stops_unsorted() {
  Gradient grad{{0.6f, CPixel(0u, 0u, 0u)},
                {0.3f, CPixel(255u, 255u, 255u)}}; // descending
  (void)grad;
}

/** @brief Each modifier admits a live driver and rejects a null one.
 * @tparam T Driver-backed modifier. */
template <typename T> void reject_null_driver() {
  float driver = 0.0f;
  (void)T(&driver);
  death_admitted();
  (void)T(opaque<const float *>(nullptr));
}

/** @brief BreatheModifier rejects a null driver. */
inline void case_composition_breathemodifier_null() {
  reject_null_driver<BreatheModifier>();
}

/** @brief RippleModifier rejects a null driver. */
inline void case_composition_ripplemodifier_null() {
  reject_null_driver<RippleModifier>();
}

/** @brief NoiseWarpModifier rejects a null driver. */
inline void case_composition_noisewarpmodifier_null() {
  reject_null_driver<NoiseWarpModifier>();
}

/** @brief DriftModifier rejects a null driver. */
inline void case_composition_driftmodifier_null() {
  reject_null_driver<DriftModifier>();
}

/** @brief ScaleModifier rejects a null driver. */
inline void case_composition_scalemodifier_null() {
  reject_null_driver<ScaleModifier>();
}

/** @brief HueSpinShade rejects a null driver. */
inline void case_composition_huespinshade_null() {
  reject_null_driver<HueSpinShade>();
}

/** @brief HueWobbleShade rejects a null driver. */
inline void case_composition_huewobbleshade_null() {
  reject_null_driver<HueWobbleShade>();
}

/** @brief SparkleShade rejects a null driver. */
inline void case_composition_sparkleshade_null() {
  reject_null_driver<SparkleShade>();
}

/** @brief ChromaPulseShade rejects a null driver. */
inline void case_composition_chromapulseshade_null() {
  reject_null_driver<ChromaPulseShade>();
}

/** @brief LightnessGrainShade rejects a null driver. */
inline void case_composition_lightnessgrainshade_null() {
  reject_null_driver<LightnessGrainShade>();
}

/** @brief IridescentShade rejects a null driver. */
inline void case_composition_iridescentshade_null() {
  reject_null_driver<IridescentShade>();
}

/** @brief InsetModifier rejects an invalid range. */
inline void case_composition_inset_bounds() {
  (void)InsetModifier(0.0f, 1.0f);
  death_admitted();
  (void)InsetModifier(1.0f, 1.0f);
}

/** @brief SparkleShade rejects a threshold of one. */
inline void case_composition_sparkle_threshold() {
  float driver = 0.0f;
  (void)SparkleShade(&driver, 1.0f, 0.5f);
  death_admitted();
  (void)SparkleShade(&driver, 1.0f, 1.0f);
}

/** @brief ChromaPulseShade rejects negative depth. */
inline void case_composition_chroma_depth() {
  float driver = 0.0f;
  (void)ChromaPulseShade(&driver, 1.0f);
  death_admitted();
  (void)ChromaPulseShade(&driver, -1.0f);
}

/** @brief LightnessGrainShade rejects amplitude above one. */
inline void case_composition_grain_amplitude() {
  float driver = 0.0f;
  (void)LightnessGrainShade(&driver, 1.0f, 1.0f);
  death_admitted();
  (void)LightnessGrainShade(&driver, 1.0f, 2.0f);
}

/** @brief EdgeFadeShade rejects zero edge width. */
inline void case_composition_edge_fade() {
  (void)EdgeFadeShade(0.5f);
  death_admitted();
  (void)EdgeFadeShade(0.0f);
}

/** @brief EdgeAlphaShade rejects zero edge width. */
inline void case_composition_edge_alpha() {
  (void)EdgeAlphaShade(0.5f);
  death_admitted();
  (void)EdgeAlphaShade(0.0f);
}

/// Argument omitted from the invalid palette bind.
enum class StaticPaletteNull { SOURCE, COORD, COLOR };

/** @brief Admits a complete palette binding, then retries with a null argument.
 * @param missing Argument to replace with null. */
inline void reject_static_palette_bind(StaticPaletteNull missing) {
  GenerativePalette source;
  CycleModifier coord;
  EdgeFadeShade color;
  StaticPalette<GenerativePalette, Coords<CycleModifier>, Colors<EdgeFadeShade>>
      palette;
  palette.bind(&source, &coord, &color);
  death_admitted();
  palette.bind(missing == StaticPaletteNull::SOURCE ? nullptr : &source,
               missing == StaticPaletteNull::COORD ? nullptr : &coord,
               missing == StaticPaletteNull::COLOR ? nullptr : &color);
}

/** @brief StaticPalette rejects a missing source. */
inline void case_composition_null_source() {
  reject_static_palette_bind(StaticPaletteNull::SOURCE);
}

/** @brief StaticPalette rejects a missing coord modifier. */
inline void case_composition_null_coord() {
  reject_static_palette_bind(StaticPaletteNull::COORD);
}

/** @brief StaticPalette rejects a missing color modifier. */
inline void case_composition_null_color() {
  reject_static_palette_bind(StaticPaletteNull::COLOR);
}

/** @brief PaletteFacade construction rejects a null composition. */
inline void case_composition_facade_construct() {
  using Composition =
      StaticPalette<GenerativePalette, Coords<>, Colors<>, false>;
  Composition palette;
  PaletteFacade<Composition> valid(&palette);
  death_admitted();
  (void)PaletteFacade<Composition>(opaque<const Composition *>(nullptr));
}

/** @brief PaletteFacade::bind rejects a null composition. */
inline void case_composition_facade_bind() {
  using Composition =
      StaticPalette<GenerativePalette, Coords<>, Colors<>, false>;
  Composition palette;
  PaletteFacade<Composition> valid(&palette);
  death_admitted();
  valid.bind(nullptr);
}

} // namespace hs_test::death_tests
