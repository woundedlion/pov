/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file
 * @brief Lens metadata folded over every lens stage.
 */

#include "tests/composed_effect/context.h"

namespace hs_test::composed_effect_tests {

/** @brief Identity lens that opts out of column strobing. */
struct UnstrobedLens : Pullback::ApproximationDefaults {
  /// Displayed columns are not followed by black.
  static constexpr bool STROBE_COLUMNS = false;
  /** @brief Returns the direction unchanged.
   * @tparam FrameState Frame state type; unused.
   * @param input Unit direction.
   * @return @p input. */
  template <typename FrameState>
  static math::Vector apply(const math::Vector &input, const FrameState &) {
    return input;
  }
};

/** @brief Mobius generator lens. @tparam B Pipeline binding. */
template <typename B>
using MobiusLensStage = Pullback::Stage::Lens<
    typename Pullback::LensPolicyFor<Pullback::MobiusGeneratorParams, B>::Type>;
/** @brief Table-folded dodecahedral kaleidoscope lens.
 * @tparam B Pipeline binding. */
template <typename B>
using DodecahedralLensStage =
    Pullback::Stage::Lens<typename Pullback::LensPolicyFor<
        Pullback::FixedKaleidoscopeParams<
            Pullback::KaleidoscopeSymmetry::DODECAHEDRAL,
            Pullback::KaleidoscopeFold::TABLE>,
        B>::Type>;

/** @brief Grid pipeline behind a chosen sequence of lens stages.
 * @tparam Lenses Lens stages over a pipeline binding. */
template <template <typename> class... Lenses>
struct LensSequenceSpec : Pullback::Spec {
  /// Lenses hold still.
  static constexpr auto PROJECTION_MOTION = Pullback::ProjectionMotion::STATIC;
  /** @brief Typed stage sequence.
   * @tparam B Pipeline binding. */
  template <typename B>
  using Pipeline = Pullback::Pipeline<
      B, Pullback::Stage::Rotate<Pullback::OuterCameraProvider<B>>,
      Lenses<B>...,
      Pullback::Stage::Project<typename Pullback::ProjectionPolicyFor<
          Pullback::ProjectionKind::STEREOGRAPHIC, B>::Type>,
      Pullback::Stage::Sample<typename Pullback::SourcePolicyFor<
          Pullback::GridSourceParams, B>::Type>,
      Pullback::Stage::Colorize<
          Pullback::Color::GeneratedPalette<Pullback::ColorProvider<
              B, Pullback::Color::BrightnessEnvelope::NONE>>>>;
};

/** @brief Lens stage over a fixed policy. @tparam P Lens policy. */
template <typename P> struct FixedLens {
  /** @brief Stage over a binding. @tparam B Pipeline binding. */
  template <typename B> using Stage = Pullback::Stage::Lens<P>;
};

/** @brief Metadata of a lens sequence. @tparam Lenses Lens stages. */
template <template <typename> class... Lenses>
using LensMetadata = Pullback::MetadataFor<LensSequenceSpec<Lenses...>>;

/** @brief Lens sequence that copies the dodecahedral tables into RAM.
 * @tparam Cache Whether the table caches are enabled.
 * @tparam Lenses Lens stages over a pipeline binding. */
template <bool Cache, template <typename> class... Lenses>
struct CachedLensSpec : LensSequenceSpec<Lenses...> {
  /// Copies the reflection matrices and cube classifiers when enabled.
  static constexpr Pullback::DodecahedralCache DODECAHEDRAL_CACHE = {
      .matrices = Cache, .faces = Cache};
};

/** @brief Composed effect over a cached lens sequence.
 * @tparam Cache Whether the table caches are enabled.
 * @tparam Lenses Lens stages over a pipeline binding. */
template <bool Cache, template <typename> class... Lenses>
struct CachedLensProbe
    : Pullback::ComposedEffect<
          SMALL_W, SMALL_H, CachedLensProbe<Cache, Lenses...>,
          CachedLensSpec<Cache, Lenses...>, Control::HookOwnership::INHERITED> {
  /** @brief Composed-effect base. */
  using Base = Pullback::ComposedEffect<
      SMALL_W, SMALL_H, CachedLensProbe<Cache, Lenses...>,
      CachedLensSpec<Cache, Lenses...>, Control::HookOwnership::INHERITED>;
  using Params = typename Base::Params; ///< Probe parameter block.
  /** @brief Version of the serialized parameter schema. */
  static constexpr uint32_t PARAMETER_SCHEMA_VERSION = 1;
  /** @brief Frames spent on each preset before automatic selection. */
  static constexpr uint16_t PRESET_DWELL_FRAMES = 600;
  /** @brief Default parameter block. */
  static constexpr std::array<PresetEntry<Params>, 1> PRESETS{};
};

/** @brief Renders a few frames of a probe.
 * @tparam FX Probe type.
 * @return Displayed pixels. */
template <typename FX> inline std::vector<Pixel> render_lens_probe() {
  reset_globals();
  FX effect;
  effect.init();
  for (int frame = 0; frame < 3; ++frame) {
    pin_frame_clock(frame);
    effect.draw_frame();
    effect.advance_display();
  }
  std::vector<Pixel> pixels;
  capture_frame<SMALL_W, SMALL_H>(effect, pixels);
  hs::clear_mock_time();
  return pixels;
}

/** @brief Strobing, the effective lens and cache admission fold over every
 *  lens stage. */
inline void test_lens_metadata_folds_every_lens() {
  using Unstrobed = FixedLens<UnstrobedLens>;
  using Kaleidoscope = FixedLens<Pullback::Lens::Kaleidoscope>;
  using Pullback::ComposedDetail::IsDodecahedralTableLens;

  static_assert(LensMetadata<>::STROBE_COLUMNS);
  static_assert(LensMetadata<MobiusLensStage>::STROBE_COLUMNS);
  static_assert(!LensMetadata<Unstrobed::Stage>::STROBE_COLUMNS);
  static_assert(
      !LensMetadata<MobiusLensStage, Unstrobed::Stage>::STROBE_COLUMNS);
  static_assert(
      LensMetadata<Unstrobed::Stage, Kaleidoscope::Stage>::STROBE_COLUMNS);
  static_assert(
      LensMetadata<Kaleidoscope::Stage, Unstrobed::Stage>::STROBE_COLUMNS);

  static_assert(std::is_void_v<typename LensMetadata<>::LensPolicy>);
  static_assert(
      std::is_same_v<
          typename LensMetadata<MobiusLensStage, Unstrobed::Stage>::LensPolicy,
          UnstrobedLens>);
  static_assert(std::is_base_of_v<
                Pullback::Lens::DodecahedralKaleidoscope,
                typename LensMetadata<MobiusLensStage,
                                      DodecahedralLensStage>::LensPolicy>);
  static_assert(
      !std::is_base_of_v<Pullback::Lens::DodecahedralKaleidoscope,
                         typename LensMetadata<DodecahedralLensStage,
                                               MobiusLensStage>::LensPolicy>);

  static_assert(
      LensMetadata<MobiusLensStage, DodecahedralLensStage>::template ANY_LENS<
          IsDodecahedralTableLens>);
  static_assert(
      LensMetadata<DodecahedralLensStage, MobiusLensStage>::template ANY_LENS<
          IsDodecahedralTableLens>);
  static_assert(
      !LensMetadata<MobiusLensStage, Kaleidoscope::Stage>::template ANY_LENS<
          IsDodecahedralTableLens>);

  const auto cached = render_lens_probe<
      CachedLensProbe<true, MobiusLensStage, DodecahedralLensStage>>();
  HS_EXPECT_GT(count_lit(cached), size_t{0});
  HS_EXPECT_TRUE(
      cached ==
      (render_lens_probe<
          CachedLensProbe<false, MobiusLensStage, DodecahedralLensStage>>()));
  HS_EXPECT_TRUE(
      (render_lens_probe<
          CachedLensProbe<true, DodecahedralLensStage, MobiusLensStage>>()) ==
      (render_lens_probe<
          CachedLensProbe<false, DodecahedralLensStage, MobiusLensStage>>()));
}

} // namespace hs_test::composed_effect_tests
