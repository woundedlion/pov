/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file
 * @brief Typed projection policies in composed effects.
 */

#include "tests/composed_effect/context.h"

namespace hs_test::composed_effect_tests {

/** @brief Atlas projection provider whose central meridian is pinned to zero.
 * @tparam B Pipeline binding. */
template <typename B>
struct ZeroMeridianProjectionProvider
    : Pullback::ProjectionProvider<B, Pullback::AtlasProjectionParams> {
  /// Admits the approximate square Peirce kernel.
  static constexpr bool ZERO_CENTRAL_MERIDIAN = true;
};

} // namespace hs_test::composed_effect_tests

namespace Pullback::ComposedDetail {
/** @brief The zero-meridian provider reads the atlas projection family.
 * @tparam B Pipeline binding. */
template <typename B>
struct PolicyResources<
    hs_test::composed_effect_tests::ZeroMeridianProjectionProvider<B>>
    : PolicyResources<ProjectionProvider<B, AtlasProjectionParams>> {};
} // namespace Pullback::ComposedDetail

namespace hs_test::composed_effect_tests {

/** @brief Atlas projection provider. @tparam B Pipeline binding. */
template <typename B>
using AtlasProvider =
    Pullback::ProjectionProvider<B, Pullback::AtlasProjectionParams>;

/** @brief Grid pipeline behind a chosen projection policy.
 * @tparam ProjectionT Projection policy over a pipeline binding. */
template <template <typename> class ProjectionT>
struct ProjectionProbeSpec : Pullback::Spec {
  static constexpr auto PROJECTION_MOTION = Pullback::ProjectionMotion::STATIC;
  /** @brief Typed stage sequence evaluated by the probe.
   * @tparam B Pipeline binding. */
  template <typename B>
  using Pipeline = Pullback::Pipeline<
      B, Pullback::Stage::Project<ProjectionT<B>>,
      Pullback::Stage::Sample<typename Pullback::SourcePolicyFor<
          Pullback::GridSourceParams, B>::Type>,
      Pullback::Stage::Colorize<
          Pullback::Color::GeneratedPalette<Pullback::ColorProvider<
              B, Pullback::Color::BrightnessEnvelope::NONE>>>>;
};

/** @brief Composed effect over a chosen projection policy.
 * @tparam ProjectionT Projection policy over a pipeline binding. */
template <template <typename> class ProjectionT>
struct ProjectionProbe
    : Pullback::ComposedEffect<SMALL_W, SMALL_H, ProjectionProbe<ProjectionT>,
                               ProjectionProbeSpec<ProjectionT>,
                               Control::HookOwnership::INHERITED> {
  /** @brief Composed-effect base. */
  using Base =
      Pullback::ComposedEffect<SMALL_W, SMALL_H, ProjectionProbe<ProjectionT>,
                               ProjectionProbeSpec<ProjectionT>,
                               Control::HookOwnership::INHERITED>;
  using Params = typename Base::Params; ///< Probe parameter block.
  /** @brief Version of the serialized parameter schema. */
  static constexpr uint32_t PARAMETER_SCHEMA_VERSION = 1;
  /** @brief Frames spent on each preset before automatic selection. */
  static constexpr uint16_t PRESET_DWELL_FRAMES = 600;
  /** @brief Default parameter block. */
  static constexpr std::array<PresetEntry<Params>, 1> PRESETS{};
};

/** @brief Authored projection of a fixed kind.
 * @tparam Kind Projection algorithm. */
template <Pullback::ProjectionKind Kind> struct Authored {
  /** @brief Policy over a binding. @tparam B Pipeline binding. */
  template <typename B>
  using Policy = Pullback::AuthoredProjection<Kind, AtlasProvider<B>>;
};

/** @brief Typed south-opening Bonne. @tparam B Pipeline binding. */
template <typename B>
using TypedBonneSouth = Pullback::Projection::Bonne<AtlasProvider<B>, false>;
/** @brief Typed vertical-strip Peirce without cut distances.
 * @tparam B Pipeline binding. */
template <typename B>
using TypedPeirceVertical = Pullback::Projection::Peirce<
    AtlasProvider<B>, static_cast<uint8_t>(projections::PeirceLayout::VERTICAL),
    false>;
/** @brief Typed square Peirce. @tparam B Pipeline binding. */
template <typename B>
using TypedPeirceSquare = Pullback::Projection::PeirceSquare<AtlasProvider<B>>;
/** @brief Typed approximate square Peirce. @tparam B Pipeline binding. */
template <typename B>
using TypedPeirceFast =
    Pullback::Projection::PeirceFastSquare<ZeroMeridianProjectionProvider<B>>;
/** @brief Typed vertical Airocean. @tparam B Pipeline binding. */
template <typename B>
using TypedAirocean =
    Pullback::Projection::Airocean<AtlasProvider<B>, false, true>;
/** @brief Typed cubed-sphere net. @tparam B Pipeline binding. */
template <typename B>
using TypedCubeNet = Pullback::Projection::CubedSphere<AtlasProvider<B>, false>;
/** @brief Typed folded cube. @tparam B Pipeline binding. */
template <typename B>
using TypedCubeFolded =
    Pullback::Projection::CubedSphere<AtlasProvider<B>, true>;
/** @brief Typed mirrored gnomonic. @tparam B Pipeline binding. */
template <typename B>
using TypedGnomonicMirrored = Pullback::Projection::Gnomonic<
    AtlasProvider<B>, Pullback::Projection::GnomonicHemisphere::MIRRORED>;
/** @brief Typed dodecahedral atlas. @tparam B Pipeline binding. */
template <typename B>
using TypedDodecahedral = Pullback::Projection::Dodecahedral<AtlasProvider<B>>;

/** @brief Renders a probe with the given projection controls.
 * @tparam FX Probe type.
 * @param projection Projection controls.
 * @return Displayed pixels after a few frames. */
template <typename FX>
inline std::vector<Pixel>
render_projection_probe(const Pullback::AtlasProjectionParams &projection) {
  reset_globals();
  pin_frame_clock(0);
  FX effect;
  effect.init();
  auto params = ComposedFrameWhiteBox::params(effect);
  params.template get<"projection">() = projection;
  ComposedFrameWhiteBox::set_params(effect, params);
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

/** @brief Whether a typed probe leaves the projection selectors unregistered.
 * @tparam FX Probe type.
 * @return True when no parameter targets the frame, layout or hemisphere. */
template <typename FX> inline bool projection_selectors_unregistered() {
  reset_globals();
  FX effect;
  effect.init();
  const auto &family =
      ComposedFrameWhiteBox::params(effect).template get<"projection">();
  for (const auto &entry : effect.getParameters())
    if (entry.target == &family.frame || entry.target == &family.layout ||
        entry.target == &family.hemisphere)
      return false;
  return true;
}

/** @brief A typed policy renders as its authored counterpart.
 * @tparam Typed Typed projection policy.
 * @tparam Kind Authored counterpart kind.
 * @param projection Shared controls; the authored side's selectors match the
 *        typed policy's fixed choices. */
template <template <typename> class Typed, Pullback::ProjectionKind Kind>
inline void
verify_typed_projection(const Pullback::AtlasProjectionParams &projection) {
  using TypedFX = ProjectionProbe<Typed>;
  using AuthoredFX = ProjectionProbe<Authored<Kind>::template Policy>;
  static_assert(TypedFX::Metadata::PROJECTION == Kind);
  static_assert(!TypedFX::Metadata::PROJECTION_TOPOLOGY);
  HS_EXPECT_TRUE(projection_selectors_unregistered<TypedFX>());
  const auto typed = render_projection_probe<TypedFX>(projection);
  const auto authored = render_projection_probe<AuthoredFX>(projection);
  HS_EXPECT_GT(count_lit(typed), size_t{0});
  HS_EXPECT_TRUE(typed == authored);
  auto flipped = projection;
  flipped.layout = projection.layout == 0 ? 1 : 0;
  flipped.hemisphere = projection.hemisphere == 0 ? 1 : 0;
  HS_EXPECT_TRUE(typed == render_projection_probe<TypedFX>(flipped));
}

/** @brief Every typed projection policy composes and renders as its authored
 *  kind. */
inline void test_typed_projection_policies_compose() {
  using Kind = Pullback::ProjectionKind;
  namespace Typed = Pullback::Projection;
  using Pullback::ComposedDetail::ProjectionKindOf;
  static_assert(
      ProjectionKindOf<Typed::Tetrahedral<void>>::VALUE == Kind::TETRAHEDRAL &&
      ProjectionKindOf<Typed::Cubic<void>>::VALUE == Kind::CUBIC &&
      ProjectionKindOf<Typed::Octahedral<void>>::VALUE == Kind::OCTAHEDRAL &&
      ProjectionKindOf<Typed::Icosahedral<void>>::VALUE == Kind::ICOSAHEDRAL);
  Pullback::AtlasProjectionParams projection;
  projection.singularity_fade = 2.7f;
  projection.central_meridian = 0.41f;
  projection.coordinate_scale = 1.3f;
  projection.layout_scroll = -0.37f;
  projection.standard_parallel = 0.63f;
  projection.area_correction = 0.58f;

  auto bonne = projection;
  bonne.hemisphere = 1;
  verify_typed_projection<TypedBonneSouth, Kind::BONNE>(bonne);

  auto vertical = projection;
  vertical.layout = static_cast<uint8_t>(projections::PeirceLayout::VERTICAL);
  verify_typed_projection<TypedPeirceVertical, Kind::PEIRCE>(vertical);

  auto square = projection;
  square.layout = static_cast<uint8_t>(projections::PeirceLayout::SQUARE);
  verify_typed_projection<TypedPeirceSquare, Kind::PEIRCE>(square);
  square.central_meridian = 0.0f;
  verify_typed_projection<TypedPeirceFast, Kind::PEIRCE_SQUARE_FAST>(square);
  HS_EXPECT_TRUE(
      render_projection_probe<ProjectionProbe<TypedPeirceSquare>>(square) ==
      render_projection_probe<ProjectionProbe<TypedPeirceFast>>(square));

  auto airocean = projection;
  airocean.layout = 0;
  verify_typed_projection<TypedAirocean, Kind::AIROCEAN>(airocean);

  auto cube = projection;
  cube.layout = 0;
  verify_typed_projection<TypedCubeNet, Kind::CUBED_SPHERE>(cube);
  cube.layout = 1;
  verify_typed_projection<TypedCubeFolded, Kind::CUBED_SPHERE>(cube);

  auto gnomonic = projection;
  gnomonic.hemisphere =
      static_cast<uint8_t>(Typed::GnomonicHemisphere::MIRRORED);
  verify_typed_projection<TypedGnomonicMirrored, Kind::GNOMONIC>(gnomonic);

  verify_typed_projection<TypedDodecahedral, Kind::DODECAHEDRAL>(projection);
}

} // namespace hs_test::composed_effect_tests
