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
  const auto &projection_params =
      ComposedFrameWhiteBox::params(effect).template get<"projection">();
  for (const auto &entry : effect.getParameters())
    HS_EXPECT_TRUE(entry.target != &projection_params.frame);
  auto params = ComposedFrameWhiteBox::params(effect);
  params.template get<"projection">() = projection;
  ComposedFrameWhiteBox::set_params(effect, params);
  for (int frame = 0; frame < 3; ++frame) {
    draw_pinned_frame(effect, frame);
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

/** @brief Whether a probe registers the layout scroll slider.
 * @tparam FX Probe type.
 * @return True when a parameter targets the layout scroll. */
template <typename FX> inline bool layout_scroll_registered() {
  reset_globals();
  FX effect;
  effect.init();
  const auto &family =
      ComposedFrameWhiteBox::params(effect).template get<"projection">();
  for (const auto &entry : effect.getParameters())
    if (entry.target == &family.layout_scroll)
      return true;
  return false;
}

/** @brief A typed policy renders as its authored counterpart.
 * @tparam Typed Typed projection policy.
 * @tparam Kind Authored counterpart kind.
 * @param projection Shared controls; the authored side's selectors match the
 *        typed policy's fixed choices. */
template <template <typename> class Typed, Pullback::ProjectionKind Kind>
inline void
verify_typed_projection(const Pullback::AtlasProjectionParams &projection) {
  HS_CONTEXT("projection kind / layout", static_cast<int>(Kind),
             int(projection.layout));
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

/** @brief Projection with two selectable envelopes and optional fixed coverage.
 * @tparam Kind Authored projection.
 * @tparam Fixed Whether coverage requires edge distances. */
template <Pullback::ProjectionKind Kind, bool Fixed>
struct EdgeAdmissionSpec : Pullback::Spec {
  static constexpr auto PROJECTION_MOTION = Pullback::ProjectionMotion::STATIC;
  /** @brief Bound stages. @tparam B Pipeline binding. */
  template <typename B>
  using Pipeline = Pullback::Pipeline<
      B,
      Pullback::Stage::Project<
          Pullback::AuthoredProjection<Kind, AtlasProvider<B>>>,
      Pullback::Stage::Warp<typename Pullback::WarpPolicyFor<
          Pullback::Warp::AuthoredWaveShearParams, B, "shear", false>::Type>,
      Pullback::Stage::Warp<typename Pullback::WarpPolicyFor<
          Pullback::Warp::AuthoredVectorNoiseParams, B, "vector", false>::Type>,
      Pullback::Stage::Sample<
          typename Pullback::SourcePolicyFor<Pullback::GridSourceParams,
                                             B>::Type,
          Pullback::Weight::Projection,
          std::conditional_t<Fixed,
                             typename Pullback::CoveragePolicyFor<
                                 Pullback::ProjectionCoverageMode::EDGE_FADE, B,
                                 Pullback::EdgeValueParams, "edge">::Type,
                             Pullback::ProjectionCoverage::None>>,
      Pullback::Stage::Colorize<
          Pullback::Color::GeneratedPalette<Pullback::ColorProvider<
              B, Pullback::Color::BrightnessEnvelope::NONE>>>>;
};

/** @brief Composed edge admission fixture.
 * @tparam Spec Authored pipeline. */
template <typename Spec>
struct EdgeAdmissionProbe
    : Pullback::ComposedEffect<SMALL_W, SMALL_H, EdgeAdmissionProbe<Spec>,
                               Spec> {
  /// Storage for the pipeline controls.
  using Params = Pullback::ParamsFor<Spec>;
  /// Preset used to exercise edge admission.
  static constexpr std::array<std::string_view, 1> PRESET_IDS{"edge"};
  /// Preset schema version.
  static constexpr uint32_t PARAMETER_SCHEMA_VERSION = 1;
  /// Hold between presets.
  static constexpr uint16_t PRESET_DWELL_FRAMES = 600;
  /** @brief Unfolded controls. @return Initial parameter block. */
  static constexpr Params initial_params() {
    Params params{};
    params.template get<"projection">().layout = 0;
    return params;
  }
  /** @brief Probe hooks. @return Initial controls binding. */
  static consteval auto choreography_hooks() {
    return Pullback::ComposedEffect<SMALL_W, SMALL_H, EdgeAdmissionProbe,
                                    Spec>::choreography_hooks()
        .template extend<
            EdgeAdmissionProbe,
            Control::HookBinding<Control::ChoreographyHook::INITIAL_PARAMS,
                                 &EdgeAdmissionProbe::initial_params>>();
  }
};

/** @brief An edge consumer and a folded projection cannot coexist.
 * @tparam Kind Authored projection.
 * @tparam Fixed Whether the grid has fixed edge coverage. */
template <Pullback::ProjectionKind Kind, bool Fixed = false>
inline void check_edge_admission() {
  HS_CONTEXT("projection kind / fixed edge", static_cast<int>(Kind),
             int(Fixed));
  using FX = EdgeAdmissionProbe<EdgeAdmissionSpec<Kind, Fixed>>;
  reset_globals();
  FX effect;
  effect.init();
  const auto &params = ComposedFrameWhiteBox::params(effect);
  const auto &layout = params.template get<"projection">().layout;
  const auto write = [&](const uint8_t &control, uint8_t value,
                         ParamSetResult expected) {
    const auto before = control;
    for (const auto &entry : effect.getParameters())
      if (entry.target == &control) {
        HS_EXPECT_EQ(effect.updateParameter(entry.name, value), expected);
        HS_EXPECT_EQ(control,
                     expected == ParamSetResult::APPLIED ? value : before);
        return;
      }
    HS_EXPECT_TRUE(false);
  };
  constexpr auto FADE =
      static_cast<uint8_t>(Pullback::Warp::Envelope::EDGE_FADE);
  HS_EXPECT_TRUE(FX::valid_params(params));
  if constexpr (Fixed) {
    write(layout, 1, ParamSetResult::INADMISSIBLE);
    auto folded = params;
    folded.template get<"projection">().layout = 1;
    HS_EXPECT_FALSE(FX::valid_params(folded));
  } else {
    for (const auto *envelope : {&params.template get<"shear">().envelope,
                                 &params.template get<"vector">().envelope}) {
      if constexpr (Kind == Pullback::ProjectionKind::CUBED_SPHERE) {
        write(*envelope, FADE, ParamSetResult::APPLIED);
        HS_EXPECT_TRUE(FX::valid_params(params));
        write(layout, 1, ParamSetResult::INADMISSIBLE);
        write(*envelope, 0, ParamSetResult::APPLIED);
        write(layout, 1, ParamSetResult::APPLIED);
      }
      write(*envelope, FADE, ParamSetResult::INADMISSIBLE);
      auto invalid = params;
      if (envelope == &params.template get<"shear">().envelope)
        invalid.template get<"shear">().envelope = FADE;
      else
        invalid.template get<"vector">().envelope = FADE;
      HS_EXPECT_FALSE(FX::valid_params(invalid));
      if constexpr (Kind == Pullback::ProjectionKind::CUBED_SPHERE)
        write(layout, 0, ParamSetResult::APPLIED);
    }
  }
}

/** @brief Authored projections register the selectors used by their kind.
 * @tparam Kind Authored projection. */
template <Pullback::ProjectionKind Kind>
inline void check_projection_selectors() {
  HS_CONTEXT("projection kind", static_cast<int>(Kind));
  reset_globals();
  ProjectionProbe<Authored<Kind>::template Policy> effect;
  effect.init();
  check_resource_slider_registration(effect);
}

/** @brief Projection policies expose the expected controls and match authored renders. */
inline void test_typed_projection_policies_compose() {
  using Kind = Pullback::ProjectionKind;
  check_projection_selectors<Kind::PEIRCE>();
  check_projection_selectors<Kind::AIROCEAN>();
  check_projection_selectors<Kind::CUBED_SPHERE>();
  check_projection_selectors<Kind::GNOMONIC>();
  check_projection_selectors<Kind::GNOMONIC_FOLDED>();
  check_projection_selectors<Kind::BONNE>();
  check_projection_selectors<Kind::CUBIC>();
  check_edge_admission<Kind::FOLDED_SINUSOIDAL>();
  check_edge_admission<Kind::CUBED_SPHERE>();
  check_edge_admission<Kind::CUBED_SPHERE, true>();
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
  HS_EXPECT_TRUE(
      layout_scroll_registered<ProjectionProbe<TypedPeirceVertical>>());

  auto square = projection;
  square.layout = static_cast<uint8_t>(projections::PeirceLayout::SQUARE);
  verify_typed_projection<TypedPeirceSquare, Kind::PEIRCE>(square);
  HS_EXPECT_FALSE(
      layout_scroll_registered<ProjectionProbe<TypedPeirceSquare>>());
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
