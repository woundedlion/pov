/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file authored_policies.h
 * @brief Authored displacement, projection and modulation bindings. */

#include "tests/composed_effect/context.h"
#include "tests/composed_frame_fixture.h"

#include <array>
#include <string>
#include <tuple>

namespace hs_test::composed_effect_tests {

/** @brief Parameter interpolation preserves both alias directions and recipe topology. */
inline void test_authored_interpolation_destination_aliases() {
  using namespace Pullback;
  using Mod = Modulation::Params<Pattern::SourceKind::NOISE,
                                 Pattern::Evaluation::BAKED_CUBE, true>;
  using Params = ComposedDetail::ParameterSet<ComposedDetail::ResourceList<
      ParameterResource<"a", Mod, ResourceKind::MODULATION>,
      ParameterResource<"b", Mod, ResourceKind::MODULATION>,
      ParameterResource<"surface", Surface::PotentialParams,
                        ResourceKind::SURFACE>>>;
  Params from{}, to{};
  from.template get<"a">().modulation.noise.scale = 1.0f;
  to.template get<"a">().modulation.noise.scale = 16.0f;
  from.template get<"a">().modulation.mechanic.amount = 0.0f;
  to.template get<"a">().modulation.mechanic.amount = 2.0f;
  to.template get<"b">().modulation.source = Pattern::SourceKind::DISPLACEMENT;
  to.template get<"b">().modulation.evaluation = Pattern::Evaluation::DIRECT;
  from.template get<"surface">().orientation_azimuth = 3.0f;
  to.template get<"surface">().orientation_azimuth = -3.0f;
  from.template get<"surface">().terms[0].amplitude = 0.25f;
  to.template get<"surface">().terms[0].amplitude = 0.75f;
  for (const float progress : {0.0f, 0.5f, 1.0f}) {
    for (const int alias : {0, 1, 2}) {
      Params a = from, b = to, destination{};
      Params &out = alias == 1 ? a : alias == 2 ? b : destination;
      interpolate_into(out, a, b, progress);
      const float SCALES[] = {1.0f, 4.0f, 16.0f};
      HS_EXPECT_NEAR(out.template get<"a">().modulation.noise.scale,
                     SCALES[static_cast<int>(progress * 2)], 1e-6f);
      HS_EXPECT_NEAR(out.template get<"a">().modulation.mechanic.amount,
                     2.0f * progress, 0.0f);
      HS_EXPECT_EQ(out.template get<"b">().modulation.source,
                   Pattern::SourceKind::DISPLACEMENT);
      HS_EXPECT_EQ(out.template get<"b">().modulation.evaluation,
                   Pattern::Evaluation::DIRECT);
      const float azimuth = progress == 0.0f   ? 3.0f
                            : progress == 1.0f ? -3.0f
                                               : math::PI_F;
      HS_EXPECT_NEAR(
          remainderf(out.template get<"surface">().orientation_azimuth -
                         azimuth,
                     math::TWO_PI_F),
          0.0f, 1e-6f);
      HS_EXPECT_NEAR(out.template get<"surface">().terms[0].amplitude,
                     progress < 1.0f ? 0.25f : 0.75f, 0.0f);
    }
  }
}

/** @brief Frame state containing an authored surface resource.
 * @tparam Family Authored parameter family.
 */
template <typename Family>
using AuthoredSurfaceFrame =
    typename StageFrame<Family, Pullback::ResourceKind::SURFACE,
                        "surface">::Frame;

/** @brief Animated surface provider bound to the authored frame.
 * @tparam Family Authored parameter family.
 */
template <typename Family>
using AuthoredSurfaceProvider =
    Pullback::SurfaceProvider<Pullback::Binding<AuthoredSurfaceFrame<Family>>,
                              Family, true>;

/** @brief Compares each component and the path length of two surface steps.
 * @param actual Evaluated step.
 * @param expected Reference step. */
inline void expect_tangent_step_near(const Pullback::SurfaceResult &actual,
                                     const Pullback::SurfaceResult &expected) {
  HS_EXPECT_VEC(actual.sphere, expected.sphere, 1e-6f);
  HS_EXPECT_NEAR(actual.path_length, expected.path_length, 1e-6f);
}

/** @brief Composed tangent policies retain authored phase and integration settings. */
inline void test_authored_tangent_bindings_match_operators() {
  using namespace Pullback;
  using namespace Surface;
  const auto input = math::Vector(0.31f, 0.57f, -0.76f).normalized();
  for (uint8_t integrator = 0;
       integrator < std::size(Pullback::Surface::AUTHORED_INTEGRATOR_IDS);
       ++integrator) {
    for (float phase : {-2.3f, 0.0f, 1.7f}) {
      AuthoredSurfaceFrame<RossbyHaurwitzParams> frame{};
      auto &params = frame.params.template get<"surface">();
      params = {.strength = -0.17f,
                .omega = 0.3f,
                .wave = 0.7f,
                .order = 4,
                .drift = 0.03f,
                .integrator = integrator};
      frame.resources.template get<"surface">().phase = phase;
      using Policy =
          RossbyHaurwitz<AuthoredSurfaceProvider<RossbyHaurwitzParams>>;
      const auto actual = Policy::apply(input, frame, Policy::prepare(frame));
      Interp::Op::RossbyHaurwitzParams reference;
      reference.strength = params.strength;
      reference.omega = params.omega;
      reference.wave = params.wave;
      reference.order = params.order;
      const auto expected = Interp::Op::DisplaceRossbyHaurwitz::step(
          input, Interp::Op::DisplaceRossbyHaurwitz::field(reference, phase),
          reference.strength, integrator);
      expect_tangent_step_near(actual, expected);

      for (uint8_t symmetry = 0;
           symmetry < std::size(Pullback::Surface::AUTHORED_SYMMETRY_IDS);
           ++symmetry)
        for (uint8_t kind = 0;
             kind < std::size(Pullback::Surface::AUTHORED_FIELD_KIND_IDS);
             ++kind) {
          AuthoredSurfaceFrame<SymmetricParams> symmetric{};
          auto &controls = symmetric.params.template get<"surface">();
          controls = {.strength = 0.23f,
                      .speed = -0.02f,
                      .integrator = integrator,
                      .symmetry = symmetry,
                      .kind = kind};
          symmetric.resources.template get<"surface">().phase = phase;
          using Symmetry = Symmetric<AuthoredSurfaceProvider<SymmetricParams>>;
          const auto output =
              Symmetry::apply(input, symmetric, Symmetry::prepare(symmetric));
          Interp::Op::SymmetricDisplaceParams baseline;
          baseline.symmetry = symmetry;
          baseline.kind = kind;
          const auto reference_value = Interp::Op::DisplaceSymmetric::step(
              input, Interp::Op::DisplaceSymmetric::field(baseline, phase),
              0.23f, integrator);
          expect_tangent_step_near(output, reference_value);
        }
    }
  }
  AuthoredSurfaceFrame<PotentialParams> potential{};
  auto &params = potential.params.template get<"surface">();
  params.orientation_azimuth = 0.47f;
  params.orientation_polar = 1.24f;
  params.terms[0] = {0, 1, 3, 2, 0.8f, -0.3f};
  params.terms[1] = {2, 0, 1, 0, -0.2f, 0};
  potential.resources.template get<"surface">().phase = -0.73f;
  using Policy = Potential<AuthoredSurfaceProvider<PotentialParams>>;
  Interp::Op::PotentialDisplaceParams reference;
  reference.orientation_azimuth = params.orientation_azimuth;
  reference.orientation_polar = params.orientation_polar;
  for (size_t i = 0; i < params.terms.size(); ++i) {
    const auto &term = params.terms[i];
    reference.terms[i] = {term.type, term.kind,      term.l,
                          term.m,    term.amplitude, term.phase};
  }
  const auto actual =
      Policy::apply(input, potential, Policy::prepare(potential));
  const auto expected = Interp::Op::DisplacePotential::step(
      input, Interp::Op::DisplacePotential::field(reference, -0.73f),
      params.strength, 0);
  expect_tangent_step_near(actual, expected);
}

/** @brief Tangent fields interpolate drift across the radian wrap seam. */
inline void test_authored_tangent_interval_uses_radians() {
  using Frame = AuthoredSurfaceFrame<Pullback::SymmetricParams>;
  Frame from{}, to{};
  from.resources.template get<"surface">().phase = math::TWO_PI_F - 0.04f;
  to.resources.template get<"surface">().phase = 0.06f;
  const Pullback::FrameInterval<Frame> interval(from, to);
  const auto middle = interval.at(0.5f);
  HS_EXPECT_NEAR(middle.resources.template get<"surface">().phase,
                 math::TWO_PI_F + 0.01f, 1e-6f);
}

/** @brief Chained polynomial displacements preserve approximate lens norms. */
inline void test_authored_tangent_fields_after_twist() {
  using namespace Pullback::Surface;
  const auto rossby = rossby_haurwitz_field(1.3882353f, 4.0f, 3, 0.0f);
  const auto symmetric = symmetric_field(3, 1, 0.0f);
  float worst_norm_error = 0.0f;
  float worst_tangent_residual = 0.0f;
  for (uint8_t integrator = 0;
       integrator < std::size(Pullback::Surface::AUTHORED_INTEGRATOR_IDS);
       ++integrator)
    for (int latitude = 1; latitude < 64; ++latitude)
      for (int longitude = 0; longitude < 128; ++longitude) {
        const float polar = latitude * math::PI_F / 64;
        const float azimuth = longitude * math::TWO_PI_F / 128;
        const math::Vector input(sinf(polar) * cosf(azimuth), cosf(polar),
                                 sinf(polar) * sinf(azimuth));
        const auto lensed = lenses::twist_lens(input, -10.259509f, 0.999f);
        const auto first =
            step_tangent_field(lensed, rossby, 0.09239978f, integrator, true);
        const auto second = step_tangent_field(first.sphere, symmetric,
                                               -1.0657501f, integrator, true);
        worst_norm_error =
            fold_worst(worst_norm_error,
                       fabsf(math::dot(second.sphere, second.sphere) - 1));
        worst_tangent_residual = fold_worst(
            worst_tangent_residual,
            fabsf(math::dot(first.sphere, symmetric.velocity(first.sphere))));
        HS_EXPECT_TRUE(std::isfinite(second.path_length));
      }
  HS_EXPECT_LT(worst_norm_error, Pullback::DIRECTION_NORM_SQUARED_TOLERANCE);
  HS_EXPECT_LT(worst_tangent_residual, 1e-6f);
}

/** @brief Potential interpolation keeps signed angles and snaps harmonic topology. */
inline void test_authored_potential_interpolation_and_admission() {
  Pullback::PotentialParams from, to;
  from.orientation_azimuth = 3.0f;
  to.orientation_azimuth = -3.0f;
  from.terms[0].phase = 3.0f;
  to.terms[0].phase = -3.0f;
  from.terms[0].amplitude = 0.4f;
  to.terms[0].amplitude = 0.9f;
  const auto middle = Pullback::interpolate(from, to, 0.5f);
  HS_EXPECT_TRUE(Pullback::valid(middle));
  HS_EXPECT_NEAR(fabsf(middle.orientation_azimuth), math::PI_F, 1e-6f);
  HS_EXPECT_NEAR(fabsf(middle.terms[0].phase), math::PI_F, 1e-6f);
  HS_EXPECT_EQ(middle.terms[0].amplitude, 0.4f);
  to.terms[0].m = 2;
  HS_EXPECT_FALSE(Pullback::valid(to));
  to.terms[0].l = 3;
  HS_EXPECT_TRUE(Pullback::valid(to));
  HS_EXPECT_EQ(Pullback::interpolate(from, to, 0.5f).terms[0].m, uint8_t(0));
  HS_EXPECT_EQ(Pullback::interpolate(from, to, 1.0f).terms[0].m, uint8_t(2));
}

/** @brief Refused families name their own family's warning. */
inline void test_family_refusal_warnings() {
  using namespace Pullback;
  HS_EXPECT_TRUE(refusal(ColorParams{}) == nullptr);
  ColorParams color;
  color.palette_mapping = static_cast<Color::PaletteMapping>(9);
  HS_EXPECT_STREQ(refusal(color), "invalid color configuration");
  Color::AuthoredColorParams authored;
  HS_EXPECT_TRUE(refusal(authored) == nullptr);
  authored.palette_mode = 7;
  HS_EXPECT_STREQ(refusal(authored), "invalid color configuration");
  Modulation::Params<Pattern::SourceKind::NOISE, Pattern::Evaluation::DIRECT>
      modulation;
  HS_EXPECT_TRUE(refusal(modulation) == nullptr);
  modulation.modulation.version = 0xff;
  HS_EXPECT_STREQ(refusal(modulation), Modulation::INVALID_CONFIGURATION);
  Lens::MobiusGeneratorParams mobius;
  HS_EXPECT_TRUE(refusal(mobius) == nullptr);
  mobius.spin_x = 100.0f;
  HS_EXPECT_STREQ(refusal(mobius), Lens::MobiusGeneratorParams::RANGE_WARNING);
  Lens::GlitchParams glitch;
  glitch.polar_multiplier = 100.0f;
  HS_EXPECT_STREQ(refusal(glitch), Lens::GlitchParams::RANGE_WARNING);
  Lens::KaleidoscopeParams kaleidoscope;
  HS_EXPECT_TRUE(refusal(kaleidoscope) == nullptr);
  kaleidoscope.symmetry = 50;
  HS_EXPECT_STREQ(refusal(kaleidoscope),
                  Lens::KaleidoscopeParams::RANGE_WARNING);
  PotentialParams potential;
  HS_EXPECT_TRUE(refusal(potential) == nullptr);
  potential.terms[0].m = 2;
  HS_EXPECT_STREQ(refusal(potential), Surface::FIELD_RANGE_WARNING);
  SurfaceNoiseParams noise;
  noise.strength = 1.0f;
  HS_EXPECT_STREQ(refusal(noise), Surface::FIELD_RANGE_WARNING);
}

/** @brief Authored noise policies honor every basis, stepper and limit. */
inline void test_authored_surface_noise_topology() {
  using namespace Pullback;
  FastNoiseLite noise;
  init_effect_noise(noise, 137);
  const auto input = math::Vector(-0.37f, 0.58f, 0.72f).normalized();
  for (uint8_t basis = 0; basis < std::size(math::NOISE_BASIS_IDS); ++basis) {
    AuthoredSurfaceFrame<AuthoredDirectSurfaceParams> direct{};
    auto &p = direct.params.template get<"surface">();
    p.scale = 2.3f;
    p.strength = 0.11f;
    p.direction = 0.31f;
    p.basis = basis;
    auto &resource = direct.resources.template get<"surface">();
    resource.phase = 0.27f;
    resource.noise = &noise;
    using Directed = Surface::ConfiguredDirect<
        AuthoredSurfaceProvider<AuthoredDirectSurfaceParams>>;
    const auto prepared = Directed::prepare(direct);
    const auto actual = Directed::apply(input, direct, prepared);
    const auto steering = Surface::prepare_direct(resource.phase, p.direction);
    const auto expected = Surface::direct_noise(
        input, noise, static_cast<math::NoiseBasis>(basis), p.scale,
        steering.loop_offset, p.strength, steering.direction_cos,
        steering.direction_sin, true);
    expect_tangent_step_near(actual, expected);
    for (uint8_t integrator = 0;
         integrator < std::size(Pullback::Surface::AUTHORED_INTEGRATOR_IDS);
         ++integrator)
      for (uint8_t limit = 0;
           limit < std::size(Pullback::Surface::AUTHORED_LIMIT_IDS); ++limit) {
        AuthoredSurfaceFrame<AuthoredSurfaceNoiseParams> curl{};
        auto &params = curl.params.template get<"surface">();
        params.scale = 2.1f;
        params.strength = -0.19f;
        params.basis = basis;
        params.integrator = integrator;
        params.limit = limit;
        auto &curl_resource = curl.resources.template get<"surface">();
        curl_resource.phase = 0.27f;
        curl_resource.noise = &noise;
        using Curled = Surface::ConfiguredCurl<
            AuthoredSurfaceProvider<AuthoredSurfaceNoiseParams>>;
        const auto prepare = Curled::prepare(curl);
        const auto output = Curled::apply(input, curl, prepare);
        const auto reference = Surface::curl_noise(
            input, noise, static_cast<math::NoiseBasis>(basis),
            static_cast<Surface::Integrator>(integrator),
            static_cast<math::TangentLimit>(limit), params.scale,
            Surface::prepare(curl_resource.phase).loop_offset, params.strength,
            true);
        expect_tangent_step_near(output, reference);
      }
  }
}

/** @brief Flexible modulation preserves spatial storage across source changes. */
inline void test_authored_dynamic_modulation_storage() {
  using namespace Pullback;
  using Family = Modulation::Params<Pattern::SourceKind::NOISE,
                                    Pattern::Evaluation::BAKED_CUBE, true>;
  using Resource = ParameterResource<"layer", Family, ResourceKind::MODULATION>;
  ComposedDetail::ResourceNoise<Resource> storage;
  Family params;
  params.modulation.source = Pattern::SourceKind::DISPLACEMENT;
  params.modulation.evaluation = Pattern::Evaluation::DIRECT;
  HS_EXPECT_TRUE(valid(params));
  const auto &displacement =
      storage.modulation_resources.prepare(params.modulation, {});
  HS_EXPECT_FALSE(displacement.cube.active);
  params.modulation.source = Pattern::SourceKind::NOISE;
  params.modulation.evaluation = Pattern::Evaluation::BAKED_CUBE;
  HS_EXPECT_TRUE(valid(params));
  const auto &noise =
      storage.modulation_resources.prepare(params.modulation, {});
  HS_EXPECT_TRUE(noise.cube.active);
  HS_EXPECT_TRUE(noise.evaluate != nullptr);
  params.modulation.noise.scale = -1.0f;
  HS_EXPECT_FALSE(valid(params));
  using Minimal = Modulation::Params<Pattern::SourceKind::DISPLACEMENT,
                                     Pattern::Evaluation::DIRECT, true>;
  using MinimalResource =
      ParameterResource<"minimal", Minimal, ResourceKind::MODULATION>;
  ComposedDetail::ResourceNoise<MinimalResource> flexible;
  ComposedDetail::ResourceModulationHistory<MinimalResource> retained;
  Minimal switches;
  HS_EXPECT_TRUE(valid(switches));
  switches.modulation.source = Pattern::SourceKind::NOISE;
  switches.modulation.evaluation = Pattern::Evaluation::BAKED_CUBE;
  HS_EXPECT_TRUE(valid(switches));
  const auto &baked =
      flexible.modulation_resources.prepare(switches.modulation, {});
  HS_EXPECT_TRUE(baked.cube.active);
  const auto *copy =
      Modulation::retain(&baked, retained.modulation, retained.table);
  HS_EXPECT_TRUE(copy->cube.data == retained.table.data());
  HS_EXPECT_TRUE(copy->cube.data != baked.cube.data);
  HS_EXPECT_EQ(retained.table.size(), size_t(Pattern::SphereLutView::SIZE));
}

/** @brief Compares an authored projection with its catalog operator.
 * @tparam Operator Catalog projection operator.
 * @tparam Kind Projection kind represented by the authored policy.
 */
template <Pullback::ProjectionKind Kind, typename Operator>
inline void verify_authored_projection() {
  HS_CONTEXT(Operator::ID);
  HS_CONTEXT("kind", static_cast<int>(Kind));
  using namespace Pullback;
  using Fixture =
      StageFrame<AtlasProjectionParams, ResourceKind::PROJECTION, "projection">;
  using Frame = typename Fixture::Frame;
  using Provider =
      ProjectionProvider<typename Fixture::Binding, AtlasProjectionParams>;
  using Policy = AuthoredProjection<Kind, Provider>;
  Frame frame{};
  auto &params = frame.params.template get<"projection">();
  typename Operator::Params chain;
  params.singularity_fade = chain.singularity_fade = 2.7f;
  if constexpr (requires { chain.central_meridian; })
    params.central_meridian = chain.central_meridian = 0.41f;
  if constexpr (requires { chain.coordinate_scale; })
    params.coordinate_scale = chain.coordinate_scale = 1.7f;
  if constexpr (requires { chain.layout_scroll; })
    params.layout_scroll = chain.layout_scroll = -0.37f;
  if constexpr (requires { chain.standard_parallel; })
    params.standard_parallel = chain.standard_parallel = 0.63f;
  if constexpr (requires { chain.area_correction; })
    params.area_correction = chain.area_correction = 0.58f;
  params.frame = chain.frame = 0;
  if constexpr (Kind == ProjectionKind::BONNE) {
    params.hemisphere = 2;
    HS_EXPECT_FALSE(valid_projection_topology(Kind, params));
  }
  if constexpr (Kind == ProjectionKind::AIROCEAN ||
                Kind == ProjectionKind::CUBED_SPHERE) {
    params.layout = 2;
    HS_EXPECT_FALSE(valid_projection_topology(Kind, params));
  }
  const int LAYOUTS =
      Kind == ProjectionKind::PEIRCE ? 4
      : Kind == ProjectionKind::AIROCEAN || Kind == ProjectionKind::CUBED_SPHERE
          ? 2
          : 1;
  const int HEMISPHERES = Kind == ProjectionKind::GNOMONIC ||
                                  Kind == ProjectionKind::GNOMONIC_FOLDED
                              ? 4
                          : Kind == ProjectionKind::BONNE ? 2
                                                          : 1;
  for (int layout = 0; layout < LAYOUTS; ++layout)
    for (int hemisphere = 0; hemisphere < HEMISPHERES; ++hemisphere) {
      HS_CONTEXT("layout, hemisphere", layout, hemisphere);
      params.layout = static_cast<uint8_t>(layout);
      params.hemisphere = static_cast<uint8_t>(hemisphere);
      HS_EXPECT_TRUE(valid_projection_topology(Kind, params));
      if constexpr (requires { chain.layout; })
        chain.layout = params.layout;
      if constexpr (requires { chain.hemisphere; })
        chain.hemisphere = params.hemisphere;
      const auto prepared = Policy::prepare(frame);
      const auto reference = Operator::prepare({}, chain, {});
      for (const auto &view :
           {math::Vector(0.31f, 0.57f, -0.76f).normalized(),
            math::Vector(-0.58f, -0.69f, 0.42f).normalized()}) {
        const auto actual = Policy::project(view, frame, prepared);
        const auto expected = [&] {
          if constexpr (requires { Operator::project(view, chain, reference); })
            return Operator::project(view, chain, reference);
          else
            return Operator::project(view, chain);
        }();
        HS_EXPECT_NEAR(actual.coords.re, expected.coords.re, 1e-6f);
        HS_EXPECT_NEAR(actual.coords.im, expected.coords.im, 1e-6f);
        HS_EXPECT_NEAR(actual.provenance.value_weight,
                       expected.provenance.value_weight, 1e-6f);
        HS_EXPECT_NEAR(actual.provenance.fade_edge_distance,
                       expected.provenance.fade_edge_distance, 1e-6f);
        HS_EXPECT_EQ(actual.provenance.domain_coverage,
                     expected.provenance.domain_coverage);
        HS_EXPECT_EQ(actual.provenance.region_id,
                     expected.provenance.region_id);
        HS_EXPECT_EQ(actual.provenance.component_id,
                     expected.provenance.component_id);
        HS_EXPECT_EQ(actual.provenance.boundary_flags,
                     expected.provenance.boundary_flags);
      }
    }
}

/** @brief Authored projection families preserve every catalog projection layout. */
inline void test_authored_projection_bindings_match_operators() {
  using namespace Pullback;
  using namespace Interp::Op;
  verify_authored_projection<ProjectionKind::STEREOGRAPHIC,
                             ProjectStereographic>();
  verify_authored_projection<ProjectionKind::FOLDED_SINUSOIDAL,
                             ProjectFoldedSinusoidal>();
  verify_authored_projection<ProjectionKind::EQUIRECTANGULAR,
                             ProjectEquirectangular>();
  verify_authored_projection<ProjectionKind::GNOMONIC_FOLDED,
                             ProjectGnomonic>();
  verify_authored_projection<ProjectionKind::GNOMONIC, ProjectGnomonic>();
  verify_authored_projection<ProjectionKind::PEIRCE, ProjectPeirceV3>();
  verify_authored_projection<ProjectionKind::PEIRCE_SQUARE_FAST,
                             ProjectPeirceSquareFastV3>();
  verify_authored_projection<ProjectionKind::BONNE, ProjectBonneV3>();
  verify_authored_projection<ProjectionKind::AIROCEAN, ProjectAiroceanV3>();
  verify_authored_projection<ProjectionKind::TETRAHEDRAL, ProjectTetrahedral>();
  verify_authored_projection<ProjectionKind::CUBIC, ProjectCubic>();
  verify_authored_projection<ProjectionKind::CUBED_SPHERE,
                             ProjectCubedSphere>();
  verify_authored_projection<ProjectionKind::OCTAHEDRAL, ProjectOctahedral>();
  verify_authored_projection<ProjectionKind::DODECAHEDRAL,
                             ProjectDodecahedral>();
  verify_authored_projection<ProjectionKind::ICOSAHEDRAL, ProjectIcosahedral>();
}

/** @brief Dynamic modulation with a baked noise default.
 * @tparam B Pipeline binding. */
template <typename B>
using DynamicModulationProvider =
    Pullback::ModulationProvider<B, "modulation", Pattern::SourceKind::NOISE,
                                 Pattern::Evaluation::BAKED_CUBE, true, false>;

/** @brief Composed fixture with a flexible modulation recipe.
 * @tparam PathTracked Whether surface displacement tracks the sampled path.
 * @tparam Provider Modulation provider for the pipeline binding. */
template <bool PathTracked,
          template <typename> class Provider = DynamicModulationProvider>
struct FlexibleModulationSpec : Pullback::Spec {
  /// Fixed projection pose.
  static constexpr auto PROJECTION_MOTION = Pullback::ProjectionMotion::STATIC;
  /** @brief Typed stage sequence evaluated by the probe.
   * @tparam B Pipeline binding.
   */
  template <typename B>
  using Pipeline = Pullback::Pipeline<
      B, Pullback::Stage::Rotate<Pullback::OuterCameraProvider<B>>,
      Pullback::Stage::Displace<
          Pullback::Surface::PeriodicRipple<Pullback::SurfaceProvider<
              B, Pullback::PeriodicRippleParams, PathTracked>>>,
      Pullback::Stage::Project<typename Pullback::ProjectionPolicyFor<
          Pullback::ProjectionKind::STEREOGRAPHIC, B>::Type>,
      Pullback::Stage::Sample<typename Pullback::SourcePolicyFor<
          Pullback::GridSourceParams, B>::Type>,
      Pullback::Stage::Colorize<
          Pullback::Color::GeneratedPalette<Pullback::ColorProvider<
              B, Pullback::Color::BrightnessEnvelope::NONE>>>,
      Pullback::Stage::Modulate<Pullback::Color::Modulate<Provider<B>>>>;
};

/** @brief Flexible modulation in a path-tracked pipeline. */
using DynamicModulationControlsSpec = FlexibleModulationSpec<true>;

/** @brief Native controls and snapshot adoption for flexible modulation. */
struct DynamicModulationControlsProbe
    : Pullback::ComposedEffect<8, 8, DynamicModulationControlsProbe,
                               DynamicModulationControlsSpec,
                               Control::HookOwnership::INHERITED> {
  /** @brief Version of the serialized parameter schema. */
  static constexpr uint32_t PARAMETER_SCHEMA_VERSION = 1;
  /** @brief Frames spent on each preset before automatic selection. */
  static constexpr uint16_t PRESET_DWELL_FRAMES = 600;
  /** @brief Authored parameter blocks and transitions of the probe presets. */
  static constexpr auto PRESETS = [] {
    std::array<PresetEntry<Params>, 3> rows{};
    rows[0].params.template get<"modulation">().modulation.mechanic.amount =
        0.5f;
    auto &config = rows[1].params.template get<"modulation">().modulation;
    config.source = Pattern::SourceKind::DIRECTIONAL_SINE;
    config.evaluation = Pattern::Evaluation::DIRECT;
    auto &stationary = rows[2].params.template get<"modulation">().modulation;
    stationary.evaluation = Pattern::Evaluation::DIRECT;
    stationary.mechanic.kind =
        ColorModulation::Mechanic::POSITIVE_LIGHTNESS_LIFT;
    stationary.noise.scale = 1.01f;
    return rows;
  }();
  /** @brief Live recipe controls.
   * @return Mutable canonical configuration. */
  auto &configuration() {
    return params.template get<"modulation">().modulation;
  }
};

/** @brief Dynamic modulation registers canonical controls and refreshes admission. */
inline void test_authored_dynamic_modulation_controls() {
  using namespace Pullback;
  hs_test::reset_globals();
  DynamicModulationControlsProbe effect;
  effect.init();
  HS_EXPECT_TRUE(ComposedFrameWhiteBox::current_frame(effect).palette !=
                 nullptr);
  HS_EXPECT_TRUE(effect.selectPreset(2));
  auto frame = effect.frame_for_test();
  const auto *endpoint =
      frame.resources.template get<"modulation">().modulation;
  HS_EXPECT_TRUE(endpoint && endpoint->immutable_table &&
                 endpoint->immutable_table->sample_tap);
  if (!endpoint || !endpoint->immutable_table ||
      !endpoint->immutable_table->sample_tap)
    return;
  FrameIntervalState<DynamicModulationControlsProbe::Params> interval{};
  interval.params = frame.params;
  interval.resources = frame.resources;
  using Phase = ModulationProvider<Binding<decltype(interval)>, "modulation",
                                   Pattern::SourceKind::NOISE,
                                   Pattern::Evaluation::BAKED_CUBE, true, true>;
  interval.temporal.phase_compatible = true;
  interval.temporal.fraction = 0.35f;
  const auto phase = Phase::prepare(interval);
  HS_EXPECT_TRUE(phase.ready && !phase.noise);
  if (!phase.ready || phase.noise)
    return;
  FieldSample field;
  field.sphere = math::Vector(0.3f, 0.8f, -0.6f);
  PhaseScratch scratch;
  HS_EXPECT_EQ(Color::sample_phase_scalar(field, phase, scratch),
               Pattern::bounded_scalar(endpoint->immutable_table->sample_tap(
                   *endpoint, Pattern::prepare_sphere_lut_sample_unchecked(
                                  field.sphere))));
  HS_EXPECT_TRUE(scratch.cube_tap_ready);
  Modulation::Prepared untapped = *endpoint;
  const Modulation::ImmutableTable no_tap{untapped.evaluate, nullptr};
  untapped.immutable_table = &no_tap;
  auto &resource = interval.resources.template get<"modulation">();
  resource.previous_modulation = resource.modulation = &untapped;
  HS_EXPECT_FALSE(Phase::prepare(interval).ready);
  Modulation::Prepared different_clock = *endpoint;
  different_clock.state.phase.phase_turns = 0.125f;
  resource.previous_modulation = &different_clock;
  resource.modulation = endpoint;
  const auto continuous = Phase::prepare(interval);
  HS_EXPECT_TRUE(continuous.ready && continuous.noise != nullptr);

  HS_EXPECT_TRUE(effect.selectPreset(0));
  frame = effect.frame_for_test();
  HS_EXPECT_TRUE(frame.resources.template get<"modulation">()
                     .modulation->immutable_table == nullptr);
  const auto readonly = [&](const char *id) {
    const auto *parameter = effect.getParameters().find(id);
    HS_EXPECT(parameter != nullptr, id);
    return parameter != nullptr && parameter->readonly;
  };
  for (size_t index = 0; index < Modulation::Controls::EXTRA_SCHEMA.size();
       ++index) {
    const auto &field = Modulation::Controls::EXTRA_SCHEMA[index];
    const auto *parameter = effect.getParameters().find(field.id);
    HS_EXPECT_TRUE(parameter != nullptr);
    if (!parameter)
      continue;
    HS_EXPECT_TRUE(parameter->target == Modulation::Controls::address(
                                            effect.configuration(), index));
    HS_EXPECT_EQ(parameter->option_count, int(field.enum_count));
    HS_EXPECT_EQ(parameter->readonly,
                 !Modulation::Controls::active(effect.configuration(), index));
    HS_EXPECT_TRUE(parameter->animated);
  }
  HS_EXPECT_EQ(effect.updateParameter("modulation-evaluation", 0),
               ParamSetResult::APPLIED);
  HS_EXPECT_EQ(effect.updateParameter("modulation-source", 1),
               ParamSetResult::APPLIED);
  HS_EXPECT_TRUE(readonly("pattern-scale"));
  HS_EXPECT_FALSE(readonly("sine-frequency"));
  HS_EXPECT_EQ(effect.updateParameter("sine-frequency", 2.3f),
               ParamSetResult::APPLIED);
  HS_EXPECT_NEAR(effect.configuration().sine.frequency, 2.3f, 1e-6f);
  HS_EXPECT_EQ(effect.updateParameter("pattern-scale", 2.3f),
               ParamSetResult::READONLY);
  HS_EXPECT_EQ(effect.updateParameter("modulation-source", 0),
               ParamSetResult::APPLIED);
  HS_EXPECT_TRUE(readonly("pattern-noise-basis"));
  HS_EXPECT_EQ(effect.updateParameter("pattern-noise-variant", 1),
               ParamSetResult::APPLIED);
  HS_EXPECT_FALSE(readonly("pattern-noise-basis"));
  HS_EXPECT_EQ(effect.updateParameter("pattern-noise-basis", 2),
               ParamSetResult::APPLIED);
  HS_EXPECT_EQ(effect.updateParameter("pattern-contrast", 0.7f),
               ParamSetResult::APPLIED);
  HS_EXPECT_NEAR(effect.configuration().noise.contrast, 0.7f, 1e-6f);
  HS_EXPECT_EQ(effect.configuration().noise.basis,
               Pattern::NoiseBasis::RIDGED3);
  HS_EXPECT_EQ(effect.updateParameter("modulation-evaluation", 1),
               ParamSetResult::APPLIED);
  HS_EXPECT_EQ(effect.updateParameter("modulation-source", 1),
               ParamSetResult::INADMISSIBLE);
  HS_EXPECT_EQ(effect.configuration().source, Pattern::SourceKind::NOISE);
  auto snapshot = effect.serialize_parameters();
  HS_EXPECT_TRUE(effect.parameter_warning("modulation-source") != nullptr);
  HS_EXPECT_TRUE(effect.selectPreset(1));
  HS_EXPECT_TRUE(effect.parameter_warning("modulation-source") == nullptr);
  auto &recipe = snapshot.params.template get<"modulation">().modulation;
  recipe.source = Pattern::SourceKind::SPHERE_INTERFERENCE;
  recipe.evaluation = Pattern::Evaluation::DIRECT;
  HS_EXPECT_TRUE(effect.restore_parameters(snapshot));
  HS_EXPECT_TRUE(readonly("pattern-scale"));
  HS_EXPECT_FALSE(readonly("interference-frequency-b"));
  HS_EXPECT_EQ(effect.updateParameter("interference-frequency-b", 4.0f),
               ParamSetResult::APPLIED);
  HS_EXPECT_EQ(effect.configuration().interference.frequency_b, 4.0f);
  HS_EXPECT_EQ(effect.updateParameter("modulation-source", 3),
               ParamSetResult::APPLIED);
  HS_EXPECT_EQ(effect.updateParameter("grid-frequency-b", 1.9f),
               ParamSetResult::APPLIED);
  HS_EXPECT_NEAR(effect.configuration().grid.frequency_b, 1.9f, 1e-6f);
  HS_EXPECT_EQ(effect.updateParameter("modulation-amount", 0.37f),
               ParamSetResult::APPLIED);
  HS_EXPECT_NEAR(effect.configuration().mechanic.amount, 0.37f, 1e-6f);
  HS_EXPECT_TRUE(
      effect.edit_document_modulation("modulation", [](auto &config) {
        config.source = Pattern::SourceKind::DISPLACEMENT;
        return ParamSetResult::APPLIED;
      }) == ParamSetResult::APPLIED);
  HS_EXPECT_TRUE(readonly("interference-frequency-b"));
}

/** @brief Flexible modulation in a pipeline without path tracking. */
using UntrackedDynamicModulationSpec = FlexibleModulationSpec<false>;
static_assert(
    !Pullback::MetadataFor<UntrackedDynamicModulationSpec>::PATH_TRACKED);

/** @brief Composed effect with an untracked flexible modulation recipe. */
struct UntrackedDynamicModulationProbe
    : Pullback::ComposedEffect<8, 8, UntrackedDynamicModulationProbe,
                               UntrackedDynamicModulationSpec,
                               Control::HookOwnership::INHERITED> {
  /** @brief Version of the serialized parameter schema. */
  static constexpr uint32_t PARAMETER_SCHEMA_VERSION = 1;
  /** @brief Frames spent on each preset before automatic selection. */
  static constexpr uint16_t PRESET_DWELL_FRAMES = 600;
  /** @brief Live recipe controls.
   * @return Mutable canonical configuration. */
  auto &configuration() {
    return params.template get<"modulation">().modulation;
  }
};

/** @brief An untracked dynamic family admits every spatial source, baked or
 * direct, and refuses displacement. */
inline void test_untracked_dynamic_modulation_refuses_displacement() {
  using namespace Pullback;
  using FX = UntrackedDynamicModulationProbe;
  hs_test::reset_globals();
  FX effect;
  effect.init();
  auto params = effect.serialize_parameters().params;
  auto &config = params.template get<"modulation">().modulation;
  config.grid.frequency = 0.5f;
  config.grid.frequency_b = 0.5f;
  for (const auto evaluation :
       {Pattern::Evaluation::DIRECT, Pattern::Evaluation::BAKED_CUBE}) {
    HS_CONTEXT("evaluation", static_cast<int>(evaluation));
    config.evaluation = evaluation;
    for (const auto source :
         {Pattern::SourceKind::NOISE, Pattern::SourceKind::DIRECTIONAL_SINE,
          Pattern::SourceKind::SPHERE_INTERFERENCE,
          Pattern::SourceKind::SPHERE_SMOOTH_GRID}) {
      HS_CONTEXT("source", static_cast<int>(source));
      config.source = source;
      HS_EXPECT_TRUE(FX::valid_params(params));
    }
    config.source = Pattern::SourceKind::DISPLACEMENT;
    HS_EXPECT_TRUE(Pullback::valid(params));
    HS_EXPECT_FALSE(FX::valid_params(params));
  }

  HS_EXPECT_EQ(effect.updateParameter("modulation-evaluation", 0),
               ParamSetResult::APPLIED);
  HS_EXPECT_EQ(effect.updateParameter("modulation-source", 1),
               ParamSetResult::APPLIED);
  const auto *source = effect.getParameters().find("modulation-source");
  HS_EXPECT_TRUE(source != nullptr);
  if (source)
    HS_EXPECT_EQ(source->option_count, 4);
  HS_EXPECT_EQ(effect.edit_document_modulation(
                   "modulation",
                   [](auto &candidate) {
                     candidate.source = Pattern::SourceKind::DISPLACEMENT;
                     return ParamSetResult::APPLIED;
                   }),
               ParamSetResult::INADMISSIBLE);
  HS_EXPECT_EQ(effect.configuration().source,
               Pattern::SourceKind::DIRECTIONAL_SINE);
  HS_EXPECT_EQ(effect.edit_document_modulation(
                   "modulation",
                   [](auto &candidate) {
                     candidate.source = Pattern::SourceKind::SPHERE_SMOOTH_GRID;
                     return ParamSetResult::APPLIED;
                   }),
               ParamSetResult::APPLIED);
  HS_EXPECT_TRUE(effect.parameter_warning("modulation-source") == nullptr);
  HS_EXPECT_EQ(effect.edit_document_modulation(
                   "modulation",
                   [](auto &candidate) {
                     candidate.evaluation = Pattern::Evaluation::BAKED_CUBE;
                     candidate.grid.frequency = 0.5f;
                     candidate.grid.frequency_b = 0.5f;
                     return ParamSetResult::APPLIED;
                   }),
               ParamSetResult::APPLIED);
  effect.draw_frame();
}

/** @brief Baked noise or path displacement.
 * @tparam B Pipeline binding. */
template <typename B>
using BakedPathModulationProvider =
    Pullback::DirectOrDisplacementProvider<B, "modulation",
                                           Pattern::SourceKind::NOISE,
                                           Pattern::Evaluation::BAKED_CUBE>;

/** @brief Baked spatial modulation that presets switch to displacement. */
using BakedPathModulationSpec =
    FlexibleModulationSpec<true, BakedPathModulationProvider>;

/** @brief Composed effect whose presets select a baked cube or displacement. */
struct BakedPathModulationProbe
    : Pullback::ComposedEffect<8, 8, BakedPathModulationProbe,
                               BakedPathModulationSpec,
                               Control::HookOwnership::INHERITED> {
  /** @brief Version of the serialized parameter schema. */
  static constexpr uint32_t PARAMETER_SCHEMA_VERSION = 1;
  /** @brief Frames spent on each preset before automatic selection. */
  static constexpr uint16_t PRESET_DWELL_FRAMES = 600;
  /** @brief Baked noise preset followed by a displacement preset. */
  static constexpr auto PRESETS = [] {
    std::array<PresetEntry<Params>, 2> rows{};
    rows[0].params.template get<"modulation">().modulation.mechanic.amount =
        0.5f;
    auto &path = rows[1].params.template get<"modulation">().modulation;
    path.source = Pattern::SourceKind::DISPLACEMENT;
    path.mechanic.amount = 0.5f;
    return rows;
  }();
};

/** @brief A baked spatial-or-path family samples its cube for spatial presets
 * and path length for displacement presets. */
inline void test_baked_spatial_or_path_modulation() {
  using namespace Pullback;
  using FX = BakedPathModulationProbe;
  hs_test::reset_globals();
  FX effect;
  effect.init();
  const auto shade = [&](float path) {
    const auto frame = FX::RenderPipeline::prepare(effect.frame_for_test());
    constexpr size_t LAYER = FX::RenderPipeline::NODE_COUNT - 1;
    const auto &palette = std::get<LAYER - 1>(frame.prepared);
    const Color::ModulationState &layer = std::get<LAYER>(frame.prepared);
    const Color::ModulationStack<1> stack(palette, {&layer});
    return std::pair{stack.reads_path_length(),
                     stack.shade({0.47f, 0.61f, math::Z_AXIS, path})};
  };

  HS_EXPECT_TRUE(effect.selectPreset(0));
  const auto frame = effect.frame_for_test();
  const auto *endpoint =
      frame.resources.template get<"modulation">().modulation;
  HS_EXPECT_TRUE(endpoint && endpoint->evaluate == Modulation::sample_cube &&
                 endpoint->cube.active);
  if (endpoint) {
    Modulation::Resources<> reference;
    const auto &expected = reference.prepare(endpoint->config, endpoint->state);
    for (const auto &v :
         {math::Vector(0.3f, 0.8f, -0.6f), math::Vector(-0.9f, 0.1f, 0.4f),
          math::Vector(0.0f, 0.0f, 1.0f)}) {
      const auto direction = Pattern::SphereDirection::admit(v);
      HS_EXPECT_EQ(Modulation::sample(*endpoint, direction),
                   Modulation::sample(expected, direction));
    }
  }
  const auto [spatial_reads_path, spatial_near] = shade(0.0f);
  HS_EXPECT_FALSE(spatial_reads_path);
  HS_EXPECT_EQ(shade(0.9f).second.color, spatial_near.color);
  run_frames(effect, 1);

  HS_EXPECT_TRUE(effect.selectPreset(1));
  HS_EXPECT_EQ(effect.frame_for_test()
                   .params.template get<"modulation">()
                   .modulation.source,
               Pattern::SourceKind::DISPLACEMENT);
  const auto [path_reads_path, path_near] = shade(0.0f);
  HS_EXPECT_TRUE(path_reads_path);
  HS_EXPECT_NE(shade(0.9f).second.color, path_near.color);
  run_frames(effect, 1);
}

/** @brief Three stationary direct fields competing for the device arena. */
struct StationaryNoiseBudgetSpec : DynamicModulationControlsSpec {
  /// Stationary direct-noise test layer at the given resource key.
  template <typename B, Pullback::ResourceKey Key>
  using Layer = Pullback::Stage::Modulate<
      Pullback::Color::Modulate<Pullback::ModulationProvider<
          B, Key, Pattern::SourceKind::NOISE, Pattern::Evaluation::DIRECT>>>;

  /** @brief Appends two direct-noise layers to the probe pipeline.
   * @return Pipeline type with all three noise layers. */
  template <typename B, typename... Stages>
  static auto add_layers(Pullback::Pipeline<B, Stages...> *)
      -> Pullback::Pipeline<B, Stages..., Layer<B, "second">,
                            Layer<B, "third">>;

  /// Three-layer pipeline used for the storage budget probe.
  template <typename B>
  using Pipeline = decltype(add_layers(
      static_cast<DynamicModulationControlsSpec::Pipeline<B> *>(nullptr)));
};

/// Effect fixture for stationary noise table admission.
struct StationaryNoiseBudgetProbe
    : Pullback::ComposedEffect<8, 8, StationaryNoiseBudgetProbe,
                               StationaryNoiseBudgetSpec,
                               Control::HookOwnership::INHERITED> {
  /// Snapshot layout version of the probe.
  static constexpr uint32_t PARAMETER_SCHEMA_VERSION = 1;
  /// Frames the probe holds its authored preset.
  static constexpr uint16_t PRESET_DWELL_FRAMES = 600;
  /// Preset with independent stationary generator seeds.
  static constexpr auto PRESETS = [] {
    std::array<PresetEntry<Params>, 1> rows{};
    auto &params = rows[0].params;
    params.template get<"modulation">().modulation.evaluation =
        Pattern::Evaluation::DIRECT;
    params.template get<"second">().modulation.seed = 17;
    params.template get<"third">().modulation.seed = 29;
    return rows;
  }();
};

/** @brief Layers whose cubic table does not fit retain their direct generator. */
inline void test_stationary_noise_arena_budget() {
  hs_test::reset_globals();
  StationaryNoiseBudgetProbe effect;
  effect.init();
  const auto frame = effect.frame_for_test();
  const std::array layers{
      frame.resources.template get<"modulation">().modulation,
      frame.resources.template get<"second">().modulation,
      frame.resources.template get<"third">().modulation};
  const auto direction = Pattern::sphere_face_coordinate(1, 0.31f, -0.56f);
  for (const auto *layer : layers) {
    HS_EXPECT_TRUE(layer != nullptr);
    if (!layer)
      return;
    const float direct =
        Pattern::SphereNoise::sample(direction, std::get<0>(layer->source));
    const float actual = Pullback::Modulation::sample(*layer, direction);
    if (layer->immutable_table) {
      HS_EXPECT_NEAR(actual, direct, 0.005f);
    } else {
      HS_EXPECT_EQ(actual, direct);
    }
  }
  HS_EXPECT_TRUE(layers.front()->immutable_table != nullptr);
  HS_EXPECT_TRUE(layers.back()->immutable_table == nullptr);
}

/** @brief Composed fixture for nested polynomial controls. */
struct PotentialControlsSpec : Pullback::Spec {
  static constexpr auto PROJECTION_MOTION = Pullback::ProjectionMotion::STATIC;
  /** @brief Typed stage sequence evaluated by the probe.
   * @tparam B Pipeline binding.
   */
  template <typename B>
  using Pipeline = Pullback::Pipeline<
      B, Pullback::Stage::Rotate<Pullback::OuterCameraProvider<B>>,
      Pullback::Stage::Displace<
          Pullback::Surface::Potential<Pullback::SurfaceProvider<
              B, Pullback::PotentialParams, false, "displace">>>,
      Pullback::Stage::Project<typename Pullback::ProjectionPolicyFor<
          Pullback::ProjectionKind::STEREOGRAPHIC, B>::Type>,
      Pullback::Stage::Sample<typename Pullback::SourcePolicyFor<
          Pullback::GridSourceParams, B>::Type>,
      Pullback::Stage::Colorize<
          Pullback::Color::GeneratedPalette<Pullback::ColorProvider<
              B, Pullback::Color::BrightnessEnvelope::NONE>>>>;
};

/** @brief Native registration and harmonic-domain admission probe. */
struct PotentialControlsProbe
    : Pullback::ComposedEffect<8, 8, PotentialControlsProbe,
                               PotentialControlsSpec,
                               Control::HookOwnership::INHERITED> {
  /** @brief Version of the serialized parameter schema. */
  static constexpr uint32_t PARAMETER_SCHEMA_VERSION = 1;
  /** @brief Frames spent on each preset before automatic selection. */
  static constexpr uint16_t PRESET_DWELL_FRAMES = 600;
  /** @brief Authored parameter blocks and transitions of the probe presets. */
  static constexpr std::array<PresetEntry<Params>, 1> PRESETS{};
  /** @brief Live potential controls.
   * @return Mutable polynomial parameter family. */
  auto &configuration() { return params.template get<"displace">(); }
};

/** @brief Nested term controls bind native selectors and reject invalid harmonics. */
inline void test_authored_potential_nested_controls() {
  hs_test::reset_globals();
  PotentialControlsProbe effect;
  effect.init();
  using Family = Pullback::PotentialParams;
  HS_EXPECT_EQ(Family::EXTRA_SCHEMA.size(), size_t(24));
  for (size_t index = 0; index < Family::EXTRA_SCHEMA.size(); ++index) {
    const auto &field = Family::EXTRA_SCHEMA[index];
    const auto *parameter = effect.getParameters().find(
        (std::string("displace.") + field.id).c_str());
    HS_EXPECT_TRUE(parameter != nullptr);
    if (!parameter)
      continue;
    HS_EXPECT_TRUE(parameter->target ==
                   effect.configuration().extra_address(index));
    HS_EXPECT_EQ(parameter->option_count, int(field.enum_count));
    HS_EXPECT_TRUE(parameter->animated);
  }
  HS_EXPECT_EQ(effect.updateParameter("displace.term-1-l", 3),
               ParamSetResult::APPLIED);
  HS_EXPECT_EQ(effect.updateParameter("displace.term-1-m", 2),
               ParamSetResult::APPLIED);
  HS_EXPECT_EQ(effect.updateParameter("displace.term-1-amplitude", 1.3f),
               ParamSetResult::APPLIED);
  HS_EXPECT_EQ(effect.updateParameter("displace.term-1-phase", 2.7f),
               ParamSetResult::APPLIED);
  HS_EXPECT_EQ(effect.configuration().terms[0].l, uint8_t(3));
  HS_EXPECT_EQ(effect.configuration().terms[0].m, uint8_t(2));
  HS_EXPECT_EQ(effect.configuration().terms[0].amplitude, 1.3f);
  HS_EXPECT_EQ(effect.configuration().terms[0].phase, 2.7f);
  HS_EXPECT_EQ(effect.updateParameter("displace.term-1-l", 1),
               ParamSetResult::INADMISSIBLE);
  HS_EXPECT_EQ(effect.configuration().terms[0].l, uint8_t(3));
  HS_EXPECT_EQ(effect.updateParameter("displace.term-1-type", 2),
               ParamSetResult::APPLIED);
  HS_EXPECT_EQ(effect.updateParameter("displace.term-1-m", 8),
               ParamSetResult::APPLIED);
  HS_EXPECT_EQ(effect.updateParameter("displace.term-1-type", 0),
               ParamSetResult::INADMISSIBLE);
  HS_EXPECT_EQ(effect.configuration().terms[0].type, uint8_t(2));
  HS_EXPECT_EQ(effect.updateParameter("displace.term-1-m", 2),
               ParamSetResult::APPLIED);
  HS_EXPECT_EQ(effect.updateParameter("displace.term-1-type", 0),
               ParamSetResult::APPLIED);
  for (size_t index = 1; index < 4; ++index) {
    const char *const amplitude[] = {"displace.term-2-amplitude",
                                     "displace.term-3-amplitude",
                                     "displace.term-4-amplitude"};
    const float value = float(index) * -0.7f;
    HS_EXPECT_EQ(effect.updateParameter(amplitude[index - 1], value),
                 ParamSetResult::APPLIED);
    HS_EXPECT_EQ(effect.configuration().terms[index].amplitude, value);
  }
}

/** @brief Projected noise source fixture with independently varied resource spelling.
 * @tparam Key Source resource key.
 * @tparam Authored Whether to use authored node identities. */
template <Pullback::ResourceKey Key, bool Authored>
struct SourceSeedSpec : Pullback::Spec {
  /** @brief Compile-time topology used to seed authored resource state. */
  static constexpr bool AUTHORED_TOPOLOGY = Authored;
  static constexpr auto PROJECTION_MOTION = Pullback::ProjectionMotion::STATIC;
  /** @brief Typed stage sequence evaluated by the probe.
   * @tparam B Pipeline binding.
   */
  template <typename B>
  using Pipeline = Pullback::Pipeline<
      B,
      Pullback::Stage::Rotate<
          Pullback::OuterCameraProvider<B, Pullback::AtlasProjectionParams>>,
      Pullback::Stage::Project<Pullback::AuthoredProjection<
          Pullback::ProjectionKind::STEREOGRAPHIC,
          Pullback::ProjectionProvider<B, Pullback::AtlasProjectionParams>>>,
      Pullback::Stage::Sample<Pullback::Source::ProjectedNoise<
          Pullback::SourceProvider<B, Pullback::ProjectedNoiseSourceParams,
                                   Key>,
          math::NoiseBasis::SIMPLEX>>,
      Pullback::Stage::Colorize<
          Pullback::Color::GeneratedPalette<Pullback::ColorProvider<
              B, Pullback::Color::BrightnessEnvelope::NONE>>>>;
};

/** @brief Initializes source noise through a declared authored label.
 * @tparam Key Source resource key.
 * @tparam Authored Whether to use authored node identities. */
template <Pullback::ResourceKey Key, bool Authored>
struct SourceSeedProbe
    : Pullback::ComposedEffect<8, 8, SourceSeedProbe<Key, Authored>,
                               SourceSeedSpec<Key, Authored>,
                               Control::HookOwnership::INHERITED> {
  /** @brief Composed-effect base supplying the runtime resources. */
  using Base = Pullback::ComposedEffect<8, 8, SourceSeedProbe<Key, Authored>,
                                        SourceSeedSpec<Key, Authored>,
                                        Control::HookOwnership::INHERITED>;
  /** @brief Parameter block exposed by the probe. */
  using Params = typename Base::Params;
  /** @brief Version of the serialized parameter schema. */
  static constexpr uint32_t PARAMETER_SCHEMA_VERSION = 1;
  /** @brief Frames spent on each preset before automatic selection. */
  static constexpr uint16_t PRESET_DWELL_FRAMES = 600;
  /** @brief Authored parameter blocks and transitions of the probe presets. */
  static constexpr std::array<PresetEntry<Params>, 1> PRESETS{};
  /** @brief Authored node label corresponding to a source resource.
   * @param resource Semantic resource key.
   * @return Declared source label or the unchanged resource. */
  static constexpr std::string_view
  authored_instance(std::string_view resource) {
    return resource == Key.view() ? "authored_source" : resource;
  }
};

/** @brief Checks the seed adopted by an authored source resource.
 * @tparam Key Authored resource key.
 * @param expected_seed Noise seed expected in the prepared source.
 * @tparam Authored Whether the source uses authored topology seeding.
 */
template <Pullback::ResourceKey Key, bool Authored>
inline void verify_source_seed(uint32_t expected_seed) {
  hs_test::reset_globals();
  SourceSeedProbe<Key, Authored> effect;
  effect.init();
  const auto frame = effect.frame_for_test();
  const auto &actual = *frame.resources.template get<Key>().noise;
  FastNoiseLite expected;
  Pullback::init_effect_noise(expected, static_cast<int32_t>(expected_seed));
  for (const auto &point :
       {math::Vector(0.13f, -0.77f, 0.91f), math::Vector(-2.3f, 1.17f, 0.42f)})
    HS_EXPECT_NEAR(actual.GetNoiseSingle(point.x, point.y, point.z),
                   expected.GetNoiseSingle(point.x, point.y, point.z), 1e-6f);
}

/** @brief Projection frame seeded from an authored projection node. */
struct ProjectionSeedSpec : Pullback::Spec {
  /** @brief Compile-time topology used to seed authored resource state. */
  static constexpr bool AUTHORED_TOPOLOGY = true;
  /** @brief Typed stage sequence evaluated by the probe.
   * @tparam B Pipeline binding.
   */
  template <typename B>
  using Pipeline = Pullback::Pipeline<
      B,
      Pullback::Stage::Rotate<
          Pullback::OuterCameraProvider<B, Pullback::AtlasProjectionParams>>,
      Pullback::Stage::Project<Pullback::AuthoredProjection<
          Pullback::ProjectionKind::STEREOGRAPHIC,
          Pullback::ProjectionProvider<B, Pullback::AtlasProjectionParams>>>,
      Pullback::Stage::Sample<typename Pullback::SourcePolicyFor<
          Pullback::GridSourceParams, B>::Type>,
      Pullback::Stage::Colorize<
          Pullback::Color::GeneratedPalette<Pullback::ColorProvider<
              B, Pullback::Color::BrightnessEnvelope::NONE>>>>;
};
/** @brief Projection walk seed binding probe. */
struct ProjectionSeedProbe
    : Pullback::ComposedEffect<8, 8, ProjectionSeedProbe, ProjectionSeedSpec,
                               Control::HookOwnership::INHERITED> {
  /** @brief Version of the serialized parameter schema. */
  static constexpr uint32_t PARAMETER_SCHEMA_VERSION = 1;
  /** @brief Frames spent on each preset before automatic selection. */
  static constexpr uint16_t PRESET_DWELL_FRAMES = 600;
  /** @brief Authored parameter blocks and transitions of the probe presets. */
  static constexpr std::array<PresetEntry<Params>, 1> PRESETS{};
  /** @brief Authored label of the projection node.
   * @param resource Semantic resource key.
   * @return Declared projection label or the unchanged resource. */
  static constexpr std::string_view
  authored_instance(std::string_view resource) {
    return resource == "projection" ? "authored_projection" : resource;
  }
};

/** @brief Authored noise seeds depend on node identity while fixed seeds stay stable. */
inline void test_authored_noise_seed_identity() {
  static_assert(Pullback::ComposedDetail::noise_operator_id<
                    Pullback::Warp::AuthoredCurlFlowParams>() ==
                "warp.curl-flow.v2");
  static_assert(Pullback::ComposedDetail::noise_operator_id<
                    Pullback::Source::SphericalNoiseSourceParams>() ==
                "sample.spherical-noise.v1");
  static_assert(Pullback::ComposedDetail::noise_operator_id<
                    Pullback::Source::SphericalCellsSourceParams>()
                    .empty());
  static_assert(
      !Pullback::ComposedDetail::RESOURCE_NOISE<Pullback::ParameterResource<
          "source", Pullback::Source::SphericalCellsSourceParams,
          Pullback::ResourceKind::SOURCE>>);
  constexpr uint32_t AUTHORED_SEED =
      Pullback::instance_hash("authored_source", "sample.projected-noise.v2");
  constexpr uint32_t FIXED_SEED = Pullback::EFFECT_NOISE_SEED;
  verify_source_seed<"source", true>(AUTHORED_SEED);
  verify_source_seed<"noisy", true>(AUTHORED_SEED);
  verify_source_seed<"source", false>(FIXED_SEED);
  verify_source_seed<"noisy", false>(FIXED_SEED ^ Pullback::fnv1a("noisy"));
  hs_test::reset_globals();
  ProjectionSeedProbe effect;
  effect.init();
  const auto &actual = hs_test::ComposedFrameWhiteBox::projection_noise(effect);
  FastNoiseLite expected;
  Pullback::init_effect_noise(
      expected, static_cast<int32_t>(Pullback::instance_hash(
                    "authored_projection", "project.stereographic.v2")));
  expected.SetFrequency(Animation::RandomWalk<8>::Options{}.noise_scale);
  for (const auto &point :
       {math::Vector(0.13f, -0.77f, 0.91f), math::Vector(-2.3f, 1.17f, 0.42f)})
    HS_EXPECT_NEAR(actual.GetNoiseSingle(point.x, point.y, point.z),
                   expected.GetNoiseSingle(point.x, point.y, point.z), 1e-6f);
}

/// Frame selector changes hold the outgoing pose until the incoming endpoint.
inline void test_authored_projection_frame_changes() {
  using namespace Pullback;
  using Fixture =
      StageFrame<AtlasProjectionParams, ResourceKind::PROJECTION, "projection">;
  using Policy = AuthoredProjection<
      ProjectionKind::STEREOGRAPHIC,
      ProjectionProvider<Fixture::Binding, AtlasProjectionParams>>;
  Fixture::Frame identity{}, spinning{}, tilted{};
  identity.params.get<"projection">().frame =
      static_cast<uint8_t>(ProjectionFrame::IDENTITY);
  spinning.params.get<"projection">().frame =
      static_cast<uint8_t>(ProjectionFrame::SPIN_WANDER);
  spinning.projection_conjugate = math::make_rotation(math::Y_AXIS, 0.7f);
  tilted.params.get<"projection">().frame =
      static_cast<uint8_t>(ProjectionFrame::SPIN_WANDER_TILTED);
  tilted.projection_conjugate = projection_frame_base(true).conjugate();
  const auto check = [](const Fixture::Frame &from, const Fixture::Frame &to) {
    const FrameInterval interval(from, to);
    const auto middle = interval.at(0.5f);
    HS_EXPECT_EQ(middle.projection_conjugate, from.projection_conjugate);
    HS_EXPECT_EQ(Policy::frame_conjugate(middle), from.projection_conjugate);
    HS_EXPECT_EQ(Policy::frame_conjugate(interval.at(1.0f)),
                 to.projection_conjugate);
  };
  check(identity, spinning);
  check(spinning, identity);
  check(spinning, tilted);
  check(tilted, spinning);
}

/// The frame selector shares a folder with its motion controls.
inline void test_authored_projection_frame_group() {
  hs_test::reset_globals();
  ProjectionSeedProbe effect;
  effect.init();
  for (const char *name :
       {"frame", "Projection Spin Speed", "Projection Wander"}) {
    HS_CONTEXT(name);
    const auto *parameter = effect.getParameters().find(name);
    HS_EXPECT_TRUE(parameter && parameter->group);
    if (parameter && parameter->group)
      HS_EXPECT_STREQ(parameter->group->name, "Projection Frame");
  }
}

/// An authored identity frame exposes identity after projection motion.
inline void test_authored_identity_projection_frame() {
  using Pullback::ProjectionFrame;
  hs_test::reset_globals();
  ProjectionSeedProbe effect;
  effect.init();
  auto params = ComposedFrameWhiteBox::params(effect);
  auto &projection = params.template get<"projection">();
  projection.frame = static_cast<uint8_t>(ProjectionFrame::SPIN_WANDER);
  projection.spin_rate = 0.1f;
  ComposedFrameWhiteBox::set_params(effect, params);
  ComposedFrameWhiteBox::advance(effect);
  const auto spinning = effect.frame_for_test().projection_conjugate;
  HS_EXPECT_GT(
      (math::rotate(math::X_AXIS, spinning) - math::X_AXIS).magnitude(), 0.01f);

  projection.frame = static_cast<uint8_t>(ProjectionFrame::IDENTITY);
  ComposedFrameWhiteBox::set_params(effect, params);
  ComposedFrameWhiteBox::advance(effect);
  const auto identity = effect.frame_for_test().projection_conjugate;
  for (const auto &axis : {math::X_AXIS, math::Y_AXIS, math::Z_AXIS})
    HS_EXPECT_EQ((math::rotate(axis, identity) - axis).magnitude(), 0.0f);
}

} // namespace hs_test::composed_effect_tests
