/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file chamber_noise_cache.h
 * @brief Temporal chamber-noise ownership and sampling tests. */

#include "core/math/spherical.h"
#include "tests/composed_effect/context.h"

namespace hs_test::composed_effect_tests {

/** @brief Patch over the shipped dodecahedral chart. */
using DodecahedralPatch = Pullback::Modulation::ChamberNoisePatch;

/** @brief Dodecahedral samples a view borrows.
 * @param view Borrowed chamber view.
 * @return The view's patch. */
inline const DodecahedralPatch *
patch_of(const Pullback::Modulation::ChamberNoiseView &view) {
  return static_cast<const DodecahedralPatch *>(view.patch);
}

/** @brief Chamber patches retain old endpoints and match their complete source identity. */
inline void test_chamber_noise_cache_bake_lifetime() {
  using namespace Pullback;
  using Patch = DodecahedralPatch;
  Modulation::Config config;
  config.evaluation = Pattern::Evaluation::DIRECT;
  config.enabled = true;
  config.seed = HUE_NOISE_SEED;
  config.noise.scale = Modulation::DodecahedralChamberChart::QUALIFIED_SCALE;
  config.noise.speed = .00015f;
  Modulation::Resources<false> source;
  auto clock = Modulation::init(config);
  Modulation::ChamberNoiseCache<Modulation::DodecahedralChamberChart> cache;
  auto a = cache.prepare(source.prepare(config, clock), math::Quaternion());
  HS_EXPECT_TRUE(a.patch != nullptr);
  HS_EXPECT_FALSE(source.prepared.cube.active);
  if (!a.patch)
    return;
  const auto saved_a = patch_of(a)->values;
  for (int y : {0, Patch::V_STEPS / 3, Patch::V_STEPS - 1})
    for (int x : {0, Patch::U_STEPS / 2, Patch::U_STEPS - 1}) {
      const float u = Patch::U_MIN +
                      (Patch::U_MAX - Patch::U_MIN) * x / (Patch::U_STEPS - 1);
      const float v = Patch::V_MIN +
                      (Patch::V_MAX - Patch::V_MIN) * y / (Patch::V_STEPS - 1);
      const auto &noise = std::get<0>(source.prepared.source);
      const float expected =
          direct_noise_scalar(noise.noise, math::Vector(u, 1, v),
                              config.noise.scale, noise.loop_offset);
      HS_EXPECT_NEAR(patch_of(a)->values[y * Patch::U_STEPS + x], expected,
                     1e-5f);
    }
  auto same = cache.prepare(source.prepared, math::Quaternion());
  HS_EXPECT_TRUE(same.patch == a.patch);
  const auto first_source = source.prepared;
  clock.phase.phase_turns = .00015f;
  auto b = cache.prepare(source.prepare(config, clock), math::Quaternion());
  HS_EXPECT_TRUE(a.patch != b.patch);
  HS_EXPECT_TRUE(patch_of(a)->values == saved_a);
  HS_EXPECT_TRUE(b.patch != nullptr);
  if (!b.patch)
    return;
  const auto saved_b = patch_of(b)->values;
  clock.phase.phase_turns = .0003f;
  auto c = cache.prepare(source.prepare(config, clock), math::Quaternion());
  HS_EXPECT_TRUE(c.patch == a.patch);
  if (!c.patch)
    return;
  HS_EXPECT_TRUE(patch_of(b)->values == saved_b);
  HS_EXPECT_FALSE(patch_of(a)->matches(first_source, math::Quaternion()));
  auto changed_projection = math::Quaternion(1.0f, 0.0f, .01f, 0.0f);
  HS_EXPECT_FALSE(patch_of(c)->matches(source.prepared, changed_projection));
  auto unsupported = source.prepared;
  unsupported.config.noise.variant = Pattern::NoiseVariant::OCTAVE_CONTOUR;
  HS_EXPECT_TRUE(cache.prepare(unsupported, math::Quaternion()).patch ==
                 nullptr);
  unsupported = source.prepared;
  unsupported.config.enabled = false;
  HS_EXPECT_TRUE(cache.prepare(unsupported, math::Quaternion()).patch ==
                 nullptr);
}
/** @brief Recipes beyond the chart's resolution and discontinuous endpoints
 * never bake a patch; any resolved seed, speed and scale does. */
inline void test_chamber_noise_cache_admission() {
  using namespace Pullback;
  using Patch = DodecahedralPatch;
  auto config = AshCloud<96, 20>::initial_params()
                    .template get<"modulation">()
                    .modulation;
  HS_EXPECT_TRUE(Patch::eligible(config));
  Modulation::Resources<false> source;
  auto clock = Modulation::init(config);
  Modulation::ChamberNoiseCache<Modulation::DodecahedralChamberChart> cache;
  const auto first =
      cache.prepare(source.prepare(config, clock), math::Quaternion());
  HS_EXPECT_TRUE(first.patch != nullptr);
  if (!first.patch)
    return;
  const auto values = patch_of(first)->values;
  const uint8_t slot = cache.slot;
  for (int change = 0; change < 4; ++change) {
    auto unsupported = source.prepared;
    if (change == 0)
      unsupported.config.noise.scale = 64.0f;
    if (change == 1)
      unsupported.config.noise.scale = 3.0f;
    if (change == 2)
      unsupported.config.version = 2;
    if (change == 3)
      unsupported.config.noise.variant = Pattern::NoiseVariant::OCTAVE_CONTOUR;
    HS_EXPECT_FALSE(Patch::eligible(unsupported.config));
    HS_EXPECT_TRUE(cache.prepare(unsupported, math::Quaternion()).patch ==
                   nullptr);
    HS_EXPECT_EQ(cache.slot, slot);
    HS_EXPECT_TRUE(patch_of(first)->values == values);
    HS_EXPECT_FALSE(patch_of(first)->matches(unsupported, math::Quaternion()));
  }
  for (int change = 0; change < 4; ++change) {
    auto admitted = config;
    if (change == 0)
      admitted.noise.speed = 0.001f;
    if (change == 1)
      admitted.noise.speed = 0.0f;
    if (change == 2)
      ++admitted.seed;
    if (change == 3)
      admitted.noise.scale = 0.5f;
    HS_EXPECT_TRUE(Patch::eligible(admitted));
    Modulation::Resources<false> other;
    Modulation::ChamberNoiseCache<Modulation::DodecahedralChamberChart> fresh;
    HS_EXPECT_TRUE(
        fresh.prepare(other.prepare(admitted, clock), math::Quaternion())
            .patch != nullptr);
    HS_EXPECT_FALSE(
        patch_of(first)->matches(other.prepared, math::Quaternion()));
  }
  HS_EXPECT_TRUE(cache.prepare(source.prepared, math::Quaternion()).patch ==
                 first.patch);
  const auto at_start = source.prepared;
  clock.phase.phase_turns = 0.1f;
  HS_EXPECT_TRUE(
      cache.prepare(source.prepare(config, clock), math::Quaternion()).patch ==
      nullptr);
  HS_EXPECT_EQ(cache.slot, slot);
  HS_EXPECT_TRUE(cache.prepare(at_start, math::Quaternion()).patch ==
                 first.patch);
  clock.phase.phase_turns = 0.00015f;
  HS_EXPECT_TRUE(
      cache.prepare(source.prepare(config, clock), math::Quaternion()).patch !=
      nullptr);
  const uint8_t before_jump = cache.slot;
  const auto old_values = cache.patches[before_jump].values;
  clock.phase.phase_turns = 0.1f;
  source.prepare(config, clock);
  HS_EXPECT_TRUE(cache.prepare(source.prepared, math::Quaternion()).patch ==
                 nullptr);
  HS_EXPECT_TRUE(cache.prepare(source.prepared, math::Quaternion()).patch ==
                 nullptr);
  HS_EXPECT_EQ(cache.slot, before_jump);
  HS_EXPECT_TRUE(cache.patches[before_jump].values == old_values);
  clock.phase.phase_turns += 0.00015f;
  HS_EXPECT_TRUE(
      cache.prepare(source.prepare(config, clock), math::Quaternion()).patch !=
      nullptr);
  clock.phase.phase_turns += 0.00015f;
  const math::Quaternion jumped(cosf(0.05f), 0.0f, sinf(0.05f), 0.0f);
  const uint8_t before_rotation = cache.slot;
  HS_EXPECT_TRUE(cache.prepare(source.prepare(config, clock), jumped).patch ==
                 nullptr);
  HS_EXPECT_EQ(cache.slot, before_rotation);
  HS_EXPECT_TRUE(Patch::continuous(0.9999f, math::Quaternion(), 0.0001f,
                                   math::Quaternion()));
  HS_EXPECT_TRUE(Patch::continuous(0.0f, math::Quaternion(), 0.00015f,
                                   math::Quaternion(-1, 0, 0, 0)));
  HS_EXPECT_FALSE(
      Patch::continuous(0.0f, math::Quaternion(), 0.01f, math::Quaternion()));
}

/** @brief Owned prepared noise endpoints and rewritten chart patches. */
struct ChamberNoiseEndpointFixture : FreshGlobals {
  /** @brief Effect owning the fixture resources. */
  using FX = AshCloud<96, 20>;
  /** @brief Modulation provider bound to the fixture frame. */
  using Provider = Pullback::ModulationProvider<FX::Binding, "modulation",
                                                Pattern::SourceKind::NOISE,
                                                Pattern::Evaluation::DIRECT>;
  /** @brief Effect instance owning the prepared resources. */
  FX effect;
  /** @brief Previous prepared frame endpoint. */
  FX::FrameState from{}, /** @brief Current prepared frame endpoint. */ to{};
  /** @brief Modulation controls shared by the endpoint preparations. */
  Pullback::Modulation::Config config;
  /** @brief Previous modulation resources. */
  Pullback::Modulation::Resources<false> previous,
      /** @brief Current modulation resources. */ current;
  /** @brief Retained chart-patch cache. */
  Pullback::Modulation::ChamberNoiseCache<
      Pullback::Modulation::DodecahedralChamberChart>
      cache;
  /** @brief Previous prepared chart view. */
  Pullback::Modulation::ChamberNoiseView a{},
      /** @brief Current prepared chart view. */ b{};
  /** @brief Builds fixture endpoints and rewrites their chart patches. */
  ChamberNoiseEndpointFixture() {
    using namespace Pullback;
    using Patch = DodecahedralPatch;
    effect.init();
    from = effect.frame_for_test();
    to = from;
    config = from.params.template get<"modulation">().modulation;
    config.mechanic = {ColorModulation::Mechanic::HUE_ROTATION, .25f};
    from.params.template get<"modulation">().modulation = config;
    to.params.template get<"modulation">().modulation = config;
    from.projection_conjugate = math::Quaternion();
    to.projection_conjugate = math::Quaternion(cosf(.001f), 0, sinf(.001f), 0);
    auto clock = Modulation::init(config);
    clock.phase.phase_turns = .9999f;
    previous.prepare(config, clock);
    clock.phase.phase_turns = .0001f;
    current.prepare(config, clock);
    a = cache.prepare(previous.prepared, from.projection_conjugate);
    b = cache.prepare(current.prepared, to.projection_conjugate);
    from.resources.template get<"modulation">().modulation = &previous.prepared;
    to.resources.template get<"modulation">().modulation = &current.prepared;
    from.resources.template get<"modulation">().phase_noise_current = a;
    to.resources.template get<"modulation">().phase_noise_current = b;
    auto *ap = const_cast<Patch *>(patch_of(a));
    auto *bp = const_cast<Patch *>(patch_of(b));
    HS_EXPECT_TRUE(ap && bp);
    if (!ap || !bp)
      return;
    for (int y = 0; y < Patch::V_STEPS; ++y)
      for (int x = 0; x < Patch::U_STEPS; ++x) {
        const int i = y * Patch::U_STEPS + x;
        ap->values[i] = .01f * x + .02f * y - .3f;
        bp->values[i] = .01f * x + .02f * y - .2f;
      }
  }
};

/** @brief Cached noise interpolates endpoints and falls back outside its chart. */
inline void test_chamber_noise_cache_phase_and_fallback() {
  using namespace Pullback;
  using Patch = DodecahedralPatch;
  using FX = ChamberNoiseEndpointFixture::FX;
  using Provider = ChamberNoiseEndpointFixture::Provider;
  static_assert(
      std::is_same_v<Provider::Prepared, Color::ChamberPhaseModulationState>);
  using GenericFrame = FrameIntervalState<FX::Params>;
  using GenericProvider =
      ModulationProvider<Binding<GenericFrame>, "modulation",
                         Pattern::SourceKind::NOISE,
                         Pattern::Evaluation::DIRECT, false, true>;
  static_assert(
      std::is_same_v<GenericProvider::Prepared, Color::PhaseModulationState>);
  using Grid = ModulationProvider<Millefiori<96, 20>::Binding, "field",
                                  Pattern::SourceKind::SPHERE_SMOOTH_GRID,
                                  Pattern::Evaluation::DIRECT>;
  static_assert(std::is_same_v<Grid::Prepared, Color::PhaseModulationState>);
  static_assert(Color::Modulate<Provider>::PHASE_NOISE_APPROXIMATION);
  static_assert(!Color::Modulate<Grid>::PHASE_NOISE_APPROXIMATION);
  ChamberNoiseEndpointFixture fixture;
  auto &from = fixture.from;
  auto &to = fixture.to;
  auto &config = fixture.config;
  auto &previous = fixture.previous;
  auto &current = fixture.current;
  const auto &a = fixture.a;
  const auto &b = fixture.b;
  for (float fraction : {0.0f, .25f, .5f, .75f, 1.0f}) {
    auto column = FrameInterval(from, to).at(fraction);
    auto prepared = Provider::prepare(column);
    HS_EXPECT_EQ(prepared.ready, fraction > 0 && fraction < 1);
    if (!prepared.ready)
      continue;
    HS_EXPECT_TRUE(prepared.noise_current == b.patch);
    HS_EXPECT_TRUE(prepared.noise_previous == a.patch);
    const float phase_value = Spacetime::ClockInterval(.9999f, .0001f, 1.0f)
                                  .sample(column.temporal.fraction);
    HS_EXPECT_TRUE(prepared.lazy_noise_offset);
    HS_EXPECT_EQ(prepared.noise_phase, phase_value);
    HS_EXPECT_EQ(prepared.noise_offset.x, 0.0f);
    HS_EXPECT_EQ(prepared.noise_offset.y, 0.0f);
    HS_EXPECT_EQ(prepared.noise_offset.z, 0.0f);
    auto eager = prepared;
    eager.lazy_noise_offset = false;
    eager.noise_offset = math::noise_sphere_loop_offset(phase_value);
    GenericFrame generic{};
    generic.params = column.params;
    generic.temporal = column.temporal;
    auto &generic_resource = generic.resources.template get<"modulation">();
    generic_resource.modulation = &current.prepared;
    generic_resource.previous_modulation = &previous.prepared;
    const auto generic_value = GenericProvider::prepare(generic);
    HS_EXPECT_TRUE(generic_value.ready);
    HS_EXPECT_EQ(generic_value.noise_offset.x, eager.noise_offset.x);
    HS_EXPECT_EQ(generic_value.noise_offset.y, eager.noise_offset.y);
    HS_EXPECT_EQ(generic_value.noise_offset.z, eager.noise_offset.z);
    const float U = (Patch::U_MIN + Patch::U_MAX) / 2;
    const float V = (Patch::V_MIN + Patch::V_MAX) / 2;
    const auto sphere = math::rotate(math::Vector(U, 1, V).normalized(),
                                     column.projection_conjugate);
    ColorSample carrier{Color4(Pixel(2000, 4000, 6000), .37f),
                        {.5f, .7f, sphere, 2.0f}};
    auto eager_carrier = carrier;
    Color::Modulate<Provider>::apply_phase_in_place(eager_carrier, column,
                                                    eager);
    Color::Modulate<Provider>::apply_phase_in_place(carrier, column, prepared);
    HS_EXPECT_NEAR(carrier.pending_hue, eager_carrier.pending_hue, 1e-7f);
    HS_EXPECT_EQ(carrier.pending_lift, eager_carrier.pending_lift);
    for (int missing = 1; missing < 4; ++missing) {
      auto view = prepared;
      if (missing & 1)
        view.noise_previous = nullptr;
      if (missing & 2)
        view.noise_current = nullptr;
      ColorSample fallback{Color4(Pixel(2000, 4000, 6000), .37f),
                           {.5f, .7f, sphere, 2.0f}};
      auto expected = fallback;
      Color::Modulate<Provider>::apply_phase_in_place(fallback, column, view);
      Color::Modulate<GenericProvider>::apply_phase_in_place(expected, generic,
                                                             generic_value);
      HS_EXPECT_NEAR(fallback.pending_hue, expected.pending_hue, 1e-7f);
    }
    Provider::Prepared supplied;
    static_cast<Color::PhaseModulationState &>(supplied) = generic_value;
    supplied.noise_offset = math::noise_sphere_loop_offset(.137f);
    HS_EXPECT_FALSE(supplied.lazy_noise_offset);
    ColorSample synthetic{Color4(Pixel(2000, 4000, 6000), .37f),
                          {.5f, .7f, sphere, 2.0f}};
    auto expected_synthetic = synthetic;
    auto supplied_generic = generic_value;
    supplied_generic.noise_offset = supplied.noise_offset;
    Color::Modulate<Provider>::apply_phase_in_place(synthetic, column,
                                                    supplied);
    Color::Modulate<GenericProvider>::apply_phase_in_place(
        expected_synthetic, generic, supplied_generic);
    HS_EXPECT_NEAR(synthetic.pending_hue, expected_synthetic.pending_hue,
                   1e-7f);
    const float X = (U - Patch::U_MIN) / (Patch::U_MAX - Patch::U_MIN) *
                    (Patch::U_STEPS - 1);
    const float Y = (V - Patch::V_MIN) / (Patch::V_MAX - Patch::V_MIN) *
                    (Patch::V_STEPS - 1);
    const float expected = .25f * (.01f * X + .02f * Y - .3f + .1f * fraction);
    HS_EXPECT_NEAR(carrier.pending_hue, math::wrap_t(expected), 2e-6f);
    HS_EXPECT_EQ(carrier.color.alpha, .37f);
    for (const auto direction :
         {math::Vector(0, -1, 0), math::Vector(.8f, 1, .2f).normalized()}) {
      const auto local = math::rotate(direction, column.projection_conjugate);
      ColorSample fallback{Color4(Pixel(2000, 4000, 6000), .37f),
                           {.5f, .7f, local, 2.0f}};
      auto direct = fallback;
      Color::Modulate<GenericProvider>::apply_phase_in_place(direct, generic,
                                                             generic_value);
      Color::Modulate<Provider>::apply_phase_in_place(fallback, column,
                                                      prepared);
      HS_EXPECT_NEAR(fallback.pending_hue, direct.pending_hue, 1e-7f);
      const float ADVANCE = (.0001f - .9999f) + 1.0f;
      const float phase = math::wrap_t(.9999f + ADVANCE * fraction);
      const auto &noise = std::get<0>(current.prepared.source).noise;
      const float value =
          direct_noise_scalar(noise, local, config.noise.scale,
                              math::noise_sphere_loop_offset(phase));
      HS_EXPECT_NEAR(fallback.pending_hue, math::wrap_t(.25f * value), 1e-6f);
    }
  }
  auto column = FrameInterval(from, to).at(.5f);
  column.temporal.fraction = .75f;
  column.resources.template get<"modulation">().phase_noise_fraction = .25f;
  const auto separate = Provider::prepare(column);
  HS_EXPECT_TRUE(separate.lazy_noise_offset);
  HS_EXPECT_EQ(separate.noise_fraction, .25f);
  HS_EXPECT_EQ(separate.noise_phase,
               Spacetime::ClockInterval(.9999f, .0001f, 1.0f).sample(.75f));
  auto eager_separate = separate;
  eager_separate.lazy_noise_offset = false;
  eager_separate.noise_offset =
      math::noise_sphere_loop_offset(separate.noise_phase);
  ColorSample outside{Color4(Pixel(2000, 4000, 6000), .37f),
                      {.5f, .7f, math::Vector(0, -1, 0), 2.0f}};
  auto eager_outside = outside;
  Color::Modulate<Provider>::apply_phase_in_place(outside, column, separate);
  Color::Modulate<Provider>::apply_phase_in_place(eager_outside, column,
                                                  eager_separate);
  HS_EXPECT_NEAR(outside.pending_hue, eager_outside.pending_hue, 1e-7f);
}

/** @brief Endpoint admission rejects missing patches and changed projections or recipes. */
inline void test_chamber_noise_cache_endpoint_admission() {
  using namespace Pullback;
  using Provider = ChamberNoiseEndpointFixture::Provider;
  ChamberNoiseEndpointFixture fixture;
  auto &from = fixture.from;
  auto &to = fixture.to;
  auto column = FrameInterval(from, to).at(.5f);
  column.resources.template get<"modulation">().phase_noise_current = {};
  HS_EXPECT_TRUE(Provider::prepare(column).noise_current == nullptr);
  HS_EXPECT_TRUE(Provider::prepare(column).ready);
  HS_EXPECT_FALSE(Provider::prepare(column).lazy_noise_offset);
  column = FrameInterval(from, to).at(.5f);
  column.resources.template get<"modulation">()
      .phase_noise_current.projection.r += .1f;
  HS_EXPECT_TRUE(Provider::prepare(column).noise_current == nullptr);
  auto changed = to;
  changed.params.template get<"projection">().spin_rate += .01f;
  auto projection_changed = FrameInterval(from, changed).at(.5f);
  HS_EXPECT_TRUE(Provider::prepare(projection_changed).noise_current ==
                 nullptr);
  HS_EXPECT_TRUE(Provider::prepare(projection_changed).ready);
  changed = to;
  changed.params.template get<"modulation">().modulation.seed += 1;
  HS_EXPECT_FALSE(
      Provider::prepare(FrameInterval(from, changed).at(.5f)).ready);
}

/**
 * @brief Noise endpoints with an alternate prepared current patch.
 */
struct ChamberNoiseRebindFixture : ChamberNoiseEndpointFixture {
  /** @brief Alternate modulation resources. */
  Pullback::Modulation::Resources<false> alternate;
  /** @brief Alternate chart-patch cache. */
  Pullback::Modulation::ChamberNoiseCache<
      Pullback::Modulation::DodecahedralChamberChart>
      alternate_cache;

  /**
   * @brief Prepares the alternate current endpoint.
   * @param phase Noise phase in turns.
   * @param projection Conjugate projection.
   * @return Frame referring to the fixture's alternate resources.
   */
  FX::FrameState rebound(float phase, const math::Quaternion &projection) {
    auto clock = Pullback::Modulation::init(config);
    clock.phase.phase_turns = phase;
    auto frame = to;
    frame.projection_conjugate = projection;
    auto &modulation = frame.resources.template get<"modulation">();
    modulation.modulation = &alternate.prepare(config, clock);
    modulation.phase_noise_current =
        alternate_cache.prepare(alternate.prepared, projection);
    return frame;
  }
};

/** @brief Equal-clock frames retain the independent noise interval fraction. */
inline void test_chamber_noise_cache_equal_clock_fraction() {
  using namespace Pullback;
  using Provider = ChamberNoiseEndpointFixture::Provider;
  ChamberNoiseRebindFixture fixture;
  auto &from = fixture.from;
  const auto equal_frame =
      fixture.rebound(0.9999f, fixture.to.projection_conjugate);
  const auto equal_column = FrameInterval(from, equal_frame).at(0.5f);
  HS_EXPECT_EQ(equal_column.temporal.fraction, 1.0f);
  const auto equal_prepared = Provider::prepare(equal_column);
  HS_EXPECT_TRUE(equal_prepared.noise_current != nullptr);
  HS_EXPECT_EQ(equal_prepared.noise_fraction, 0.5f);
}

/** @brief Distant noise endpoints select the direct fallback. */
inline void test_chamber_noise_cache_far_endpoint_falls_back() {
  using namespace Pullback;
  using Provider = ChamberNoiseEndpointFixture::Provider;
  ChamberNoiseRebindFixture fixture;
  auto &from = fixture.from;
  const auto far_frame = fixture.rebound(0.1f, fixture.to.projection_conjugate);
  HS_EXPECT_TRUE(far_frame.resources.template get<"modulation">()
                     .phase_noise_current.patch != nullptr);
  auto far_column = FrameInterval(from, far_frame).at(0.5f);
  HS_EXPECT_TRUE(Provider::prepare(far_column).ready);
  HS_EXPECT_TRUE(Provider::prepare(far_column).noise_current == nullptr);
}

/** @brief Rotated endpoints select the direct fallback. */
inline void test_chamber_noise_cache_rotated_endpoint_falls_back() {
  using namespace Pullback;
  using Provider = ChamberNoiseEndpointFixture::Provider;
  ChamberNoiseRebindFixture fixture;
  auto &from = fixture.from;
  const auto rotated_frame = fixture.rebound(
      0.0001f, math::Quaternion(cosf(0.05f), 0, sinf(0.05f), 0));
  HS_EXPECT_TRUE(rotated_frame.resources.template get<"modulation">()
                     .phase_noise_current.patch != nullptr);
  HS_EXPECT_TRUE(Provider::prepare(FrameInterval(from, rotated_frame).at(0.5f))
                     .noise_current == nullptr);
}

/** @brief A live source phase edit invalidates its cached patch. */
inline void test_chamber_noise_cache_source_phase_invalidates_patch() {
  using namespace Pullback;
  using Provider = ChamberNoiseEndpointFixture::Provider;
  ChamberNoiseEndpointFixture fixture;
  auto &from = fixture.from;
  auto &to = fixture.to;
  auto &current = fixture.current;
  current.prepared.state.phase.phase_turns = .1f;
  HS_EXPECT_TRUE(
      Provider::prepare(FrameInterval(from, to).at(.5f)).noise_current ==
      nullptr);
}

/** @brief Consecutive draws preserve the retained patch without activating a source cube. */
inline void test_chamber_noise_cache_runtime_history() {
  using FX = AshCloud<96, 20>;
  reset_globals();
  pin_frame_clock(0);
  FX effect;
  effect.init();
  run_frames(effect, 1);
  const auto first = ComposedFrameWhiteBox::current_frame(effect);
  const auto a =
      first.resources.template get<"modulation">().phase_noise_current;
  HS_EXPECT_TRUE(a.patch != nullptr);
  if (!a.patch)
    return;
  const auto saved_a = patch_of(a)->values;
  const auto *source = first.resources.template get<"modulation">().modulation;
  HS_EXPECT_TRUE(source != nullptr);
  if (!source)
    return;
  const auto first_source = *source;
  draw_pinned_frame(effect, 1);
  const auto second = ComposedFrameWhiteBox::current_frame(effect);
  const auto b =
      second.resources.template get<"modulation">().phase_noise_current;
  HS_EXPECT_TRUE(a.patch != b.patch);
  HS_EXPECT_TRUE(patch_of(a)->values == saved_a);
  HS_EXPECT_TRUE(b.patch != nullptr);
  if (!b.patch)
    return;
  const auto saved_b = patch_of(b)->values;
  const auto same = effect.frame_for_test();
  HS_EXPECT_TRUE(
      same.resources.template get<"modulation">().phase_noise_current.patch ==
      b.patch);
  draw_pinned_frame(effect, 2);
  HS_EXPECT_TRUE(patch_of(b)->values == saved_b);
  HS_EXPECT_FALSE(patch_of(a)->matches(first_source, a.projection));
  const auto *current = ComposedFrameWhiteBox::current_frame(effect)
                            .resources.template get<"modulation">()
                            .modulation;
  HS_EXPECT_TRUE(current && !current->cube.active);
  const auto before_static_a = patch_of(a)->values;
  const auto before_static_b = patch_of(b)->values;
  Spacetime::set_flat_surface(true);
  draw_pinned_frame(effect, 3);
  HS_EXPECT_TRUE(ComposedFrameWhiteBox::current_frame(effect)
                     .resources.template get<"modulation">()
                     .phase_noise_current.patch == nullptr);
  HS_EXPECT_TRUE(patch_of(a)->values == before_static_a);
  HS_EXPECT_TRUE(patch_of(b)->values == before_static_b);
  Spacetime::set_flat_surface(false);
}

/** @brief Largest cached-versus-direct scalar error over a chart's chamber.
 * @tparam Chart Chamber chart under test.
 * @param fold Lens fold into the chart's chamber.
 * @param config Noise recipe.
 * @return Worst error over folded sphere directions at interior column times,
 *         or a negative value when a patch fails to bake or a folded direction
 *         lies outside the chart. */
template <typename Chart, typename Fold>
float chamber_noise_error(Fold fold,
                          const Pullback::Modulation::Config &config) {
  using namespace Pullback;
  using Patch = Modulation::ChamberChartPatch<Chart>;
  const float phase_step = 0.9f * Chart::MAX_CLOCK_STEP;
  const float half_angle = 0.9f * sqrtf(Chart::MAX_PROJECTION_STEP_SQ);
  const math::Vector tilt = math::Vector(.3f, .8f, -.5f).normalized();
  const math::Quaternion from(cosf(.4f), sinf(.4f) * tilt);
  const math::Quaternion step(cosf(half_angle),
                              sinf(half_angle) * math::Vector(0, 0, 1));
  const math::Quaternion to = step * from;
  HS_EXPECT_TRUE(
      Patch::continuous(.9999f, from, .9999f + phase_step - 1.0f, to));
  Modulation::Resources<false> previous, current;
  auto clock = Modulation::init(config);
  clock.phase.phase_turns = .9999f;
  previous.prepare(config, clock);
  clock.phase.phase_turns = .9999f + phase_step - 1.0f;
  current.prepare(config, clock);
  Modulation::ChamberNoiseCache<Chart> cache;
  const auto a = cache.prepare(previous.prepared, from);
  const auto b = cache.prepare(current.prepared, to);
  HS_EXPECT_TRUE(a.patch != nullptr && b.patch != nullptr &&
                 a.patch != b.patch);
  if (!a.patch || !b.patch)
    return -1.0f;
  const auto &noise = std::get<0>(current.prepared.source).noise;
  float worst = 0.0f;
  constexpr int COUNT = 4096;
  for (int i = 0; i < COUNT; ++i) {
    const math::Vector folded = fold(math::fib_spiral(COUNT, 0.5f, i));
    for (float fraction : {.25f, .5f, .75f}) {
      const auto projection = math::slerp(from, to, fraction);
      const auto sphere = math::rotate(folded, projection);
      float cached;
      if (!Modulation::sample_chamber_noise(
              sphere, Chart::to_chart(projection),
              *static_cast<const Patch *>(a.patch),
              *static_cast<const Patch *>(b.patch), fraction, cached))
        return -1.0f;
      const float phase = .9999f + phase_step * fraction;
      const float direct =
          direct_noise_scalar(noise, sphere, config.noise.scale,
                              math::noise_sphere_loop_offset(phase));
      worst = fold_worst(worst, fabsf(cached - direct));
    }
  }
  return worst;
}

/** Maximum absolute error of the qualified scalar cache. */
inline constexpr float CHAMBER_NOISE_SCALAR_BOUND = 0.04f;

/** @brief Every symmetry group's chart frame maps chart axes onto its
 *  geometry and its cached noise matches direct noise over the chamber at
 *  column times, within the dodecahedral chart's qualified error. */
inline void test_chamber_noise_cache_every_group() {
  using namespace Pullback::Modulation;
  const auto expect_frame = [](const auto chart, const ChamberGeometry &g) {
    using Chart = decltype(chart);
    const auto near = [](const math::Vector &a, const math::Vector &b) {
      return math::dot(a - b, a - b) < 1e-10f;
    };
    HS_EXPECT_TRUE(
        near(math::rotate(math::Vector(1, 0, 0), Chart::FRAME), g.u_axis));
    HS_EXPECT_TRUE(
        near(math::rotate(math::Vector(0, 1, 0), Chart::FRAME), g.axis));
    HS_EXPECT_TRUE(
        near(math::rotate(math::Vector(0, 0, 1), Chart::FRAME), g.v_axis));
  };
  const auto mirrors = [](const auto &set) {
    return [&set](const math::Vector &v) {
      return lenses::polyhedral_kaleidoscope_lens(v, set);
    };
  };
  auto config = AshCloud<96, 20>::initial_params()
                    .template get<"modulation">()
                    .modulation;
  const auto check = [&]<const ChamberGeometry & G, float SCALE>(auto fold) {
    using Chart = ChamberChart<G, SCALE>;
    expect_frame(Chart{}, G);
    config.noise.scale = Chart::MAX_SCALE;
    const float error = chamber_noise_error<Chart>(fold, config);
    HS_EXPECT_GE(error, 0.0f);
    HS_EXPECT_LE(error, CHAMBER_NOISE_SCALAR_BOUND);
  };
  check.template operator()<DODECAHEDRAL_CHAMBER, 0.0f>(
      [](const math::Vector &v) {
        return lenses::dodecahedral_kaleidoscope_lens(v);
      });
  check.template operator()<DODECAHEDRAL_CHAMBER, 6.0f>(
      [](const math::Vector &v) {
        return lenses::dodecahedral_kaleidoscope_lens(v);
      });
  check.template operator()<TETRAHEDRAL_CHAMBER, 0.0f>(
      mirrors(lenses::TETRAHEDRAL_MIRRORS));
  check.template operator()<OCTAHEDRAL_CHAMBER, 0.0f>(
      mirrors(lenses::OCTAHEDRAL_MIRRORS));
  check.template operator()<OCTAHEDRAL_CHAMBER, 6.0f>(
      mirrors(lenses::OCTAHEDRAL_MIRRORS));
  check.template operator()<TRIANGULAR_PRISM_CHAMBER, 0.0f>(
      mirrors(lenses::TRIANGULAR_PRISM_MIRRORS));
  check.template operator()<SQUARE_PRISM_CHAMBER, 0.0f>(
      mirrors(lenses::SQUARE_PRISM_MIRRORS));
  check.template operator()<PENTAGONAL_PRISM_CHAMBER, 0.0f>(
      mirrors(lenses::PENTAGONAL_PRISM_MIRRORS));
  check.template operator()<HEXAGONAL_PRISM_CHAMBER, 0.0f>(
      mirrors(lenses::HEXAGONAL_PRISM_MIRRORS));
  check.template operator()<OCTAGONAL_PRISM_CHAMBER, 0.0f>(
      mirrors(lenses::OCTAGONAL_PRISM_MIRRORS));
  using Wedge = ChamberChart<AZIMUTHAL_WEDGE_CHAMBER, 0.0f>;
  expect_frame(Wedge{}, AZIMUTHAL_WEDGE_CHAMBER);
  config.noise.scale = Wedge::MAX_SCALE;
  const float wedge = chamber_noise_error<Wedge>(
      [](const math::Vector &v) {
        const auto folded = lenses::kaleidoscope_lens(v);
        const float y = hs::clamp(folded.y, -.85f, .85f);
        const float r =
            sqrtf((1.0f - y * y) / (folded.x * folded.x + folded.z * folded.z));
        return math::Vector(folded.x * r, y, folded.z * r);
      },
      config);
  HS_EXPECT_GE(wedge, 0.0f);
  HS_EXPECT_LE(wedge, CHAMBER_NOISE_SCALAR_BOUND);
}

/** @brief Octahedral kaleidoscope with phase-sampled noise hue.
 * @tparam Noise Direct-noise evaluation of the phase-sampled layer.
 * @tparam Circle Whether to reserve an outgoing endpoint. */
template <Pullback::PhaseNoise Noise, bool Circle = false>
struct OctahedralNoiseSpec : Pullback::Spec {
  /// Reserves the outgoing Circle state.
  static constexpr bool CIRCLE_DEPARTURES = Circle;
  /// Samples column times with the selected noise evaluation.
  static constexpr auto TEMPORAL =
      Pullback::TemporalPolicy::phase(Pullback::PaletteCache::LAB_RGB, Noise);
  static constexpr auto PROJECTION_MOTION =
      Pullback::ProjectionMotion::ANIMATED; ///< Rotating projection.
  /** @brief Typed stage sequence.
   * @tparam B Pipeline binding. */
  template <typename B>
  using Pipeline = Pullback::Pipeline<
      B, Pullback::Stage::Rotate<Pullback::OuterCameraProvider<B>>,
      Pullback::Stage::Lens<typename Pullback::LensPolicyFor<
          Pullback::FixedKaleidoscopeParams<
              Pullback::KaleidoscopeSymmetry::OCTAHEDRAL>,
          B>::Type>,
      Pullback::Stage::Project<typename Pullback::ProjectionPolicyFor<
          Pullback::ProjectionKind::STEREOGRAPHIC, B>::Type>,
      Pullback::Stage::Sample<typename Pullback::SourcePolicyFor<
          Pullback::GridSourceParams, B>::Type>,
      Pullback::Stage::Colorize<
          Pullback::Color::GeneratedPalette<Pullback::ColorProvider<
              B, Pullback::Color::BrightnessEnvelope::NONE>>>,
      Pullback::Stage::Modulate<
          Pullback::Color::Modulate<Pullback::ModulationProvider<
              B, "modulation", Pattern::SourceKind::NOISE,
              Pattern::Evaluation::DIRECT>>>>;
};

/** @brief Composed octahedral noise-hue probe.
 * @tparam Noise Direct-noise evaluation of the phase-sampled layer.
 * @tparam Stationary Whether the noise recipe is stationary.
 * @tparam Circle Whether to reserve an outgoing endpoint. */
template <Pullback::PhaseNoise Noise, bool Stationary = false,
          bool Circle = false>
struct OctahedralNoiseProbe
    : Pullback::ComposedEffect<SMALL_W, SMALL_H,
                               OctahedralNoiseProbe<Noise, Stationary, Circle>,
                               OctahedralNoiseSpec<Noise, Circle>> {
  /** @brief Composed-effect base. */
  using Base =
      Pullback::ComposedEffect<SMALL_W, SMALL_H,
                               OctahedralNoiseProbe<Noise, Stationary, Circle>,
                               OctahedralNoiseSpec<Noise, Circle>>;
  using Params = typename Base::Params; ///< Probe parameter block.
  using Base::device_footprint_bytes;
  /** @brief Stable identifiers exported for the probe presets. */
  static constexpr std::array<std::string_view, 1> PRESET_IDS{"octahedral"};
  /** @brief Version of the serialized parameter schema. */
  static constexpr uint32_t PARAMETER_SCHEMA_VERSION = 1;
  /** @brief Frames spent on each preset before automatic selection. */
  static constexpr uint16_t PRESET_DWELL_FRAMES = 600;
  /** @brief Noise hue rotation amount. */
  static constexpr float HUE_AMOUNT = 0.5f;
  /** @brief Noise hue at a seed, scale and speed outside the dodecahedral
   *  recipe.
   * @return Initial parameter block. */
  static constexpr Params initial_params() {
    Params params{};
    params.template get<"projection">().spin_rate = 0.00175f;
    auto &config = params.template get<"modulation">().modulation;
    config.enabled = true;
    config.source = Pattern::SourceKind::NOISE;
    config.evaluation = Pattern::Evaluation::DIRECT;
    config.seed = Stationary ? Pullback::HUE_NOISE_SEED : 1234;
    config.noise.scale = Stationary ? 1.0f : 1.7f;
    config.noise.speed = Stationary ? 0.0f : 0.0001f;
    config.mechanic = {ColorModulation::Mechanic::HUE_ROTATION, HUE_AMOUNT};
    return params;
  }
  /** @brief Binds the probe choreography customizations.
   * @return Type-only list of choreography bindings. */
  static consteval auto choreography_hooks() {
    return Base::choreography_hooks()
        .template extend<
            OctahedralNoiseProbe,
            Control::HookBinding<Control::ChoreographyHook::INITIAL_PARAMS,
                                 &OctahedralNoiseProbe::initial_params>>();
  }
};

/** @brief Renders a few frames of a probe.
 * @tparam FX Probe type.
 * @param cached Receives whether the last frame borrowed a chamber patch.
 * @param table Receives whether the last frame bound a stationary table.
 * @return Displayed pixels. */
template <typename FX>
inline std::vector<Pixel> render_noise_probe(bool &cached, bool &table) {
  return render_probe<FX>(4, [&](const auto &frame) {
    const auto &resource = frame.resources.template get<"modulation">();
    if constexpr (requires { resource.phase_noise_current; })
      cached = resource.phase_noise_current.patch != nullptr;
    HS_EXPECT_TRUE(resource.modulation != nullptr);
    table =
        resource.modulation && resource.modulation->immutable_table != nullptr;
  });
}

/** @brief Largest sampled channel change for a palette hue interval.
 * @param palette Prepared fixture palette.
 * @param hue_bound Maximum hue difference in turns.
 * @return Maximum RGB16 channel difference over sampled palette positions. */
inline uint16_t sampled_palette_hue_error(const PaletteLabLutBase &palette,
                                          float hue_bound) {
  constexpr int HUE_STEPS = 256;
  const int span = static_cast<int>(std::ceil(hue_bound * HUE_STEPS)) + 1;
  uint16_t worst = 0;
  for (int row = 0; row < PaletteLabLutBase::TIMES; ++row) {
    const auto view = palette.view(float(row) / (PaletteLabLutBase::TIMES - 1));
    for (int value = 0; value < view.value_steps; ++value) {
      const float coordinate = float(value) / (view.value_steps - 1);
      std::array<Pixel, HUE_STEPS> colors;
      for (int hue = 0; hue < HUE_STEPS; ++hue)
        colors[hue] = PaletteLabLutBase::direct_hue_color(
            view, coordinate, float(hue) / HUE_STEPS);
      for (int hue = 0; hue < HUE_STEPS; ++hue)
        for (int step = 1; step <= span; ++step)
          worst = std::max(
              worst,
              max_channel_gap(colors[hue], colors[(hue + step) % HUE_STEPS]));
    }
  }
  return worst;
}

/** @brief An octahedral chamber cache matches direct noise and rendered color
 * within the scalar and palette-dependent channel bounds. */
inline void test_chamber_noise_cache_octahedral_effect() {
  using Cached = OctahedralNoiseProbe<Pullback::PhaseNoise::CHAMBER_CACHE>;
  using Direct = OctahedralNoiseProbe<Pullback::PhaseNoise::DIRECT>;
  using Traits = Pullback::ComposedTraits<
      SMALL_W, OctahedralNoiseSpec<Pullback::PhaseNoise::CHAMBER_CACHE>>;
  static_assert(Traits::PHASE_NOISE_CACHE);
  static_assert(Traits::NOISE_CHAMBER ==
                &Pullback::Modulation::OCTAHEDRAL_CHAMBER);
  using Chart = Pullback::ComposedDetail::PhaseNoiseChartOf<Cached::Spec>::Type;
  const auto config =
      Cached::initial_params().template get<"modulation">().modulation;
  const float scalar_error = chamber_noise_error<Chart>(
      [](const math::Vector &v) {
        return lenses::polyhedral_kaleidoscope_lens(v,
                                                    lenses::OCTAHEDRAL_MIRRORS);
      },
      config);
  HS_EXPECT_GE(scalar_error, 0.0f);
  HS_EXPECT_LE(scalar_error, CHAMBER_NOISE_SCALAR_BOUND);

  constexpr float HUE_BOUND = Cached::HUE_AMOUNT * CHAMBER_NOISE_SCALAR_BOUND;
  uint16_t rgb_bound = 0;
  const auto a = render_probe<Cached>(4, [&](const auto &frame) {
    HS_EXPECT_TRUE(frame.resources.template get<"modulation">()
                       .phase_noise_current.patch != nullptr);
    const auto *palette = frame.palette_lab_lut;
    HS_EXPECT_TRUE(palette && palette->active);
    if (palette && palette->active)
      rgb_bound = sampled_palette_hue_error(*palette, HUE_BOUND);
  });
  bool direct_cached = false, table = false;
  const auto b = render_noise_probe<Direct>(direct_cached, table);
  HS_EXPECT_FALSE(direct_cached);
  HS_EXPECT_EQ(a.size(), b.size());
  uint16_t worst = 0;
  for (size_t i = 0; i < a.size() && i < b.size(); ++i)
    worst = std::max(worst, max_channel_gap(a[i], b[i]));
  HS_EXPECT_GT(worst, 0u);
  HS_EXPECT_LE(worst, rgb_bound);
}

/** @brief A stationary preset under the chamber cache binds its cubic table
 *  in place of a chamber patch and renders as it does without the cache. */
inline void test_chamber_noise_cache_composes_stationary_table() {
  using Cached =
      OctahedralNoiseProbe<Pullback::PhaseNoise::CHAMBER_CACHE, true>;
  using Direct = OctahedralNoiseProbe<Pullback::PhaseNoise::DIRECT, true>;
  using Circle = OctahedralNoiseProbe<Pullback::PhaseNoise::DIRECT, true, true>;
  static_assert(Direct::stationary_noise_resident());
  static_assert(!Circle::stationary_noise_resident());
  static_assert(Circle::device_footprint_bytes() <= DEVICE_PERSISTENT_BUDGET);
  static_assert(Cached::stationary_noise_resident());
  bool cached = true, table = false, direct_cached = false,
       direct_table = false;
  const auto a = render_noise_probe<Cached>(cached, table);
  const auto b = render_noise_probe<Direct>(direct_cached, direct_table);
  HS_EXPECT_FALSE(cached);
  HS_EXPECT_TRUE(table);
  HS_EXPECT_TRUE(direct_table);
  HS_EXPECT_TRUE(a == b);
}

/** @brief Every shipped effect owns the cubic table of each stationary noise
 *  preset within the persistent budget. */
inline void test_stationary_noise_resident_roster() {
#define HS_STATIONARY_RESIDENT(name)                                           \
  static_assert(name<288, 144>::stationary_noise_resident(), #name);
  HS_SHADER_PRODUCT_GROUP(HS_STATIONARY_RESIDENT)
#undef HS_STATIONARY_RESIDENT
}

} // namespace hs_test::composed_effect_tests
