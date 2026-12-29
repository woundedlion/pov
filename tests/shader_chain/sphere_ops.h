/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/**
 * @file
 * @brief Shader chain tests for transformations on the sphere.
 */

#include "tests/shader_chain_fixture.h"
#include "core/render/pullback/composed_providers.h"

namespace hs_test::shader_chain_tests {

// --- sphere-op mirrors ----------------------------------------------------

/** Mirror frame for the sphere endomorphism batch; populated from the erased
    program's own blocks so both sides read identical raw state. */
struct SphereOpMirrorFrame {
  const FastNoiseLite *noise = nullptr;
  In::Op::CurlDisplaceParams curl;
  In::Op::DirectDisplaceParams direct;
  PB::SphereAnimation::PreparedRipples ripples;
  In::Op::MobiusChainParams mobius;
  struct LensClock {
    float angle = 0, magnitude = 1;
  } lens_clock;
  In::Op::TwistChainParams twist;
  In::Op::TwistOrbitState twist_phase;
  float phase = 0.0f;
};

struct SphereOpMirrorBinding {
  using FrameState = SphereOpMirrorFrame;
  using Instrumentation = PB::NoInstrumentation;
};

struct CurlMirrorProvider {
  using Binding = SphereOpMirrorBinding;
  using FrameState = SphereOpMirrorFrame;
  static const FastNoiseLite &noise(const FrameState &frame) {
    return *frame.noise;
  }
  static float scale(const FrameState &frame) { return frame.curl.scale; }
  static float strength(const FrameState &frame) { return frame.curl.strength; }
  static PB::Surface::PreparedLoop prepare(const FrameState &frame) {
    return PB::Surface::prepare(frame.phase);
  }
  static bool path_length_required(const FrameState &) { return true; }
};

struct DirectMirrorProvider {
  using Binding = SphereOpMirrorBinding;
  using FrameState = SphereOpMirrorFrame;
  static const FastNoiseLite &noise(const FrameState &frame) {
    return *frame.noise;
  }
  static float scale(const FrameState &frame) { return frame.direct.scale; }
  static float strength(const FrameState &frame) {
    return frame.direct.strength;
  }
  static PB::Surface::PreparedDirect prepare(const FrameState &frame) {
    return PB::Surface::prepare_direct(frame.phase, frame.direct.direction);
  }
  static bool path_length_required(const FrameState &) { return true; }
};

struct RippleMirrorProvider {
  using Binding = SphereOpMirrorBinding;
  using FrameState = SphereOpMirrorFrame;
  static const PB::SphereAnimation::PreparedRipples &
  prepare(const FrameState &frame) {
    return frame.ripples;
  }
  static bool path_length_required(const FrameState &) { return true; }
};

struct TwistMirrorProvider {
  using Binding = SphereOpMirrorBinding;
  using FrameState = SphereOpMirrorFrame;
  static const In::Op::TwistChainParams &params(const FrameState &frame) {
    return frame.twist;
  }
  static const In::Op::TwistOrbitState &phase(const FrameState &frame) {
    return frame.twist_phase;
  }
};

struct MobiusMirrorProvider {
  using Binding = SphereOpMirrorBinding;
  using FrameState = SphereOpMirrorFrame;
  static const In::Op::MobiusChainParams &params(const FrameState &frame) {
    return frame.mobius;
  }
  static const auto &phase(const FrameState &frame) { return frame.lens_clock; }
};

/** Compiles a chain with one sphere endomorphism at entry 1 and applies the
    value set to every block. */
template <typename OpParams>
inline bool arm_sphere_op_chain(In::ChainProgram &program, const char *op_id,
                                int frames, ValueSet set) {
  const In::ChainEntryRequest chain[] = {
      {"camera", "sphere.rotate.v2"},
      {"op", op_id},
      {"project", "project.stereographic.v2"},
      {"sample", "sample.grid.v4"},
      {"colorize", "colorize.generated-palette.v4"},
  };
  return arm_chain<In::Op::RotateChainParams, OpParams,
                   In::Op::ProjectChainParams, In::Op::GridSampleParams,
                   In::Op::GeneratedPaletteParams>(program, chain, frames, set);
}

/** Erased-vs-bound parity of the sphere endomorphism at entry 1: identical
    seeds, bit-identical outputs across the sweep. */
template <typename BoundStage>
inline void expect_sphere_op_parity(In::ChainProgram &program,
                                    const In::FrameContext &ctx,
                                    const SphereOpMirrorFrame &mirror) {
  program.prepare(ctx);
  expect_op_parity<BoundStage>(
      program, ctx, 1, mirror,
      [](const math::Vector &view) { return PB::SphereSample{view, 0.25f}; },
      sphere_identical);
}

inline SphereOpMirrorFrame sphere_op_mirror(In::ChainProgram &program) {
  SphereOpMirrorFrame mirror;
  const In::OperatorDescriptor &op = *program.ops()[1].op;
  const std::string_view id{op.operator_id};
  if (id == In::Op::DisplaceCurl::ID || id == In::Op::DisplaceDirect::ID) {
    const auto &state = state_as<In::Op::NoisePhaseState>(program, 1);
    mirror.noise = &state.noise;
    mirror.phase = state.phase;
  }
  if (id == In::Op::DisplaceRipple::ID) {
    const auto &state = state_as<In::Op::RipplePhaseState>(program, 1);
    mirror.ripples = In::Op::DisplaceRipple::prepare(
        shared_resources().context(),
        param_as<In::Op::RippleChainParams>(program, 1), state);
  }
  if (id == In::Op::DisplaceCurl::ID)
    mirror.curl = param_as<In::Op::CurlDisplaceParams>(program, 1);
  if (id == In::Op::DisplaceDirect::ID)
    mirror.direct = param_as<In::Op::DirectDisplaceParams>(program, 1);
  if (id == In::Op::LensMobius::ID) {
    const auto &params = param_as<In::Op::MobiusChainParams>(program, 1);
    mirror.mobius = params;
  }
  if (id == In::Op::LensTwist::ID) {
    mirror.twist = param_as<In::Op::TwistChainParams>(program, 1);
    mirror.twist_phase = state_as<In::Op::TwistOrbitState>(program, 1);
  }
  return mirror;
}

template <math::NoiseBasis Basis, typename Integrator, math::TangentLimit Limit>
inline void run_curl_displace_variant(In::ChainProgram &program,
                                      const In::FrameContext &ctx) {
  using Bound = typename PB::Stage::Displace<
      PB::Surface::CurlNoise<CurlMirrorProvider, Basis, Integrator,
                             Limit>>::template Bind<SphereOpMirrorBinding>;
  expect_sphere_op_parity<Bound>(program, ctx, sphere_op_mirror(program));
}

template <math::NoiseBasis Basis, math::TangentLimit Limit>
inline void run_curl_displace_integrators(In::ChainProgram &program,
                                          const In::FrameContext &ctx) {
  auto &params = param_as<In::Op::CurlDisplaceParams>(program, 1);
  params.basis = static_cast<uint8_t>(Basis);
  params.limit = static_cast<uint8_t>(Limit);
  params.integrator = static_cast<uint8_t>(PB::Surface::Integrator::EULER);
  run_curl_displace_variant<Basis, PB::Surface::Euler, Limit>(program, ctx);
  params.integrator = static_cast<uint8_t>(PB::Surface::Integrator::MIDPOINT);
  run_curl_displace_variant<Basis, PB::Surface::Midpoint, Limit>(program, ctx);
  params.integrator =
      static_cast<uint8_t>(PB::Surface::Integrator::MIDPOINT_2X);
  run_curl_displace_variant<Basis, PB::Surface::Midpoint2, Limit>(program, ctx);
}

template <math::NoiseBasis Basis>
inline void run_curl_displace_basis(In::ChainProgram &program,
                                    const In::FrameContext &ctx) {
  run_curl_displace_integrators<Basis, math::TangentLimit::SMOOTH>(program,
                                                                   ctx);
  run_curl_displace_integrators<Basis, math::TangentLimit::CLAMP>(program, ctx);
}

/** @brief Curl displacement matches the typed stage across noise bases. */
inline void test_shader_chain_parity_displace_curl() {
  for_each_value_set_program([&](In::ChainProgram &program, ValueSet set) {
    if (!arm_sphere_op_chain<In::Op::CurlDisplaceParams>(
            program, In::Op::DisplaceCurl::ID, 4, set))
      return;
    const In::FrameContext ctx = shared_resources().context();
    run_curl_displace_basis<math::NoiseBasis::SIMPLEX>(program, ctx);
    run_curl_displace_basis<math::NoiseBasis::FBM3>(program, ctx);
    run_curl_displace_basis<math::NoiseBasis::RIDGED3>(program, ctx);
  });
}

template <math::NoiseBasis Basis>
inline void run_direct_displace_variant(In::ChainProgram &program,
                                        const In::FrameContext &ctx) {
  auto &params = param_as<In::Op::DirectDisplaceParams>(program, 1);
  params.basis = static_cast<uint8_t>(Basis);
  using Bound = typename PB::Stage::Displace<PB::Surface::DirectNoise<
      DirectMirrorProvider, Basis>>::template Bind<SphereOpMirrorBinding>;
  expect_sphere_op_parity<Bound>(program, ctx, sphere_op_mirror(program));
}

/** @brief Direct noise displacement matches the typed stage. */
inline void test_shader_chain_parity_displace_direct() {
  for_each_value_set_program([&](In::ChainProgram &program, ValueSet set) {
    if (!arm_sphere_op_chain<In::Op::DirectDisplaceParams>(
            program, In::Op::DisplaceDirect::ID, 4, set))
      return;
    const In::FrameContext ctx = shared_resources().context();
    run_direct_displace_variant<math::NoiseBasis::SIMPLEX>(program, ctx);
    run_direct_displace_variant<math::NoiseBasis::FBM3>(program, ctx);
    run_direct_displace_variant<math::NoiseBasis::RIDGED3>(program, ctx);
  });
}

/** @brief Ripple displacement matches the typed stage. */
inline void test_shader_chain_parity_displace_ripple() {
  for_each_value_set_program([&](In::ChainProgram &program, ValueSet set) {
    if (!arm_sphere_op_chain<In::Op::RippleChainParams>(
            program, In::Op::DisplaceRipple::ID, 50, set))
      return;
    param_as<In::Op::RippleChainParams>(program, 1).random_center = 0;
    const In::FrameContext ctx = shared_resources().context();
    using Bound = typename PB::Stage::Displace<PB::Surface::BurstRipple<
        RippleMirrorProvider>>::template Bind<SphereOpMirrorBinding>;
    expect_sphere_op_parity<Bound>(program, ctx, sphere_op_mirror(program));
  });
}

/** @brief Ripple bursts retain their stagger, cadence and shared centers. */
inline void test_shader_chain_ripple_bursts() {
  using Ripple = In::Op::DisplaceRipple;
  using PB::SphereAnimation::RIPPLE_STAGGER_FRAMES;
  Ripple::Params params;
  params.burst_rate = 1.0f / 64.0f;
  params.period = 80.0f;
  params.burst_size = 3;
  const int next_burst = static_cast<int>(1.0f / params.burst_rate);
  const auto launch_age = [&](int frames, int burst) {
    return float(frames - burst * next_burst);
  };
  const auto active_waves = [&](int frames) {
    int count = 0;
    for (int burst = 0; burst * next_burst <= frames; ++burst)
      for (int i = 0; i <= params.burst_size; ++i) {
        const float age = launch_age(frames, burst) - RIPPLE_STAGGER_FRAMES * i;
        count += age >= 0.0f && age < params.period;
      }
    return count;
  };

  Ripple::State aging;
  for (int frame = 0; frame < 40; ++frame)
    Ripple::advance(aging, params);
  HS_EXPECT_EQ(aging.waves[0].age, 40.0f);
  for (int frame = 0; frame < 40; ++frame)
    Ripple::advance(aging, params);
  HS_EXPECT_EQ(aging.waves[0].age, 80.0f);
  HS_EXPECT_EQ(aging.burst_count, uint32_t(1 + 80 / next_burst));

  Ripple::State state;
  Ripple::init(state,
               {"ripple", Ripple::ID, In::instance_hash("ripple", Ripple::ID)});
  const auto ctx = shared_resources().context();
  constexpr int EARLY = 17;
  for (int frame = 0; frame < EARLY; ++frame)
    Ripple::advance(state, params);
  auto prepared = Ripple::prepare(ctx, params, state);
  HS_EXPECT_EQ(prepared.count, active_waves(EARLY));
  HS_EXPECT_GE(prepared.count, 2);
  for (int i = 0; i < 2; ++i)
    HS_EXPECT_NEAR(prepared.waves[i].ripple.phase,
                   (launch_age(EARLY, 0) - RIPPLE_STAGGER_FRAMES * i) /
                       params.period * math::PI_F,
                   1e-6f);
  const auto center = prepared.waves[0].ripple.center;
  HS_EXPECT_EQ(prepared.waves[1].ripple.center.x, center.x);
  HS_EXPECT_EQ(prepared.waves[1].ripple.center.y, center.y);
  HS_EXPECT_EQ(prepared.waves[1].ripple.center.z, center.z);
  const auto snapshot = In::RuntimeStateCodec<Ripple::State>::capture(state);
  Ripple::State restored;
  HS_EXPECT_TRUE(
      In::RuntimeStateCodec<Ripple::State>::restore(restored, snapshot));
  for (int frame = EARLY; frame < next_burst - 1; ++frame) {
    Ripple::advance(state, params);
    Ripple::advance(restored, params);
  }
  HS_EXPECT_EQ(state.burst_count, 1U);
  Ripple::advance(state, params);
  Ripple::advance(restored, params);
  HS_EXPECT_EQ(state.burst_count, 2U);
  HS_EXPECT_TRUE(
      snapshot_words(In::RuntimeStateCodec<Ripple::State>::capture(state)) ==
      snapshot_words(In::RuntimeStateCodec<Ripple::State>::capture(restored)));
  prepared = Ripple::prepare(ctx, params, state);
  HS_EXPECT_EQ(prepared.count, active_waves(next_burst));
  const auto next_center = prepared.waves[prepared.count - 1].ripple.center;
  HS_EXPECT_GT((next_center - center).magnitude(), 0.01f);
  params.random_center = 0;
  params.center_azimuth = 0.7f;
  params.center_polar = 1.2f;
  prepared = Ripple::prepare(ctx, params, state);
  const auto manual = math::Vector::from_spherical(0.7f, 1.2f);
  for (uint8_t i = 0; i < prepared.count; ++i) {
    HS_EXPECT_EQ(prepared.waves[i].ripple.center.x, manual.x);
    HS_EXPECT_EQ(prepared.waves[i].ripple.center.y, manual.y);
    HS_EXPECT_EQ(prepared.waves[i].ripple.center.z, manual.z);
  }
  params.burst_rate = 0;
  for (int frame = 0; frame < 200; ++frame)
    Ripple::advance(state, params);
  HS_EXPECT_EQ(state.burst_count, 2U);
  HS_EXPECT_EQ(Ripple::prepare(ctx, params, state).count, 0);
  Ripple::State single;
  params.burst_size = 0;
  for (int frame = 0; frame < 50; ++frame)
    Ripple::advance(single, params);
  HS_EXPECT_EQ(Ripple::prepare(ctx, params, single).count, 1);
}

template <typename LensPolicy, typename OpParams>
inline void run_lens_parity(const char *op_id, ValueSet set) {
  auto fixture = std::make_unique<ProgramFixture>();
  In::ChainProgram &program = fixture->program;
  if (!arm_sphere_op_chain<OpParams>(program, op_id, 3, set))
    return;
  if constexpr (std::is_same_v<LensPolicy, PB::Lens::Twist>)
    state_as<In::Op::TwistOrbitState>(program, 1) = {};
  const In::FrameContext ctx = shared_resources().context();
  using Bound = typename PB::Stage::Lens<LensPolicy>::template Bind<
      SphereOpMirrorBinding>;
  expect_sphere_op_parity<Bound>(program, ctx, sphere_op_mirror(program));
  program.clear();
}

template <typename Policy>
inline void run_kaleidoscope_variant(In::ChainProgram &program,
                                     const In::FrameContext &ctx,
                                     In::Op::KaleidoscopeSymmetry symmetry) {
  param_as<In::Op::KaleidoscopeChainParams>(program, 1).symmetry =
      static_cast<uint8_t>(symmetry);
  using Bound =
      typename PB::Stage::Lens<Policy>::template Bind<SphereOpMirrorBinding>;
  expect_sphere_op_parity<Bound>(program, ctx, sphere_op_mirror(program));
}

/** @brief Lens operators match their typed counterparts. */
inline void test_shader_chain_parity_lens_ops() {
  run_lens_parity<PB::Lens::Glitch, In::Op::GlitchChainParams>(
      In::Op::LensGlitch::ID, ValueSet::DEFAULTS);
  for_each_value_set([&](ValueSet set) {
    run_lens_parity<PB::Lens::MobiusGenerator<MobiusMirrorProvider>,
                    In::Op::MobiusChainParams>(In::Op::LensMobius::ID, set);
  });

  run_lens_parity<PB::Lens::Twist, In::Op::TwistChainParams>(
      In::Op::LensTwist::ID, ValueSet::DEFAULTS);
  for_each_value_set([&](ValueSet set) {
    run_lens_parity<PB::Lens::AnimatedTwist<TwistMirrorProvider>,
                    In::Op::TwistChainParams>(In::Op::LensTwist::ID, set);
  });
  auto fixture = std::make_unique<ProgramFixture>();
  In::ChainProgram &program = fixture->program;
  if (!arm_sphere_op_chain<In::Op::KaleidoscopeChainParams>(
          program, In::Op::LensKaleidoscope::ID, 3, ValueSet::DEFAULTS))
    return;
  const In::FrameContext ctx = shared_resources().context();
  using Symmetry = In::Op::KaleidoscopeSymmetry;
  run_kaleidoscope_variant<PB::Lens::Kaleidoscope>(program, ctx,
                                                   Symmetry::AZIMUTHAL);
  run_kaleidoscope_variant<PB::Lens::TetrahedralKaleidoscope>(
      program, ctx, Symmetry::TETRAHEDRAL);
  run_kaleidoscope_variant<PB::Lens::OctahedralKaleidoscope>(
      program, ctx, Symmetry::OCTAHEDRAL);
  run_kaleidoscope_variant<PB::Lens::DodecahedralKaleidoscope>(
      program, ctx, Symmetry::DODECAHEDRAL);
  run_kaleidoscope_variant<PB::Lens::TriangularPrismKaleidoscope>(
      program, ctx, Symmetry::TRIANGULAR_PRISM);
  run_kaleidoscope_variant<PB::Lens::SquarePrismKaleidoscope>(
      program, ctx, Symmetry::SQUARE_PRISM);
  run_kaleidoscope_variant<PB::Lens::PentagonalPrismKaleidoscope>(
      program, ctx, Symmetry::PENTAGONAL_PRISM);
  run_kaleidoscope_variant<PB::Lens::HexagonalPrismKaleidoscope>(
      program, ctx, Symmetry::HEXAGONAL_PRISM);
  run_kaleidoscope_variant<PB::Lens::OctagonalPrismKaleidoscope>(
      program, ctx, Symmetry::OCTAGONAL_PRISM);
  program.clear();
}

/** @brief Twist and glitch lens controls apply their authored direction maps. */
inline void test_shader_chain_lens_controls() {
  const auto *glitch = require_operator(In::Op::LensGlitch::ID);
  if (!glitch)
    return;
  const auto ctx = shared_resources().context();
  const PB::SphereSample input{math::Vector(0.6f, 0.5f, sqrtf(0.39f)), 0.25f};
  for (const float distribution : {0.0f, 0.85f, 1.0f}) {
    for (const float phi : {0.4f, math::PI_F * 0.5f, 2.2f}) {
      for (const float lambda : {0.0f, 0.7f, math::PI_F * 0.5f}) {
        In::Op::TwistChainParams params;
        params.distribution = distribution;
        In::Op::LensTwist::State state;
        state.phi = phi;
        state.lambda = lambda;
        const auto prepared = In::Op::LensTwist::prepare(ctx, params, state);
        const auto result =
            In::Op::LensTwist::run(input, ctx, params, prepared);
        const double ax = sin(phi) * cos(lambda);
        const double ay = cos(phi);
        const double az = sin(phi) * sin(lambda);
        const double h = input.dir.x * ax + input.dir.y * ay + input.dir.z * az;
        const double angle =
            twist_reference_angle(params.twist_angle, distribution, h);
        const double c = cos(angle);
        const double s = sin(angle);
        HS_EXPECT_NEAR(result.dir.x,
                       input.dir.x * c +
                           (input.dir.y * az - input.dir.z * ay) * s +
                           ax * h * (1 - c),
                       2e-3);
        HS_EXPECT_NEAR(result.dir.y,
                       input.dir.y * c +
                           (input.dir.z * ax - input.dir.x * az) * s +
                           ay * h * (1 - c),
                       2e-3);
        HS_EXPECT_NEAR(result.dir.z,
                       input.dir.z * c +
                           (input.dir.x * ay - input.dir.y * ax) * s +
                           az * h * (1 - c),
                       2e-3);
        const double cosine = std::clamp(h * h + (1.0 - h * h) * c, -1.0, 1.0);
        HS_EXPECT_NEAR(result.path_length, input.path_length + acos(cosine),
                       4e-3);
      }
    }
  }
  for (const float polar : {-12.0f, 0.0f, 1.0f, 2.0f, 12.0f}) {
    for (const float azimuth : {-12.0f, 0.0f, 1.0f, 3.0f, 12.0f}) {
      In::Op::GlitchChainParams params;
      *static_cast<float *>(glitch->runtime.param_address(&params, 0)) = polar;
      *static_cast<float *>(glitch->runtime.param_address(&params, 1)) =
          azimuth;
      const auto result = In::Op::LensGlitch::run(input, ctx, params, {});
      const double p = acos(input.dir.y) * polar;
      const double a = atan2(input.dir.z, input.dir.x) * azimuth;
      HS_EXPECT_NEAR(result.dir.x, sin(p) * cos(a), 3e-6);
      HS_EXPECT_NEAR(result.dir.y, cos(p), 3e-6);
      HS_EXPECT_NEAR(result.dir.z, sin(p) * sin(a), 3e-6);
      HS_EXPECT_EQ(result.path_length, input.path_length);
    }
  }
}

/** @brief Twist-axis presets cross the signed seam along the shorter arc. */
inline void test_shader_chain_twist_axis_short_arc() {
  using Twist = In::Op::LensTwist;
  const auto *op = require_operator(Twist::ID);
  if (op == nullptr)
    return;
  for (const float direction : {-1.0f, 1.0f}) {
    Twist::Params from, to;
    from.axis_lambda = direction * 3.0f;
    to.axis_lambda = -from.axis_lambda;
    for (const float fraction : {0.0f, 0.25f, 0.5f, 0.75f, 1.0f}) {
      Twist::Params sampled;
      op->runtime.sample_params(reinterpret_cast<uint8_t *>(&sampled), &from,
                                &to, fraction);
      HS_EXPECT_TRUE(Pullback::Fields::valid(sampled));
      const float expected =
          direction * (3.0f + fraction * (math::TWO_PI_F - 6.0f));
      HS_EXPECT_NEAR(remainderf(sampled.axis_lambda - expected, math::TWO_PI_F),
                     0.0f, 1e-6f);
      if (fraction == 0.0f)
        HS_EXPECT_EQ(sampled.axis_lambda, from.axis_lambda);
      if (fraction == 1.0f)
        HS_EXPECT_EQ(sampled.axis_lambda, to.axis_lambda);
    }
  }
}

/** @brief Twist origin angles circle independently from the authored axis and
 * interpolate across wraps. */
inline void test_shader_chain_twist_animation() {
  using Twist = In::Op::LensTwist;
  const auto ctx = shared_resources().context();
  const auto expect_axis = [&](const Twist::State &state, double phi,
                               double lambda,
                               const Twist::Params &params = {}) {
    const auto axis = Twist::prepare(ctx, params, state).axis;
    HS_EXPECT_NEAR(axis.x, sin(phi) * cos(lambda), 1e-4);
    HS_EXPECT_NEAR(axis.y, cos(phi), 1e-4);
    HS_EXPECT_NEAR(axis.z, sin(phi) * sin(lambda), 1e-4);
  };
  for (const auto [axis_phi, axis_lambda] :
       {std::pair{0.0f, 0.0f}, std::pair{1.1f, -2.4f}}) {
    for (const float speed : {0.0f, 0.01f, 0.04f}) {
      for (const float drift : {0.0f, 0.013f}) {
        Twist::Params params;
        params.axis_phi = axis_phi;
        params.axis_lambda = axis_lambda;
        params.speed = speed;
        params.drift = drift;
        Twist::State state{0.8f, 0.3f};
        for (int frame = 1; frame <= 700; ++frame) {
          Twist::advance(state, params);
          expect_axis(state, axis_phi + 0.8f + double(frame) * speed,
                      axis_lambda + 0.3f + double(frame) * drift, params);
        }
      }
    }
  }
  Twist::Params params;
  params.speed = 0.04f;
  params.drift = 0.013f;
  const Twist::State START{math::TWO_PI_F - 0.02f, math::TWO_PI_F - 0.006f};
  auto end = START;
  Twist::advance(end, params);
  HS_EXPECT_LT(end.phi, 0.03f);
  HS_EXPECT_LT(end.lambda, 0.01f);
  const auto interval = In::Op::temporal_interval(START, end);
  for (const float fraction : {0.0f, 0.25f, 0.5f, 0.75f, 1.0f}) {
    auto column = end;
    In::Op::temporal_sample(column, interval, params, fraction);
    expect_axis(column, double(START.phi) + params.speed * fraction,
                double(START.lambda) + params.drift * fraction);
  }
  const auto snapshot = In::RuntimeStateCodec<Twist::State>::capture(end);
  Twist::State restored;
  HS_EXPECT_TRUE(
      In::RuntimeStateCodec<Twist::State>::restore(restored, snapshot));
  Twist::advance(end, params);
  Twist::advance(restored, params);
  HS_EXPECT_EQ(restored.phi, end.phi);
  HS_EXPECT_EQ(restored.lambda, end.lambda);
  auto invalid = std::get<In::SourceClockSnapshot>(snapshot);
  invalid.secondary = math::TWO_PI_F;
  HS_EXPECT_FALSE(
      In::RuntimeStateCodec<Twist::State>::restore(restored, invalid));
  HS_EXPECT_EQ(restored.phi, end.phi);
  HS_EXPECT_EQ(restored.lambda, end.lambda);
}

/** @brief Analytic twist follows its closed-form angular distribution. */
inline void test_shader_chain_twist_closed_form() {
  for (const float distribution : {0.0f, 0.85f, 1.0f}) {
    for (const float total_angle : {-96.0f, 0.0f, 96.0f}) {
      const PB::SphereSample INPUT{math::Vector(0.6f, 0.5f, 0.6244998f), 0.0f};
      In::Op::TwistChainParams params;
      params.twist_angle = total_angle;
      params.distribution = distribution;
      const auto ctx = shared_resources().context();
      const auto prepared = In::Op::LensTwist::prepare(ctx, params, {});
      const auto result = In::Op::LensTwist::run(INPUT, ctx, params, prepared);
      const double angle =
          twist_reference_angle(total_angle, distribution, INPUT.dir.y);
      HS_EXPECT_NEAR(result.dir.x,
                     INPUT.dir.x * cos(angle) - INPUT.dir.z * sin(angle),
                     2.5e-3);
      HS_EXPECT_EQ(result.dir.y, INPUT.dir.y);
      HS_EXPECT_NEAR(result.dir.z,
                     INPUT.dir.x * sin(angle) + INPUT.dir.z * cos(angle),
                     2.5e-3);
    }
  }
}

} // namespace hs_test::shader_chain_tests
