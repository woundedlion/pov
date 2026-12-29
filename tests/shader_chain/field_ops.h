/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file field_ops.h
 * @brief Field operator tests and reference stages. */

#include "core/math/periodic.h"
#include "tests/shader_chain_fixture.h"
#include "tests/shader_chain/default_chain_mirror.h"

namespace hs_test::shader_chain_tests {

/** @brief Fragment Coordinate reads stay seam-free and snap equal-length bands
 *         to whole counts. */
inline void test_shader_chain_fragment_coordinate() {
  using namespace PB::Transfer;
  using P = FragmentCoordinateParams;
  const auto read = [](const P &params, float progress, float length,
                       float piece = 0, float identity = 0) {
    Fragment f;
    f.v0 = progress;
    f.v1 = progress * length;
    f.v2 = piece;
    f.v3 = identity;
    return fragment_coordinate(f, params);
  };

  P params;
  HS_EXPECT_EQ(params.read, P::IDENTITY);
  params.read = P::PROGRESS;
  for (int n = 1; n <= 4; ++n) {
    params.repeats = static_cast<float>(n);
    for (float t : {.01f, .23f, .51f, .91f})
      HS_EXPECT_NEAR(read(params, t, 3), math::wrap_t(n * t), 1e-6f);
    HS_EXPECT_LT(math::shortest_distance(read(params, 1 - 1e-6f, 3),
                                         read(params, 0, 3), 1.0f),
                 1e-4f);
    HS_EXPECT_EQ(read(params, 1, 3), 0.0f);
  }

  params.spacing = P::EQUAL_LENGTH;
  params.repeats = 6;
  for (int n = 1; n <= 12; ++n) {
    const float HALF = (float(n) + .5f) * math::TWO_PI_F / params.repeats;
    for (float t : {.01f, .23f, .51f, .91f}) {
      HS_EXPECT_NEAR(read(params, t, HALF - .0001f), math::wrap_t(n * t),
                     2e-6f);
      HS_EXPECT_NEAR(read(params, t, HALF + .0001f), math::wrap_t((n + 1) * t),
                     2e-6f);
    }
  }
  HS_EXPECT_NEAR(read(params, .25f, .01f), .25f, 1e-6f);

  params.read = P::SEGMENT;
  params.repeats = 3;
  for (float entry : {0.0f, 7.0f, 1443.0f}) {
    HS_EXPECT_NEAR(read(params, .5f, 1, entry + .25f), .75f, 1e-3f);
    HS_EXPECT_LT(
        math::shortest_distance(read(params, .5f, 1, entry + 1 - 1e-3f),
                                read(params, .5f, 1, entry + 1), 1.0f),
        1e-2f);
  }

  params.read = P::IDENTITY;
  for (float identity : {0.0f, .375f, 1.0f})
    HS_EXPECT_EQ(read(params, .5f, 1, 3.5f, identity), identity);

  params.read = P::DEPTH;
  params.spacing = P::EQUAL_COUNT;
  params.repeats = 1;
  for (float depth : {0.0f, .3f, .99f})
    HS_EXPECT_NEAR(read(params, depth, .4f), depth, 1e-6f);
  params.repeats = 2;
  HS_EXPECT_NEAR(read(params, .3f, .4f), .6f, 1e-6f);
  for (auto spacing : {P::EQUAL_COUNT, P::EQUAL_LENGTH}) {
    params.spacing = spacing;
    for (int n = 1; n <= 4; ++n) {
      params.repeats = static_cast<float>(n);
      HS_EXPECT_EQ(read(params, 1, 3), 1.0f);
      HS_EXPECT_NEAR(read(params, 1, 3), read(params, 1 - 1e-6f, 3), 1e-5f);
    }
  }
}

/** @brief Each read needs the weakest convention carrying its register, and
 *         only refining producers supply it. */
inline void test_shader_chain_fragment_conventions() {
  using enum PB::FragmentConvention;
  using P = PB::Transfer::FragmentCoordinateParams;
  constexpr std::array READS{
      std::pair{P::IDENTITY, IDENTITY}, std::pair{P::PROGRESS, CURVE},
      std::pair{P::SEGMENT, CURVE}, std::pair{P::DEPTH, REGION}};
  for (const auto &[read, required] : READS) {
    P params;
    params.read = read;
    HS_EXPECT_EQ(params.requirement(), required);
  }
  constexpr std::array ALL{NONE, IDENTITY, CURVE, CLOSED_CURVE, REGION};
  for (const auto supplied : ALL)
    for (const auto required : ALL) {
      const bool expected = required == NONE || supplied == required ||
                            (supplied != NONE && required == IDENTITY) ||
                            (supplied == CLOSED_CURVE && required == CURVE);
      HS_EXPECT_EQ(PB::supplies(supplied, required), expected);
      HS_EXPECT_EQ(PB::fragment_refusal(supplied, required) == nullptr,
                   expected);
    }
}

/** @brief Material inputs remain independent when a loop crosses itself. */
inline void test_shader_chain_strand_layers() {
  using namespace Pattern;
  using namespace PB::Transfer;
  SphereKnotworkParams params;
  params.ports = static_cast<uint8_t>(KnotworkPorts::SIX);
  params.motif = static_cast<uint8_t>(KnotworkMotif::TWISTED_ROPE);
  params.line_softness = params.line_thickness = .08f;
  auto cache = std::make_unique<SphereKnotwork::MetricCache>();
  const auto prepared = SphereKnotwork::prepare(params);
  const auto &metrics = cache->prepare(prepared);
  FragmentCoordinateParams controls;
  controls.read = FragmentCoordinateParams::PROGRESS;
  PB::Color::GeneratedPaletteState palette{};
  palette.mapping = PB::Color::PaletteMappingWeights::single(
      PB::Color::PaletteMapping::LINEAR);
  palette.palette = shared_resources().context().palettes[0];
  palette.mapping_frequency = 1;
  palette.opacity_low = palette.opacity_high = .55f;
  bool self = false, distinct = false;
  for (int i = 0; i < 8192 && !(self && distinct); ++i) {
    const PB::SphereSample input{math::fib_spiral(8192, .41f, i), .75f};
    int count = 0;
    std::array<Fragment, 2> visits{};
    std::array<float, 2> fields{};
    const auto sample = PB::Source::sample_strands(
        input, prepared, &metrics, [&](float field, const Fragment &hit) {
          if (count < 2) {
            visits[count] = hit;
            fields[count] = field;
          }
          ++count;
          return fragment_coordinate(hit, controls);
        });
    if (count != 2 || sample.under_coverage() < .01f || sample.coverage < .01f)
      continue;
    const int top = sample.value == visits[0].v0 ? 0 : 1;
    const auto &a = visits[top], &b = visits[1 - top];
    if (a.v3 == b.v3) {
      if (self)
        continue;
      self = true;
    } else {
      if (distinct || a.v0 == 0 || b.v0 == 0 ||
          fabsf(a.v1 / a.v0 - b.v1 / b.v0) < .01f)
        continue;
      distinct = true;
    }
    HS_EXPECT_EQ(sample.value, a.v0);
    HS_EXPECT_NEAR(sample.under_value(), b.v0, 1.0f / 65535.0f);
    HS_EXPECT_NE(a.v0, b.v0);
    HS_EXPECT_EQ(sample.path_length, input.path_length);
    const auto color =
        PB::Color::apply_generated_palette(sample, palette).color;
    const auto fg = palette.palette->get(a.v0),
               bg = palette.palette->get(sample.under_value());
    const float alpha = fg.alpha * .55f * sample.coverage;
    const float eff_trans = PB::Color::crossing_transmission(
        sample.coverage, .55f, sample.under_transmission());
    const float bg_alpha =
        bg.alpha * .55f * sample.under_coverage() * eff_trans;
    const float zb = sample.top_z_blend();
    const float w_top = alpha * (1.0f - 0.5f * (1.0f - zb) * bg_alpha);
    const float w_bot = bg_alpha * (1.0f - 0.5f * (1.0f + zb) * alpha);
    const float combined = w_top + w_bot;
    HS_EXPECT_NEAR(color.alpha, combined, 1e-6f);
    HS_EXPECT_EQ(color.color,
                 blend_alpha(w_top / combined)(bg.color, fg.color));
    const auto probe = [&](int mode) {
      return PB::Source::sample_strands(
          input, prepared, &metrics, [&](float value, const Fragment &hit) {
            switch (mode) {
            case 1:
              return hit.v0;
            case 2:
              return math::wrap_t(hit.v1 / math::TWO_PI_F);
            case 3:
              return math::wrap_t(.137f * hit.v3);
            default:
              return value;
            }
          });
    };
    HS_EXPECT_TRUE(layered_field_identical(sample, probe(1)));
    HS_EXPECT_NEAR(probe(2).value, math::wrap_t(a.v1 / math::TWO_PI_F), 1e-5f);
    HS_EXPECT_NEAR(probe(3).value, math::wrap_t(.137f * a.v3), 1e-5f);
    HS_EXPECT_EQ(probe(0).value, fields[top]);
  }
  HS_EXPECT_TRUE(self);
  HS_EXPECT_TRUE(distinct);
}

/** @brief Distribution controls produce monotone lighting probabilities. */
inline void test_shader_chain_probability_response() {
  using Op = In::Op::CoverageProbability;
  Op::Params params;
  const In::FrameContext ctx;
  Op::State state;
  auto prepared = Op::prepare(ctx, params, state);
  HS_EXPECT_NEAR(Op::probability(.25f, params, prepared), .25f, 1e-6f);
  params.field_min = .2f;
  params.field_max = .8f;
  params.probability_min = .1f;
  params.probability_max = .9f;
  HS_EXPECT_NEAR(Op::probability(.35f, params, prepared), .3f, 1e-6f);
  HS_EXPECT_NEAR(Op::probability(0, params, prepared), .1f, 1e-6f);
  HS_EXPECT_NEAR(Op::probability(1, params, prepared), .9f, 1e-6f);
  std::swap(params.field_min, params.field_max);
  std::swap(params.probability_min, params.probability_max);
  HS_EXPECT_NEAR(Op::probability(.35f, params, prepared), .3f, 1e-6f);
  params.field_min = params.field_max = .5f;
  HS_EXPECT_NEAR(Op::probability(.49f, params, prepared), .1f, 1e-6f);
  HS_EXPECT_NEAR(Op::probability(.5f, params, prepared), .9f, 1e-6f);

  params = {};
  params.distribution =
      static_cast<uint8_t>(In::Op::ProbabilityDistribution::POISSON);
  params.rate = 2;
  prepared = Op::prepare(ctx, params, state);
  HS_EXPECT_NEAR(Op::probability(.5f, params, prepared), .632120559f, 1e-6f);
  params.rate = 0;
  HS_EXPECT_EQ(Op::probability(1, params, prepared), 0);
  params.distribution =
      static_cast<uint8_t>(In::Op::ProbabilityDistribution::NORMAL);
  params.deviation = .1f;
  prepared = Op::prepare(ctx, params, state);
  HS_EXPECT_NEAR(Op::probability(.3f, params, prepared), .022749858f, 1e-6f);
  HS_EXPECT_NEAR(Op::probability(.5f, params, prepared), .5f, 1e-6f);
  params.mean = .3f;
  prepared = Op::prepare(ctx, params, state);
  HS_EXPECT_GT(Op::probability(.3f, params, prepared), .49f);

  for (uint8_t distribution = 0;
       distribution < std::size(Op::Params::DISTRIBUTIONS); ++distribution)
    for (float deviation : {.01f, .2f, 1.0f})
      for (float mean : {0.0f, .5f, 1.0f}) {
        params.distribution = distribution;
        params.deviation = deviation;
        params.mean = mean;
        params.rate = 16;
        prepared = Op::prepare(ctx, params, state);
        float previous = 0;
        for (int step = 0; step <= 100; ++step) {
          const float probability =
              Op::probability(step * .01f, params, prepared);
          HS_EXPECT_TRUE(std::isfinite(probability));
          HS_EXPECT_GE(probability, previous);
          HS_EXPECT_LE(probability, 1);
          previous = probability;
        }
      }
}

/** @brief Masks match event rates, reroll per frame and survive migration. */
inline void test_shader_chain_probability_mask() {
  using Op = In::Op::CoverageProbability;
  const In::FrameContext ctx;
  const In::InstanceId ID{"sparkles", Op::ID,
                          In::instance_hash("sparkles", Op::ID)};
  Op::State state;
  Op::init(state, ID);
  for (uint8_t distribution = 0;
       distribution < std::size(Op::Params::DISTRIBUTIONS); ++distribution) {
    Op::Params params;
    params.distribution = distribution;
    params.rate = 2;
    const bool POISSON =
        distribution ==
        static_cast<uint8_t>(In::Op::ProbabilityDistribution::POISSON);
    const float EXPECTED = POISSON ? .632120559f : .5f;
    const auto prepared = Op::prepare(ctx, params, state);
    Op::advance(state, params);
    const auto next = Op::prepare(ctx, params, state);
    auto seeded_params = params;
    seeded_params.seed = 1;
    const auto seeded = Op::prepare(ctx, seeded_params, state);
    size_t lit = 0;
    size_t changed = 0;
    size_t stream_changed = 0;
    constexpr size_t POINTS = 8192;
    for (size_t index = 0; index < POINTS; ++index) {
      const float ANGLE = math::TWO_PI_F * float(index) / float(POINTS);
      const PB::FieldSample INPUT{.5f, .6f, {cosf(ANGLE), sinf(ANGLE), 0}, 3};
      const auto output = Op::run(INPUT, ctx, params, prepared);
      HS_EXPECT_TRUE(output.coverage == 0 || output.coverage == INPUT.coverage);
      HS_EXPECT_EQ(output.value, INPUT.value);
      HS_EXPECT_EQ(output.path_length, INPUT.path_length);
      HS_EXPECT_EQ(output.sphere.x, INPUT.sphere.x);
      HS_EXPECT_EQ(output.sphere.y, INPUT.sphere.y);
      HS_EXPECT_EQ(output.sphere.z, INPUT.sphere.z);
      HS_EXPECT_TRUE(
          field_identical(output, Op::run(INPUT, ctx, params, prepared)));
      lit += output.coverage > 0;
      const auto following = Op::run(INPUT, ctx, params, next);
      changed += output.coverage != following.coverage;
      stream_changed += following.coverage !=
                        Op::run(INPUT, ctx, seeded_params, seeded).coverage;
      auto blocked = INPUT;
      blocked.coverage = 0;
      HS_EXPECT_EQ(Op::run(blocked, ctx, params, prepared).coverage, 0);
    }
    HS_EXPECT_NEAR(float(lit) / float(POINTS), EXPECTED, .025f);
    HS_EXPECT_GT(changed, POINTS / 4);
    HS_EXPECT_GT(stream_changed, POINTS / 4);
    Op::State migrated;
    HS_EXPECT_EQ(Op::migrate(migrated, state, ID), In::Status::OK);
    HS_EXPECT_EQ(migrated.frame, state.frame);
    HS_EXPECT_EQ(migrated.seed, state.seed);
    const auto saved = In::RuntimeStateCodec<Op::State>::capture(state);
    HS_EXPECT_TRUE(std::holds_alternative<In::ProbabilityClockSnapshot>(saved));
    Op::advance(state, params);
    HS_EXPECT_TRUE(In::RuntimeStateCodec<Op::State>::restore(state, saved));
    HS_EXPECT_EQ(state.frame, migrated.frame);
    HS_EXPECT_EQ(state.seed, migrated.seed);
    const auto interval = In::Op::temporal_interval(Op::State{}, state);
    for (float fraction : {0.0f, .5f, 1.0f}) {
      auto column = state;
      In::Op::temporal_sample(column, interval, params, fraction);
      HS_EXPECT_EQ(column.frame, state.frame);
      HS_EXPECT_EQ(column.seed, state.seed);
    }
  }
  Op::Params params;
  const auto prepared = Op::prepare(ctx, params, state);
  HS_EXPECT_EQ(Op::run({0, 1, math::X_AXIS, 0}, ctx, params, prepared).coverage,
               0);
  HS_EXPECT_EQ(Op::run({1, 1, math::X_AXIS, 0}, ctx, params, prepared).coverage,
               1);
  state.frame = UINT32_MAX;
  Op::advance(state, params);
  HS_EXPECT_EQ(state.frame, 0u);
}

// --- field-op mirrors -----------------------------------------------------

/** Mirror frame for the FIELD endomorphism batch. */
struct FieldMirrorFrame {
  /// Contour parameters.
  In::Op::IsoContourChainParams iso;
  /// Band parameters.
  In::Op::SmoothBandsChainParams bands;
  /// Cutout parameters.
  In::Op::ValueCutoutChainParams cutout;
};

/// Binding for the reference field stages.
struct FieldMirrorBinding {
  /// Shared reference frame.
  using FrameState = FieldMirrorFrame;
  /// Uninstrumented reference stages.
  using Instrumentation = PB::NoInstrumentation;
};

/// Contour transfer provider.
struct IsoContourFieldMirror {
  /// Reference stage binding.
  using Binding = FieldMirrorBinding;
  /// Frame supplying the stage parameters.
  using FrameState = FieldMirrorFrame;
  /// @param frame Reference frame.
  /// @return Contour level.
  static float iso_level(const FieldMirrorFrame &frame) {
    return frame.iso.iso_level;
  }
  /// @param frame Reference frame.
  /// @return Contour width.
  static float iso_width(const FieldMirrorFrame &frame) {
    return frame.iso.iso_width;
  }
};

/// Smooth band transfer provider.
struct SmoothBandsFieldMirror {
  /// Reference stage binding.
  using Binding = FieldMirrorBinding;
  /// Frame supplying the stage parameters.
  using FrameState = FieldMirrorFrame;
  /// @param frame Reference frame.
  /// @return Band count.
  static float band_count(const FieldMirrorFrame &frame) {
    return frame.bands.band_count;
  }
  /// @param frame Reference frame.
  /// @return Band phase.
  static float band_phase(const FieldMirrorFrame &frame) {
    return frame.bands.band_phase;
  }
};

/// Value cutout coverage provider.
struct ValueCutoutFieldMirror {
  /// Reference stage binding.
  using Binding = FieldMirrorBinding;
  /// Frame supplying the stage parameters.
  using FrameState = FieldMirrorFrame;
  /// @param frame Reference frame.
  /// @return Cutout threshold.
  static float cutout_threshold(const FieldMirrorFrame &frame) {
    return frame.cutout.cutout_threshold;
  }
  /// @param frame Reference frame.
  /// @return Cutout transition softness.
  static float cutout_softness(const FieldMirrorFrame &frame) {
    return frame.cutout.cutout_softness;
  }
};

/// @brief Compiles and advances a chain with a field operator at index three.
/// @tparam OpParams Field operator parameter block.
/// @param program Destination interpreter.
/// @param op_id Field operator identifier.
/// @param frames Number of advances.
/// @param set Parameter values applied to each block.
/// @return Whether compilation succeeded.
template <typename OpParams>
inline bool arm_field_op_chain(In::ChainProgram &program, const char *op_id,
                               int frames, ValueSet set) {
  const In::ChainEntryRequest chain[] = {
      {"camera", "sphere.rotate.v2"},
      {"project", "project.stereographic.v2"},
      {"sample", "sample.grid.v4"},
      {"op", op_id},
      {"colorize", "colorize.generated-palette.v4"},
  };
  return arm_chain<In::Op::RotateChainParams, In::Op::ProjectChainParams,
                   In::Op::GridSampleParams, OpParams,
                   In::Op::GeneratedPaletteParams>(program, chain, frames, set);
}

/** @brief Value transfers map each layer independently and preserve its geometry. */
inline void test_shader_chain_transfer_underlay() {
  PB::LayeredFieldSample sample{.23f, .6f, math::X_AXIS, .25f};
  sample.set_underlay(.47f, .8f, .4f);
  sample.set_underlay2(.81f, .9f, .3f, .7f);
  sample.set_top_z_blend(.2f);
  const auto check = [&](auto op) {
    HS_CONTEXT(decltype(op)::ID);
    const auto transfer = [&](float value) {
      return op
          .run(PB::FieldSample{value, 1.0f, math::X_AXIS, 0.0f}, {}, {}, {})
          .value;
    };
    auto expected = sample;
    expected.value = transfer(sample.value);
    expected.under_value_q16 = frac_to_q16(transfer(sample.under_value()));
    expected.under2_value_q16 = frac_to_q16(transfer(sample.under2_value()));
    HS_EXPECT_TRUE(
        layered_field_identical(op.run(sample, {}, {}, {}), expected));
  };
  check(In::Op::TransferRidge{});
  check(In::Op::TransferIsoContour{});
  check(In::Op::TransferSmoothBands{});
}

/** @brief A cut layer contributes neither color nor crossing shadow. */
inline void test_shader_chain_cutout_underlay() {
  using Op = In::Op::CoverageValueCutout;
  Op::Params params;
  params.cutout_threshold = 0.5f;
  params.cutout_softness = 0.0f;
  PB::Color::GeneratedPaletteState palette{};
  palette.mapping = PB::Color::PaletteMappingWeights::single(
      PB::Color::PaletteMapping::LINEAR);
  palette.palette = shared_resources().context().palettes[0];
  palette.mapping_frequency = 1;
  for (int cut = 0; cut < 3; ++cut) {
    PB::LayeredFieldSample sample{cut == 0 ? .2f : .65f, .6f, math::X_AXIS,
                                  .25f};
    sample.set_underlay(cut == 1 ? .1f : .8f, .8f, .4f);
    sample.set_underlay2(cut == 2 ? .3f : .95f, .9f, .3f, .7f);
    sample.set_top_z_blend(.2f);
    auto expected = sample;
    if (cut == 0) {
      expected.coverage = 0;
      expected.under_transmission_q16 = expected.under2_trans0_q16 = 65535u;
      expected.top_z_blend_q16 = 65535u;
    } else if (cut == 1) {
      expected.under_coverage_q16 = 0;
      expected.under2_trans1_q16 = 65535u;
    } else {
      expected.under2_coverage_q16 = 0;
    }
    for (float opacity : {1.0f, .55f}) {
      palette.opacity_low = palette.opacity_high = opacity;
      const auto actual = Op::run(sample, {}, params, {});
      const auto got =
          PB::Color::apply_generated_palette(actual, palette).color;
      const auto want =
          PB::Color::apply_generated_palette(expected, palette).color;
      HS_EXPECT_EQ(got.color, want.color);
      HS_EXPECT_NEAR(got.alpha, want.alpha, 1e-6f);
    }
  }
}

/** @brief Uniform attenuation scales each layer and its crossing shadows. */
inline void test_shader_chain_uniform_coverage() {
  PB::LayeredFieldSample sample{.23f, .6f, math::X_AXIS, .25f};
  sample.set_underlay(.47f, .8f, .4f);
  sample.set_underlay2(.81f, .9f, .3f, .7f);
  sample.set_top_z_blend(.2f);

  const auto half = PB::Kernel::coverage(sample, .5f);
  HS_EXPECT_EQ(half.coverage, .3f);
  HS_EXPECT_NEAR(half.under_coverage(), .4f, Q16_TO_UNIT);
  HS_EXPECT_NEAR(half.under2_coverage(), .45f, Q16_TO_UNIT);
  HS_EXPECT_NEAR(half.under_transmission(), .7f, Q16_TO_UNIT);
  HS_EXPECT_NEAR(half.under2_trans0(), .65f, Q16_TO_UNIT);
  HS_EXPECT_NEAR(half.under2_trans1(), .85f, Q16_TO_UNIT);
  HS_EXPECT_EQ(half.top_z_blend_q16, sample.top_z_blend_q16);
  HS_EXPECT_TRUE(
      layered_field_identical(PB::Kernel::coverage(sample, 1.0f), sample));
}

/** @brief Probability coverage gates all layers with a single draw. */
inline void test_shader_chain_probability_underlay() {
  using Op = In::Op::CoverageProbability;
  auto fixture = std::make_unique<ProgramFixture>();
  auto &program = fixture->program;
  if (!arm_field_op_chain<Op::Params>(program, Op::ID, 0, ValueSet::DEFAULTS))
    return;
  const In::FrameContext ctx = shared_resources().context();
  program.prepare(ctx);

  PB::LayeredFieldSample sample{1.0f, 0.6f, math::X_AXIS, 0.25f};
  sample.set_underlay(0.3f, 0.8f);
  const auto lit = run_entry<PB::LayeredFieldSample>(program, ctx, 3, sample);
  HS_EXPECT_TRUE(layered_field_identical(lit, sample));

  PB::LayeredFieldSample shadow{0.0f, 0.0f, math::X_AXIS, 0.25f};
  shadow.set_underlay(1.0f, 1.0f, 0.8f);
  shadow.set_underlay2(0.0f, 1.0f);
  const auto middle =
      run_entry<PB::LayeredFieldSample>(program, ctx, 3, shadow);
  HS_EXPECT_TRUE(layered_field_identical(middle, shadow));
  shadow.set_underlay_caster(0.0f);
  shadow.set_underlay2(1.0f, 1.0f, 0.8f, 0.5f);
  const auto bottom =
      run_entry<PB::LayeredFieldSample>(program, ctx, 3, shadow);
  HS_EXPECT_TRUE(layered_field_identical(bottom, shadow));

  sample.value = 0.5f;
  sample.set_underlay2(0.7f, 0.4f, 0.2f, 0.5f);
  sample.set_top_z_blend(.2f);
  const auto expect_masked = [&](const PB::LayeredFieldSample &result) {
    auto masked = sample;
    masked.coverage = 0.0f;
    masked.under_coverage_q16 = masked.under2_coverage_q16 = 0;
    masked.under_transmission_q16 = masked.under2_trans0_q16 =
        masked.under2_trans1_q16 = masked.top_z_blend_q16 = 65535u;
    HS_EXPECT_TRUE(layered_field_identical(result, masked));
  };
  constexpr int PROBES = 512;
  int passed = 0;
  for (int i = 0; i < PROBES; ++i) {
    sample.sphere = math::fib_spiral(PROBES, 0.5f, i);
    const auto result =
        run_entry<PB::LayeredFieldSample>(program, ctx, 3, sample);
    if (layered_field_identical(result, sample))
      ++passed;
    else
      expect_masked(result);
  }
  HS_EXPECT_GT(passed, 0);
  HS_EXPECT_LT(passed, PROBES);

  sample.value = 0.0f;
  expect_masked(run_entry<PB::LayeredFieldSample>(program, ctx, 3, sample));
}

/// @param program Prepared field chain.
/// @param ctx Frame resources.
/// @param view Seed direction.
/// @return Field sample entering the operator at index three.
inline PB::FieldSample field_input(In::ChainProgram &program,
                                   const In::FrameContext &ctx,
                                   const math::Vector &view) {
  return run_entry<PB::FieldSample>(program, ctx, 2,
                                    projected_input(program, ctx, view));
}

/// @param program Chain with a field operator at index three.
/// @return Reference parameters for that operator.
inline FieldMirrorFrame field_mirror(In::ChainProgram &program) {
  FieldMirrorFrame mirror;
  const In::OperatorDescriptor &op = *program.ops()[3].op;
  const std::string_view id{op.operator_id};
  if (id == In::Op::TransferIsoContour::ID)
    mirror.iso = param_as<In::Op::IsoContourChainParams>(program, 3);
  else if (id == In::Op::TransferSmoothBands::ID)
    mirror.bands = param_as<In::Op::SmoothBandsChainParams>(program, 3);
  else if (id == In::Op::CoverageValueCutout::ID)
    mirror.cutout = param_as<In::Op::ValueCutoutChainParams>(program, 3);
  return mirror;
}

/// @brief Checks field operator parity across the view sweep.
/// @tparam BoundStage Reference field stage.
/// @param program Chain with the field operator at index three.
/// @param ctx Frame resources.
template <typename BoundStage>
inline void expect_field_op_parity(In::ChainProgram &program,
                                   const In::FrameContext &ctx) {
  program.prepare(ctx);
  expect_op_parity<BoundStage>(
      program, ctx, 3, field_mirror(program),
      [&](const math::Vector &view) { return field_input(program, ctx, view); },
      field_identical);
}

/// @brief Checks one field operator against its bound stage.
/// @tparam BoundStage Reference stage.
/// @tparam OpParams Operator parameter block.
/// @param op_id Interpreter operator identifier.
/// @param set Parameter values to exercise.
template <typename BoundStage, typename OpParams>
inline void run_field_parity(const char *op_id, ValueSet set) {
  auto fixture = std::make_unique<ProgramFixture>();
  In::ChainProgram &program = fixture->program;
  if (!arm_field_op_chain<OpParams>(program, op_id, 4, set))
    return;
  const In::FrameContext ctx = shared_resources().context();
  expect_field_op_parity<BoundStage>(program, ctx);
  program.clear();
}

/// Interpreted field operators agree with their bound stages.
inline void test_shader_chain_parity_field_ops() {
  for_each_value_set([&](ValueSet set) {
    run_field_parity<typename PB::Stage::Transfer<PB::Transfer::Ridge>::
                         template Bind<FieldMirrorBinding>,
                     PB::Transfer::NoValueParams>(In::Op::TransferRidge::ID,
                                                  set);
    run_field_parity<
        typename PB::Stage::Transfer<PB::Transfer::IsoContour<
            IsoContourFieldMirror>>::template Bind<FieldMirrorBinding>,
        In::Op::IsoContourChainParams>(In::Op::TransferIsoContour::ID, set);
    run_field_parity<
        typename PB::Stage::Transfer<PB::Transfer::SmoothBands<
            SmoothBandsFieldMirror>>::template Bind<FieldMirrorBinding>,
        In::Op::SmoothBandsChainParams>(In::Op::TransferSmoothBands::ID, set);
    run_field_parity<
        typename PB::Stage::ApplyCoverage<PB::ValueCoverage::ValueCutout<
            ValueCutoutFieldMirror>>::template Bind<FieldMirrorBinding>,
        In::Op::ValueCutoutChainParams>(In::Op::CoverageValueCutout::ID, set);
  });
}

} // namespace hs_test::shader_chain_tests
