/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file
 * @brief Pullback modulation-source tests. */

#include "tests/pullback/color/fixture.h"
#include "core/render/pullback/stationary_cubic_noise.h"

namespace hs_test::pullback_tests {

/** @brief Direct unit-scale noise specializes only its phase-zero transform. */
inline void test_direct_noise_origin_binding() {
  using namespace Pullback::Modulation;
  Config recipe;
  recipe.source = Pattern::SourceKind::NOISE;
  recipe.evaluation = Pattern::Evaluation::DIRECT;
  Resources<false> resources;
  for (int change = 0; change < 4; ++change) {
    auto config = recipe;
    if (change == 1)
      config.noise.scale = 1.5f;
    if (change == 2)
      config.noise.variant = Pattern::NoiseVariant::OCTAVE_CONTOUR;
    auto state = init(config);
    if (change == 3)
      state.phase.phase_turns = 0.25f;
    const auto &prepared = resources.prepare(config, state);
    HS_EXPECT_EQ(prepared.evaluate == Detail::sample_unit_noise_origin,
                 change == 0);
    for (const auto &v :
         {math::X_AXIS, -math::Y_AXIS, math::Vector{0.37f, -0.58f, 0.81f}}) {
      const auto d = Pattern::SphereDirection::from(v);
      const auto &noise = std::get<0>(prepared.source);
      HS_EXPECT_EQ(
          sample(prepared, d),
          Pattern::bounded_scalar(Pattern::SphereNoise::sample(d, noise)));
    }
  }
}

/** @brief Immutable stationary tables retain identity across control edits. */
inline void test_stationary_noise_table_identity() {
  using namespace Pullback::Modulation;
  Config base;
  base.enabled = true;
  base.source = Pattern::SourceKind::NOISE;
  base.evaluation = Pattern::Evaluation::DIRECT;
  base.seed = Pullback::HUE_NOISE_SEED;
  StationaryCubicNoise cache, other_cache;
  Resources<false> owner;
  const auto bind = [&](const Config &config, const Prepared *retained,
                        float phase = 0.0f) -> Prepared & {
    auto clock = init(config);
    clock.phase.phase_turns = phase;
    owner.prepare(config, clock);
    cache.bind(owner.prepared, retained);
    return owner.prepared;
  };
  auto &current = bind(base, nullptr);
  HS_EXPECT_TRUE(current.evaluate == StationaryCubicNoise::sample);
  Prepared retained;
  retain(&current, retained, {});
  const auto coordinate = Pattern::sphere_face_coordinate(2, 0.24f, -0.71f);
  const float original = sample(retained, coordinate);
  HS_EXPECT_EQ(original,
               Pattern::bounded_scalar(retained.immutable_table->sample_tap(
                   retained, Pattern::prepare_sphere_lut_sample(coordinate))));
  auto edit = base;
  edit.mechanic.amount += 0.15f;
  edit.mechanic.kind = ColorModulation::Mechanic::OPACITY;
  bind(edit, &retained);
  HS_EXPECT_TRUE(same_direct_sample(retained, current));
  HS_EXPECT_EQ(sample(current, coordinate), original);

  ++edit.seed;
  edit.noise.scale = 1.01f;
  for (int frame = 0; frame < 4; ++frame) {
    bind(edit, &retained, 0.25f);
    HS_EXPECT_TRUE(current.immutable_table == nullptr);
    HS_EXPECT_EQ(sample(retained, coordinate), original);
    HS_EXPECT_FALSE(same_direct_sample(retained, current));
  }
  for (int frame = 0; frame < 6; ++frame) {
    bind(frame % 2 ? edit : base, nullptr, 0.25f);
    HS_EXPECT_TRUE(current.immutable_table == nullptr);
  }
  bind(edit, nullptr, 0.25f);
  HS_EXPECT_TRUE(current.immutable_table == &cache);
  const float rebaked = sample(current, coordinate);
  HS_EXPECT_NEAR(
      rebaked,
      Pattern::SphereNoise::sample(coordinate, std::get<0>(current.source)),
      0.005f);
  HS_EXPECT_TRUE(rebaked != original);
  retain(&current, retained, {});
  for (int change = 0; change < 4; ++change) {
    auto params = edit;
    if (change == 0)
      params.enabled = false;
    if (change == 1)
      params.noise.speed = 0.0002f;
    if (change == 2)
      params.noise.scale = 8.0f;
    if (change == 3)
      params.noise.variant = Pattern::NoiseVariant::OCTAVE_CONTOUR;
    bind(params, &retained, 0.25f);
    HS_EXPECT_TRUE(current.immutable_table == nullptr);
    HS_EXPECT_EQ(sample(current, coordinate),
                 Pattern::bounded_scalar(Pattern::SphereNoise::sample(
                     coordinate, std::get<0>(current.source))));
    HS_EXPECT_EQ(sample(retained, coordinate), rebaked);
  }
  bind(edit, &retained, 0.25f);
  HS_EXPECT_TRUE(same_direct_sample(retained, current));
  owner.prepare(base, init(base));
  other_cache.bind(current, nullptr);
  HS_EXPECT_FALSE(same_direct_sample(retained, current));
  owner.prepare(base, init(base));
  std::get<0>(current.source).noise.SetSeed(base.seed + 1);
  cache.bind(current, &retained);
  HS_EXPECT_TRUE(current.immutable_table == nullptr);
  bind(base, nullptr);
  auto custom = [](const Prepared &p, const Pattern::SphereDirection &) {
    return p.config.mechanic.amount;
  };
  retained.evaluate = custom;
  current.evaluate = custom;
  current.config.mechanic.amount += 0.1f;
  HS_EXPECT_FALSE(same_direct_sample(retained, current));
}

/** @brief Compares cubic face interiors, edges and corners with direct hue noise. */
inline void test_stationary_cubic_noise_accuracy() {
  using namespace Pullback::Modulation;
  Config config;
  config.evaluation = Pattern::Evaluation::DIRECT;
  config.seed = Pullback::HUE_NOISE_SEED;
  Resources<false> owner;
  StationaryCubicNoise cache;
  for (int variant = 0; variant < 4; ++variant) {
    HS_CONTEXT("variant", variant);
    auto clock = init(config);
    if (variant == 1)
      ++config.seed;
    if (variant == 2)
      config.noise.scale = StationaryCubicNoise::MAX_SCALE;
    if (variant == 3)
      clock.phase.phase_turns = 0.19f;
    const auto exact = owner.prepare(config, clock);
    cache.bind(owner.prepared, nullptr);
    if (variant != 0) {
      HS_EXPECT_TRUE(owner.prepared.immutable_table == nullptr);
      owner.prepare(config, clock);
      cache.bind(owner.prepared, nullptr);
    }
    HS_EXPECT_TRUE(owner.prepared.immutable_table == &cache);
    double total = 0.0;
    float maximum = 0.0f;
    for (int face = 0; face < 6; ++face)
      for (int y = 0; y <= 37; ++y)
        for (int x = 0; x <= 37; ++x) {
          const auto direction = Pattern::sphere_face_coordinate(
              face, (2 * x - 37) / 37.0f, (2 * y - 37) / 37.0f);
          const float error = fabsf(sample(exact, direction) -
                                    sample(owner.prepared, direction));
          total += error;
          maximum = std::max(maximum, error);
        }
    HS_EXPECT_LT(total / (6 * 38 * 38), 0.0002);
    HS_EXPECT_LT(maximum, variant == 0 ? 0.005f : 0.008f);
  }
}

/** @brief Neighboring cubic cells agree along their shared edges. */
inline void test_stationary_cubic_noise_shared_edges() {
  using namespace Pullback::Modulation;
  Config config;
  config.evaluation = Pattern::Evaluation::DIRECT;
  config.seed = Pullback::HUE_NOISE_SEED;
  Resources<false> owner;
  StationaryCubicNoise cache;
  owner.prepare(config, init(config));
  cache.bind(owner.prepared, nullptr);
  HS_EXPECT_TRUE(owner.prepared.immutable_table == &cache);

  constexpr int CELLS = StationaryCubicNoise::CELLS_PER_EDGE;
  constexpr float MAX_JUMP = 2.0e-6f;
  auto at = [&](int cell, float u, float v) {
    return StationaryCubicNoise::sample_byte_tap(
        owner.prepared, {0, static_cast<uint16_t>(cell), u, v});
  };
  for (int face = 0; face < 6; ++face) {
    for (int y = 0; y < CELLS; ++y)
      for (int x = 0; x < CELLS; ++x) {
        const int cell = (face * CELLS + y) * CELLS + x;
        for (const float fraction : {0.125f, 0.25f, 0.5f, 0.75f, 0.875f}) {
          if (x + 1 < CELLS)
            HS_EXPECT_NEAR(at(cell, 1.0f, fraction),
                           at(cell + 1, 0.0f, fraction), MAX_JUMP);
          if (y + 1 < CELLS)
            HS_EXPECT_NEAR(at(cell, fraction, 1.0f),
                           at(cell + CELLS, fraction, 0.0f), MAX_JUMP);
        }
      }

    for (const float side : {-1.0f, 1.0f})
      for (const bool vertical : {false, true}) {
        const float outside = side * 1.01f;
        const int neighbor =
            math::project_cube_face(
                math::cube_face_point(face, vertical ? outside : 0.0f,
                                      vertical ? 0.0f : outside))
                .face;
        const math::Vector origin = math::cube_face_point(neighbor, 0.0f, 0.0f);
        const auto u_axis =
            math::cube_face_point(neighbor, 1.0f, 0.0f) - origin;
        const auto v_axis =
            math::cube_face_point(neighbor, 0.0f, 1.0f) - origin;
        for (int i = 0; i < CELLS * 4; ++i) {
          const float along = (2.0f * i + 1.0f) / (CELLS * 4) - 1.0f;
          const float u = vertical ? side : along;
          const float v = vertical ? along : side;
          const auto point = math::cube_face_point(face, u, v);
          const auto first = Pattern::prepare_sphere_lut_face(face, u, v);
          const auto second = Pattern::prepare_sphere_lut_face(
              neighbor, math::dot(point, u_axis), math::dot(point, v_axis));
          HS_EXPECT_NEAR(
              StationaryCubicNoise::sample_byte_tap(owner.prepared, first),
              StationaryCubicNoise::sample_byte_tap(owner.prepared, second),
              MAX_JUMP);
        }
      }
  }
}

/** @brief Direct endpoint sharing respects prepared generators and opaque samplers. */
inline void test_direct_modulation_sample_identity() {
  using namespace Pullback::Modulation;
  Config config;
  config.source = Pattern::SourceKind::NOISE;
  config.evaluation = Pattern::Evaluation::DIRECT;
  Resources<false> resources;
  Prepared first = resources.prepare(config, init(config));
  auto second = first;
  second.config.mechanic.amount = first.config.mechanic.amount + 0.125f;
  HS_EXPECT_TRUE(same_direct_sample(first, second));
  auto &generator = std::get<0>(second.source).noise;
  const auto original = generator;
  generator.SetDomainWarpAmp(0.25f);
  generator.SetFractalOctaves(5);
  HS_EXPECT_TRUE(same_direct_sample(first, second));
  generator.SetFrequency(0.5f);
  HS_EXPECT_FALSE(same_direct_sample(first, second));
  generator = original;
  generator.SetRotationType3D(FastNoiseLite::RotationType3D_ImproveXYPlanes);
  HS_EXPECT_FALSE(same_direct_sample(first, second));
  generator = original;
  std::get<0>(second.source).noise.SetSeed(config.seed + 1);
  HS_EXPECT_FALSE(same_direct_sample(first, second));
  HS_EXPECT_FALSE(same_endpoint_sample(first, second));
  const auto evaluate = [](const Prepared &source,
                           const Pattern::SphereDirection &) {
    return source.cube.data[0] * (1.0f / 127.0f);
  };
  const int8_t low = -96, high = 96;
  first.evaluate = evaluate;
  first.cube.data = &low;
  second = first;
  HS_EXPECT_TRUE(same_direct_sample(first, first));
  HS_EXPECT_FALSE(same_direct_sample(first, second));

  config.source = Pattern::SourceKind::DIRECTIONAL_SINE;
  Prepared opaque = resources.prepare(config, init(config));
  opaque.evaluate = evaluate;
  opaque.cube.data = &low;
  auto copy = opaque;
  HS_EXPECT_TRUE(same_direct_sample(opaque, copy));
  copy.cube.data = &high;
  const auto direction = Pattern::SphereDirection::from_unit(math::Y_AXIS);
  HS_EXPECT_TRUE(sample(opaque, direction) < sample(copy, direction));
  HS_EXPECT_FALSE(same_direct_sample(opaque, copy));
  HS_EXPECT_FALSE(same_endpoint_sample(opaque, copy));
  copy = opaque;
  copy.config.mechanic.amount += 0.125f;
  HS_EXPECT_FALSE(same_direct_sample(opaque, copy));
  CubeModulationPair cubes;
  HS_EXPECT_FALSE(same_endpoint_sample(cubes.previous, cubes.current));
  cubes.previous_cube = cubes.current_cube;
  HS_EXPECT_TRUE(same_endpoint_sample(cubes.previous, cubes.current));
}

/** @brief Paired cube samples preserve individual samplers and custom dispatch. */
inline void test_pullback_modulation_paired_samples() {
  using namespace Pullback;
  CubeModulationPair cubes;
  auto &previous = cubes.previous;
  auto &current = cubes.current;
  std::array<float, Pattern::SphereLutView::SIZE> linear_cube;
  for (size_t i = 0; i < linear_cube.size(); ++i)
    linear_cube[i] = 0.5f * cubes.current_cube[i] + 31.25f;
  const auto probe = Pattern::SphereDirection::from_unit(math::Y_AXIS);
  const float byte_sample = Modulation::sample(current, probe);
  current.cube.linear_data = linear_cube.data();
  HS_EXPECT_TRUE(Modulation::sample(current, probe) != byte_sample);
  for (bool floats : {false, true}) {
    current.cube.linear_data = floats ? linear_cube.data() : nullptr;
    for (int x = -3; x <= 3; ++x)
      for (int y = -3; y <= 3; ++y)
        for (int z = -3; z <= 3; ++z) {
          if (x == 0 && y == 0 && z == 0)
            continue;
          const auto direction =
              Pattern::SphereDirection::admit(math::Vector(x, y, z));
          const auto pair =
              Modulation::sample_pair(previous, current, direction);
          HS_EXPECT_EQ(pair.first, Modulation::sample(previous, direction));
          HS_EXPECT_EQ(pair.second, Modulation::sample(current, direction));
        }
  }
  PhaseTurnsSource::calls = 0;
  previous.evaluate = current.evaluate = PhaseTurnsSource::evaluate;
  previous.state.phase.phase_turns = -2.0f;
  current.state.phase.phase_turns = 3.0f;
  const auto pair = Modulation::sample_pair(
      previous, current, Pattern::SphereDirection::from_unit(math::Y_AXIS));
  HS_EXPECT_EQ(PhaseTurnsSource::calls, 2);
  HS_EXPECT_EQ(pair.first, -1.0f);
  HS_EXPECT_EQ(pair.second, 1.0f);
}

/** @brief Modulation identities retain common and selected inputs only. */
inline void test_pullback_modulation_field_identity() {
  using namespace Pullback::Modulation;
  using Pattern::SourceKind;
  Config config;
  config.version = 7;
  config.evaluation = Pattern::Evaluation::DIRECT;
  config.noise.scale = 2.0f;
  config.sine.frequency = 3.0f;
  config.interference.frequency_b = 4.0f;
  config.grid.offset_b = 0.5f;
  config.seed = 123;
  const State STATE{SourceKind::NOISE, 1, {0.25f}, true};
  for (SourceKind source :
       {SourceKind::NOISE, SourceKind::DIRECTIONAL_SINE,
        SourceKind::SPHERE_INTERFERENCE, SourceKind::SPHERE_SMOOTH_GRID,
        SourceKind::DISPLACEMENT}) {
    config.source = source;
    const FieldIdentity identity = field_identity(config, STATE);
    HS_EXPECT_EQ(identity.source, source);
    HS_EXPECT_EQ(identity.version, 7);
    HS_EXPECT_EQ(identity.evaluation, Pattern::Evaluation::DIRECT);
    HS_EXPECT_EQ(identity.phase, Pattern::PhaseState{0.25f});
    HS_EXPECT_EQ(identity.bake_layout_version,
                 Pattern::SphereLutView::LAYOUT_VERSION);
    HS_EXPECT_EQ(identity.seed, source == SourceKind::NOISE ? 123 : 0);
    HS_EXPECT_EQ(identity.noise, source == SourceKind::NOISE
                                     ? config.noise
                                     : Pattern::NoiseParams{});
    HS_EXPECT_EQ(identity.sine, source == SourceKind::DIRECTIONAL_SINE
                                    ? config.sine
                                    : Pattern::SineParams{});
    HS_EXPECT_EQ(identity.interference,
                 source == SourceKind::SPHERE_INTERFERENCE
                     ? config.interference
                     : Pattern::InterferenceParams{});
    HS_EXPECT_EQ(identity.grid, source == SourceKind::SPHERE_SMOOTH_GRID
                                    ? config.grid
                                    : Pattern::GridParams{});
  }
  config.source = static_cast<SourceKind>(255);
  const FieldIdentity unknown = field_identity(config, STATE);
  HS_EXPECT_EQ(unknown.source, static_cast<SourceKind>(255));
  HS_EXPECT_EQ(unknown.version, 7);
  HS_EXPECT_EQ(unknown.evaluation, Pattern::Evaluation::DIRECT);
  HS_EXPECT_EQ(unknown.phase, STATE.phase);
  HS_EXPECT_EQ(unknown.noise, Pattern::NoiseParams{});
  HS_EXPECT_EQ(unknown.sine, Pattern::SineParams{});
  HS_EXPECT_EQ(unknown.interference, Pattern::InterferenceParams{});
  HS_EXPECT_EQ(unknown.grid, Pattern::GridParams{});
  HS_EXPECT_EQ(unknown.seed, 0);
  HS_EXPECT_EQ(unknown.bake_layout_version,
               Pattern::SphereLutView::LAYOUT_VERSION);
}

/** @brief Modulation equality distinguishes field inputs from dormant controls. */
inline void test_pullback_modulation_field_equality() {
  using namespace Pullback::Modulation;
  using Pattern::SourceKind;
  for (SourceKind source :
       {SourceKind::NOISE, SourceKind::DIRECTIONAL_SINE,
        SourceKind::SPHERE_INTERFERENCE, SourceKind::SPHERE_SMOOTH_GRID,
        SourceKind::DISPLACEMENT}) {
    Prepared baseline{};
    baseline.config.source = source;
    baseline.config.evaluation = Pattern::Evaluation::DIRECT;
    const auto expect = [&](auto change, bool equal) {
      Prepared other = baseline;
      change(other);
      HS_EXPECT_EQ(same_field(baseline, other), equal);
      HS_EXPECT_EQ(same_field(other, baseline), equal);
      HS_EXPECT_EQ(field_identity(baseline.config, baseline.state) ==
                       field_identity(other.config, other.state),
                   equal);
    };
    HS_EXPECT_TRUE(same_field(baseline, baseline));
    expect(
        [&](auto &p) {
          p.config.source = source == SourceKind::NOISE
                                ? SourceKind::DISPLACEMENT
                                : SourceKind::NOISE;
        },
        false);
    expect([](auto &p) { ++p.config.version; }, false);
    expect(
        [](auto &p) { p.config.evaluation = Pattern::Evaluation::BAKED_CUBE; },
        false);
    expect([](auto &p) { p.state.phase.phase_turns = 0.25f; }, false);
    expect([](auto &p) { ++p.config.seed; }, source != SourceKind::NOISE);
    expect([](auto &p) { p.config.noise.scale = 2.0f; },
           source != SourceKind::NOISE);
    expect([](auto &p) { p.config.noise.speed = 0.5f; },
           source != SourceKind::NOISE);
    expect([](auto &p) { p.config.sine.frequency = 2.0f; },
           source != SourceKind::DIRECTIONAL_SINE);
    expect([](auto &p) { p.config.sine.axis.x = 0.25f; },
           source != SourceKind::DIRECTIONAL_SINE);
    expect([](auto &p) { p.config.interference.frequency = 2.0f; },
           source != SourceKind::SPHERE_INTERFERENCE);
    expect([](auto &p) { p.config.interference.axis_b.z = 0.25f; },
           source != SourceKind::SPHERE_INTERFERENCE);
    expect([](auto &p) { p.config.grid.frequency = 2.0f; },
           source != SourceKind::SPHERE_SMOOTH_GRID);
    expect([](auto &p) { p.config.grid.offset_b = 0.25f; },
           source != SourceKind::SPHERE_SMOOTH_GRID);
    expect([](auto &p) { p.config.enabled = false; }, true);
    expect(
        [](auto &p) {
          p.config.mechanic.kind = ColorModulation::Mechanic::OPACITY;
        },
        true);
    expect([](auto &p) { p.config.mechanic.amount = 0.5f; }, true);
    expect([](auto &p) { p.state.source = static_cast<SourceKind>(255); },
           true);
    expect([](auto &p) { ++p.state.version; }, true);
    expect([](auto &p) { p.state.initialized = true; }, true);
  }
  Prepared unknown{};
  unknown.config.source = static_cast<SourceKind>(255);
  HS_EXPECT_FALSE(same_field(unknown, unknown));
}

} // namespace hs_test::pullback_tests
