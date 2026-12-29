/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
/** @file
 * @brief Shader-chain snapshot and restoration tests.
 */
#pragma once

#include <optional>

#include "tests/pixel_test_util.h"
#include "tests/shader_chain_fixture.h"

namespace hs_test::shader_chain_tests {

/** @brief Restoring the chain snapshot reproduces subsequent rendered frames. */
inline void test_shader_chain_snapshot_roundtrip() {
  using WB = ShaderChainWhiteBox;
  ChainSnapshot saved;
  std::array<std::array<Pixel, 96 * 20>, 5> frames;
  reset_globals();
  {
    WB::FX effect;
    effect.init();
    const In::ChainEntryRequest TOPOLOGY[] = {
        {"camera", "sphere.rotate.v2"},
        {"project", "project.stereographic.v2"},
        {"noise", "warp.vector-noise.v2"},
        {"outer", "warp.affine.v4"},
        {"sample", "sample.grid.v4"},
        {"colorize", "colorize.generated-palette.v4"},
        {"modulation", "color.modulate.v1"}};
    if (!expect_compiled(effect.set_chain(TOPOLOGY)))
      return;
    auto &program = WB::program(effect);
    param_as<In::Op::RotateChainParams>(program, 0).wander = 0.8f;
    param_as<In::Op::RotateChainParams>(program, 0).spin_speed = 0.001f;
    param_as<In::Op::GridSampleParams>(program, 4).speed = 0.02f;
    auto &layer = WB::modulation_params(effect).modulation;
    auto &color = WB::color_params(effect);
    layer.mechanic.amount = 0.7f;
    layer.noise.scale = 1.7f;
    color.palette_chroma = 0.43f;
    color.phase_oscillation_speed = 0.004f;
    layer.noise.speed = -0.0007f;
    // Advance to a fade whose display bake is still pending, past the first
    // generated palettes.
    const auto mid_fade = [&] {
      const auto bank = WB::palette_bank(effect);
      return bank.cycles[0].next_sequence > 2 && bank.cycles[1].display_dirty;
    };
    for (int frame = 0; frame < 100000 && !mid_fade(); ++frame)
      WB::advance_without_render(effect);
    HS_EXPECT_TRUE(mid_fade());
    effect.setAnimationsPaused(true);
    saved = effect.snapshot();
    HS_EXPECT_TRUE(GeneratedPaletteBank::valid_snapshot(*saved.palette_bank));
    auto clocks = *saved.palette_bank;
    clocks.cycles[1].display_dirty = !clocks.cycles[0].display_dirty;
    HS_EXPECT_TRUE(GeneratedPaletteBank::valid_snapshot(clocks));
    clocks.cycles[1].frame =
        clocks.cycles[0].frame == 0 ? 1 : clocks.cycles[0].frame - 1;
    HS_EXPECT_FALSE(GeneratedPaletteBank::valid_snapshot(clocks));
    for (size_t index = 0; index < program.ops().size(); ++index) {
      const auto &op = program.ops()[index];
      auto storage = erased_block(op.op->runtime.state.size);
      op.op->runtime.init(storage.data(),
                          {op.instance, op.op->operator_id, op.stable_hash});
      const auto captured =
          op.op->runtime.capture_state(program.state_block(index));
      HS_EXPECT_TRUE(op.op->runtime.restore_state(storage.data(), captured));
      op.op->runtime.destroy(storage.data());
    }
    HS_EXPECT_GT(saved.palette_bank->cycles[0].next_sequence, 2u);
    HS_EXPECT_TRUE(saved.palette_bank->cycles[1].display_dirty);
    for (size_t frame = 0; frame < frames.size(); ++frame) {
      effect.draw_frame();
      effect.advance_display();
      int lit = 0;
      for (int y = 0; y < 20; ++y)
        for (int x = 0; x < 96; ++x) {
          const auto pixel = effect.get_pixel(x, y);
          frames[frame][y * 96 + x] = pixel;
          lit += !is_black(pixel);
        }
      HS_EXPECT_GT(lit, 200);
    }
  }
  reset_globals();
  {
    WB::FX effect;
    effect.init();
    HS_EXPECT_EQ(effect.restore_snapshot(saved),
                 ChainSnapshotRestoreResult::APPLIED);
    HS_EXPECT_TRUE(effect.animations_paused());
    for (size_t frame = 0; frame < frames.size(); ++frame) {
      effect.draw_frame();
      effect.advance_display();
      for (int y = 0; y < 20; ++y)
        for (int x = 0; x < 96; ++x) {
          const auto expected = frames[frame][y * 96 + x];
          const auto actual = effect.get_pixel(x, y);
          HS_EXPECT_EQ(actual.r, expected.r);
          HS_EXPECT_EQ(actual.g, expected.g);
          HS_EXPECT_EQ(actual.b, expected.b);
        }
    }
  }
}

/** @brief A refused restore leaves the live chain state intact. */
inline void test_shader_chain_snapshot_refusals() {
  using WB = ShaderChainWhiteBox;
  reset_globals();
  WB::FX effect;
  effect.init();
  WB::ensure_modulation(effect);
  const auto live = effect.snapshot();
  // Candidates differ in parameters, modulation, runtime, palette and pause state.
  param_as<In::Op::RotateChainParams>(WB::program(effect), 0).wander = 0.6f;
  WB::modulation_params(effect).modulation.mechanic.amount = .75f;
  WB::modulation_params(effect).modulation.noise.scale = 2.0f;
  for (int frame = 0; frame < 64; ++frame)
    WB::advance_without_render(effect);
  effect.setAnimationsPaused(!live.animations_paused);
  const auto saved = effect.snapshot();
  HS_EXPECT_SIZE_OR_RETURN(saved.modulation, 1u);
  HS_EXPECT_SIZE_OR_RETURN(live.modulation, 1u);
  HS_EXPECT_TRUE(!saved.parameters.empty() && !live.parameters.empty());
  HS_EXPECT_TRUE(!saved.chain.empty());
  HS_EXPECT_TRUE(saved.palette_bank && live.palette_bank);
  const auto walk_time =
      [](const ChainSnapshot &snapshot) -> std::optional<uint32_t> {
    if (!snapshot.runtime || snapshot.runtime->empty())
      return std::nullopt;
    if (const auto *walk = std::get_if<In::SpatialWalkSnapshot>(
            &snapshot.runtime->front().state))
      return walk->walk_time;
    return std::nullopt;
  };
  const auto live_steps = walk_time(live);
  const auto saved_steps = walk_time(saved);
  HS_EXPECT_TRUE(live_steps.has_value());
  HS_EXPECT_TRUE(saved_steps.has_value());
  if (saved.parameters.empty() || live.parameters.empty() ||
      saved.chain.empty() || !saved.palette_bank || !live.palette_bank ||
      !live_steps || !saved_steps)
    return;
  HS_EXPECT_EQ(effect.restore_snapshot(live),
               ChainSnapshotRestoreResult::APPLIED);
  HS_EXPECT_FALSE(
      float_identical(saved.parameters[0].value, live.parameters[0].value));
  HS_EXPECT_NE(saved.palette_bank->cycles[0].frame,
               live.palette_bank->cycles[0].frame);
  HS_EXPECT_NE(*saved_steps, *live_steps);
  HS_EXPECT_NE(saved.animations_paused, live.animations_paused);
  auto companion = saved;
  companion.modulation[0].recipe.mechanic.amount = 3.0f;
  HS_EXPECT_EQ(effect.restore_snapshot(companion),
               ChainSnapshotRestoreResult::APPLIED);
  const auto restored = effect.snapshot();
  HS_EXPECT_SIZE_OR_RETURN(restored.modulation, 1u);
  HS_EXPECT_EQ(restored.modulation[0].recipe.mechanic.amount, 3.0f);
  HS_EXPECT_EQ(effect.restore_snapshot(live),
               ChainSnapshotRestoreResult::APPLIED);
  const auto same_modulation = [](const ChainSnapshot &a,
                                  const ChainSnapshot &b) {
    HS_EXPECT_SIZE_OR_RETURN(a.modulation, b.modulation.size());
    for (size_t index = 0; index < a.modulation.size(); ++index) {
      HS_EXPECT_EQ(a.modulation[index].instance, b.modulation[index].instance);
      In::Op::ModulationParams left, right;
      left.modulation = a.modulation[index].recipe;
      right.modulation = b.modulation[index].recipe;
      HS_EXPECT_EQ(left.modulation.seed, right.modulation.seed);
      HS_EXPECT_EQ(left.modulation.version, right.modulation.version);
      for (size_t field = 0; field < left.EXTRA_SCHEMA.size(); ++field) {
        if (left.EXTRA_SCHEMA[field].enum_count)
          HS_EXPECT_EQ(
              *static_cast<const uint8_t *>(left.extra_address(field)),
              *static_cast<const uint8_t *>(right.extra_address(field)));
        else
          HS_EXPECT_TRUE(float_identical(
              *static_cast<const float *>(left.extra_address(field)),
              *static_cast<const float *>(right.extra_address(field))));
      }
    }
  };
  const auto generation = effect.getParameterSchemaGeneration();
  const auto refused = [&](const char *label, const ChainSnapshot &candidate,
                           ChainSnapshotRestoreResult expected) {
    HS_CONTEXT(label);
    HS_EXPECT_EQ(effect.restore_snapshot(candidate), expected);
    HS_EXPECT_EQ(effect.animations_paused(), live.animations_paused);
    HS_EXPECT_EQ(effect.getParameterSchemaGeneration(), generation);
    const auto after = effect.snapshot();
    same_modulation(after, live);
    HS_EXPECT_SIZE_OR_RETURN(after.parameters, live.parameters.size());
    for (size_t index = 0; index < live.parameters.size(); ++index) {
      HS_EXPECT_TRUE(after.parameters[index].name ==
                     live.parameters[index].name);
      HS_EXPECT_TRUE(float_identical(after.parameters[index].value,
                                     live.parameters[index].value));
    }
    HS_EXPECT_TRUE(after.palette_bank.has_value());
    if (after.palette_bank)
      HS_EXPECT_EQ(after.palette_bank->cycles[0].frame,
                   live.palette_bank->cycles[0].frame);
    HS_EXPECT_TRUE(walk_time(after) == live_steps);
  };
  HS_EXPECT_NE(saved.modulation[0].recipe.mechanic.amount,
               live.modulation[0].recipe.mechanic.amount);
  auto candidate = saved;
  candidate.modulation[0].recipe.mechanic.amount = 10.0f;
  refused("modulation amount", candidate,
          ChainSnapshotRestoreResult::INVALID_VALUE);
  candidate = saved;
  candidate.modulation[0].recipe.noise.speed = 100.0f;
  refused("modulation noise speed", candidate,
          ChainSnapshotRestoreResult::INVALID_VALUE);
  candidate = saved;
  candidate.modulation[0].recipe.sine.offset = 1000.0f;
  refused("modulation sine offset", candidate,
          ChainSnapshotRestoreResult::INVALID_VALUE);
  candidate = saved;
  candidate.modulation[0].recipe.sine.axis.x = 100.0f;
  refused("modulation sine axis", candidate,
          ChainSnapshotRestoreResult::INVALID_VALUE);
  candidate = saved;
  candidate.modulation[0].recipe.noise.variant =
      static_cast<Pattern::NoiseVariant>(7);
  refused("modulation noise variant", candidate,
          ChainSnapshotRestoreResult::INVALID_VALUE);
  candidate = saved;
  candidate.parameters.push_back(
      {saved.modulation[0].instance + ".modulation-amount", .75f});
  refused("duplicate modulation amount", candidate,
          ChainSnapshotRestoreResult::INVALID_VALUE);
  candidate = saved;
  candidate.modulation.push_back({"unknown", saved.modulation[0].recipe});
  refused("unknown modulation instance", candidate,
          ChainSnapshotRestoreResult::INVALID_VALUE);
  candidate = saved;
  candidate.modulation.push_back(saved.modulation[0]);
  refused("duplicate modulation instance", candidate,
          ChainSnapshotRestoreResult::INVALID_VALUE);
  candidate = saved;
  candidate.modulation.clear();
  refused("missing modulation", candidate,
          ChainSnapshotRestoreResult::INVALID_VALUE);
  candidate = saved;
  candidate.schema_version = 1;
  refused("schema version", candidate,
          ChainSnapshotRestoreResult::UNSUPPORTED_VERSION);
  candidate = saved;
  candidate.parameters[0].value = std::numeric_limits<float>::quiet_NaN();
  refused("non-finite parameter", candidate,
          ChainSnapshotRestoreResult::INVALID_VALUE);
  candidate = saved;
  candidate.parameters.push_back(candidate.parameters[0]);
  refused("duplicate parameter", candidate,
          ChainSnapshotRestoreResult::INVALID_VALUE);
  candidate = saved;
  candidate.chain[0].operator_id = "invalid";
  refused("unknown operator", candidate,
          ChainSnapshotRestoreResult::INVALID_CHAIN);
  candidate = saved;
  candidate.runtime->pop_back();
  refused("missing runtime state", candidate,
          ChainSnapshotRestoreResult::INVALID_VALUE);
  candidate = saved;
  std::get<In::SpatialWalkSnapshot>((*candidate.runtime)[0].state).wander =
      math::Quaternion(0, 0, 0, 0);
  refused("zero wander quaternion", candidate,
          ChainSnapshotRestoreResult::INVALID_VALUE);
  candidate = saved;
  for (auto &cycle : candidate.palette_bank->cycles)
    cycle.frame = GeneratedPaletteBank::FADE_FRAMES;
  refused("palette frame", candidate,
          ChainSnapshotRestoreResult::INVALID_VALUE);
  for (float bad : {-0.1f, 1.0f, std::numeric_limits<float>::quiet_NaN()}) {
    candidate = saved;
    for (auto &cycle : candidate.palette_bank->cycles)
      cycle.sub_frame = bad;
    refused("palette sub-frame", candidate,
            ChainSnapshotRestoreResult::INVALID_VALUE);
  }
  candidate = saved;
  candidate.chain.clear();
  refused("empty chain", candidate, ChainSnapshotRestoreResult::INVALID_LENGTH);
  candidate = saved;
  candidate.chain.resize(In::MAX_CHAIN_OPS + 1, saved.chain[0]);
  refused("too many stages", candidate,
          ChainSnapshotRestoreResult::INVALID_LENGTH);
  candidate = saved;
  candidate.parameters.resize(In::MAX_CHAIN_PARAMS + 1, saved.parameters[0]);
  refused("too many parameters", candidate,
          ChainSnapshotRestoreResult::INVALID_LENGTH);
  candidate = saved;
  candidate.runtime->resize(In::MAX_CHAIN_OPS + 1, (*saved.runtime)[0]);
  refused("too many runtime entries", candidate,
          ChainSnapshotRestoreResult::INVALID_LENGTH);
  candidate = saved;
  candidate.parameters.push_back({"camera.nope", 0.0f});
  refused("unknown parameter", candidate,
          ChainSnapshotRestoreResult::INVALID_VALUE);
  candidate = saved;
  candidate.parameters.clear();
  candidate.parameters.push_back({"camera.wander", 2.0f});
  refused("wander parameter", candidate,
          ChainSnapshotRestoreResult::INVALID_VALUE);
  for (float value : {5.0f, 0.5f}) {
    candidate = saved;
    candidate.parameters.clear();
    candidate.parameters.push_back({"sample.coverage-mode", value});
    refused("coverage enum range or fraction", candidate,
            ChainSnapshotRestoreResult::INVALID_VALUE);
  }
  candidate = saved;
  candidate.chain.insert(candidate.chain.begin() + 1,
                         {"lens", In::Op::LensMobius::ID});
  candidate.runtime.reset();
  candidate.parameters.clear();
  candidate.parameters.push_back({"lens.spin-x", 7.0f});
  candidate.parameters.push_back({"lens.push-x", 0.0f});
  refused("Mobius spin", candidate, ChainSnapshotRestoreResult::INVALID_VALUE);
  candidate = saved;
  candidate.chain[1].operator_id = In::Op::ProjectFoldedSinusoidal::ID;
  candidate.runtime.reset();
  candidate.parameters.clear();
  candidate.parameters.push_back(
      {"sample.coverage-mode",
       static_cast<float>(In::Op::ProjectionCoverageMode::EDGE_FADE)});
  refused("coverage mode for folded projection", candidate,
          ChainSnapshotRestoreResult::INVALID_VALUE);
  candidate = saved;
  candidate.runtime->push_back((*candidate.runtime)[0]);
  refused("duplicate runtime entry", candidate,
          ChainSnapshotRestoreResult::INVALID_VALUE);
  candidate = saved;
  candidate.runtime->push_back({"unknown", (*candidate.runtime)[0].state});
  refused("unknown runtime instance", candidate,
          ChainSnapshotRestoreResult::INVALID_VALUE);
  candidate = saved;
  (*candidate.runtime)[0].state = In::SourceClockSnapshot{};
  refused("runtime state type", candidate,
          ChainSnapshotRestoreResult::INVALID_VALUE);
  candidate = saved;
  std::get<In::SpatialWalkSnapshot>((*candidate.runtime)[0].state).direction =
      std::get<In::SpatialWalkSnapshot>((*candidate.runtime)[0].state).position;
  refused("parallel wander direction", candidate,
          ChainSnapshotRestoreResult::INVALID_VALUE);
  candidate = saved;
  std::get<In::SpatialWalkSnapshot>((*candidate.runtime)[0].state).spin_phase =
      7.0f;
  refused("wander spin phase", candidate,
          ChainSnapshotRestoreResult::INVALID_VALUE);
  candidate = saved;
  for (auto &runtime : *candidate.runtime)
    if (auto *clock = std::get_if<In::SourceClockSnapshot>(&runtime.state))
      clock->angle = 7.0f;
  refused("source clock angle", candidate,
          ChainSnapshotRestoreResult::INVALID_VALUE);
  candidate = saved;
  for (auto &runtime : *candidate.runtime)
    if (auto *clock = std::get_if<In::ModulationClockSnapshot>(&runtime.state))
      clock->modulation.phase.phase_turns = 1.0f;
  refused("modulation clock phase", candidate,
          ChainSnapshotRestoreResult::INVALID_VALUE);
  HS_EXPECT_EQ(effect.restore_snapshot(saved),
               ChainSnapshotRestoreResult::APPLIED);
  candidate = saved;
  candidate.runtime.reset();
  candidate.palette_bank.reset();
  HS_EXPECT_EQ(effect.restore_snapshot(candidate),
               ChainSnapshotRestoreResult::APPLIED);
  const auto after = effect.snapshot();
  HS_EXPECT_TRUE(walk_time(after) == live_steps);
  HS_EXPECT_TRUE(after.palette_bank.has_value());
  if (after.palette_bank)
    HS_EXPECT_EQ(after.palette_bank->cycles[0].frame,
                 live.palette_bank->cycles[0].frame);
}

/** @brief Runtime codecs reject invalid clocks atomically. */
inline void test_shader_chain_runtime_codec_refusals() {
  const auto refused = []<typename State>(State &state,
                                          const In::RuntimeSnapshot &invalid) {
    using Codec = In::RuntimeStateCodec<State>;
    const auto before = snapshot_words(Codec::capture(state));
    HS_EXPECT_FALSE(Codec::restore(state, invalid));
    HS_EXPECT_TRUE(snapshot_words(Codec::capture(state)) == before);
  };
  In::Op::NoisePhaseState noise_state;
  refused(noise_state, In::NoiseClockSnapshot{1.0f, 1337});
  In::Op::WarpPhaseState warp_state;
  refused(warp_state, In::PhaseClockSnapshot{1.0f});
  for (const auto &value : {In::SourceClockSnapshot{0.25f, 1.0f, 0.0f},
                            In::SourceClockSnapshot{0.25f, 0.0f, 1.0f},
                            In::SourceClockSnapshot{7.0f}}) {
    In::Op::FieldPhaseState field_state{0.5f};
    refused(field_state, value);
  }
  In::Op::SourceClockState source_state{0.1f, 0.2f, 0.3f};
  refused(source_state, In::SourceClockSnapshot{7.0f, 0.0f, 0.0f});
  refused(source_state, In::SourceClockSnapshot{0.0f, 7.0f, 0.0f});
  refused(source_state, In::SourceClockSnapshot{0.0f, 0.0f, 7.0f});
  In::Op::TwistOrbitState twist_state{0.1f, 0.2f};
  refused(twist_state, In::SourceClockSnapshot{7.0f, 0.0f, 0.0f});
  refused(twist_state, In::SourceClockSnapshot{0.0f, 7.0f, 0.0f});
  refused(twist_state, In::SourceClockSnapshot{0.0f, 0.0f, 1.0f});
  In::Op::PlanarSourceState planar_state;
  const In::PlanarSourceClockSnapshot planar{
      {0.25f, 0.5f, 0.75f}, {0.3f, 0.6f, 0.9f}, {0.5f, 42}};
  auto invalid = planar;
  invalid.grid.angle = 7.0f;
  refused(planar_state, invalid);
  invalid = planar;
  invalid.twin_wave.angle = 7.0f;
  refused(planar_state, invalid);
  invalid = planar;
  invalid.noise.phase = 1.0f;
  refused(planar_state, invalid);
  HS_EXPECT_TRUE(In::RuntimeStateCodec<In::Op::PlanarSourceState>::restore(
      planar_state, planar));

  In::Op::SpatialWalkState walk;
  In::Op::init_walk(walk, 1337);
  auto invalid_walk =
      In::RuntimeStateCodec<In::Op::SpatialWalkState>::capture(walk);
  std::get<In::SpatialWalkSnapshot>(invalid_walk).position = {};
  refused(walk, invalid_walk);

  In::Op::RipplePhaseState ripple_state;
  refused(ripple_state, In::RippleClockSnapshot{-1.0f});
  refused(ripple_state, In::RippleClockSnapshot{1.0});
  refused(ripple_state,
          In::RippleClockSnapshot{std::numeric_limits<double>::quiet_NaN()});
  In::RippleClockSnapshot valid_ripple{1.0 - 0x1p-25, 23, 5, 17};
  valid_ripple.waves[0] = {12.0f, 3};
  HS_EXPECT_TRUE(In::RuntimeStateCodec<In::Op::RipplePhaseState>::restore(
      ripple_state, valid_ripple));
  for (const float age :
       {std::numeric_limits<float>::quiet_NaN(), -50.0f, 1001.0f}) {
    auto invalid_ripple = valid_ripple;
    invalid_ripple.waves[0].age = age;
    refused(ripple_state, invalid_ripple);
  }
  In::Op::ColorClockState color_state;
  HS_EXPECT_TRUE(In::RuntimeStateCodec<In::Op::ColorClockState>::restore(
      color_state, In::ColorClockSnapshot{0.25f}));
  refused(color_state, In::ColorClockSnapshot{1.0f});
  In::Op::AffineClockState affine_state;
  refused(affine_state, In::AffineClockSnapshot{1.0f, 0.0f});
  refused(affine_state, In::AffineClockSnapshot{0.25f, 7.0f});
}

/** @brief Snapshot recipes and typed clocks retain matching source identities. */
inline void test_shader_chain_modulation_snapshot_identity() {
  using WB = ShaderChainWhiteBox;
  reset_globals();
  WB::FX effect;
  effect.init();
  WB::ensure_modulation(effect);
  auto &controls = WB::modulation_params(effect);
  controls.modulation.noise.speed = .000125f;
  WB::advance_without_render(effect);
  const ChainSnapshot saved = effect.snapshot();
  const auto clock =
      [](const ChainSnapshot &snapshot) -> const In::ModulationClockSnapshot & {
    for (const auto &runtime : *snapshot.runtime)
      if (const auto *value =
              std::get_if<In::ModulationClockSnapshot>(&runtime.state))
        return *value;
    HS_CHECK(false, "missing test modulation clock");
    return std::get<In::ModulationClockSnapshot>(
        snapshot.runtime->back().state);
  };
  HS_EXPECT_EQ(clock(saved).modulation.phase.phase_turns, .000125f);
  auto mismatched = saved;
  for (auto &runtime : *mismatched.runtime)
    if (auto *value = std::get_if<In::ModulationClockSnapshot>(&runtime.state))
      value->modulation.source = Pattern::SourceKind::DIRECTIONAL_SINE;
  HS_EXPECT_EQ(effect.restore_snapshot(mismatched),
               ChainSnapshotRestoreResult::INVALID_VALUE);
  HS_EXPECT_EQ(effect.restore_snapshot(saved),
               ChainSnapshotRestoreResult::APPLIED);
  auto uninitialized = saved;
  for (auto &runtime : *uninitialized.runtime)
    if (auto *value = std::get_if<In::ModulationClockSnapshot>(&runtime.state))
      value->modulation.initialized = false;
  HS_EXPECT_EQ(effect.restore_snapshot(uninitialized),
               ChainSnapshotRestoreResult::INVALID_VALUE);
  HS_EXPECT_EQ(effect.restore_snapshot(saved),
               ChainSnapshotRestoreResult::APPLIED);
  auto &changed = WB::modulation_params(effect).modulation;
  changed.source = Pattern::SourceKind::DIRECTIONAL_SINE;
  changed.evaluation = Pattern::Evaluation::DIRECT;
  const ChainSnapshot switched = effect.snapshot();
  HS_EXPECT_EQ(clock(switched).modulation.source,
               Pattern::SourceKind::DIRECTIONAL_SINE);
  HS_EXPECT_EQ(clock(switched).modulation.phase.phase_turns, 0.0f);
  HS_EXPECT_TRUE(clock(switched).modulation.initialized);
  HS_EXPECT_EQ(effect.restore_snapshot(switched),
               ChainSnapshotRestoreResult::APPLIED);
}

} // namespace hs_test::shader_chain_tests
