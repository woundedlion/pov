/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file lifecycle_cases.h
 * @brief Shader chain compilation and state migration tests. */

#include "tests/shader_chain_fixture.h"
#include "tests/shader_chain/default_chain_mirror.h"
#include "tests/shader_chain/lifecycle.h"

namespace hs_test::shader_chain_tests {

/// @brief Checks that a rejected edit preserves the committed render.
/// @param program Live default chain.
/// @param request Replacement entries.
/// @param expected Expected refusal code.
/// @param expected_index Expected offending entry index.
/// @param ctx Resources for the comparison sweep.
/// @param baseline Sweep colors before the edit.
inline void expect_refusal(In::ChainProgram &program,
                           std::span<const In::ChainEntryRequest> request,
                           In::ChainStatus expected, int16_t expected_index,
                           const In::FrameContext &ctx,
                           const SweepColors &baseline) {
  const In::ChainRefusal refusal = program.compile(request);
  HS_EXPECT_EQ(refusal.code, expected);
  HS_EXPECT_EQ(refusal.entry_index, expected_index);
  HS_EXPECT_SIZE_OR_RETURN(program.ops(), 4);
  SweepColors after;
  snapshot_render(program, ctx, after);
  expect_sweep_identical(after, baseline);
}

/// Malformed chains leave the active program intact.
inline void test_shader_chain_refusal_shape() {
  auto fixture = std::make_unique<ProgramFixture>();
  In::ChainProgram &program = fixture->program;
  if (!arm_default_chain(program, 2, ValueSet::MAXIMUMS))
    return;
  const In::FrameContext ctx = shared_resources().context();
  program.prepare(ctx);
  SweepColors baseline;
  snapshot_render(program, ctx, baseline);
  expect_sweep_live(baseline);
  const auto snapshot = [&](size_t i) {
    const auto &op = *program.ops()[i].op;
    return snapshot_words(op.runtime.capture_state(program.state_block(i)));
  };
  std::array<std::vector<uint32_t>, std::size(DEFAULT_CHAIN)> before;
  HS_EXPECT_SIZE_OR_RETURN(program.ops(), before.size());
  for (size_t i = 0; i < before.size(); ++i)
    before[i] = snapshot(i);
  const auto &source_before = state_as<In::Op::SourceClockState>(program, 2);
  HS_EXPECT_GT(source_before.primary, 0.0f);

  expect_refusal(program, {}, In::ChainStatus::EMPTY, -1, ctx, baseline);

  std::array<In::ChainEntryRequest, In::MAX_CHAIN_OPS + 1> too_long;
  std::array<std::string, In::MAX_CHAIN_OPS + 1> labels;
  for (size_t index = 0; index < too_long.size(); ++index) {
    labels[index] = "cam" + std::to_string(index);
    too_long[index] = {labels[index], "sphere.rotate.v2"};
  }
  expect_refusal(program, too_long, In::ChainStatus::TOO_LONG, -1, ctx,
                 baseline);

  const In::ChainEntryRequest UNKNOWN[] = {
      {"camera", "sphere.rotate.v2"},
      {"warp", "warp.unknown.v2"},
  };
  expect_refusal(program, UNKNOWN, In::ChainStatus::UNKNOWN_OPERATOR, 1, ctx,
                 baseline);

  const In::ChainEntryRequest DUPLICATE[] = {
      {"camera", "sphere.rotate.v2"},
      {"camera", "project.stereographic.v2"},
  };
  expect_refusal(program, DUPLICATE, In::ChainStatus::DUPLICATE_INSTANCE, 1,
                 ctx, baseline);

  const In::ChainEntryRequest MALFORMED[] = {
      {"camera", "sphere.rotate.v2"},
      {"Bad.Label", "project.stereographic.v2"},
  };
  expect_refusal(program, MALFORMED, In::ChainStatus::MALFORMED_INSTANCE, 1,
                 ctx, baseline);

  const In::ChainEntryRequest BAD_ENTRY[] = {
      {"sample", "sample.grid.v4"},
      {"colorize", "colorize.generated-palette.v4"},
  };
  expect_refusal(program, BAD_ENTRY, In::ChainStatus::ENTRY_FAMILY, 0, ctx,
                 baseline);

  const In::ChainEntryRequest BAD_EXIT[] = {
      {"camera", "sphere.rotate.v2"},
      {"project", "project.stereographic.v2"},
      {"sample", "sample.grid.v4"},
  };
  expect_refusal(program, BAD_EXIT, In::ChainStatus::EXIT_FAMILY, 2, ctx,
                 baseline);

  const In::ChainEntryRequest MISMATCH[] = {
      {"camera", "sphere.rotate.v2"},
      {"project", "project.stereographic.v2"},
      {"camera2", "sphere.rotate.v2"},
      {"sample", "sample.grid.v4"},
      {"colorize", "colorize.generated-palette.v4"},
  };
  expect_refusal(program, MISMATCH, In::ChainStatus::CARRIER_MISMATCH, 2, ctx,
                 baseline);

  const In::ChainEntryRequest NO_FRAGMENT[] = {
      {"project", "project.stereographic.v2"},
      {"sample", "sample.grid.v4"},
      {"coordinate", "field.transfer.fragment-coordinate.v1"},
      {"colorize", "colorize.generated-palette.v4"},
  };
  expect_refusal(program, NO_FRAGMENT, In::ChainStatus::FRAGMENT_MISMATCH, 2,
                 ctx, baseline);
  const In::ChainEntryRequest INTERRUPTED[] = {
      {"sample", "sample.spherical-knotwork.v1"},
      {"ridge", In::Op::TransferRidge::ID},
      {"coordinate", "field.transfer.fragment-coordinate.v1"},
      {"colorize", "colorize.generated-palette.v4"},
  };
  expect_refusal(program, INTERRUPTED, In::ChainStatus::FRAGMENT_MISMATCH, 2,
                 ctx, baseline);

  HS_EXPECT_SIZE_OR_RETURN(program.ops(), before.size());
  for (size_t i = 0; i < before.size(); ++i)
    HS_EXPECT_TRUE(snapshot(i) == before[i]);

  program.clear();
}

/// Arena and parameter limits admit exact fits and reject overflows.
inline void test_shader_chain_refusal_budget_overflows() {
  auto oversized_table = In::OPERATOR_TABLE;
  oversized_table[0].runtime.param.size = 0xfffffffcu;
  auto oversized =
      std::make_unique<ProgramFixture>(In::CHAIN_ARENA_BYTES, oversized_table);
  HS_EXPECT_EQ(oversized->program.compile(DEFAULT_CHAIN).code,
               In::ChainStatus::ARENA_OVERFLOW);
  HS_EXPECT_FALSE(oversized->program.compiled());

  // Exact-fit boundary: capacity == used commits, capacity - 1 refuses.
  auto measured = std::make_unique<ProgramFixture>();
  if (!arm_default_chain(measured->program, 0, ValueSet::DEFAULTS))
    return;
  const size_t needed = measured->program.used_bytes();
  measured->program.clear();

  auto exact = std::make_unique<ProgramFixture>(needed);
  const In::ChainRefusal fits = exact->program.compile(
      std::span<const In::ChainEntryRequest>(DEFAULT_CHAIN));
  expect_compiled(fits);
  HS_EXPECT_EQ(exact->program.used_bytes(), needed);

  auto small = std::make_unique<ProgramFixture>(needed - 1);
  const In::ChainRefusal overflow = small->program.compile(
      std::span<const In::ChainEntryRequest>(DEFAULT_CHAIN));
  HS_EXPECT_EQ(overflow.code, In::ChainStatus::ARENA_OVERFLOW);
  HS_EXPECT_EQ(overflow.entry_index, -1);
  HS_EXPECT_FALSE(small->program.compiled());

  // A committed program survives a later over-budget recompile.
  const In::ChainEntryRequest LONGER[] = {
      {"camera", "sphere.rotate.v2"},
      {"camera2", "sphere.rotate.v2"},
      {"project", "project.stereographic.v2"},
      {"sample", "sample.grid.v4"},
      {"colorize", "colorize.generated-palette.v4"},
  };
  const In::FrameContext ctx = shared_resources().context();
  exact->program.prepare(ctx);
  SweepColors baseline;
  snapshot_render(exact->program, ctx, baseline);
  expect_sweep_live(baseline);
  const In::ChainRefusal rejected = exact->program.compile(LONGER);
  HS_EXPECT_EQ(rejected.code, In::ChainStatus::ARENA_OVERFLOW);
  HS_EXPECT_EQ(exact->program.ops().size(), 4u);
  SweepColors after;
  snapshot_render(exact->program, ctx, after);
  expect_sweep_identical(after, baseline);
  exact->program.clear();

  // Schema-field budget: one fat operator overflows MAX_CHAIN_PARAMS.
  CountLifecycle::reset();
  auto fat =
      std::make_unique<ProgramFixture>(In::CHAIN_ARENA_BYTES, extended_table());
  const In::ChainEntryRequest FAT_CHAIN[] = {
      {"fat", "test.fat.v2"},
      {"camera", "sphere.rotate.v2"},
      {"project", "project.stereographic.v2"},
      {"sample", "sample.grid.v4"},
      {"colorize", "colorize.generated-palette.v4"},
  };
  const In::ChainRefusal params_overflow = fat->program.compile(FAT_CHAIN);
  HS_EXPECT_EQ(params_overflow.code, In::ChainStatus::PARAM_OVERFLOW);
  HS_EXPECT_EQ(params_overflow.entry_index, -1);
  HS_EXPECT_FALSE(fat->program.compiled());
  // Refused before layout: no lifecycle callback ran.
  HS_EXPECT_EQ(CountLifecycle::inits, 0);

  // Both caps admit an exact fit: MAX_CHAIN_OPS entries and MAX_CHAIN_PARAMS
  // schema fields compile.
  auto longest = std::make_unique<ProgramFixture>();
  std::array<In::ChainEntryRequest, In::MAX_CHAIN_OPS> at_cap;
  std::array<std::string, In::MAX_CHAIN_OPS> at_cap_labels;
  constexpr size_t TAIL = std::size(DEFAULT_CHAIN) - 1;
  for (size_t index = 0; index + TAIL < at_cap.size(); ++index) {
    at_cap_labels[index] = "cam" + std::to_string(index);
    at_cap[index] = {at_cap_labels[index], "sphere.rotate.v2"};
  }
  for (size_t index = 0; index < TAIL; ++index)
    at_cap[at_cap.size() - TAIL + index] = DEFAULT_CHAIN[1 + index];
  const In::ChainRefusal ops_fit = longest->program.compile(at_cap);
  expect_compiled(ops_fit);
  HS_EXPECT_EQ(longest->program.ops().size(), In::MAX_CHAIN_OPS);
  longest->program.clear();

  auto widest =
      std::make_unique<ProgramFixture>(In::CHAIN_ARENA_BYTES, extended_table());
  const In::ChainEntryRequest EXACT_FIT_CHAIN[] = {
      {"filler", "test.exact-fit.v2"},
      {"project", "project.stereographic.v2"},
      {"sample", "sample.grid.v4"},
      {"colorize", "colorize.generated-palette.v4"},
  };
  size_t field_total = 0;
  for (const In::ChainEntryRequest &entry : EXACT_FIT_CHAIN)
    for (const In::OperatorDescriptor &op : extended_table())
      if (entry.operator_id == op.operator_id)
        field_total += op.schema_count;
  HS_EXPECT_EQ(field_total, In::MAX_CHAIN_PARAMS);
  const In::ChainRefusal params_fit = widest->program.compile(EXACT_FIT_CHAIN);
  expect_compiled(params_fit);
  HS_EXPECT_TRUE(widest->program.compiled());
  widest->program.clear();
}

/// A failed migration discards the candidate and preserves live state.
inline void test_shader_chain_refusal_migrate_failed() {
  CountLifecycle::reset();
  auto fixture =
      std::make_unique<ProgramFixture>(In::CHAIN_ARENA_BYTES, extended_table());
  In::ChainProgram &program = fixture->program;
  const In::ChainEntryRequest CHAIN[] = {
      {"counter", "test.count-a.v2"},
      {"camera", "sphere.rotate.v2"},
      {"project", "project.stereographic.v2"},
      {"sample", "sample.grid.v4"},
      {"colorize", "colorize.generated-palette.v4"},
  };
  const In::ChainRefusal first = program.compile(CHAIN);
  if (!expect_compiled(first))
    return;
  HS_EXPECT_EQ(CountLifecycle::inits, 1);
  program.advance();
  program.advance();
  HS_EXPECT_EQ(state_as<CountingState>(program, 0).accumulator, 2.0f);
  const In::FrameContext ctx = shared_resources().context();
  program.prepare(ctx);
  SweepColors baseline;
  snapshot_render(program, ctx, baseline);
  expect_sweep_live(baseline);

  CountLifecycle::fail_migrate = true;
  const int destroys_before = CountLifecycle::destroys;
  const int uncommitted = CountLifecycle::uncommitted_destroys;
  const In::ChainRefusal failed = program.compile(CHAIN);
  HS_EXPECT_EQ(failed.code, In::ChainStatus::MIGRATE_FAILED);
  HS_EXPECT_EQ(failed.entry_index, 0);
  // The live program is untouched: no state destroyed, phase and render kept.
  HS_EXPECT_EQ(CountLifecycle::destroys, destroys_before);
  HS_EXPECT_EQ(CountLifecycle::uncommitted_destroys, uncommitted + 1);
  HS_EXPECT_EQ(state_as<CountingState>(program, 0).accumulator, 2.0f);
  SweepColors after;
  snapshot_render(program, ctx, after);
  expect_sweep_identical(after, baseline);

  // The fresh candidate precedes the failed clone.
  const In::ChainEntryRequest DEEP_CHAIN[] = {
      {"fresh", "test.count-b.v2"},
      {"counter", "test.count-a.v2"},
      {"camera", "sphere.rotate.v2"},
      {"project", "project.stereographic.v2"},
      {"sample", "sample.grid.v4"},
      {"colorize", "colorize.generated-palette.v4"},
  };
  const int inits_before = CountLifecycle::inits;
  const int migrates_before = CountLifecycle::migrates;
  const int deep_destroys_before = CountLifecycle::destroys;
  const int deep_uncommitted = CountLifecycle::uncommitted_destroys;
  const In::ChainRefusal deep = program.compile(DEEP_CHAIN);
  HS_EXPECT_EQ(deep.code, In::ChainStatus::MIGRATE_FAILED);
  HS_EXPECT_EQ(deep.entry_index, 1);
  // The fresh candidate was constructed then torn down; the live program
  // keeps its state.
  HS_EXPECT_EQ(CountLifecycle::inits, inits_before + 1);
  HS_EXPECT_EQ(CountLifecycle::migrates, migrates_before + 1);
  HS_EXPECT_EQ(CountLifecycle::destroys, deep_destroys_before + 1);
  HS_EXPECT_EQ(CountLifecycle::uncommitted_destroys, deep_uncommitted + 1);
  HS_EXPECT_EQ(state_as<CountingState>(program, 0).accumulator, 2.0f);
  SweepColors after_deep;
  snapshot_render(program, ctx, after_deep);
  expect_sweep_identical(after_deep, baseline);
  CountLifecycle::fail_migrate = false;
  program.clear();
}

/** @brief Sampled column states outlive column evaluation and are destroyed
    on reuse, history capture, recompile, clear and program destruction. */
inline void test_shader_chain_column_states_outlive_evaluation() {
  LifetimeRegistry::reset();
  auto blocks = std::make_unique<TemporalBlocks>();
  auto fixture =
      std::make_unique<ProgramFixture>(In::CHAIN_ARENA_BYTES, lifetime_table());
  In::ChainProgram &program = fixture->program;
  program.bind_temporal_storage(blocks->history, blocks->column);
  const In::ChainEntryRequest CHAIN[] = {
      {"life", "test.lifetime.v2"},
      {"project", "project.stereographic.v2"},
      {"sample", "sample.grid.v4"},
      {"colorize", "colorize.generated-palette.v4"},
  };
  const In::FrameContext ctx = shared_resources().context();
  const auto views = sweep_views();
  const auto render_column = [&](float fraction) {
    program.prepare_column(ctx, ctx, fraction);
    for (const math::Vector &view : views)
      program.evaluate_column(view, ctx, ctx, fraction);
  };
  const auto arm = [&] {
    expect_compiled(program.compile(CHAIN));
    program.prepare(ctx);
    program.capture_history();
    program.advance();
    program.prepare(ctx);
    HS_EXPECT_TRUE(program.history_continuous());
  };

  arm();
  HS_EXPECT_EQ(LifetimeRegistry::live.size(), 2u);
  render_column(0.25f);
  HS_EXPECT_EQ(LifetimeRegistry::live.size(), 3u);
  render_column(0.75f);
  HS_EXPECT_EQ(LifetimeRegistry::live.size(), 3u);
  program.prepare(ctx);
  program.capture_history();
  HS_EXPECT_EQ(LifetimeRegistry::live.size(), 2u);

  program.advance();
  program.prepare(ctx);
  render_column(0.5f);
  expect_compiled(program.compile(CHAIN));
  HS_EXPECT_EQ(LifetimeRegistry::live.size(), 1u);

  arm();
  render_column(0.5f);
  program.clear();
  HS_EXPECT_EQ(LifetimeRegistry::live.size(), 0u);

  arm();
  render_column(0.5f);
  fixture.reset();
  HS_EXPECT_EQ(LifetimeRegistry::live.size(), 0u);
  HS_EXPECT_EQ(LifetimeRegistry::dead_reads, 0);
}

/** @brief Operator table whose @p Model entry counts its `run` calls.
 *  @tparam Model Operator model to count.
 *  @param runs Counter that must outlive the table.
 *  @return Operator table with the selected entry instrumented. */
template <typename Model> inline auto run_counting_table(int &runs) {
  static int *counter = nullptr;
  static decltype(In::OperatorRuntime::run) forward = nullptr;
  counter = &runs;
  auto operators = In::OPERATOR_TABLE;
  for (auto &entry : operators)
    if (std::string_view(entry.operator_id) == Model::ID) {
      forward = entry.runtime.run;
      entry.runtime.run = [](const void *in, void *out,
                             const In::FrameContext &ctx, const void *params,
                             const uint8_t *prepared) {
        ++*counter;
        forward(in, out, ctx, params, prepared);
      };
    }
  return operators;
}

/** @brief A discrete change on a non-source entry evaluates the suffix from
 *  that entry once per endpoint and blends the colours by column fraction;
 *  an unchanged interval evaluates the geometry once. */
inline void test_shader_chain_discrete_change_blends_columns() {
  namespace Op = In::Op;
  using Hemisphere = PB::Projection::GnomonicHemisphere;
  int grid_runs = 0;
  const auto operators = run_counting_table<Op::SampleGridV4>(grid_runs);
  const In::ChainEntryRequest CHAIN[] = {
      {"project", Op::ProjectGnomonic::ID},
      {"sample", Op::SampleGridV4::ID},
      {"color", Op::ColorizeGeneratedPaletteV4::ID},
  };
  struct Change {
    const char *name;
    void (*apply)(In::ChainProgram &);
    int interior_grid_runs;
  };
  const Change CHANGES[] = {
      {"projection hemisphere",
       [](In::ChainProgram &program) {
         param_as<Op::ProjectGnomonic::Params>(program, 0).hemisphere =
             static_cast<uint8_t>(Hemisphere::MIRRORED);
       },
       2},
      {"brightness envelope",
       [](In::ChainProgram &program) {
         param_as<Op::ColorizeGeneratedPaletteV4::Params>(program, 2)
             .envelope_mode =
             static_cast<uint8_t>(PB::Color::BrightnessEnvelope::BELL);
       },
       1},
  };
  const In::FrameContext ctx = shared_resources().context();
  const auto views = sweep_views();
  for (const Change &change : CHANGES) {
    HS_CONTEXT(change.name);
    const auto temporal = std::make_unique<TemporalBlocks>();
    const auto fixture =
        std::make_unique<ProgramFixture>(In::CHAIN_ARENA_BYTES, operators);
    auto &program = fixture->program;
    program.bind_temporal_storage(temporal->history, temporal->column);
    if (!expect_compiled(program.compile(CHAIN)))
      return;
    const auto render = [&] {
      program.prepare(ctx);
      SweepColors colors;
      snapshot_render(program, ctx, colors);
      return colors;
    };
    const auto previous = render();
    program.capture_history();
    change.apply(program);
    const auto current = render();
    HS_EXPECT_TRUE(program.history_continuous());
    int changed = 0;
    constexpr int STEPS = 4;
    for (int step = 0; step <= STEPS; ++step) {
      HS_CONTEXT("fraction step", step);
      const float fraction = static_cast<float>(step) / STEPS;
      program.prepare_column(ctx, ctx, fraction);
      for (size_t index = 0; index < views.size(); ++index) {
        const Color4 &a = previous[index];
        const Color4 &b = current[index];
        changed += a.color != b.color;
        grid_runs = 0;
        const Color4 actual =
            program.evaluate_column(views[index], ctx, ctx, fraction);
        const bool interior = fraction > 0.0f && fraction < 1.0f;
        HS_EXPECT_EQ(grid_runs, interior ? change.interior_grid_runs : 1);
        const Color4 expected =
            fraction <= 0.0f ? a
            : fraction >= 1.0f
                ? b
                : Color4(a.color.lerp16(b.color, frac_to_q16(fraction)),
                         hs::lerp(a.alpha, b.alpha, fraction));
        HS_EXPECT_LE(max_channel_gap(actual.color, expected.color), 1);
        HS_EXPECT_NEAR(actual.alpha, expected.alpha, 1e-6f);
      }
    }
    HS_EXPECT_GT(changed, 0);

    program.capture_history();
    program.prepare_column(ctx, ctx, .5f);
    for (size_t index = 0; index < views.size(); ++index) {
      grid_runs = 0;
      const Color4 actual =
          program.evaluate_column(views[index], ctx, ctx, .5f);
      HS_EXPECT_EQ(grid_runs, 1);
      HS_EXPECT_EQ(actual.color, current[index].color);
    }
  }
}

/** @brief A field change admitted by `temporal_hold_field` keeps one
 *  evaluation of the entry at its column-sampled params. */
inline void test_shader_chain_held_field_keeps_one_evaluation() {
  namespace Op = In::Op;
  int planar_runs = 0;
  const auto operators = run_counting_table<Op::SamplePlanar>(planar_runs);
  const auto temporal = std::make_unique<TemporalBlocks>();
  const auto fixture =
      std::make_unique<ProgramFixture>(In::CHAIN_ARENA_BYTES, operators);
  auto &program = fixture->program;
  program.bind_temporal_storage(temporal->history, temporal->column);
  const In::ChainEntryRequest CHAIN[] = {
      {"project", Op::ProjectStereographic::ID},
      {"sample", Op::SamplePlanar::ID},
      {"color", Op::ColorizeGeneratedPaletteV4::ID},
  };
  if (!expect_compiled(program.compile(CHAIN)))
    return;
  const In::FrameContext ctx = shared_resources().context();
  auto &planar = param_as<Op::SamplePlanar::Params>(program, 1);
  planar.source = static_cast<uint8_t>(PB::Source::PlanarKind::GRID);
  program.prepare(ctx);
  program.capture_history();
  planar.spiral.coordinate_system ^= 1;
  program.prepare(ctx);
  HS_EXPECT_TRUE(program.history_continuous());
  const auto views = sweep_views();
  SweepColors current;
  snapshot_render(program, ctx, current);
  program.prepare_column(ctx, ctx, .5f);
  for (size_t index = 0; index < views.size(); ++index) {
    planar_runs = 0;
    const Color4 actual = program.evaluate_column(views[index], ctx, ctx, .5f);
    HS_EXPECT_EQ(planar_runs, 1);
    HS_EXPECT_EQ(actual.color, current[index].color);
  }
}

/// Only matching instance and operator identities inherit state.
inline void test_shader_chain_state_identity_migration() {
  CountLifecycle::reset();
  auto fixture =
      std::make_unique<ProgramFixture>(In::CHAIN_ARENA_BYTES, extended_table());
  In::ChainProgram &program = fixture->program;
  const In::ChainEntryRequest FIRST[] = {
      {"a", "test.count-a.v2"},
      {"b", "test.count-a.v2"},
      {"project", "project.stereographic.v2"},
      {"sample", "sample.grid.v4"},
      {"colorize", "colorize.generated-palette.v4"},
  };
  if (!expect_compiled(program.compile(FIRST)))
    return;
  HS_EXPECT_EQ(CountLifecycle::inits, 2);
  program.advance();
  program.advance();
  program.advance();

  // Surviving pair migrates and keeps its phase; the removed instance is
  // destroyed; the new label gets a fresh init.
  const In::ChainEntryRequest SECOND[] = {
      {"a", "test.count-a.v2"},
      {"c", "test.count-a.v2"},
      {"project", "project.stereographic.v2"},
      {"sample", "sample.grid.v4"},
      {"colorize", "colorize.generated-palette.v4"},
  };
  const int destroys_before = CountLifecycle::destroys;
  if (!expect_compiled(program.compile(SECOND)))
    return;
  HS_EXPECT_EQ(CountLifecycle::migrates, 1);
  HS_EXPECT_EQ(CountLifecycle::inits, 3);
  // Commit destroyed the loser arena: old "a" and old "b".
  HS_EXPECT_EQ(CountLifecycle::destroys, destroys_before + 2);
  HS_EXPECT_EQ(state_as<CountingState>(program, 0).accumulator, 3.0f);
  HS_EXPECT_EQ(state_as<CountingState>(program, 1).accumulator, 0.0f);

  // Same label, different operator: a fresh init, never a migration.
  const In::ChainEntryRequest THIRD[] = {
      {"a", "test.count-b.v2"},
      {"c", "test.count-a.v2"},
      {"project", "project.stereographic.v2"},
      {"sample", "sample.grid.v4"},
      {"colorize", "colorize.generated-palette.v4"},
  };
  const int migrates_before = CountLifecycle::migrates;
  if (!expect_compiled(program.compile(THIRD)))
    return;
  HS_EXPECT_EQ(state_as<CountingState>(program, 0).accumulator, 0.0f);
  // "a" re-inits under the new operator; "c" migrates.
  HS_EXPECT_EQ(CountLifecycle::inits, 4);
  HS_EXPECT_EQ(CountLifecycle::migrates, migrates_before + 1);
  program.clear();
  // Every live construction (init or successful migrate clone) was destroyed.
  HS_EXPECT_EQ(CountLifecycle::destroys,
               CountLifecycle::inits + CountLifecycle::migrates);
}

/// Inserting a camera preserves the original walk and source clocks.
inline void test_shader_chain_state_continuity() {
  auto fixture = std::make_unique<ProgramFixture>();
  In::ChainProgram &program = fixture->program;
  if (!arm_default_chain(program, 6, ValueSet::MAXIMUMS))
    return;
  const auto camera_before = state_as<In::Op::SpatialWalkState>(program, 0);
  const auto source_before = state_as<In::Op::SourceClockState>(program, 2);
  HS_EXPECT_GT(source_before.primary, 0.0f);

  const In::ChainEntryRequest EDITED[] = {
      {"camera", "sphere.rotate.v2"},
      {"camera2", "sphere.rotate.v2"},
      {"project", "project.stereographic.v2"},
      {"sample", "sample.grid.v4"},
      {"colorize", "colorize.generated-palette.v4"},
  };
  if (!expect_compiled(program.compile(EDITED)))
    return;
  // An unchanged pair keeps its accumulated walk and clocks across an edit
  // elsewhere; the new instance starts fresh.
  const auto &camera_after = state_as<In::Op::SpatialWalkState>(program, 0);
  HS_EXPECT_EQ(std::memcmp(&camera_after.wander, &camera_before.wander,
                           sizeof(math::Quaternion)),
               0);
  HS_EXPECT_EQ(camera_after.spin_phase, camera_before.spin_phase);
  HS_EXPECT_EQ(camera_after.walk_time, camera_before.walk_time);
  const auto &fresh = state_as<In::Op::SpatialWalkState>(program, 1);
  HS_EXPECT_EQ(fresh.spin_phase, 0.0f);
  HS_EXPECT_EQ(fresh.walk_time, uint32_t{0});
  const auto &source_after = state_as<In::Op::SourceClockState>(program, 3);
  HS_EXPECT_EQ(source_after.primary, source_before.primary);
  HS_EXPECT_EQ(source_after.secondary, source_before.secondary);
  HS_EXPECT_EQ(source_after.angle, source_before.angle);
  program.clear();
}

/// Moving operators preserves their phases and noise seed.
inline void test_shader_chain_operator_state_migration() {
  auto fixture = std::make_unique<ProgramFixture>();
  auto &program = fixture->program;
  const In::ChainEntryRequest FIRST[] = {
      {"ripple", "sphere.displace.ripple.v2"},
      {"project", "project.stereographic.v2"},
      {"wave", "warp.wave-shear.v2"},
      {"affine", "warp.affine.v4"},
      {"sample", "sample.projected-noise.v2"},
      {"colorize", "colorize.generated-palette.v4"}};
  if (!expect_compiled(program.compile(FIRST)))
    return;
  state_as<In::Op::RipplePhaseState>(program, 0).phase = 0.37f;
  state_as<In::Op::WarpPhaseState>(program, 2).phase = 0.59f;
  auto &affine = state_as<In::Op::AffineClockState>(program, 3);
  affine.phase = 0.73f;
  affine.rotation = 1.19f;
  auto &noise = state_as<In::Op::NoisePhaseState>(program, 4);
  noise.phase = 1.47f;
  noise.noise.SetSeed(923);
  const float sample = noise.noise.GetNoise(0.3f, 0.7f, 1.2f);
  const In::ChainEntryRequest edited[] = {{"camera", "sphere.rotate.v2"},
                                          FIRST[0],
                                          FIRST[1],
                                          FIRST[2],
                                          FIRST[3],
                                          FIRST[4],
                                          FIRST[5]};
  if (!expect_compiled(program.compile(edited)))
    return;
  HS_EXPECT_EQ(state_as<In::Op::RipplePhaseState>(program, 1).phase, 0.37f);
  HS_EXPECT_EQ(state_as<In::Op::WarpPhaseState>(program, 3).phase, 0.59f);
  HS_EXPECT_EQ(state_as<In::Op::AffineClockState>(program, 4).phase, 0.73f);
  HS_EXPECT_EQ(state_as<In::Op::AffineClockState>(program, 4).rotation, 1.19f);
  HS_EXPECT_EQ(state_as<In::Op::NoisePhaseState>(program, 5).phase, 1.47f);
  HS_EXPECT_EQ(state_as<In::Op::NoisePhaseState>(program, 5)
                   .noise.GetNoise(0.3f, 0.7f, 1.2f),
               sample);
}

/// Matching identities reproduce the seeded walk and rendered colors.
inline void test_shader_chain_determinism() {
  auto first = std::make_unique<ProgramFixture>();
  auto second = std::make_unique<ProgramFixture>();
  if (!arm_default_chain(first->program, 5, ValueSet::MAXIMUMS))
    return;
  if (!arm_default_chain(second->program, 5, ValueSet::MAXIMUMS))
    return;
  const FastNoiseLite authored_walk_noise = make_oracle_noise(
      "camera", "sphere.rotate.v2", In::Op::WALK_OPTIONS.noise_scale);
  const auto &seeded_walk =
      state_as<In::Op::SpatialWalkState>(first->program, 0);
  HS_EXPECT_EQ(seeded_walk.walk_noise.GetNoise(0.25f, -0.5f, 0.75f),
               authored_walk_noise.GetNoise(0.25f, -0.5f, 0.75f));
  const In::FrameContext ctx = shared_resources().context();
  first->program.prepare(ctx);
  second->program.prepare(ctx);
  SweepColors first_colors;
  SweepColors second_colors;
  snapshot_render(first->program, ctx, first_colors);
  snapshot_render(second->program, ctx, second_colors);
  expect_sweep_live(first_colors);
  expect_sweep_identical(second_colors, first_colors);
  // Instance labels participate in stateful-resource identity.
  auto relabeled = std::make_unique<ProgramFixture>();
  const In::ChainEntryRequest RENAMED[] = {
      {"camera2", "sphere.rotate.v2"},
      {"project", "project.stereographic.v2"},
      {"sample", "sample.grid.v4"},
      {"colorize", "colorize.generated-palette.v4"},
  };
  if (!expect_compiled(relabeled->program.compile(RENAMED)))
    return;
  apply_value_set(param_as<In::Op::RotateChainParams>(relabeled->program, 0),
                  ValueSet::MAXIMUMS);
  for (int frame = 0; frame < 5; ++frame)
    relabeled->program.advance();
  const auto &walk_a = state_as<In::Op::SpatialWalkState>(first->program, 0);
  const auto &walk_b =
      state_as<In::Op::SpatialWalkState>(relabeled->program, 0);
  HS_EXPECT_NE(
      std::memcmp(&walk_a.wander, &walk_b.wander, sizeof(math::Quaternion)), 0);
  first->program.clear();
  second->program.clear();
  relabeled->program.clear();
}

/**
 * @brief Accounts a committed chain's arena footprint from its descriptors.
 * @param program Committed program.
 * @param column_bound Whether a column block holds the paired source's cache.
 * @return Operator blocks, the per-op overhead and the fixed per-field name
 *         reservation, in layout order.
 */
inline size_t accounted_chain_bytes(const In::ChainProgram &program,
                                    bool column_bound) {
  size_t bytes = 0;
  const auto reserve = [&](size_t size, size_t alignment) {
    bytes = ((bytes + alignment - 1) & ~(alignment - 1)) + size;
  };
  const auto ops = program.ops();
  for (size_t index = 0; index < ops.size(); ++index) {
    const In::OperatorRuntime &runtime = ops[index].op->runtime;
    const bool paired =
        index + 1 < ops.size() &&
        ops[index + 1].op->fragment_input != PB::FragmentConvention::NONE;
    if (paired && !column_bound)
      reserve(runtime.fragments->fixed_cache.size,
              runtime.fragments->fixed_cache.align);
    reserve(runtime.param.size, runtime.param.align);
    if (paired)
      reserve(sizeof(In::FragmentBinding), alignof(In::FragmentBinding));
    reserve(std::max(runtime.prepared.size, runtime.interval.size),
            std::max(runtime.prepared.align, runtime.interval.align));
    reserve(runtime.state.size, runtime.state.align);
    reserve(In::PER_OP_OVERHEAD_BYTES, 1);
    reserve(static_cast<size_t>(ops[index].op->schema_count) *
                In::PER_PARAM_NAME_BYTES,
            1);
  }
  return bytes;
}

/// Qualified field names and arena usage match the compiled layout.
inline void test_shader_chain_param_names_and_budget() {
  static_assert(In::PER_PARAM_NAME_BYTES ==
                In::MAX_INSTANCE_ID + 1 + In::MAX_FIELD_ID + 1);
  static_assert(In::operator_schema_ids_fit_names());
  auto fixture = std::make_unique<ProgramFixture>();
  In::ChainProgram &program = fixture->program;
  if (!arm_default_chain(program, 0, ValueSet::DEFAULTS))
    return;

  // The names are exactly "{instance}.{field-id}", per schema entry.
  const auto ops = program.ops();
  for (size_t index = 0; index < ops.size(); ++index) {
    const In::OperatorDescriptor &op = *ops[index].op;
    for (uint16_t field = 0; field < op.schema_count; ++field) {
      std::string expected{ops[index].instance};
      expected += '.';
      expected += op.schema[field].id;
      HS_EXPECT_TRUE(expected == program.param_name(index, field));
    }
  }
  const auto names_field = [&](size_t index, std::string_view name) {
    for (uint16_t field = 0; field < ops[index].op->schema_count; ++field)
      if (name == program.param_name(index, field))
        return true;
    return false;
  };
  HS_EXPECT_TRUE(names_field(0, "camera.wander"));
  HS_EXPECT_TRUE(names_field(3, "colorize.palette-chroma"));

  HS_EXPECT_EQ(program.used_bytes(), accounted_chain_bytes(program, false));
  program.clear();
}

/** @brief A paired source's committed footprint reserves its fragment binding,
 *  and its fixed cache only while no column block is bound. */
inline void test_shader_chain_paired_source_budget() {
  namespace Op = In::Op;
  const In::ChainEntryRequest CHAIN[] = {
      {"sample", Op::SampleSphericalKnotwork::ID},
      {"coordinate", Op::TransferFragmentCoordinate::ID},
      {"colorize", Op::ColorizeGeneratedPaletteV4::ID},
  };
  const auto temporal = std::make_unique<TemporalBlocks>();
  for (const bool column_bound : {false, true}) {
    HS_CONTEXT("column bound", column_bound);
    const auto fixture = std::make_unique<ProgramFixture>();
    auto &program = fixture->program;
    if (column_bound)
      program.bind_temporal_storage(temporal->history, temporal->column);
    if (!expect_compiled(program.compile(CHAIN)))
      return;
    HS_EXPECT_GT(program.ops()[0].op->runtime.fragments->fixed_cache.size,
                 size_t{0});
    HS_EXPECT_EQ(program.used_bytes(),
                 accounted_chain_bytes(program, column_bound));
  }
}

/** @brief Stateful operators sample clocks or retain complete color endpoints. */
inline void test_shader_chain_operator_states_sample_clocks() {
  for (const In::OperatorDescriptor &op : In::OPERATOR_TABLE) {
    HS_CONTEXT(op.operator_id);
    HS_EXPECT_TRUE(op.runtime.sample_params != nullptr);
    HS_EXPECT_TRUE(
        !expects_clock_state(op) || op.runtime.sample_state != nullptr ||
        std::string_view(op.operator_id) == In::Op::ModulateColorV1::ID);
  }
  const float TWO_PI = math::TWO_PI_F;
  In::Op::SpatialWalkState walk_from, walk_to, walk;
  walk_from.spin_phase = TWO_PI - 0.1f;
  walk_to.spin_phase = 0.1f;
  walk_from.wander = math::make_rotation(math::X_AXIS, 0.2f);
  walk_to.wander = -math::make_rotation(math::X_AXIS, 0.4f);
  walk = walk_to;
  In::Op::temporal_sample(walk, In::Op::temporal_interval(walk_from, walk_to),
                          In::Op::RotateChainParams{}, 0.25f);
  HS_EXPECT_NEAR(std::remainder(walk.spin_phase, TWO_PI), -0.05f, 1e-5f);
  HS_EXPECT_NEAR(std::fabs(math::dot(walk.wander,
                                     math::make_rotation(math::X_AXIS, 0.25f))),
                 1.0f, 1e-6f);
  In::Op::SourceClockState source_from{TWO_PI - 0.2f, 0.2f, 3.0f};
  In::Op::SourceClockState source_to{0.2f, TWO_PI - 0.2f, 3.4f};
  In::Op::SourceClockState source = source_to;
  In::Op::temporal_sample(
      source, In::Op::temporal_interval(source_from, source_to), 0, 0.5f);
  HS_EXPECT_NEAR(std::remainder(source.primary, TWO_PI), 0.0f, 1e-5f);
  HS_EXPECT_NEAR(std::remainder(source.secondary, TWO_PI), 0.0f, 1e-5f);
  HS_EXPECT_NEAR(source.angle, 3.2f, 1e-5f);
  In::Op::PlanarSourceState planar_from, planar_to;
  planar_from.grid = source_from;
  planar_to.grid = source_to;
  planar_from.twin_wave = {TWO_PI - 0.3f, 0.6f, 1.0f};
  planar_to.twin_wave = {0.7f, TWO_PI - 0.4f, 1.8f};
  planar_from.noise.phase = 0.9f;
  planar_to.noise.phase = 0.2f;
  In::Op::PlanarSourceState planar = planar_to;
  In::Op::temporal_sample(planar,
                          In::Op::temporal_interval(planar_from, planar_to),
                          In::Op::PlanarSampleParams{}, 0.25f);
  const auto sampled_alone = [](const auto &from, const auto &to) {
    auto state = to;
    In::Op::temporal_sample(state, In::Op::temporal_interval(from, to), 0,
                            0.25f);
    return state;
  };
  for (const auto clock : {&In::Op::PlanarSourceState::grid,
                           &In::Op::PlanarSourceState::twin_wave}) {
    const auto expected = sampled_alone(planar_from.*clock, planar_to.*clock);
    HS_EXPECT_EQ((planar.*clock).primary, expected.primary);
    HS_EXPECT_EQ((planar.*clock).secondary, expected.secondary);
    HS_EXPECT_EQ((planar.*clock).angle, expected.angle);
  }
  HS_EXPECT_EQ(planar.noise.phase,
               sampled_alone(planar_from.noise, planar_to.noise).phase);
  In::Op::WarpPhaseState warp_from{0.9f}, warp_to{0.1f}, warp = warp_to;
  In::Op::temporal_sample(warp, In::Op::temporal_interval(warp_from, warp_to),
                          0, 0.5f);
  HS_EXPECT_NEAR(std::remainder(warp.phase, 1.0f), 0.0f, 1e-6f);
  In::Op::AffineClockState affine_from{0.95f, TWO_PI - 0.1f};
  In::Op::AffineClockState affine_to{0.05f, 0.1f};
  In::Op::AffineClockState affine = affine_to;
  In::Op::temporal_sample(
      affine, In::Op::temporal_interval(affine_from, affine_to), 0, 0.5f);
  HS_EXPECT_NEAR(std::remainder(affine.phase, 1.0f), 0.0f, 1e-6f);
  HS_EXPECT_NEAR(std::remainder(affine.rotation, TWO_PI), 0.0f, 1e-5f);
  In::Op::RipplePhaseState ripple_from, ripple_to;
  ripple_to.frames = 1;
  ripple_to.waves[0].age = 30.0f;
  auto ripple = ripple_to;
  In::Op::RippleChainParams ripple_params;
  In::Op::temporal_sample(ripple,
                          In::Op::temporal_interval(ripple_from, ripple_to),
                          ripple_params, 0.5f);
  HS_EXPECT_NEAR(ripple.waves[0].age, 29.5f, 1e-5f);
  In::Op::ColorClockState color_from, color_to;
  color_from.oscillation_phase = 0.8f;
  color_to.oscillation_phase = 0.2f;
  In::Op::ColorClockState color = color_to;
  In::Op::temporal_sample(
      color, In::Op::temporal_interval(color_from, color_to), 0, 0.5f);
  HS_EXPECT_NEAR(std::remainder(color.oscillation_phase, 1.0f), 0.0f, 1e-6f);
  const auto *modulate = require_operator(In::Op::ModulateColorV1::ID);
  HS_EXPECT_TRUE(modulate == nullptr ||
                 modulate->runtime.sample_state == nullptr);
}

} // namespace hs_test::shader_chain_tests
