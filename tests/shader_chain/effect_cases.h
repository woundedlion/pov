/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file effect_cases.h
 * @brief Shader chain effect tests. */

#include "tests/shader_chain_fixture.h"
#include "tests/composed_frame_fixture.h"
#include "effects/AlienCore.h"
#include "effects/Knotwork.h"
#include <cmath>
#include <concepts>
#include <cstdio>
#include <span>

namespace hs_test::shader_chain_tests {

using effects_tests::SMALL_H;
using effects_tests::SMALL_W;

/** @brief Late-bound temporal storage retains two fragment geometry recipes. */
inline void test_shader_chain_late_fragment_cache_binding() {
  namespace Op = In::Op;
  const auto temporal = std::make_unique<TemporalBlocks>();
  const auto fixture = std::make_unique<ProgramFixture>();
  auto &program = fixture->program;
  const In::ChainEntryRequest CHAIN[] = {
      {"sample", Op::SampleSphericalKnotwork::ID},
      {"coordinate", Op::TransferFragmentCoordinate::ID},
      {"colorize", Op::ColorizeGeneratedPaletteV4::ID},
  };
  if (!expect_compiled(program.compile(CHAIN)))
    return;

  const auto ctx = shared_resources().context();
  auto &source = param_as<Op::SampleSphericalKnotwork::Params>(program, 0);
  source.solid = static_cast<uint8_t>(Pattern::KnotworkSolid::TETRAHEDRON);
  program.prepare(ctx);
  program.bind_temporal_storage(temporal->history, temporal->column);
  program.check_ready();
  program.capture_history();
  source.solid = static_cast<uint8_t>(Pattern::KnotworkSolid::DODECAHEDRON);
  program.prepare(ctx);
  HS_EXPECT_TRUE(program.history_continuous());

  const auto metrics = [&] {
    return In::fragment_binding(program.prepared_block(0)).metrics;
  };
  program.prepare_column(ctx, ctx, 0.0f);
  const void *previous = metrics();
  program.prepare_column(ctx, ctx, 1.0f);
  HS_EXPECT_NE(previous, metrics());
  program.prepare_column(ctx, ctx, 0.0f);
  HS_EXPECT_EQ(previous, metrics());
}

/** @brief A full frame restores the paired palette after a split color suffix. */
inline void test_shader_chain_full_frame_palette_binding() {
  namespace Op = In::Op;
  const auto temporal = std::make_unique<TemporalBlocks>();
  const auto fixture = std::make_unique<ProgramFixture>();
  auto &program = fixture->program;
  const In::ChainEntryRequest CHAIN[] = {
      {"sample", Op::SampleSphericalKnotwork::ID},
      {"coordinate", Op::TransferFragmentCoordinate::ID},
      {"colorize", Op::ColorizeGeneratedPaletteV4::ID},
  };
  if (!expect_compiled(program.compile(CHAIN)))
    return;
  program.bind_temporal_storage(temporal->history, temporal->column);
  const auto ctx = shared_resources().context();
  const auto palette = [&] {
    return In::fragment_binding(program.prepared_block(0)).palette;
  };
  program.prepare(ctx);
  HS_EXPECT_NE(palette(), nullptr);
  program.capture_history();
  param_as<Op::ColorizeGeneratedPaletteV4::Params>(program, 2).palette_mode =
      static_cast<uint8_t>(Op::PaletteMode::COMPLEMENTARY);
  program.prepare(ctx);
  program.prepare_column(ctx, ctx, 0.5f);
  HS_EXPECT_EQ(palette(), nullptr);
  program.prepare(ctx);
  HS_EXPECT_NE(palette(), nullptr);
}

/** @brief Unpaired Knotwork holds its solid until the column interval ends. */
inline void test_shader_chain_knotwork_solid_snap() {
  using Source = In::Op::SampleSphericalKnotwork;
  const auto temporal = std::make_unique<TemporalBlocks>();
  const auto fixture = std::make_unique<ProgramFixture>();
  auto &program = fixture->program;
  const In::ChainEntryRequest CHAIN[] = {
      {"sample", Source::ID},
      {"colorize", In::Op::ColorizeGeneratedPaletteV4::ID},
  };
  if (!expect_compiled(program.compile(CHAIN)))
    return;
  program.bind_temporal_storage(temporal->history, temporal->column);
  const auto ctx = shared_resources().context();
  auto &source = param_as<Source::Params>(program, 0);
  SweepColors previous{}, current{};
  source.solid = static_cast<uint8_t>(Pattern::KnotworkSolid::TETRAHEDRON);
  program.prepare(ctx);
  snapshot_render(program, ctx, previous);
  program.capture_history();
  source.solid = static_cast<uint8_t>(Pattern::KnotworkSolid::DODECAHEDRON);
  program.prepare(ctx);
  snapshot_render(program, ctx, current);

  const auto views = sweep_views();
  for (const float fraction : {0.99f, 1.0f}) {
    program.prepare_column(ctx, ctx, fraction);
    const auto &expected = fraction < 1.0f ? previous : current;
    for (size_t i = 0; i < views.size(); ++i)
      expect_color_within(program.evaluate_column(views[i], ctx, ctx, fraction),
                          expected[i], 1, 1e-6f);
  }
}

/** @brief Preview height and opacity commit with the endpoint parameters. */
inline void test_shader_chain_segue_preview() {
  reset_globals();
  ShaderChainWhiteBox::FX chain;
  chain.init();
  auto draw = [&] {
    chain.draw_frame();
    chain.advance_display();
  };
  auto lit = [&](int first, int end) {
    for (int y = first; y < end; ++y)
      for (int x = 0; x < SMALL_W; ++x) {
        const Pixel p = chain.get_pixel(x, y);
        if (!is_black(p))
          return true;
      }
    return false;
  };
  auto preview = [&](float opacity, float height) {
    return chain.update_parameters(
        {}, ShaderChainPreview{.opacity = opacity, .height_scale = height});
  };
  HS_EXPECT_EQ(preview(1.0f, 0.5f), ParamSetResult::APPLIED);
  draw();
  HS_EXPECT_TRUE(lit(5, 15));
  HS_EXPECT_FALSE(lit(0, 4));
  HS_EXPECT_FALSE(lit(16, SMALL_H));
  HS_EXPECT_EQ(preview(1.0f, 0.0f), ParamSetResult::APPLIED);
  HS_EXPECT_EQ(preview(1.0f, 1.1f), ParamSetResult::INADMISSIBLE);
  draw();
  HS_EXPECT_FALSE(lit(0, SMALL_H));
  HS_EXPECT_EQ(preview(0.0f, 1.0f), ParamSetResult::APPLIED);
  draw();
  HS_EXPECT_FALSE(lit(0, SMALL_H));
  HS_EXPECT_EQ(chain.update_parameters({}), ParamSetResult::APPLIED);
  draw();
  HS_EXPECT_TRUE(lit(0, 4));
  HS_EXPECT_TRUE(lit(16, SMALL_H));
}

/** @brief Every curve and cell glow region read of Knotwork shades alike on
 *  both evaluation paths. */
inline void test_shader_chain_knotwork_fragment_coordinate() {
  using WB = ShaderChainWhiteBox;
  using Coordinate = In::Op::TransferFragmentCoordinate;
  using Source = In::Op::SampleSphericalKnotwork;
  using Frame = PB::FrameIntervalState<PB::ParamsFor<KnotworkSpec>>;
  using Binding = PB::Binding<Frame>;
  using Pipeline = KnotworkSpec::Pipeline<Binding>;
  using Transfer = PB::Stage::Transfer<PB::Transfer::FragmentCoordinate<
      PB::FragmentCoordinateProvider<Binding, "coordinate">>>;
  using Sample = PB::Stage::SampleSphere<
      typename PB::SourcePolicyFor<Source::Params, Binding>::Type>;
  using P = PB::Transfer::FragmentCoordinateParams;
  static_assert(Pipeline::Validation::FRAGMENTS);
  static_assert(
      !PB::PipelineValidation<Binding, Sample,
                              PB::Stage::Transfer<PB::Transfer::Ridge>,
                              Transfer>::FRAGMENTS);
  static_assert(!PB::PipelineValidation<Binding, Transfer>::FRAGMENTS);

  reset_globals();
  WB::FX chain;
  chain.init();
  const In::ChainEntryRequest STRAND[] = {
      {"rotate", "sphere.rotate.v2"},
      {"sample", Source::ID},
      {"coordinate", Coordinate::ID},
      {"colorize", "colorize.generated-palette.v4"},
  };
  if (!expect_compiled(chain.set_chain(STRAND)))
    return;
  const auto params = Knotwork<SMALL_W, SMALL_H>::initial_params();
  auto &program = WB::program(chain);
  param_as<In::Op::RotateChainParams>(program, 0).wander = 0;
  auto &source = param_as<Source::Params>(program, 1);
  source = params.template get<"source">();
  auto &coordinate = param_as<Coordinate::Params>(program, 2);
  auto &color = WB::color_params(chain);
  static_cast<PB::Color::ColorControls &>(color) =
      params.template get<"color">();
  color.mapping_mode = static_cast<uint8_t>(PB::Color::PaletteMapping::BELL);

  constexpr auto CELL_GLOW =
      static_cast<float>(Pattern::KnotworkOutput::CELL_GLOW);
  constexpr auto RIBBONS = static_cast<float>(Pattern::KnotworkOutput::RIBBONS);
  HS_EXPECT_EQ(chain.updateParameter("coordinate.repeats", 1.5f),
               ParamSetResult::INADMISSIBLE);
  HS_EXPECT_EQ(chain.updateParameter("coordinate.read", P::DEPTH),
               ParamSetResult::INADMISSIBLE);
  HS_EXPECT_EQ(coordinate.read, P::IDENTITY);
  HS_EXPECT_EQ(chain.updateParameter("sample.output", CELL_GLOW),
               ParamSetResult::APPLIED);
  const ShaderChainParameterWrite READER[] = {{"coordinate.read", P::PROGRESS}};
  HS_EXPECT_EQ(chain.update_parameters(READER), ParamSetResult::INADMISSIBLE);
  HS_EXPECT_TRUE(chain.parameter_warning("coordinate.read") != nullptr);
  HS_EXPECT_TRUE(chain.parameter_warning("sample.output") == nullptr);
  HS_EXPECT_EQ(coordinate.read, P::IDENTITY);
  HS_EXPECT_EQ(chain.updateParameter("coordinate.read", P::PROGRESS),
               ParamSetResult::INADMISSIBLE);
  HS_EXPECT_EQ(chain.updateParameter("coordinate.read", P::DEPTH),
               ParamSetResult::APPLIED);
  HS_EXPECT_EQ(chain.updateParameter("sample.output", RIBBONS),
               ParamSetResult::INADMISSIBLE);
  HS_EXPECT_EQ(source.output, static_cast<uint8_t>(CELL_GLOW));

  const auto store = std::make_unique<PB::Source::StrandKnotworkStore>();
  Frame frame{};
  store->bind(frame);
  frame.params.template get<"color">() = params.template get<"color">();
  frame.params.template get<"color">().palette_mapping =
      PB::Color::PaletteMapping::BELL;
  frame.palette_mapping =
      PB::Color::PaletteMappingWeights::single(PB::Color::PaletteMapping::BELL);
  struct Read {
    float output;
    uint8_t read, spacing;
    float repeats;
    Pattern::KnotworkIdentity identity;
  };
  int tick = 0;
  for (const Read r : {Read{CELL_GLOW, P::DEPTH, P::EQUAL_COUNT, 3,
                            Pattern::KnotworkIdentity::STRAND},
                       Read{CELL_GLOW, P::DEPTH, P::EQUAL_LENGTH, 2,
                            Pattern::KnotworkIdentity::STRAND},
                       Read{CELL_GLOW, P::IDENTITY, P::EQUAL_COUNT, 1,
                            Pattern::KnotworkIdentity::STRAND},
                       Read{RIBBONS, P::PROGRESS, P::EQUAL_COUNT, 3,
                            Pattern::KnotworkIdentity::STRAND},
                       Read{RIBBONS, P::PROGRESS, P::EQUAL_LENGTH, 5,
                            Pattern::KnotworkIdentity::STRAND},
                       Read{RIBBONS, P::SEGMENT, P::EQUAL_COUNT, 2,
                            Pattern::KnotworkIdentity::STRAND},
                       Read{RIBBONS, P::IDENTITY, P::EQUAL_COUNT, 1,
                            Pattern::KnotworkIdentity::TOPOLOGY}}) {
    HS_CONTEXT("output", static_cast<int>(r.output));
    HS_CONTEXT("read", r.read);
    HS_EXPECT_EQ(chain.updateParameter("coordinate.read", P::IDENTITY),
                 ParamSetResult::APPLIED);
    HS_EXPECT_EQ(chain.updateParameter("sample.output", r.output),
                 ParamSetResult::APPLIED);
    HS_EXPECT_EQ(chain.updateParameter("coordinate.read", r.read),
                 ParamSetResult::APPLIED);
    HS_EXPECT_EQ(chain.updateParameter("coordinate.spacing", r.spacing),
                 ParamSetResult::APPLIED);
    HS_EXPECT_EQ(chain.updateParameter("coordinate.repeats", r.repeats),
                 ParamSetResult::APPLIED);
    HS_EXPECT_EQ(chain.updateParameter("sample.identity",
                                       static_cast<float>(r.identity)),
                 ParamSetResult::APPLIED);
    frame.params.template get<"source">() = source;
    frame.params.template get<"coordinate">() = coordinate;
    size_t visible = 0;
    pin_frame_clock(++tick);
    chain.draw_frame();
    const auto ctx = WB::frame_context(chain);
    frame.palette = ctx.palettes[color.palette_mode];
    frame.hue_rotation_lut = ctx.hue_rotation_lut;
    frame.hue_rotation_gamut = ctx.hue_rotation_gamut;
    const auto prepared = Pipeline::prepare(frame);
    program.prepare(ctx);
    for (const auto &view : sweep_views()) {
      const auto expected = Pipeline::shade(view, prepared);
      expect_color_within(program.evaluate(view, ctx), expected, 1, 1e-6f);
      visible += carrier_live(expected);
    }
    HS_EXPECT_GT(visible, 0u);
    program.capture_history();
    program.advance();
    const PB::FrameInterval interval(frame, frame);
    for (float fraction : {0.0f, .5f, 1.0f}) {
      program.prepare_column(ctx, ctx, fraction);
      const auto column = Pipeline::prepare(interval.at(fraction));
      for (const auto &view : sweep_views())
        expect_color_within(program.evaluate_column(view, ctx, ctx, fraction),
                            Pipeline::shade(view, column), 1, 1e-6f);
    }
    chain.advance_display();
  }
  HS_EXPECT_EQ(store->metrics.builds, 2u);

  // Four overlapping ribbons.
  source = {};
  source.solid =
      static_cast<uint8_t>(Pattern::KnotworkSolid::TRUNCATED_TETRAHEDRON);
  source.ports = static_cast<uint8_t>(Pattern::KnotworkPorts::FOUR);
  source.curve = static_cast<uint8_t>(Pattern::KnotworkCurve::ROUNDOVER);
  source.motif = static_cast<uint8_t>(Pattern::KnotworkMotif::COUNTER_WEAVE);
  source.weave = 0.50584793f;
  source.line_thickness = 0.05611f;
  source.line_softness = 1.0f;
  coordinate.read = P::PROGRESS;
  coordinate.spacing = P::EQUAL_COUNT;
  coordinate.repeats = 1;
  color.mapping_mode = static_cast<uint8_t>(PB::Color::PaletteMapping::LINEAR);
  color.mapping_frequency = 4;
  color.mapping_gap = 1.3515981f;
  color.mapping_phase = 0.7436638f;
  color.phase_oscillation_depth = 0;
  color.phase_motion = 0;
  frame.params.template get<"source">() = source;
  frame.params.template get<"coordinate">() = coordinate;
  auto &palette = frame.params.template get<"color">();
  static_cast<PB::Color::ColorControls &>(palette) = color;
  palette.palette_mapping = PB::Color::PaletteMapping::LINEAR;
  frame.palette_mapping =
      PB::Color::PaletteMappingWeights::single(palette.palette_mapping);
  const math::Vector CROSSING{-0.8107571f, 0.54077059f, 0.22414301f};
  const auto ctx = WB::frame_context(chain);
  program.prepare(ctx);
  const auto result = program.evaluate(CROSSING, ctx);
  HS_EXPECT_GT(result.alpha, 0.99f);
  expect_color_within(Pipeline::shade(CROSSING, Pipeline::prepare(frame)),
                      result, 1, 1e-5f);
  program.capture_history();
  program.advance();
  program.prepare_column(ctx, ctx, 0.5f);
  expect_color_within(program.evaluate_column(CROSSING, ctx, ctx, 0.5f), result,
                      1, 1e-5f);
  hs::clear_mock_time();
}

/** @brief A write that changes a paired source's output and its reader's
 *  register shades the interior columns with the pair it commits. */
inline void test_shader_chain_paired_reader_shares_source_endpoint() {
  using WB = ShaderChainWhiteBox;
  using Coordinate = In::Op::TransferFragmentCoordinate;
  using Source = In::Op::SampleSphericalKnotwork;
  using P = PB::Transfer::FragmentCoordinateParams;
  reset_globals();
  WB::FX chain;
  chain.init();
  const In::ChainEntryRequest STRAND[] = {
      {"sample", Source::ID},
      {"coordinate", Coordinate::ID},
      {"colorize", "colorize.generated-palette.v4"},
  };
  if (!expect_compiled(chain.set_chain(STRAND)))
    return;
  auto &program = WB::program(chain);
  param_as<Source::Params>(program, 0) =
      Knotwork<SMALL_W, SMALL_H>::initial_params().template get<"source">();
  const auto pair = [&](Pattern::KnotworkOutput output, uint8_t read,
                        float repeats) {
    const ShaderChainParameterWrite WRITES[] = {
        {"sample.output", static_cast<float>(output)},
        {"coordinate.read", static_cast<float>(read)},
        {"coordinate.repeats", repeats}};
    HS_EXPECT_EQ(chain.update_parameters(WRITES), ParamSetResult::APPLIED);
  };
  const auto ctx = WB::frame_context(chain);
  SweepColors retained{}, committed{};
  pair(Pattern::KnotworkOutput::RIBBONS, P::PROGRESS, 1);
  program.prepare(ctx);
  snapshot_render(program, ctx, retained);
  program.capture_history();
  pair(Pattern::KnotworkOutput::CELL_GLOW, P::DEPTH, 3);
  HS_EXPECT_TRUE(program.history_continuous());
  program.prepare(ctx);
  snapshot_render(program, ctx, committed);

  const auto views = sweep_views();
  for (const float fraction : {0.0f, 0.5f, 1.0f}) {
    HS_CONTEXT("percent", static_cast<int>(100 * fraction));
    program.prepare_column(ctx, ctx, fraction);
    const auto &expected = fraction > 0 ? committed : retained;
    for (size_t i = 0; i < views.size(); ++i)
      expect_color_within(program.evaluate_column(views[i], ctx, ctx, fraction),
                          expected[i], 1, 1e-6f);
  }
}

/** @brief AlienCore's stages with the affine warp before the mirror warp. */
struct AffineThroughMirrorSpec : AlienCoreSpec {
  /** @brief Stage chain with the mirror warp between the affine warp and the
   *  sample.
   * @tparam B The effect's Binding. */
  template <typename B>
  using Pipeline = Pullback::Pipeline<
      B, Pullback::Stage::Rotate<Pullback::OuterCameraProvider<B>>,
      Pullback::Stage::Placed<
          Pullback::CodeEmission::INLINE_ONLY,
          Pullback::Stage::Lens<typename Pullback::LensPolicyFor<
              Pullback::FixedGlitchParams, B>::Type>,
          Pullback::Stage::Project<typename Pullback::ProjectionPolicyFor<
              Pullback::ProjectionKind::GNOMONIC_FOLDED, B>::Type>>,
      Pullback::Stage::Warp<typename Pullback::WarpPolicyFor<
          Pullback::AffineParams, B, "affine", false,
          Pullback::AffineForm::TRANSLATES>::Type>,
      Pullback::Stage::Warp<typename Pullback::WarpPolicyFor<
          Pullback::MirrorParams, B, "outer_warp", false>::Type>,
      Pullback::Stage::Sample<typename Pullback::SourcePolicyFor<
                                  Pullback::GridSourceParams, B>::Type,
                              Pullback::Weight::Projection,
                              typename Pullback::CoveragePolicyFor<
                                  Pullback::ProjectionCoverageMode::EDGE_FADE,
                                  B, Pullback::EdgeValueParams>::Type>,
      Pullback::Stage::Colorize<
          Pullback::Color::GeneratedPalette<Pullback::ColorProvider<
              B, Pullback::Color::BrightnessEnvelope::NONE>>>,
      Pullback::Stage::Modulate<
          Pullback::Color::Modulate<Pullback::ModulationProvider<
              B, "modulation", Pattern::SourceKind::NOISE,
              Pattern::Evaluation::BAKED_CUBE>>>>;
};

/** @brief AlienCore's preset over `AffineThroughMirrorSpec`. */
struct AffineThroughMirrorProbe
    : Pullback::ComposedEffect<SMALL_W, SMALL_H, AffineThroughMirrorProbe,
                               AffineThroughMirrorSpec,
                               Control::HookOwnership::INHERITED> {
  /// Snapshot layout version of the probe.
  static constexpr uint32_t PARAMETER_SCHEMA_VERSION = 1;
  /// Frames the probe holds its preset.
  static constexpr uint16_t PRESET_DWELL_FRAMES = 600;
  /// AlienCore's initial parameters.
  static constexpr auto PRESETS = [] {
    const auto alien = AlienCore<SMALL_W, SMALL_H>::initial_params();
    std::array<PresetEntry<Params>, 1> rows{};
    auto &params = rows[0].params;
    params.template get<"projection">() = alien.template get<"projection">();
    params.template get<"outer_warp">() = alien.template get<"outer_warp">();
    params.template get<"affine">() = alien.template get<"affine">();
    params.template get<"source">() = alien.template get<"source">();
    params.template get<"value">() = alien.template get<"value">();
    params.template get<"color">() = alien.template get<"color">();
    params.template get<"modulation">() = alien.template get<"modulation">();
    return rows;
  }();
};

/** @brief The interpreter shades AlienCore's stages as the compiled effect
 *  does, with the affine warp after or before the mirror warp.
 * @tparam FX Compiled effect over AlienCore's stages.
 * @tparam AffineFirst Whether the affine warp precedes the mirror warp.
 * @param params The compiled effect's parameters. */
template <typename FX, bool AffineFirst>
void check_composed_frame_parity(typename FX::Params params) {
  constexpr size_t MIRROR = AffineFirst ? 4 : 3;
  constexpr size_t AFFINE = AffineFirst ? 3 : 4;
  reset_globals();
  params.template get<"projection">().camera_wander = 0.0f;
  params.template get<"modulation">().modulation.mechanic.amount = 0.0f;
  std::array<typename FX::FrameState, 5> references;
  {
    FX composed;
    composed.init();
    ComposedFrameWhiteBox::set_params(composed, params);
    for (size_t frame = 0; frame < references.size(); ++frame) {
      pin_frame_clock(static_cast<int>(frame) + 1);
      ComposedFrameWhiteBox::advance(composed);
      references[frame] = composed.frame_for_test();
    }
  }

  reset_globals();
  ShaderChainWhiteBox::FX chain;
  chain.init();
  In::ChainEntryRequest entries[] = {
      {"camera", "sphere.rotate.v2"},
      {"lens", "sphere.lens.glitch.v2"},
      {"project", "project.gnomonic.v2"},
      {"warp", "warp.mirror-tile.v2"},
      {"affine", "warp.affine.v4"},
      {"sample", "sample.grid.v4"},
      {"colorize", "colorize.generated-palette.v4"},
  };
  if constexpr (AffineFirst)
    std::swap(entries[MIRROR], entries[AFFINE]);
  if (!expect_compiled(chain.set_chain(entries))) {
    hs::clear_mock_time();
    return;
  }
  auto &program = ShaderChainWhiteBox::program(chain);
  param_as<In::Op::RotateChainParams>(program, 0).wander =
      params.template get<"projection">().camera_wander;
  auto &projection = param_as<In::Op::GnomonicChainParams>(program, 2);
  projection.frame = static_cast<uint8_t>(Pullback::ProjectionFrame::IDENTITY);
  projection.singularity_fade =
      params.template get<"projection">().singularity_fade;
  static_cast<PB::MirrorParams &>(param_as<In::Op::MirrorWarpParams>(
      program, MIRROR)) = params.template get<"outer_warp">();
  static_cast<PB::AffineParams &>(param_as<In::Op::AffineWarpParams>(
      program, AFFINE)) = params.template get<"affine">();
  auto &source = param_as<In::Op::GridSampleParams>(program, 5);
  static_cast<PB::GridSourceParams &>(source) = params.template get<"source">();
  source.edge_width = params.template get<"value">().edge_width;
  source.coverage_mode =
      static_cast<uint8_t>(In::Op::ProjectionCoverageMode::EDGE_FADE);
  auto &color = ShaderChainWhiteBox::color_params(chain);
  static_cast<PB::Color::ColorControls &>(color) =
      params.template get<"color">();
  color.mapping_mode =
      static_cast<uint8_t>(params.template get<"color">().palette_mapping);

  size_t visible = 0;
  for (size_t index = 0; index < references.size(); ++index) {
    const int frame = static_cast<int>(index) + 1;
    HS_CONTEXT("frame", frame);
    draw_pinned_frame(chain, frame);
    const In::FrameContext ctx = ShaderChainWhiteBox::frame_context(chain);
    auto reference = references[index];
    reference.palette = ctx.palettes[color.palette_mode];
    reference.hue_rotation_lut = ctx.hue_rotation_lut;
    reference.hue_rotation_gamut = ctx.hue_rotation_gamut;
    const auto prepared = FX::RenderPipeline::prepare(reference);
    for (const math::Vector &view : sweep_views()) {
      const Color4 expected = FX::shade(view, prepared);
      const Color4 actual = program.evaluate(view, ctx);
      expect_color_within(actual, expected, 1, 1e-6f);
      visible += carrier_live(expected);
    }
  }
  HS_EXPECT_GT(visible, 0u);
  hs::clear_mock_time();
}

/** @brief Interpreter shading matches compiled AlienCore. */
inline void test_shader_chain_composed_frame_parity() {
  using FX = AlienCore<SMALL_W, SMALL_H>;
  check_composed_frame_parity<FX, false>(FX::initial_params());
}

/** @brief An affine entry separated from the sample by a mirror warp winds
 *  the sample's lattice, as the compiled affine does. */
inline void test_shader_chain_composed_frame_parity_affine_through_warp() {
  using FX = AffineThroughMirrorProbe;
  check_composed_frame_parity<FX, true>(FX::PRESETS[0].params);
}

/// The default effect registers its schema and accepts coverage edits.
inline void test_shader_chain_effect_registers_params() {
  reset_globals();
  ShaderChain<SMALL_W, SMALL_H> effect;
  effect.init();
  HS_EXPECT_TRUE(effect.strobe_columns());
  size_t expected = 0;
  for (const In::ChainEntryRequest &entry : DEFAULT_CHAIN) {
    const auto *op = require_operator(entry.operator_id);
    if (!op)
      return;
    expected += op->schema_count;
  }
  const ParamList &params = effect.getParameters();
  HS_EXPECT_EQ(params.size(), expected);
  HS_EXPECT_TRUE(params.find("camera.wander") != nullptr);
  HS_EXPECT_TRUE(params.find("project.singularity-fade") != nullptr);
  HS_EXPECT_TRUE(params.find("sample.pattern-freq") != nullptr);
  HS_EXPECT_TRUE(params.find("colorize.palette-chroma") != nullptr);
  const ParamDef *coverage = params.find("sample.coverage-mode");
  HS_EXPECT_TRUE(coverage != nullptr);
  if (!coverage)
    return;
  HS_EXPECT_TRUE(coverage->is_enum());
  using Mode = In::Op::ProjectionCoverageMode;
  constexpr auto FADE = static_cast<size_t>(Mode::EDGE_FADE);
  constexpr auto SQUARED = static_cast<size_t>(Mode::EDGE_FADE_SQUARED);
  HS_EXPECT_EQ(coverage->option_count,
               static_cast<int>(std::size(In::Op::COVERAGE_MODE_IDS)));
  HS_EXPECT_TRUE(std::string_view(coverage->options[FADE]) == "edge-fade");
  HS_EXPECT_TRUE(std::string_view(coverage->options[SQUARED]) ==
                 "edge-fade-squared");
  HS_EXPECT_EQ(
      effect.updateParameter(
          "sample.coverage-mode",
          static_cast<float>(In::Op::ProjectionCoverageMode::EDGE_FADE)),
      ParamSetResult::APPLIED);
  HS_EXPECT_EQ(param_as<In::Op::GridSampleParams>(
                   ShaderChainWhiteBox::program(effect), 2)
                   .coverage_mode,
               static_cast<uint8_t>(In::Op::ProjectionCoverageMode::EDGE_FADE));

  hs_test::run_frames(effect, 4);
  HS_EXPECT_GT((frame_energy<SMALL_W, SMALL_H>(effect)), 0u);
}

/// Invalid axis edits and failed batches leave requested values intact.
inline void test_shader_chain_parameter_admission() {
  reset_globals();
  ShaderChain<SMALL_W, SMALL_H> effect;
  effect.init();
  const In::ChainEntryRequest CHAIN[] = {
      {"lens", "sphere.lens.mobius.v3"},
      {"project", "project.stereographic.v2"},
      {"warp", "warp.curl-flow.v2"},
      {"sample", "sample.grid.v4"},
      {"colorize", "colorize.generated-palette.v4"},
  };
  if (!expect_compiled(effect.set_chain(CHAIN)))
    return;
  ShaderChainWhiteBox::ensure_modulation(effect);
  HS_EXPECT_EQ(
      effect.updateParameter("modulation.modulation-evaluation",
                             static_cast<float>(Pattern::Evaluation::DIRECT)),
      ParamSetResult::APPLIED);
  HS_EXPECT_EQ(effect.updateParameter(
                   "modulation.modulation-source",
                   static_cast<float>(Pattern::SourceKind::SPHERE_SMOOTH_GRID)),
               ParamSetResult::APPLIED);
  HS_EXPECT_EQ(effect.updateParameter("modulation.grid-axis-x", 0.5f),
               ParamSetResult::APPLIED);
  HS_EXPECT_EQ(requested_param(effect, "modulation.grid-axis-x"), 0.5f);
  HS_EXPECT_TRUE(effect.parameter_warning("modulation.grid-axis-x") == nullptr);
  HS_EXPECT_EQ(effect.updateParameter("modulation.grid-axis-x", 1.0f),
               ParamSetResult::APPLIED);
  HS_EXPECT_EQ(effect.updateParameter("modulation.grid-axis-y", 0.0f),
               ParamSetResult::APPLIED);
  HS_EXPECT_EQ(requested_param(effect, "modulation.grid-axis-y"), 0.0f);
  HS_EXPECT_EQ(effect.updateParameter("modulation.grid-axis-x", 0.0f),
               ParamSetResult::INADMISSIBLE);
  HS_EXPECT_EQ(requested_param(effect, "modulation.grid-axis-x"), 1.0f);
  const ParamDef *strength_param = effect.getParameters().find("warp.strength");
  HS_EXPECT_TRUE(strength_param != nullptr);
  if (!strength_param)
    return;
  const ParamDef &strength = *strength_param;
  HS_EXPECT_EQ(effect.updateParameter("warp.strength", 30.0f),
               ParamSetResult::APPLIED);
  HS_EXPECT_TRUE(effect.parameter_warning("warp.strength") == nullptr);
  HS_EXPECT_EQ(strength.get_requested(), strength.max);
  HS_EXPECT_TRUE(effect.animations_paused());
  HS_EXPECT_EQ(effect.accepted_parameter_value(strength), strength.max);
  effect.draw_frame();
  effect.advance_display();
  effect.updateParameter("warp.strength", 0.0f);
  HS_EXPECT_TRUE(effect.parameter_warning("warp.strength") == nullptr);
  HS_EXPECT_EQ(effect.accepted_parameter_value(strength), 0.0f);
  const ShaderChainParameterWrite VALID_BATCH[] = {{"lens.spin-x", 1.0f},
                                                   {"lens.push-x", -2.0f}};
  HS_EXPECT_EQ(effect.update_parameters(VALID_BATCH), ParamSetResult::APPLIED);
  for (const auto &write : VALID_BATCH)
    HS_EXPECT_EQ(requested_param(effect, write.name), write.value);
  const ShaderChainParameterWrite UNKNOWN_BATCH[] = {{"lens.spin-x", 0.5f},
                                                     {"missing", 0.0f}};
  HS_EXPECT_EQ(effect.update_parameters(UNKNOWN_BATCH),
               ParamSetResult::UNKNOWN_PARAM);
  const ShaderChainParameterWrite NONFINITE_BATCH[] = {{"lens.spin-x", 0.5f},
                                                       {"lens.push-x", NAN}};
  HS_EXPECT_EQ(effect.update_parameters(NONFINITE_BATCH),
               ParamSetResult::NON_FINITE);
  for (const auto &write : VALID_BATCH)
    HS_EXPECT_EQ(requested_param(effect, write.name), write.value);
  effect.draw_frame();
  effect.advance_display();
}

/// Edge-dependent modes require a projection that supplies edge distances.
inline void test_shader_chain_edge_distance_admission() {
  struct UnrelatedModel {
    struct Params {
      float coverage_mode;
      float envelope;
    };
  };
  static_assert(In::Detail::model_requires_edge_distance<UnrelatedModel>() ==
                nullptr);
  []<typename... Models>(PB::Detail::TypeList<Models...>) {
    unsigned checked = 0;
    (
        [&] {
          using Params = typename Models::Params;
          constexpr bool HAS_ENVELOPE = requires(Params p) {
            requires std::same_as<decltype(p.envelope), uint8_t>;
          };
          constexpr bool HAS_COVERAGE_MODE = requires(Params p) {
            requires std::same_as<decltype(p.coverage_mode), uint8_t>;
          };
          if constexpr (HAS_ENVELOPE || HAS_COVERAGE_MODE) {
            ++checked;
            Params params{};
            const auto predicate =
                In::Detail::model_requires_edge_distance<Models>();
            HS_EXPECT_TRUE(predicate != nullptr);
            if (!predicate)
              return;
            if constexpr (HAS_ENVELOPE) {
              params.envelope = 0;
              HS_EXPECT_FALSE(predicate(&params));
              params.envelope =
                  static_cast<uint8_t>(PB::Warp::Envelope::EDGE_FADE);
              HS_EXPECT_TRUE(predicate(&params));
            } else {
              params.coverage_mode =
                  static_cast<uint8_t>(In::Op::ProjectionCoverageMode::WEIGHT);
              HS_EXPECT_FALSE(predicate(&params));
              params.coverage_mode = static_cast<uint8_t>(
                  In::Op::ProjectionCoverageMode::EDGE_FADE);
              HS_EXPECT_TRUE(predicate(&params));
              params.coverage_mode = static_cast<uint8_t>(
                  In::Op::ProjectionCoverageMode::EDGE_FADE_SQUARED);
              HS_EXPECT_TRUE(predicate(&params));
            }
          }
        }(),
        ...);
    HS_EXPECT_GE(checked, 9u);
  }(In::OperatorModels{});
  reset_globals();
  ShaderChain<SMALL_W, SMALL_H> effect;
  effect.init();
  const In::ChainEntryRequest CHAIN[] = {
      {"project", "project.folded-sinusoidal.v2"},
      {"warp", "warp.wave-shear.v2"},
      {"sample", "sample.grid.v4"},
      {"colorize", "colorize.generated-palette.v4"},
  };
  expect_compiled(effect.set_chain(CHAIN));
  constexpr float EDGE_FADE =
      static_cast<float>(In::Op::ProjectionCoverageMode::EDGE_FADE);
  constexpr float FOLDED =
      static_cast<float>(PB::Projection::CubedSphereLayout::FOLDED);
  const float accepted_coverage =
      requested_param(effect, "sample.coverage-mode");
  HS_EXPECT_EQ(effect.updateParameter("sample.coverage-mode", EDGE_FADE),
               ParamSetResult::INADMISSIBLE);
  HS_EXPECT_TRUE(effect.parameter_warning("sample.coverage-mode") != nullptr);
  const ParamDef *envelope = effect.getParameters().find("warp.envelope");
  const ParamDef *coverage_mode =
      effect.getParameters().find("sample.coverage-mode");
  HS_EXPECT_TRUE(envelope != nullptr && coverage_mode != nullptr);
  if (!envelope || !coverage_mode)
    return;
  const float accepted_envelope = envelope->get_requested();
  const ShaderChainParameterWrite WRITES[] = {
      {"warp.envelope", static_cast<float>(PB::Warp::Envelope::EDGE_FADE)}};
  HS_EXPECT_EQ(effect.update_parameters(WRITES), ParamSetResult::INADMISSIBLE);
  HS_EXPECT_EQ(requested_param(effect, "warp.envelope"), accepted_envelope);
  HS_EXPECT_TRUE(effect.parameter_warning("warp.envelope") != nullptr);
  HS_EXPECT_EQ(requested_param(effect, "sample.coverage-mode"),
               accepted_coverage);

  const In::ChainEntryRequest CUBE[] = {
      {"project", "project.cubed-sphere.v1"}, CHAIN[1], CHAIN[2], CHAIN[3]};
  expect_compiled(effect.set_chain(CUBE));
  HS_EXPECT_EQ(effect.updateParameter("sample.coverage-mode", EDGE_FADE),
               ParamSetResult::APPLIED);
  HS_EXPECT_EQ(effect.updateParameter("project.layout", FOLDED),
               ParamSetResult::INADMISSIBLE);
  HS_EXPECT_EQ(requested_param(effect, "project.layout"),
               static_cast<float>(PB::Projection::CubedSphereLayout::UNFOLDED));
  const ShaderChainParameterWrite FOLD_ONLY[] = {{"project.layout", FOLDED}};
  HS_EXPECT_EQ(effect.update_parameters(FOLD_ONLY),
               ParamSetResult::INADMISSIBLE);
  HS_EXPECT_EQ(requested_param(effect, "project.layout"),
               static_cast<float>(PB::Projection::CubedSphereLayout::UNFOLDED));
  HS_EXPECT_TRUE(effect.parameter_warning("project.layout") != nullptr);
  HS_EXPECT_TRUE(effect.parameter_warning("sample.coverage-mode") == nullptr);
  const ShaderChainParameterWrite FOLD[] = {
      {"project.layout", FOLDED},
      {"sample.coverage-mode",
       static_cast<float>(In::Op::ProjectionCoverageMode::NONE)}};
  HS_EXPECT_EQ(effect.update_parameters(FOLD), ParamSetResult::APPLIED);
  HS_EXPECT_EQ(effect.updateParameter("sample.coverage-mode", EDGE_FADE),
               ParamSetResult::INADMISSIBLE);
  HS_EXPECT_EQ(effect.update_parameters(WRITES), ParamSetResult::INADMISSIBLE);
}

/** @brief A chain whose combined plane growth could overflow is refused on
    every admission path; ordinary extreme compositions still admit. */
inline void test_shader_chain_plane_growth_admission() {
  using WB = ShaderChainWhiteBox;
  AffineWarpChain fixture;
  constexpr int WARPS = AffineWarpChain::WARPS;
  constexpr float MIN_SCALE = AffineWarpChain::MIN_SCALE;
  const auto &chain = fixture.chain;
  const auto &scale_x = fixture.scale_x;
  const auto &scale_y = fixture.scale_y;
  reset_globals();
  WB::FX effect;
  effect.init();
  expect_compiled(effect.set_chain(chain));
  std::vector<ShaderChainParameterWrite> all;
  for (int index = 0; index < WARPS; ++index) {
    all.push_back({scale_x[index].c_str(), MIN_SCALE});
    all.push_back({scale_y[index].c_str(), MIN_SCALE});
  }
  HS_EXPECT_EQ(effect.update_parameters(all), ParamSetResult::INADMISSIBLE);
  HS_EXPECT_TRUE(effect.parameter_warning(scale_x[0].c_str()) ==
                 In::PLANE_GROWTH_WARNING);
  HS_EXPECT_EQ(requested_param(effect, scale_x[0].c_str()), 1.0f);

  int admitted = 0;
  for (; admitted < WARPS; ++admitted) {
    const ShaderChainParameterWrite step[] = {
        {scale_x[admitted].c_str(), MIN_SCALE},
        {scale_y[admitted].c_str(), MIN_SCALE}};
    if (effect.update_parameters(step) != ParamSetResult::APPLIED)
      break;
  }
  HS_EXPECT_EQ(admitted, AffineWarpChain::ADMITTED);
  HS_EXPECT_TRUE(
      effect.parameter_warning(scale_x[AffineWarpChain::ADMITTED].c_str()) ==
      In::PLANE_GROWTH_WARNING);
  HS_EXPECT_EQ(effect.updateParameter(
                   scale_y[AffineWarpChain::ADMITTED].c_str(), MIN_SCALE),
               ParamSetResult::INADMISSIBLE);
  HS_EXPECT_TRUE(
      effect.parameter_warning(scale_y[AffineWarpChain::ADMITTED].c_str()) ==
      In::PLANE_GROWTH_WARNING);
  HS_EXPECT_EQ(
      requested_param(effect, scale_y[AffineWarpChain::ADMITTED].c_str()),
      1.0f);
  HS_EXPECT_EQ(
      effect.updateParameter(scale_x[AffineWarpChain::ADMITTED].c_str(), 1.5f),
      ParamSetResult::APPLIED);

  const ChainSnapshot live = effect.snapshot();
  ChainSnapshot overflowing = live;
  for (auto &parameter : overflowing.parameters)
    if (parameter.name == scale_y[AffineWarpChain::ADMITTED])
      parameter.value = MIN_SCALE;
  HS_EXPECT_EQ(effect.restore_snapshot(overflowing),
               ChainSnapshotRestoreResult::INVALID_VALUE);
  HS_EXPECT_EQ(
      requested_param(effect, scale_y[AffineWarpChain::ADMITTED].c_str()),
      1.0f);
  HS_EXPECT_EQ(effect.restore_snapshot(live),
               ChainSnapshotRestoreResult::APPLIED);
  effect.draw_frame();
  effect.advance_display();
  auto &program = WB::program(effect);
  const In::FrameContext ctx = WB::frame_context(effect);
  for (const math::Vector &view : sweep_views()) {
    const PB::PlaneSample plane =
        run_to_plane(program, ctx, PB::SphereSample{view, 0.0f}, WARPS + 1);
    HS_EXPECT_LE(std::hypot(plane.coords.re, plane.coords.im),
                 In::MAX_PLANE_BOUND);
    HS_EXPECT_TRUE(std::isfinite(plane.path_length));
  }

  const In::ChainEntryRequest ORDINARY[] = {
      {"camera", "sphere.rotate.v2"},
      {"project", "project.gnomonic.v2"},
      {"warp", "warp.affine.v4"},
      {"polar", "warp.polar-chart.v2"},
      {"sample", "sample.tessellation.v3"},
      {"colorize", "colorize.generated-palette.v4"},
  };
  expect_compiled(effect.set_chain(ORDINARY));
  const ShaderChainParameterWrite EXTREME[] = {
      {"warp.scale-x", MIN_SCALE},    {"warp.scale-y", 64.0f},
      {"warp.shear", -4.0f},          {"warp.translation-x", 4.0f},
      {"warp.translation-y", -4.0f},  {"warp.lattice-period", 100.0f},
      {"polar.radial-scale", 64.0f},  {"polar.radial-phase", 6.0f},
      {"polar.angular-phase", -6.0f}, {"polar.harmonic", 15.0f}};
  HS_EXPECT_EQ(effect.update_parameters(EXTREME), ParamSetResult::APPLIED);
  effect.draw_frame();
  effect.advance_display();
}

/** @brief Refuses invalid source previews without changing params or history. */
inline void test_shader_chain_source_preview_refusals() {
  using WB = ShaderChainWhiteBox;
  reset_globals();
  WB::FX effect;
  effect.init();
  const AffineWarpChain fixture;
  if (!expect_compiled(effect.set_chain(fixture.chain)))
    return;
  std::vector<ShaderChainParameterWrite> scales{
      {"warp0.translation-x", 8.0f},
      {"warp0.repeat-cells", 16.0f},
      {fixture.scale_x[AffineWarpChain::ADMITTED + 1].c_str(), 4.7f},
  };
  for (int index = 1; index <= AffineWarpChain::ADMITTED; ++index)
    scales.push_back(
        {fixture.scale_x[index].c_str(), AffineWarpChain::MIN_SCALE});
  const auto admission = effect.update_parameters(scales);
  HS_EXPECT_EQ(admission, ParamSetResult::APPLIED);
  if (admission != ParamSetResult::APPLIED)
    return;

  auto &program = WB::program(effect);
  program.capture_history();
  HS_EXPECT_TRUE(program.history_continuous());
  const auto param_bytes = [&] {
    std::vector<uint8_t> bytes;
    for (size_t index = 0; index < program.ops().size(); ++index) {
      const auto *params = program.param_block(index);
      const size_t size = program.ops()[index].op->runtime.param.size;
      bytes.insert(bytes.end(), params, params + size);
    }
    return bytes;
  };
  const auto baseline = param_bytes();
  const ShaderChainParameterWrite WRITES[] = {
      {"colorize.palette-chroma", .73f}};
  const auto refuse = [&](const ShaderChainSourceMorphWrite &morph,
                          ParamSetResult result) {
    HS_EXPECT_EQ(
        effect.update_parameters(WRITES, ShaderChainPreview{.morph = &morph}),
        result);
    HS_EXPECT_TRUE(param_bytes() == baseline);
    HS_EXPECT_TRUE(program.history_continuous());
  };
  constexpr In::SourceMorphTime TIME{
      .evaluation = 1, .duration = 4, .snap = false};
  {
    HS_CONTEXT("empty duration");
    refuse({"sample", {}, {}, {}}, ParamSetResult::INADMISSIBLE);
  }
  {
    HS_CONTEXT("evaluation past end");
    refuse({"sample", {}, {}, {.evaluation = 5, .duration = 4, .snap = false}},
           ParamSetResult::INADMISSIBLE);
  }
  {
    HS_CONTEXT("missing instance");
    refuse({"missing", {}, {}, TIME}, ParamSetResult::UNKNOWN_PARAM);
  }
  {
    HS_CONTEXT("projection instance");
    refuse({"project", {}, {}, TIME}, ParamSetResult::INADMISSIBLE);
  }

  const ShaderChainParameterWrite LARGE_LATTICE[] = {
      {"sample.pattern-freq", Pattern::SOURCE_FREQUENCY.min}};
  for (bool incoming : {false, true}) {
    HS_CONTEXT("incoming endpoint", incoming);
    const std::span<const ShaderChainParameterWrite> large = LARGE_LATTICE;
    const std::span<const ShaderChainParameterWrite> live;
    refuse({"sample", incoming ? live : large, incoming ? large : live, TIME},
           ParamSetResult::INADMISSIBLE);
    HS_EXPECT_TRUE(effect.parameter_warning("sample.pattern-freq") ==
                   In::PLANE_GROWTH_WARNING);
  }
}

/** @brief A manual slider write clears preview state and temporal history. */
inline void test_shader_chain_manual_write_ends_preview() {
  using WB = ShaderChainWhiteBox;
  using Kind = PB::Source::PlanarKind;
  reset_globals();
  WB::FX effect;
  effect.init();
  const In::ChainEntryRequest CHAIN[] = {
      {"project", In::Op::ProjectStereographic::ID},
      {"sample", In::Op::SamplePlanar::ID},
      {"colorize", In::Op::ColorizeGeneratedPaletteV4::ID},
      {"modulation", In::Op::ModulateColorV1::ID},
  };
  if (!expect_compiled(effect.set_chain(CHAIN)))
    return;

  const ShaderChainParameterWrite COLOR[] = {
      {"colorize.palette-type",
       static_cast<float>(In::Op::PaletteType::GENERATED)},
      {"colorize.palette-chroma", .05f},
  };
  HS_EXPECT_EQ(effect.update_parameters(COLOR), ParamSetResult::APPLIED);
  auto &program = WB::program(effect);
  const PB::FieldSample SAMPLE{.37f, 1.0f, math::X_AXIS, 0};
  const auto palette_color = [&] {
    const auto ctx = WB::frame_context(effect);
    program.prepare(ctx);
    return run_entry<Color4>(program, ctx, 2, SAMPLE).color;
  };
  const Pixel unblended = palette_color();

  const ShaderChainParameterWrite PALETTE_TO[] = {
      {"colorize.palette-chroma", .6f}};
  const ShaderChainColorMorphWrite palette{"colorize", COLOR, PALETTE_TO, .5f};
  constexpr float DIRECT = static_cast<float>(Pattern::Evaluation::DIRECT);
  const ShaderChainParameterWrite MODULATION_FROM[] = {
      {"modulation.modulation-source",
       static_cast<float>(Pattern::SourceKind::NOISE)},
      {"modulation.modulation-evaluation", DIRECT},
      {"modulation.modulation-amount", .7f},
  };
  const ShaderChainParameterWrite MODULATION_TO[] = {
      {"modulation.modulation-source",
       static_cast<float>(Pattern::SourceKind::DISPLACEMENT)},
      {"modulation.modulation-evaluation", DIRECT},
      {"modulation.modulation-amount", .2f},
  };
  const ShaderChainColorMorphWrite modulation{"modulation", MODULATION_FROM,
                                              MODULATION_TO, .5f};
  constexpr auto GRID = static_cast<uint8_t>(Kind::GRID);
  constexpr auto SPIRAL = static_cast<uint8_t>(Kind::SPIRAL);
  const ShaderChainParameterWrite SOURCE_TO[] = {{"sample.source", SPIRAL}};
  const ShaderChainSourceMorphWrite source_morph{
      "sample", {}, SOURCE_TO, {.evaluation = 4, .duration = 4, .snap = false}};
  const ShaderChainParameterWrite PREVIEW[] = {
      {"sample.source", GRID, In::EnumBlend{GRID, SPIRAL, .5f}},
      {"colorize.palette-chroma", .2f},
  };
  const auto preview = effect.update_parameters(
      PREVIEW, ShaderChainPreview{.morph = &source_morph,
                                  .modulations = std::span(&modulation, 1),
                                  .palette = &palette});
  HS_EXPECT_EQ(preview, ParamSetResult::APPLIED);
  if (preview != ParamSetResult::APPLIED)
    return;
  const auto &source = param_as<In::Op::PlanarSampleParams>(program, 1);
  HS_EXPECT_TRUE(source.source_blend.active);
  HS_EXPECT_EQ(WB::frame_context(effect).modulation_morphs.size(), 1u);
  HS_EXPECT_NE(palette_color(), unblended);
  program.capture_history();
  HS_EXPECT_TRUE(program.history_continuous());

  HS_EXPECT_EQ(effect.updateParameter("colorize.palette-chroma", .05f),
               ParamSetResult::APPLIED);
  HS_EXPECT_FALSE(program.history_continuous());
  HS_EXPECT_EQ(palette_color(), unblended);
  HS_EXPECT_TRUE(WB::frame_context(effect).modulation_morphs.empty());
  HS_EXPECT_FALSE(source.source_blend.active);
  HS_EXPECT_FALSE(program.clear_source_morph());
}

/// Changing an instance name refreshes the schema and parameter names.
inline void test_shader_chain_effect_rebind_generation() {
  reset_globals();
  ShaderChain<SMALL_W, SMALL_H> effect;
  effect.init();
  const uint32_t initial = effect.getParameterSchemaGeneration();
  const In::ChainEntryRequest EDITED[] = {
      {"camera2", "sphere.rotate.v2"},
      {"project", "project.stereographic.v2"},
      {"sample", "sample.grid.v4"},
      {"colorize", "colorize.generated-palette.v4"},
  };
  const In::ChainRefusal committed = effect.set_chain(EDITED);
  expect_compiled(committed);
  // set_chain rebinds before returning: fresh generation, fresh names.
  HS_EXPECT_NE(effect.getParameterSchemaGeneration(), initial);
  HS_EXPECT_TRUE(effect.getParameters().find("camera2.wander") != nullptr);
  HS_EXPECT_TRUE(effect.getParameters().find("camera.wander") == nullptr);
  effect.draw_frame();
  effect.advance_display();
}

/// A refused chain preserves the schema and renders the committed program.
inline void test_shader_chain_effect_refusal_keeps_schema() {
  reset_globals();
  ShaderChain<SMALL_W, SMALL_H> effect;
  effect.init();
  const uint32_t committed = effect.getParameterSchemaGeneration();
  const size_t param_count = effect.getParameters().size();
  const In::ChainEntryRequest UNKNOWN[] = {
      {"camera", "sphere.rotate.v2"},
      {"warp", "warp.unknown.v2"},
  };
  const In::ChainRefusal refusal = effect.set_chain(UNKNOWN);
  HS_EXPECT_EQ(refusal.code, In::ChainStatus::UNKNOWN_OPERATOR);
  HS_EXPECT_EQ(refusal.entry_index, 1);
  // Definitions, generation, and the committed program survive, and the
  // effect still renders.
  HS_EXPECT_EQ(effect.getParameterSchemaGeneration(), committed);
  HS_EXPECT_EQ(effect.getParameters().size(), param_count);
  HS_EXPECT_TRUE(effect.getParameters().find("camera.wander") != nullptr);
  hs_test::run_frames(effect, 2);
  HS_EXPECT_GT((frame_energy<SMALL_W, SMALL_H>(effect)), 0u);
}

/** @brief Pause gates preset selection only: chain clocks and the visible
    palette keep advancing. */
inline void test_shader_chain_pause_semantics() {
  using WB = ShaderChainWhiteBox;
  reset_globals();
  WB::FX effect;
  effect.init();
  HS_EXPECT_EQ(effect.updateParameter("sample.speed", 0.05f),
               ParamSetResult::APPLIED);
  HS_EXPECT_EQ(effect.updateParameter("camera.wander", 1.0f),
               ParamSetResult::APPLIED);
  effect.setAnimationsPaused(true);
  const In::Op::SourceClockState source_before =
      state_as<In::Op::SourceClockState>(WB::program(effect), 2);
  const math::Quaternion wander_before =
      state_as<In::Op::SpatialWalkState>(WB::program(effect), 0).wander;
  const Pixel color_before = WB::palette_color(effect, 0.25f);

  hs_test::run_frames(effect, 60);

  HS_EXPECT_TRUE(effect.animations_paused());
  HS_EXPECT_NE(
      state_as<In::Op::SourceClockState>(WB::program(effect), 2).primary,
      source_before.primary);
  HS_EXPECT_TRUE(
      state_as<In::Op::SpatialWalkState>(WB::program(effect), 0).wander !=
      wander_before);
  const Pixel color_after = WB::palette_color(effect, 0.25f);
  HS_EXPECT_TRUE(color_after != color_before);
  HS_EXPECT_GT((frame_energy<SMALL_W, SMALL_H>(effect)), 0u);
}

/**
 * @brief Renders the default ShaderChain with temporal sampling disabled,
 *        switching to a hue-noise program at frame 60.
 * @param clips Clip schedule to apply, or null for none.
 * @return Every displayed frame.
 */
inline RenderRun
shader_chain_instantaneous_run(const ClipSchedule<SMALL_W, SMALL_H> *clips) {
  using WB = ShaderChainWhiteBox;
  reset_globals();
  const ScopedTemporalSampling instantaneous(false);
  HS_EXPECT_TRUE(Spacetime::flat_surface());
  WB::FX chain;
  chain.init();
  const In::ChainEntryRequest TOPOLOGY[] = {
      {"camera", "sphere.rotate.v2"},
      {"lens", "sphere.lens.glitch.v2"},
      {"project", "project.gnomonic.v2"},
      {"warp", "warp.mirror-tile.v2"},
      {"sample", "sample.grid.v4"},
      {"colorize", "colorize.generated-palette.v4"},
      {"modulation", "color.modulate.v1"},
  };
  RenderRun run;
  for (int frame = 0; frame < 100; ++frame) {
    pin_frame_clock(frame);
    if (clips)
      clips->apply(chain, frame);
    if (frame == 60) {
      expect_compiled(chain.set_chain(TOPOLOGY));
      WB::modulation_params(chain).modulation.mechanic.amount = 0.3f;
    }
    chain.draw_frame();
    chain.advance_display();
    record_frame<SMALL_W, SMALL_H>(run, chain);
  }
  hs::clear_mock_time();
  return run;
}

/** @brief ShaderChain with temporal sampling disabled renders lit over two
 *  programs, and its clipped frames match the unclipped render inside each
 *  clip. */
inline void test_shader_chain_instantaneous_clips_match_full_render() {
  constexpr ClipSchedule<SMALL_W, SMALL_H> CLIPS{20};
  const RenderRun full = shader_chain_instantaneous_run(nullptr);
  expect_lit("ShaderChain 96x20", full);
  HS_EXPECT_GT(
      count_lit(std::span<const Pixel>(full.frames).last(SMALL_W * SMALL_H)),
      size_t{0});
  const RenderRun clipped = shader_chain_instantaneous_run(&CLIPS);
  expect_clip_matches_full<SMALL_W, SMALL_H>(
      "ShaderChain 96x20 clips", full, clipped,
      [&](int frame) { return CLIPS.window(frame); });
  print_render_hash("ShaderChain-96x20", "full", full.fold.hash);
  print_render_hash("ShaderChain-96x20", "clipped", clipped.fold.hash);
}

/** Camera spin of the column-time ShaderChain fixtures, radians per frame. */
inline constexpr float CHAIN_SPIN = 0.05f;

/** @brief Spins the default chain's camera over a fine grid.
 * @param chain Initialised effect. */
inline void spin_default_chain(ShaderChainWhiteBox::FX &chain) {
  In::ChainProgram &program = ShaderChainWhiteBox::program(chain);
  param_as<In::Op::RotateChainParams>(program, 0).spin_speed = CHAIN_SPIN;
  param_as<In::Op::GridSampleParams>(program, 2).pattern_freq = 8.0f;
}

/** @brief Timed previews preserve source motion, redraws and replayed intervals. */
inline void test_shader_chain_departure_replay() {
  using WB = ShaderChainWhiteBox;
  using Kind = ShaderChainDeparture::Kind;
  reset_globals();
  WB::FX chain;
  chain.init();
  spin_default_chain(chain);
  const auto start = chain.snapshot();
  const auto spin = [&] {
    return state_as<In::Op::Rotate::State>(WB::program(chain), 0).spin_phase;
  };
  const auto draw = [&](int step) {
    draw_pinned_frame(chain, step);
    return frame_hash<SMALL_W, SMALL_H>(chain);
  };
  draw(0);
  const size_t warmed = persistent_arena.get_offset();
  uint64_t frozen_crumble = 0;
  for (const auto kind : {Kind::CRUMBLE, Kind::MELT, Kind::FADE, Kind::COLLAPSE,
                          Kind::LERP, Kind::CIRCLE}) {
    for (const bool freeze : {false, true}) {
      HS_CONTEXT("departure kind/freeze", static_cast<int>(kind), freeze);
      ShaderChainDeparture edge{.kind = kind,
                                .seed = 385,
                                .control = 0.55f,
                                .duration = 10,
                                .freeze_outgoing = freeze};
      const bool circle = kind == Kind::CIRCLE;
      if (circle)
        edge.antialias = 1.5f;
      const int swap = edge.polar() ? 6 : kind == Kind::LERP || circle ? 10 : 5;
      const auto write = [&](uint16_t step) {
        edge.evaluation = step;
        edge.adopted = step >= swap;
        const float gain = edge.polar() ? (step == swap ? 0.0f : 1.0f)
                                        : std::abs(1.0f - 0.2f * step);
        const float frequency = kind == Kind::LERP ? 8.0f - 0.4f * step
                                : edge.adopted || (circle && step > 0) ? 4.0f
                                                                       : 8.0f;
        const ShaderChainParameterWrite values[] = {
            {"sample.pattern-freq", frequency}};
        HS_EXPECT_EQ(
            chain.update_parameters(
                values,
                ShaderChainPreview{
                    .opacity = kind == Kind::FADE || edge.polar() ? gain : 1.0f,
                    .height_scale = kind == Kind::COLLAPSE ? gain : 1.0f,
                    .edge = edge}),
            ParamSetResult::APPLIED);
      };
      std::array<uint64_t, 11> reference{};
      HS_EXPECT_EQ(chain.restore_snapshot(start),
                   ChainSnapshotRestoreResult::APPLIED);
      for (int step = 0; step <= 10; ++step) {
        HS_CONTEXT("step", step);
        const float before = spin();
        write(step);
        reference[step] = draw(step);
        const bool stopped = (!circle && freeze && step > 0 &&
                              (step <= swap || kind == Kind::CRUMBLE)) ||
                             edge.clear();
        HS_EXPECT_EQ(spin() == before, stopped);
        if (edge.polar() && step == 2)
          HS_EXPECT_EQ(reference[0] == reference[2], freeze);
        if (edge.clear())
          HS_EXPECT_FALSE(WB::program(chain).history_continuous());
        if (step < 10)
          HS_EXPECT_EQ(draw(step), reference[step]);
      }
      if (freeze && edge.polar()) {
        HS_EXPECT_NE(reference[4], reference[0]);
        if (kind == Kind::CRUMBLE)
          frozen_crumble = reference[4];
        else if (kind == Kind::MELT)
          HS_EXPECT_NE(reference[4], frozen_crumble);
      }
      for (const int seek : {3, 6, 9, 10}) {
        HS_CONTEXT("seek", seek);
        edge.hold = seek == edge.duration;
        HS_EXPECT_EQ(chain.restore_snapshot(start),
                     ChainSnapshotRestoreResult::APPLIED);
        for (int step = 0; step <= seek; ++step) {
          if (!circle && freeze && kind != Kind::LERP && step > 0 &&
              step < std::min(seek, swap))
            continue;
          write(step);
        }
        HS_EXPECT_EQ(draw(seek), reference[seek]);
        if (edge.hold)
          HS_EXPECT_EQ(draw(seek), reference[seek]);
        HS_EXPECT_EQ(persistent_arena.get_offset(), warmed);
      }
    }
  }
  hs::clear_mock_time();
}

/** @brief A circle edge retains history while temporal sampling is off. */
inline void test_shader_chain_circle_fidelity_toggle() {
  reset_globals();
  ShaderChainWhiteBox::FX chain;
  chain.init();
  spin_default_chain(chain);
  const auto start = chain.snapshot();
  constexpr int LAST = 5;
  const auto redraw = [&](bool interrupted) {
    HS_EXPECT_EQ(chain.restore_snapshot(start),
                 ChainSnapshotRestoreResult::APPLIED);
    ShaderChainDeparture edge{.kind = ShaderChainDeparture::Kind::CIRCLE,
                              .antialias = 1.5f,
                              .duration = 8};
    for (int step = 0; step <= LAST; ++step) {
      const ScopedTemporalSampling sampling(!interrupted || step < 2);
      edge.evaluation = step;
      const ShaderChainParameterWrite writes[] = {
          {"sample.pattern-freq", step ? 4.0f : 8.0f}};
      HS_EXPECT_EQ(
          chain.update_parameters(writes, ShaderChainPreview{.edge = edge}),
          ParamSetResult::APPLIED);
      draw_pinned_frame(chain, step);
    }
    const ScopedTemporalSampling sampling(true);
    draw_pinned_frame(chain, LAST);
    std::vector<Pixel> pixels;
    capture_frame<SMALL_W, SMALL_H>(chain, pixels);
    return pixels;
  };
  const auto expected = redraw(false);
  HS_EXPECT_TRUE(redraw(true) == expected);
  hs::clear_mock_time();
}

/** @brief Circle antialiasing blends animated endpoints across the configured rim width. */
inline void test_shader_chain_circle() {
  reset_globals();
  const ScopedTemporalSampling instantaneous(false);
  ShaderChainWhiteBox::FX chain;
  chain.init();
  spin_default_chain(chain);
  const auto start = chain.snapshot();
  using Kind = ShaderChainDeparture::Kind;
  const auto render = [&](Kind kind, bool target, bool freeze,
                          float antialias = 0, bool seek = false) {
    HS_EXPECT_EQ(chain.restore_snapshot(start),
                 ChainSnapshotRestoreResult::APPLIED);
    ShaderChainDeparture edge{.kind = kind,
                              .antialias = antialias,
                              .duration = 8,
                              .freeze_outgoing = freeze,
                              .easing = math::ease_in_sin};
    RenderRun run;
    for (int step = 0; step <= 8; ++step) {
      edge.evaluation = step;
      edge.adopted = step == 8;
      const ShaderChainParameterWrite writes[] = {
          {"sample.pattern-freq", target && step ? 4.0f : 8.0f}};
      HS_EXPECT_EQ(
          chain.update_parameters(writes, ShaderChainPreview{.edge = edge}),
          ParamSetResult::APPLIED);
      if (seek)
        ShaderChainWhiteBox::clear_history(chain);
      draw_pinned_frame(chain, step);
      record_frame<SMALL_W, SMALL_H>(run, chain);
    }
    return run.frames;
  };
  const auto endpoint = render(Kind::CIRCLE, true, false, 1.5f);
  {
    const ScopedTemporalSampling timed(true);
    HS_EXPECT_TRUE(render(Kind::CIRCLE, true, false, 1.5f) != endpoint);
    HS_EXPECT_TRUE(render(Kind::CIRCLE, true, false, 1.5f, true) == endpoint);
  }
  const auto from = render(Kind::LERP, false, false);
  const auto to = render(Kind::LERP, true, false);
  for (const bool freeze : {false, true}) {
    int previous_blended = -1;
    for (const float antialias : {0.0f, 1.0f, 16.0f}) {
      HS_CONTEXT("circle freeze/antialias", freeze,
                 static_cast<int>(antialias));
      const auto circle = render(Kind::CIRCLE, true, freeze, antialias);
      int blended = 0;
      int worst_endpoint = 0;
      int worst_blend = 0;
      for (int step = 0; step <= 8; ++step) {
        const float radius = math::PI_F * math::ease_in_sin(step / 8.0f);
        const float half_width =
            std::min({antialias * math::PI_F / (2.0f * SMALL_H), radius,
                      math::PI_F - radius});
        const float inner = cosf(radius - half_width);
        const float outer = cosf(radius + half_width);
        for (int y = 0; y < SMALL_H; ++y)
          for (int x = 0; x < SMALL_W; ++x) {
            const int pixel = y * SMALL_W + x;
            const int index = step * SMALL_W * SMALL_H + pixel;
            const float z = math::pixel_to_vector<SMALL_W, SMALL_H>(x, y).z;
            const auto &old = from[freeze ? pixel : index];
            const auto &next = to[index];
            const auto &actual = circle[index];
            if (step > 0 && step < 8 && z > outer && z < inner) {
              const Pixel expected =
                  old.lerp16(next, frac_to_q16((z - outer) / (inner - outer)));
              worst_blend =
                  std::max<int>(worst_blend, max_channel_gap(actual, expected));
              blended += actual != old && actual != next;
            } else {
              const auto &expected =
                  step == 8 || (step > 0 && z >= inner) ? next : old;
              worst_endpoint = std::max<int>(worst_endpoint,
                                             max_channel_gap(actual, expected));
            }
          }
      }
      HS_EXPECT_GT(blended, previous_blended);
      HS_EXPECT_EQ(worst_endpoint, 0);
      HS_EXPECT_LE(worst_blend, 1);
      previous_blended = blended;
    }
  }
  hs::clear_mock_time();
}

/** @brief Pixel the drawn chain shades with its camera at one spin angle and
 *  the current colour resources.
 * @param chain Effect after a draw.
 * @param view Unit view direction.
 * @param angle Camera spin, radians.
 * @return Premultiplied pixel. */
inline Pixel chain_pixel_at_spin(ShaderChainWhiteBox::FX &chain,
                                 const math::Vector &view, float angle) {
  using WB = ShaderChainWhiteBox;
  In::ChainProgram &program = WB::program(chain);
  const In::FrameContext ctx = WB::frame_context(chain);
  auto *camera = &prepared_as<In::Op::Rotate::Prepared>(program, 0);
  const In::Op::Rotate::Prepared saved = *camera;
  camera->conjugate = math::make_rotation(math::Y_AXIS, angle).conjugate();
  const Color4 color = program.evaluate(view, ctx);
  *camera = saved;
  return color.color * color.alpha;
}

/** @brief Largest channel gap between a drawn column and the chain shaded at
 *  one camera spin.
 * @param chain Effect after a draw.
 * @param x Column.
 * @param angle Camera spin, radians.
 * @return Largest RGB channel gap over the column. */
inline int chain_column_gap(ShaderChainWhiteBox::FX &chain, int x,
                            float angle) {
  int worst = 0;
  for (int y = 0; y < SMALL_H; ++y)
    worst = std::max<int>(
        worst,
        max_channel_gap(
            chain.get_pixel(x, y),
            chain_pixel_at_spin(
                chain, math::pixel_to_vector<SMALL_W, SMALL_H>(x, y), angle)));
  return worst;
}

/** Channel gap allowed between a drawn column and the spin evaluator; covers
 *  the generated palettes' per-frame fade. */
inline constexpr int CHAIN_TIME_TOLERANCE = 128;

/** @brief ShaderChain columns follow their sweep time through the camera spin
 *  wrap, matching an independent spin evaluator across the frame seam. */
inline void test_shader_chain_columns_follow_sweep_time() {
  reset_globals();
  ShaderChainWhiteBox::FX chain;
  chain.init();
  spin_default_chain(chain);
  int worst = 0;
  int held = 0;
  for (int draw = 0; draw < 130; ++draw) {
    draw_pinned_frame(chain, draw);
    if (draw > 2 && draw < 123)
      continue;
    HS_CONTEXT("draw", draw);
    for (int x = 0; x < SMALL_W; ++x) {
      const float time =
          draw == 0 ? 1.0f
                    : draw + Spacetime::SamplingSurface<SMALL_W>::time(x);
      worst = std::max(worst, chain_column_gap(chain, x, CHAIN_SPIN * time));
      held =
          std::max(held, chain_column_gap(chain, x, CHAIN_SPIN * (draw + 1)));
    }
  }
  hs::clear_mock_time();
  std::printf("  ShaderChain sweep time: worst gap %d, held-endpoint gap %d\n",
              worst, held);
  HS_EXPECT_LE(worst, CHAIN_TIME_TOLERANCE);
  HS_EXPECT_GT(held, 16 * CHAIN_TIME_TOLERANCE);
}

/** @brief Segmented ShaderChain engines, including clips crossing both arm
 *  boundaries, draw the same pixels as one full-frame engine. */
inline void test_shader_chain_segmented_matches_single_engine() {
  expect_segments_match_single_engine<ShaderChainWhiteBox::FX, SMALL_W,
                                      SMALL_H>(12, spin_default_chain);
}

/** @brief Evaluates the premultiplied endpoint color of a pixel.
 * @param chain Effect under test.
 * @param ctx Endpoint frame context.
 * @param x Column.
 * @param y Row.
 * @return Premultiplied endpoint pixel. */
inline Pixel endpoint_pixel(const ShaderChainWhiteBox::FX &chain,
                            const In::FrameContext &ctx, int x, int y) {
  const Color4 color = ShaderChainWhiteBox::program(chain).evaluate(
      math::pixel_to_vector<SMALL_W, SMALL_H>(x, y), ctx);
  return color.color * color.alpha;
}

/** @brief First draws, restores and seeks render the current endpoint in every column. */
inline void test_shader_chain_discrete_changes_reset_history() {
  using WB = ShaderChainWhiteBox;
  reset_globals();
  WB::FX chain;
  chain.init();
  spin_default_chain(chain);
  const auto current_gap = [&] {
    const In::FrameContext ctx = WB::frame_context(chain);
    int worst = 0;
    for (int x = 0; x < SMALL_W; ++x)
      for (int y = 0; y < SMALL_H; ++y)
        worst = std::max<int>(
            worst, max_channel_gap(chain.get_pixel(x, y),
                                   endpoint_pixel(chain, ctx, x, y)));
    return worst;
  };
  int frame = 0;
  const auto draw = [&] { draw_pinned_frame(chain, frame++); };
  draw();
  HS_EXPECT_EQ(current_gap(), 0);
  draw();
  HS_EXPECT_GT(current_gap(), 0);
  const ChainSnapshot snapshot = chain.snapshot();
  draw();
  draw();
  HS_EXPECT_GT(current_gap(), 0);
  HS_EXPECT_EQ(chain.restore_snapshot(snapshot),
               ChainSnapshotRestoreResult::APPLIED);
  draw();
  HS_EXPECT_EQ(current_gap(), 0);
  const ShaderChainParameterWrite PREVIEW[] = {{"sample.pattern-freq", 4.0f}};
  HS_EXPECT_EQ(chain.update_parameters(PREVIEW, ShaderChainPreview{}),
               ParamSetResult::APPLIED);
  HS_EXPECT_TRUE(WB::program(chain).history_continuous());
  WB::clear_history(chain);
  draw();
  HS_EXPECT_EQ(current_gap(), 0);
  draw();
  HS_EXPECT_GT(current_gap(), 0);
  hs::clear_mock_time();
}

/** @brief Disabling temporal sampling draws the current endpoint while the
 *  history advances, so re-enabling samples from the last drawn frame. */
inline void test_shader_chain_fidelity_toggle_keeps_history() {
  reset_globals();
  ShaderChainWhiteBox::FX chain;
  chain.init();
  spin_default_chain(chain);
  int worst = 0;
  int draw = 0;
  for (const bool enabled : {true, true, false, false, true}) {
    HS_CONTEXT("draw", draw);
    const ScopedTemporalSampling sampling(enabled);
    draw_pinned_frame(chain, draw);
    for (int x = 0; x < SMALL_W; ++x) {
      const float time =
          draw == 0 || !enabled
              ? draw + 1.0f
              : draw + Spacetime::SamplingSurface<SMALL_W>::time(x);
      worst = std::max(worst, chain_column_gap(chain, x, CHAIN_SPIN * time));
    }
    ++draw;
  }
  hs::clear_mock_time();
  HS_EXPECT_LE(worst, CHAIN_TIME_TOLERANCE);
}

/** @brief Captures the premultiplied endpoint render.
 * @param chain Effect under test.
 * @param ctx Endpoint frame context.
 * @return Row-major endpoint pixels. */
inline std::vector<Pixel> capture_endpoint(ShaderChainWhiteBox::FX &chain,
                                           const In::FrameContext &ctx) {
  std::vector<Pixel> pixels(SMALL_W * SMALL_H);
  for (int x = 0; x < SMALL_W; ++x)
    for (int y = 0; y < SMALL_H; ++y)
      pixels[y * SMALL_W + x] = endpoint_pixel(chain, ctx, x, y);
  return pixels;
}

/** @brief Measures the frame's column-time blend against its endpoints.
 * @param chain Effect with the current frame displayed.
 * @param previous Retained endpoint pixels.
 * @return Worst channel gap and number of changed pixels. */
inline std::pair<int, int> frame_blend_gap(ShaderChainWhiteBox::FX &chain,
                                           const std::vector<Pixel> &previous) {
  using WB = ShaderChainWhiteBox;
  const In::FrameContext after = WB::frame_context(chain);
  int worst = 0;
  int changed = 0;
  for (int x = 0; x < SMALL_W; ++x) {
    const float fraction = Spacetime::SamplingSurface<SMALL_W>::time(x);
    for (int y = 0; y < SMALL_H; ++y) {
      const Pixel current = endpoint_pixel(chain, after, x, y);
      const Pixel &old = previous[y * SMALL_W + x];
      changed += max_channel_gap(old, current) > 1024;
      const auto blend = [&](uint16_t a, uint16_t b) {
        return static_cast<uint16_t>(a + (b - a) * fraction + 0.5f);
      };
      const Pixel expected(blend(old.r, current.r), blend(old.g, current.g),
                           blend(old.b, current.b));
      worst = std::max<int>(worst,
                            max_channel_gap(chain.get_pixel(x, y), expected));
    }
  }
  return {worst, changed};
}

/** @brief Checks column-time blending across a colour edit.
 * @tparam Edit Chain edit callable.
 * @param label Diagnostic label.
 * @param edit Applies the edit with access to the original frame. */
template <typename Edit>
inline void check_frame_blend(const char *label, Edit edit) {
  using WB = ShaderChainWhiteBox;
  reset_globals();
  WB::FX chain;
  chain.init();
  for (int draw = 0; draw < 2; ++draw) {
    draw_pinned_frame(chain, draw);
  }
  const In::FrameContext before = WB::frame_context(chain);
  const auto previous = capture_endpoint(chain, before);
  edit(chain, before);
  draw_pinned_frame(chain, 2);
  const auto [worst, changed] = frame_blend_gap(chain, previous);
  hs::clear_mock_time();
  std::printf("  ShaderChain %s blend: worst gap %d, changed %d\n", label,
              worst, changed);
  HS_EXPECT_GT(changed, 0);
  HS_EXPECT_LE(worst, CHAIN_TIME_TOLERANCE);
}

/** @brief Columns blend the colours of the retained and current palettes at
 *  their sweep time, and the retained palette is an owned copy. */
inline void test_shader_chain_palettes_blend_across_the_frame() {
  using WB = ShaderChainWhiteBox;
  check_frame_blend(
      "palette", [](WB::FX &chain, const In::FrameContext &before) {
        const In::FrameContext &retained = WB::previous_context(chain);
        const auto mode = WB::color_params(chain).palette_mode;
        HS_EXPECT_TRUE(retained.palettes[mode] != before.palettes[mode]);
        HS_EXPECT_TRUE(
            retained.palettes[mode]->same_entries(*before.palettes[mode]));
        WB::color_params(chain).palette_chroma = 0.05f;
      });
}

/** @brief Columns blend the renders before and after a brightness-envelope
 *  topology change at their sweep time. */
inline void test_shader_chain_topology_change_blends_across_the_frame() {
  using WB = ShaderChainWhiteBox;
  check_frame_blend("topology", [](WB::FX &chain, const In::FrameContext &) {
    WB::color_params(chain).envelope_mode =
        static_cast<uint8_t>(PB::Color::BrightnessEnvelope::BELL);
  });
}

/** @brief Column params follow their transition curves between the retained
 *  and current param blocks. */
inline void test_shader_chain_column_params_interpolate() {
  using WB = ShaderChainWhiteBox;
  reset_globals();
  WB::FX chain;
  chain.init();
  draw_pinned_frame(chain, 0);
  WB::color_params(chain).mapping_phase = 0.4f;
  draw_pinned_frame(chain, 1);
  In::ChainProgram &program = WB::program(chain);
  const In::FrameContext ctx = WB::frame_context(chain);
  HS_EXPECT_TRUE(program.history_continuous());
  program.capture_history();
  WB::color_params(chain).mapping_phase = 0.8f;
  program.prepare_column(ctx, ctx, 0.25f);
  const auto &prepared =
      prepared_as<PB::Color::GeneratedPaletteState>(program, 3);
  HS_EXPECT_NEAR(prepared.mapping_offset, 0.5f, 1e-6f);
  hs::clear_mock_time();
}

} // namespace hs_test::shader_chain_tests
