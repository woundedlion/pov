/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file
 * @brief Death cases for pullback compilation and evaluation guards. */

#include "tests/death/context.h"
#include "core/render/pullback/composed_planar.h"
#include "core/render/pullback/modulation_stack.h"
#include "core/pattern/polyhedron_quad_grid.h"
#include "core/render/pullback/operators/project.h"
#include <cstring>

namespace hs_test::death_tests {

/** @brief Selecting an uncompiled planar kind traps. */
inline void case_uncompiled_planar_source() {
  using namespace Pullback::Source;
  PlanarSelectorParams<PlanarKind::GRID, PlanarKind::BANDS> selector;
  if (selector.weights().exact == 0)
    death_admitted();
  selector.source = PlanarKind::SPIRAL;
  (void)selector.weights();
}

/** @brief Invalid chain storage layouts. */
enum class LayoutDefect {
  ZERO_ALIGN,
  NON_POWER_ALIGN,
  OVERALIGNED,
  ZERO_SIZE,
  MISALIGNED_SIZE,
  CAPACITY
};

/** @brief Binds chain storage with an invalid block layout or capacity.
 * @param variant Layout defect to introduce. */
inline void chain_invalid_layout(LayoutDefect variant) {
  using namespace Pullback::Interp;
  ChainProgram program;
  OperatorDescriptor descriptor = OPERATOR_TABLE[0];
  alignas(std::max_align_t) uint8_t block_a[512], block_b[512];
  size_t capacity = sizeof(block_a);
  switch (variant) {
  case LayoutDefect::ZERO_ALIGN:
    descriptor.runtime.param.align = 0;
    break;
  case LayoutDefect::NON_POWER_ALIGN:
    descriptor.runtime.prepared.align = 3;
    break;
  case LayoutDefect::OVERALIGNED:
    descriptor.runtime.state.align = 2 * alignof(std::max_align_t);
    break;
  case LayoutDefect::ZERO_SIZE:
    descriptor.runtime.param.size = 0;
    break;
  case LayoutDefect::MISALIGNED_SIZE:
    descriptor.runtime.state.size = 3;
    break;
  case LayoutDefect::CAPACITY:
    capacity = std::numeric_limits<uint32_t>::max();
    break;
  }
  program.bind_storage(block_a, block_b, capacity, {&descriptor, 1});
}

/**
 * @brief Binds the first matching operator, then again with one block enlarged.
 * @param matches Predicate selecting the operator table entry.
 * @param block Returns the entry's block layout to enlarge.
 * @param missing Fixture failure text when no entry matches.
 */
inline void reject_oversized_block(auto matches, auto block,
                                   const char *missing) {
  using namespace Pullback::Interp;
  for (auto descriptor : OPERATOR_TABLE) {
    if (!matches(descriptor))
      continue;
    alignas(std::max_align_t) uint8_t a[64], b[64];
    ChainProgram valid;
    valid.bind_storage(a, b, sizeof(a), {&descriptor, 1});
    death_admitted();
    block(descriptor).size = 8192;
    ChainProgram invalid;
    invalid.bind_storage(a, b, sizeof(a), {&descriptor, 1});
    return;
  }
  death_fixture_failed(missing);
}

/** @brief Rejects an oversized source morph parameter block. */
inline void case_chain_morph_param_size() {
  reject_oversized_block(
      [](const auto &d) { return Pullback::Interp::supports_source_morph(d); },
      [](auto &d) -> auto & { return d.runtime.param; },
      "operator table has no source morph");
}

/** @brief Rejects an oversized prepared source morph block. */
inline void case_chain_morph_prepared_size() {
  reject_oversized_block(
      [](const auto &d) { return Pullback::Interp::supports_source_morph(d); },
      [](auto &d) -> auto & { return d.runtime.prepared; },
      "operator table has no source morph");
}

/** @brief Rejects a lattice reader whose prepared block exceeds its
    endpoint storage. */
inline void case_chain_lattice_reader_prepared_size() {
  reject_oversized_block(
      [](const auto &d) { return d.runtime.prepare_reads_lattice; },
      [](auto &d) -> auto & { return d.runtime.prepared; },
      "operator table has no lattice reader");
}

/** @brief Registered field curves retain their catalog spellings. */
inline void admit_catalog_field_curves() {
  using Curve = Control::FieldCurve;
  const std::pair<Curve, const char *> CURVES[] = {
      {Curve::LERP, "lerp"},
      {Curve::LOG_POSITIVE, "log-positive"},
      {Curve::SHORTEST_PERIODIC, "shortest-periodic"},
      {Curve::SHORTEST_TURN, "shortest-turn"},
      {Curve::SNAP, "snap"}};
  for (const auto &[curve, name] : CURVES)
    if (std::strcmp(Pullback::Interp::Detail::curve_name(curve), name) != 0)
      death_fixture_failed("incorrect registered field curve spelling");
  death_admitted();
}

/** @brief Catalog export rejects model-only midpoint curves. */
inline void case_catalog_curve_midpoint() {
  admit_catalog_field_curves();
  (void)Pullback::Interp::Detail::curve_name(Control::FieldCurve::MIDPOINT);
}

/** @brief Catalog export rejects model-only raw-linear curves. */
inline void case_catalog_curve_raw_linear() {
  admit_catalog_field_curves();
  (void)Pullback::Interp::Detail::curve_name(Control::FieldCurve::RAW_LINEAR);
}

/** @brief Catalog export rejects unknown field curves. */
inline void case_catalog_curve_unknown() {
  admit_catalog_field_curves();
  (void)Pullback::Interp::Detail::curve_name(
      static_cast<Control::FieldCurve>(opaque<uint8_t>(0xff)));
}

/** @brief Prepares a valid palette, then prepares it again after a change.
 * @param invalidate Called as `invalidate(params, context)` between the two
 *        prepares. */
inline void prepare_palette_after(auto invalidate) {
  using Op = Pullback::Interp::Op::ColorizeGeneratedPaletteV4;
  Op::Params params;
  Op::State state;
  BakedPalette palette;
  Pullback::Interp::FrameContext context;
  context.palettes.fill(&palette);
  (void)Op::prepare(context, params, state);
  invalidate(params, context);
  death_admitted();
  (void)Op::prepare(context, params, state);
}

/** @brief Prepares a valid palette before rejecting one selector.
 * @tparam Field Palette selector member.
 * @param value Invalid selector value. */
template <auto Field> void prepare_palette_with_invalid(uint8_t value = 0xff) {
  prepare_palette_after(
      [value](auto &params, auto &) { params.*Field = opaque(value); });
}

/** @brief Death case: the generated-palette operator rejects an unknown
    brightness envelope. */
inline void case_pullback_operator_invalid_brightness_envelope() {
  prepare_palette_with_invalid<
      &Pullback::Interp::Op::GeneratedPaletteParams::envelope_mode>();
}

/**
 * @brief Death case: an operator table whose entry decreases carrier family
 *        rank must trap.
 */
inline void case_chain_table_rank_decreases() {
  static Pullback::Interp::ChainProgram program;
  static Pullback::Interp::OperatorDescriptor descriptor{};
  descriptor.input = Pullback::Interp::CarrierId::COLOR;
  descriptor.output = Pullback::Interp::CarrierId::SPHERE;
  alignas(std::max_align_t) static uint8_t block_a[64];
  alignas(std::max_align_t) static uint8_t block_b[64];
  program.bind_storage(
      block_a, block_b, opaque<size_t>(sizeof(block_a)),
      std::span<const Pullback::Interp::OperatorDescriptor>(&descriptor, 1));
}

/** @brief Chain binding rejects partially overlapping program arenas. */
inline void case_chain_overlapping_storage() {
  Pullback::Interp::ChainProgram program;
  alignas(std::max_align_t) uint8_t block[128];
  program.bind_storage(block, block + alignof(std::max_align_t), 64);
}

/** @brief Chain binding rejects aliased program arenas. */
inline void case_chain_identical_storage() {
  Pullback::Interp::ChainProgram program;
  alignas(std::max_align_t) uint8_t block[64];
  program.bind_storage(block, block, sizeof(block));
}

/** @brief Chain binding rejects a parameter block with zero alignment. */
inline void case_chain_zero_alignment() {
  chain_invalid_layout(LayoutDefect::ZERO_ALIGN);
}

/** @brief Chain binding requires a power-of-two alignment. */
inline void case_chain_non_power_alignment() {
  chain_invalid_layout(LayoutDefect::NON_POWER_ALIGN);
}

/** @brief Chain binding rejects an over-aligned state block. */
inline void case_chain_overaligned_block() {
  chain_invalid_layout(LayoutDefect::OVERALIGNED);
}

/** @brief Chain binding rejects a zero-size parameter block. */
inline void case_chain_zero_size() {
  chain_invalid_layout(LayoutDefect::ZERO_SIZE);
}

/** @brief Chain binding requires each block size to be a multiple of its alignment. */
inline void case_chain_misaligned_size() {
  chain_invalid_layout(LayoutDefect::MISALIGNED_SIZE);
}

/** @brief Chain binding rejects storage capacity outside the 32-bit offset range. */
inline void case_chain_capacity_overflow() {
  chain_invalid_layout(LayoutDefect::CAPACITY);
}

/** @brief A pullback projection requires a unit direction. */
inline void case_pullback_project_nonunit_direction() {
  using namespace hs_test::pullback_tests;
  using Project =
      Pullback::Stage::Project<CountingProjectionPolicy>::Bind<TestBinding>;
  const TestFrame frame;
  const Pullback::SphereSample input{math::Vector(opaque(2.0f), 0.0f, 0.0f),
                                     0.0f};
  const auto result = Project::run(input, frame, Project::prepare(frame));
  (void)result;
}

/** @brief Traps when a factored column basis produces a nonunit direction. */
inline void case_pullback_column_nonunit_direction() {
  using FX = GridSpace<96, 20>;
  using Pipeline = FX::RenderPipeline;
  reset_globals();
  FX effect;
  effect.init();
  const auto frame = Pipeline::prepare(effect.frame_for_test());
  const Pipeline::ColumnBasis basis{math::Vector(opaque(2.0f), 0, 0),
                                    math::Vector(0, 1, 0)};
  const auto result = Pipeline::shade_column(1.0f, 0.0f, frame, basis);
  (void)result;
}

/** @brief Prepares an operator with an invalid enum field.
 * @tparam Op Operator model.
 * @tparam Field Enum member pointer.
 * @param value Invalid enum representation. */
template <typename Op, auto Field>
inline void prepare_operator_with(uint8_t value = 0xff) {
  typename Op::Params params;
  params.*Field = opaque(value);
  typename Op::State state;
  Pullback::Interp::FrameContext context{};
  (void)Op::prepare(context, params, state);
}

/** @brief Death case: Planar sampling rejects an unknown source. */
inline void case_pullback_planar_invalid_source() {
  prepare_operator_with<Pullback::Interp::Op::SamplePlanar,
                        &Pullback::Interp::Op::PlanarSampleParams::source>();
}

/** @brief Death case: Planar sampling rejects an unknown spiral chart. */
inline void case_pullback_planar_invalid_spiral() {
  using Op = Pullback::Interp::Op::SamplePlanar;
  Op::Params params;
  Op::State state;
  params.spiral.coordinate_system = opaque<uint8_t>(
      std::size(Pullback::Source::SpiralSourceParams::COORDINATE_SYSTEM_IDS));
  (void)Op::prepare({}, params, state);
}

/** @brief Death case: Planar sampling rejects an invalid exact preview arm. */
inline void case_pullback_planar_invalid_exact_arm() {
  using Op = Pullback::Interp::Op::SamplePlanar;
  Op::Params params;
  Op::State state;
  params.source_blend.active = true;
  params.source_blend.weights.exact =
      opaque<uint8_t>(Pullback::Source::PLANAR_KIND_COUNT);
  (void)Op::prepare({}, params, state);
}

/** @brief Death case: Planar sampling bounds preview blend arm count. */
inline void case_pullback_planar_too_many_arms() {
  using Op = Pullback::Interp::Op::SamplePlanar;
  Op::Params params;
  Op::State state;
  params.source_blend.active = true;
  params.source_blend.weights.values[0] = 0.5f;
  params.source_blend.weights.values[1] = 0.25f;
  params.source_blend.weights.values[2] = opaque(0.25f);
  (void)Op::prepare({}, params, state);
}

/** @brief Death case: a Sample operator rejects an unknown coverage mode. */
inline void case_pullback_operator_invalid_coverage_mode() {
  prepare_operator_with<
      Pullback::Interp::Op::SampleGridV4,
      &Pullback::Interp::Op::GridSampleParams::coverage_mode>();
}

/** @brief Death case: a Sample operator rejects an unknown weight mode. */
inline void case_pullback_operator_invalid_weight_mode() {
  prepare_operator_with<Pullback::Interp::Op::SampleGridV4,
                        &Pullback::Interp::Op::GridSampleParams::weight_mode>();
}

/** @brief Death case: a warp operator rejects an unknown envelope. */
inline void case_pullback_operator_invalid_warp_envelope() {
  prepare_operator_with<Pullback::Interp::Op::WarpWaveShear,
                        &Pullback::Interp::Op::WaveShearWarpParams::envelope>();
}

/** @brief Death case: the polar chart rejects an unknown polar mode. */
inline void case_pullback_operator_invalid_polar_mode() {
  prepare_operator_with<Pullback::Interp::Op::WarpPolarChart,
                        &Pullback::Interp::Op::PolarChartParams::mode>();
}

/** @brief Death case: the polar chart rejects an out-of-range harmonic. */
inline void case_pullback_operator_invalid_polar_harmonic() {
  prepare_operator_with<Pullback::Interp::Op::WarpPolarChart,
                        &Pullback::Interp::Op::PolarChartParams::harmonic>(
      Pullback::Warp::MAX_POLAR_HARMONIC);
}

/** @brief Death case: the curl-flow operator rejects an unknown integrator. */
inline void case_pullback_operator_invalid_curl_integrator() {
  prepare_operator_with<
      Pullback::Interp::Op::WarpCurlFlow,
      &Pullback::Interp::Op::CurlFlowWarpParams::integrator>();
}

/** @brief Death case: the curl displacement rejects an unknown integrator. */
inline void case_pullback_operator_invalid_surface_integrator() {
  prepare_operator_with<
      Pullback::Interp::Op::DisplaceCurl,
      &Pullback::Interp::Op::CurlDisplaceParams::integrator>();
}

/** @brief Death case: the curl displacement rejects an unknown tangent limit. */
inline void case_pullback_operator_invalid_tangent_limit() {
  prepare_operator_with<Pullback::Interp::Op::DisplaceCurl,
                        &Pullback::Interp::Op::CurlDisplaceParams::limit>();
}

/** @brief Ripple advance rejects an oversized burst. */
inline void case_pullback_operator_invalid_ripple_burst() {
  using Ripple = Pullback::Interp::Op::DisplaceRipple;
  Ripple::Params params;
  Ripple::State state;
  params.burst_size = opaque<uint8_t>(4);
  Ripple::advance(state, params);
}

/** @brief Tangent displacement preparation rejects an unknown integrator. */
inline void case_pullback_operator_invalid_field_integrator() {
  using Field = Pullback::Interp::Op::DisplacePotential;
  prepare_operator_with<Field, &Field::Params::integrator>(
      std::size(Pullback::Surface::AUTHORED_INTEGRATOR_IDS));
}

/** @brief Symmetric displacement rejects an unknown symmetry. */
inline void case_pullback_operator_invalid_field_symmetry() {
  using Field = Pullback::Interp::Op::DisplaceSymmetric;
  prepare_operator_with<Field, &Field::Params::symmetry>(
      std::size(Pullback::Surface::AUTHORED_SYMMETRY_IDS));
}

/** @brief Symmetric displacement rejects an unknown field kind. */
inline void case_pullback_operator_invalid_field_kind() {
  using Field = Pullback::Interp::Op::DisplaceSymmetric;
  prepare_operator_with<Field, &Field::Params::kind>(
      std::size(Pullback::Surface::AUTHORED_FIELD_KIND_IDS));
}

/** @brief Rejects an unknown Bonne hemisphere. */
inline void case_pullback_operator_invalid_bonne_hemisphere() {
  prepare_operator_with<
      Pullback::Interp::Op::ProjectBonneV3,
      &Pullback::Interp::Op::ProjectBonneV3::Params::hemisphere>(
      std::size(Pullback::Interp::Op::BONNE_HEMISPHERE_IDS));
}

/** @brief Death case: the gnomonic projection rejects an unknown hemisphere. */
inline void case_pullback_operator_invalid_gnomonic_hemisphere() {
  prepare_operator_with<
      Pullback::Interp::Op::ProjectGnomonic,
      &Pullback::Interp::Op::GnomonicChainParams::hemisphere>();
}

/** @brief The Airocean operator rejects an unknown layout ID. */
inline void case_pullback_operator_invalid_airocean_layout() {
  prepare_operator_with<
      Pullback::Interp::Op::ProjectAiroceanV3,
      &Pullback::Interp::Op::ProjectAiroceanV3::Params::layout>(
      std::size(Pullback::Interp::Op::AIROCEAN_LAYOUT_IDS));
}

/** @brief The Peirce operator rejects an unknown layout ID. */
inline void case_pullback_operator_invalid_peirce_layout() {
  prepare_operator_with<Pullback::Interp::Op::ProjectPeirceV3,
                        &Pullback::Interp::Op::ProjectPeirceV3::Params::layout>(
      std::size(Pullback::Interp::Op::PEIRCE_LAYOUT_IDS));
}

/** @brief The cubed-sphere projection rejects an unknown solid. */
inline void case_pullback_operator_invalid_cubed_sphere_solid() {
  using Project = Pullback::Interp::Op::ProjectCubedSphere;
  prepare_operator_with<Project, &Project::Params::solid>(
      std::size(Pattern::QUAD_GRID_SOLID_IDS));
}

/** @brief The cubed-sphere projection rejects an unknown layout. */
inline void case_pullback_operator_invalid_cubed_sphere_layout() {
  using Project = Pullback::Interp::Op::ProjectCubedSphere;
  prepare_operator_with<Project, &Project::Params::layout>(
      std::size(Pullback::Interp::Op::CUBED_SPHERE_LAYOUT_IDS));
}

/** @brief Death case: a noise-driven operator rejects an unknown basis. */
inline void case_pullback_operator_invalid_noise_basis() {
  prepare_operator_with<Pullback::Interp::Op::DisplaceCurl,
                        &Pullback::Interp::Op::CurlDisplaceParams::basis>();
}

/** @brief Death case: the tessellation source rejects an unknown kind. */
inline void case_pullback_operator_invalid_tessellation_kind() {
  prepare_operator_with<
      Pullback::Interp::Op::SampleTessellation,
      &Pullback::Interp::Op::TessellationSampleParams::kind>();
}

/** @brief Death case: the tessellation source rejects an unknown fill. */
inline void case_pullback_operator_invalid_tessellation_fill() {
  prepare_operator_with<
      Pullback::Interp::Op::SampleTessellation,
      &Pullback::Interp::Op::TessellationSampleParams::fill>();
}

/** @brief Death case: the kaleidoscope lens rejects an unknown symmetry. */
inline void case_pullback_operator_invalid_kaleidoscope_symmetry() {
  prepare_operator_with<
      Pullback::Interp::Op::LensKaleidoscope,
      &Pullback::Interp::Op::KaleidoscopeChainParams::symmetry>();
}

/** @brief Authored kaleidoscope dispatch rejects an unknown symmetry. */
inline void case_authored_kaleidoscope_invalid_symmetry() {
  (void)Pullback::Lens::configured_kaleidoscope(math::Y_AXIS,
                                                opaque<uint8_t>(0xff));
}

/** @brief The ordered color tail rejects an unknown modulation mechanic. */
inline void case_pullback_invalid_color_mechanic() {
  Pullback::ColorSample sample{};
  ColorModulation::Params mechanic{};
  mechanic.kind = ColorModulation::Mechanic::OPACITY;
  Pullback::Color::apply_mechanic_scalar(sample, 0.5f, mechanic);
  death_admitted();
  mechanic.kind = static_cast<ColorModulation::Mechanic>(opaque<uint8_t>(0xff));
  Pullback::Color::apply_mechanic_scalar(sample, 0.5f, mechanic);
}

/** @brief A column binds every ordered modulation layer before shading. */
inline void case_pullback_unbound_modulation_column() {
  using namespace Pullback;
  uint8_t storage[BakedPalette::required_arena_bytes()];
  Arena arena(storage, sizeof(storage));
  SolidColorPalette solid(Color4(Pixel(255, 0, 0), 1.0f));
  BakedPaletteStorage baked;
  baked.bake(arena, solid);
  Color::GeneratedPaletteState palette{};
  palette.mapping =
      Color::PaletteMappingWeights::single(Color::PaletteMapping::LINEAR);
  palette.mapping_frequency = 1.0f;
  palette.palette = &baked.view();
  const Color::ModulationState layer{};
  const FieldSample field{0.5f, 1.0f, math::Z_AXIS, 0.0f};
  const Color::ModulationStack<1> valid(palette, {&layer});
  if (valid.shade(field).color != Pixel(255, 0, 0))
    death_fixture_failed("bound modulation column did not shade red");
  death_admitted();
  const Color::ModulationStack<1> missing(palette, {nullptr});
}

/** @brief A modulation operator rejects an unknown source. */
inline void case_pullback_operator_invalid_modulation_source() {
  using Op = Pullback::Interp::Op::ModulateColorV1;
  Op::Params params;
  Op::State state;
  Op::advance(state, params);
  death_admitted();
  params.modulation.source =
      static_cast<Pattern::SourceKind>(opaque<uint8_t>(0xff));
  Op::advance(state, params);
}

/** @brief Death case: the generated-palette operator rejects an unknown palette
    mode. */
inline void case_pullback_operator_invalid_palette_mode() {
  prepare_palette_with_invalid<
      &Pullback::Interp::Op::GeneratedPaletteParams::palette_mode>(
      std::size(Pullback::Color::PALETTE_MODE_IDS));
}

/** @brief Death case: the generated-palette operator rejects an unknown palette
    mapping. */
inline void case_pullback_operator_invalid_palette_mapping() {
  prepare_palette_with_invalid<
      &Pullback::Interp::Op::GeneratedPaletteParams::mapping_mode>();
}

/** @brief The generated-palette operator rejects a missing palette endpoint. */
inline void case_pullback_operator_missing_palette_endpoint() {
  prepare_palette_after([](auto &params, auto &context) {
    context.palettes[params.palette_mode] = nullptr;
  });
}

/** @brief A field transfer must preserve the normalized value domain. */
inline void case_field_transfer_outside_range() {
  Pullback::Kernel::transfer(Pullback::FieldSample{},
                             [](float) { return opaque(1.1f); });
}

/** @brief Field coverage cannot grow after the sample crossing. */
inline void case_field_coverage_increases() {
  Pullback::Kernel::coverage(Pullback::FieldSample{}, opaque(1.1f));
}

/** @brief The Sample crossing rejects a coverage factor outside [0, 1]. */
inline void case_field_sample_coverage_outside_range() {
  Pullback::Kernel::sample(Pullback::PlaneSample{}, 0.0f, opaque(1.1f));
}

/** @brief Stereographic frame advancement rejects an unknown frame mode. */
inline void case_projection_invalid_frame_advance() {
  using Op = Pullback::Interp::Op::ProjectStereographic;
  Op::Params params;
  params.frame = opaque<uint8_t>(255);
  Op::State state;
  Op::advance(state, params);
}

/** @brief Stereographic frame preparation rejects an unknown frame mode. */
inline void case_projection_invalid_frame_prepare() {
  using Op = Pullback::Interp::Op::ProjectStereographic;
  prepare_operator_with<Op, &Op::Params::frame>();
}

/** @brief Planar sampling rejects a NaN scalar field value. */
inline void case_sample_plane_nan() {
  const float nan_value = opaque(std::numeric_limits<float>::quiet_NaN());
  (void)Pullback::Kernel::sample(Pullback::PlaneSample{}, nan_value, 1.0f);
}

/** @brief Spherical sampling rejects a NaN scalar field value. */
inline void case_sample_sphere_nan() {
  const float nan_value = opaque(std::numeric_limits<float>::quiet_NaN());
  (void)Pullback::Kernel::sample(Pullback::SphereSample{}, nan_value);
}

/** @brief Arena-sized blocks for column-time chain death cases. */
struct ChainTemporalBlocks {
  alignas(std::max_align_t)
      uint8_t a[Pullback::Interp::CHAIN_ARENA_BYTES]; ///< First program arena.
  alignas(std::max_align_t)
      uint8_t b[Pullback::Interp::CHAIN_ARENA_BYTES]; ///< Second program arena.
  alignas(std::max_align_t) uint8_t
      history[Pullback::Interp::CHAIN_ARENA_BYTES]; ///< Retained endpoint.
  alignas(std::max_align_t)
      uint8_t column[Pullback::Interp::CHAIN_ARENA_BYTES]; ///< Column image.
};

/** @brief Compiles a three-operator chain into static storage.
 * @param program Program to compile.
 * @param blocks Storage to bind; the temporal blocks are bound when
 *        @p temporal is true.
 * @param temporal Whether to bind column-time storage.
 * @param sample Sample operator identifier. */
inline void compile_temporal_chain(Pullback::Interp::ChainProgram &program,
                                   ChainTemporalBlocks &blocks, bool temporal,
                                   const char *sample = "sample.grid.v4") {
  namespace In = Pullback::Interp;
  program.bind_storage(blocks.a, blocks.b);
  if (temporal)
    program.bind_temporal_storage(blocks.history, blocks.column);
  const In::ChainEntryRequest REQUEST[] = {
      {"project", "project.stereographic.v2"},
      {"sample", sample},
      {"color", "colorize.generated-palette.v4"}};
  if (program.compile(REQUEST).code != In::ChainStatus::OK)
    death_fixture_failed("temporal chain did not compile");
}

/** @brief Column-time storage requires bound program storage. */
inline void case_chain_temporal_before_storage() {
  static ChainTemporalBlocks blocks;
  Pullback::Interp::ChainProgram program;
  program.bind_temporal_storage(blocks.history, blocks.column);
}

/** @brief Chain with program storage bound and temporal storage unbound. */
struct BoundTemporalChain {
  ChainTemporalBlocks blocks;             ///< Program and temporal arenas.
  Pullback::Interp::ChainProgram program; ///< Chain under test.

  /** @brief Binds both program arenas. */
  BoundTemporalChain() { program.bind_storage(blocks.a, blocks.b); }
};

/** @brief Column-time storage rejects a null block. */
inline void case_chain_temporal_null_block() {
  static BoundTemporalChain chain;
  chain.program.bind_temporal_storage(chain.blocks.history, {});
}

/** @brief Column-time storage rejects a misaligned block. */
inline void case_chain_temporal_misaligned_block() {
  static BoundTemporalChain chain;
  chain.program.bind_temporal_storage(
      std::span(chain.blocks.history).subspan(1), chain.blocks.column);
}

/** @brief Column storage must be aligned. */
inline void case_chain_temporal_misaligned_column() {
  static BoundTemporalChain chain;
  chain.program.bind_temporal_storage(
      chain.blocks.history, std::span(chain.blocks.column).subspan(1));
}

/** @brief Column-time storage rejects a short block. */
inline void case_chain_temporal_short_block() {
  static BoundTemporalChain chain;
  chain.program.bind_temporal_storage(std::span(chain.blocks.history).first(1),
                                      chain.blocks.column);
}

/** @brief Column storage must cover the program capacity. */
inline void case_chain_temporal_short_column() {
  static BoundTemporalChain chain;
  chain.program.bind_temporal_storage(chain.blocks.history,
                                      std::span(chain.blocks.column).first(1));
}

/** @brief The temporal blocks must be disjoint from one another. */
inline void case_chain_temporal_overlap() {
  static BoundTemporalChain chain;
  chain.program.bind_temporal_storage(chain.blocks.history,
                                      chain.blocks.history);
}

/** @brief A temporal block must be disjoint from both program blocks. */
inline void case_chain_temporal_program_overlap() {
  static BoundTemporalChain chain;
  chain.program.bind_temporal_storage(chain.blocks.history, chain.blocks.b);
}

/** @brief History storage must be disjoint from program storage. */
inline void case_chain_temporal_history_program_overlap() {
  static BoundTemporalChain chain;
  chain.program.bind_temporal_storage(chain.blocks.a, chain.blocks.column);
}

/** @brief Column-time storage binds once. */
inline void case_chain_temporal_rebinding() {
  static BoundTemporalChain chain;
  chain.program.bind_temporal_storage(chain.blocks.history,
                                      chain.blocks.column);
  chain.program.bind_temporal_storage(chain.blocks.history,
                                      chain.blocks.column);
}

/** @brief Retaining an endpoint requires column-time storage. */
inline void case_chain_capture_without_temporal_storage() {
  static ChainTemporalBlocks blocks;
  static Pullback::Interp::ChainProgram program;
  compile_temporal_chain(program, blocks, false);
  program.capture_history();
}

/** @brief Retaining an endpoint requires a committed program. */
inline void case_chain_capture_without_program() {
  static BoundTemporalChain chain;
  chain.program.bind_temporal_storage(chain.blocks.history,
                                      chain.blocks.column);
  chain.program.capture_history();
}

/** @brief A column requires a retained endpoint of the committed program. */
inline void case_chain_column_without_history() {
  static ChainTemporalBlocks blocks;
  static Pullback::Interp::ChainProgram program;
  compile_temporal_chain(program, blocks, true);
  const Pullback::Interp::FrameContext CTX{};
  program.prepare_column(CTX, CTX, 0.5f);
}

/** @brief Lifecycle event invalidating sampled history. */
enum class ColumnReset { ADVANCE, PREPARE, CLEAR_HISTORY };

/** @brief Frame lifecycle changes invalidate cached column continuity.
 * @tparam Reset Lifecycle event applied between the two columns. */
template <ColumnReset Reset> inline void chain_column_rechecks_history() {
  static ChainTemporalBlocks blocks;
  static Pullback::Interp::ChainProgram program;
  using Op = Pullback::Interp::Op::SamplePlanar;
  compile_temporal_chain(program, blocks, true,
                         Reset == ColumnReset::CLEAR_HISTORY ? "sample.grid.v4"
                                                             : Op::ID);
  BakedPalette palette;
  Pullback::Interp::FrameContext ctx{};
  ctx.palettes.fill(&palette);
  program.prepare(ctx);
  program.capture_history();
  program.prepare_column(ctx, ctx, 0.5f);
  death_admitted();
  if constexpr (Reset == ColumnReset::CLEAR_HISTORY) {
    program.clear_history();
  } else {
    auto &params = *reinterpret_cast<Op::Params *>(program.param_block(1));
    params.source_blend.active = true;
    auto &weights = params.source_blend.weights.values;
    weights[static_cast<size_t>(Op::Kind::SPIRAL)] = 0.5f;
    weights[static_cast<size_t>(Op::Kind::BANDS)] = 0.5f;
    if (program.history_continuous())
      death_fixture_failed("three planar kinds must invalidate history");
    if constexpr (Reset == ColumnReset::ADVANCE)
      program.advance();
    else
      program.prepare(ctx);
  }
  program.prepare_column(ctx, ctx, 0.75f);
}

/** @brief Column execution after frame advancement requires prepared history. */
inline void case_chain_column_after_advance() {
  chain_column_rechecks_history<ColumnReset::ADVANCE>();
}

/** @brief Column execution after frame preparation requires resampling history. */
inline void case_chain_column_after_prepare() {
  chain_column_rechecks_history<ColumnReset::PREPARE>();
}

/** @brief Column execution after clearing history requires resampling it. */
inline void case_chain_column_after_clear_history() {
  chain_column_rechecks_history<ColumnReset::CLEAR_HISTORY>();
}

/** @brief Admits a grid morph before submitting an invalid one.
 * @param index Target operator index.
 * @param time Source morph timing. */
inline void invalid_source_morph(size_t index,
                                 Pullback::Interp::SourceMorphTime time) {
  static ChainTemporalBlocks blocks;
  Pullback::Interp::ChainProgram program;
  compile_temporal_chain(program, blocks, false);
  const uint8_t *grid = program.param_block(1);
  program.set_source_morph(1, grid, grid,
                           {.evaluation = 0, .duration = 1, .snap = true});
  death_admitted();
  program.set_source_morph(index, grid, grid, time);
}

/** @brief Source morph timing requires a positive duration. */
inline void case_chain_source_morph_zero_duration() {
  invalid_source_morph(1, {.evaluation = 0, .duration = 0, .snap = true});
}

/** @brief A source morph rejects the index just past the program. */
inline void case_chain_source_morph_past_end() {
  invalid_source_morph(3, {.evaluation = 0, .duration = 1, .snap = true});
}

/** @brief A source morph cannot target a projection. */
inline void case_chain_source_morph_projection() {
  invalid_source_morph(0, {.evaluation = 0, .duration = 1, .snap = true});
}

/** @brief A source morph rejects evaluation beyond its duration. */
inline void case_chain_source_morph_late_evaluation() {
  invalid_source_morph(1, {.evaluation = 2, .duration = 1, .snap = true});
}

/** @brief Readiness requires a committed chain. */
inline void case_chain_ready_without_program() {
  Pullback::Interp::ChainProgram program;
  program.check_ready();
}

/** @brief A committed chain requires preparation before evaluation. */
inline void case_chain_ready_before_prepare() {
  static ChainTemporalBlocks blocks;
  Pullback::Interp::ChainProgram program;
  compile_temporal_chain(program, blocks, false);
  program.check_ready();
}

/** @brief Advancing the chain invalidates its prepared frame. */
inline void case_chain_ready_after_advance() {
  static ChainTemporalBlocks blocks;
  Pullback::Interp::ChainProgram program;
  compile_temporal_chain(program, blocks, false);
  BakedPalette palette;
  Pullback::Interp::FrameContext ctx{};
  ctx.palettes.fill(&palette);
  program.prepare(ctx);
  program.check_ready();
  program.advance();
  death_admitted();
  program.check_ready();
}

} // namespace hs_test::death_tests
