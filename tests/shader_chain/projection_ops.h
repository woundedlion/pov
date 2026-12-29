/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/**
 * @file
 * @brief Shader chain projection tests.
 */

#include <set>
#include <string_view>

#include "core/pattern/polyhedron_quad_grid.h"
#include "tests/shader_chain_fixture.h"

namespace hs_test::shader_chain_tests {

// --- projection-op mirrors ------------------------------------------------

/** Mirror frame for the projection batch. */
struct ProjMirrorFrame {
  math::Quaternion conjugate;
  In::Op::MeridianProjectChainParams meridian;
  In::Op::GnomonicChainParams gnomonic;
  In::Op::ProjectBonneV3::Params bonne;
  In::Op::ProjectPeirceV3::Params peirce;
  In::Op::ProjectPeirceSquareFastV3::Params peirce_fast;
  In::Op::ProjectAiroceanV3::Params airocean;
  In::Op::PolyhedralAtlasChainParams atlas;
  In::Op::ProjectCubedSphere::Params cubed;
};

struct ProjMirrorBinding {
  using FrameState = ProjMirrorFrame;
  using Instrumentation = PB::NoInstrumentation;
};

struct ProjMirrorBase {
  using Binding = ProjMirrorBinding;
  using FrameState = ProjMirrorFrame;
  static const math::Quaternion &conjugate(const ProjMirrorFrame &frame) {
    return frame.conjugate;
  }
};

struct MeridianProjMirror : ProjMirrorBase {
  static float central_meridian(const ProjMirrorFrame &frame) {
    return frame.meridian.central_meridian;
  }
  static float singularity_fade(const ProjMirrorFrame &frame) {
    return frame.meridian.singularity_fade;
  }
};

struct GnomonicProjMirror : ProjMirrorBase {
  static float singularity_fade(const ProjMirrorFrame &frame) {
    return frame.gnomonic.singularity_fade;
  }
};

struct PeirceProjMirror : ProjMirrorBase {
  static float central_meridian(const ProjMirrorFrame &frame) {
    return frame.peirce.central_meridian;
  }
  static float layout_scroll(const ProjMirrorFrame &frame) {
    return frame.peirce.layout_scroll;
  }
  static float coordinate_scale(const ProjMirrorFrame &frame) {
    return frame.peirce.coordinate_scale;
  }
  static float singularity_fade(const ProjMirrorFrame &frame) {
    return frame.peirce.singularity_fade;
  }
};

struct PeirceFastProjMirror : ProjMirrorBase {
  static constexpr bool ZERO_CENTRAL_MERIDIAN = true;
  static float coordinate_scale(const ProjMirrorFrame &frame) {
    return frame.peirce_fast.coordinate_scale;
  }
  static float singularity_fade(const ProjMirrorFrame &frame) {
    return frame.peirce_fast.singularity_fade;
  }
};

struct PeirceFastMovingMeridianMirror : PeirceFastProjMirror {
  static constexpr bool ZERO_CENTRAL_MERIDIAN = false;
};

struct BonneProjMirror : ProjMirrorBase {
  static float central_meridian(const ProjMirrorFrame &frame) {
    return frame.bonne.central_meridian;
  }
  static float standard_parallel(const ProjMirrorFrame &frame) {
    return frame.bonne.standard_parallel;
  }
  static float coordinate_scale(const ProjMirrorFrame &frame) {
    return frame.bonne.coordinate_scale;
  }
};

struct AiroceanProjMirror : ProjMirrorBase {
  static float central_meridian(const ProjMirrorFrame &frame) {
    return frame.airocean.central_meridian;
  }
  static float coordinate_scale(const ProjMirrorFrame &frame) {
    return frame.airocean.coordinate_scale;
  }
};

struct CubedSphereProjMirror : ProjMirrorBase {
  static float central_meridian(const ProjMirrorFrame &frame) {
    return frame.cubed.central_meridian;
  }
  static float coordinate_scale(const ProjMirrorFrame &frame) {
    return frame.cubed.coordinate_scale;
  }
};

struct AtlasProjMirror : ProjMirrorBase {
  static float central_meridian(const ProjMirrorFrame &frame) {
    return frame.atlas.central_meridian;
  }
  static float coordinate_scale(const ProjMirrorFrame &frame) {
    return frame.atlas.coordinate_scale;
  }
  static float area_correction(const ProjMirrorFrame &frame) {
    return frame.atlas.area_correction;
  }
};

inline bool is_atlas_operator(std::string_view id) {
  return id == In::Op::ProjectTetrahedral::ID ||
         id == In::Op::ProjectCubic::ID ||
         id == In::Op::ProjectOctahedral::ID ||
         id == In::Op::ProjectDodecahedral::ID ||
         id == In::Op::ProjectIcosahedral::ID;
}

/** Compiles a chain with one projection at entry 1 and applies the value set
    to every block. */
template <typename OpParams>
inline bool arm_project_op_chain(In::ChainProgram &program, const char *op_id,
                                 int frames, ValueSet set) {
  const In::ChainEntryRequest chain[] = {
      {"camera", "sphere.rotate.v2"},
      {"project", op_id},
      {"sample", "sample.grid.v4"},
      {"colorize", "colorize.generated-palette.v4"},
  };
  return arm_chain<In::Op::RotateChainParams, OpParams,
                   In::Op::GridSampleParams, In::Op::GeneratedPaletteParams>(
      program, chain, frames, set);
}

/** @brief Source edge fading reaches the center of a cubic atlas tile at
    every scale. */
inline void test_shader_chain_atlas_full_face_edge_fade() {
  auto fixture = std::make_unique<ProgramFixture>();
  auto &program = fixture->program;
  if (!arm_project_op_chain<In::Op::PolyhedralAtlasChainParams>(
          program, In::Op::ProjectCubic::ID, 0, ValueSet::DEFAULTS))
    return;
  auto &projection = param_as<In::Op::PolyhedralAtlasChainParams>(program, 1);
  auto &source = param_as<In::Op::GridSampleParams>(program, 2);
  projection.frame = static_cast<uint8_t>(Pullback::ProjectionFrame::IDENTITY);
  source.coverage_mode =
      static_cast<uint8_t>(In::Op::ProjectionCoverageMode::EDGE_FADE);
  const auto *width_field = schema_field(*program.ops()[2].op, "edge-width");
  HS_EXPECT_TRUE(width_field != nullptr);
  if (!width_field)
    return;
  const auto ctx = shared_resources().context();
  const auto &atlas = projections::POLYHEDRAL_ATLAS<Solids::Cube>;
  const math::Vector face = atlas.selectors[0].normalized();
  math::Vector neighbor = atlas.selectors[1].normalized();
  for (const math::Vector &selector : atlas.selectors)
    if (fabsf(math::dot(selector.normalized(), face)) < 1e-4f)
      neighbor = selector.normalized();
  const math::Vector points[] = {face + neighbor, face + neighbor * 0.5f, face};
  const float COVERAGE[] = {0.0f, 0.5f, 1.0f};
  for (float scale : {0.25f, 1.0f, 4.0f}) {
    projection.coordinate_scale = scale;
    source.edge_width = 0.5f * scale;
    HS_EXPECT_LE(source.edge_width, width_field->max);
    program.prepare(ctx);
    for (size_t index = 0; index < std::size(points); ++index) {
      const PB::SphereSample seed{points[index].normalized(), 0.0f};
      const auto plane = run_entry<PB::PlaneSample>(program, ctx, 1, seed);
      const auto field = run_entry<PB::FieldSample>(program, ctx, 2, plane);
      HS_EXPECT_NEAR(field.coverage, COVERAGE[index], 1e-6f);
    }
  }
  program.clear();
}

inline ProjMirrorFrame project_mirror(In::ChainProgram &program) {
  ProjMirrorFrame mirror;
  const auto &state = state_as<In::Op::SpatialWalkState>(program, 1);
  mirror.conjugate = projection_frame_conjugate(state, false);
  const In::OperatorDescriptor &op = *program.ops()[1].op;
  const std::string_view id{op.operator_id};
  if (id == In::Op::ProjectGnomonic::ID) {
    mirror.gnomonic = param_as<In::Op::GnomonicChainParams>(program, 1);
  } else if (id == In::Op::ProjectBonneV3::ID) {
    mirror.bonne = param_as<In::Op::ProjectBonneV3::Params>(program, 1);
  } else if (id == In::Op::ProjectPeirceSquareFastV3::ID) {
    mirror.peirce_fast =
        param_as<In::Op::ProjectPeirceSquareFastV3::Params>(program, 1);
  } else if (id == In::Op::ProjectPeirceV3::ID) {
    mirror.peirce = param_as<In::Op::ProjectPeirceV3::Params>(program, 1);
  } else if (id == In::Op::ProjectAiroceanV3::ID) {
    mirror.airocean = param_as<In::Op::ProjectAiroceanV3::Params>(program, 1);
  } else if (id == In::Op::ProjectCubedSphere::ID) {
    mirror.cubed = param_as<In::Op::ProjectCubedSphere::Params>(program, 1);
  } else if (is_atlas_operator(id)) {
    mirror.atlas = param_as<In::Op::PolyhedralAtlasChainParams>(program, 1);
  } else {
    mirror.meridian = param_as<In::Op::MeridianProjectChainParams>(program, 1);
  }
  return mirror;
}

template <typename Model> inline void expect_project_frame_policy() {
  HS_CONTEXT(Model::ID);
  auto fixture = std::make_unique<ProgramFixture>();
  In::ChainProgram &program = fixture->program;
  if (!arm_project_op_chain<typename Model::Params>(program, Model::ID, 0,
                                                    ValueSet::DEFAULTS))
    return;
  auto &params = param_as<typename Model::Params>(program, 1);
  const In::FrameContext ctx = shared_resources().context();
  program.prepare(ctx);
  const auto &prepared = prepared_as<typename Model::Prepared>(program, 1);
  const math::Quaternion base;
  HS_EXPECT_TRUE(prepared.conjugate == base);
  for (const auto &axis : {math::X_AXIS, math::Y_AXIS, math::Z_AXIS}) {
    const auto actual = math::rotate(axis, prepared.conjugate);
    HS_EXPECT_NEAR(actual.x, axis.x, 1e-6f);
    HS_EXPECT_NEAR(actual.y, axis.y, 1e-6f);
    HS_EXPECT_NEAR(actual.z, axis.z, 1e-6f);
  }
  params.spin_rate = 0.03f;
  params.wander = 1.0f;
  for (int frame = 0; frame < 4; ++frame)
    program.advance();
  const auto &state = state_as<In::Op::SpatialWalkState>(program, 1);
  const uint32_t walk_time = state.walk_time;
  const float spin = state.spin_phase;
  const math::Quaternion wander = state.wander;
  params.frame = static_cast<uint8_t>(Pullback::ProjectionFrame::IDENTITY);
  for (int frame = 0; frame < 3; ++frame)
    program.advance();
  HS_EXPECT_EQ(state.walk_time, walk_time);
  HS_EXPECT_EQ(state.spin_phase, spin);
  HS_EXPECT_EQ(std::memcmp(&state.wander, &wander, sizeof(math::Quaternion)),
               0);
  program.prepare(ctx);
  for (const math::Vector &view : sweep_views()) {
    const PB::SphereSample seed{view, 0.25f};
    const auto actual = run_entry<PB::PlaneSample>(program, ctx, 1, seed);
    const auto projected = [&] {
      if constexpr (requires { Model::project(view, params, prepared); })
        return Model::project(view, params, prepared);
      else
        return Model::project(view, params);
    }();
    const auto expected = PB::Kernel::project(seed, view, projected);
    HS_EXPECT_TRUE(plane_identical(actual, expected));
  }
  params.frame = static_cast<uint8_t>(Pullback::ProjectionFrame::SPIN_WANDER);
  program.advance();
  HS_EXPECT_EQ(state.walk_time, walk_time + 1);
  HS_EXPECT_NE(state.spin_phase, spin);
  program.prepare(ctx);
  const math::Quaternion expected = projection_frame_conjugate(state, false);
  HS_EXPECT_NE(std::memcmp(&expected, &base, sizeof(math::Quaternion)), 0);
  HS_EXPECT_EQ(
      std::memcmp(&prepared.conjugate, &expected, sizeof(math::Quaternion)), 0);
  params.frame =
      static_cast<uint8_t>(Pullback::ProjectionFrame::SPIN_WANDER_TILTED);
  program.advance();
  HS_EXPECT_EQ(state.walk_time, walk_time + 2);
  program.prepare(ctx);
  const math::Quaternion tilted = projection_frame_conjugate(state, true);
  HS_EXPECT_EQ(
      std::memcmp(&prepared.conjugate, &tilted, sizeof(math::Quaternion)), 0);
  const math::Vector pole =
      math::rotate(math::Vector(0, 0, -1), PB::projection_frame_base(true));
  HS_EXPECT_NEAR(pole.x, 0.0f, 1e-6f);
  HS_EXPECT_NEAR(pole.y, -1.0f, 1e-6f);
  HS_EXPECT_NEAR(pole.z, 0.0f, 1e-6f);
  program.clear();
}

/** @brief Projection clocks and orientations follow the frame mode. */
inline void test_shader_chain_projection_frame_policy() {
  expect_project_frame_policy<In::Op::ProjectStereographic>();
  expect_project_frame_policy<In::Op::ProjectFoldedSinusoidal>();
  expect_project_frame_policy<In::Op::ProjectEquirectangular>();
  expect_project_frame_policy<In::Op::ProjectGnomonic>();
  expect_project_frame_policy<In::Op::ProjectPeirceV3>();
  expect_project_frame_policy<In::Op::ProjectPeirceSquareFastV3>();
  expect_project_frame_policy<In::Op::ProjectBonneV3>();
  expect_project_frame_policy<In::Op::ProjectAiroceanV3>();
  expect_project_frame_policy<In::Op::ProjectTetrahedral>();
  expect_project_frame_policy<In::Op::ProjectCubic>();
  expect_project_frame_policy<In::Op::ProjectOctahedral>();
  expect_project_frame_policy<In::Op::ProjectDodecahedral>();
  expect_project_frame_policy<In::Op::ProjectIcosahedral>();
}

/** @brief Cubed-sphere projection respects the frame, layout and selected solid. */
inline void test_shader_chain_cubed_sphere_projection() {
  using Model = In::Op::ProjectCubedSphere;
  using OpParams = Model::Params;
  expect_project_frame_policy<Model>();
  OpParams params;
  params.frame = static_cast<uint8_t>(Pullback::ProjectionFrame::IDENTITY);
  params.coordinate_scale = 2.0f;
  params.central_meridian = 0.0f;
  const auto ctx = shared_resources().context();

  // Folded layout is C0 continuous across all 12 cube edges.
  params.layout =
      static_cast<uint8_t>(PB::Projection::CubedSphereLayout::FOLDED);
  const auto folded_prep = Model::prepare(ctx, params, {});
  const float EPS = 2.0e-4f;
  const float FOLDED_SAMPLES[] = {0.35f};
  for_each_cube_edge_straddle(
      EPS, FOLDED_SAMPLES, [&](const auto &a, const auto &b) {
        const auto pa = Model::project(a, params, folded_prep);
        const auto pb = Model::project(b, params, folded_prep);
        HS_EXPECT_NE(pa.provenance.region_id, pb.provenance.region_id);
        HS_EXPECT_NEAR(pa.coords.re, pb.coords.re, 3.0e-3f);
        HS_EXPECT_NEAR(pa.coords.im, pb.coords.im, 3.0e-3f);
        HS_EXPECT_EQ(pa.provenance.boundary_flags, 0u);
      });

  // Unfolded layout is seam-free for D4-symmetric square tessellations at integer scale.
  params.layout =
      static_cast<uint8_t>(PB::Projection::CubedSphereLayout::UNFOLDED);
  params.coordinate_scale = 1.0f;
  params.central_meridian = 0.0f;
  const auto unfolded_prep = Model::prepare(ctx, params, {});
  Pattern::TessellationEdgeParams sq{};
  sq.cell_scale = 4.0f;
  sq.line_thickness = 0.08f;
  sq.line_softness = 0.04f;
  constexpr float RAMP = 0.158f;
  for (const float along : {0.3f, RAMP}) {
    const float unfolded_samples[] = {along};
    for_each_cube_edge_straddle(
        EPS, unfolded_samples, [&](const auto &a, const auto &b) {
          const auto pa = Model::project(a, params, unfolded_prep);
          const auto pb = Model::project(b, params, unfolded_prep);
          const float fa =
              Pattern::tessellation<Pattern::TessellationKind::SQUARE,
                                    Pattern::TessellationFill::EDGES>(
                  Pattern::PlanePosition{pa.coords}, sq);
          const float fb =
              Pattern::tessellation<Pattern::TessellationKind::SQUARE,
                                    Pattern::TessellationFill::EDGES>(
                  Pattern::PlanePosition{pb.coords}, sq);
          if (along == RAMP) {
            HS_EXPECT_GT(fa, -1.0f);
            HS_EXPECT_LT(fa, 1.0f);
          }
          HS_EXPECT_NEAR(fa, fb, 0.05f);
        });
  }

  params.coordinate_scale = 2.0f;
  for (uint8_t solid = 0; solid < std::size(Pattern::QUAD_GRID_SOLID_IDS);
       ++solid) {
    HS_CONTEXT("solid", static_cast<int>(solid));
    params.solid = solid;
    const auto prepared = Model::prepare(ctx, params, {});
    const auto *table =
        Pattern::quad_solid_table(static_cast<Pattern::QuadGridSolid>(solid));
    HS_EXPECT_EQ(table == nullptr, solid == 0);
    constexpr float MERIDIAN = 0.53f;
    auto turned_params = params;
    turned_params.central_meridian = MERIDIAN;
    const auto turned_prepared = Model::prepare(ctx, turned_params, {});
    const float c = cosf(MERIDIAN), s = sinf(MERIDIAN);
    std::set<uint32_t> regions;
    constexpr int SAMPLES = 1024;
    for (int i = 0; i < SAMPLES; ++i) {
      const auto direction = math::fib_spiral(SAMPLES, 0.37f, i);
      const auto expected = Pattern::project_quad_solid_face(direction, table);
      const auto actual = Model::project(direction, params, prepared);
      HS_EXPECT_NEAR(actual.coords.re, expected.u * params.coordinate_scale,
                     1e-6f);
      HS_EXPECT_NEAR(actual.coords.im, expected.v * params.coordinate_scale,
                     1e-6f);
      HS_EXPECT_EQ(actual.provenance.region_id, expected.face);
      const float edge_margin = std::min(
          {expected.u, 1.0f - expected.u, expected.v, 1.0f - expected.v});
      HS_EXPECT_NEAR(actual.provenance.fade_edge_distance,
                     edge_margin * params.coordinate_scale, 1e-6f);
      regions.insert(actual.provenance.region_id);
      // Rounding can move a sample this close to an edge onto the next face.
      if (edge_margin < 1e-5f)
        continue;
      const math::Vector turned(direction.x * c - direction.z * s, direction.y,
                                direction.z * c + direction.x * s);
      const auto rotated =
          Model::project(turned, turned_params, turned_prepared);
      HS_EXPECT_NEAR(rotated.coords.re, expected.u * params.coordinate_scale,
                     2e-5f);
      HS_EXPECT_NEAR(rotated.coords.im, expected.v * params.coordinate_scale,
                     2e-5f);
      HS_EXPECT_EQ(rotated.provenance.region_id, expected.face);
    }
    HS_EXPECT_EQ(regions.size(), table ? size_t{table->quad_count} : size_t{6});
  }
}

/** Erased-vs-bound parity of the projection at entry 1. */
template <typename BoundStage>
inline void expect_project_op_parity(In::ChainProgram &program,
                                     const In::FrameContext &ctx) {
  program.prepare(ctx);
  expect_op_parity<BoundStage>(
      program, ctx, 1, project_mirror(program),
      [](const math::Vector &view) { return PB::SphereSample{view, 0.25f}; },
      plane_identical);
}

template <typename BoundStage>
inline void expect_project_parameter_control(In::ChainProgram &program,
                                             const In::FrameContext &ctx,
                                             const ProjMirrorFrame &changed) {
  program.prepare(ctx);
  const ProjMirrorFrame mirror = project_mirror(program);
  const auto prepared = BoundStage::prepare(mirror);
  const auto changed_prepared = BoundStage::prepare(changed);
  int differences = 0;
  for (const auto &view : sweep_views()) {
    const PB::SphereSample seed{view, 0.25f};
    differences +=
        !plane_identical(BoundStage::run(seed, mirror, prepared),
                         BoundStage::run(seed, changed, changed_prepared));
  }
  HS_EXPECT_GT(differences, 0);
  expect_project_op_parity<BoundStage>(program, ctx);
}

template <typename Policy, typename OpParams>
inline void run_project_parity(const char *op_id, ValueSet set) {
  auto fixture = std::make_unique<ProgramFixture>();
  In::ChainProgram &program = fixture->program;
  if (!arm_project_op_chain<OpParams>(program, op_id, 4, set))
    return;
  const In::FrameContext ctx = shared_resources().context();
  using Bound =
      typename PB::Stage::Project<Policy>::template Bind<ProjMirrorBinding>;
  expect_project_op_parity<Bound>(program, ctx);
  if constexpr (requires(OpParams p) { p.coordinate_scale; }) {
    auto &params = param_as<OpParams>(program, 1);
    params = OpParams{};
    params.coordinate_scale = 0.5f;
    auto changed = project_mirror(program);
    changed.peirce_fast.coordinate_scale = 1.0f;
    changed.airocean.coordinate_scale = 1.0f;
    changed.atlas.coordinate_scale = 1.0f;
    expect_project_parameter_control<Bound>(program, ctx, changed);
  }
  program.clear();
}

template <typename Solid> inline void run_atlas_parity(ValueSet set) {
  run_project_parity<PB::Projection::PolyhedralAtlas<AtlasProjMirror, Solid>,
                     In::Op::PolyhedralAtlasChainParams>(
      In::Op::ProjectPolyhedralAtlas<Solid>::ID, set);
}

template <projections::PeirceLayout Layout>
inline void run_peirce_variant(ValueSet set) {
  auto fixture = std::make_unique<ProgramFixture>();
  auto &program = fixture->program;
  if (!arm_project_op_chain<In::Op::ProjectPeirceV3::Params>(
          program, In::Op::ProjectPeirceV3::ID, 4, set))
    return;
  param_as<In::Op::ProjectPeirceV3::Params>(program, 1).layout =
      static_cast<uint8_t>(Layout);
  using Bound = typename PB::Stage::Project<
      PB::Projection::Peirce<PeirceProjMirror, static_cast<uint8_t>(Layout),
                             true>>::template Bind<ProjMirrorBinding>;
  const auto ctx = shared_resources().context();
  expect_project_op_parity<Bound>(program, ctx);
  auto &params = param_as<In::Op::ProjectPeirceV3::Params>(program, 1);
  params = {};
  params.layout = static_cast<uint8_t>(Layout);
  params.coordinate_scale = 0.5f;
  auto changed = project_mirror(program);
  changed.peirce.coordinate_scale = 1.0f;
  expect_project_parameter_control<Bound>(program, ctx, changed);
  if constexpr (Layout == projections::PeirceLayout::HORIZONTAL ||
                Layout == projections::PeirceLayout::VERTICAL) {
    params.layout_scroll = 0.375f;
    changed = project_mirror(program);
    changed.peirce.layout_scroll = 0.0f;
    expect_project_parameter_control<Bound>(program, ctx, changed);
  }
  program.clear();
}

/** PeirceSquare takes the fast kernel at a zero central meridian and the exact
    square Peirce kernel elsewhere. */
inline void test_shader_chain_peirce_square_dispatch() {
  using Square = typename PB::Stage::Project<PB::Projection::PeirceSquare<
      PeirceProjMirror>>::template Bind<ProjMirrorBinding>;
  using Fast = typename PB::Stage::Project<PB::Projection::PeirceFastSquare<
      PeirceFastProjMirror>>::template Bind<ProjMirrorBinding>;
  using Exact = typename PB::Stage::Project<PB::Projection::Peirce<
      PeirceProjMirror, static_cast<uint8_t>(projections::PeirceLayout::SQUARE),
      true>>::template Bind<ProjMirrorBinding>;
  ProjMirrorFrame frame{};
  frame.conjugate = math::make_rotation(math::Y_AXIS, 0.3f).conjugate();
  frame.peirce.layout_scroll = 0.25f;
  frame.peirce.coordinate_scale = 0.75f;
  frame.peirce.singularity_fade = 0.5f;
  frame.peirce_fast.coordinate_scale = frame.peirce.coordinate_scale;
  frame.peirce_fast.singularity_fade = frame.peirce.singularity_fade;
  for (const float meridian : {0.0f, 0.7f}) {
    HS_CONTEXT(meridian == 0.0f ? "zero meridian" : "moving meridian");
    frame.peirce.central_meridian = meridian;
    const auto square = Square::prepare(frame);
    const auto fast = Fast::prepare(frame);
    const auto exact = Exact::prepare(frame);
    int fast_matches = 0;
    int exact_matches = 0;
    for (const auto &view : sweep_views()) {
      const PB::SphereSample seed{view, 0.25f};
      const PB::PlaneSample got = Square::run(seed, frame, square);
      fast_matches += plane_identical(got, Fast::run(seed, frame, fast));
      exact_matches += plane_identical(got, Exact::run(seed, frame, exact));
    }
    const int views = static_cast<int>(sweep_views().size());
    if (meridian == 0.0f) {
      HS_EXPECT_EQ(fast_matches, views);
      HS_EXPECT_LT(exact_matches, views);
    } else {
      HS_EXPECT_EQ(exact_matches, views);
      HS_EXPECT_LT(fast_matches, views);
    }
  }
}

template <bool Folded> inline void run_cubed_sphere_parity(ValueSet set) {
  using Model = In::Op::ProjectCubedSphere;
  auto fixture = std::make_unique<ProgramFixture>();
  auto &program = fixture->program;
  if (!arm_project_op_chain<Model::Params>(program, Model::ID, 4, set))
    return;
  auto &params = param_as<Model::Params>(program, 1);
  params.solid = 0;
  params.layout = static_cast<uint8_t>(Folded);
  using Bound = typename PB::Stage::Project<PB::Projection::CubedSphere<
      CubedSphereProjMirror, Folded>>::template Bind<ProjMirrorBinding>;
  const auto ctx = shared_resources().context();
  expect_project_op_parity<Bound>(program, ctx);
  params.coordinate_scale = 0.5f;
  auto changed = project_mirror(program);
  changed.cubed.coordinate_scale = 1.0f;
  expect_project_parameter_control<Bound>(program, ctx, changed);
}

/** @brief Projection operators match their typed counterparts. */
inline void test_shader_chain_parity_project_ops() {
  static_assert(PB::Projection::PeirceFastSquare<
                PeirceFastProjMirror>::PROVIDER_VALID<ProjMirrorBinding>);
  static_assert(
      !PB::Projection::PeirceFastSquare<
          PeirceFastMovingMeridianMirror>::PROVIDER_VALID<ProjMirrorBinding>);
  static_assert(!PB::Projection::PeirceFastSquare<
                PeirceProjMirror>::PROVIDER_VALID<ProjMirrorBinding>);
  for_each_value_set([&](ValueSet set) {
    run_project_parity<PB::Projection::FoldedSinusoidal<MeridianProjMirror>,
                       In::Op::ProjectFoldedSinusoidal::Params>(
        In::Op::ProjectFoldedSinusoidal::ID, set);
    run_project_parity<PB::Projection::Equirectangular<MeridianProjMirror>,
                       In::Op::MeridianProjectChainParams>(
        In::Op::ProjectEquirectangular::ID, set);
    run_peirce_variant<projections::PeirceLayout::DIAMOND>(set);
    run_peirce_variant<projections::PeirceLayout::SQUARE>(set);
    run_peirce_variant<projections::PeirceLayout::HORIZONTAL>(set);
    run_peirce_variant<projections::PeirceLayout::VERTICAL>(set);
    run_project_parity<PB::Projection::PeirceFastSquare<PeirceFastProjMirror>,
                       In::Op::ProjectPeirceSquareFastV3::Params>(
        In::Op::ProjectPeirceSquareFastV3::ID, set);
    run_project_parity<
        PB::Projection::Airocean<AiroceanProjMirror, false, true>,
        In::Op::ProjectAiroceanV3::Params>(In::Op::ProjectAiroceanV3::ID, set);
    run_cubed_sphere_parity<false>(set);
    run_cubed_sphere_parity<true>(set);
    run_atlas_parity<Solids::Tetrahedron>(set);
    run_atlas_parity<Solids::Cube>(set);
    run_atlas_parity<Solids::Octahedron>(set);
    run_atlas_parity<Solids::Dodecahedron>(set);
    run_atlas_parity<Solids::Icosahedron>(set);
    auto fixture = std::make_unique<ProgramFixture>();
    In::ChainProgram &program = fixture->program;
    if (!arm_project_op_chain<In::Op::ProjectAiroceanV3::Params>(
            program, In::Op::ProjectAiroceanV3::ID, 4, set))
      return;
    param_as<In::Op::ProjectAiroceanV3::Params>(program, 1).layout = 1;
    using Horizontal = typename PB::Stage::Project<PB::Projection::Airocean<
        AiroceanProjMirror, true, true>>::template Bind<ProjMirrorBinding>;
    expect_project_op_parity<Horizontal>(program, shared_resources().context());
    program.clear();
  });
}

template <PB::Projection::GnomonicHemisphere Hemisphere>
inline void run_gnomonic_variant(In::ChainProgram &program,
                                 const In::FrameContext &ctx) {
  param_as<In::Op::GnomonicChainParams>(program, 1).hemisphere =
      static_cast<uint8_t>(Hemisphere);
  using Bound = typename PB::Stage::Project<PB::Projection::Gnomonic<
      GnomonicProjMirror, Hemisphere>>::template Bind<ProjMirrorBinding>;
  expect_project_op_parity<Bound>(program, ctx);
}

template <bool North>
inline void run_bonne_variant(In::ChainProgram &program,
                              const In::FrameContext &ctx) {
  auto &params = param_as<In::Op::ProjectBonneV3::Params>(program, 1);
  params.hemisphere = North ? 0 : 1;
  using Bound = typename PB::Stage::Project<PB::Projection::Bonne<
      BonneProjMirror, North>>::template Bind<ProjMirrorBinding>;
  expect_project_op_parity<Bound>(program, ctx);
  params = {};
  params.hemisphere = North ? 0 : 1;
  params.coordinate_scale = 0.5f;
  auto changed = project_mirror(program);
  changed.bonne.coordinate_scale = 1.0f;
  expect_project_parameter_control<Bound>(program, ctx, changed);
}

/** @brief Gnomonic and Bonne variants match their typed hemispheres. */
inline void test_shader_chain_parity_project_hemispheres() {
  using Hemisphere = PB::Projection::GnomonicHemisphere;
  for_each_value_set_program([&](In::ChainProgram &program, ValueSet set) {
    if (!arm_project_op_chain<In::Op::GnomonicChainParams>(
            program, In::Op::ProjectGnomonic::ID, 4, set))
      return;
    const In::FrameContext ctx = shared_resources().context();
    run_gnomonic_variant<Hemisphere::FOLDED>(program, ctx);
    run_gnomonic_variant<Hemisphere::FRONT>(program, ctx);
    run_gnomonic_variant<Hemisphere::BACK>(program, ctx);
    run_gnomonic_variant<Hemisphere::MIRRORED>(program, ctx);
    program.clear();

    if (!arm_project_op_chain<In::Op::ProjectBonneV3::Params>(
            program, In::Op::ProjectBonneV3::ID, 4, set))
      return;
    run_bonne_variant<true>(program, ctx);
    if (!arm_project_op_chain<In::Op::ProjectBonneV3::Params>(
            program, In::Op::ProjectBonneV3::ID, 4, set))
      return;
    run_bonne_variant<false>(program, ctx);
  });
}

/** @brief Projections stay within their declared plane bound. */
inline void test_shader_chain_projection_plane_bound() {
  std::vector<math::Vector> views;
  for (const math::Vector &view : sweep_views())
    views.push_back(view);
  for (const math::Vector &view :
       {math::Vector(1e-4f, 1, 0), math::Vector(0, 1, 1e-4f),
        math::Vector(1, 1e-6f, 0), math::Vector(0, -1e-6f, 1)})
    views.push_back(view.normalized());
  const float near_pole_y = std::nextafter(1.0f, 0.0f);
  views.emplace_back(sqrtf(1.0f + PB::DIRECTION_NORM_SQUARED_TOLERANCE -
                           near_pole_y * near_pole_y),
                     near_pole_y, 0.0f);
  constexpr int SWEEP = 4096;
  for (int index = 0; index < SWEEP; ++index)
    views.push_back(math::fib_spiral(SWEEP, 0.5f, index));
  size_t projections = 0;
  for (const In::OperatorDescriptor &op : In::OPERATOR_TABLE) {
    if (op.input != In::CarrierId::SPHERE || op.output != In::CarrierId::PLANE)
      continue;
    HS_CONTEXT(op.operator_id);
    ++projections;
    auto fixture = std::make_unique<ProgramFixture>();
    auto &program = fixture->program;
    const In::ChainEntryRequest chain[] = {
        {"project", op.operator_id},
        {"sample", In::Op::SampleGridV4::ID},
        {"color", In::Op::ColorizeGeneratedPaletteV4::ID},
    };
    if (!expect_compiled(program.compile(chain)))
      return;
    param_as<In::Op::ProjectChainParams>(program, 0).frame =
        static_cast<uint8_t>(Pullback::ProjectionFrame::IDENTITY);
    HS_EXPECT_TRUE(op.runtime.plane_bound != nullptr);
    if (op.runtime.plane_bound == nullptr)
      continue;
    const auto ctx = shared_resources().context();
    enum class Corner { DEFAULT, MIN, MAX };
    for (Corner corner : {Corner::DEFAULT, Corner::MIN, Corner::MAX}) {
      HS_CONTEXT("corner", static_cast<int>(corner));
      for (uint16_t index = 0;
           corner != Corner::DEFAULT && index < op.schema_count; ++index) {
        const In::ParamFieldInfo &field = op.schema[index];
        if (field.enum_count == 0)
          *static_cast<float *>(
              op.runtime.param_address(program.param_block(0), index)) =
              corner == Corner::MIN ? field.min : field.max;
      }
      const auto sweep_topology = [&](auto &sweep, uint16_t index) -> void {
        for (; index < op.schema_count; ++index) {
          const In::ParamFieldInfo &field = op.schema[index];
          if (!field.topology || std::string_view(field.id) == "frame")
            continue;
          auto &value = *static_cast<uint8_t *>(
              op.runtime.param_address(program.param_block(0), index));
          for (uint8_t variant = 0; variant < field.enum_count; ++variant) {
            HS_CONTEXT(field.id, static_cast<int>(variant));
            value = variant;
            sweep(sweep, index + 1);
          }
          return;
        }
        program.prepare(ctx);
        const float bound =
            op.runtime.plane_bound(program.param_block(0), 0.0f, {});
        for (const math::Vector &view : views) {
          const PB::PlaneSample plane = run_entry<PB::PlaneSample>(
              program, ctx, 0, PB::SphereSample{view, 0.0f});
          HS_EXPECT_LE(std::hypot(plane.coords.re, plane.coords.im), bound);
        }
      };
      sweep_topology(sweep_topology, 0);
    }
  }
  HS_EXPECT_GT(projections, 0u);
}

} // namespace hs_test::shader_chain_tests
