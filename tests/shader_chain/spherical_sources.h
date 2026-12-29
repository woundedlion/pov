/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file spherical_sources.h
 * @brief Spherical source carriers, composed policies and instance clocks. */

#include "core/pattern/polyhedron_quad_grid.h"
#include "core/pattern/ribbon.h"
#include "core/render/pullback/composed_compact_tiling.h"
#include "tests/shader_chain_fixture.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <string_view>
#include <vector>

namespace hs_test::shader_chain_tests {

/** @brief Composed frame for one spherical source resource.
 * @tparam Family Source parameter family. */
template <typename Family> struct SphericalSourceFrame {
  using Resource =
      PB::ParameterResource<"source", Family, PB::ResourceKind::SOURCE>;
  using Params = PB::ComposedDetail::ParameterSet<
      PB::ComposedDetail::ResourceList<Resource>>;
  using Frame = PB::FrameIntervalState<Params>;
  using Binding = PB::Binding<Frame>;
  using Policy = typename PB::SourcePolicyFor<Family, Binding>::Type;
  using Stage = PB::Stage::SampleSphere<Policy>;
  static_assert(
      std::is_same_v<typename PB::ComposedDetail::PolicyResources<Policy>::Type,
                     PB::ComposedDetail::ResourceList<Resource>>);
};

/** @brief Spherical noise adapters preserve the canonical source and carrier. */
inline void test_shader_chain_spherical_noise_policy() {
  using Model = In::Op::SampleSphericalNoise;
  using Fixture = SphericalSourceFrame<Model::Params>;
  using Binding = Fixture::Binding;
  typename Fixture::Frame frame{};
  auto &params = frame.params.template get<"source">();
  params.noise_scale = 3.5f;
  params.noise_contrast = 1.7f;
  params.noise_time_rate = -1.0f / 128.0f;
  Model::State state;
  Model::init(state,
              {"source", Model::ID, In::instance_hash("source", Model::ID)});
  state.phase = 0.37f;
  auto &clock = frame.resources.template get<"source">();
  clock.noise = &state.noise;
  clock.noise_time = state.phase;
  const auto oracle_noise = make_oracle_noise("source", Model::ID, 1.0f);
  for (uint8_t basis = 0; basis < std::size(math::NOISE_BASIS_IDS); ++basis) {
    params.basis = basis;
    const auto prepared = Model::prepare({}, params, state);
    const auto typed = Fixture::Stage::template prepare<Binding>(frame);
    const auto oracle = Pattern::SphereNoise::prepare(
        {3.5f, -1.0f / 128.0f, static_cast<math::NoiseBasis>(basis), 1.7f,
         Pattern::NoiseVariant::OCTAVE_CONTOUR},
        {0.37f}, oracle_noise);
    for (const auto &view : sweep_views()) {
      const float unit_raw = Pattern::SphereNoise::sample(
          Pattern::SphereDirection::from(view), oracle);
      for (float scale : {1.0f, std::sqrt(1.003f)}) {
        const PB::SphereSample input{scale * view, 0.375f};
        const auto actual = Model::run(input, {}, params, prepared);
        const auto composed =
            Fixture::Stage::template run<Binding>(input, frame, typed);
        const float raw = Pattern::SphereNoise::sample(
            Pattern::SphereDirection::from(input.dir), oracle);
        HS_EXPECT_NEAR(actual.value, 0.5f + 0.5f * raw, 1.0e-7f);
        HS_EXPECT_NEAR(actual.value, 0.5f + 0.5f * unit_raw, 2.0e-5f);
        HS_EXPECT_TRUE(field_identical(actual, composed));
        HS_EXPECT_EQ(actual.coverage, 1.0f);
        HS_EXPECT_EQ(actual.path_length, 0.375f);
        HS_EXPECT_EQ(actual.sphere.x, input.dir.x);
        HS_EXPECT_EQ(actual.sphere.y, input.dir.y);
        HS_EXPECT_EQ(actual.sphere.z, input.dir.z);
      }
    }
  }
}

/** @brief Spherical cell selectors agree between typed and runtime crossings. */
inline void test_shader_chain_spherical_cells_policy() {
  using Model = In::Op::SampleSphericalCells;
  using Fixture = SphericalSourceFrame<Model::Params>;
  using Binding = Fixture::Binding;
  typename Fixture::Frame frame{};
  auto &params = frame.params.template get<"source">();
  params.count = 17.0f;
  params.seed = 391.0f;
  for (uint8_t layout = 0; layout < std::size(Model::Params::LAYOUT_IDS);
       ++layout) {
    params.layout = layout;
    for (uint8_t output = 0; output < std::size(Model::Params::OUTPUT_IDS);
         ++output) {
      params.output = output;
      const auto prepared = Model::prepare({}, params, {});
      const auto typed = Fixture::Stage::template prepare<Binding>(frame);
      for (const auto &view : sweep_views()) {
        const float unit_raw = Pattern::SphereCells::sample(
            Pattern::SphereDirection::from(view), prepared);
        for (float scale : {1.0f, std::sqrt(1.003f)}) {
          const PB::SphereSample input{scale * view, 1.25f};
          const auto actual = Model::run(input, {}, params, prepared);
          const auto composed =
              Fixture::Stage::template run<Binding>(input, frame, typed);
          HS_EXPECT_TRUE(field_identical(actual, composed));
          const float raw = Pattern::SphereCells::sample(
              Pattern::SphereDirection::from(input.dir), prepared);
          HS_EXPECT_NEAR(actual.value, 0.5f + 0.5f * raw, 1.0e-7f);
          HS_EXPECT_NEAR(actual.value, 0.5f + 0.5f * unit_raw, 3.0e-6f);
          HS_EXPECT_TRUE(actual.value >= 0.0f && actual.value <= 1.0f);
          HS_EXPECT_EQ(actual.coverage, 1.0f);
          HS_EXPECT_EQ(actual.path_length, 1.25f);
          HS_EXPECT_EQ(actual.sphere.x, input.dir.x);
          HS_EXPECT_EQ(actual.sphere.y, input.dir.y);
          HS_EXPECT_EQ(actual.sphere.z, input.dir.z);
        }
      }
    }
  }
  params.layout = static_cast<uint8_t>(Pattern::SphereCellLayout::OCTAHEDRON);
  params.output = static_cast<uint8_t>(Pattern::SphereCellOutput::CELLS);
  const PB::SphereSample INPUT{math::X_AXIS, 2.0f};
  const auto prepared = Model::prepare({}, params, {});
  HS_EXPECT_NEAR(Model::run(INPUT, {}, params, prepared).value, 1.0f, 1.0e-6f);
  params.output = static_cast<uint8_t>(Pattern::SphereCellOutput::BORDERS);
  params.line_thickness = 0.1f;
  params.line_softness = 0.2f;
  const float angle =
      std::numbers::pi_v<float> / 4.0f -
      0.2f / std::sqrt(6.0f / (4.0f * std::numbers::pi_v<float>));
  const math::Vector border{std::cos(angle), std::sin(angle), 0.0f};
  const auto border_prepared = Model::prepare({}, params, {});
  const auto border_typed = Fixture::Stage::template prepare<Binding>(frame);
  for (float scale : {1.0f, std::sqrt(1.003f)}) {
    const PB::SphereSample drifted{scale * border, 2.0f};
    const auto actual = Model::run(drifted, {}, params, border_prepared);
    const auto composed =
        Fixture::Stage::template run<Binding>(drifted, frame, border_typed);
    HS_EXPECT_NEAR(actual.value, 0.5f, 2.0e-6f);
    HS_EXPECT_NEAR(composed.value, 0.5f, 2.0e-6f);
    HS_EXPECT_EQ(actual.sphere.x, drifted.dir.x);
    HS_EXPECT_EQ(composed.sphere.x, drifted.dir.x);
    HS_EXPECT_EQ(actual.path_length, 2.0f);
    HS_EXPECT_EQ(composed.path_length, 2.0f);
  }
}

/** @brief Build arenas large enough for every registry solid's geometry. */
struct TilingBuildArenas {
  static constexpr size_t BLOCK_BYTES = 2 * 1024 * 1024; ///< Geometry block.
  static constexpr size_t SCRATCH_BYTES = 512 * 1024;    ///< Each scratch.
  std::vector<uint8_t> block = std::vector<uint8_t>(BLOCK_BYTES); ///< Block.
  std::vector<uint8_t> storage =
      std::vector<uint8_t>(2 * SCRATCH_BYTES);    ///< Scratch storage.
  Arena scratch_a{storage.data(), SCRATCH_BYTES}; ///< Scratch A.
  Arena scratch_b{storage.data() + SCRATCH_BYTES,
                  SCRATCH_BYTES}; ///< Scratch B.

  /** @brief Builds a solid's edge-only geometry into the block.
   * @param solid Registry solid ordinal.
   * @param indices Edge indices to build.
   * @return Geometry viewing the block. */
  PB::Source::SphereTilingGeometry
  build(unsigned solid, PB::Source::SphereTilingGeometry::Indices indices =
                            PB::Source::SphereTilingGeometry::Indices::BOTH) {
    return PB::Source::SphereTilingGeometry::build(solid, block, scratch_a,
                                                   scratch_b, indices);
  }

  /** @brief Builds a solid's edge geometry with derived arc records.
   * @param solid Registry solid ordinal.
   * @param packed Whether the candidate IDs are packed into bytes.
   * @return Geometry viewing the block. */
  PB::Source::SphereTilingGeometry build_derived(unsigned solid,
                                                 bool packed = false) {
    return PB::Source::SphereTilingDerivedBuilder::build(
        solid, block, scratch_a, scratch_b, packed);
  }
};

/** @brief A derived view's candidate IDs, unpacked when packed.
 * @param view Derived view.
 * @return Each cell's offset into the IDs, and the IDs. */
inline std::pair<std::vector<uint32_t>, std::vector<uint16_t>>
derived_tiling_candidates(const PB::Source::SphereTilingDerivedEdgeView &view) {
  if (!view.candidate_ids.empty())
    return {{view.offsets.begin(), view.offsets.end()},
            {view.candidate_ids.begin(), view.candidate_ids.end()}};
  std::vector<uint32_t> offsets{0};
  std::vector<uint16_t> ids;
  for (size_t cell = 0; cell + 1 < view.offsets.size(); ++cell) {
    uint32_t at = view.offsets[cell];
    uint16_t id = 0;
    for (bool first = true; at < view.offsets[cell + 1]; first = false) {
      const uint8_t step = first ? 0 : view.packed_ids[at++];
      if (step != 0) {
        id = static_cast<uint16_t>(id + step);
      } else {
        id = static_cast<uint16_t>(view.packed_ids[at] | view.packed_ids[at + 1]
                                                             << 8);
        at += 2;
      }
      ids.push_back(id);
    }
    offsets.push_back(static_cast<uint32_t>(ids.size()));
  }
  return {offsets, ids};
}

/** @brief Edge width and fringe of one tiling show band. */
struct TilingShowBand {
  float thickness; ///< Full edge width in degrees.
  float softness;  ///< Fringe width in degrees.
};

/// A thin band and a band wider than the narrow index supports.
inline constexpr TilingShowBand TILING_SHOW_BANDS[] = {{1.2350903f, 1.2350903f},
                                                       {6.0f, 4.0f}};

template <typename Model>
inline void expect_bounded_with_gaps(const typename Model::Params &params,
                                     const typename Model::Prepared &prepared,
                                     int samples, float covered_threshold) {
  bool saw_covered = false;
  bool saw_empty = false;
  for (int i = 0; i < samples; ++i) {
    const auto dir = math::fib_spiral(samples, 0.37f, i);
    const auto sample = Model::run({dir, 0.0f}, {}, params, prepared);
    HS_EXPECT_TRUE(sample.value >= 0.0f && sample.value <= 1.0f);
    HS_EXPECT_TRUE(sample.coverage >= 0.0f && sample.coverage <= 1.0f);
    saw_covered |= sample.coverage > covered_threshold;
    saw_empty |= sample.coverage == 0.0f;
  }
  HS_EXPECT_TRUE(saw_covered);
  HS_EXPECT_TRUE(saw_empty);
}

/** @brief The edge store admits exactly the solids whose larger build fits,
 *         and an admitted solid's thin build has a narrow index exactly when its
 *         edge count qualifies. */
inline void test_shader_chain_tiling_edge_store_admission() {
  using Store = PB::Source::SphereTilingEdgeStore;
  using Indices = PB::Source::SphereTilingGeometry::Indices;
  auto arenas = std::make_unique<TilingBuildArenas>();
  for (unsigned solid = 0; solid < Solids::NUM_ENTRIES; ++solid) {
    HS_CONTEXT("solid", static_cast<int>(solid));
    const auto thin = arenas->build(solid, Indices::NARROW);
    const bool narrow = !thin.edge_view().narrow.cells.empty();
    const size_t thin_bytes = thin.bytes();
    const size_t bytes =
        std::max(thin_bytes, arenas->build(solid, Indices::COARSE).bytes());
    HS_EXPECT_EQ(bytes, size_t{PB::Source::SPHERE_TILING_EDGE_BYTES[solid]});
    HS_EXPECT_EQ(Store::admits(solid),
                 bytes + Store::ROUNDING_SLACK <= Store::BYTES);
    if (Store::admits(solid))
      HS_EXPECT_EQ(narrow, PB::Source::SphereTilingGeometry::narrow_indexed(
                               thin.edge_view().edges.size()));
    PB::Source::SphericalTilingSourceParams params;
    params.solid = static_cast<uint8_t>(solid);
    HS_EXPECT_EQ(PB::Source::valid(params), Store::admits(solid));
    params.output = static_cast<uint8_t>(PB::Source::TilingOutput::FACES);
    HS_EXPECT_FALSE(PB::Source::valid(params));
  }
  HS_EXPECT_FALSE(Store::admits(Solids::NUM_ENTRIES));
}

/** @brief The compact store admits every registry solid and keeps each in the
 *         first of the stored, derived and packed encodings that fits. */
inline void test_shader_chain_tiling_compact_store_admission() {
  using namespace PB::Source;
  using Store = SphereTilingCompactStore;
  auto arenas = std::make_unique<TilingBuildArenas>();
  const auto fits = [](size_t bytes) {
    return bytes + Store::ROUNDING_SLACK <= Store::BYTES;
  };
  for (unsigned solid = 0; solid < Solids::NUM_ENTRIES; ++solid) {
    HS_CONTEXT("solid", static_cast<int>(solid));
    const size_t derived = arenas->build_derived(solid).bytes();
    HS_EXPECT_EQ(derived, size_t{SPHERE_TILING_DERIVED_EDGE_BYTES[solid]});
    const size_t packed = arenas->build_derived(solid, true).bytes();
    HS_EXPECT_EQ(packed, size_t{SPHERE_TILING_PACKED_EDGE_BYTES[solid]});
    HS_EXPECT_LT(derived, size_t{SPHERE_TILING_EDGE_BYTES[solid]});
    HS_EXPECT_TRUE(Store::admits(solid));
    const EdgeEncoding first = fits(SPHERE_TILING_EDGE_BYTES[solid])
                                   ? EdgeEncoding::STORED
                               : fits(derived) ? EdgeEncoding::DERIVED
                                               : EdgeEncoding::PACKED;
    HS_EXPECT_TRUE(Store::encoding(solid) == first);
    CompactTilingSourceParams params;
    params.solid = static_cast<uint8_t>(solid);
    HS_EXPECT_TRUE(valid(params));
    params.output = static_cast<uint8_t>(TilingOutput::FACES);
    HS_EXPECT_FALSE(valid(params));
  }
  HS_EXPECT_FALSE(Store::admits(Solids::NUM_ENTRIES));
}

/** @brief Every registry solid builds in the compact store with engine
 *         scratch and draws edges at thin and wide show bands. */
inline void test_shader_chain_tiling_compact_store_builds_every_solid() {
  using namespace PB::Source;
  reset_globals();
  auto store = std::make_unique<SphereTilingCompactStore>();
  for (unsigned solid = 0; solid < Solids::NUM_ENTRIES; ++solid) {
    HS_CONTEXT("solid", static_cast<int>(solid));
    for (const auto &show : TILING_SHOW_BANDS) {
      HS_CONTEXT("thickness", static_cast<int>(show.thickness));
      SphericalTilingSourceParams params;
      params.solid = static_cast<uint8_t>(solid);
      params.line_thickness = show.thickness;
      params.line_softness = show.softness;
      store->refresh(params);
      store->refresh(params);
      HS_EXPECT_FALSE(store->refresh(params));
      HS_EXPECT_EQ(scratch_arena_a.get_offset(), size_t{0});
      HS_EXPECT_EQ(scratch_arena_b.get_offset(), size_t{0});
      HS_EXPECT_EQ(store->built_solid(), params.solid);
      const auto view = store->edges();
      HS_EXPECT_EQ(view.is_derived, SphereTilingCompactStore::encoding(solid) !=
                                        EdgeEncoding::STORED);
      const SphereTilingEdgeBand band(show.thickness, show.softness);
      int covered = 0;
      for (int i = 0; i < 4096; ++i) {
        const auto direction = math::fib_spiral(4096, 0.47f, i);
        const auto projection = math::project_cube_face(direction);
        covered += view.sample(direction, band, projection,
                               SphereTilingNarrowIndex::cell_for(projection))
                       .coverage > 0.0f;
      }
      HS_EXPECT_GT(covered, 0);
    }
  }
}

/** @brief Derived arc records, with plain or packed candidate IDs, keep every
 *         solid's vertices and coarse index and sample exactly as its stored
 *         coarse records do. */
inline void test_shader_chain_tiling_derived_records_match_stored() {
  using namespace PB::Source;
  using Indices = SphereTilingGeometry::Indices;
  auto stored_arenas = std::make_unique<TilingBuildArenas>();
  auto derived_arenas = std::make_unique<TilingBuildArenas>();
  auto packed_arenas = std::make_unique<TilingBuildArenas>();
  for (unsigned solid = 0; solid < Solids::NUM_ENTRIES; ++solid) {
    HS_CONTEXT("solid", static_cast<int>(solid));
    const auto stored =
        stored_arenas->build(solid, Indices::COARSE).edge_view();
    const auto derived = PB::Source::SphereTilingDerivedBuilder::view(
        derived_arenas->build_derived(solid));
    const auto packed = PB::Source::SphereTilingDerivedBuilder::view(
        packed_arenas->build_derived(solid, true));
    for (const auto *view : {&derived, &packed}) {
      HS_EXPECT_EQ(view->vertex_pairs.size(), stored.edges.size());
      for (size_t id = 0; id < stored.edges.size(); ++id) {
        HS_EXPECT_EQ(view->vertex_pairs[id] >> 16,
                     uint32_t{stored.edges[id].a});
        HS_EXPECT_EQ(view->vertex_pairs[id] & UINT16_MAX,
                     uint32_t{stored.edges[id].b});
      }
      HS_EXPECT_TRUE(std::ranges::equal(
          view->vertices, stored.vertices, [](const auto &a, const auto &b) {
            return a.x == b.x && a.y == b.y && a.z == b.z;
          }));
      HS_EXPECT_EQ(view->steps, stored.steps);
      const auto [offsets, ids] = derived_tiling_candidates(*view);
      HS_EXPECT_TRUE(std::ranges::equal(offsets, stored.offsets));
      HS_EXPECT_TRUE(std::ranges::equal(ids, stored.candidate_ids));
    }
    HS_EXPECT_TRUE(packed.candidate_ids.empty());
    for (const auto &show : TILING_SHOW_BANDS) {
      HS_CONTEXT("thickness", static_cast<int>(show.thickness));
      const SphereTilingEdgeBand band(show.thickness, show.softness);
      for (int i = 0; i < 2048; ++i) {
        const auto direction = math::fib_spiral(2048, 0.37f, i);
        const auto expected = stored.sample(direction, band);
        for (const auto *view : {&derived, &packed}) {
          const auto actual = view->sample(direction, band);
          HS_EXPECT_EQ(actual.coverage, expected.coverage);
          HS_EXPECT_EQ(actual.value, expected.value);
        }
      }
    }
  }
}

/** @brief Every admitted solid builds in the edge store with engine scratch,
 *         holding only the index its band reads, and draws edges at thin and
 *         wide show bands. */
inline void test_shader_chain_tiling_edge_store_builds_admitted() {
  using namespace PB::Source;
  reset_globals();
  auto store = std::make_unique<SphereTilingEdgeStore>();
  for (unsigned solid = 0; solid < Solids::NUM_ENTRIES; ++solid) {
    if (!SphereTilingEdgeStore::admits(solid))
      continue;
    HS_CONTEXT("solid", static_cast<int>(solid));
    for (const auto &show : TILING_SHOW_BANDS) {
      HS_CONTEXT("thickness", static_cast<int>(show.thickness));
      SphericalTilingSourceParams params;
      params.solid = static_cast<uint8_t>(solid);
      params.line_thickness = show.thickness;
      params.line_softness = show.softness;
      store->refresh(params);
      store->refresh(params);
      HS_EXPECT_FALSE(store->refresh(params));
      HS_EXPECT_LE(store->bytes(), size_t{SPHERE_TILING_EDGE_BYTES[solid]});
      HS_EXPECT_EQ(scratch_arena_a.get_offset(), size_t{0});
      HS_EXPECT_EQ(scratch_arena_b.get_offset(), size_t{0});
      HS_EXPECT_EQ(store->built_solid(), params.solid);
      const auto view = store->edges();
      const SphereTilingEdgeBand band(show.thickness, show.softness);
      const bool narrow =
          band.outer <= SphereTilingNarrowIndex::OUTER &&
          SphereTilingGeometry::narrow_indexed(view.edges.size());
      HS_EXPECT_EQ(view.narrow.cells.empty(), !narrow);
      HS_EXPECT_EQ(view.offsets.empty(), narrow);
      int covered = 0;
      for (int i = 0; i < 4096; ++i)
        covered +=
            view.sample(math::fib_spiral(4096, 0.47f, i), band).coverage > 0.0f;
      HS_EXPECT_GT(covered, 0);
    }
  }
}

/** @brief A solid without a narrow index keeps its geometry in both edge stores
 *         as its thickness crosses the thin-band limit. */
inline void test_shader_chain_tiling_thickness_crossing_keeps_geometry() {
  using namespace PB::Source;
  reset_globals();
  using EndpointStore = SphereTilingEndpointStore<SphereTilingEdgeStore::BYTES>;
  auto store = std::make_unique<SphereTilingEdgeStore>();
  auto endpoints = std::make_unique<EndpointStore>();
  int checked = 0;
  for (unsigned solid = 0; solid < Solids::NUM_ENTRIES; ++solid) {
    if (!SphereTilingEdgeStore::admits(solid))
      continue;
    SphericalTilingSourceParams thin;
    thin.solid = static_cast<uint8_t>(solid);
    thin.line_thickness = 1.0f;
    auto wide = thin;
    wide.line_thickness = 6.0f;
    HS_EXPECT_TRUE(SphereTilingEdgeStore::thin_band(thin));
    HS_EXPECT_FALSE(SphereTilingEdgeStore::thin_band(wide));
    store->refresh(thin);
    if (SphereTilingGeometry::narrow_indexed(store->edges().edges.size()))
      continue;
    HS_CONTEXT("solid", static_cast<int>(solid));
    ++checked;
    endpoints->refresh(thin);
    const unsigned builds = endpoints->builds;
    for (const auto &params : {wide, thin, thin, wide, wide, thin}) {
      HS_EXPECT_FALSE(store->refresh(params));
      HS_EXPECT_FALSE(endpoints->refresh(params));
    }
    HS_EXPECT_FALSE(endpoints->refresh(thin, thin));
    HS_EXPECT_FALSE(endpoints->refresh(wide));
    HS_EXPECT_EQ(endpoints->builds, builds);
    const SphereTilingEdgeBand band(wide.line_thickness, wide.line_softness);
    HS_EXPECT_FALSE(
        endpoints->edges_for(wide.solid, band).stored.edges.empty());
  }
  HS_EXPECT_GT(checked, 0);
}

/** @brief Indexed coverage and narrow-band arc positions match a full edge scan. */
inline void test_shader_chain_tiling_indices_match_exhaustive_scan() {
  using namespace PB::Source;
  using Indices = SphereTilingGeometry::Indices;
  auto arenas = std::make_unique<TilingBuildArenas>();
  const SphereTilingEdgeBand thin{2.8f, 1.4f};
  const SphereTilingEdgeBand wide{6.0f, 4.0f};
  for (unsigned solid = 0; solid < Solids::NUM_ENTRIES; ++solid) {
    HS_CONTEXT("solid", static_cast<int>(solid));
    const bool check_narrow = SphereTilingEdgeStore::admits(solid);
    const auto view =
        arenas->build(solid, check_narrow ? Indices::BOTH : Indices::COARSE)
            .edge_view();
    std::vector<uint16_t> all(view.edges.size());
    for (size_t id = 0; id < all.size(); ++id)
      all[id] = static_cast<uint16_t>(id);
    const std::vector<uint32_t> offsets = {
        0,
        static_cast<uint32_t>(all.size()),
        static_cast<uint32_t>(2 * all.size()),
        static_cast<uint32_t>(3 * all.size()),
        static_cast<uint32_t>(4 * all.size()),
        static_cast<uint32_t>(5 * all.size()),
        static_cast<uint32_t>(6 * all.size())};
    std::vector<uint16_t> ids;
    for (int face = 0; face < 6; ++face)
      ids.insert(ids.end(), all.begin(), all.end());
    const SphereTilingEdgeView exhaustive{view.vertices, view.edges, offsets,
                                          ids, 1};
    auto coarse = view;
    coarse.narrow = {};
    int matching_hits = 0;
    for (int i = 0; i < 4096; ++i) {
      const auto direction = math::fib_spiral(4096, 0.31f, i);
      HS_EXPECT_NEAR(coarse.sample(direction, wide).coverage,
                     exhaustive.sample(direction, wide).coverage, 1.0e-6f);
      if (!check_narrow)
        continue;
      const auto projection = math::project_cube_face(direction);
      const int cell = SphereTilingNarrowIndex::cell_for(projection);
      size_t actual_id = all.size(), expected_id = all.size();
      const auto actual = view.sample(direction, thin, projection, cell,
                                      [&](uint16_t id) { actual_id = id; });
      const auto expected =
          exhaustive.sample(direction, thin, projection, cell,
                            [&](uint16_t id) { expected_id = id; });
      HS_EXPECT_NEAR(actual.coverage, expected.coverage, 1.0e-4f);
      if (actual.coverage > 0 && expected.coverage > 0) {
        HS_EXPECT_LT(actual_id, all.size());
        HS_EXPECT_LT(expected_id, all.size());
        if (!view.narrow.cells.empty() &&
            (view.narrow.cells[cell] & SphereTilingNarrowIndex::LAST))
          HS_EXPECT_EQ(actual_id, expected_id);
        // Edges can tie at a vertex.
        if (actual_id == expected_id) {
          ++matching_hits;
          HS_EXPECT_NEAR(actual.value, expected.value, 1.0e-4f);
        }
      }
    }
    if (!view.narrow.cells.empty())
      HS_EXPECT_GT(matching_hits, 0);
  }
}

/** @brief Coarse and narrow tables of a view, rebuilt by scanning every edge
 *         for every cell. */
struct ExhaustiveTilingTables {
  std::vector<uint32_t> offsets{0}; ///< Coarse cell offsets.
  std::vector<uint16_t> ids;        ///< Coarse candidates.
  std::vector<uint16_t> cells;      ///< Narrow cells.
  std::vector<uint16_t> candidates; ///< Narrow multi-edge candidates.

  /** @brief Scans a view's edges.
   * @param view Built edge view supplying vertices, edges and resolutions. */
  explicit ExhaustiveTilingTables(
      const PB::Source::SphereTilingEdgeView &view) {
    using namespace PB::Source;
    using namespace PB::Source::tiling_edges_detail;
    const auto direction = Pattern::sphere_face_direction;
    const int steps = view.steps;
    const float step = 2.0f / steps;
    for (int cell = 0; cell < 6 * steps * steps; ++cell) {
      const int side = cell / (steps * steps);
      const float u = -1.0f + step * (cell % steps);
      const float v = -1.0f + step * ((cell / steps) % steps);
      const auto center = direction(side, u + 0.5f * step, v + 0.5f * step);
      float largest = 0.0f;
      for (float x : {u, u + step})
        for (float y : {v, v + step})
          largest = std::max(
              largest, math::distance_squared(center, direction(side, x, y)));
      const float radius = chord_angle(largest) + 1.0e-4f;
      float nearest = 4.0f;
      for (const auto &edge : view.edges)
        nearest =
            std::min(nearest, edge_chord_squared(edge, center, view.vertices));
      const float limit = chord_squared(
          std::min(math::PI_F, chord_angle(nearest) + 2.0f * radius));
      for (size_t id = 0; id < view.edges.size(); ++id)
        if (edge_chord_squared(view.edges[id], center, view.vertices) <= limit)
          ids.push_back(static_cast<uint16_t>(id));
      offsets.push_back(static_cast<uint32_t>(ids.size()));
    }
    if (view.narrow.cells.empty())
      return;
    constexpr int STEPS = SphereTilingNarrowIndex::STEPS;
    constexpr float STEP = 2.0f / STEPS;
    constexpr float PAD = 1.0e-4f;
    const float limit_sine = std::sin(SphereTilingNarrowIndex::OUTER + PAD);
    for (int face = 0; face < 6; ++face)
      for (int y = 0; y < STEPS; ++y)
        for (int x = 0; x < STEPS; ++x) {
          const float u = -1.0f + x * STEP;
          const float v = -1.0f + y * STEP;
          const auto center = direction(face, u + 0.5f * STEP, v + 0.5f * STEP);
          const math::Vector corners[] = {direction(face, u, v),
                                          direction(face, u + STEP, v),
                                          direction(face, u, v + STEP),
                                          direction(face, u + STEP, v + STEP)};
          float radius = 0.0f;
          for (const auto &corner : corners)
            radius = std::max(radius, math::distance_squared(center, corner));
          const float limit = chord_squared(
              chord_angle(radius) + SphereTilingNarrowIndex::OUTER + PAD);
          const size_t begin = candidates.size();
          for (size_t id = 0; id < view.edges.size(); ++id) {
            const auto &edge = view.edges[id];
            if (edge_chord_squared(edge, center, view.vertices) > limit)
              continue;
            bool front = true, back = true, interior = edge.inv_length > 0.0f;
            for (const auto &corner : corners) {
              const float sine = math::dot(edge.normal, corner);
              front &= sine > limit_sine;
              back &= sine < -limit_sine;
              interior &= math::dot(edge.from_a, corner) > PAD &&
                          math::dot(edge.from_b, corner) > PAD;
            }
            if (!front && !back)
              candidates.push_back(static_cast<uint16_t>(
                  id | (interior ? SphereTilingNarrowIndex::INTERIOR : 0)));
          }
          const size_t count = candidates.size() - begin;
          if (count == 0) {
            cells.push_back(0);
          } else if (count == 1) {
            cells.push_back(candidates.back() | SphereTilingNarrowIndex::LAST);
            candidates.pop_back();
          } else {
            cells.push_back(static_cast<uint16_t>(begin + 1));
            candidates.back() |= SphereTilingNarrowIndex::LAST;
          }
        }
  }
};

/** @brief Coarse and available narrow tables equal an exhaustive edge scan. */
inline void test_shader_chain_tiling_tables_match_exhaustive_scan() {
  using namespace PB::Source;
  using Indices = SphereTilingGeometry::Indices;
  auto arenas = std::make_unique<TilingBuildArenas>();
  for (unsigned solid = 0; solid < Solids::NUM_ENTRIES; ++solid) {
    HS_CONTEXT("solid", static_cast<int>(solid));
    const bool check_narrow = SphereTilingEdgeStore::admits(solid);
    const auto view =
        arenas->build(solid, check_narrow ? Indices::BOTH : Indices::COARSE)
            .edge_view();
    const ExhaustiveTilingTables expected(view);
    HS_EXPECT_TRUE(std::ranges::equal(view.offsets, expected.offsets));
    HS_EXPECT_TRUE(std::ranges::equal(view.candidate_ids, expected.ids));
    if (!check_narrow) {
      HS_EXPECT_TRUE(view.narrow.cells.empty());
      continue;
    }
    HS_EXPECT_TRUE(std::ranges::equal(view.narrow.cells, expected.cells));
    HS_EXPECT_TRUE(
        std::ranges::equal(view.narrow.candidates, expected.candidates));
    if (solid == static_cast<unsigned>(Solids::BaseMesh::OCTAHEDRON)) {
      // Fits the face's edge ranges but not a full row of IDs.
      constexpr size_t SPLIT_ROW_BYTES = 124;
      alignas(uint16_t) uint8_t storage[SPLIT_ROW_BYTES];
      Arena rows(storage, sizeof(storage));
      const auto split =
          SphereTilingGeometry::build(solid, arenas->block, arenas->scratch_a,
                                      rows, Indices::COARSE)
              .edge_view();
      HS_EXPECT_TRUE(std::ranges::equal(split.offsets, expected.offsets));
      HS_EXPECT_TRUE(std::ranges::equal(split.candidate_ids, expected.ids));
    }
    const auto wide = arenas->build(solid, Indices::COARSE).edge_view();
    HS_EXPECT_TRUE(std::ranges::equal(wide.offsets, expected.offsets));
    HS_EXPECT_TRUE(std::ranges::equal(wide.candidate_ids, expected.ids));
    HS_EXPECT_TRUE(wide.narrow.cells.empty());
    if (!expected.cells.empty()) {
      const auto thin = arenas->build(solid, Indices::NARROW).edge_view();
      HS_EXPECT_TRUE(thin.offsets.empty());
      HS_EXPECT_TRUE(std::ranges::equal(thin.narrow.cells, expected.cells));
      HS_EXPECT_TRUE(
          std::ranges::equal(thin.narrow.candidates, expected.candidates));
    }
  }
}

/** @brief Records each hit's registers on the source's fragment path.
 * The material returns the incoming value when @p keep is set and `v3`
 * otherwise.
 * @tparam Model Fragment-producing operator model.
 * @param input Sphere sample.
 * @param ctx Frame context.
 * @param params Source controls.
 * @param prepared Prepared source block.
 * @param keep Whether the material leaves the value unchanged.
 * @param hits Receives each visible layer's registers.
 * @param metrics Geometry attributes the source borrows, if any.
 * @return Source carrier after the material. */
template <typename Model>
PB::LayeredFieldSample
run_fragments(const PB::SphereSample &input, const In::FrameContext &ctx,
              const typename Model::Params &params,
              const typename Model::Prepared &prepared, bool keep,
              std::vector<Fragment> &hits, const void *metrics = nullptr) {
  struct Recorder {
    bool keep;
    std::vector<Fragment> *hits;
  };
  static thread_local Recorder recorder;
  recorder = {keep, &hits};
  struct Block {
    In::FragmentBinding binding;
    typename Model::Prepared prepared;
  };
  auto block = std::make_unique<Block>(
      Block{{[](float value, const Fragment &fragment, const uint8_t *) {
               recorder.hits->push_back(fragment);
               return recorder.keep ? value : fragment.v3;
             },
             nullptr, metrics},
            prepared});
  HS_EXPECT_EQ(reinterpret_cast<const uint8_t *>(&block->prepared) -
                   reinterpret_cast<const uint8_t *>(&block->binding),
               static_cast<std::ptrdiff_t>(sizeof(In::FragmentBinding)));
  PB::LayeredFieldSample out;
  Model::FRAGMENTS.run(&input, &out, ctx, &params,
                       reinterpret_cast<const uint8_t *>(&block->prepared));
  return out;
}

/** @brief The Lissajous stroke follows the forward path through both polar sweeps. */
inline void test_shader_chain_spherical_lissajous() {
  using Model = In::Op::SampleSphericalLissajous;
  Model::Params params;
  params.phase = 0.71f;
  const auto prepared = Model::prepare({}, params, {});
  for (int i = 0; i < 1024; ++i) {
    const float t = math::TWO_PI_F * i / 1024;
    const auto point = math::lissajous(12, 5, params.phase, t);
    const auto actual = Model::run({point, 0.375f}, {}, params, prepared);
    HS_EXPECT_NEAR(std::max(actual.coverage, actual.under_coverage()), 1.0f,
                   1e-5f);
    HS_EXPECT_EQ(actual.path_length, 0.375f);
    HS_EXPECT_EQ(actual.sphere, point);
  }

  const auto crossing = math::lissajous(12, 5, params.phase, math::PI_F / 24);
  std::vector<Fragment> hits;
  const auto paired =
      run_fragments<Model>({crossing, 0}, {}, params, prepared, true, hits);
  HS_EXPECT_TRUE(paired.has_underlay());
  HS_EXPECT_SIZE_OR_RETURN(hits, 2);
  HS_EXPECT_NEAR(hits[0].v0 + hits[1].v0, 1.0f, 1e-5f);
  HS_EXPECT_LT(hits[0].v0, 0.05f);
  HS_EXPECT_GT(hits[1].v0, 0.95f);
  HS_EXPECT_NEAR(paired.under_value(), hits[1].v0, 2e-5f);

  // On the first sweep the forward pass alternates over and under.
  for (int i = 0; i < 12; ++i) {
    const float t = (i + 0.5f) * math::PI_F / (12 * 5);
    const auto point = math::lissajous(12, 5, params.phase, t);
    hits.clear();
    const auto woven =
        run_fragments<Model>({point, 0}, {}, params, prepared, true, hits);
    HS_EXPECT_SIZE_OR_RETURN(hits, 2);
    HS_EXPECT_LT(hits[0].v0, 0.1f);
    HS_EXPECT_GT(hits[1].v0, 0.1f);
    HS_EXPECT_NEAR(woven.value, hits[i % 2].v0, 1e-5f);
    HS_EXPECT_NEAR(woven.under_value(), hits[1 - i % 2].v0, 2e-5f);
    HS_EXPECT_NEAR(woven.under_transmission(), 0, 2e-5f);
  }

  // Just outside the upper stroke a palette gap must release its shadow.
  const auto lower = math::lissajous(
      12, 5, params.phase, math::TWO_PI_F - math::PI_F / 24 + 0.0019f);
  const auto shadow = Model::run({lower, 0}, {}, params, prepared);
  HS_EXPECT_EQ(shadow.coverage, 0);
  HS_EXPECT_EQ(shadow.under_coverage(), 1);
  HS_EXPECT_LT(shadow.under_transmission(), 1);
  HS_EXPECT_EQ(PB::Color::crossing_transmission(shadow.coverage, 0,
                                                shadow.under_transmission()),
               1);
  params.weave = 0.5f;
  HS_EXPECT_NEAR(
      Model::run({crossing, 0}, {}, params, prepared).under_transmission(),
      0.5f, 2e-5f);
  params.weave = 0;
  const auto flat = Model::run({lower, 0}, {}, params, prepared);
  HS_EXPECT_EQ(flat.coverage, 1);
  HS_EXPECT_FALSE(flat.has_underlay());
  PB::Color::GeneratedPaletteState palette{};
  palette.mapping = PB::Color::PaletteMappingWeights::single(
      PB::Color::PaletteMapping::LINEAR);
  palette.palette = shared_resources().context().palettes[0];
  palette.mapping_frequency = 1;
  const auto crossing_color = [&](float weave) {
    params.weave = weave;
    const auto sample = Model::run({crossing, 0}, {}, params, prepared);
    HS_EXPECT_TRUE(sample.has_underlay());
    return PB::Color::apply_generated_palette(sample, palette).color.color;
  };
  const auto equal = crossing_color(0.0f);
  HS_EXPECT_LE(max_channel_gap(equal, crossing_color(1e-5f)), 2);
  params.weave = 1;

  // Even polar winding counts put crossings at whole latitude intervals.
  params.azimuth_turns = 6;
  params.polar_turns = 4;
  const auto even = Model::prepare({}, params, {});
  for (int i = 1; i <= 2; ++i) {
    const auto point = math::lissajous(3, 2, params.phase, i * math::PI_F / 6);
    hits.clear();
    const auto woven =
        run_fragments<Model>({point, 0}, {}, params, even, true, hits);
    HS_EXPECT_SIZE_OR_RETURN(hits, 2);
    HS_EXPECT_NEAR(woven.value, hits[i % 2].v0, 1e-5f);
    HS_EXPECT_NEAR(woven.under_transmission(), 0, 2e-5f);
  }

  params.azimuth_turns = 3;
  params.polar_turns = 3;
  params.phase = 0;
  const auto simple = Model::prepare({}, params, {});
  HS_EXPECT_EQ(Model::run({{0, 0, -1}, 0}, {}, params, simple).coverage, 0);
  hits.clear();
  run_fragments<Model>({{0, 0, 1}, 0}, {}, params, simple, true, hits);
  HS_EXPECT_SIZE_OR_RETURN(hits, 2);
  HS_EXPECT_NEAR(hits[0].v0, 0.25f, 1e-5f);
  HS_EXPECT_NEAR(hits[1].v0, 0.75f, 1e-5f);
  // Pole-to-equator arc of the reduced 1:1 curve.
  constexpr int INTERVALS = 32;
  constexpr double STEP = std::numbers::pi / (2 * INTERVALS);
  double arc = 0;
  for (int i = 0; i <= INTERVALS; ++i) {
    const double sine = std::sin(i * STEP);
    const double weight = i == 0 || i == INTERVALS ? 0.5 : 1.0;
    arc += weight * std::sqrt(1 + sine * sine);
  }
  HS_EXPECT_NEAR(hits[0].v1, arc * STEP, 1e-4f);
  params.line_thickness = 0;
  HS_EXPECT_EQ(
      Model::run({math::UP, 0}, {}, params, Model::prepare({}, params, {}))
          .coverage,
      0);
}

/** @brief Both arms of a filtered Lissajous crossing fade to zero with width. */
inline void test_shader_chain_lissajous_subsample_coverage() {
  using Model = In::Op::SampleSphericalLissajous;
  Model::Params params;
  params.azimuth_turns = 1;
  params.polar_turns = 1;
  In::FrameContext ctx;
  ctx.angular_sample_radius = 0.02f;
  float previous = 0;
  for (float width : {1e-7f, 0.001f, 0.005f, 0.01f, 0.02f}) {
    params.line_thickness = width;
    const auto sample = Model::run({math::Z_AXIS, 0}, ctx, params,
                                   Model::prepare(ctx, params, {}));
    HS_EXPECT_LE(sample.coverage, 2 * width / ctx.angular_sample_radius);
    HS_EXPECT_NEAR(sample.under_coverage(), sample.coverage, 1e-5f);
    HS_EXPECT_GT(sample.coverage, previous);
    previous = sample.coverage;
  }
  HS_EXPECT_EQ(previous, 1.0f);
}

/** @brief Wide strokes cover both poles even when the tangent points outward. */
inline void test_shader_chain_lissajous_polar_coverage() {
  using Model = In::Op::SampleSphericalLissajous;
  Model::Params params;
  params.azimuth_turns = 16;
  params.polar_turns = 1;
  params.line_thickness = 0.15f;
  const auto prepared = Model::prepare({}, params, {});
  for (float sign : {1.0f, -1.0f}) {
    const math::Vector point{0, sign * cosf(0.11f), -sign * sinf(0.11f)};
    float nearest = 2;
    constexpr int STEPS = 8192;
    for (int i = 0; i < STEPS; ++i) {
      const auto curve =
          math::lissajous(params.azimuth_turns, params.polar_turns,
                          params.phase, math::TWO_PI_F * i / STEPS);
      nearest = std::min(nearest, (point - curve).length());
    }
    const float expected =
        math::quintic_kernel((params.line_thickness - nearest) /
                             (params.line_thickness * params.line_softness));
    const auto actual = Model::run({point, 0}, {}, params, prepared);
    HS_EXPECT_GT(expected, 0.5f);
    HS_EXPECT_NEAR(actual.coverage, expected, 1e-5f);
    HS_EXPECT_NEAR(actual.value, sign > 0 ? 0.0f : 0.5f, 1e-5f);
  }
}

/** @brief Spherical fragments retain the field under a keeping material. */
inline void test_shader_chain_spherical_fragments() {
  In::FrameContext ctx;
  ctx.angular_sample_radius = 0.001f;
  std::vector<Fragment> hits;
  const void *metrics = nullptr;
  const auto check = [&]<typename Model>(
                         const typename Model::Params &params,
                         const typename Model::Prepared &prepared,
                         PB::FragmentConvention supplied, auto &&expect) {
    HS_EXPECT_EQ(Model::FRAGMENTS.supplied(&params), supplied);
    size_t lit = 0;
    for (int i = 0; i < 4096; ++i) {
      const PB::SphereSample input{math::fib_spiral(4096, .37f, i), .5f};
      const auto plain = Model::run(input, ctx, params, prepared);
      hits.clear();
      const auto kept = run_fragments<Model>(input, ctx, params, prepared, true,
                                             hits, metrics);
      HS_EXPECT_TRUE(layered_field_identical(kept, plain));
      for (const auto &hit : hits) {
        HS_EXPECT_TRUE(hit.v3 >= 0.0f && hit.v3 <= 1.0f);
        expect(plain, hit);
        ++lit;
      }
      hits.clear();
      const auto identity = run_fragments<Model>(input, ctx, params, prepared,
                                                 false, hits, metrics);
      if (!hits.empty() &&
          (identity.coverage > 0.0f || identity.has_underlay())) {
        bool named = false;
        for (const auto &hit : hits)
          named |= hit.v3 == identity.value;
        HS_EXPECT_TRUE(named);
      }
    }
    HS_EXPECT_GT(lit, 100u);
  };

  {
    using Model = In::Op::SampleSphericalTiling;
    using Output = PB::Source::TilingOutput;
    Model::Params params;
    params.solid = static_cast<uint8_t>(Solids::BaseMesh::CUBE);
    params.line_thickness = 6.0f;
    Model::State state;
    const auto prepared = Model::prepare({}, params, state);
    const float edges =
        static_cast<float>(prepared.geometry->edge_view().edges.size());
    HS_EXPECT_EQ(edges, 12.0f);
    check.template operator()<Model>(
        params, prepared, PB::FragmentConvention::CURVE,
        [&](const auto &plain, const Fragment &hit) {
          HS_EXPECT_EQ(hit.v0, plain.value);
          HS_EXPECT_NEAR(hit.v2 - std::floor(hit.v2), hit.v0, 1e-4f);
          HS_EXPECT_NEAR(hit.v3, std::floor(hit.v2) / (edges - 1), 1e-6f);
          HS_EXPECT_NEAR(hit.v1, hit.v0 * std::atan(std::sqrt(8.0f)), 1e-4f);
        });
    params.output = static_cast<uint8_t>(Output::FACES);
    std::array<float, 6> identity{};
    identity.fill(-1);
    check.template operator()<Model>(
        params, prepared, PB::FragmentConvention::REGION,
        [&](const auto &plain, const Fragment &hit) {
          HS_EXPECT_EQ(hit.v0, plain.value);
          const auto face = static_cast<size_t>(hit.v2);
          HS_EXPECT_EQ(hit.v2, static_cast<float>(face));
          HS_EXPECT_NEAR(hit.v3, hit.v2 / 5.0f, 1e-6f);
          if (face < identity.size())
            identity[face] = hit.v3;
        });
    for (size_t a = 0; a < identity.size(); ++a)
      for (size_t b = a + 1; b < identity.size(); ++b)
        HS_EXPECT_NE(identity[a], identity[b]);
  }
  {
    using Model = In::Op::SampleSphericalLissajous;
    Model::Params params;
    check.template operator()<Model>(
        params, Model::prepare({}, params, {}),
        PB::FragmentConvention::CLOSED_CURVE,
        [](const auto &, const Fragment &hit) {
          HS_EXPECT_TRUE(hit.v0 >= 0 && hit.v0 < 1);
          HS_EXPECT_NEAR(hit.v2, 10 * hit.v0, 1e-5f);
          HS_EXPECT_EQ(hit.v3, 0);
        });
  }
  {
    using Model = In::Op::SampleSphericalCells;
    Model::Params params;
    const auto prepared = Model::prepare({}, params, {});
    check.template operator()<Model>(
        params, prepared, PB::FragmentConvention::CURVE,
        [](const auto &, const Fragment &hit) {
          HS_EXPECT_TRUE(hit.v0 >= 0.0f && hit.v0 <= 1.0f);
          HS_EXPECT_NEAR(hit.v2 - std::floor(hit.v2), hit.v0, 1e-4f);
        });
    params.output = static_cast<uint8_t>(Pattern::SphereCellOutput::CELLS);
    check.template operator()<Model>(
        params, Model::prepare({}, params, {}), PB::FragmentConvention::REGION,
        [](const auto &plain, const Fragment &hit) {
          HS_EXPECT_NEAR(hit.v0, plain.value, 1e-6f);
        });
  }
  {
    using Model = In::Op::SampleSphericalTruchet;
    Model::Params params;
    params.weave = 0.5f;
    const auto prepared = Model::prepare({}, params, {});
    check.template operator()<Model>(
        params, prepared, PB::FragmentConvention::CURVE,
        [](const auto &, const Fragment &hit) {
          HS_EXPECT_TRUE(hit.v0 >= 0.0f && hit.v0 <= 1.0f);
          HS_EXPECT_NEAR(hit.v2 - std::floor(hit.v2), hit.v0, 1e-3f);
          HS_EXPECT_GT(hit.v1, 0.0f - 1e-6f);
        });
    params.output = static_cast<uint8_t>(Pattern::SphereTruchetOutput::REGIONS);
    check.template operator()<Model>(
        params, Model::prepare({}, params, {}), PB::FragmentConvention::REGION,
        [](const auto &plain, const Fragment &hit) {
          if (plain.value != 0.5f)
            HS_EXPECT_EQ(hit.v3, plain.value > 0.5f ? 1.0f : 0.0f);
          HS_EXPECT_EQ(hit.v2, hit.v3);
        });
  }
  {
    using Model = In::Op::SampleSphericalKnotwork;
    Model::Params params;
    params.solid = static_cast<uint8_t>(Pattern::KnotworkSolid::DODECAHEDRON);
    HS_EXPECT_EQ(Model::FRAGMENTS.supplied(&params),
                 PB::FragmentConvention::CLOSED_CURVE);
    params.output = static_cast<uint8_t>(Pattern::KnotworkOutput::CELL_GLOW);
    auto state = std::make_unique<Model::State>();
    const auto prepared = Model::prepare({}, params, *state);
    auto slots = std::make_unique<Pattern::SphereKnotwork::MetricSlots<1>>();
    metrics = &slots->prepare(prepared);
    std::array<float, 12> identity{};
    identity.fill(-1);
    check.template operator()<Model>(
        params, prepared, PB::FragmentConvention::REGION,
        [&](const auto &plain, const Fragment &hit) {
          HS_EXPECT_EQ(hit.v0, plain.value);
          HS_EXPECT_TRUE(hit.v1 >= 0.0f && (hit.v0 <= 0.0f || hit.v1 > 0.0f));
          const auto face = static_cast<size_t>(hit.v2);
          HS_EXPECT_EQ(hit.v2, static_cast<float>(face));
          HS_EXPECT_NEAR(hit.v3, hit.v2 / 11.0f, 1e-6f);
          if (face < identity.size())
            identity[face] = hit.v3;
        });
    metrics = nullptr;
    for (size_t a = 0; a < identity.size(); ++a)
      for (size_t b = a + 1; b < identity.size(); ++b)
        HS_EXPECT_NE(identity[a], identity[b]);
  }
}

/** @brief Samples the equator of a cube face.
 * @param depth Degrees inward from the edge.
 * @return Sphere sample at the requested depth. */
inline PB::SphereSample face_point(float depth) {
  constexpr float DEG = math::PI_F / 180.0f;
  const float angle = (45.0f - depth) * DEG;
  return {{std::cos(angle), std::sin(angle), 0.0f}, 0.25f};
}

/** @brief Cube edge position and opacity follow the stroke profile. */
inline void test_shader_chain_spherical_tiling_edges() {
  using Model = In::Op::SampleSphericalTiling;
  constexpr float DEG = math::PI_F / 180.0f;
  const In::FrameContext context;
  Model::Params params;
  params.solid = static_cast<uint8_t>(Solids::BaseMesh::CUBE);
  params.line_thickness = 2.0f;
  params.line_softness = 2.0f;
  Model::State state;
  const auto prepared = Model::prepare(context, params, state);
  const auto seam = face_point(0.0f);
  const auto edge_field = Model::run(seam, context, params, prepared);
  HS_EXPECT_NEAR(edge_field.value, 0.5f, 2.0e-6f);
  HS_EXPECT_EQ(edge_field.coverage, 1.0f);
  HS_EXPECT_EQ(edge_field.path_length, seam.path_length);
  const float half_arc = std::atan(std::sqrt(0.5f));
  for (float position : {0.25f, 0.75f}) {
    const float arc = (2.0f * position - 1.0f) * half_arc;
    const auto quarter =
        std::cos(arc) * seam.dir + std::sin(arc) * math::Z_AXIS;
    const auto inside = Model::run({quarter, 0.0f}, context, params, prepared);
    HS_EXPECT_NEAR(inside.value, position, 2.0e-6f);
    // Softness fades alpha inward within the half-width without widening it.
    for (float softness : {0.5f, 1.0f, 2.0f, 6.0f}) {
      HS_CONTEXT("softness_x2", static_cast<int>(2.0f * softness));
      auto soft = params;
      soft.line_softness = softness;
      const auto soft_prepared = Model::prepare(context, soft, state);
      const auto at = [&](float side, float degrees) {
        const auto across = math::Vector(side, -side, 0.0f).normalized();
        const auto point = std::cos(degrees * DEG) * quarter +
                           std::sin(degrees * DEG) * across;
        return Model::run({point, 0.0f}, context, soft, soft_prepared);
      };
      const float inner_deg = std::max(0.0f, 1.0f - 0.5f * softness);
      const float mid_deg = 0.5f * (inner_deg + 1.0f);
      for (float side : {-1.0f, 1.0f}) {
        const auto fringe = at(side, mid_deg);
        HS_EXPECT_NEAR(fringe.value, position, 2.0e-6f);
        HS_EXPECT_NEAR(fringe.coverage, 0.5f, 2.0e-5f);
        HS_EXPECT_EQ(at(side, 1.01f).coverage, 0.0f);
        if (inner_deg > 0.02f)
          HS_EXPECT_EQ(at(side, inner_deg - 0.01f).coverage, 1.0f);
      }
    }
  }
  HS_EXPECT_EQ(Model::run(face_point(4.0f), context, params, prepared).coverage,
               0.0f);
}

/** @brief Cube face depth and opacity follow width and softness through zero width. */
inline void test_shader_chain_spherical_tiling_faces() {
  using Model = In::Op::SampleSphericalTiling;
  using Geometry = PB::Source::SphereTilingGeometry;
  using Output = PB::Source::TilingOutput;
  constexpr float DEG = math::PI_F / 180.0f;
  In::FrameContext context;
  constexpr float RADIUS_DEG = 0.125f;
  context.angular_sample_radius = RADIUS_DEG * DEG;
  Model::Params params;
  params.solid = static_cast<uint8_t>(Solids::BaseMesh::CUBE);
  params.line_thickness = 2.0f;
  params.line_softness = 2.0f;
  Model::State state;
  const auto prepared = Model::prepare({}, params, state);
  const auto seam = face_point(0.0f);
  const auto center = face_point(45.0f);
  params.output = static_cast<uint8_t>(Output::FACES);
  params.line_softness = 20.0f / 44.0f;
  const auto faces = Model::prepare({}, params, state);
  HS_EXPECT_TRUE(faces.geometry == prepared.geometry);
  const auto cutout = Model::run(seam, {}, params, faces);
  HS_EXPECT_EQ(cutout.value, 0.0f);
  HS_EXPECT_NEAR(cutout.coverage, 0.0f, 2.0e-6f);
  const auto fringe = Model::run(face_point(2.0f), {}, params, faces);
  HS_EXPECT_NEAR(fringe.value, 1.0f / 44.0f, 2.0e-6f);
  HS_EXPECT_NEAR(fringe.coverage, 0.5f, 2.0e-6f);
  HS_EXPECT_NEAR(Model::run(face_point(1.5f), {}, params, faces).coverage,
                 0.25f, 5.0e-6f);
  HS_EXPECT_NEAR(Model::run(face_point(2.5f), {}, params, faces).coverage,
                 0.75f, 5.0e-6f);
  const auto middle = Model::run(face_point(23.0f), {}, params, faces);
  HS_EXPECT_NEAR(middle.value, 0.5f, 2.0e-6f);
  HS_EXPECT_EQ(middle.coverage, 1.0f);
  const auto face_center = Model::run(center, {}, params, faces);
  HS_EXPECT_NEAR(face_center.value, 1.0f, 2.0e-6f);
  HS_EXPECT_EQ(face_center.coverage, 1.0f);

  params.line_thickness = 0.0f;
  params.line_softness = 5.0f / 45.0f;
  const auto zero_width = Model::prepare({}, params, state);
  const auto seam_field = Model::run(seam, context, params, zero_width);
  HS_EXPECT_NEAR(seam_field.value, 0.0f, 2.0e-6f);
  HS_EXPECT_NEAR(seam_field.coverage, 0.125f, 2.0e-6f);
  const auto zero_width_middle =
      Model::run(face_point(22.5f), context, params, zero_width);
  HS_EXPECT_NEAR(zero_width_middle.value, 0.5f, 2.0e-6f);
  HS_EXPECT_EQ(zero_width_middle.coverage, 1.0f);

  const auto zero_width_fringe =
      Model::run(face_point(0.25f), context, params, zero_width);
  HS_EXPECT_NEAR(zero_width_fringe.coverage, 0.5f, 1.0e-5f);
  params.line_softness = 10.0f / 45.0f;
  const auto softer_zero = Model::prepare({}, params, state);
  HS_EXPECT_NEAR(Model::run(seam, context, params, softer_zero).coverage,
                 0.0625f, 2.0e-6f);

  constexpr float HALF_WIDTH_DEG = 0.001f;
  constexpr float FADE_DEG = 0.5f;
  params.line_thickness = 2 * HALF_WIDTH_DEG;
  params.line_softness =
      Model::Params::MAX_SOFTNESS * FADE_DEG / (45.0f - HALF_WIDTH_DEG);
  const auto near_zero = Model::prepare({}, params, state);
  constexpr float EXPOSED_DEG = RADIUS_DEG - HALF_WIDTH_DEG;
  constexpr float SEAM_COVERAGE =
      EXPOSED_DEG * EXPOSED_DEG / (2 * RADIUS_DEG * FADE_DEG);
  HS_EXPECT_NEAR(Model::run(seam, context, params, near_zero).coverage,
                 SEAM_COVERAGE, 2.0e-6f);

  params.line_thickness = 0.5f;
  params.line_softness = 20.0f / 44.75f;
  const auto thin = Model::prepare({}, params, state);
  const auto inside_edge = face_point(0.0625f);
  const auto within_fringe = face_point(1.25f);
  HS_EXPECT_EQ(Model::run(inside_edge, context, params, thin).coverage, 0.0f);
  const auto thin_fringe = Model::run(within_fringe, context, params, thin);
  HS_EXPECT_NEAR(thin_fringe.coverage, 0.5f, 5.0e-6f);
  const auto farther_in = face_point(3.25f);
  HS_EXPECT_EQ(Model::run(farther_in, context, params, thin).coverage, 1.0f);
  params.line_softness = 40.0f / 44.75f;
  const auto softer = Model::prepare({}, params, state);
  HS_EXPECT_EQ(Model::run(inside_edge, context, params, softer).coverage, 0.0f);
  const auto softer_fringe = Model::run(within_fringe, context, params, softer);
  HS_EXPECT_NEAR(softer_fringe.coverage, 0.25f, 5.0e-6f);
  HS_EXPECT_EQ(softer_fringe.value, thin_fringe.value);
  HS_EXPECT_NEAR(Model::run(farther_in, context, params, softer).coverage,
                 0.75f, 5.0e-6f);
  HS_EXPECT_EQ(Model::run(face_point(5.25f), context, params, softer).coverage,
               1.0f);
  const auto &geometry = *prepared.geometry;
  const uint16_t front = geometry.face_at(math::X_AXIS);
  HS_EXPECT_TRUE(front != Geometry::NO_FACE);
  HS_EXPECT_TRUE(geometry.face_at(math::Y_AXIS) != front);
}

/** @brief Every registered solid assigns a covered face to each sample. */
inline void test_shader_chain_spherical_tiling_registry() {
  using Model = In::Op::SampleSphericalTiling;
  using Geometry = PB::Source::SphereTilingGeometry;
  constexpr float DEG = math::PI_F / 180.0f;
  In::FrameContext context;
  context.angular_sample_radius = 0.125f * DEG;
  Model::Params params;
  params.output = static_cast<uint8_t>(PB::Source::TilingOutput::FACES);
  params.line_thickness = 0.0f;
  params.line_softness = 40.0f / 44.75f;
  Model::State state;
  for (uint8_t solid = 0; solid < Solids::NUM_ENTRIES; ++solid) {
    HS_CONTEXT("solid", static_cast<int>(solid));
    params.solid = solid;
    const auto tiled = Model::prepare({}, params, state);
    for (int sample = 0; sample < 192; ++sample) {
      HS_CONTEXT("sample", sample);
      const auto direction = math::fib_spiral(192, 0.5f, sample);
      const uint16_t owner = tiled.geometry->face_at(direction);
      HS_EXPECT_TRUE(owner != Geometry::NO_FACE);
      const auto field = Model::run({direction, 0.0f}, context, params, tiled);
      HS_EXPECT_TRUE(field.value >= 0.0f && field.value <= 1.0f);
      HS_EXPECT_TRUE(field.coverage > 0.0f && field.coverage <= 1.0f);
    }
  }
}

/** @brief Adjacent square and triangle faces agree at the shared seam. */
inline void test_shader_chain_spherical_tiling_mixed_seams() {
  using Model = In::Op::SampleSphericalTiling;
  constexpr float DEG = math::PI_F / 180.0f;
  In::FrameContext context;
  context.angular_sample_radius = 0.125f * DEG;
  Model::State state;
  Model::Params params;
  params.output = static_cast<uint8_t>(PB::Source::TilingOutput::FACES);
  params.solid = static_cast<uint8_t>(Solids::BaseMesh::CUBOCTAHEDRON);
  const auto square_center = math::X_AXIS;
  const auto triangle_center = math::Vector{1.0f, 1.0f, 1.0f}.normalized();
  const auto shared_seam = math::Vector{2.0f, 1.0f, 1.0f}.normalized();
  const float square_depth = std::atan(std::sqrt(0.5f));
  const float triangle_depth = std::acos(4.0f / std::sqrt(18.0f));
  const auto from_seam = [&](const math::Vector &center, float depth) {
    const auto tangent =
        (center - math::dot(center, shared_seam) * shared_seam).normalized();
    return PB::SphereSample{
        std::cos(depth) * shared_seam + std::sin(depth) * tangent, 0.0f};
  };
  for (float thickness : {0.0f, 2.0f}) {
    params.line_thickness = thickness;
    params.line_softness = 2.0f;
    const auto mixed = Model::prepare({}, params, state);
    const float half_width = 0.5f * thickness * DEG;
    const auto square = from_seam(
        square_center, half_width + 0.1f * (square_depth - half_width));
    const auto triangle = from_seam(
        triangle_center, half_width + 0.1f * (triangle_depth - half_width));
    HS_EXPECT_NEAR(Model::run(square, {}, params, mixed).coverage, 0.5f,
                   2.0e-5f);
    HS_EXPECT_NEAR(Model::run(triangle, {}, params, mixed).coverage, 0.5f,
                   2.0e-5f);
    HS_EXPECT_EQ(
        Model::run({triangle_center, 0.0f}, context, params, mixed).coverage,
        1.0f);

    params.line_softness = 10.0f;
    const auto full = Model::prepare({}, params, state);
    for (float fraction : {0.25f, 0.75f, 1.0f}) {
      const auto square_sample = from_seam(
          square_center, half_width + fraction * (square_depth - half_width));
      const auto triangle_sample =
          from_seam(triangle_center,
                    half_width + fraction * (triangle_depth - half_width));
      HS_EXPECT_NEAR(Model::run(square_sample, {}, params, full).coverage,
                     fraction, 2.0e-5f);
      HS_EXPECT_NEAR(Model::run(triangle_sample, {}, params, full).coverage,
                     fraction, 2.0e-5f);
    }
  }

  params.line_thickness = 0.0f;
  params.line_softness = 2.0f;
  context.angular_sample_radius = DEG;
  const auto mixed = Model::prepare({}, params, state);
  const auto square = from_seam(square_center, 0.0005f * DEG);
  const auto triangle = from_seam(triangle_center, 0.0005f * DEG);
  HS_EXPECT_NE(mixed.geometry->face_at(square.dir),
               mixed.geometry->face_at(triangle.dir));
  const float square_coverage =
      Model::run(square, context, params, mixed).coverage;
  const float triangle_coverage =
      Model::run(triangle, context, params, mixed).coverage;
  HS_EXPECT_TRUE(square_coverage > 0.0f && square_coverage < 1.0f);
  HS_EXPECT_NEAR(square_coverage, triangle_coverage, 1.0e-4f);
}

/** @brief A spherical tiling preview blends coverage and the palette position. */
inline void test_shader_chain_spherical_tiling_morph() {
  using WB = ShaderChainWhiteBox;
  using Model = In::Op::SampleSphericalTiling;
  using Seed = Solids::BaseMesh;
  reset_globals();
  auto effect = std::make_unique<WB::FX>();
  effect->init();
  const In::ChainEntryRequest chain[] = {
      {"source", Model::ID},
      {"colorize", In::Op::ColorizeGeneratedPaletteV4::ID},
  };
  if (!expect_compiled(effect->set_chain(chain)))
    return;
  auto &program = WB::program(*effect);
  Model::Params from, to;
  from.solid = static_cast<uint8_t>(Seed::CUBE);
  to.solid = static_cast<uint8_t>(Seed::OCTAHEDRON);
  from.line_thickness = 10.0f;
  from.line_softness = 6.0f;
  to.line_thickness = 10.0f;
  to.line_softness = 8.0f;
  const ShaderChainParameterWrite from_writes[] = {
      {"source.solid", static_cast<float>(from.solid)},
      {"source.line-thickness", from.line_thickness},
      {"source.line-softness", from.line_softness},
  };
  const ShaderChainParameterWrite to_writes[] = {
      {"source.solid", static_cast<float>(to.solid)},
      {"source.line-thickness", to.line_thickness},
      {"source.line-softness", to.line_softness},
  };
  const std::span<const ShaderChainParameterWrite> a = from_writes;
  const std::span<const ShaderChainParameterWrite> b = to_writes;
  Model::State state;
  const auto ctx = WB::frame_context(*effect);
  const auto prepared_a = Model::prepare(ctx, from, state);
  const auto prepared_b = Model::prepare(ctx, to, state);
  HS_EXPECT_NE(prepared_a.geometry, prepared_b.geometry);
  HS_EXPECT_EQ(Model::prepare(ctx, from, state).geometry, prepared_a.geometry);
  const math::Vector views[] = {
      math::Vector(0.92f, 1.08f, -0.10f).normalized(),
      math::Vector(1.0f, 1.0f, .5f).normalized(),
      math::Vector(1.0f, .5f, 0.0f).normalized(),
      math::Vector(1.0f, .5f, .5f).normalized(),
  };
  for (bool reverse : {false, true}) {
    bool overlapping = false;
    bool exclusive = false;
    for (uint16_t frame : {0, 1, 4}) {
      const ShaderChainSourceMorphWrite morph{"source",
                                              reverse ? b : a,
                                              reverse ? a : b,
                                              {.evaluation = frame,
                                               .duration = 4,
                                               .easing = math::ease_in_out_sin,
                                               .snap = true}};
      const auto result =
          effect->update_parameters({}, ShaderChainPreview{.morph = &morph});
      HS_EXPECT_EQ(result, ParamSetResult::APPLIED);
      if (result != ParamSetResult::APPLIED)
        return;
      program.prepare(ctx);
      const float mix = math::ease_in_out_sin(static_cast<float>(frame) / 4.0f);
      for (const auto &view : views) {
        const PB::SphereSample point{view, 0.0f};
        const auto first = Model::run(point, ctx, from, prepared_a);
        const auto second = Model::run(point, ctx, to, prepared_b);
        const auto outgoing = reverse ? second : first;
        const auto incoming = reverse ? first : second;
        auto field = frame == 4 ? incoming : outgoing;
        if (frame == 1) {
          overlapping |= first.coverage > 0.0f && second.coverage > 0.0f &&
                         std::abs(first.value - second.value) > 0.1f;
          exclusive |= (first.coverage > 0.0f) != (second.coverage > 0.0f);
          const float old_alpha = (1.0f - mix) * outgoing.coverage;
          const float new_alpha = mix * incoming.coverage;
          field.coverage = old_alpha + new_alpha;
          field.value =
              field.coverage > 0.0f
                  ? (old_alpha * outgoing.value + new_alpha * incoming.value) /
                        field.coverage
                  : 0.0f;
        }
        const auto expected = run_entry<Color4>(program, ctx, 1, field);
        const auto actual = program.evaluate(view, ctx);
        HS_EXPECT_EQ(actual.color, expected.color);
        HS_EXPECT_NEAR(actual.alpha, expected.alpha, 1e-6f);
      }
    }
    HS_EXPECT_TRUE(overlapping);
    HS_EXPECT_TRUE(exclusive);
  }
}

/** @brief Restoring the retired tiling output option 2 selects Faces, and no
 *         other out-of-range output value is admitted. */
inline void test_shader_chain_spherical_tiling_legacy_output_restore() {
  using WB = ShaderChainWhiteBox;
  using Model = In::Op::SampleSphericalTiling;
  using Output = PB::Source::TilingOutput;
  constexpr float RETIRED_OUTPUT =
      static_cast<float>(PB::Source::RETIRED_TILING_OUTPUT);
  reset_globals();
  auto effect = std::make_unique<WB::FX>();
  effect->init();
  const In::ChainEntryRequest chain[] = {
      {"source", Model::ID},
      {"colorize", In::Op::ColorizeGeneratedPaletteV4::ID},
  };
  if (!expect_compiled(effect->set_chain(chain)))
    return;
  auto &program = WB::program(*effect);
  const auto output = [&] {
    return param_as<Model::Params>(program, 0).output;
  };
  HS_EXPECT_EQ(output(), static_cast<uint8_t>(Output::EDGES));
  const ChainSnapshot saved = effect->snapshot();
  const auto with_output = [&](float value) {
    ChainSnapshot snapshot = saved;
    bool found = false;
    for (auto &parameter : snapshot.parameters)
      if (parameter.name == "source.output") {
        parameter.value = value;
        found = true;
      }
    HS_EXPECT_TRUE(found);
    return snapshot;
  };
  HS_EXPECT_EQ(effect->restore_snapshot(with_output(RETIRED_OUTPUT)),
               ChainSnapshotRestoreResult::APPLIED);
  HS_EXPECT_EQ(output(), static_cast<uint8_t>(Output::FACES));
  HS_EXPECT_EQ(effect->restore_snapshot(with_output(RETIRED_OUTPUT + 1.0f)),
               ChainSnapshotRestoreResult::INVALID_VALUE);
}

/** @brief Restoring drops the retired Material parameter of the spherical
 *         ribbon sources and refuses it on any other source. */
inline void test_shader_chain_spherical_ribbon_legacy_material_restore() {
  using WB = ShaderChainWhiteBox;
  using Result = ChainSnapshotRestoreResult;
  const auto restore = [](const char *source, const char *parameter) {
    HS_CONTEXT(source);
    reset_globals();
    auto effect = std::make_unique<WB::FX>();
    effect->init();
    const In::ChainEntryRequest chain[] = {
        {"source", source},
        {"colorize", In::Op::ColorizeGeneratedPaletteV4::ID},
    };
    if (!expect_compiled(effect->set_chain(chain)))
      return Result::INVALID_CHAIN;
    ChainSnapshot snapshot = effect->snapshot();
    const size_t current = snapshot.parameters.size();
    snapshot.parameters.push_back({parameter, 1.0f});
    const Result result = effect->restore_snapshot(snapshot);
    HS_EXPECT_EQ(effect->snapshot().parameters.size(), current);
    return result;
  };
  for (const char *ribbon : {In::Op::SampleSphericalKnotwork::ID,
                             In::Op::SampleSphericalTruchet::ID}) {
    HS_EXPECT_EQ(restore(ribbon, "source.material"), Result::APPLIED);
    HS_EXPECT_EQ(restore(ribbon, "other.material"), Result::INVALID_VALUE);
    HS_EXPECT_EQ(restore(ribbon, "source.unknown"), Result::INVALID_VALUE);
  }
  HS_EXPECT_EQ(restore(In::Op::SampleSphericalCells::ID, "source.material"),
               Result::INVALID_VALUE);
}

/** @brief A spherical source reaches cutout and palette without a projection. */
inline void test_shader_chain_spherical_source_pipeline() {
  auto fixture = std::make_unique<ProgramFixture>();
  auto &program = fixture->program;
  const In::ChainEntryRequest CHAIN[] = {
      {"source", In::Op::SampleSphericalCells::ID},
      {"cutout", In::Op::CoverageValueCutout::ID},
      {"colorize", In::Op::ColorizeGeneratedPaletteV4::ID}};
  if (!expect_compiled(program.compile(CHAIN)))
    return;
  auto &params = param_as<In::Op::SampleSphericalCells::Params>(program, 0);
  params.layout = static_cast<uint8_t>(Pattern::SphereCellLayout::OCTAHEDRON);
  params.output = static_cast<uint8_t>(Pattern::SphereCellOutput::CELLS);
  auto &cutout = param_as<In::Op::ValueCutoutChainParams>(program, 1);
  cutout.cutout_threshold = 0.75f;
  cutout.cutout_softness = 0.0f;
  const auto ctx = shared_resources().context();
  program.prepare(ctx);
  const PB::SphereSample CENTER{math::X_AXIS, 0.25f};
  const PB::SphereSample edge{math::Vector(1, 1, 0).normalized(), 0.25f};
  const auto center_field = run_entry<PB::FieldSample>(program, ctx, 0, CENTER);
  const auto edge_field = run_entry<PB::FieldSample>(program, ctx, 0, edge);
  HS_EXPECT_NEAR(center_field.value, 1.0f, 1.0e-6f);
  HS_EXPECT_TRUE(edge_field.value < 0.75f);
  const auto visible =
      run_entry<PB::FieldSample>(program, ctx, 1, center_field);
  const auto hidden = run_entry<PB::FieldSample>(program, ctx, 1, edge_field);
  HS_EXPECT_EQ(visible.coverage, 1.0f);
  HS_EXPECT_EQ(hidden.coverage, 0.0f);
  HS_EXPECT_EQ(hidden.path_length, 0.25f);
  HS_EXPECT_EQ(hidden.sphere.x, edge.dir.x);
  HS_EXPECT_EQ(hidden.sphere.y, edge.dir.y);
  const auto color = program.evaluate(CENTER.dir, ctx);
  const auto cut = program.evaluate(edge.dir, ctx);
  HS_EXPECT_EQ(color.alpha, 1.0f);
  HS_EXPECT_EQ(cut.alpha, 0.0f);
  HS_EXPECT_TRUE(carrier_live(color));
}

/** @brief Spherical noise keeps its instance clock through edits and restore. */
inline void test_shader_chain_spherical_noise_lifecycle() {
  auto fixture = std::make_unique<ProgramFixture>();
  auto &program = fixture->program;
  using Model = In::Op::SampleSphericalNoise;
  const In::ChainEntryRequest CHAIN[] = {
      {"source", Model::ID},
      {"colorize", In::Op::ColorizeGeneratedPaletteV4::ID}};
  if (!expect_compiled(program.compile(CHAIN)))
    return;
  param_as<Model::Params>(program, 0).noise_time_rate = 1.0f / 128.0f;
  for (int frame = 0; frame < 3; ++frame)
    program.advance();
  HS_EXPECT_EQ(state_as<Model::State>(program, 0).phase, 3.0f / 128.0f);
  const auto ctx = shared_resources().context();
  program.prepare(ctx);
  SweepColors before;
  snapshot_render(program, ctx, before);
  const auto &runtime = program.ops()[0].op->runtime;
  const auto saved = runtime.capture_state(program.state_block(0));
  program.advance();
  HS_EXPECT_EQ(state_as<Model::State>(program, 0).phase, 4.0f / 128.0f);
  HS_EXPECT_TRUE(runtime.restore_state(program.state_block(0), saved));
  HS_EXPECT_EQ(state_as<Model::State>(program, 0).phase, 3.0f / 128.0f);
  program.prepare(ctx);
  SweepColors restored;
  snapshot_render(program, ctx, restored);
  expect_sweep_identical(restored, before);
  const auto seed = state_as<Model::State>(program, 0).noise_seed;
  const In::ChainEntryRequest EDITED[] = {
      {"camera", "sphere.rotate.v2"},
      {"source", Model::ID},
      {"colorize", In::Op::ColorizeGeneratedPaletteV4::ID}};
  if (!expect_compiled(program.compile(EDITED)))
    return;
  HS_EXPECT_EQ(state_as<Model::State>(program, 1).phase, 3.0f / 128.0f);
  HS_EXPECT_EQ(state_as<Model::State>(program, 1).noise_seed, seed);
  const In::ChainEntryRequest RENAMED[] = {
      {"other", Model::ID},
      {"colorize", In::Op::ColorizeGeneratedPaletteV4::ID}};
  if (!expect_compiled(program.compile(RENAMED)))
    return;
  HS_EXPECT_EQ(state_as<Model::State>(program, 0).phase, 0.0f);
  HS_EXPECT_TRUE(state_as<Model::State>(program, 0).noise_seed != seed);
}

/** @brief Equiangular cube grid is exact at edges and continuous under D4 fold. */
inline void test_shader_chain_equiangular_cube_grid() {
  HS_EXPECT_NEAR(math::equiangular_cube_coord(-1.0f), -1.0f, 1.0e-6f);
  HS_EXPECT_NEAR(math::equiangular_cube_coord(0.0f), 0.0f, 1.0e-6f);
  HS_EXPECT_NEAR(math::equiangular_cube_coord(1.0f), 1.0f, 1.0e-6f);
  float previous = -2.0f;
  for (int i = -40; i <= 40; ++i) {
    const float t = static_cast<float>(i) / 40.0f;
    const float approx = math::equiangular_cube_coord(t);
    const float exact = (4.0f / math::PI_F) * atanf(t);
    HS_EXPECT_TRUE(approx > previous);
    HS_EXPECT_NEAR(approx, exact, 0.005f);
    previous = approx;
  }
  const float eps = 1.0e-4f;
  const float samples[] = {-0.7f, -0.25f, 0.0f, 0.35f, 0.8f};
  for_each_cube_edge_straddle(eps, samples, [](const auto &a, const auto &b) {
    const auto fa = math::project_equiangular_cube_face(a);
    const auto fb = math::project_equiangular_cube_face(b);
    HS_EXPECT_TRUE(fa.face != fb.face);
    const auto da = math::fold_unit_square_d4(fa.u, fa.v);
    const auto db = math::fold_unit_square_d4(fb.u, fb.v);
    HS_EXPECT_NEAR(da.u, db.u, 2.0e-3f);
    HS_EXPECT_NEAR(da.v, db.v, 2.0e-3f);
  });
}

/** @brief Seeded Truchet ribbons for spherical sampling.
 * @return Ribbon parameters on a four-cell grid. */
inline In::Op::SampleSphericalTruchet::Params truchet_ribbon_params() {
  In::Op::SampleSphericalTruchet::Params params{};
  params.output = static_cast<uint8_t>(Pattern::SphereTruchetOutput::RIBBONS);
  params.density = 4.0f;
  params.weave = 0.5f;
  params.seed = 17.0f;
  params.line_thickness = 0.12f;
  params.line_softness = 0.04f;
  return params;
}

/** @brief Typed and runtime Truchet agree for each output and ignore gated fields. */
inline void test_shader_chain_spherical_truchet_policy() {
  using Model = In::Op::SampleSphericalTruchet;
  using Fixture = SphericalSourceFrame<Model::Params>;
  using Binding = Fixture::Binding;
  typename Fixture::Frame frame{};
  auto &params = frame.params.template get<"source">();
  params = truchet_ribbon_params();
  params.line_softness = 1.0f;
  constexpr auto OP = In::make_operator_descriptor<Model>();
  for (uint8_t output = 0; output < std::size(Model::Params::OUTPUT_IDS);
       ++output) {
    params.output = output;
    const auto prepared = Model::prepare({}, params, {});
    const auto typed = Fixture::Stage::template prepare<Binding>(frame);
    for (const auto &view : sweep_views()) {
      const PB::SphereSample input{view, 0.25f};
      const auto actual = Model::run(input, {}, params, prepared);
      const auto composed =
          Fixture::Stage::template run<Binding>(input, frame, typed);
      HS_EXPECT_TRUE(layered_field_identical(actual, composed));
      HS_EXPECT_TRUE(actual.value >= 0.0f && actual.value <= 1.0f);
      HS_EXPECT_TRUE(actual.coverage >= 0.0f && actual.coverage <= 1.0f);
      if (output == static_cast<uint8_t>(Pattern::SphereTruchetOutput::REGIONS))
        HS_EXPECT_EQ(actual.coverage, 1.0f);
      HS_EXPECT_EQ(actual.path_length, 0.25f);
    }
    for (uint16_t i = 0; i < OP.schema_count; ++i) {
      const auto &field = OP.schema[i];
      if (!field.gated_by || std::string_view(field.gated_by) != "output" ||
          (field.gate_values & (1U << output)))
        continue;
      HS_CONTEXT(field.id);
      auto changed = params;
      PB::store_field_value(field, OP.runtime.param_address(&changed, i),
                            field.topology ? field.enum_count - 1 : field.max);
      const auto variant = Model::prepare({}, changed, {});
      for (const auto &view : sweep_views()) {
        const PB::SphereSample input{view, 0.25f};
        HS_EXPECT_TRUE(
            layered_field_identical(Model::run(input, {}, params, prepared),
                                    Model::run(input, {}, changed, variant)));
      }
    }
  }
}

/** @brief Truchet ribbon coverage is continuous across cube edges. */
inline void test_shader_chain_spherical_truchet_edges() {
  using Model = In::Op::SampleSphericalTruchet;
  const auto params = truchet_ribbon_params();
  const auto prepared = Model::prepare({}, params, {});
  const float eps = 5.0e-4f;
  std::array<float, 15> samples;
  for (int k = -7; k <= 7; ++k)
    samples[k + 7] = static_cast<float>(k) * 0.12f;
  for_each_cube_edge_straddle(eps, samples, [&](const auto &a, const auto &b) {
    const auto ra = Model::run({a, 0.0f}, {}, params, prepared);
    const auto rb = Model::run({b, 0.0f}, {}, params, prepared);
    HS_EXPECT_NEAR(ra.coverage, rb.coverage, 0.06f);
  });
}

/** @brief A solid Truchet stroke softens inside the authored radius. */
inline void test_shader_chain_spherical_truchet_profile() {
  for (float radius : {0.0625f, 0.125f}) {
    auto stroke_params = truchet_ribbon_params();
    stroke_params.line_thickness = radius;
    stroke_params.profile =
        static_cast<uint8_t>(Pattern::KnotworkProfile::SOLID);
    const auto coverage = [&](float softness, float distance) {
      stroke_params.line_softness = softness;
      const Pattern::SphereTruchet::Prepared stroke(stroke_params);
      return Pattern::ribbon::coverage(stroke.inner, stroke.outer,
                                       distance * radius);
    };
    HS_EXPECT_EQ(coverage(0.0f, 0.99f), 1.0f);
    HS_EXPECT_EQ(coverage(0.0f, 1.0f), 0.0f);
    HS_EXPECT_EQ(coverage(0.5f, 0.50f), 1.0f);
    HS_EXPECT_EQ(coverage(0.5f, 0.75f), 0.5f);
    HS_EXPECT_EQ(coverage(1.0f, 0.0f), 1.0f);
    HS_EXPECT_EQ(coverage(1.0f, 0.75f), 0.103515625f);
    HS_EXPECT_EQ(coverage(1.0f, 1.0f), 0.0f);
  }
}

/** @brief A Truchet crossing covers the cell edge and leaves a gap at the corner. */
inline void test_shader_chain_spherical_truchet_crossing() {
  using Model = In::Op::SampleSphericalTruchet;
  auto params = truchet_ribbon_params();
  params.weave = 1.0f;
  params.line_thickness = 0.14f;
  const auto weave_prepared = Model::prepare({}, params, {});
  const auto edge_mid =
      Model::run({math::Vector(1.0f, 0.199f, 0.0f).normalized(), 0.0f}, {},
                 params, weave_prepared);
  HS_EXPECT_TRUE(edge_mid.coverage > 0.9f);
  const auto corner_gap =
      Model::run({math::Vector(1.0f, 0.02f, 0.02f).normalized(), 0.0f}, {},
                 params, weave_prepared);
  HS_EXPECT_EQ(corner_gap.coverage, 0.0f);
  params.line_softness = 1.0f;
  const auto soft_prepared = Model::prepare({}, params, {});
  const auto soft_corner =
      Model::run({math::Vector(1.0f, 0.02f, 0.02f).normalized(), 0.0f}, {},
                 params, soft_prepared);
  HS_EXPECT_EQ(soft_corner.coverage, 0.0f);
}

/** @brief Ribbon trim varies continuously across each stroke profile. */
inline void test_shader_chain_ribbon_trim_continuity() {
  using namespace Pattern;
  for (auto style : {KnotworkProfile::SOLID, KnotworkProfile::CARVED,
                     KnotworkProfile::CALLIGRAPHIC, KnotworkProfile::BEADED}) {
    HS_CONTEXT("profile", static_cast<int>(style));
    const auto stroke = ribbon::profile(style, 0.25f);
    for (int percent : {10, 30, 50, 75, 100}) {
      HS_CONTEXT("border_percent", percent);
      const float border = percent / 100.0f;
      const auto sample = [&](float d) {
        const float value = ribbon::value(style, stroke, d);
        return ribbon::border_value(style, value, border, d);
      };
      constexpr int STEPS = 2000;
      float previous = sample(0.0f);
      for (int i = 1; i <= STEPS; ++i) {
        const float current = sample(static_cast<float>(i) / STEPS);
        HS_EXPECT_LT(fabsf(current - previous), 0.006f);
        previous = current;
      }
      HS_EXPECT_NEAR(previous, style == KnotworkProfile::CARVED ? 0.96f : 0.04f,
                     1.0e-6f);
    }
  }
}

/** @brief Truchet crossings preserve the underlay and trim the ribbon border. */
inline void test_shader_chain_spherical_truchet_border() {
  using Model = In::Op::SampleSphericalTruchet;
  using Fixture = SphericalSourceFrame<Model::Params>;
  using Binding = Fixture::Binding;
  typename Fixture::Frame frame{};
  auto &params = frame.params.template get<"source">();
  params = truchet_ribbon_params();
  params.weave = 1.0f;
  params.line_thickness = 0.14f;
  params.density = 1.0f;
  params.symmetry =
      static_cast<uint8_t>(Pattern::SphereTruchetSymmetry::RANDOM);
  params.line_softness = 0.04f / params.line_thickness;
  const float edge = tanf(0.125f * math::PI_F * 0.5f);
  const PB::SphereSample taps[] = {
      {math::Vector(1.0f, edge, 0.0f).normalized(), 0.0f},
      {math::Vector(1.0f, 0.0f, edge).normalized(), 0.0f}};
  const auto crossing = Model::prepare({}, params, {});
  const auto typed = Fixture::Stage::template prepare<Binding>(frame);
  bool overlap = false;
  for (const auto &tap : taps) {
    const auto hit = Model::run(tap, {}, params, crossing);
    HS_EXPECT_TRUE(layered_field_identical(
        hit, Fixture::Stage::template run<Binding>(tap, frame, typed)));
    if (hit.has_underlay()) {
      HS_EXPECT_GT(hit.coverage, 0.0f);
      HS_EXPECT_LE(hit.coverage, 1.0f);
      const auto strands = Pattern::SphereTruchet::sample(
          Pattern::SphereDirection::admit(tap.dir), crossing,
          [](float, const Pattern::SphereTruchet::Registers &registers) {
            return registers.v3;
          });
      HS_EXPECT_GT(strands.under_coverage, 0.0f);
      HS_EXPECT_NE(strands.value, strands.under_value);
      overlap |= hit.coverage < 1.0f;
    }
  }
  HS_EXPECT_TRUE(overlap);
  params.profile = static_cast<uint8_t>(Pattern::KnotworkProfile::CARVED);
  const float r = tanf(0.8f * params.line_thickness * math::PI_F * 0.5f);
  const PB::SphereSample flank{math::Vector(1.0f, r, r).normalized(), 0.0f};
  params.border = 0.0f;
  const auto plain =
      Model::run(flank, {}, params, Model::prepare({}, params, {}));
  HS_EXPECT_GT(plain.coverage, 0.0f);
  HS_EXPECT_LT(plain.value, 0.5f);
  params.border = 0.5f;
  const auto bordered = Model::prepare({}, params, {});
  const auto trimmed =
      Model::run({math::Vector(1.0f, 0.0f, 0.0f), 0.0f}, {}, params, bordered);
  HS_EXPECT_NEAR(trimmed.value, 1.0f, 1.0e-5f);
  const auto border = Model::run(flank, {}, params, bordered);
  HS_EXPECT_EQ(border.coverage, plain.coverage);
  HS_EXPECT_GT(border.value, 0.5f);
}

/** @brief Truchet samples stay bounded on each quadrilateral solid. */
inline void test_shader_chain_spherical_truchet_solids() {
  using Model = In::Op::SampleSphericalTruchet;
  auto params = truchet_ribbon_params();
  params.density = 2.0f;
  for (uint8_t solid = 0; solid < std::size(Pattern::QUAD_GRID_SOLID_IDS);
       ++solid) {
    HS_CONTEXT("quad_solid", static_cast<int>(solid));
    params.solid = solid;
    const auto solid_prep = Model::prepare({}, params, {});
    expect_bounded_with_gaps<Model>(params, solid_prep, 256, 0.5f);
  }
}

/** @brief Symmetric Truchet styles preserve quarter turns and match opposite faces. */
inline void test_shader_chain_spherical_truchet_symmetry() {
  using Model = In::Op::SampleSphericalTruchet;
  auto params = truchet_ribbon_params();
  params.solid = static_cast<uint8_t>(Pattern::QuadGridSolid::CUBE);
  params.symmetry =
      static_cast<uint8_t>(Pattern::SphereTruchetSymmetry::SYMMETRIC);
  constexpr int DENSITY = 4;
  constexpr float TOLERANCE = 1.0e-4f;
  params.density = DENSITY;
  params.line_softness = 1.0f;
  for (uint8_t style = 0; style < std::size(Model::Params::STYLE_IDS);
       ++style) {
    HS_CONTEXT("truchet_style", static_cast<int>(style));
    params.style = style;
    bool saw_arc = false, saw_crossing = false;
    for (const float weave : {0.25f, 0.5f, 0.75f}) {
      HS_CONTEXT("weave percent", static_cast<int>(100.0f * weave));
      params.weave = weave;
      const auto sym_prep = Model::prepare({}, params, {});
      const auto sample = [&](float x, float y, float z) {
        return Model::run({math::Vector(x, y, z).normalized(), 0.0f}, {},
                          params, sym_prep);
      };
      for (int row = 0; row < DENSITY; ++row) {
        for (int column = 0; column < DENSITY; ++column) {
          HS_CONTEXT("cell", column, row);
          for (const float v : {0.25f, 0.5f, 0.75f}) {
            for (const float u : {0.25f, 0.5f, 0.75f}) {
              const float y = cube_face_ratio((row + v) / DENSITY);
              const float z = cube_face_ratio((column + u) / DENSITY);
              const auto first = sample(1.0f, y, z);
              if (u == 0.5f && v == 0.5f) {
                saw_arc |= first.coverage == 0.0f;
                saw_crossing |= first.coverage > 0.9f;
              }
              for (const auto &other :
                   {sample(1.0f, -z, y), sample(1.0f, -y, -z),
                    sample(1.0f, z, -y), sample(-1.0f, y, -z)}) {
                HS_EXPECT_NEAR(first.coverage, other.coverage, TOLERANCE);
                HS_EXPECT_NEAR(first.value, other.value, TOLERANCE);
                HS_EXPECT_NEAR(first.under_coverage(), other.under_coverage(),
                               TOLERANCE);
                HS_EXPECT_NEAR(first.under_value(), other.under_value(),
                               TOLERANCE);
              }
            }
          }
        }
      }
    }
    HS_EXPECT_TRUE(saw_arc);
    HS_EXPECT_TRUE(saw_crossing);
  }
}

/** @brief Seeded Truchet preserves face symmetry across seeds. */
inline void test_shader_chain_spherical_truchet_seed_symmetry() {
  using Model = In::Op::SampleSphericalTruchet;
  auto params = truchet_ribbon_params();
  params.solid = static_cast<uint8_t>(Pattern::QuadGridSolid::CUBE);
  params.symmetry =
      static_cast<uint8_t>(Pattern::SphereTruchetSymmetry::SYMMETRIC);
  params.style = static_cast<uint8_t>(Pattern::SphereTruchetStyle::SEEDED);
  params.density = 3.0f;
  bool saw_arc = false, saw_crossing = false;
  for (const float weave : {0.0f, 0.5f}) {
    HS_CONTEXT("weave percent", static_cast<int>(100.0f * weave));
    params.weave = weave;
    for (int seed = 0; seed < 16; ++seed) {
      HS_CONTEXT("truchet_seed", seed);
      params.seed = static_cast<float>(seed);
      const auto sym_prep = Model::prepare({}, params, {});
      const auto coverage_at = [&](float y, float z) {
        return Model::run({math::Vector(1.0f, y, z).normalized(), 0.0f}, {},
                          params, sym_prep)
            .coverage;
      };
      const float first = coverage_at(0.05f, 0.6f);
      HS_EXPECT_NEAR(first, coverage_at(-0.6f, 0.05f), 1.0e-5f);
      HS_EXPECT_NEAR(first, coverage_at(-0.05f, -0.6f), 1.0e-5f);
      HS_EXPECT_NEAR(first, coverage_at(0.6f, -0.05f), 1.0e-5f);
      if (weave > 0.0f) {
        saw_arc |= first < 0.1f;
        saw_crossing |= first > 0.9f;
      }
    }
  }
  HS_EXPECT_TRUE(saw_arc);
  HS_EXPECT_TRUE(saw_crossing);
}

/** @brief Seeded knotwork ribbons for spherical sampling.
 * @return Parameters with full weave. */
inline In::Op::SampleSphericalKnotwork::Params knotwork_ribbon_params() {
  In::Op::SampleSphericalKnotwork::Params params{};
  params.seed = 11.0f;
  params.line_thickness = 0.11f;
  params.line_softness = 0.04f;
  params.weave = 1.0f;
  params.output = static_cast<uint8_t>(Pattern::KnotworkOutput::RIBBONS);
  return params;
}

/** @brief Typed and runtime knotwork agree across weave settings and outputs. */
inline void test_shader_chain_spherical_knotwork_policy() {
  using Model = In::Op::SampleSphericalKnotwork;
  using Fixture = SphericalSourceFrame<Model::Params>;
  using Binding = Fixture::Binding;
  auto store = std::make_unique<PB::Source::SphereKnotworkStore>();
  auto model_state = std::make_unique<Model::State>();
  typename Fixture::Frame frame{};
  store->bind(frame);
  auto &params = frame.params.template get<"source">();
  params = knotwork_ribbon_params();
  for (float weave : {0.0f, 0.5f, 1.0f}) {
    params.weave = weave;
    for (uint8_t output = 0; output < std::size(Model::Params::OUTPUT_IDS);
         ++output) {
      params.output = output;
      const auto prepared = Model::prepare({}, params, *model_state);
      const auto typed = Fixture::Stage::template prepare<Binding>(frame);
      for (const auto &view : sweep_views()) {
        const PB::SphereSample input{view, 0.25f};
        const auto actual = Model::run(input, {}, params, prepared);
        const auto composed =
            Fixture::Stage::template run<Binding>(input, frame, typed);
        HS_EXPECT_TRUE(layered_field_identical(actual, composed));
        HS_EXPECT_TRUE(actual.value >= 0.0f && actual.value <= 1.0f);
        HS_EXPECT_TRUE(actual.coverage >= 0.0f && actual.coverage <= 1.0f);
        HS_EXPECT_EQ(actual.path_length, 0.25f);
      }
    }
  }
}

/** @brief Typed and gridded knotwork agree across solids. */
inline void test_shader_chain_spherical_knotwork_solids() {
  using Model = In::Op::SampleSphericalKnotwork;
  using Fixture = SphericalSourceFrame<Model::Params>;
  using Binding = Fixture::Binding;
  auto store = std::make_unique<PB::Source::SphereKnotworkStore>();
  auto model_state = std::make_unique<Model::State>();
  typename Fixture::Frame frame{};
  store->bind(frame);
  auto &params = frame.params.template get<"source">();
  params = knotwork_ribbon_params();
  for (uint8_t solid = 0; solid < std::size(Model::Params::SOLID_IDS);
       ++solid) {
    HS_CONTEXT("knotwork_solid", static_cast<int>(solid));
    params.solid = solid;
    const auto solid_prep = Model::prepare({}, params, *model_state);
    const auto typed = Fixture::Stage::template prepare<Binding>(frame);
    auto reference = solid_prep;
    for (size_t weave = 0; weave < reference.grids.size(); ++weave) {
      if (typed.view->grids[weave] == nullptr)
        reference.grids[weave] = nullptr;
    }
    bool saw_covered = false;
    bool saw_empty = false;
    for (int i = 0; i < 256; ++i) {
      const auto dir = math::fib_spiral(256, 0.37f, i);
      const PB::SphereSample input{dir, 0.0f};
      const auto sample = Model::run(input, {}, params, reference);
      const auto composed =
          Fixture::Stage::template run<Binding>(input, frame, typed);
      HS_EXPECT_TRUE(layered_field_identical(sample, composed));
      const auto gridded = Model::run(input, {}, params, solid_prep);
      HS_EXPECT_NEAR(gridded.value, composed.value, 2.0e-5f);
      HS_EXPECT_NEAR(gridded.coverage, composed.coverage, 2.0e-5f);
      HS_EXPECT_NEAR(gridded.under_value(), composed.under_value(), 2.0e-5f);
      HS_EXPECT_NEAR(gridded.under_coverage(), composed.under_coverage(),
                     2.0e-5f);
      HS_EXPECT_TRUE(sample.value >= 0.0f && sample.value <= 1.0f);
      HS_EXPECT_TRUE(sample.coverage >= 0.0f && sample.coverage <= 1.0f);
      saw_covered |= sample.coverage > 0.5f;
      saw_empty |= sample.coverage == 0.0f;
    }
    HS_EXPECT_TRUE(saw_covered);
    HS_EXPECT_TRUE(saw_empty);
  }
}

/** @brief Solid face tables pair opposite selectors and knotwork fits the weave budget. */
inline void test_shader_chain_spherical_knotwork_tables() {
  const auto expected_pairs = [](size_t count, auto selector) -> size_t {
    for (size_t f = 0; f < count; ++f) {
      const auto face = selector(f);
      const float tolerance = 1e-2f * face.length();
      bool paired = false;
      for (size_t g = 0; g < count; ++g) {
        if ((face + selector(g)).length() < tolerance) {
          paired = true;
          break;
        }
      }
      if (!paired)
        return 0;
    }
    return count / 2;
  };
  using Model = In::Op::SampleSphericalKnotwork;
  for (uint8_t solid = 0; solid < std::size(Model::Params::SOLID_IDS);
       ++solid) {
    HS_CONTEXT("knotwork_solid", static_cast<int>(solid));
    const auto *tbl = Pattern::polygon_solid_table(
        static_cast<Pattern::KnotworkSolid>(solid));
    std::array<bool, Pattern::knotwork_detail::MAX_POLYGON_SIDES + 1> sizes{};
    size_t all_orders = 0;
    for (uint8_t f = 0; f < tbl->face_count; ++f) {
      const uint8_t sides = tbl->faces[f].sides;
      if (!sizes[sides])
        all_orders += sides;
      sizes[sides] = true;
    }
    HS_EXPECT_LE(all_orders, Pattern::knotwork_detail::MAX_WEAVES);
    HS_EXPECT_EQ(tbl->pair_count,
                 expected_pairs(tbl->face_count, [&](size_t f) {
                   return tbl->faces[f].selector;
                 }));
    for (uint8_t p = 0; p < tbl->pair_count; ++p) {
      const auto &fa = tbl->faces[tbl->antipodes[p][0]];
      const auto &fb = tbl->faces[tbl->antipodes[p][1]];
      HS_EXPECT_EQ(fa.sides, fb.sides);
      HS_EXPECT_LT((fa.selector + fb.selector).length(), 1.0e-3f);
    }
  }
  HS_EXPECT_EQ(Pattern::polygon_solid_table(
                   Pattern::KnotworkSolid::TRUNCATED_TETRAHEDRON)
                   ->pair_count,
               uint8_t{0});
  for (size_t solid = 1; solid < std::size(Pattern::QUAD_GRID_SOLID_IDS);
       ++solid) {
    HS_CONTEXT("quad_solid", static_cast<int>(solid));
    const auto *tbl =
        Pattern::quad_solid_table(static_cast<Pattern::QuadGridSolid>(solid));
    HS_EXPECT_EQ(tbl->pair_count,
                 expected_pairs(tbl->parent_count,
                                [&](size_t f) { return tbl->selectors[f]; }));
  }
}

/** @brief Symmetric dodecahedral knotwork distinguishes weave orders. */
inline void test_shader_chain_spherical_knotwork_weave() {
  using Model = In::Op::SampleSphericalKnotwork;
  auto model_state = std::make_unique<Model::State>();
  auto params = knotwork_ribbon_params();
  params.solid = static_cast<uint8_t>(Pattern::KnotworkSolid::DODECAHEDRON);
  params.symmetry = static_cast<uint8_t>(Pattern::KnotworkSymmetry::SYMMETRIC);
  float order_diffs[3] = {0.0f, 0.0f, 0.0f};
  params.weave = 0.0f;
  const auto prep0 = Model::prepare({}, params, *model_state);
  params.weave = 0.5f;
  const auto prep1 = Model::prepare({}, params, *model_state);
  params.weave = 1.0f;
  const auto prep2 = Model::prepare({}, params, *model_state);
  for (int i = 0; i < 128; ++i) {
    const auto dir = math::fib_spiral(128, 0.23f, i);
    const float c0 = Model::run({dir, 0.0f}, {}, params, prep0).coverage;
    const float c1 = Model::run({dir, 0.0f}, {}, params, prep1).coverage;
    const float c2 = Model::run({dir, 0.0f}, {}, params, prep2).coverage;
    order_diffs[0] += fabsf(c0 - c1);
    order_diffs[1] += fabsf(c1 - c2);
    order_diffs[2] += fabsf(c0 - c2);
  }
  HS_EXPECT_GT(order_diffs[0], 1.0f);
  HS_EXPECT_GT(order_diffs[1], 1.0f);
  HS_EXPECT_GT(order_diffs[2], 1.0f);
}

/** @brief Knotwork at each port count covers both strands and gaps. */
inline void test_shader_chain_spherical_knotwork_ports() {
  using Model = In::Op::SampleSphericalKnotwork;
  auto model_state = std::make_unique<Model::State>();
  auto params = knotwork_ribbon_params();
  params.solid = static_cast<uint8_t>(Pattern::KnotworkSolid::DODECAHEDRON);
  params.symmetry = static_cast<uint8_t>(Pattern::KnotworkSymmetry::SYMMETRIC);
  for (uint8_t ports = 0; ports < std::size(Model::Params::PORTS_IDS);
       ++ports) {
    HS_CONTEXT("knotwork_ports", static_cast<int>(ports));
    params.ports = ports;
    const auto port_prep = Model::prepare({}, params, *model_state);
    expect_bounded_with_gaps<Model>(params, port_prep, 256, 0.5f);
  }
}

/** @brief Knotwork variants retain bounded ribbon coverage and gaps. */
inline void test_shader_chain_spherical_knotwork_variants() {
  using Model = In::Op::SampleSphericalKnotwork;
  auto model_state = std::make_unique<Model::State>();
  auto params = knotwork_ribbon_params();
  params.symmetry = static_cast<uint8_t>(Pattern::KnotworkSymmetry::SYMMETRIC);
  params.solid =
      static_cast<uint8_t>(Pattern::KnotworkSolid::TRUNCATED_ICOSAHEDRON);
  params.ports = static_cast<uint8_t>(Pattern::KnotworkPorts::SIX);
  params.weave = 0.75f;
  for (uint8_t curve = 0; curve < std::size(Model::Params::CURVE_IDS);
       ++curve) {
    HS_CONTEXT("knotwork_curve", static_cast<int>(curve));
    params.curve = curve;
    const auto prep = Model::prepare({}, params, *model_state);
    expect_bounded_with_gaps<Model>(params, prep, 192, 0.5f);
  }
  params.curve = static_cast<uint8_t>(Pattern::KnotworkCurve::CELTIC);
  for (uint8_t motif = 0; motif < std::size(Model::Params::MOTIF_IDS);
       ++motif) {
    HS_CONTEXT("knotwork_motif", static_cast<int>(motif));
    params.motif = motif;
    const auto prep = Model::prepare({}, params, *model_state);
    expect_bounded_with_gaps<Model>(params, prep, 192, 0.5f);
  }
  params.motif = static_cast<uint8_t>(Pattern::KnotworkMotif::RINGED_STAR);
  for (uint8_t profile = 0; profile < std::size(Model::Params::PROFILE_IDS);
       ++profile) {
    HS_CONTEXT("knotwork_profile", static_cast<int>(profile));
    params.profile = profile;
    const auto prep = Model::prepare({}, params, *model_state);
    expect_bounded_with_gaps<Model>(params, prep, 192, 0.3f);
  }
  params.profile = static_cast<uint8_t>(Pattern::KnotworkProfile::SOLID);
  for (uint8_t sym = 0; sym < std::size(Model::Params::SYMMETRY_IDS); ++sym) {
    HS_CONTEXT("knotwork_symmetry", static_cast<int>(sym));
    params.symmetry = sym;
    const auto prep = Model::prepare({}, params, *model_state);
    expect_bounded_with_gaps<Model>(params, prep, 192, 0.5f);
  }
}

} // namespace hs_test::shader_chain_tests
