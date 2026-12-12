/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file spherical_sources.h
 * @brief Spherical source carriers, composed policies and instance clocks. */

#include "core/render/pullback/composed_compact_tiling.h"
#include "tests/shader_chain_fixture.h"
#include <algorithm>
#include <array>
#include <numbers>
#include <vector>

namespace hs_test::shader_chain_tests {

using KnotworkCatalog = PB::Source::SphericalKnotworkSourceParams;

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
          if (output !=
              static_cast<uint8_t>(Pattern::SphereCellOutput::CELL_VALUE))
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
  params.output = static_cast<uint8_t>(Pattern::SphereCellOutput::CENTERS);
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

/** @brief Thin and wide show bands, with parameters drawing each. */
struct TilingShowBand {
  float thickness; ///< Full edge width in degrees.
  float softness;  ///< Fringe width in degrees.
};

/// Filigree's thin band and a band wider than the narrow index serves.
inline constexpr TilingShowBand TILING_SHOW_BANDS[] = {{1.2350903f, 1.2350903f},
                                                       {6.0f, 4.0f}};

inline Pattern::SphereDirection
knotwork_face_ray(const Pattern::PolygonFaceFrame &face,
                  Pattern::knotwork_detail::FacePoint2D pt) {
  auto ray = math::cross(face.ex, face.ey) +
             math::cross(face.ey, face.selector) * pt.x +
             math::cross(face.selector, face.ex) * pt.y;
  if (math::dot(ray, face.selector) < 0.0f)
    ray = ray * -1.0f;
  return Pattern::SphereDirection::admit(ray.normalized());
}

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
 *         and each admitted solid's thin build has its narrow index. */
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

/** @brief Pruned coarse and narrow indices find the edge coverage an exhaustive
 *         scan of every edge finds. */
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
    for (int i = 0; i < 4096; ++i) {
      const auto direction = math::fib_spiral(4096, 0.31f, i);
      HS_EXPECT_NEAR(coarse.sample(direction, wide).coverage,
                     exhaustive.sample(direction, wide).coverage, 1.0e-6f);
      if (check_narrow)
        HS_EXPECT_NEAR(view.sample(direction, thin).coverage,
                       exhaustive.sample(direction, thin).coverage, 1.0e-4f);
    }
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
      alignas(uint16_t) uint8_t storage[124];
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

/** @brief Tiling maps palette position and coverage along cube edges and faces. */
inline void test_shader_chain_spherical_tiling() {
  using Model = In::Op::SampleSphericalTiling;
  using Geometry = PB::Source::SphereTilingGeometry;
  using Output = PB::Source::TilingOutput;
  constexpr float DEG = math::PI_F / 180.0f;
  In::FrameContext context;
  context.angular_sample_radius = 0.125f * DEG;
  const auto face_point = [](float depth) {
    const float angle = (45.0f - depth) * DEG;
    return PB::SphereSample{{std::cos(angle), std::sin(angle), 0.0f}, 0.25f};
  };
  Model::Params params;
  params.solid = static_cast<uint8_t>(Solids::BaseMesh::CUBE);
  params.line_thickness = 2.0f;
  params.line_softness = 2.0f;
  Model::State state;
  const auto prepared = Model::prepare({}, params, state);
  const auto seam = face_point(0.0f);
  const auto center = face_point(45.0f);
  const auto edge_field = Model::run(seam, {}, params, prepared);
  HS_EXPECT_NEAR(edge_field.value, 0.5f, 2.0e-6f);
  HS_EXPECT_EQ(edge_field.coverage, 1.0f);
  HS_EXPECT_EQ(edge_field.path_length, seam.path_length);
  const float half_arc = std::atan(std::sqrt(0.5f));
  for (float position : {0.25f, 0.75f}) {
    const float arc = (2.0f * position - 1.0f) * half_arc;
    const auto quarter =
        std::cos(arc) * seam.dir + std::sin(arc) * math::Z_AXIS;
    const auto inside = Model::run({quarter, 0.0f}, {}, params, prepared);
    HS_EXPECT_NEAR(inside.value, position, 2.0e-6f);
    // Softness fades alpha inward within the half-width without widening it.
    for (float softness : {0.5f, 1.0f, 2.0f, 6.0f}) {
      HS_CONTEXT("softness_x2", static_cast<int>(2.0f * softness));
      auto soft = params;
      soft.line_softness = softness;
      const auto soft_prepared = Model::prepare({}, soft, state);
      const auto at = [&](float side, float degrees) {
        const auto across = math::Vector(side, -side, 0.0f).normalized();
        const auto point = std::cos(degrees * DEG) * quarter +
                           std::sin(degrees * DEG) * across;
        return Model::run({point, 0.0f}, {}, soft, soft_prepared);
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
  HS_EXPECT_EQ(Model::run(face_point(4.0f), {}, params, prepared).coverage,
               0.0f);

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

  params.line_thickness = 0.002f;
  params.line_softness = 5.0f / 44.999f;
  const auto near_zero = Model::prepare({}, params, state);
  HS_EXPECT_NEAR(Model::run(seam, context, params, near_zero).coverage,
                 0.123008f, 2.0e-6f);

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
  params.line_thickness = 0.0f;

  const auto &geometry = *prepared.geometry;
  const uint16_t front = geometry.face_at(math::X_AXIS);
  HS_EXPECT_TRUE(front != Geometry::NO_FACE);
  HS_EXPECT_TRUE(geometry.face_at(math::Y_AXIS) != front);

  for (uint8_t solid = 0; solid < Solids::NUM_ENTRIES; ++solid) {
    params.solid = solid;
    const auto tiled = Model::prepare({}, params, state);
    for (int sample = 0; sample < 192; ++sample) {
      const auto direction = math::fib_spiral(192, 0.5f, sample);
      const uint16_t owner = tiled.geometry->face_at(direction);
      HS_EXPECT_TRUE(owner != Geometry::NO_FACE);
      const auto field = Model::run({direction, 0.0f}, context, params, tiled);
      HS_EXPECT_TRUE(field.value >= 0.0f && field.value <= 1.0f);
      HS_EXPECT_TRUE(field.coverage > 0.0f && field.coverage <= 1.0f);
    }
  }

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
      const ShaderChainSourceMorphWrite morph{
          "source",
          reverse ? b : a,
          reverse ? a : b,
          {.evaluation = frame, .duration = 4, .sine = true, .snap = true}};
      const auto result = effect->update_parameters({}, true, &morph);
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

/** @brief A spherical source reaches cutout and palette without a projection. */
inline void test_shader_chain_spherical_source_pipeline() {
  auto fixture = std::make_unique<ProgramFixture>();
  auto &program = fixture->program;
  const In::ChainEntryRequest CHAIN[] = {
      {"source", In::Op::SampleSphericalCells::ID},
      {"cutout", In::Op::CoverageValueCutout::ID},
      {"colorize", In::Op::ColorizeGeneratedPaletteV4::ID}};
  const auto result = program.compile(CHAIN);
  HS_EXPECT_EQ(result.code, In::ChainStatus::OK);
  if (result.code != In::ChainStatus::OK)
    return;
  auto &params = param_as<In::Op::SampleSphericalCells::Params>(program, 0);
  params.layout = static_cast<uint8_t>(Pattern::SphereCellLayout::OCTAHEDRON);
  params.output = static_cast<uint8_t>(Pattern::SphereCellOutput::CENTERS);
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
  auto result = program.compile(CHAIN);
  HS_EXPECT_EQ(result.code, In::ChainStatus::OK);
  if (result.code != In::ChainStatus::OK)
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
  result = program.compile(EDITED);
  HS_EXPECT_EQ(result.code, In::ChainStatus::OK);
  if (result.code != In::ChainStatus::OK)
    return;
  HS_EXPECT_EQ(state_as<Model::State>(program, 1).phase, 3.0f / 128.0f);
  HS_EXPECT_EQ(state_as<Model::State>(program, 1).noise_seed, seed);
  const In::ChainEntryRequest RENAMED[] = {
      {"other", Model::ID},
      {"colorize", In::Op::ColorizeGeneratedPaletteV4::ID}};
  result = program.compile(RENAMED);
  HS_EXPECT_EQ(result.code, In::ChainStatus::OK);
  if (result.code != In::ChainStatus::OK)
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
  for_each_cube_edge_straddle(
      eps, samples, true, [](const auto &a, const auto &b) {
        const auto fa = math::project_equiangular_cube_face(a);
        const auto fb = math::project_equiangular_cube_face(b);
        HS_EXPECT_TRUE(fa.face != fb.face);
        const auto da = math::fold_unit_square_d4(fa.u, fa.v);
        const auto db = math::fold_unit_square_d4(fb.u, fb.v);
        HS_EXPECT_NEAR(da.u, db.u, 2.0e-3f);
        HS_EXPECT_NEAR(da.v, db.v, 2.0e-3f);
      });
}

/** @brief Truchet regions match across cell and quad seams. */
inline void test_spherical_truchet_region_seams() {
  using Pattern::SphereTruchet;
  SphereTruchet::Params params;
  params.output = static_cast<uint8_t>(Pattern::SphereTruchetOutput::REGIONS);
  params.line_softness = 0.09f;

  for (uint8_t solid = 0; solid < std::size(Pattern::QUAD_GRID_SOLID_IDS);
       ++solid) {
    HS_CONTEXT("solid", static_cast<int>(solid));
    params.solid = solid;
    for (const int density : {3, 4}) {
      HS_CONTEXT("density", density);
      params.density = static_cast<float>(density);
      for (const float weave : {0.0f, 0.5f, 1.0f}) {
        HS_CONTEXT("weave percent", static_cast<int>(weave * 100.0f));
        params.weave = weave;
        const auto prepared = SphereTruchet::prepare(params);
        const auto point = [&](int face, float u, float v) {
          if (!prepared.table) {
            return math::cube_face_point(face,
                                         tanf((u - 0.5f) * math::PI_F * 0.5f),
                                         tanf((v - 0.5f) * math::PI_F * 0.5f))
                .normalized();
          }
          const auto &quad = prepared.table->quads[face];
          auto ray = math::cross(quad.hu - quad.hw * u, quad.hv - quad.hw * v);
          if (math::dot(ray, quad.hw) < 0.0f)
            ray = ray * -1.0f;
          return ray.normalized();
        };
        const auto sample = [&](const math::Vector &ray) {
          return SphereTruchet::sample(Pattern::SphereDirection::from(ray),
                                       prepared)
              .value;
        };
        const int faces = prepared.table ? prepared.table->quad_count : 6;
        const float inv_density = 1.0f / params.density;
        constexpr float EPS = 0.0002f;
        for (int face = 0; face < faces; ++face) {
          for (int edge = 0; edge <= density; ++edge) {
            const float boundary = edge * inv_density;
            for (int cell = 0; cell < density; ++cell) {
              for (const float offset : {0.2f, 0.8f}) {
                const float along = (cell + offset) * inv_density;
                HS_EXPECT_NEAR(sample(point(face, boundary - EPS, along)),
                               sample(point(face, boundary + EPS, along)),
                               0.015f);
                HS_EXPECT_NEAR(sample(point(face, along, boundary - EPS)),
                               sample(point(face, along, boundary + EPS)),
                               0.015f);
              }
            }
          }
        }
      }
    }
  }

  params.solid = 0;
  params.weave = 1.0f;
  params.density = 4.0f;
  params.line_softness = 0.20f;
  const auto point = Pattern::SphereDirection::from(
      math::cube_face_point(0, tanf((0.15f - 0.5f) * math::PI_F * 0.5f),
                            tanf((0.18f - 0.5f) * math::PI_F * 0.5f))
          .normalized());
  params.line_thickness = 0.01f;
  const float thin =
      SphereTruchet::sample(point, SphereTruchet::prepare(params)).value;
  params.line_thickness = 0.35f;
  const float thick =
      SphereTruchet::sample(point, SphereTruchet::prepare(params)).value;
  HS_EXPECT_EQ(thin, thick);
  HS_EXPECT_GT(thin, 0.0f);
  HS_EXPECT_LT(thin, 1.0f);
}

/** @brief Spherical Truchet matches between typed and runtime crossings and stays continuous across cube edges. */
inline void test_shader_chain_spherical_truchet_policy() {
  using Model = In::Op::SampleSphericalTruchet;
  using Fixture = SphericalSourceFrame<Model::Params>;
  using Binding = Fixture::Binding;
  typename Fixture::Frame frame{};
  auto &params = frame.params.template get<"source">();
  params.density = 4.0f;
  params.weave = 0.5f;
  params.seed = 17.0f;
  params.line_thickness = 0.12f;
  params.line_softness = 0.04f;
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
      HS_EXPECT_TRUE(field_identical(actual, composed));
      HS_EXPECT_TRUE(actual.value >= 0.0f && actual.value <= 1.0f);
      HS_EXPECT_TRUE(actual.coverage >= 0.0f && actual.coverage <= 1.0f);
      if (output == static_cast<uint8_t>(Pattern::SphereTruchetOutput::REGIONS))
        HS_EXPECT_EQ(actual.coverage, 1.0f);
      HS_EXPECT_EQ(actual.path_length, 0.25f);
    }
  }
  // Ribbons remain continuous across all 12 cube edges (midpoint invariance).
  params.output = static_cast<uint8_t>(Pattern::SphereTruchetOutput::RIBBONS);
  const auto prepared = Model::prepare({}, params, {});
  const float eps = 5.0e-4f;
  std::array<float, 15> samples;
  for (int k = -7; k <= 7; ++k)
    samples[k + 7] = static_cast<float>(k) * 0.12f;
  for_each_cube_edge_straddle(
      eps, samples, true, [&](const auto &a, const auto &b) {
        const auto ra = Model::run({a, 0.0f}, {}, params, prepared);
        const auto rb = Model::run({b, 0.0f}, {}, params, prepared);
        HS_EXPECT_NEAR(ra.coverage, rb.coverage, 0.06f);
      });
  // Full crossing weave reaches full coverage at cell edges and fades alpha
  // inward within line_thickness without widening past it.
  params.weave = 1.0f;
  params.density = 4.0f;
  params.line_thickness = 0.14f;
  params.line_softness = 0.04f;
  const auto weave_prepared = Model::prepare({}, params, {});
  const auto edge_mid =
      Model::run({math::Vector(1.0f, 0.199f, 0.0f).normalized(), 0.0f}, {},
                 params, weave_prepared);
  HS_EXPECT_TRUE(edge_mid.coverage > 0.9f);
  const auto corner_gap =
      Model::run({math::Vector(1.0f, 0.02f, 0.02f).normalized(), 0.0f}, {},
                 params, weave_prepared);
  HS_EXPECT_EQ(corner_gap.coverage, 0.0f);
  // Raising softness past line_thickness never widens coverage past outer.
  params.line_softness = 0.25f;
  const auto soft_prepared = Model::prepare({}, params, {});
  const auto soft_corner =
      Model::run({math::Vector(1.0f, 0.02f, 0.02f).normalized(), 0.0f}, {},
                 params, soft_prepared);
  HS_EXPECT_EQ(soft_corner.coverage, 0.0f);

  // Every equipped registry solid builds cleanly and produces bounded samples.
  params.weave = 0.5f;
  params.density = 2.0f;
  params.line_thickness = 0.12f;
  params.line_softness = 0.04f;
  for (uint8_t solid = 0; solid < std::size(Pattern::QUAD_GRID_SOLID_IDS);
       ++solid) {
    HS_CONTEXT("quad_solid", static_cast<int>(solid));
    params.solid = solid;
    const auto solid_prep = Model::prepare({}, params, {});
    expect_bounded_with_gaps<Model>(params, solid_prep, 256, 0.5f);
  }
  // Symmetric mode preserves C4 90-degree face symmetry across all 4 styles
  // and matches across opposite faces.
  params.solid = static_cast<uint8_t>(Pattern::QuadGridSolid::CUBE);
  params.symmetry =
      static_cast<uint8_t>(Pattern::SphereTruchetSymmetry::SYMMETRIC);
  params.weave = 0.5f;
  params.density = 4.0f;
  for (int style = 0; style < 4; ++style) {
    HS_CONTEXT("truchet_style", style);
    params.style = static_cast<uint8_t>(style);
    const auto sym_prep = Model::prepare({}, params, {});
    const auto pos_x =
        Model::run({math::Vector(1.0f, 0.3f, 0.2f).normalized(), 0.0f}, {},
                   params, sym_prep);
    const auto rot_x =
        Model::run({math::Vector(1.0f, -0.2f, 0.3f).normalized(), 0.0f}, {},
                   params, sym_prep);
    const auto neg_x =
        Model::run({math::Vector(-1.0f, 0.3f, -0.2f).normalized(), 0.0f}, {},
                   params, sym_prep);
    HS_EXPECT_NEAR(pos_x.coverage, rot_x.coverage, 1.0e-5f);
    HS_EXPECT_NEAR(pos_x.coverage, neg_x.coverage, 1.0e-5f);
  }

  params.density = 3.0f;
  params.weave = 0.0f;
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
  }
}

/** @brief Typed and runtime polygon knotwork agree across eligible solids. */
inline void test_shader_chain_spherical_knotwork_policy() {
  using Model = In::Op::SampleSphericalKnotwork;
  using Fixture = SphericalSourceFrame<Model::Params>;
  using Binding = Fixture::Binding;
  auto store = std::make_unique<PB::Source::SphereKnotworkStore>();
  auto model_state = std::make_unique<Model::State>();
  typename Fixture::Frame frame{};
  store->bind(frame);
  auto &params = frame.params.template get<"source">();
  params.seed = 11.0f;
  params.line_thickness = 0.11f;
  params.line_softness = 0.04f;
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
  params.weave = 1.0f;
  params.output = static_cast<uint8_t>(Pattern::KnotworkOutput::RIBBONS);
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
    // Every antipodal pair must have exact opposite selectors and equal sides.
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
  // Symmetric dodecahedron produces distinct orders at weave 0, 0.5, and 1.
  params.solid = static_cast<uint8_t>(Pattern::KnotworkSolid::DODECAHEDRON);
  params.symmetry = static_cast<uint8_t>(Pattern::KnotworkSymmetry::SYMMETRIC);
  params.output = static_cast<uint8_t>(Pattern::KnotworkOutput::RIBBONS);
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
  // Higher-order port counts (2, 4, 6) each cover both strands and gaps.
  params.weave = 1.0f;
  for (uint8_t ports = 0; ports < std::size(Model::Params::PORTS_IDS);
       ++ports) {
    HS_CONTEXT("knotwork_ports", static_cast<int>(ports));
    params.ports = ports;
    const auto port_prep = Model::prepare({}, params, *model_state);
    expect_bounded_with_gaps<Model>(params, port_prep, 256, 0.5f);
  }
  // Every curve, motif, profile, and symmetry mode stays bounded and covers
  // both strands and background gaps.
  params.solid =
      static_cast<uint8_t>(Pattern::KnotworkSolid::TRUNCATED_ICOSAHEDRON);
  params.ports = static_cast<uint8_t>(Pattern::KnotworkPorts::SIX);
  params.weave = 0.75f;
  params.output = static_cast<uint8_t>(Pattern::KnotworkOutput::RIBBONS);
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

/** @brief Consecutive isolated knotwork crossings alternate their top strand. */
inline void test_shader_chain_spherical_knotwork_crossings_alternate() {
  using namespace Pattern;
  using namespace Pattern::knotwork_detail;
  SphereKnotwork::Params params;
  params.output = static_cast<uint8_t>(KnotworkOutput::PHASE);
  params.line_thickness = SPHERE_KNOTWORK_LINE_THICKNESS.min;
  params.line_softness = 0.005f;
  for (uint8_t ports = 0; ports < std::size(KnotworkCatalog::PORTS_IDS);
       ++ports) {
    HS_CONTEXT("knotwork_ports", static_cast<int>(ports));
    params.ports = ports;
    int consecutive = 0;
    for (auto solid : {KnotworkSolid::TETRAHEDRON, KnotworkSolid::CUBE,
                       KnotworkSolid::DODECAHEDRON}) {
      params.solid = static_cast<uint8_t>(solid);
      HS_CONTEXT("knotwork_solid", static_cast<int>(solid));
      for (auto curve : {KnotworkCurve::CELTIC, KnotworkCurve::ISLAMIC,
                         KnotworkCurve::BAROQUE}) {
        params.curve = static_cast<uint8_t>(curve);
        for (auto motif :
             {KnotworkMotif::PARALLEL, KnotworkMotif::FRAMED_ROSETTE,
              KnotworkMotif::SCALLOPED_STAR, KnotworkMotif::TWISTED_ROPE}) {
          params.motif = static_cast<uint8_t>(motif);
          for (float weave : {0.0f, 1.0f / 3.0f, 2.0f / 3.0f, 1.0f}) {
            params.weave = weave;
            const auto prepared = SphereKnotwork::prepare(params);
            const auto &face = prepared.table->faces[0];
            const auto &polygon =
                (*prepared.table->polygons)[face.sides - MIN_POLYGON_SIDES];
            const auto &face_weave = *prepared.weaves[prepared.face_weave[0]];
            const auto &shape = face_weave.shape;
            const int strand_count = shape.sides * shape.bands;
            FaceWeave::Lines strands{};
            face_weave.fill_centerlines(polygon, strands);

            for (int i = 0; i < strand_count; ++i) {
              struct Visit {
                float t;
                int other;
                int winner;
              };
              std::vector<Visit> visits;
              for (int j = 0; j < strand_count; ++j) {
                if (j == i || shape.nested_returns(i, j))
                  continue;
                for (int m = 0; m < strands[i].segments; ++m) {
                  const auto a = strands[i].points[m];
                  const auto b = strands[i].points[m + 1];
                  for (int n = 0; n < strands[j].segments; ++n) {
                    const float local_t = crossing_parameter(
                        a, b, strands[j].points[n], strands[j].points[n + 1]);
                    if (local_t < 0.0f)
                      continue;
                    const FacePoint2D point{a.x + (b.x - a.x) * local_t,
                                            a.y + (b.y - a.y) * local_t};
                    const float t = (static_cast<float>(m) + local_t) /
                                    static_cast<float>(strands[i].segments);
                    if (t <= 1.0e-5f || t >= 1.0f - 1.0e-5f)
                      continue;
                    const float other_t = dist_polyline(point, strands[j]).t;
                    if (other_t <= 1.0e-5f || other_t >= 1.0f - 1.0e-5f)
                      continue;
                    bool isolated = fabsf(t - other_t) > 1.0e-3f;
                    for (int edge = 0; edge < shape.sides; ++edge) {
                      const auto v = polygon.vertices[edge];
                      const auto n = polygon.normals[edge];
                      isolated &=
                          (point.x - v.x) * n.x + (point.y - v.y) * n.y >
                          1.0e-5f;
                    }
                    for (int k = 0; k < strand_count; ++k) {
                      if (k != i && k != j)
                        isolated &= dist_polyline(point, strands[k]).dist >
                                    face_weave.relax_radius * 1.5f + 0.01f;
                    }
                    int winner = -1;
                    if (isolated) {
                      const float h_over_edge =
                          prepared.table->side_h_over_edge[face.sides -
                                                           MIN_POLYGON_SIDES];
                      const math::Vector pt_u =
                          math::gnomonic_lift(point.x, point.y, h_over_edge);
                      const float t_s =
                          dist_polyline_sphere(pt_u, strands[i], h_over_edge).t;
                      const float other_t_s =
                          dist_polyline_sphere(pt_u, strands[j], h_over_edge).t;
                      const auto sample = SphereKnotwork::sample(
                          knotwork_face_ray(face, point), prepared);
                      HS_EXPECT_GT(sample.coverage, 0.95f);
                      const bool first = fabsf(sample.value - t_s) < 1.0e-4f;
                      const bool second =
                          fabsf(sample.value - other_t_s) < 1.0e-4f;
                      HS_EXPECT_TRUE(first != second);
                      winner = first ? i : j;
                    }
                    visits.push_back({t, j, winner});
                  }
                }
              }
              std::sort(visits.begin(), visits.end(), [](Visit a, Visit b) {
                return a.other < b.other || (a.other == b.other && a.t < b.t);
              });
              std::vector<Visit> unique;
              for (const Visit &v : visits) {
                if (!unique.empty() && unique.back().other == v.other &&
                    fabsf(unique.back().t - v.t) < 1.0e-4f)
                  continue;
                unique.push_back(v);
              }
              std::sort(unique.begin(), unique.end(),
                        [](Visit a, Visit b) { return a.t < b.t; });
              for (size_t k = 1; k < unique.size(); ++k) {
                if (unique[k - 1].winner < 0 || unique[k].winner < 0)
                  continue;
                HS_EXPECT_TRUE((unique[k - 1].winner == i) !=
                               (unique[k].winner == i));
                ++consecutive;
              }
            }
          }
        }
      }
    }
    HS_EXPECT_GT(consecutive, 10);
  }
}

/** @brief STRAND_ID and TOPOLOGY_ID are seam-free and classify loop symmetry. */
inline void test_shader_chain_spherical_knotwork_strand_and_topology_ids() {
  using namespace Pattern;
  using namespace Pattern::knotwork_detail;

  const auto check_seam_free = [](const SphereKnotwork::Params &params) {
    const auto prepared = SphereKnotwork::prepare(params);
    HS_EXPECT_TRUE(prepared.strand_ids != nullptr);
    const auto &table = *prepared.table;
    const auto &ids = *prepared.strand_ids;
    const int bands = static_cast<int>(params.ports) + 1;
    const bool twisted =
        bands > 1 &&
        (params.motif == static_cast<uint8_t>(KnotworkMotif::TWISTED_ROPE) ||
         params.motif == static_cast<uint8_t>(KnotworkMotif::HELIX_BRAID) ||
         params.motif == static_cast<uint8_t>(KnotworkMotif::BASKETRY));
    for (uint8_t f = 0; f < table.face_count; ++f) {
      const auto &shape = prepared.weaves[prepared.face_weave[f]]->shape;
      const uint16_t base = table.face_he_offset[f];
      for (int s = 0; s < shape.sides; ++s) {
        for (int b = 0; b < bands; ++b) {
          const int skip = shape.skip_for(b);
          const int out_edge = (s + skip) % shape.sides;
          const PolygonEdgeTwin twin = table.twins[base + out_edge];
          const int next_b = twisted ? (bands - 1 - b) : b;
          const size_t cur =
              (static_cast<size_t>(base) + static_cast<size_t>(s)) *
                  static_cast<size_t>(bands) +
              static_cast<size_t>(b);
          const size_t nxt =
              (static_cast<size_t>(table.face_he_offset[twin.face]) +
               static_cast<size_t>(twin.edge)) *
                  static_cast<size_t>(bands) +
              static_cast<size_t>(next_b);
          HS_EXPECT_EQ(ids.strand_ids[cur], ids.strand_ids[nxt]);
        }
      }
    }
    return ids.id_count;
  };

  SphereKnotwork::Params params;
  params.weave = 1.0f;
  params.seed = 7.0f;

  // Every solid, port count, motif, and symmetry mode stays seam-free.
  for (auto output : {KnotworkOutput::STRAND_ID, KnotworkOutput::TOPOLOGY_ID}) {
    params.output = static_cast<uint8_t>(output);
    for (uint8_t solid = 0; solid < std::size(KnotworkCatalog::SOLID_IDS);
         ++solid) {
      params.solid = solid;
      params.ports = static_cast<uint8_t>(KnotworkPorts::FOUR);
      params.motif = static_cast<uint8_t>(KnotworkMotif::TWISTED_ROPE);
      params.symmetry = static_cast<uint8_t>(KnotworkSymmetry::SYMMETRIC);
      HS_EXPECT_GT(check_seam_free(params), uint16_t{0});
    }
    params.solid = static_cast<uint8_t>(KnotworkSolid::TRUNCATED_ICOSAHEDRON);
    for (uint8_t ports = 0; ports < std::size(KnotworkCatalog::PORTS_IDS);
         ++ports) {
      params.ports = ports;
      for (uint8_t motif = 0; motif < std::size(KnotworkCatalog::MOTIF_IDS);
           ++motif) {
        params.motif = motif;
        for (uint8_t sym = 0; sym < std::size(KnotworkCatalog::SYMMETRY_IDS);
             ++sym) {
          params.symmetry = sym;
          HS_EXPECT_GT(check_seam_free(params), uint16_t{0});
        }
      }
    }
  }

  // Cube 2-port parallel has 6 great-circle loops; dodecahedron has 12 5-loops;
  // both collapse to 1 class under TOPOLOGY_ID.
  params.ports = static_cast<uint8_t>(KnotworkPorts::TWO);
  params.symmetry = static_cast<uint8_t>(KnotworkSymmetry::SYMMETRIC);
  params.motif = static_cast<uint8_t>(KnotworkMotif::PARALLEL);
  params.weave = 1.0f;
  for (auto [solid, expected_loops] :
       std::array{std::pair{KnotworkSolid::CUBE, uint16_t{6}},
                  std::pair{KnotworkSolid::DODECAHEDRON, uint16_t{12}}}) {
    params.solid = static_cast<uint8_t>(solid);
    params.output = static_cast<uint8_t>(KnotworkOutput::STRAND_ID);
    HS_EXPECT_EQ(check_seam_free(params), expected_loops);
    params.output = static_cast<uint8_t>(KnotworkOutput::TOPOLOGY_ID);
    HS_EXPECT_EQ(check_seam_free(params), uint16_t{1});
    const auto prep = SphereKnotwork::prepare(params);
    for (int i = 0; i < 64; ++i) {
      const auto s = SphereKnotwork::sample(
          SphereDirection::admit(math::fib_spiral(64, 0.37f, i)), prep);
      if (s.coverage > 0.0f)
        HS_EXPECT_EQ(s.value, 0.0f);
    }
  }

  // Dodecahedron 4-port FRAMED_ROSETTE: 20 vertex loops + 12 star loops (2 classes).
  params.solid = static_cast<uint8_t>(KnotworkSolid::DODECAHEDRON);
  params.ports = static_cast<uint8_t>(KnotworkPorts::FOUR);
  params.motif = static_cast<uint8_t>(KnotworkMotif::FRAMED_ROSETTE);
  params.output = static_cast<uint8_t>(KnotworkOutput::STRAND_ID);
  HS_EXPECT_EQ(check_seam_free(params), uint16_t{32});
  params.output = static_cast<uint8_t>(KnotworkOutput::TOPOLOGY_ID);
  HS_EXPECT_EQ(check_seam_free(params), uint16_t{2});

  // Dodecahedron 6-port TWISTED_ROPE: center band vs outer braided pair (2 classes).
  params.ports = static_cast<uint8_t>(KnotworkPorts::SIX);
  params.motif = static_cast<uint8_t>(KnotworkMotif::TWISTED_ROPE);
  params.output = static_cast<uint8_t>(KnotworkOutput::TOPOLOGY_ID);
  HS_EXPECT_EQ(check_seam_free(params), uint16_t{2});

  // Truncated icosahedron RINGED_STAR separates pentagon rings, hexagon rings, and weave.
  params.solid = static_cast<uint8_t>(KnotworkSolid::TRUNCATED_ICOSAHEDRON);
  params.ports = static_cast<uint8_t>(KnotworkPorts::TWO);
  params.motif = static_cast<uint8_t>(KnotworkMotif::RINGED_STAR);
  params.output = static_cast<uint8_t>(KnotworkOutput::TOPOLOGY_ID);
  HS_EXPECT_GE(check_seam_free(params), uint16_t{3});
  {
    const auto prep = SphereKnotwork::prepare(params);
    const auto &table = *prep.table;
    const auto &ids = *prep.strand_ids;
    uint16_t pent_ring = 0xFFFFu;
    uint16_t hex_ring = 0xFFFFu;
    for (uint8_t f = 0; f < table.face_count; ++f) {
      if (table.faces[f].sides == 5) {
        if (pent_ring == 0xFFFFu)
          pent_ring = ids.ring_ids[f];
        HS_EXPECT_EQ(ids.ring_ids[f], pent_ring);
      } else if (table.faces[f].sides == 6) {
        if (hex_ring == 0xFFFFu)
          hex_ring = ids.ring_ids[f];
        HS_EXPECT_EQ(ids.ring_ids[f], hex_ring);
      }
    }
    HS_EXPECT_NE(pent_ring, hex_ring);
  }

  // Geometric seam check on TWISTED_ROPE: samples just either side of an edge port match.
  params.solid = static_cast<uint8_t>(KnotworkSolid::DODECAHEDRON);
  params.ports = static_cast<uint8_t>(KnotworkPorts::FOUR);
  params.motif = static_cast<uint8_t>(KnotworkMotif::TWISTED_ROPE);
  params.output = static_cast<uint8_t>(KnotworkOutput::STRAND_ID);
  params.line_thickness = 0.08f;
  params.line_softness = 0.01f;
  {
    const auto prep = SphereKnotwork::prepare(params);
    const auto &table = *prep.table;
    const auto &poly = (*table.polygons)[5 - MIN_POLYGON_SIDES];
    const PolygonEdgeTwin twin = table.twins[table.face_he_offset[0] + 0];
    for (int slot = 0; slot < 4; ++slot) {
      const FacePoint2D p_a = polygon_port(poly, 0, slot, 4);
      const auto &n_a = poly.normals[0];
      const FacePoint2D q_a{p_a.x + n_a.x * 0.01f, p_a.y + n_a.y * 0.01f};
      const FacePoint2D p_b = polygon_port(poly, twin.edge, 3 - slot, 4);
      const auto &n_b = poly.normals[twin.edge];
      const FacePoint2D q_b{p_b.x + n_b.x * 0.01f, p_b.y + n_b.y * 0.01f};
      const auto s_a =
          SphereKnotwork::sample(knotwork_face_ray(table.faces[0], q_a), prep);
      const auto s_b = SphereKnotwork::sample(
          knotwork_face_ray(table.faces[twin.face], q_b), prep);
      HS_EXPECT_GT(s_a.coverage, 0.9f);
      HS_EXPECT_GT(s_b.coverage, 0.9f);
      HS_EXPECT_NEAR(s_a.value, s_b.value, 1.0e-5f);
    }
  }
}

/** @brief Overlapping knotwork strands composite RGB via blend_alpha rather than scalar midpoint. */
inline void test_shader_chain_knotwork_overlapping_strands_blend_rgb() {
  using Model = In::Op::SampleSphericalKnotwork;
  Model::Params params{};
  params.solid = static_cast<uint8_t>(Pattern::KnotworkSolid::DODECAHEDRON);
  params.ports = static_cast<uint8_t>(Pattern::KnotworkPorts::SIX);
  params.motif = static_cast<uint8_t>(Pattern::KnotworkMotif::TWISTED_ROPE);
  params.weave = 1.0f;
  params.line_thickness = 0.08f;
  params.line_softness = 0.08f;
  params.output = static_cast<uint8_t>(Pattern::KnotworkOutput::TOPOLOGY_ID);
  auto model_state = std::make_unique<Model::State>();
  const auto prepared = Model::prepare({}, params, *model_state);

  {
    using namespace Pattern;
    SphereKnotwork::Params cube;
    cube.solid = static_cast<uint8_t>(KnotworkSolid::CUBE);
    cube.curve = static_cast<uint8_t>(KnotworkCurve::ISLAMIC);
    cube.center = static_cast<uint8_t>(KnotworkCenter::RING);
    cube.output = static_cast<uint8_t>(KnotworkOutput::STRAND_ID);
    cube.weave = 1.0f / 3.0f;
    cube.line_thickness = 0.125f;
    cube.line_softness = 0.01f;
    const auto view = SphereKnotwork::prepare(cube);
    const auto normal =
        (*view.table->polygons)[4 - knotwork_detail::MIN_POLYGON_SIDES]
            .normals[0];
    for (float delta : {-0.005f, 0.005f}) {
      const float r =
          0.5f * tanf(0.5f * (atanf(0.55f) + atanf(0.8725f)) + delta);
      const auto hit = SphereKnotwork::sample(
          knotwork_face_ray(view.table->faces[0], {normal.x * r, normal.y * r}),
          view);
      HS_EXPECT_NE(hit.value, hit.under_value);
      HS_EXPECT_NEAR(hit.coverage, 0.5f, 1e-5f);
      HS_EXPECT_NEAR((1.0f - hit.coverage) * hit.under_coverage, 0.5f, 1e-5f);
    }
  }

  // Find a sphere ray on a soft crossing fringe between band 0 and band 1.
  PB::LayeredFieldSample overlap{};
  bool found = false;
  for (int i = 0; i < 4096 && !found; ++i) {
    const auto dir = math::fib_spiral(4096, 0.41f, i);
    const auto s = Model::run({dir, 0.0f}, {}, params, prepared);
    if (s.under_coverage() > 0.05f && s.coverage > 0.05f &&
        s.coverage < 0.95f &&
        ((s.value < 0.2f && s.under_value() > 0.8f) ||
         (s.value > 0.8f && s.under_value() < 0.2f))) {
      overlap = s;
      found = true;
    }
  }
  HS_EXPECT_TRUE(found);

  // Palette: 0.0 = pure red, 0.5 = pure green, 1.0 = pure blue.
  // True RGB over-blending of red and blue must keep green == 0.
  struct ThreeBandPalette {
    Color4 get(float t) const {
      if (t < 0.25f)
        return Color4(Pixel(65535, 0, 0), 1.0f);
      if (t < 0.75f)
        return Color4(Pixel(0, 65535, 0), 1.0f);
      return Color4(Pixel(0, 0, 65535), 1.0f);
    }
  };
  alignas(std::max_align_t)
      uint8_t storage[BakedPalette::required_arena_bytes()];
  Arena arena(storage, sizeof(storage));
  BakedPaletteStorage baked;
  baked.bake(arena, ThreeBandPalette{});
  const BakedPalette view = baked;
  PB::Color::GeneratedPaletteState state{};
  state.mapping.exact = static_cast<uint8_t>(PB::Color::PaletteMapping::LINEAR);
  state.palette = &view;
  state.mapping_frequency = 1.0f;
  state.opacity_low = 1.0f;
  state.opacity_high = 1.0f;
  state.brightness_bottom = 1.0f;
  state.brightness_top = 1.0f;

  const auto color_sample = PB::Color::apply_generated_palette(overlap, state);
  const Color4 finished = PB::Color::finish(color_sample);
  const float expected_alpha =
      overlap.coverage + overlap.under_coverage() * (1.0f - overlap.coverage);
  HS_EXPECT_NEAR(finished.alpha, expected_alpha, 1.0e-5f);
  HS_EXPECT_EQ(finished.color.g, uint16_t{0});
  HS_EXPECT_GT(finished.color.r, uint16_t{0});
  HS_EXPECT_GT(finished.color.b, uint16_t{0});
}

/** @brief Crossing diamonds keep a consistent top strand across their core and non-crossing bands cast no shadow. */
inline void test_shader_chain_knotwork_crossing_core_order() {
  using namespace Pattern;
  using namespace Pattern::knotwork_detail;

  struct Case {
    KnotworkSolid solid;
    KnotworkPorts ports;
    KnotworkCurve curve;
    KnotworkMotif motif;
    float weave;
    float thickness;
    float softness;
  };
  const Case cases[] = {
      {KnotworkSolid::TRUNCATED_OCTAHEDRON, KnotworkPorts::FOUR,
       KnotworkCurve::ISLAMIC, KnotworkMotif::COUNTER_WEAVE, 1.0f, 0.08657895f,
       0.25f},
      {KnotworkSolid::TRUNCATED_OCTAHEDRON, KnotworkPorts::FOUR,
       KnotworkCurve::GOTHIC, KnotworkMotif::COUNTER_WEAVE, 0.8976608f,
       0.08657895f, 0.25f},
      {KnotworkSolid::ICOSAHEDRON, KnotworkPorts::FOUR, KnotworkCurve::ISLAMIC,
       KnotworkMotif::HELIX_BRAID, 0.862573f, 0.071783f, 0.25f},
  };

  int checked_diamonds = 0;
  for (const Case &c : cases) {
    SphereKnotwork::Params params{};
    params.output = static_cast<uint8_t>(KnotworkOutput::PHASE);
    params.solid = static_cast<uint8_t>(c.solid);
    params.ports = static_cast<uint8_t>(c.ports);
    params.curve = static_cast<uint8_t>(c.curve);
    params.motif = static_cast<uint8_t>(c.motif);
    params.weave = c.weave;
    params.line_thickness = c.thickness;
    params.line_softness = c.softness;
    const auto prepared = SphereKnotwork::prepare(params);

    std::array<bool, MAX_POLYGON_SIDES + 1> seen_sides{};
    for (uint8_t f = 0; f < prepared.table->face_count; ++f) {
      const auto &face = prepared.table->faces[f];
      if (seen_sides[face.sides])
        continue;
      seen_sides[face.sides] = true;

      const auto &polygon =
          (*prepared.table->polygons)[face.sides - MIN_POLYGON_SIDES];
      const auto &face_weave = *prepared.weaves[prepared.face_weave[f]];
      const int strand_count = face.sides * face_weave.shape.bands;
      FaceWeave::Lines strands{};
      face_weave.fill_centerlines(polygon, strands);

      const auto inside_face = [&](FacePoint2D pt) {
        for (int edge = 0; edge < face.sides; ++edge) {
          const auto v = polygon.vertices[edge];
          const auto n = polygon.normals[edge];
          if ((pt.x - v.x) * n.x + (pt.y - v.y) * n.y <= 1.0e-4f)
            return false;
        }
        return true;
      };

      for (int i = 0; i < strand_count; ++i) {
        for (int j = i + 1; j < strand_count; ++j) {
          if (face_weave.shape.nested_returns(i, j))
            continue;
          for (int m = 0; m < strands[i].segments; ++m) {
            const auto a = strands[i].points[m];
            const auto b = strands[i].points[m + 1];
            for (int n = 0; n < strands[j].segments; ++n) {
              const float local_t = crossing_parameter(
                  a, b, strands[j].points[n], strands[j].points[n + 1]);
              if (local_t < 0.0f)
                continue;
              const FacePoint2D center{a.x + (b.x - a.x) * local_t,
                                       a.y + (b.y - a.y) * local_t};
              if (!inside_face(center))
                continue;
              const float h_over_edge =
                  prepared.table
                      ->side_h_over_edge[face.sides - MIN_POLYGON_SIDES];
              const math::Vector center_u =
                  math::gnomonic_lift(center.x, center.y, h_over_edge);
              const float ti =
                  dist_polyline_sphere(center_u, strands[i], h_over_edge).t;
              const float tj =
                  dist_polyline_sphere(center_u, strands[j], h_over_edge).t;
              if (fabsf(ti - tj) < 0.02f)
                continue;
              bool isolated = true;
              for (int k = 0; k < strand_count; ++k) {
                if (k != i && k != j &&
                    dist_polyline_sphere(center_u, strands[k], h_over_edge)
                            .dist <= prepared.shadow_limit + 0.025f) {
                  isolated = false;
                  break;
                }
              }
              if (!isolated)
                continue;

              const auto center_sample = SphereKnotwork::sample(
                  knotwork_face_ray(face, center), prepared);
              const bool i_top = fabsf(center_sample.value - ti) < 1.0e-4f;
              const bool j_top = fabsf(center_sample.value - tj) < 1.0e-4f;
              HS_EXPECT_TRUE(i_top != j_top);
              const int winner = i_top ? i : j;

              const float step = face_weave.relax_radius * 0.28f;
              for (int ox = -1; ox <= 1; ++ox) {
                for (int oy = -1; oy <= 1; ++oy) {
                  const FacePoint2D pt{center.x + static_cast<float>(ox) * step,
                                       center.y +
                                           static_cast<float>(oy) * step};
                  if (!inside_face(pt))
                    continue;
                  const math::Vector pt_u =
                      math::gnomonic_lift(pt.x, pt.y, h_over_edge);
                  if (dist_polyline_sphere(pt_u, strands[i], h_over_edge)
                              .dist >= prepared.outer * 0.7f ||
                      dist_polyline_sphere(pt_u, strands[j], h_over_edge)
                              .dist >= prepared.outer * 0.7f)
                    continue;
                  bool near_third = false;
                  for (int k = 0; k < strand_count; ++k) {
                    if (k != i && k != j &&
                        dist_polyline_sphere(pt_u, strands[k], h_over_edge)
                                .dist <= prepared.shadow_limit) {
                      near_third = true;
                      break;
                    }
                  }
                  if (near_third)
                    continue;
                  const float expected_t =
                      dist_polyline_sphere(pt_u, strands[winner], h_over_edge)
                          .t;
                  const float other_t =
                      dist_polyline_sphere(pt_u, strands[i_top ? j : i],
                                           h_over_edge)
                          .t;
                  if (fabsf(expected_t - other_t) < 0.02f)
                    continue;
                  const auto s = SphereKnotwork::sample(
                      knotwork_face_ray(face, pt), prepared);
                  HS_EXPECT_NEAR(s.value, expected_t, 5.0e-4f);
                  ++checked_diamonds;
                }
              }
            }
          }
        }
      }
    }
  }
  HS_EXPECT_GT(checked_diamonds, 20);

  // Adjacent non-crossing strands must not cast an underpass shadow on each
  // other.
  SphereKnotwork::Params parallel_params{};
  parallel_params.solid = static_cast<uint8_t>(KnotworkSolid::DODECAHEDRON);
  parallel_params.ports = static_cast<uint8_t>(KnotworkPorts::FOUR);
  parallel_params.curve = static_cast<uint8_t>(KnotworkCurve::CELTIC);
  parallel_params.motif = static_cast<uint8_t>(KnotworkMotif::PARALLEL);
  parallel_params.output = static_cast<uint8_t>(KnotworkOutput::PHASE);
  parallel_params.weave = 0.5f;
  parallel_params.line_thickness = 0.25f;
  parallel_params.line_softness = 0.12f;
  const auto prepared = SphereKnotwork::prepare(parallel_params);
  const auto &face = prepared.table->faces[0];
  const auto &polygon =
      (*prepared.table->polygons)[face.sides - MIN_POLYGON_SIDES];
  const auto &face_weave = *prepared.weaves[prepared.face_weave[0]];
  FaceWeave::Lines strands{};
  face_weave.fill_centerlines(polygon, strands);
  const int strand_count = face.sides * face_weave.shape.bands;

  const float parallel_h =
      prepared.table->side_h_over_edge[face.sides - MIN_POLYGON_SIDES];
  int checked_parallel = 0;
  for (int i = 1; i < strand_count; ++i) {
    if ((face_weave.crosses[0] & (uint32_t{1} << i)) != 0u)
      continue;
    for (int sample_k = 1; sample_k < 20; ++sample_k) {
      const float frac = static_cast<float>(sample_k) * 0.05f;
      const int seg = static_cast<int>(frac * strands[0].segments);
      const float seg_u = frac * static_cast<float>(strands[0].segments) - seg;
      const auto p0 = strands[0].points[seg];
      const auto p1 = strands[0].points[seg + 1];
      const FacePoint2D pt{p0.x + (p1.x - p0.x) * seg_u,
                           p0.y + (p1.y - p0.y) * seg_u};
      const math::Vector pt_u = math::gnomonic_lift(pt.x, pt.y, parallel_h);
      if (dist_polyline_sphere(pt_u, strands[i], parallel_h).dist >=
          prepared.shadow_limit)
        continue;
      bool extra_near = false;
      for (int k = 0; k < strand_count; ++k) {
        if (k == 0 || k == i)
          continue;
        if (dist_polyline_sphere(pt_u, strands[k], parallel_h).dist <=
            prepared.shadow_limit) {
          extra_near = true;
          break;
        }
      }
      if (extra_near)
        continue;
      const auto s =
          SphereKnotwork::sample(knotwork_face_ray(face, pt), prepared);
      HS_EXPECT_GT(s.coverage, 0.99f);
      ++checked_parallel;
    }
  }
  HS_EXPECT_GT(checked_parallel, 0);

  // Vertex crossings (ports == FOUR over 5-segment curves) must alternate
  // reciprocally without drops or duplicate FIRST_SPLITs.
  const Case vertex_cases[] = {
      {KnotworkSolid::CUBE, KnotworkPorts::FOUR, KnotworkCurve::ISLAMIC,
       KnotworkMotif::PARALLEL, 1.0f, 0.08657895f, 0.25f},
      {KnotworkSolid::TRUNCATED_OCTAHEDRON, KnotworkPorts::FOUR,
       KnotworkCurve::ISLAMIC, KnotworkMotif::COUNTER_WEAVE, 1.0f, 0.08657895f,
       0.25f},
  };
  for (const Case &c : vertex_cases) {
    int visited = 0;
    SphereKnotwork::Params vp{};
    vp.output = static_cast<uint8_t>(KnotworkOutput::PHASE);
    vp.solid = static_cast<uint8_t>(c.solid);
    vp.ports = static_cast<uint8_t>(c.ports);
    vp.curve = static_cast<uint8_t>(c.curve);
    vp.motif = static_cast<uint8_t>(c.motif);
    vp.weave = c.weave;
    vp.line_thickness = c.thickness;
    vp.line_softness = c.softness;
    const auto vprep = SphereKnotwork::prepare(vp);
    std::array<bool, MAX_POLYGON_SIDES + 1> seen_sides{};
    for (uint8_t f = 0; f < vprep.table->face_count; ++f) {
      const auto &face = vprep.table->faces[f];
      if (seen_sides[face.sides])
        continue;
      seen_sides[face.sides] = true;
      const auto &poly =
          (*vprep.table->polygons)[face.sides - MIN_POLYGON_SIDES];
      const auto &fw = *vprep.weaves[vprep.face_weave[f]];
      const int bands = fw.shape.bands;
      FaceWeave::Lines fstrands{};
      fw.fill_centerlines(poly, fstrands);
      for (int band = 0; band < bands; ++band) {
        const RibbonPolyline orig = fw.shape.polyline(poly, band);
        HS_EXPECT_EQ(fw.canonical[band].segments, MAX_STRAND_SEGMENTS);
        HS_EXPECT_NEAR(fw.canonical[band].points[0].x, orig.points[0].x,
                       1.0e-5f);
        HS_EXPECT_NEAR(fw.canonical[band].points[0].y, orig.points[0].y,
                       1.0e-5f);
        HS_EXPECT_NEAR(fw.canonical[band].points[MAX_STRAND_SEGMENTS].x,
                       orig.points[MAX_STRAND_SEGMENTS].x, 1.0e-5f);
        HS_EXPECT_NEAR(fw.canonical[band].points[MAX_STRAND_SEGMENTS].y,
                       orig.points[MAX_STRAND_SEGMENTS].y, 1.0e-5f);
        for (int i = 1; i < MAX_STRAND_SEGMENTS; ++i) {
          const FacePoint2D p = fw.canonical[band].points[i];
          for (int e = 0; e < face.sides; ++e) {
            const float d = p.x * poly.normals[e].x + p.y * poly.normals[e].y;
            HS_EXPECT_GT(d, -poly.inradius - 1.0e-5f);
          }
        }

        uint32_t seen_mask = 0u;
        bool expected_over = (band & 1) == 0;
        fw.visit_crossings(
            fstrands, poly, band,
            [&](float t, float cx, float cy, int other, bool is_over) {
              ++visited;
              HS_EXPECT_EQ(is_over, expected_over);
              expected_over = !expected_over;
              seen_mask |= (uint32_t{1} << other);
              HS_EXPECT_NE(fw.crosses[band] & (uint32_t{1} << other), 0u);

              const FacePoint2D pt{cx, cy};
              const float z_self = fw.sample_z(band, t);
              if (is_over)
                HS_EXPECT_GT(z_self, 0.35f);
              else
                HS_EXPECT_LT(z_self, -0.35f);

              const int ob = other % bands;
              const float t_other = dist_polyline(pt, fstrands[other]).t;
              const float z_other = fw.sample_z(ob, t_other);
              if (is_over)
                HS_EXPECT_GT(z_self, z_other + 0.5f);
              else
                HS_EXPECT_GT(z_other, z_self + 0.5f);

              if (c.solid == KnotworkSolid::TRUNCATED_OCTAHEDRON &&
                  face.sides == 6) {
                const float h_e =
                    vprep.table
                        ->side_h_over_edge[face.sides - MIN_POLYGON_SIDES];
                const math::Vector pt_u = math::gnomonic_lift(pt.x, pt.y, h_e);
                const float t_self_s =
                    dist_polyline_sphere(pt_u, fstrands[band], h_e).t;
                const float t_other_s =
                    dist_polyline_sphere(pt_u, fstrands[other], h_e).t;
                const auto s =
                    SphereKnotwork::sample(knotwork_face_ray(face, pt), vprep);
                HS_EXPECT_GT(s.coverage, 0.5f);
                bool isolated = true;
                for (int k = 0; k < face.sides * bands; ++k) {
                  if (k != band && k != other &&
                      dist_polyline_sphere(pt_u, fstrands[k], h_e).dist <
                          vprep.outer) {
                    isolated = false;
                    break;
                  }
                }
                if (isolated) {
                  HS_EXPECT_NEAR(s.value, is_over ? t_self_s : t_other_s,
                                 0.02f);
                }
              }
            });
        HS_EXPECT_EQ(fw.crosses[band], seen_mask);
      }
    }
    HS_EXPECT_GT(visited, 0);
  }
}

/** @brief Checks that matching quad-edge strand centers share a sphere ray.
 * @param table Quad geometry and projective maps.
 * @param density Cells per quad edge. */
inline void
check_truchet_quad_edge_centers(const Pattern::QuadSolidTable &table,
                                int density) {
  const auto direction = [&](uint8_t face, int edge, float t) {
    const math::UnitSquarePoint uv[] = {
        {t, 0.0f}, {1.0f, t}, {1.0f - t, 1.0f}, {0.0f, 1.0f - t}};
    const auto &q = table.quads[face];
    const auto ray =
        math::cross(q.hu - q.hw * uv[edge].u, q.hv - q.hw * uv[edge].v);
    return (math::dot(ray, q.hw) < 0.0f ? ray * -1.0f : ray).normalized();
  };

  int matching_edges = 0;
  for (uint8_t a = 0; a < table.quad_count; ++a) {
    for (int edge_a = 0; edge_a < 4; ++edge_a) {
      const auto start = direction(a, edge_a, 0.0f);
      const auto end = direction(a, edge_a, 1.0f);
      for (uint8_t b = a + 1u; b < table.quad_count; ++b) {
        for (int edge_b = 0; edge_b < 4; ++edge_b) {
          if ((start - direction(b, edge_b, 1.0f)).length() > 0.01f ||
              (end - direction(b, edge_b, 0.0f)).length() > 0.01f)
            continue;
          ++matching_edges;
          for (int cell = 0; cell < density; ++cell) {
            const float t =
                (static_cast<float>(cell) + 0.5f) / static_cast<float>(density);
            HS_EXPECT_LT(
                (direction(a, edge_a, t) - direction(b, edge_b, 1.0f - t))
                    .length(),
                1.0e-5f);
          }
        }
      }
    }
  }
  HS_EXPECT_EQ(matching_edges, 2 * table.quad_count);
}

/** @brief Strands align and alternate across shared quad edges at odd and even densities. */
inline void test_shader_chain_truchet_weave_across_cube_edges() {
  using Model = In::Op::SampleSphericalTruchet;
  Model::Params params{};
  params.output = static_cast<uint8_t>(Pattern::SphereTruchetOutput::PHASE);
  params.weave = 1.0f;
  params.line_thickness = 0.14f;
  params.line_softness = 0.04f;
  const float samples[] = {0.36f};
  for (const float density : {3.0f, 4.0f}) {
    HS_CONTEXT("cube grid density", static_cast<int>(density));
    params.density = density;
    const auto prepared = Model::prepare({}, params, {});
    const auto under = [&](const math::Vector &direction) {
      const auto face = math::project_equiangular_cube_face(direction);
      const bool perpendicular_u = fabsf(face.u - 0.5f) > fabsf(face.v - 0.5f);
      const auto tap = [&](float coordinate, bool perpendicular) {
        const float offset =
            perpendicular ? (coordinate < 0.5f ? 0.45f : 0.55f) : 0.5f;
        const float cell = floorf(coordinate * density);
        return tanf(((cell + offset) * (2.0f / density) - 1.0f) *
                    (math::PI_F / 4.0f));
      };
      const auto point =
          math::cube_face_point(face.face, tap(face.u, perpendicular_u),
                                tap(face.v, !perpendicular_u))
              .normalized();
      const auto sampled = Model::run({point, 0.0f}, {}, params, prepared);
      HS_EXPECT_GT(sampled.coverage, 0.99f);
      return fabsf(sampled.value - 0.5f) < 0.02f;
    };
    for_each_cube_edge_straddle(1.0e-4f, samples, true,
                                [&](const auto &a, const auto &b) {
                                  HS_EXPECT_NE(under(a), under(b));
                                });
  }
  // Verify crossing parity alternates across shared quad edges on every
  // non-cube quad solid at both odd (3) and even (4) densities.
  for (uint8_t solid = 1; solid < std::size(Pattern::QUAD_GRID_SOLID_IDS);
       ++solid) {
    HS_CONTEXT("quad_weave_solid", static_cast<int>(solid));
    const auto *tbl =
        Pattern::quad_solid_table(static_cast<Pattern::QuadGridSolid>(solid));
    for (int density : {3, 4}) {
      HS_CONTEXT("quad_weave_density", density);
      check_truchet_quad_edge_centers(*tbl, density);
      int straddles = 0;
      for (int i = 0; i < 8192; ++i) {
        const math::Vector d = math::fib_spiral(8192, 0.41f, i);
        const math::Vector tangent =
            math::cross(d, fabsf(d.y) < 0.9f ? math::Vector(0.0f, 1.0f, 0.0f)
                                             : math::Vector(1.0f, 0.0f, 0.0f))
                .normalized();
        const math::Vector a = (d - tangent * 1.0e-3f).normalized();
        const math::Vector b = (d + tangent * 1.0e-3f).normalized();
        const auto ca = Pattern::project_quad_solid_grid(a, tbl, density);
        const auto cb = Pattern::project_quad_solid_grid(b, tbl, density);
        if (ca.face == cb.face)
          continue;
        // Skip near quad corners where both u and v are near 0 or 1.
        const auto fa = Pattern::project_quad_solid_face(a, tbl);
        const auto fb = Pattern::project_quad_solid_face(b, tbl);
        const bool a_on_u = fminf(fa.u, 1.0f - fa.u) < 0.02f;
        const bool a_on_v = fminf(fa.v, 1.0f - fa.v) < 0.02f;
        const bool b_on_u = fminf(fb.u, 1.0f - fb.u) < 0.02f;
        const bool b_on_v = fminf(fb.v, 1.0f - fb.v) < 0.02f;
        if (a_on_u == a_on_v || b_on_u == b_on_v)
          continue;
        // Skip oblique crossings that also straddle an interior cell boundary.
        const float a_run = a_on_u ? ca.fy : ca.fx;
        const float b_run = b_on_u ? cb.fy : cb.fx;
        if (fabsf(a_run - 0.5f) > 0.35f || fabsf(b_run - 0.5f) > 0.35f)
          continue;
        // Strand crossing the shared edge is horizontal on A iff a_on_u.
        const bool a_h_over = ((ca.cell_x + ca.cell_y + ca.parity) & 1u) == 0u;
        const bool b_h_over = ((cb.cell_x + cb.cell_y + cb.parity) & 1u) == 0u;
        const bool a_strand_over = a_on_u ? a_h_over : !a_h_over;
        const bool b_strand_over = b_on_u ? b_h_over : !b_h_over;
        HS_EXPECT_NE(a_strand_over, b_strand_over);
        ++straddles;
      }
      HS_EXPECT_GT(straddles, 5);
    }
  }
}

/** @brief Strand ID tables distinguish distinct solids at a reused cache address. */
inline void test_shader_chain_knotwork_id_cache_solid_key() {
  using Model = In::Op::SampleSphericalKnotwork;
  using namespace Pattern;
  auto cached = std::make_unique<Model::State>();
  auto fresh = std::make_unique<Model::State>();
  Model::Params params;
  params.weave = 0.27f;
  params.output = static_cast<uint8_t>(KnotworkOutput::STRAND_ID);
  params.solid = static_cast<uint8_t>(KnotworkSolid::OCTAHEDRON);
  const auto first = Model::prepare({}, params, *cached);
  params.solid = static_cast<uint8_t>(KnotworkSolid::CUBE);
  Model::prepare({}, params, *cached);
  params.solid = static_cast<uint8_t>(KnotworkSolid::TRUNCATED_TETRAHEDRON);
  const auto actual = Model::prepare({}, params, *cached);
  const auto expected = Model::prepare({}, params, *fresh);
  HS_EXPECT_EQ(actual.table, first.table);
  HS_EXPECT_EQ(actual.strand_ids->id_count, expected.strand_ids->id_count);
  HS_EXPECT_TRUE(std::equal(actual.strand_ids->strand_ids.begin(),
                            actual.strand_ids->strand_ids.begin() +
                                actual.table->half_edge_count,
                            expected.strand_ids->strand_ids.begin()));
}

/** @brief The two sides of a spiral port share a tangent and ribbon width. */
inline void test_shader_chain_knotwork_port_coverage() {
  using Model = In::Op::SampleSphericalKnotwork;
  using namespace Pattern;
  using namespace Pattern::knotwork_detail;
  auto state = std::make_unique<Model::State>();
  Model::Params p;
  p.solid = static_cast<uint8_t>(KnotworkSolid::DODECAHEDRON);
  for (const auto ports : {KnotworkPorts::TWO, KnotworkPorts::SIX}) {
    const bool basket = ports == KnotworkPorts::SIX;
    HS_CONTEXT(basket ? "basketry" : "triskele");
    p.ports = static_cast<uint8_t>(ports);
    p.motif = static_cast<uint8_t>(basket ? KnotworkMotif::BASKETRY
                                          : KnotworkMotif::TRISKELE);
    p.curve = static_cast<uint8_t>(KnotworkCurve::SPIRAL);
    p.weave = 0.687134f;
    p.line_thickness = 0.07178f;
    p.line_softness = 0.25f;
    const auto view = Model::prepare({}, p, *state);
    const auto &table = *view.table;
    const auto &face = table.faces[0];
    const auto &polygon = (*table.polygons)[face.sides - MIN_POLYGON_SIDES];
    const auto &weave = *view.weaves[view.face_weave[0]];

    const auto chord = [&](const auto &line, int i, int step, int edge) {
      const auto a = line.points[i], b = line.points[i + step];
      const auto n = polygon.normals[edge];
      return FacePoint2D{(b.x - a.x) * n.x + (b.y - a.y) * n.y,
                         (b.x - a.x) * n.y - (b.y - a.y) * n.x};
    };
    const auto start = chord(weave.canonical[0], 0, 1, 0);
    const int incoming = weave.shape.bands - 1;
    const auto &line = weave.canonical[incoming];
    const auto end =
        chord(line, line.segments, -1, weave.shape.skip_for(incoming));
    HS_EXPECT_NEAR(start.x, end.x, 1.0e-6f);
    HS_EXPECT_NEAR(start.y, end.y, 1.0e-6f);
    HS_EXPECT_GT(fabsf(start.y), 0.05f);

    const auto *grid = view.grids[view.face_weave[0]];
    HS_EXPECT_TRUE(grid && grid->grid_valid);
    auto scan = view;
    scan.grids = {};
    for (int edge = 0; edge < face.sides; ++edge) {
      const auto a = polygon.vertices[edge], b = polygon.vertices[edge + 1];
      const auto n = polygon.normals[edge];
      const auto coverage = [&](const auto &prepared, float u, float h) {
        const FacePoint2D q{a.x + u * (b.x - a.x) + h * n.x,
                            a.y + u * (b.y - a.y) + h * n.y};
        return SphereKnotwork::sample(knotwork_face_ray(face, q), prepared)
            .coverage;
      };
      // The outer shoulder used to drop from 61% to 5% across this edge.
      constexpr float eps = 1.0e-5f;
      if (!basket)
        HS_EXPECT_GT(coverage(view, 0.395f, -eps), 0.2f);
      for (int i = 20; i <= 180; ++i) {
        const float u = static_cast<float>(i) / 200.0f;
        const float inside = coverage(view, u, eps);
        HS_EXPECT_NEAR(inside, coverage(view, u, -eps), 0.002f);
        HS_EXPECT_NEAR(inside, coverage(scan, u, eps), 0.0001f);
        HS_EXPECT_NEAR(inside, coverage(scan, u, -eps), 0.002f);
      }
    }
  }
}

/** @brief Mixed polygon routes share endpoint phases across band reversals. */
inline void test_shader_chain_knotwork_ornaments() {
  using namespace Pattern;
  using namespace Pattern::knotwork_detail;
  SphereKnotwork::Params p;
  p.solid = static_cast<uint8_t>(KnotworkSolid::TRUNCATED_CUBOCTAHEDRON);
  p.ports = static_cast<uint8_t>(KnotworkPorts::SIX);
  p.motif = static_cast<uint8_t>(KnotworkMotif::LOTUS);
  p.small_motif = 1 + static_cast<uint8_t>(KnotworkMotif::BASKETRY);
  p.middle_motif = 1 + static_cast<uint8_t>(KnotworkMotif::RINGED_STAR);
  p.middle_curve = 1 + static_cast<uint8_t>(KnotworkCurve::SPIRAL);
  p.small_curve = 1 + static_cast<uint8_t>(KnotworkCurve::SERPENTINE);
  auto cache = std::make_unique<SphereKnotwork::MetricCache>();
  const auto view = SphereKnotwork::prepare(p);
  const auto &table = *view.table;
  const auto &metrics = cache->prepare(view);
  for (int f = 0; f < table.face_count; ++f) {
    const auto &shape = view.weaves[view.face_weave[f]]->shape;
    HS_EXPECT_TRUE(shape.motif == (shape.sides == 4 ? KnotworkMotif::BASKETRY
                                   : shape.sides == 6
                                       ? KnotworkMotif::RINGED_STAR
                                       : KnotworkMotif::LOTUS));
    HS_EXPECT_TRUE(shape.curve == (shape.sides == 4 ? KnotworkCurve::SERPENTINE
                                   : shape.sides == 6 ? KnotworkCurve::SPIRAL
                                                      : KnotworkCurve::CELTIC));
    for (int s = 0; s < shape.sides; ++s) {
      for (int b = 0; b < shape.bands; ++b) {
        const auto twin = table.twins[table.face_he_offset[f] +
                                      (s + shape.skip_for(b)) % shape.sides];
        const int band = shape.is_twisted() ? shape.bands - 1 - b : b;
        const int n = view.weaves[view.face_weave[f]]->canonical[b].segments;
        const auto end = metrics.ribbon(view, f, s, b, {n, 0.0f});
        const auto start =
            metrics.ribbon(view, twin.face, twin.edge, band, {0, 0.0f});
        HS_EXPECT_EQ(end.loop, start.loop);
        HS_EXPECT_EQ(end.progress, start.progress);
        HS_EXPECT_EQ(end.distance, start.distance);
        HS_EXPECT_TRUE(metrics.ribbon(view, f, s, b, {n / 2, 0.0f}).progress >
                       metrics.ribbon(view, f, s, b, {0, 0.0f}).progress);
      }
    }
  }
  const auto verify_arcs = [&](const SphereKnotwork::Prepared &prepared) {
    const auto &data = cache->prepare(prepared);
    const auto &solid = *prepared.table;
    std::vector<double> lengths(data.ribbon_loops);
    std::vector<bool> seen(data.ribbons);
    int loop = 0;
    for (int f = 0; f < solid.face_count; ++f) {
      const auto &shape = prepared.weaves[prepared.face_weave[f]]->shape;
      for (int s = 0; s < shape.sides; ++s) {
        for (int b = 0; b < shape.bands; ++b) {
          int face = f, side = s, band = b;
          const int first = (solid.face_he_offset[f] + s) * shape.bands + b;
          if (seen[first])
            continue;
          do {
            const auto &weave = *prepared.weaves[prepared.face_weave[face]];
            const auto &frame = solid.faces[face];
            const auto &line = weave.canonical[band];
            const auto &rot = (*solid.polygons)[frame.sides - MIN_POLYGON_SIDES]
                                  .rotations[side];
            const auto point = [&](int i) {
              const auto p = line.points[i];
              return knotwork_face_ray(frame, {p.x * rot.x - p.y * rot.y,
                                               p.x * rot.y + p.y * rot.x})
                  .value();
            };
            const int index =
                (solid.face_he_offset[face] + side) * shape.bands + band;
            HS_EXPECT_FALSE(seen[index]);
            seen[index] = true;
            for (int i = 0; i < line.segments; ++i) {
              const auto hit =
                  data.ribbon(prepared, face, side, band, {i, 0.0f});
              HS_EXPECT_EQ(hit.loop, static_cast<float>(loop));
              HS_EXPECT_EQ(hit.piece, static_cast<float>(index));
              HS_EXPECT_NEAR(hit.distance, lengths[loop],
                             1e-4 * data.loops[loop].length);
              HS_EXPECT_NEAR(hit.progress,
                             lengths[loop] / data.loops[loop].length, 1e-4);
              const auto a = point(i), b = point(i + 1);
              const auto frame = math::make_spherical_arc(a, b);
              for (float w : {0.25f, 0.5f, 0.75f}) {
                const auto q = (a * (1.0f - w) + b * w).normalized();
                // Moving off the great circle preserves the projected angle.
                const auto ray = (q + frame.normal * 0.04f).normalized();
                const auto partial = data.ribbon(
                    prepared, face, side, band, ArcHit::project(i, ray, frame));
                const float arc =
                    atan2f(math::cross(a, q).length(), math::dot(a, q));
                HS_EXPECT_NEAR(partial.distance, lengths[loop] + arc,
                               1e-4 * data.loops[loop].length);
              }
              const double dx = static_cast<double>(b.x) - a.x;
              const double dy = static_cast<double>(b.y) - a.y;
              const double dz = static_cast<double>(b.z) - a.z;
              lengths[loop] +=
                  2.0 * std::asin(0.5 * std::sqrt(dx * dx + dy * dy + dz * dz));
            }
            const int edge =
                (side + weave.shape.skip_for(band)) % weave.shape.sides;
            const auto twin = solid.twins[solid.face_he_offset[face] + edge];
            face = twin.face;
            side = twin.edge;
            if (weave.shape.is_twisted())
              band = shape.bands - 1 - band;
          } while (face != f || side != s || band != b);
          HS_EXPECT_NEAR(lengths[loop], data.loops[loop].length,
                         1e-4 * lengths[loop]);
          ++loop;
        }
      }
    }
    HS_EXPECT_EQ(loop, data.ribbon_loops);
  };
  verify_arcs(view);
  SphereKnotwork::Params maximal;
  maximal.solid =
      static_cast<uint8_t>(KnotworkSolid::TRUNCATED_ICOSIDODECAHEDRON);
  maximal.ports = static_cast<uint8_t>(KnotworkPorts::SIX);
  maximal.center = static_cast<uint8_t>(KnotworkCenter::CONCENTRIC);
  maximal.vertex = static_cast<uint8_t>(KnotworkVertex::MEDALLION);
  maximal.weave = 0.17f;
  const auto largest = SphereKnotwork::prepare(maximal);
  const auto &counts = cache->prepare(largest);
  HS_EXPECT_EQ(counts.ribbons + counts.count - counts.ribbon_loops, 1444);
  verify_arcs(largest);
  HS_EXPECT_EQ(cache->builds, 2u);
  maximal.output = static_cast<uint8_t>(KnotworkOutput::STRAND_ID);
  const auto identified = SphereKnotwork::prepare(maximal);
  HS_EXPECT_EQ(identified.strand_ids->id_count, counts.count);
  const auto &same = cache->prepare(identified);
  HS_EXPECT_EQ(&same, &counts);
  maximal.curve = static_cast<uint8_t>(KnotworkCurve::OGEE);
  const auto &other = cache->prepare(SphereKnotwork::prepare(maximal), &counts);
  HS_EXPECT_NE(&other, &counts);
  maximal.line_thickness *= 0.75f;
  cache->prepare(SphereKnotwork::prepare(maximal), &counts);
  HS_EXPECT_EQ(cache->builds, 4u);
  HS_EXPECT_EQ(counts.ribbons + counts.count - counts.ribbon_loops, 1444);

  {
    SphereKnotwork::Params loops;
    loops.output = static_cast<uint8_t>(KnotworkOutput::STRAND_ID);
    loops.center = static_cast<uint8_t>(KnotworkCenter::CONCENTRIC);
    loops.vertex = static_cast<uint8_t>(KnotworkVertex::MEDALLION);
    loops.line_thickness = 0.02f;
    loops.line_softness = 0.001f;
    const auto ornaments = SphereKnotwork::prepare(loops);
    const auto &solid = *ornaments.table;
    const auto &ids = *ornaments.strand_ids;
    const auto &weave = *ornaments.weaves[ornaments.face_weave[0]];
    const VertexFrame frame(solid, 0);
    const int vertices = ids.id_count - 2 * solid.vertex_count;
    for (int c = 0; c < 2; ++c) {
      const float r = weave.center_curve(c).radius;
      const float v = ornaments.vertex_weave->curves[c].radius;
      const float face_id = c ? vertices - solid.face_count : ids.ring_ids[0];
      bool center_hit = false, vertex_hit = false;
      for (int i = 0; i < 32; ++i) {
        const float phi = math::TWO_PI_F * i / 32;
        const float x = cosf(phi), y = sinf(phi);
        const auto center = SphereKnotwork::sample(
            knotwork_face_ray(solid.faces[0], {x * r, y * r}), ornaments);
        const auto ray =
            frame.axis * frame.depth + frame.x * (x * v) + frame.y * (y * v);
        const auto vertex = SphereKnotwork::sample(
            SphereDirection::admit(ray.normalized()), ornaments);
        center_hit |= center.coverage > 0.99f &&
                      center.under_coverage == 0.0f &&
                      fabsf(center.value - face_id * ids.inv_denom) < 1e-5f;
        vertex_hit |=
            vertex.coverage > 0.99f && vertex.under_coverage == 0.0f &&
            fabsf(vertex.value - (vertices + c) * ids.inv_denom) < 1e-5f;
      }
      HS_EXPECT_TRUE(center_hit);
      HS_EXPECT_TRUE(vertex_hit);
    }
  }

  // This weave has a 1.4 radian segment where chord and angular progress diverge.
  SphereKnotwork::Params long_arc;
  long_arc.solid = static_cast<uint8_t>(KnotworkSolid::TETRAHEDRON);
  long_arc.curve = static_cast<uint8_t>(KnotworkCurve::OGEE);
  long_arc.motif = static_cast<uint8_t>(KnotworkMotif::CHAINMAIL);
  long_arc.center = static_cast<uint8_t>(KnotworkCenter::NONE);
  long_arc.weave = 0.0f;
  long_arc.line_thickness = 0.25f;
  verify_arcs(SphereKnotwork::prepare(long_arc));

  auto weaves = std::make_unique<FaceWeaveCache>();
  auto solids = std::make_unique<PolygonSolidCache>();
  auto grids = std::make_unique<SectorGridCache>();
  {
    SphereKnotwork::Params mixed;
    mixed.solid = static_cast<uint8_t>(KnotworkSolid::CUBOCTAHEDRON);
    const auto fresh = SphereKnotwork::prepare(mixed);
    for (size_t i = 0; i < weaves->ticks.size(); ++i) {
      weaves->ticks[i] = static_cast<uint32_t>(i + 1);
      weaves->weaves[i].shape.sides = 5;
    }
    weaves->clock = UINT32_MAX;
    const auto wrapped = SphereKnotwork::prepare(mixed, *weaves, *solids);
    for (uint8_t f = 0; f < wrapped.table->face_count; ++f) {
      const auto &shape = wrapped.weaves[wrapped.face_weave[f]]->shape;
      HS_EXPECT_EQ(shape.sides, wrapped.table->faces[f].sides);
      HS_EXPECT_TRUE(shape == fresh.weaves[fresh.face_weave[f]]->shape);
    }
  }
  SphereKnotwork::Params probe;
  probe.ports = static_cast<uint8_t>(KnotworkPorts::SIX);
  probe.motif = static_cast<uint8_t>(KnotworkMotif::TWISTED_ROPE);
  const auto fast =
      SphereKnotwork::prepare(probe, *weaves, *solids, grids.get());
  HS_EXPECT_TRUE(fast.grids.front() && fast.grids.front()->grid_valid);
  auto slow = fast;
  slow.grids = {};
  const auto &distances = cache->prepare(fast);
  const auto phase = [](float, float t, float, float, float) { return t; };
  for (int i = 0; i < 1024; ++i) {
    const auto dir = SphereDirection::admit(math::fib_spiral(1024, 0.37f, i));
    const auto plain = SphereKnotwork::sample(dir, slow);
    for (const auto sample :
         {SphereKnotwork::sample(dir, slow, distances, nullptr),
          SphereKnotwork::sample(dir, slow, &distances, nullptr)}) {
      HS_EXPECT_EQ(sample.value, plain.value);
      HS_EXPECT_EQ(sample.coverage, plain.coverage);
      HS_EXPECT_EQ(sample.under_value, plain.under_value);
      HS_EXPECT_EQ(sample.under_coverage, plain.under_coverage);
    }
    const auto a = SphereKnotwork::sample(dir, fast, distances, phase);
    const auto b = SphereKnotwork::sample(dir, slow, distances, phase);
    HS_EXPECT_NEAR(a.coverage, b.coverage, 1e-4f);
    if (a.coverage > 1e-4f) {
      const float delta = fabsf(a.value - b.value);
      HS_EXPECT_TRUE(fminf(delta, 1 - delta) < 1e-4f);
    }
  }

  auto lines = std::make_unique<FaceWeave::Lines>();
  for (int center = 2; center <= 5; ++center) {
    maximal.center = static_cast<uint8_t>(center);
    maximal.output = static_cast<uint8_t>(KnotworkOutput::RIBBONS);
    maximal.vertex = 0;
    maximal.weave = 1.0f;
    maximal.curve = static_cast<uint8_t>(KnotworkCurve::CELTIC);
    maximal.line_thickness = probe.line_thickness;
    for (uint8_t motif = 0;
         motif <= static_cast<uint8_t>(KnotworkMotif::OUROBOROS); ++motif) {
      maximal.motif = motif;
      const auto prepared = SphereKnotwork::prepare(maximal, *weaves, *solids);
      for (const auto *weave : prepared.weaves) {
        if (!weave)
          break;
        const auto &polygon =
            (*prepared.table->polygons)[weave->shape.sides - MIN_POLYGON_SIDES];
        weave->fill_centerlines(polygon, *lines);
        for (int b = 0; b < weave->shape.bands; ++b) {
          const bool transverse = weave->visit_crossings(
              *lines, polygon, b,
              [&](float t, float x, float y, int other, bool over) {
                if (other < RING_OTHER)
                  return;
                const int index = other - RING_OTHER;
                const float dz =
                    weave->sample_z(b, t) -
                    weave->sample_ring_z({x, y}, weave->shape.sides, index);
                HS_EXPECT_TRUE(over ? dz > 0 : dz < 0);
                HS_EXPECT_TRUE(weave->center_curve(index).nearest({x, y}).dist <
                               1e-5f);
              });
          HS_EXPECT_TRUE(transverse);
        }
      }
    }
  }

  int crossing_count = 0;
  for (int v = 1; v <= 3; ++v) {
    probe.vertex = static_cast<uint8_t>(v);
    const auto prepared = SphereKnotwork::prepare(probe, *weaves, *solids);
    const auto &data = cache->prepare(prepared);
    const auto &solid = *prepared.table;
    const auto &ornament = *prepared.vertex_weave;
    for (int vertex = 0; vertex < solid.vertex_count; ++vertex) {
      const auto &knots = ornament.crossings[vertex];
      HS_EXPECT_EQ(knots.count % 2, 0);
      crossing_count += knots.count;
      for (int i = 0; i < knots.count; ++i) {
        int current = -1, next = -1;
        const float z = knots.sample(knots.visits[i].t / 65536.0f, current);
        const float after = knots.sample(
            knots.visits[(i + 1) % knots.count].t / 65536.0f, next);
        HS_EXPECT_EQ(z * after, -1.0f);
        HS_EXPECT_TRUE(current >= 0 && current < data.ribbons);
      }
      const VertexFrame frame(solid, vertex);
      auto corner = solid.incident[vertex];
      do {
        const int he = solid.face_he_offset[corner.face] + corner.edge;
        const auto twin = solid.twins[he];
        const VertexFrame neighbor(
            solid, solid.corner[solid.face_he_offset[twin.face] + twin.edge]);
        const auto target = frame.project(neighbor.axis);
        for (int c = 0; c < prepared.vertex_count(); ++c) {
          float h = 0;
          ornament.curves[c].intersect({}, target,
                                       [&](float fraction) { h = fraction; });
          HS_EXPECT_TRUE(h > 0);
          const auto hit = frame.axis * frame.depth + frame.x * (target.x * h) +
                           frame.y * (target.y * h);
          float previous = -1;
          for (int face : {corner.face, twin.face}) {
            const auto dir = SphereDirection::admit(
                (hit + solid.faces[face].selector * 1e-6f).normalized());
            float progress = -1;
            const int id = data.vertices + vertex * prepared.vertex_count() + c;
            SphereKnotwork::sample(
                dir, prepared, data,
                [&](float value, float t, float s, float piece, float key) {
                  if (key == id) {
                    HS_EXPECT_EQ(piece, static_cast<float>(data.ribbons + id -
                                                           data.ribbon_loops));
                    HS_EXPECT_NEAR(s, t * data.vertex_lengths[c].length, 1e-6f);
                    progress = t;
                  }
                  return value;
                });
            HS_EXPECT_TRUE(progress >= 0);
            if (previous >= 0) {
              const float delta = fabsf(progress - previous);
              HS_EXPECT_TRUE(fminf(delta, 1 - delta) < 1e-4f);
            }
            previous = progress;
          }
        }
        corner = {twin.face,
                  static_cast<uint8_t>((twin.edge + 1) %
                                       solid.faces[twin.face].sides)};
      } while (corner.face != solid.incident[vertex].face);
    }
  }
  HS_EXPECT_TRUE(crossing_count > 0);

  p.output = static_cast<uint8_t>(KnotworkOutput::STRAND_ID);
  p.border = 0.45f;
  for (int i = 0; i < 10; ++i) {
    p.motif = static_cast<uint8_t>(KnotworkMotif::GUILLOCHE) + i;
    p.curve = static_cast<uint8_t>(KnotworkCurve::S_CURVE) + i % 6;
    p.material = i % 9;
    p.center = i % 6;
    p.vertex = i % 4;
    const auto prepared = SphereKnotwork::prepare(p);
    const auto &data = cache->prepare(prepared);
    bool center_seen = false;
    bool vertex_seen = false;
    float lit = 0.0f;
    for (int j = 0; j < 1024; ++j) {
      const auto direction =
          SphereDirection::admit(math::fib_spiral(1024, 0.37f, j));
      const auto sample = SphereKnotwork::sample(
          direction, prepared, data,
          [&](float value, float t, float s, float piece, float key) {
            HS_EXPECT_TRUE(piece >= 0 && piece < data.ribbons + data.count -
                                                     data.ribbon_loops);
            HS_EXPECT_TRUE(key >= 0 && key < data.count);
            HS_EXPECT_TRUE(t >= 0 && t < 1);
            if (key < data.ribbon_loops)
              HS_EXPECT_NEAR(t * data.loops[static_cast<int>(key)].length, s,
                             1e-4f);
            center_seen |= key >= data.ribbon_loops && key < data.vertices;
            vertex_seen |= key >= data.vertices;
            return value;
          });
      const auto scalar = SphereKnotwork::sample(direction, prepared);
      HS_EXPECT_EQ(sample.value, scalar.value);
      HS_EXPECT_EQ(sample.coverage, scalar.coverage);
      for (float v : {sample.coverage, sample.value, sample.under_coverage,
                      sample.under_value})
        HS_EXPECT_TRUE(v >= 0.0f && v <= 1.0f);
      lit += sample.coverage;
    }
    HS_EXPECT_EQ(center_seen, data.vertices > data.ribbon_loops);
    HS_EXPECT_EQ(vertex_seen, data.count > data.vertices);
    HS_EXPECT_TRUE(lit > 0.0f);
  }
}

/** @brief Retained knotwork recipes keep their backing tables across misses. */
inline void test_shader_chain_knotwork_store_retains_live_tables() {
  using Model = In::Op::SampleSphericalKnotwork;
  using namespace Pattern;
  auto store = std::make_unique<PB::Source::SphereKnotworkStore>();
  auto fresh = std::make_unique<Model::State>();
  Model::Params outgoing;
  outgoing.solid = static_cast<uint8_t>(KnotworkSolid::TRUNCATED_CUBOCTAHEDRON);
  outgoing.output = static_cast<uint8_t>(KnotworkOutput::STRAND_ID);
  auto incoming = outgoing;
  incoming.solid = static_cast<uint8_t>(KnotworkSolid::RHOMBICOSIDODECAHEDRON);
  incoming.curve = static_cast<uint8_t>(KnotworkCurve::GOTHIC);
  auto third = incoming;
  third.seed += 1.0f;
  HS_EXPECT_TRUE(store->refresh(outgoing));
  HS_EXPECT_TRUE(store->refresh(incoming));
  HS_EXPECT_FALSE(store->refresh(outgoing));
  HS_EXPECT_TRUE(store->refresh(third));
  HS_EXPECT_FALSE(store->refresh(outgoing));
  const auto &a = store->prepare(outgoing);
  const auto &b = store->prepare(incoming);

  const auto expect_recipe = [](const Model::Params &params,
                                const Model::Prepared &cached,
                                const Model::Prepared &expected) {
    for (int i = 0; i < 1024; ++i) {
      const PB::SphereSample input{math::fib_spiral(1024, 0.37f, i), 0.25f};
      HS_EXPECT_TRUE(
          layered_field_identical(Model::run(input, {}, params, cached),
                                  Model::run(input, {}, params, expected)));
    }
  };

  auto expected_b = Model::prepare({}, incoming, *fresh);
  size_t grids = 0;
  for (size_t i = 0; i < b.grids.size(); ++i) {
    if (b.grids[i] == nullptr)
      expected_b.grids[i] = nullptr;
    else
      ++grids;
  }
  HS_EXPECT_EQ(grids, size_t{1});
  expect_recipe(incoming, b, expected_b);
  const auto expected_a = Model::prepare({}, outgoing, *fresh);
  expect_recipe(outgoing, a, expected_a);
  HS_EXPECT_EQ(&store->prepare(outgoing), &a);
  expect_recipe(outgoing, a, expected_a);

  for (auto solid : {KnotworkSolid::CUBE, KnotworkSolid::DODECAHEDRON,
                     KnotworkSolid::ICOSAHEDRON, KnotworkSolid::TETRAHEDRON}) {
    incoming.solid = static_cast<uint8_t>(solid);
    store->prepare(incoming);
    expect_recipe(outgoing, a, expected_a);
    HS_EXPECT_EQ(&store->prepare(outgoing), &a);
  }
}

/** @brief Workbench sector grids cover both admitted stroke width bounds. */
inline void test_shader_chain_knotwork_grid_capacity() {
  using Model = In::Op::SampleSphericalKnotwork;
  using namespace Pattern;
  auto state = std::make_unique<Model::State>();
  Model::Params params;
  params.profile = static_cast<uint8_t>(KnotworkProfile::BEADED);
  for (float thickness : {SPHERE_KNOTWORK_LINE_THICKNESS.min,
                          SPHERE_KNOTWORK_LINE_THICKNESS.max}) {
    HS_CONTEXT(thickness == SPHERE_KNOTWORK_LINE_THICKNESS.min
                   ? "minimum line thickness"
                   : "maximum line thickness");
    params.line_thickness = thickness;
    for (uint8_t ports = 0; ports < std::size(Model::Params::PORTS_IDS);
         ++ports) {
      HS_CONTEXT("ports", ports);
      params.ports = ports;
      for (uint8_t curve = 0; curve < std::size(Model::Params::CURVE_IDS);
           ++curve) {
        HS_CONTEXT("curve", curve);
        params.curve = curve;
        for (uint8_t motif = 0; motif < std::size(Model::Params::MOTIF_IDS);
             ++motif) {
          HS_CONTEXT("motif", motif);
          params.motif = motif;
          for (uint8_t solid = 0; solid < std::size(Model::Params::SOLID_IDS);
               ++solid) {
            HS_CONTEXT("solid", solid);
            params.solid = solid;
            const auto prepared = Model::prepare({}, params, *state);
            for (size_t w = 0; w < prepared.weaves.size() && prepared.weaves[w];
                 ++w) {
              HS_EXPECT_TRUE(prepared.grids[w] &&
                             prepared.grids[w]->grid_valid);
            }
          }
        }
      }
    }
  }
}

/** @brief Nested return bands stay separated and multi-strand overlaps preserve coverage and z-tie continuity. */
inline void
test_shader_chain_knotwork_nested_returns_and_multistrand_overlap() {
  using namespace Pattern;
  using namespace Pattern::knotwork_detail;

  for (KnotworkSolid solid : {KnotworkSolid::OCTAHEDRON, KnotworkSolid::CUBE}) {
    const float weave = solid == KnotworkSolid::OCTAHEDRON ? 0.30701f : 0.34f;
    for (uint8_t c = 0; c < std::size(KnotworkCatalog::CURVE_IDS); ++c) {
      SphereKnotwork::Params params{};
      params.solid = static_cast<uint8_t>(solid);
      params.ports = static_cast<uint8_t>(KnotworkPorts::SIX);
      params.symmetry = static_cast<uint8_t>(KnotworkSymmetry::SYMMETRIC);
      params.curve = c;
      params.motif = static_cast<uint8_t>(KnotworkMotif::RINGED_STAR);
      params.profile = static_cast<uint8_t>(KnotworkProfile::SOLID);
      params.output = static_cast<uint8_t>(KnotworkOutput::TOPOLOGY_ID);
      params.weave = weave;
      params.line_thickness = 0.067748f;
      params.line_softness = 0.25f;

      const auto prepared = SphereKnotwork::prepare(params);
      const auto &face = prepared.table->faces[0];
      const auto &poly =
          (*prepared.table->polygons)[face.sides - MIN_POLYGON_SIDES];
      const auto &fw = *prepared.weaves[prepared.face_weave[0]];
      HS_EXPECT_EQ(fw.shape.base_skip, uint8_t{0});

      FaceWeave::Lines strands{};
      fw.fill_centerlines(poly, strands);
      for (int a = 0; a < fw.shape.bands; ++a) {
        for (int b = a + 1; b < fw.shape.bands; ++b) {
          float min_d = 1.0e9f;
          for (int k = 1; k < MAX_STRAND_SEGMENTS; ++k) {
            const float d =
                dist_polyline(strands[a].points[k], strands[b]).dist;
            if (d < min_d)
              min_d = d;
          }
          HS_EXPECT_GE(min_d, fw.relax_radius * 0.75f);
        }
      }
    }
  }

  SphereKnotwork::Params params{};
  params.solid = static_cast<uint8_t>(KnotworkSolid::OCTAHEDRON);
  params.ports = static_cast<uint8_t>(KnotworkPorts::SIX);
  params.symmetry = static_cast<uint8_t>(KnotworkSymmetry::SYMMETRIC);
  params.curve = static_cast<uint8_t>(KnotworkCurve::CLOVER);
  params.motif = static_cast<uint8_t>(KnotworkMotif::RINGED_STAR);
  params.profile = static_cast<uint8_t>(KnotworkProfile::SOLID);
  params.output = static_cast<uint8_t>(KnotworkOutput::TOPOLOGY_ID);
  params.weave = 0.30701f;
  params.line_thickness = 0.067748f;
  params.line_softness = 0.25f;

  const auto prepared = SphereKnotwork::prepare(params);
  const auto &face = prepared.table->faces[0];
  const auto &poly =
      (*prepared.table->polygons)[face.sides - MIN_POLYGON_SIDES];
  const auto &fw = *prepared.weaves[prepared.face_weave[0]];
  const float ring_r = 0.55f * poly.inradius;

  HS_EXPECT_NE(fw.crosses[0] & (uint32_t{1} << RING_OTHER), 0u);
  HS_EXPECT_EQ(fw.crosses[1], 0u);
  HS_EXPECT_EQ(fw.crosses[2], 0u);
  for (int b : {1, 2}) {
    for (int i = 1; i < fw.canonical[b].segments; ++i) {
      const FacePoint2D pt = fw.canonical[b].points[i];
      const float r = sqrtf(pt.x * pt.x + pt.y * pt.y);
      HS_EXPECT_GT(r, ring_r + fw.relax_radius);
    }
  }

  for (int i = -15; i <= -4; ++i) {
    const FacePoint2D pt{0.1588f + 0.010f, static_cast<float>(i) * 0.001f};
    const auto s =
        SphereKnotwork::sample(knotwork_face_ray(face, pt), prepared);
    const float total_cov = s.coverage + s.under_coverage * (1.0f - s.coverage);
    HS_EXPECT_GT(total_cov, 0.45f);
  }

  const auto weight_for = [](const SphereKnotwork::Sample &s, float target) {
    if (fabsf(s.value - target) < 0.05f)
      return s.coverage;
    if (fabsf(s.under_value - target) < 0.05f)
      return s.under_coverage * (1.0f - s.coverage);
    return 0.0f;
  };
  const auto s_neg = SphereKnotwork::sample(
      knotwork_face_ray(face, {-0.173f, -0.001f}), prepared);
  const auto s_pos = SphereKnotwork::sample(
      knotwork_face_ray(face, {-0.173f, 0.001f}), prepared);
  const float ring_val = static_cast<float>(prepared.strand_ids->ring_ids[0]) *
                         prepared.strand_ids->inv_denom;
  HS_EXPECT_NEAR(weight_for(s_neg, ring_val), weight_for(s_pos, ring_val),
                 0.05f);
}

/** @brief Knotwork strands, rings, and ornaments maintain uniform spherical width, seam continuity, and CSR/full-scan parity. */
inline void test_shader_chain_knotwork_uniform_spherical_thickness() {
  using namespace Pattern;
  using namespace Pattern::knotwork_detail;
  using Model = In::Op::SampleSphericalKnotwork;

  // All 18 Platonic and Archimedean solids keep uniform edge lengths and
  // side-bucket heights so face-local 3D directions maintain unit length.
  for (uint8_t s = 0;
       s <= static_cast<uint8_t>(KnotworkSolid::SNUB_DODECAHEDRON); ++s) {
    HS_CONTEXT("solid_uniformity", static_cast<int>(s));
    SphereKnotwork::Params p{};
    p.solid = s;
    const auto prep = SphereKnotwork::prepare(p);
    const auto &tbl = *prep.table;
    for (uint8_t f = 0; f < tbl.face_count; ++f) {
      const auto &face = tbl.faces[f];
      const size_t side_k = static_cast<size_t>(face.sides - MIN_POLYGON_SIDES);
      const float expected_h_e = tbl.side_h_over_edge[side_k];
      HS_EXPECT_NEAR(tbl.side_height[side_k] / tbl.side_edge_len[side_k],
                     expected_h_e, expected_h_e * 1.0e-5f);
      const auto &poly = (*tbl.polygons)[side_k];
      const FacePoint2D probes[] = {
          {0.0f, 0.0f},
          {0.5f * poly.vertices[0].x, 0.5f * poly.vertices[0].y},
          polygon_port(poly, 0, 0, 2)};
      for (const FacePoint2D &pt : probes) {
        const math::Vector dir = knotwork_face_ray(face, pt).value();
        const float dx_dot = math::dot(dir, face.ex);
        const float dy_dot = math::dot(dir, face.ey);
        const float proj = math::dot(dir, face.selector);
        const float ux = dx_dot * tbl.side_edge_len[side_k];
        const float uy = dy_dot * tbl.side_edge_len[side_k];
        const float uz = proj * tbl.side_height[side_k];
        HS_EXPECT_NEAR(sqrtf(ux * ux + uy * uy + uz * uz), 1.0f, 1.0e-3f);
      }
    }
  }

  // Binary-search geodesic half-width on S^2 across central and corner strands
  // and across mixed-size faces on Platonic and Archimedean solids.
  auto grid_state = std::make_unique<Model::State>();
  for (KnotworkSolid solid :
       {KnotworkSolid::TETRAHEDRON, KnotworkSolid::CUBE,
        KnotworkSolid::TRUNCATED_TETRAHEDRON,
        KnotworkSolid::TRUNCATED_OCTAHEDRON, KnotworkSolid::ICOSAHEDRON}) {
    HS_CONTEXT("solid", static_cast<int>(solid));
    float min_w = 1.0e9f;
    float max_w = 0.0f;
    int probed = 0;

    for (float weave : {1.0f, 0.0f}) {
      HS_CONTEXT("weave", static_cast<int>(weave * 10.0f));
      Model::Params params{};
      params.solid = static_cast<uint8_t>(solid);
      params.ports = static_cast<uint8_t>(KnotworkPorts::TWO);
      params.curve = static_cast<uint8_t>(KnotworkCurve::CELTIC);
      params.motif = static_cast<uint8_t>(KnotworkMotif::PARALLEL);
      params.profile = static_cast<uint8_t>(KnotworkProfile::SOLID);
      params.output = static_cast<uint8_t>(KnotworkOutput::RIBBONS);
      params.weave = weave;
      params.line_thickness = 0.08f;
      params.line_softness = 0.002f;

      const auto prep = Model::prepare({}, params, *grid_state);
      const auto &tbl = *prep.table;
      const float expected_rad =
          (params.line_thickness - 0.5f * params.line_softness) * tbl.edge_arc;
      const float iso_limit = sinf(2.2f * expected_rad);

      std::array<bool, MAX_POLYGON_SIDES + 1> seen_sides{};
      for (uint8_t f = 0; f < tbl.face_count; ++f) {
        const auto &face = tbl.faces[f];
        if (seen_sides[face.sides])
          continue;
        seen_sides[face.sides] = true;
        const auto &poly = (*tbl.polygons)[face.sides - MIN_POLYGON_SIDES];
        const float h_e = tbl.side_h_over_edge[face.sides - MIN_POLYGON_SIDES];
        const auto &fw = *prep.weaves[prep.face_weave[f]];
        const int strand_count = face.sides * fw.shape.bands;
        FaceWeave::Lines strands{};
        fw.fill_centerlines(poly, strands);
        const auto &line = strands[0];
        for (int seg = 0; seg < line.segments; ++seg) {
          const FacePoint2D mid_2d{
              0.5f * (line.points[seg].x + line.points[seg + 1].x),
              0.5f * (line.points[seg].y + line.points[seg + 1].y)};
          const math::Vector mid_u =
              math::gnomonic_lift(mid_2d.x, mid_2d.y, h_e);
          bool isolated = true;
          for (int k = 1; k < strand_count; ++k) {
            if (dist_polyline_sphere(mid_u, strands[k], h_e).dist < iso_limit) {
              isolated = false;
              break;
            }
          }
          if (!isolated)
            continue;

          const math::Vector a =
              knotwork_face_ray(face, line.points[seg]).value();
          const math::Vector b =
              knotwork_face_ray(face, line.points[seg + 1]).value();
          const math::Vector mid = (a + b).normalized();
          const math::Vector n = math::cross(a, b);
          if (n.length() < 1.0e-5f)
            continue;
          const math::Vector normal = n.normalized();
          const auto sample_at = [&](float delta) {
            const math::Vector dir =
                (mid * cosf(delta) + normal * sinf(delta)).normalized();
            return Model::run({dir, 0.0f}, {}, params, prep).coverage;
          };
          if (sample_at(0.0f) < 0.99f)
            continue;
          for (float sign : {1.0f, -1.0f}) {
            const float probe_out = expected_rad * 1.45f;
            const math::Vector dir_out =
                (mid * cosf(sign * probe_out) + normal * sinf(sign * probe_out))
                    .normalized();
            const auto nf = solid_face_detail::nearest_face(
                dir_out,
                [&](uint8_t idx) -> const math::Vector & {
                  return tbl.faces[idx].selector;
                },
                tbl.antipodes, tbl.pair_count, tbl.face_count);
            if (nf.index != f)
              continue;
            if (sample_at(sign * probe_out) > 0.01f)
              continue;
            float lo = 0.0f;
            float hi = probe_out;
            for (int it = 0; it < 20; ++it) {
              const float m = 0.5f * (lo + hi);
              if (sample_at(sign * m) >= 0.5f)
                lo = m;
              else
                hi = m;
            }
            const float measured = 0.5f * (lo + hi);
            HS_EXPECT_NEAR(measured, expected_rad,
                           fmaxf(0.002f, expected_rad * 0.03f));
            min_w = fminf(min_w, measured);
            max_w = fmaxf(max_w, measured);
            ++probed;
          }
        }
      }
    }
    HS_EXPECT_GE(probed, 4);
    HS_EXPECT_LE(max_w / min_w, 1.05f);
  }

  // RINGED_STAR center rings maintain uniform geodesic half-width across
  // pentagons and hexagons on TRUNCATED_ICOSAHEDRON and on TETRAHEDRON.
  for (KnotworkSolid solid :
       {KnotworkSolid::TETRAHEDRON, KnotworkSolid::TRUNCATED_ICOSAHEDRON}) {
    HS_CONTEXT("ring_solid", static_cast<int>(solid));
    Model::Params params{};
    params.solid = static_cast<uint8_t>(solid);
    params.ports = static_cast<uint8_t>(KnotworkPorts::TWO);
    params.curve = static_cast<uint8_t>(KnotworkCurve::CELTIC);
    params.motif = static_cast<uint8_t>(KnotworkMotif::RINGED_STAR);
    params.profile = static_cast<uint8_t>(KnotworkProfile::SOLID);
    params.output = static_cast<uint8_t>(KnotworkOutput::RIBBONS);
    params.weave = 1.0f;
    params.line_thickness = 0.07f;
    params.line_softness = 0.002f;

    const auto prep = Model::prepare({}, params, *grid_state);
    const auto &tbl = *prep.table;
    const float expected_rad =
        (params.line_thickness - 0.5f * params.line_softness) * tbl.edge_arc;

    std::array<bool, MAX_POLYGON_SIDES + 1> seen_sides{};
    int checked_rings = 0;
    for (uint8_t f = 0; f < tbl.face_count; ++f) {
      const auto &face = tbl.faces[f];
      if (seen_sides[face.sides])
        continue;
      seen_sides[face.sides] = true;
      const auto &poly = (*tbl.polygons)[face.sides - MIN_POLYGON_SIDES];
      const float r_ring = 0.55f * poly.inradius;
      const math::Vector center_dir = face.selector.normalized();
      const float h_e = tbl.side_h_over_edge[face.sides - MIN_POLYGON_SIDES];
      const float theta_ring = atan2f(r_ring, h_e);

      bool found_spoke = false;
      for (int step = 0; step < 36; ++step) {
        const float ang =
            math::TWO_PI_F * static_cast<float>(step) * (1.0f / 36.0f);
        const FacePoint2D pt{cosf(ang) * r_ring, sinf(ang) * r_ring};
        const math::Vector ring_dir = knotwork_face_ray(face, pt).value();
        const math::Vector tangent =
            (ring_dir - center_dir * math::dot(ring_dir, center_dir))
                .normalized();
        const auto sample_theta = [&](float theta) {
          const math::Vector dir =
              (center_dir * cosf(theta) + tangent * sinf(theta)).normalized();
          return Model::run({dir, 0.0f}, {}, params, prep).coverage;
        };
        if (sample_theta(theta_ring) < 0.99f ||
            sample_theta(theta_ring + expected_rad * 1.45f) > 0.01f ||
            sample_theta(theta_ring - expected_rad * 1.45f) > 0.01f)
          continue;
        float lo = theta_ring;
        float hi = theta_ring + expected_rad * 1.45f;
        for (int it = 0; it < 20; ++it) {
          const float m = 0.5f * (lo + hi);
          if (sample_theta(m) >= 0.5f)
            lo = m;
          else
            hi = m;
        }
        const float measured = 0.5f * (lo + hi) - theta_ring;
        HS_EXPECT_NEAR(measured, expected_rad,
                       fmaxf(0.002f, expected_rad * 0.03f));
        found_spoke = true;
        ++checked_rings;
        break;
      }
      HS_EXPECT_TRUE(found_spoke);
    }
    HS_EXPECT_GT(checked_rings, 0);
  }

  // CONCENTRIC and STAR center ornaments keep uniform geodesic half-width on
  // TETRAHEDRON.
  for (KnotworkCenter center_kind :
       {KnotworkCenter::CONCENTRIC, KnotworkCenter::STAR}) {
    HS_CONTEXT("center_ornament", static_cast<int>(center_kind));
    Model::Params params{};
    params.solid = static_cast<uint8_t>(KnotworkSolid::TETRAHEDRON);
    params.ports = static_cast<uint8_t>(KnotworkPorts::TWO);
    params.curve = static_cast<uint8_t>(KnotworkCurve::CELTIC);
    params.motif = static_cast<uint8_t>(KnotworkMotif::PARALLEL);
    params.center = static_cast<uint8_t>(center_kind);
    params.profile = static_cast<uint8_t>(KnotworkProfile::SOLID);
    params.output = static_cast<uint8_t>(KnotworkOutput::RIBBONS);
    params.weave = 1.0f;
    params.line_thickness = 0.03f;
    params.line_softness = 0.002f;

    const auto prep = Model::prepare({}, params, *grid_state);
    const auto &tbl = *prep.table;
    const auto &face = tbl.faces[0];
    const size_t side_k = static_cast<size_t>(face.sides - MIN_POLYGON_SIDES);
    const auto &poly = (*tbl.polygons)[side_k];
    const float h_e = tbl.side_h_over_edge[side_k];
    const float outer_rad = params.line_thickness * tbl.edge_arc;
    const float inner_rad =
        (params.line_thickness - params.line_softness) * tbl.edge_arc;
    const float prof_scale =
        fminf(0.8f, 0.14f * tbl.side_sin_inradius[side_k] / sinf(outer_rad));
    const float expected_rad =
        asinf(0.5f * prof_scale * (sinf(inner_rad) + sinf(outer_rad)));

    if (center_kind == KnotworkCenter::CONCENTRIC) {
      const math::Vector center_dir = face.selector.normalized();
      for (float frac : {0.32f, 0.73f}) {
        const float r_ring = frac * poly.inradius;
        const float theta_ring = atan2f(r_ring, h_e);
        bool checked = false;
        for (int step = 0; step < 36; ++step) {
          const float ang =
              math::TWO_PI_F * static_cast<float>(step) * (1.0f / 36.0f);
          const FacePoint2D pt{cosf(ang) * r_ring, sinf(ang) * r_ring};
          const math::Vector ring_dir = knotwork_face_ray(face, pt).value();
          const math::Vector tangent =
              (ring_dir - center_dir * math::dot(ring_dir, center_dir))
                  .normalized();
          const auto sample_theta = [&](float theta) {
            const math::Vector dir =
                (center_dir * cosf(theta) + tangent * sinf(theta)).normalized();
            return Model::run({dir, 0.0f}, {}, params, prep).coverage;
          };
          if (sample_theta(theta_ring) < 0.99f ||
              sample_theta(theta_ring + expected_rad * 1.45f) > 0.01f ||
              sample_theta(theta_ring - expected_rad * 1.45f) > 0.01f)
            continue;
          float lo = theta_ring;
          float hi = theta_ring + expected_rad * 1.45f;
          for (int it = 0; it < 20; ++it) {
            const float m = 0.5f * (lo + hi);
            if (sample_theta(m) >= 0.5f)
              lo = m;
            else
              hi = m;
          }
          const float measured = 0.5f * (lo + hi) - theta_ring;
          HS_EXPECT_NEAR(measured, expected_rad,
                         fmaxf(0.002f, expected_rad * 0.03f));
          checked = true;
          break;
        }
        HS_EXPECT_TRUE(checked);
      }
    } else {
      const float half = math::PI_F / static_cast<float>(face.sides);
      const math::Vector sa =
          knotwork_face_ray(face, {poly.inradius * 0.80f, 0.0f}).value();
      const math::Vector sb =
          knotwork_face_ray(face, {poly.inradius * 0.37f * cosf(half),
                                   poly.inradius * 0.37f * sinf(half)})
              .value();
      const math::Vector mid = (sa + sb).normalized();
      const math::Vector normal = math::cross(sa, sb).normalized();
      const auto sample_at = [&](float delta) {
        const math::Vector dir =
            (mid * cosf(delta) + normal * sinf(delta)).normalized();
        return Model::run({dir, 0.0f}, {}, params, prep).coverage;
      };
      HS_EXPECT_GT(sample_at(0.0f), 0.99f);
      const float probe_out = expected_rad * 1.45f;
      bool checked_star = false;
      for (float sign : {1.0f, -1.0f}) {
        if (sample_at(sign * probe_out) > 0.01f)
          continue;
        float lo = 0.0f;
        float hi = probe_out;
        for (int it = 0; it < 20; ++it) {
          const float m = 0.5f * (lo + hi);
          if (sample_at(sign * m) >= 0.5f)
            lo = m;
          else
            hi = m;
        }
        const float measured = 0.5f * (lo + hi);
        HS_EXPECT_NEAR(measured, expected_rad,
                       fmaxf(0.002f, expected_rad * 0.03f));
        checked_star = true;
      }
      HS_EXPECT_TRUE(checked_star);
    }
  }

  // Vertex LOOP ornament keeps uniform geodesic half-width and seam continuity
  // across mixed triangle-hexagon faces on TRUNCATED_TETRAHEDRON.
  {
    Model::Params params{};
    params.solid = static_cast<uint8_t>(KnotworkSolid::TRUNCATED_TETRAHEDRON);
    params.ports = static_cast<uint8_t>(KnotworkPorts::TWO);
    params.curve = static_cast<uint8_t>(KnotworkCurve::CELTIC);
    params.motif = static_cast<uint8_t>(KnotworkMotif::PARALLEL);
    params.vertex = static_cast<uint8_t>(KnotworkVertex::LOOP);
    params.profile = static_cast<uint8_t>(KnotworkProfile::SOLID);
    params.output = static_cast<uint8_t>(KnotworkOutput::RIBBONS);
    params.weave = 1.0f;
    params.line_thickness = 0.04f;
    params.line_softness = 0.002f;

    const auto prep = Model::prepare({}, params, *grid_state);
    const auto &tbl = *prep.table;
    const float outer_rad = params.line_thickness * tbl.edge_arc;
    const float inner_rad =
        (params.line_thickness - params.line_softness) * tbl.edge_arc;
    const float vert_scale =
        fminf(0.72f, sinf(0.061f * tbl.edge_arc) / sinf(outer_rad));
    const float expected_rad =
        asinf(0.5f * vert_scale * (sinf(inner_rad) + sinf(outer_rad)));
    const float psi_loop = 0.20f * tbl.edge_arc;

    uint8_t tri_f = 0;
    while (tri_f < tbl.face_count && tbl.faces[tri_f].sides != 3)
      ++tri_f;
    HS_EXPECT_LT(tri_f, tbl.face_count);
    const auto &poly_tri = (*tbl.polygons)[3 - MIN_POLYGON_SIDES];
    const math::Vector v_axis =
        knotwork_face_ray(tbl.faces[tri_f], poly_tri.vertices[0]).value();
    const math::Vector pole =
        fabsf(v_axis.y) < 0.95f ? math::Vector{0, 1, 0} : math::Vector{1, 0, 0};
    const math::Vector t0 = math::cross(v_axis, pole).normalized();
    const math::Vector t1 = math::cross(v_axis, t0);

    bool checked_tri = false;
    bool checked_hex = false;
    bool checked_seam = false;
    uint8_t prev_face = 255;
    math::Vector prev_center{};
    const auto nearest = [&](const math::Vector &dir) {
      return solid_face_detail::nearest_face(
          dir,
          [&](uint8_t idx) -> const math::Vector & {
            return tbl.faces[idx].selector;
          },
          tbl.antipodes, tbl.pair_count, tbl.face_count);
    };
    for (int step = 0; step < 72; ++step) {
      const float ang =
          math::TWO_PI_F * static_cast<float>(step) * (1.0f / 72.0f);
      const math::Vector tangent = t0 * cosf(ang) + t1 * sinf(ang);
      const math::Vector dir_ring =
          (v_axis * cosf(psi_loop) + tangent * sinf(psi_loop)).normalized();
      const auto nf = nearest(dir_ring);
      const uint8_t cur_sides = tbl.faces[nf.index].sides;

      if (prev_face != 255 && cur_sides != tbl.faces[prev_face].sides &&
          !checked_seam) {
        auto a = prev_center, b = dir_ring;
        for (int i = 0; i < 8; ++i) {
          const auto mid = (a + b).normalized();
          if (nearest(mid).index == prev_face)
            a = mid;
          else
            b = mid;
        }
        HS_EXPECT_EQ(nearest(a).index, prev_face);
        HS_EXPECT_EQ(nearest(b).index, nf.index);
        const auto s_a = Model::run({a, 0.0f}, {}, params, prep);
        const auto s_b = Model::run({b, 0.0f}, {}, params, prep);
        HS_EXPECT_GT(s_a.coverage, 0.95f);
        HS_EXPECT_NEAR(s_a.coverage, s_b.coverage, 0.02f);
        checked_seam = true;
      }
      prev_face = nf.index;
      prev_center = dir_ring;

      const auto sample_psi = [&](float psi) {
        const math::Vector dir =
            (v_axis * cosf(psi) + tangent * sinf(psi)).normalized();
        return Model::run({dir, 0.0f}, {}, params, prep).coverage;
      };
      float lo = psi_loop;
      float hi = psi_loop - expected_rad * 1.45f;
      if (sample_psi(lo) < 0.99f || sample_psi(hi) > 0.01f)
        continue;
      for (int it = 0; it < 20; ++it) {
        const float m = 0.5f * (lo + hi);
        if (sample_psi(m) >= 0.5f)
          lo = m;
        else
          hi = m;
      }
      const float measured = psi_loop - 0.5f * (lo + hi);
      HS_EXPECT_NEAR(measured, expected_rad,
                     fmaxf(0.002f, expected_rad * 0.03f));
      if (cur_sides == 3)
        checked_tri = true;
      else if (cur_sides == 6)
        checked_hex = true;
    }
    HS_EXPECT_TRUE(checked_tri);
    HS_EXPECT_TRUE(checked_hex);
    HS_EXPECT_TRUE(checked_seam);
  }

  // CSR grid fast path matches full-scan fallback across Platonic and
  // Archimedean solids including RINGED_STAR and deformed SPIRAL/TRISKELE.
  for (KnotworkSolid solid :
       {KnotworkSolid::TETRAHEDRON, KnotworkSolid::TRUNCATED_TETRAHEDRON,
        KnotworkSolid::TRUNCATED_OCTAHEDRON, KnotworkSolid::ICOSAHEDRON}) {
    HS_CONTEXT("parity_solid", static_cast<int>(solid));
    for (KnotworkMotif motif :
         {KnotworkMotif::COUNTER_WEAVE, KnotworkMotif::RINGED_STAR,
          KnotworkMotif::TRISKELE}) {
      Model::Params params{};
      params.solid = static_cast<uint8_t>(solid);
      params.ports = static_cast<uint8_t>(KnotworkPorts::FOUR);
      params.curve = static_cast<uint8_t>(motif == KnotworkMotif::TRISKELE
                                              ? KnotworkCurve::SPIRAL
                                              : KnotworkCurve::GOTHIC);
      params.motif = static_cast<uint8_t>(motif);
      params.profile = static_cast<uint8_t>(KnotworkProfile::SOLID);
      params.output = static_cast<uint8_t>(KnotworkOutput::RIBBONS);
      params.weave = 0.7f;
      params.line_thickness = 0.10f;
      params.line_softness = 0.05f;

      const auto grid_prep = Model::prepare({}, params, *grid_state);
      const auto scan_prep = SphereKnotwork::prepare(params);
      for (int i = 0; i < 1024; ++i) {
        const auto dir =
            SphereDirection::admit(math::fib_spiral(1024, 0.37f, i));
        const auto a = SphereKnotwork::sample(dir, grid_prep);
        const auto b = SphereKnotwork::sample(dir, scan_prep);
        HS_EXPECT_NEAR(a.value, b.value, 1.0e-4f);
        HS_EXPECT_NEAR(a.coverage, b.coverage, 1.0e-4f);
        HS_EXPECT_NEAR(a.under_value, b.under_value, 1.0e-4f);
        HS_EXPECT_NEAR(a.under_coverage, b.under_coverage, 1.0e-4f);
      }
    }
  }

  // Shared mixed-face edges (triangle-hexagon, square-hexagon) keep seam-free
  // coverage across the edge including off-centerline width fringes and
  // slanted SPIRAL/TRISKELE cross-edge joins.
  for (KnotworkSolid solid : {KnotworkSolid::TRUNCATED_TETRAHEDRON,
                              KnotworkSolid::TRUNCATED_OCTAHEDRON}) {
    HS_CONTEXT("seam_solid", static_cast<int>(solid));
    for (KnotworkCurve curve : {KnotworkCurve::GIRIH, KnotworkCurve::SPIRAL}) {
      HS_CONTEXT("seam_curve", static_cast<int>(curve));
      Model::Params params{};
      params.solid = static_cast<uint8_t>(solid);
      params.ports = static_cast<uint8_t>(KnotworkPorts::FOUR);
      params.curve = static_cast<uint8_t>(curve);
      params.motif = static_cast<uint8_t>(curve == KnotworkCurve::SPIRAL
                                              ? KnotworkMotif::TRISKELE
                                              : KnotworkMotif::PARALLEL);
      params.output = static_cast<uint8_t>(KnotworkOutput::STRAND_ID);
      params.weave = 1.0f;
      params.line_thickness = 0.08f;
      params.line_softness = 0.04f;

      const auto prep = Model::prepare({}, params, *grid_state);
      const auto &tbl = *prep.table;
      constexpr float eps = 1.0e-5f;
      const int step_lo = curve == KnotworkCurve::SPIRAL ? 15 : 35;
      const int step_hi = curve == KnotworkCurve::SPIRAL ? 85 : 65;
      const float cov_tol = curve == KnotworkCurve::SPIRAL ? 0.005f : 0.03f;
      int mixed_edges_checked = 0;
      for (uint8_t f = 0; f < tbl.face_count; ++f) {
        const uint16_t base = tbl.face_he_offset[f];
        const uint8_t sides = tbl.faces[f].sides;
        const auto &poly_a = (*tbl.polygons)[sides - MIN_POLYGON_SIDES];
        for (uint8_t e = 0; e < sides; ++e) {
          const PolygonEdgeTwin twin = tbl.twins[base + e];
          if (tbl.faces[twin.face].sides == sides)
            continue;
          const FacePoint2D v0 = poly_a.vertices[e];
          const FacePoint2D v1 = poly_a.vertices[e + 1];
          const math::Vector p0 = knotwork_face_ray(tbl.faces[f], v0).value();
          const math::Vector p1 = knotwork_face_ray(tbl.faces[f], v1).value();
          const math::Vector edge_tan = (p1 - p0).normalized();
          for (int step = step_lo; step <= step_hi; ++step) {
            const float u = static_cast<float>(step) * 0.01f;
            const math::Vector on_edge =
                (p0 * (1.0f - u) + p1 * u).normalized();
            const math::Vector across =
                math::cross(on_edge, edge_tan).normalized();
            const auto s_a =
                Model::run({(on_edge + across * eps).normalized(), 0.0f}, {},
                           params, prep);
            if (s_a.coverage <= 0.20f || s_a.coverage >= 0.98f)
              continue;
            const auto s_b =
                Model::run({(on_edge - across * eps).normalized(), 0.0f}, {},
                           params, prep);
            HS_EXPECT_NEAR(s_a.coverage, s_b.coverage, cov_tol);
            HS_EXPECT_NEAR(s_a.value, s_b.value, 1.0e-4f);
            ++mixed_edges_checked;
          }
          if (mixed_edges_checked > 0)
            break;
        }
        if (mixed_edges_checked > 0)
          break;
      }
      HS_EXPECT_GT(mixed_edges_checked, 0);
    }
  }
}

} // namespace hs_test::shader_chain_tests
