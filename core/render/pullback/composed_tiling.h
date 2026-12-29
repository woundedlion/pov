/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <span>
#include <type_traits>
#include <utility>
#include "core/render/pullback/composed_effect.h"
#include "core/render/pullback/sphere_tiling.h"
#include "core/render/pullback/spherical_tiling_source.h"

/** @file composed_tiling.h
 * @brief Compiled spherical tiling edge source.
 */

namespace Pullback {

namespace Source {

/** @brief Block bytes of each registry solid's larger edge-only geometry.
 * @details Host results of SphereTilingGeometry::build with Content::EDGES,
 * the larger of the Indices::NARROW and Indices::COARSE builds, in flattened
 * registry order. */
inline constexpr std::array<uint32_t, Solids::NUM_ENTRIES>
    SPHERE_TILING_EDGE_BYTES = {
        11260,  11956,  11404,  15436,  13516,  14884,  13444,  17668,
        17332,  16276,  21700,  16804,  19180,  26092,  22540,  24964,
        32692,  27364,  12388,  14236,  14476,  14380,  16492,  18508,
        18796,  17428,  19276,  20044,  24028,  28204,  26788,  94516,
        148488, 153504, 206644, 105648, 268900, 107736, 223476, 203044,
        94228,  400468, 54048,  66816,  131304, 61176,  109776, 54528,
        129120, 205780, 94804,  92500,  79584,  181928, 208372};

/// How a tiling edge build keeps its arcs and candidate IDs.
enum class EdgeEncoding : uint8_t {
  STORED,  ///< Stored arc records and the band's index.
  DERIVED, ///< Derived arc records and the coarse index.
  PACKED   ///< Derived arc records and byte-packed coarse candidates.
};

/** @brief One solid's persistent edge block and index selection.
 * @details A narrow index serves a column interval only when both frames
 * draw thin bands.
 * @tparam Store Concrete store selecting and building the edge encoding.
 */
template <typename Store> class SphereTilingStore {
public:
  SphereTilingStore(const SphereTilingStore &) = delete;
  SphereTilingStore &operator=(const SphereTilingStore &) = delete;

  /// Geometry block capacity.
  static constexpr size_t BYTES = 164 * 1024;
  /// Block bytes left for device rounding to admit a few more index candidates.
  static constexpr size_t ROUNDING_SLACK = 2 * 1024;

  /** @brief Whether two parameter sets select the same geometry.
   * @param a First tiling parameters.
   * @param b Second tiling parameters.
   * @return True when both name the same solid. */
  static constexpr bool same_geometry(const SphericalTilingSourceParams &a,
                                      const SphericalTilingSourceParams &b) {
    return a.solid == b.solid;
  }

  /** @brief Rebuilds the edge block when the solid or index changes.
   * @param params Live tiling parameters; the solid must be admitted.
   * @return True when this call rebuilt the geometry. */
  HS_FLASH_MEMBER bool refresh(const SphericalTilingSourceParams &params) {
    const EdgeEncoding records = Store::encoding(params.solid);
    const bool thin = thin_band(params);
    const bool narrow = thin && (previous_thin || built == NO_SOLID) &&
                        records == EdgeEncoding::STORED;
    previous_thin = thin;
    if (params.solid == built &&
        (narrow == narrow_built || !geometry.narrow_indexed()))
      return false;
    built = NO_SOLID;
    geometry = Store::build(params.solid, block, narrow, records);
    built_records = records;
    built = params.solid;
    narrow_built = narrow;
    return true;
  }

  /** @brief Whether parameters draw a band the narrow index serves.
   * @details The outer angle varies linearly with thickness and is independent
   * of softness. The margin keeps interpolated bands inside the narrow limit.
   * @param params Tiling parameters.
   * @return True when the band's outer angle is within the narrow limit. */
  static bool thin_band(const SphericalTilingSourceParams &params) {
    return SphereTilingEdgeBand(params.line_thickness, params.line_softness)
               .outer <=
           SphereTilingNarrowIndex::OUTER * (1.0f - THIN_BAND_MARGIN);
  }

  /** @brief Registry ordinal of the built solid.
   * @return The solid, or UINT8_MAX before the first build. */
  uint8_t built_solid() const { return built; }

  /** @brief Points a frame at this store.
   * @tparam Frame Composed frame state.
   * @param frame Frame to bind. */
  template <typename Frame> void bind(Frame &frame) const {
    frame.source_store = static_cast<const Store *>(this);
  }

  /** @brief Bytes the built geometry occupies.
   * @return Used block bytes, or zero before the first build. */
  size_t bytes() const { return built == NO_SOLID ? 0 : geometry.bytes(); }

protected:
  SphereTilingStore() = default;

  /// Registry sentinel for an empty edge block.
  static constexpr uint8_t NO_SOLID = UINT8_MAX;
  /// Fractional clearance inside the narrow index's outer angle.
  static constexpr float THIN_BAND_MARGIN = 1.0e-4f;

  /// Persistent storage for the selected solid's edge data.
  alignas(std::max_align_t) std::array<uint8_t, BYTES> block;
  /// Views into the occupied part of the block.
  SphereTilingGeometry geometry;
  /// Registry ordinal of the resident solid, or NO_SOLID.
  uint8_t built = NO_SOLID;
  /// Arc and candidate encoding of the resident geometry.
  EdgeEncoding built_records = EdgeEncoding::STORED;
  /// Whether the resident edge index covers thin bands only.
  bool narrow_built = false;
  /// Whether the preceding frame fit the narrow index.
  bool previous_thin = false;
};

/** @brief Compiled Tiling store for solids with stored edge records. */
class SphereTilingEdgeStore : public SphereTilingStore<SphereTilingEdgeStore> {
public:
  SphereTilingEdgeStore() = default;

  /** @brief Whether a solid's edge geometry fits the block.
   * @param solid Registry solid ordinal.
   * @return True for a registry solid within BYTES less ROUNDING_SLACK. */
  static constexpr bool admits(unsigned solid) {
    return solid < SPHERE_TILING_EDGE_BYTES.size() &&
           SPHERE_TILING_EDGE_BYTES[solid] + ROUNDING_SLACK <= BYTES;
  }

  /** @brief The built solid's edges, which every frame samples.
   * @return Indexed edges, or an empty view before the first build. */
  SphereTilingEdgeView edges() const {
    return built == NO_SOLID ? SphereTilingEdgeView{} : geometry.edge_view();
  }

private:
  friend class SphereTilingStore<SphereTilingEdgeStore>;

  static constexpr EdgeEncoding encoding(unsigned) {
    return EdgeEncoding::STORED;
  }

  static HS_FLASH_INLINE SphereTilingGeometry build(uint8_t solid,
                                                    std::span<uint8_t> room,
                                                    bool narrow, EdgeEncoding) {
    // no death case: valid() refuses unadmitted solids before they go live.
    HS_CHECK(admits(solid), "sphere tiling: solid %u exceeds the edge store",
             static_cast<unsigned>(solid));
    using Indices = SphereTilingGeometry::Indices;
    return SphereTilingGeometry::build(
        solid, room, scratch_arena_a, scratch_arena_b,
        narrow ? Indices::NARROW : Indices::COARSE);
  }
};

static_assert(Solids::NUM_ENTRIES < UINT8_MAX);

/** @brief Checks parameters for the compiled edge-only source.
 * @param params Candidate tiling parameters.
 * @return True if the fields are valid, edge output is selected, and the
 * solid's geometry fits the edge store. */
inline bool valid(const SphericalTilingSourceParams &params) {
  return Fields::valid(params) &&
         params.output == static_cast<uint8_t>(TilingOutput::EDGES) &&
         SphereTilingEdgeStore::admits(params.solid);
}

/** @brief Prepares the edge view and band for a single tiling endpoint.
 * @tparam State Provider of tiling parameters.
 * @tparam Store Runtime edge store. */
template <typename State, typename Store>
struct SingleTilingEdges : ApproximationDefaults {
  using Binding =
      typename State::Binding; ///< Pipeline binding supplied by the provider.
  using FrameState =
      typename State::FrameState; ///< Frame state read by the provider.

  /// View of the stored edges.
  using EdgeView = decltype(std::declval<const Store &>().edges());

  /// Edge geometry and coverage controls for one frame.
  struct Prepared {
    EdgeView edges; ///< View into the runtime's edge store.
    SphereTilingEdgeBand band{0.0f,
                              0.05f}; ///< Angular stroke and fringe limits.
  };

  /** @brief Resolves the stored geometry and the frame's band.
   * @details Columns sampled before a solid change in their frame draw the
   * newly built solid.
   * @param frame Current parameter state and edge store.
   * @return The stored edges, or none without a store. */
  static Prepared prepare(const FrameState &frame) {
    const auto &params = State::params(frame);
    const auto *store = static_cast<const Store *>(frame.source_store);
    return {store ? store->edges() : EdgeView{},
            SphereTilingEdgeBand(params.line_thickness, params.line_softness)};
  }
};

/** @brief Samples the nearest edge of the runtime's stored spherical tiling.
 * @tparam State Provider of tiling parameters.
 */
template <typename State>
struct StoredTilingEdges : SingleTilingEdges<State, SphereTilingEdgeStore> {
  using typename SingleTilingEdges<State, SphereTilingEdgeStore>::FrameState;
  using typename SingleTilingEdges<State, SphereTilingEdgeStore>::Prepared;

  static_assert(
      !requires(const FrameState &frame) { frame.source_morph; },
      "the stored tiling holds one endpoint and cannot morph");

  /** @brief Samples the nearest stored edges in the input direction.
   * @param input Sphere direction and carried path length.
   * @param source Prepared edge geometry and band.
   * @return Arc fraction and coverage, with the input direction and path
   * length. */
  static HS_HOT_INLINE FieldSample sample(const SphereSample &input,
                                          const FrameState &,
                                          const Prepared &source) {
    const auto direction = Pattern::SphereDirection::admit(input.dir);
    const auto projection = math::project_cube_face(direction.value());
    const auto edge =
        sample_edges(direction.value(), source, projection,
                     SphereTilingNarrowIndex::cell_for(projection));
    return {edge.value, edge.coverage, input.dir, input.path_length};
  }

private:
  static HS_HOT_ITCM_MEMBER SphereTilingEdgeValue
  sample_edges(const math::Vector &direction, const Prepared &source,
               const math::CubeFaceProjection &projection, int narrow_cell) {
    return source.edges.sample(direction, source.band, projection, narrow_cell);
  }
};

template <typename State> struct MorphTilingEdges;
template <size_t BYTES> class SphereTilingEndpointStore;

} // namespace Source

/** @brief Whether a binding's frames carry a source morph, which a Tiling
 *         source samples through Source::MorphTilingEdges.
 * @tparam B Frame binding. */
template <typename B>
inline constexpr bool TILING_MORPH_FRAME =
    requires(const typename B::FrameState &frame) { frame.source_morph; };

/** @brief Stored tiling edge source. @tparam B Frame binding. */
template <typename B>
struct SourcePolicyFor<Source::SphericalTilingSourceParams, B> {
  /// Parameter provider.
  using Provider = SourceProvider<B, Source::SphericalTilingSourceParams>;
  using Type =
      std::conditional_t<TILING_MORPH_FRAME<B>,
                         Source::MorphTilingEdges<Provider>,
                         Source::StoredTilingEdges<Provider>>; ///< Policy.
};

/** @brief The runtime keeps the Tiling source's edge geometry. */
template <> struct SourceStoreFor<Source::SphericalTilingSourceParams> {
  using Type = Source::SphereTilingEdgeStore; ///< Persistent edge store.
  /// Store of both morph endpoints. @tparam BYTES Block capacity.
  template <size_t BYTES>
  using Endpoints = Source::SphereTilingEndpointStore<BYTES>;
};

} // namespace Pullback
