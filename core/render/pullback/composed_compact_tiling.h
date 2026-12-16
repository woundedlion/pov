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
#include "core/render/pullback/composed_tiling.h"
#include "core/render/pullback/sphere_tiling_derived.h"

/** @file composed_compact_tiling.h
 * @brief Compiled compact spherical tiling edge source, admitting every
 *        registry solid.
 */

namespace Pullback {

namespace Source {

/** @brief Block bytes of each registry solid's coarse edge geometry with
 *         derived arc records.
 * @details Host results of SphereTilingDerivedBuilder::build, unpacked, in
 * flattened registry order. */
inline constexpr std::array<uint32_t, Solids::NUM_ENTRIES>
    SPHERE_TILING_DERIVED_EDGE_BYTES = {
        11020, 11476,  10924,  14236, 12316,  14164,  12484,  16228,
        15892, 14356,  18820,  14404, 16780,  22492,  18940,  20164,
        25492, 21364,  11668,  13276, 13036,  12940,  14572,  15628,
        16396, 15028,  15676,  16444, 19228,  21004,  20788,  65716,
        88252, 92260,  120244, 67084, 153700, 63148,  137076, 116644,
        65428, 227668, 36196,  38884, 73948,  37468,  69436,  37060,
        82564, 119380, 66004,  63700, 42772,  105652, 121972};

/** @brief Block bytes of each registry solid's coarse edge geometry with
 *         derived arc records and byte-packed candidate IDs.
 * @details Host results of SphereTilingDerivedBuilder::build, packed, in
 * flattened registry order. */
inline constexpr std::array<uint32_t, Solids::NUM_ENTRIES>
    SPHERE_TILING_PACKED_EDGE_BYTES = {
        10156, 10420,  10132, 11908, 10900, 11800, 10972,  12940, 12772,  12028,
        14452, 12076,  13300, 16396, 14620, 15292, 18436,  15952, 10528,  11380,
        11284, 11236,  12148, 12724, 13156, 12436, 12820,  13204, 14836,  15844,
        15856, 50448,  75012, 73260, 91360, 55234, 116762, 47324, 101724, 88974,
        51090, 164642, 27172, 29196, 57722, 27748, 56456,  27604, 65820,  90706,
        50388, 47656,  32012, 81422, 91872};

/// How a tiling edge build keeps its arcs and candidate IDs.
enum class EdgeEncoding : uint8_t {
  STORED,  ///< Stored arc records and the band's index.
  DERIVED, ///< Derived arc records and the coarse index.
  PACKED   ///< Derived arc records and byte-packed coarse candidates.
};

/** @brief Edges of either record kind, sampled by the matching path. */
struct SphereTilingAnyEdgeView {
  SphereTilingEdgeView stored{};         ///< Stored-record edges.
  SphereTilingDerivedEdgeView derived{}; ///< Derived-record edges.
  bool is_derived = false;               ///< Whether `derived` holds the edges.

  /** @brief Views a geometry built with an encoding.
   * @param geometry Built geometry.
   * @param records Its encoding.
   * @return The matching view. */
  static SphereTilingAnyEdgeView of(const SphereTilingGeometry &geometry,
                                    EdgeEncoding records) {
    SphereTilingAnyEdgeView view;
    if (records == EdgeEncoding::STORED) {
      view.stored = geometry.edge_view();
    } else {
      view.derived = SphereTilingDerivedBuilder::view(geometry);
      view.is_derived = true;
    }
    return view;
  }

  /** @brief Whether the edges' index serves a band.
   * @param band Band a column draws.
   * @return False only for a narrow-only index and a wider band. */
  bool serves(const SphereTilingEdgeBand &band) const {
    return is_derived || !stored.offsets.empty() ||
           band.outer <= SphereTilingNarrowIndex::OUTER;
  }

  /** @brief Samples edges using a shared projection and narrow cell.
   * @param unit_direction Direction in the solid frame.
   * @param band Prepared edge width and fringe.
   * @param projection Dominant cube face for the unit direction.
   * @param narrow_cell Cell in the fixed-resolution narrow index.
   * @return Edge palette coordinate and coverage. */
  SphereTilingEdgeValue sample(const math::Vector &unit_direction,
                               const SphereTilingEdgeBand &band,
                               const math::CubeFaceProjection &projection,
                               int narrow_cell) const {
    return is_derived
               ? derived.sample(unit_direction, band, projection)
               : stored.sample(unit_direction, band, projection, narrow_cell);
  }
};

/**
 * @brief One solid's edge geometry for the compiled compact Tiling source,
 *        which admits every registry solid.
 * @details Keeps each solid in the first encoding that fits the block:
 * stored records with the index its band reads, as SphereTilingEdgeStore
 * does, then derived records, then derived records with packed candidates.
 */
class SphereTilingCompactStore {
public:
  SphereTilingCompactStore() = default;
  SphereTilingCompactStore(const SphereTilingCompactStore &) = delete;
  SphereTilingCompactStore &
  operator=(const SphereTilingCompactStore &) = delete;

  /// Geometry block capacity.
  static constexpr size_t BYTES = SphereTilingEdgeStore::BYTES;
  /// Block bytes left for device rounding to admit a few more index candidates.
  static constexpr size_t ROUNDING_SLACK =
      SphereTilingEdgeStore::ROUNDING_SLACK;

  /** @brief Whether a solid's edge geometry fits the block.
   * @param solid Registry solid ordinal.
   * @return True for a registry solid with an encoding that fits within
   * BYTES less ROUNDING_SLACK. */
  static constexpr bool admits(unsigned solid) {
    return solid < Solids::NUM_ENTRIES &&
           (fits(SPHERE_TILING_EDGE_BYTES[solid]) ||
            fits(SPHERE_TILING_DERIVED_EDGE_BYTES[solid]) ||
            fits(SPHERE_TILING_PACKED_EDGE_BYTES[solid]));
  }

  /** @brief The first encoding of a solid that fits the block.
   * @param solid Admitted registry solid ordinal.
   * @return STORED, else DERIVED, else PACKED. */
  static constexpr EdgeEncoding encoding(unsigned solid) {
    if (fits(SPHERE_TILING_EDGE_BYTES[solid]))
      return EdgeEncoding::STORED;
    if (fits(SPHERE_TILING_DERIVED_EDGE_BYTES[solid]))
      return EdgeEncoding::DERIVED;
    return EdgeEncoding::PACKED;
  }

  /** @brief Whether two parameter sets select the same geometry.
   * @param a First tiling parameters.
   * @param b Second tiling parameters.
   * @return True when both name the same solid. */
  static constexpr bool same_geometry(const SphericalTilingSourceParams &a,
                                      const SphericalTilingSourceParams &b) {
    return a.solid == b.solid;
  }

  /** @brief Builds the parameters' solid or rebuilds it when the band needs
   * a different index.
   * @param params Live tiling parameters; the solid must be admitted.
   * @return True when this call rebuilt the geometry. */
  HS_FLASH_MEMBER bool refresh(const SphericalTilingSourceParams &params) {
    const EdgeEncoding records = encoding(params.solid);
    const bool thin = SphereTilingEdgeStore::thin_band(params);
    const bool narrow = thin && (previous_thin || built == NO_SOLID) &&
                        records == EdgeEncoding::STORED;
    previous_thin = thin;
    if (params.solid == built && narrow == narrow_built)
      return false;
    built = NO_SOLID;
    geometry = build(params.solid, block, narrow, records);
    built = params.solid;
    built_records = records;
    narrow_built = narrow;
    return true;
  }

  /** @brief The built solid's edges, which every frame samples.
   * @return Indexed edges, or an empty view before the first build. */
  SphereTilingAnyEdgeView edges() const {
    return built == NO_SOLID
               ? SphereTilingAnyEdgeView{}
               : SphereTilingAnyEdgeView::of(geometry, built_records);
  }

  /** @brief Registry ordinal of the built solid.
   * @return The solid, or UINT8_MAX before the first build. */
  uint8_t built_solid() const { return built; }

  /** @brief Points a frame at this store.
   * @tparam Frame Composed frame state.
   * @param frame Frame to bind. */
  template <typename Frame> void bind(Frame &frame) const {
    frame.source_store = this;
  }

  /** @brief Bytes the built geometry occupies.
   * @return Used block bytes, or zero before the first build. */
  size_t bytes() const { return built == NO_SOLID ? 0 : geometry.bytes(); }

  /** @brief Builds an admitted solid's edge geometry with engine scratch.
   * @param solid Registry solid ordinal.
   * @param room Destination block.
   * @param narrow Whether a stored-record build keeps the narrow index.
   * @param records Arc and candidate encoding.
   * @return Geometry viewing @p room. */
  static HS_FLASH_MEMBER SphereTilingGeometry build(uint8_t solid,
                                                    std::span<uint8_t> room,
                                                    bool narrow,
                                                    EdgeEncoding records) {
    using Geometry = SphereTilingGeometry;
    using Indices = Geometry::Indices;
    if (records != EdgeEncoding::STORED)
      return SphereTilingDerivedBuilder::build(solid, room, scratch_arena_a,
                                               scratch_arena_b,
                                               records == EdgeEncoding::PACKED);
    return Geometry::build(solid, room, scratch_arena_a, scratch_arena_b,
                           narrow ? Indices::NARROW : Indices::COARSE);
  }

private:
  static constexpr uint8_t NO_SOLID = UINT8_MAX;

  static constexpr bool fits(uint32_t bytes) {
    return bytes + ROUNDING_SLACK <= BYTES;
  }

  alignas(std::max_align_t) std::array<uint8_t, BYTES> block;
  SphereTilingGeometry geometry;
  uint8_t built = NO_SOLID;
  EdgeEncoding built_records = EdgeEncoding::STORED;
  bool narrow_built = false;
  bool previous_thin = false;
};

/**
 * @brief Both endpoints of a tiling source morph, packed into one block.
 * @details Holds the live solid's geometry while the source rests and both
 * endpoints' geometry while a morph runs, each with an index its own band
 * reads. An endpoint keeps the first of the stored, derived and packed
 * encodings that fits the room left. A build first moves the geometry it keeps to the
 * block's start. The outgoing endpoint's geometry stays until the frame after
 * the morph's last, so columns interpolated across that frame still read it;
 * the resting solid then regains the encoding it takes alone.
 */
class SphereTilingEndpoints {
public:
  SphereTilingEndpoints(const SphereTilingEndpoints &) = delete;
  SphereTilingEndpoints &operator=(const SphereTilingEndpoints &) = delete;

  using Params = SphericalTilingSourceParams; ///< Tiling parameters.

  /** @brief Block bytes one encoding of a solid may need.
   * @param solid Admitted registry solid ordinal.
   * @param records Encoding.
   * @return Its larger build with rounding slack and alignment padding. */
  static constexpr size_t encoded_bytes(unsigned solid, EdgeEncoding records) {
    const uint32_t bytes = records == EdgeEncoding::STORED
                               ? SPHERE_TILING_EDGE_BYTES[solid]
                           : records == EdgeEncoding::DERIVED
                               ? SPHERE_TILING_DERIVED_EDGE_BYTES[solid]
                               : SPHERE_TILING_PACKED_EDGE_BYTES[solid];
    return align(bytes + SphereTilingEdgeStore::ROUNDING_SLACK);
  }

  /** @brief Block bytes a solid needs at least.
   * @param solid Admitted registry solid ordinal.
   * @return Its smallest encoding's need. */
  static constexpr size_t least_bytes(unsigned solid) {
    return std::min({encoded_bytes(solid, EdgeEncoding::STORED),
                     encoded_bytes(solid, EdgeEncoding::DERIVED),
                     encoded_bytes(solid, EdgeEncoding::PACKED)});
  }

  /** @brief Block bytes two endpoints need together at least.
   * @param from Outgoing tiling parameters.
   * @param to Incoming tiling parameters.
   * @return Sum of both admitted solids' smallest needs. */
  static constexpr size_t pair_bytes(const Params &from, const Params &to) {
    return least_bytes(from.solid) + least_bytes(to.solid);
  }

  /** @brief Keeps the live parameters' geometry, as the single store does.
   * @param live Live tiling parameters; the solid must be admitted.
   * @return True when this call rebuilt geometry. */
  HS_FLASH_MEMBER bool refresh(const Params &live) {
    const bool settled = !morphed;
    morphed = false;
    if (!settled && slots[current].solid != live.solid &&
        slots[1 - current].solid == live.solid)
      current = 1 - current;
    Slot &slot = slots[current];
    const EdgeEncoding records = fitting(live.solid, block.size());
    const bool thin = SphereTilingEdgeStore::thin_band(live);
    const bool narrow = thin &&
                        (slot.previous_thin || slot.solid == NO_SOLID) &&
                        records == EdgeEncoding::STORED;
    slot.previous_thin = thin;
    Slot &outgoing = slots[1 - current];
    if (!settled && slot.solid == live.solid) {
      if (thin || !slot.narrow)
        return false;
      if (outgoing.solid == morph_from.solid && outgoing.solid != live.solid)
        return refresh_pair(morph_from, live);
    }
    outgoing.solid = NO_SOLID;
    if (slot.solid == live.solid && slot.records == records &&
        slot.narrow == narrow)
      return false;
    build(slot, live, narrow, records, 0);
    return true;
  }

#if HS_ENABLE_TEST_HOOKS
  unsigned builds = 0; ///< Number of geometry builds.
#endif

  /** @brief Keeps both morph endpoints' geometry.
   * @param from Outgoing tiling parameters.
   * @param to Incoming tiling parameters; the pair must fit the block.
   * @return True when this call rebuilt geometry. */
  HS_FLASH_MEMBER bool refresh(const Params &from, const Params &to) {
    morphed = true;
    morph_from = from;
    return refresh_pair(from, to);
  }

  /** @brief Kept edges whose solid and index serve a band.
   * @param solid Registry solid ordinal.
   * @param band Band a column draws.
   * @return Indexed edges, or an empty view when no kept geometry serves. */
  SphereTilingAnyEdgeView edges_for(uint8_t solid,
                                    const SphereTilingEdgeBand &band) const {
    for (const Slot &slot : slots)
      if (slot.solid == solid && serves(slot, band))
        return SphereTilingAnyEdgeView::of(slot.geometry, slot.records);
    return {};
  }

  /** @brief Points a frame at this store.
   * @tparam Frame Composed frame state.
   * @param frame Frame to bind. */
  template <typename Frame> void bind(Frame &frame) const {
    frame.source_store = this;
  }

protected:
  /** @brief Binds the store to its block.
   * @param storage Block owned by the derived store. */
  explicit SphereTilingEndpoints(std::span<uint8_t> storage) : block(storage) {}

private:
  HS_FLASH_MEMBER bool refresh_pair(const Params &from, const Params &to) {
    int source = serving(from, -1);
    int target = serving(to, source);
    if (target < 0 && source >= 0 && serves(slots[source], to))
      target = source;
    bool rebuilt = false;
    if (source < 0 && target >= 0 &&
        align(slots[target].geometry.bytes()) + least_bytes(from.solid) <=
            block.size()) {
      move(slots[target], 0);
      const size_t offset = align(slots[target].geometry.bytes());
      const EdgeEncoding records = fitting(from.solid, block.size() - offset);
      source = 1 - target;
      build(slots[source], from, narrow_for(from, records), records, offset);
      rebuilt = true;
    } else if (source < 0 || target < 0) {
      const int other = source < 0 ? 1 : 1 - source;
      size_t offset = 0;
      if (source >= 0) {
        move(slots[source], 0);
        offset = align(slots[source].geometry.bytes());
      }
      if (source < 0 || least_bytes(to.solid) > block.size() - offset) {
        source = 1 - other;
        const EdgeEncoding records =
            fitting(from.solid, block.size() - least_bytes(to.solid));
        build(slots[source], from, narrow_for(from, records), records, 0);
        offset = align(slots[source].geometry.bytes());
      }
      const EdgeEncoding records = fitting(to.solid, block.size() - offset);
      build(slots[other], to, narrow_for(to, records), records, offset);
      target = other;
      rebuilt = true;
    }
    slots[source].previous_thin = SphereTilingEdgeStore::thin_band(from);
    slots[target].previous_thin = SphereTilingEdgeStore::thin_band(to);
    current = static_cast<uint8_t>(target);
    return rebuilt;
  }

  static constexpr uint8_t NO_SOLID = UINT8_MAX;

  struct Slot {
    SphereTilingGeometry geometry;
    size_t offset = 0;
    uint8_t solid = NO_SOLID;
    bool narrow = false;
    EdgeEncoding records = EdgeEncoding::STORED;
    bool previous_thin = false;
  };

  static constexpr size_t align(size_t bytes) {
    constexpr size_t ALIGN = alignof(std::max_align_t);
    return (bytes + ALIGN - 1) & ~(ALIGN - 1);
  }

  static bool narrow_for(const Params &params, EdgeEncoding records) {
    return records == EdgeEncoding::STORED &&
           SphereTilingEdgeStore::thin_band(params);
  }

  // The first encoding of a solid within a room, or its smallest.
  static constexpr EdgeEncoding fitting(unsigned solid, size_t room) {
    for (const auto records : {EdgeEncoding::STORED, EdgeEncoding::DERIVED})
      if (encoded_bytes(solid, records) <= room)
        return records;
    return EdgeEncoding::PACKED;
  }

  static bool serves(const Slot &slot, const SphereTilingEdgeBand &band) {
    return SphereTilingAnyEdgeView::of(slot.geometry, slot.records)
        .serves(band);
  }

  static bool serves(const Slot &slot, const Params &params) {
    return slot.solid == params.solid &&
           serves(slot, SphereTilingEdgeBand(params.line_thickness,
                                             params.line_softness));
  }

  int serving(const Params &params, int skip) const {
    for (int index = 0; index < 2; ++index)
      if (index != skip && serves(slots[index], params))
        return index;
    return -1;
  }

  void build(Slot &slot, const Params &params, bool narrow,
             EdgeEncoding records, size_t offset) {
#if HS_ENABLE_TEST_HOOKS
    ++builds;
#endif
    slot.solid = NO_SOLID;
    slot.offset = offset;
    slot.geometry = SphereTilingCompactStore::build(
        params.solid, block.subspan(offset), narrow, records);
    slot.solid = params.solid;
    slot.narrow = narrow;
    slot.records = records;
  }

  void move(Slot &slot, size_t offset) {
    if (slot.offset == offset)
      return;
    uint8_t *const from = block.data() + slot.offset;
    uint8_t *const to = block.data() + offset;
    std::copy(from, from + slot.geometry.bytes(), to);
    slot.geometry = slot.geometry.rebased(from, to);
    slot.offset = offset;
  }

  std::span<uint8_t> block;
  std::array<Slot, 2> slots{};
  Params morph_from{};
  uint8_t current = 0;
  bool morphed = false;
};

/** @brief Morph endpoint store with its own block.
 * @tparam BYTES Block capacity; at least the single store's, so every
 *         admitted solid fits alone. */
template <size_t BYTES>
class SphereTilingEndpointStore : public SphereTilingEndpoints {
public:
  /// Block capacity.
  static constexpr size_t CAPACITY = BYTES;

  /** @brief Whether two endpoints fit the block together.
   * @param from Outgoing tiling parameters.
   * @param to Incoming tiling parameters.
   * @return True when both admitted solids fit. */
  static constexpr bool holds_pair(const Params &from, const Params &to) {
    return pair_bytes(from, to) <= BYTES;
  }

  /// Uses the inline storage for both tiling endpoints.
  SphereTilingEndpointStore() : SphereTilingEndpoints(storage) {
    static_assert(BYTES >= SphereTilingEdgeStore::BYTES);
  }
  SphereTilingEndpointStore(const SphereTilingEndpointStore &) = delete;
  SphereTilingEndpointStore &
  operator=(const SphereTilingEndpointStore &) = delete;

private:
  alignas(std::max_align_t) std::array<uint8_t, BYTES> storage;
};

/** @brief Tiling controls whose compiled source admits every registry solid,
 *         keeping compact edge encodings for solids that overflow the edge
 *         store. */
struct CompactTilingSourceParams : SphericalTilingSourceParams {
  constexpr bool operator==(const CompactTilingSourceParams &) const = default;
};

/** @brief Checks parameters for the compiled compact edge-only source.
 * @param params Candidate tiling parameters.
 * @return True if the fields are valid, edge output is selected, and the
 * solid has an encoding that fits the edge store. */
inline bool valid(const CompactTilingSourceParams &params) {
  return Fields::valid(params) &&
         params.output == static_cast<uint8_t>(TilingOutput::EDGES) &&
         SphereTilingCompactStore::admits(params.solid);
}

/** @brief Samples the nearest edge of the runtime's compact stored tiling.
 * @tparam State Provider of tiling parameters.
 */
template <typename State> struct CompactTilingEdges : ApproximationDefaults {
  using Binding =
      typename State::Binding; ///< Pipeline binding supplied by the provider.
  using FrameState =
      typename State::FrameState; ///< Frame state read by the provider.

  /// Edge geometry and coverage controls for one frame.
  struct Prepared {
    SphereTilingAnyEdgeView edges; ///< View into the runtime's edge store.
    SphereTilingEdgeBand band{0.0f,
                              0.05f}; ///< Angular stroke and fringe limits.
  };

  /** @brief Resolves the stored geometry and the frame's band.
   * @param frame Current parameter state and edge store.
   * @return The stored edges, or none without a store. */
  static Prepared prepare(const FrameState &frame) {
    const auto &params = State::params(frame);
    return {frame.source_store ? static_cast<const SphereTilingCompactStore *>(
                                     frame.source_store)
                                     ->edges()
                               : SphereTilingAnyEdgeView{},
            SphereTilingEdgeBand(params.line_thickness, params.line_softness)};
  }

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
        source.edges.sample(direction.value(), source.band, projection,
                            SphereTilingNarrowIndex::cell_for(projection));
    return {edge.value, edge.coverage, input.dir, input.path_length};
  }
};

/** @brief Samples the nearest edges of a morph's stored endpoints, blending
 *         both endpoints' samples in a mixed column.
 * @tparam State Provider of tiling parameters.
 */
template <typename State> struct MorphTilingEdges : ApproximationDefaults {
  using Binding =
      typename State::Binding; ///< Pipeline binding supplied by the provider.
  using FrameState =
      typename State::FrameState; ///< Frame state read by the provider.

  /// A column's outgoing endpoint, plus the incoming one while mixed.
  struct Prepared {
    SphereTilingAnyEdgeView edges;             ///< Outgoing or live edges.
    SphereTilingEdgeBand band{0.0f, 0.05f};    ///< Their band.
    SphereTilingAnyEdgeView to_edges;          ///< Incoming endpoint's edges.
    SphereTilingEdgeBand to_band{0.0f, 0.05f}; ///< Its band.
    float mix = 0.0f;                          ///< Eased incoming weight.
    bool mixed = false;                        ///< Whether both endpoints draw.
  };

  /** @brief Resolves the kept geometry serving each endpoint's band.
   * @param frame Current parameter state, morph and endpoint store.
   * @return The column's endpoints. */
  static Prepared prepare(const FrameState &frame) {
    const auto *store =
        static_cast<const SphereTilingEndpoints *>(frame.source_store);
    const auto resolve = [&](const SphericalTilingSourceParams &params,
                             SphereTilingAnyEdgeView &edges,
                             SphereTilingEdgeBand &band) {
      band = SphereTilingEdgeBand(params.line_thickness, params.line_softness);
      edges = store ? store->edges_for(params.solid, band)
                    : SphereTilingAnyEdgeView{};
    };
    Prepared prepared;
    const auto &morph = frame.source_morph;
    if (morph.mixed()) {
      resolve(morph.from->template get<"source">(), prepared.edges,
              prepared.band);
      resolve(morph.to->template get<"source">(), prepared.to_edges,
              prepared.to_band);
      prepared.mix = morph.mix;
      prepared.mixed = true;
    } else if (morph.from && morph.fields_differ && morph.mix >= 1.0f) {
      resolve(morph.to->template get<"source">(), prepared.edges,
              prepared.band);
    } else {
      resolve(State::params(frame), prepared.edges, prepared.band);
    }
    return prepared;
  }

  /** @brief Samples the nearest stored edges in the input direction.
   * @param input Sphere direction and carried path length.
   * @param source Prepared endpoints.
   * @return Arc fraction and coverage, with the input direction and path
   * length. */
  static HS_HOT_INLINE FieldSample sample(const SphereSample &input,
                                          const FrameState &,
                                          const Prepared &source) {
    const auto direction = Pattern::SphereDirection::admit(input.dir);
    const auto projection = math::project_cube_face(direction.value());
    const int narrow_cell = SphereTilingNarrowIndex::cell_for(projection);
    auto edge = source.edges.sample(direction.value(), source.band, projection,
                                    narrow_cell);
    if (source.mixed)
      edge = blend_tiling_edges(edge,
                                source.to_edges.sample(direction.value(),
                                                       source.to_band,
                                                       projection, narrow_cell),
                                source.mix);
    return {edge.value, edge.coverage, input.dir, input.path_length};
  }
};

} // namespace Source

/** @brief Compact stored tiling edge source. @tparam B Frame binding. */
template <typename B>
struct SourcePolicyFor<Source::CompactTilingSourceParams, B> {
  /// Parameter provider.
  using Provider = SourceProvider<B, Source::CompactTilingSourceParams>;
  using Type =
      std::conditional_t<TILING_MORPH_FRAME<B>,
                         Source::MorphTilingEdges<Provider>,
                         Source::CompactTilingEdges<Provider>>; ///< Policy.
};

/** @brief The runtime keeps the compact Tiling source's edge geometry. */
template <> struct SourceStoreFor<Source::CompactTilingSourceParams> {
  using Type = Source::SphereTilingCompactStore; ///< Persistent edge store.
  /// Store of both morph endpoints. @tparam BYTES Block capacity.
  template <size_t BYTES>
  using Endpoints = Source::SphereTilingEndpointStore<BYTES>;
};

} // namespace Pullback
