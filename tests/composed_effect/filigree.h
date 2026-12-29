/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file
 * @brief Filigree edge-store, Fade departure and tiling morph tests. */

#include "core/render/pullback/composed_compact_tiling.h"
#include "core/memory.h"
#include "tests/composed_effect/context.h"

#include <memory>

namespace hs_test::composed_effect_tests {

/** @brief Storage for a fresh geometry build. */
struct FreshBuildScratch {
  std::vector<uint8_t> block;   ///< Geometry output.
  std::vector<uint8_t> scratch; ///< Backing storage for both arenas.
  std::unique_ptr<Arena> a;     ///< First build arena.
  std::unique_ptr<Arena> b;     ///< Second build arena.

  /** @brief Allocates the output and temporary arenas.
   * @param block_size Output storage in bytes. */
  explicit FreshBuildScratch(size_t block_size)
      : block(block_size), scratch(1 << 20),
        a(std::make_unique<Arena>(scratch.data(), scratch.size() / 2)),
        b(std::make_unique<Arena>(scratch.data() + scratch.size() / 2,
                                  scratch.size() / 2)) {}
};

/** @brief Resets globals and pins frame zero before a probe constructs its effect. */
struct PinnedGlobals : FreshGlobals {
  /** @brief Pins the frame clock to zero after the reset. */
  PinnedGlobals() { pin_frame_clock(0); }
};

/** @brief Filigree on a small canvas with frame and pixel probes. */
struct FiligreeProbe : PinnedGlobals {
  using FX = Filigree<SMALL_W, SMALL_H>; ///< Probed effect.
  FX effect;                             ///< Effect under test.
  int clock = 0;                         ///< Pinned frame clock.

  /** @brief Initializes the effect on fresh globals. */
  FiligreeProbe() { effect.init(); }

  /** @brief Draws and displays one frame.
   * @return Sum of every channel of the displayed frame. */
  uint64_t draw() {
    draw_pinned_frame(effect, ++clock);
    return frame_energy<SMALL_W, SMALL_H>(effect);
  }

  /** @brief Checks and retrieves the runtime edge store.
   * @return Stored edges, or null when the expectation fails. */
  const Pullback::Source::SphereTilingEdgeStore *edge_store() const {
    const auto *store =
        static_cast<const Pullback::Source::SphereTilingEdgeStore *>(
            ComposedFrameWhiteBox::current_frame(effect).source_store);
    HS_EXPECT_TRUE(store != nullptr);
    return store;
  }

  /** @brief Whether the runtime's edge store holds a solid.
   * @param solid Registry solid ordinal.
   * @return True when the solid's edges are built. */
  bool stored(uint8_t solid) const {
    const auto *store = edge_store();
    if (!store)
      return false;
    return store->built_solid() == solid && !store->edges().edges.empty();
  }

  /** @brief Tiling solid of an authored preset.
   * @param index Preset number.
   * @return Registry solid ordinal. */
  static uint8_t solid(size_t index) {
    return FX::preset(index).params.template get<"source">().solid;
  }
};

/// Both Filigree departures fade through a black frame that swaps the stored solid.
inline void test_filigree_fade_swaps_solid_at_zero_opacity() {
  using FX = FiligreeProbe::FX;
  auto probe = std::make_unique<FiligreeProbe>();
  for (size_t from : {0u, 1u}) {
    HS_CONTEXT("departing preset", static_cast<int>(from));
    const auto fade = std::get<Segue::Preset::Fade>(FX::preset_departure(from));
    HS_EXPECT_EQ(fade.frames % 2, 0);
    const uint8_t outgoing = FiligreeProbe::solid(from);
    const uint8_t incoming = FiligreeProbe::solid(1 - from);
    HS_EXPECT_NE(outgoing, incoming);
    HS_EXPECT_TRUE(probe->effect.selectPreset(from));
    const uint64_t lit = probe->draw();
    HS_EXPECT_GT(lit, uint64_t{0});
    HS_EXPECT_TRUE(probe->stored(outgoing));
    HS_EXPECT_TRUE(probe->effect.start_document_transition(from, 1 - from));
    const unsigned middle = fade.frames / 2;
    for (unsigned tick = 1; tick <= fade.frames; ++tick) {
      HS_CONTEXT("tick", static_cast<int>(tick));
      const uint64_t brightness = probe->draw();
      if (tick == middle) {
        HS_EXPECT_EQ(brightness, uint64_t{0});
        HS_EXPECT_TRUE(probe->stored(incoming));
        HS_EXPECT_FALSE(probe->stored(outgoing));
      } else {
        HS_EXPECT_GT(brightness, uint64_t{0});
        HS_EXPECT_TRUE(probe->stored(tick < middle ? outgoing : incoming));
      }
      if (tick == middle - 1)
        HS_EXPECT_LT(brightness, lit / 4);
    }
  }
}

/// Filigree rebuilds solids in place, so preset changes keep the persistent offset.
inline void test_filigree_solid_changes_keep_persistent_offset() {
  auto probe = std::make_unique<FiligreeProbe>();
  probe->effect.set_clip(0, 1, 0, 1);
  probe->draw();
  const auto cycle = [&] {
    for (size_t preset : {1u, 0u}) {
      HS_EXPECT_TRUE(probe->effect.selectPreset(preset));
      probe->draw();
      HS_EXPECT_TRUE(probe->stored(FiligreeProbe::solid(preset)));
    }
  };
  cycle();
  const size_t settled = persistent_arena.get_offset();
  for (int round = 0; round < 4; ++round) {
    cycle();
    HS_EXPECT_EQ(persistent_arena.get_offset(), settled);
  }
}

/// Filigree draws one band per preset, so its stored index only changes at a
/// fade's dark frame.
inline void test_filigree_presets_keep_their_band_side() {
  using FX = FiligreeProbe::FX;
  using Store = Pullback::Source::SphereTilingEdgeStore;
  for (size_t index = 0; index < FX::PRESET_IDS.size(); ++index) {
    HS_CONTEXT("preset", static_cast<int>(index));
    const size_t next = (index + 1) % FX::PRESET_IDS.size();
    HS_EXPECT_TRUE(
        std::holds_alternative<Segue::Preset::Fade>(
            FX::preset_departure(index)) ||
        Store::thin_band(FX::preset(index).params.template get<"source">()) ==
            Store::thin_band(FX::preset(next).params.template get<"source">()));
  }
}

/// A GUI band crossing rebuilds the stored index in place, and the drawn
/// edges match a fresh build at the new band.
inline void test_filigree_band_crossing_rebuilds_the_index() {
  using namespace Pullback::Source;
  auto probe = std::make_unique<FiligreeProbe>();
  probe->effect.set_clip(0, 1, 0, 1);
  probe->draw();
  const size_t settled = persistent_arena.get_offset();
  FreshBuildScratch build(1 << 20);
  const auto source = [&] {
    return ComposedFrameWhiteBox::params(probe->effect)
        .template get<"source">();
  };
  const auto expect_fresh = [&] {
    const auto params = source();
    const SphereTilingEdgeBand band(params.line_thickness,
                                    params.line_softness);
    const auto *store = probe->edge_store();
    if (!store)
      return;
    const auto stored = store->edges();
    const auto fresh = SphereTilingGeometry::build(params.solid, build.block,
                                                   *build.a, *build.b)
                           .edge_view();
    HS_EXPECT_EQ(stored.offsets.empty(),
                 band.outer <= SphereTilingNarrowIndex::OUTER);
    int covered = 0;
    for (int i = 0; i < 2048; ++i) {
      const auto direction = math::fib_spiral(2048, 0.29f, i);
      const auto a = stored.sample(direction, band);
      const auto b = fresh.sample(direction, band);
      covered += b.coverage > 0.0f;
      HS_EXPECT_EQ(a.coverage, b.coverage);
      HS_EXPECT_EQ(a.value, b.value);
    }
    HS_EXPECT_GT(covered, 0);
  };
  for (int round = 0; round < 3; ++round) {
    for (float thickness : {6.0f, 2.0f}) {
      HS_CONTEXT("thickness", static_cast<int>(thickness));
      HS_EXPECT_EQ(
          probe->effect.updateParameter("Edge Thickness (deg)", thickness),
          ParamSetResult::APPLIED);
      probe->draw();
      probe->draw();
      expect_fresh();
      HS_EXPECT_EQ(persistent_arena.get_offset(), settled);
    }
  }
}

/// Filigree admits GUI tiling writes only for edge solids that fit its store.
inline void test_filigree_admits_solids_within_the_edge_store() {
  using Store = Pullback::Source::SphereTilingEdgeStore;
  auto probe = std::make_unique<FiligreeProbe>();
  for (size_t index = 0; index < FiligreeProbe::FX::PRESET_IDS.size(); ++index)
    HS_EXPECT_TRUE(Store::admits(FiligreeProbe::solid(index)));
  probe->effect.set_clip(0, 1, 0, 1);
  uint8_t last = FiligreeProbe::solid(0);
  for (unsigned solid = 0; solid < Solids::NUM_ENTRIES; ++solid) {
    HS_CONTEXT("solid", static_cast<int>(solid));
    const auto result =
        probe->effect.updateParameter("solid", static_cast<float>(solid));
    HS_EXPECT_EQ(result, Store::admits(solid) ? ParamSetResult::APPLIED
                                              : ParamSetResult::INADMISSIBLE);
    if (Store::admits(solid))
      last = static_cast<uint8_t>(solid);
  }
  HS_EXPECT_EQ(ComposedFrameWhiteBox::params(probe->effect)
                   .template get<"source">()
                   .solid,
               last);
  HS_EXPECT_EQ(probe->effect.updateParameter("output", 1.0f),
               ParamSetResult::INADMISSIBLE);
  probe->draw();
  HS_EXPECT_TRUE(probe->stored(last));
}

/** @brief Filigree's stages sampling the compact Tiling source. */
struct CompactTilingSpec : FiligreeSpec {
  /** @brief Filigree's pipeline with the compact Tiling source.
   * @tparam B Resource binding for the effect. */
  template <typename B>
  using Pipeline = Pullback::Pipeline<
      B, Pullback::Stage::Rotate<Pullback::RotationProvider<B, "rotate">>,
      Pullback::Stage::Displace<typename Pullback::SurfacePolicyFor<
          Pullback::AuthoredDirectSurfaceParams, B, true, "displace">::Type>,
      Pullback::Stage::SampleSphere<typename Pullback::SourcePolicyFor<
          Pullback::Source::CompactTilingSourceParams, B>::Type>,
      Pullback::Stage::Colorize<
          Pullback::Color::GeneratedPalette<Pullback::AuthoredColorProvider<
              B, Pullback::Color::BrightnessEnvelope::NONE>>>,
      Pullback::Stage::Modulate<
          Pullback::Color::Modulate<Pullback::ModulationProvider<
              B, "modulate", Pattern::SourceKind::NOISE,
              Pattern::Evaluation::BAKED_CUBE, true>>>,
      Pullback::Stage::Modulate<
          Pullback::Color::Modulate<Pullback::ModulationProvider<
              B, "modulate1", Pattern::SourceKind::NOISE,
              Pattern::Evaluation::BAKED_CUBE, true>>>>;
};

/** @brief Filigree's presets on the compact Tiling source. */
class CompactTilingProbe
    : public Pullback::ComposedEffect<SMALL_W, SMALL_H, CompactTilingProbe,
                                      CompactTilingSpec> {
  using Base = Pullback::ComposedEffect<SMALL_W, SMALL_H, CompactTilingProbe,
                                        CompactTilingSpec>;
  using Product = Filigree<SMALL_W, SMALL_H>;

public:
  using Params = Pullback::ParamsFor<CompactTilingSpec>; ///< Probe parameters.

  static constexpr auto EFFECT_ID = Product::EFFECT_ID; ///< Probe identity.
  static constexpr uint16_t PRESET_DWELL_FRAMES =
      Product::PRESET_DWELL_FRAMES; ///< Hold between presets.
  static constexpr auto PRESET_IDS = Product::PRESET_IDS; ///< Preset IDs.

  /** @brief Returns a Filigree preset on the compact source.
   * @param index Preset index.
   * @return The preset's parameters and departure. */
  static constexpr PresetEntry<Params> preset(size_t index) {
    const auto row = Product::preset(index);
    Params params;
    params.template get<"color">() = row.params.template get<"color">();
    params.template get<"displace">() = row.params.template get<"displace">();
    params.template get<"modulate">() = row.params.template get<"modulate">();
    params.template get<"modulate1">() = row.params.template get<"modulate1">();
    params.template get<"rotate">() = row.params.template get<"rotate">();
    static_cast<Pullback::Source::SphericalTilingSourceParams &>(
        params.template get<"source">()) = row.params.template get<"source">();
    return {params, row.segue};
  }

  /** @brief Supplies the first preset.
   * @return First preset parameters. */
  static constexpr Params initial_params() { return preset(0).params; }

  /** @brief Binds the probe's choreography.
   * @return Type-only hook list. */
  static consteval auto choreography_hooks() {
    return Base::choreography_hooks()
        .template extend<
            CompactTilingProbe,
            Control::HookBinding<Control::ChoreographyHook::INITIAL_PARAMS,
                                 &CompactTilingProbe::initial_params>,
            Control::HookBinding<Control::ChoreographyHook::PRESET_ROW,
                                 &CompactTilingProbe::preset>>();
  }
};

/// The compact Tiling source admits every solid by GUI write, and draws the
/// solids that overflow the edge store exactly as fresh derived builds do.
inline void test_compact_tiling_draws_every_solid() {
  using namespace Pullback::Source;
  using Store = SphereTilingCompactStore;
  constexpr auto check_store = []<typename T>() {
    static_assert(!std::is_copy_constructible_v<T> &&
                  !std::is_copy_assignable_v<T>);
    static_assert(!std::is_move_constructible_v<T> &&
                  !std::is_move_assignable_v<T>);
  };
  check_store.template operator()<Store>();
  check_store.template operator()<SphereTilingEdgeStore>();
  check_store.template operator()<SphereTilingEndpoints>();
  reset_globals();
  pin_frame_clock(0);
  auto effect = std::make_unique<CompactTilingProbe>();
  effect->init();
  effect->set_clip(0, 1, 0, 1);
  int clock = 0;
  const auto draw = [&] { draw_pinned_frame(*effect, ++clock); };
  draw();
  FreshBuildScratch build(1 << 20);
  size_t settled = 0;
  for (int round = 0; round < 2; ++round) {
    for (unsigned solid = 0; solid < Solids::NUM_ENTRIES; ++solid) {
      HS_CONTEXT("solid", static_cast<int>(solid));
      HS_EXPECT_EQ(effect->updateParameter("solid", static_cast<float>(solid)),
                   ParamSetResult::APPLIED);
      draw();
      const auto *store = static_cast<const Store *>(
          ComposedFrameWhiteBox::current_frame(*effect).source_store);
      HS_EXPECT_TRUE(store != nullptr);
      if (!store)
        return;
      HS_EXPECT_EQ(store->built_solid(), solid);
      const EdgeEncoding records = Store::encoding(solid);
      if (records == EdgeEncoding::STORED)
        continue;
      const auto fresh =
          SphereTilingDerivedBuilder::view(SphereTilingDerivedBuilder::build(
              solid, build.block, *build.a, *build.b,
              records == EdgeEncoding::PACKED));
      const auto params =
          ComposedFrameWhiteBox::params(*effect).template get<"source">();
      const SphereTilingEdgeBand band(params.line_thickness,
                                      params.line_softness);
      const auto stored = store->edges();
      HS_EXPECT_TRUE(stored.is_derived);
      for (int i = 0; i < 1024; ++i) {
        const auto direction = math::fib_spiral(1024, 0.29f, i);
        const auto projection = math::project_cube_face(direction);
        const auto a =
            stored.sample(direction, band, projection,
                          SphereTilingNarrowIndex::cell_for(projection));
        const auto b = fresh.sample(direction, band);
        HS_EXPECT_EQ(a.coverage, b.coverage);
        HS_EXPECT_EQ(a.value, b.value);
      }
    }
    if (round == 0)
      settled = persistent_arena.get_offset();
  }
  HS_EXPECT_EQ(persistent_arena.get_offset(), settled);
}

/** @brief Filigree's pipeline with a source morph. */
struct TilingMorphSpec : FiligreeSpec {
  /// Samples both authored tiling endpoints during a Lerp.
  static constexpr bool SOURCE_MORPH = true;
};

/** @brief Filigree's presets joined by Lerp departures, with tiling solids
 *         chosen per preset.
 * @tparam FIRST Solid of the first preset.
 * @tparam SECOND Solid of the second preset. */
template <uint8_t FIRST, uint8_t SECOND>
class TilingMorphProbe
    : public Pullback::ComposedEffect<
          SMALL_W, SMALL_H, TilingMorphProbe<FIRST, SECOND>, TilingMorphSpec> {
  using Base = Pullback::ComposedEffect<
      SMALL_W, SMALL_H, TilingMorphProbe<FIRST, SECOND>, TilingMorphSpec>;
  using Product = Filigree<SMALL_W, SMALL_H>;

public:
  using Params = Pullback::ParamsFor<TilingMorphSpec>; ///< Probe parameters.

  static constexpr auto EFFECT_ID = Product::EFFECT_ID; ///< Probe identity.
  static constexpr uint16_t PRESET_DWELL_FRAMES = 84;   ///< Hold between edges.
  static constexpr std::array<std::string_view, 2> PRESET_IDS{
      "thin", "wide"}; ///< Probe preset IDs.
  /// Frames of each Lerp departure.
  static constexpr uint16_t LERP_FRAMES = 24;

  /** @brief Returns a Filigree preset on its probe solid; the second draws a
   *         band wider than the narrow index serves.
   * @param index Probe preset index.
   * @return The endpoint row and its Lerp departure. */
  static constexpr PresetEntry<Params> preset(size_t index) {
    Params params = Product::preset(index).params;
    auto &source = params.template get<"source">();
    source.solid = index == 1 ? SECOND : FIRST;
    source.line_thickness = index == 1 ? 6.0f : 1.0f;
    return {params, Segue::Preset::Lerp{LERP_FRAMES, math::ease_in_out_sin}};
  }

  /** @brief Supplies the first preset.
   * @return First preset parameters. */
  static constexpr Params initial_params() { return preset(0).params; }

  /** @brief Binds the probe's choreography.
   * @return Type-only hook list. */
  static consteval auto choreography_hooks() {
    return Base::choreography_hooks()
        .template extend<
            TilingMorphProbe,
            Control::HookBinding<Control::ChoreographyHook::INITIAL_PARAMS,
                                 &TilingMorphProbe::initial_params>,
            Control::HookBinding<Control::ChoreographyHook::PRESET_ROW,
                                 &TilingMorphProbe::preset>>();
  }
};

/// Filigree's solids, morphing within the persistent budget.
using FiligreeSolidsMorph = TilingMorphProbe<
    FiligreeProbe::FX::preset(0).params.template get<"source">().solid,
    FiligreeProbe::FX::preset(1).params.template get<"source">().solid>;
/// Two derived solids whose endpoint block cannot fit the persistent budget.
using OversizedSolidsMorph = TilingMorphProbe<36, 38>;

static_assert(ComposedFrameWhiteBox::footprint_bytes<FiligreeSolidsMorph>() <=
              DEVICE_PERSISTENT_BUDGET);
static_assert(ComposedFrameWhiteBox::footprint_bytes<OversizedSolidsMorph>() >
              DEVICE_PERSISTENT_BUDGET);

/// The outgoing wide band stays available through the first post-morph frame.
inline void test_tiling_morph_retains_wide_index() {
  using namespace Pullback::Source;
  reset_globals();
  auto thin = FiligreeSolidsMorph::preset(0).params.template get<"source">();
  auto wide = thin;
  wide.line_thickness = 6.0f;
  const SphereTilingEdgeBand thin_band(thin.line_thickness, thin.line_softness);
  const SphereTilingEdgeBand wide_band(wide.line_thickness, wide.line_softness);
  using Store = SphereTilingEndpointStore<SphereTilingEdgeStore::BYTES>;
  const auto store = std::make_unique<Store>();
  HS_EXPECT_TRUE(SphereTilingEdgeStore::thin_band(thin));
  HS_EXPECT_FALSE(SphereTilingEdgeStore::thin_band(wide));
  HS_EXPECT_TRUE(store->refresh(wide));
  HS_EXPECT_FALSE(store->refresh(wide, thin));
  HS_EXPECT_FALSE(store->refresh(thin));
  HS_EXPECT_FALSE(store->edges_for(wide.solid, wide_band).stored.edges.empty());

  HS_EXPECT_TRUE(store->refresh(thin));
  HS_EXPECT_TRUE(store->edges_for(wide.solid, wide_band).stored.edges.empty());
  const auto narrow = store->edges_for(thin.solid, thin_band).stored;
  HS_EXPECT_FALSE(narrow.edges.empty());
  HS_EXPECT_FALSE(narrow.narrow.cells.empty());

  auto thinner = thin;
  thinner.line_thickness *= 0.5f;
  HS_EXPECT_FALSE(store->refresh(thin, thinner));
  HS_EXPECT_TRUE(store->refresh(wide));
  HS_EXPECT_FALSE(store->edges_for(wide.solid, wide_band).stored.edges.empty());

  auto from = thin;
  from.solid = 0;
  auto to = thin;
  to.solid = 31;
  HS_EXPECT_TRUE(store->refresh(from, to));
  HS_EXPECT_FALSE(store->edges_for(from.solid, thin_band).stored.edges.empty());
  const auto incoming = store->edges_for(to.solid, thin_band).stored;
  HS_EXPECT_FALSE(incoming.narrow.cells.empty());
  to.line_thickness = wide.line_thickness;
  HS_EXPECT_TRUE(store->refresh(to));
  HS_EXPECT_FALSE(store->edges_for(from.solid, thin_band).stored.edges.empty());
  HS_EXPECT_FALSE(store->edges_for(to.solid, wide_band).stored.edges.empty());
  store->refresh(to);
  HS_EXPECT_TRUE(store->edges_for(from.solid, thin_band).stored.edges.empty());
}

/// A completed or cancelled morph retains both endpoints for one frame.
inline void test_tiling_morph_reuses_resting_endpoint() {
  using namespace Pullback::Source;
  using Store = SphereTilingEndpointStore<SphereTilingEdgeStore::BYTES>;
  reset_globals();
  const auto thin =
      FiligreeSolidsMorph::preset(0).params.template get<"source">();
  const SphereTilingEdgeBand thin_band(thin.line_thickness, thin.line_softness);
  auto from = thin;
  from.solid = 0;
  auto to = thin;
  to.solid = 31;
  for (const bool cancelled : {false, true}) {
    HS_CONTEXT("cancelled", cancelled);
    const auto &live = cancelled ? from : to;
    const auto &other = cancelled ? to : from;
    const auto resting = std::make_unique<Store>();
    HS_EXPECT_TRUE(resting->refresh(to));
    HS_EXPECT_TRUE(resting->refresh(from, to));
    HS_EXPECT_EQ(resting->builds, 2u);
    HS_EXPECT_FALSE(resting->refresh(live));
    HS_EXPECT_EQ(resting->builds, 2u);
    HS_EXPECT_FALSE(
        resting->edges_for(live.solid, thin_band).stored.edges.empty());
    HS_EXPECT_FALSE(
        resting->edges_for(other.solid, thin_band).stored.edges.empty());
    HS_EXPECT_FALSE(resting->refresh(live));
    HS_EXPECT_FALSE(
        resting->edges_for(live.solid, thin_band).stored.edges.empty());
    HS_EXPECT_TRUE(
        resting->edges_for(other.solid, thin_band).stored.edges.empty());
  }
}

/// Tiling blends and preset jumps match fresh endpoint coverage at column time.
inline void test_tiling_morph_blends_stored_endpoints() {
  using namespace Pullback;
  using FX = FiligreeSolidsMorph;
  using Tiling = Source::SphericalTilingSourceParams;
  using Policy = SourcePolicyFor<Tiling, FX::Binding>::Type;
  static_assert(std::is_same_v<
                Policy,
                Source::MorphTilingEdges<SourceProvider<FX::Binding, Tiling>>>);
  using Geometry = Source::SphereTilingGeometry;
  using Store = Source::SphereTilingEdgeStore;
  const Tiling thin = FX::preset(0).params.template get<"source">();
  const Tiling wide = FX::preset(1).params.template get<"source">();
  HS_EXPECT_TRUE(Store::thin_band(thin));
  HS_EXPECT_FALSE(Store::thin_band(wide));
  constexpr auto ADMITTED = decltype(FX::choreography_hooks())::function<
      Control::ChoreographyHook::TRANSITION_ADMITTED>();
  HS_EXPECT_TRUE(ADMITTED(FX::preset(0).params, FX::preset(1).params));
  auto oversized = FX::preset(0).params;
  oversized.template get<"source">().solid = 36;
  HS_EXPECT_FALSE(ADMITTED(oversized, FX::preset(1).params));

  FreshBuildScratch build(3 << 20);
  const auto fresh = [&](const Tiling &params, Geometry::Indices indices,
                         size_t slot) {
    return Geometry::build(params.solid,
                           std::span(build.block).subspan(slot << 20, 1 << 20),
                           *build.a, *build.b, indices)
        .edge_view();
  };
  const auto thin_narrow = fresh(thin, Geometry::Indices::NARROW, 0);
  const auto thin_coarse = fresh(thin, Geometry::Indices::COARSE, 1);
  const auto wide_coarse = fresh(wide, Geometry::Indices::COARSE, 2);
  const auto band = [](const Tiling &params) {
    return Source::SphereTilingEdgeBand(params.line_thickness,
                                        params.line_softness);
  };
  struct Endpoint {
    Source::SphereTilingAnyEdgeView edges;
    Source::SphereTilingEdgeBand band;
  };
  const auto expect_frame = [&](const FX::FrameState &frame, const Endpoint &a,
                                const Endpoint &b, float mix) {
    const auto prepared = Policy::prepare(frame);
    HS_EXPECT_EQ(prepared.mixed, mix > 0.0f && mix < 1.0f);
    Policy::Prepared from{}, to{};
    from.edges = a.edges;
    from.band = a.band;
    to.edges = b.edges;
    to.band = b.band;
    if (prepared.mixed)
      HS_EXPECT_EQ(prepared.mix, mix);
    bool distinct = false;
    int covered = 0;
    for (int i = 0; i < 1024; ++i) {
      const SphereSample input{math::fib_spiral(1024, 0.41f, i), 0.0f};
      const auto actual = Policy::sample(input, frame, prepared);
      const auto x = Policy::sample(input, frame, from);
      const auto y = Policy::sample(input, frame, to);
      const float outgoing = x.coverage * (1.0f - mix);
      const float incoming = y.coverage * mix;
      HS_EXPECT_NEAR(actual.coverage, outgoing + incoming, 1e-6f);
      HS_EXPECT_NEAR(actual.coverage * actual.value,
                     outgoing * x.value + incoming * y.value, 1e-6f);
      distinct |= x.coverage != y.coverage;
      covered += actual.coverage > 0.0f;
    }
    if (prepared.mixed)
      HS_EXPECT_TRUE(distinct);
    HS_EXPECT_GT(covered, 0);
  };

  reset_globals();
  pin_frame_clock(0);
  auto effect = std::make_unique<FX>();
  effect->init();
  effect->set_clip(0, 1, 0, 1);
  int clock = 0;
  const auto draw = [&] {
    draw_pinned_frame(*effect, ++clock);
    return ComposedFrameWhiteBox::current_frame(*effect);
  };
  // `settled` is the resting solid's draw from the second unmorphed frame.
  const auto lerp = [&](size_t index, const Endpoint &a, const Endpoint &b,
                        const Endpoint &settled) {
    HS_CONTEXT("departing preset", static_cast<int>(index));
    HS_EXPECT_TRUE(effect->start_document_transition(index, 1 - index));
    auto previous = draw();
    HS_EXPECT_TRUE(previous.source_morph.mixed());
    expect_frame(previous, a, b, previous.source_morph.mix);
    int unmorphed = 0;
    for (int tick = 2; tick <= FX::LERP_FRAMES + 3; ++tick) {
      HS_CONTEXT("tick", tick);
      const auto current = draw();
      const auto &morph = current.source_morph;
      unmorphed = morph.from ? 0 : unmorphed + 1;
      const Endpoint &live = unmorphed > 1 ? settled : b;
      if (tick < FX::LERP_FRAMES) {
        HS_EXPECT_TRUE(morph.mixed());
        HS_EXPECT_NEAR(
            morph.mix,
            math::ease_in_out_sin(static_cast<float>(tick) / FX::LERP_FRAMES),
            1e-6f);
      }
      if (morph.from)
        expect_frame(current, a, b, morph.mix);
      else
        expect_frame(current, live, live, 1.0f);
      const auto column = FrameInterval(previous, current).at(0.5f);
      if (column.source_morph.from) {
        HS_EXPECT_NEAR(column.source_morph.mix,
                       math::ease_in_out_sin(
                           hs::lerp(previous.source_morph.linear,
                                    morph.from ? morph.linear : 1.0f, 0.5f)),
                       1e-6f);
        expect_frame(column, a, b, column.source_morph.mix);
      } else {
        expect_frame(column, live, live, 1.0f);
      }
      if (tick == FX::LERP_FRAMES) {
        const auto late = FrameInterval(previous, current).at(0.999f);
        HS_EXPECT_LT(late.source_morph.linear, 1.0f);
        HS_EXPECT_EQ(late.source_morph.mix, 1.0f);
        expect_frame(late, a, b, 1.0f);
      }
      previous = current;
    }
    HS_EXPECT_GT(unmorphed, 1);
  };
  const Endpoint narrow_thin{{thin_narrow}, band(thin)};
  const Endpoint coarse_thin{{thin_coarse}, band(thin)};
  const Endpoint coarse_wide{{wide_coarse}, band(wide)};
  expect_frame(draw(), narrow_thin, narrow_thin, 0.0f);
  size_t settled = 0;
  for (int round = 0; round < 2; ++round) {
    HS_CONTEXT("round", round);
    lerp(0, narrow_thin, coarse_wide, coarse_wide);
    lerp(1, coarse_wide, coarse_thin, narrow_thin);
    if (round == 0)
      settled = persistent_arena.get_offset();
  }
  HS_EXPECT_EQ(persistent_arena.get_offset(), settled);

  const auto previous = draw();
  HS_EXPECT_TRUE(effect->selectPreset(1));
  const auto current = draw();
  expect_frame(FrameInterval(previous, current).at(0.5f), coarse_wide,
               coarse_wide, 1.0f);
}
} // namespace hs_test::composed_effect_tests
