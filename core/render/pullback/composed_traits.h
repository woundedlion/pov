/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

#include <cstddef>
#include <type_traits>
#include "core/color/authored_palette.h"
#include "core/color/gamut_lut.h"
#include "core/color/palette_cycler.h"
#include "core/control/params.h"
#include "core/memory.h"
#include "core/render/pullback/chamber_noise_cache.h"
#include "core/render/pullback/composed_descriptors.h"
#include "core/render/pullback/composed_interval.h"
#include "core/render/pullback/composed_palette.h"
#include "core/render/pullback/composed_spec_policies.h"

/** @file composed_traits.h
 * @brief `ComposedTraits`, the compile-time policy of a composed effect.
 */

namespace Pullback {

namespace ComposedDetail {
/** @brief Chamber of a mirror-set kaleidoscope.
 * @tparam MIRRORS Chamber mirror normals.
 * @return Chart of the chamber, or null for an uncharted mirror set. */
template <const auto &MIRRORS>
consteval const Modulation::ChamberGeometry *mirror_chamber() {
  using namespace Modulation;
  if constexpr (&MIRRORS == &lenses::TETRAHEDRAL_MIRRORS)
    return &TETRAHEDRAL_CHAMBER;
  else if constexpr (&MIRRORS == &lenses::OCTAHEDRAL_MIRRORS)
    return &OCTAHEDRAL_CHAMBER;
  else if constexpr (&MIRRORS == &lenses::DODECAHEDRAL_MIRRORS)
    return &DODECAHEDRAL_CHAMBER;
  else if constexpr (&MIRRORS == &lenses::TRIANGULAR_PRISM_MIRRORS)
    return &TRIANGULAR_PRISM_CHAMBER;
  else if constexpr (&MIRRORS == &lenses::SQUARE_PRISM_MIRRORS)
    return &SQUARE_PRISM_CHAMBER;
  else if constexpr (&MIRRORS == &lenses::PENTAGONAL_PRISM_MIRRORS)
    return &PENTAGONAL_PRISM_CHAMBER;
  else if constexpr (&MIRRORS == &lenses::HEXAGONAL_PRISM_MIRRORS)
    return &HEXAGONAL_PRISM_CHAMBER;
  else if constexpr (&MIRRORS == &lenses::OCTAGONAL_PRISM_MIRRORS)
    return &OCTAGONAL_PRISM_CHAMBER;
  else
    return nullptr;
}
/** @brief A lens without a compile-time chamber.
 * @return Null. */
consteval const Modulation::ChamberGeometry *lens_chamber(const void *) {
  return nullptr;
}
/** @brief The azimuthal kaleidoscope's twelfth-turn wedge.
 * @return Wedge chart. */
consteval const Modulation::ChamberGeometry *
lens_chamber(const Lens::Kaleidoscope *) {
  return &Modulation::AZIMUTHAL_WEDGE_CHAMBER;
}
/** @brief The dodecahedral chamber.
 * @return Dodecahedral chart. */
consteval const Modulation::ChamberGeometry *
lens_chamber(const Lens::DodecahedralKaleidoscope *) {
  return &Modulation::DODECAHEDRAL_CHAMBER;
}
/** @brief A mirror-set kaleidoscope's chamber.
 * @tparam MIRRORS Chamber mirror normals.
 * @return Chart of the chamber, or null. */
template <const auto &MIRRORS>
consteval const Modulation::ChamberGeometry *
lens_chamber(const Lens::PolyhedralKaleidoscope<MIRRORS> *) {
  return mirror_chamber<MIRRORS>();
}
/** @brief Chamber chart of a lens policy, or null.
 * @tparam LensT Lens policy, or void. */
template <typename LensT>
inline constexpr const Modulation::ChamberGeometry *LENS_CHAMBER =
    lens_chamber(static_cast<const LensT *>(nullptr));

/** @brief Chart of a spec's chamber noise cache, or void without one.
 * @tparam SpecT Effect spec. */
template <typename SpecT> struct PhaseNoiseChartOf {
  /// Chart of the last lens's chamber at the spec's largest noise scale.
  using Type = typename decltype([] {
    if constexpr (SpecT::TEMPORAL.noise() == PhaseNoise::CHAMBER_CACHE &&
                  LENS_CHAMBER<typename MetadataFor<SpecT>::LensPolicy>)
      return std::type_identity<Modulation::ChamberChart<
          *LENS_CHAMBER<typename MetadataFor<SpecT>::LensPolicy>,
          SpecT::TEMPORAL.noise_scale()>>{};
    else
      return std::type_identity<void>{};
  }())::type;
};
} // namespace ComposedDetail

/**
 * @brief Policy constants, derived types and spec rules of one composed
 *        effect; holds no state.
 * @tparam W Canvas width in pixels.
 * @tparam SpecT The effect's `Spec`.
 */
template <int W, typename SpecT> struct ComposedTraits {
  using Params = ParamsFor<SpecT>; ///< Keyed parameter storage of the Spec.
  using ColorFamily = std::remove_cvref_t<
      decltype(std::declval<Params &>()
                   .template get<"color">())>; ///< Color controls.
  static constexpr bool AUTHORED_PALETTE =
      std::is_same_v<ColorFamily,
                     Color::AuthoredColorParams>; ///< Full authored sources.
  using Spec = SpecT;                  ///< The effect's ranked stage Spec.
  using Metadata = MetadataFor<SpecT>; ///< Topology derived from typed stages.
  /// Whether runtime identities follow authored nodes.
  static constexpr bool AUTHORED_TOPOLOGY = SpecT::AUTHORED_TOPOLOGY;
  /// Whether the effect samples time across each two-arm half-turn.
  static constexpr bool TEMPORAL_SAMPLING = SpecT::TEMPORAL.sampling();
  /// Whether eligible color modulations sample one phase per column.
  static constexpr bool COLOR_PHASE = ComposedDetail::COLOR_PHASE<SpecT>;
  /// Whether an eligible final temporal color layer is fused.
  static constexpr bool FUSED_TEMPORAL_COLOR =
      ComposedDetail::FUSED_TEMPORAL_COLOR<SpecT>;
  /// Whether the palette retains interval OKLab bases.
  static constexpr bool PALETTE_LAB_CACHE =
      ComposedDetail::PALETTE_LAB_CACHE<SpecT>;
  static_assert(Metadata::ColorModes::LAB_CACHE == PALETTE_LAB_CACHE,
                "palette base cache policy must match its runtime storage");
  static_assert(Metadata::ColorModes::FUSED_TEMPORAL_COLOR ==
                    FUSED_TEMPORAL_COLOR,
                "temporal color fusion policy must match its spec");
  /// Whether the palette retains final hue colors over its interval bases.
  static constexpr bool PALETTE_RGB_CACHE =
      ComposedDetail::PALETTE_RGB_CACHE<SpecT>;
  /// Whether the final hue cache stores only one admitted midpoint row.
  static constexpr bool PALETTE_RGB_MIDPOINT_ONLY =
      SpecT::TEMPORAL.cache() == PaletteCache::LAB_RGB_MIDPOINT;
  static_assert(!PALETTE_RGB_CACHE || SpecT::PALETTE_LAB_VALUES ==
                                          HueRotationLutView::VALUE_STEPS,
                "final hue caches require the hue-rotation value grid");
  /// Whether chamber direct noise is cached at temporal endpoints.
  static constexpr bool PHASE_NOISE_CACHE =
      SpecT::TEMPORAL.noise() == PhaseNoise::CHAMBER_CACHE;
  /// Chart of the last lens's chamber, or null.
  static constexpr const Modulation::ChamberGeometry *NOISE_CHAMBER =
      ComposedDetail::LENS_CHAMBER<typename Metadata::LensPolicy>;
  static_assert(!PHASE_NOISE_CACHE || NOISE_CHAMBER,
                "phase noise cache requires the last lens to fold into a "
                "compile-time symmetry chamber");
  /// Chart of cached chamber noise, or void.
  using NoiseChart = typename ComposedDetail::PhaseNoiseChartOf<SpecT>::Type;
  /// Whether the dodecahedral reflection matrices are copied into RAM.
  static constexpr bool CACHE_DODECAHEDRAL_MATRICES =
      SpecT::DODECAHEDRAL_CACHE.matrices;
  /// Whether the dodecahedral cube classifiers are copied into RAM.
  static constexpr bool CACHE_DODECAHEDRAL_FACES =
      SpecT::DODECAHEDRAL_CACHE.faces;
  static_assert(
      !CACHE_DODECAHEDRAL_MATRICES ||
          Metadata::template ANY_LENS<ComposedDetail::IsDodecahedralTableLens>,
      "cached dodecahedral matrices require a dodecahedral lens");
  static_assert(
      !CACHE_DODECAHEDRAL_FACES ||
          Metadata::template ANY_LENS<ComposedDetail::IsDodecahedralTableLens>,
      "cached cube classifiers require a dodecahedral lens");
  static_assert(!TEMPORAL_SAMPLING || (W >= 2 && W % 2 == 0),
                "Column-time sampling requires an even two-arm canvas width");
  /// Parameter family of the effect's sample stage.
  using SourceFamily = typename Params::template Family<"source">;
  /// Whether the source policy blends authored endpoint fields.
  static constexpr bool SOURCE_MORPH =
      SpecT::SOURCE_MORPH || requires { typename SourceFamily::PlanarWeights; };
  /// Spatial frame layout with optional column-time retention.
  using SpatialFrame =
      std::conditional_t<TEMPORAL_SAMPLING,
                         FrameIntervalState<Params, PHASE_NOISE_CACHE>,
                         Pullback::FrameState<Params, PHASE_NOISE_CACHE>>;
  /// Frame context, including retained color resources when sampling time.
  using FrameState = std::conditional_t<
      SpecT::HEX_MORPH_TABLE, Source::HexMorphFrame<SpatialFrame>,
      std::conditional_t<SOURCE_MORPH, Source::EndpointMorphFrame<SpatialFrame>,
                         SpatialFrame>>;

  static_assert(
      !SpecT::HEX_MORPH_TABLE ||
          (SOURCE_MORPH &&
           std::is_base_of_v<Source::FixedTessellationParams<
                                 Pattern::TessellationKind::HEXAGONAL,
                                 Pattern::TessellationFill::CELLS>,
                             SourceFamily>),
      "HEX_MORPH_TABLE requires source morphing over a fixed hexagonal-cell "
      "tessellation source");
  using Binding = Pullback::Binding<FrameState, SpecT>; ///< Pipeline binding.
  /// Whether projection controls are present.
  static constexpr bool HAS_FRAME_PARAMS = Params::template HAS<"projection">;
  /// Whether the projection orientation follows a random walk and spin.
  static constexpr bool ANIMATED_PROJECTION =
      SpecT::PROJECTION_MOTION != ProjectionMotion::STATIC && HAS_FRAME_PARAMS;
  /// Whether the projection frame spins and wanders on the tilted base.
  static constexpr bool TILTED_PROJECTION_FRAME =
      SpecT::PROJECTION_MOTION == ProjectionMotion::ANIMATED_TILTED;
  static_assert(!TILTED_PROJECTION_FRAME ||
                    (ANIMATED_PROJECTION &&
                     !requires(Params p) {
                       p.template get<"projection">().frame;
                     }),
                "ANIMATED_TILTED motion needs projection controls without an "
                "authored frame parameter");
  /// Whether the effect retains palette hue tables.
  static constexpr bool HUE_ROTATION_LUT =
      Metadata::MODULATION && SpecT::HUE_ROTATION_LUT;
  /**
   * @brief Whether any resource of a kind samples a noise field.
   * @tparam Kind Resource kind to test.
   * @return True when a `Kind` resource satisfies
   *         `ComposedDetail::RESOURCE_NOISE`.
   */
  template <ResourceKind Kind> static consteval bool has_noise() {
    bool result = false;
    Params{}.visit([&]<typename Resource>(const auto &) {
      if constexpr (Resource::KIND == Kind &&
                    ComposedDetail::RESOURCE_NOISE<Resource>)
        result = true;
    });
    return result;
  }
  /// Whether a surface resource samples noise.
  static constexpr bool HAS_SURFACE_NOISE = has_noise<ResourceKind::SURFACE>();
  /// Whether a warp resource samples noise.
  static constexpr bool HAS_WARP_NOISE = has_noise<ResourceKind::WARP>();
  /// Whether a source resource samples noise.
  static constexpr bool HAS_SOURCE_NOISE = has_noise<ResourceKind::SOURCE>();
  /// The Spec's pipeline bound to this effect's frame.
  using RenderPipeline = typename ComposedDetail::EndpointSpanPipeline<
      typename SpecT::template Pipeline<Binding>,
      typename Binding::FrameState>::Type;
  static_assert(!SpecT::FACTORED_COLUMNS || RenderPipeline::LINEAR_COLUMNS,
                "factored columns require a rotation/projection prefix");
  static_assert((Metadata::COVERAGE != ProjectionCoverageMode::EDGE_FADE &&
                 Metadata::COVERAGE !=
                     ProjectionCoverageMode::EDGE_FADE_SQUARED) ||
                    Metadata::EDGE_DISTANCE_AVAILABLE,
                "edge-fade coverage requires projection edge distance");
  static_assert(!Metadata::DISPLACEMENT || Metadata::PATH_TRACKED,
                "displacement modulation requires pipeline path tracking");
  /// Prepared per-frame state the pipeline shades from.
  using Frame = typename RenderPipeline::Frame;

  /** Descriptors the arena-backed parameter array holds; every slider an effect
      registers has to fit. */
  static constexpr size_t PARAM_CAPACITY =
      ComposedDetail::parameter_count<SpecT>(typename Params::ResourceTypes{}) +
      SpecT::EFFECT_PARAMETERS;

  /**
   * @brief Persistent-arena bytes one effect instance claims.
   * @details init() takes the palette cycler's generated arena, the external
   * ParamDef array, one State, qualified parameter names and, on device, the
   * full gamut LUT. An authored-palette effect's first draw bakes one palette;
   * a temporal effect clones one palette bake. The GUI bridge also budgets
   * all palette fade allocations.
   * @tparam State The runtime's persistent aggregate.
   * @tparam Device Whether to budget device allocations.
   * @return Upper bound on the instance's persistent allocations.
   */
  template <typename State, bool Device = false>
  static consteval size_t footprint_bytes() {
    constexpr size_t DEVICE_PARAM_BYTES = 32;
    constexpr size_t DEVICE_PARAM_ALIGNMENT = 4;
    return (SpecT::CACHE_FULL_GAMUT_LUT
                ? gamut_lut_bytes(GAMUT_LUT_ANGLE_STEPS, GAMUT_LUT_L_STEPS)
                : 0) +
           PaletteCycler::generated_arena_bytes() +
           (Device
                ? 0
                : ComposedPalette<ComposedTraits>::source_fade_arena_bytes()) +
           (AUTHORED_PALETTE ? BakedPalette::required_arena_bytes() : 0) +
           PARAM_CAPACITY * (Device ? DEVICE_PARAM_BYTES : sizeof(ParamDef)) +
           sizeof(State) + alignof(State) +
           (TEMPORAL_SAMPLING ? BakedPalette::required_arena_bytes() : 0) +
           (Device ? DEVICE_PARAM_ALIGNMENT : alignof(ParamDef)) +
           ComposedDetail::parameter_name_bytes<SpecT>(
               typename Params::ResourceTypes{});
  }
};

} // namespace Pullback
