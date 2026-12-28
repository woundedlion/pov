/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <string_view>
#include <tuple>
#include <type_traits>
#include <utility>
#include "core/render/pullback/composed_planar.h"
#include "core/render/pullback/composed_spec_policies.h"

/** @file composed_policies.h
 * @brief Composed-effect authored controls and policy selectors keyed on
 * parameter families and projection kind.
 */

namespace Pullback {

/// Fixed spatial modulation consumes a unit direction at every endpoint.
template <typename B, ResourceKey Key, Pattern::SourceKind Source,
          Pattern::Evaluation Evaluation, bool Phase>
inline constexpr bool
    Detail::FIXED_SPATIAL_MODULATION<Stage::Modulate<Color::Modulate<
        ModulationProvider<B, Key, Source, Evaluation, false, Phase>>>> =
        Source != Pattern::SourceKind::DISPLACEMENT;

/// A translating affine advances each morphed field in its own repeat lattice.
template <typename Provider, typename S, typename Weight, typename Coverage>
struct Detail::PrepareAdjacent<Stage::Warp<Warp::AffineFrame<Provider>>,
                               Stage::Sample<S, Weight, Coverage>> {
  /// Sampling stage whose endpoint offsets are updated.
  using Sample = Stage::Sample<S, Weight, Coverage>;
  /** @brief Binds the affine repeat offsets to the adjacent source.
   * @param frame Column frame.
   * @param warp Prepared affine transform.
   * @param sample Prepared sampling stage. */
  template <typename Frame, typename WarpState, typename SampleState>
  static void bind(const Frame &frame, const WarpState &warp,
                   SampleState &sample)
    requires requires { Provider::endpoint_offsets(frame, warp); }
  {
    auto &source = [&]() -> auto & {
      if constexpr (Sample::template MATERIAL_PREPARES<
                        typename Provider::Binding>)
        return std::get<0>(sample);
      else
        return sample;
    }();
    if constexpr (requires { source.endpoint_offsets; })
      source.endpoint_offsets = Provider::endpoint_offsets(frame, warp);
  }
};

/** @brief Affine coordinates followed by a tessellation depend only on the
 * working plane coordinate. */
template <typename Provider, typename SourceState,
          Pattern::TessellationKind Kind, Pattern::TessellationFill Fill,
          typename Weight, typename Coverage>
struct Detail::CoordinateOnlyWarp<
    Stage::Warp<Warp::AffineFrame<Provider>>,
    Stage::Sample<Source::Tessellation<SourceState, Kind, Fill>, Weight,
                  Coverage>> {
  using Affine = Warp::AffineFrame<Provider>; ///< Canonical affine transform.

  /// Scan-local evaluator and the last rounded displacement of its translation.
  template <typename Evaluator> struct TranslationColumn {
    /// Evaluator for the current column.
    Evaluator evaluator;
    /// Last rounded plane displacement.
    mutable math::Complex delta{};
    /// Path length of the cached displacement.
    mutable float distance = 0.0f;

    /// @return The column wrapper for shading.
    const TranslationColumn &operator()() const { return *this; }
    /// @return Whether the bound evaluator samples displacement.
    bool reads_path_length() const { return evaluator().reads_path_length(); }
    /** @brief Shades the sampled field with the bound evaluator.
     * @param field Field and its provenance.
     * @return Shaded color. */
    Color4 shade(const FieldSample &field) const {
      return evaluator().shade(field);
    }
  };

  /** @brief Gives a scan column its own last-delta cache for a translating lattice.
   * @param evaluator Shader bound to the column.
   * @return Evaluator with independent translation cache. */
  template <typename Evaluator>
  static auto scan_evaluator(Evaluator evaluator)
    requires(Affine::FORM == Warp::AffineForm::TRANSLATES &&
             requires {
               requires Provider::repeat_reduction() ==
                            Warp::RepeatReduction::GENERAL;
               evaluator().reads_path_length();
             })
  {
    return TranslationColumn<Evaluator>{std::move(evaluator)};
  }

  /** @brief Adds the distance of the actual rounded translation to the plane.
   * @param input Plane coordinate and accumulated path length.
   * @param frame Column frame.
   * @param prepared Prepared affine transform.
   * @param column Column evaluator and its translation cache. */
  template <typename Evaluator>
  static HS_HOT_INLINE void
  apply_tracked(PlaneSample &input, const typename Provider::FrameState &frame,
                const typename Affine::Prepared &prepared,
                const TranslationColumn<Evaluator> &column) {
    const auto before = input.coords;
    apply(input, prepared);
    if (Provider::path_length_required(frame)) {
      const auto delta = input.coords - before;
      if (delta != column.delta) {
        column.delta = delta;
        column.distance =
            Affine::apply(before, input.provenance, frame, prepared)
                .path_length;
      }
      input.path_length += column.distance;
    }
  }

  /** @brief Advances the plane coordinate while preserving its provenance.
   * @param input Plane carrier before the warp.
   * @param prepared Affine frame coefficients. */
  static HS_HOT_INLINE void apply(PlaneSample &input,
                                  const typename Affine::Prepared &prepared) {
    input.coords = Warp::affine_coords<Affine::FORM>(input.coords, prepared);
  }
};

/** @brief Authored controls accompanying an explicit typed stage pipeline.
 * @details Derived specs supply `template <typename B> using Pipeline`.
 * `MetadataFor` exposes the stage topology.
 * Optional `parameter_group_title(std::string_view)` supplies a display
 * title for a parameter group, with nullptr preserving the default. Optional
 * `authored_instance(std::string_view)` supplies the authored node label for a
 * resource key. Optional `RIPPLE_PATH_MODULATION` names the modulation resource
 * whose displacement source gates burst-ripple path tracking. It requires
 * source-morph frames. */
struct Spec {
  /// Parameters the effect registers after its stages' parameters.
  static constexpr size_t EFFECT_PARAMETERS = 0;
  static constexpr bool AUTHORED_TOPOLOGY =
      false; ///< Uses canonical authored node identities.
  /// Blends endpoint fields across a preset edge. A stored source keeps
  /// both endpoints.
  static constexpr bool SOURCE_MORPH = false;
  /// Hue harmony of generated palettes.
  static constexpr PaletteHarmony HARMONY = PaletteHarmony::TRIADIC;
  /// Motion of the projection frame.
  static constexpr ProjectionMotion PROJECTION_MOTION =
      ProjectionMotion::ANIMATED;
  /// Column-time sampling, color fusion and interval palette caches. Final
  /// hue caches need the hue-rotation table's value grid. An authored
  /// brightness envelope keeps them only while NONE at both interval endpoints.
  static constexpr TemporalPolicy TEMPORAL = TemporalPolicy::off();
  /// Bakes palette-coordinate by hue-rotation tables.
  static constexpr bool HUE_ROTATION_LUT = true;
  /// Rebakes hue tables only when a live modulation uses hue rotation.
  static constexpr bool LAZY_HUE_ROTATION_LUT = true;
  /// Limits interval caches to the initial color and modulation controls.
  static constexpr bool INITIAL_CACHE_CONTROLS_ONLY = false;
  /// Palette-coordinate nodes per cached time row.
  static constexpr int PALETTE_LAB_VALUES = 64;
  /// Factors a supported rotation prefix into column bases.
  static constexpr bool FACTORED_COLUMNS = false;
  /// Enables the modulation stack at the fixed meridian.
  static constexpr bool FIXED_COLUMN_STACK = true;
  /// Factors a sphere shader's leading rotation into column bases.
  static constexpr bool FACTORED_SPHERE_COLUMNS = false;
  /// Inlines stage preparation into the column setup kernel.
  static constexpr bool INLINE_COLUMN_PREPARATION = false;
  /// Evaluates moving simplex noise cube taps on first visible use.
  static constexpr bool VISIBLE_CUBE = false;
  /// Bakes endpoint radial transfer curves for burst ripples.
  static constexpr bool RIPPLE_RADIAL_TABLE = false;
  /// Prewarms the first two fixed hex-cell profiles. Their authored shapes must
  /// meet the source field error budget against the analytic kernel.
  static constexpr bool HEX_MORPH_TABLE = false;
  /// Keeps each prepared shading frame in the runtime arena.
  static constexpr bool PERSISTENT_PREPARED_FRAME = true;
  /// Retains a second animated endpoint for Circle preset departures.
  static constexpr bool CIRCLE_DEPARTURES = false;
  /// Keeps the full-resolution gamut table in device persistent storage.
  static constexpr bool CACHE_FULL_GAMUT_LUT = true;
  /// Dodecahedral tables copied into persistent storage; needs a
  /// dodecahedral table lens.
  static constexpr DodecahedralCache DODECAHEDRAL_CACHE = {};
};

/** @brief Catalog identity of one projection algorithm.
 * @param projection Projection algorithm.
 * @return Versioned operator identity, or empty for no projection. */
constexpr std::string_view projection_operator_id(ProjectionKind projection) {
  switch (projection) {
  case ProjectionKind::STEREOGRAPHIC:
    return Projection::OperatorId::STEREOGRAPHIC;
  case ProjectionKind::GNOMONIC_FOLDED:
  case ProjectionKind::GNOMONIC:
    return Projection::OperatorId::GNOMONIC;
  case ProjectionKind::EQUIRECTANGULAR:
    return Projection::OperatorId::EQUIRECTANGULAR;
  case ProjectionKind::FOLDED_SINUSOIDAL:
    return Projection::OperatorId::FOLDED_SINUSOIDAL;
  case ProjectionKind::PEIRCE_SQUARE_FAST:
    return Projection::OperatorId::PEIRCE_SQUARE_FAST;
  case ProjectionKind::PEIRCE:
    return Projection::OperatorId::PEIRCE;
  case ProjectionKind::BONNE:
    return Projection::OperatorId::BONNE;
  case ProjectionKind::AIROCEAN:
    return Projection::OperatorId::AIROCEAN;
  case ProjectionKind::TETRAHEDRAL:
    return Projection::OperatorId::TETRAHEDRAL;
  case ProjectionKind::CUBIC:
    return Projection::OperatorId::CUBIC;
  case ProjectionKind::OCTAHEDRAL:
    return Projection::OperatorId::OCTAHEDRAL;
  case ProjectionKind::DODECAHEDRAL:
    return Projection::OperatorId::DODECAHEDRAL;
  case ProjectionKind::ICOSAHEDRAL:
    return Projection::OperatorId::ICOSAHEDRAL;
  case ProjectionKind::CUBED_SPHERE:
    return Projection::OperatorId::CUBED_SPHERE;
  case ProjectionKind::NONE:
    return {};
  }
  return {};
}

/**
 * @brief Maps a source parameter family to its `Pullback::Source` policy,
 *        exposed as `Type`.
 * @tparam Family Source parameter family.
 * @tparam Binding Frame binding of the effect.
 */
template <typename Family, typename Binding> struct SourcePolicyFor;

namespace ComposedDetail {
/// Runtime state of a source family that keeps none.
struct NoSourceStore {};
} // namespace ComposedDetail

/**
 * @brief Maps a source parameter family to the persistent store the composed
 *        runtime keeps for it, exposed as `Type`.
 * @details A store provides `refresh(family)`, called before each frame and at
 * init, `bind(frame)`, and `same_geometry(a, b)`, which a preset crossfade
 * without a source morph must keep true. For stores that hold both morph
 * endpoints, the traits also expose `template <size_t BYTES> using Endpoints`
 * with `refresh(from, to)`, `pair_bytes(from, to)` and `holds_pair(from, to)`.
 * The single store's `static constexpr size_t BYTES` gives its block
 * capacity and sets the minimum capacity passed to `Endpoints`.
 * @tparam Family Source parameter family.
 */
template <typename Family> struct SourceStoreFor {
  using Type = ComposedDetail::NoSourceStore; ///< No store.
};
/** @brief Grid source. @tparam B Frame binding. */
template <typename B> struct SourcePolicyFor<GridSourceParams, B> {
  using Type = Pullback::Source::Grid<SourceProvider<B, GridSourceParams>>;
};
/** @brief Twin-wave source. @tparam B Frame binding. */
template <typename B> struct SourcePolicyFor<TwinWaveSourceParams, B> {
  using Type =
      Pullback::Source::TwinWave<SourceProvider<B, TwinWaveSourceParams>>;
};
/** @brief Plane bands source. @tparam B Frame binding. */
template <typename B> struct SourcePolicyFor<BandsSourceParams, B> {
  using Type = Pullback::Source::Bands<SourceProvider<B, BandsSourceParams>>;
};
/** @brief Spiral source. @tparam B Frame binding. */
template <typename B> struct SourcePolicyFor<SpiralSourceParams, B> {
  using Type = Pullback::Source::Spiral<SourceProvider<B, SpiralSourceParams>>;
};
/** @brief Fixed-kind tessellation source.
 * @tparam Kind Cell shape.
 * @tparam Fill Cell primitives or edge band.
 * @tparam B Frame binding. */
template <Pattern::TessellationKind Kind, Pattern::TessellationFill Fill,
          typename B>
struct SourcePolicyFor<FixedTessellationParams<Kind, Fill>, B> {
  using Type = Pullback::Source::Tessellation<
      SourceProvider<B, FixedTessellationParams<Kind, Fill>>, Kind, Fill>;
};
/** @brief Planar simplex-noise source. @tparam B Frame binding. */
template <typename B> struct SourcePolicyFor<ProjectedNoiseSourceParams, B> {
  using Type = Pullback::Source::ProjectedNoise<
      SourceProvider<B, ProjectedNoiseSourceParams>, math::NoiseBasis::SIMPLEX>;
};

/** @brief Spherical noise source. @tparam B Frame binding. */
template <typename B>
struct SourcePolicyFor<Source::SphericalNoiseSourceParams, B> {
  using Type = Source::SphericalNoise<
      SourceProvider<B, Source::SphericalNoiseSourceParams>>;
};

/** @brief Spherical cell source. @tparam B Frame binding. */
template <typename B>
struct SourcePolicyFor<Source::SphericalCellsSourceParams, B> {
  using Type = Source::SphericalCells<
      SourceProvider<B, Source::SphericalCellsSourceParams>>;
};

/** @brief Spherical Truchet weave source. @tparam B Frame binding. */
template <typename B>
struct SourcePolicyFor<Source::SphericalTruchetSourceParams, B> {
  using Type = Source::SphericalTruchet<
      SourceProvider<B, Source::SphericalTruchetSourceParams>>;
};

/** @brief Spherical polygon knotwork source. @tparam B Frame binding. */
template <typename B>
struct SourcePolicyFor<Source::SphericalKnotworkSourceParams, B> {
  using Type = Source::SphericalKnotwork<
      SourceProvider<B, Source::SphericalKnotworkSourceParams>>;
};

/** @brief The runtime keeps the Knotwork source's crossing and grid caches. */
template <> struct SourceStoreFor<Source::SphericalKnotworkSourceParams> {
  using Type =
      Source::SphereKnotworkStore; ///< Persistent crossing and grid store.
};

/** @brief Authored source topology. @tparam B Frame binding. */
template <typename B>
struct SourcePolicyFor<Source::AuthoredProjectedNoiseSourceParams, B> {
  using Type = Source::ConfiguredProjectedNoise<
      SourceProvider<B, Source::AuthoredProjectedNoiseSourceParams>>;
};

namespace ComposedDetail {
/** @brief Rebinds a source policy to authored crossing controls.
 * @tparam Policy Existing concrete source policy.
 * @tparam Provider Authored crossing provider. */
template <typename Policy, typename Provider> struct RebindSource;
/** @brief Single-provider source policy.
 * @tparam Policy Source policy template.
 * @tparam Old Original provider.
 * @tparam Provider Authored crossing provider. */
template <template <typename> typename Policy, typename Old, typename Provider>
struct RebindSource<Policy<Old>, Provider> {
  using Type = Policy<Provider>;
};
/** @brief Fixed-kind tessellation policy.
 * @tparam Old Original provider.
 * @tparam Kind Cell shape.
 * @tparam Fill Fill.
 * @tparam Provider Authored crossing provider. */
template <typename Old, Pattern::TessellationKind Kind,
          Pattern::TessellationFill Fill, typename Provider>
struct RebindSource<Source::Tessellation<Old, Kind, Fill>, Provider> {
  using Type = Source::Tessellation<Provider, Kind, Fill>;
};
} // namespace ComposedDetail

/** @brief Twin-wave source with the full authored drift range. @tparam B Frame binding. */
template <typename B>
struct SourcePolicyFor<Source::AuthoredTwinWaveSourceParams, B> {
  using Type =
      Source::TwinWave<SourceProvider<B, Source::AuthoredTwinWaveSourceParams>>;
};
/** @brief Source policy retaining runtime crossing controls.
 * @tparam Family Source-specific family.
 * @tparam B Frame binding. */
template <typename Family, typename B>
struct SourcePolicyFor<Source::AuthoredSampleParams<Family>, B> {
  using Type = typename ComposedDetail::RebindSource<
      typename SourcePolicyFor<Family, B>::Type,
      SourceProvider<B, Source::AuthoredSampleParams<Family>>>::Type;
};

/**
 * @brief Maps a warp parameter family to its `Pullback::Warp` policy, exposed
 *        as `Type`.
 * @tparam Family Warp parameter family.
 * @tparam Binding Frame binding of the effect.
 * @tparam Key Parameter resource key of this warp instance.
 * @tparam TrackPath Whether the warp accumulates path length for hue.
 * @tparam Form Parts an affine warp evaluates; other families take the
 *         default.
 */
template <typename Family, typename Binding, ResourceKey Key, bool TrackPath,
          Warp::AffineForm Form = Warp::AffineForm::GENERAL>
struct WarpPolicyFor;
/**
 * @brief Mirror-tile warp.
 * @tparam B Frame binding.
 * @tparam K Parameter resource key.
 * @tparam T Whether path length is tracked.
 */
template <typename B, ResourceKey K, bool T>
struct WarpPolicyFor<MirrorParams, B, K, T> {
  using Type = Pullback::Warp::MirrorTile<WarpProvider<B, K, MirrorParams, T>>;
};
/**
 * @brief Wave-shear warp.
 * @tparam B Frame binding.
 * @tparam K Parameter resource key.
 * @tparam T Whether path length is tracked.
 */
template <typename B, ResourceKey K, bool T>
struct WarpPolicyFor<WaveShearParams, B, K, T> {
  using Type =
      Pullback::Warp::WaveShear<WarpProvider<B, K, WaveShearParams, T>>;
};
/**
 * @brief Simplex vector-noise warp, flat envelope.
 * @tparam B Frame binding.
 * @tparam K Parameter resource key.
 * @tparam T Whether path length is tracked.
 */
template <typename B, ResourceKey K, bool T>
struct WarpPolicyFor<VectorNoiseParams, B, K, T> {
  using Type =
      Pullback::Warp::VectorNoise<WarpProvider<B, K, VectorNoiseParams, T>,
                                  math::NoiseBasis::SIMPLEX,
                                  Pullback::Warp::FlatEnvelope>;
};
/**
 * @brief Affine-frame warp.
 * @tparam Family Affine parameter family.
 * @tparam B Frame binding.
 * @tparam K Parameter resource key.
 * @tparam T Whether path length is tracked.
 * @tparam F Parts the warp evaluates.
 */
template <typename Family, typename B, ResourceKey K, bool T,
          Warp::AffineForm F>
  requires std::is_base_of_v<AffineParams, Family>
struct WarpPolicyFor<Family, B, K, T, F> {
  using Type =
      Pullback::Warp::AffineFrame<WarpProvider<B, K, Family, T, "source", F>>;
};
/** @brief Orbiting vortex warp.
 * @tparam B Frame binding.
 * @tparam K Resource key.
 * @tparam T Whether path length is tracked. */
template <typename B, ResourceKey K, bool T>
struct WarpPolicyFor<Warp::VortexParams, B, K, T> {
  using Type =
      Pullback::Warp::Vortex<WarpProvider<B, K, Warp::VortexParams, T>>;
};
/** @brief Euler simplex curl flow.
 * @tparam B Frame binding.
 * @tparam K Resource key.
 * @tparam T Whether path length is tracked. */
template <typename B, ResourceKey K, bool T>
struct WarpPolicyFor<CurlFlowParams, B, K, T> {
  using Type = Pullback::Warp::CurlFlow<WarpProvider<B, K, CurlFlowParams, T>,
                                        math::NoiseBasis::SIMPLEX,
                                        Pullback::Warp::Euler1>;
};

/**
 * @brief First-harmonic linear polar-chart warp.
 * @tparam B Frame binding.
 * @tparam K Parameter resource key.
 * @tparam T Whether path length is tracked.
 */
template <typename B, ResourceKey K, bool T>
struct WarpPolicyFor<PolarParams, B, K, T> {
  using Type = Pullback::Warp::PolarChart<WarpProvider<B, K, PolarParams, T>,
                                          Pullback::Warp::LinearPolar, 1>;
};

/** @brief Authored warp topology.
 * @tparam B Frame binding.
 * @tparam K Resource key.
 * @tparam T Whether path length is tracked. */
template <typename B, ResourceKey K, bool T>
struct WarpPolicyFor<Warp::AuthoredWaveShearParams, B, K, T> {
  using Type = Warp::ConfiguredWaveShear<
      WarpProvider<B, K, Warp::AuthoredWaveShearParams, T>>;
};
/** @brief Authored warp topology.
 * @tparam B Frame binding.
 * @tparam K Resource key.
 * @tparam T Whether path length is tracked. */
template <typename B, ResourceKey K, bool T>
struct WarpPolicyFor<Warp::AuthoredVectorNoiseParams, B, K, T> {
  using Type = Warp::ConfiguredVectorNoise<
      WarpProvider<B, K, Warp::AuthoredVectorNoiseParams, T>>;
};
/** @brief Authored warp topology.
 * @tparam B Frame binding.
 * @tparam K Resource key.
 * @tparam T Whether path length is tracked. */
template <typename B, ResourceKey K, bool T>
struct WarpPolicyFor<Warp::AuthoredPolarParams, B, K, T> {
  using Type = Warp::ConfiguredPolarChart<
      WarpProvider<B, K, Warp::AuthoredPolarParams, T>>;
};
/** @brief Authored warp topology.
 * @tparam B Frame binding.
 * @tparam K Resource key.
 * @tparam T Whether path length is tracked. */
template <typename B, ResourceKey K, bool T>
struct WarpPolicyFor<Warp::AuthoredCurlFlowParams, B, K, T> {
  using Type = Warp::ConfiguredCurlFlow<
      WarpProvider<B, K, Warp::AuthoredCurlFlowParams, T>>;
};

/**
 * @brief Maps a surface parameter family to its `Pullback::Surface` policy,
 *        exposed as `Type`.
 * @tparam Family Surface parameter family.
 * @tparam Binding Frame binding of the effect.
 * @tparam TrackPath Whether the surface accumulates path length for hue.
 * @tparam Key Parameter resource key of this surface instance.
 */
template <typename Family, typename Binding, bool TrackPath,
          ResourceKey Key = "surface">
struct SurfacePolicyFor;
/**
 * @brief Euler-integrated simplex curl-noise flow.
 * @tparam B Frame binding.
 * @tparam T Whether path length is tracked.
 * @tparam K Parameter resource key.
 */
template <typename B, bool T, ResourceKey K>
struct SurfacePolicyFor<SurfaceNoiseParams, B, T, K> {
  using Type = Pullback::Surface::CurlNoise<
      SurfaceProvider<B, SurfaceNoiseParams, T, K>, math::NoiseBasis::SIMPLEX,
      Pullback::Surface::Euler, math::TangentLimit::SMOOTH>;
};
/**
 * @brief Direct simplex-noise displacement.
 * @tparam B Frame binding.
 * @tparam T Whether path length is tracked.
 * @tparam K Parameter resource key.
 */
template <typename B, bool T, ResourceKey K>
struct SurfacePolicyFor<DirectSurfaceParams, B, T, K> {
  using Type = Pullback::Surface::DirectNoise<
      SurfaceProvider<B, DirectSurfaceParams, T, K>, math::NoiseBasis::SIMPLEX>;
};
/**
 * @brief Periodic ripple surface.
 * @tparam B Frame binding.
 * @tparam T Whether path length is tracked.
 * @tparam K Parameter resource key.
 */
template <typename B, bool T, ResourceKey K>
struct SurfacePolicyFor<PeriodicRippleParams, B, T, K> {
  using Type = Pullback::Surface::PeriodicRipple<
      SurfaceProvider<B, PeriodicRippleParams, T, K>>;
};
/**
 * @brief Staggered spherical ripple bursts.
 * @tparam B Frame binding.
 * @tparam T Whether path length is tracked.
 * @tparam K Parameter resource key.
 */
template <typename B, bool T, ResourceKey K>
struct SurfacePolicyFor<SphereAnimation::BurstRippleParams, B, T, K> {
  using Type = Pullback::Surface::BurstRipple<
      SurfaceProvider<B, SphereAnimation::BurstRippleParams, T, K>>;
};
/**
 * @brief Scalar-potential tangent-field displacement.
 * @tparam B Frame binding.
 * @tparam T Whether path length is tracked.
 * @tparam K Parameter resource key.
 */
template <typename B, bool T, ResourceKey K>
struct SurfacePolicyFor<PotentialParams, B, T, K> {
  using Type =
      Pullback::Surface::Potential<SurfaceProvider<B, PotentialParams, T, K>>;
};
/**
 * @brief Rossby-Haurwitz tangent-field displacement.
 * @tparam B Frame binding.
 * @tparam T Whether path length is tracked.
 * @tparam K Parameter resource key.
 */
template <typename B, bool T, ResourceKey K>
struct SurfacePolicyFor<RossbyHaurwitzParams, B, T, K> {
  using Type = Pullback::Surface::RossbyHaurwitz<
      SurfaceProvider<B, RossbyHaurwitzParams, T, K>>;
};
/**
 * @brief Rotating symmetry-invariant tangent-field displacement.
 * @tparam B Frame binding.
 * @tparam T Whether path length is tracked.
 * @tparam K Parameter resource key.
 */
template <typename B, bool T, ResourceKey K>
struct SurfacePolicyFor<SymmetricParams, B, T, K> {
  using Type =
      Pullback::Surface::Symmetric<SurfaceProvider<B, SymmetricParams, T, K>>;
};
/**
 * @brief Authored surface topology.
 * @tparam B Frame binding.
 * @tparam T Whether path length is tracked.
 * @tparam K Parameter resource key.
 */
template <typename B, bool T, ResourceKey K>
struct SurfacePolicyFor<AuthoredSurfaceNoiseParams, B, T, K> {
  using Type = Pullback::Surface::ConfiguredCurl<
      SurfaceProvider<B, AuthoredSurfaceNoiseParams, T, K>>;
};
/**
 * @brief Authored surface topology.
 * @tparam B Frame binding.
 * @tparam T Whether path length is tracked.
 * @tparam K Parameter resource key.
 */
template <typename B, bool T, ResourceKey K>
struct SurfacePolicyFor<AuthoredDirectSurfaceParams, B, T, K> {
  using Type = Pullback::Surface::ConfiguredDirect<
      SurfaceProvider<B, AuthoredDirectSurfaceParams, T, K>>;
};

/**
 * @brief Maps a lens parameter family to its `Pullback::Lens` policy, exposed
 *        as `Type`.
 * @tparam Family Lens parameter family.
 * @tparam Binding Frame binding of the effect.
 * @tparam Key Parameter resource key of this lens instance; fixed families
 *         read none.
 */
template <typename Family, typename Binding, ResourceKey Key = "lens">
struct LensPolicyFor;
/**
 * @brief Glitch lens at its default multipliers.
 * @tparam B Frame binding.
 * @tparam K Parameter resource key.
 */
template <typename B, ResourceKey K>
struct LensPolicyFor<FixedGlitchParams, B, K> {
  using Type = Pullback::Lens::Glitch;
};
/**
 * @brief Fixed-symmetry kaleidoscope.
 * @tparam S Symmetry group.
 * @tparam F Fold evaluation.
 * @tparam B Frame binding.
 * @tparam K Parameter resource key.
 */
template <KaleidoscopeSymmetry S, KaleidoscopeFold F, typename B, ResourceKey K>
struct LensPolicyFor<FixedKaleidoscopeParams<S, F>, B, K> {
  using Type = typename decltype([] {
    using enum KaleidoscopeSymmetry;
    if constexpr (F == KaleidoscopeFold::TABLE)
      return std::type_identity<Lens::DodecahedralTableKaleidoscope>{};
    else if constexpr (F == KaleidoscopeFold::FROM_DODECAHEDRAL_CHAMBER)
      return std::type_identity<
          Lens::TetrahedralFromDodecahedralKaleidoscope>{};
    else if constexpr (S == AZIMUTHAL)
      return std::type_identity<Lens::Kaleidoscope>{};
    else if constexpr (S == TETRAHEDRAL)
      return std::type_identity<Lens::TetrahedralKaleidoscope>{};
    else if constexpr (S == OCTAHEDRAL)
      return std::type_identity<Lens::OctahedralKaleidoscope>{};
    else if constexpr (S == DODECAHEDRAL)
      return std::type_identity<Lens::DodecahedralKaleidoscope>{};
    else if constexpr (S == TRIANGULAR_PRISM)
      return std::type_identity<Lens::TriangularPrismKaleidoscope>{};
    else if constexpr (S == SQUARE_PRISM)
      return std::type_identity<Lens::SquarePrismKaleidoscope>{};
    else if constexpr (S == PENTAGONAL_PRISM)
      return std::type_identity<Lens::PentagonalPrismKaleidoscope>{};
    else if constexpr (S == HEXAGONAL_PRISM)
      return std::type_identity<Lens::HexagonalPrismKaleidoscope>{};
    else
      return std::type_identity<Lens::OctagonalPrismKaleidoscope>{};
  }())::type;
};
/**
 * @brief Glitch lens with authored multipliers.
 * @tparam B Frame binding.
 * @tparam K Parameter resource key.
 */
template <typename B, ResourceKey K> struct LensPolicyFor<GlitchParams, B, K> {
  using Type =
      Pullback::Lens::ConfiguredGlitch<KeyedLensProvider<B, GlitchParams, K>>;
};
/**
 * @brief Kaleidoscope with authored symmetry.
 * @tparam B Frame binding.
 * @tparam K Parameter resource key.
 */
template <typename B, ResourceKey K>
struct LensPolicyFor<KaleidoscopeParams, B, K> {
  using Type = Pullback::Lens::ConfiguredKaleidoscope<
      KeyedLensProvider<B, KaleidoscopeParams, K>>;
};
/**
 * @brief Animated axial twist.
 * @tparam B Frame binding.
 * @tparam K Parameter resource key.
 */
template <typename B, ResourceKey K>
struct LensPolicyFor<TwistLensParams, B, K> {
  using Type = Pullback::Lens::AnimatedTwist<TwistProvider<B, K>>;
};
/**
 * @brief Animated Mobius generator.
 * @tparam B Frame binding.
 * @tparam K Parameter resource key.
 */
template <typename B, ResourceKey K>
struct LensPolicyFor<MobiusGeneratorParams, B, K> {
  using Type = Pullback::Lens::MobiusGenerator<LensProvider<B, K>>;
};

/**
 * @brief Maps a `ProjectionKind` to its `Pullback::Projection` policy, exposed
 *        as `Type`.
 * @tparam ProjectionV Projection kind.
 * @tparam Binding Frame binding of the effect.
 */
template <ProjectionKind ProjectionV, typename Binding>
struct ProjectionPolicyFor;
/** @brief Stereographic projection. @tparam B Frame binding. */
template <typename B>
struct ProjectionPolicyFor<ProjectionKind::STEREOGRAPHIC, B> {
  using Type = Pullback::Projection::Stereographic<ProjectionProvider<B>>;
};
/** @brief Gnomonic projection, hemispheres folded. @tparam B Frame binding. */
template <typename B>
struct ProjectionPolicyFor<ProjectionKind::GNOMONIC_FOLDED, B> {
  using Type = Pullback::Projection::Gnomonic<
      ProjectionProvider<B>, Pullback::Projection::GnomonicHemisphere::FOLDED>;
};
/** @brief Equirectangular projection. @tparam B Frame binding. */
template <typename B>
struct ProjectionPolicyFor<ProjectionKind::EQUIRECTANGULAR, B> {
  using Type = Pullback::Projection::Equirectangular<ProjectionProvider<B>>;
};
/** @brief Folded sinusoidal projection. @tparam B Frame binding. */
template <typename B>
struct ProjectionPolicyFor<ProjectionKind::FOLDED_SINUSOIDAL, B> {
  using Type = Pullback::Projection::FoldedSinusoidal<ProjectionProvider<B>>;
};

/** @brief Solid table of a polyhedral atlas projection, exposed as `Type`.
 * @tparam Kind Polyhedral atlas projection. */
template <ProjectionKind Kind> struct AtlasSolidFor;
/** @brief Tetrahedral atlas solid. */
template <> struct AtlasSolidFor<ProjectionKind::TETRAHEDRAL> {
  using Type = Solids::Tetrahedron; ///< Solid table.
};
/** @brief Cubic atlas solid. */
template <> struct AtlasSolidFor<ProjectionKind::CUBIC> {
  using Type = Solids::Cube; ///< Solid table.
};
/** @brief Octahedral atlas solid. */
template <> struct AtlasSolidFor<ProjectionKind::OCTAHEDRAL> {
  using Type = Solids::Octahedron; ///< Solid table.
};
/** @brief Dodecahedral atlas solid. */
template <> struct AtlasSolidFor<ProjectionKind::DODECAHEDRAL> {
  using Type = Solids::Dodecahedron; ///< Solid table.
};
/** @brief Icosahedral atlas solid. */
template <> struct AtlasSolidFor<ProjectionKind::ICOSAHEDRAL> {
  using Type = Solids::Icosahedron; ///< Solid table.
};

/** @brief Atlas projection kind of a solid table, exposed as `VALUE`.
 * @tparam Solid Solid table. */
template <typename Solid> struct AtlasKindOf;
/** @brief Tetrahedral atlas kind. */
template <> struct AtlasKindOf<Solids::Tetrahedron> {
  static constexpr auto VALUE = ProjectionKind::TETRAHEDRAL; ///< Atlas kind.
};
/** @brief Cubic atlas kind. */
template <> struct AtlasKindOf<Solids::Cube> {
  static constexpr auto VALUE = ProjectionKind::CUBIC; ///< Atlas kind.
};
/** @brief Octahedral atlas kind. */
template <> struct AtlasKindOf<Solids::Octahedron> {
  static constexpr auto VALUE = ProjectionKind::OCTAHEDRAL; ///< Atlas kind.
};
/** @brief Dodecahedral atlas kind. */
template <> struct AtlasKindOf<Solids::Dodecahedron> {
  static constexpr auto VALUE = ProjectionKind::DODECAHEDRAL; ///< Atlas kind.
};
/** @brief Icosahedral atlas kind. */
template <> struct AtlasKindOf<Solids::Icosahedron> {
  static constexpr auto VALUE = ProjectionKind::ICOSAHEDRAL; ///< Atlas kind.
};

/** @brief Runtime topology for authored atlas projections.
 * @tparam Kind Projection algorithm.
 * @tparam State Parameter provider. */
template <ProjectionKind Kind, typename State>
struct AuthoredProjection
    : Projection::FrameConjugateFromState<State>,
      Projection::MeridianPrepared<AuthoredProjection<Kind, State>, State> {
  static_assert(Kind < ProjectionKind::NONE,
                "authored projection requires a supported projection kind");
  using Binding = typename State::Binding;       ///< Pipeline binding.
  using FrameState = typename State::FrameState; ///< Bound frame.
  using Prepared = Projection::PreparedMeridian; ///< Cached meridian rotation.
  using Projection::MeridianPrepared<AuthoredProjection, State>::project;
  static constexpr bool EDGE_DISTANCE_AVAILABLE =
      Kind != ProjectionKind::FOLDED_SINUSOIDAL; ///< Cut distances available.
  /// Whether the projection uses the approximate Peirce kernel.
  static constexpr bool APPROXIMATE =
      Kind == ProjectionKind::PEIRCE_SQUARE_FAST;
  /// Reference implementation for the approximate kernel.
  static constexpr ApproximationOracleId ORACLE =
      APPROXIMATE ? ApproximationOracleId::PEIRCE_FAST_SQUARE
                  : ApproximationOracleId::NONE;
  static constexpr auto METRICS = [] {
    if constexpr (APPROXIMATE)
      return Projection::PEIRCE_FAST_SQUARE_METRICS;
    else
      return std::array<ApproximationMetric, 0>{};
  }(); ///< Approximation error bounds.
  /** @brief Selects the authored projection-frame behavior.
   * @param frame Bound frame.
   * @return Identity or animated conjugate rotation. */
  static const math::Quaternion &frame_conjugate(const FrameState &frame) {
    static const math::Quaternion identity;
    return frame.params.template get<"projection">().frame ==
                   static_cast<uint8_t>(ProjectionFrame::IDENTITY)
               ? identity
               : State::conjugate(frame);
  }
  /** @brief Checks the bound projection provider.
   * @tparam CandidateBinding Candidate pipeline binding. */
  template <typename CandidateBinding>
  static constexpr bool PROVIDER_VALID =
      Projection::FrameProvider<State, CandidateBinding>;
  /** @brief Projects with authored layout and hemisphere controls.
   * @param input Projection-local unit direction.
   * @param frame Bound frame.
   * @param prepared Cached meridian rotation.
   * @return Plane coordinates and projection provenance. */
  static ProjectionResult project(const math::Vector &input,
                                  const FrameState &frame,
                                  const Prepared &prepared) {
    const auto &params = frame.params.template get<"projection">();
    if constexpr (Kind == ProjectionKind::STEREOGRAPHIC)
      return Projection::stereographic(input, params.singularity_fade);
    else if constexpr (Kind == ProjectionKind::FOLDED_SINUSOIDAL)
      return Projection::folded_sinusoidal(input, params.central_meridian);
    else if constexpr (Kind == ProjectionKind::EQUIRECTANGULAR)
      return Projection::equirectangular(input, params.central_meridian,
                                         params.singularity_fade);
    else if constexpr (Kind == ProjectionKind::GNOMONIC ||
                       Kind == ProjectionKind::GNOMONIC_FOLDED)
      return Projection::gnomonic(
          input, params.singularity_fade,
          static_cast<Projection::GnomonicHemisphere>(params.hemisphere));
    else if constexpr (Kind == ProjectionKind::PEIRCE)
      return Projection::peirce(
          input, params.central_meridian, params.layout, params.layout_scroll,
          true, params.coordinate_scale, params.singularity_fade,
          prepared.cosine, prepared.sine);
    else if constexpr (Kind == ProjectionKind::PEIRCE_SQUARE_FAST)
      return Projection::peirce_fast_square(input, params.coordinate_scale,
                                            params.singularity_fade);
    else if constexpr (Kind == ProjectionKind::BONNE)
      return Projection::bonne(input, params.central_meridian,
                               (params.hemisphere == 0 ? 1.0f : -1.0f) *
                                   params.standard_parallel,
                               params.coordinate_scale);
    else if constexpr (Kind == ProjectionKind::AIROCEAN)
      return Projection::airocean(input, params.layout == 1, true,
                                  params.coordinate_scale, prepared.cosine,
                                  prepared.sine);
    else if constexpr (Kind == ProjectionKind::CUBED_SPHERE)
      return Projection::cubed_sphere(input, prepared.cosine, prepared.sine,
                                      Projection::is_folded_cube(params.layout),
                                      params.coordinate_scale);
    else if constexpr (is_polyhedral_atlas(Kind))
      return Projection::polyhedral_atlas<typename AtlasSolidFor<Kind>::Type>(
          input, prepared.cosine, prepared.sine, params.area_correction,
          params.coordinate_scale);
    else
      static_assert(false, "unsupported authored projection kind");
  }
};

/** @brief Selectable authored projection policy.
 * @tparam ProjectionV Projection algorithm.
 * @tparam B Pipeline binding. */
template <ProjectionKind ProjectionV, typename B>
  requires(ProjectionV == ProjectionKind::PEIRCE ||
           ProjectionV == ProjectionKind::PEIRCE_SQUARE_FAST ||
           ProjectionV == ProjectionKind::BONNE ||
           ProjectionV == ProjectionKind::AIROCEAN ||
           ProjectionV == ProjectionKind::CUBED_SPHERE ||
           is_polyhedral_atlas(ProjectionV) ||
           ProjectionV == ProjectionKind::GNOMONIC)
struct ProjectionPolicyFor<ProjectionV, B> {
  using Type = AuthoredProjection<ProjectionV,
                                  ProjectionProvider<B, AtlasProjectionParams>>;
};

/**
 * @brief Maps a `ProjectionCoverageMode` to its `Pullback::ProjectionCoverage`
 *        policy, exposed as `Type`.
 * @tparam CoverageV Coverage mode.
 * @tparam Binding Frame binding of the effect.
 * @tparam Family Value parameter family; void when none is read.
 * @tparam Key Value resource key.
 */
template <ProjectionCoverageMode CoverageV, typename Binding,
          typename Family = void, ResourceKey Key = "value">
struct CoveragePolicyFor;
/**
 * @brief Full coverage.
 * @tparam B Frame binding.
 * @tparam Family Value parameter family.
 * @tparam Key Value resource key.
 */
template <typename B, typename Family, ResourceKey Key>
struct CoveragePolicyFor<ProjectionCoverageMode::NONE, B, Family, Key> {
  using Type = Pullback::ProjectionCoverage::None;
};
/**
 * @brief Coverage equal to the projection value weight.
 * @tparam B Frame binding.
 * @tparam Family Value parameter family.
 * @tparam Key Value resource key.
 */
template <typename B, typename Family, ResourceKey Key>
struct CoveragePolicyFor<ProjectionCoverageMode::WEIGHT, B, Family, Key> {
  using Type = Pullback::ProjectionCoverage::Weight;
};
/**
 * @brief Coverage equal to the squared value weight.
 * @tparam B Frame binding.
 * @tparam Family Value parameter family.
 * @tparam Key Value resource key.
 */
template <typename B, typename Family, ResourceKey Key>
struct CoveragePolicyFor<ProjectionCoverageMode::WEIGHT_SQUARED, B, Family,
                         Key> {
  using Type = Pullback::ProjectionCoverage::WeightSquared;
};
/**
 * @brief Coverage faded across the projection edge.
 * @tparam B Frame binding.
 * @tparam Family Value parameter family.
 * @tparam Key Value resource key.
 */
template <typename B, typename Family, ResourceKey Key>
struct CoveragePolicyFor<ProjectionCoverageMode::EDGE_FADE, B, Family, Key> {
  using Type =
      Pullback::ProjectionCoverage::EdgeFade<ValueProvider<B, Family, Key>>;
};

/** @brief Squared projection edge-fade coverage.
 * @tparam B Frame binding.
 * @tparam Family Edge-width family.
 * @tparam Key Parameter resource key. */
template <typename B, typename Family, ResourceKey Key>
struct CoveragePolicyFor<ProjectionCoverageMode::EDGE_FADE_SQUARED, B, Family,
                         Key> {
  using Type =
      ProjectionCoverage::EdgeFadeSquared<ValueProvider<B, Family, Key>>;
};

} // namespace Pullback
