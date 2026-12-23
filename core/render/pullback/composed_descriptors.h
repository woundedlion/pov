/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

#include "core/render/pullback/composed_policies.h"

/** @file composed_descriptors.h
 * @brief Compile-time stage classification, topology derivation and parameter
 * counting for composed effects.
 */

namespace Pullback {

namespace ComposedDetail {

/** @brief Sentinel for an unknown projection coverage policy. */
inline constexpr auto UNKNOWN_COVERAGE_MODE =
    static_cast<ProjectionCoverageMode>(255);
/** @brief Sentinel for coverage selected by authored source controls. */
inline constexpr auto AUTHORED_COVERAGE_MODE =
    static_cast<ProjectionCoverageMode>(254);

/**
 * @brief Slider name of a warp instance's speed parameter.
 * @param key Warp instance key.
 * @return The numbered name for `outer_warp` / `inner_warp`, else the plain
 *         name.
 */
constexpr std::string_view warp_speed_name(std::string_view key) {
  return key == "outer_warp"   ? "Planar Warp 1 Speed"
         : key == "inner_warp" ? "Planar Warp 2 Speed"
                               : "Planar Warp Speed";
}

/** @brief Whether @p T is a `Stage::Sample` stage. @tparam T Stage type. */
template <typename T> struct IsSampleStage : std::false_type {};
template <typename S, typename W, typename C>
struct IsSampleStage<Stage::Sample<S, W, C>> : std::true_type {};
/**
 * @brief The `ProjectionCoverageMode` a `ProjectionCoverage` policy implements.
 * @tparam T Coverage policy type.
 */
template <typename T> struct ProjectionCoverageModeOf {
  /** Out-of-range sentinel: @p T is not a known coverage policy. */
  static constexpr auto VALUE = UNKNOWN_COVERAGE_MODE;
};
/** @brief `ProjectionCoverage::None` is `NONE`. */
template <> struct ProjectionCoverageModeOf<ProjectionCoverage::None> {
  static constexpr auto VALUE = ProjectionCoverageMode::NONE; ///< The mode.
};
/** @brief `ProjectionCoverage::Weight` is `WEIGHT`. */
template <> struct ProjectionCoverageModeOf<ProjectionCoverage::Weight> {
  static constexpr auto VALUE = ProjectionCoverageMode::WEIGHT; ///< The mode.
};
/** @brief `ProjectionCoverage::WeightSquared` is `WEIGHT_SQUARED`. */
template <> struct ProjectionCoverageModeOf<ProjectionCoverage::WeightSquared> {
  static constexpr auto VALUE =
      ProjectionCoverageMode::WEIGHT_SQUARED; ///< The mode.
};
/**
 * @brief `ProjectionCoverage::EdgeFade` is `EDGE_FADE`.
 * @tparam P Edge-width provider.
 */
template <typename P>
struct ProjectionCoverageModeOf<ProjectionCoverage::EdgeFade<P>> {
  static constexpr auto VALUE =
      ProjectionCoverageMode::EDGE_FADE; ///< The mode.
};

/** @brief Squared edge-fade mode. @tparam P Edge-width provider. */
template <typename P>
struct ProjectionCoverageModeOf<ProjectionCoverage::EdgeFadeSquared<P>> {
  static constexpr auto VALUE =
      ProjectionCoverageMode::EDGE_FADE_SQUARED; ///< Coverage mode.
};

/** @brief Coverage selected by authored source controls. @tparam P Source provider. */
template <typename P>
struct ProjectionCoverageModeOf<ProjectionCoverage::Authored<P>> {
  static constexpr auto VALUE =
      AUTHORED_COVERAGE_MODE; ///< Runtime-selected coverage.
};

/** @brief Whether @p T is a `Stage::Lens` stage. @tparam T Stage type. */
template <typename T> struct IsLensStage : std::false_type {};
template <typename P, bool Track>
struct IsLensStage<Stage::Lens<P, Track>> : std::true_type {};
/** @brief Whether @p T is a `Stage::Displace` stage. @tparam T Stage type. */
template <typename T> struct IsSurfaceStage : std::false_type {};
template <typename P>
struct IsSurfaceStage<Stage::Displace<P>> : std::true_type {};
/** @brief Whether @p T is a `Stage::Project` stage. @tparam T Stage type. */
template <typename T> struct IsProjectStage : std::false_type {};
template <typename P>
struct IsProjectStage<Stage::Project<P>> : std::true_type {};
/** @brief Whether @p T is a `Stage::Transfer` stage. @tparam T Stage type. */
template <typename T> struct IsTransferStage : std::false_type {};
template <typename P>
struct IsTransferStage<Stage::Transfer<P>> : std::true_type {};
/** @brief Whether @p T is a `Stage::ApplyCoverage` stage. @tparam T Stage type. */
template <typename T> struct IsCoverageStage : std::false_type {};
template <typename P>
struct IsCoverageStage<Stage::ApplyCoverage<P>> : std::true_type {};

/** @brief Whether a lens policy folds through the dodecahedral group table.
 * @tparam T Policy type. */
template <typename T>
struct IsDodecahedralTableLens
    : std::is_base_of<Lens::DodecahedralTableKaleidoscope, T> {};
/** @brief Whether @p T is a `Lens::MobiusGenerator` policy. @tparam T Policy type. */
template <typename T> struct IsMobiusLens : std::false_type {};
template <typename P>
struct IsMobiusLens<Lens::MobiusGenerator<P>> : std::true_type {};

/**
 * @brief Index of the first stage of @p Pipeline matching @p Predicate.
 * @tparam Pipeline Stage pipeline.
 * @tparam Predicate Stage trait with a boolean `value`.
 * @tparam Index Stage the search starts at.
 * @return The stage index, or `Pipeline::STAGE_COUNT` when none matches.
 */
template <typename Pipeline, template <typename> class Predicate,
          size_t Index = 0>
consteval size_t stage_index() {
  if constexpr (Index == Pipeline::STAGE_COUNT)
    return Index;
  else if constexpr (Predicate<
                         typename Pipeline::template StageAt<Index>>::value)
    return Index;
  else
    return stage_index<Pipeline, Predicate, Index + 1>();
}

/**
 * @brief Index of the last stage of @p Pipeline matching @p Predicate.
 * @tparam Pipeline Stage pipeline.
 * @tparam Predicate Stage trait with a boolean `value`.
 * @return The stage index, or `Pipeline::STAGE_COUNT` when none matches.
 */
template <typename Pipeline, template <typename> class Predicate>
consteval size_t last_stage_index() {
  size_t last = Pipeline::STAGE_COUNT;
  [&]<size_t... I>(std::index_sequence<I...>) {
    ((last =
          Predicate<typename Pipeline::template StageAt<I>>::value ? I : last),
     ...);
  }(std::make_index_sequence<Pipeline::STAGE_COUNT>{});
  return last;
}

/**
 * @brief Calls @p visit with the policy of every lens stage, in order.
 * @tparam Pipeline Stage pipeline.
 * @param visit Callable taking `std::type_identity<Policy>`.
 */
template <typename Pipeline, typename Visit>
constexpr void for_each_lens_policy(Visit &&visit) {
  [&]<size_t... I>(std::index_sequence<I...>) {
    (
        [&] {
          using Leaf = typename Pipeline::template StageAt<I>;
          if constexpr (IsLensStage<Leaf>::value)
            visit(std::type_identity<typename Leaf::LensPolicy>{});
        }(),
        ...);
  }(std::make_index_sequence<Pipeline::STAGE_COUNT>{});
}

/**
 * @brief Whether @p Policy, or a provider it wraps, tracks path length.
 * @tparam Policy Stage policy.
 */
template <typename Policy> struct PathTracked : std::false_type {};
template <template <typename...> class Policy, typename... Arguments>
struct PathTracked<Policy<Arguments...>>
    : std::disjunction<PathTracked<Arguments>...> {};
template <typename B, ResourceKey Key, typename Family, bool Track,
          ResourceKey SourceKey, Warp::AffineForm Form>
struct PathTracked<WarpProvider<B, Key, Family, Track, SourceKey, Form>>
    : std::bool_constant<Track> {};
template <typename B, typename Family, bool Track, ResourceKey Key>
struct PathTracked<SurfaceProvider<B, Family, Track, Key>>
    : std::bool_constant<Track> {};

template <typename Provider, Surface::TangentFieldKind Kind>
struct PathTracked<Surface::TangentField<Provider, Kind>>
    : PathTracked<Provider> {};

template <typename Provider, typename Mode, uint8_t Harmonic>
struct PathTracked<Warp::PolarChart<Provider, Mode, Harmonic>>
    : PathTracked<Provider> {};
template <typename Provider, math::NoiseBasis Basis, typename Envelope,
          bool BoundedPlane>
struct PathTracked<Warp::VectorNoise<Provider, Basis, Envelope, BoundedPlane>>
    : PathTracked<Provider> {};
template <typename Provider, math::NoiseBasis Basis, typename Integrator,
          typename Envelope>
struct PathTracked<Warp::CurlFlow<Provider, Basis, Integrator, Envelope>>
    : PathTracked<Provider> {};

template <typename Provider, math::NoiseBasis Basis, typename Integrator,
          math::TangentLimit Limit>
struct PathTracked<Surface::CurlNoise<Provider, Basis, Integrator, Limit>>
    : PathTracked<Provider> {};
template <typename Provider, math::NoiseBasis Basis>
struct PathTracked<Surface::DirectNoise<Provider, Basis>>
    : PathTracked<Provider> {};
/** @brief Whether any policy of @p Stage tracks path length.
 * @tparam Stage Pipeline stage. */
template <typename Stage>
struct StagePathTracked : PathTracked<typename Stage::Policies> {};
/** @brief Lens path tracking follows the stage's policy and opt-in.
 * @tparam P Lens policy.
 * @tparam Track Whether the stage permits path accumulation. */
template <typename P, bool Track>
struct StagePathTracked<Stage::Lens<P, Track>>
    : std::bool_constant<Stage::Lens<P, Track>::PATH_TRACKED> {};

/** @brief Semantic leaves without binding executable stages.
 * @tparam Pipeline Typed pipeline declaration. */
template <typename Pipeline> struct PipelineLeaves;
/** @brief Normalized leaf view of a typed pipeline.
 * @tparam B Declaration binding.
 * @tparam Entries Stage descriptors and placement groups. */
template <typename B, typename... Entries>
struct PipelineLeaves<Pullback::Pipeline<B, Entries...>> {
  using Nodes =
      typename Detail::NormalizeEntries<Entries...>::Type; ///< Execution nodes.
  using Leaves =
      typename Detail::Leaves<Nodes>::Type; ///< Flattened stage descriptors.
  static constexpr size_t STAGE_COUNT =
      Detail::LeafShape<Leaves>::COUNT; ///< Leaf count.
  /** @brief Leaf at an index. @tparam Index Leaf index. */
  template <size_t Index>
  using StageAt = typename Detail::TypeAt<Index, Leaves>::Type;
  /** @brief Whether any leaf satisfies a trait. @tparam Predicate Stage trait. */
  template <template <typename> class Predicate>
  static constexpr bool ANY_STAGE =
      Detail::LeafOps<Leaves>::template ANY<Predicate>;
  /** @brief First matching leaf, or void. @tparam Predicate Stage trait. */
  template <template <typename> class Predicate>
  using StageMatching =
      typename Detail::LeafOps<Leaves>::template Matching<Predicate>;
};

/** @brief Projection kind of a typed policy. @tparam Policy Projection policy. */
template <typename Policy> struct ProjectionKindOf {
  static_assert(!std::is_same_v<Policy, Policy>,
                "composed metadata: unsupported projection policy");
};
/** @brief Kind of a typed policy that fixes its layout, hemisphere and frame.
 * @tparam Kind Projection algorithm. */
template <ProjectionKind Kind> struct TypedProjectionKind {
  static constexpr auto VALUE = Kind; ///< Projection kind.
  /// Whether the policy reads the frame, layout and hemisphere selectors.
  static constexpr bool RUNTIME_TOPOLOGY = false;
  /// Whether the policy reads the layout scroll.
  static constexpr bool LAYOUT_SCROLL = false;
};
/** @brief Stereographic projection. @tparam P Projection provider. */
template <typename P>
struct ProjectionKindOf<Projection::Stereographic<P>>
    : TypedProjectionKind<ProjectionKind::STEREOGRAPHIC> {};
/** @brief Gnomonic projection; FOLDED overlays both hemispheres.
 * @tparam P Projection provider.
 * @tparam Hemisphere Fixed hemisphere selection. */
template <typename P, Projection::GnomonicHemisphere Hemisphere>
struct ProjectionKindOf<Projection::Gnomonic<P, Hemisphere>>
    : TypedProjectionKind<Hemisphere == Projection::GnomonicHemisphere::FOLDED
                              ? ProjectionKind::GNOMONIC_FOLDED
                              : ProjectionKind::GNOMONIC> {};
/** @brief Equirectangular projection. @tparam P Projection provider. */
template <typename P>
struct ProjectionKindOf<Projection::Equirectangular<P>>
    : TypedProjectionKind<ProjectionKind::EQUIRECTANGULAR> {};
/** @brief Folded sinusoidal projection. @tparam P Projection provider. */
template <typename P>
struct ProjectionKindOf<Projection::FoldedSinusoidal<P>>
    : TypedProjectionKind<ProjectionKind::FOLDED_SINUSOIDAL> {};
/** @brief Bonne projection.
 * @tparam P Projection provider.
 * @tparam North Fixed hemisphere. */
template <typename P, bool North>
struct ProjectionKindOf<Projection::Bonne<P, North>>
    : TypedProjectionKind<ProjectionKind::BONNE> {};
/** @brief Peirce quincuncial projection.
 * @tparam P Projection provider.
 * @tparam Layout Fixed layout.
 * @tparam EdgeDistance Whether cut distances are measured. */
template <typename P, uint8_t Layout, bool EdgeDistance>
struct ProjectionKindOf<Projection::Peirce<P, Layout, EdgeDistance>>
    : TypedProjectionKind<ProjectionKind::PEIRCE> {
  /// Strip layouts read the scroll.
  static constexpr bool LAYOUT_SCROLL =
      Layout == static_cast<uint8_t>(projections::PeirceLayout::HORIZONTAL) ||
      Layout == static_cast<uint8_t>(projections::PeirceLayout::VERTICAL);
};
/** @brief Square Peirce projection.
 * @tparam P Projection provider. */
template <typename P>
struct ProjectionKindOf<Projection::PeirceSquare<P>>
    : TypedProjectionKind<ProjectionKind::PEIRCE> {};
/** @brief Approximate square Peirce projection. @tparam P Projection provider. */
template <typename P>
struct ProjectionKindOf<Projection::PeirceFastSquare<P>>
    : TypedProjectionKind<ProjectionKind::PEIRCE_SQUARE_FAST> {};
/** @brief Airocean net.
 * @tparam P Projection provider.
 * @tparam Horizontal Fixed net orientation.
 * @tparam EdgeDistance Whether cut distances are measured. */
template <typename P, bool Horizontal, bool EdgeDistance>
struct ProjectionKindOf<Projection::Airocean<P, Horizontal, EdgeDistance>>
    : TypedProjectionKind<ProjectionKind::AIROCEAN> {};
/** @brief Polyhedral atlas projection over a solid with an atlas kind.
 * @tparam P Projection provider.
 * @tparam Solid Platonic solid table. */
template <typename P, typename Solid>
  requires requires { AtlasKindOf<Solid>::VALUE; }
struct ProjectionKindOf<Projection::PolyhedralAtlas<P, Solid>>
    : TypedProjectionKind<AtlasKindOf<Solid>::VALUE> {};
/** @brief Equiangular cubed-sphere projection.
 * @tparam P Projection provider.
 * @tparam Folded Whether faces fold into the D4 eighth-triangle. */
template <typename P, bool Folded>
struct ProjectionKindOf<Projection::CubedSphere<P, Folded>>
    : TypedProjectionKind<ProjectionKind::CUBED_SPHERE> {};
/** @brief Retrieves the projection kind of an authored policy.
 * @tparam Kind Projection algorithm.
 * @tparam P Parameter provider. */
template <ProjectionKind Kind, typename P>
struct ProjectionKindOf<AuthoredProjection<Kind, P>> {
  static constexpr auto VALUE = Kind; ///< Projection algorithm.
  /// Reads the frame, layout and hemisphere selectors.
  static constexpr bool RUNTIME_TOPOLOGY = true;
  static constexpr bool LAYOUT_SCROLL = true; ///< Reads the layout scroll.
};

/** @brief Transfer kind of a typed policy. @tparam Policy Transfer policy. */
template <typename Policy> struct TransferKindOf {
  static_assert(!std::is_same_v<Policy, Policy>,
                "composed metadata: unsupported transfer policy");
};
/** @brief Iso-contour transfer. @tparam P Value provider. */
template <typename P> struct TransferKindOf<Transfer::IsoContour<P>> {
  static constexpr auto VALUE = TransferKind::ISO_CONTOUR; ///< Transfer kind.
};
/** @brief Unit-bell ridge transfer. */
template <> struct TransferKindOf<Transfer::Ridge> {
  static constexpr auto VALUE = TransferKind::RIDGE; ///< Transfer kind.
};
/** @brief Cosine-band transfer. @tparam P Value provider. */
template <typename P> struct TransferKindOf<Transfer::SmoothBands<P>> {
  static constexpr auto VALUE = TransferKind::SMOOTH_BANDS; ///< Transfer kind.
};
/** @brief Fragment register read. @tparam P Material policy. */
template <typename P>
  requires(Detail::fragment_input<P>() != FragmentConvention::NONE)
struct TransferKindOf<P> {
  /// Transfer kind.
  static constexpr auto VALUE = TransferKind::FRAGMENT_COORDINATE;
};
/** @brief Field coverage kind of a typed policy. @tparam Policy Coverage policy. */
template <typename Policy> struct FieldCoverageKindOf {
  static_assert(!std::is_same_v<Policy, Policy>,
                "composed metadata: unsupported field coverage policy");
};
/** @brief Value cutout. @tparam P Value provider. */
template <typename P>
struct FieldCoverageKindOf<ValueCoverage::ValueCutout<P>> {
  static constexpr auto VALUE =
      FieldCoverageKind::VALUE_CUTOUT; ///< Coverage kind.
};
/** @brief Color modes encoded by a typed color policy. @tparam Policy Color policy. */
template <typename Policy> struct ColorModesOf {
  static_assert(!std::is_same_v<Policy, Policy>,
                "composed metadata: unsupported color policy");
};
/** @brief Generated-palette color modes.
 * @tparam B Declaration binding.
 * @tparam Brightness Brightness envelope.
 * @tparam LabCache Whether palette bases use the interval cache.
 * @tparam Fused Whether the final temporal color layer may be fused. */
template <typename B, Color::BrightnessEnvelope Brightness, bool LabCache,
          bool Fused>
struct ColorModesOf<
    Color::GeneratedPalette<ColorProvider<B, Brightness, LabCache, Fused>>> {
  static constexpr auto BRIGHTNESS = Brightness; ///< Brightness envelope.
  static constexpr bool LAB_CACHE = LabCache; ///< Uses interval palette bases.
  static constexpr bool FUSED_TEMPORAL_COLOR =
      Fused; ///< Fuses the final layer.
};
/** @brief Authored palette color modes.
 * @tparam B Declaration binding.
 * @tparam Brightness Discovery brightness envelope.
 * @tparam LabCache Whether interval palette bases are exposed.
 * @tparam Fused Whether temporal color may be fused. */
template <typename B, Color::BrightnessEnvelope Brightness, bool LabCache,
          bool Fused>
struct ColorModesOf<Color::GeneratedPalette<
    AuthoredColorProvider<B, Brightness, LabCache, Fused>>>
    : ColorModesOf<Color::GeneratedPalette<
          ColorProvider<B, Brightness, LabCache, Fused>>> {};

/** @brief Whether a leaf colorizes sampled values. @tparam T Stage descriptor. */
template <typename T> struct IsColorStage : std::false_type {};
template <typename P>
struct IsColorStage<Stage::Colorize<P>> : std::true_type {};
/** @brief Whether a stage modulates an existing color. @tparam T Stage descriptor. */
template <typename T> struct IsModulationStage : std::false_type {};
template <typename P>
struct IsModulationStage<Stage::Modulate<P>> : std::true_type {};
/** @brief Whether a color layer requires accumulated displacement.
 * @details A dynamic family's displacement selection is admitted at run time
 * only when the pipeline tracks path length.
 * @tparam T Stage descriptor. */
template <typename T> struct IsDisplacementStage : std::false_type {};
template <typename B, ResourceKey Key, Pattern::SourceKind Source,
          Pattern::Evaluation Evaluation, bool Dynamic, bool Phase, bool Path>
struct IsDisplacementStage<Stage::Modulate<Color::Modulate<
    ModulationProvider<B, Key, Source, Evaluation, Dynamic, Phase, Path>>>>
    : std::bool_constant<Path || Source == Pattern::SourceKind::DISPLACEMENT> {
};

/** @brief Whether a stage reads the shared outer camera.
 * @tparam T Stage descriptor. */
template <typename T> struct IsOuterCameraStage : std::false_type {};
template <typename B, typename Family>
struct IsOuterCameraStage<Stage::Rotate<OuterCameraProvider<B, Family>>>
    : std::true_type {};

/** @brief Topology derived from normalized typed pipeline entries.
 * @tparam Pipeline Semantic leaf view. */
template <typename Pipeline> struct PipelineMetadata {
  /// Whether the pipeline reads the shared outer camera.
  static constexpr bool OUTER_CAMERA =
      Pipeline::template ANY_STAGE<IsOuterCameraStage>;
  /// Whether a lens, warp or surface tracks path length.
  static constexpr bool PATH_TRACKED =
      Pipeline::template ANY_STAGE<StagePathTracked>;
  using ProjectStage = typename Pipeline::template StageMatching<
      IsProjectStage>; ///< Projection stage, or void.
  using SampleStage = typename Pipeline::template StageMatching<
      IsSampleStage>; ///< Sample stage, or void.
  using TransferStage = typename Pipeline::template StageMatching<
      IsTransferStage>; ///< Transfer stage, or void.
  using CoverageStage = typename Pipeline::template StageMatching<
      IsCoverageStage>; ///< Field coverage stage, or void.
  using ColorStage = typename Pipeline::template StageMatching<
      IsColorStage>; ///< Color stage, or void.
  static_assert(!std::is_void_v<ColorStage>,
                "composed metadata: color stage is required");
  static_assert(
      !std::is_void_v<ProjectStage> || std::is_void_v<SampleStage>,
      "composed metadata: projection stage is required by a planar sampler");
  /// Sphere-to-plane projection kind.
  static constexpr auto PROJECTION = [] {
    if constexpr (std::is_void_v<ProjectStage>)
      return ProjectionKind::NONE;
    else
      return ProjectionKindOf<typename ProjectStage::ProjectionPolicy>::VALUE;
  }();
  /// Whether the frame, layout and hemisphere selectors reach the projection.
  static constexpr bool PROJECTION_TOPOLOGY = [] {
    if constexpr (std::is_void_v<ProjectStage>)
      return true;
    else
      return ProjectionKindOf<
          typename ProjectStage::ProjectionPolicy>::RUNTIME_TOPOLOGY;
  }();
  /// Whether the projection policy reads the layout scroll.
  static constexpr bool PROJECTION_LAYOUT_SCROLL = [] {
    if constexpr (std::is_void_v<ProjectStage>)
      return false;
    else
      return ProjectionKindOf<
          typename ProjectStage::ProjectionPolicy>::LAYOUT_SCROLL;
  }();
  /// Whether the projection supplies cut distances.
  static constexpr bool EDGE_DISTANCE_AVAILABLE = [] {
    if constexpr (std::is_void_v<ProjectStage>)
      return false;
    else
      return ProjectStage::EDGE_DISTANCE_AVAILABLE;
  }();
  /// Projection coverage applied at sampling.
  static constexpr auto COVERAGE = [] {
    if constexpr (std::is_void_v<SampleStage>)
      return ProjectionCoverageMode::NONE;
    else
      return ProjectionCoverageModeOf<
          typename SampleStage::CoveragePolicy>::VALUE;
  }();
  static_assert(COVERAGE != UNKNOWN_COVERAGE_MODE,
                "composed metadata: unsupported projection coverage policy");
  /// Sampled-value transfer kind.
  static constexpr auto TRANSFER = [] {
    if constexpr (std::is_void_v<TransferStage>)
      return TransferKind::NONE;
    else
      return TransferKindOf<typename TransferStage::TransferPolicy>::VALUE;
  }();
  /// Value-dependent field coverage kind.
  static constexpr auto FIELD_COVERAGE = [] {
    if constexpr (std::is_void_v<CoverageStage>)
      return FieldCoverageKind::NONE;
    else
      return FieldCoverageKindOf<typename CoverageStage::CoveragePolicy>::VALUE;
  }();
  /// Policy of the last lens stage, or void.
  using LensPolicy = typename decltype([] {
    constexpr size_t LAST = last_stage_index<Pipeline, IsLensStage>();
    if constexpr (LAST == Pipeline::STAGE_COUNT)
      return std::type_identity<void>{};
    else
      return std::type_identity<
          typename Pipeline::template StageAt<LAST>::LensPolicy>{};
  }())::type;
  /** @brief Whether any lens stage's policy satisfies a trait.
   * @tparam Predicate Lens policy trait. */
  template <template <typename> class Predicate>
  static constexpr bool ANY_LENS = [] {
    bool any = false;
    for_each_lens_policy<Pipeline>(
        [&]<typename P>(std::type_identity<P>) { any |= Predicate<P>::value; });
    return any;
  }();
  /// Whether displayed columns are followed by black: when any non-Mobius
  /// lens asks for it (undeclared means yes), or when there is none.
  static constexpr bool STROBE_COLUMNS = [] {
    bool declared = false;
    bool strobe = false;
    for_each_lens_policy<Pipeline>([&]<typename P>(std::type_identity<P>) {
      if constexpr (!IsMobiusLens<P>::value) {
        declared = true;
        if constexpr (requires { P::STROBE_COLUMNS; })
          strobe |= P::STROBE_COLUMNS;
        else
          strobe = true;
      }
    });
    return !declared || strobe;
  }();
  /// Surface position relative to the lens; BEFORE_LENS when either is absent.
  static constexpr auto SURFACE_PLACEMENT = [] {
    constexpr size_t SURFACE = stage_index<Pipeline, IsSurfaceStage>();
    constexpr size_t LENS = stage_index<Pipeline, IsLensStage>();
    if constexpr (SURFACE == Pipeline::STAGE_COUNT ||
                  LENS == Pipeline::STAGE_COUNT || SURFACE < LENS)
      return SurfacePlacement::BEFORE_LENS;
    else
      return SurfacePlacement::AFTER_LENS;
  }();
  static constexpr bool DISPLACEMENT =
      Pipeline::template ANY_STAGE<IsDisplacementStage>; ///< Reads path length.
  static constexpr bool MODULATION = Pipeline::template ANY_STAGE<
      IsModulationStage>; ///< Owns modulation layers.
  using ColorModes = ColorModesOf<
      typename ColorStage::ColorPolicy>; ///< Typed color selections.
  static constexpr auto BRIGHTNESS =
      ColorModes::BRIGHTNESS; ///< Brightness envelope.
};
/** @brief Topology derived without constructing a runtime frame.
 * @tparam Spec Authored pipeline spec. */
template <typename Spec>
struct MetadataFor
    : PipelineMetadata<PipelineLeaves<
          typename Spec::template Pipeline<SpecDiscoveryBinding<Spec>>>> {
  static_assert(
      !requires { Spec::PROJECTION; } && !requires { Spec::TRANSFER; } &&
          !requires { Spec::COVERAGE; } &&
          !requires { Spec::FIELD_COVERAGE; } && !requires { Spec::HUE; } &&
          !requires { Spec::BRIGHTNESS; } &&
          !requires { Spec::SURFACE_PLACEMENT; } &&
          !requires { typename Spec::LensPolicy; },
      "composed metadata: declare topology through typed pipeline entries");
};

/** @brief A rotation provider owns an independent walk and controls.
 * @tparam B Frame binding.
 * @tparam Key Rotation instance key. */
template <typename B, ResourceKey Key>
struct PolicyResources<RotationProvider<B, Key>> {
  using Type = ResourceList<
      ParameterResource<Key, RotationParams, ResourceKind::ROTATION>>;
};

/** @brief The outer camera reads the "projection" family. @tparam B Frame
    binding. */
template <typename B, typename Family>
struct PolicyResources<OuterCameraProvider<B, Family>> {
  using Type = ResourceList<
      ParameterResource<"projection", Family, ResourceKind::PROJECTION>>;
};
template <typename B, typename Family>
struct PolicyResources<ProjectionProvider<B, Family>>
    : PolicyResources<OuterCameraProvider<B, Family>> {};

template <ProjectionKind Kind, typename Provider>
struct PolicyResources<AuthoredProjection<Kind, Provider>>
    : PolicyResources<Provider> {};

template <typename Provider, Surface::TangentFieldKind Kind>
struct PolicyResources<Surface::TangentField<Provider, Kind>>
    : PolicyResources<Provider> {};
/** @brief Declares a keyed lens parameter resource.
 * @tparam B Pipeline binding.
 * @tparam Family Lens parameter family.
 * @tparam Key Resource key. */
template <typename B, typename Family, ResourceKey Key>
struct PolicyResources<KeyedLensProvider<B, Family, Key>> {
  using Type = ResourceList<ParameterResource<Key, Family, ResourceKind::LENS>>;
};

/**
 * @brief A lens provider declares a Mobius lens family under @p Key.
 * @tparam B Frame binding.
 * @tparam Key Parameter resource key.
 */
template <typename B, ResourceKey Key>
struct PolicyResources<LensProvider<B, Key>> {
  using Type = ResourceList<
      ParameterResource<Key, MobiusGeneratorParams, ResourceKind::LENS>>;
};
/** @brief A twist provider declares independent controls and axis clocks.
 * @tparam B Bound frame.
 * @tparam Key Twist resource key. */
template <typename B, ResourceKey Key>
struct PolicyResources<TwistProvider<B, Key>> {
  using Type = ResourceList<
      ParameterResource<Key, TwistLensParams, ResourceKind::TWIST>>;
};
/**
 * @brief A warp provider declares its warp family under @p Key.
 * @tparam B Frame binding.
 * @tparam Key Parameter resource key.
 * @tparam Family Warp parameter family.
 * @tparam Track Whether path length is tracked.
 * @tparam SourceKey Resource key of the source the warp reads.
 * @tparam Form Parts an affine warp evaluates.
 */
template <typename B, ResourceKey Key, typename Family, bool Track,
          ResourceKey SourceKey, Warp::AffineForm Form>
struct PolicyResources<WarpProvider<B, Key, Family, Track, SourceKey, Form>> {
  using Type = ResourceList<ParameterResource<Key, Family, ResourceKind::WARP>>;
};
/**
 * @brief A surface provider declares its surface family under @p Key.
 * @tparam B Frame binding.
 * @tparam Family Surface parameter family.
 * @tparam Track Whether path length is tracked.
 * @tparam Key Parameter resource key.
 */
template <typename B, typename Family, bool Track, ResourceKey Key>
struct PolicyResources<SurfaceProvider<B, Family, Track, Key>> {
  using Type =
      ResourceList<ParameterResource<Key, Family, ResourceKind::SURFACE>>;
};
/**
 * @brief A source provider declares its source family under @p Key.
 * @tparam B Frame binding.
 * @tparam Family Source parameter family.
 * @tparam Key Parameter resource key.
 */
template <typename B, typename Family, ResourceKey Key>
struct PolicyResources<SourceProvider<B, Family, Key>> {
  using Type =
      ResourceList<ParameterResource<Key, Family, ResourceKind::SOURCE>>;
};
/**
 * @brief A value provider declares its value family under @p Key.
 * @tparam B Frame binding.
 * @tparam Family Value parameter family.
 * @tparam Key Parameter resource key.
 */
template <typename B, typename Family, ResourceKey Key>
struct PolicyResources<ValueProvider<B, Family, Key>> {
  using Type =
      ResourceList<ParameterResource<Key, Family, ResourceKind::VALUE>>;
};
/**
 * @brief A colour provider declares the "color" family.
 * @tparam B Frame binding.
 * @tparam Brightness Brightness envelope.
 * @tparam LabCache Whether palette bases use the interval cache.
 * @tparam Fused Whether the final temporal color layer may be fused.
 */
template <typename B, Color::BrightnessEnvelope Brightness, bool LabCache,
          bool Fused>
struct PolicyResources<ColorProvider<B, Brightness, LabCache, Fused>> {
  using Type = ResourceList<
      ParameterResource<"color", ColorParams, ResourceKind::COLOR>>;
};

/** @brief Authored palette controls owned by a color provider.
 * @tparam B Frame binding.
 * @tparam Brightness Discovery envelope.
 * @tparam LabCache Whether palette interval caches are exposed.
 * @tparam Fused Whether final temporal color may be fused. */
template <typename B, Color::BrightnessEnvelope Brightness, bool LabCache,
          bool Fused>
struct PolicyResources<AuthoredColorProvider<B, Brightness, LabCache, Fused>> {
  using Type =
      ResourceList<ParameterResource<"color", Color::AuthoredColorParams,
                                     ResourceKind::COLOR>>;
};

/** @brief Resource owned by a modulation provider.
 * @tparam B Frame binding.
 * @tparam Key Layer key.
 * @tparam Source Source capability.
 * @tparam Evaluation Storage strategy.
 * @tparam Dynamic Whether presets select the source and evaluation.
 * @tparam Phase Whether phases are sampled once per column.
 * @tparam Path Whether presets may select accumulated displacement. */
template <typename B, ResourceKey Key, Pattern::SourceKind Source,
          Pattern::Evaluation Evaluation, bool Dynamic, bool Phase, bool Path>
struct PolicyResources<
    ModulationProvider<B, Key, Source, Evaluation, Dynamic, Phase, Path>> {
  using Type = ResourceList<ParameterResource<
      Key, Modulation::Params<Source, Evaluation, Dynamic, Path>,
      ResourceKind::MODULATION>>;
};

template <typename Provider, Projection::GnomonicHemisphere Hemisphere>
struct PolicyResources<Projection::Gnomonic<Provider, Hemisphere>>
    : PolicyResources<Provider> {};
template <typename Provider, bool North>
struct PolicyResources<Projection::Bonne<Provider, North>>
    : PolicyResources<Provider> {};
template <typename Provider, uint8_t Layout, bool EdgeDistance>
struct PolicyResources<Projection::Peirce<Provider, Layout, EdgeDistance>>
    : PolicyResources<Provider> {};
template <typename Provider, bool Horizontal, bool EdgeDistance>
struct PolicyResources<Projection::Airocean<Provider, Horizontal, EdgeDistance>>
    : PolicyResources<Provider> {};
template <typename Provider, bool Folded>
struct PolicyResources<Projection::CubedSphere<Provider, Folded>>
    : PolicyResources<Provider> {};
/** @brief Resources of a fixed tessellation.
 * @tparam Provider Source provider.
 * @tparam Kind Cell shape.
 * @tparam Fill Fill. */
template <typename Provider, Pattern::TessellationKind Kind,
          Pattern::TessellationFill Fill>
struct PolicyResources<Source::Tessellation<Provider, Kind, Fill>>
    : PolicyResources<Provider> {};

/** @brief Resources of a fixed planar curl flow.
 * @tparam Provider Warp provider.
 * @tparam Basis Noise basis.
 * @tparam Integrator Integration rule.
 * @tparam Envelope Amplitude envelope. */
template <typename Provider, math::NoiseBasis Basis, typename Integrator,
          typename Envelope>
struct PolicyResources<Warp::CurlFlow<Provider, Basis, Integrator, Envelope>>
    : PolicyResources<Provider> {};

template <typename Provider, math::NoiseBasis Basis>
struct PolicyResources<Source::ProjectedNoise<Provider, Basis>>
    : PolicyResources<Provider> {};
template <typename Provider, typename Mode, uint8_t Harmonic>
struct PolicyResources<Warp::PolarChart<Provider, Mode, Harmonic>>
    : PolicyResources<Provider> {};
template <typename Provider, math::NoiseBasis Basis, typename Envelope,
          bool BoundedPlane>
struct PolicyResources<
    Warp::VectorNoise<Provider, Basis, Envelope, BoundedPlane>>
    : PolicyResources<Provider> {};
template <typename Provider, math::NoiseBasis Basis, typename Integrator,
          math::TangentLimit Limit>
struct PolicyResources<Surface::CurlNoise<Provider, Basis, Integrator, Limit>>
    : PolicyResources<Provider> {};
template <typename Provider, math::NoiseBasis Basis>
struct PolicyResources<Surface::DirectNoise<Provider, Basis>>
    : PolicyResources<Provider> {};

/** @brief Compiled form of a pipeline leaf that is an affine warp stage.
 * @tparam Stage Pipeline leaf. */
template <typename Stage> struct AffineStageOf {
  static constexpr bool AFFINE = false; ///< Not an affine warp stage.
};
/** @brief An affine warp stage over a keyed warp provider.
 * @tparam B Frame binding.
 * @tparam Key Warp resource key.
 * @tparam Family Warp parameter family.
 * @tparam Track Whether path length is tracked.
 * @tparam SourceKey Resource key of the source the warp reads.
 * @tparam Form Parts the warp evaluates. */
template <typename B, ResourceKey Key, typename Family, bool Track,
          ResourceKey SourceKey, Warp::AffineForm Form>
struct AffineStageOf<Stage::Warp<
    Warp::AffineFrame<WarpProvider<B, Key, Family, Track, SourceKey, Form>>>> {
  static constexpr bool AFFINE = true;           ///< An affine warp stage.
  static constexpr auto KEY = Key;               ///< Warp resource key.
  static constexpr bool TRACK = Track;           ///< Tracks path length.
  static constexpr auto SOURCE_KEY = SourceKey;  ///< Source's resource.
  static constexpr Warp::AffineForm FORM = Form; ///< Compiled parts.
};
/** @brief Whether a pipeline leaf is the affine warp stage of a key.
 * @tparam Leaf Pipeline leaf.
 * @tparam Key Warp resource key.
 * @return True for an affine warp stage keyed @p Key. */
template <typename Leaf, ResourceKey Key> consteval bool affine_stage_keyed() {
  if constexpr (AffineStageOf<Leaf>::AFFINE)
    return AffineStageOf<Leaf>::KEY.view() == Key.view();
  else
    return false;
}
/** @brief Stage predicate for `stage_index` over one affine key.
 * @tparam Key Warp resource key. */
template <ResourceKey Key> struct AffineStageKeyed {
  /** @brief Whether @p Leaf is the affine warp stage keyed @p Key.
   * @tparam Leaf Pipeline leaf. */
  template <typename Leaf>
  struct Match : std::bool_constant<affine_stage_keyed<Leaf, Key>()> {};
};

/** @brief Whether a leaf translates along each planar morph endpoint's own
 *         source lattice.
 * @tparam Leaf Pipeline leaf.
 * @tparam FrameState Bound frame. */
template <typename Leaf, typename FrameState>
inline constexpr bool ENDPOINT_AFFINE = false;
/** @brief An affine warp stage over an endpoint-slot provider.
 * @tparam W Affine provider.
 * @tparam FrameState Bound frame. */
template <typename W, typename FrameState>
inline constexpr bool
    ENDPOINT_AFFINE<Stage::Warp<Warp::AffineFrame<W>>, FrameState> = [] {
      if constexpr (requires { W::template ENDPOINT_SLOT<FrameState>; })
        return W::template ENDPOINT_SLOT<FrameState> &&
               Warp::includes(Warp::AffineFrame<W>::FORM,
                              Warp::AffineForm::TRANSLATES);
      else
        return false;
    }();

/** @brief Whether a leaf is a source crossing that samples morph endpoints
 *         at separate plane coordinates.
 * @tparam Leaf Pipeline leaf.
 * @tparam FrameState Bound frame. */
template <typename Leaf, typename FrameState>
inline constexpr bool MORPH_SAMPLE = false;
/** @brief A Sample whose source splits a mixed morph.
 * @tparam S Source policy.
 * @tparam W Weight policy.
 * @tparam C Coverage policy.
 * @tparam FrameState Bound frame. */
template <typename S, typename W, typename C, typename FrameState>
inline constexpr bool MORPH_SAMPLE<Stage::Sample<S, W, C>, FrameState> =
    requires(const typename S::Prepared &prepared, const PlaneSample &plane,
             const FrameState &frame) {
      S::morph_split(prepared);
      S::sample_morph_endpoints(plane, plane, frame, prepared);
    };

/** @brief Leaf bounds of the stages a mixed planar morph runs per endpoint.
 * @tparam LeafList Pipeline leaves.
 * @tparam FrameState Bound frame. */
template <typename LeafList, typename FrameState> struct EndpointSpanBounds;
/** @brief Bounds over a leaf list.
 * @tparam Ls Pipeline leaves.
 * @tparam FrameState Bound frame. */
template <typename... Ls, typename FrameState>
struct EndpointSpanBounds<Detail::TypeList<Ls...>, FrameState> {
  static constexpr size_t COUNT = sizeof...(Ls); ///< Leaf count.
  /// First endpoint affine separated from the source crossing, or COUNT.
  static constexpr size_t BEGIN = [] {
    constexpr std::array<bool, COUNT> AFFINE{
        ENDPOINT_AFFINE<Ls, FrameState>...};
    constexpr std::array<bool, COUNT> SAMPLE{IsSampleStage<Ls>::value...};
    for (size_t i = 0; i + 1 < COUNT; ++i)
      if (AFFINE[i] && !SAMPLE[i + 1])
        return i;
    return COUNT;
  }();
  /// The source crossing after BEGIN when it splits a morph, else COUNT.
  static constexpr size_t END = [] {
    constexpr std::array<bool, COUNT> SAMPLE{IsSampleStage<Ls>::value...};
    constexpr std::array<bool, COUNT> MORPH{MORPH_SAMPLE<Ls, FrameState>...};
    for (size_t i = BEGIN; i < COUNT; ++i)
      if (SAMPLE[i])
        return MORPH[i] ? i : COUNT;
    return COUNT;
  }();
};

/** @brief Execution nodes with every placement group that holds a leaf in
 *         [Begin, End] replaced by its leaves.
 * @tparam Begin First span leaf.
 * @tparam End Last span leaf.
 * @tparam Offset Leaf index of the first remaining node.
 * @tparam Out Nodes emitted so far.
 * @tparam Nodes Remaining nodes. */
template <size_t Begin, size_t End, size_t Offset, typename Out,
          typename... Nodes>
struct ExpandSpanNodes {
  using Type = Out; ///< Emitted nodes.
};
/** @brief Recursive case.
 * @tparam Begin First span leaf.
 * @tparam End Last span leaf.
 * @tparam Offset Leaf index of @p Node.
 * @tparam Out Nodes emitted so far.
 * @tparam Node Next node.
 * @tparam Rest Remaining nodes. */
template <size_t Begin, size_t End, size_t Offset, typename Out, typename Node,
          typename... Rest>
struct ExpandSpanNodes<Begin, End, Offset, Out, Node, Rest...> {
  using NodeLeaves = typename Detail::NodeLeaves<Node>::Type; ///< Its leaves.
  /// Whether the node holds a span leaf.
  static constexpr bool HOLDS =
      Offset <= End && Begin < Offset + NodeLeaves::SIZE;
  using Type = typename ExpandSpanNodes<
      Begin, End, Offset + NodeLeaves::SIZE,
      typename Detail::Concat<
          Out,
          std::conditional_t<HOLDS, NodeLeaves, Detail::TypeList<Node>>>::Type,
      Rest...>::Type; ///< Emitted nodes.
};

/** @brief Leaf-aligned nodes split around the span.
 * @tparam Begin First span leaf.
 * @tparam End Last span leaf.
 * @tparam Offset Leaf index of the first remaining node.
 * @tparam Before Nodes before the span.
 * @tparam Span Span leaves.
 * @tparam After Nodes after the span.
 * @tparam Nodes Remaining nodes. */
template <size_t Begin, size_t End, size_t Offset, typename Before,
          typename Span, typename After, typename... Nodes>
struct PartitionSpanNodes {
  using BeforeList = Before; ///< Nodes before the span.
  using SpanList = Span;     ///< Span leaves.
  using AfterList = After;   ///< Nodes after the span.
};
/** @brief Recursive case.
 * @tparam Begin First span leaf.
 * @tparam End Last span leaf.
 * @tparam Offset Leaf index of @p Node.
 * @tparam Before Nodes before the span.
 * @tparam Span Span leaves.
 * @tparam After Nodes after the span.
 * @tparam Node Next node.
 * @tparam Rest Remaining nodes. */
template <size_t Begin, size_t End, size_t Offset, typename Before,
          typename Span, typename After, typename Node, typename... Rest>
struct PartitionSpanNodes<Begin, End, Offset, Before, Span, After, Node,
                          Rest...>
    : PartitionSpanNodes<
          Begin, End, Offset + Detail::NodeLeaves<Node>::Type::SIZE,
          std::conditional_t<
              (Offset < Begin),
              typename Detail::Concat<Before, Detail::TypeList<Node>>::Type,
              Before>,
          std::conditional_t<
              (Offset >= Begin && Offset <= End),
              typename Detail::Concat<Span, Detail::TypeList<Node>>::Type,
              Span>,
          std::conditional_t<
              (Offset > End),
              typename Detail::Concat<After, Detail::TypeList<Node>>::Type,
              After>,
          Rest...> {};

template <typename B, typename Before, typename Span, typename After>
struct AssembleSpanPipeline;
/** @brief Pipeline with the span leaves grouped into one endpoint span.
 * @tparam B Pipeline binding.
 * @tparam Bs Nodes before the span.
 * @tparam Ss Span leaves.
 * @tparam As Nodes after the span. */
template <typename B, typename... Bs, typename... Ss, typename... As>
struct AssembleSpanPipeline<B, Detail::TypeList<Bs...>, Detail::TypeList<Ss...>,
                            Detail::TypeList<As...>> {
  using Type = Pullback::Pipeline<B, Bs..., Stage::EndpointSpan<Ss...>,
                                  As...>; ///< Regrouped pipeline.
};

template <typename B, size_t Begin, size_t End, typename NodeList>
struct SpanPipeline;
/** @brief Regroups normalized nodes around the span.
 * @tparam B Pipeline binding.
 * @tparam Begin First span leaf.
 * @tparam End Last span leaf.
 * @tparam Nodes Normalized execution nodes. */
template <typename B, size_t Begin, size_t End, typename... Nodes>
struct SpanPipeline<B, Begin, End, Detail::TypeList<Nodes...>> {
  /// Nodes with span-holding placement groups flattened.
  using Expanded = typename ExpandSpanNodes<Begin, End, 0, Detail::TypeList<>,
                                            Nodes...>::Type;
  /** @brief Partition of a node list. @tparam List Expanded nodes. */
  template <typename List> struct Split;
  /** @brief Partition of the expanded nodes.
   * @tparam Es Expanded nodes. */
  template <typename... Es> struct Split<Detail::TypeList<Es...>> {
    using Type =
        PartitionSpanNodes<Begin, End, 0, Detail::TypeList<>,
                           Detail::TypeList<>, Detail::TypeList<>, Es...>;
  };
  using Parts = typename Split<Expanded>::Type; ///< Partitioned nodes.
  using Type = typename AssembleSpanPipeline<
      B, typename Parts::BeforeList, typename Parts::SpanList,
      typename Parts::AfterList>::Type; ///< Regrouped pipeline.
};

/**
 * @brief The render pipeline: a mixed planar morph runs every stage from the
 *        first endpoint affine through the source crossing once per endpoint
 *        when a stage separates the two; otherwise @p Pipeline unchanged.
 * @tparam Pipeline Typed pipeline declaration.
 * @tparam FrameState Bound frame.
 */
template <typename Pipeline, typename FrameState> struct EndpointSpanPipeline {
  using Type = Pipeline; ///< Unchanged pipeline.
};
/** @brief Pipeline declaration case.
 * @tparam B Pipeline binding.
 * @tparam Entries Stage descriptors and placement groups.
 * @tparam FrameState Bound frame. */
template <typename B, typename... Entries, typename FrameState>
struct EndpointSpanPipeline<Pullback::Pipeline<B, Entries...>, FrameState> {
  /// Normalized execution nodes.
  using Nodes = typename Detail::NormalizeEntries<Entries...>::Type;
  /// Span bounds over the leaves.
  using Bounds =
      EndpointSpanBounds<typename Detail::Leaves<Nodes>::Type, FrameState>;
  /// The declared pipeline.
  struct Declared {
    using Type = Pullback::Pipeline<B, Entries...>; ///< Declared pipeline.
  };
  using Type = typename std::conditional_t<
      (Bounds::END < Bounds::COUNT),
      SpanPipeline<B, Bounds::BEGIN, Bounds::END, Nodes>,
      Declared>::Type; ///< Render pipeline.
};

/** @brief Whether a source family reports a translation lattice.
 * @tparam Family Source parameter family. */
template <typename Family>
concept ReportsTranslationLattice =
    requires(const Family &family) { translation_lattice(family); };

/** @brief Affine fields one composed warp resource reads. */
struct AffineReads {
  Warp::AffineForm form = Warp::AffineForm::GENERAL; ///< Compiled parts.
  bool repeat = true;                                ///< Reads `repeat_cells`.
  bool fallback_lattice = true; ///< Reads `lattice_period`.
};

/**
 * @brief Affine fields the composed stage keyed like @p Resource reads.
 * @tparam Spec Composed-effect Spec.
 * @tparam Resource Warp parameter resource.
 * @return Its stage's form, and whether it reads the repeat and the fallback
 *         lattice; every field when no affine stage carries the key.
 */
template <typename Spec, typename Resource>
consteval AffineReads affine_reads() {
  using Pipeline = typename Spec::template Pipeline<SpecDiscoveryBinding<Spec>>;
  using Leaves = PipelineLeaves<Pipeline>;
  constexpr size_t INDEX =
      stage_index<Leaves, AffineStageKeyed<Resource::KEY>::template Match>();
  if constexpr (INDEX == Leaves::STAGE_COUNT)
    return {};
  else {
    using Affine = AffineStageOf<typename Leaves::template StageAt<INDEX>>;
    using Source = typename FamilyOf<typename FindResource<
        Affine::SOURCE_KEY,
        typename PipelineResources<Pipeline>::Type>::Type>::Type;
    constexpr bool LATTICE = [] {
      if constexpr (std::is_void_v<Source>)
        return false;
      else if constexpr (requires { Source::HAS_LATTICE; })
        return Source::HAS_LATTICE;
      else
        return ReportsTranslationLattice<Source>;
    }();
    constexpr bool FALLBACK = [] {
      if constexpr (requires { Source::FALLBACK_LATTICE; })
        return Source::FALLBACK_LATTICE;
      else
        return !LATTICE;
    }();
    constexpr bool TRANSLATES =
        Warp::includes(Affine::FORM, Warp::AffineForm::TRANSLATES);
    return {Affine::FORM, TRANSLATES || (Affine::TRACK && LATTICE),
            TRANSLATES && FALLBACK};
  }
}

/**
 * @brief Whether a field gate is live for one resource of a composed effect.
 * @tparam Spec Composed-effect Spec.
 * @tparam Resource Parameter resource the field belongs to.
 * @param gate Field gate.
 * @return True when the gated field gets a slider.
 */
template <typename Spec, typename Resource>
constexpr bool field_gate_open(FieldGate gate) {
  switch (gate) {
  case FieldGate::ALWAYS:
    return true;
  case FieldGate::AFFINE_ROTATES:
  case FieldGate::AFFINE_TRANSLATES:
  case FieldGate::AFFINE_SCALES_SHEARS:
  case FieldGate::AFFINE_REPEAT:
  case FieldGate::AFFINE_FALLBACK_LATTICE:
    if constexpr (std::is_base_of_v<Warp::AffineParams,
                                    typename Resource::Family>) {
      constexpr AffineReads READS = affine_reads<Spec, Resource>();
      switch (gate) {
      case FieldGate::AFFINE_ROTATES:
        return Warp::includes(READS.form, Warp::AffineForm::ROTATES);
      case FieldGate::AFFINE_TRANSLATES:
        return Warp::includes(READS.form, Warp::AffineForm::TRANSLATES);
      case FieldGate::AFFINE_SCALES_SHEARS:
        return Warp::includes(READS.form, Warp::AffineForm::SCALES_SHEARS);
      case FieldGate::AFFINE_REPEAT:
        return READS.repeat;
      default:
        return READS.fallback_lattice;
      }
    } else
      return true;
  case FieldGate::OUTER_CAMERA:
    return MetadataFor<Spec>::OUTER_CAMERA;
  case FieldGate::ANIMATED_PROJECTION:
    return Spec::PROJECTION_MOTION != ProjectionMotion::STATIC;
  case FieldGate::CENTRAL_MERIDIAN:
    return uses_central_meridian(MetadataFor<Spec>::PROJECTION);
  case FieldGate::SINGULARITY_FADE:
    return uses_singularity_fade(MetadataFor<Spec>::PROJECTION);
  case FieldGate::COORDINATE_SCALE:
    return MetadataFor<Spec>::PROJECTION == ProjectionKind::PEIRCE ||
           MetadataFor<Spec>::PROJECTION ==
               ProjectionKind::PEIRCE_SQUARE_FAST ||
           MetadataFor<Spec>::PROJECTION == ProjectionKind::BONNE ||
           MetadataFor<Spec>::PROJECTION == ProjectionKind::AIROCEAN ||
           MetadataFor<Spec>::PROJECTION == ProjectionKind::CUBED_SPHERE ||
           is_polyhedral_atlas(MetadataFor<Spec>::PROJECTION);
  case FieldGate::LAYOUT_SCROLL:
    return MetadataFor<Spec>::PROJECTION == ProjectionKind::PEIRCE &&
           MetadataFor<Spec>::PROJECTION_LAYOUT_SCROLL;
  case FieldGate::STANDARD_PARALLEL:
    return MetadataFor<Spec>::PROJECTION == ProjectionKind::BONNE;
  case FieldGate::AREA_CORRECTION:
    return is_polyhedral_atlas(MetadataFor<Spec>::PROJECTION);
  }
  return false;
}

/** @brief Whether a resource registers a warp speed slider.
 * @tparam Spec Composed-effect Spec.
 * @tparam Resource Parameter resource.
 * @return True for a warp, except an affine stage that evaluates no part. */
template <typename Spec, typename Resource> consteval bool warp_speed_open() {
  if constexpr (Resource::KIND != ResourceKind::WARP)
    return false;
  else if constexpr (std::is_base_of_v<Warp::AffineParams,
                                       typename Resource::Family>)
    return affine_reads<Spec, Resource>().form != Warp::AffineForm::IDENTITY;
  else
    return true;
}

/** @brief Whether a resource's runtime topology control applies to its policy.
 * @tparam Spec Composed pipeline specification.
 * @tparam Resource Parameter resource.
 * @param id Topology field identity.
 * @return Whether to register the control. */
template <typename Spec, typename Resource>
constexpr bool resource_topology_open(std::string_view id) {
  if constexpr (Resource::KIND == ResourceKind::PROJECTION) {
    if (!MetadataFor<Spec>::PROJECTION_TOPOLOGY)
      return false;
    if (id == "frame")
      return Spec::PROJECTION_MOTION != ProjectionMotion::STATIC;
    if (id == "layout")
      return MetadataFor<Spec>::PROJECTION == ProjectionKind::PEIRCE ||
             MetadataFor<Spec>::PROJECTION == ProjectionKind::AIROCEAN ||
             MetadataFor<Spec>::PROJECTION == ProjectionKind::CUBED_SPHERE;
    if (id == "hemisphere")
      return MetadataFor<Spec>::PROJECTION == ProjectionKind::GNOMONIC ||
             MetadataFor<Spec>::PROJECTION == ProjectionKind::GNOMONIC_FOLDED ||
             MetadataFor<Spec>::PROJECTION == ProjectionKind::BONNE;
  }
  return true;
}

/** Declared only: a call makes the enclosing constant evaluation ill-formed. */
void color_gate_names_unknown_topology();

/**
 * @brief Whether a colour field's gate is live under the typed color policy.
 * @tparam Spec Composed-effect Spec.
 * @param gate Topology gate; a null `field` is always open.
 * @return True when the gated colour field gets a slider.
 */
template <typename Spec> consteval bool color_gate_open(TopologyGate gate) {
  if (gate.field == nullptr)
    return true;
  const std::string_view topology = gate.field;
  unsigned value = 0;
  if (topology == Color::BRIGHTNESS_ENVELOPE_GATE.field)
    value = static_cast<unsigned>(MetadataFor<Spec>::BRIGHTNESS);
  else
    color_gate_names_unknown_topology();
  return (gate.values >> value) & 1U;
}

/**
 * @brief Number of sliders one resource contributes.
 * @tparam Spec Composed-effect Spec, for gate evaluation.
 * @tparam Resource Parameter resource.
 * @return Open fields and open topology selectors, plus extra-schema rows, the
 *         warp speed slider, or a colour family's palette mapping, gap mode,
 *         gap profile and authored palette selectors. A modulation family
 *         contributes its control rows.
 */
template <typename Spec, typename Resource>
consteval size_t resource_parameter_count() {
  using Family = typename Resource::Family;
  if constexpr (Resource::KIND == ResourceKind::MODULATION) {
    if constexpr (Family::DYNAMIC)
      return Modulation::Controls::EXTRA_SCHEMA.size();
    return Resource::Family::SOURCE == Pattern::SourceKind::DISPLACEMENT ? 1
                                                                         : 3;
  } else {
    size_t count = Resource::KIND == ResourceKind::COLOR
                       ? 3
                       : (warp_speed_open<Spec, Resource>() ? 1 : 0);
    if constexpr (std::is_same_v<Family, Color::AuthoredColorParams>)
      count += 8;
    for (const auto &field : Family::FIELDS) {
      if constexpr (Resource::KIND == ResourceKind::COLOR) {
        if (std::is_same_v<Family, Color::AuthoredColorParams> ||
            color_gate_open<Spec>(field.topology_gate))
          ++count;
      } else if (field.name != nullptr &&
                 field_gate_open<Spec, Resource>(field.gate))
        ++count;
    }
    if constexpr (requires { Family::TOPOLOGY; })
      for (const auto &field : Family::TOPOLOGY)
        count += resource_topology_open<Spec, Resource>(field.id);
    if constexpr (requires { Family::EXTRA_SCHEMA; })
      count += Family::EXTRA_SCHEMA.size();
    return count;
  }
}
/**
 * @brief Total slider count of a resource list.
 * @tparam Spec Composed-effect Spec.
 * @tparam Resources Parameter resources.
 * @return Sum of `resource_parameter_count` over @p Resources.
 */
template <typename Spec, typename... Resources>
consteval size_t parameter_count(ResourceList<Resources...>) {
  return (resource_parameter_count<Spec, Resources>() + ... + 0);
}

/**
 * @brief Number of resources in a list whose family is @p Family.
 * @tparam Family Parameter family type.
 * @tparam Resources Parameter resources.
 * @return The instance count.
 */
template <typename Family, typename... Resources>
consteval size_t family_instances(ResourceList<Resources...>) {
  return (size_t(std::is_same_v<Family, typename Resources::Family>) + ... + 0);
}

/** @brief Registered float, topology and nested names of a parameter family.
 * @tparam Family Parameter family.
 * @return Names, with an empty slot for an unnamed field. */
template <typename Family> consteval auto family_control_names() {
  constexpr size_t TOPOLOGY = [] {
    if constexpr (requires { Family::TOPOLOGY; })
      return Family::TOPOLOGY.size();
    return size_t(0);
  }();
  constexpr size_t EXTRA = [] {
    if constexpr (requires { Family::EXTRA_SCHEMA; })
      return Family::EXTRA_SCHEMA.size();
    return size_t(0);
  }();
  std::array<std::string_view, Family::FIELDS.size() + TOPOLOGY + EXTRA>
      names{};
  size_t index = 0;
  for (const auto &field : Family::FIELDS)
    names[index++] =
        field.name ? std::string_view(field.name) : std::string_view{};
  if constexpr (requires { Family::TOPOLOGY; })
    for (const auto &field : Family::TOPOLOGY)
      names[index++] = field.id;
  if constexpr (requires { Family::EXTRA_SCHEMA; })
    for (const auto &field : Family::EXTRA_SCHEMA)
      names[index++] = field.id;
  return names;
}

/**
 * @brief Whether two distinct resources share a control name.
 * @tparam Resource Resource checked.
 * @tparam Other Resource compared against.
 * @return Whether their registered names need instance qualification.
 */
template <typename Resource, typename Other>
consteval bool resource_names_overlap() {
  if constexpr (std::is_same_v<Resource, Other>)
    return false;
  else if constexpr (Resource::KIND == ResourceKind::MODULATION ||
                     Other::KIND == ResourceKind::MODULATION)
    return Resource::KIND == Other::KIND;
  else {
    for (const auto &name : family_control_names<typename Resource::Family>())
      for (const auto &other : family_control_names<typename Other::Family>())
        if (!name.empty() && name == other)
          return true;
    return false;
  }
}

/**
 * @brief Whether @p Resource shares a field name with any resource of a list.
 * @tparam Resource Resource checked.
 * @tparam Resources Resource list.
 * @return True on any overlap.
 */
template <typename Resource, typename... Resources>
consteval bool resource_names_overlap(ResourceList<Resources...>) {
  return (resource_names_overlap<Resource, Resources>() || ... || false);
}

/**
 * @brief Whether a resource's slider names carry its instance key.
 * @tparam Resource Parameter resource.
 * @tparam List The effect's resource list.
 * @return True for a non-standard key, a repeated family or a field-name
 *         overlap.
 */
template <typename Resource, typename List> consteval bool qualified() {
  return !Resource::STANDARD ||
         family_instances<typename Resource::Family>(List{}) > 1 ||
         resource_names_overlap<Resource>(List{});
}

/** @brief Whether two distinct resources of one kind share a field name.
 * @tparam Resource Noise resource.
 * @tparam Other Candidate resource.
 * @return True on any shared name; false for the same resource or across
 * kinds. */
template <typename Resource, typename Other>
consteval bool noise_fields_overlap() {
  if constexpr (Resource::KIND != Other::KIND ||
                std::is_same_v<Resource, Other>)
    return false;
  else {
    for (const auto &field : Resource::Family::FIELDS)
      for (const auto &other : Other::Family::FIELDS)
        if (field.name && other.name &&
            std::string_view(field.name) == other.name)
          return true;
    return false;
  }
}

/** @brief Whether a fixed noise field mixes its instance key into the seed.
 * @tparam Resource Noise resource.
 * @tparam Resources Present resources.
 * @param list Resources present in the pipeline.
 * @return Whether the instance has an independent fixed noise seed. */
template <typename Resource, typename... Resources>
consteval bool fixed_noise_qualified(ResourceList<Resources...> list) {
  return !Resource::STANDARD ||
         family_instances<typename Resource::Family>(list) > 1 ||
         (noise_fields_overlap<Resource, Resources>() || ... || false);
}

/**
 * @brief Arena bytes the qualified slider names of one resource need.
 * @tparam Spec Composed-effect Spec, for gate evaluation.
 * @tparam Resource Parameter resource.
 * @tparam List The effect's resource list.
 * @return Bytes of "key.name" strings with terminators; 0 when unqualified or
 *         a colour family.
 */
template <typename Spec, typename Resource, typename List>
consteval size_t resource_name_bytes() {
  constexpr bool QUALIFY = qualified<Resource, List>();
  if constexpr (!QUALIFY || Resource::KIND == ResourceKind::COLOR)
    return 0;
  else {
    constexpr size_t PREFIX = Resource::KEY.view().size() + 2;
    if constexpr (Resource::KIND == ResourceKind::MODULATION) {
      if constexpr (Resource::Family::DYNAMIC) {
        size_t bytes = 0;
        for (const auto &field : Modulation::Controls::EXTRA_SCHEMA)
          bytes += PREFIX + std::string_view(field.id).size();
        return bytes;
      }
      size_t bytes = PREFIX + std::string_view(Modulation::AMOUNT_LABEL).size();
      if constexpr (Resource::Family::SOURCE !=
                    Pattern::SourceKind::DISPLACEMENT)
        bytes += 2 * PREFIX + std::string_view(Modulation::SPEED_LABEL).size() +
                 std::string_view(
                     Modulation::source_scale_label(Resource::Family::SOURCE))
                     .size();
      return bytes;
    } else {
      size_t bytes = 0;
      for (const auto &field : Resource::Family::FIELDS)
        if (field.name != nullptr &&
            field_gate_open<Spec, Resource>(field.gate))
          bytes += PREFIX + std::string_view(field.name).size();
      if constexpr (requires { Resource::Family::TOPOLOGY; })
        for (const auto &field : Resource::Family::TOPOLOGY)
          if (resource_topology_open<Spec, Resource>(field.id))
            bytes += PREFIX + std::string_view(field.id).size();
      if constexpr (requires { Resource::Family::EXTRA_SCHEMA; })
        for (const auto &field : Resource::Family::EXTRA_SCHEMA)
          bytes += PREFIX + std::string_view(field.id).size();
      if constexpr (warp_speed_open<Spec, Resource>()) {
        constexpr std::string_view SPEED_NAME =
            warp_speed_name(Resource::KEY.view());
        bytes += PREFIX + SPEED_NAME.size();
      }
      return bytes;
    }
  }
}
/**
 * @brief Arena bytes all qualified slider names of a resource list need.
 * @tparam Spec Composed-effect Spec.
 * @tparam Resources Parameter resources.
 * @return Sum of `resource_name_bytes` over @p Resources.
 */
template <typename Spec, typename... Resources>
consteval size_t parameter_name_bytes(ResourceList<Resources...>) {
  return (resource_name_bytes<Spec, Resources, ResourceList<Resources...>>() +
          ... + 0);
}

} // namespace ComposedDetail

/** @brief Topology inferred from a spec's typed pipeline. @tparam Spec Authored pipeline spec. */
template <typename Spec> using MetadataFor = ComposedDetail::MetadataFor<Spec>;

} // namespace Pullback
