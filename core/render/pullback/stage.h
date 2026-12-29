/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

#include "core/render/pullback/contract.h"
#include "core/render/pullback/material.h"

/**
 * @file stage.h
 * @brief Shared carrier kernels and the family-typed stage combinators.
 */

namespace Pullback {

/**
 * @brief Shared carrier kernels: the normative stage transformations as free
 *        functions over the canonical carriers.
 */
namespace Kernel {

/**
 * @brief Rotates the direction by @p conjugate; path length is unchanged.
 * @param input Sphere carrier.
 * @param conjugate Rotation applied to the direction.
 * @return The rotated carrier.
 */
__attribute__((always_inline)) inline SphereSample
rotate_dir(const SphereSample &input, const math::Quaternion &conjugate) {
  return {math::rotate(input.dir, conjugate), input.path_length};
}

/** @brief Displacement adds to the path accumulator, never replaces it.
    @param input Sphere carrier.
    @param step Surface step.
    @return The displaced carrier. */
__attribute__((always_inline)) inline SphereSample
displace(const SphereSample &input, const SurfaceResult &step) {
  return {step.sphere, input.path_length + step.path_length};
}

/** @brief Shortest angular displacement between incoming and mapped directions.
 * @param input Incoming direction.
 * @param lensed Mapped direction.
 * @return Net angular displacement in radians. */
HS_HOT_FLASH_MEMBER inline float lens_displacement(const math::Vector &input,
                                                   const math::Vector &lensed) {
  return math::angle_between(input, lensed);
}

/**
 * @brief Replaces the direction and optionally accumulates angular
 * displacement.
 * @param input Sphere carrier.
 * @param lensed Lens output direction.
 * @param track_path Whether the map contributes its shortest angular distance.
 * @return The lensed carrier.
 */
__attribute__((always_inline)) inline SphereSample
lens(const SphereSample &input, const math::Vector &lensed,
     bool track_path = false) {
  return {lensed,
          input.path_length +
              (track_path ? lens_displacement(input.dir, lensed) : 0.0f)};
}

/** @brief The Project crossing assembles the plane carrier: the policy's
    coords and provenance embed unchanged; `sphere` is combinator state
    written from the pre-projection point.
    @param input Unit-direction sphere carrier.
    @param local Direction in the projection frame.
    @param result Projection policy output.
    @return The plane carrier. */
__attribute__((always_inline)) inline PlaneSample
project(const SphereSample &input, const math::Vector &local,
        const ProjectionResult &result) {
  HS_AUDIT_CHECK(
      fabsf(input.dir.x * input.dir.x + input.dir.y * input.dir.y +
            input.dir.z * input.dir.z - 1.0f) <=
          DIRECTION_NORM_SQUARED_TOLERANCE,
      "Project requires a unit direction within lens approximation error");
  return {result.coords, result.provenance, local, input.path_length};
}

/** @brief A warp advances coords and path only; provenance and sphere are
    immutable through PLANE endomorphisms.
    @param input Plane carrier.
    @param step Warp step.
    @return The warped carrier. */
__attribute__((always_inline)) inline PlaneSample
warp(const PlaneSample &input, const WarpStepResult &step) {
  return {step.coords, input.provenance, input.sphere,
          input.path_length + step.path_length};
}

/** @brief The Sample crossing ramps the weighted field and consumes the
    provenance coverage into the field carrier.
    @param input Plane carrier.
    @param weighted Weighted signed field in [-1, 1].
    @param coverage Projected coverage in [0, 1].
    @return The field carrier. */
__attribute__((always_inline)) inline FieldSample
sample(const PlaneSample &input, float weighted, float coverage) {
  HS_AUDIT_CHECK(coverage >= 0.0f && coverage <= 1.0f &&
                     input.provenance.domain_coverage >= 0.0f &&
                     input.provenance.domain_coverage <= 1.0f,
                 "field coverage factors must remain in [0, 1]");
  return {Detail::clamp_unit((weighted + 1.0f) * 0.5f),
          coverage * input.provenance.domain_coverage, input.sphere,
          input.path_length};
}

/** @brief The spherical Sample crossing ramps a signed field with opaque
    coverage.
    @param input Sphere carrier.
    @param field Signed field in [-1, 1].
    @return The field carrier. */
__attribute__((always_inline)) inline FieldSample
sample(const SphereSample &input, float field) {
  return {Detail::clamp_unit((field + 1.0f) * 0.5f), 1.0f, input.dir,
          input.path_length};
}

/** @brief Applies a normalized transfer to each present field layer.
 * @tparam FieldT Field carrier type.
 * @tparam TransferFn Callable mapping a normalized value to a normalized value.
 * @param input Field carrier.
 * @param apply Transfer function.
 * @return Carrier with transferred field values. */
template <typename FieldT, typename TransferFn>
HS_HOT_INLINE inline FieldT transfer(const FieldT &input, TransferFn &&apply) {
  const auto checked = [&apply](float input_value) HS_HOT_INLINE {
    const float value = apply(input_value);
    HS_AUDIT_CHECK(value >= 0.0f && value <= 1.0f,
                   "field transfer must remain in [0, 1]");
    return value;
  };
  FieldT output = input;
  output.value = checked(input.value);
  if constexpr (std::is_same_v<FieldT, LayeredFieldSample>) {
    if (__builtin_expect(input.has_underlay(), 0)) {
      if (input.under_coverage_q16 != 0u || input.under2_trans1_q16 < 65535u)
        output.under_value_q16 = frac_to_q16(checked(input.under_value()));
      if (input.has_underlay2())
        output.under2_value_q16 = frac_to_q16(checked(input.under2_value()));
    }
  }
  return output;
}

/**
 * @brief Multiplies @p factor into the accumulated coverage (and optional
 *        underlay coverage).
 * @tparam FieldT Field carrier type (`FieldSample` or `LayeredFieldSample`).
 * @param input Field carrier.
 * @param factor Coverage factor in [0, 1].
 * @return @p input with the scaled coverage.
 */
template <typename FieldT = FieldSample>
__attribute__((always_inline)) inline FieldT coverage(const FieldT &input,
                                                      float factor) {
  HS_AUDIT_CHECK(factor >= 0.0f && factor <= 1.0f,
                 "field coverage factor must remain in [0, 1]");
  FieldT output = input;
  output.coverage = input.coverage * factor;
  if constexpr (std::is_same_v<FieldT, LayeredFieldSample>) {
    if (__builtin_expect(input.has_underlay(), 0)) {
      if (input.under_coverage_q16 != 0u)
        output.under_coverage_q16 =
            frac_to_q16(input.under_coverage() * factor);
      if (input.has_underlay2())
        output.under2_coverage_q16 =
            frac_to_q16(input.under2_coverage() * factor);
    }
  }
  return output;
}

/** @brief Scales each layer's coverage and cast shadow by its own value.
 * @tparam FieldT Field carrier.
 * @tparam Factor Value-dependent coverage policy.
 * @param input Field sample.
 * @param factor Maps a layer value to a factor in [0, 1].
 * @return Sample with attenuated layers. */
template <typename FieldT, typename Factor>
HS_HOT_INLINE inline FieldT value_coverage(const FieldT &input,
                                           Factor &&factor) {
  const auto checked = [&](float value) HS_HOT_INLINE {
    const float scale = factor(value);
    HS_AUDIT_CHECK(scale >= 0.0f && scale <= 1.0f,
                   "field coverage factor must remain in [0, 1]");
    return scale;
  };
  const float top = checked(input.value);
  FieldT output = input;
  output.coverage *= top;
  if constexpr (std::is_same_v<FieldT, LayeredFieldSample>) {
    if (__builtin_expect(input.has_underlay(), 0)) {
      const auto transmission = [](float raw, float scale) {
        return frac_to_q16(1.0f - (1.0f - raw) * scale);
      };
      if (input.coverage > 0.0f && output.coverage == 0.0f)
        output.top_z_blend_q16 = 65535u;
      const float middle = checked(input.under_value());
      output.under_coverage_q16 = frac_to_q16(input.under_coverage() * middle);
      output.under_transmission_q16 =
          transmission(input.under_transmission(), top);
      if (input.has_underlay2()) {
        output.under2_coverage_q16 = frac_to_q16(input.under2_coverage() *
                                                 checked(input.under2_value()));
        output.under2_trans0_q16 = transmission(input.under2_trans0(), top);
        output.under2_trans1_q16 = transmission(input.under2_trans1(), middle);
      }
    }
  }
  return output;
}

} // namespace Kernel

namespace Detail {

/// Carrier selected by a spherical source policy's layered sampling contract.
template <typename Policy>
using SphereSampleCarrier = std::conditional_t<requires {
  requires Policy::LAYERED;
}, LayeredFieldSample, FieldSample>;

/**
 * @brief Whether @p Policy has the warp `apply(coords, provenance, frame)`
 *        signature for @p FrameState, taking its prepared state when it
 *        declares one.
 * @tparam Policy Policy being checked.
 * @tparam FrameState Frame state of the binding.
 * @return True when the call is well formed.
 */
template <typename Policy, typename FrameState>
consteval bool warp_policy_callable() {
  if constexpr (PolicyPrepares<Policy, FrameState>)
    return requires(
        const math::Complex &input, const ProjectionProvenance &provenance,
        const FrameState &frame, const typename Policy::Prepared &prepared) {
      {
        Policy::apply(input, provenance, frame, prepared)
      } -> std::same_as<WarpStepResult>;
    };
  else
    return requires(const math::Complex &input,
                    const ProjectionProvenance &provenance,
                    const FrameState &frame) {
      {
        Policy::apply(input, provenance, frame)
      } -> std::same_as<WarpStepResult>;
    };
}

/**
 * @brief Whether @p Policy has the `sample(input, frame)` signature for
 *        @p FrameState, taking its prepared state when it declares one.
 * @tparam Policy Policy being checked.
 * @tparam Input Carrier the policy reads.
 * @tparam FrameState Frame state of the binding.
 * @tparam Result Expected return type.
 * @return True when the call is well formed.
 */
template <typename Policy, typename Input, typename FrameState,
          typename Result = float>
consteval bool sample_policy_callable() {
  if constexpr (PolicyPrepares<Policy, FrameState>)
    return requires(const Input &input, const FrameState &frame,
                    const typename Policy::Prepared &prepared) {
      { Policy::sample(input, frame, prepared) } -> std::same_as<Result>;
    };
  else
    return requires(const Input &input, const FrameState &frame) {
      { Policy::sample(input, frame) } -> std::same_as<Result>;
    };
}

/**
 * @brief Whether @p Policy has the weight `apply(field, provenance, frame)`
 *        signature for @p FrameState, taking its prepared state when it
 *        declares one.
 * @tparam Policy Policy being checked.
 * @tparam FrameState Frame state of the binding.
 * @return True when the call is well formed.
 */
template <typename Policy, typename FrameState>
consteval bool weight_policy_callable() {
  if constexpr (PolicyPrepares<Policy, FrameState>)
    return requires(float field, const ProjectionProvenance &provenance,
                    const FrameState &frame,
                    const typename Policy::Prepared &prepared) {
      {
        Policy::apply(field, provenance, frame, prepared)
      } -> std::same_as<float>;
    };
  else
    return requires(float field, const ProjectionProvenance &provenance,
                    const FrameState &frame) {
      { Policy::apply(field, provenance, frame) } -> std::same_as<float>;
    };
}

/**
 * @brief Whether @p Policy has the `conjugate(frame)` signature for
 *        @p FrameState, taking its prepared state when it declares one.
 * @tparam Policy Policy being checked.
 * @tparam FrameState Frame state of the binding.
 * @return True when the call is well formed.
 */
template <typename Policy, typename FrameState>
consteval bool orientation_policy_callable() {
  if constexpr (PolicyPrepares<Policy, FrameState>)
    return requires(const FrameState &frame,
                    const typename Policy::Prepared &prepared) {
      {
        Policy::conjugate(frame, prepared)
      } -> std::same_as<const math::Quaternion &>;
    };
  else
    return requires(const FrameState &frame) {
      { Policy::conjugate(frame) } -> std::same_as<const math::Quaternion &>;
    };
}

/**
 * @brief Whether @p Policy has the projection `frame_conjugate` and `project`
 *        signature for @p FrameState, `project` taking its prepared state
 *        when it declares one.
 * @tparam Policy Policy being checked.
 * @tparam FrameState Frame state of the binding.
 * @return True when the call is well formed.
 */
template <typename Policy, typename FrameState>
consteval bool projection_policy_callable() {
  if constexpr (PolicyPrepares<Policy, FrameState>)
    return requires(const math::Vector &input, const FrameState &frame,
                    const typename Policy::Prepared &prepared) {
      {
        Policy::frame_conjugate(frame)
      } -> std::same_as<const math::Quaternion &>;
      {
        Policy::project(input, frame, prepared)
      } -> std::same_as<ProjectionResult>;
    };
  else
    return requires(const math::Vector &input, const FrameState &frame) {
      {
        Policy::frame_conjugate(frame)
      } -> std::same_as<const math::Quaternion &>;
      { Policy::project(input, frame) } -> std::same_as<ProjectionResult>;
    };
}

/**
 * @brief Whether @p Policy has the `apply(input, frame)` signature for
 *        @p FrameState, taking its prepared state when it declares one.
 * @tparam Policy Policy being checked.
 * @tparam Input Carrier the policy reads.
 * @tparam Output Result type `apply` must return.
 * @tparam FrameState Frame state of the binding.
 * @return True when the call is well formed.
 */
template <typename Policy, typename Input, typename Output, typename FrameState>
consteval bool apply_policy_callable() {
  if constexpr (PolicyPrepares<Policy, FrameState>)
    return requires(const Input &input, const FrameState &frame,
                    const typename Policy::Prepared &prepared) {
      { Policy::apply(input, frame, prepared) } -> std::same_as<Output>;
    };
  else
    return requires(const Input &input, const FrameState &frame) {
      { Policy::apply(input, frame) } -> std::same_as<Output>;
    };
}

/** @brief Whether @p Policy declares value role @p Role.
    @tparam Policy Policy being checked.
    @tparam Role Expected role.
    @return True when it does; false when it declares no `VALUE_ROLE`. */
template <typename Policy, ValueRole Role> consteval bool value_role_is() {
  if constexpr (requires { Policy::VALUE_ROLE; })
    return Policy::VALUE_ROLE == Role;
  else
    return false;
}

/** @brief Preparation for a stage's single policy.
 * @tparam Derived Stage descriptor declaring one entry in Policies. */
template <typename Derived> struct PreparedStage {
  /** @brief Resolves the policy's frame state.
   * @tparam Binding Pipeline binding.
   * @param frame Frame state.
   * @return Prepared policy state, or NoPrepared. */
  template <typename Binding>
  HS_FLASH_INLINE static auto
  prepare(const typename Binding::FrameState &frame) {
    using Policy = std::tuple_element_t<0, typename Derived::Policies>;
    return prepare_policy<Policy>(frame);
  }
};

} // namespace Detail

namespace Stage {

/**
 * @brief SPHERE endomorphism: rotates the view by the provider's conjugate.
 * @tparam OrientationProvider Provider exposing `conjugate(frame)`.
 */
template <typename OrientationProvider>
struct Rotate
    : Contract<Rotate<OrientationProvider>, SphereSample, SphereSample>,
      Detail::PreparedStage<Rotate<OrientationProvider>> {
  /// Policies the stage binds.
  using Policies = std::tuple<OrientationProvider>;
  using Provider = OrientationProvider; ///< The orientation provider.

  /**
   * @brief Whether `OrientationProvider` is a provider with a callable
   *        `conjugate` under @p Binding.
   * @tparam Binding Binding being checked.
   */
  template <typename Binding>
  static constexpr bool PROVIDER_VALID =
      Detail::ProviderFor<OrientationProvider, Binding> &&
      Detail::orientation_policy_callable<OrientationProvider,
                                          typename Binding::FrameState>();

  /**
   * @brief Rotates the view direction by the provider's conjugate.
   * @tparam Binding Binding of the pipeline.
   * @param input Sphere carrier.
   * @param frame Frame state.
   * @param prepared This frame's `prepare` result.
   * @return The rotated carrier.
   */
  template <typename Binding>
  __attribute__((always_inline)) static SphereSample
  run(const SphereSample &input, const typename Binding::FrameState &frame,
      const Detail::PolicyPrepared<OrientationProvider,
                                   typename Binding::FrameState> &prepared) {
    if constexpr (Detail::PolicyPrepares<OrientationProvider,
                                         typename Binding::FrameState>)
      return Kernel::rotate_dir(
          input, OrientationProvider::conjugate(frame, prepared));
    else
      return Kernel::rotate_dir(input, OrientationProvider::conjugate(frame));
  }
};

/**
 * @brief SPHERE endomorphism: displaces the view point on the sphere.
 * @tparam SurfacePolicyT Surface policy returning a SurfaceResult step.
 */
template <typename SurfacePolicyT>
struct Displace
    : Contract<Displace<SurfacePolicyT>, SphereSample, SphereSample>,
      Detail::PreparedStage<Displace<SurfacePolicyT>> {
  using Policies = std::tuple<SurfacePolicyT>; ///< Policies the stage binds.
  using SurfacePolicy = SurfacePolicyT;        ///< The surface policy.

  /**
   * @brief Whether `SurfacePolicyT::apply` is callable under @p Binding.
   * @tparam Binding Binding being checked.
   */
  template <typename Binding>
  static constexpr bool PROVIDER_VALID =
      Detail::apply_policy_callable<SurfacePolicyT, math::Vector, SurfaceResult,
                                    typename Binding::FrameState>();

  /**
   * @brief Displaces the view point and accumulates the step's path
   *        length.
   * @tparam Binding Binding of the pipeline.
   * @param input Sphere carrier.
   * @param frame Frame state.
   * @param prepared This frame's `prepare` result.
   * @return The displaced carrier.
   */
  template <typename Binding>
  __attribute__((always_inline)) static SphereSample
  run(const SphereSample &input, const typename Binding::FrameState &frame,
      const Detail::PolicyPrepared<SurfacePolicyT, typename Binding::FrameState>
          &prepared) {
    using Instrumentation = typename Binding::Instrumentation;
    const auto start = Instrumentation::mark();
    SurfaceResult step;
    if constexpr (Detail::PolicyPrepares<SurfacePolicyT,
                                         typename Binding::FrameState>)
      step = SurfacePolicyT::apply(input.dir, frame, prepared);
    else
      step = SurfacePolicyT::apply(input.dir, frame);
    const SphereSample output = Kernel::displace(input, step);
    Instrumentation::template span<ProfileEvent::SURFACE_DISPLACE>(start);
    return output;
  }
};

/**
 * @brief SPHERE endomorphism: applies a lens or fold policy.
 * @tparam LensPolicyT Lens policy mapping a direction to a direction.
 * @tparam TrackPath Whether a deforming lens accumulates angular displacement.
 */
template <typename LensPolicyT, bool TrackPath = true>
struct Lens
    : Contract<Lens<LensPolicyT, TrackPath>, SphereSample, SphereSample>,
      Detail::PreparedStage<Lens<LensPolicyT, TrackPath>> {
  using Policies = std::tuple<LensPolicyT>; ///< Policies the stage binds.
  using LensPolicy = LensPolicyT;           ///< The lens policy.
  /// Whether the policy contributes displacement in this pipeline.
  static constexpr bool PATH_TRACKED = TrackPath && [] {
    if constexpr (requires { LensPolicyT::CONTRIBUTES_DISPLACEMENT; })
      return LensPolicyT::CONTRIBUTES_DISPLACEMENT;
    return false;
  }();

  /**
   * @brief Whether `LensPolicyT::apply` is callable under @p Binding.
   * @tparam Binding Binding being checked.
   */
  template <typename Binding>
  static constexpr bool PROVIDER_VALID =
      Detail::apply_policy_callable<LensPolicyT, math::Vector, math::Vector,
                                    typename Binding::FrameState>();

  /**
   * @brief Applies the lens to the view direction.
   * @tparam Binding Binding of the pipeline.
   * @param input Sphere carrier.
   * @param frame Frame state.
   * @param prepared This frame's `prepare` result.
   * @return The lensed carrier.
   */
  template <typename Binding>
  __attribute__((always_inline)) static SphereSample
  run(const SphereSample &input, const typename Binding::FrameState &frame,
      const Detail::PolicyPrepared<LensPolicyT, typename Binding::FrameState>
          &prepared) {
    using Instrumentation = typename Binding::Instrumentation;
    const auto start = Instrumentation::mark();
    math::Vector lensed;
    if constexpr (Detail::PolicyPrepares<LensPolicyT,
                                         typename Binding::FrameState>)
      lensed = LensPolicyT::apply(input.dir, frame, prepared);
    else
      lensed = LensPolicyT::apply(input.dir, frame);
    const SphereSample output = Kernel::lens(input, lensed, PATH_TRACKED);
    Instrumentation::template span<ProfileEvent::LENS>(start);
    return output;
  }
};

/**
 * @brief SPHERE→PLANE crossing: rotates into the projection frame, projects,
 *        and assembles the plane carrier.
 * @details The projection protocol has no sphere field: the sample point is
 * combinator state, written from the pre-projection point.
 * @tparam ProjectionPolicyT Projection policy returning a ProjectionResult.
 */
template <typename ProjectionPolicyT>
struct Project
    : Contract<Project<ProjectionPolicyT>, SphereSample, PlaneSample>,
      Detail::PreparedStage<Project<ProjectionPolicyT>> {
  using Policies = std::tuple<ProjectionPolicyT>; ///< Policies the stage binds.
  using ProjectionPolicy = ProjectionPolicyT;     ///< The projection policy.

  /** @brief Whether the projection policy measures `fade_edge_distance`;
      false when it does not declare `EDGE_DISTANCE_AVAILABLE`. */
  static constexpr bool EDGE_DISTANCE_AVAILABLE = [] {
    if constexpr (requires { ProjectionPolicyT::EDGE_DISTANCE_AVAILABLE; })
      return ProjectionPolicyT::EDGE_DISTANCE_AVAILABLE;
    else
      return false;
  }();

  /**
   * @brief Whether the projection policy's `frame_conjugate` and `project`
   *        are callable under @p Binding.
   * @tparam Binding Binding being checked.
   */
  template <typename Binding>
  static constexpr bool PROVIDER_VALID =
      Detail::projection_policy_callable<ProjectionPolicyT,
                                         typename Binding::FrameState>();

  /** @brief Projects a direction already in the projection frame.
   * @tparam Binding Binding of the pipeline.
   * @param input Sphere carrier.
   * @param local Projection-local unit direction.
   * @param frame Frame state.
   * @param prepared This frame's policy state.
   * @return Plane carrier retaining the input path length. */
  template <typename Binding>
  __attribute__((always_inline)) static PlaneSample project_local(
      const SphereSample &input, const math::Vector &local,
      const typename Binding::FrameState &frame,
      const Detail::PolicyPrepared<ProjectionPolicyT,
                                   typename Binding::FrameState> &prepared) {
    ProjectionResult result;
    if constexpr (Detail::PolicyPrepares<ProjectionPolicyT,
                                         typename Binding::FrameState>) {
      result = ProjectionPolicyT::project(local, frame, prepared);
    } else {
      result = ProjectionPolicyT::project(local, frame);
    }
    return Kernel::project(input, local, result);
  }

  /**
   * @brief Rotates into the projection frame and projects.
   * @tparam Binding Binding of the pipeline.
   * @param input Sphere carrier.
   * @param frame Frame state.
   * @param prepared This frame's `prepare` result.
   * @return Plane carrier recording the projection-frame
   *         point.
   */
  template <typename Binding>
  __attribute__((always_inline)) static PlaneSample
  run(const SphereSample &input, const typename Binding::FrameState &frame,
      const Detail::PolicyPrepared<ProjectionPolicyT,
                                   typename Binding::FrameState> &prepared) {
    using Instrumentation = typename Binding::Instrumentation;
    const auto start = Instrumentation::mark();

    const math::Vector local = [&]() HS_HOT_INLINE {
      if constexpr (requires { ProjectionPolicyT::in_local_frame(prepared); })
        if (ProjectionPolicyT::in_local_frame(prepared))
          return input.dir;
      return math::rotate(input.dir, ProjectionPolicyT::frame_conjugate(frame));
    }();
    const PlaneSample output =
        project_local<Binding>(input, local, frame, prepared);
    Instrumentation::template span<ProfileEvent::PROJECTION>(start);
    return output;
  }
};

/**
 * @brief PLANE endomorphism: one planar warp step.
 * @tparam WarpPolicyT Warp policy advancing the working coordinate.
 */
template <typename WarpPolicyT>
struct Warp : Contract<Warp<WarpPolicyT>, PlaneSample, PlaneSample>,
              Detail::PreparedStage<Warp<WarpPolicyT>> {
  using Policies = std::tuple<WarpPolicyT>; ///< Policies the stage binds.
  using WarpPolicy = WarpPolicyT;           ///< The warp policy.

  /**
   * @brief Whether `WarpPolicyT::apply` is callable under @p Binding.
   * @tparam Binding Binding being checked.
   */
  template <typename Binding>
  static constexpr bool PROVIDER_VALID =
      Detail::warp_policy_callable<WarpPolicyT, typename Binding::FrameState>();

  /**
   * @brief Advances the plane coordinate by one warp step.
   * @tparam Binding Binding of the pipeline.
   * @param input Plane carrier.
   * @param frame Frame state.
   * @param prepared This frame's `prepare` result.
   * @return The warped carrier.
   */
  template <typename Binding>
  __attribute__((always_inline)) static PlaneSample
  run(const PlaneSample &input, const typename Binding::FrameState &frame,
      const Detail::PolicyPrepared<WarpPolicyT, typename Binding::FrameState>
          &prepared) {
    using Instrumentation = typename Binding::Instrumentation;
    const auto start = Instrumentation::mark();
    WarpStepResult step;
    if constexpr (Detail::PolicyPrepares<WarpPolicyT,
                                         typename Binding::FrameState>)
      step =
          WarpPolicyT::apply(input.coords, input.provenance, frame, prepared);
    else
      step = WarpPolicyT::apply(input.coords, input.provenance, frame);
    const PlaneSample output = Kernel::warp(input, step);
    Instrumentation::template span<ProfileEvent::PLANAR_WARP>(start);
    return output;
  }

  /**
   * @brief Advances one morph endpoint's plane coordinate.
   * @tparam Binding Binding of the pipeline.
   * @param input Endpoint's plane carrier.
   * @param frame Frame state.
   * @param prepared This frame's `prepare` result.
   * @param endpoint Endpoint whose source lattice the step reads.
   * @return The warped endpoint carrier.
   */
  template <typename Binding>
  HS_HOT_INLINE static PlaneSample run_morph_endpoint(
      const PlaneSample &input, const typename Binding::FrameState &frame,
      const Detail::PolicyPrepared<WarpPolicyT, typename Binding::FrameState>
          &prepared,
      MorphEndpoint endpoint)
    requires requires {
      WarpPolicyT::apply_morph_endpoint(input.coords, frame, prepared,
                                        endpoint);
    }
  {
    using Instrumentation = typename Binding::Instrumentation;
    const auto start = Instrumentation::mark();
    const PlaneSample output =
        Kernel::warp(input, WarpPolicyT::apply_morph_endpoint(
                                input.coords, frame, prepared, endpoint));
    Instrumentation::template span<ProfileEvent::PLANAR_WARP>(start);
    return output;
  }
};

/**
 * @brief PLANE→FIELD crossing: samples the source, weights the raw signed
 *        field, ramps, and seeds the field carrier — establishing the
 *        FieldSample invariant.
 * @details Coverage modes never stack: the crossing's coverage policy is one
 * slot from the ProjectionCoverage vocabulary.
 * @tparam SourcePolicyT Scalar source policy.
 * @tparam WeightPolicyT Signal-weight policy over the raw signed field.
 * @tparam CoveragePolicyT Projected-coverage policy over the provenance.
 */
template <typename SourcePolicyT, typename WeightPolicyT = Weight::Projection,
          typename CoveragePolicyT = ProjectionCoverage::Weight>
struct Sample : Contract<Sample<SourcePolicyT, WeightPolicyT, CoveragePolicyT>,
                         PlaneSample, FieldSample> {
  /// Policies the stage binds.
  using Policies = std::tuple<SourcePolicyT, WeightPolicyT, CoveragePolicyT>;
  using SourcePolicy = SourcePolicyT; ///< The scalar source policy.
  /// Registers supplied by a forward draw alongside the display sample.
  static constexpr FragmentConvention FRAGMENT_OUTPUT =
      Detail::fragment_output<SourcePolicyT>();
  using WeightPolicy = WeightPolicyT;     ///< The signal-weight policy.
  using CoveragePolicy = CoveragePolicyT; ///< The projected-coverage policy.

  /**
   * @brief Whether the source, weight and coverage policies are callable under
   *        @p Binding.
   * @tparam Binding Binding being checked.
   */
  template <typename Binding>
  static constexpr bool PROVIDER_VALID =
      Detail::sample_policy_callable<SourcePolicyT, PlaneSample,
                                     typename Binding::FrameState>() &&
      Detail::weight_policy_callable<WeightPolicyT,
                                     typename Binding::FrameState>() &&
      Detail::apply_policy_callable<CoveragePolicyT, ProjectionProvenance,
                                    float, typename Binding::FrameState>();

  /**
   * @brief Whether the weight or coverage policy prepares state under
   *        @p Binding.
   * @tparam Binding Binding being checked.
   */
  template <typename Binding>
  static constexpr bool MATERIAL_PREPARES =
      Detail::PolicyPrepares<WeightPolicyT, typename Binding::FrameState> ||
      Detail::PolicyPrepares<CoveragePolicyT, typename Binding::FrameState>;

  /**
   * @brief Prepared state: a (source, weight, coverage) tuple when
   *        `MATERIAL_PREPARES`, else the source's prepared state alone.
   * @tparam Binding Binding of the pipeline.
   */
  template <typename Binding>
  using Prepared = std::conditional_t<
      MATERIAL_PREPARES<Binding>,
      std::tuple<
          Detail::PolicyPrepared<SourcePolicyT, typename Binding::FrameState>,
          Detail::PolicyPrepared<WeightPolicyT, typename Binding::FrameState>,
          Detail::PolicyPrepared<CoveragePolicyT,
                                 typename Binding::FrameState>>,
      Detail::PolicyPrepared<SourcePolicyT, typename Binding::FrameState>>;

  /**
   * @brief Resolves the per-frame state of the stage's policies.
   * @tparam Binding Binding of the pipeline.
   * @param frame Frame state.
   * @return The stage's `Prepared` state.
   */
  template <typename Binding>
  HS_FLASH_INLINE static auto
  prepare(const typename Binding::FrameState &frame) {
    if constexpr (MATERIAL_PREPARES<Binding>)
      return Prepared<Binding>{Detail::prepare_policy<SourcePolicyT>(frame),
                               Detail::prepare_policy<WeightPolicyT>(frame),
                               Detail::prepare_policy<CoveragePolicyT>(frame)};
    else
      return Detail::prepare_policy<SourcePolicyT>(frame);
  }

  /**
   * @brief Samples the source, weights it and seeds the field carrier.
   * @tparam Binding Binding of the pipeline.
   * @param input Plane carrier.
   * @param frame Frame state.
   * @param prepared This frame's `prepare` result.
   * @return Field carrier with the ramped value and
   *         coverage.
   */
  template <typename Binding>
  __attribute__((always_inline)) static FieldSample
  run(const PlaneSample &input, const typename Binding::FrameState &frame,
      const Prepared<Binding> &prepared) {
    using Instrumentation = typename Binding::Instrumentation;
    const auto source_span = Instrumentation::mark();
    float raw;
    if constexpr (Detail::PolicyPrepares<SourcePolicyT,
                                         typename Binding::FrameState>)
      raw = SourcePolicyT::sample(input, frame,
                                  source_prepared<Binding>(prepared));
    else
      raw = SourcePolicyT::sample(input, frame);
    Instrumentation::template span<ProfileEvent::SOURCE>(source_span);
    return seed<Binding>(input, raw, frame, prepared);
  }

private:
  template <typename Binding>
  HS_HOT_INLINE static const auto &
  source_prepared(const Prepared<Binding> &prepared) {
    if constexpr (MATERIAL_PREPARES<Binding>)
      return std::get<0>(prepared);
    else
      return prepared;
  }

public:
  /**
   * @brief Whether the source samples each morph endpoint on its own plane
   *        path this frame.
   * @tparam Binding Binding of the pipeline.
   * @param prepared This frame's `prepare` result.
   * @return The source's `morph_split`.
   */
  template <typename Binding>
  HS_HOT_INLINE static bool morph_split(const Prepared<Binding> &prepared)
    requires requires {
      SourcePolicyT::morph_split(source_prepared<Binding>(prepared));
    }
  {
    return SourcePolicyT::morph_split(source_prepared<Binding>(prepared));
  }

  /**
   * @brief Samples each morph endpoint at its own plane coordinate, then
   *        weights the blend and seeds the field carrier.
   * @tparam Binding Binding of the pipeline.
   * @param from Outgoing endpoint's plane carrier.
   * @param to Incoming endpoint's plane carrier.
   * @param frame Frame state.
   * @param prepared This frame's `prepare` result.
   * @return Field carrier whose value and path length blend at the morph
   *         position.
   */
  template <typename Binding>
  HS_HOT_INLINE static FieldSample
  run_morph_endpoints(const PlaneSample &from, const PlaneSample &to,
                      const typename Binding::FrameState &frame,
                      const Prepared<Binding> &prepared)
    requires requires {
      SourcePolicyT::sample_morph_endpoints(from, to, frame,
                                            source_prepared<Binding>(prepared));
    }
  {
    using Instrumentation = typename Binding::Instrumentation;
    const auto source_span = Instrumentation::mark();
    const float raw = SourcePolicyT::sample_morph_endpoints(
        from, to, frame, source_prepared<Binding>(prepared));
    Instrumentation::template span<ProfileEvent::SOURCE>(source_span);
    PlaneSample blended = from;
    blended.path_length = hs::lerp(from.path_length, to.path_length,
                                   SourcePolicyT::morph_mix(frame));
    return seed<Binding>(blended, raw, frame, prepared);
  }

private:
  template <typename Binding>
  __attribute__((always_inline)) static FieldSample
  seed(const PlaneSample &input, float raw,
       const typename Binding::FrameState &frame,
       const Prepared<Binding> &prepared) {
    using Instrumentation = typename Binding::Instrumentation;
    const auto material_span = Instrumentation::mark();
    float weighted;
    if constexpr (Detail::PolicyPrepares<WeightPolicyT,
                                         typename Binding::FrameState>)
      weighted = WeightPolicyT::apply(raw, input.provenance, frame,
                                      std::get<1>(prepared));
    else
      weighted = WeightPolicyT::apply(raw, input.provenance, frame);
    float coverage;
    if constexpr (Detail::PolicyPrepares<CoveragePolicyT,
                                         typename Binding::FrameState>)
      coverage = CoveragePolicyT::apply(input.provenance, frame,
                                        std::get<2>(prepared));
    else
      coverage = CoveragePolicyT::apply(input.provenance, frame);
    const FieldSample output = Kernel::sample(input, weighted, coverage);
    Instrumentation::template span<ProfileEvent::MATERIAL>(material_span);
    return output;
  }
};

/**
 * @brief SPHERE→FIELD crossing: samples a spherical field and its coverage.
 * @tparam SourcePolicyT Source policy over SphereSample.
 */
template <typename SourcePolicyT>
struct SampleSphere : Contract<SampleSphere<SourcePolicyT>, SphereSample,
                               Detail::SphereSampleCarrier<SourcePolicyT>>,
                      Detail::PreparedStage<SampleSphere<SourcePolicyT>> {
  using Policies = std::tuple<SourcePolicyT>; ///< Policies the stage binds.
  using SourcePolicy = SourcePolicyT;         ///< The scalar source policy.
  /// Per-hit registers supplied by the sampler.
  static constexpr FragmentConvention FRAGMENT_OUTPUT =
      Detail::fragment_output<SourcePolicyT>();
  using OutputCarrier =
      Detail::SphereSampleCarrier<SourcePolicyT>; ///< Emitted field carrier.

  /**
   * @brief Whether `SourcePolicyT::sample` is callable on a SphereSample under
   *        @p Binding.
   * @tparam Binding Binding being checked.
   */
  template <typename Binding>
  static constexpr bool PROVIDER_VALID =
      Detail::sample_policy_callable<SourcePolicyT, SphereSample,
                                     typename Binding::FrameState>() ||
      Detail::sample_policy_callable<SourcePolicyT, SphereSample,
                                     typename Binding::FrameState,
                                     OutputCarrier>();

  /**
   * @brief Samples the spherical source and seeds the field carrier.
   * @tparam Binding Binding of the pipeline.
   * @param input Sphere carrier.
   * @param frame Frame state.
   * @param prepared This frame's `prepare` result.
   * @return Sampled field and coverage.
   */
  template <typename Binding>
  __attribute__((always_inline)) static OutputCarrier
  run(const SphereSample &input, const typename Binding::FrameState &frame,
      const Detail::PolicyPrepared<SourcePolicyT, typename Binding::FrameState>
          &prepared) {
    using Instrumentation = typename Binding::Instrumentation;
    const auto source_span = Instrumentation::mark();
    const auto raw = [&] {
      if constexpr (Detail::PolicyPrepares<SourcePolicyT,
                                           typename Binding::FrameState>)
        return SourcePolicyT::sample(input, frame, prepared);
      else
        return SourcePolicyT::sample(input, frame);
    }();
    const OutputCarrier output = [&] {
      if constexpr (std::same_as<decltype(raw), const OutputCarrier>)
        return raw;
      else
        return Kernel::sample(input, raw);
    }();
    Instrumentation::template span<ProfileEvent::SOURCE>(source_span);
    return output;
  }
};

/**
 * @brief FIELD endomorphism: reshapes the field value.
 * @tparam TransferPolicyT Transfer policy over the unit value.
 */
template <typename TransferPolicyT>
struct Transfer
    : Contract<Transfer<TransferPolicyT>, FieldSample, FieldSample> {
  using Policies = std::tuple<TransferPolicyT>; ///< Policies the stage binds.
  using TransferPolicy = TransferPolicyT;       ///< The transfer policy.
  /// Convention required at this transfer's input.
  static constexpr FragmentConvention FRAGMENT_INPUT =
      Detail::fragment_input<TransferPolicyT>();

  /** @brief Per-hit transfer state with a borrowed source metric table.
   * @tparam Frame Frame context. */
  template <typename Frame> struct FragmentState {
    Detail::PolicyPrepared<TransferPolicyT, Frame>
        controls;                  ///< Material state.
    const void *metrics = nullptr; ///< Borrowed for one column.
  };

  /** @brief Resolves transfer controls for the column.
   * @tparam Binding Pipeline binding.
   * @param frame Frame context.
   * @return Prepared scalar or fragment transfer state. */
  template <typename Binding>
  HS_FLASH_INLINE static auto
  prepare(const typename Binding::FrameState &frame) {
    if constexpr (FRAGMENT_INPUT == FragmentConvention::NONE)
      return Detail::prepare_policy<TransferPolicyT>(frame);
    else
      return FragmentState<typename Binding::FrameState>{
          Detail::prepare_policy<TransferPolicyT>(frame)};
  }

  /**
   * @brief Whether `TransferPolicyT` has the TRANSFER role and a callable
   *        `apply` under @p Binding.
   * @tparam Binding Binding being checked.
   */
  template <typename Binding>
  static constexpr bool PROVIDER_VALID =
      Detail::value_role_is<TransferPolicyT, ValueRole::TRANSFER>() && [] {
        using Frame = typename Binding::FrameState;
        if constexpr (FRAGMENT_INPUT == FragmentConvention::NONE)
          return Detail::apply_policy_callable<TransferPolicyT, float, float,
                                               Frame>();
        else if constexpr (Detail::PolicyPrepares<TransferPolicyT, Frame>)
          return requires(float value, const Fragment &fragment,
                          const Frame &frame,
                          const typename TransferPolicyT::Prepared &prepared) {
            {
              TransferPolicyT::apply(value, fragment, frame, prepared)
            } -> std::same_as<float>;
          };
        else
          return requires(float value, const Fragment &fragment,
                          const Frame &frame) {
            {
              TransferPolicyT::apply(value, fragment, frame)
            } -> std::same_as<float>;
          };
      }();

  /** @brief Shades a single visible hit.
   * @tparam Frame Frame context.
   * @param value Original normalized value.
   * @param fragment Producer's private hit.
   * @param frame Column context.
   * @param state Bound controls.
   * @return Replacement field value. */
  template <typename Frame>
  HS_HOT_INLINE static float apply_hit(float value, const Fragment &fragment,
                                       const Frame &frame,
                                       const FragmentState<Frame> &state) {
    if constexpr (Detail::PolicyPrepares<TransferPolicyT, Frame>)
      return TransferPolicyT::apply(value, fragment, frame, state.controls);
    else
      return TransferPolicyT::apply(value, fragment, frame);
  }

  /** @brief Forwards a field already shaded at the producing stage.
   * @tparam Binding Pipeline binding.
   * @tparam FieldT Field carrier.
   * @param input Materialized layers.
   * @return The shaded field. */
  template <typename Binding, typename FieldT>
  static FieldT run(const FieldT &input, const typename Binding::FrameState &,
                    const FragmentState<typename Binding::FrameState> &) {
    return input;
  }

  /**
   * @brief Replaces the field value with the transferred one.
   * @tparam Binding Binding of the pipeline.
   * @tparam FieldT Field carrier.
   * @param input Field carrier.
   * @param frame Frame state.
   * @param prepared This frame's `prepare` result.
   * @return The carrier with the new value.
   */
  template <typename Binding, typename FieldT = FieldSample>
  __attribute__((always_inline)) static FieldT
  run(const FieldT &input, const typename Binding::FrameState &frame,
      const Detail::PolicyPrepared<TransferPolicyT,
                                   typename Binding::FrameState> &prepared) {
    using Instrumentation = typename Binding::Instrumentation;
    const auto start = Instrumentation::mark();
    const FieldT output =
        Kernel::transfer(input, [&](float value) HS_HOT_INLINE {
          if constexpr (Detail::PolicyPrepares<TransferPolicyT,
                                               typename Binding::FrameState>)
            return TransferPolicyT::apply(value, frame, prepared);
          else
            return TransferPolicyT::apply(value, frame);
        });
    Instrumentation::template span<ProfileEvent::MATERIAL>(start);
    return output;
  }
};

/**
 * @brief FIELD endomorphism: multiplies a value-dependent factor into the
 *        accumulated coverage.
 * @details Value-dependent only — provenance-driven coverage is consumed at
 * the Sample crossing. A chain may place this before, between, or after
 * transfers; each placement reads a different value.
 * @tparam CoveragePolicyT Value-coverage policy, e.g.
 * ValueCoverage::ValueCutout.
 */
template <typename CoveragePolicyT>
struct ApplyCoverage
    : Contract<ApplyCoverage<CoveragePolicyT>, FieldSample, FieldSample>,
      Detail::PreparedStage<ApplyCoverage<CoveragePolicyT>> {
  using Policies = std::tuple<CoveragePolicyT>; ///< Policies the stage binds.
  using CoveragePolicy = CoveragePolicyT;       ///< The value-coverage policy.

  /**
   * @brief Whether `CoveragePolicyT` has the COVERAGE role and a callable
   *        `apply` under @p Binding.
   * @tparam Binding Binding being checked.
   */
  template <typename Binding>
  static constexpr bool PROVIDER_VALID =
      Detail::value_role_is<CoveragePolicyT, ValueRole::COVERAGE>() &&
      Detail::apply_policy_callable<CoveragePolicyT, float, float,
                                    typename Binding::FrameState>();

  /**
   * @brief Multiplies the value-dependent factor into the coverage.
   * @tparam Binding Binding of the pipeline.
   * @tparam FieldT Field carrier.
   * @param input Field carrier.
   * @param frame Frame state.
   * @param prepared This frame's `prepare` result.
   * @return The carrier with the scaled coverage.
   */
  template <typename Binding, typename FieldT = FieldSample>
  __attribute__((always_inline)) static FieldT
  run(const FieldT &input, const typename Binding::FrameState &frame,
      const Detail::PolicyPrepared<CoveragePolicyT,
                                   typename Binding::FrameState> &prepared) {
    using Instrumentation = typename Binding::Instrumentation;
    const auto start = Instrumentation::mark();
    const FieldT output = Kernel::value_coverage(input, [&](float value) {
      if constexpr (Detail::PolicyPrepares<CoveragePolicyT,
                                           typename Binding::FrameState>)
        return CoveragePolicyT::apply(value, frame, prepared);
      else
        return CoveragePolicyT::apply(value, frame);
    });
    Instrumentation::template span<ProfileEvent::MATERIAL>(start);
    return output;
  }
};

/**
 * @brief FIELD→COLOR crossing: colorizes the field carrier.
 * @tparam ColorPolicyT Color policy producing a `Color4` or a deferred `ColorSample`.
 */
template <typename ColorPolicyT>
struct Colorize : Contract<Colorize<ColorPolicyT>, FieldSample, ColorSample>,
                  Detail::PreparedStage<Colorize<ColorPolicyT>> {
  using FusedStageOwner = Colorize; ///< Stage admitting fused color endpoints.
  using Policies = std::tuple<ColorPolicyT>; ///< Policies the stage binds.
  using ColorPolicy = ColorPolicyT;          ///< The color policy.
  static constexpr bool PHASE_BLEND_BASE = requires {
    requires ColorPolicyT::PHASE_BLEND_BASE;
  }; ///< Whether shared controls admit blending before a phase tail.

  /** @brief Tries the policy's optional cached shared color base.
   * @tparam Binding Pipeline binding.
   * @tparam FieldT Field carrier.
   * @param input Shared field coordinates.
   * @param frame Frame context.
   * @param prepared Prepared policy state.
   * @param output Receives the cached color carrier.
   * @return Whether the policy supplied a base. */
  template <typename Binding, typename FieldT = FieldSample>
  __attribute__((always_inline)) static bool run_shared_base(
      const FieldT &input, const typename Binding::FrameState &frame,
      const Detail::PolicyPrepared<ColorPolicyT, typename Binding::FrameState>
          &prepared,
      ColorSample &output)
    requires requires {
      typename ColorPolicyT::SharedBaseOwner;
      requires std::same_as<ColorPolicyT,
                            typename ColorPolicyT::SharedBaseOwner>;
      ColorPolicyT::apply_shared_base(input, frame, prepared, output);
    }
  {
    using Instrumentation = typename Binding::Instrumentation;
    const auto start = Instrumentation::mark();
    const bool supplied =
        ColorPolicyT::apply_shared_base(input, frame, prepared, output);
    Instrumentation::template span<ProfileEvent::COLOR>(start);
    return supplied;
  }

  /**
   * @brief Whether `ColorPolicyT::apply` is callable under @p Binding.
   * @tparam Binding Binding being checked.
   */
  template <typename Binding>
  static constexpr bool PROVIDER_VALID =
      Detail::apply_policy_callable<ColorPolicyT, FieldSample, ColorSample,
                                    typename Binding::FrameState>() ||
      Detail::apply_policy_callable<ColorPolicyT, FieldSample, Color4,
                                    typename Binding::FrameState>();

  /**
   * @brief Colorizes the field carrier.
   * @tparam Binding Binding of the pipeline.
   * @tparam FieldT Field carrier.
   * @param input Field carrier.
   * @param frame Frame state.
   * @param prepared This frame's `prepare` result.
   * @return Color carrier.
   */
  template <typename Binding, typename FieldT = FieldSample>
  __attribute__((always_inline)) static ColorSample
  run(const FieldT &input, const typename Binding::FrameState &frame,
      const Detail::PolicyPrepared<ColorPolicyT, typename Binding::FrameState>
          &prepared) {
    using Instrumentation = typename Binding::Instrumentation;
    const auto start = Instrumentation::mark();
    const auto result = [&] {
      if constexpr (Detail::PolicyPrepares<ColorPolicyT,
                                           typename Binding::FrameState>)
        return ColorPolicyT::apply(input, frame, prepared);
      else
        return ColorPolicyT::apply(input, frame);
    }();
    Instrumentation::template span<ProfileEvent::COLOR>(start);
    if constexpr (std::is_same_v<decltype(result), const Color4>)
      return ColorSample{result, input};
    else
      return result;
  }

  /** @brief Finishes a terminal policy that returns a complete color.
   * @tparam Binding Pipeline binding.
   * @tparam FieldT Field carrier.
   * @param input Field carrier.
   * @param frame Frame state.
   * @param prepared Prepared color policy.
   * @return Final straight-alpha color. */
  template <typename Binding, typename FieldT = FieldSample>
  HS_HOT_INLINE static Color4 run_final(
      const FieldT &input, const typename Binding::FrameState &frame,
      const Detail::PolicyPrepared<ColorPolicyT, typename Binding::FrameState>
          &prepared)
    requires(Detail::apply_policy_callable<ColorPolicyT, FieldSample, Color4,
                                           typename Binding::FrameState>())
  {
    return run<Binding>(input, frame, prepared).color;
  }
  /** @brief Finishes a palette that has no modulation suffix.
   * @tparam Binding Pipeline binding.
   * @tparam FieldT Field carrier.
   * @param input Field value and coverage.
   * @param frame Temporal context.
   * @param prepared Palette endpoints.
   * @return Final straight-alpha color. */
  template <typename Binding, typename FieldT = FieldSample>
  HS_HOT_INLINE static Color4 run_final(
      const FieldT &input, const typename Binding::FrameState &frame,
      const Detail::PolicyPrepared<ColorPolicyT, typename Binding::FrameState>
          &prepared)
    requires std::same_as<typename Binding::Instrumentation,
                          NoInstrumentation> &&
             std::same_as<ColorPolicyT,
                          typename ColorPolicyT::CachedPhaseOwner> &&
             requires {
               ColorPolicyT::shade_final(input, frame.temporal.fraction,
                                         prepared);
             }
  {
    return ColorPolicyT::shade_final(input, frame.temporal.fraction, prepared);
  }
  /** @brief Selects one immutable color endpoint.
   * @tparam Binding Pipeline binding.
   * @tparam FieldT Field carrier.
   * @param input Input carrier.
   * @param frame Frame context.
   * @param prepared Prepared policy state.
   * @param previous Selects retained resources.
   * @return Color carrier. */
  template <typename Binding, typename FieldT = FieldSample>
  static ColorSample run_endpoint(
      const FieldT &input, const typename Binding::FrameState &frame,
      const Detail::PolicyPrepared<ColorPolicyT, typename Binding::FrameState>
          &prepared,
      bool previous) {
    if constexpr (requires {
                    ColorPolicyT::apply_endpoint(input, frame, prepared,
                                                 previous);
                  }) {
      using Instrumentation = typename Binding::Instrumentation;
      const auto start = Instrumentation::mark();
      auto result =
          ColorPolicyT::apply_endpoint(input, frame, prepared, previous);
      Instrumentation::template span<ProfileEvent::COLOR>(start);
      return result;
    } else {
      (void)previous;
      return run<Binding>(input, frame, prepared);
    }
  }

  /** @brief Colorizes both immutable endpoints with shared field controls.
   * @tparam Binding Pipeline binding.
   * @tparam FieldT Field carrier.
   * @param input Shared field carrier.
   * @param frame Frame context.
   * @param prepared Prepared policy state.
   * @return Retained endpoint followed by current endpoint. */
  template <typename Binding, typename FieldT = FieldSample>
  __attribute__((always_inline)) static auto
  run_pair(const FieldT &input, const typename Binding::FrameState &frame,
           const Detail::PolicyPrepared<ColorPolicyT,
                                        typename Binding::FrameState> &prepared)
    requires requires { ColorPolicyT::apply_pair(input, frame, prepared); }
  {
    using Instrumentation = typename Binding::Instrumentation;
    const auto start = Instrumentation::mark();
    auto result = ColorPolicyT::apply_pair(input, frame, prepared);
    Instrumentation::template span<ProfileEvent::COLOR>(start);
    return result;
  }
};

/** @brief COLOR-to-COLOR modulation stage.
 * @tparam ColorPolicyT Ordered color operation. */
template <typename ColorPolicyT>
struct Modulate : Contract<Modulate<ColorPolicyT>, ColorSample, ColorSample>,
                  Detail::PreparedStage<Modulate<ColorPolicyT>> {
  using FusedStageOwner = Modulate; ///< Stage admitting fused color endpoints.
  using Policies = std::tuple<ColorPolicyT>; ///< Policies the stage binds.
  using ColorPolicy = ColorPolicyT;          ///< The color policy.

  /** @brief Checks a policy's optional shared-phase state.
   * @tparam Binding Pipeline binding.
   * @param prepared Layer state.
   * @return Whether the column admits shared phase evaluation. */
  template <typename Binding>
  static bool phase_ready(
      const Detail::PolicyPrepared<ColorPolicyT, typename Binding::FrameState>
          &prepared)
    requires requires { ColorPolicyT::phase_ready(prepared); }
  {
    return ColorPolicyT::phase_ready(prepared);
  }
  /** @brief Applies a policy's optional shared-phase operation.
   * @tparam Binding Pipeline binding.
   * @param sample Color carrier to update.
   * @param frame Frame context.
   * @param prepared Layer state. */
  template <typename Binding>
  HS_HOT_INLINE static void run_phase(
      ColorSample &sample, const typename Binding::FrameState &frame,
      const Detail::PolicyPrepared<ColorPolicyT, typename Binding::FrameState>
          &prepared)
    requires requires {
      ColorPolicyT::apply_phase_in_place(sample, frame, prepared);
    }
  {
    using Instrumentation = typename Binding::Instrumentation;
    const auto start = Instrumentation::mark();
    ColorPolicyT::apply_phase_in_place(sample, frame, prepared);
    Instrumentation::template span<ProfileEvent::COLOR>(start);
  }
  /** @brief Applies a policy's shared-phase operation with tail scratch.
   * @tparam Binding Pipeline binding.
   * @param sample Color carrier to update.
   * @param frame Frame context.
   * @param prepared Layer state.
   * @param scratch Lookups shared across the phase tail. */
  template <typename Binding>
  HS_HOT_INLINE static void run_phase(
      ColorSample &sample, const typename Binding::FrameState &frame,
      const Detail::PolicyPrepared<ColorPolicyT, typename Binding::FrameState>
          &prepared,
      PhaseScratch &scratch)
    requires requires {
      ColorPolicyT::apply_phase_in_place(sample, frame, prepared, scratch);
    }
  {
    using Instrumentation = typename Binding::Instrumentation;
    const auto start = Instrumentation::mark();
    ColorPolicyT::apply_phase_in_place(sample, frame, prepared, scratch);
    Instrumentation::template span<ProfileEvent::COLOR>(start);
  }

  /**
   * @brief Whether `ColorPolicyT::apply` is callable under @p Binding.
   * @tparam Binding Binding being checked.
   */
  template <typename Binding>
  static constexpr bool PROVIDER_VALID =
      Detail::apply_policy_callable<ColorPolicyT, ColorSample, ColorSample,
                                    typename Binding::FrameState>();

  /**
   * @brief Modulates the color carrier.
   * @tparam Binding Binding of the pipeline.
   * @param input Color carrier.
   * @param frame Frame state.
   * @param prepared This frame's `prepare` result.
   * @return Color carrier.
   */
  template <typename Binding>
  __attribute__((always_inline)) static ColorSample
  run(const ColorSample &input, const typename Binding::FrameState &frame,
      const Detail::PolicyPrepared<ColorPolicyT, typename Binding::FrameState>
          &prepared) {
    using Instrumentation = typename Binding::Instrumentation;
    const auto start = Instrumentation::mark();
    ColorSample result;
    if constexpr (Detail::PolicyPrepares<ColorPolicyT,
                                         typename Binding::FrameState>)
      result = ColorPolicyT::apply(input, frame, prepared);
    else
      result = ColorPolicyT::apply(input, frame);
    Instrumentation::template span<ProfileEvent::COLOR>(start);
    return result;
  }
  /** @brief Selects one immutable color endpoint.
   * @tparam Binding Pipeline binding.
   * @param input Input carrier.
   * @param frame Frame context.
   * @param prepared Prepared policy state.
   * @param previous Selects retained resources.
   * @return Color carrier. */
  template <typename Binding>
  static ColorSample run_endpoint(
      const ColorSample &input, const typename Binding::FrameState &frame,
      const Detail::PolicyPrepared<ColorPolicyT, typename Binding::FrameState>
          &prepared,
      bool previous) {
    if constexpr (requires {
                    ColorPolicyT::apply_endpoint(input, frame, prepared,
                                                 previous);
                  }) {
      using Instrumentation = typename Binding::Instrumentation;
      const auto start = Instrumentation::mark();
      auto result =
          ColorPolicyT::apply_endpoint(input, frame, prepared, previous);
      Instrumentation::template span<ProfileEvent::COLOR>(start);
      return result;
    } else {
      (void)previous;
      return run<Binding>(input, frame, prepared);
    }
  }
  /** @brief Updates an endpoint using an in-place color policy.
   * @tparam Binding Binding of the pipeline.
   * @param sample Color carrier to update.
   * @param frame Frame context.
   * @param prepared Prepared policy state.
   * @param previous Selects retained resources. */
  template <typename Binding>
  static void run_in_place(
      ColorSample &sample, const typename Binding::FrameState &frame,
      const Detail::PolicyPrepared<ColorPolicyT, typename Binding::FrameState>
          &prepared,
      bool previous)
    requires requires {
      ColorPolicyT::apply_endpoint_in_place(sample, frame, prepared, previous);
    }
  {
    using Instrumentation = typename Binding::Instrumentation;
    const auto start = Instrumentation::mark();
    ColorPolicyT::apply_endpoint_in_place(sample, frame, prepared, previous);
    Instrumentation::template span<ProfileEvent::COLOR>(start);
  }

  /** @brief Updates paired endpoints through an explicitly paired policy.
   * @tparam Binding Binding of the pipeline.
   * @param previous Retained carrier to update.
   * @param current Current carrier to update.
   * @param frame Frame context.
   * @param prepared Prepared policy state. */
  template <typename Binding>
  static void run_endpoints_in_place(
      ColorSample &previous, ColorSample &current,
      const typename Binding::FrameState &frame,
      const Detail::PolicyPrepared<ColorPolicyT, typename Binding::FrameState>
          &prepared)
    requires requires {
      typename ColorPolicyT::PairedOwner;
      requires std::same_as<ColorPolicyT, typename ColorPolicyT::PairedOwner>;
      ColorPolicyT::apply_endpoints_in_place(previous, current, frame,
                                             prepared);
    }
  {
    using Instrumentation = typename Binding::Instrumentation;
    const auto start = Instrumentation::mark();
    ColorPolicyT::apply_endpoints_in_place(previous, current, frame, prepared);
    Instrumentation::template span<ProfileEvent::COLOR>(start);
  }
};

} // namespace Stage

namespace Detail {

/** @brief Binds a spherical sampler's metrics to the adjacent material.
 * @tparam Source Source policy.
 * @tparam Policy Transfer policy. */
template <typename Source, typename Policy>
  requires(fragment_input<Policy>() != FragmentConvention::NONE)
struct PrepareAdjacent<Stage::SampleSphere<Source>, Stage::Transfer<Policy>> {
  /** @brief Resolves the table for this prepared source.
   * @param frame Frame context.
   * @param left Prepared source.
   * @param right Material configuration. */
  static void bind(const auto &frame, const auto &left, auto &right) {
    right.metrics = &Source::prepare_metrics(frame, left);
  }
};

} // namespace Detail

} // namespace Pullback
