/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

#include <utility>
#include "core/render/filter/pipeline.h"
#include "core/render/placement.h"
#include "core/render/scan/pullback_chain.h"

/**
 * @file placement_binding.h
 * @brief Binds a pipeline's leading world stages as a single-valued object
 * placement.
 * @details A stage exposing `placement()` maps each point to one point. A
 * stage that enumerates copies has no single-valued placement. Extraction
 * stops at the first stage of neither kind, so a mask, trail recorder or copy
 * stage keeps running at its own stage input.
 */

namespace Render {

/// Whether a world stage exposes a single-valued placement component.
template <typename Stage>
inline constexpr bool SINGLE_VALUED_PLACEMENT =
    requires(Stage &stage) { stage.placement().at(0.0f); };

/// Whether a world stage enumerates copies of each point.
template <typename Stage>
inline constexpr bool COPY_PRODUCING =
    requires(const Stage &stage, const math::Vector &v) {
      stage.copy_count();
    } || requires(const Stage &stage, const math::Vector &v) {
      stage.pose_admits(0, v);
    };

namespace detail {
/** @brief Leading single-valued placement stages of a pipeline.
 * @tparam P Pipeline type. */
template <typename P> struct LeadingPlacement {
  static constexpr int COUNT = 0; ///< No leading stage.
};

/** @brief Leading single-valued placement stages of a non-empty pipeline.
 * @tparam W,H Canvas dimensions.
 * @tparam Head Leading stage.
 * @tparam Tail Remaining stages. */
template <int W, int H, typename Head, typename... Tail>
struct LeadingPlacement<Pipeline<W, H, Head, Tail...>> {
  /// Contiguous eligible stages from the head.
  static constexpr int COUNT =
      SINGLE_VALUED_PLACEMENT<Head>
          ? 1 + LeadingPlacement<Pipeline<W, H, Tail...>>::COUNT
          : 0;
};

/** @brief Placement over stages [0, sizeof...(I)) of a pipeline.
 * @tparam P Pipeline type.
 * @tparam I Stage indices.
 * @param pipeline The pipeline.
 * @return The stages' components in pipeline order. */
template <typename P, int... I>
auto placement_over(P &pipeline, std::integer_sequence<int, I...>) {
  if constexpr (sizeof...(I) == 0)
    return Placement<>();
  else
    return Placement(Scan::stage_at<I>(pipeline).placement()...);
}
} // namespace detail

/// Contiguous single-valued placement stages leading a pipeline.
template <typename P>
inline constexpr int leading_placement_count =
    detail::LeadingPlacement<P>::COUNT;

/**
 * @brief The single-valued placement leading a pipeline.
 * @param pipeline Typed pipeline.
 * @return A placement borrowing the components of its leading eligible
 *         stages, in stage order; the identity without one.
 */
template <typename P> auto leading_placement(P &pipeline) {
  return detail::placement_over(
      pipeline, std::make_integer_sequence<int, leading_placement_count<P>>{});
}

/**
 * @brief The stages after a pipeline's leading placement.
 * @param pipeline Typed pipeline.
 * @return The suffix a placed draw plots into.
 */
template <typename P> auto &placement_suffix(P &pipeline) {
  return Scan::suffix_at<leading_placement_count<P>>(pipeline);
}

/**
 * @brief Binds one world stage as a single-valued placement.
 * @tparam Stage A stage exposing `placement()` or enumerating copies.
 * @param stage The stage.
 * @return A placement borrowing its component.
 * @details A copy-producing stage fails here: its copies need a copy-aware
 * route.
 */
template <typename Stage> auto bind_single_valued(Stage &stage) {
  if constexpr (SINGLE_VALUED_PLACEMENT<Stage>) {
    return Placement(stage.placement());
  } else {
    static_assert(COPY_PRODUCING<Stage>, "stage has no placement component");
    HS_CHECK(!COPY_PRODUCING<Stage>,
             "single-valued placement: stage enumerates copies");
    return Placement<>();
  }
}

} // namespace Render
