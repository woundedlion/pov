/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file
 * @brief Death cases for authored pipeline policy guards. */

#include "tests/composed_frame_fixture.h"
#include "tests/death/context.h"

namespace hs_test::death_tests {

/** @brief Prepares an authored warp after corrupting one topology selector.
 * @tparam Family Authored warp family.
 * @tparam Corrupt Selector writer.
 * @param corrupt Writes the invalid selector. */
template <typename Family, typename Corrupt>
inline void authored_warp_prepare(Corrupt corrupt) {
  using Fixture = StageFrame<Family, Pullback::ResourceKind::WARP>;
  using Policy =
      typename Pullback::WarpPolicyFor<Family, typename Fixture::Binding,
                                       "probe", true>::Type;
  typename Fixture::Frame frame{};
  corrupt(frame.params.template get<"probe">());
  (void)Policy::prepare(frame);
}

/** @brief Prepares an authored source after corrupting one topology selector.
 * @tparam Family Authored source family.
 * @tparam Corrupt Selector writer.
 * @param corrupt Writes the invalid selector. */
template <typename Family, typename Corrupt>
inline void authored_source_prepare(Corrupt corrupt) {
  using Fixture = StageFrame<Family, Pullback::ResourceKind::SOURCE, "source">;
  using Policy =
      typename Pullback::SourcePolicyFor<Family,
                                         typename Fixture::Binding>::Type;
  typename Fixture::Frame frame{};
  corrupt(frame.params.template get<"source">());
  (void)Policy::prepare(frame);
}

/** @brief Death case: authored wave shear rejects an unknown envelope. */
inline void case_authored_wave_shear_invalid_envelope() {
  authored_warp_prepare<Pullback::Warp::AuthoredWaveShearParams>(
      [](auto &params) { params.envelope = opaque<uint8_t>(0xff); });
}

/** @brief Death case: authored vector noise rejects an unknown basis. */
inline void case_authored_vector_noise_invalid_basis() {
  authored_warp_prepare<Pullback::Warp::AuthoredVectorNoiseParams>(
      [](auto &params) { params.basis = opaque<uint8_t>(0xff); });
}

/** @brief Death case: authored vector noise rejects an unknown envelope. */
inline void case_authored_vector_noise_invalid_envelope() {
  authored_warp_prepare<Pullback::Warp::AuthoredVectorNoiseParams>(
      [](auto &params) { params.envelope = opaque<uint8_t>(0xff); });
}

/** @brief Death case: an authored polar chart rejects an unknown mode. */
inline void case_authored_polar_chart_invalid_mode() {
  authored_warp_prepare<Pullback::Warp::AuthoredPolarParams>(
      [](auto &params) { params.mode = opaque<uint8_t>(0xff); });
}

/** @brief Death case: an authored polar chart rejects an unknown harmonic. */
inline void case_authored_polar_chart_invalid_harmonic() {
  using Family = Pullback::Warp::AuthoredPolarParams;
  authored_warp_prepare<Family>([](auto &params) {
    params.harmonic = opaque<uint8_t>(std::size(Family::HARMONIC_IDS));
  });
}

/** @brief Death case: authored curl flow rejects an unknown integrator. */
inline void case_authored_curl_flow_invalid_integrator() {
  authored_warp_prepare<Pullback::Warp::AuthoredCurlFlowParams>(
      [](auto &params) { params.integrator = opaque<uint8_t>(0xff); });
}

/** @brief Death case: authored curl flow rejects an unknown basis. */
inline void case_authored_curl_flow_invalid_basis() {
  using Family = Pullback::Warp::AuthoredCurlFlowParams;
  authored_warp_prepare<Family>([](auto &params) {
    params.basis = opaque<uint8_t>(std::size(Family::BASIS_IDS));
  });
}

/** @brief Death case: authored projected noise rejects an unknown basis. */
inline void case_authored_projected_noise_invalid_basis() {
  authored_source_prepare<Pullback::Source::AuthoredProjectedNoiseSourceParams>(
      [](auto &params) { params.basis = opaque<uint8_t>(0xff); });
}

/** @brief Validates an authored sample crossing after corrupting one mode.
 * @tparam Policy Crossing policy over a source provider.
 * @tparam Corrupt Mode writer.
 * @param corrupt Writes the invalid mode. */
template <template <typename> class Policy, typename Corrupt>
inline void authored_sample_prepare(Corrupt corrupt) {
  using Family = Pullback::Source::AuthoredSpiralSampleParams;
  using Fixture = StageFrame<Family, Pullback::ResourceKind::SOURCE, "source">;
  using Provider = Pullback::SourceProvider<typename Fixture::Binding, Family>;
  typename Fixture::Frame frame{};
  corrupt(frame.params.template get<"source">());
  (void)Policy<Provider>::prepare(frame);
}

/** @brief Death case: authored signal weighting rejects an unknown mode. */
inline void case_authored_sample_invalid_weight_mode() {
  authored_sample_prepare<Pullback::Weight::Authored>(
      [](auto &params) { params.weight_mode = opaque<uint8_t>(0xff); });
}

/** @brief Death case: authored projection coverage rejects an unknown mode. */
inline void case_authored_sample_invalid_coverage_mode() {
  authored_sample_prepare<Pullback::ProjectionCoverage::Authored>(
      [](auto &params) { params.coverage_mode = opaque<uint8_t>(0xff); });
}

/** @brief Prepares an authored surface after corrupting its topology.
 * @tparam Family Authored surface parameters.
 * @tparam Corrupt Topology writer.
 * @param corrupt Writes an invalid selector. */
template <typename Family, typename Corrupt>
inline void authored_surface_prepare(Corrupt corrupt) {
  using Fixture = StageFrame<Family, Pullback::ResourceKind::SURFACE>;
  using Policy =
      typename Pullback::SurfacePolicyFor<Family, typename Fixture::Binding,
                                          false, "probe">::Type;
  typename Fixture::Frame frame{};
  corrupt(frame.params.template get<"probe">());
  (void)Policy::prepare(frame);
}

/** @brief Death case: Rossby-Haurwitz rejects an unknown order. */
inline void case_authored_rossby_invalid_order() {
  (void)Pullback::Surface::rossby_haurwitz_field(1.0f, 1.0f,
                                                 opaque<uint8_t>(0xff), 0.0f);
}

/** @brief Death case: The symmetric field rejects an unknown symmetry. */
inline void case_authored_symmetric_invalid_topology() {
  (void)Pullback::Surface::symmetric_field(opaque<uint8_t>(0xff), 0, 0.0f);
}

/** @brief Death case: the symmetric field rejects an unknown kind. */
inline void case_authored_symmetric_invalid_kind() {
  (void)Pullback::Surface::symmetric_field(
      0, opaque<uint8_t>(std::size(Pullback::Surface::AUTHORED_FIELD_KIND_IDS)),
      0.0f);
}

/** @brief Death case: An authored potential rejects an unknown integrator. */
inline void case_authored_tangent_invalid_integrator() {
  authored_surface_prepare<Pullback::Surface::PotentialParams>(
      [](auto &params) { params.integrator = opaque<uint8_t>(0xff); });
}

/** @brief Death case: An authored curl rejects an unknown noise basis. */
inline void case_authored_surface_curl_invalid_topology() {
  authored_surface_prepare<Pullback::Surface::AuthoredSurfaceNoiseParams>(
      [](auto &params) { params.basis = opaque<uint8_t>(0xff); });
}

/** @brief Death case: an authored curl rejects an unknown integrator. */
inline void case_authored_surface_curl_invalid_integrator() {
  authored_surface_prepare<Pullback::Surface::AuthoredSurfaceNoiseParams>(
      [](auto &params) {
        params.integrator = opaque<uint8_t>(
            std::size(Pullback::Surface::AUTHORED_INTEGRATOR_IDS));
      });
}

/** @brief Death case: an authored curl rejects an unknown limit. */
inline void case_authored_surface_curl_invalid_limit() {
  authored_surface_prepare<Pullback::Surface::AuthoredSurfaceNoiseParams>(
      [](auto &params) {
        params.limit =
            opaque<uint8_t>(std::size(Pullback::Surface::AUTHORED_LIMIT_IDS));
      });
}

/** @brief Death case: An authored direct displacement rejects an unknown basis. */
inline void case_authored_surface_direct_invalid_basis() {
  authored_surface_prepare<Pullback::Surface::AuthoredDirectSurfaceParams>(
      [](auto &params) { params.basis = opaque<uint8_t>(0xff); });
}

} // namespace hs_test::death_tests
