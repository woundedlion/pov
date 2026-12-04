/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
// Gates generated pullback manifest topology and metric contracts.
#include "pullback_manifest.generated.h"

#include <algorithm>
#include <array>
#include <cstddef>
#include <span>
#include <string_view>

#include "core/render/pullback/color.h"
#include "core/render/pullback/projection.h"
#include "tests/test_harness.h"

namespace {

using Pullback::ApproximationOracleId;

/// Oracles pending framebuffer capture manifests.
constexpr std::array UNQUALIFIED = {
    ApproximationOracleId::PALETTE_RGB_BLEND_TO_LAB_LUT,
    ApproximationOracleId::HEX_CELL_ENDPOINTS,
};

constexpr std::string_view oracle_name(ApproximationOracleId oracle) {
  switch (oracle) {
  case ApproximationOracleId::PEIRCE_FAST_SQUARE:
    return "PEIRCE_FAST_SQUARE";
  case ApproximationOracleId::HUE_ROTATION_AND_NOISE_LUTS:
    return "HUE_ROTATION_AND_NOISE_LUTS";
  case ApproximationOracleId::PALETTE_RGB_BLEND_TO_LAB_LUT:
    return "PALETTE_RGB_BLEND_TO_LAB_LUT";
  case ApproximationOracleId::HEX_CELL_ENDPOINTS:
    return "HEX_CELL_ENDPOINTS";
  case ApproximationOracleId::NONE:
  case ApproximationOracleId::COMPOSITE:
    return {};
  }
  return {};
}

constexpr std::string_view domain_name(Pullback::ApproximationDomain domain) {
  switch (domain) {
  case Pullback::ApproximationDomain::PROJECTED_COORDINATE:
    return "PROJECTED_COORDINATE";
  case Pullback::ApproximationDomain::PROJECTED_EDGE_DISTANCE:
    return "PROJECTED_EDGE_DISTANCE";
  case Pullback::ApproximationDomain::COLOR_CHANNEL:
    return "COLOR_CHANNEL";
  case Pullback::ApproximationDomain::FRAMEBUFFER:
    return "FRAMEBUFFER";
  case Pullback::ApproximationDomain::SOURCE_FIELD:
    return "SOURCE_FIELD";
  }
  return {};
}

constexpr std::string_view
aggregation_name(Pullback::ApproximationAggregation aggregation) {
  switch (aggregation) {
  case Pullback::ApproximationAggregation::MAXIMUM:
    return "MAXIMUM";
  case Pullback::ApproximationAggregation::MEAN:
    return "MEAN";
  }
  return {};
}

std::span<const Pullback::ApproximationMetric>
core_metrics_for(ApproximationOracleId oracle) {
  switch (oracle) {
  case ApproximationOracleId::PEIRCE_FAST_SQUARE:
    return Pullback::Projection::PEIRCE_FAST_SQUARE_METRICS;
  case ApproximationOracleId::HUE_ROTATION_AND_NOISE_LUTS:
    return Pullback::Color::MODULATION_LUT_METRICS;
  default:
    return {};
  }
}

void check_oracle_metrics(
    std::string_view oracle_id,
    std::span<const Pullback::ApproximationMetric> core_metrics) {
  size_t count = 0;
  for (const auto &entry : PullbackManifest::ORACLE_METRICS) {
    if (entry.oracle_id != oracle_id)
      continue;
    ++count;
    HS_CONTEXT(entry.domain.data(), static_cast<long long>(count));
    const auto match = std::find_if(
        core_metrics.begin(), core_metrics.end(), [&](const auto &metric) {
          return entry.domain == domain_name(metric.domain) &&
                 entry.aggregation == aggregation_name(metric.aggregation);
        });
    HS_EXPECT_TRUE(match != core_metrics.end());
    if (match != core_metrics.end()) {
      HS_EXPECT_EQ(entry.accepted_limit, match->limit);
      HS_EXPECT_EQ(entry.unit, std::string_view(match->unit));
    }
  }
  HS_EXPECT_EQ(count, core_metrics.size());
}

} // namespace

int main() {
  const hs_test::ModuleScope scope = hs_test::begin_module("pullback_manifest");
  static_assert(PullbackManifest::PRESET_COUNT < 32);
  static_assert(!PullbackManifest::PROGRAMS.empty());
  static_assert(!PullbackManifest::ORACLE_METRICS.empty());

  for (size_t i = 0; i < PullbackManifest::PROGRAMS.size(); ++i)
    for (size_t j = i + 1; j < PullbackManifest::PROGRAMS.size(); ++j) {
      HS_CONTEXT(PullbackManifest::PROGRAMS[i].id.data(),
                 static_cast<long long>(j));
      HS_EXPECT_TRUE(PullbackManifest::PROGRAMS[i].topology_key !=
                     PullbackManifest::PROGRAMS[j].topology_key);
    }

  for (size_t i = 0; i < PullbackManifest::ORACLE_METRICS.size(); ++i)
    for (size_t j = i + 1; j < PullbackManifest::ORACLE_METRICS.size(); ++j) {
      const PullbackManifest::OracleMetric &a =
          PullbackManifest::ORACLE_METRICS[i];
      const PullbackManifest::OracleMetric &b =
          PullbackManifest::ORACLE_METRICS[j];
      HS_CONTEXT(a.oracle_id.data(), static_cast<long long>(j));
      HS_EXPECT_TRUE(a.oracle_id != b.oracle_id || a.domain != b.domain ||
                     a.aggregation != b.aggregation);
    }

  size_t recognized_metrics = 0;
  for (auto i = static_cast<int>(ApproximationOracleId::NONE) + 1;
       i < static_cast<int>(ApproximationOracleId::COMPOSITE); ++i) {
    const auto oracle = static_cast<ApproximationOracleId>(i);
    const std::string_view name = oracle_name(oracle);
    HS_CONTEXT(name.empty() ? "unknown oracle" : name.data(), i);
    HS_EXPECT_FALSE(name.empty());
    const auto matches = [name](const auto &entry) {
      return entry.oracle_id == name;
    };
    const auto &metrics = PullbackManifest::ORACLE_METRICS;
    recognized_metrics +=
        std::count_if(metrics.begin(), metrics.end(), matches);
    const bool qualified =
        std::any_of(metrics.begin(), metrics.end(), [&](const auto &entry) {
          return matches(entry) &&
                 entry.domain ==
                     domain_name(Pullback::ApproximationDomain::FRAMEBUFFER);
        });
    const bool unqualified = std::find(UNQUALIFIED.begin(), UNQUALIFIED.end(),
                                       oracle) != UNQUALIFIED.end();
    HS_EXPECT_NE(qualified, unqualified);
    const auto core_metrics = core_metrics_for(oracle);
    HS_EXPECT_EQ(qualified, !core_metrics.empty());
    if (!core_metrics.empty())
      check_oracle_metrics(name, core_metrics);
  }
  HS_EXPECT_EQ(recognized_metrics, PullbackManifest::ORACLE_METRICS.size());

  return hs_test::end_module(scope) ? 1 : 0;
}
