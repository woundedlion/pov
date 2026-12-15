/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file
 * @brief Placement component and interval cases. */

#include <complex>
#include "core/render/placement_binding.h"
#include "core/render/plot/shapes.h"
#include "core/render/pullback/sphere_tiling_edges.h"
#include "tests/filter/context.h"

namespace hs_test::filter_tests {

namespace tiling_edges = Pullback::Source::tiling_edges_detail;

/** @brief Double-precision reference of a Mobius map on the sphere.
 * @param v Unit input point.
 * @param map Coefficients.
 * @return The image of @p v under the stereographic map. */
inline math::Vector reference_mobius(const math::Vector &v,
                                     const math::MobiusParams &map) {
  using C = std::complex<double>;
  const C a(map.a.re, map.a.im), b(map.b.re, map.b.im);
  const C c(map.c.re, map.c.im), d(map.d.re, map.d.im);
  const C p(v.x, v.z);
  const double s = 1.0 - double(v.y);
  const C n = a * p + b * s, m = c * p + d * s;
  const double den = std::norm(n) + std::norm(m);
  const C cross = n * std::conj(m);
  return math::Vector(static_cast<float>(2.0 * cross.real() / den),
                      static_cast<float>((std::norm(n) - std::norm(m)) / den),
                      static_cast<float>(2.0 * cross.imag() / den));
}

/** @brief A stretching Mobius map used by the placement cases. */
inline constexpr math::MobiusParams PLACEMENT_STRETCH{1.3f,  0.2f, 0.25f, -0.1f,
                                                      0.15f, 0.3f, 0.9f,  0.0f};

/** @brief Forward angular length ratio of a map by central differences.
 * @param map Callable `(const math::Vector &) -> math::Vector`.
 * @param p Unit point.
 * @param tangent Unit tangent at @p p.
 * @return Image arc over source arc for a small step along @p tangent. */
template <typename Map>
inline float measured_stretch(const Map &map, const math::Vector &p,
                              const math::Vector &tangent) {
  constexpr float STEP = 2e-3f;
  const math::Vector ahead = (p + tangent * STEP).normalized();
  const math::Vector behind = (p - tangent * STEP).normalized();
  return math::distance_between(map(ahead), map(behind)) /
         math::distance_between(ahead, behind);
}

/** @brief Prepared placements under identity, rotation, a stretching Mobius
 *         map and both orders of the two match the analytic composition,
 *         invert it, and multiply stretch at the intermediate input. */
inline void test_placement_maps_match_analytic_composition() {
  const math::Quaternion turn =
      math::make_rotation(math::Vector(0.3f, 0.8f, -0.5f).normalized(), 0.9f);
  math::Orientation<> orientation(turn);
  Render::OrientPlacement rotation(orientation);
  math::MobiusParams controls = PLACEMENT_STRETCH;
  Render::MobiusPlacement mobius(controls);
  mobius.advance();
  const math::MobiusParams identity_map;
  Render::MobiusPlacement identity(identity_map);
  identity.advance();
  const auto rotate = [&](const math::Vector &v) {
    return math::rotate(v, turn);
  };
  const auto stretch = [&](const math::Vector &v) {
    return reference_mobius(v, PLACEMENT_STRETCH);
  };
  const math::Vector probes[] = {
      math::Vector(0.4f, -0.2f, 0.9f).normalized(),
      math::Vector(-0.7f, 0.5f, 0.1f).normalized(),
      math::Vector(0.1f, -0.95f, -0.3f).normalized()};
  const auto check = [&](const char *label, const auto &placement,
                         const auto &expected) {
    HS_CONTEXT(label);
    for (const math::Vector &p : probes) {
      const auto at = placement.at(0.5f);
      const math::Vector d = at.to_display(p);
      HS_EXPECT_VEC(d, expected(p), 2e-6f);
      HS_EXPECT_VEC(at.to_local(d), p, 4e-6f);
      const math::Vector tangent = math::cross(p, math::X_AXIS).normalized();
      HS_EXPECT_NEAR(at.stretch_at_local(p),
                     measured_stretch(expected, p, tangent), 2e-3f);
    }
  };
  check("identity", Render::Placement(identity),
        [](const math::Vector &v) { return v; });
  check("rotation", Render::Placement(rotation), rotate);
  check("mobius", Render::Placement(mobius), stretch);
  check("rotation then mobius", Render::Placement(rotation, mobius),
        [&](const math::Vector &v) { return stretch(rotate(v)); });
  check("mobius then rotation", Render::Placement(mobius, rotation),
        [&](const math::Vector &v) { return rotate(stretch(v)); });
  const math::Vector p = probes[0];
  HS_EXPECT_GT(math::distance_between(
                   Render::Placement(rotation, mobius).at(1.0f).to_display(p),
                   Render::Placement(mobius, rotation).at(1.0f).to_display(p)),
               0.05f);
  HS_EXPECT_EQ(Render::Placement(rotation).at(1.0f).stretch_at_local(p), 1.0f);
}

/** @brief A rotation's Mobius coefficients map points as the rotation does,
 *         and a chain of rotations and Mobius maps prepares one folded map
 *         while a rigid chain keeps its poses. */
inline void test_placement_folds_rotations_into_mobius() {
  const math::Vector axes[] = {math::X_AXIS, math::Y_AXIS, math::Z_AXIS,
                               math::Vector(0.3f, -0.8f, 0.5f).normalized()};
  const math::Vector probes[] = {math::Vector(0.4f, -0.2f, 0.9f).normalized(),
                                 math::Vector(-0.7f, 0.5f, 0.1f).normalized(),
                                 math::Vector(0.1f, -0.95f, -0.3f).normalized(),
                                 -math::Y_AXIS};
  for (const math::Vector &axis : axes)
    for (const float angle : {0.7f, -2.4f}) {
      const Render::PlacedRotation rotation{math::make_rotation(axis, angle)};
      for (const math::Vector &p : probes)
        HS_EXPECT_VEC(math::mobius_transform(p, rotation.mobius()),
                      rotation.to_display(p), 2e-6f);
    }
  using Folded =
      Render::Placement<Render::OrientPlacement, const Render::MobiusPlacement>;
  static_assert(Folded::FOLDS_TO_MOBIUS &&
                std::is_same_v<Folded::AtTime, Render::PlacedMobius>);
  static_assert(!Render::Placement<Render::OrientPlacement>::FOLDS_TO_MOBIUS);

  ScopedTemporalSampling temporal(true);
  const auto turn_x = math::make_rotation(math::X_AXIS, 0.7f);
  const auto turn_y = math::make_rotation(math::Y_AXIS, -0.4f);
  math::Orientation<> x, y;
  x.push(turn_x);
  y.push(turn_y);
  Render::OrientPlacement first(x), second(y);
  const Render::Placement rigid(first, second);
  static_assert(!decltype(rigid)::FOLDS_TO_MOBIUS);
  const auto at = rigid.at(1.0f);
  for (const math::Vector &p : probes) {
    const auto expected = math::rotate(math::rotate(p, turn_x), turn_y);
    HS_EXPECT_VEC(at.to_display(p), expected, 2e-6f);
    HS_EXPECT_VEC(at.to_local(expected), p, 2e-6f);
    HS_EXPECT_VEC(math::rotate(p, at.pose()), expected, 2e-6f);
    HS_EXPECT_EQ(at.stretch_at_local(p), 1.0f);
  }
  HS_EXPECT_NEAR(rigid.sweep_arc(), first.sweep_arc() + second.sweep_arc(),
                 1e-6f);
}

/** @brief A prepared Mobius map sends a cap's boundary onto its image cap's
 *         boundary and its inside and outside to the image's, under any
 *         projective scale, and its stretch bound holds for the map and its
 *         inverse over the sphere. */
inline void test_placed_mobius_maps_caps_and_bounds_stretch() {
  const math::MobiusParams maps[] = {
      PLACEMENT_STRETCH,
      math::mobius_exp({{0.55f, 0.15f}, {0.18f, -0.06f}, {-0.12f, 0.1f}}, 0.9f),
      math::mobius_compose(
          Render::PlacedRotation{
              math::make_rotation(math::Vector(0.3f, 1.0f, 0.2f).normalized(),
                                  1.1f)}
              .mobius(),
          PLACEMENT_STRETCH),
      {math::Complex(2.6f, -0.8f), math::Complex(0.4f, 1.0f),
       math::Complex(-0.6f, 0.2f), math::Complex(0.3f, 0.5f)}};
  const math::SphericalCap caps[] = {
      {math::Vector(0.4f, -0.2f, 0.9f).normalized(), cosf(0.35f)},
      {math::Y_AXIS, cosf(1.2f)},
      {math::Vector(-0.3f, 0.9f, 0.1f).normalized(), cosf(2.4f)},
      {math::Vector(0.1f, -0.98f, 0.2f).normalized(), cosf(0.05f)}};
  int checked = 0;
  for (const math::MobiusParams &map : maps) {
    const Render::PlacedMobius placed(map);
    for (const math::Complex scale :
         {math::Complex(1.0f, 0.0f), math::Complex(-0.4f, 1.7f),
          math::Complex(0x1p40f, 0), math::Complex(0x1p-40f, 0)}) {
      const math::MobiusParams scaled{map.a * scale, map.b * scale,
                                      map.c * scale, map.d * scale};
      const Render::PlacedMobius projective(scaled);
      HS_EXPECT_NEAR(projective.stretch_at_local(math::X_AXIS),
                     placed.stretch_at_local(math::X_AXIS), 1e-5f);
      HS_EXPECT_NEAR(projective.stretch_bound(), placed.stretch_bound(),
                     1e-4f * placed.stretch_bound());
      for (const math::SphericalCap &cap : caps) {
        const math::SphericalCap image = projective.to_display(cap);
        HS_EXPECT_NEAR(image.axis.length(), 1.0f, 1e-5f);
        const math::Basis basis =
            math::make_basis(math::Quaternion(), cap.axis);
        const float radius = acosf(cap.cosine);
        for (int k = 0; k < 12; ++k) {
          const float a = 2.0f * math::PI_F * k / 12.0f;
          const math::Vector tangent = basis.u * cosf(a) + basis.w * sinf(a);
          const auto at = [&](float r) {
            return reference_mobius(cap.axis * cosf(r) + tangent * sinf(r),
                                    map);
          };
          HS_EXPECT_NEAR(math::dot(at(radius), image.axis), image.cosine,
                         2e-5f);
          HS_EXPECT_GT(math::dot(at(0.5f * radius), image.axis), image.cosine);
          HS_EXPECT_LT(
              math::dot(at(fminf(1.5f * radius, 0.5f * (radius + math::PI_F))),
                        image.axis),
              image.cosine);
          ++checked;
        }
      }
    }
    float largest = 0.0f;
    for (int i = 0; i < 400; ++i) {
      const math::Vector p = math::fib_spiral(400, 0.5f, i);
      const math::Vector tangent =
          math::cross(p, math::Vector(0.3f, 0.5f, 0.8f)).normalized();
      largest = hs_test::fold_worst(largest, placed.stretch_at_local(p));
      largest = hs_test::fold_worst(largest, measured_stretch(
                                                 [&](const math::Vector &v) {
                                                   return placed.to_local(v);
                                                 },
                                                 p, tangent));
    }
    HS_EXPECT_GT(largest, 1.2f);
    HS_EXPECT_LE(largest, placed.stretch_bound());
  }
  HS_EXPECT_EQ(checked, 4 * 4 * 4 * 12);
}

/** @brief A marked ring and an open line, placed, keep their marker and both
 *         distinct ends where the analytic placement sends them, and points
 *         beyond each end recover their finite-arc distance and end progress
 *         after the inverse. */
inline void test_placement_carries_ring_marker_and_line_ends() {
  const math::Quaternion turn =
      math::make_rotation(math::Vector(-0.2f, 0.6f, 0.7f).normalized(), 1.3f);
  math::Orientation<> orientation(turn);
  Render::OrientPlacement rotation(orientation);
  math::MobiusParams controls = PLACEMENT_STRETCH;
  Render::MobiusPlacement mobius(controls);
  mobius.advance();
  const auto expected = [&](const math::Vector &v, bool rotation_first) {
    return rotation_first
               ? reference_mobius(math::rotate(v, turn), PLACEMENT_STRETCH)
               : math::rotate(reference_mobius(v, PLACEMENT_STRETCH), turn);
  };
  const math::Basis ring_basis = math::make_basis(
      math::Quaternion(), math::Vector(0.2f, 0.9f, 0.3f).normalized());
  const Render::Ring ring(ring_basis, 0.45f, 0.7f);
  const math::Vector marker =
      Plot::ring_vertex<64>(ring.progress_basis(), ring.polar(), 0);
  const math::Vector quarter =
      Plot::ring_vertex<64>(ring.progress_basis(), ring.polar(), 16);
  const math::Vector line[2] = {math::Vector(0.8f, 0.1f, 0.2f).normalized(),
                                math::Vector(0.3f, -0.4f, 0.85f).normalized()};
  const auto edge = Pullback::Source::make_tiling_edge(0, 1, line);
  constexpr float BEYOND = 0.2f;
  const math::Vector before =
      math::rotate(line[0], math::make_rotation(edge.normal, -BEYOND));
  const math::Vector after =
      math::rotate(line[1], math::make_rotation(edge.normal, BEYOND));
  const auto check = [&](bool rotation_first, const auto &at) {
    HS_CONTEXT("rotation first", rotation_first);
    HS_EXPECT_VEC(at.to_display(marker), expected(marker, rotation_first),
                  2e-6f);
    HS_EXPECT_VEC(at.to_display(quarter), expected(quarter, rotation_first),
                  2e-6f);
    HS_EXPECT_VEC(at.to_display(line[0]), expected(line[0], rotation_first),
                  2e-6f);
    HS_EXPECT_VEC(at.to_display(line[1]), expected(line[1], rotation_first),
                  2e-6f);
    HS_EXPECT_GT(
        math::distance_between(at.to_display(line[0]), at.to_display(line[1])),
        0.3f);
    for (const auto &[beyond, end] :
         {std::pair{before, 0.0f}, std::pair{after, 1.0f}}) {
      const math::Vector local = at.to_local(at.to_display(beyond));
      HS_EXPECT_VEC(local, beyond, 4e-6f);
      HS_EXPECT_NEAR(tiling_edges::chord_angle(
                         tiling_edges::edge_chord_squared(edge, local, line)),
                     BEYOND, 1e-4f);
      HS_EXPECT_LT(fabsf(math::dot(edge.normal, local)), 1e-5f);
      HS_EXPECT_EQ(tiling_edges::edge_position(edge, local, line), end);
    }
  };
  check(true, Render::Placement(rotation, mobius).at(1.0f));
  check(false, Render::Placement(mobius, rotation).at(1.0f));
}

/** @brief A Mobius interval seeds on first activation, holds a control edit
 *         made after advance() for the next interval, continues from the
 *         committed endpoint across a frame without draws, answers repeated
 *         and reversed samples alike, and reseeds on reset(). */
inline void test_mobius_placement_interval_lifecycle() {
  {
    constexpr float E = 0x1p-18f;
    math::MobiusParams map(1 - E, 0, -1, 0, -1, 0, 1, 0);
    Render::MobiusPlacement interval(map);
    interval.reset();
    map = math::MobiusParams(1, 0, 0, 0, 1, 0, -E, 0);
    interval.advance();
    const auto &step = interval.interval().step;
    HS_EXPECT_TRUE(std::isfinite(step.alpha.re) &&
                   std::isfinite(step.beta.re) && std::isfinite(step.gamma.re));
    const double angle = std::acosh((2.0 - E + double(E) * E) / (2.0 * E));
    for (float t : {0.25f, 0.5f, 0.75f}) {
      const double a = std::sinh((1.0 - t) * angle), b = -std::sinh(t * angle);
      const double n = -a, m = a - b * E;
      const double den = n * n + m * m;
      const math::Vector expected(static_cast<float>(2 * n * m / den),
                                  static_cast<float>((n * n - m * m) / den), 0);
      HS_EXPECT_VEC(
          math::mobius_transform(-math::Y_AXIS, interval.interval().sample(t)),
          expected, 1e-5f);
    }
  }
  const math::MobiusGenerator flow{
      {0.3f, 0.5f}, {0.2f, -0.1f}, {-0.15f, 0.25f}};
  math::MobiusParams controls = math::mobius_exp(flow, 0.2f);
  Render::MobiusPlacement placement(controls);
  HS_EXPECT_FALSE(placement.active());
  const math::Vector v = math::Vector(0.4f, -0.3f, 0.86f).normalized();
  const auto mapped = [&](float t) { return placement.at(t).to_display(v); };
  const auto along = [&](float from, float to, float t) {
    return reference_mobius(v, math::mobius_exp(flow, from + (to - from) * t));
  };

  placement.advance();
  HS_EXPECT_TRUE(placement.active());
  for (const float t : {0.0f, 0.6f, 1.0f})
    HS_EXPECT_VEC(mapped(t), along(0.2f, 0.2f, t), 2e-6f);

  controls = math::mobius_exp(flow, 0.6f);
  placement.advance();
  controls = math::mobius_exp(flow, 5.0f);
  for (const float t : {0.0f, 0.3f, 0.75f, 1.0f})
    HS_EXPECT_VEC(mapped(t), along(0.2f, 0.6f, t), 5e-6f);
  const math::Vector forward_order[3] = {mapped(0.7f), mapped(0.2f),
                                         mapped(0.7f)};
  HS_EXPECT_EQ(forward_order[0].x, forward_order[2].x);
  HS_EXPECT_EQ(forward_order[0].y, forward_order[2].y);
  HS_EXPECT_EQ(forward_order[0].z, forward_order[2].z);
  HS_EXPECT_VEC(forward_order[1], along(0.2f, 0.6f, 0.2f), 5e-6f);

  controls = math::mobius_exp(flow, 0.9f);
  placement.advance();
  controls = math::mobius_exp(flow, 1.1f);
  placement.advance();
  for (const float t : {0.0f, 0.5f, 1.0f})
    HS_EXPECT_VEC(mapped(t), along(0.9f, 1.1f, t), 5e-6f);

  controls = math::mobius_exp(flow, 1.6f);
  placement.reset();
  for (const float t : {0.0f, 0.5f, 1.0f})
    HS_EXPECT_VEC(mapped(t), along(1.6f, 1.6f, t), 2e-6f);
}

/** @brief An interval stepping about a half-turn takes the principal sense
 *         the half-trace's sign selects: just under a half-turn it turns
 *         forward, just over it turns back the short way. */
inline void test_mobius_placement_half_turn_step() {
  math::MobiusParams controls;
  Render::MobiusPlacement placement(controls);
  placement.advance();
  const auto spin = [](float angle) {
    return math::MobiusParams(cosf(0.5f * angle), sinf(0.5f * angle), 0, 0, 0,
                              0, cosf(0.5f * angle), -sinf(0.5f * angle));
  };
  const auto azimuth = [](const math::Vector &v) { return atan2f(v.z, v.x); };
  for (const float excess : {-0.02f, 0.02f}) {
    HS_CONTEXT(excess < 0.0f ? "under a half-turn" : "over a half-turn");
    const float angle = math::PI_F + excess;
    controls = math::MobiusParams();
    placement.reset();
    controls = spin(angle);
    placement.advance();
    const math::MobiusGenerator &step = placement.interval().step;
    HS_EXPECT_TRUE(std::isfinite(step.alpha.re) &&
                   std::isfinite(step.alpha.im));
    const math::Vector end = placement.at(1.0f).to_display(math::X_AXIS);
    HS_EXPECT_NEAR(azimuth(end),
                   azimuth(reference_mobius(math::X_AXIS, spin(angle))), 1e-5f);
    const float short_way = excess < 0.0f ? angle : angle - 2.0f * math::PI_F;
    const math::Vector middle = placement.at(0.5f).to_display(math::X_AXIS);
    HS_EXPECT_NEAR(azimuth(middle), 0.5f * short_way, 2e-4f);
  }
}

/** @brief Placement types offering advance().
 * @tparam P Placement type. */
template <typename P>
concept PlacementAdvances = requires(P &placement) { placement.advance(); };

/** @brief Placement types offering reset().
 * @tparam P Placement type. */
template <typename P>
concept PlacementResets = requires(P &placement) { placement.reset(); };

/** @brief A placement advances and resets components it owns, and offers
 *         neither on a component borrowed const from a pipeline stage. */
inline void test_placement_advances_only_owned_components() {
  constexpr int W = 32, H = 16;
  using Orient = Filter::World::Orient;
  using Mobius = Filter::World::Mobius;
  using Owned =
      Render::Placement<Render::OrientPlacement, Render::MobiusPlacement>;
  using Borrowed =
      Render::Placement<Render::OrientPlacement, const Render::MobiusPlacement>;
  static_assert(Owned::ADVANCEABLE && !Borrowed::ADVANCEABLE);
  static_assert(PlacementAdvances<Owned> && PlacementResets<Owned>);
  static_assert(!PlacementAdvances<Borrowed> && !PlacementResets<Borrowed>);
  static_assert(Render::Placement<const Render::OrientPlacement>::ADVANCEABLE);
  math::Orientation<> orientation;
  math::MobiusParams controls = PLACEMENT_STRETCH;
  Render::MobiusPlacement mobius(controls);
  Pipeline<W, H, Orient, Mobius> stages(orientation, mobius);
  static_assert(
      std::is_same_v<decltype(Render::leading_placement(stages)), Borrowed>);

  Render::OrientPlacement rotation(orientation);
  Render::Placement owned(rotation, mobius);
  owned.advance();
  HS_EXPECT_TRUE(mobius.active());
  const math::Vector p = math::Vector(0.3f, -0.5f, 0.8f).normalized();
  HS_EXPECT_VEC(Render::leading_placement(stages).at(0.0f).to_display(p),
                reference_mobius(p, PLACEMENT_STRETCH), 2e-6f);
  const math::MobiusParams moved =
      math::mobius_exp({{0.3f, 0.5f}, {0.2f, -0.1f}, {-0.15f, 0.25f}}, 0.4f);
  controls = moved;
  owned.advance();
  HS_EXPECT_VEC(Render::leading_placement(stages).at(1.0f).to_display(p),
                reference_mobius(p, moved), 4e-6f);
  HS_EXPECT_GT(math::distance_between(
                   Render::leading_placement(stages).at(0.0f).to_display(p),
                   reference_mobius(p, moved)),
               0.01f);
  owned.reset();
  HS_EXPECT_VEC(Render::leading_placement(stages).at(0.0f).to_display(p),
                reference_mobius(p, moved), 4e-6f);
}

/** @brief Whether a stage can bind as a single-valued placement. */
template <typename Stage>
concept BindablePlacement =
    requires(Stage &stage) { Render::bind_single_valued(stage); };

/** @brief A placement bound from a pipeline takes its contiguous leading
 *         rigid and Mobius stages, stopping at a mask, and a single stage
 *         binds alone. */
inline void test_placement_binding_takes_leading_stages() {
  constexpr int W = 32, H = 16;
  const math::Quaternion turn =
      math::make_rotation(math::Vector(0.1f, 0.9f, 0.4f).normalized(), 0.7f);
  math::Orientation<> orientation(turn);
  math::MobiusParams controls = PLACEMENT_STRETCH;
  Render::MobiusPlacement mobius(controls);
  mobius.advance();
  using Orient = Filter::World::Orient;
  using Mobius = Filter::World::Mobius;
  using Hole = Filter::World::Hole;
  using AA = Filter::Screen::AntiAlias<W, H>;
  static_assert(
      Render::leading_placement_count<Pipeline<W, H, Orient, Mobius, AA>> == 2);
  static_assert(
      Render::leading_placement_count<Pipeline<W, H, Orient, Hole, Mobius>> ==
      1);
  static_assert(
      Render::leading_placement_count<Pipeline<W, H, Hole, Orient, Mobius>> ==
      0);
  static_assert(Render::leading_placement_count<
                    Pipeline<W, H, Filter::World::Replicate<W>, Orient>> == 0);
  static_assert(Render::COPY_PRODUCING<Filter::World::Replicate<W>>);
  static_assert(Render::COPY_PRODUCING<Filter::World::OrientSlice>);
  static_assert(!Render::COPY_PRODUCING<Orient>);
  static_assert(BindablePlacement<Orient>);
  static_assert(!BindablePlacement<Filter::World::Replicate<W>>);
  static_assert(!BindablePlacement<Filter::World::OrientSlice>);
  Pipeline<W, H, Orient, Mobius, AA> both(orientation, mobius, AA());
  Pipeline<W, H, Orient, Hole, Mobius, AA> masked(
      orientation, Hole(math::Y_AXIS, 0.2f), mobius, AA());
  const math::Vector p = math::Vector(0.5f, 0.2f, -0.8f).normalized();
  const math::Vector want =
      reference_mobius(math::rotate(p, turn), PLACEMENT_STRETCH);
  HS_EXPECT_VEC(Render::leading_placement(both).at(1.0f).to_display(p), want,
                2e-6f);
  HS_EXPECT_VEC(Render::leading_placement(masked).at(1.0f).to_display(p),
                math::rotate(p, turn), 1e-6f);
  static_assert(std::is_same_v<
                std::remove_cvref_t<decltype(Render::placement_suffix(masked))>,
                Pipeline<W, H, Hole, Mobius, AA>>);
  HS_EXPECT_VEC(Render::bind_single_valued(both.head()).at(1.0f).to_display(p),
                math::rotate(p, turn), 1e-6f);
}

} // namespace hs_test::filter_tests
