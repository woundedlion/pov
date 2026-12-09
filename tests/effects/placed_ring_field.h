/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file placed_ring_field.h
 * @brief Placed weave geometry, material and preset tests. */

#include <algorithm>
#include <array>
#include "core/mesh/solids.h"
#include "effects/PlacedRingField.h"
#include "tests/composed_frame_fixture.h"
#include "tests/effects/fixture.h"

namespace hs_test::effects_tests {

template <int W, int H>
int placed_weave_lit_pixels(const PlacedRingField<W, H> &effect) {
  int lit = 0;
  for (int y = 0; y < H; ++y)
    for (int x = 0; x < W; ++x)
      lit += !is_black(effect.get_pixel(x, y));
  return lit;
}

struct PlacedRingFieldWhiteBox {
  template <int W, int H> static bool advance(PlacedRingField<W, H> &effect) {
    return effect.advance_preset();
  }

  template <int W, int H>
  static size_t displayed_preset(const PlacedRingField<W, H> &effect) {
    return effect.displayed_preset_index();
  }

  static void check_pulse_opacity() {
    using FX = PlacedRingField<96, 20>;
    constexpr Pixel pigment{1200, 24000, 38000};
    const auto shade = [&](float alpha) {
      return FX::shape_pulse(Color4(pigment, alpha), Fragment{});
    };
    HS_EXPECT_EQ(shade(0.1f).alpha, 0.0f);
    HS_EXPECT_GT(shade(0.4f).alpha, 0.05f);
    HS_EXPECT_LT(shade(0.4f).alpha, 0.25f);
    HS_EXPECT_NEAR(shade(0.95f).alpha, 0.95f, 1e-6f);
    HS_EXPECT_EQ(shade(0.95f).color.b, pigment.b);
  }

  static void check_medial_crossings() {
    reset_globals();
    const ScopedTemporalSampling sampling(false);
    PlacedRingField<96, 20> effect;
    effect.init();
    draw_pinned_frame(effect, 0);

    constexpr float half_diagonal = 0.7071067811865475f;
    constexpr std::array<math::Vector, 12> crossings{{
        {0, half_diagonal, half_diagonal},
        {0, half_diagonal, -half_diagonal},
        {0, -half_diagonal, half_diagonal},
        {0, -half_diagonal, -half_diagonal},
        {half_diagonal, 0, half_diagonal},
        {half_diagonal, 0, -half_diagonal},
        {-half_diagonal, 0, half_diagonal},
        {-half_diagonal, 0, -half_diagonal},
        {half_diagonal, half_diagonal, 0},
        {half_diagonal, -half_diagonal, 0},
        {-half_diagonal, half_diagonal, 0},
        {-half_diagonal, -half_diagonal, 0},
    }};
    HS_EXPECT_EQ(effect.prepared_solid, Solids::BaseMesh::CUBE);
    HS_EXPECT_EQ(effect.weave_vertices.size(), crossings.size());
    HS_EXPECT_EQ(effect.weave_edges.size(), size_t{24});
    for (const math::Vector &crossing : crossings) {
      const auto coincident = [&](const math::Vector &p) {
        return (p - crossing).magnitude() < 1e-5f;
      };
      HS_EXPECT_EQ(std::count_if(effect.weave_vertices.begin(),
                                 effect.weave_vertices.end(), coincident),
                   1);
    }
    for (const auto &edge : effect.weave_edges) {
      HS_EXPECT_LT(edge.u, effect.weave_vertices.size());
      HS_EXPECT_LT(edge.v, effect.weave_vertices.size());
      if (edge.u >= effect.weave_vertices.size() ||
          edge.v >= effect.weave_vertices.size())
        return;
      HS_EXPECT_NEAR(math::dot(effect.weave_vertices[edge.u],
                               effect.weave_vertices[edge.v]),
                     0.5f, 1e-6f);
    }
  }

  static void check_underpass_shading() {
    reset_globals();
    const ScopedTemporalSampling sampling(false);
    PlacedRingField<96, 20> effect;
    effect.init();
    draw_pinned_frame(effect, 0);

    constexpr Pixel pigment{1200, 24000, 38000};
    const Color4 material(pigment, 0.95f);
    Fragment fragment;
    fragment.v0 = 0.5f;
    HS_EXPECT_NEAR(effect.shade_weave(material, fragment).alpha, 0.95f, 1e-6f);
    fragment.v0 = 0.91f;
    const auto faded = effect.shade_weave(material, fragment);
    HS_EXPECT_NEAR(faded.alpha, 0.475f, 1e-5f);
    HS_EXPECT_EQ(faded.color.b, pigment.b);
    fragment.v0 = 1.0f;
    HS_EXPECT_EQ(effect.shade_weave(material, fragment).alpha, 0.0f);

    fragment.v0 = 0.0f;
    HS_EXPECT_EQ(effect.weave_start_owners.size(),
                 effect.weave_vertices.size());
    if (effect.weave_start_owners.size() != effect.weave_vertices.size())
      return;
    for (size_t i = 0; i < effect.weave_edges.size(); ++i) {
      const size_t start = effect.weave_edges[i].u;
      HS_EXPECT_LT(start, effect.weave_start_owners.size());
      if (start >= effect.weave_start_owners.size())
        return;
      fragment.v2 = static_cast<float>(i);
      const auto crossing = effect.shade_weave(material, fragment);
      HS_EXPECT_NEAR(crossing.alpha,
                     i == effect.weave_start_owners[start] ? 0.95f : 0.0f,
                     1e-6f);
    }
  }

  static void check_registry_solids() {
    reset_globals();
    const ScopedTemporalSampling sampling(false);
    PlacedRingField<96, 20> effect;
    effect.init();

    HS_REQUIRED_PARAM(base_mesh, effect, "Base Mesh");
    HS_EXPECT_EQ(base_mesh->option_count,
                 static_cast<int>(Solids::BASE_MESH_COUNT));

    for (size_t index = 0; index < Solids::BASE_MESH_COUNT; ++index) {
      HS_CONTEXT(Solids::BASE_MESH_OPTIONS[index]);
      HS_EXPECT_EQ(
          effect.updateParameter("Base Mesh", static_cast<float>(index)),
          ParamSetResult::APPLIED);
#if HS_ENABLE_PARAM_GUI_BRIDGE
      HS_EXPECT_EQ(effect.prepared_solid, static_cast<Solids::BaseMesh>(index));
#endif
      draw_pinned_frame(effect, static_cast<int>(index));
      HS_EXPECT_EQ(effect.prepared_solid, static_cast<Solids::BaseMesh>(index));
      expect_face_winding(effect, index);
    }

    effect.profile_select_preset(2);
    draw_pinned_frame(effect, static_cast<int>(Solids::BASE_MESH_COUNT));
    HS_EXPECT_EQ(effect.prepared_solid,
                 Solids::BaseMesh::PENTAGONAL_HEXECONTAHEDRON);
    HS_EXPECT_GT(placed_weave_lit_pixels(effect), 0);

    HS_EXPECT_EQ(effect.updateParameter(
                     "Base Mesh", static_cast<float>(Solids::BaseMesh::CUBE)),
                 ParamSetResult::APPLIED);
    draw_pinned_frame(effect, static_cast<int>(Solids::BASE_MESH_COUNT) + 1);
    HS_EXPECT_EQ(effect.prepared_solid, Solids::BaseMesh::CUBE);
    HS_EXPECT_EQ(effect.weave_edges.size(), size_t{24});
    HS_EXPECT_GT(placed_weave_lit_pixels(effect), 0);
  }

  static void expect_face_winding(const PlacedRingField<96, 20> &effect,
                                  size_t index) {
    ScratchScope scope_a(scratch_arena_a);
    ScratchScope scope_b(scratch_arena_b);
    const auto source =
        Solids::get_entry(index).generate(scratch_arena_a, scratch_arena_b);

    const auto &vertices = effect.weave_vertices;
    const auto &edges = effect.weave_edges;
    const auto &owners = effect.weave_start_owners;
    HS_EXPECT_EQ(vertices.size(), source.faces.size() / 2);
    HS_EXPECT_EQ(edges.size(), source.faces.size());
    HS_EXPECT_EQ(owners.size(), vertices.size());
    if (vertices.size() != source.faces.size() / 2 ||
        edges.size() != source.faces.size() || owners.size() != vertices.size())
      return;

    std::array<int, Solids::MAX_SOLID_EDGES> incoming{};
    std::array<int, Solids::MAX_SOLID_EDGES> outgoing{};
    HS_EXPECT_LE(vertices.size(), incoming.size());
    if (vertices.size() > incoming.size())
      return;
    for (const auto &edge : edges) {
      HS_EXPECT_LT(edge.u, vertices.size());
      HS_EXPECT_LT(edge.v, vertices.size());
      if (edge.u >= vertices.size() || edge.v >= vertices.size())
        return;
      ++outgoing[edge.u];
      ++incoming[edge.v];
    }
    for (size_t i = 0; i < vertices.size(); ++i) {
      HS_EXPECT_EQ(incoming[i], 2);
      HS_EXPECT_EQ(outgoing[i], 2);
      HS_EXPECT_LT(owners[i], edges.size());
      if (owners[i] < edges.size())
        HS_EXPECT_EQ(edges[owners[i]].u, i);
    }

    const auto midpoint_index = [&](size_t a, size_t b) {
      const auto direction =
          (source.vertices[a] + source.vertices[b]).normalized();
      const auto closest = std::max_element(
          vertices.begin(), vertices.end(), [&](const auto &u, const auto &v) {
            return math::dot(u, direction) < math::dot(v, direction);
          });
      HS_EXPECT_LT((*closest - direction).magnitude(), 1e-5f);
      return static_cast<size_t>(closest - vertices.begin());
    };
    size_t offset = 0;
    for (const size_t count : source.face_counts) {
      size_t from = midpoint_index(source.faces[offset + count - 1],
                                   source.faces[offset]);
      for (size_t i = 0; i < count; ++i) {
        const size_t to = midpoint_index(
            source.faces[offset + i], source.faces[offset + (i + 1) % count]);
        const auto follows = [&](const auto &edge) {
          return edge.u == from && edge.v == to;
        };
        HS_EXPECT_EQ(std::count_if(edges.begin(), edges.end(), follows), 1);
        from = to;
      }
      offset += count;
    }
  }
};

inline void test_placed_ring_field_fade() {
  constexpr int W = 96, H = 20;
  reset_globals();
  const ScopedTemporalSampling sampling(true);
  PlacedRingField<W, H> effect;
  effect.init();
  effect.profile_select_preset(1);
  draw_pinned_frame(effect, 0);
  effect.setAnimationsPaused(false);
  HS_EXPECT_TRUE(PlacedRingFieldWhiteBox::advance(effect));
  for (int tick = 1; tick <= 121; ++tick) {
    draw_pinned_frame(effect, tick);
    HS_CONTEXT("fade frame", tick);
    HS_EXPECT_EQ(PlacedRingFieldWhiteBox::displayed_preset(effect),
                 tick < 120 ? 1u : 2u);
    if (tick >= 119)
      HS_EXPECT_EQ(placed_weave_lit_pixels(effect) == 0, tick == 120);
  }
}

inline void test_placed_ring_field_material_opacity() {
  reset_globals();
  const ScopedTemporalSampling sampling(false);
  PlacedRingField<96, 20> effect;
  effect.init();
  effect.profile_select_preset(0);
  draw_pinned_frame(effect, 0);
  HS_EXPECT_GT(placed_weave_lit_pixels(effect), 0);
  HS_EXPECT_EQ(effect.updateParameter("Opacity at Value 0", 0.0f),
               ParamSetResult::APPLIED);
  HS_EXPECT_EQ(effect.updateParameter("Opacity at Value 1", 0.0f),
               ParamSetResult::APPLIED);
  draw_pinned_frame(effect, 1);
  HS_EXPECT_EQ(placed_weave_lit_pixels(effect), 0);
}

inline void test_placed_ring_field_full_size() {
  constexpr int W = DEFAULT_W, H = DEFAULT_H;
  for (const bool temporal : {false, true}) {
    HS_CONTEXT("temporal", temporal);
    reset_globals();
    const ScopedTemporalSampling sampling(temporal);
    PlacedRingField<W, H> effect;
    effect.init();
    for (const size_t preset : {size_t{0}, size_t{1}}) {
      HS_CONTEXT("preset", preset);
      effect.profile_select_preset(preset);
      const auto before = effect.preparation_counts();
      draw_pinned_frame(effect, static_cast<int>(preset));
      const auto after = effect.preparation_counts();
      HS_EXPECT_GT(after.plot, before.plot);
      if (!temporal)
        HS_EXPECT_EQ(after.plot - before.plot, 1u);
      HS_EXPECT_EQ(after.field, before.field);
      HS_EXPECT_EQ(after.scan, before.scan);
      const int lit = placed_weave_lit_pixels(effect);
      HS_EXPECT_GT(lit, W / 4);
      HS_EXPECT_LT(lit, W * H / 4);
    }
  }
}

inline void test_placed_ring_field_presets_render() {
  constexpr int W = 96, H = 20;
  using FX = PlacedRingField<W, H>;
  for (size_t preset = 0; preset < FX::PRESET_IDS.size(); ++preset) {
    HS_CONTEXT("preset", preset);
    reset_globals();
    const ScopedTemporalSampling sampling(true);
    FX effect;
    effect.init();
    effect.profile_select_preset(preset);
    draw_pinned_frame(effect, 0);
    int colored = 0;
    for (int y = 0; y < H; ++y)
      for (int x = 0; x < W; ++x) {
        const Pixel p = effect.get_pixel(x, y);
        const auto [lo, hi] = std::minmax({p.r, p.g, p.b});
        colored += hi - lo > 512;
      }
    HS_EXPECT_GT(colored, 10);
    HS_EXPECT_LT(placed_weave_lit_pixels(effect), W * H / 2);
  }
}

} // namespace hs_test::effects_tests
