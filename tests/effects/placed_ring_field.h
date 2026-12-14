/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file placed_ring_field.h
 * @brief Placed weave geometry, material and preset tests. */

#include <algorithm>
#include <array>
#include <cmath>
#include <span>
#include <vector>
#include "core/math/periodic.h"
#include "core/mesh/solids.h"
#include "effects/PlacedRingField.h"
#include "tests/composed_frame_fixture.h"
#include "tests/effects/fixture.h"

namespace hs_test::effects_tests {

/// Access to the weave's preset, geometry and shading internals.
struct PlacedRingFieldWhiteBox {
  /// Frame-end lengths accompany arc fractions even on moving edges.
  static void check_forward_registers() {
    reset_globals();
    const ScopedTemporalSampling sampling(true);
    PlacedRingField<96, 20> effect;
    effect.init();
    draw_pinned_frame(effect, 0);
    const auto length = [](size_t edge, float t) {
      return 0.45f + 0.25f * static_cast<float>(edge) + 0.3f * t;
    };
    const auto endpoints = [&](size_t edge, float t, math::Vector &a,
                               math::Vector &b) {
      const float arc = length(edge, t);
      a = math::X_AXIS;
      b = {cosf(arc), 0, sinf(arc)};
    };
    std::array<int, 2> interior{};
    const auto shader = [&](const math::Vector &source, Fragment &f, float t) {
      f.color = Color4(Pixel{}, 0.0f);
      HS_EXPECT_TRUE(f.v2 == 0.0f || f.v2 == 1.0f);
      if (f.v2 != 0.0f && f.v2 != 1.0f)
        return;
      const auto edge = static_cast<size_t>(f.v2);
      HS_EXPECT_NEAR(atan2f(source.z, source.x), f.v0 * length(edge, t), 1e-4f);
      HS_EXPECT_NEAR(f.v1, f.v0 * length(edge, 1.0f), 6e-5f);
      if (t < 0.9f && f.v0 > 0.1f && f.v0 < 0.9f)
        ++interior[edge];
    };
    Canvas canvas(effect);
    Plot::draw_edges_ahead<96, 20, true>(effect.filters, canvas, 2, endpoints,
                                         shader, Plot::PoseAhead(nullptr), true,
                                         false);
    for (int count : interior)
      HS_EXPECT_GT(count, 0);
  }

private:
  using FX = PlacedRingField<96, 20>;
  struct Piece {
    size_t loop = SIZE_MAX;
    bool reverse = false;
    float length = 0.0f;
    float prefix = 0.0f;

    Fragment resolve(Fragment f, float total) const {
      const float local = f.v0 == 1.0f ? length : hs::clamp(f.v1, 0.0f, length);
      const float s = prefix + (reverse ? length - local : local);
      f.v1 = s >= total ? 0.0f : s;
      f.v0 = f.v1 / total;
      f.v3 = static_cast<float>(loop);
      return f;
    }
  };

  struct Walk {
    std::vector<Piece> pieces;
    std::vector<float> totals;

    Walk(std::span<const Plot::Mesh::Edge> edges,
         std::span<const float> lengths, size_t per_loop)
        : pieces(edges.size()) {
      for (size_t start = 0; start < edges.size(); ++start) {
        if (pieces[start].loop != SIZE_MAX)
          continue;
        size_t edge = start;
        bool reverse = false;
        float total = 0.0f;
        size_t count = 0;
        do {
          HS_EXPECT_EQ(pieces[edge].loop, SIZE_MAX);
          if (pieces[edge].loop != SIZE_MAX)
            return;
          pieces[edge] = {totals.size(), reverse, lengths[edge], total};
          total += lengths[edge];
          ++count;
          const auto endpoint = [&](size_t i) {
            return reverse ? edges[i].u : edges[i].v;
          };
          size_t next = 0;
          while (next < edges.size() &&
                 (next == edge || endpoint(next) != endpoint(edge)))
            ++next;
          HS_EXPECT_LT(next, edges.size());
          if (next == edges.size())
            return;
          edge = next;
          reverse = !reverse;
        } while (edge != start);
        HS_EXPECT_FALSE(reverse);
        HS_EXPECT_EQ(count, per_loop);
        HS_EXPECT_NEAR(total, math::TWO_PI_F, 5e-4f);
        totals.push_back(total);
      }
    }

    Fragment resolve(const Fragment &f) const {
      const auto &piece = pieces[static_cast<size_t>(f.v2)];
      auto strand = piece.resolve(f, totals[piece.loop]);
      strand.v3 = identity(piece.loop);
      return strand;
    }

    float identity(size_t loop) const {
      return totals.size() > 1 ? static_cast<float>(loop) /
                                     static_cast<float>(totals.size() - 1)
                               : 0.0f;
    }
  };

  using Grid = FX::GridPipeline;
  struct Strands : Grid::StageAt<1>::SourcePolicy {
    static constexpr auto FRAGMENT_OUTPUT =
        Pullback::FragmentConvention::CLOSED_CURVE;
  };

  struct Frozen {
    using Binding = Grid::Binding;
    using FrameState = Binding::FrameState;
    static constexpr Pullback::Transfer::FragmentCoordinateParams
    params(const FrameState &) {
      return {.read = Pullback::Transfer::FragmentCoordinateParams::PROGRESS,
              .spacing =
                  Pullback::Transfer::FragmentCoordinateParams::EQUAL_LENGTH,
              .repeats = 3};
    }
  };

  using Phase = Pullback::Transfer::FragmentCoordinate<Frozen>;
  struct AddPhase : Phase {
    static float apply(float value, const Fragment &fragment,
                       const FrameState &frame, const Prepared &prepared) {
      return math::wrap_t(value +
                          Phase::apply(value, fragment, frame, prepared));
    }
  };
  using GridWithPhase =
      Pullback::Pipeline<Grid::Binding, Grid::StageAt<0>,
                         Pullback::Stage::Sample<Strands>,
                         Pullback::Stage::Transfer<AddPhase>, Grid::StageAt<2>>;

public:
  /// The two starts and the two ends at each crossing form separate strands.
  static void check_strand_walk() {
    using Solid = Solids::BaseMesh;
    reset_globals();
    const ScopedTemporalSampling sampling(false);
    FX effect;
    effect.init();
    struct Case {
      Solid solid;
      size_t loops;
      size_t per_loop;
    };
    for (const auto &[solid, loops, per_loop] :
         {Case{Solid::TETRAHEDRON, 3, 4}, Case{Solid::CUBE, 4, 6},
          Case{Solid::OCTAHEDRON, 4, 6}, Case{Solid::DODECAHEDRON, 6, 10},
          Case{Solid::ICOSAHEDRON, 6, 10}}) {
      HS_CONTEXT("solid", static_cast<int>(solid));
      effect.controls.solid = solid;
      effect.prepare_weave();
      const auto &edges = effect.weave_edges;
      const auto &lengths = effect.weave_arc_lengths;
      HS_EXPECT_EQ(edges.size(), loops * per_loop);
      const Walk walk({edges.data(), edges.size()},
                      {lengths.data(), lengths.size()}, per_loop);
      HS_EXPECT_EQ(walk.totals.size(), loops);
      std::vector<Plot::Mesh::Edge> shuffled(edges.begin(), edges.end());
      std::vector<float> arcs(lengths.begin(), lengths.end());
      std::reverse(shuffled.begin(), shuffled.end());
      std::reverse(arcs.begin(), arcs.end());
      const Walk reordered(shuffled, arcs, per_loop);
      HS_EXPECT_EQ(reordered.totals.size(), loops);
      if (walk.totals.size() != loops || reordered.totals.size() != loops)
        return;
      for (size_t i = 0; i < edges.size(); ++i) {
        const auto &piece = walk.pieces[i];
        const auto &other = reordered.pieces[edges.size() - i - 1];
        const float total = walk.totals[piece.loop];
        Fragment f;
        f.v2 = static_cast<float>(i);
        f.v0 = 0.375f;
        f.v1 = lengths[i] * f.v0;
        const auto strand = walk.resolve(f);
        auto reversed = piece;
        reversed.reverse = !piece.reverse;
        f.v0 = 1.0f - f.v0;
        f.v1 = lengths[i] - f.v1;
        const auto opposite = reversed.resolve(f, total);
        HS_EXPECT_NEAR(strand.v0, opposite.v0, 2e-7f);
        HS_EXPECT_NEAR(strand.v1, opposite.v1, 1e-6f);
        using Controls = Pullback::Transfer::FragmentCoordinateParams;
        const Controls bands{.read = Controls::PROGRESS,
                             .spacing = Controls::EQUAL_LENGTH,
                             .repeats = 6};
        const auto u = Pullback::Transfer::fragment_coordinate(strand, bands);
        const auto v = Pullback::Transfer::fragment_coordinate(opposite, bands);
        HS_EXPECT_NEAR(math::centered_remainder(u - v, 1.0f), 0.0f, 2e-6f);
        HS_EXPECT_NEAR(u, math::wrap_t(6 * strand.v0), 1e-6f);
        for (size_t j = 0; j < i; ++j) {
          HS_EXPECT_EQ(piece.loop == walk.pieces[j].loop,
                       other.loop ==
                           reordered.pieces[edges.size() - j - 1].loop);
          for (const bool end : {false, true}) {
            if (end ? edges[i].v != edges[j].v : edges[i].u != edges[j].u)
              continue;
            Fragment a, b;
            a.v2 = static_cast<float>(i);
            b.v2 = static_cast<float>(j);
            a.v0 = b.v0 = end ? 1.0f : 0.0f;
            a.v1 = end ? lengths[i] : 0.0f;
            b.v1 = end ? lengths[j] : 0.0f;
            const auto left = walk.resolve(a), right = walk.resolve(b);
            HS_EXPECT_EQ(left.v3, right.v3);
            HS_EXPECT_EQ(left.v0, right.v0);
            HS_EXPECT_EQ(left.v1, right.v1);
          }
        }
      }
    }
  }

  /// Frozen bands follow the source through the display-space hexagonal field.
  static void check_forward_material() {
    reset_globals();
    const ScopedTemporalSampling sampling(false);
    FX effect;
    effect.init();
    effect.setAnimationsPaused(false);
    draw_pinned_frame(effect, 0);
    const auto &edges = effect.weave_edges;
    const auto &lengths = effect.weave_arc_lengths;
    const Walk walk({edges.data(), edges.size()},
                    {lengths.data(), lengths.size()}, 6);
    HS_EXPECT_EQ(walk.totals.size(), 4u);
    if (walk.totals.size() != 4)
      return;
    const auto &ctx = ComposedFrameWhiteBox::current_frame(effect);
    const GridWithPhase::Frame frame(ctx);
    const Grid::Frame reference(ctx);
    const auto phase = Phase::prepare(ctx);
    auto lap = phase;
    lap.spacing = Pullback::Transfer::FragmentCoordinateParams::EQUAL_COUNT;
    const auto field = [&](const math::Vector &display) {
      const auto plane = Grid::StageAt<0>::run<Grid::Binding>(
          {display, 0.0f}, reference.ctx, std::get<0>(reference.prepared));
      return Grid::StageAt<1>::run<Grid::Binding>(
          plane, reference.ctx, std::get<1>(reference.prepared));
    };
    const FX::WeaveEndpoints endpoints{effect.weave_vertices, edges};
    std::vector<std::pair<float, float>> starts(edges.size());
    bool moved = false, affected = false;
    for (const int tick : {0, 8}) {
      if (tick)
        for (int step = 1; step <= tick; ++step)
          draw_pinned_frame(effect, step);
      const auto shader = [&](const math::Vector &display, Fragment &f, float) {
        const auto i = static_cast<size_t>(f.v2);
        const auto &piece = walk.pieces[i];
        const auto strand = walk.resolve(f);
        HS_EXPECT_EQ(strand.v2, f.v2);
        HS_EXPECT_EQ(strand.v3, walk.identity(piece.loop));
        HS_EXPECT_NEAR(f.v1, f.v0 * lengths[i], 1e-6f);
        HS_EXPECT_NEAR(strand.v1, strand.v0 * math::TWO_PI_F, 3e-4f);
        const float u = Phase::apply(0, strand, frame.ctx, phase);
        HS_EXPECT_EQ(u, Phase::apply(0, strand, frame.ctx, lap));
        auto expected = field(display);
        if (f.v0 == 0.0f) {
          if (!tick) {
            starts[i] = {expected.value, u};
          } else {
            HS_EXPECT_EQ(starts[i].second, u);
            moved |= std::abs(starts[i].first - expected.value) > 0.05f;
          }
        }
        const Color4 pigment = GridWithPhase::shade(display, frame, strand);
        expected.value = math::wrap_t(expected.value + u);
        const Color4 color =
            Pullback::finish_color_sample(Grid::StageAt<2>::run<Grid::Binding>(
                expected, reference.ctx, std::get<2>(reference.prepared)));
        HS_EXPECT_TRUE(pigment.color == color.color);
        HS_EXPECT_EQ(pigment.alpha, color.alpha);
        Fragment midpoint = f;
        midpoint.v0 = 0.5f;
        midpoint.v1 = 0.5f * lengths[i];
        const auto next =
            GridWithPhase::shade(display, frame, walk.resolve(midpoint));
        affected |= max_channel_gap(pigment.color, next.color) > 128;
        f.color = effect.shade_weave(pigment, f);
        const bool owns =
            f.v0 != 0 || effect.weave_start_owners[edges[i].u] == i;
        const float fade =
            Render::underpass_alpha(f.v0, effect.weave_fade_fractions[i]);
        HS_EXPECT_EQ(f.color.alpha, owns ? color.alpha * fade : 0.0f);
      };
      const auto pixels = draw_captured<96, 20>(effect, [&](Canvas &canvas) {
        Plot::draw_edges_ahead<96, 20, true>(
            effect.filters, canvas, edges.size(), endpoints, shader,
            Plot::PoseAhead(nullptr), false, false);
      });
      HS_EXPECT_GT(frame_energy(pixels), uint64_t{0});
    }
    HS_EXPECT_TRUE(moved);
    HS_EXPECT_TRUE(affected);
  }

  /// Checks the cube weave's medial crossings and edge midpoints.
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

  /// Checks that crossing envelopes fade each underpass.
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
    const float fade_degrees = required_param_value(effect, "Weave Fade (deg)");
    const float cube_medial_arc = acosf(0.5f) * (180.0f / math::PI_F);
    fragment.v0 = 1.0f - 0.5f * fade_degrees / cube_medial_arc;
    const auto faded = effect.shade_weave(material, fragment);
    HS_EXPECT_NEAR(faded.alpha, 0.475f, 5e-5f);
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

  /// Checks angular underpass width and shared crossing limits.
  static void check_angular_fade_width() {
    reset_globals();
    const ScopedTemporalSampling sampling(false);
    using FX = PlacedRingField<96, 20>;
    FX effect;
    effect.init();

    constexpr Pixel pigment{1200, 24000, 38000};
    const Color4 material(pigment, 0.95f);
    HS_EXPECT_EQ(effect.updateParameter("Weave Fade (deg)", 6.0f),
                 ParamSetResult::APPLIED);
#if !HS_ENABLE_PARAM_GUI_BRIDGE
    draw_pinned_frame(effect, 0);
#endif
    Fragment fragment;
    fragment.v0 = 0.95f;
    HS_EXPECT_NEAR(effect.shade_weave(material, fragment).alpha, 0.475f, 5e-5f);
    fragment.v0 = 0.875f;
    HS_EXPECT_NEAR(effect.shade_weave(material, fragment).alpha, 0.95f, 1e-6f);

    constexpr auto dense = Solids::BaseMesh::PENTAGONAL_HEXECONTAHEDRON;
    HS_EXPECT_EQ(effect.updateParameter("Base Mesh", static_cast<float>(dense)),
                 ParamSetResult::APPLIED);
    draw_pinned_frame(effect, 1);
    HS_EXPECT_EQ(effect.prepared_solid, dense);

    const auto &vertices = effect.weave_vertices;
    const auto &edges = effect.weave_edges;
    HS_EXPECT_LE(vertices.size(), Solids::MAX_SOLID_EDGES);
    HS_EXPECT_LE(edges.size(), Solids::MAX_SOLID_FACE_SLOTS);
    if (vertices.size() > Solids::MAX_SOLID_EDGES ||
        edges.size() > Solids::MAX_SOLID_FACE_SLOTS)
      return;
    std::array<float, Solids::MAX_SOLID_FACE_SLOTS> arc_degrees{};
    for (size_t i = 0; i < edges.size(); ++i) {
      const auto &start = vertices[edges[i].u];
      const auto &end = vertices[edges[i].v];
      arc_degrees[i] = std::atan2(math::cross(start, end).magnitude(),
                                  math::dot(start, end)) *
                       (180.0f / math::PI_F);
    }

    bool has_unclamped_fade = false;
    bool has_shorter_partner = false;
    for (const int requested : {6, 45}) {
      HS_CONTEXT("fade degrees", requested);
      const float width = static_cast<float>(requested);
      HS_EXPECT_EQ(effect.updateParameter("Weave Fade (deg)", width),
                   ParamSetResult::APPLIED);
#if !HS_ENABLE_PARAM_GUI_BRIDGE
      draw_pinned_frame(effect, requested);
#endif
      HS_EXPECT_EQ(effect.prepared_solid, dense);
      std::array<float, Solids::MAX_SOLID_EDGES> fade_degrees;
      fade_degrees.fill(width);
      for (size_t i = 0; i < edges.size(); ++i)
        fade_degrees[edges[i].v] =
            std::min(fade_degrees[edges[i].v], arc_degrees[i]);
      for (size_t i = 0; i < edges.size(); ++i) {
        HS_CONTEXT("arc", i);
        const float fade = fade_degrees[edges[i].v];
        has_unclamped_fade |= requested == 6 && fade == width;
        has_shorter_partner |= fade < std::min(width, arc_degrees[i]) - 0.01f;
        fragment.v0 = 1.0f - fade / (2.0f * arc_degrees[i]);
        fragment.v2 = static_cast<float>(i);
        const auto shaded = effect.shade_weave(material, fragment);
        HS_EXPECT_NEAR(shaded.alpha, 0.475f, 7e-4f);
      }
    }
    HS_EXPECT_TRUE(has_unclamped_fade);
    HS_EXPECT_TRUE(has_shorter_partner);
  }

  /// Checks topology and visibility for the selectable solids.
  static void check_registry_solids() {
    constexpr int W = 96, H = 20;
    reset_globals();
    const ScopedTemporalSampling sampling(false);
    PlacedRingField<W, H> effect;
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

    effect.profile_select_preset(0);
    draw_pinned_frame(effect, static_cast<int>(Solids::BASE_MESH_COUNT));
    HS_EXPECT_EQ(effect.prepared_solid,
                 Solids::BaseMesh::PENTAGONAL_HEXECONTAHEDRON);
    HS_EXPECT_GT((count_lit_region<W, H>(effect)), size_t{0});

    HS_EXPECT_EQ(effect.updateParameter(
                     "Base Mesh", static_cast<float>(Solids::BaseMesh::CUBE)),
                 ParamSetResult::APPLIED);
    draw_pinned_frame(effect, static_cast<int>(Solids::BASE_MESH_COUNT) + 1);
    HS_EXPECT_EQ(effect.prepared_solid, Solids::BaseMesh::CUBE);
    HS_EXPECT_EQ(effect.weave_edges.size(), size_t{24});
    HS_EXPECT_GT((count_lit_region<W, H>(effect)), size_t{0});
  }

  /** @brief Compares each medial face winding against its source face.
   * @param effect Prepared weave.
   * @param index Source solid's registry index. */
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

/// The weave moves through a stationary display-space material.
inline void test_placed_ring_field_static_material() {
  constexpr int W = 96, H = 20;
  using FX = PlacedRingField<W, H>;
  const std::array directions{
      math::Vector{0.36f, 0.58f, 0.73f}.normalized(),
      math::Vector{-0.61f, -0.12f, 0.68f}.normalized(),
      math::Vector{0.18f, -0.79f, 0.58f}.normalized(),
  };
  for (const bool temporal : {false, true}) {
    HS_CONTEXT("temporal", temporal);
    reset_globals();
    const ScopedTemporalSampling sampling(temporal);
    FX effect;
    effect.init();
    effect.setAnimationsPaused(false);
    const auto material_at_probes = [&] {
      const FX::GridPipeline::Frame frame(
          ComposedFrameWhiteBox::current_frame(effect));
      std::array<Color4, 3> samples;
      for (size_t i = 0; i < directions.size(); ++i)
        samples[i] = FX::GridPipeline::shade(directions[i], frame);
      return samples;
    };

    draw_pinned_frame(effect, 0);
    HS_EXPECT_GT((count_lit_region<W, H>(effect)), size_t{0});
    const auto initial_hash = frame_hash<W, H>(effect);
    const auto initial_material = material_at_probes();
    for (int tick = 1; tick <= 8; ++tick) {
      HS_CONTEXT("frame", tick);
      draw_pinned_frame(effect, tick);
      const auto samples = material_at_probes();
      for (size_t i = 0; i < samples.size(); ++i) {
        HS_CONTEXT("direction", i);
        HS_EXPECT_TRUE(samples[i].color == initial_material[i].color);
        HS_EXPECT_EQ(samples[i].alpha, initial_material[i].alpha);
      }
    }
    HS_EXPECT_NE((frame_hash<W, H>(effect)), initial_hash);
  }
}

/// Zero material opacity suppresses all weave pixels.
inline void test_placed_ring_field_material_opacity() {
  constexpr int W = 96, H = 20;
  reset_globals();
  const ScopedTemporalSampling sampling(false);
  PlacedRingField<W, H> effect;
  effect.init();
  effect.profile_select_preset(0);
  draw_pinned_frame(effect, 0);
  HS_EXPECT_GT((count_lit_region<W, H>(effect)), size_t{0});
  HS_EXPECT_EQ(effect.updateParameter("Opacity at Value 0", 0.0f),
               ParamSetResult::APPLIED);
  HS_EXPECT_EQ(effect.updateParameter("Opacity at Value 1", 0.0f),
               ParamSetResult::APPLIED);
  draw_pinned_frame(effect, 1);
  HS_EXPECT_EQ((count_lit_region<W, H>(effect)), size_t{0});
}

/// The physical-size weave fits its arenas and lights pixels.
inline void test_placed_ring_field_full_size() {
  constexpr int W = DEFAULT_W, H = DEFAULT_H;
  for (const bool temporal : {false, true}) {
    HS_CONTEXT("temporal", temporal);
    reset_globals();
    const ScopedTemporalSampling sampling(temporal);
    PlacedRingField<W, H> effect;
    effect.init();
    for (int tick = 0; tick < 2; ++tick) {
      HS_CONTEXT("frame", tick);
      draw_pinned_frame(effect, tick);
      const size_t lit = count_lit_region<W, H>(effect);
      HS_EXPECT_GT(lit, size_t{W / 4});
      HS_EXPECT_LT(lit, size_t{W * H / 4});
    }
  }
}

/// The periodic material joins across the longitude seam.
inline void test_placed_ring_field_material_wraps() {
  constexpr int W = 96, H = 20;
  using FX = PlacedRingField<W, H>;
  constexpr float WHOLE_PERIODS = 42.0f;
  const auto render = [](float periods) {
    reset_globals();
    FX effect;
    effect.init();
    HS_EXPECT_EQ(effect.updateParameter("Cell Scale", periods / math::TWO_PI_F),
                 ParamSetResult::APPLIED);
    draw_pinned_frame(effect, 0);
    std::vector<Pixel> pixels;
    capture_frame<W, H>(effect, pixels);

    const auto &ctx = ComposedFrameWhiteBox::current_frame(effect);
    const auto &source = ctx.params.template get<"source">();
    HS_EXPECT_NEAR(source.cell_scale * math::TWO_PI_F, periods, 1e-5f);
    const FX::GridPipeline::Frame raw_frame(ctx);
    unsigned gaps = 0;
    for (int i = -6; i <= 6; ++i) {
      const float y = 0.12f * static_cast<float>(i);
      const float x = -sqrtf(1.0f - y * y);
      const auto left =
          FX::GridPipeline::shade(math::Vector{x, y, -1e-6f}, raw_frame);
      const auto right =
          FX::GridPipeline::shade(math::Vector{x, y, 1e-6f}, raw_frame);
      gaps += std::abs(left.alpha - right.alpha) > 1e-6f ||
              max_channel_gap(left.color, right.color) > 64;
    }
    return std::pair{std::move(pixels), gaps};
  };
  const auto [whole_frame, whole_gaps] = render(WHOLE_PERIODS);
  const auto next_frame = render(WHOLE_PERIODS + 1.0f).first;
  HS_EXPECT_EQ(whole_gaps, 0u);
  HS_EXPECT_GT(frame_energy(whole_frame), uint64_t{0});
  HS_EXPECT_TRUE(render(WHOLE_PERIODS + 0.4f).first == whole_frame);
  HS_EXPECT_TRUE(render(WHOLE_PERIODS + 0.6f).first == next_frame);
  HS_EXPECT_TRUE(next_frame != whole_frame);
}

/// The catalog preset renders colored strands at simulator resolution.
inline void test_placed_ring_field_material_renders() {
  constexpr int W = 96, H = 20;
  using FX = PlacedRingField<W, H>;
  reset_globals();
  const ScopedTemporalSampling sampling(true);
  FX effect;
  effect.init();
  draw_pinned_frame(effect, 0);

  int colored = 0;
  for (int y = 0; y < H; ++y) {
    for (int x = 0; x < W; ++x) {
      const Pixel p = effect.get_pixel(x, y);
      const auto [lo, hi] = std::minmax({p.r, p.g, p.b});
      colored += hi - lo > 512;
    }
  }
  HS_EXPECT_GT(colored, 10);
  HS_EXPECT_LT((count_lit_region<W, H>(effect)), size_t{W * H / 2});
}

} // namespace hs_test::effects_tests
