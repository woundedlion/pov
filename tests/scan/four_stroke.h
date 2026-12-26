/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file four_stroke.h
 * @brief Forward boundary-register and material conformance tests. */

#include "tests/scan/context.h"
#include "tests/scan/circle_point.h"
#include "tests/scan/pullback.h"

namespace hs_test::scan_tests {

/** @brief Checks whether an arrow can bind to the tangent-direction adapter.
 * @tparam Arrow Candidate callable type, including its reference qualification.
 */
template <typename Arrow>
concept BindableFourStrokeArrow = requires(Arrow &&arrow) {
  Scan::four_stroke_tangent_direction<96, 20>(std::forward<Arrow>(arrow));
};
/** @brief Test callable returning the constant world-space X direction. */
using FourStrokeTestArrow =
    decltype([](const math::Vector &, uint64_t) { return math::X_AXIS; });
static_assert(BindableFourStrokeArrow<FourStrokeTestArrow &>);
static_assert(!BindableFourStrokeArrow<FourStrokeTestArrow>);

/** @brief Physical arrows follow the calibrated view's tangent directions and scale. */
inline void test_four_stroke_tangent_direction() {
  constexpr int W = 96, H = 20;
  const auto view = [](float x, float y) {
    return math::Vector(math::Spherical(
        x * math::TWO_PI_F / W, math::DisplayGeometry<H>::row_to_phi(y)));
  };
  constexpr float STEP = 0.125f;
  for (int x : {0, 37, 83}) {
    for (int y : {3, 10, 16}) {
      HS_CONTEXT("pixel", x, y);
      const auto east = view(x + STEP, y) - view(x - STEP, y);
      const auto south = view(x, y + STEP) - view(x, y - STEP);
      const auto alignment = [&](math::Vector direction,
                                 FourStroke::Direction n) {
        const auto arrow = [&](const math::Vector &, uint64_t) {
          return direction;
        };
        return Scan::four_stroke_tangent_direction<W, H>(arrow)(x, y, 0, n);
      };
      HS_EXPECT_NEAR(alignment(east, {1, 0}), 1.f, 0.001f);
      HS_EXPECT_NEAR(alignment(-east, {1, 0}), -1.f, 0.001f);
      HS_EXPECT_NEAR(alignment(south, {0, 1}), 1.f, 0.001f);
      HS_EXPECT_NEAR(alignment(-south, {0, 1}), -1.f, 0.001f);
      HS_EXPECT_NEAR(alignment(east, {0, 1}), 0.f, 0.001f);
      HS_EXPECT_NEAR(alignment(south, {1, 0}), 0.f, 0.001f);
      const float scale = std::hypot(east.length(), south.length());
      HS_EXPECT_NEAR(alignment(south, {1, 1}), east.length() / scale, 0.001f);
    }
  }
}

/** @brief Line and star scans expose signed contour data after the base shader. */
inline void test_four_stroke_fragment_registers() {
  constexpr int W = 96, H = 20;
  const math::Basis basis = math::make_basis(math::Quaternion{}, math::X_AXIS);
  for (bool line : {false, true}) {
    int base_calls = 0, edge_calls = 0;
    bool leading = false, trailing = false, interior = false,
         registers_valid = true;
    bool north = false, south = false;
    const auto base = [&](const math::Vector &, Fragment &f) {
      ++base_calls;
      f.v0 = 0.375f;
      f.age = 0.25f;
      f.color = Color4(Pixel(0, 65535, 0), 0.5f);
    };
    const auto inspect = [&](const math::Vector &p, Fragment &f) {
      ++edge_calls;
      registers_valid &= f.v0 == 0.375f && f.v1 <= 0 && f.v2 == 1 &&
                         std::abs(f.v3) <= 1.0001f && f.age == 0.25f &&
                         f.color.alpha == 0.5f && f.color.color.g == 65535;
      if (f.v1 <= -1)
        interior = true;
      else {
        leading |= f.v3 > 0.25f;
        trailing |= f.v3 < -0.25f;
      }
      if (line && f.v1 > -0.8f && p.x < -0.93f) {
        if (p.y > 0.15f) {
          north = true;
          registers_valid &= f.v3 < -0.8f;
        }
        if (p.y < -0.15f) {
          south = true;
          registers_valid &= f.v3 > 0.8f;
        }
      }
      f.color.color = Pixel(65535, 0, 0);
    };
    hs_test::StubEffect fx(W, H);
    {
      Canvas canvas(fx);
      Pipeline<W, H> filters;

      Scan::FourStrokeMaterial material{
          {.heading = line ? 90.f : 37.f}, base, inspect};
      if (line) {
        Fragment a, b;
        a.pos =
            math::Vector(math::Spherical(0.75f * math::PI_F, math::PI_F / 2));
        b.pos =
            math::Vector(math::Spherical(1.25f * math::PI_F, math::PI_F / 2));
        Scan::Line::draw<W, H>(filters, canvas, a, b, 0.36f, material);
      } else {
        Scan::Star::draw<W, H>(filters, canvas, Render::Star(basis, 0.46f, 5),
                               material);
      }
    }
    fx.advance_display();
    HS_EXPECT_TRUE(base_calls > 0 && edge_calls == base_calls);
    HS_EXPECT_TRUE(registers_valid);
    HS_EXPECT_TRUE(!line || (north && south));
    HS_EXPECT_TRUE(leading && trailing && interior);
    uint16_t peak = 0;
    for (int y = 0; y < H; ++y)
      for (int x = 0; x < W; ++x) {
        const auto c = fx.get_pixel(x, y);
        peak = std::max(peak, c.r);
        HS_EXPECT_EQ(c.g, 0);
      }
    HS_EXPECT_NEAR(float(peak), 32768.f, 2.f);
  }
}

/** @brief A geodesic's end cap keeps its endpoint material across the angle seam. */
inline void test_four_stroke_line_cap_material_across_seam() {
  constexpr int W = 96, H = 48;
  constexpr float DEG = math::PI_F / 180.0f;
  StubEffect effect(W, H);
  Canvas canvas(effect);
  Pipeline<W, H> pipeline;
  Fragment start, end;
  start.pos = math::X_AXIS;
  end.pos = {cosf(175.0f * DEG), 0.0f, sinf(175.0f * DEG)};
  start.color = Color4(Pixel(65535, 0, 0), 1.0f);
  end.color = Color4(Pixel(0, 0, 65535), 1.0f);
  int sampled = 0;
  const auto base = [&](const math::Vector &p, Fragment &f) {
    if (p.x < -0.98f && p.z < -0.06f && fabsf(p.y) < 0.1f) {
      ++sampled;
      HS_EXPECT_EQ(f.v0, 1.0f);
      HS_EXPECT_EQ(f.color.color.b, 65535);
    }
  };
  Scan::Line::draw<W, H>(pipeline, canvas, start, end, 15.0f * DEG,
                         Scan::FourStrokeMaterial{{.strength = 0.0f}, base});
  HS_EXPECT_GT(sampled, 0);
}

/** @brief Progress rises continuously from start to end along both halves of an
 *         antipodal line. */
inline void test_four_stroke_antipodal_line_progress() {
  constexpr int W = 96, H = 48;
  constexpr float RADIUS = 0.1f;
  StubEffect effect(W, H);
  Canvas canvas(effect);
  Pipeline<W, H> pipeline;
  Fragment start, end;
  start.pos = math::X_AXIS;
  end.pos = -math::X_AXIS;
  const SDF::Line line(start.pos, end.pos, RADIUS);
  std::array<std::vector<std::pair<float, float>>, 2> halves;
  bool arc_matches = true;
  const auto base = [&](const math::Vector &p, Fragment &f) {
    const float side = math::dot(p, line.edge_a);
    halves[side < 0.0f].emplace_back(
        std::atan2(fabsf(side), math::dot(p, start.pos)), f.v0);
    arc_matches &= fabsf(f.v1 - f.v0 * math::PI_F) < 1.0e-5f;
  };
  Scan::Line::draw<W, H>(pipeline, canvas, start, end, RADIUS,
                         Scan::FourStrokeMaterial{{.strength = 0.0f}, base});
  HS_EXPECT_TRUE(arc_matches);
  for (auto &half : halves) {
    HS_CONTEXT("half", static_cast<int>(&half - halves.data()));
    std::sort(half.begin(), half.end());
    HS_EXPECT_GT(half.size(), size_t{W / 2});
    float previous = 0.0f, greatest_step = 0.0f;
    bool rising = true;
    for (const auto &[angle, progress] : half) {
      rising &= progress >= previous;
      greatest_step = fmaxf(greatest_step, progress - previous);
      previous = progress;
    }
    HS_EXPECT_TRUE(rising);
    HS_EXPECT_LT(greatest_step, 0.05f);
    HS_EXPECT_GT(previous, 0.95f);
  }
}

/** @brief Disabled four-stroke stars render the ordinary scan bit for bit. */
inline void test_four_stroke_disabled_star() {
  constexpr int W = 96, H = 20;
  const auto base = [](const math::Vector &, Fragment &f) {
    f.color = Color4(179, 62, 93, 0.65f);
  };
  const auto draw = [&](bool wrapped) {
    return render_stub_frame<W, H>([&](auto &sink, Canvas &canvas) {
      const auto basis = math::make_basis(math::Quaternion{}, math::X_AXIS);
      if (wrapped)
        Scan::Star::draw<W, H>(sink, canvas, Render::Star(basis, 0.38f, 5),
                               Scan::FourStrokeMaterial{{.strength = 0}, base});
      else
        Scan::Star::draw<W, H>(sink, canvas, Render::Star(basis, 0.38f, 5),
                               base);
    });
  };
  const auto expected = draw(false), actual = draw(true);
  HS_EXPECT_GT(expect_frames_within("disabled star", actual, expected, 0), 0);
}

/** @brief A disabled four-stroke draw writes only the columns of an open
 *         window. */
inline void test_four_stroke_disabled_star_honours_window() {
  constexpr int W = 96, H = 48;
  constexpr int BEGIN = 10, END = 24;
  const auto base = [](const math::Vector &, Fragment &f) {
    f.color = Color4(179, 62, 93, 0.65f);
  };
  const auto basis = math::make_basis(
      math::Quaternion{}, math::Vector(0.4f, 0.2f, 0.9f).normalized());
  const auto draw = [&](auto &pipeline, Canvas &canvas) {
    TimeWindowScope window(canvas, BEGIN, END);
    Scan::Star::draw<W, H>(pipeline, canvas, Render::Star(basis, 0.5f, 5),
                           Scan::FourStrokeMaterial{{.strength = 0}, base});
  };
  const auto check = [&](const char *label, auto &pipeline) {
    HS_CONTEXT(label);
    const auto frame = render_through<W, H>(pipeline, draw);
    int inside = 0, outside = 0;
    for (int y = 0; y < H; ++y)
      for (int x = 0; x < W; ++x) {
        const int column = x % (W / 2);
        const bool admitted = column >= BEGIN && column < END;
        (admitted ? inside : outside) += !is_black(frame[y * W + x]);
      }
    HS_EXPECT_GT(inside, 40);
    HS_EXPECT_EQ(outside, 0);
  };
  Pipeline<W, H> plain;
  check("plain", plain);
  math::MobiusParams identity{1, 0, 0, 0, 0, 0, 1, 0};
  Render::MobiusPlacement placement(identity);
  placement.reset();
  Pipeline<W, H, Filter::World::Mobius> mapped(placement);
  check("per-pixel pullback", mapped);
}

/** @brief Projected star edges track the perimeter with outward normals. */
inline void test_four_stroke_star_contour_error() {
  constexpr int W = 96, H = 20;
  float worst = 0;
  int projected = 0;
  for (float latitude : {-0.5f, 0.f, 0.5f, 1.f, math::PI_F / 2}) {
    const math::Vector axis{std::cos(latitude), std::sin(latitude), 0};
    auto basis = math::make_basis(math::Quaternion{}, axis);
    if (latitude < 0)
      basis.w = -basis.w;
    constexpr float RADIUS = 0.31f, PHASE = 0.37f;
    const SDF::Star star(Render::Star(basis, RADIUS, 5, -PHASE));
    Scan::ProjectedStar<W, H> contour;
    const bool ok = contour.prepare(star);
    if (latitude == math::PI_F / 2)
      HS_EXPECT_FALSE(ok);
    if (latitude < 0)
      HS_EXPECT_TRUE(ok);
    else
      projected += ok;
    if (!ok)
      continue;
    const auto project = [&](const math::Vector &t) {
      const float radius = t.length();
      const auto direction =
          basis.v * std::cos(radius) +
          (basis.u * t.x + basis.w * t.z) * (std::sin(radius) / radius);
      const float x =
          std::atan2(direction.z, direction.x) * (W / math::TWO_PI_F);
      const float y = math::DisplayGeometry<H>::phi_to_row(
          std::acos(std::clamp(direction.y, -1.f, 1.f)));
      return FourStroke::Direction{contour.unwrap(x), y};
    };
    for (int edge = 0; edge < 10; ++edge) {
      const auto vertex = [](int i) {
        const float a = i * math::PI_F / 5 - PHASE;
        const float r =
            RADIUS * (math::PI_F / 2) * (i % 2 ? Render::STAR_INNER_RATIO : 1);
        return math::Vector{r * std::cos(a), 0, r * std::sin(a)};
      };
      const auto a = vertex(edge), b = vertex((edge + 1) % 10);
      const auto midpoint = (a + b) * 0.5f;
      const auto offset =
          math::Vector{b.z - a.z, 0, a.x - b.x}.normalized() * 0.01f;
      const auto inner = project(midpoint - offset);
      const auto outer = project(midpoint + offset);
      const auto outward = [&](FourStroke::Direction n) {
        return n.x * (outer.x - inner.x) + n.y * (outer.y - inner.y);
      };
      HS_EXPECT_GT(contour.query(inner.x, inner.y, outward).alignment, 0.0f);
      for (int k = 0; k <= 64; ++k) {
        const auto p = project(a + (b - a) * (k / 64.f));
        const auto boundary = contour.query(p.x, p.y, outward);
        worst = fold_worst(worst, boundary.depth);
      }
    }
  }
  std::printf("  projected star contour max error %.6f pixels\n",
              double(worst));
  HS_EXPECT_GE(projected, 2);
  HS_EXPECT_LT(worst, 0.025f);
}
/** @brief Retained contours shade only covered star taps and invalidate on a pole-crossing outline. */
inline void test_four_stroke_prepared_star() {
  constexpr int W = 96, H = 20;
  Scan::ProjectedStar<W, H> outline;
  const auto equator_basis = math::make_basis(math::Quaternion{}, math::X_AXIS);
  const auto pole_basis = math::make_basis(math::Quaternion{}, math::Y_AXIS);
  const SDF::Star star(Render::Star(equator_basis, 0.31f, 5, -0.37f));
  const SDF::Star pole(Render::Star(pole_basis, 0.31f, 5, -0.37f));
  int calls = 0;
  const auto base = [&](const auto &, Fragment &f) {
    ++calls;
    f.color = Color4(243, 173, 95, 0.7f);
  };
  const Scan::FourStrokeMaterial material{{}, base};
  const auto draw = [&](const SDF::Star &shape, bool cached) {
    return render_stub_frame<W, H>([&](auto &sink, Canvas &canvas) {
      if (cached)
        Scan::Star::draw<W, H>(sink, canvas, shape, outline, material);
      else
        Scan::rasterize<W, H>(sink, canvas, shape, material);
    });
  };
  for (const auto *shape : {&star, &pole}) {
    const bool expected = shape == &star;
    HS_EXPECT_EQ(outline.prepare(*shape), expected);
    HS_EXPECT_EQ(outline.ready(), expected);
    calls = 0;
    const auto cached = draw(*shape, true);
    const int cached_calls = calls;
    HS_EXPECT_TRUE(cached_calls > 0 &&
                   cached_calls < W * H * FourStroke::TAPS / 4);
    if (expected)
      HS_EXPECT_TRUE(cached_calls <
                     FourStroke::TAPS *
                         (outline.end_column() - outline.begin_column()) *
                         (outline.end_row() - outline.begin_row()));
    calls = 0;
    const auto fresh = draw(*shape, false);
    HS_EXPECT_EQ(cached_calls, calls);
    HS_EXPECT_GT(expect_frames_within("prepared star", cached, fresh, 0), 0);
  }
}
/** @brief Counts SDF probes in the sampled fallback. */
struct CountedStrokeStar : SDF::Star {
  using SDF::Star::Star;
  mutable int probes = 0; ///< Number of distance-only evaluations.

  /**
   * @brief Evaluates the star distance and records distance-only probes.
   * @tparam UV Whether to compute the normalized azimuth.
   * @param at Unit sphere direction to sample.
   * @param hit Destination for the distance result.
   */
  template <bool UV>
  void distance(const math::Vector &at, SDF::DistanceResult &hit) const {
    if constexpr (!UV)
      ++probes;
    SDF::Star::distance<UV>(at, hit);
  }
};
/** @brief Same field with conservative bounds covering the entire frame. */
struct UnboundedStrokeStar : CountedStrokeStar {
  using CountedStrokeStar::CountedStrokeStar;
  void swept(float) const = delete;
  /**
   * @brief Extends the star's bounds to every display row.
   * @tparam H Display height in rows.
   * @return Bounds with inclusive row limits from 0 through H - 1.
   */
  template <int H> auto get_vertical_bounds() const {
    auto bounds = SDF::Star::get_vertical_bounds<H>();
    bounds.y_min = 0;
    bounds.y_max = H - 1;
    return bounds;
  }
};

/** @brief Translucent star taps preserve age at partial coverage in both rasterizers. */
inline void test_four_stroke_resolved_age() {
  constexpr int W = 96, H = 20;
  constexpr float AGE = 0.25f, OPACITY = 0.5f;
  const auto base = [](const math::Vector &, Fragment &f) {
    f.color = Color4(Pixel(65535, 0, 0), OPACITY);
    f.age = AGE;
  };
  const auto boundary = [](const math::Vector &, Fragment &) {};
  const Scan::FourStrokeMaterial material{{}, base, boundary};
  const auto check = [&](const char *label, const auto &shape) {
    HS_CONTEXT(label);
    StubEffect effect(W, H);
    Canvas canvas(effect);
    EpilogueCapture capture;
    Scan::rasterize<W, H>(capture, canvas, shape, material);
    bool partial = false;
    for (const auto &point : capture.points) {
      HS_EXPECT_NEAR(point.age, AGE, 1.0e-6f);
      partial |= point.alpha > 0 && point.alpha < OPACITY;
    }
    HS_EXPECT_TRUE(partial);
  };
  const auto basis = math::make_basis(math::Quaternion{}, math::X_AXIS);
  const Render::Star star(basis, 0.31f, 5, -0.37f);
  check("projected", SDF::Star(star));
  check("sampled", UnboundedStrokeStar(star));
}

/// The projected star covers the same interior across the seam as the sampled SDF.
inline void test_four_stroke_projected_star_coverage() {
  constexpr int W = 96, H = 20;
  const auto base = [](const auto &, Fragment &f) {
    f.color = Color4(Pixel(65535, 0, 0), 1.0f);
  };
  const auto boundary = [](const auto &, Fragment &) {};
  const Scan::FourStrokeMaterial material{{}, base, boundary};
  const auto draw = [&](const auto &shape) {
    StubEffect effect(W, H);
    Canvas canvas(effect);
    CoverageCapture<W, H> sink;
    Scan::rasterize<W, H>(sink, canvas, shape, material);
    HS_EXPECT_EQ(sink.repeats, 0);
    return std::move(sink.alpha);
  };
  for (const auto &axis : {math::X_AXIS, math::Vector(0.8f, 0.6f, 0.0f)}) {
    const auto basis = math::make_basis(math::Quaternion{}, axis);
    const SDF::Star star(Render::Star(basis, 0.31f, 5, -0.37f));
    const UnboundedStrokeStar reference(Render::Star(basis, 0.31f, 5, -0.37f));
    Scan::ProjectedStar<W, H> outline;
    HS_EXPECT_TRUE(outline.prepare(star));
    const auto projected = draw(star);
    const auto sampled = draw(reference);
    bool full_at_left = false, full_at_right = false;
    for (int y = 0; y < H; ++y)
      for (int x = 0; x < W; ++x) {
        HS_CONTEXT("star coverage", x, y);
        const auto expected = sampled[y * W + x];
        const auto actual = projected[y * W + x];
        HS_EXPECT_FALSE(expected == 1.0f && actual == 0.0f);
        HS_EXPECT_FALSE(actual == 1.0f && expected == 0.0f);
        full_at_left |= x == 0 && expected == 1.0f;
        full_at_right |= x == W - 1 && expected == 1.0f;
      }
    HS_EXPECT_TRUE(full_at_left && full_at_right);
  }
}

/** @brief Translated star strips match membership against the full contour. */
inline void test_four_stroke_projected_star_strips() {
  constexpr int W = 96, H = 20;
  constexpr float WIDTH = 2.f;
  using FourStroke::Direction;
  const auto basis = math::make_basis(math::Quaternion{}, math::X_AXIS);
  const SDF::Star star(Render::Star(basis, 0.31f, 5, -0.37f));
  Scan::ProjectedStar<W, H> outline;
  const bool ready = outline.prepare(star);
  HS_EXPECT_TRUE(ready);
  if (!ready)
    return;
  const auto inside = [&](float x, float y) {
    return outline.query(x, y, [](Direction) { return 0.f; }).inside;
  };
  const auto color = [](float alignment) {
    return Color4(Pixel(alignment > 0 ? 65535 : 0, alignment < 0 ? 65535 : 0,
                        alignment == 0 ? 65535 : 0));
  };
  const auto base = [](const auto &, Fragment &) {};
  const auto boundary = [&](const auto &, Fragment &f) {
    f.color = color(f.v3);
  };
  for (const auto direction :
       {Direction{0, 1}, Direction{0, -1}, Direction{0.6f, 0.8f}}) {
    const Scan::FourStrokeMaterial material{
        {.width = WIDTH}, base, boundary, {}, direction};
    const auto actual =
        render_stub_frame<W, H>([&](auto &sink, Canvas &canvas) {
          Scan::Star::draw<W, H>(sink, canvas, star, outline, material);
        });
    const Direction shift{WIDTH * direction.x, WIDTH * direction.y};
    bool leading = false, trailing = false;
    std::vector<Pixel> expected(W * H);
    for (int y = 0; y < H; ++y) {
      for (int x = 0; x < W; ++x) {
        expected[y * W + x] =
            FourStroke::resolve_pixel([&](float dx, float dy) {
              const auto edge = FourStroke::translated_strips(
                  outline.unwrap(float(x)) + dx, y + dy, shift, inside);
              leading |= edge.alignment > 0;
              trailing |= edge.alignment < 0;
              return edge.inside ? color(edge.alignment) : Color4{};
            }).premultiplied;
      }
    }
    HS_EXPECT_TRUE(leading && trailing);
    HS_EXPECT_GT(expect_frames_within("star strips", actual, expected, 2), 0);
  }
}

/** @brief Strips drawn through sampled contours keep the projected star's
 *         polarity. */
inline void test_four_stroke_sampled_star_strips() {
  constexpr int W = 96, H = 48;
  using FourStroke::Direction;
  const auto basis = math::make_basis(math::Quaternion{}, math::X_AXIS);
  const Render::Star spec(basis, 0.31f, 5, -0.37f);
  const SDF::Star star(spec);
  const UnboundedStrokeStar unbounded(spec);
  Scan::ProjectedStar<W, H> outline;
  HS_EXPECT_TRUE(outline.prepare(star));
  const auto base = [](const auto &, Fragment &) {};
  const auto boundary = [](const auto &, Fragment &f) {
    f.color = Color4(Pixel(f.v3 > 0 ? 65535 : 0, f.v3 < 0 ? 65535 : 0,
                           f.v3 == 0 ? 65535 : 0));
  };
  const auto leads = [](const Pixel &p) { return p.r > 65000; };
  const auto trails = [](const Pixel &p) { return p.g > 65000; };
  const math::MobiusParams identity{1, 0, 0, 0, 0, 0, 1, 0};
  Render::MobiusPlacement placement(identity);
  placement.reset();
  Pipeline<W, H, Filter::World::Mobius> mapped(placement);
  for (const auto direction :
       {Direction{0, 1}, Direction{0, -1}, Direction{-0.8f, -0.6f}}) {
    HS_CONTEXT("strip direction", static_cast<int>(direction.x * 10),
               static_cast<int>(direction.y * 10));
    const Scan::FourStrokeMaterial material{
        {.width = 2.0f}, base, boundary, {}, direction};
    const auto projected =
        render_stub_frame<W, H>([&](auto &sink, Canvas &canvas) {
          Scan::Star::draw<W, H>(sink, canvas, star, outline, material);
        });
    const auto check = [&](const char *label, const std::vector<Pixel> &frame) {
      HS_CONTEXT(label);
      int leading = 0, trailing = 0, swapped = 0;
      for (size_t i = 0; i < frame.size(); ++i) {
        leading += leads(frame[i]);
        trailing += trails(frame[i]);
        swapped += (leads(projected[i]) && trails(frame[i])) ||
                   (trails(projected[i]) && leads(frame[i]));
      }
      HS_EXPECT_GT(leading, 0);
      HS_EXPECT_GT(trailing, 0);
      HS_EXPECT_EQ(swapped, 0);
    };
    check("projected", projected);
    check("sampled", render_stub_frame<W, H>([&](auto &sink, Canvas &canvas) {
            Scan::rasterize<W, H>(sink, canvas, unbounded, material);
          }));
    check("per-pixel pullback",
          render_through<W, H>(mapped, [&](auto &sink, Canvas &canvas) {
            Scan::rasterize<W, H>(sink, canvas, star, material);
          }));
  }
}

/** @brief The sampled scan preserves pole and seam coverage with fewer field probes. */
inline void test_four_stroke_sampled_bounds() {
  constexpr int W = 96, H = 20;
  auto base = [](const auto &, Fragment &f) {
    f.color = Color4(241, 173, 95, 0.8f);
  };
  const Scan::FourStrokeMaterial material{{}, base};
  const auto draw = [&](const auto &shape) {
    return render_stub_frame<W, H>([&](auto &sink, Canvas &canvas) {
      Scan::rasterize<W, H>(sink, canvas, shape, material);
    });
  };
  for (const auto axis : {math::X_AXIS, math::Y_AXIS}) {
    const auto basis = math::make_basis(math::Quaternion{}, axis);
    CountedStrokeStar bounded(Render::Star(basis, 0.31f, 5, -0.37f));
    UnboundedStrokeStar brute(Render::Star(basis, 0.31f, 5, -0.37f));
    const auto expected = draw(brute), actual = draw(bounded);
    std::printf("  sampled star probes %d bounded / %d full\n", bounded.probes,
                brute.probes);
    HS_EXPECT_TRUE(bounded.probes > 0 && bounded.probes < brute.probes);
    HS_EXPECT_GT(expect_frames_within("sampled bounds", actual, expected, 0),
                 0);
  }
}

/** @brief A newborn four-stroke star lights only the columns swept at or after
 *         its birth. */
inline void test_four_stroke_birth_skips_earlier_columns() {
  constexpr int W = 96, H = 48;
  using Surface = Spacetime::SamplingSurface<W>;
  constexpr float BIRTH = 0.4f;
  const auto base = [](const math::Vector &, Fragment &f) {
    f.color = Color4(Pixel(50000, 20000, 9000), 1.0f);
  };
  const Scan::FourStrokeMaterial material{{.heading = 37.0f}, base};
  const math::Vector centre =
      math::pixel_to_vector<W, H>(Surface::first_column_at(BIRTH), H / 2);
  const auto draw = [&](float birth) {
    auto table = std::make_unique<Scan::ColumnBasisTable<W, H>>();
    Scan::ColumnBasis time =
        table->prepare(math::Quaternion(), math::Quaternion(), true);
    HS_EXPECT_TRUE(time.azimuth != nullptr);
    time.birth = birth;
    Pipeline<W, H> pipeline;
    return render_through<W, H>(
        pipeline,
        [&](auto &sink, Canvas &canvas) {
          Scan::Star::draw<W, H>(
              sink, canvas,
              Render::Star(math::make_basis(math::Quaternion(), centre), 0.5f,
                           5),
              material);
        },
        &time);
  };
  const auto whole = draw(0.0f), born = draw(BIRTH);
  int before = 0, after = 0;
  for (int y = 0; y < H; ++y)
    for (int x = 0; x < W; ++x) {
      const size_t i = static_cast<size_t>(y) * W + x;
      if (Surface::time(x) < BIRTH) {
        before += !is_black(whole[i]);
        HS_EXPECT_TRUE(is_black(born[i]));
      } else {
        after += !is_black(whole[i]);
        HS_EXPECT_EQ(born[i], whole[i]);
      }
    }
  HS_EXPECT_GT(before, 20);
  HS_EXPECT_GT(after, 20);
}

/** @brief A drifting four-stroke star matches a still star seen through the
 *         same turn of the column basis. */
inline void test_four_stroke_drift_matches_turned_basis() {
  constexpr int W = 96, H = 48;
  const ScopedPoleLod lod(0.0f);
  // The turn moves the star across rows as well as columns.
  const math::Vector centre = math::Vector(0.3f, 0.1f, 0.95f).normalized();
  const math::Vector axis = math::Vector(1.0f, 0.3f, -0.2f).normalized();
  constexpr float ANGLE = 0.7f;
  check_four_stroke_pullback([&](const Scan::FourStrokeMaterial &material) {
    const auto draw = [&](bool drifts) {
      auto table = std::make_unique<Scan::ColumnBasisTable<W, H>>();
      const math::Quaternion turn =
          drifts ? math::Quaternion() : math::make_rotation(axis, ANGLE);
      Scan::ColumnBasis time = table->prepare(math::Quaternion(), turn, true);
      if (drifts)
        time.drift = axis * ANGLE;
      Pipeline<W, H> pipeline;
      return render_through<W, H>(
          pipeline,
          [&](auto &sink, Canvas &canvas) {
            Scan::Star::draw<W, H>(
                sink, canvas,
                Render::Star(math::make_basis(math::Quaternion(), centre), 0.3f,
                             5),
                material);
          },
          &time);
    };
    return std::pair{draw(true), draw(false)};
  });
}
} // namespace hs_test::scan_tests
