/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file
 * @brief Scan::Shader drawing, bounding-sphere setup and alpha cutoff.
 */

#include "tests/scan/context.h"
#include <algorithm>
#include <vector>

namespace hs_test::scan_tests {

// ============================================================================
// Scan::Shader drawing, BoundingSphere setup, and MIN_ALPHA cutoff
// ============================================================================

/** @brief A standalone bounding sphere prepares its row lookup table. */
inline void test_bounding_sphere_initializes_trig() {
  constexpr int W = 36, H = 19;
  math::TrigLUT<W, H>::initialized = false;
  Scan::BoundingSphere<W, H> bounds(math::Vector(1, 0, 0), 0.2f);
  HS_EXPECT_TRUE((math::TrigLUT<W, H>::initialized));
  int intervals = 0;
  bounds.get_intervals(H / 2, [&](float start, float end) {
    ++intervals;
    HS_EXPECT_GT(end - start, 0.0f);
    HS_EXPECT_LT(end - start, W * 0.5f);
  });
  HS_EXPECT_EQ(intervals, 1);
}

/** @brief Alpha at the cutoff is discarded; the next representable value draws. */
inline void test_min_alpha_boundary() {
  constexpr int W = 32, H = 16;
  const math::Basis basis = math::make_basis(math::Quaternion(), math::UP);
  SDF::PlanarPolygon shape(Render::Polygon(basis, 0.5f, 5));
  for (float alpha : {std::nextafter(Scan::MIN_ALPHA, 0.0f), Scan::MIN_ALPHA,
                      std::nextafter(Scan::MIN_ALPHA, 1.0f)}) {
    for (bool constant : {false, true}) {
      hs_test::StubEffect fx(W, H);
      {
        Canvas canvas(fx);
        Pipeline<W, H> pipe;
        const Color4 color(Pixel(65535, 65535, 65535), alpha);
        if (constant)
          Scan::rasterize_solid<W, H>(pipe, canvas, shape, color);
        else
          Scan::rasterize<W, H, false>(
              pipe, canvas, shape,
              [&](const math::Vector &, Fragment &f) { f.color = color; });
      }
      fx.advance_display();
      const size_t lit = count_lit_region<W, H>(fx);
      HS_EXPECT_EQ(lit > 0, alpha > Scan::MIN_ALPHA);
    }
  }
}

/**
 * @brief Verifies a constant-color shader fills every pixel of the full sphere.
 */
inline void test_shader_constant_fills_canvas() {
  constexpr int W = 32, H = 16;
  hs_test::StubEffect fx(W, H);
  {
    Canvas c(fx);
    Scan::Shader::draw<W, H, 1>(c, [](const math::Vector &) {
      return Color4(Pixel(40000, 20000, 10000), 1.0f);
    });
  }
  fx.advance_display();

  // At alpha 1 the premultiplied color is the color itself.
  for (int y = 0; y < H; ++y)
    for (int x = 0; x < W; ++x)
      HS_EXPECT_EQ(fx.get_pixel(x, y), Pixel(40000, 20000, 10000));
}

/**
 * @brief Selects the leading half of each column.
 * @details The 2x2 grid samples phases 0.25 and 0.75, giving half coverage.
 * @tparam W Canvas width in columns.
 * @param v Sample direction.
 * @return Whether the sample is opaque.
 */
template <int W> inline bool in_leading_half_column(const math::Vector &v) {
  float theta = std::atan2(v.z, v.x);
  if (theta < 0.0f)
    theta += math::TWO_PI_F;
  const float phase = theta * W / math::TWO_PI_F;
  return phase - std::floor(phase) < 0.5f;
}

/**
 * @brief Verifies SAMPLES==4 SSAA premultiplies each sub-sample before averaging.
 */
inline void test_shader_ssaa_premultiplies_partial_coverage() {
  constexpr int W = 16, H = 8;
  hs_test::StubEffect fx(W, H);
  {
    Canvas c(fx);
    Scan::Shader::draw<W, H, 4>(c, [](const math::Vector &v) -> Color4 {
      const bool opaque = in_leading_half_column<W>(v);
      return opaque ? Color4(Pixel(60000, 0, 0), 1.0f)
                    : Color4(Pixel(0, 0, 0), 0.0f);
    });
  }
  fx.advance_display();

  // Premultiplied: (60000*1 + 60000*1 + 0 + 0) / 4 = 30000.
  for (int y = 0; y < H; ++y) {
    for (int x = 0; x < W; ++x) {
      const Pixel &p = fx.get_pixel(x, y);
      HS_EXPECT_NEAR((int)p.r, 30000, 2);
      HS_EXPECT_EQ((int)p.g, 0);
      HS_EXPECT_EQ((int)p.b, 0);
    }
  }
}

/** @brief Four-sample shaders preserve uniform premultiplied color. */
inline void test_shader_ssaa_uniform_color() {
  constexpr int W = 16, H = 8;
  hs_test::StubEffect fx(W, H);
  Canvas canvas(fx);
  auto check = [&](auto draw) {
    draw.template operator()<1>();
    const Pixel expected = canvas(0, 0);
    draw.template operator()<4>();
    for (int y = 0; y < H; ++y)
      for (int x = 0; x < W; ++x)
        HS_EXPECT_EQ(canvas(x, y), expected);
  };
  for (uint16_t residue = 0; residue < 4; ++residue) {
    const Pixel pixel{residue, static_cast<uint16_t>(31 - residue),
                      static_cast<uint16_t>(65535 - residue)};
    check([&]<int N>() {
      Scan::Shader::draw<W, H, N>(canvas,
                                  [&](const math::Vector &) { return pixel; });
    });
    for (float alpha : {0.5f, 1.0f}) {
      const Color4 color{pixel, alpha};
      check([&]<int N>() {
        Scan::Shader::draw<W, H, N>(
            canvas, [&](const math::Vector &) { return color; });
      });
      check([&]<int N>() {
        Scan::Shader::draw<W, H, N>(
            canvas,
            [&](const math::Vector &, Fragment &frag) { frag.color = color; },
            [](Fragment &) {});
      });
    }
  }
}

/**
 * @brief Verifies the split vertex/fragment draw averages SAMPLES==4 sub-samples
 *        over one per-pixel vertex seed.
 * @details Each of the four sub-fragments inherits the registers the vertex
 * shader seeded at the pixel center.
 */
inline void test_shader_split_ssaa_averages_subsamples() {
  constexpr int W = 16, H = 8;
  int vertex_calls = 0;
  int fragment_calls = 0;
  hs_test::StubEffect fx(W, H);
  {
    Canvas c(fx);
    Scan::Shader::draw<W, H, 4>(
        c,
        [&](const math::Vector &v, Fragment &f) {
          ++fragment_calls;
          const bool opaque = in_leading_half_column<W>(v);
          // Green carries the vertex seed: a sub-fragment that missed it reads 0.
          f.color = opaque
                        ? Color4(Pixel(0, static_cast<uint16_t>(f.v0), 0), 1.0f)
                        : Color4(Pixel(0, 0, 0), 0.0f);
        },
        [&](Fragment &f) {
          ++vertex_calls;
          f.v0 = 60000.0f;
        });
  }
  fx.advance_display();

  HS_EXPECT_EQ(vertex_calls, W * H);
  HS_EXPECT_EQ(fragment_calls, 4 * W * H);

  // Premultiplied: (60000*1 + 60000*1 + 0 + 0) / 4 = 30000.
  for (int y = 0; y < H; ++y) {
    for (int x = 0; x < W; ++x) {
      HS_CONTEXT("px", x, y);
      const Pixel &p = fx.get_pixel(x, y);
      HS_EXPECT_NEAR((int)p.g, 30000, 2);
      HS_EXPECT_EQ((int)p.r, 0);
      HS_EXPECT_EQ((int)p.b, 0);
    }
  }
}

/** @brief Split shaders sample the grid independently of position writes. */
inline void test_shader_split_grid_directions() {
  constexpr int W = 16, H = 8;
  StubEffect fx(W, H);
  Canvas canvas(fx);
  const auto check = [&]<int SAMPLES>() {
    std::vector<math::Vector> grid;
    Scan::Shader::draw<W, H, SAMPLES>(canvas, [&](const math::Vector &v) {
      grid.push_back(v);
      return Pixel{};
    });
    size_t sample = 0;
    Scan::Shader::draw<W, H, SAMPLES>(
        canvas,
        [&](const math::Vector &v, Fragment &f) {
          const auto &expected = grid.at(sample++);
          HS_EXPECT_VEC(f.pos, expected, 0.0f);
          f.pos = {};
          HS_EXPECT_VEC(v, expected, 0.0f);
          f.color = Color4(Pixel{}, 1.0f);
        },
        [](Fragment &f) { f.pos = {}; });
    HS_EXPECT_EQ(sample, grid.size());
  };
  check.template operator()<1>();
  check.template operator()<4>();
}

/**
 * @brief A latitude shader makes the northernmost row brighter than the southernmost.
 */
inline void test_shader_positional_maps_latitude() {
  constexpr int W = 32, H = 32;
  hs_test::StubEffect fx(W, H);
  {
    Canvas c(fx);
    // Green encodes latitude: north pole (v.y≈+1) bright, south (v.y≈-1) dark.
    Scan::Shader::draw<W, H, 1>(c, [](const math::Vector &v) {
      uint16_t g = (uint16_t)((v.y * 0.5f + 0.5f) * 60000.0f);
      return Color4(Pixel(0, g, 0), 1.0f);
    });
  }
  fx.advance_display();

  HS_EXPECT_GT((int)fx.get_pixel(0, 0).g, (int)fx.get_pixel(0, H - 1).g);
  HS_EXPECT_GT((int)fx.get_pixel(0, 0).g, 40000);
  HS_EXPECT_LT((int)fx.get_pixel(0, H - 1).g, 20000);
}

/**
 * @brief Verifies the shader writes only inside the active clip band.
 */
inline void test_shader_respects_clip_band() {
  constexpr int W = 32, H = 16;
  hs_test::StubEffect fx(W, H);
  fx.set_clip(5, 10, 0, W); // rows [5,10)
  fx.set_margin(0);         // no render-margin expansion

  {
    Canvas c(fx);
    Scan::Shader::draw<W, H, 1>(c, [](const math::Vector &) {
      return Color4(Pixel(0, 0, 50000), 1.0f);
    });
  }
  fx.advance_display();

  for (int y = 0; y < H; ++y)
    for (int x = 0; x < W; ++x)
      HS_EXPECT_EQ(!is_black(fx.get_pixel(x, y)), y >= 5 && y < 10);
}

/** @brief Polar scans preserve column time and destination ownership. */
inline void test_shader_polar_segments() {
  constexpr int W = 16, H = 12;
  constexpr uint32_t SEED = 0x9876543fu;
  using Lut = math::TrigLUT<W, H>;
  using Geometry = math::DisplayGeometry<H>;
  Lut::init();
  StubEffect fx(W, H);
  fx.set_margin(0);
  const Pixel poison(13, 19, 27);
  const auto source = [](int x, int time, float cp) {
    return Pixel(x * 2000, time * 4000,
                 round_linear_channel((1.0f + cp) * 30000.0f));
  };

  for (bool incoming : {false, true})
    for (int step = 0; step <= 32; ++step) {
      const auto check = [&](const auto &rows, bool melt) {
        HS_CONTEXT(incoming ? "arrival" : "departure", melt, step);
        const float t = step / 32.0f;

        std::vector<Pixel> reference;
        {
          fx.set_clip(0, H, 0, W);
          Canvas canvas(fx);
          Scan::Shader::draw_columns<W, H>(
              canvas,
              [&](int x) {
                return [=](const math::Vector &v) {
                  return source(x, x % (W / 2), v.y) * 0.5f;
                };
              },
              rows);
          reference = canvas_pixels<W, H>(canvas);
          for (int x = 0; x < W; ++x) {
            if (t == (incoming ? 1.0f : 0.0f))
              HS_EXPECT_TRUE(canvas(x, H - 1) ==
                             source(x, x % (W / 2), Lut::cos_phi[H - 1]) *
                                 0.5f);
            else if (!incoming && Geometry::HAS_SOUTH_POLE)
              HS_EXPECT_TRUE(is_black(canvas(x, H - 1)));
            if (t == (incoming ? 0.0f : 1.0f))
              for (int y = 0; y < H; ++y)
                HS_EXPECT_TRUE(is_black(canvas(x, y)));
          }
        }
        fx.advance_display();
        for (int bands : {2, 4})
          for (int start = 0; start < H; start += H / bands)
            for (int arm : {1, 0}) {
              const int first = arm * (W / 2);
              fx.set_clip(start, start + H / bands, first, first + W / 2);
              {
                Canvas canvas(fx);
                std::fill_n(canvas.data(), W * H, poison);
                canvas.fill_display_clip(Pixel{});
                Scan::Shader::draw_column_times<W, H>(
                    canvas, [](int c) { return c; },
                    [&](int c, int x) {
                      return [=](const math::Vector &v) {
                        return Color4(source(x, c, v.y), 0.5f);
                      };
                    },
                    rows);
                for (int y = 0; y < H; ++y)
                  for (int x = 0; x < W; ++x) {
                    const bool owned = y >= start && y < start + H / bands &&
                                       x >= first && x < first + W / 2;
                    HS_EXPECT_TRUE(canvas(x, y) ==
                                   (owned ? reference[y * W + x] : poison));
                  }
              }
              fx.advance_display();
            }
      };
      check(Scan::MeltRows<W, H>(step / 32.0f, 0.65f, SEED, incoming), true);
      check(Scan::CrumbleRows<W, H>(step / 32.0f, 0.65f, SEED, incoming),
            false);
    }
}

/** @brief Timed Collapse rows close on both sides of the preset handoff for
 *         each listed easing over 2 to 12 frames. */
inline void test_shader_collapse_handoff_closed() {
  using Rows = Scan::CollapseRows<32, 16>;
  const ScopedTemporalSampling timed(true);
  constexpr EasingFn EASINGS[] = {math::ease_linear, math::ease_in_out_sin,
                                  math::ease_in_circ, math::ease_out_circ,
                                  math::ease_out_expo};
  for (size_t curve = 0; curve < std::size(EASINGS); ++curve)
    for (int frames = 2; frames <= 12; ++frames) {
      HS_CONTEXT("curve, frames", static_cast<int>(curve), frames);
      const auto easing = EASINGS[curve];
      const auto rows = [&](int step) {
        const float progress = easing(static_cast<float>(step) / frames);
        return Rows(fabsf(1.0f - 2.0f * progress), step, frames, easing,
                    progress >= 0.5f);
      };
      int adopted = 1;
      while (adopted < frames &&
             easing(static_cast<float>(adopted) / frames) < 0.5f)
        ++adopted;
      if (adopted > 1)
        HS_EXPECT_EQ(rows(adopted - 1).finish, 0.0f);
      if (adopted < frames)
        HS_EXPECT_EQ(rows(adopted).start, 0.0f);
    }
}

/** @brief Clipped Crumble taps match a full source scan at every band edge. */
inline void test_shader_crumble_splat() {
  constexpr int W = 32, H = 24;
  constexpr float CUTOFF = Filter::Screen::SPLAT_TAP_CUTOFF;
  StubEffect fx(W, H);
  fx.set_margin(0);
  const auto source = [](int x, int y) {
    return Pixel(x * 2000, y * 2700, (x + y) * 1000);
  };
  for (bool incoming : {false, true})
    for (float noise : {0.0f, 0.65f, 1.0f})
      for (int step = 1; step < 40; ++step) {
        HS_CONTEXT(incoming ? "arrival" : "departure", int(noise * 100), step);
        const Scan::CrumbleRows<W, H> rows(step / 40.0f, noise, 91u, incoming);
        fx.set_clip(0, H, 0, W);
        {
          Canvas canvas(fx);
          Pipeline<W, H> terminal;
          for (int x = 0; x < W; ++x)
            for (int y = H - 1; y >= 0; --y) {
              const float destination = rows.landing(x, y);
              if (destination >= H)
                continue;
              auto taps = Filter::Screen::splat_taps<W, H>(x, destination);
              if (!incoming && math::DisplayGeometry<H>::HAS_SOUTH_POLE) {
                taps.y0_physical &= taps.y0 != H - 1;
                taps.y1_physical &= taps.y1 != H - 1;
              }
              terminal.plot_taps(canvas, taps, source(x, y), 1.0f, CUTOFF);
            }
        }
        fx.advance_display();
        std::vector<Pixel> reference;
        capture_frame<W, H>(fx, reference);
        for (int first = 0; first < H; first += H / 4) {
          fx.set_clip(first, first + H / 4, 0, W);
          {
            Canvas canvas(fx);
            for (int x = 0; x < W; ++x)
              rows.crumble_column(canvas, x,
                                  [&](int y) { return source(x, y); });
            for (int y = first; y < first + H / 4; ++y)
              for (int x = 0; x < W; ++x)
                HS_EXPECT_TRUE(canvas(x, y) == reference[y * W + x]);
          }
          fx.advance_display();
        }
      }
}

/** @brief Frozen grains reuse only matching source pixels across buffer flips. */
inline void test_shader_crumble_frozen_grains() {
  constexpr int W = 288, H = 144;
  math::TrigLUT<W, H>::init();
  const auto source = [](int x, int y) {
    return Pixel(x * 200, y * 400, (x + y) * 150);
  };
  for (int band : {0, H / 2}) {
    HS_CONTEXT("band", band);
    StubEffect fx(W, H, {.replaces_frame = true});
    fx.set_margin(1);
    fx.set_clip(band, band + H / 2, 0, W / 2);
    fx.fix_display_band();
    Scan::FrozenGrainKeys keys;
    {
      Canvas canvas(fx);
      for (int y = canvas.clip().render_y_start();
           y < canvas.clip().render_y_end(); ++y)
        for (int x = 0; x < W; ++x)
          if (canvas.clip_contains_x(x))
            canvas(x, y) = source(x, y);
      keys.acquire(canvas, 1, false).seed(canvas);
    }
    fx.advance_display();

    const auto check = [&](bool incoming, uint16_t serial, bool reuse) {
      HS_CONTEXT(incoming ? "arrival" : "departure", serial, reuse);
      Scan::CrumbleRows<W, H> rows(incoming ? 0.85f : 0.35f, 0.65f, 91u,
                                   incoming);
      int expected = 0, sampled = 0, hits = 0;
      for (bool cached : {false, true}) {
        {
          Canvas canvas(fx);
          const auto &clip = canvas.clip();
          if (cached) {
            rows.frozen = keys.acquire(canvas, serial, incoming);
            HS_EXPECT_TRUE(rows.frozen.pixels != nullptr);
          }
          for (int y = clip.render_y_start(); y < clip.render_y_end(); ++y)
            std::fill_n(canvas.data() + y * W, W, Pixel{});
          for (int x = 0; x < W; ++x)
            rows.crumble_column(canvas, x, [&](int y) {
              if (cached)
                ++sampled;
              else if (reuse && (incoming ? y >= H - Scan::FrozenGrains::ROWS
                                          : canvas.clip_contains_y(y)))
                ++hits;
              else
                ++expected;
              return source(x, y);
            });
          if (cached)
            for (int y = clip.y_start; y < clip.y_end; ++y)
              for (int x = clip.x_start; x < clip.x_end; ++x)
                HS_EXPECT_TRUE(canvas(x, y) == canvas.prev(x, y));
        }
        fx.advance_display();
      }
      HS_EXPECT_GT(hits + expected, 0);
      HS_EXPECT_EQ(hits > 0, reuse);
      HS_EXPECT_EQ(sampled, expected);
    };
    check(false, 1, true);
    check(true, 1, false);
    check(true, 1, true);
    check(true, 2, false);
    fx.set_clip_x(W / 2, W);
    check(true, 2, false);
  }
}

/** @brief Northern grains cover southern ones even when the source is black. */
inline void test_shader_crumble_coverage() {
  constexpr int W = 16, H = 16;
  constexpr float TARGET_ROW = H / 2 - 0.5f;
  float lo = 0.0f, hi = 1.0f;
  for (int i = 0; i < 24; ++i) {
    const float mid = (lo + hi) * 0.5f;
    if (Scan::CrumbleRows<W, H>(mid, 0.0f, 13u).landing(0, 0) < TARGET_ROW)
      lo = mid;
    else
      hi = mid;
  }
  const Scan::CrumbleRows<W, H> rows((lo + hi) * 0.5f, 0.0f, 13u);
  HS_EXPECT_NEAR(rows.landing(0, 0), TARGET_ROW, 1e-5f);
  StubEffect fx(W, H);
  fx.set_margin(0);
  fx.set_clip(H / 2, H, 0, W);
  Canvas canvas(fx);
  const Pixel red(60000, 0, 0), blue(0, 0, 60000);
  Scan::Shader::draw_columns<W, H>(
      canvas,
      [&](int x) {
        return [&, x](float, float cp) {
          if (cp == math::TrigLUT<W, H>::cos_phi[0])
            return x == 0 ? red : Pixel{};
          return blue;
        };
      },
      rows);
  HS_EXPECT_NEAR(canvas(0, H / 2).r, 30000, 2);
  HS_EXPECT_EQ(canvas(1, H / 2).r, 0);
  HS_EXPECT_GT(canvas(0, H / 2).b, 29000);
  HS_EXPECT_LT(canvas(0, H / 2).b, 30001);
  HS_EXPECT_EQ(canvas(0, H / 2).b, canvas(1, H / 2).b);
}

/** @brief Melt is continuous across the seam and keeps the sheet in order. */
template <int W, int H> inline void check_shader_melt_flow() {
  using Map = Scan::MeltRows<W, H>;
  using Lut = math::TrigLUT<W, H>;
  Lut::init();
  for (bool incoming : {false, true})
    for (float viscosity : {0.0f, 0.55f, 1.0f}) {
      float widest = 0.0f;
      bool overtook = false;
      std::array<float, W> early_front{};
      std::array<float, W> previous{};
      for (int step = 1; step < 20; ++step) {
        const Map rows(step / 20.0f, viscosity, 0x97bebeaau, incoming);
        HS_EXPECT_NEAR(rows.column(0).front, rows.column(W).front, 1e-5f);
        HS_EXPECT_NEAR(rows.column(0).lag, rows.column(W).lag, 1e-5f);
        float lo = H, hi = 0;
        for (int x = 0; x < W; ++x) {
          const auto stream = rows.column(x);
          HS_EXPECT_GT(stream.front, previous[x]);
          // A neighboring lobe can start behind and finish ahead.
          if (step == 9)
            early_front[x] = stream.front;
          if (step == 17) {
            const int other = (x + W / 12) % W;
            const float lead = stream.front - rows.column(other).front;
            overtook |=
                (early_front[x] - early_front[other]) * lead < -0.001f * H * H;
          }
          HS_EXPECT_LT(stream.front, H - 1);
          previous[x] = stream.front;
          lo = std::min(lo, stream.front);
          hi = std::max(hi, stream.front);
          float north = 2.0f;
          for (int y = 0; y < H; ++y) {
            if (!stream.contains(y))
              continue;
            const auto v =
                stream.source(y, Lut::cos_theta(x), Lut::sin_theta[x]);
            HS_EXPECT_NEAR(v.x * v.x + v.y * v.y + v.z * v.z, 1.0f, 1e-5f);
            HS_EXPECT_LT(v.y, north);
            north = v.y;
            const float row = stream.source_row(y);
            HS_EXPECT_TRUE(row >= -1e-4f && row <= H - 1 + 1e-4f);
            if (stream.contains(y - 1)) {
              const float stride = row - stream.source_row(y - 1);
              HS_EXPECT_GT(stride, 0.0f);
              // |lag| <= spread * (H - 1); rim^2 slope <= 4 / (H - 1).
              HS_EXPECT_LE(fabsf(stride - 1.0f), 4.0f * rows.spread + 1e-4f);
            }
          }
        }
        widest = std::max(widest, hi - lo);
      }
      HS_EXPECT_TRUE(overtook);
      HS_EXPECT_GT(widest, 1.0f);
    }
}

/** @brief Melt preserves seam continuity and sheet order at both sizes. */
inline void test_shader_melt_flow() {
  check_shader_melt_flow<96, 20>();
  check_shader_melt_flow<288, 144>();
}

/** @brief Melt samples each covered pixel once, and both shader forms and every
 *  clip band draw the same frame. */
inline void test_melt_interior_sampling() {
  constexpr int W = 16, H = 144;
  using Lut = math::TrigLUT<W, H>;
  Lut::init();
  StubEffect fx(W, H);
  fx.set_margin(0);
  const auto paint = [](const math::Vector &v) {
    return Pixel(round_linear_channel((1.0f + v.y) * 20000.0f),
                 v.y > 0.15f ? 60000 : 0,
                 (int(120.0f * (1.0f + v.y)) & 1) ? 3000 : 0);
  };
  for (bool incoming : {false, true}) {
    Scan::MeltRows<W, H> sheet(0.73f, 0.55f, 0x97bebeaau, incoming);
    std::vector<Pixel> reference;
    int samples = 0, covered = 0;
    auto draw = [&](Canvas &canvas) {
      canvas.fill_display_clip(Pixel{});
      Scan::Shader::draw_columns<W, H>(
          canvas,
          [&](int) {
            return [&](const math::Vector &v) {
              ++samples;
              return paint(v);
            };
          },
          sheet);
    };
    fx.set_clip(0, H, 0, W);
    {
      Canvas canvas(fx);
      draw(canvas);
      reference = canvas_pixels<W, H>(canvas);
      for (int x = 0; x < W; ++x) {
        const auto flow = sheet.column(x);
        for (int y = flow.first(); y < flow.end(); ++y) {
          ++covered;
          const auto full =
              paint(flow.source(y, Lut::cos_theta(x), Lut::sin_theta[x]));
          HS_EXPECT_TRUE(canvas(x, y) == full);
        }
      }
      HS_EXPECT_EQ(samples, covered);
    }
    fx.advance_display();
    {
      Canvas canvas(fx);
      canvas.fill_display_clip(Pixel{});
      Scan::Shader::draw_columns<W, H>(
          canvas,
          [&](int x) {
            return [x, paint](float sine, float cosine) {
              return paint(math::Vector(sine * Lut::cos_theta(x), cosine,
                                        sine * Lut::sin_theta[x]));
            };
          },
          sheet);
      for (int i = 0; i < W * H; ++i)
        HS_EXPECT_TRUE(canvas.data()[i] == reference[i]);
    }
    fx.advance_display();
    for (int start = 0; start < H; start += 17) {
      const int end = std::min(H, start + 17);
      fx.set_clip(start, end, 0, W);
      {
        Canvas canvas(fx);
        const Pixel poison(3, 5, 7);
        std::fill_n(canvas.data(), W * H, poison);
        draw(canvas);
        for (int y = 0; y < H; ++y)
          for (int x = 0; x < W; ++x)
            HS_EXPECT_TRUE(
                canvas(x, y) ==
                (y >= start && y < end ? reference[y * W + x] : poison));
      }
      fx.advance_display();
    }
  }
}

/** @brief Crumble grains move south and arrivals stop at their target rows. */
inline void test_shader_crumble_motion() {
  constexpr int W = 32, H = 16, STEPS = 64;
  constexpr float ROW_EPSILON = H * std::numeric_limits<float>::epsilon();
  using Geometry = math::DisplayGeometry<H>;
  using Rows = Scan::CrumbleRows<W, H>;
  math::TrigLUT<W, H>::init();
  for (float amplitude : {0.0f, 1.0f}) {
    HS_CONTEXT(amplitude == 0.0f ? "clean" : "noisy");
    std::array<float, W * H> previous{};
    std::array<float, W * H> entered;
    entered.fill(-1.0f);
    for (int step = 0; step <= STEPS; ++step) {
      HS_CONTEXT("step", step);
      const float t = static_cast<float>(step) / STEPS;
      const Rows outgoing(t, amplitude, 13u);
      const Rows incoming(t, amplitude, 13u, true);
      for (int y = 0; y < H; ++y)
        for (int x = 0; x < W; ++x) {
          HS_CONTEXT("grain", x, y);
          const float departure = outgoing.landing(x, y);
          float &last = previous[y * W + x];
          if (step == 0)
            HS_EXPECT_EQ(departure, Geometry::HAS_SOUTH_POLE && y == H - 1
                                        ? float(H)
                                        : float(y));
          HS_EXPECT_GE(departure + ROW_EPSILON, y);
          HS_EXPECT_GE(departure + ROW_EPSILON, last);
          last = std::max(last, departure);
          const float arrival = incoming.landing(x, y);
          HS_EXPECT_TRUE(arrival == H || (arrival >= 0.0f && arrival <= y));
          float &entry = entered[y * W + x];
          if (arrival == H) {
            HS_EXPECT_EQ(entry, -1.0f);
          } else {
            HS_EXPECT_GE(arrival + ROW_EPSILON, entry);
            entry = arrival;
          }
          if (step == STEPS)
            HS_EXPECT_EQ(arrival, y);
        }
    }
  }
}

/** @brief The noisy front varies across longitudes, including the last row on entry. */
inline void test_shader_crumble_front() {
  constexpr int W = 288, H = 144;
  using Rows = Scan::CrumbleRows<W, H>;
  Rows::Lut::init();
  const Rows clean(0.55f, 0.0f, 13u, true);
  const Rows incoming(0.55f, 0.65f, 13u, true);
  const Rows outgoing(0.55f, 0.65f, 13u);
  float earliest = H, latest = 0.0f;
  float outgoing_first = H, outgoing_last = 0.0f;
  for (int x = 0; x < W; ++x) {
    HS_EXPECT_EQ(clean.landing(x, H - 1), clean.landing(0, H - 1));
    const float front = incoming.landing(x, H - 1);
    HS_EXPECT_TRUE(front >= 0.0f && front < H - 1);
    earliest = std::min(earliest, front);
    latest = std::max(latest, front);
    float exit = H;
    for (int y = 0; y < H; ++y)
      exit = std::min(exit, outgoing.landing(x, y));
    HS_EXPECT_LT(exit, H);
    outgoing_first = std::min(outgoing_first, exit);
    outgoing_last = std::max(outgoing_last, exit);
  }
  HS_EXPECT_GT(latest - earliest, 10.0f);
  HS_EXPECT_GT(outgoing_last - outgoing_first, 10.0f);
}

/** @brief Crumble grains in clean free fall accelerate uniformly. */
inline void test_shader_crumble_acceleration() {
  constexpr int W = 32, H = 16, STEPS = 64, ROW = H / 2;
  const float origin = math::y_to_phi<H>(ROW) / math::PI_F;
  std::array<float, STEPS + 1> distance{};
  for (int step = 0; step <= STEPS; ++step) {
    const float t = static_cast<float>(step) / STEPS;
    const float landing = Scan::CrumbleRows<W, H>(t, 0.0f, 13u).landing(0, ROW);
    distance[step] =
        (landing < H ? math::y_to_phi<H>(landing) / math::PI_F : 1.0f) - origin;
  }
  int checked = 0;
  for (int i = 0; i + 3 <= STEPS; ++i) {
    if (distance[i] <= 0.0f || distance[i + 3] >= 1.0f - origin)
      continue;
    const float a = distance[i + 2] - 2.0f * distance[i + 1] + distance[i];
    const float b = distance[i + 3] - 2.0f * distance[i + 2] + distance[i + 1];
    HS_EXPECT_GT(a, 0.0f);
    HS_EXPECT_NEAR(a, b, 1e-6f);
    ++checked;
  }
  HS_EXPECT_GT(checked, 0);
}

/** @brief Melt samples the fractional latitudes mapped by the sheet. */
inline void test_shader_melt_coordinates() {
  constexpr int W = 32, H = 16;
  using Lut = math::TrigLUT<W, H>;
  Lut::init();
  const auto prepare = [](int) {
    return [](const math::Vector &v) {
      return Pixel(100, round_linear_channel(30000.0f * (1.0f + v.x)),
                   round_linear_channel(30000.0f * (1.0f + v.y)));
    };
  };
  for (float t : {0.15f, 0.30f, 0.50f, 0.75f}) {
    StubEffect fx(W, H);
    Canvas canvas(fx);
    const Scan::MeltRows<W, H> sheet(t, 0.75f, 13u);
    Scan::Shader::draw_columns<W, H>(canvas, prepare, sheet);
    for (int x = 0; x < W; ++x) {
      const auto stream = sheet.column(x);
      for (int y = 0; y < H; ++y) {
        if (!stream.contains(y))
          HS_EXPECT_TRUE(is_black(canvas(x, y)));
        else {
          const auto view =
              stream.source(y, Lut::cos_theta(x), Lut::sin_theta[x]);
          HS_EXPECT_TRUE(canvas(x, y) == prepare(x)(view));
        }
      }
    }
  }
}

/** @brief SSAA grids sample at the expected subpixel positions. */
inline void test_ssaa_grid_sample_positions() {
  constexpr int W = 32, H = 16;
  math::TrigLUT<W, H>::init();
  Scan::Shader::SsaaGrid<W, H> grid;
  for (int y = 0; y < H; ++y) {
    grid.set_row(y);
    for (int x = 0; x < W; ++x)
      for (int i = 0; i < 4; ++i) {
        const math::Vector expected = math::pixel_to_vector<W, H>(
            x + ((i & 1) ? -0.25f : 0.25f), y + ((i & 2) ? -0.25f : 0.25f));
        const math::Vector actual = grid.at(x, i);
        HS_EXPECT_NEAR(actual.x, expected.x, 1e-6f);
        HS_EXPECT_NEAR(actual.y, expected.y, 1e-6f);
        HS_EXPECT_NEAR(actual.z, expected.z, 1e-6f);
      }
  }
}

/** @brief Column-time samples composite over the destination with source alpha. */
inline void test_shader_column_times_over() {
  constexpr int W = 32, H = 16;
  const auto check = []<int SAMPLES>(float alpha) {
    StubEffect fx(W, H);
    Canvas c(fx);
    const Pixel background(4000, 20000, 32000), source(60000, 8000, 2000);
    for (int y = 0; y < H; ++y)
      for (int x = 0; x < W; ++x)
        c(x, y) = background;
    Scan::Shader::draw_column_times_over<W, H, SAMPLES>(
        c, [](int t) { return t; },
        [&](int t, int x) {
          HS_EXPECT_EQ(t, x % (W / 2));
          return [&](const math::Vector &) { return Color4(source, alpha); };
        });
    const Pixel expected = alpha == 0 ? background : Pixel(32000, 14000, 17000);
    for (int y = 0; y < H; ++y)
      for (int x = 0; x < W; ++x)
        HS_EXPECT_EQ(c(x, y), expected);
  };
  for (float alpha : {0.0f, 0.5f}) {
    check.template operator()<1>(alpha);
    check.template operator()<4>(alpha);
  }
}

/** @brief Opaque column-time samples match the scalar grid on both arms. */
inline void test_shader_column_times_over_positions() {
  constexpr int W = 32, H = 16;
  const auto check = []<int SAMPLES>() {
    StubEffect fx(W, H);
    Canvas canvas(fx);
    const auto shader = [](const math::Vector &v) {
      return Color4(Pixel(round_linear_channel(30000.0f * (1.0f + v.x)),
                          round_linear_channel(30000.0f * (1.0f + v.y)),
                          round_linear_channel(30000.0f * (1.0f + v.z))),
                    1.0f);
    };
    Scan::Shader::draw<W, H, SAMPLES>(canvas, shader);
    const auto expected = canvas_pixels<W, H>(canvas);
    std::fill_n(canvas.data(), W * H, Pixel(4000, 20000, 32000));
    Scan::Shader::draw_column_times_over<W, H, SAMPLES>(
        canvas, [](int t) { return t; }, [&](int, int) { return shader; });
    for (int i = 0; i < W * H; ++i)
      HS_EXPECT_LE(max_channel_gap(canvas(i), expected[i]), 1);
  };
  check.template operator()<1>();
  check.template operator()<4>();
}

/**
 * @brief Verifies the `draw*` and `walk_grid` entry points paint the columns the
 *        clip arc admits, with the values an unclipped draw produced.
 * @details Compared against the unclipped render filtered by XClip::clipped,
 * for the bands below.
 */
inline void test_shader_clip_arc_matches_predicate() {
  constexpr int W = 32, H = 16;

  auto positional = [](const math::Vector &v) {
    return Color4(Pixel(static_cast<uint16_t>((v.x * 0.5f + 0.5f) * 60000.0f),
                        static_cast<uint16_t>((v.z * 0.5f + 0.5f) * 60000.0f),
                        30000),
                  1.0f);
  };

  const struct Variant {
    const char *name;
    std::function<void(Canvas &)> draw;
  } variants[] = {
      {"column times over one tap",
       [&](Canvas &c) {
         Scan::Shader::draw_column_times_over<W, H, 1>(
             c, [](int t) { return t; }, [&](int, int) { return positional; });
       }},
      {"column times over four taps",
       [&](Canvas &c) {
         Scan::Shader::draw_column_times_over<W, H, 4>(
             c, [](int t) { return t; }, [&](int, int) { return positional; });
       }},
      {"scalar one tap",
       [&](Canvas &c) { Scan::Shader::draw<W, H, 1>(c, positional); }},
      {"scalar four taps",
       [&](Canvas &c) { Scan::Shader::draw<W, H, 4>(c, positional); }},
      {"fragment one tap",
       [&](Canvas &c) {
         Scan::Shader::draw<W, H, 1>(
             c,
             [&](const math::Vector &v, Fragment &f) {
               f.color = positional(v);
             },
             [](Fragment &f) { f.v0 = 1.0f; });
       }},
      {"fragment four taps",
       [&](Canvas &c) {
         Scan::Shader::draw<W, H, 4>(
             c,
             [&](const math::Vector &v, Fragment &f) {
               f.color = positional(v);
             },
             [](Fragment &f) { f.v0 = 1.0f; });
       }},
      {"cached coordinates",
       [&](Canvas &c) {
         Scan::Shader::draw_cached<W, H>(
             c,
             [&](const math::Vector &v, int x, int y) {
               const auto expected = math::pixel_to_vector<W, H>(x, y);
               HS_EXPECT_NEAR(v.x, expected.x, 1e-6f);
               HS_EXPECT_NEAR(v.y, expected.y, 1e-6f);
               HS_EXPECT_NEAR(v.z, expected.z, 1e-6f);
               return positional(v);
             },
             [](int) {});
       }},
      {"cached row preparation",
       [&](Canvas &c) {
         int row = -1;
         Scan::Shader::draw_cached<W, H>(
             c,
             [&](const math::Vector &v, int, int y) {
               HS_EXPECT_EQ(row, y);
               const Color4 color = positional(v);
               return color.color * color.alpha;
             },
             [&](int y) {
               HS_EXPECT_EQ(y, row + 1);
               row = y;
             });
         HS_EXPECT_EQ(row, H - 1);
       }},
      {"grid walk",
       [&](Canvas &c) {
         Scan::Shader::walk_grid<W, H>(
             c, [&](const math::Vector &center, const auto &grid, int x) {
               const Color4 color = positional(grid.at(x, 0));
               HS_EXPECT_NEAR(center.magnitude(), 1.0f, 1e-6f);
               return color.color * color.alpha;
             });
       }},
      {"grid draw",
       [&](Canvas &c) {
         Scan::Shader::draw_grid<W, H>(
             c, [](Fragment &) {},
             [&](Fragment &, const Scan::Shader::SsaaGrid<W, H> &grid, int x) {
               Color4 s = positional(grid.at(x, 0));
               return s.color * s.alpha;
             });
       }},
      {"column coordinates",
       [&](Canvas &c) {
         std::array<int, W> prepared{};
         std::array<int, W> shaded{};
         Scan::Shader::draw_columns<W, H>(c, [&](int x) {
           ++prepared[x];
           return [&, x, row = 0](const math::Vector &v) mutable {
             const auto expected = math::pixel_to_vector<W, H>(x, row++);
             HS_EXPECT_NEAR(v.x, expected.x, 1e-6f);
             HS_EXPECT_NEAR(v.y, expected.y, 1e-6f);
             HS_EXPECT_NEAR(v.z, expected.z, 1e-6f);
             ++shaded[x];
             return positional(v);
           };
         });
         for (int x = 0; x < W; ++x) {
           const bool visible = !c.clip().x_clip().clipped(x);
           HS_EXPECT_EQ(prepared[x], visible ? 1 : 0);
           HS_EXPECT_EQ(shaded[x], visible ? H : 0);
         }
       }},
      {"column pixels",
       [&](Canvas &c) {
         Scan::Shader::draw_columns<W, H>(c, [&](int) {
           return [&](const math::Vector &v) {
             const Color4 color = positional(v);
             return color.color * color.alpha;
           };
         });
       }},
      {"column times",
       [&](Canvas &c) {
         std::array<int, W / 2> prepared{};
         std::array<int, W / 2> bound{};
         std::array<int, W> shaded{};
         Scan::Shader::draw_column_times<W, H>(
             c,
             [&](int t) {
               ++prepared[t];
               return t;
             },
             [&](int t) {
               ++bound[t];
               return [&, t](int x) {
                 HS_EXPECT_EQ(t, x % (W / 2));
                 return [&, x, row = 0](const math::Vector &v) mutable {
                   const auto expected = math::pixel_to_vector<W, H>(x, row++);
                   HS_EXPECT_NEAR(v.x, expected.x, 1e-6f);
                   HS_EXPECT_NEAR(v.y, expected.y, 1e-6f);
                   HS_EXPECT_NEAR(v.z, expected.z, 1e-6f);
                   ++shaded[x];
                   return positional(v);
                 };
               };
             });
         const auto xc = c.clip().x_clip();
         for (int x = 0; x < W; ++x)
           HS_EXPECT_EQ(shaded[x], xc.clipped(x) ? 0 : H);
         for (int t = 0; t < W / 2; ++t) {
           HS_EXPECT_EQ(prepared[t],
                        xc.clipped(t) && xc.clipped(t + W / 2) ? 0 : 1);
           HS_EXPECT_EQ(bound[t], prepared[t]);
         }
       }},
  };

  auto render = [&](const Variant &variant, int x0, int x1, int margin) {
    return render_stub_frame<W, H>(
        [&](StubEffect &fx) {
          fx.set_clip(0, H, x0, x1);
          fx.set_margin(margin);
        },
        [&](auto &, Canvas &canvas) { variant.draw(canvas); });
  };

  struct Band {
    int x0, x1, margin;
  };
  // Plain arc, wrapping margin, single column, arc ending at the seam.
  const Band BANDS[] = {{8, 20, 2}, {0, 10, 3}, {3, 4, 0}, {W - 3, W, 0}};

  for (const auto &variant : variants) {
    HS_CONTEXT(variant.name);
    const auto reference = render(variant, 0, W, 0);
    size_t painted = 0;
    for (const Pixel &p : reference)
      painted += p.b == 30000;
    HS_EXPECT_EQ(painted, static_cast<size_t>(W * H));

    for (const Band &b : BANDS) {
      HS_CONTEXT("band", b.x0, b.margin);
      ClipRegion cr;
      cr.w = W;
      cr.h = H;
      cr.y_end = H;
      cr.x_start = b.x0;
      cr.x_end = b.x1;
      cr.margin = b.margin;
      const ClipRegion::XClip xc = cr.x_clip();
      HS_EXPECT_TRUE(xc.active);

      const auto got = render(variant, b.x0, b.x1, b.margin);
      for (int y = 0; y < H; ++y)
        for (int x = 0; x < W; ++x) {
          HS_CONTEXT("px", x, y);
          // Outside the arc the canvas keeps the frame clear.
          const Pixel expected =
              xc.clipped(x) ? Pixel(0, 0, 0) : reference[y * W + x];
          HS_EXPECT_EQ(got[y * W + x], expected);
        }
    }
  }
}

/**
 * @brief walk_grid and draw_grid write exactly the columns that the clip arc
 *        and the render-x window both admit, on both arms, in ascending order.
 */
inline void test_shader_render_x_window_matches_predicate() {
  constexpr int W = 32, H = 16, HALF = W / 2;
  auto positional = [](const math::Vector &v) {
    return Pixel(static_cast<uint16_t>((v.x * 0.5f + 0.5f) * 60000.0f),
                 static_cast<uint16_t>((v.z * 0.5f + 0.5f) * 60000.0f), 30000);
  };
  auto render = [&](bool fragments, const ClipRegion &cr,
                    const Spacetime::TimeWindow &window) {
    return render_stub_frame<W, H>(
        [&](StubEffect &fx) {
          fx.set_clip(0, H, cr.x_start, cr.x_end);
          fx.set_margin(cr.margin);
        },
        [&](auto &, Canvas &c) {
          auto draw = [&] {
            if (fragments)
              Scan::Shader::draw_grid<W, H>(
                  c, [](Fragment &) {},
                  [&](Fragment &, const Scan::Shader::SsaaGrid<W, H> &grid,
                      int x) { return positional(grid.at(x, 0)); });
            else
              Scan::Shader::walk_grid<W, H>(
                  c, [&](const math::Vector &, const auto &grid, int x) {
                    return positional(grid.at(x, 0));
                  });
          };
          if (window.active) {
            TimeWindowScope scope(c, window.begin, window.end);
            HS_EXPECT_EQ(c.time_window().begin, window.begin);
            HS_EXPECT_EQ(c.time_window().end, window.end);
            draw();
          } else {
            draw();
          }
          HS_EXPECT_FALSE(c.time_window().active);
        });
  };

  struct Band {
    int x0, x1, margin;
  };
  const Band BANDS[] = {{0, W, 0}, {8, 20, 2}, {0, 10, 3}, {W - 3, W, 0}};
  const Spacetime::TimeWindow WINDOWS[] = {{0, HALF, true}, {0, 5, true},
                                           {5, 11, true},   {11, HALF, true},
                                           {7, 7, true},    {0, 0, false}};

  for (bool fragments : {false, true}) {
    HS_CONTEXT("draw_grid", fragments);
    ClipRegion full;
    full.w = W;
    full.h = H;
    full.y_end = H;
    full.x_end = W;
    full.margin = 0;
    const auto reference = render(fragments, full, {});
    for (const Band &b : BANDS) {
      ClipRegion cr = full;
      cr.x_start = b.x0;
      cr.x_end = b.x1;
      cr.margin = b.margin;
      const ClipRegion::XClip xc = cr.x_clip();
      for (const Spacetime::TimeWindow &window : WINDOWS) {
        HS_CONTEXT("band", b.x0, b.margin);
        HS_CONTEXT("window", window.begin, window.end);
        auto admitted = [&](int x) {
          return !xc.clipped(x) &&
                 (!window.active ||
                  (x % HALF >= window.begin && x % HALF < window.end));
        };
        std::vector<int> walked;
        Scan::walk_window_columns<W>(xc, window,
                                     [&](int x) { walked.push_back(x); });
        std::vector<int> expected_walk;
        for (int x = 0; x < W; ++x)
          if (admitted(x))
            expected_walk.push_back(x);
        HS_EXPECT(walked == expected_walk,
                  "a windowed walk visits each admitted column once, in order");

        const auto got = render(fragments, cr, window);
        for (int y = 0; y < H; ++y)
          for (int x = 0; x < W; ++x) {
            HS_CONTEXT("px", x, y);
            const Pixel expected =
                admitted(x) ? reference[y * W + x] : Pixel(0, 0, 0);
            HS_EXPECT_EQ(got[y * W + x], expected);
          }
      }
    }
  }
}

/**
 * @brief simulate_in_slabs shades each slab's columns, on both arms, after
 *        the substeps that end its share of the frame, and shades once after
 *        all substeps with temporal sampling disabled.
 */
inline void test_simulate_in_slabs_orders_substeps_and_columns() {
  constexpr int W = 48, H = 4, SUBSTEPS = 6, SLABS = 3;
  for (bool enabled : {true, false}) {
    HS_CONTEXT("temporal sampling", enabled);
    const ScopedTemporalSampling sampling(enabled);
    hs_test::StubEffect fx(W, H);
    fx.set_clip(0, H, 5, 43);
    const ClipRegion::XClip xc = fx.clip().x_clip();
    int substeps = 0, shades = 0;
    {
      Canvas canvas(fx);
      Spacetime::simulate_in_slabs<SUBSTEPS, SLABS>(
          canvas, [&](int n) { substeps += n; },
          [&] {
            ++shades;
            Scan::Shader::walk_grid<W, H>(
                canvas, [&](const math::Vector &, const auto &, int) {
                  return Pixel(static_cast<uint16_t>(substeps), 0, 1);
                });
          });
      HS_EXPECT_FALSE(canvas.time_window().active);
    }
    fx.advance_display();
    HS_EXPECT_EQ(substeps, SUBSTEPS);
    HS_EXPECT_EQ(shades, enabled ? SLABS : 1);
    for (int x = 0; x < W; ++x) {
      HS_CONTEXT("column", x);
      const int slab =
          static_cast<int>(Spacetime::SamplingSurface<W>::time(x) * SLABS);
      const int expected = xc.clipped(x) ? 0
                           : enabled     ? (slab + 1) * SUBSTEPS / SLABS
                                         : SUBSTEPS;
      for (int y = 0; y < H; ++y)
        HS_EXPECT_EQ(static_cast<int>(fx.get_pixel(x, y).r), expected);
    }
  }
}

} // namespace hs_test::scan_tests
