/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file test_shapeshifter_surface.h
 * @brief Column-time and edge-mask parity for the continuous star preset. */

#include "tests/shapeshifter_oracle/context.h"
#include "tests/test_radial_surface.h"

namespace hs_test::shapeshifter_oracle_tests {

inline constexpr int RESET_POSE_FRAME = 77;
inline constexpr int SHIPPING_POSE_FRAME = 410;

/** @brief Seeds the natural ShapeShifter replay and its clock. */
inline void replay_seed() {
  reset_globals();
  hs::seed_effect_stream(hs::effect_seed_key<OracleEffect>("ShapeShifter"));
  hs::set_mock_time(0, 0);
}
/** @brief Sets a one-based frame's 62.5 ms replay clock. @param frame Frame number. */
inline void replay_time(int frame) {
  hs::set_mock_time((frame - 1) * 62500ul / 1000, (frame - 1) * 62500ul);
}
/** @brief Advances replay state and renders an optional frozen view.
 * @tparam Draw Frozen-view callback.
 * @param effect Replay effect.
 * @param frame One-based replay frame.
 * @param draw Receives the live frame canvas. */
template <typename Draw>
inline void replay_frame(OracleEffect &effect, int frame, Draw draw) {
  replay_time(frame);
  {
    Canvas canvas(effect);
    ShapeShifterWhiteBox::replay_step(effect, canvas);
    draw(canvas);
  }
  effect.advance_display();
}
/** @brief Advances one replay frame without rendering a view.
 * @param effect Replay effect.
 * @param frame One-based replay frame. */
inline void replay_frame(OracleEffect &effect, int frame) {
  replay_frame(effect, frame, [](Canvas &) {});
}
/** @brief Last frame belonging to the complete natural first-preset visit. */
inline constexpr int NATURAL_P1_FRAMES =
    ShapeShifterWhiteBox::preset_dwell_frames() +
    ShapeShifterWhiteBox::preset_segue_frames() / 2 - 1;

struct SurfaceMotionCase {
  math::Quaternion start;               ///< Frame-start orientation.
  math::Quaternion end;                 ///< Frame-end orientation.
  float phase = 0.37f;                  ///< Frame-end waveform phase, turns.
  float amplitude = 1.0f;               ///< Radial twist amplitude.
  float step = 0.016f;                  ///< Waveform advance, turns.
  const char *name = "surface fixture"; ///< Diagnostic label.
};

/** @brief Dense star state used by the surface oracles.
 * @return P1 geometry at a fixture brightness. */
inline OracleState surface_state() {
  OracleState state;
  state.shape = OracleEffect::ShapeType::PLANAR_STAR;
  state.count = 288;
  state.sides = 7;
  state.spacing = OracleEffect::RadiusSpacing::SCREEN_BALANCED;
  state.alpha = 0.625f;
  return state;
}

/** @brief Replays the preset-reset trajectory to a frozen pose.
 * @return Captured frame endpoints and waveform phase. */
inline SurfaceMotionCase surface_reset_pose() {
  replay_seed();
  SurfaceMotionCase pose;
  {
    OracleEffect effect;
    effect.init();
    effect.profile_select_preset(0);
    effect.set_clip(0, ORACLE_H / 2, 0, ORACLE_W / 2);
    for (int frame = 1; frame <= RESET_POSE_FRAME; ++frame) {
      replay_frame(effect, frame);
    }
    pose.start = ShapeShifterWhiteBox::orientation(effect).sample(0.0f);
    pose.end = ShapeShifterWhiteBox::orientation(effect).get();
    pose.phase = ShapeShifterWhiteBox::phase(effect);
    pose.step = ShapeShifterWhiteBox::twist_step(effect);
  }
  Timeline().clear();
  hs::clear_mock_time();
  return pose;
}

/** @brief Fixed pose and twist endpoints for the surface oracles.
 * @return Sweep endpoints and waveform state. */
inline SurfaceMotionCase surface_fixture_motion() {
  SurfaceMotionCase fixture;
  fixture.start = math::make_rotation(math::X_AXIS, .27f);
  fixture.end =
      math::make_rotation(math::Vector(.2f, 1, .1f).normalized(), .03f) *
      fixture.start;
  return fixture;
}

/** @brief Sets the pose and twist sampled by the surface kernel.
 * @param effect Effect whose history is set.
 * @param pose Sweep endpoints and waveform state. */
inline void apply_surface_motion(OracleEffect &effect,
                                 const SurfaceMotionCase &pose) {
  auto &orientation = ShapeShifterWhiteBox::orientation(effect);
  orientation.set(pose.start);
  orientation.push(pose.end);
  ShapeShifterWhiteBox::set_twist(effect, pose.phase, pose.step);
}

inline std::vector<float> surface_kernel_motion(const SurfaceMotionCase &pose,
                                                bool timed, float fraction,
                                                float displacement,
                                                OracleClip clip = {}) {
  reset_globals();
  std::vector<float> out;
  {
    OracleEffect effect;
    effect.init();
    auto state = surface_state();
    state.phase = pose.phase;
    state.amplitude = pose.amplitude;
    ShapeShifterWhiteBox::configure(effect, state);
    apply_surface_motion(effect, pose);
    if (!timed) {
      auto &orientation = ShapeShifterWhiteBox::orientation(effect);
      const auto frozen = orientation.sample(fraction);
      orientation.set(frozen);
      ShapeShifterWhiteBox::set_twist(
          effect, pose.phase - pose.step * (1 - fraction), 0);
    }
    if (timed || fraction == 1) {
      effect.set_clip(clip.y0, clip.y1, clip.x0, clip.x1);
      {
        Canvas canvas(effect);
        ShapeShifterWhiteBox::surface_kernel(effect, canvas, timed, nullptr,
                                             displacement);
      }
      effect.advance_display();
      out = capture_mean_channel<ORACLE_W, ORACLE_H>(effect);
    } else {
      const int column = Spacetime::surface_column(fraction, ORACLE_W);
      out.resize(ORACLE_W * ORACLE_H);
      for (int x : {column, column + ORACLE_W / 2}) {
        effect.set_clip(0, ORACLE_H, x, x + 1);
        {
          Canvas canvas(effect);
          ShapeShifterWhiteBox::surface_kernel(effect, canvas, false, nullptr,
                                               displacement);
        }
        effect.advance_display();
        for (int y = 0; y < ORACLE_H; ++y) {
          const auto p = effect.get_pixel(x, y);
          out[y * ORACLE_W + x] = (float(p.r) + p.g + p.b) / (3 * 65535);
        }
      }
    }
  }
  Timeline().clear();
  return out;
}

/** @brief Stitched clip tiles equal the full frame in both sampling modes. */
inline void test_surface_clips() {
  const auto pose = surface_reset_pose();
  for (bool timed : {false, true}) {
    const auto full = surface_kernel_motion(pose, timed, 1, 0);
    std::vector<float> stitched(full.size());
    for (int y = 0; y < ORACLE_H; y += ORACLE_H / 2)
      for (int x = 0; x < ORACLE_W; x += ORACLE_W / 2) {
        const OracleClip clip{y, y + ORACLE_H / 2, x, x + ORACLE_W / 2};
        const auto tile = surface_kernel_motion(pose, timed, 1, 0, clip);
        for (int row = y; row < y + ORACLE_H / 2; ++row)
          for (int column = x; column < x + ORACLE_W / 2; ++column)
            stitched[row * ORACLE_W + column] = tile[row * ORACLE_W + column];
      }
    HS_EXPECT_EQ(stitched, full);
  }
}

/**
 * @brief Timed surface output stays within bidirectional frozen-column seam
 * budgets.
 */
inline void test_surface_seams() {
  const auto fixture = surface_fixture_motion();
  auto zero = fixture;
  zero.step = 0;
  zero.amplitude = 0;
  zero.name = "surface zero twist";
  auto reset = surface_reset_pose();
  reset.name = "surface reset";
  auto reversed = fixture;
  reversed.start = fixture.end;
  reversed.end = fixture.start;
  reversed.step = -fixture.step;
  reversed.name = "surface reverse";
  for (auto pose : {fixture, reversed, zero, reset})
    seam_compare_render<ORACLE_W, ORACLE_H>(
        [&](bool timed, float t, float displacement) {
          return surface_kernel_motion(pose, timed, t, displacement);
        },
        pose.name, {.bidirectional = true});
}

/** @brief Star family swept by the contour definition over one hemisphere. */
struct ContourSweepReference {
  /** @brief Knot spans over the hemisphere's radius fractions. */
  static constexpr int SPANS = 96;
  using Knot = radial_surface_tests::Surface::Knot; ///< Similarity knot.
  std::array<Knot, SPANS + 1> knots; ///< Stars ordered from pole to equator.
  math::Basis corners;               ///< Contour corner frame.
  bool far;                          ///< Whether the radii pass the equator.

  /** @brief Evaluates the contour definition at every knot.
   * @param state Waveform, orientation and twist sense.
   * @param far Whether the hemisphere lies past the equator. */
  ContourSweepReference(const OracleState &state, bool far)
      : corners(math::get_antipode(
                    math::make_basis(state.orientation, math::X_AXIS),
                    far ? 1.5f : 0.5f)
                    .first),
        far(far) {
    for (int i = 0; i <= SPANS; ++i) {
      const float q = 0.5f * i / SPANS;
      const float turn = ShapeShifterWhiteBox::Layout::phase_sign_contour(
                             state.opposite, far ? 1.5f : 0.5f) *
                         state.amplitude *
                         ShapeShifterWhiteBox::evaluate(
                             state.function, radius_t(q) + state.phase);
      knots[i] = radial_surface_tests::polar_knot<Knot>(
          math::PI_F * ShapeShifterWhiteBox::screen_balanced_radius_t(q), turn);
    }
  }

  /** @brief Contour radius fraction at a pole distance fraction.
   * @param q Distance fraction from the nearer pole, in [0, 0.5].
   * @return Pole-to-pole radius fraction. */
  float radius_t(float q) const { return far ? 1.0f - q : q; }

  /** @brief Finds the innermost star through a direction.
   * @param p Unit direction in this hemisphere.
   * @param sides Star tip count.
   * @return Pole distance fraction, or -1 for an uncovered direction. */
  double arrival(const math::Vector &p, int sides) const {
    const double x = math::dot(p, corners.u), y = math::dot(p, corners.w);
    const double sine = std::hypot(x, y);
    const double scale =
        sine > 0.0 ? std::atan2(sine, double(math::dot(p, corners.v))) / sine
                   : 1.0;
    const double hit = radial_surface_tests::reference_hit(
        {x * scale, y * scale}, knots, sides, Plot::STAR_INNER_RATIO);
    return hit < 0.0 ? -1.0 : 0.5 * hit / SPANS;
  }
};

/** @brief The still surface draws the first contour through each pixel, with
 *  the contour stack's twist sense in both hemispheres. */
inline void test_surface_matches_contour_definition() {
  constexpr float TOLERANCE = 0.005f * 65535.0f;
  constexpr double MAX_FOOTPRINT_STEP = 0.02;
  const auto direction = [](float x, float y) {
    const float theta = x * math::RADIANS_PER_COLUMN<ORACLE_W>;
    const float phi = y * math::RADIANS_PER_ROW<ORACLE_H>;
    return math::Vector(sinf(phi) * cosf(theta), cosf(phi),
                        sinf(phi) * sinf(theta));
  };
  const auto pose = surface_fixture_motion();
  for (bool opposite : {false, true}) {
    HS_CONTEXT(opposite ? "opposite" : "mirrored");
    auto state = surface_state();
    state.phase = pose.phase;
    state.amplitude = pose.amplitude;
    state.orientation = pose.end;
    state.opposite = opposite;
    auto reversed = state;
    reversed.opposite = !opposite;
    const ContourSweepReference hemispheres[]{{state, false}, {state, true}};
    const ContourSweepReference reversed_far(reversed, true);
    int compared[2]{}, reversed_differs = 0;
    render_oracle_frame(state, [&](OracleEffect &effect, Canvas &canvas) {
      ShapeShifterWhiteBox::surface_kernel(effect, canvas, false);
      const auto &palette = ShapeShifterWhiteBox::palette(effect);
      const float opacity =
          state.alpha * ShapeShifterWhiteBox::preset_opacity(effect);
      const auto error = [&](const ContourSweepReference &reference, double q,
                             const Pixel &actual) {
        const Color4 color =
            q < 0.0 ? Color4(Pixel(0, 0, 0), 0.0f)
                    : palette.get(reference.radius_t(static_cast<float>(q)));
        const float weight = color.alpha * opacity;
        return std::max({fabsf(actual.r - color.color.r * weight),
                         fabsf(actual.g - color.color.g * weight),
                         fabsf(actual.b - color.color.b * weight)});
      };
      for (int y = 3; y < ORACLE_H - 2; y += 6)
        for (int x = 0; x < ORACLE_W; x += 7) {
          const auto center = direction(x, y);
          const bool far = math::dot(center, hemispheres[0].corners.v) < 0.0f;
          const auto &reference = hemispheres[far];
          const double q = reference.arrival(center, state.sides);
          bool crosses_edge = false;
          for (float dx : {-0.5f, 0.5f})
            for (float dy : {-0.5f, 0.5f}) {
              const double corner =
                  reference.arrival(direction(x + dx, y + dy), state.sides);
              crosses_edge |= (corner < 0.0) != (q < 0.0) ||
                              std::abs(corner - q) > MAX_FOOTPRINT_STEP;
            }
          if (crosses_edge)
            continue;
          ++compared[far];
          HS_EXPECT_LE(error(reference, q, canvas(x, y)), TOLERANCE);
          if (far)
            reversed_differs +=
                error(reversed_far, reversed_far.arrival(center, state.sides),
                      canvas(x, y)) > TOLERANCE;
        }
    });
    std::printf("  surface contours opposite=%d near=%d far=%d reversed=%d\n",
                int(opposite), compared[0], compared[1], reversed_differs);
    HS_EXPECT_GT(compared[0], 100);
    HS_EXPECT_GT(compared[1], 100);
    HS_EXPECT_GT(reversed_differs, 100);
  }
}

inline void surface_mask_case(OracleEffect &effect, const char *name) {
  for (bool timed : {false, true})
    for (bool board : {false, true}) {
      effect.set_clip(0, board ? ORACLE_H / 2 : ORACLE_H, 0,
                      board ? ORACLE_W / 2 : ORACLE_W);
      OracleFrame images[2];
      for (bool mask : {false, true}) {
        Scan::SurfaceAreaStats stats;
        Scan::RadialChartWork::footprints = 0;
        {
          Canvas canvas(effect);
          ShapeShifterWhiteBox::surface_kernel(effect, canvas, timed, &stats, 0,
                                               mask);
        }
        HS_EXPECT_EQ(Scan::RadialChartWork::footprints,
                     mask ? stats.mask_hits : stats.pixels);
        effect.advance_display();
        hs_test::capture_frame<ORACLE_W, ORACLE_H>(effect, images[mask].pixels);
        if (mask) {
          std::printf(
              "SURFACE_MASK %s timed=%d board=%d pixels=%llu hits=%llu edges=%llu intervals=%llu max=%d prepares=%llu candidates=%llu pieces=%llu writes=%llu\n",
              name, int(timed), int(board),
              static_cast<unsigned long long>(stats.pixels),
              static_cast<unsigned long long>(stats.mask_hits),
              static_cast<unsigned long long>(stats.edge_pixels),
              static_cast<unsigned long long>(stats.intervals),
              stats.max_intervals,
              static_cast<unsigned long long>(stats.mask_prepares),
              static_cast<unsigned long long>(stats.mask_candidates),
              static_cast<unsigned long long>(stats.mask_pieces),
              static_cast<unsigned long long>(stats.mask_row_writes));
          HS_EXPECT_GT(stats.mask_hits, 0ull);
          HS_EXPECT_LE(stats.mask_hits * 5, stats.pixels * 3);
          HS_EXPECT_GT(stats.edge_pixels, 0ull);
        }
      }
      const auto difference =
          compare_buffers(images[0].pixels, images[1].pixels);
      std::printf("SURFACE_MASK_DIFF %s timed=%d board=%d pixels=%zu\n", name,
                  int(timed), int(board), difference.different_pixels);
      HS_EXPECT_EQ(difference.coverage_mismatches, size_t{0});
      HS_EXPECT_LE(difference.max_absolute_error,
                   uint32_t{hs_test::FAST_MATH_CODE_SLACK});
    }
}

/** @brief Mask pruning preserves every rendered channel at all three poses. */
inline void test_surface_mask_parity() {
  reset_globals();
  {
    OracleEffect effect;
    effect.init();
    const auto pose = surface_fixture_motion();
    auto state = surface_state();
    state.phase = pose.phase;
    state.clip = {0, ORACLE_H, 0, ORACLE_W};
    ShapeShifterWhiteBox::configure(effect, state);
    apply_surface_motion(effect, pose);
    surface_mask_case(effect, "fixture");
  }
  Timeline().clear();
  for (bool reset : {false, true}) {
    replay_seed();
    {
      OracleEffect effect;
      effect.init();
      if (reset)
        effect.profile_select_preset(0);
      const int last = reset ? RESET_POSE_FRAME : SHIPPING_POSE_FRAME;
      for (int frame = 1; frame <= last; ++frame) {
        replay_frame(effect, frame);
      }
      surface_mask_case(effect, reset ? "reset pose" : "shipping pose");
    }
    Timeline().clear();
  }
  hs::clear_mock_time();
}

/** @brief Surface-compatible geometry reaches the continuous surface renderer
 * at preset indices 0 and 1. */
inline void test_surface_preset_dispatch() {
  auto state = surface_state();
  const auto pose = surface_reset_pose();
  const auto moving = [pose](OracleEffect &effect) {
    apply_surface_motion(effect, pose);
  };
  for (size_t preset : {size_t{0}, size_t{1}}) {
    state.preset_index = preset;
    const auto comparison = compare_renders(
        state,
        [moving](OracleEffect &effect, Canvas &canvas) {
          moving(effect);
          const ScopedTemporalSampling sampling(true);
          ShapeShifterWhiteBox::render_candidate(effect, canvas);
        },
        [moving](OracleEffect &effect, Canvas &canvas) {
          moving(effect);
          const ScopedTemporalSampling sampling(true);
          ShapeShifterWhiteBox::surface_kernel(effect, canvas, true);
        });
    HS_EXPECT_EQ(comparison.error.different_pixels, size_t{0});
    HS_EXPECT_GT(frame_energy(comparison.candidate), uint64_t{0});
    const auto frozen = render_oracle_frame(
        state, [moving](OracleEffect &effect, Canvas &canvas) {
          moving(effect);
          const ScopedTemporalSampling sampling(true);
          ShapeShifterWhiteBox::surface_kernel(effect, canvas, false);
        });
    HS_EXPECT_GT(compare_buffers(comparison.candidate.pixels, frozen.pixels)
                     .different_pixels,
                 size_t{0});
  }
}

/** @brief P1 shows zero isolated dark pixels and exact tile parity. */
inline void test_surface_lobe_outliers() {
  size_t outliers = 0;
  replay_seed();
  {
    OracleEffect effect;
    effect.init();
    for (int frame = 1; frame <= NATURAL_P1_FRAMES; ++frame) {
      replay_frame(effect, frame);
      for (bool timed : {false, true}) {
        OracleFrame full;
        for (int tile = -1; tile < 4; ++tile) {
          const int x0 = tile < 0 ? 0 : (tile % 2) * (ORACLE_W / 2);
          const int y0 = tile < 0 ? 0 : (tile / 2) * ORACLE_H / 2;
          const int x1 = tile < 0 ? ORACLE_W : x0 + ORACLE_W / 2;
          const int y1 = tile < 0 ? ORACLE_H : y0 + ORACLE_H / 2;
          effect.set_clip(y0, y1, x0, x1);
          {
            Canvas canvas(effect);
            ShapeShifterWhiteBox::surface_kernel(effect, canvas, timed);
          }
          effect.advance_display();
          OracleFrame image;
          hs_test::capture_frame<ORACLE_W, ORACLE_H>(effect, image.pixels);
          if (tile < 0)
            full = image;
          else {
            size_t different = 0;
            for (int y = y0; y < y1; ++y)
              for (int x = x0; x < x1; ++x) {
                const auto a = image.pixels[y * ORACLE_W + x];
                const auto b = full.pixels[y * ORACLE_W + x];
                different += a.r != b.r || a.g != b.g || a.b != b.b;
              }
            HS_EXPECT_EQ(different, size_t{0});
          }
          auto energy = [&](int x, int y) {
            const auto p = image.pixels[y * ORACLE_W + x];
            return float(p.r) + p.g + p.b;
          };
          for (int y = y0 + 1; y < y1 - 1; ++y)
            for (int x = x0 + 1; x < x1 - 1; ++x) {
              const float center = energy(x, y);
              const float low = std::min({energy(x - 1, y), energy(x + 1, y),
                                          energy(x, y - 1), energy(x, y + 1)});
              const float high = std::max({energy(x - 1, y), energy(x + 1, y),
                                           energy(x, y - 1), energy(x, y + 1)});
              if (low > 2000 && center < .5f * low && high < 1.5f * low) {
                ++outliers;
                std::printf(
                    "LOBE frame=%d timed=%d tile=%d x=%d y=%d center=%g low=%g high=%g\n",
                    frame, int(timed), tile, x, y, center, low, high);
              }
            }
        }
      }
      if (frame % 16 == 0)
        std::printf("LOBE_PROGRESS %d\n", frame);
    }
  }
  Timeline().clear();
  hs::clear_mock_time();
  HS_EXPECT_EQ(outliers, size_t{0});
  std::printf("LOBE_OUTLIERS %zu\n", outliers);
}

/** @brief Counts production AA pixels darker than their footprint's dense
 *         minimum. */
struct SurfaceFootprintAudit {
  using Surface = ShapeShifterWhiteBox::Surface; ///< Production family.
  using AA = Scan::RadialSurfaceEdgeAA<Surface>; ///< Production integrator.
  size_t count = 0;   ///< Pixels below the footprint minimum.
  size_t samples = 0; ///< Observed AA pixels.
  size_t paths[16]{}; ///< Color paths of those pixels.

  /** @brief Compares an actual production pixel with dense first arrivals.
   * @param sample Prepared family, shader and output.
   * @param data Frame accumulator. */
  static void inspect(const AA::Observation &sample, void *data) {
    auto &audit = *static_cast<SurfaceFootprintAudit *>(data);
    ++audit.samples;
    const auto &surface = sample.surface;
    const auto p = sample.p, dx = sample.dx, dy = sample.dy;
    auto energy = [](Scan::SurfaceColor c) { return c.r + c.g + c.b; };
    const float actual = energy(sample.color);
    float minimum = INFINITY;
    auto scan = [&](int samples) {
      for (int v = 0; v <= samples; ++v)
        for (int u = 0; u <= samples; ++u) {
          const float u_value = float(u) / samples - .5f,
                      v_value = float(v) / samples - .5f;
          const Surface::Point q{p.x + u_value * dx.x + v_value * dy.x,
                                 p.y + u_value * dx.y + v_value * dy.y};
          const auto hit = surface.sample<false, true, false>(
              q, Scan::radial_atan2(q.y, q.x));
          minimum = std::min(
              minimum,
              hit.found() ? energy(sample.shade(sample.shader, hit)) : 0.0f);
        }
    };
    scan(8);
    if (actual + 3 < minimum)
      scan(16);
    if (actual + 3 < minimum)
      scan(64);
    if (actual + 3 < minimum) {
      ++audit.count;
      ++audit.paths[sample.path];
    }
  }
};

/** @brief Production AA never falls below the footprint minimum across the full
 *         natural P1 visit. */
inline void test_surface_footprint_darkening() {
  using AA = SurfaceFootprintAudit::AA;
  replay_seed();
  size_t total = 0;
  {
    OracleEffect effect;
    effect.init();
    for (int frame = 1; frame <= NATURAL_P1_FRAMES; ++frame) {
      effect.set_clip(0, ORACLE_H / 2, 0, ORACLE_W / 2);
      replay_frame(effect, frame);
      HS_EXPECT_EQ(ShapeShifterWhiteBox::preset_index(effect), size_t{0});
      effect.set_clip(0, ORACLE_H, 0, ORACLE_W);
      SurfaceFootprintAudit audit;
      SurfaceFootprintAudit::AA::observer = &SurfaceFootprintAudit::inspect;
      SurfaceFootprintAudit::AA::observer_data = &audit;
      {
        Canvas canvas(effect);
        ShapeShifterWhiteBox::surface_kernel(effect, canvas, true);
      }
      HS_EXPECT_GT(audit.samples, size_t{0});
      SurfaceFootprintAudit::AA::observer = nullptr;
      SurfaceFootprintAudit::AA::observer_data = nullptr;
      effect.advance_display();
      std::printf(
          "DARK_FRAME %d %zu tip=%zu corner=%zu offset=%zu terminal=%zu\n",
          frame, audit.count, audit.paths[AA::TIP_PATH],
          audit.paths[AA::CORNER_PATH], audit.paths[AA::OFFSET_PATH],
          audit.paths[AA::TERMINAL_PATH | AA::TIP_PATH] +
              audit.paths[AA::TERMINAL_PATH | AA::CORNER_PATH] +
              audit.paths[AA::TERMINAL_PATH | AA::OFFSET_PATH]);
      std::fflush(stdout);
      total += audit.count;
    }
  }
  Timeline().clear();
  hs::clear_mock_time();
  std::printf("DARK_TOTAL %zu frames=%d\n", total, NATURAL_P1_FRAMES);
  HS_EXPECT_EQ(total, size_t{0});
}

/** @brief The Amplitude slider maximum fits the production arena partition. */
inline void test_surface_max_amplitude() {
  auto state = surface_state();
  state.amplitude = ShapeShifterWhiteBox::AMPLITUDE_MAX;
  state.phase = .37f;
  state.clip = {0, ORACLE_H / 2, 0, ORACLE_W / 2};
  state.orientation = math::make_rotation(math::X_AXIS, .27f);
  for (bool timed : {false, true}) {
    const auto image =
        render_oracle_frame(state, [&](OracleEffect &effect, Canvas &canvas) {
          const ScopedTemporalSampling sampling(timed);
          scratch_arena_a.reset_high_water_mark();
          scratch_arena_b.reset_high_water_mark();
          ShapeShifterWhiteBox::render_candidate(effect, canvas);
        });
    const auto a = scratch_arena_a.get_high_water_mark();
    const auto b = scratch_arena_b.get_high_water_mark();
    HS_EXPECT_GT(frame_energy(image), uint64_t{0});
    HS_EXPECT_GT(a, size_t{0});
    HS_EXPECT_GT(b, size_t{0});
    HS_EXPECT_EQ(scratch_arena_a.get_capacity(),
                 ShapeShifterWhiteBox::SURFACE_SCRATCH_A_BYTES);
    HS_EXPECT_EQ(scratch_arena_b.get_capacity(),
                 ShapeShifterWhiteBox::SURFACE_SCRATCH_B_BYTES);
    std::printf("  surface amplitude%g timed=%d scratch_a=%zu scratch_b=%zu\n",
                state.amplitude, int(timed), a, b);
  }
}

} // namespace hs_test::shapeshifter_oracle_tests
