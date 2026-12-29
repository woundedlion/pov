/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 *
 * Per-module fixture that restores process-global state via `reset_globals()`.
 */
#pragma once

#include "core/animation/animation.h"
#include "core/math/4dmath.h"
#include "core/memory.h"
#include "core/platform/build_features.h"
#include "core/platform/platform.h"
#include "core/platform/rng.h"
#include "core/platform/test_watchdog.h"
#include "core/render/canvas.h"
#include "core/render/render_policy.h"
#include "tests/test_harness.h"

#include <algorithm>
#include <cmath>
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <span>
#include <string>
#include <string_view>

namespace hs_test {

/** @brief Render capabilities match the production firmware. */
inline constexpr bool PRODUCTION_RENDER_CAPABILITIES =
    !(HS_ENABLE_TEST_HOOKS || HS_ENABLE_TEST_ORACLES ||
      HS_ENABLE_STRUCTURAL_AUDITS || HS_ENABLE_PARAM_GUI_BRIDGE ||
      HS_ENABLE_EFFECT_REGISTRY || HS_ENABLE_EFFECT_CONTROL_API ||
      HS_ENABLE_CHAIN_INTERPRETER);

/**
 * @brief Parses a shard selector of the form "k/N".
 * @param spec Selector text.
 * @param max_count Largest accepted shard count.
 * @param index Parsed zero-based shard index.
 * @param count Parsed shard count.
 * @return Whether the selector is valid.
 */
inline bool parse_shard_fraction(const char *spec, int max_count, int &index,
                                 int &count) {
  if (!spec)
    return false;
  const std::string_view selector(spec);
  const auto slash = selector.find('/');
  int parsed_index, parsed_count;
  if (slash == std::string_view::npos ||
      !parse_integer(selector.substr(0, slash), parsed_index) ||
      !parse_integer(selector.substr(slash + 1), parsed_count) ||
      parsed_count < 1 || parsed_count > max_count || parsed_index < 0 ||
      parsed_index >= parsed_count)
    return false;
  index = parsed_index;
  count = parsed_count;
  return true;
}

/** @brief Restores the shared random generator on scope exit. */
class ScopedRng {
public:
  ScopedRng() = default;
  /** @brief Saves the generator and starts a seeded stream.
   * @param seed Initial generator state. */
  explicit ScopedRng(uint64_t seed) { hs::random().seed(seed); }
  ScopedRng(const ScopedRng &) = delete;
  ScopedRng &operator=(const ScopedRng &) = delete;
  ~ScopedRng() { hs::random() = saved; }

private:
  hs::Pcg32 saved = hs::random(); ///< Generator state before construction.
};

/**
 * @brief Builds a regular polygon (or star) face ringed about @p basis.v.
 * @param basis Face frame; the vertex ring is centred on basis.v.
 * @param sides Polygon side count, or star point count when rho_inner > 0.
 * @param rho Angular radius of the (outer) vertices, in radians.
 * @param rho_inner Angular radius of the inner star vertices; 0 for a polygon.
 * @param verts Output vertices.
 * @param idx Output identity indices, or empty to skip them.
 * @param phase Vertex-ring azimuth offset, in radians.
 * @return The vertex count (2 * sides for a star), or 0 when sides is out of
 *         range or an output cannot hold the vertices.
 */
inline int build_regular_face(const math::Basis &basis, int sides, float rho,
                              float rho_inner, std::span<math::Vector> verts,
                              std::span<uint16_t> idx = {},
                              float phase = 0.37f) {
  const int n_verts = rho_inner > 0.0f ? 2 * sides : sides;
  const bool fits = sides >= 3 && n_verts <= static_cast<int>(verts.size()) &&
                    (idx.empty() || n_verts <= static_cast<int>(idx.size()));
  HS_EXPECT_TRUE(fits);
  if (!fits)
    return 0;
  for (int i = 0; i < n_verts; ++i) {
    const float a = (2.0f * math::PI_F * i) / n_verts + phase;
    const float r = (rho_inner > 0.0f && (i & 1)) ? rho_inner : rho;
    verts[i] =
        (basis.v * cosf(r) + (basis.u * cosf(a) + basis.w * sinf(a)) * sinf(r))
            .normalized();
    if (!idx.empty())
      idx[i] = static_cast<uint16_t>(i);
  }
  return n_verts;
}

/** @brief Double-precision point in an independent polygon oracle. */
struct OraclePoint2D {
  double x;
  double y;
};

/** @brief Signed distance to a closed polygon, negative inside by ray parity. */
inline double polygon_distance_oracle(std::span<const OraclePoint2D> vertices,
                                      OraclePoint2D point) {
  double minimum = std::numeric_limits<double>::max();
  bool inside = false;
  for (size_t i = 0; i < vertices.size(); ++i) {
    const auto &a = vertices[i], &b = vertices[(i + 1) % vertices.size()];
    const double ex = b.x - a.x, ey = b.y - a.y;
    const double wx = point.x - a.x, wy = point.y - a.y;
    const double length = ex * ex + ey * ey;
    const double t =
        length > 0.0 ? std::clamp((wx * ex + wy * ey) / length, 0.0, 1.0) : 0.0;
    const double dx = wx - ex * t, dy = wy - ey * t;
    minimum = std::min(minimum, dx * dx + dy * dy);
    inside ^= (a.y > point.y) != (b.y > point.y) &&
              point.x < a.x + (point.y - a.y) * ex / ey;
  }
  return (inside ? -1.0 : 1.0) * std::sqrt(minimum);
}

/** @brief Looks up a required parameter and records a failure when absent.
 * @tparam Effect Effect exposing parameters.
 * @param effect Effect whose parameter is required.
 * @param name Registered parameter name.
 * @return Parameter definition, or null when absent. */
template <typename Effect>
inline const ParamDef *required_param(Effect &effect, const char *name) {
  HS_CONTEXT(name);
  const auto *parameter = effect.getParameters().find(name);
  HS_EXPECT_TRUE(parameter != nullptr);
  return parameter;
}

/** @brief Reads a required parameter value, or returns -1 when absent.
 * @tparam Effect Effect exposing parameters.
 * @param effect Effect whose parameter is required.
 * @param name Registered parameter name.
 * @return Parameter value, or -1 when absent. */
template <typename Effect>
inline float required_param_value(Effect &effect, const char *name) {
  const auto *def = required_param(effect, name);
  return def ? def->get() : -1.0f;
}

/** @brief Declares a required parameter and returns from a void caller if absent. */
#define HS_REQUIRED_PARAM(var, effect, name)                                   \
  const auto *var = hs_test::required_param((effect), (name));                 \
  if (!(var))                                                                  \
  return

/**
 * @brief Default per-effect frame count returned by smoke_frames().
 * @details Overridden by HS_SMOKE_FRAMES; CI requires at least
 * CI_MIN_SMOKE_FRAMES.
 */
constexpr int DEFAULT_SMOKE_FRAMES = 8;
constexpr int CI_MIN_SMOKE_FRAMES = 120;

/**
 * @brief Resolves the per-effect frame count from the environment.
 * @return HS_SMOKE_FRAMES if set to a positive int, else DEFAULT_SMOKE_FRAMES.
 */
inline int smoke_frames() {
  if (const char *e = hs_test::env_var("HS_SMOKE_FRAMES")) {
    int n = 0;
    if (parse_integer(e, n) && n > 0)
      return n;
  }
  return DEFAULT_SMOKE_FRAMES;
}

/**
 * @brief Selects the effects test depth tier from the environment.
 * @return true for the FULL suite (the production-resolution roster passes
 * and the white-box cases in the FULL block), false for the QUICK tier.
 * @details HS_EFFECTS_FULL=1 selects the FULL tier; QUICK is the default.
 */
inline bool effects_full_suite() {
  if (const char *e = hs_test::env_var("HS_EFFECTS_FULL"))
    return std::atoi(e) != 0;
  return false;
}

/** @brief Reports whether the CI environment variable is set and non-empty. */
inline bool runs_in_ci() {
  const char *ci = hs_test::env_var("CI");
  return ci && ci[0] != '\0';
}

/** @brief Rejects a shallow roster window when running under CI. */
inline bool require_ci_smoke_frames() {
  if (!runs_in_ci() || smoke_frames() >= CI_MIN_SMOKE_FRAMES)
    return true;
  std::fprintf(stderr,
               "CI=on but HS_SMOKE_FRAMES must be an integer of at least %d — "
               "a shallower window skips frame-cyclic paths and arms no "
               "preset transition. Set HS_SMOKE_FRAMES in the workflow "
               "step's env.\n",
               CI_MIN_SMOKE_FRAMES);
  return false;
}

/**
 * @brief Per-frame clock advance in milliseconds for the roster sweeps (~30fps).
 * @details Fixed cadence, so clock-driven animation reproduces exactly.
 */
constexpr unsigned long FRAME_MS = 33;
/**
 * @brief Per-frame clock advance in microseconds.
 */
constexpr unsigned long FRAME_US = FRAME_MS * 1000;

/**
 * @brief Pins the mock clock to frame @p f of the canonical sweep cadence.
 * @param f Zero-based frame index; f = 0 is the pre-init epoch.
 */
inline void pin_frame_clock(int f) {
  hs::set_mock_time(static_cast<unsigned long>(f) * FRAME_MS,
                    static_cast<unsigned long>(f) * FRAME_US);
}

/**
 * @brief Repartitions the global arena for the enclosing scope and restores the
 *        previous split on the way out.
 * @details Declare it ahead of every Arena the scope carves out of the global
 * block, so the restore runs once those are gone.
 */
struct ScopedArenaSplit {
  size_t saved_persistent = persistent_arena.get_capacity();
  size_t saved_a = scratch_arena_a.get_capacity();
  size_t saved_b = scratch_arena_b.get_capacity();

  /**
   * @brief Installs the split.
   * @param persistent Bytes for the persistent arena.
   * @param scratch_a Bytes for scratch arena A.
   * @param scratch_b Bytes for scratch arena B.
   */
  ScopedArenaSplit(size_t persistent, size_t scratch_a, size_t scratch_b) {
    configure_arenas(persistent, scratch_a, scratch_b);
  }
  ~ScopedArenaSplit() { configure_arenas(saved_persistent, saved_a, saved_b); }
  ScopedArenaSplit(const ScopedArenaSplit &) = delete;
  ScopedArenaSplit &operator=(const ScopedArenaSplit &) = delete;
};

/**
 * @brief Concrete Effect that draws nothing, for tests that only need a Canvas.
 * @details A fresh effect's buffer_free() is true, so a Canvas built over it
 * does not spin in its constructor. The canvas starts black and holds only
 * what the test plots.
 */
struct StubEffect : public Effect {
  /**
   * @brief Constructs the stub at the given canvas resolution.
   * @param w Canvas width in pixels.
   * @param h Canvas height in pixels.
   */
  StubEffect(int w, int h) : Effect(w, h) {}
  /**
   * @brief Constructs the stub with construction-time flags.
   * @param w Canvas width in pixels.
   * @param h Canvas height in pixels.
   * @param cfg Effect flags, as a pipeline's pipeline_config() folds them.
   */
  StubEffect(int w, int h, EffectConfig cfg) : Effect(w, h, cfg) {}
  /**
   * @brief Per-frame draw hook; a no-op.
   */
  void draw_frame() override {}
};

/** @brief Seed for the canonical process-global test stream. */
inline constexpr uint32_t FIXTURE_SEED = 1337u;

/**
 * @brief Resets the canonical process-global state to a known baseline.
 * @details No Timeline may be live at the call site.
 */
inline void reset_globals() {
  configure_arenas_default();
  Timeline().clear();
  hs::random().seed(FIXTURE_SEED);
  hs::clear_mock_time();
#if HS_FLAT_SURFACE_MUTABLE
  Spacetime::set_flat_surface(false);
#endif
  Render::pole_lod_aggressiveness = HS_POLE_LOD_DEFAULT;
  HS_SCAN_METRIC(hs::g_scan_metrics.reset());
}

/**
 * @brief Draws one uniform value in [lo, hi] from a locally seeded generator.
 * @tparam T Floating-point result and arithmetic type.
 * @param rng Generator private to the test, so the draw stream is reproducible
 * without disturbing the process-wide hs::random().
 * @param lo Lower bound (inclusive).
 * @param hi Upper bound (inclusive through rounding).
 * @return A value in [lo, hi].
 * @details Draw one component at a time: argument evaluation order is
 * unspecified, so a multi-argument call reorders the stream per compiler.
 */
template <std::floating_point T>
inline T rand_uniform(hs::Pcg32 &rng, T lo, T hi) {
  return lo + static_cast<T>(hs::random_to_unit(rng())) * (hi - lo);
}

/**
 * @brief Draws a vector uniformly from the cube [-1, 1]^3 via hs::rand_f.
 * @return The drawn Vector; components are drawn in x, y, z order.
 */
inline math::Vector rand_cube_vector() {
  const float x = hs::rand_f(-1, 1);
  const float y = hs::rand_f(-1, 1);
  const float z = hs::rand_f(-1, 1);
  return math::Vector(x, y, z);
}

/**
 * @brief Draws a vector uniformly from the cube [-1, 1]^3 via a seeded stream.
 * @param rng Generator, advanced by three draws.
 * @return The drawn Vector; components are drawn in x, y, z order.
 */
inline math::Vector rand_cube_vector(hs::Pcg32 &rng) {
  const float x = rand_uniform(rng, -1.0f, 1.0f);
  const float y = rand_uniform(rng, -1.0f, 1.0f);
  const float z = rand_uniform(rng, -1.0f, 1.0f);
  return math::Vector(x, y, z);
}

/** @brief Draws a lattice camera pose from a seeded stream.
 * @param rng Random stream.
 * @param dimensions Ambient dimension, three or four.
 * @param extent Half-width of the sampling cube.
 * @param center Receives the sampled position.
 * @param embedding Receives a rotation in each coordinate plane. */
inline void randomize_lattice_pose(hs::Pcg32 &rng, int dimensions, float extent,
                                   math::Vec4 &center, math::Mat4 &embedding) {
  center = {};
  for (int axis = 0; axis < dimensions; ++axis)
    center[axis] = rand_uniform(rng, -extent, extent);
  embedding = math::Mat4::identity();
  for (int a = 0; a < dimensions; ++a)
    for (int b = a + 1; b < dimensions; ++b)
      math::rotate_plane(embedding, a, b, rand_uniform(rng, 0.0f, 6.3f));
}

/**
 * @brief Draws a cube-sampled, normalized random unit vector (not uniform).
 * @return A unit Vector; draws inside a 0.1-radius ball are rejected and
 *         redrawn, so the normalize is well conditioned.
 */
inline math::Vector rand_unit() {
  for (;;) {
    const math::Vector r = rand_cube_vector();
    if (r.length() > 0.1f)
      return r.normalized();
  }
}

/**
 * @brief Module scope that resets canonical global state on entry.
 * @details Construct at the top of a module's run_*_tests() and return
 * result().
 */
struct ModuleFixture {
  ModuleScope scope; /**< Underlying harness scope for the pass/fail delta. */

  /**
   * @brief Resets globals, then opens the named module scope.
   * @param name Module name echoed in the header and footer.
   */
  explicit ModuleFixture(const char *name)
      : scope((reset_globals(), begin_module(name))) {}

  /**
   * @brief Closes the module scope and returns its failure count.
   * @return The module's failure count (delta since construction).
   */
  int result() const { return end_module(scope); }
};

/**
 * @brief Expects every parameter finite and inside its registered range, with
 * option params set to one of their option values.
 * @param effect Effect whose current parameter values are checked.
 * @param label Context label for failures.
 */
template <typename FX>
inline void expect_params_in_range(const FX &effect, const char *label) {
  HS_CONTEXT(label);
  for (const auto &def : effect.getParameters()) {
    HS_CONTEXT(def.name);
    const float v = def.get();
    HS_EXPECT_TRUE(std::isfinite(v));
    HS_EXPECT_GE(v, def.min);
    HS_EXPECT_LE(v, def.max);
    if (def.option_count > 0) {
      HS_EXPECT_EQ(v, std::floor(v));
      if (def.option_values) {
        bool listed = false;
        for (int i = 0; i < def.option_count; ++i)
          listed |= v == static_cast<float>(def.option_values[i]);
        HS_EXPECT_TRUE(listed);
      } else {
        HS_EXPECT_LT(v, static_cast<float>(def.option_count));
      }
    }
  }
}

/** @brief Runs @p frames whole frames of @p effect, buffer swap included. */
template <typename FX> inline void run_frames(FX &effect, int frames) {
  for (int frame = 0; frame < frames; ++frame) {
    effect.draw_frame();
    effect.advance_display();
  }
}

/** @brief Draws and displays one frame at the canonical mock-clock time. */
template <typename FX> inline void draw_pinned_frame(FX &effect, int frame) {
  pin_frame_clock(frame);
  effect.draw_frame();
  effect.advance_display();
}

/** @brief Reads available bytes, or returns empty if the file cannot be opened. */
inline std::string read_text_file(const std::string &path) {
  std::FILE *file = hs_test::open_file(path.c_str(), "rb");
  if (file == nullptr)
    return {};
  std::string text;
  char buffer[4096];
  for (size_t n; (n = std::fread(buffer, 1, sizeof buffer, file)) > 0;)
    text.append(buffer, n);
  std::fclose(file);
  return text;
}

namespace effects_tests {
/**
 * @brief Small-aspect render width in pixels.
 * @details The holosphere <96,20> resolution, run here under asserts.
 */
constexpr int SMALL_W = 96;
/**
 * @brief Small-aspect render height in pixels.
 * @details Paired with SMALL_W for the <96,20> specialization.
 */
constexpr int SMALL_H = 20;

} // namespace effects_tests

} // namespace hs_test
