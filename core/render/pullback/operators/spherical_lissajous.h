/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file spherical_lissajous.h
 * @brief Closed spherical Lissajous curves in the shader interpreter. */

#include "core/platform/build_features.h"

#if HS_ENABLE_CHAIN_INTERPRETER

#include "core/math/scalar_kernels.h"
#include "core/pattern/ribbon.h"
#include "core/pattern/types.h"
#include "core/render/pullback/operators/common.h"
#include "core/render/pullback/source.h"
#include <array>
#include <numeric>

namespace Pullback::Interp::Op {

/** @brief Windings and stroke of a spherical Lissajous curve. */
struct SphericalLissajousParams {
  float azimuth_turns = 12;      ///< Azimuth windings per traversal.
  float polar_turns = 5;         ///< Polar windings per traversal.
  float phase = 0;               ///< Azimuth phase in radians.
  float line_thickness = 0.014f; ///< Stroke half-width in radians.
  float line_softness = 0.5f;    ///< Fraction of the half-width to fade.
  float weave = 1.0f;            ///< Strength of alternating overpasses.

  static constexpr int MAX_TURNS = 16; ///< Largest winding number.
  /// Numeric controls and interpolation curves.
  static constexpr auto FIELDS = std::array{
      Field<SphericalLissajousParams>{
          "azimuth-turns", &SphericalLissajousParams::azimuth_turns,
          "Azimuth Turns", 1, MAX_TURNS, FieldCurve::SNAP},
      Field<SphericalLissajousParams>{
          "polar-turns", &SphericalLissajousParams::polar_turns, "Polar Turns",
          1, MAX_TURNS, FieldCurve::SNAP},
      Field<SphericalLissajousParams>{"phase", &SphericalLissajousParams::phase,
                                      "Azimuth Phase", 0, math::TWO_PI_F,
                                      FieldCurve::SHORTEST_PERIODIC},
      Field<SphericalLissajousParams>{"line-thickness",
                                      &SphericalLissajousParams::line_thickness,
                                      "Line Thickness", 0, 0.25f},
      Field<SphericalLissajousParams>{"line-softness",
                                      &SphericalLissajousParams::line_softness,
                                      "Line Softness", 0, 1},
      Field<SphericalLissajousParams>{"weave", &SphericalLissajousParams::weave,
                                      "Weave", 0, 1}};
};
static_assert(field_ids_unique<SphericalLissajousParams>());
static_assert(field_defaults_in_range<SphericalLissajousParams>());

/** @brief Sphere-to-field crossing for the two polar sweeps of `math::lissajous`. */
struct SampleSphericalLissajous : StatelessModel {
  static constexpr const char *ID = "sample.spherical-lissajous.v1";
  static constexpr const char *NAME = "Spherical Lissajous";
  using Input = SphereSample;
  using Output = LayeredFieldSample;
  using Params = SphericalLissajousParams;
  /// Both sweeps share a single closed arc-length coordinate.
  static constexpr auto FRAGMENT_OUTPUT = FragmentConvention::CLOSED_CURVE;

  /** @brief Longitude ordering and cumulative arc lengths of one pole-to-pole sweep. */
  struct Prepared {
    static constexpr int STEPS = 64; ///< Intervals per sweep.
    int turns;                       ///< Polar turns in the primitive loop.
    float slope;                     ///< Azimuth per polar radian.
    float spacing;                   ///< Longitude between successive branches.
    std::array<int, Params::MAX_TURNS>
        order{};                        ///< Polar turn at each longitude.
    std::array<float, STEPS + 1> arc{}; ///< Cumulative radians.
  };

  static Prepared prepare(const FrameContext &, const Params &params,
                          const State &) {
    const int m = static_cast<int>(roundf(params.azimuth_turns));
    const int n = static_cast<int>(roundf(params.polar_turns));
    const int divisor = std::gcd(m, n);
    Prepared p{};
    p.turns = n / divisor;
    p.slope = float(m) / n;
    p.spacing = math::TWO_PI_F / p.turns;
    for (int k = 0; k < p.turns; ++k)
      p.order[(k * (m / divisor)) % p.turns] = k;

    constexpr float STEP = math::PI_F / Prepared::STEPS;
    for (int i = 1; i <= Prepared::STEPS; ++i) {
      const float rate = p.slope * sinf((i - 0.5f) * STEP);
      p.arc[i] = p.arc[i - 1] + STEP * sqrtf(1 + rate * rate);
    }
    return p;
  }

  static Output run(const Input &input, const FrameContext &ctx,
                    const Params &params, const Prepared &p) {
    return sample(input, ctx, params, p, nullptr);
  }

private:
  static Output sample(const Input &input, const FrameContext &ctx,
                       const Params &params, const Prepared &p,
                       const FragmentBinding *binding) {
    if (params.line_thickness == 0)
      return {0, 0, input.dir, input.path_length};
    const auto v = Pattern::SphereDirection::admit(input.dir).value();
    const float r = sqrtf(v.x * v.x + v.z * v.z);
    const float pole_dy = 1 - fabsf(v.y);
    const float pole_d2 = r * r + pole_dy * pole_dy;
    const float polar = atan2f(r, v.y);
    const float longitude = (r == 0 ? 0 : atan2f(v.z, v.x)) + params.phase;
    const float width = params.line_thickness;
    const float fringe =
        std::max(width * params.line_softness, ctx.angular_sample_radius);
    const float outer = width + 0.5f * (fringe - width * params.line_softness);

    // Opposing sweeps intersect at m * polar / pi = n/2 + k for reduced m:n.
    const float band =
        polar * (p.slope * p.turns / math::PI_F) - 0.5f * (p.turns & 1);
    const int crossing = static_cast<int>(roundf(band));
    const float height =
        params.weave *
        (1.0f - math::smooth_ramp(0.25f, 0.5f, fabsf(band - crossing)));
    const int over = params.weave > 0 && (crossing & 1) ? -1 : 1;
    const float shadow_limit = 2 * outer;
    struct Hit {
      float value = 0;
      float coverage = 0;
      float distance = 0;
    };
    Hit top, bottom;
    top.distance = shadow_limit;
    for (int sign : {1, -1}) {
      // At a fixed latitude each sweep meets equally spaced longitudes.
      const float slope = sign * p.slope;
      const float delta =
          longitude - slope * polar - (sign < 0 ? math::PI_F : 0);
      const int branch = static_cast<int>(roundf(delta / p.spacing));
      const float error = delta - branch * p.spacing;

      // Project onto the local tangent, then refine in sphere coordinates.
      const float rate = slope * r;
      float angle = hs::clamp(polar + r * rate * error / (1 + rate * rate),
                              0.0f, math::PI_F);
      const float e = error - slope * (angle - polar);
      const float s = sinf(angle), c = cosf(angle);
      const float tangent = r * (c * cosf(e) + slope * s * sinf(e)) - v.y * s;
      angle = hs::clamp(angle + tangent / (1 + slope * slope * s * s), 0.0f,
                        math::PI_F);
      const float radial = sinf(angle);
      const float dy = cosf(angle) - v.y;
      const float dr = radial - r;
      const float chord = 2 * sinf(0.5f * (error - slope * (angle - polar)));
      float d2 = dy * dy + dr * dr + r * radial * chord * chord;
      // Both sweeps reach both poles, even when projection finds an outer arm.
      if (pole_d2 < d2) {
        d2 = pole_d2;
        angle = v.y < 0 ? math::PI_F : 0.0f;
      }
      const float reach = sign == over && height > 0 ? shadow_limit : outer;
      if (d2 >= reach * reach)
        continue;
      const float distance = sqrtf(std::max(0.0f, d2));
      const float coverage =
          distance >= outer ? 0.0f
          : fringe == 0     ? 1.0f
                            : math::quintic_kernel((outer - distance) / fringe);
      const int turn = p.order[(branch % p.turns + p.turns) % p.turns];
      const float index = angle * (Prepared::STEPS / math::PI_F);
      const int i = std::min(static_cast<int>(index), Prepared::STEPS - 1);
      const float fraction =
          hs::lerp(p.arc[i], p.arc[i + 1], index - i) / p.arc.back();
      const float pieces = 2.0f * p.turns;
      const float progress =
          math::wrap_t((2 * turn + sign * fraction) / pieces);
      const float piece = pieces * progress;
      const float value =
          binding ? (*binding)(progress, {input.dir, progress,
                                          piece * p.arc.back(), piece, 0})
                  : progress;
      (sign == over ? top : bottom) = {value, coverage, distance};
    }
    if (bottom.coverage <= 0)
      return {top.coverage > 0 ? top.value : 0, top.coverage, input.dir,
              input.path_length};
    if (params.weave == 0) {
      if (bottom.coverage > top.coverage)
        std::swap(top, bottom);
      return Source::ribbon_layers(
          input, {top.value, top.coverage, bottom.value, bottom.coverage});
    }
    const float transmission = Pattern::ribbon::transmission_at_strength(
        height, top.distance, std::max(0.0f, outer - fringe), outer,
        1.0f / (3 * outer));
    return Source::ribbon_layers(
        input, Pattern::ribbon::compose(top.value, top.coverage, bottom.value,
                                        bottom.coverage, height, transmission));
  }

public:
  /// Both passes through a crossing carry their own loop coordinates.
  static constexpr FragmentSource FRAGMENTS = cacheless_fragment_source(
      [](const void *) { return FRAGMENT_OUTPUT; },
      [](const void *in, void *out, const FrameContext &ctx, const void *params,
         const uint8_t *prepared) {
        const auto *binding = &fragment_binding(prepared);
        ::new (out) Output(
            sample(*static_cast<const Input *>(in), ctx,
                   *static_cast<const Params *>(params),
                   *std::launder(reinterpret_cast<const Prepared *>(prepared)),
                   binding));
      });
};

} // namespace Pullback::Interp::Op

#endif // HS_ENABLE_CHAIN_INTERPRETER
